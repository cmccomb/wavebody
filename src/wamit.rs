//! Low-order WAMIT geometry input and numerical output.

use std::io::{self, BufRead, Write};
use std::str::FromStr;

use crate::{AddedMass, FrequencyLimit, FrequencySolution, Point, Triangle};

/// A low-order WAMIT geometry after expansion of the symmetry planes.
#[derive(Debug)]
pub struct Gdf {
    pub reference_length: f64,
    pub gravity: f64,
    pub triangles: Vec<Triangle>,
}

/// Read low-order GDF geometry. Quadrilaterals are split along the 1–3
/// diagonal. As in WAMIT, adjacent vertices separated by less than
/// `1e-6 * ULEN` represent a single triangle vertex.
///
/// Coordinates retain the GDF body frame. Before solving, position the mesh
/// relative to the free surface if the GDF uses a different vertical datum.
pub fn read_gdf(mut input: impl BufRead) -> io::Result<Gdf> {
    let mut title = String::new();
    input.read_line(&mut title)?;
    let mut data = String::new();
    input.read_to_string(&mut data)?;
    let mut lines = data.lines().map(fields).filter(|line| !line.is_empty());

    let units = lines.next().ok_or_else(|| invalid("missing GDF units"))?;
    let reference_length = number::<f64>(units.first().copied(), "ULEN")?;
    let gravity = number::<f64>(units.get(1).copied(), "GRAV")?;
    if !reference_length.is_finite() || reference_length <= 1e-5 {
        return Err(invalid("ULEN must be finite and greater than 1e-5"));
    }
    if !gravity.is_finite() || gravity <= 0.0 {
        return Err(invalid("GRAV must be finite and positive"));
    }

    let flags = lines
        .next()
        .ok_or_else(|| invalid("missing GDF symmetry flags"))?;
    let symmetry = [
        number::<u8>(flags.first().copied(), "ISX")?,
        number::<u8>(flags.get(1).copied(), "ISY")?,
    ];
    if symmetry.iter().any(|&flag| flag > 1) {
        return Err(invalid("ISX and ISY must be 0 or 1"));
    }
    let count = lines.next().unwrap_or_default();
    let panel_count = number::<usize>(count.first().copied(), "NPAN")?;
    let coordinates: Vec<_> = lines.flatten().collect();
    if panel_count == 0 || panel_count.checked_mul(12) != Some(coordinates.len()) {
        return Err(invalid("expected 12 coordinate values per GDF panel"));
    }

    let mut triangles = Vec::new();
    let tolerance = reference_length * 1e-6;
    for (index, panel) in coordinates.as_chunks::<12>().0.iter().enumerate() {
        let mut vertices = [Point::origin(); 4];
        for (vertex, xyz) in vertices.iter_mut().zip(panel.as_chunks::<3>().0) {
            for (axis, &value) in xyz.iter().enumerate() {
                vertex[axis] = number(Some(value), "panel coordinate")?;
            }
        }
        let error = |message| invalid(format!("GDF panel {} {message}", index + 1));
        if vertices
            .iter()
            .any(|v| !v.coords.iter().all(|x| x.is_finite()))
        {
            return Err(error("contains a nonfinite coordinate"));
        }
        for (axis, flag) in symmetry.into_iter().enumerate() {
            if flag == 1
                && (vertices.iter().any(|v| v[axis] < 0.0)
                    || vertices.iter().all(|v| v[axis] == 0.0))
            {
                return Err(error("must lie on the positive side of its symmetry plane"));
            }
        }

        let mut short_edges =
            (0..4).filter(|&i| (vertices[i] - vertices[(i + 1) % 4]).norm() < tolerance);
        let mut faces = Vec::with_capacity(2);
        if let Some(edge) = short_edges.next() {
            if short_edges.next().is_some() {
                return Err(error("has fewer than three distinct vertices"));
            }
            faces.push([
                vertices[edge],
                vertices[(edge + 2) % 4],
                vertices[(edge + 3) % 4],
            ]);
        } else {
            let [a, b, c, d] = vertices;
            faces.extend([[a, b, c], [a, c, d]]);
        }

        for face in faces {
            for x in 0..=symmetry[0] {
                for y in 0..=symmetry[1] {
                    let mut reflected = face.map(|mut v| {
                        v.x *= 1.0 - 2.0 * f64::from(x);
                        v.y *= 1.0 - 2.0 * f64::from(y);
                        v
                    });
                    if x != y {
                        reflected.swap(1, 2);
                    }
                    triangles.push(Triangle::new(reflected).map_err(|_| error("is degenerate"))?);
                }
            }
        }
    }

    Ok(Gdf {
        reference_length,
        gravity,
        triangles,
    })
}

fn fields(line: &str) -> Vec<&str> {
    line.split('!')
        .next()
        .unwrap_or_default()
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter(|field| !field.is_empty())
        .collect()
}

fn number<T: FromStr>(field: Option<&str>, label: &str) -> io::Result<T> {
    let text = field.ok_or_else(|| invalid(format!("missing {label}")))?;
    let normalized;
    let text = if text.contains(['d', 'D']) {
        normalized = text.replace(['d', 'D'], "e");
        &normalized
    } else {
        text
    };
    text.parse()
        .map_err(|_| invalid(format!("invalid {label}: {text}")))
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

/// Write one frequency-limit block of a WAMIT Option 1 (`.1`) file.
///
/// The reference length must use the same length units as the mesh. Each
/// block contains period, row mode, column mode, and nondimensional added
/// mass. Write both blocks to the same writer to produce a two-limit table.
pub fn write_added_mass_limit(
    mut output: impl Write,
    added_mass: &AddedMass,
    reference_length: f64,
) -> io::Result<()> {
    let scales = wamit_scales(added_mass.density(), reference_length)?;
    let period = match added_mass.limit() {
        FrequencyLimit::Zero => -1,
        FrequencyLimit::Infinite => 0,
    };
    let entries = std::array::from_fn::<_, 6, _>(|i| {
        std::array::from_fn::<_, 6, _>(|j| {
            let scale = scales[usize::from(i >= 3) + usize::from(j >= 3)];
            added_mass.coefficients()[i][j] / scale
        })
    });
    if entries.iter().flatten().any(|x| !x.is_finite()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "nondimensional WAMIT coefficient is out of range",
        ));
    }
    for (i, row) in entries.into_iter().enumerate() {
        for (j, value) in row.into_iter().enumerate() {
            writeln!(output, "{period:2} {:2} {:2} {value:.12e}", i + 1, j + 1)?;
        }
    }
    Ok(())
}

/// Write one positive-frequency block of a WAMIT Option 1 (`.1`) file.
/// Rows contain period in seconds, the two mode indices, and the
/// nondimensional added mass and damping.
pub fn write_radiation(
    mut output: impl Write,
    solution: &FrequencySolution,
    reference_length: f64,
) -> io::Result<()> {
    let scales = wamit_scales(solution.density(), reference_length)?;
    let omega = solution.omega();
    let period = std::f64::consts::TAU / omega;
    let rows = std::array::from_fn::<_, 6, _>(|i| {
        std::array::from_fn::<_, 6, _>(|j| {
            let scale = scales[usize::from(i >= 3) + usize::from(j >= 3)];
            [
                solution.added_mass()[i][j] / scale,
                (solution.radiation_damping()[i][j] / omega) / scale,
            ]
        })
    });
    if !period.is_finite() || rows.iter().flatten().flatten().any(|x| !x.is_finite()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "WAMIT radiation coefficient or period is out of range",
        ));
    }
    for (i, row) in rows.into_iter().enumerate() {
        for (j, [mass, damping]) in row.into_iter().enumerate() {
            writeln!(
                output,
                "{period:.12e} {:2} {:2} {mass:.12e} {damping:.12e}",
                i + 1,
                j + 1
            )?;
        }
    }
    Ok(())
}

fn wamit_scales(density: f64, reference_length: f64) -> io::Result<[f64; 3]> {
    let scales = [3, 4, 5].map(|power| density * reference_length.powi(power));
    if reference_length <= 0.0 || scales.iter().any(|x| !x.is_finite() || *x <= 0.0) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "reference length must give finite positive WAMIT normalization scales",
        ));
    }
    Ok(scales)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expands_gdf_symmetry_and_preserves_the_outward_normal() {
        let gdf = b"stretched bottom panel\n2.0D0 9.81 ULEN GRAV\n1 0 ! ISX ISY\n1 NPAN\n\
                    0 0 -1\n0 1 -1\n2 1 -1\n2 0 -1\n";
        let geometry = read_gdf(&gdf[..]).unwrap();
        assert_eq!(geometry.reference_length, 2.0);
        assert_eq!(geometry.triangles.len(), 4);
        let mut total_area = 0.0;
        for panel in &geometry.triangles {
            assert_eq!(panel.normal(), -crate::Vector::z());
            total_area += panel.area();
        }
        assert_eq!(total_area, 4.0);
        assert!(
            geometry
                .triangles
                .iter()
                .any(|panel| panel.centroid().x < 0.0)
        );
    }

    fn small_frequency_solution() -> FrequencySolution {
        use crate::solve_frequency;
        let south = Point::new(0.0, 0.0, -1.0);
        let rim = [
            Point::new(1.0, 0.0, 0.0),
            Point::new(0.0, 1.0, 0.0),
            Point::new(-1.0, 0.0, 0.0),
            Point::new(0.0, -1.0, 0.0),
        ];
        let panels = std::array::from_fn::<_, 4, _>(|i| {
            Triangle::new([south, rim[(i + 1) % 4], rim[i]]).unwrap()
        });
        solve_frequency(&panels, 1.4, 1025.0, 9.81, Point::origin(), None).unwrap()
    }

    #[test]
    fn exports_finite_frequency_added_mass_and_damping() {
        let solution = small_frequency_solution();
        assert!(solution.excitation().is_none());
        let mut output = Vec::new();
        write_radiation(&mut output, &solution, 2.0).unwrap();
        let output = String::from_utf8(output).unwrap();
        assert_eq!(output.lines().count(), 36);
        let heave: Vec<f64> = output
            .lines()
            .nth(14)
            .unwrap()
            .split_ascii_whitespace()
            .map(|field| field.parse().unwrap())
            .collect();
        let scale = 1025.0 * 8.0;
        assert_eq!(heave[1..3], [3.0, 3.0]);
        assert!((heave[0] - std::f64::consts::TAU / 1.4).abs() < 1e-12);
        assert!((heave[3] * scale - solution.added_mass()[2][2]).abs() < 1e-8);
        assert!((heave[4] * scale * 1.4 - solution.radiation_damping()[2][2]).abs() < 1e-8);
        assert!(heave[4] > 0.0);
    }

    #[test]
    fn rejects_invalid_reference_lengths_without_partial_output() {
        let solution = small_frequency_solution();
        for length in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut output = Vec::new();
            let error = write_radiation(&mut output, &solution, length).unwrap_err();
            assert_eq!(
                error.kind(),
                io::ErrorKind::InvalidInput,
                "length: {length}"
            );
            assert!(output.is_empty(), "unexpected output for length {length}");
        }
    }
}
