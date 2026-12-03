use std::io::{self, BufWriter, Write};

#[path = "support/analytical.rs"]
mod analytical;
#[path = "support/cubed_mesh.rs"]
mod cubed_mesh;
#[path = "support/mesh.rs"]
mod mesh;

use analytical::{HEMISPHERE, PROLATE, ROTATED, TRIAXIAL, coefficients};
use wavebody::{FrequencyLimit, Triangle};

const DOFS: [&str; 6] = ["surge", "sway", "heave", "roll", "pitch", "yaw"];

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let levels = std::env::args()
        .nth(1)
        .map_or(Ok(4), |arg| arg.parse::<u32>())?;
    if !(1..=4).contains(&levels) || std::env::args_os().len() > 2 {
        return Err(
            "usage: cargo run --release --example mesh_convergence -- [levels (1–4)]".into(),
        );
    }

    let mut csv = BufWriter::new(io::stdout().lock());
    writeln!(
        csv,
        "case,mesh,level,panels,h_m,h_over_l,frequency,force,motion,reference,computed,scale,relative_error"
    )?;
    for case in [HEMISPHERE, PROLATE, TRIAXIAL, ROTATED] {
        for level in 1..=levels {
            let octahedral = mesh::half_ellipsoid(case.semiaxes, case.yaw, level as usize + 1)?;
            let cubed = cubed_mesh::half_ellipsoid(case.semiaxes, case.yaw, 2_u32.pow(level))?;
            for (family, panels) in [("octahedral", octahedral), ("cubed sphere", cubed)] {
                let count = panels.len();
                let area: f64 = panels.iter().map(Triangle::area).sum();
                let h = (area / count as f64).sqrt();
                for entry in coefficients(case, &panels)? {
                    let frequency = match entry.limit {
                        FrequencyLimit::Zero => "zero",
                        FrequencyLimit::Infinite => "infinite",
                    };
                    let relative_error = entry
                        .relative_error()
                        .map_or_else(String::new, |e| format!("{e:.16e}"));
                    writeln!(
                        csv,
                        "{},{family},{level},{count},{h:.16e},{:.16e},{frequency},{},{},{:.16e},{:.16e},{:.16e},{relative_error}",
                        case.name,
                        h / case.length(),
                        DOFS[entry.row],
                        DOFS[entry.column],
                        entry.reference,
                        entry.numerical,
                        entry.scale
                    )?;
                }
            }
        }
        csv.flush()?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;

    use super::*;

    #[test]
    fn cubed_mesh_is_closed_except_at_the_waterline() {
        let panels = cubed_mesh::half_ellipsoid([1.5, 1.0, 0.65], 0.45, 8).unwrap();
        assert_eq!(panels.len(), 768);
        let mut edges = HashMap::new();
        for panel in &panels {
            assert!(panel.centroid().coords.dot(&panel.normal()) > 0.0);
            assert!(panel.vertices().iter().all(|vertex| vertex.z <= 0.0));
            let keys = panel.vertices().map(|vertex| {
                std::array::from_fn::<_, 3, _>(|axis| {
                    let coordinate = vertex[axis];
                    if coordinate == 0.0 {
                        0
                    } else {
                        coordinate.to_bits()
                    }
                })
            });
            for i in 0..3 {
                let mut edge = [keys[i], keys[(i + 1) % 3]];
                edge.sort_unstable();
                *edges.entry(edge).or_insert(0) += 1;
            }
        }
        let mut boundary_edges = 0;
        for (edge, count) in edges {
            if count == 1 {
                assert!(edge.iter().all(|vertex| vertex[2] == 0));
                boundary_edges += 1;
            } else {
                assert_eq!(count, 2);
            }
        }
        assert_eq!(boundary_edges, 32);
    }
}
