use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;

use wavebody::wamit::read_gdf;

fn inspect(input: impl BufRead, mut output: impl Write) -> io::Result<()> {
    let geometry = read_gdf(input)?;
    let mut lower = [f64::INFINITY; 3];
    let mut upper = [f64::NEG_INFINITY; 3];
    for triangle in &geometry.triangles {
        for vertex in triangle.vertices() {
            for axis in 0..3 {
                lower[axis] = lower[axis].min(vertex[axis]);
                upper[axis] = upper[axis].max(vertex[axis]);
            }
        }
    }

    writeln!(
        output,
        "Triangles (after symmetry expansion): {}",
        geometry.triangles.len()
    )?;
    writeln!(output, "ULEN: {}", geometry.reference_length)?;
    writeln!(output, "Gravity: {}", geometry.gravity)?;
    for (axis, name) in ["x", "y", "z"].into_iter().enumerate() {
        writeln!(output, "{name} bounds: {} to {}", lower[axis], upper[axis])?;
    }
    writeln!(
        output,
        "Highest vertex relative to free surface (z = 0): {:+}",
        upper[2]
    )?;
    if upper[2] > 0.0 {
        writeln!(
            output,
            "Warning: geometry extends above z = 0; review the vertical datum before solving."
        )?;
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    let [path] = args.as_slice() else {
        return Err("usage: inspect_gdf <geometry.gdf>".into());
    };
    let path = Path::new(path);
    let file = File::open(path).map_err(|error| format!("{}: {error}", path.display()))?;
    inspect(BufReader::new(file), io::stdout().lock())
        .map_err(|error| format!("{}: {error}", path.display()))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn report(input: &str) -> String {
        let mut output = Vec::new();
        inspect(input.as_bytes(), &mut output).unwrap();
        String::from_utf8(output).unwrap()
    }

    #[test]
    fn inspect_cylinder() {
        let output = report(include_str!("data/cylinder.gdf"));
        assert!(output.contains("Triangles (after symmetry expansion): 144"));
        assert!(output.contains("ULEN: 1"));
        assert!(output.contains("Gravity: 9.80665"));
        assert!(output.contains("x bounds: -1 to 1"));
        assert!(output.contains("y bounds: -1 to 1"));
        assert!(output.contains("z bounds: -0.5 to 0"));
        assert!(output.contains("Highest vertex relative to free surface (z = 0): +0"));
        assert!(!output.contains("Warning:"));
    }

    #[test]
    fn inspect_symmetry_and_above_surface() {
        let input = "above surface\n1 9.81\n1 0\n1\n1 0 -1\n2 0 -1\n2 1 0.25\n1 1 0.25\n";
        let output = report(input);
        assert!(output.contains("Triangles (after symmetry expansion): 4"));
        assert!(output.contains("x bounds: -2 to 2"));
        assert!(output.contains("y bounds: 0 to 1"));
        assert!(output.contains("z bounds: -1 to 0.25"));
        assert!(output.contains("Highest vertex relative to free surface (z = 0): +0.25"));
        assert!(output.contains("review the vertical datum"));
    }

    #[test]
    fn malformed_gdf_produces_parser_error() {
        let mut output = Vec::new();
        let err = inspect("invalid\n1 9.81\n0 0\n1\n".as_bytes(), &mut output).unwrap_err();
        assert!(err.to_string().contains("expected 12 coordinate values"));
        assert!(output.is_empty());
    }
}
