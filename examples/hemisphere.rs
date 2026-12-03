use std::f64::consts::PI;

use wavebody::{FrequencyLimit, Point, solve_added_mass};

#[path = "support/mesh.rs"]
mod mesh;

const DENSITY: f64 = 1025.0;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("panels  surge A(0) [kg]  heave A(∞) [kg]  maximum relative error");
    for level in 2..=4 {
        let (count, surge, heave) = solve_hemisphere(level)?;
        println!(
            "{count:6}  {surge:15.3}  {heave:15.3}  {:22.2}%",
            100.0 * relative_error(surge).max(relative_error(heave)),
        );
    }
    println!(
        "Analytical value for each mode: {:.3} kg",
        DENSITY * PI / 3.0
    );
    Ok(())
}

fn relative_error(result: f64) -> f64 {
    (result / (DENSITY * PI / 3.0) - 1.0).abs()
}

fn solve_hemisphere(level: usize) -> Result<(usize, f64, f64), Box<dyn std::error::Error>> {
    let panels = mesh::half_ellipsoid([1.0; 3], 0.0, level)?;
    let zero = solve_added_mass(&panels, FrequencyLimit::Zero, DENSITY, Point::origin())?;
    let infinite = solve_added_mass(&panels, FrequencyLimit::Infinite, DENSITY, Point::origin())?;
    Ok((
        panels.len(),
        zero.coefficients()[0][0],
        infinite.coefficients()[2][2],
    ))
}
