use std::f64::consts::PI;

use wavebem::{FrequencyLimit, Point, Triangle, solve_added_mass};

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
    let panels = hemisphere(level)?;
    let zero = solve_added_mass(&panels, FrequencyLimit::Zero, DENSITY, Point::origin())?;
    let infinite = solve_added_mass(&panels, FrequencyLimit::Infinite, DENSITY, Point::origin())?;
    Ok((
        panels.len(),
        zero.coefficients()[0][0],
        infinite.coefficients()[2][2],
    ))
}

fn hemisphere(level: usize) -> Result<Vec<Triangle>, wavebem::InvalidTriangle> {
    let south = Point::new(0.0, 0.0, -1.0);
    let rim = [
        Point::new(1.0, 0.0, 0.0),
        Point::new(0.0, 1.0, 0.0),
        Point::new(-1.0, 0.0, 0.0),
        Point::new(0.0, -1.0, 0.0),
    ];
    let mut faces: Vec<_> = (0..4).map(|i| [south, rim[(i + 1) % 4], rim[i]]).collect();
    for _ in 0..level {
        faces = faces
            .into_iter()
            .flat_map(|[a, b, c]| {
                let midpoint = |u: Point, v: Point| Point::from((u.coords + v.coords).normalize());
                let ab = midpoint(a, b);
                let bc = midpoint(b, c);
                let ca = midpoint(c, a);
                [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
            })
            .collect();
    }
    faces.into_iter().map(Triangle::new).collect()
}

#[test]
fn agrees_with_the_two_sphere_image_solutions() {
    let (_, surge, heave) = solve_hemisphere(3).unwrap();
    assert!(relative_error(surge) < 0.04);
    assert!(relative_error(heave) < 0.04);
    assert!((surge - heave).abs() / surge < 1e-12);
}
