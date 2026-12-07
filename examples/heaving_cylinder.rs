use std::f64::consts::PI;
use std::io::{self, BufWriter, Write};

use nalgebra::Complex;
use wavebody::{FrequencySweep, Point, wamit::read_gdf};

const HEAVE: usize = 2;
const DENSITY: f64 = 1025.0; // kg/m³
const RADIUS: f64 = 1.0; // m
const DRAFT: f64 = 0.5; // m
const WAVE_AMPLITUDE: f64 = 0.05; // m
const PTO_DAMPING: f64 = 1500.0; // N·s/m
const FREQUENCIES: [f64; 17] = [
    0.65, 1.5, 2.0, 2.4, 2.6, 2.8, 2.9, 3.0, 3.059, 3.1, 3.2, 3.4, 3.8, 4.5, 5.2, 5.3, 5.65,
];

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let hull = read_gdf(include_bytes!("data/cylinder.gdf").as_slice())?;
    let lid = read_gdf(include_bytes!("data/cylinder_lid.gdf").as_slice())?;
    let sweep = FrequencySweep::with_lid(
        &hull.triangles,
        &lid.triangles,
        DENSITY,
        hull.gravity,
        Point::origin(),
    )?;

    let waterplane_area = PI * RADIUS.powi(2);
    let mass = DENSITY * waterplane_area * DRAFT;
    let restoring = DENSITY * hull.gravity * waterplane_area;
    let mut output = BufWriter::new(io::stdout().lock());
    writeln!(output, "omega_rad_s,heave_amplitude_m,mean_pto_power_w")?;

    for omega in FREQUENCIES {
        let solution = sweep.solve(omega, Some(0.0))?;
        let added_mass = solution.added_mass()[HEAVE][HEAVE];
        let radiation_damping = solution.radiation_damping()[HEAVE][HEAVE];
        let force_per_amplitude = solution.excitation().ok_or("missing wave excitation")?[HEAVE];

        // Dynamic stiffness for the exp(-i omega t) phase convention.
        let dynamic_stiffness = Complex::new(
            restoring - omega.powi(2) * (mass + added_mass),
            -omega * (radiation_damping + PTO_DAMPING),
        );
        let heave = (force_per_amplitude * WAVE_AMPLITUDE / dynamic_stiffness).norm();
        let power = 0.5 * PTO_DAMPING * (omega * heave).powi(2);
        writeln!(output, "{omega},{heave:.9e},{power:.9e}")?;
    }
    output.flush()?;
    Ok(())
}
