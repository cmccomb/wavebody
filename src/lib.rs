//! Linear potential-flow hydrodynamics for a single body in infinite-depth water.
//!
//! The solver computes limiting and finite-frequency added mass, radiation
//! damping, and first-order wave excitation from a wetted triangular mesh.
//! Coordinates are right-handed, with the mean free surface at z = 0 and
//! positive z up.
//!
//! ```no_run
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use std::{fs::File, io::BufReader};
//! use wavebody::{FrequencyLimit, Point, solve_added_mass, wamit::read_gdf};
//!
//! let hull = read_gdf(BufReader::new(File::open("hull.gdf")?))?;
//! let mass = solve_added_mass(
//!     &hull.triangles, FrequencyLimit::Zero, 1025.0, Point::origin(),
//! )?;
//! println!("Surge added mass: {} kg", mass.coefficients()[0][0]);
//! # Ok(())
//! # }
//! ```

mod frequency;
mod green;
mod panel;
mod radiation;
pub mod wamit;

pub use frequency::{FrequencyError, FrequencySolution, FrequencySweep, solve_frequency};
pub use panel::{InvalidTriangle, Triangle};
pub use radiation::{AddedMass, AddedMassError, FrequencyLimit, solve_added_mass};

/// A point in three-dimensional space. Use metres for SI results.
pub type Point = nalgebra::Point3<f64>;
type Vector = nalgebra::Vector3<f64>;
