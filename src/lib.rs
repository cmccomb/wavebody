//! Linear potential-flow hydrodynamics for a single body in infinite-depth water.
//!
//! The solver computes added mass at the two frequency limits from a wetted,
//! triangular surface mesh. Coordinates are right-handed, with the mean free
//! surface at z = 0 and positive z up.

mod panel;
mod radiation;
pub mod wamit;

pub use panel::{InvalidTriangle, Triangle};
pub use radiation::{AddedMass, AddedMassError, FrequencyLimit, solve_added_mass};

/// A point in three-dimensional space. Use metres for SI results.
pub type Point = nalgebra::Point3<f64>;
type Vector = nalgebra::Vector3<f64>;
