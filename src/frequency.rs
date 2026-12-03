use std::fmt;

use nalgebra::Complex;

use crate::green::wave_term;
use crate::radiation::{body_modes, influence_matrices, validate_body};
use crate::{AddedMassError, Point, Triangle, Vector};

type C = Complex<f64>;

/// Deep-water radiation coefficients and optional first-order wave excitation.
#[derive(Debug)]
pub struct FrequencySolution {
    omega: f64,
    density: f64,
    added_mass: [[f64; 6]; 6],
    radiation_damping: [[f64; 6]; 6],
    excitation: Option<[C; 6]>,
}

impl FrequencySolution {
    pub fn omega(&self) -> f64 {
        self.omega
    }

    pub fn density(&self) -> f64 {
        self.density
    }

    /// Dimensional added mass. Rows are influenced modes and columns are
    /// radiating modes, both in surge, sway, heave, roll, pitch, yaw order.
    pub fn added_mass(&self) -> &[[f64; 6]; 6] {
        &self.added_mass
    }

    /// Dimensional radiation damping in the same mode order as added mass.
    pub fn radiation_damping(&self) -> &[[f64; 6]; 6] {
        &self.radiation_damping
    }

    /// Complex total excitation per unit wave amplitude, with exp(-i omega t)
    /// and zero incident phase at the global origin.
    pub fn excitation(&self) -> Option<&[C; 6]> {
        self.excitation.as_ref()
    }
}

/// Input or numerical failure during a positive-frequency solve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FrequencyError {
    Body(AddedMassError),
    InvalidFrequency,
    InvalidGravity,
    InvalidHeading,
}

impl fmt::Display for FrequencyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Body(error) => error.fmt(f),
            Self::InvalidFrequency => {
                f.write_str("frequency must give a finite positive deep-water wavenumber")
            }
            Self::InvalidGravity => f.write_str("gravity must be finite and positive"),
            Self::InvalidHeading => f.write_str("wave heading must be finite"),
        }
    }
}

impl std::error::Error for FrequencyError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Body(error) => Some(error),
            _ => None,
        }
    }
}

impl From<AddedMassError> for FrequencyError {
    fn from(error: AddedMassError) -> Self {
        Self::Body(error)
    }
}

/// Solve six rigid-body radiation modes at a positive angular frequency
/// in infinite depth. If a heading is provided, also solve diffraction and
/// integrate the incident and diffracted pressures for total excitation.
///
/// Heading is the wave propagation direction in radians, measured from +x
/// toward +y. The centroid rule integrates the smooth wave correction on
/// each triangle. The direct and reflected Rankine terms use panel integrals.
/// Supply outward normals, a wetted mesh with the free surface at z = 0,
/// and consistent units for geometry, density, and gravity.
pub fn solve_frequency(
    panels: &[Triangle],
    omega: f64,
    density: f64,
    gravity: f64,
    rotation_center: Point,
    wave_heading: Option<f64>,
) -> Result<FrequencySolution, FrequencyError> {
    if !gravity.is_finite() || gravity <= 0.0 {
        return Err(FrequencyError::InvalidGravity);
    }
    let k = (omega / gravity) * omega;
    if omega <= 0.0 || k <= 0.0 || !k.is_finite() {
        return Err(FrequencyError::InvalidFrequency);
    }
    if wave_heading.is_some_and(|heading| !heading.is_finite()) {
        return Err(FrequencyError::InvalidHeading);
    }
    validate_body(panels, density, rotation_center)?;

    let (single_layer, normal_derivative) =
        influence_matrices(panels, 1.0, |field, normal, source| {
            let (value, gradient) = wave_term(k, field, source.centroid());
            let area = source.area();
            (value * area, gradient.dot(&normal.map(C::from)) * area)
        })?;
    let (mut velocities, weights) = body_modes::<C>(
        panels,
        density,
        rotation_center,
        6 + usize::from(wave_heading.is_some()),
    );

    // Use an incident potential normalized by -i*g/omega so the same
    // dimensionless solution directly supplies the normalized pressure.
    let incident = wave_heading.map(|heading| {
        let (sin, cos) = heading.sin_cos();
        let direction = Vector::new(cos, sin, 0.0);
        panels
            .iter()
            .enumerate()
            .map(|(i, panel)| {
                let field = panel.centroid();
                let normal = panel.normal();
                let potential = C::new(k * field.z, k * direction.dot(&field.coords)).exp();
                velocities[(i, 6)] = -k * potential * C::new(normal.z, direction.dot(&normal));
                potential
            })
            .collect::<Vec<_>>()
    });

    let sources = normal_derivative
        .lu()
        .solve(&velocities)
        .ok_or(AddedMassError::SingularSystem)?;
    let mut potential = single_layer * sources;
    if let Some(incident) = incident {
        for (i, value) in incident.into_iter().enumerate() {
            potential[(i, 6)] = gravity * (potential[(i, 6)] + value);
        }
    }
    let loads = weights * potential;
    let added_mass = std::array::from_fn(|i| std::array::from_fn(|j| loads[(i, j)].re));
    let radiation_damping =
        std::array::from_fn(|i| std::array::from_fn(|j| omega * loads[(i, j)].im));
    let excitation = wave_heading.map(|_| std::array::from_fn(|i| loads[(i, 6)]));
    if !added_mass
        .iter()
        .flatten()
        .chain(radiation_damping.iter().flatten())
        .all(|x| x.is_finite())
        || excitation.is_some_and(|values| {
            values
                .iter()
                .any(|x| !x.re.is_finite() || !x.im.is_finite())
        })
    {
        return Err(AddedMassError::NonFiniteResult.into());
    }
    Ok(FrequencySolution {
        omega,
        density,
        added_mass,
        radiation_damping,
        excitation,
    })
}
