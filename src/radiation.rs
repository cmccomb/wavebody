use std::fmt;

use nalgebra::{ComplexField, DMatrix};

use crate::{Point, Triangle, Vector};

/// The two exact frequency limits of the infinite-depth free-surface kernel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FrequencyLimit {
    /// Infinite period, with zero normal velocity at the free surface.
    Zero,
    /// Zero period, with zero potential at the free surface.
    Infinite,
}

impl FrequencyLimit {
    fn image_sign(self) -> f64 {
        match self {
            Self::Zero => 1.0,
            Self::Infinite => -1.0,
        }
    }
}

/// Dimensional added mass for the six rigid-body modes.
#[derive(Debug)]
pub struct AddedMass {
    coefficients: [[f64; 6]; 6],
    density: f64,
    limit: FrequencyLimit,
}

impl AddedMass {
    /// Rows are the force or moment modes and columns are the motion modes.
    /// Both axes are ordered surge, sway, heave, roll, pitch, yaw. With SI
    /// inputs, units are kg, kg m, and kg m² for the respective blocks.
    pub fn coefficients(&self) -> &[[f64; 6]; 6] {
        &self.coefficients
    }

    pub fn density(&self) -> f64 {
        self.density
    }

    pub fn limit(&self) -> FrequencyLimit {
        self.limit
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AddedMassError {
    EmptyMesh,
    InvalidDensity,
    InvalidRotationCenter,
    AboveSurface(usize),
    OnSurface(usize),
    InvalidInfluence { target: usize, source: usize },
    SingularSystem,
    NonFiniteResult,
}

impl fmt::Display for AddedMassError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptyMesh => f.write_str("the wetted mesh is empty"),
            Self::InvalidDensity => f.write_str("fluid density must be finite and positive"),
            Self::InvalidRotationCenter => f.write_str("rotation center must be finite"),
            Self::AboveSurface(i) => write!(f, "triangle {i} has a vertex above z = 0"),
            Self::OnSurface(i) => write!(f, "triangle {i} lies in the free-surface plane"),
            Self::InvalidInfluence { target, source } => {
                write!(
                    f,
                    "invalid influence from triangle {source} at triangle {target}"
                )
            }
            Self::SingularSystem => f.write_str("boundary influence matrix is singular"),
            Self::NonFiniteResult => f.write_str("the added-mass matrix is nonfinite"),
        }
    }
}

impl std::error::Error for AddedMassError {}

/// Solve for all six unit-velocity modes with a dense, constant-source
/// boundary element method and centroid collocation.
///
/// Supply the complete wetted hull, with outward normals and no intersections
/// or duplicate faces. Open boundaries may lie at z = 0. Rotations are about
/// `rotation_center`. Geometry and density must use consistent units.
pub fn solve_added_mass(
    panels: &[Triangle],
    limit: FrequencyLimit,
    density: f64,
    rotation_center: Point,
) -> Result<AddedMass, AddedMassError> {
    validate_body(panels, density, rotation_center)?;
    let (single_layer, mut normal_derivative) =
        rankine_matrices::<f64>(panels, limit.image_sign())?;
    add_fluid_jump(&mut normal_derivative);
    let (velocities, force_weights) = body_modes(panels, density, rotation_center, 6);
    let sources = normal_derivative
        .lu()
        .solve(&velocities)
        .ok_or(AddedMassError::SingularSystem)?;
    let added_mass = force_weights * (single_layer * sources);
    if !added_mass.iter().all(|x| x.is_finite()) {
        return Err(AddedMassError::NonFiniteResult);
    }
    let coefficients = std::array::from_fn(|i| std::array::from_fn(|j| added_mass[(i, j)]));
    Ok(AddedMass {
        coefficients,
        density,
        limit,
    })
}

pub(crate) fn validate_body(
    panels: &[Triangle],
    density: f64,
    rotation_center: Point,
) -> Result<(), AddedMassError> {
    if panels.is_empty() {
        return Err(AddedMassError::EmptyMesh);
    }
    if !density.is_finite() || density <= 0.0 {
        return Err(AddedMassError::InvalidDensity);
    }
    if !rotation_center.coords.iter().all(|x| x.is_finite()) {
        return Err(AddedMassError::InvalidRotationCenter);
    }

    for (i, panel) in panels.iter().enumerate() {
        if panel.vertices().iter().any(|v| v.z > 0.0) {
            return Err(AddedMassError::AboveSurface(i));
        }
        if panel.vertices().iter().all(|v| v.z == 0.0) {
            return Err(AddedMassError::OnSurface(i));
        }
    }

    Ok(())
}

pub(crate) fn body_modes<T: ComplexField<RealField = f64> + Copy>(
    panels: &[Triangle],
    density: f64,
    rotation_center: Point,
    rhs_count: usize,
) -> (DMatrix<T>, DMatrix<T>) {
    let mut velocities = DMatrix::zeros(panels.len(), rhs_count);
    let mut force_weights = DMatrix::zeros(6, panels.len());
    for (i, panel) in panels.iter().enumerate() {
        let normal = panel.normal();
        let rotation = (panel.centroid() - rotation_center).cross(&normal);
        let modes = [
            normal.x, normal.y, normal.z, rotation.x, rotation.y, rotation.z,
        ];
        for (mode, normal_velocity) in modes.into_iter().enumerate() {
            velocities[(i, mode)] = T::from_real(normal_velocity);
            force_weights[(mode, i)] = T::from_real(-density * panel.area() * normal_velocity);
        }
    }
    (velocities, force_weights)
}

pub(crate) fn rankine_matrices<T: ComplexField<RealField = f64> + Copy>(
    panels: &[Triangle],
    image_sign: f64,
) -> Result<(DMatrix<T>, DMatrix<T>), AddedMassError> {
    let count = panels.len();
    let mut single_layer = DMatrix::zeros(count, count);
    let mut normal_derivative = DMatrix::zeros(count, count);

    // nalgebra stores each source column contiguously.
    for (j, source) in panels.iter().enumerate() {
        for (i, target) in panels.iter().enumerate() {
            let field = target.centroid();
            let normal = target.normal();
            // Reflect the field normal as well as the field point for the image derivative.
            let image_field = Point::new(field.x, field.y, -field.z);
            let image_normal = Vector::new(normal.x, normal.y, -normal.z);
            let (direct, direct_gradient) = source.rankine(field, i == j);
            let (image, image_gradient) = source.rankine(image_field, false);
            let potential = direct + image_sign * image;
            let derivative =
                direct_gradient.dot(&normal) + image_sign * image_gradient.dot(&image_normal);
            if !potential.is_finite() || !derivative.is_finite() {
                return Err(AddedMassError::InvalidInfluence {
                    target: i,
                    source: j,
                });
            }
            single_layer[(i, j)] = T::from_real(potential);
            normal_derivative[(i, j)] = T::from_real(derivative);
        }
    }
    Ok((single_layer, normal_derivative))
}

pub(crate) fn add_fluid_jump<T: ComplexField<RealField = f64> + Copy>(
    normal_derivative: &mut DMatrix<T>,
) {
    // Fluid-side jump for G = -1/(4 pi r) and normals into the fluid.
    for i in 0..normal_derivative.nrows() {
        normal_derivative[(i, i)] += T::from_real(0.5);
    }
}
