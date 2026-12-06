use std::{borrow::Cow, fmt};

use nalgebra::{Complex, DMatrix, Vector3};

use crate::green::{tabulated_wave_term, wave_term};
use crate::radiation::{add_fluid_jump, body_modes, rankine_matrices, validate_body};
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
    InvalidLidPanel(usize),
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
            Self::InvalidLidPanel(i) => write!(
                f,
                "lid triangle {i} must lie in a common horizontal plane below z = 0 and face down"
            ),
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
    validate_gravity(gravity)?;
    let k = wavenumber(omega, gravity, wave_heading)?;
    validate_body(panels, density, rotation_center)?;
    FrequencyBody {
        panels: Cow::Borrowed(panels),
        hull_count: panels.len(),
        density,
        gravity,
        rotation_center,
    }
    .solve(
        omega,
        k,
        wave_heading,
        rankine_matrices(panels, 1.0)?,
        wave_term,
    )
}

/// A fixed deep-water mesh prepared for repeated positive-frequency solves.
///
/// Stores two real panels-by-panels matrices so the direct and reflected
/// Rankine panel integrals are computed only once. Each solve still builds
/// and factors its own complex system. Use [solve_frequency] for a single
/// frequency to avoid keeping the extra matrices in memory.
pub struct FrequencySweep<'a> {
    body: FrequencyBody<'a>,
    rankine_potential: DMatrix<f64>,
    rankine_derivative: DMatrix<f64>,
}

impl<'a> FrequencySweep<'a> {
    /// Prepare the wetted mesh, fluid properties, and moment reference point.
    ///
    /// Geometry and units follow [solve_frequency].
    pub fn new(
        panels: &'a [Triangle],
        density: f64,
        gravity: f64,
        rotation_center: Point,
    ) -> Result<Self, FrequencyError> {
        Self::with_lid(panels, &[], density, gravity, rotation_center)
    }

    /// Prepare a wetted hull and an explicit lid for irregular-frequency treatment.
    ///
    /// Place the lid in a horizontal plane strictly below z = 0, with normals
    /// pointing down. Supply triangles inside the hull with no intersections
    /// or overlaps. The solver checks depth and orientation. The caller
    /// chooses the lid depth and coverage for the frequency band of interest.
    /// The lid has zero normal-velocity data in both boundary problems.
    /// Forces and moments are integrated over the wetted hull.
    ///
    /// An empty lid is equivalent to [Self::new].
    pub fn with_lid(
        hull: &'a [Triangle],
        lid: &[Triangle],
        density: f64,
        gravity: f64,
        rotation_center: Point,
    ) -> Result<Self, FrequencyError> {
        validate_gravity(gravity)?;
        validate_body(hull, density, rotation_center)?;
        let panels = if let Some(first) = lid.first() {
            let z = first.vertices()[0].z;
            for (i, panel) in lid.iter().enumerate() {
                if z >= 0.0
                    || panel.normal().z >= 0.0
                    || panel.vertices().iter().any(|vertex| vertex.z != z)
                {
                    return Err(FrequencyError::InvalidLidPanel(i));
                }
            }
            Cow::Owned([hull, lid].concat())
        } else {
            Cow::Borrowed(hull)
        };
        let (rankine_potential, rankine_derivative) = rankine_matrices(&panels, 1.0)?;
        Ok(Self {
            body: FrequencyBody {
                panels,
                hull_count: hull.len(),
                density,
                gravity,
                rotation_center,
            },
            rankine_potential,
            rankine_derivative,
        })
    }

    /// Compute radiation and optional excitation using the prepared geometry.
    ///
    /// Frequency and heading use the same conventions as [solve_frequency].
    pub fn solve(
        &self,
        omega: f64,
        wave_heading: Option<f64>,
    ) -> Result<FrequencySolution, FrequencyError> {
        self.solve_with(omega, wave_heading, wave_term)
    }

    /// Compute radiation and optional excitation using an experimental
    /// interpolation table for the deep-water wave term.
    ///
    /// The process builds the table at first use and reuses it across meshes.
    /// Interactions outside its domain use direct quadrature. Use [Self::solve]
    /// to check interpolation sensitivity, especially near irregular
    /// frequencies where the solve may amplify small kernel errors.
    pub fn solve_tabulated(
        &self,
        omega: f64,
        wave_heading: Option<f64>,
    ) -> Result<FrequencySolution, FrequencyError> {
        self.solve_with(omega, wave_heading, tabulated_wave_term)
    }

    fn solve_with(
        &self,
        omega: f64,
        wave_heading: Option<f64>,
        wave_kernel: impl Fn(f64, Point, Point) -> (C, Vector3<C>),
    ) -> Result<FrequencySolution, FrequencyError> {
        let k = wavenumber(omega, self.body.gravity, wave_heading)?;
        self.body.solve(
            omega,
            k,
            wave_heading,
            (
                self.rankine_potential.map(C::from),
                self.rankine_derivative.map(C::from),
            ),
            wave_kernel,
        )
    }
}

struct FrequencyBody<'a> {
    panels: Cow<'a, [Triangle]>,
    hull_count: usize,
    density: f64,
    gravity: f64,
    rotation_center: Point,
}

fn validate_gravity(gravity: f64) -> Result<(), FrequencyError> {
    if !gravity.is_finite() || gravity <= 0.0 {
        return Err(FrequencyError::InvalidGravity);
    }
    Ok(())
}

fn wavenumber(omega: f64, gravity: f64, wave_heading: Option<f64>) -> Result<f64, FrequencyError> {
    let k = (omega / gravity) * omega;
    if omega <= 0.0 || k <= 0.0 || !k.is_finite() {
        return Err(FrequencyError::InvalidFrequency);
    }
    if wave_heading.is_some_and(|heading| !heading.is_finite()) {
        return Err(FrequencyError::InvalidHeading);
    }
    Ok(k)
}

impl FrequencyBody<'_> {
    fn solve(
        &self,
        omega: f64,
        k: f64,
        wave_heading: Option<f64>,
        (mut single_layer, mut normal_derivative): (DMatrix<C>, DMatrix<C>),
        wave_kernel: impl Fn(f64, Point, Point) -> (C, Vector3<C>),
    ) -> Result<FrequencySolution, FrequencyError> {
        let Self {
            ref panels,
            hull_count,
            density,
            gravity,
            rotation_center,
        } = *self;
        let hull = &panels[..hull_count];
        add_wave_influence(
            panels,
            k,
            &mut single_layer,
            &mut normal_derivative,
            wave_kernel,
        )?;
        add_fluid_jump(&mut normal_derivative);
        let (mut velocities, weights) = body_modes::<C>(
            hull,
            density,
            rotation_center,
            6 + usize::from(wave_heading.is_some()),
        );
        if panels.len() > hull_count {
            // The lid participates in the solve with homogeneous Neumann data.
            velocities = velocities.resize_vertically(panels.len(), C::from(0.0));
        }

        // Use an incident potential normalized by -i*g/omega so the same
        // dimensionless solution directly supplies the normalized pressure.
        let incident = wave_heading.map(|heading| {
            let (sin, cos) = heading.sin_cos();
            let direction = Vector::new(cos, sin, 0.0);
            hull.iter()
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
        let mut potential = single_layer.rows(0, hull_count) * sources;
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
}

fn add_wave_influence(
    panels: &[Triangle],
    k: f64,
    single_layer: &mut DMatrix<C>,
    normal_derivative: &mut DMatrix<C>,
    wave_kernel: impl Fn(f64, Point, Point) -> (C, Vector3<C>),
) -> Result<(), AddedMassError> {
    let mut add = |i, j, value: C, gradient: Vector3<C>, normal: Vector3<C>, area: f64| {
        let potential = single_layer[(i, j)] + value * area;
        let derivative = normal_derivative[(i, j)] + gradient.dot(&normal) * area;
        if !potential.re.is_finite()
            || !potential.im.is_finite()
            || !derivative.re.is_finite()
            || !derivative.im.is_finite()
        {
            return Err(AddedMassError::InvalidInfluence {
                target: i,
                source: j,
            });
        }
        single_layer[(i, j)] = potential;
        normal_derivative[(i, j)] = derivative;
        Ok(())
    };
    for (i, target) in panels.iter().enumerate() {
        let field = target.centroid();
        let normal = target.normal().map(C::from);
        for (j, source) in panels[..=i].iter().enumerate() {
            let (value, gradient) = wave_kernel(k, field, source.centroid());
            add(i, j, value, gradient, normal, source.area())?;
            if i != j {
                // The centroid kernel depends on horizontal distance and
                // summed depth. Swapping the points reverses only its
                // horizontal gradient. Panel areas and normals stay directed.
                let reversed = Vector3::new(-gradient.x, -gradient.y, gradient.z);
                add(
                    j,
                    i,
                    value,
                    reversed,
                    source.normal().map(C::from),
                    target.area(),
                )?;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tetrahedron() -> [Triangle; 4] {
        let a = Point::new(0.1, 0.1, -1.0);
        let b = Point::new(1.1, 0.1, -1.0);
        let c = Point::new(0.1, 0.7, -1.0);
        let d = Point::new(0.1, 0.1, -0.2);
        [[a, c, b], [a, b, d], [a, d, c], [b, c, d]]
            .map(|vertices| Triangle::new(vertices).unwrap())
    }

    #[test]
    fn reuses_wave_kernel_with_directed_panel_weights() {
        let panels = tetrahedron();
        let k = 1.7;
        let mut potential = DMatrix::zeros(panels.len(), panels.len());
        let mut derivative = potential.clone();
        add_wave_influence(&panels, k, &mut potential, &mut derivative, wave_term).unwrap();
        for (i, target) in panels.iter().enumerate() {
            for (j, source) in panels.iter().enumerate() {
                let (value, gradient) = wave_term(k, target.centroid(), source.centroid());
                let directed = gradient.dot(&target.normal().map(C::from)) * source.area();
                assert!((potential[(i, j)] - value * source.area()).norm() < 1e-14);
                assert!((derivative[(i, j)] - directed).norm() < 1e-14);
            }
        }
    }

    #[test]
    fn prepared_solve_matches_single_frequency_and_survives_an_invalid_entry() {
        let panels = tetrahedron();
        let center = Point::new(0.2, -0.3, -0.7);
        let sweep = FrequencySweep::new(&panels, 1025.0, 9.81, center).unwrap();
        assert_eq!(
            sweep.solve(f64::NAN, None).unwrap_err(),
            FrequencyError::InvalidFrequency
        );
        for (omega, heading) in [(0.8, None), (2.5, Some(0.7)), (0.8, Some(-0.2))] {
            let prepared = sweep.solve(omega, heading).unwrap();
            let single = solve_frequency(&panels, omega, 1025.0, 9.81, center, heading).unwrap();
            assert_eq!(prepared.added_mass(), single.added_mass());
            assert_eq!(prepared.radiation_damping(), single.radiation_damping());
            assert_eq!(prepared.excitation(), single.excitation());
        }
    }

    #[test]
    fn lid_requires_a_common_submerged_plane_and_downward_normals() {
        let hull = tetrahedron();
        let make_panel = |z| {
            [
                Point::new(0.2, 0.2, z),
                Point::new(0.2, 0.3, z),
                Point::new(0.3, 0.2, z),
            ]
        };
        let panel = Triangle::new(make_panel(-0.8)).unwrap();
        let different_depth = Triangle::new(make_panel(-0.7)).unwrap();
        let surface = Triangle::new(make_panel(0.0)).unwrap();
        let [a, b, c] = make_panel(-0.8);
        let reversed = Triangle::new([a, c, b]).unwrap();
        let prepare =
            |lid: &[Triangle]| FrequencySweep::with_lid(&hull, lid, 1025.0, 9.81, Point::origin());
        assert!(prepare(&[panel]).is_ok());
        assert!(matches!(
            prepare(&[surface]),
            Err(FrequencyError::InvalidLidPanel(0))
        ));
        assert!(matches!(
            prepare(&[reversed]),
            Err(FrequencyError::InvalidLidPanel(0))
        ));
        assert!(matches!(
            prepare(&[panel, different_depth]),
            Err(FrequencyError::InvalidLidPanel(1))
        ));
    }
}
