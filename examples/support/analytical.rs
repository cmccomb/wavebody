use std::f64::consts::PI;

use nalgebra::{Matrix6, Rotation3, Vector3, Vector6};
use wavebody::{AddedMassError, FrequencyLimit, Point, Triangle, solve_added_mass};

pub const DENSITY: f64 = 1025.0;
const MODES: [(FrequencyLimit, [usize; 3]); 2] = [
    (FrequencyLimit::Zero, [0, 1, 5]),
    (FrequencyLimit::Infinite, [2, 3, 4]),
];

#[derive(Clone, Copy)]
pub struct Case {
    pub name: &'static str,
    pub semiaxes: [f64; 3],
    pub yaw: f64,
    pub reference: [f64; 3],
}

pub const HEMISPHERE: Case = Case {
    name: "hemisphere",
    semiaxes: [1.0; 3],
    yaw: 0.0,
    reference: [0.0; 3],
};
pub const PROLATE: Case = Case {
    name: "prolate half spheroid",
    semiaxes: [1.55, 0.85, 0.85],
    ..HEMISPHERE
};
pub const TRIAXIAL: Case = Case {
    name: "triaxial half ellipsoid",
    semiaxes: [1.5, 1.0, 0.65],
    ..HEMISPHERE
};
pub const ROTATED: Case = Case {
    name: "rotated and shifted reference",
    yaw: 0.45,
    reference: [0.35, -0.25, 0.0],
    ..TRIAXIAL
};

pub struct Coefficient {
    pub limit: FrequencyLimit,
    pub row: usize,
    pub column: usize,
    pub numerical: f64,
    pub reference: f64,
    pub scale: f64,
}

impl Coefficient {
    pub fn relative_error(&self) -> Option<f64> {
        (self.reference.abs() >= 1e-12 * self.scale)
            .then(|| ((self.numerical - self.reference) / self.reference).abs())
    }
}

impl Case {
    pub fn length(self) -> f64 {
        self.semiaxes.into_iter().fold(0.0, f64::max)
    }
}

pub fn coefficients(case: Case, panels: &[Triangle]) -> Result<Vec<Coefficient>, AddedMassError> {
    let reference = analytical_half_matrix(case);
    let displaced = DENSITY * 2.0 * PI / 3.0 * case.semiaxes.into_iter().product::<f64>();
    let length = case.length();
    let mut entries = Vec::with_capacity(18);
    for (limit, modes) in MODES {
        let added_mass = solve_added_mass(panels, limit, DENSITY, Point::from(case.reference))?;
        for row in modes {
            for column in modes {
                let exponent = i32::from(row >= 3) + i32::from(column >= 3);
                entries.push(Coefficient {
                    limit,
                    row,
                    column,
                    numerical: added_mass.coefficients()[row][column],
                    reference: reference[(row, column)],
                    scale: displaced * length.powi(exponent),
                });
            }
        }
    }
    Ok(entries)
}

pub fn analytical_half_matrix(case: Case) -> Matrix6<f64> {
    let semiaxes = case.semiaxes;
    let abc = semiaxes.into_iter().product::<f64>();
    let displaced = DENSITY * 2.0 * PI / 3.0 * abc;
    let squared = semiaxes.map(|axis| axis * axis);

    // Substitute s = t^(-2) - 1 in Lamb's integrals to use the finite interval [0, 1].
    let integrate = |i: usize, j: Option<usize>| {
        simpson(|t| {
            let t2 = t * t;
            let q = squared.map(|v| 1.0 + (v - 1.0) * t2);
            let delta = q.into_iter().product::<f64>().sqrt();
            let integrand = 2.0 * abc * t2 / (q[i] * delta);
            j.map_or(integrand, |j| integrand * t2 / q[j])
        })
    };

    let principal = Vector6::from_fn(|mode, _| {
        if mode < 3 {
            let alpha = integrate(mode, None);
            displaced * alpha / (2.0 - alpha)
        } else {
            // For rotation about i, use the plane spanned by the other two axes.
            // The direct pair integral avoids division by the axis difference.
            let j = (mode + 1) % 3;
            let k = (mode + 2) % 3;
            let pair = integrate(j, Some(k));
            let difference = squared[j] - squared[k];
            displaced * difference.powi(2) * pair / (5.0 * (2.0 - (squared[j] + squared[k]) * pair))
        }
    });

    // Map twist at the requested point into the principal frame at the center.
    let inverse = Rotation3::from_axis_angle(&Vector3::z_axis(), -case.yaw);
    let offset = Vector3::from(case.reference);
    let mut change = Matrix6::zeros();
    change
        .fixed_view_mut::<3, 3>(0, 0)
        .copy_from(inverse.matrix());
    change
        .fixed_view_mut::<3, 3>(3, 3)
        .copy_from(inverse.matrix());
    change
        .fixed_view_mut::<3, 3>(0, 3)
        .copy_from(&(inverse.matrix() * offset.cross_matrix()));
    change.transpose() * Matrix6::from_diagonal(&principal) * change
}

fn simpson(f: impl Fn(f64) -> f64) -> f64 {
    const INTERVALS: u32 = 4096;
    let step = 1.0 / f64::from(INTERVALS);
    let mut sum = f(0.0) + f(1.0);
    for i in 1..INTERVALS {
        let weight = if i % 2 == 0 { 2.0 } else { 4.0 };
        sum += weight * f(f64::from(i) * step);
    }
    step * sum / 3.0
}
