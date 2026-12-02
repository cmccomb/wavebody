use std::f64::consts::PI;

use nalgebra::{Matrix6, Rotation3, Vector3, Vector6};
use swell::{FrequencyLimit, Point, solve_added_mass};

#[path = "../examples/support/mesh.rs"]
mod mesh;

const DENSITY: f64 = 1025.0;
const MODES: [(FrequencyLimit, [usize; 3]); 2] = [
    (FrequencyLimit::Zero, [0, 1, 5]),
    (FrequencyLimit::Infinite, [2, 3, 4]),
];

#[derive(Clone, Copy)]
struct Case {
    name: &'static str,
    semiaxes: [f64; 3],
    yaw: f64,
    reference: [f64; 3],
}

const HEMISPHERE: Case = Case {
    name: "hemisphere",
    semiaxes: [1.0; 3],
    yaw: 0.0,
    reference: [0.0; 3],
};
const PROLATE: Case = Case {
    name: "prolate half spheroid",
    semiaxes: [1.55, 0.85, 0.85],
    ..HEMISPHERE
};
const TRIAXIAL: Case = Case {
    name: "triaxial half ellipsoid",
    semiaxes: [1.5, 1.0, 0.65],
    ..HEMISPHERE
};
const ROTATED: Case = Case {
    name: "rotated and shifted reference",
    yaw: 0.45,
    reference: [0.35, -0.25, 0.0],
    ..TRIAXIAL
};

#[test]
fn hemisphere_matches_sphere_image_solution() {
    check(HEMISPHERE, 0.04);
}

#[test]
fn prolate_spheroid_matches_lamb_solution() {
    check(PROLATE, 0.04);
}

#[test]
fn triaxial_ellipsoid_matches_lamb_solution() {
    check(TRIAXIAL, 0.04);
}

#[test]
fn rotated_ellipsoid_matches_transformed_lamb_solution() {
    check(ROTATED, 0.10);
}

#[test]
fn analytical_quadrature_recovers_closed_form_shape_factors() {
    let sphere = analytical_half_matrix(HEMISPHERE);
    let exact = DENSITY * PI / 3.0;
    for i in 0..3 {
        assert!((sphere[(i, i)] / exact - 1.0).abs() < 1e-12);
        assert_eq!(sphere[(i + 3, i + 3)], 0.0);
    }

    let [a, b, _] = PROLATE.semiaxes;
    let eccentricity = (1.0 - (b / a).powi(2)).sqrt();
    let alpha = 2.0 * (1.0 - eccentricity.powi(2)) * (eccentricity.atanh() - eccentricity)
        / eccentricity.powi(3);
    let exact = DENSITY * 2.0 * PI / 3.0 * a * b.powi(2) * alpha / (2.0 - alpha);
    assert!((analytical_half_matrix(PROLATE)[(0, 0)] / exact - 1.0).abs() < 1e-12);
}

#[test]
#[ignore = "run explicitly in release mode to include the 1024-panel meshes"]
fn mesh_refinement_study() {
    println!(
        "{:32} {:>6} {:>14} {:>14}",
        "Case", "Panels", "Nonzero error", "Zero residual"
    );
    for case in [HEMISPHERE, PROLATE, TRIAXIAL, ROTATED] {
        let errors = [2, 3, 4].map(|refinements| measure(case, refinements));
        for (panels, error) in [64, 256, 1024].into_iter().zip(&errors) {
            let zeros = error
                .zero_residual
                .map_or_else(|| "—".into(), |x| format!("{x:.3e}"));
            println!(
                "{:32} {:6} {:13.3}% {:>14}",
                case.name,
                panels,
                100.0 * error.relative,
                zeros
            );
        }
        assert!(
            errors[2].relative < 0.03 && errors[2].relative < errors[1].relative,
            "{} must improve between 256 and 1024 panels and stay below 3% error",
            case.name
        );
    }
}

fn check(case: Case, tolerance: f64) {
    let error = measure(case, 3);
    assert!(
        error.relative < tolerance,
        "{} maximum nonzero coefficient error: {:.3}%",
        case.name,
        100.0 * error.relative
    );
    if let Some(residual) = error.zero_residual {
        assert!(
            residual < 5e-5,
            "{} maximum scaled zero residual: {residual:.3e}",
            case.name
        );
    }
}

#[derive(Default)]
struct ErrorSummary {
    relative: f64,
    zero_residual: Option<f64>,
}

fn measure(case: Case, refinements: usize) -> ErrorSummary {
    let panels = mesh::half_ellipsoid(case.semiaxes, case.yaw, refinements).unwrap();
    let reference = analytical_half_matrix(case);
    let length = case.semiaxes.into_iter().fold(0.0, f64::max);
    let displaced = DENSITY * 2.0 * PI / 3.0 * case.semiaxes.into_iter().product::<f64>();
    let scale = [
        displaced,
        displaced,
        displaced,
        displaced * length.powi(2),
        displaced * length.powi(2),
        displaced * length.powi(2),
    ];
    let mut error = ErrorSummary::default();

    for (limit, modes) in MODES {
        let added_mass =
            solve_added_mass(&panels, limit, DENSITY, Point::from(case.reference)).unwrap();
        for i in modes {
            for j in modes {
                let expected = reference[(i, j)];
                let absolute_error = (added_mass.coefficients()[i][j] - expected).abs();
                let natural_scale = (scale[i] * scale[j]).sqrt();
                if expected.abs() < 1e-12 * natural_scale {
                    let residual = absolute_error / natural_scale;
                    error.zero_residual =
                        Some(error.zero_residual.map_or(residual, |x| x.max(residual)));
                } else {
                    error.relative = error.relative.max(absolute_error / expected.abs());
                }
            }
        }
    }
    error
}

fn analytical_half_matrix(case: Case) -> Matrix6<f64> {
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
