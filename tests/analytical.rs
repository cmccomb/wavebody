use std::f64::consts::PI;

use wavebody::FrequencyLimit;

#[path = "../examples/support/analytical.rs"]
mod analytical;
#[path = "../examples/support/mesh.rs"]
mod mesh;

use analytical::{
    Case, DENSITY, HEMISPHERE, PROLATE, ROTATED, TRIAXIAL, analytical_half_matrix, coefficients,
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
        "{} maximum nonzero coefficient error: {:.3}% at {:?}",
        case.name,
        100.0 * error.relative,
        error.worst_coefficient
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
    worst_coefficient: Option<(FrequencyLimit, usize, usize)>,
}

fn measure(case: Case, refinements: usize) -> ErrorSummary {
    let panels = mesh::half_ellipsoid(case.semiaxes, case.yaw, refinements).unwrap();
    let mut error = ErrorSummary::default();
    for entry in coefficients(case, &panels).unwrap() {
        if let Some(relative) = entry.relative_error() {
            if relative > error.relative {
                error.relative = relative;
                error.worst_coefficient = Some((entry.limit, entry.row + 1, entry.column + 1));
            }
        } else {
            let residual = (entry.numerical - entry.reference).abs() / entry.scale;
            error.zero_residual = Some(error.zero_residual.map_or(residual, |x| x.max(residual)));
        }
    }
    error
}
