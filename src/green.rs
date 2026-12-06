use std::f64::consts::PI;

use nalgebra::{Complex, Vector3};

use crate::Point;
pub(crate) use table::tabulated_wave_term;

mod table;

type C = Complex<f64>;

// Positive abscissae and weights of the 16-point Gauss–Legendre rule.
const GAUSS: [(f64, f64); 8] = [
    (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
    (0.281_603_550_779_258_9, 0.182_603_415_044_923_6),
    (0.458_016_777_657_227_4, 0.169_156_519_395_002_5),
    (0.617_876_244_402_643_8, 0.149_595_988_816_576_7),
    (0.755_404_408_355_003, 0.124_628_971_255_533_9),
    (0.865_631_202_387_831_8, 0.095_158_511_682_492_78),
    (0.944_575_023_073_232_6, 0.062_253_523_938_647_89),
    (0.989_400_934_991_649_9, 0.027_152_459_411_754_09),
];

const SERIES_RECIPROCALS: [f64; 144] = {
    let mut reciprocals = [0.0; 144];
    let mut index = 0;
    while index < reciprocals.len() {
        reciprocals[index] = 1.0 / ((index + 1) as f64);
        index += 1;
    }
    reciprocals
};

/// The deep-water wave term after extracting both Rankine terms, with
/// exp(-i omega t) and G = -1/(4 pi r) for the direct Rankine term.
/// Returns the potential and its field-point gradient.
pub(crate) fn wave_term(k: f64, field: Point, source: Point) -> (C, Vector3<C>) {
    evaluate_wave_term(k, field, source, angular_integrals)
}

fn evaluate_wave_term(
    k: f64,
    field: Point,
    source: Point,
    integrate: impl FnOnce(f64, f64) -> (C, C),
) -> (C, Vector3<C>) {
    let x = field.x - source.x;
    let y = field.y - source.y;
    let depth = -(field.z + source.z);
    let radius = x.hypot(y);
    let image_distance = radius.hypot(depth);
    let a = k * depth;
    let b = k * radius;
    if !(a > 0.0 && a.is_finite() && b <= 32_768.0) {
        // Beyond this phase range the bounded angular quadrature cannot
        // maintain its target interval width. Let assembly report the pair.
        let invalid = C::new(f64::NAN, f64::NAN);
        return (invalid, Vector3::repeat(invalid));
    }

    // The scaled Hankel principal value equals the angular average of
    // -exp(-w) Ei(w) over w = a - i b cos(theta). The outgoing pole
    // contributes i*pi*exp(-a)*J0(b). Extract the logarithm and integrate
    // it exactly so near-waterline interactions are better resolved.
    let magnitude = a.hypot(b);
    let (integral, derivative) = integrate(a, b);
    let integral = integral - ((a + magnitude) * 0.5).ln();
    let derivative = derivative - (b / magnitude) / (a + magnitude);

    let value = (-k / (2.0 * PI)) * integral;
    let radial = (-k / (2.0 * PI)) * k * derivative;
    let vertical = k * (value - 1.0 / (2.0 * PI * image_distance));
    let gradient = if radius > 0.0 {
        Vector3::new(radial * (x / radius), radial * (y / radius), vertical)
    } else {
        Vector3::new(C::ZERO, C::ZERO, vertical)
    };
    (value, gradient)
}

fn angular_integrals(a: f64, b: f64) -> (C, C) {
    let mut integral = C::ZERO;
    let mut derivative = C::ZERO;
    let depth_exp = (-a).exp();
    let pole_scale = depth_exp * PI;
    // Integrate from the endpoint with cos(theta) = 0. Resolve its
    // near-surface boundary layer before expanding to the phase-based step.
    let end = PI / 2.0;
    let max_width = end / (b / 8.0).ceil().max(1.0);
    let mut width = (8.0 * (a / b)).clamp(1e-8, max_width);
    let mut lower = 0.0;
    while lower < end {
        let upper = (lower + width).min(end);
        let half_width = (upper - lower) * 0.5;
        let center = lower + half_width;
        for (node, weight) in GAUSS {
            for offset in [-node, node] {
                let cos_theta = (center + half_width * offset).sin();
                let phase = b * cos_theta;
                let (sin, cos) = phase.sin_cos();
                let w = C::new(a, -phase);
                let phasor = C::new(cos, sin);
                let log_norm = w.norm().ln();
                let pv = scaled_principal_value(w, log_norm, phasor * depth_exp);
                let weight = weight * ((2.0 / PI) * half_width);
                integral += weight * C::new(pv.re + log_norm, pole_scale * cos);
                derivative -= weight * cos_theta * C::new(pv.im, pole_scale * sin);
            }
        }
        lower = upper;
        width = (2.0 * width).min(max_width);
    }
    (integral, derivative)
}

fn scaled_principal_value(w: C, log_norm: f64, exp_minus_w: C) -> C {
    if w.norm_sqr() < 14.0 * 14.0 || (w.re < 40.0 && -w.im <= 0.75 * w.re) {
        // Ei(w) = Euler's constant + log(w) + sum w^n / (n n!).
        let mut sum = C::new(log_norm + 0.577_215_664_901_532_9, w.arg());
        let mut term = C::ONE;
        for reciprocal in SERIES_RECIPROCALS {
            term *= w * reciprocal;
            let contribution = term * reciprocal;
            sum += contribution;
            // This branch bounds |w| below 50, so squared magnitudes
            // stay finite and avoid a hypot on each series term.
            if contribution.norm_sqr() < 4e-32 * sum.norm_sqr().max(1.0) {
                break;
            }
        }
        return -exp_minus_w * sum;
    }

    if -w.im <= 0.75 * w.re {
        // Large w near the cut of E1(-w). The least-term asymptotic
        // expansion is accurate here, including on the positive real axis.
        let inverse = w.inv();
        let mut term = inverse;
        let mut sum = term;
        for n in 1..=80 {
            let next = term * (f64::from(n) * inverse);
            if next.norm() >= term.norm() {
                break;
            }
            sum += next;
            if next.norm() < 2e-16 * sum.norm() {
                break;
            }
            term = next;
        }
        return -sum;
    }

    // Backward evaluation of the continued fraction for exp(z) E1(z),
    // z = -w, away from the negative real axis. Convert from its upper
    // branch to the principal value by adding i*pi*exp(-w).
    let mut tail = C::ZERO;
    for n in (1..=32).rev() {
        let n = f64::from(n);
        tail = (2.0 * n + 1.0 - w - tail).inv() * (n * n);
    }
    (1.0 - w - tail).inv() + C::i() * PI * exp_minus_w
}

#[cfg(test)]
mod tests {
    use super::*;

    fn full(k: f64, field: Point, source: Point) -> (C, Vector3<C>) {
        let (mut value, mut derivative) = wave_term(k, field, source);
        for point in [source, Point::new(source.x, source.y, -source.z)] {
            let offset = field - point;
            let distance = offset.norm();
            value -= 1.0 / (4.0 * PI * distance);
            derivative += offset.map(|v| C::from(v / (4.0 * PI * distance.powi(3))));
        }
        (value, derivative)
    }

    #[test]
    fn obeys_the_free_surface_condition_and_axis_pole_sign() {
        let source = Point::new(0.0, 0.0, -0.7);
        let k = 1.3;
        for x in [0.0, 0.01, 0.5, 2.0, 12.0] {
            let (value, derivative) = full(k, Point::new(x, 0.0, 0.0), source);
            assert!((derivative.z - k * value).norm() < 1e-14);
        }
        let (axis, _) = wave_term(k, Point::new(0.0, 0.0, -0.2), source);
        assert!((axis.im + k * (-k * 0.9).exp() / 2.0).abs() < 1e-14);
    }

    #[test]
    fn gradient_matches_centered_differences() {
        let field = Point::new(0.8, -0.6, -0.23);
        let source = Point::new(0.13, 0.16, -0.35);
        let delta = 1e-6;
        for k in [0.02, 1.1, 15.0, 40.0] {
            let (_, gradient) = wave_term(k, field, source);
            for i in 0..3 {
                let mut offset = Vector3::zeros();
                offset[i] = delta;
                let plus = wave_term(k, field + offset, source).0;
                let minus = wave_term(k, field - offset, source).0;
                assert!(((plus - minus) / (2.0 * delta) - gradient[i]).norm() < 2e-7);
            }
        }
    }

    #[test]
    fn recovers_the_rankine_images_in_both_limits() {
        let field = Point::new(0.7, 0.4, -0.9);
        let source = Point::new(0.0, 0.0, -0.6);
        let direct = (field - source).norm();
        let reflected = (field - Point::new(0.0, 0.0, 0.6)).norm();
        let zero = -(direct.recip() + reflected.recip()) / (4.0 * PI);
        let infinite = -(direct.recip() - reflected.recip()) / (4.0 * PI);
        assert!((full(1e-10, field, source).0 - zero).norm() < 1e-8);
        assert!((full(1e4, field, source).0 - infinite).norm() < 1e-5);
    }

    #[test]
    fn matches_independent_exponential_integral_quadrature() {
        // Reference values use scipy.special.expi, adaptive angular
        // integration of the principal value, and scipy.special.j0/j1.
        let cases = [
            (
                0.15,
                0.8,
                C::new(0.110_860_250_160_498_1, -0.364_203_137_429_992_4),
                C::new(0.285_437_055_448_557_1, 0.158_732_645_557_095_5),
            ),
            (
                1.8,
                13.7,
                C::new(0.017_492_183_581_921_22, -0.016_796_088_848_850_6),
                C::new(0.015_754_092_245_957_41, 0.006_541_105_540_915_555),
            ),
            (
                0.2,
                26.5,
                C::new(0.040_616_140_677_533_82, -0.053_167_403_317_896_29),
                C::new(0.052_298_064_568_907_24, 0.035_626_171_201_882_54),
            ),
            (
                48.0,
                0.1,
                C::new(0.003_387_872_867_852_018, 0.0),
                C::new(-1.537_443_382_114_204e-7, 0.0),
            ),
        ];
        for (a, b, value, radial) in cases {
            let (actual, gradient) = wave_term(
                1.0,
                Point::new(b, 0.0, -a / 2.0),
                Point::new(0.0, 0.0, -a / 2.0),
            );
            assert!(
                (actual - value).norm() < 5e-8,
                "{a}, {b}: {actual} vs {value}"
            );
            assert!(
                (gradient.x - radial).norm() < 5e-8,
                "{a}, {b}: {} vs {radial}",
                gradient.x
            );
        }
    }
}
