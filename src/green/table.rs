use std::sync::OnceLock;

use nalgebra::Vector3;

use super::{C, angular_integrals, evaluate_wave_term};
use crate::Point;

const DEPTHS: usize = 129;
const DISTANCES: usize = 257;
const MIN_DEPTH: f64 = 0.002;
const MAX_DEPTH: f64 = 16.0;
const MAX_DISTANCE: f64 = 8.0;

// The logarithmic depth and quadratic distance grids resolve interactions
// near the free surface and near the vertical axis.
struct WaveTable {
    depth_step: f64,
    values: Vec<[C; 2]>,
}

impl WaveTable {
    fn new() -> Self {
        let depth_step = (MAX_DEPTH / MIN_DEPTH).ln() / (DEPTHS - 1) as f64;
        let mut values = Vec::with_capacity(DEPTHS * DISTANCES);
        for i in 0..DEPTHS {
            let a = MIN_DEPTH * (i as f64 * depth_step).exp();
            for j in 0..DISTANCES {
                let distance = j as f64 / (DISTANCES - 1) as f64;
                let b = MAX_DISTANCE * distance * distance;
                let (value, radial) = angular_integrals(a, b);
                values.push([value, radial]);
            }
        }
        Self { depth_step, values }
    }

    fn interpolate(&self, a: f64, b: f64) -> (C, C) {
        let u = (a / MIN_DEPTH).ln() / self.depth_step;
        let v = (b / MAX_DISTANCE).sqrt() * (DISTANCES - 1) as f64;
        let (i, depth_weights) = cubic_stencil(u, DEPTHS);
        let (j, distance_weights) = cubic_stencil(v, DISTANCES);

        let mut value = C::ZERO;
        let mut radial = C::ZERO;
        for (row, weight) in depth_weights.into_iter().enumerate() {
            let start = (i + row) * DISTANCES + j;
            for (entry, horizontal_weight) in
                self.values[start..start + 4].iter().zip(distance_weights)
            {
                let weight = weight * horizontal_weight;
                value += entry[0] * weight;
                radial += entry[1] * weight;
            }
        }
        (value, radial)
    }
}

fn cubic_stencil(coordinate: f64, count: usize) -> (usize, [f64; 4]) {
    let start = (coordinate as usize).saturating_sub(1).min(count - 4);
    let t0 = coordinate - start as f64;
    let t1 = t0 - 1.0;
    let t2 = t0 - 2.0;
    let t3 = t0 - 3.0;
    (
        start,
        [
            -t1 * t2 * t3 / 6.0,
            t0 * t2 * t3 / 2.0,
            -t0 * t1 * t3 / 2.0,
            t0 * t1 * t2 / 6.0,
        ],
    )
}

pub(crate) fn tabulated_wave_term(k: f64, field: Point, source: Point) -> (C, Vector3<C>) {
    static TABLE: OnceLock<WaveTable> = OnceLock::new();
    evaluate_wave_term(k, field, source, |a, b| {
        // Direct quadrature resolves the shallow near-axis corner and
        // interactions outside the tabulated range. The analytically
        // extracted logarithm remains exact on both paths.
        if (MIN_DEPTH..=MAX_DEPTH).contains(&a) && b <= MAX_DISTANCE && (a >= 0.08 || b >= 0.12) {
            TABLE.get_or_init(WaveTable::new).interpolate(a, b)
        } else {
            angular_integrals(a, b)
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::green::wave_term;

    #[test]
    fn interpolation_agrees_with_direct_quadrature_off_grid() {
        let depths = (0..31)
            .map(|i| MIN_DEPTH * (MAX_DEPTH / MIN_DEPTH).powf((i as f64 + 0.37) / 31.0))
            .chain([0.0019, 0.0021, 0.079, 0.081, 15.99, 16.001]);
        for a in depths {
            let distances = (0..53)
                .map(|j| MAX_DISTANCE * (j as f64 + 0.43) / 53.0)
                .chain([0.0, 0.119, 0.121, 0.14, 0.32, 7.999]);
            for b in distances {
                let field = Point::new(b, 0.0, -a / 2.0);
                let source = Point::new(0.0, 0.0, -a / 2.0);
                let (value, gradient) = tabulated_wave_term(1.0, field, source);
                let (reference, reference_gradient) = wave_term(1.0, field, source);
                let potential_error = (value - reference).norm();
                let gradient_error = (gradient - reference_gradient).norm();
                assert!(
                    potential_error < 2e-6,
                    "potential error {potential_error} at {a}, {b}"
                );
                assert!(
                    gradient_error < 2e-6,
                    "gradient error {gradient_error} at {a}, {b}"
                );
            }
        }
    }

    #[test]
    fn outside_the_table_uses_the_direct_kernel() {
        for (a, b) in [(0.001, 1.0), (0.03, 0.08), (17.0, 1.0), (0.5, 12.0)] {
            let source = Point::new(0.0, 0.0, -a / 2.0);
            let field = Point::new(b, 0.0, -a / 2.0);
            assert_eq!(
                tabulated_wave_term(1.0, field, source),
                wave_term(1.0, field, source)
            );
        }
    }
}
