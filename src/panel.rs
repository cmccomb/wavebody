use std::f64::consts::PI;
use std::fmt;

use crate::{Point, Vector};

/// An oriented flat panel with a constant source strength.
#[derive(Debug, Clone, Copy)]
pub struct Triangle {
    vertices: [Point; 3],
    centroid: Point,
    normal: Vector,
    area: f64,
    edges: [Edge; 3],
}

#[derive(Debug, Clone, Copy)]
struct Edge {
    length: f64,
    outward: Vector,
}

/// The vertices must be finite and span a nonzero area.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct InvalidTriangle;

impl fmt::Display for InvalidTriangle {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("triangle must have finite vertices and nonzero finite area")
    }
}

impl std::error::Error for InvalidTriangle {}

impl Triangle {
    /// Construct a triangle from vertices ordered counterclockwise as viewed
    /// from the fluid, so the right-hand normal points out of the body.
    pub fn new(vertices: [Point; 3]) -> Result<Self, InvalidTriangle> {
        let [a, b, c] = vertices;
        let area_vector = (b - a).cross(&(c - a));
        let double_area = area_vector.norm();
        if !double_area.is_finite() || double_area <= 0.0 {
            return Err(InvalidTriangle);
        }

        let normal = area_vector / double_area;
        let edges = std::array::from_fn(|i| {
            let edge = vertices[(i + 1) % 3] - vertices[i];
            let length = edge.norm();
            Edge {
                length,
                outward: (edge / length).cross(&normal),
            }
        });
        Ok(Self {
            vertices,
            centroid: a + ((b - a) + (c - a)) / 3.0,
            normal,
            area: 0.5 * double_area,
            edges,
        })
    }

    pub fn vertices(&self) -> &[Point; 3] {
        &self.vertices
    }

    pub fn centroid(&self) -> Point {
        self.centroid
    }

    pub fn normal(&self) -> Vector {
        self.normal
    }

    pub fn area(&self) -> f64 {
        self.area
    }

    /// Integrate G = -1/(4 pi r) and its field-point gradient over this panel.
    /// At self collocation the gradient is the principal value. The solver
    /// adds the fluid-side jump when assembling the normal derivative.
    pub(crate) fn rankine(&self, field: Point, self_panel: bool) -> (f64, Vector) {
        let offsets = self.vertices.map(|v| field - v);
        let radii = offsets.map(|r| r.norm());
        let height = if self_panel {
            0.0
        } else {
            self.normal.dot(&offsets[0])
        };
        let [a, b, c] = offsets;
        let [ra, rb, rc] = radii;

        // Signed solid angle from van Oosterom and Strackee. The explicit
        // height factor avoids cancellation in the scalar triple product.
        let denominator = ra * rb * rc + a.dot(&b) * rc + b.dot(&c) * ra + c.dot(&a) * rb;
        let angle = if height == 0.0 {
            0.0
        } else {
            2.0 * (2.0 * self.area * height).atan2(denominator)
        };

        // The surface divergence theorem gives the potential as a sum of
        // edge integrals minus the normal distance times the solid angle.
        let mut integral = -height * angle;
        let mut gradient = self.normal * angle;
        for (i, edge) in self.edges.iter().enumerate() {
            let next = (i + 1) % 3;
            let line_integral = 2.0 * (edge.length / (radii[i] + radii[next])).atanh();
            integral -= edge.outward.dot(&offsets[i]) * line_integral;
            gradient += edge.outward * line_integral;
        }
        (-integral / (4.0 * PI), gradient / (4.0 * PI))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integrates_the_singular_self_potential() {
        let h = 3.0_f64.sqrt();
        let panel = Triangle::new([
            Point::new(-h, -1.0, 0.0),
            Point::new(h, -1.0, 0.0),
            Point::new(0.0, 2.0, 0.0),
        ])
        .unwrap();
        let (potential, gradient) = panel.rankine(panel.centroid(), true);
        let exact = -6.0 * h.asinh() / (4.0 * PI);
        assert!((potential - exact).abs() < 1e-14);
        assert!(gradient.norm() < 1e-14);
    }

    #[test]
    fn gradient_matches_finite_differences_on_both_sides() {
        let panel = Triangle::new([
            Point::origin(),
            Point::new(2.0, 0.0, 0.0),
            Point::new(0.0, 1.0, 0.0),
        ])
        .unwrap();
        for z in [-0.4, 0.4] {
            let field = Point::new(0.5, 0.3, z);
            let (_, gradient) = panel.rankine(field, false);
            for axis in 0..3 {
                let mut offset = Vector::zeros();
                offset[axis] = 1e-6;
                let plus = panel.rankine(field + offset, false).0;
                let minus = panel.rankine(field - offset, false).0;
                assert!(((plus - minus) / 2e-6 - gradient[axis]).abs() < 1e-9);
            }
        }
    }
}
