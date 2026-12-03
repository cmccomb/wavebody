use nalgebra::Vector3;
use wavebody::{InvalidTriangle, Point, Triangle};

use crate::mesh::map_to_ellipsoid;

pub fn half_ellipsoid(
    semiaxes: [f64; 3],
    yaw: f64,
    cells: u32,
) -> Result<Vec<Triangle>, InvalidTriangle> {
    let (x, y, z) = (Vector3::x(), Vector3::y(), Vector3::z());
    // The tangents are right-handed about the outward face normal.
    let sides = [
        (-z, y, x, cells),
        (x, y, z, cells / 2),
        (-x, -y, z, cells / 2),
        (y, -x, z, cells / 2),
        (-y, x, z, cells / 2),
    ];
    let mut faces = Vec::new();
    let step = 2.0 / f64::from(cells);
    for (normal, u, v, rows) in sides {
        let project = |i: f64, j: f64| {
            Point::from((normal + (i * step - 1.0) * u + (j * step - 1.0) * v).normalize())
        };
        for i in 0..cells {
            for j in 0..rows {
                let (i, j) = (f64::from(i), f64::from(j));
                let a = project(i, j);
                let b = project(i + 1.0, j);
                let c = project(i + 1.0, j + 1.0);
                let d = project(i, j + 1.0);
                // A center fan avoids introducing a preferred diagonal.
                let center = project(i + 0.5, j + 0.5);
                faces.extend([
                    [a, b, center],
                    [b, c, center],
                    [c, d, center],
                    [d, a, center],
                ]);
            }
        }
    }
    map_to_ellipsoid(faces, semiaxes, yaw)
}
