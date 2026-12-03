use nalgebra::{Rotation3, Vector3};
use wavebody::{InvalidTriangle, Point, Triangle};

pub fn half_ellipsoid(
    semiaxes: [f64; 3],
    yaw: f64,
    refinements: usize,
) -> Result<Vec<Triangle>, InvalidTriangle> {
    let south = Point::new(0.0, 0.0, -1.0);
    let rim = [
        Point::new(1.0, 0.0, 0.0),
        Point::new(0.0, 1.0, 0.0),
        Point::new(-1.0, 0.0, 0.0),
        Point::new(0.0, -1.0, 0.0),
    ];
    let mut faces: Vec<_> = (0..4).map(|i| [south, rim[(i + 1) % 4], rim[i]]).collect();
    for _ in 0..refinements {
        faces = faces
            .into_iter()
            .flat_map(|[a, b, c]| {
                let midpoint = |u: Point, v: Point| Point::from((u.coords + v.coords).normalize());
                let ab = midpoint(a, b);
                let bc = midpoint(b, c);
                let ca = midpoint(c, a);
                [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
            })
            .collect();
    }

    map_to_ellipsoid(faces, semiaxes, yaw)
}

pub fn map_to_ellipsoid(
    faces: Vec<[Point; 3]>,
    semiaxes: [f64; 3],
    yaw: f64,
) -> Result<Vec<Triangle>, InvalidTriangle> {
    let semiaxes = Vector3::from(semiaxes);
    let rotation = Rotation3::from_axis_angle(&Vector3::z_axis(), yaw);
    faces
        .into_iter()
        .map(|face| {
            Triangle::new(
                face.map(|point| Point::from(rotation * point.coords.component_mul(&semiaxes))),
            )
        })
        .collect()
}
