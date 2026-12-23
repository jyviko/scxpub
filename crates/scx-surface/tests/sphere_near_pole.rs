// Written for solidcorex. Apache-2.0.
//! A point a hair from a pole of a large sphere keeps its own latitude (solidcraft#32271, the
//! pin's #34655).
#![allow(clippy::unwrap_used)]

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Inversion, Sphere};

/// At radius 1e4, within `sqrt(r ulp(r))` = 1.35e-4 of a pole the height rounds to the radius,
/// so a latitude read from the height alone is the pole's. Read from the height and the
/// distance off the axis, the foot is the point itself to a few rounding errors of the radius.
#[test]
fn a_point_a_hair_from_a_pole_of_a_large_sphere_is_its_own_foot() {
    let r = 1e4;
    let sphere = Sphere::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap();
    for g in [2e-5, 1e-4, 2e-4, 1e-3] {
        for side in [1.0, -1.0] {
            // off the axis along (0.6, 0.8): no seam's longitude
            let p = Point3::new(0.6 * g, 0.8 * g, side * (r * r - g * g).sqrt());
            let Inversion::Inside(foot) = sphere.invert(p, None) else {
                unreachable!("g {g}, side {side}: every foot is inside the whole sphere");
            };
            assert!(foot.at.y > 0.0 && foot.at.y < 1.0, "g {g}, side {side}");
            let back = sphere.point(foot.at);
            assert!(
                back.distance(p) < 8.0 * f64::EPSILON * r,
                "g {g}, side {side}: {back:?} for {p:?}"
            );
        }
    }
}
