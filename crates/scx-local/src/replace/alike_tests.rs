// Written for solidcorex. Apache-2.0.
//! [`faces_alike`] at points on an end of a net's domain: a point a rounding off its foot is
//! on the net and is read; a point that stands off the end is not.

use super::*;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

/// The flat net over `x` in `[x0, x0 + 1]` and `y` in `[0, 1]` at height `z`, facing up.
fn square(x0: f64, z: f64) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [x0, 0.0, z],
        [x0, 1.0, z],
        [x0 + 1.0, 0.0, z],
        [x0 + 1.0, 1.0, z],
    ];
    Surface::from(NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap())
}

fn alike(old: &Surface, new: &Surface, points: [Point3; 4]) -> Option<bool> {
    let zone = Resolution::DEFAULT.zone();
    faces_alike(
        old,
        new,
        points,
        zone,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A face that fills its net has its vertices on the ends of the net's domain, and a vertex
/// is stored a rounding off the net's own value there, in any direction. Here each corner
/// stands 1e-13 off its net, in the net's plane and outward. The net 0.67 below faces the same
/// way, so the corners say so.
#[test]
fn a_corner_a_rounding_off_its_net_is_read() {
    let (old, new) = (square(0.0, 0.0), square(0.0, -0.67));
    let h = 1.0e-13;
    let corners = [
        Point3::new(-h, -h, 0.0),
        Point3::new(1.0 + h, -h, 0.0),
        Point3::new(1.0 + h, 1.0 + h, 0.0),
        Point3::new(-h, 1.0 + h, 0.0),
    ];
    assert_eq!(alike(&old, &new, corners), Some(true));
    let (turned, _) = new.reversed(ParamAxis::U);
    assert_eq!(alike(&old, &turned, corners), Some(false));
}

/// Past the zone the rule holds as it did: a new net that ends short of the face has every
/// corner's foot on the end of its domain, 5.41 or more to the side, and that end's normal says
/// nothing of the corner's side.
#[test]
fn a_corner_that_stands_off_the_end_of_the_new_net_is_not_read() {
    let (old, new) = (square(0.0, 0.0), square(6.41, -0.67));
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    assert_eq!(alike(&old, &new, corners), None);
}
