// Written for solidcorex. Apache-2.0.
//! [`faces_alike`] at points on an end of a net's domain: a point a rounding off its foot is
//! on the net and is read; a point that stands off the end is not; one where the net closes at
//! an angle, or where the new net ends on it, does not decide against the others.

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

fn alike(old: &Surface, new: &Surface, points: impl IntoIterator<Item = Point3>) -> Option<bool> {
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

/// The wall over the `x, z` polyline `profile`, from `y` 0 to 1, a line of the net to each leg.
fn wall(profile: &[[f64; 2]]) -> Surface {
    let last = profile.len() - 1;
    let mut along = vec![0.0];
    along.extend((0..=last).map(|i| i as f64));
    along.push(last as f64);
    let points = profile
        .iter()
        .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
        .collect();
    let net = Net::new(profile.len(), 2, points).unwrap();
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Surface::from(NurbsSurface::new(KnotVector::new(1, along).unwrap(), across, net, None).unwrap())
}

/// The new net runs 0.67 under the face, on past it, and its margin turns back over itself to
/// end 5e-6 beside the face's right corners: on them, within the zone. That end faces down; the
/// part under the face faces up as the face does, and the left corners say so.
#[test]
fn a_margin_folded_back_to_a_corner_does_not_decide() {
    let old = square(0.0, 0.0);
    let new = wall(&[[0.0, -0.67], [1.0, -0.67], [1.3, -0.3], [1.0 + 5e-6, 0.0]]);
    let corners = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    let corners = corners.map(|[x, y]| Point3::new(x, y, 0.0));
    assert_eq!(alike(&old, &new, corners), Some(true));
    let (turned, _) = new.reversed(ParamAxis::U);
    assert_eq!(alike(&old, &turned, corners), Some(false));
}

/// A drop: its wall closes on its tip at an angle, so a vertex there has two normals, and the
/// nearest of the old wall's two ends need not go with the nearest of the new wall's. The far
/// side's middle tells.
#[test]
fn the_tip_of_a_drop_does_not_decide() {
    let drop = [[0.0, 0.0], [10.0, -2.0], [10.0, 2.0], [0.0, 0.0]];
    let old = wall(&drop);
    // each side moved out by 1: the lower down, the upper up, the end to the right
    let s = 1.0 / 26f64.sqrt();
    let (nx, nz) = (-s, 5.0 * s);
    let new = wall(&[[nx, -nz], [11.0, -2.2 - nz], [11.0, 2.2 + nz], [nx, nz]]);
    let h = 1.0e-13;
    for side in [-h, h] {
        let points = [Point3::new(0.0, 0.0, side), Point3::new(10.0, 1.0, 0.0)];
        assert_eq!(alike(&old, &new, points), Some(true), "{side}");
        let (turned, _) = new.reversed(ParamAxis::U);
        assert_eq!(alike(&old, &turned, points), Some(false), "{side}");
    }
}

/// The square's four corners, then its edges' middles, as a face `w` wide gives them
/// ([`side_points`]).
fn rim(w: f64) -> [Point3; 8] {
    let h = 0.5 * w;
    [
        [0.0, 0.0],
        [w, 0.0],
        [w, 1.0],
        [0.0, 1.0],
        [h, 0.0],
        [w, 0.5],
        [h, 1.0],
        [0.0, 0.5],
    ]
    .map(|[x, y]| Point3::new(x, y, 0.0))
}

/// Both margins of the new net fold back to the face's edges, `off` outside them, on them, or just
/// inside (the foot is then short of the tip). Every
/// corner and end's middle is then at a tip that faces down, while the part under the face faces
/// up. On a face 1 wide nothing else is told, and there is no answer; on one 4 wide the long
/// edges' middles have their feet on the part below, and those say up. Either way round, and with `u` or
/// the profile reversed.
#[test]
fn margins_folded_back_at_both_ends_never_turn_a_face() {
    let flat = |w: f64| wall(&[[0.0, 0.0], [w, 0.0]]);
    for off in [5e-6, 1e-13, 0.0, -5e-6] {
        for (w, says) in [(1.0, None), (4.0, Some(true))] {
            let profile = [
                [-off, 0.0],
                [-0.3, -0.3],
                [0.0, -0.67],
                [w, -0.67],
                [w + 0.3, -0.3],
                [w + off, 0.0],
            ];
            let old = flat(w);
            let new = wall(&profile);
            let (turned, _) = new.reversed(ParamAxis::U);
            // the same place mirrored in x = w / 2: the profile run the other way faces down
            let mirrored = wall(&profile.map(|[x, z]| [w - x, z]));
            let mut back = rim(w);
            back.reverse();
            for points in [rim(w), back] {
                let what = format!("{off} {w}");
                assert_eq!(alike(&old, &new, points), says, "{what}");
                let against = says.map(|s: bool| !s);
                assert_eq!(alike(&old, &turned, points), against, "{what} turned");
                assert_eq!(alike(&old, &mirrored, points), against, "{what} mirrored");
            }
        }
    }
}

/// A new net through the whole of the face's rim, sagging 0.2 between its ends, ends on every
/// corner: the place inside tells its side.
#[test]
fn a_net_hung_from_the_face_s_own_rim_is_read_inside() {
    let old = square(0.0, 0.0);
    let new = wall(&[[0.0, 0.0], [0.5, -0.2], [1.0, 0.0]]);
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let corners = corners.map(|[x, y]| Point3::new(x, y, 0.0));
    let (turned, _) = new.reversed(ParamAxis::U);
    // at the crease of the two legs the foot is on one of them, and both face up
    assert_eq!(alike(&old, &new, corners), Some(true));
    assert_eq!(alike(&old, &turned, corners), Some(false));
}
