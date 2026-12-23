// Written for solidcorex. Apache-2.0.
//! What makes two balls cross in a circle, wherever the pair stands, and what is clear of it.
#![allow(clippy::unwrap_used)]

use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Sphere;

use super::{Ring, on_edge};

const ZONE: f64 = 1e-5;

/// The ball of radius 5 at `(x, y, 0)`, its poles along x.
fn ball(x: f64, y: f64) -> Sphere {
    let at = Frame::new(
        Point3::new(x, y, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    Sphere::new(at, Length::from_mm(5.0), Sense::Forward).unwrap()
}

/// The circle of the pair `deep` in each other at height `y`, read at the reach a body out
/// there has, and that reach.
fn pair(deep: f64, y: f64) -> (Option<Ring>, f64) {
    let reach = ZONE + rounding_of_copies(y.abs() + 15.0).mm();
    (
        Ring::of(&ball(0.0, y), &ball(10.0 - deep, y), reach, ZONE),
        reach,
    )
}

/// Moving both balls a long way square to the line of their centres changes nothing: the pair's
/// depth is the same to the last digit. At 4e9 the reach itself is 2.4 zones.
#[test]
fn the_circle_does_not_depend_on_where_the_pair_stands() {
    for y in [0.0, 1e8, -1e8, 4e9] {
        for deep in [-1.0, -1e-6, 0.0, 1e-9, 9.9e-6, 0.999_999 * ZONE] {
            assert!(pair(deep, y).0.is_none(), "{deep:e} at {y:e}");
        }
        for deep in [ZONE, 1.01e-5, 2e-5, 1e-3, 1.0] {
            let (ring, reach) = pair(deep, y);
            let ring = ring.unwrap();
            // the two facing poles, a point of the circle, and one just past the reach of it
            let half = (deep * (20.0 - deep)).sqrt() / 2.0;
            let mid = 5.0 - 0.5 * deep;
            assert!(ring.clear_of(Point3::new(5.0, y, 0.0), reach));
            assert!(ring.clear_of(Point3::new(5.0 - deep, y, 0.0), reach));
            assert!(!ring.clear_of(Point3::new(mid, y, half), reach));
            assert!(!ring.clear_of(Point3::new(mid, y, half + 0.9 * reach), reach));
            assert!(ring.clear_of(Point3::new(mid, y, half + 1.1 * reach), reach));
        }
    }
}

/// A ball nearly inside another: the crescent is the thin part.
#[test]
fn a_thin_crescent_is_read_as_a_thin_lens_is() {
    let small = |x: f64| {
        let at = Frame::new(
            Point3::new(x, 1e8, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Sphere::new(at, Length::from_mm(3.0), Sense::Forward).unwrap()
    };
    let big = ball(0.0, 1e8);
    let ring = |out: f64| Ring::of(&big, &small(2.0 + out), 1.1e-5, ZONE).is_some();
    assert!(!ring(-1e-6) && !ring(0.0) && !ring(9.9e-6));
    assert!(ring(ZONE) && ring(1.1e-5) && ring(1.0));
}

/// Balls so large that their depth is lost in rounding: the pair's section may be taken as a circle,
/// but none is proved, so nothing is clear of it.
#[test]
fn a_circle_not_proved_real_excludes_nothing() {
    let huge = |x: f64| {
        let at = Frame::new(
            Point3::new(x, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Sphere::new(at, Length::from_mm(1e12), Sense::Forward).unwrap()
    };
    let (a, b) = (huge(0.0), huge(2e12));
    assert!(Ring::of(&a, &b, ZONE, ZONE).is_none());
}

/// A crossing at an edge's own vertex whose parameter comes out past the end is the end; one farther off
/// is no crossing of the edge. The parameter is read in the edge's own turn.
#[test]
fn a_crossing_at_an_end_is_kept() {
    let edge = Extent1d::new(1.0, 2.5).unwrap();
    let on = |t| on_edge(t, edge, 2e-6);
    let turn = core::f64::consts::TAU;
    assert_eq!(on(1.0 - 1e-12), Some(1.0));
    assert_eq!(on(2.5 + 1.9e-6), Some(2.5));
    assert_eq!(on(1.0 - 3e-6), None);
    assert_eq!(on(2.5 + 3e-6), None);
    assert_eq!(on(1.5), Some(1.5));
    assert!((on(1.5 - turn).unwrap() - 1.5).abs() < 1e-12);
    assert_eq!(on(2.5 + turn + 1e-9), Some(2.5));
}

/// The side of the circle on which a ball's surface runs into the other, against the distance of
/// a point a little to that side from the other's centre: a lens and a crescent, near the origin
/// and far from it, the circle run either way.
#[test]
fn the_left_of_the_circle_is_told_from_the_other_ball() {
    for y in [0.0, 1e4, 1e8] {
        for (d, r) in [
            (10.0 - ZONE, 5.0),
            (9.0, 5.0),
            (2.0 + ZONE, 3.0),
            (7.0, 3.0),
        ] {
            let at = *ball(d, y).frame();
            let (k, s) = (
                ball(0.0, y),
                Sphere::new(at, Length::from_mm(r), Sense::Forward).unwrap(),
            );
            let ring = Ring::of(&k, &s, 1.1e-5, ZONE).unwrap();
            let x = (d * d + 25.0 - r * r) / (2.0 * d);
            let h = ((5.0 - x) * (5.0 + x)).sqrt();
            // at the circle's top, seen from outside the ball: along +y the left is +x
            let p = Point3::new(x, y, h);
            let along = Vec3::new(0.0, 1.0, 0.0);
            let left = (p - k.frame().origin()).cross(along);
            // a step along the ball to its left, past the circle's plane
            let more = x + left.x.signum() * 1e-3;
            let gap = (more - d) * (more - d) + (25.0 - more * more) - r * r;
            assert_eq!(ring.left_is_in(p, along), Some(gap < 0.0), "{d} {r} {y:e}");
            assert_eq!(ring.left_is_in(p, along * -1.0), Some(gap >= 0.0));
        }
    }
}
