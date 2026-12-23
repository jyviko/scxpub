// Written for solidcorex. Apache-2.0.
//! [`Curve::heights_over`] against heights known in closed form.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::conic::Ellipse;
use crate::curve::Curve;
use crate::error::CurveError;
use crate::heights::HeightReach;

const TAU: f64 = core::f64::consts::TAU;

fn up() -> UnitVec3 {
    Vec3::new(0.0, 0.0, 1.0).normalized().unwrap()
}

fn ivl(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The outer bounds of the heights; the inner ones are within them, `tol` and rounding from them.
fn heights(c: &Curve, over: Extent1d, from: Point3, tol: f64) -> Ivl {
    let r = reach(c, over, from, tol);
    let slack = tol + 1e-14 + 1e-14 * from.z.abs().max(1.0) * 100.0;
    for i in [r.least, r.most] {
        assert!(i.lo <= i.hi && i.hi - i.lo <= slack, "{r:?}");
    }
    Ivl::new(r.least.lo, r.most.hi)
}

fn reach(c: &Curve, over: Extent1d, from: Point3, tol: f64) -> HeightReach {
    c.heights_over(
        over,
        from,
        up(),
        tol,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap()
}

/// `(2 cos t, 2 sin t, 8 + a cos t)`: the rim of a radius 2 cylinder cut by a plane.
fn slanted(a: f64) -> Curve {
    let s = a / 2.0;
    let long = fmath::hypot(1.0, s);
    let f = Frame::new(
        Point3::new(0.0, 0.0, 8.0),
        Vec3::new(-s, 0.0, 1.0),
        Vec3::new(1.0, 0.0, s),
    )
    .unwrap();
    let (x, y) = (Length::from_mm(2.0 * long), Length::from_mm(2.0));
    Curve::Ellipse(Ellipse::new(f, x, y, Sense::Forward).unwrap())
}

/// The heights of a rim that leans by `9e-6` are held and not overshot, as the ellipse and as
/// the rational curve of it, whole and by quarters.
#[test]
fn a_slightly_slanted_rim_is_held_as_an_ellipse_and_as_a_spline() {
    let (a, tol) = (9e-6, 1e-8);
    let rim = slanted(a);
    let from = Point3::new(0.0, 0.0, 8.0);
    for quarter in 0..5 {
        let over = if quarter == 4 {
            ivl(0.0, TAU)
        } else {
            let t = f64::from(quarter) * TAU / 4.0;
            ivl(t, t + TAU / 4.0)
        };
        let want = [[0.0, a], [-a, 0.0], [-a, 0.0], [0.0, a], [-a, a]][quarter as usize];
        let written = Curve::Nurbs(Arc::new(rim.nurbs_over(over).unwrap()));
        for (c, slack) in [(&rim, 1e-14), (&written, tol + 1e-14)] {
            let h = heights(c, over, from, tol);
            // The closed form's own rounding, a few ulps of 8.
            assert!(
                h.lo <= want[0] + 1e-14 && h.hi >= want[1] - 1e-14,
                "{h:?} {want:?}"
            );
            assert!(
                h.lo >= want[0] - slack && h.hi <= want[1] + slack,
                "{h:?} {want:?}"
            );
        }
    }
}

/// From a point `1e9` off along the axis the answer is wider by the rounding there and still
/// holds the heights: the flat rim at 8 is `8 + 1e9` up.
#[test]
fn a_far_origin_widens_the_answer_and_does_not_lose_the_heights() {
    let rim = slanted(0.0);
    let written = Curve::Nurbs(Arc::new(rim.nurbs_over(ivl(0.0, TAU)).unwrap()));
    for c in [rim, written] {
        let near = heights(&c, ivl(0.0, TAU), Point3::new(0.0, 0.0, 8.0), 1e-9);
        // Some hundred roundings of the height 8, where the hull's recurrence works.
        assert!(
            near.lo <= 0.0 && near.hi >= 0.0 && near.hi - near.lo < 1e-12,
            "{near:?}"
        );
        let h = heights(&c, ivl(0.0, TAU), Point3::new(0.0, 0.0, -1e9), 1e-9);
        assert!(h.lo <= 1e9 + 8.0 && h.hi >= 1e9 + 8.0, "{h:?}");
        assert!(h.hi > h.lo && h.hi - h.lo < 1e-5, "{h:?}");
    }
}

/// One rational quarter from -1 degree of a rim leaning by `a` reaches `a` at 0 and
/// `a cos 89` at its other end. Its control points reach `a cos 44 / cos 45`, a 58th of `a` past
/// that: a coarse reading holds the top between the two, a finer one closes on it, and what
/// the two allow together holds it too.
#[test]
fn the_top_is_held_from_both_sides() {
    let a = 0.4998e-5;
    let deg = TAU / 360.0;
    // One span, where `nurbs_over` cuts an ellipse at its quarters, so at the top.
    let point = |t: f64, w: f64| {
        let (c, s) = (fmath::cos(t * deg) / w, fmath::sin(t * deg) / w);
        [2.0 * c, 2.0 * s, 8.0 + a * c]
    };
    let w = fmath::cos(45.0 * deg);
    let written = Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![point(-1.0, 1.0), point(44.0, w), point(89.0, 1.0)],
            Some(vec![1.0, w, 1.0]),
        )
        .unwrap(),
    ));
    let from = Point3::new(0.0, 0.0, 8.0);
    let bottom = a * fmath::cos(89.0 * deg);
    let mut last: Option<HeightReach> = None;
    for tol in [1e-5, 1e-8, 1e-11, 1e-14] {
        let r = reach(&written, ivl(0.0, 1.0), from, tol);
        let holds = |r: HeightReach| {
            r.least.lo <= bottom + 1e-15
                && r.least.hi >= bottom - 1e-15
                && r.most.lo <= a + 1e-15
                && r.most.hi >= a - 1e-15
        };
        assert!(holds(r), "{tol}: {r:?}");
        // And some hundred roundings of the height 8.
        assert!(r.most.hi - r.most.lo <= tol + 1e-12, "{tol}: {r:?}");
        if let Some(l) = last {
            let both = l.also(r);
            assert!(holds(both) && both.most.hi <= r.most.hi && both.most.lo >= l.most.lo);
        } else {
            // Unread, the corner's height and the first end's are left.
            assert!(r.most.hi > a * 1.01 && r.most.lo < a * 0.9999, "{r:?}");
        }
        last = Some(r);
    }
}

/// `spans` quadratic arches of peak 11.142857 (546/49), as `AxialRange`'s own test has them.
fn arches(spans: usize) -> Curve {
    let mut knots = vec![0.0, 0.0, 0.0];
    for i in 1..spans {
        knots.push(i as f64);
        knots.push(i as f64);
    }
    knots.extend([spans as f64; 3]);
    let mut points = vec![[10.0, 0.0, 10.0]];
    for i in 0..spans {
        let end = if i % 2 == 0 { 10.5 } else { 10.0 };
        points.push([10.0, 0.0, 12.0]);
        points.push([10.0, 0.0, end]);
    }
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap(),
    ))
}

/// A long spline is charged piece by piece and stopped inside the reading, and its peak, inside
/// a piece, is held.
#[test]
fn a_long_spline_is_charged_and_stopped_inside() {
    let spans = 200usize;
    let (c, over) = (arches(spans), ivl(0.0, spans as f64));
    let h = heights(&c, over, Point3::ORIGIN, 1e-7);
    let peak = 546.0 / 49.0;
    assert!(h.lo <= 10.0 && h.lo > 10.0 - 1e-6, "{h:?}");
    assert!(
        h.hi >= peak - 1e-14 && h.hi <= peak + 1.0001e-7,
        "{h:?} {peak}"
    );
    let read = |budget: &mut Budget, stop: &Stop| {
        c.heights_over(over, Point3::ORIGIN, up(), 1e-7, budget, stop)
    };
    let mut all = Budget::unlimited();
    read(&mut all, &Stop::new()).unwrap();
    // Every cut and every piece at least.
    assert!(all.used() > 2 * spans as u64, "{}", all.used());
    // The knots in range, two at each of the inner ends of the spans, are charged first.
    let mut none = Budget::new(1);
    assert!(read(&mut none, &Stop::new()).is_err());
    assert!(none.used() >= 2 * (spans as u64 - 1), "{}", none.used());
    for limit in [1, spans as u64 + 50, all.used() - 1] {
        let e = read(&mut Budget::new(limit), &Stop::new());
        assert!(matches!(e, Err(CurveError::Exhausted(_))), "{limit}: {e:?}");
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        read(&mut Budget::unlimited(), &stop),
        Err(CurveError::Stopped)
    );
}

#[test]
fn a_tolerance_that_is_not_a_length_has_no_answer() {
    for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let h = slanted(0.0).heights_over(
            ivl(0.0, TAU),
            Point3::ORIGIN,
            up(),
            tol,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(h, Ok(None));
    }
}
