// Written for solidcorex. Apache-2.0.
//! `Curve::one_run` and `Curve::one_touch` (research 88, curve port slice 19, the pin's WR-647
//! `conic_parts` and `touch_is_alone`) on curves whose contacts are known in closed form, and `Curve::meetings`
//! proving a touch it used to only find. The pin's certificates have no unit tests of their
//! own; these are new.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic
)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Line, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn line(a: Point3, b: Point3) -> Curve {
    Curve::Line(Line::new(a, b - a).unwrap())
}

/// The unit circle about the origin in the xy plane.
fn circle() -> Curve {
    Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap())
}

fn p(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

#[test]
fn a_circle_bends_away_from_its_tangent_line() {
    // y = 1 touches the top: across it the circle's offset is convex over any arc of less
    // than a half turn about the top, and not over a whole turn
    let top = line(p(-2.0, 1.0), p(2.0, 1.0));
    let c = circle();
    assert!(top.one_touch(&c, ext(FRAC_PI_4, 3.0 * FRAC_PI_4), 1e-6));
    assert!(top.one_touch(&c, ext(0.1, 3.0), 1e-6));
    assert!(!top.one_touch(&c, ext(0.0, TAU), 1e-6));
    // the line's offset from the circle's quadratic, x², turns at the touch
    assert!(!c.one_run(&top, ext(0.0, 1.0)));
}

#[test]
fn a_line_crossing_a_circle_moves_through_its_quadratic_once() {
    // a line at a small angle through the circle near (1, 0): G = x² + y² − 1 along it
    // grows all the way over its part outside the middle
    let l = line(p(0.5, -0.05), p(1.5, 0.05));
    let c = circle();
    assert!(c.one_run(&l, ext(0.0, 1.0)));
    // a chord through the middle: G falls, then grows
    let chord = line(p(-2.0, 0.0), p(2.0, 0.0));
    assert!(!c.one_run(&chord, ext(0.0, 1.0)));
    assert!(c.one_run(&chord, ext(0.6, 1.0)));
}

#[test]
fn two_lines_prove_nothing() {
    let a = line(p(0.0, 0.0), p(1.0, 0.0));
    let b = line(p(0.0, 0.1), p(1.0, 0.0));
    assert!(!a.one_run(&b, ext(0.0, 1.0)));
    assert!(!a.one_touch(&b, ext(0.0, 1.0), 1e-6));
    assert!(!a.one_run(&b, ext(1.0, 1.0)));
}

#[test]
fn a_line_touching_a_circle_is_proved_one_meeting() {
    let top = line(p(-2.0, 1.0), p(2.0, 1.0));
    let c = circle();
    for (x, xo, y, yo) in [
        (&c, ext(0.0, TAU), &top, ext(0.0, 1.0)),
        (&top, ext(0.0, 1.0), &c, ext(0.0, TAU)),
    ] {
        let m = x
            .meetings(xo, y, yo, 1e-6, &mut Budget::new(1 << 20), &Stop::new())
            .unwrap();
        assert!(m.proved, "{m:?}");
        assert_eq!(m.meets.len(), 1, "{m:?}");
        let Meeting::Point { t, .. } = m.meets[0] else {
            panic!("{m:?}")
        };
        let on_circle = if std::ptr::eq(x, &c) { t[0] } else { t[1] };
        assert!((on_circle - FRAC_PI_2).abs() < 1e-2, "{m:?}");
    }
}

#[test]
fn bad_ranges_prove_nothing() {
    let c = circle();
    let l = line(p(0.0, 0.0), p(1.0, 1.0));
    assert!(!c.one_run(&l, ext(0.0, 0.0)));
    if let Some(e) = Extent1d::new(0.0, f64::INFINITY) {
        assert!(!c.one_run(&l, e));
    }
}

/// The ellipse of half axes 2 (along x) and 1 about `(0, y)` in the xy plane.
fn ellipse_at(y: f64) -> Curve {
    let f = Frame::new(Point3::new(0.0, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    Curve::Ellipse(
        Ellipse::new(
            f,
            Length::from_mm(2.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    )
}

#[test]
fn two_ellipses_touching_are_one_touch() {
    // About the origin and about (0, 2): they touch at (0, 1), the second's bottom (3 pi / 2),
    // where G of the first, x² / 4 + y² − 1, is least along the second, zero, and convex.
    let (a, b) = (ellipse_at(0.0), ellipse_at(2.0));
    let bottom = 3.0 * FRAC_PI_2;
    assert!(!a.one_run(&b, ext(bottom - 0.3, bottom + 0.3)));
    assert!(a.one_touch(&b, ext(bottom - 0.3, bottom + 0.3), 1e-6));
    assert!(b.one_touch(&a, ext(FRAC_PI_2 - 0.3, FRAC_PI_2 + 0.3), 1e-6));
    // Not over a whole turn, and not for a reach not above zero.
    assert!(!a.one_touch(&b, ext(0.0, TAU), 1e-6));
    assert!(!a.one_touch(&b, ext(bottom - 0.3, bottom + 0.3), 0.0));
    // About (0, 1.5) the second crosses the first twice near its bottom: G dips to -0.75 at
    // (0, 0.5), below any small reach's bound, so the two crossings are not one touch.
    let c = ellipse_at(1.5);
    assert!(!a.one_touch(&c, ext(bottom - 0.8, bottom + 0.8), 1e-6));
    // The meetings prove the touch is their one meeting, at (0, 1).
    let m = a
        .meetings(
            ext(0.0, TAU),
            &b,
            ext(0.0, TAU),
            1e-6,
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
        .unwrap();
    assert!(m.proved, "{m:?}");
    assert_eq!(m.meets.len(), 1, "{m:?}");
    let Meeting::Point { t, .. } = m.meets[0] else {
        panic!("{m:?}")
    };
    assert!(a.point(t[0]).distance(p(0.0, 1.0)) < 1e-6, "{m:?}");
}

/// The reach of the tests below, and the width of their curves' features in reaches: small
/// enough for all of a curve to be one place of the search.
const R: f64 = 1e-5;
const WIDTHS: [f64; 3] = [10.0, 30.0, 100.0];

/// A curve in the xy plane, its points `(k w, h)` in reaches moved up by `up`.
fn nurbs(knots: &[f64], w: f64, up: f64, points: &[(f64, f64)]) -> Curve {
    let points = points
        .iter()
        .map(|&(k, h)| [k * w * R, up + h * R, 0.0])
        .collect();
    let knots = KnotVector::new(2, knots.to_vec()).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// Two parabola bowls with a corner between them `peak` reaches high, their lowest points at
/// `-w` and `w`, at height nought.
fn bowls(w: f64, up: f64, peak: f64) -> Curve {
    nurbs(
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        w,
        up,
        &[
            (-2.0, peak),
            (-1.0, -peak),
            (0.0, peak),
            (1.0, -peak),
            (2.0, peak),
        ],
    )
}

/// `a`'s meetings with `b` found from either: how many, and whether proved.
fn both_ways(a: &Curve, ao: Extent1d, b: &Curve, bo: Extent1d) -> [(usize, bool); 2] {
    [(a, ao, b, bo), (b, bo, a, ao)].map(|(x, xo, y, yo)| {
        let m = x
            .meetings(xo, y, yo, R, &mut Budget::new(1 << 20), &Stop::new())
            .unwrap();
        (m.meets.len(), m.proved)
    })
}

#[test]
fn two_bowls_with_a_corner_between_them_are_not_one_touch() {
    // Row PF8438: each bowl touches the line, or the circle's top, and between them the curve
    // rises to twice the reach. Its second derivative has one sign in each span, and at the
    // knot between them the slope goes back from rising to falling.
    let axis = line(p(-1.0, 0.0), p(1.0, 0.0));
    let c = circle();
    for w in WIDTHS {
        let b = bowls(w, 0.0, 2.0);
        assert!(!axis.one_touch(&b, ext(0.0, 2.0), R), "{w}");
        assert!(axis.one_touch(&b, ext(0.0, 1.0), R), "{w}");
        for (count, proved) in both_ways(&b, ext(0.0, 2.0), &axis, ext(0.0, 1.0)) {
            assert!(count == 2 || !proved, "{w}: {count} {proved}");
        }
        let on_top = bowls(w, 1.0, 2.0);
        assert!(!c.one_touch(&on_top, ext(0.0, 2.0), R), "{w}");
        assert!(c.one_touch(&on_top, ext(0.0, 1.0), R), "{w}");
        for (count, proved) in both_ways(&on_top, ext(0.0, 2.0), &c, ext(0.0, TAU)) {
            assert!(count == 2 || !proved, "{w}: {count} {proved}");
        }
    }
}

#[test]
fn a_corner_that_leaves_one_run_is_still_one_touch() {
    let axis = line(p(-1.0, 0.0), p(1.0, 0.0));
    let c = circle();
    for w in WIDTHS {
        // a peak half the reach high: the curve is within the reach all the way between
        assert!(axis.one_touch(&bowls(w, 0.0, 0.5), ext(0.0, 2.0), R), "{w}");
        assert!(c.one_touch(&bowls(w, 1.0, 0.5), ext(0.0, 2.0), R), "{w}");
        // a corner on the line, the curve falling to it and rising from it
        let vee = nurbs(
            &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
            w,
            0.0,
            &[(-2.0, 6.0), (-1.0, 2.0), (0.0, 0.0), (1.0, 2.0), (2.0, 6.0)],
        );
        assert!(axis.one_touch(&vee, ext(0.0, 2.0), R), "{w}");
        assert_eq!(
            both_ways(&vee, ext(0.0, 2.0), &axis, ext(0.0, 1.0)),
            [(1, true); 2],
            "{w}"
        );
    }
}

#[test]
fn a_bowl_that_dips_through_the_line_is_not_one_touch() {
    // y = 3 ((x / w)² − 1) reaches, x from -2 w to 2 w: it crosses y = 0 at -w and w, and is
    // three reaches below it between them. One sign of its second derivative, two meetings.
    let axis = line(p(-1.0, 0.0), p(1.0, 0.0));
    for w in WIDTHS {
        let b = nurbs(
            &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            w,
            0.0,
            &[(-2.0, 9.0), (0.0, -15.0), (2.0, 9.0)],
        );
        assert!(!axis.one_touch(&b, ext(0.0, 1.0), R), "{w}");
        // from its lowest point on, and from beside it, it crosses once
        assert!(axis.one_touch(&b, ext(0.5, 1.0), R), "{w}");
        assert!(axis.one_touch(&b, ext(0.4, 1.0), R), "{w}");
        for (count, proved) in both_ways(&b, ext(0.0, 1.0), &axis, ext(0.0, 1.0)) {
            assert!(count == 2 || !proved, "{w}: {count} {proved}");
        }
    }
}

#[test]
fn a_nurbs_circle_touched_at_a_joint_of_its_arcs_keeps_its_proof() {
    // The unit circle turned by `turn`, as four quarter arcs, the second four times as long in
    // its parameter as the first: its slope jumps in length at each joint and keeps its
    // direction. The line, and a circle of radius 2 from outside or inside, touch it at the
    // joint at parameter 1.
    let h = std::f64::consts::FRAC_1_SQRT_2;
    for turn in [0.0, 0.3, 1.1, 2.5] {
        let (sin, cos) = f64::sin_cos(turn);
        let at = |x: f64, y: f64| [x * cos - y * sin, x * sin + y * cos, 0.0];
        let points = vec![
            at(1.0, 0.0),
            at(1.0, 1.0),
            at(0.0, 1.0),
            at(-1.0, 1.0),
            at(-1.0, 0.0),
            at(-1.0, -1.0),
            at(0.0, -1.0),
            at(1.0, -1.0),
            at(1.0, 0.0),
        ];
        let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 5.0, 5.0, 6.0, 6.0, 7.0, 7.0, 7.0];
        let weights = vec![1.0, h, 1.0, h, 1.0, h, 1.0, h, 1.0];
        let c = Curve::Nurbs(Arc::new(
            NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights)).unwrap(),
        ));
        let to = |[x, y, _]: [f64; 3]| p(x, y);
        let tangent = line(to(at(-1.0, 1.0)), to(at(1.0, 1.0)));
        let big = |y: f64| {
            let f = Frame::new(to(at(0.0, y)), Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap())
        };
        for reach in [1e-6, R] {
            assert!(
                tangent.one_touch(&c, ext(0.8, 1.8), reach),
                "{turn} {reach}"
            );
            assert!(
                big(3.0).one_touch(&c, ext(0.98, 1.08), reach),
                "{turn} {reach}"
            );
            assert!(
                big(-1.0).one_touch(&c, ext(0.98, 1.08), reach),
                "{turn} {reach}"
            );
        }
        assert_eq!(
            both_ways(&c, ext(0.0, 7.0), &tangent, ext(0.0, 1.0)),
            [(1, true); 2],
            "{turn}"
        );
    }
}
