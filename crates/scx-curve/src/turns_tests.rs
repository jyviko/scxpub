// Written for solidcorex. Apache-2.0.
//! [`turns_round`] on rings whose turns are drawn into them.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::turns_round;
use crate::conic::{Circle, Ellipse};
use crate::curve::Curve;
use crate::error::CurveError;
use crate::line::Line;

const TAU: f64 = core::f64::consts::TAU;

type Ring<'a> = Vec<(&'a Curve, Extent1d, Sense)>;

fn ivl(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The circle of radius 2 square to z, 8 up, centred at `x`.
fn round(x: f64) -> Curve {
    let f = Frame::new(
        Point3::new(x, 0.0, 8.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Curve::Circle(Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap())
}

fn turns(ring: &Ring<'_>) -> Option<i32> {
    let up: UnitVec3 = Vec3::new(0.0, 0.0, 1.0).normalized().unwrap();
    turns_round(
        ring,
        Point3::ORIGIN,
        up,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// `ring` run the other way.
fn back<'a>(ring: &Ring<'a>) -> Ring<'a> {
    ring.iter()
        .rev()
        .map(|&(c, over, s)| (c, over, s.reversed()))
        .collect()
}

/// Whole or in arcs, as the circle or as the rational curve of it, a ring round the axis goes
/// round once, one beside it not at all, and two turns before it closes are two. Run the other
/// way the number changes its sign.
#[test]
fn a_ring_is_counted_whole_however_it_is_cut() {
    for (x, want) in [(0.0, 1), (1.9, 1), (2.1, 0), (50.0, 0)] {
        let c = round(x);
        for arcs in [1, 2, 7] {
            let step = TAU / f64::from(arcs);
            let over: Vec<Extent1d> = (0..arcs)
                .map(|i| ivl(1.0 + step * f64::from(i), 1.0 + step * f64::from(i + 1)))
                .collect();
            let written: Vec<Curve> = over
                .iter()
                .map(|&o| Curve::Nurbs(Arc::new(c.nurbs_over(o).unwrap())))
                .collect();
            let exact: Ring<'_> = over.iter().map(|&o| (&c, o, Sense::Forward)).collect();
            let splines: Ring<'_> = written
                .iter()
                .map(|w| {
                    let Curve::Nurbs(n) = w else { unreachable!() };
                    let d = n.domain();
                    (w, ivl(d.min(), d.max()), Sense::Forward)
                })
                .collect();
            for ring in [exact, splines] {
                assert_eq!(turns(&ring), Some(want), "{x} {arcs}");
                assert_eq!(turns(&back(&ring)), Some(-want), "{x} {arcs}");
            }
        }
    }
    let c = round(0.0);
    let half = TAU / 2.0;
    let twice: Ring<'_> = (0..4)
        .map(|i| {
            let t = half * f64::from(i);
            (&c, ivl(t, t + half), Sense::Forward)
        })
        .collect();
    assert_eq!(turns(&twice), Some(2));
}

/// There and back along one half goes round nothing, and so does a half with its chord beside the
/// axis. A chord through the axis, a circle through it, and nothing at all have no number.
#[test]
fn a_ring_that_meets_the_axis_has_no_number() {
    let c = round(0.0);
    let half = ivl(0.0, TAU / 2.0);
    let there_and_back = vec![(&c, half, Sense::Forward), (&c, half, Sense::Reversed)];
    assert_eq!(turns(&there_and_back), Some(0));
    let chord = |y: f64| {
        let (a, b) = (Point3::new(-2.0, y, 8.0), Point3::new(2.0, y, 8.0));
        Curve::Line(Line::new(a, b - a).unwrap())
    };
    let (beside, through) = (chord(1e-3), chord(0.0));
    let closed = |l| -> Ring<'_> {
        vec![
            (&c, half, Sense::Forward),
            (l, ivl(0.0, 1.0), Sense::Forward),
        ]
    };
    // The ends are 1e-3 apart: the ring is closed straight across.
    assert_eq!(turns(&closed(&beside)), Some(0));
    assert_eq!(turns(&closed(&through)), None);
    let met = round(2.0);
    assert_eq!(
        turns(&vec![(&met, ivl(1.0, 1.0 + TAU), Sense::Forward)]),
        None
    );
    assert_eq!(turns(&Vec::new()), None);
}

#[test]
fn a_ring_is_charged_and_stopped() {
    let c = round(0.0);
    let ring = [(&c, ivl(0.0, TAU), Sense::Forward)];
    let up = Vec3::new(0.0, 0.0, 1.0).normalized().unwrap();
    let read =
        |budget: &mut Budget, stop: &Stop| turns_round(&ring, Point3::ORIGIN, up, budget, stop);
    let mut all = Budget::unlimited();
    assert_eq!(read(&mut all, &Stop::new()), Ok(Some(1)));
    for limit in [0, 1, all.used() - 1] {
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

/// `[2^54, 2^54 + 4]` holds quarter turns whose numbers are past `2^53`, where a number and the
/// next one are the same `f64`: a count stepped by one never got to the last. It has no number of
/// turns, run either way or mirrored, on a circle or an ellipse, alone or in a ring that has one.
/// A ring a million turns out, where the quarters are told apart, keeps its number.
#[test]
fn a_range_too_far_out_for_its_quarter_turns_has_no_number() {
    let c = round(0.0);
    let Curve::Circle(circle) = &c else {
        unreachable!()
    };
    let e = Curve::Ellipse(
        Ellipse::new(
            *circle.frame(),
            Length::from_mm(3.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let far = fmath::powi(2.0, 54);
    for curve in [&c, &e] {
        for over in [ivl(far, far + 4.0), ivl(-far - 4.0, -far)] {
            assert_eq!(curve.hull_breaks(over.min(), over.max()), None);
            for sense in [Sense::Forward, Sense::Reversed] {
                assert_eq!(turns(&vec![(curve, over, sense)]), None);
                let whole = (curve, ivl(0.0, TAU), Sense::Forward);
                assert_eq!(turns(&vec![whole, (curve, over, sense)]), None);
            }
        }
        for from in [TAU * 1e6, -TAU * 1e6] {
            let ring = vec![(curve, ivl(from, from + TAU), Sense::Forward)];
            assert_eq!(turns(&ring), Some(1));
            assert_eq!(turns(&back(&ring)), Some(-1));
        }
    }
}

/// The breaks of a circle rise, the ends first and last, with no piece longer than 1.75 (so each
/// has a corner), wherever its range lies; and past the furthest quarter there are none.
#[test]
fn a_circles_breaks_rise_and_leave_no_long_piece() {
    let c = round(0.0);
    let quarter = 0.25 * TAU;
    for power in 0..1024 {
        // A quarter turn's own parameter, and its neighbours either side, as the range's start.
        let at = fmath::powi(2.0, power) * quarter;
        for a in [at.next_down(), at, at.next_up()] {
            for (a, b) in [(a, a + 7.0), (-a - 7.0, -a)] {
                if a >= b {
                    // Seven is below half an ulp there.
                    continue;
                }
                let cuts = c.hull_breaks(a, b);
                if power >= 48 {
                    assert_eq!(cuts, None, "2^{power}");
                    continue;
                }
                let cuts = cuts.unwrap();
                assert_eq!((cuts[0], *cuts.last().unwrap()), (a, b));
                assert!(cuts.array_windows().all(|[x, y]| x < y && y - x <= 1.75));
            }
        }
    }
}
