// Written for solidcorex. Apache-2.0.
//! Lofts that follow a centerline with NURBS pieces (`scx_make::loft::Centerline`), after
//! solidcore's spline centerlines (its `tests/loft_centerline.rs` and SolidCraft's `loft_centerline_tests.rs`): equal
//! circles square to the curve sweep the circle's area times the curve's length (Pappus: their
//! centres are on it), whatever curve in space it is, where it bends less sharply than they reach.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use std::sync::Arc;

use scx_brep::op::{Outcome, PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::loft::{
    Centerline, CenterlinePiece, LoftError, LoftRefusal, Section, loft_centerline,
    loft_centerline_sheet,
};
use scx_make::{FrameError, Made, MakeError, Path, Piece, Refusal};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath::asinh;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_planar::Segment;

type Lofted = Result<Made<scx_make::loft::LoftFaces>, MakeError>;

fn nurbs(
    degree: usize,
    knots: &[f64],
    points: &[[f64; 3]],
    weights: Option<Vec<f64>>,
) -> Arc<NurbsCurve<3>> {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    Arc::new(NurbsCurve::new(knots, points.to_vec(), weights).unwrap())
}

/// A curve of one span with these control points.
fn bezier(points: &[[f64; 3]]) -> Arc<NurbsCurve<3>> {
    let degree = points.len() - 1;
    let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
    nurbs(degree, &knots, points, None)
}

/// The quarter circle of radius 10 about z from (10, 0, 0), exact.
fn quarter() -> Arc<NurbsCurve<3>> {
    nurbs(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[10.0, 0.0, 0.0], [10.0, 10.0, 0.0], [0.0, 10.0, 0.0]],
        Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
    )
}

fn centerline(pieces: &[CenterlinePiece]) -> Result<Centerline, MakeError> {
    let res = Document::default().resolution();
    Centerline::new(pieces, res, &mut Budget::unlimited(), &Stop::new())
}

fn along(curve: &Arc<NurbsCurve<3>>) -> Centerline {
    centerline(&[CenterlinePiece::Nurbs(Arc::clone(curve))]).unwrap()
}

/// The circle of radius `r` about `at`, square to `along`.
fn circle(at: [f64; 3], along: Vec3, r: f64) -> Section {
    let z = along.normalized().unwrap().as_vec();
    let side = if z.x.abs() < 0.6 { Vec3::X } else { Vec3::Y };
    let x = (side - z * z.dot(side)).normalized().unwrap().as_vec();
    let frame = Frame::new(Point3::from_array(at), z, x).unwrap();
    let p = |x: f64| Point2::new(x, 0.0);
    let half = |a: f64| Segment::arc(p(0.0), p(a), p(-a), Sense::Forward);
    Section::new(frame, vec![half(r), half(-r)])
}

/// Circles of radius `r` square to `curve` at its ends.
fn at_ends(curve: &NurbsCurve<3>, r: f64) -> [Section; 2] {
    let d = curve.domain();
    [(d.min(), Approach::Above), (d.max(), Approach::Below)].map(|(t, side)| {
        let [p, v] = curve.derivs::<2>(t, side).unwrap();
        circle(p, Vec3::from_array(v), r)
    })
}

/// The length of `curve`, one span: Simpson's rule on its speed, 4000 steps.
fn length(curve: &NurbsCurve<3>) -> f64 {
    let speed = |i: u32| {
        let [_, v] = curve
            .derivs::<2>(
                f64::from(i) / 4000.0,
                if i < 4000 {
                    Approach::Above
                } else {
                    Approach::Below
                },
            )
            .unwrap();
        Vec3::from_array(v).length()
    };
    let inner: f64 = (1..4000)
        .map(|i| f64::from(2 + 2 * (i % 2)) * speed(i))
        .sum();
    (speed(0) + inner + speed(4000)) / 12000.0
}

fn solid(sections: &[Section], centerline: impl Into<Centerline>) -> Lofted {
    loft_centerline(
        sections,
        centerline,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

/// The volume of a solid the full check finds nothing wrong with.
fn volume(what: &str, b: &Brep) -> f64 {
    let full =
        scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(
        full.is_clean() && full.class == Class::Solid,
        "{what}: {full:?}"
    );
    let accuracy = scx_mass::RelAccuracy::new(1e-9).unwrap();
    scx_mass::volume(
        b,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn refusal(e: MakeError) -> LoftRefusal {
    match e {
        MakeError::Loft(LoftError::Refused(r)) => r,
        other => panic!("not a loft refusal: {other:?}"),
    }
}

/// The parabola `(20 t, 4 t (1 - t), 0)`, slope `0.2 - x / 50`, is
/// `50 (s sqrt(1 + s^2) + asinh s)` long, `s = 0.2`; a cubic whose curvature is zero at its middle
/// and turns over there; a cubic that leaves along z and arrives along x, 5 to the side.
#[test]
fn circles_square_to_a_spline_hold_their_area_times_its_length() {
    let parabola = bezier(&[[0.0; 3], [10.0, 2.0, 0.0], [20.0, 0.0, 0.0]]);
    let exact = 50.0 * (0.2 * 1.04f64.sqrt() + asinh(0.2));
    assert!((length(&parabola) - exact).abs() < 1e-10);
    let over = bezier(&[
        [0.0; 3],
        [10.0, 10.0, 0.0],
        [20.0, -10.0, 0.0],
        [30.0, 0.0, 0.0],
    ]);
    let space = bezier(&[
        [0.0; 3],
        [0.0, 0.0, 15.0],
        [5.0, 5.0, 20.0],
        [20.0, 5.0, 20.0],
    ]);
    for (what, curve, r) in [
        ("parabola", parabola, 1.0),
        ("over", over, 1.0),
        ("space", space, 0.75),
    ] {
        let sections = at_ends(&curve, r);
        let made = solid(&sections, along(&curve)).unwrap_or_else(|e| panic!("{what}: {e}"));
        let want = PI * r * r * length(&curve);
        let got = volume(what, &made.body);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{what}: {got}, want {want}"
        );
    }
}

/// A quarter circle of radius 10 given as a NURBS curve is followed as the arc is, a quarter of a
/// ring of radius 2: `pi 2^2 x 5 pi`. Between two lines 6 long, 12 more.
#[test]
fn an_arc_written_as_a_spline_is_followed_as_the_arc() {
    let arc = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: Vec3::Z.normalized().unwrap(),
        start: Point3::new(10.0, 0.0, 0.0),
        angle: FRAC_PI_2,
    };
    let line = |from: [f64; 3], to: [f64; 3]| Piece::Line {
        from: Point3::from_array(from),
        to: Point3::from_array(to),
    };
    let before = line([10.0, -6.0, 0.0], [10.0, 0.0, 0.0]);
    let after = line([0.0, 10.0, 0.0], [-6.0, 10.0, 0.0]);
    let res = Document::default().resolution();
    let spline = CenterlinePiece::Nurbs(quarter());
    for (run, spline, path) in [
        (0.0, vec![spline.clone()], vec![arc]),
        (
            6.0,
            vec![before.into(), spline, after.into()],
            vec![before, arc, after],
        ),
    ] {
        let sections = [
            circle([10.0, -run, 0.0], Vec3::Y, 2.0),
            circle([-run, 10.0, 0.0], -Vec3::X, 2.0),
        ];
        let want = PI * 4.0 * (5.0 * PI + 2.0 * run);
        let by_spline = solid(&sections, centerline(&spline).unwrap()).unwrap();
        let by_arc = solid(&sections, Path::new(&path, res).unwrap()).unwrap();
        for (what, made) in [("spline", by_spline), ("arc", by_arc)] {
            let got = volume(what, &made.body);
            assert!(
                (got - want).abs() < 1e-6 * want,
                "{what} {run}: {got}, want {want}"
            );
        }
    }
}

/// The open sheet's walls alone: the circle's length times the curve's. What it rests on is
/// said: the frame along a spline is sampled.
#[test]
fn a_sheet_along_a_spline_is_its_walls_and_owes_the_frame() {
    let curve = bezier(&[
        [0.0; 3],
        [0.0, 0.0, 15.0],
        [5.0, 5.0, 20.0],
        [20.0, 5.0, 20.0],
    ]);
    let mut held = PlainCx::new();
    let empty = Document::default();
    let mut cx = held.cx(&empty);
    let made = loft_centerline_sheet(&at_ends(&curve, 0.75), along(&curve), &mut cx).unwrap();
    let owes = WarningKind::Sampled {
        owed: Owed::SpineFrame,
    };
    assert!(made.warnings().iter().any(|w| w.kind == owes));
    let accuracy = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let got = scx_mass::area(
        &made.body,
        accuracy,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = 1.5 * PI * length(&curve);
    assert!((got - want).abs() < 1e-6 * want, "{got}, want {want}");
}

/// Solidcore's `a_non_g1_spline_centerline_names_its_knot_tangents` and
/// `a_degenerate_spline_centerline_names_its_stationary_span`, with a curve that stops for an
/// instant, one that ends short of the last section, one lying in a section's plane and pieces
/// that do not meet.
#[test]
fn a_spline_the_loft_cannot_follow_is_refused() {
    let square = |c: &Arc<NurbsCurve<3>>| solid(&at_ends(c, 1.0), along(c)).unwrap_err();
    let bent = nurbs(
        1,
        &[0.0, 0.0, 0.5, 1.0, 1.0],
        &[[0.0; 3], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]],
        None,
    );
    let LoftRefusal::CenterlineCorner { fraction } = refusal(square(&bent)) else {
        panic!("a corner");
    };
    assert!((fraction - 0.5).abs() < 1e-12, "{fraction}");
    // (t^3, t^2) from t = -1 to 1: a cusp at 0.
    let cusp = bezier(&[
        [-1.0, 1.0, 0.0],
        [1.0, -1.0 / 3.0, 0.0],
        [-1.0, -1.0 / 3.0, 0.0],
        [1.0, 1.0, 0.0],
    ]);
    let still = nurbs(1, &[0.0, 0.0, 1.0, 1.0], &[[0.0; 3]; 2], None);
    for curve in [cusp, still] {
        let e = centerline(&[CenterlinePiece::Nurbs(curve)]).unwrap_err();
        assert_eq!(refusal(e), LoftRefusal::CenterlineStops { piece: 0 });
    }
    let level = |z: f64| circle([0.0, 0.0, z], Vec3::Z, 1.0);
    let rising = bezier(&[[0.0; 3], [0.0, 1.0, 3.0], [0.0, 0.0, 6.0]]);
    let e = solid(&[level(0.0), level(9.0)], along(&rising)).unwrap_err();
    assert_eq!(
        refusal(e),
        LoftRefusal::CenterlineMissesPlane { section: 1 }
    );
    let flat = bezier(&[[0.0; 3], [5.0, 5.0, 0.0], [10.0, 0.0, 0.0]]);
    let e = solid(&[level(0.0), level(9.0)], along(&flat)).unwrap_err();
    assert_eq!(
        e,
        MakeError::Refused(Refusal::Path(FrameError::InPlane { index: 0 }))
    );
    let e =
        centerline(&[CenterlinePiece::Nurbs(flat), CenterlinePiece::Nurbs(rising)]).unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Path(FrameError::Gap { index: 1, .. }))
        ),
        "{e:?}"
    );
}
