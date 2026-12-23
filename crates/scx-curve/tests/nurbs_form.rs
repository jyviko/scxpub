// Written for solidcorex. Apache-2.0.
//! The NURBS form of every curve kind (`Curve::nurbs_form`; research 88, area curve slice 1)
//! and the parameter at an arc length through it. The forms are checked against the curve
//! itself at mapped parameters, and the lengths against closed forms or a quadrature of the
//! curve's own speed; nothing is read from the pin. Ported from the pin's eval tests
//! `a_circles_forms_have_its_curvature` and `an_arcs_form_of_five_quarters_is_cut_to_the_arc`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::nurbs_form::FormMap;
use scx_curve::{
    Circle, Curve, Curve2, CurveError, Degenerate, Ellipse, Hyperbola, Hyperbola2, Line, Parabola,
    Parabola2,
};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::arc_length::{ArcLengthError, AtLength};
use scx_nurbs::{Approach, NurbsCurve};
use scx_testkit::dd::{self, Dd};

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 3.0),
        Vec3::new(0.3, -0.4, 1.0),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn kinds() -> Vec<(Curve, Extent1d)> {
    let f = tilted();
    vec![
        (
            Line::new(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.5, -1.0, 2.0))
                .unwrap()
                .into(),
            ext(-1.5, 2.0),
        ),
        (
            Circle::new(f, mm(7.0), Sense::Forward).unwrap().into(),
            ext(1.0, 6.5),
        ),
        (
            Circle::new(f, mm(7.0), Sense::Reversed).unwrap().into(),
            ext(-2.5, -2.5 + TAU),
        ),
        (
            Ellipse::new(f, mm(7.0), mm(3.0), Sense::Forward)
                .unwrap()
                .into(),
            ext(30.02_f64.to_radians(), TAU + 0.02_f64.to_radians()),
        ),
        (
            Ellipse::new(f, mm(7.0), mm(3.0), Sense::Reversed)
                .unwrap()
                .into(),
            ext(FRAC_PI_2 - 0.02_f64.to_radians(), 4.5 * FRAC_PI_2),
        ),
        (
            Parabola::new(f, mm(2.5), Sense::Forward).unwrap().into(),
            ext(-1.2, 2.3),
        ),
        (
            Hyperbola::new(f, mm(2.0), mm(1.5), Sense::Reversed)
                .unwrap()
                .into(),
            ext(-0.7, 1.9),
        ),
    ]
}

fn size(c: &Curve, e: Extent1d) -> f64 {
    let p = c.point(e.min());
    let q = c.point(e.max());
    1.0 + p
        .to_array()
        .iter()
        .chain(q.to_array().iter())
        .fold(0.0_f64, |m, v| m.max(v.abs()))
}

/// Every kind's form is the curve: at 401 parameters across the extent, the form at the
/// mapped parameter is the curve's point to rounding, the map round-trips, and the form's
/// domain is the extent mapped.
#[test]
fn a_form_is_its_curve_at_the_mapped_parameters() {
    for (c, e) in kinds() {
        let form = c.nurbs_form(e).unwrap();
        let d = form.curve.domain();
        assert!((d.min() - form.map.to_form(e.min())).abs() <= 1e-14 * (1.0 + d.min().abs()));
        assert!((d.max() - form.map.to_form(e.max())).abs() <= 1e-14 * (1.0 + d.max().abs()));
        let s = size(&c, e);
        for k in 0..=400 {
            let t = e.min() + (e.max() - e.min()) * f64::from(k) / 400.0;
            let u = form.map.to_form(t).clamp(d.min(), d.max());
            let p = Point3::from(form.curve.point(u, Approach::Above).unwrap());
            let want = c.point(t);
            assert!(
                (p - want).length() <= 1e-13 * s,
                "{c:?} at {t}: {p:?} vs {want:?}"
            );
            assert!((form.map.from_form(form.map.to_form(t)) - t).abs() <= 1e-12 * (1.0 + t.abs()));
        }
    }
}

/// An arc across the frame's x axis needs five quarters of the turn's grid; its form is cut
/// to it: its knots start and end at the mapped extent, its joints between are the grid's
/// quarter lines, every weight is positive and it has 11 control points.
#[test]
fn an_arcs_form_of_five_quarters_is_cut_to_the_arc() {
    for (c, e) in kinds() {
        let (Curve::Circle(_) | Curve::Ellipse(_)) = c else {
            continue;
        };
        let form = c.nurbs_form(e).unwrap();
        let FormMap::Arcs(arcs) = form.map else {
            panic!("{:?}", form.map)
        };
        let on = [arcs.parameter(e.min()), arcs.parameter(e.max())];
        let q = (on[0] / FRAC_PI_2).floor();
        let joints = [1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0].map(|k| (q + k) * FRAC_PI_2);
        let expected: Vec<f64> = [on[0]; 3]
            .into_iter()
            .chain(joints)
            .chain([on[1]; 3])
            .collect();
        assert_eq!(form.curve.knots(), &expected[..], "{e:?}");
        assert_eq!(form.curve.points().len(), 11);
        assert!(form.curve.weights().unwrap().iter().all(|&w| w > 0.0));
    }
}

/// A circle's form has the circle's curvature `1/R` towards its centre everywhere.
#[test]
fn a_circles_form_has_its_curvature() {
    let f = tilted();
    let c: Curve = Circle::new(f, mm(7.0), Sense::Forward).unwrap().into();
    let form = c.nurbs_form(ext(0.2, 6.2)).unwrap();
    let d = form.curve.domain();
    let centre = f.origin();
    for k in 0..200 {
        let s = d.min() + (d.max() - d.min()) * (f64::from(k) + 0.37) / 200.0;
        let [p, d1, d2] = form.curve.derivs::<3>(s, Approach::Above).unwrap();
        let (p, d1, d2) = (Point3::from(p), Vec3::from(d1), Vec3::from(d2));
        assert!(((p - centre).length() - 7.0).abs() < 1e-13 * 7.0);
        // the curvature vector: (d2 - (d2 . t) t) / |d1|^2
        let speed2 = d1.dot(d1);
        let tangent = d1 * (1.0 / speed2.sqrt());
        let kappa = (d2 - tangent * d2.dot(tangent)) * (1.0 / speed2);
        let want = (centre - p) * (1.0 / 49.0);
        assert!(
            (kappa - want).length() < 1e-12,
            "{s}: {kappa:?} vs {want:?}"
        );
    }
}

/// An extent of no length, and a conic over more than a turn, are refused.
#[test]
fn a_form_refuses_an_empty_extent_and_more_than_a_turn() {
    let c: Curve = Circle::new(tilted(), mm(7.0), Sense::Forward)
        .unwrap()
        .into();
    assert!(matches!(
        c.nurbs_form(ext(1.0, 1.0)),
        Err(CurveError::Degenerate(Degenerate::Extent { .. }))
    ));
    assert!(matches!(
        c.nurbs_form(ext(0.0, TAU + 0.1)),
        Err(CurveError::OutsideDomain { .. })
    ));
    // a whole turn is a form
    assert!(c.nurbs_form(ext(-1.0, TAU - 1.0)).is_ok());
}

/// The length of `c` over `[a, b]` by composite Simpson's rule on its speed (a truth
/// independent of the form; the speed is smooth, so 20,000 panels give some 1e-14).
fn simpson(c: &Curve, a: f64, b: f64) -> f64 {
    let n = 20_000;
    let h = (b - a) / f64::from(n);
    let speed = |t: f64| c.jet::<1>(t, Approach::Above).d[0].length();
    let mut s = speed(a) + speed(b);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        s += w * speed(a + h * f64::from(i));
    }
    s * h / 3.0
}

/// The parameter at an arc length, forwards and backwards, on every kind: the length from
/// the start to the parameter found is the length asked, to within the bound returned, and
/// the bound is within the accuracy. Truth: a circle's `R dt`, a line's speed, a parabola's
/// closed form `F (t sqrt(1 + t^2) + asinh t)`, a quadrature elsewhere.
#[test]
fn the_parameter_at_an_arc_length_is_enclosed() {
    // the pin's `length_bound` brackets (slice 3): 1e-6 on curves some 10 across, where
    // slice 1's reached 1e-4 (the arc-length tests in scx-nurbs go to 1e-8)
    let accuracy = 1e-6;
    for (c, e) in kinds() {
        let start = e.min() + 0.3 * (e.max() - e.min());
        let total = simpson(&c, start, e.max());
        for (length, back) in [(0.4 * total, false), (0.9 * total, false), (-0.5, true)] {
            let AtLength::Reached { param, bound } =
                c.parameter_at_length(e, start, length, accuracy).unwrap()
            else {
                panic!("{c:?}: past the end at {length}")
            };
            assert!(bound <= accuracy, "{c:?}: bound {bound}");
            let along = if back {
                -simpson(&c, param, start)
            } else {
                simpson(&c, start, param)
            };
            assert!(
                (along - length).abs() <= bound + 1e-12 * total,
                "{c:?}: {length} reached {along} (bound {bound})"
            );
        }
    }
}

/// Every kind's length bracket holds its quadrature length over part of its extent, as
/// narrow as asked; a line's and a circle's are their closed forms.
#[test]
fn a_curve_s_length_bracket_holds_its_length() {
    for (c, e) in kinds() {
        let (a, b) = (
            e.min() + 0.2 * (e.max() - e.min()),
            e.min() + 0.7 * (e.max() - e.min()),
        );
        let truth = simpson(&c, a, b);
        let width = 1e-8 * truth;
        let br = c.length_bracket(ext(a, b), width).unwrap();
        assert!(br.short.is_none() && br.width() <= width, "{c:?}: {br:?}");
        assert!(
            br.lower - 1e-12 * truth <= truth && truth <= br.upper + 1e-12 * truth,
            "{c:?}: {br:?} vs {truth}"
        );
    }
    let (c, e) = kinds().into_iter().next().unwrap();
    assert!(matches!(
        c.length_bracket(e, f64::NAN),
        Err(CurveError::Length(_))
    ));
}

/// Closed forms: a circle's parameter at length `s` is `s / R`, and a parabola's matches
/// its closed-form length (PF2985: on the parabola itself, not its form).
#[test]
fn arc_length_parameters_match_closed_forms() {
    let f = tilted();
    let c: Curve = Circle::new(f, mm(4.0), Sense::Forward).unwrap().into();
    let AtLength::Reached { param, bound } =
        c.parameter_at_length(ext(0.0, PI), 0.0, PI, 1e-8).unwrap()
    else {
        panic!()
    };
    assert!(4.0 * (param - PI / 4.0).abs() <= bound + 1e-15, "{param}");
    assert!(bound <= 1e-12);

    let p: Curve = Parabola::new(f, mm(2.5), Sense::Forward).unwrap().into();
    let len = |t: f64| 2.5 * (t * (1.0 + t * t).sqrt() + t.asinh());
    let want = 1.3;
    let AtLength::Reached { param, bound } = p
        .parameter_at_length(ext(0.0, 2.0), 0.0, len(want), 1e-6)
        .unwrap()
    else {
        panic!()
    };
    assert!((len(param) - len(want)).abs() <= bound + 1e-12, "{param}");
}

/// Past the end gives the end; bad inputs are refused with their causes.
#[test]
fn arc_length_past_the_end_and_refusals() {
    let c: Curve = Ellipse::new(tilted(), mm(2.0), mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let over = ext(0.0, 1.0);
    let at = |start: f64, length: f64, accuracy: f64| {
        c.parameter_at_length(over, start, length, accuracy)
    };
    let AtLength::PastEnd { param, .. } = at(0.0, 2.5, 1e-6).unwrap() else {
        panic!()
    };
    assert!((param - 1.0).abs() < 1e-12);
    let AtLength::PastEnd { param, .. } = at(0.5, -1.5, 1e-6).unwrap() else {
        panic!()
    };
    assert!(param.abs() < 1e-12);
    assert!(matches!(
        at(0.0, 1.0, 0.0),
        Err(CurveError::ArcLength(ArcLengthError::Accuracy { .. }))
    ));
    assert!(matches!(
        at(0.0, f64::NAN, 1e-6),
        Err(CurveError::ArcLength(ArcLengthError::Length { .. }))
    ));
    assert!(matches!(
        at(1.5, 0.1, 1e-6),
        Err(CurveError::ArcLength(ArcLengthError::StartOutside { .. }))
    ));
    // zero length is the start
    let AtLength::Reached { param, .. } = at(0.25, 0.0, 1e-6).unwrap() else {
        panic!()
    };
    assert!((param - 0.25).abs() < 1e-6);
}

/// The line's and the circle's closed forms refuse as the form does and stop at the
/// extent's ends.
#[test]
fn closed_form_arc_lengths_stop_at_the_extent_and_refuse() {
    let c: Curve = Circle::new(tilted(), mm(2.0), Sense::Forward)
        .unwrap()
        .into();
    let e = ext(0.0, 1.0);
    let AtLength::PastEnd { param, .. } = c.parameter_at_length(e, 0.0, 2.5, 1e-6).unwrap() else {
        panic!()
    };
    assert_eq!(param, 1.0);
    let AtLength::PastEnd { param, .. } = c.parameter_at_length(e, 0.5, -1.5, 1e-6).unwrap() else {
        panic!()
    };
    assert_eq!(param, 0.0);
    assert!(matches!(
        c.parameter_at_length(e, 0.0, 1.0, -1.0),
        Err(CurveError::ArcLength(ArcLengthError::Accuracy { .. }))
    ));
    assert!(matches!(
        c.parameter_at_length(e, 2.0, 1.0, 1e-6),
        Err(CurveError::ArcLength(ArcLengthError::StartOutside { .. }))
    ));
    let l: Curve = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(3.0, 4.0, 0.0))
        .unwrap()
        .into();
    let AtLength::Reached { param, bound } = l
        .parameter_at_length(ext(-1.0, 1.0), 0.0, 2.5, 1e-9)
        .unwrap()
    else {
        panic!()
    };
    assert_eq!(param, 0.5);
    assert!(bound < 1e-13);
}

/// Two curves are proved within a budget of each other from their ends and their lengths:
/// parallel segments a millimetre apart, and an arc against its chord (its sagitta); a
/// budget below the true distance is never proved. A length is settled against a limit
/// either side of it.
#[test]
fn curves_are_proved_within_a_budget_and_lengths_against_a_limit() {
    let a: Curve = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
        .unwrap()
        .into();
    let b: Curve = Line::new(Point3::new(0.0, 1e-3, 0.0), Vec3::new(1.0, 0.0, 0.0))
        .unwrap()
        .into();
    let e = ext(0.0, 10.0);
    assert!(a.proved_within(e, &b, e, 2e-3));
    assert!(!a.proved_within(e, &b, e, 0.9e-3));
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // a 0.1 rad arc of radius 10: sagitta 10 (1 - cos 0.05), about 0.0125
    let arc: Curve = Ellipse::new(f, mm(10.0), mm(10.0), Sense::Forward)
        .unwrap()
        .into();
    let (p, q) = (arc.point(0.0), arc.point(0.1));
    let chord: Curve = Line::new(p, q - p).unwrap().into();
    let sagitta = 10.0 * (1.0 - 0.05_f64.cos());
    // the bound is the ellipse's semi-minor axis `sqrt(L^2 - c^2) / 2`, some 1.15 sagittas,
    // counted for both curves' share of the budget
    assert!(arc.proved_within(ext(0.0, 0.1), &chord, ext(0.0, 1.0), 2.5 * sagitta));
    assert!(!arc.proved_within(ext(0.0, 0.1), &chord, ext(0.0, 1.0), 0.9 * sagitta));
    assert!(!arc.proved_within(ext(0.0, 0.1), &chord, ext(0.0, 1.0), f64::NAN));
    // the arc's length 1, either side
    assert_eq!(
        arc.length_at_most(ext(0.0, 0.1), 1.0 + 1e-6, 1 << 16),
        Ok(Some(true))
    );
    assert_eq!(
        arc.length_at_most(ext(0.0, 0.1), 1.0 - 1e-6, 1 << 16),
        Ok(Some(false))
    );
    let c: Curve = Circle::new(f, mm(2.0), Sense::Forward).unwrap().into();
    assert_eq!(
        c.length_at_most(ext(0.0, 1.0), 2.0 + 1e-9, 1),
        Ok(Some(true))
    );
    assert_eq!(c.length_at_most(ext(0.0, 1.0), 2.0, 1), Ok(None));
}

/// An ellipse's perimeter by the arithmetic-geometric mean (Gauss, Legendre):
/// `P = 2 pi (a^2 - sum 2^(n-1) c_n^2) / AGM(a, b)`, `a` the longer semi-axis,
/// `c_0^2 = a^2 - b^2`, `c_n = (a_(n-1) - b_(n-1)) / 2`. Converges quadratically; in
/// doubles within a few ulps (checked against 50-digit decimal arithmetic for the
/// semi-axes below).
fn agm_perimeter(a: f64, b: f64) -> f64 {
    let (mut x, mut y) = (a.max(b), a.min(b));
    let mut weight = 0.5;
    let mut sum = weight * (x * x - y * y);
    for _ in 0..64 {
        let c = 0.5 * (x - y);
        (x, y) = (0.5 * (x + y), (x * y).sqrt());
        weight *= 2.0;
        sum += weight * c * c;
        // past here `x - y` is rounding, which the doubling weights would blow up
        if c <= f64::EPSILON * x {
            break;
        }
    }
    2.0 * PI * (a.max(b).powi(2) - sum) / x
}

fn ellipse_at(origin: [f64; 3], x: [f64; 3], a: f64, b: f64, sense: Sense) -> Curve {
    let f = Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap();
    Ellipse::new(f, mm(a), mm(b), sense).unwrap().into()
}

/// PF2976: an ellipse's length bracket holds its AGM perimeter and is as narrow as asked,
/// down to 1e-11 (the extruded ellipse 15 by 8 had a bracket 1.2e-7 wide at 65,536 pieces,
/// its middle 1.4e-8 off, when asked 1e-9); either semi-axis may be the longer, and an
/// ellipse with equal semi-axes is its circle. Truth: the AGM, independent of the series.
#[test]
fn an_ellipse_s_length_bracket_holds_its_agm_perimeter_as_narrow_as_asked() {
    // the AGM in 50-digit decimal arithmetic, rounded
    for (a, b, p) in [
        (15.0, 8.0, 73.939_790_178_712_660_6),
        (7.0, 3.0, 32.685_666_747_877_825_8),
        (100.0, 60.0, 510.539_977_267_962_569_3),
        (10.0, 0.5, 40.194_256_191_459_614_6),
    ] {
        assert!(
            (agm_perimeter(a, b) - p).abs() <= 4.0 * f64::EPSILON * p,
            "{a} {b}"
        );
    }
    let truth = agm_perimeter(15.0, 8.0);
    for (a, b) in [
        (15.0, 8.0),
        (8.0, 15.0),
        (7.0, 3.0),
        (100.0, 60.0),
        (10.0, 0.5),
        (4.0, 4.0),
    ] {
        let c = ellipse_at([0.0; 3], [1.0, 0.0, 0.0], a, b, Sense::Forward);
        let truth = agm_perimeter(a, b);
        let slack = 4.0 * f64::EPSILON * truth;
        for width in [1e-3, 1e-6, 1e-9, 1e-11 * truth] {
            let br = c.length_bracket(ext(0.0, TAU), width).unwrap();
            assert!(
                br.short.is_none() && br.width() <= width,
                "{a} {b} {width}: {br:?}"
            );
            assert!(
                br.lower - slack <= truth && truth <= br.upper + slack,
                "{a} {b} {width}: {br:?} vs {truth}"
            );
        }
        // asked no width, it stops at its rounding, well under 1e-12 of the length
        let br = c.length_bracket(ext(0.0, TAU), 0.0).unwrap();
        assert!(br.width() <= 1e-12 * truth, "{a} {b}: {br:?}");
        assert!(
            br.lower - slack <= truth && truth <= br.upper + slack,
            "{a} {b}: {br:?} vs {truth}"
        );
    }
    // the case reported: the middle within the width asked of the perimeter
    let c = ellipse_at([0.0; 3], [1.0, 0.0, 0.0], 15.0, 8.0, Sense::Forward);
    let br = c.length_bracket(ext(0.0, TAU), 1e-9).unwrap();
    assert!(
        (0.5 * (br.lower + br.upper) - truth).abs() <= 0.5e-9,
        "{br:?}"
    );
}

/// PF2976: copies of one ellipse (moved, turned, run the other way) have the same bracket,
/// bit for bit, at every width; and parts of it hold their truths: a quarter and a half
/// turn their share of the AGM perimeter, an arc anywhere its quadrature, the two arcs a
/// cut makes summing to the perimeter.
#[test]
fn copies_of_an_ellipse_share_its_length_bracket_and_its_arcs_hold_their_lengths() {
    let (a, b) = (15.0, 8.0);
    let base = ellipse_at([0.0; 3], [1.0, 0.0, 0.0], a, b, Sense::Forward);
    let copies = [
        ellipse_at([0.0, 0.0, 10.0], [1.0, 0.0, 0.0], a, b, Sense::Forward),
        ellipse_at([123.4, -5.6, 7.8], [0.6, 0.8, 0.0], a, b, Sense::Forward),
        ellipse_at([3.0, 0.0, -7.3], [1.0, 0.0, 0.0], a, b, Sense::Reversed),
    ];
    for width in [1e-6, 1e-9, 0.0] {
        let want = base.length_bracket(ext(0.0, TAU), width).unwrap();
        for c in &copies {
            assert_eq!(c.length_bracket(ext(0.0, TAU), width).unwrap(), want);
        }
    }
    let p = agm_perimeter(a, b);
    let slack = 4.0 * f64::EPSILON * p;
    for (t1, t2, truth) in [
        (0.0, FRAC_PI_2, 0.25 * p),
        (FRAC_PI_2, 3.0 * FRAC_PI_2, 0.5 * p),
        (-FRAC_PI_2, 0.0, 0.25 * p),
    ] {
        let br = base.length_bracket(ext(t1, t2), 1e-10).unwrap();
        assert!(br.short.is_none() && br.width() <= 1e-10, "{br:?}");
        assert!(
            br.lower - slack <= truth && truth <= br.upper + slack,
            "{br:?} vs {truth}"
        );
    }
    let (t1, t2) = (0.3, 2.1);
    let arc = base.length_bracket(ext(t1, t2), 1e-10).unwrap();
    let quad = simpson(&base, t1, t2);
    assert!(
        arc.lower - 1e-12 * quad <= quad && quad <= arc.upper + 1e-12 * quad,
        "{arc:?} vs {quad}"
    );
    let rest = base.length_bracket(ext(t2, t1 + TAU), 1e-10).unwrap();
    assert!(
        arc.lower + rest.lower - slack <= p && p <= arc.upper + rest.upper + slack,
        "{arc:?} + {rest:?} vs {p}"
    );
}

/// PF2976: an ellipse too flat for the series within its cost takes its B-spline's bracket,
/// as before, and that still holds the AGM perimeter.
#[test]
fn a_flat_ellipse_s_length_bracket_still_holds_its_perimeter() {
    let c = ellipse_at([0.0; 3], [1.0, 0.0, 0.0], 10.0, 0.1, Sense::Forward);
    let truth = agm_perimeter(10.0, 0.1);
    let br = c.length_bracket(ext(0.0, TAU), 1e-6).unwrap();
    assert!(br.short.is_none() && br.width() <= 1e-6, "{br:?}");
    assert!(br.lower <= truth && truth <= br.upper, "{br:?} vs {truth}");
}

/// A conic's exact control data over `[lo, hi]` in its own axes, in double-double: the ends,
/// the corner and its weight. The parabola's `(F t^2, 2 F t)` is its blossom; the hyperbola's
/// `(a cosh t, b sinh t)` with middle `m` and half extent `h` has the corner `(a cosh m, b sinh
/// m) / cosh h` and the weight `cosh h`. `lies_on` proves the data right without them.
struct Exact {
    points: [[Dd; 2]; 3],
    weight: Dd,
}

#[derive(Clone, Copy, Debug)]
enum Open {
    Parabola { f: f64 },
    Hyperbola { a: f64, b: f64 },
}

impl Open {
    fn exact(self, lo: f64, hi: f64) -> Exact {
        let (l, r) = (Dd::new(lo), Dd::new(hi));
        match self {
            Self::Parabola { f } => {
                let at = |s: Dd, t: Dd| [s * t * f, (s + t) * f];
                Exact {
                    points: [at(l, l), at(l, r), at(r, r)],
                    weight: Dd::new(1.0),
                }
            }
            Self::Hyperbola { a, b } => {
                let at = |t: Dd| {
                    let (sh, ch) = dd::sinh_cosh(t);
                    [ch * a, sh * b]
                };
                let (_, weight) = dd::sinh_cosh((r - l) * 0.5);
                let [x, y] = at((l + r) * 0.5);
                Exact {
                    points: [at(l), [x / weight, y / weight], at(r)],
                    weight,
                }
            }
        }
    }

    /// The conic's equation on the whole arc of `e`: its five Bernstein coefficients (each a
    /// sum of products of the control data) are zero to double-double, so it is zero at every
    /// parameter, not at chosen ones.
    fn lies_on(self, e: &Exact) {
        let w = [Dd::new(1.0), e.weight, Dd::new(1.0)];
        let x: [Dd; 3] = core::array::from_fn(|i| e.points[i][0] * w[i]);
        let y: [Dd; 3] = core::array::from_fn(|i| e.points[i][1] * w[i]);
        let mul = |p: [Dd; 3], q: [Dd; 3]| {
            [
                p[0] * q[0],
                (p[0] * q[1] + p[1] * q[0]) * 0.5,
                (p[0] * q[2] + p[1] * q[1] * 4.0 + p[2] * q[0]) / 6.0,
                (p[1] * q[2] + p[2] * q[1]) * 0.5,
                p[2] * q[2],
            ]
        };
        let (left, right) = match self {
            // `4 F x w = y^2`
            Self::Parabola { f } => (mul(x.map(|v| v * (4.0 * f)), w), mul(y, y)),
            // `(x / a)^2 = (y / b)^2 + w^2`
            Self::Hyperbola { a, b } => {
                let (x, y) = (x.map(|v| v / a), y.map(|v| v / b));
                let (yy, ww) = (mul(y, y), mul(w, w));
                (mul(x, x), core::array::from_fn(|i| yy[i] + ww[i]))
            }
        };
        let size = left.iter().fold(1.0_f64, |m, v| m.max(v.hi.abs()));
        for (l, r) in left.iter().zip(right) {
            assert!((*l - r).abs().hi <= 1e-28 * size, "{self:?} {l:?} {r:?}");
        }
    }
}

/// How far any point of a form with the control points `got` and the middle weight `weight`
/// can be from the point of the exact arc at the same parameter, enclosed over the whole arc.
/// With `B` the Bernstein polynomials and `W` the form's denominator the difference is `(sum
/// B_i w_i (Q_i - C_i) + B_1 (w - w*) (C_1 - E)) / W`: at most the largest control point's
/// error, plus the weight's relative error times the corner's distance to the farther end (the
/// arc `E` is inside its control triangle).
fn off_by<const D: usize>(
    e: &Exact,
    origin: [f64; D],
    axes: [[f64; D]; 2],
    got: &[[f64; D]],
    weight: f64,
) -> f64 {
    let place = |[x, y]: [Dd; 2]| -> [Dd; D] {
        core::array::from_fn(|i| x * axes[0][i] + y * axes[1][i] + Dd::new(origin[i]))
    };
    let norm = |v: [Dd; D]| v.iter().map(|c| c.hi * c.hi).sum::<f64>().sqrt();
    let want = e.points.map(place);
    assert_eq!(got.len(), 3);
    let data = (0..3)
        .map(|k| norm(core::array::from_fn(|i| want[k][i] - Dd::new(got[k][i]))))
        .fold(0.0, f64::max);
    let reach = [0, 2]
        .map(|k| norm(core::array::from_fn(|i| want[1][i] - want[k][i])))
        .into_iter()
        .fold(0.0, f64::max);
    // the reference's own error (2^-100 of its terms) is far inside this factor
    (data + (Dd::new(weight) - e.weight).abs().hi / weight * reach) * (1.0 + 1e-9)
}

/// PF7103: a parabola's and a hyperbola's form is the arc itself, in space and in the plane:
/// at every parameter (an enclosure over the arc, [`off_by`], not chosen places) within the
/// rounding of its control data, for arcs from a wide one to one 1e-14 long in the parameter,
/// out on the branch where it is nearly its asymptote, and with the conic 2000 and 1e6 from
/// the origin. The whole arc is held to the largest of its terms, the ends' among them; the
/// middle control point by itself to its own ([`corner_is_within_its_count`]). No arc is
/// refused. (Found from the two end tangents' intersection, the corner was up to 116 mm off or
/// missing.)
#[test]
fn an_open_conic_s_form_is_the_conic_over_the_whole_arc() {
    for conic in [
        Open::Parabola { f: 2.5 },
        Open::Parabola { f: 1e-3 },
        Open::Parabola { f: 400.0 },
        Open::Hyperbola { a: 2.0, b: 1.5 },
        Open::Hyperbola { a: 1e-3, b: 5.0 },
        Open::Hyperbola { a: 300.0, b: 40.0 },
    ] {
        for m in [0.0, 0.3, -2.1, 6.0] {
            for k in 0..=14 {
                let half = 2.0 * 10f64.powi(-k);
                let (lo, hi) = (m - half, m + half);
                let e = conic.exact(lo, hi);
                conic.lies_on(&e);
                for far in [0.0, 2000.0, 1e6] {
                    for sense in [Sense::Forward, Sense::Reversed] {
                        form_is_the_arc(conic, &e, [lo, hi], far, sense);
                    }
                }
            }
        }
    }
}

/// One arc of the test above, in space and in the plane.
fn form_is_the_arc(conic: Open, e: &Exact, [lo, hi]: [f64; 2], far: f64, sense: Sense) {
    let over = ext(lo, hi);
    let origin = [far, -0.5 * far, 3.0];
    let f = Frame::new(
        Point3::from_array(origin),
        Vec3::new(0.3, -0.4, 1.0),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap();
    let f2 = Frame2::new(Point2::new(far, -0.5 * far), Vec2::new(0.6, 0.8)).unwrap();
    let (c, c2, terms, h): (Curve, Curve2, f64, usize) = match conic {
        Open::Parabola { f: p } => (
            Parabola::new(f, mm(p), sense).unwrap().into(),
            Curve2::Parabola(Parabola2::new(f2, mm(p), sense).unwrap()),
            [lo, hi]
                .map(|t| p * t * t + 2.0 * p * t.abs())
                .into_iter()
                .fold(0.0, f64::max),
            0,
        ),
        Open::Hyperbola { a, b } => (
            Hyperbola::new(f, mm(a), mm(b), sense).unwrap().into(),
            Curve2::Hyperbola(Hyperbola2::new(f2, mm(a), mm(b), sense).unwrap()),
            (a + b) * lo.abs().max(hi.abs()).cosh(),
            (0.5 * (hi - lo)).ceil() as usize,
        ),
    };
    let reach = [0, 2]
        .map(|k| {
            let d = |i: usize| (e.points[1][i] - e.points[k][i]).hi;
            d(0).hypot(d(1))
        })
        .into_iter()
        .fold(0.0, f64::max);
    let bound = 3.0_f64.sqrt() * gamma(14 + 2 * h) * (far.max(3.0) + terms) + gamma(4 + h) * reach;

    let form = c
        .nurbs_form(over)
        .unwrap_or_else(|x| panic!("{c:?} {over:?}: {x:?}"));
    let (x, y) = (f.x().as_vec(), f.y().as_vec() * sense.sign());
    let n = &form.curve;
    let w = n.weights().map_or(1.0, |w| w[1]);
    let off = off_by(e, origin, [x.to_array(), y.to_array()], n.points(), w);
    assert!(off <= bound, "{c:?} {over:?}: {off:e} past {bound:e}");
    corner_is_within_its_count(conic, e, origin, [x.to_array(), y.to_array()], n, h);

    let n = c2
        .nurbs_over(over)
        .unwrap_or_else(|| panic!("{c2:?} {over:?}"));
    let (x, y) = (f2.x().as_vec(), f2.y().as_vec() * sense.sign());
    let w = n.weights().map_or(1.0, |w| w[1]);
    let off = off_by(
        e,
        [far, -0.5 * far],
        [[x.x, x.y], [y.x, y.y]],
        n.points(),
        w,
    );
    assert!(off <= bound, "{c2:?} {over:?}: {off:e} past {bound:e}");
    corner_is_within_its_count(conic, e, [far, -0.5 * far], [[x.x, x.y], [y.x, y.y]], &n, h);
}

/// The least positive double.
const ETA: f64 = f64::from_bits(1);

/// The middle control point of `n`, and its stored homogeneous `w P` (which `NurbsCurve::new`
/// rounds once more), within the count of roundings at `hyp_corner` and `para_corner`, each
/// coordinate of the terms that coordinate itself adds: not of the arc's ends, which are up to
/// `cosh^2 h` times larger. `h` is half the extent, rounded up.
fn corner_is_within_its_count<const D: usize>(
    conic: Open,
    e: &Exact,
    origin: [f64; D],
    axes: [[f64; D]; 2],
    n: &NurbsCurve<D>,
    h: usize,
) {
    let [x, y] = e.points[1];
    let (terms, count, eta) = match conic {
        Open::Parabola { f } => (x.hi.abs() + y.hi.abs(), 5, 3.0 * f + 2.0),
        // `(a + b) cosh m / w`
        Open::Hyperbola { a, b } => (x.hi * (1.0 + b / a), 13 + 2 * h, 6.0),
    };
    for i in 0..D {
        let want = x * axes[0][i] + y * axes[1][i] + Dd::new(origin[i]);
        let size = origin[i].abs() + terms;
        let off = (want - Dd::new(n.points()[1][i])).abs().hi;
        let most = gamma(count) * size + eta * ETA;
        assert!(off <= most, "{conic:?} {h} at {i}: {off:e} past {most:e}");
        let (Some(w), Some(stored)) = (n.weights(), n.weighted_points()) else {
            continue;
        };
        let w = w[1];
        let off = (want * w - Dd::new(stored[1][i])).abs().hi;
        let most = w * (gamma(count + 1) * size + (eta + 1.0) * ETA);
        assert!(off <= most, "{conic:?} {h} w P {i}: {off:e} past {most:e}");
    }
}

/// Where the middle control point falls under the normal range its error is a part of the least
/// positive double, not of itself: `a = b = 1e-6` over `[-710, 710]`, where it is `1e-6 / cosh
/// 710`, about 8.95e-315. The point is within the count's `6 eta`, and 2.5e-325 off, past what
/// `gamma(13 + 2 h)` alone allows; the stored `w P` is `1e-6` within its count.
#[test]
fn a_corner_under_the_normal_range_is_within_the_absolute_term() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let c: Curve = Hyperbola::new(f, mm(1e-6), mm(1e-6), Sense::Forward)
        .unwrap()
        .into();
    let form = c.nurbs_form(ext(-710.0, 710.0)).unwrap().curve;
    let (got, w) = (form.points()[1][0], form.weights().unwrap()[1]);
    // `1 / cosh 710 = 2 e^-710` to `e^-1420`; both sides times 2^1000, which is exact
    let (d, n) = dd::exp(Dd::new(-710.0));
    let want = (d * 1e-6).scale(n + 1001);
    let up = |v: f64| v * dd::pow2(1000);
    let off = (Dd::new(up(got)) - want).abs().hi;
    let relative = gamma(13 + 1420) * want.hi;
    assert!(got > 0.0 && got < f64::MIN_POSITIVE, "{got:e}");
    assert!(
        off > relative && off <= relative + 6.0 * up(ETA),
        "{off:e} {relative:e}"
    );
    let stored = form.weighted_points().unwrap()[1][0];
    // `w` itself is within `gamma(2 + h)`
    let most = gamma(16 + 3 * 710) * 1e-6 + 7.0 * (w * ETA);
    assert!((stored - 1e-6).abs() <= most, "{stored:e}");
}

/// The extents the maps are tried on: a few doubles long, straight, uneven, and wide enough
/// that `tanh` of a quarter of the extent rounds to 1 or `2 sinh h` overflows.
fn boost_extents() -> Vec<Extent1d> {
    let mut all: Vec<Extent1d> = [25.0, -25.0, 0.3, 1e-3, -6.0, 700.0]
        .into_iter()
        .flat_map(|lo: f64| [1, 2, 3, 5, 8, 41].map(|n| ext(lo, ahead(lo, n))))
        .collect();
    all.extend(
        [
            (5.98, 6.02),
            (-0.7, 1.9),
            (0.0, 20.0),
            (-1e-3, 5.0),
            (-40.0, 40.0),
            (-39.0, 2.5),
            (-300.0, 700.0),
            (-709.5, 709.5),
            (-710.0, 710.0),
            (0.0, 2.0),
            (-2.0, 0.0),
            (0.0, 710.0),
            (-710.0, 0.0),
        ]
        .map(|(lo, hi)| ext(lo, hi)),
    );
    all
}

/// The double `n` after `x`.
fn ahead(x: f64, n: usize) -> f64 {
    (0..n).fold(x, |x, _| x.next_up())
}

/// Parameters of `over` in order: every double of a short extent; of a longer one the doubles
/// next to its ends, its middle and its quarters, and 400 spread over it.
fn places(over: Extent1d) -> Vec<f64> {
    let (lo, hi) = (over.min(), over.max());
    if ahead(lo, 60) >= hi {
        return (0..=60)
            .map(|n| ahead(lo, n))
            .take_while(|&t| t <= hi)
            .collect();
    }
    let mut all: Vec<f64> = (0..=400)
        .map(|k| lo + (hi - lo) * f64::from(k) / 400.0)
        .collect();
    for k in 0..=4 {
        let c = lo + (hi - lo) * f64::from(k) / 4.0;
        let (mut up, mut down) = (c, c);
        for _ in 0..200 {
            all.extend([up, down]);
            (up, down) = (up.next_up(), down.next_down());
        }
    }
    all.retain(|&t| lo <= t && t <= hi);
    all.extend([lo, hi]);
    all.sort_by(f64::total_cmp);
    all.dedup();
    all
}

/// `1 - e^(-2 x)`, `x >= 0`, in double-double.
fn grown(x: Dd) -> Dd {
    let e_to = |z: Dd| {
        let (d, n) = dd::exp(z);
        d.scale(n)
    };
    if x.hi == 0.0 {
        Dd::new(0.0)
    } else if x.hi < 0.4 {
        dd::sinh_cosh(x).0 * 2.0 * e_to(-x)
    } else {
        Dd::new(1.0) - e_to(x * -2.0)
    }
}

/// How far a hyperbola's form's parameter at `t` is from its nearer end, in double-double: `u =
/// sinh p / (sinh p + sinh q)` of the extent.
fn form_from_end(over: Extent1d, t: f64) -> Dd {
    let (l, r) = (Dd::diff(t, over.min()) * 0.5, Dd::diff(over.max(), t) * 0.5);
    let (near, far) = if l.hi <= r.hi { (l, r) } else { (r, l) };
    let (d, n) = dd::exp(near - far);
    let ratio = grown(near) / grown(far) * d.scale(n);
    Dd::diff(over.max(), over.min()) * ratio / (Dd::new(1.0) + ratio)
}

/// How far the hyperbola's parameter at its form's `s` is from its nearer end, in double-double:
/// `log((1 + r e^h) / (1 + r e^-h))`, `r` the nearer distance over the farther.
fn curve_from_end(over: Extent1d, s: f64) -> Dd {
    let (l, r) = (Dd::diff(s, over.min()), Dd::diff(over.max(), s));
    let ratio = if l.hi <= r.hi { l / r } else { r / l };
    let h = Dd::diff(over.max(), over.min()) * 0.5;
    let (d, n) = dd::exp(-h);
    let fall = d.scale(n);
    let under = Dd::new(1.0) + ratio * fall;
    if h.hi > 30.0 {
        h + dd::ln_dd((ratio + fall) / under)
    } else {
        dd::ln_dd(Dd::new(1.0) + ratio * dd::sinh_cosh(h).0 * 2.0 / under)
    }
}

/// PF7103: the map between a hyperbola's parameter and its form's keeps the extent's ends to
/// the bit both ways, stays inside, never turns back between neighbouring doubles, and is within
/// its counted rounding of the exact map (double-double). By `tanh` of the distance from a
/// rounded middle, `[25, 25.000000000000004]` ended a double past its end one way and at its
/// start the other, and `[-40, 40]` at infinity.
#[test]
fn a_hyperbola_s_map_keeps_the_ends_and_the_order() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let u = 0.5 * f64::EPSILON;
    for over in boost_extents() {
        // `a` small enough that the ends are finite with room
        let c: Curve = Hyperbola::new(f, mm(1e-3), mm(2e-12), Sense::Forward)
            .unwrap()
            .into();
        let form = c.nurbs_form(over).unwrap();
        let (lo, hi) = (over.min(), over.max());
        assert_eq!(form.curve.domain(), over);
        assert_eq!(form.map, FormMap::Boost { a: lo, b: hi });
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 0 <= h <= 710
        let h = (0.5 * (hi - lo)).ceil() as usize;
        let all = places(over);
        type Way<'a> = (
            &'a str,
            &'a dyn Fn(f64) -> f64,
            &'a dyn Fn(f64) -> (Dd, f64),
        );
        let ways: [Way<'_>; 2] = [
            ("to", &|t| form.map.to_form(t), &|t| {
                let d = form_from_end(over, t);
                (d, gamma(12 + 2 * h) * d.hi)
            }),
            ("from", &|s| form.map.from_form(s), &|s| {
                let d = curve_from_end(over, s);
                (d, gamma(7 + h) * d.hi.min(1.0) + 2.0 * u * d.hi)
            }),
        ];
        for (name, map, exact) in ways {
            assert_eq!(map(lo).to_bits(), lo.to_bits(), "{name} {over:?}");
            assert_eq!(map(hi).to_bits(), hi.to_bits(), "{name} {over:?}");
            // past an end by a rounding (a fitted parameter's), or by far: that end
            for (past, end) in [(lo.next_down(), lo), (lo - 9.0, lo), (hi.next_up(), hi)] {
                assert_eq!(map(past).to_bits(), end.to_bits(), "{name} {over:?}");
            }
            assert!(map(f64::NAN).is_nan());
            let mut last = lo;
            for &x in &all {
                let got = map(x);
                assert!(last <= got && got <= hi, "{name} {over:?} at {x}: {got}");
                last = got;
                let (l, r) = (Dd::diff(x, lo).hi, Dd::diff(hi, x).hi);
                if l.min(r) < 1e-280 {
                    // double-double's own low part falls under the range:
                    // `a_hyperbola_s_map_is_right_beside_an_end_at_zero`
                    continue;
                }
                let (d, most) = exact(x);
                let nearer_lo = l <= r;
                let off = if nearer_lo {
                    Dd::diff(got, lo) - d
                } else {
                    Dd::diff(hi, got) - d
                };
                // the result's own rounding, and at the middle, where both halves stop, its
                let mid = 0.5 * (lo + hi);
                let stop = if got == mid { u * mid.abs() } else { 0.0 };
                let most = most + u * got.abs() + stop;
                assert!(
                    off.abs().hi <= most,
                    "{name} {over:?} at {x}: {:e} past {most:e}",
                    off.abs().hi
                );
            }
        }
    }
}

/// One way of a form's map: [`FormMap::to_form`] or [`FormMap::from_form`].
type Mapped = fn(FormMap, f64) -> f64;

/// The map over the mirrored extent `[-b, -a]` at `-x`, its sign turned back: `way(map, x)` itself,
/// to the bit.
fn mirrored(map: FormMap, way: Mapped, x: f64) -> f64 {
    let FormMap::Boost { a, b } = map else {
        panic!("{map:?}")
    };
    -way(FormMap::Boost { a: -b, b: -a }, -x)
}

/// The two ways of a map, by name.
const WAYS: [(&str, Mapped); 2] = [("to", FormMap::to_form), ("from", FormMap::from_form)];

/// PF7103: beside an end at zero a distance may be any double, down to the least, and the map
/// is right to its count there and not only to the size of the extent: over every binary order
/// up to `2^-60` of the extent, and the mirrored extent's the same to the bit. There `s = t L / (2
/// sinh h)` and `t = log(1 + 2 s sinh h / L)`, to `2^-58` of themselves. A reciprocal or a ratio
/// of distances that passed the largest double took these places to the end itself.
#[test]
fn a_hyperbola_s_map_is_right_beside_an_end_at_zero() {
    let (u, up) = (0.5 * f64::EPSILON, |x: f64| x * dd::pow2(500));
    let least = dd::pow2(500 - 1074);
    for hi in [2.0, 710.0, 709.9, 1.0, 0.3, 40.0, 1e-17, 1e-290] {
        let map = FormMap::Boost { a: 0.0, b: hi };
        let h = 0.5 * hi;
        // `2 sinh h / L`
        let grow = if h < 0.4 {
            // `1 + h^2 / 6 + h^4 / 120 + ..`
            let q = Dd::prod(h, h);
            let mut sum = Dd::new(1.0);
            for k in (1..=12).rev() {
                let k = f64::from(k);
                sum = Dd::new(1.0) + sum * q / ((2.0 * k) * (2.0 * k + 1.0));
            }
            sum
        } else {
            let e_to = |z: f64| {
                let (d, n) = dd::exp(Dd::new(z));
                d.scale(n)
            };
            (e_to(h) - e_to(-h)) / hi
        };
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 0 <= h <= 355
        let count = h.ceil() as usize;
        for (name, way) in WAYS {
            let mut last = 0.0;
            // from `2^-1073`, whose neighbour below is the least positive double
            for k in -1073..=0 {
                let c = dd::pow2(k);
                if c > hi.min(1.0) * dd::pow2(-60) {
                    break;
                }
                for x in [c.next_down(), c, c.next_up(), 1.5 * c] {
                    let got = way(map, x);
                    assert!(last <= got && got <= hi, "{name} {hi} at {x:e}: {got:e}");
                    last = got;
                    assert_eq!(mirrored(map, way, x).to_bits(), got.to_bits());
                    // everything below is times 2^500
                    let at = Dd::new(up(x));
                    let (want, most) = if name == "to" {
                        let d = at / grow;
                        (d, gamma(12 + 2 * count) * d.hi + least)
                    } else {
                        let y = at * grow;
                        let one = up(1.0);
                        let d = if y.hi < one * 1e-6 {
                            let part = y / one;
                            y * (Dd::new(1.0) - part * (Dd::new(0.5) - part / 3.0))
                        } else {
                            dd::ln_dd(Dd::new(1.0) + y / one) * one
                        };
                        let near = gamma(7 + count) * d.hi.min(one);
                        (d, near + 2.0 * u * d.hi + 3.0 * least)
                    };
                    let off = (Dd::new(up(got)) - want).abs().hi;
                    assert!(
                        off <= most,
                        "{name} {hi} at {x:e}: {got:e}, {off:e} past {most:e}"
                    );
                }
            }
        }
    }
}

/// Over an extent of a few least positive doubles both maps are the identity to its rounding:
/// numbers, in order, the ends themselves. And an end is the one given, `-0.0` too.
#[test]
fn a_hyperbola_s_map_holds_over_the_least_extents() {
    let at = |n: u32| f64::from(n) * ETA;
    for (name, way) in WAYS {
        for n in 1..=9 {
            let map = FormMap::Boost { a: 0.0, b: at(n) };
            assert_eq!(way(map, 0.0).to_bits(), 0, "{name} {n}");
            assert_eq!(way(map, at(n)), at(n), "{name} {n}");
            let mut last = 0.0;
            for k in 0..=n {
                let got = way(map, at(k));
                assert!(last <= got && got <= at(n), "{name} {n} {k}: {got:e}");
                assert!((got - at(k)).abs() <= 3.0 * ETA, "{name} {n} {k}: {got:e}");
                assert_eq!(mirrored(map, way, at(k)), got, "{name} {n} {k}");
                last = got;
            }
        }
        // the middle goes to the middle
        let map = FormMap::Boost { a: 0.0, b: at(2) };
        assert_eq!(way(map, ETA), ETA, "{name}");
        let map = FormMap::Boost { a: -0.0, b: 1.0 };
        assert_eq!(way(map, -0.0).to_bits(), (-0.0_f64).to_bits(), "{name}");
        assert_eq!(way(map, -1.0).to_bits(), (-0.0_f64).to_bits(), "{name}");
        let map = FormMap::Boost { a: -1.0, b: -0.0 };
        assert_eq!(way(map, -0.0).to_bits(), (-0.0_f64).to_bits(), "{name}");
    }
}

/// PF7103: a point beside an end is the form's at the mapped parameter, by itself and not by the
/// size of the extent: `y` 0.1 mm at 1e-308 past the start of `[0, 2]` on a hyperbola 1e307 mm
/// up its axis, which both maps took to the end, and 2.1e-158 at 1e-306 past that of `[0, 710]`.
/// So on the mirrored arcs.
#[test]
fn a_hyperbola_s_form_meets_its_curve_beside_its_ends() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let near = |got: f64, want: f64, what: &str| {
        assert!(want != 0.0, "{what}");
        let off = (got - want).abs();
        assert!(off <= 1e-12 * want.abs(), "{what}: {got:e} for {want:e}");
    };
    for sign in [1.0, -1.0] {
        let over = |hi: f64| {
            if sign > 0.0 {
                ext(0.0, hi)
            } else {
                ext(-hi, 0.0)
            }
        };
        let side = if sign > 0.0 {
            Approach::Above
        } else {
            Approach::Below
        };
        let arc = |b: f64, hi: f64| -> (Curve, _) {
            let c: Curve = Hyperbola::new(f, mm(1e-3), mm(b), Sense::Forward)
                .unwrap()
                .into();
            let form = c.nurbs_form(over(hi)).unwrap();
            (c, form)
        };
        let (c, form) = arc(1e307, 2.0);
        let on_form = |s: f64| form.curve.point(s, side).unwrap()[1];
        let x = sign * 1e-308;
        near(c.point(x).y, sign * 0.1, "the curve");
        near(on_form(form.map.to_form(x)), c.point(x).y, "to the form");
        near(c.point(form.map.from_form(x)).y, on_form(x), "from it");

        let (c, form) = arc(1e-3, 710.0);
        let t = form.map.from_form(sign * 1e-306);
        near(t, sign * 2.105_148_451_369_766_4e-155, "[0, 710]");
        let on_form = form.curve.point(sign * 1e-306, side).unwrap()[1];
        near(c.point(t).y, on_form, "from [0, 710]");
    }
}

/// PF7103: what the maps are for: a hyperbola's point at a parameter is its form's at the mapped
/// one and back, on the arc of two neighbouring doubles (ends 1.2e-4 mm apart, which the map
/// used to swap) and on the wide flat one whose ends came back at infinity.
#[test]
fn a_hyperbola_s_form_meets_its_curve_at_both_ends() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for (a, b, over) in [
        (1.0, 1.0, ext(25.0, 25.0_f64.next_up())),
        (1e-3, 2e-12, ext(-40.0, 40.0)),
    ] {
        let c: Curve = Hyperbola::new(f, mm(a), mm(b), Sense::Forward)
            .unwrap()
            .into();
        let form = c.nurbs_form(over).unwrap();
        let d = form.curve.domain();
        for (t, s, side) in [
            (over.min(), d.min(), Approach::Above),
            (over.max(), d.max(), Approach::Below),
        ] {
            let on_form = |s: f64| Point3::from(form.curve.point(s, side).unwrap());
            assert_eq!(on_form(s), c.point(t));
            assert_eq!(on_form(form.map.to_form(t)), c.point(t));
            assert_eq!(c.point(form.map.from_form(s)), on_form(s));
        }
    }
}
