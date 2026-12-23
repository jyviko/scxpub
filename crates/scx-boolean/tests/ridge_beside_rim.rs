// Written for solidcorex. Apache-2.0.
//! A bar's sharp edge touching a cylinder's wall beside the wall's end (row `PF6930`).
//!
//! A cylinder of radius 10 is cut flat, its wall ending at `y = s`. A bar with a square ridge
//! lies across it, the ridge along `y` at `x = 10`: it touches the wall at `y = 0` and ends at
//! `y = s`, `s^2 / 20` off the wall. Past the touch the ridge stands out of the wall on both
//! sides: over `y < 0` by up to 1.34 mm, over `0 < y < s` by up to `s^2 / 20`, which is under
//! the resolution (1e-5) where `s` is under 1.414e-2. There the short run is no feature and
//! the wall passes over it; past it the run is cut like the long one. The union used to keep
//! the short run as a slit in the wall, and `s` from 1.36e-2 was refused as a defect.

#![allow(clippy::unwrap_used, clippy::panic)]
// The closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Finding, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cylinder, extrude};

const R: f64 = 10.0;
/// The cylinder's height, the ridge's halfway up it.
const H: f64 = 10.0;
/// The bar runs from `y = -BACK`, and is `DEEP` deep under its ridge.
const BACK: f64 = 5.0;
const DEEP: f64 = 4.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The cylinder about the line `x = ox`, its part past `y = s` cut off; and its volume.
fn cut_disc(ox: f64, s: f64) -> (Brep, f64) {
    let body = with_cx(|cx| {
        // the seam away from the ridge
        let seam = Vec3::new(-0.8, -0.6, 0.0);
        let f = Frame::new(Point3::new(ox, 0.0, 0.0), Vec3::Z, seam).unwrap();
        let disc = cylinder(&f, mm(R), mm(H), cx.doc).unwrap().body;
        let f = Frame::new(Point3::new(ox - 40.0, s, -1.0), Vec3::Z, Vec3::X).unwrap();
        let off = block(&f, [80.0, 40.0, H + 2.0].map(mm), cx.doc)
            .unwrap()
            .body;
        boolean(&disc, &off, BooleanOp::Subtract, cx).unwrap().body
    });
    let gone = R * R * (s / R).acos() - s * (R * R - s * s).sqrt();
    (body, H * (core::f64::consts::PI * R * R - gone))
}

/// The bar, its ridge along `y` at `x = ox + R`, half way up the cylinder, ending at `y = s`.
fn bar(ox: f64, s: f64) -> Brep {
    let doc = Document::default();
    let p = [[0.0, 0.0], [-DEEP, DEEP], [-DEEP, -DEEP]].map(|[x, z]| Point2::new(x, z));
    let segs = vec![
        Segment::line(p[0], p[1]),
        Segment::line(p[1], p[2]),
        Segment::line(p[2], p[0]),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the profile's x along x and its y along z, swept along -y from y = s
    let f = Frame::new(
        Point3::new(ox + R, s, H / 2.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    extrude(&region, &f, Span::new(mm(0.0), mm(s + BACK)), &doc)
        .unwrap()
        .body
}

/// The bar's volume past the wall: its section there is a square triangle of height
/// `R - sqrt(R^2 - y^2)`, whose area is that height squared.
fn past(s: f64) -> f64 {
    let to = |y: f64| {
        2.0 * R * R * y
            - y * y * y / 3.0
            - R * (y * (R * R - y * y).sqrt() + R * R * (y / R).asin())
    };
    to(s) + to(BACK)
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The faces, edges and vertices of the union, `a - b`, `b - a` and the intersection, and the
/// solids of `b - a`.
type Counts = [[usize; 3]; 4];

/// The short run no feature: the wall whole beside the touch. `a - b` keeps the ridge's run
/// there, where the walls above and below the groove meet, as an edge of four fins.
const PASSED_OVER: Counts = [[7, 12, 8], [8, 19, 12], [4, 6, 4], [6, 12, 8]];
/// The short run cut like the long one: two faces more on the union, and a second sliver.
const CUT: Counts = [[9, 18, 11], [8, 20, 13], [8, 12, 7], [7, 14, 9]];

/// All four results at `s`: volumes at the closed forms, the faces, edges and vertices of
/// `counts`, and the Full check clean, but for the two results that truly meet themselves at
/// the touch where the short run is `cut`: they carry that one finding, there.
fn holds(ox: f64, s: f64, counts: Counts, cut: bool) {
    let ((disc, v), bar) = (cut_disc(ox, s), bar(ox, s));
    let whole = DEEP * DEEP * (s + BACK);
    let cases = [
        (BooleanOp::Union, &disc, &bar, v + past(s), false),
        (BooleanOp::Subtract, &disc, &bar, v - whole + past(s), cut),
        (BooleanOp::Subtract, &bar, &disc, past(s), cut),
        (BooleanOp::Intersect, &disc, &bar, whole - past(s), false),
    ];
    for ((op, a, b, truth, pinched), counts) in cases.into_iter().zip(counts) {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let tag = format!("x {ox} s {s} {op:?} of volume {truth} {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let body = boolean(a, b, op, &mut cx)
                .unwrap_or_else(|e| panic!("{tag}: {e}"))
                .body;
            let got = vol(&body);
            // the arithmetic's rounding, larger far from the origin
            let slack = 1e-9 * (1.0 + ox / 100.0);
            assert!((got - truth).abs() < slack, "{tag}: {got}");
            let n = [
                body.faces().count(),
                body.edges().count(),
                body.vertices().count(),
            ];
            assert_eq!(n, counts, "{tag}");
            let r = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(r.undecided.is_empty(), "{tag}: {r:?}");
            match (pinched, r.list.as_slice()) {
                (false, []) => {}
                (true, [Finding::VertexNotManifold { vertex, pieces: 2 }]) => {
                    let p = body.vertex(*vertex).unwrap().point();
                    let touch = Point3::new(ox + R, 0.0, H / 2.0);
                    assert!(p.distance(touch) < 1e-9, "{tag}: {p:?}");
                }
                (_, l) => panic!("{tag}: {l:?}"),
            }
        }
    }
}

#[test]
fn a_ridge_s_run_under_the_resolution_off_the_wall_leaves_no_slit() {
    for s in [1e-4, 1e-3, 5e-3, 1.1e-2, 1.2e-2, 1.355e-2] {
        holds(0.0, s, PASSED_OVER, false);
    }
}

/// Just under the resolution both of the ridge's slopes cut the wall beside the ridge, and
/// both cuts are the ridge.
#[test]
fn a_ridge_s_run_just_under_the_resolution_off_the_wall_builds() {
    for s in [1.36e-2, 1.38e-2, 1.4e-2, 1.414e-2] {
        holds(0.0, s, PASSED_OVER, false);
    }
}

#[test]
fn a_ridge_s_run_past_the_resolution_off_the_wall_is_cut() {
    for s in [1.4143e-2, 1.42e-2, 2e-2, 0.2, 1.0] {
        holds(0.0, s, CUT, true);
    }
}

#[test]
fn a_ridge_beside_a_wall_s_end_far_from_the_origin_builds_alike() {
    for s in [1e-3, 1.2e-2, 1.4e-2] {
        holds(2000.0, s, PASSED_OVER, false);
    }
    holds(2000.0, 1.42e-2, CUT, true);
}
