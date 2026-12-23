// Written for solidcorex. Apache-2.0.
//! Row `PF6388`: an edge that touches a face beside its own end, the end a corner on the face's
//! rim.
//!
//! A cylinder of radius 10 is cut flat, its wall ending at `y = s`. A bar with a square ridge
//! lies across it, the ridge along `y` at `x = 10`: it touches the wall at `y = 0` and ends at
//! `y = s`, on the wall's rim, `s^2 / 20` off it.

#![allow(clippy::unwrap_used, clippy::panic)]
// The closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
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

/// The cylinder cut by the plane through its wall at `y = s`, `out` the way out of the cut, a
/// unit vector in the plane `z = 0`; and its volume.
fn cut_disc(s: f64, out: [f64; 2]) -> (Brep, f64) {
    let at = Point3::new((R * R - s * s).sqrt(), s, -1.0);
    let n = Vec3::new(out[0], out[1], 0.0);
    let along = Vec3::Z.cross(n);
    let body = with_cx(|cx| {
        // the seam away from the ridge
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::Z,
            Vec3::new(-0.8, -0.6, 0.0),
        )
        .unwrap();
        let disc = cylinder(&f, mm(R), mm(H), cx.doc).unwrap().body;
        let f = Frame::new(at + along * -40.0, Vec3::Z, along).unwrap();
        // the block's x runs along the cut, its y along z cross x
        let y = Vec3::Z.cross(along);
        let f = if y.dot(n) > 0.0 {
            f
        } else {
            Frame::new(at + along * 40.0, Vec3::Z, along * -1.0).unwrap()
        };
        let off = block(&f, [80.0, 40.0, H + 2.0].map(mm), cx.doc)
            .unwrap()
            .body;
        boolean(&disc, &off, BooleanOp::Subtract, cx).unwrap().body
    });
    let d = at.x * out[0] + at.y * out[1];
    let gone = R * R * (d / R).acos() - d * (R * R - d * d).sqrt();
    (body, H * (core::f64::consts::PI * R * R - gone))
}

/// The bar, its ridge along `y` at `x = R`, half way up the cylinder, ending at `y = s`.
fn bar(s: f64) -> Brep {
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
        Point3::new(R, s, H / 2.0),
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

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<NoItems>, BooleanError> {
    with_cx(|cx| boolean(a, b, op, cx))
}

/// The ridge's touch is a place of the bodies' own however near the corner (the wall touches the
/// bar's ridge at a point, no edge of the disc runs along it), so nothing moves to the corner:
/// each result is the closed form's.
#[test]
fn a_ridge_touching_a_wall_beside_the_wall_s_rim_keeps_the_closed_forms_volumes() {
    for s in [1e-3, 5e-3, 2e-2, 0.2] {
        for out in [[0.0, 1.0], [0.8, 0.6]] {
            let ((disc, v), bar) = (cut_disc(s, out), bar(s));
            let whole = DEEP * DEEP * (s + BACK);
            for (op, a, b, truth) in [
                (BooleanOp::Union, &disc, &bar, v + past(s)),
                (BooleanOp::Subtract, &disc, &bar, v - whole + past(s)),
                (BooleanOp::Subtract, &bar, &disc, past(s)),
                (BooleanOp::Intersect, &disc, &bar, whole - past(s)),
            ] {
                let done = run(a, b, op).unwrap_or_else(|e| panic!("{out:?} {s} {op:?}: {e}"));
                let got = vol(&done.body);
                assert!(
                    (got - truth).abs() < 1e-9,
                    "{out:?} {s} {op:?}: {got} against {truth}"
                );
            }
        }
    }
}
