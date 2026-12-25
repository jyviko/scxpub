// Written for solidcorex. Apache-2.0.
//! A chamfer round the foot of a post whose round front runs into sides 10 and 60 degrees off its
//! ends' tangents (row `PF8740`). A side less than the fillet tangency off, 10 degrees, continues
//! the edge, and the chamfer ends square where the picked edge does; past it the vertex is a
//! corner, and the chamfer is cut by the side's plane. A side drawn at just 10 degrees was read
//! either way by the last bits of its tangent, so the same post at another size had another end.
//!
//! The post stands square on its plate, so the fill is a ring sector of height `r + d - q` at
//! distance `q` from the post's axis, `q` in `[r, r + d]`, and only how far it turns past the
//! front's ends differs.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn vol(b: &Brep) -> f64 {
    let mut scratch = scx_brep::op::Scratch::new();
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scratch,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The post's front has radius `r` over 120 degrees about +x; its sides leave the front's ends
/// `sides` degrees inside the tangents and meet behind. It stands on a plate turned 40 degrees
/// about the post's axis, so that no direction is an axis of the world.
fn post(r: f64, d: f64, sides: [f64; 2]) -> (Brep, EdgeId) {
    let doc = Document::default();
    let half = 60.0_f64.to_radians();
    let at = |a: f64| Point2::new(r * fmath::cos(a), r * fmath::sin(a));
    let (low, high) = (at(-half), at(half));
    let quarter = core::f64::consts::FRAC_PI_2;
    let (a0, a1) = (
        -half - quarter - sides[0].to_radians(),
        half + quarter + sides[1].to_radians(),
    );
    let (d0, d1) = (
        [fmath::cos(a0), fmath::sin(a0)],
        [fmath::cos(a1), fmath::sin(a1)],
    );
    // where the two sides' lines meet
    let w = [high.x - low.x, high.y - low.y];
    let s = (d1[0] * w[1] - d1[1] * w[0]) / (d1[0] * d0[1] - d0[0] * d1[1]);
    let back = Point2::new(low.x + d0[0] * s, low.y + d0[1] * s);
    let region = Region::new(
        vec![
            Segment::arc(Point2::new(0.0, 0.0), low, high, Sense::Forward),
            Segment::line(high, back),
            Segment::line(back, low),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let size = 12.0 * (r + d);
    let post = made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(-0.5 * size), mm(0.5 * size)),
        &doc,
    )
    .unwrap()
    .body;
    let turn = 40.0_f64.to_radians();
    let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let corner = Point3::new(0.0, 0.0, 0.0) + (z + x + z.cross(x)) * (-2.0 * size);
    let plate = made::block(
        &Frame::new(corner, z, x).unwrap(),
        [4.0 * size, 4.0 * size, 2.0 * size].map(mm),
        &doc,
    )
    .unwrap()
    .body;
    let mut plain = scx_brep::op::PlainCx::new();
    let body = scx_boolean::boolean(
        &post,
        &plate,
        scx_boolean::BooleanOp::Union,
        &mut plain.cx(&doc),
    )
    .unwrap()
    .body;
    let foot = body
        .edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (curve.point(interval.mid()) - Point3::new(r, 0.0, 0.0)).length() < 1e-6 * r
        })
        .unwrap()
        .id();
    (body, foot)
}

/// The volume a chamfer `d` on the foot of [`post`] adds, over `r` cubed.
fn added(r: f64, d: f64, sides: [f64; 2]) -> f64 {
    let (before, foot) = post(r, d, sides);
    let doc = Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let mut cx = plain.cx(&doc);
    let ask = BlendAsk {
        edges: vec![foot],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let after = blend(&before, &[ask], &mut cx).unwrap().done.body;
    let report = scx_check::check(&after, &mut cx, Scope::Full).unwrap();
    assert!(report.is_clean(), "r {r} d {d} sides {sides:?}: {report:?}");
    (vol(&after) - vol(&before)) / (r * r * r)
}

/// The fill for `r = 1`: over the front's 120 degrees, less at each end `cut` degrees off its
/// tangent what the side's plane, carried out, takes. That plane is at `cos(cut)` from the axis,
/// so at distance `q` it stands `acos(cos(cut) / q) - cut` inside the front's end. `None` is a
/// square end.
fn fill(d: f64, cuts: [Option<f64>; 2]) -> f64 {
    let n = 20_000;
    (0..n)
        .map(|i| {
            // `q = 1 + d u^2` takes the root out of the integrand at `q = 1`
            let u = (f64::from(i) + 0.5) / f64::from(n);
            let q = 1.0 + d * u * u;
            let lost: f64 = cuts
                .iter()
                .flatten()
                .map(|c| {
                    let c = c.to_radians();
                    fmath::acos(fmath::cos(c) / q) - c
                })
                .sum();
            (1.0 + d - q) * q * (120.0_f64.to_radians() - lost).max(0.0) * 2.0 * d * u
        })
        .sum::<f64>()
        / f64::from(n)
}

/// The body's net follows the cone to the accuracy it records, of some 1e-5 of these volumes; the
/// ends differ by more than a tenth of them.
fn is(got: f64, truth: f64, what: &str) {
    assert!(
        (got - truth).abs() < 1e-3 * truth,
        "{what}: {got}, not {truth}"
    );
}

#[test]
fn a_side_at_ten_degrees_ends_the_chamfer_square_at_every_size() {
    for d in [2.0, 8.0] {
        let square = fill(d, [None, Some(60.0)]);
        for side in [9.9, 10.0] {
            for r in [0.05, 0.15, 0.5, 1.5, 5.0] {
                let got = added(r, d * r, [side, 60.0]);
                is(got, square, &format!("r {r} d {d}r side {side}"));
            }
        }
    }
}

#[test]
fn a_side_past_ten_degrees_cuts_the_chamfer_by_its_plane() {
    for side in [10.000_001, 10.1, 12.0] {
        for r in [0.05, 0.5, 5.0] {
            let got = added(r, 8.0 * r, [side, 60.0]);
            let cut = fill(8.0, [Some(side), Some(60.0)]);
            is(got, cut, &format!("r {r} side {side}"));
        }
    }
}
