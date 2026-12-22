// Written for solidcorex. Apache-2.0.
//! PF6533 (from SolidCraft failing-964 [43]): a round-bottomed slot cut down into a sheet
//! whose top is a spline wall, the slot's bottom arc ending a rounding (`1e-9`) under that
//! wall, where the slot's straight sides begin. The certified curve-surface search meets the
//! arc with the wall at the arc's end, without a sign change; the hit held a `uv` further
//! along the wall than the end's foot, and the vertex there recorded the distance between.
//!
//! The sheet is 400 long, its top one cubic arch, extruded 1 deep. The slot runs over the top
//! half of the depth: a half disc of diameter about 0.5 whose chord joins two points `1e-9`
//! under the arch, and above it a band 1 high, clear of the arch.
//!
//! Truth in closed form: the arch's control points sit evenly in `x`, so `x` is linear in its
//! parameter, the area under it is its width times the mean of its control heights, and its
//! piece over the slot has the heights of its blossom. The cut takes, over the depth 0.5, the
//! half disc under the chord and the arch's rise over the chord.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const HALF: f64 = 200.0;
/// The sheet's arch: control heights, evenly in `x` over `[-200, 200]`.
const ARCH: [f64; 4] = [1.0, 2.0, 1.5, 1.0];
/// The slot's width in `x` and where it starts in the arch's parameter (`x = 100`).
const WIDTH: f64 = 0.5;
const T0: f64 = 0.75;
/// How far under the arch the ends of the slot's bottom arc lie.
const UNDER: f64 = 1e-9;

/// The blossom of the cubic with control heights `y` at `(a, b, c)`: the control heights of
/// its piece over `[s, t]` are those at `(s, s, s), (s, s, t), (s, t, t), (t, t, t)`.
fn blossom(y: [f64; 4], [a, b, c]: [f64; 3]) -> f64 {
    let lerp = |p: f64, q: f64, t: f64| p + (q - p) * t;
    let one = [
        lerp(y[0], y[1], a),
        lerp(y[1], y[2], a),
        lerp(y[2], y[3], a),
    ];
    let two = [lerp(one[0], one[1], b), lerp(one[1], one[2], b)];
    lerp(two[0], two[1], c)
}

fn extruded(segs: Vec<Segment>, from: f64, to: f64) -> Brep {
    let d = Document::default();
    let r = Region::new(segs, vec![], d.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    extrude(
        &r,
        &frame,
        Span::new(Length::from_mm(from), Length::from_mm(to)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn sheet() -> Brep {
    let [y0, y1, y2, y3] = ARCH;
    let at = |k: f64, y: f64| Point2::new(-HALF + 2.0 * HALF * k / 3.0, y);
    let (p0, p1, p2, p3) = (at(0.0, y0), at(1.0, y1), at(2.0, y2), at(3.0, y3));
    extruded(
        vec![
            Segment::line(Point2::new(-HALF, 0.0), Point2::new(HALF, 0.0)),
            Segment::line(Point2::new(HALF, 0.0), p3),
            Segment::cubic(p3, p2, p1, p0),
            Segment::line(p0, Point2::new(-HALF, 0.0)),
        ],
        0.0,
        1.0,
    )
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// Both modes cut the slot to its volume, Full clean, and no vertex of the cut records more
/// than the resolution's coincidence: the record's vertex stood `0.0325` off.
#[test]
fn a_slot_whose_bottom_arc_ends_under_a_spline_wall_records_no_wide_vertex() {
    let (s, t) = (T0, T0 + WIDTH / (2.0 * HALF));
    let y = [[s, s, s], [s, s, t], [s, t, t], [t, t, t]].map(|abc| blossom(ARCH, abc));
    let x0 = -HALF + 2.0 * HALF * T0;
    let p = Point2::new(x0, y[0] - UNDER);
    let q = Point2::new(x0 + WIDTH, y[3] - UNDER);
    let up = Point2::new(0.0, 1.0);
    let (p1, q1) = (
        Point2::new(p.x + up.x, p.y + up.y),
        Point2::new(q.x + up.x, q.y + up.y),
    );
    let centre = Point2::new((p.x + q.x) / 2.0, (p.y + q.y) / 2.0);
    let b = extruded(
        vec![
            Segment::arc(centre, p, q, Sense::Forward),
            Segment::line(q, q1),
            Segment::line(q1, p1),
            Segment::line(p1, p),
        ],
        0.5,
        1.0,
    );
    let half_disc = std::f64::consts::PI * (q - p).length_squared() / 8.0;
    assert!((volume(&b) - 0.5 * (half_disc + WIDTH)).abs() <= 1e-9);
    let a = sheet();
    let mean = |y: [f64; 4]| y.iter().sum::<f64>() / 4.0;
    let rise = WIDTH * (mean(y) - (y[0] + y[3]) / 2.0 + UNDER);
    let want = 2.0 * HALF * mean(ARCH) - 0.5 * (half_disc + rise);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let c = boolean(&a, &b, BooleanOp::Subtract, &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
            .body;
        for v in c.vertices() {
            let acc = v.accuracy().map_or(0.0, |r| r.acc.length().mm());
            assert!(acc <= 1e-5, "{proofs:?}: {:?} records {acc:e}", v.point());
        }
        let report = scx_check::check(&c, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(report.list.is_empty(), "{proofs:?}: {:?}", report.list);
        let got = volume(&c);
        assert!((got - want).abs() <= 1e-7, "{proofs:?}: {got} vs {want}");
    }
}
