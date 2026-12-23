// Written for solidcorex. Apache-2.0.
//! A loft whose base rim dips in between two corners, against a block whose face holds those
//! corners (row PF7363).
//!
//! The loft runs from the square of half-size 10 on `z = 0`, its `-y` side an arc dipping in
//! by `dip`, to the square of half-size 13 on `z = 20`. The plane `y = -10` leaves the wall
//! over the arc at the one corner and meets it again at the other, up to 20 dip / (3 + dip)
//! above the base between them. The face pair's trace read that section as none, its two ends
//! being corners of the wall, where the block lay past the plane: every operation failed
//! (`classify_seeds`). With the block before the plane they were right, and are held too.
//!
//! **Truth.** With the arc's point `(x(t), -10 + d(t))` and the wall ruled, the wall is
//! `y = -10 + (1 - s) d(t) - 3 s` at the height `20 s`, over `x = (1 - s) x(t) + s (26 t - 13)`.
//! What the loft holds before the plane is the double integral of `(-10 - y) dx` over
//! `s > d / (3 + d)`, a cubic in `s` integrated exactly, by Simpson's rule in `t`; the whole
//! loft is the frustum of squares, 10640, less the same integral of `(1 - s) d dx`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_make::block;
use scx_make::loft::{Loft, Section, loft};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn dipped(dip: f64) -> Brep {
    let square = |h: f64| [[-h, -h], [h, -h], [h, h], [-h, h]].map(|[x, y]| Point2::new(x, y));
    let sides = |p: [Point2; 4]| {
        (0..4)
            .map(|k| Segment::line(p[k], p[(k + 1) % 4]))
            .collect()
    };
    let low = square(10.0);
    let mut base: Vec<Segment> = sides(low);
    let r = (100.0 + dip * dip) / (2.0 * dip);
    base[0] = Segment::arc(
        Point2::new(0.0, dip - 10.0 - r),
        low[0],
        low[1],
        Sense::Reversed,
    );
    let doc = Document::default();
    loft(
        &[
            Section::new(frame([0.0; 3]), base),
            Section::new(frame([0.0, 0.0, 20.0]), sides(square(13.0))),
        ],
        &Loft::new(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The volumes of the whole loft and of its part before `y = -10` (module docs).
fn truth(dip: f64) -> [f64; 2] {
    let r = (100.0 + dip * dip) / (2.0 * dip);
    let half = fmath::asin(10.0 / r);
    let (w, rise) = (fmath::cos(half), 10.0 * fmath::tan(half));
    // the arc's point as (x, d) and dx/dt, a rational quadratic over [-10, 0], [0, rise], [10, 0]
    let arc = |t: f64| {
        let b = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t];
        let db = [-2.0 * (1.0 - t), 2.0 * (1.0 - 2.0 * t) * w, 2.0 * t];
        let (s, ds) = (b[0] + b[1] + b[2], db[0] + db[1] + db[2]);
        let (x, dx) = (10.0 * (b[2] - b[0]), 10.0 * (db[2] - db[0]));
        (rise * b[1] / s, (dx * s - x * ds) / (s * s))
    };
    // the integral over s in [lo, 1] of (a + b s)(c + e s)
    let quad = |lo: f64, [a, b, c, e]: [f64; 4]| {
        let at = |s: f64| a * c * s + (a * e + b * c) * s * s / 2.0 + b * e * s * s * s / 3.0;
        at(1.0) - at(lo)
    };
    let n = 2000_u32;
    let mut sums = [0.0; 2];
    for k in 0..=n {
        let (d, dx) = arc(f64::from(k) / f64::from(n));
        let weight = match k {
            0 => 1.0,
            _ if k == n => 1.0,
            _ if k % 2 == 1 => 4.0,
            _ => 2.0,
        } / (3.0 * f64::from(n));
        sums[0] += weight * quad(0.0, [d, -d, dx, 26.0 - dx]);
        sums[1] += weight * quad(d / (3.0 + d), [-d, 3.0 + d, dx, 26.0 - dx]);
    }
    [10640.0 - 20.0 * sums[0], 20.0 * sums[1]]
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_block_on_the_line_of_a_dipping_rims_corners_cuts_the_loft_along_the_wall() {
    for dip in [0.01, 0.2, 2.0] {
        let [whole, before] = truth(dip);
        let body = dipped(dip);
        let doc = Document::default();
        for (y, deep, holds) in [(-10.0, 40.0, whole - before), (-40.0, 30.0, before)] {
            let block = block(
                &frame([-40.0, y, -5.0]),
                [80.0, deep, 40.0].map(Length::from_mm),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap()
            .body;
            let full = 80.0 * deep * 40.0;
            for (what, a, b, op, want) in [
                ("cut", &body, &block, BooleanOp::Subtract, whole - holds),
                ("wedge", &block, &body, BooleanOp::Subtract, full - holds),
                ("common", &body, &block, BooleanOp::Intersect, holds),
                ("common ba", &block, &body, BooleanOp::Intersect, holds),
                (
                    "union",
                    &body,
                    &block,
                    BooleanOp::Union,
                    full + whole - holds,
                ),
                (
                    "union ba",
                    &block,
                    &body,
                    BooleanOp::Union,
                    full + whole - holds,
                ),
            ] {
                let what = format!("dip {dip} y {y} {what}");
                let out = boolean(a, b, op, &mut PlainCx::new().cx(&doc))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let got = volume(&out);
                assert!((got - want).abs() <= 1e-8 * want, "{what}: {got} {want}");
                scx_check::contract(&out, &mut PlainCx::new().cx(&doc), Contacts::Refused)
                    .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
            }
        }
    }
}
