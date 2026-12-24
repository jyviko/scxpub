// Written for solidcorex. Apache-2.0.
//! A rod within the resolution of a post that carries a slanted flange (PF8128): the walls are a hair apart, or
//! sunk a hair into each other, up to the flange, and the flange cuts the rod all the way round.
//!
//! The flange's cut of the rod and the rim where the flange meets the post pass each other by the hair over the cosine
//! of the slant, past the resolution where the flange is steep. The volumes are closed forms: both cylinders of radius
//! `R` end on one plane, and each piece between two levels and the plane is the section times its axis's length.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

const R: f64 = 5.0;
/// Where the flange's underside meets the line on the post nearest the rod.
const LEVEL: f64 = 20.0;
/// Half the flange's side, and its thickness.
const HALF: f64 = 300.0;
const THICK: f64 = 20.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rod(x: f64, [from, to]: [f64; 2], turn: f64) -> Brep {
    let seam = Vec3::new(turn.cos(), turn.sin(), 0.0);
    let frame = Frame::new(Point3::new(x, 0.0, from), Vec3::Z, seam).unwrap();
    made::cylinder(&frame, mm(R), mm(to - from), &Document::default())
        .unwrap()
        .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<Brep, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx);
    done.map(|d| d.body).map_err(|e| format!("{e:?}"))
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-13).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::volume(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// The flange through `(R, 0, LEVEL)`, its underside falling `slope` a unit away from the post, on its post, the post's
/// seam `turn` round from the rod; and their volume.
fn flanged(slope: f64, turn: f64) -> (Brep, f64) {
    let l = slope.hypot(1.0);
    let up = Vec3::new(slope / l, 0.0, 1.0 / l);
    let along = Vec3::new(1.0 / l, 0.0, -slope / l);
    let side = up.cross(along);
    let corner = Point3::new(R, 0.0, LEVEL) - along * HALF - side * HALF;
    let flange = made::block(
        &Frame::new(corner, up, along).unwrap(),
        [mm(2.0 * HALF), mm(2.0 * HALF), mm(THICK)],
        &Document::default(),
    )
    .unwrap()
    .body;
    // the post ends inside the flange
    let post = rod(0.0, [-20.0, LEVEL + (2.0 * R * slope).max(0.0) + 5.0], turn);
    let body = run(&post, &flange, BooleanOp::Union, Proofs::Prove).unwrap();
    let below = LEVEL + R * slope + 20.0;
    let v = 4.0 * HALF * HALF * THICK + PI * R * R * below;
    assert!((volume(&body) - v).abs() < 1e-9 * v);
    (body, v)
}

/// One solid of the exact volume, to what the result records as left out, that the full check passes.
fn holds(of: &str, body: Result<Brep, String>, want: f64) -> Option<String> {
    let b = match body {
        Ok(b) => b,
        Err(e) => return Some(format!("{of}: {e}")),
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(&b, &mut cx, Scope::Full).unwrap();
    let solids = b.regions().filter(|r| r.is_solid()).count();
    let off = (volume(&b) - want).abs();
    let left_out: f64 = b.removed().iter().map(|r| r.bound).sum();
    (!found.is_clean() || solids != 1 || off > left_out + 1e-12 * want)
        .then(|| format!("{of}: {solids} solids, {off:e} off, {left_out:e} left out, {found:?}"))
}

/// The three operations of the post with its seam `turn` round and a rod `d` off it with its seam at `seam`, one operand
/// order in each proof mode, against the closed forms.
fn wrong(degrees: f64, turn: f64, seam: f64, d: f64) -> Vec<String> {
    let slope = degrees.to_radians().tan();
    let (post, of_post) = flanged(slope, turn);
    let foot = LEVEL - (2.0 * R * slope).max(0.0) - 20.0;
    let top = LEVEL - (2.0 * R * slope).min(0.0) + 5.0;
    let of_rod = PI * R * R * (top - foot);
    // the flange's underside is `LEVEL - (R + d) slope` over the rod's axis
    let both = PI * R * R * (top - LEVEL + (R + d) * slope);
    let b = rod(2.0 * R + d, [foot, top], seam);
    let one = of_post + of_rod - both;
    let mut out = Vec::new();
    for (op, ab, ba) in [
        (BooleanOp::Union, one, one),
        (BooleanOp::Subtract, of_post - both, of_rod - both),
        (BooleanOp::Intersect, both, both),
    ] {
        let of = format!("{degrees} degrees, {d:e}, seams {turn} {seam}, {op:?}");
        out.extend(holds(&of, run(&post, &b, op, Proofs::Prove), ab));
        let of = format!("{of}, swapped");
        out.extend(holds(&of, run(&b, &post, op, Proofs::Sample), ba));
    }
    out
}

/// Gaps and overlaps under the resolution, either rod's seam on the line where the two are nearest or away from it.
#[test]
fn a_flange_cuts_a_rod_that_all_but_touches_its_post() {
    let mut bad = Vec::new();
    for degrees in [-73.0, 45.0, 73.0, 85.0] {
        for turn in [0.0, 1.0] {
            for d in [1e-6, 5e-6, 9e-6, -5e-6, -9e-6] {
                for seam in [1.0, PI] {
                    bad.extend(wrong(degrees, turn, seam, d));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

/// The post's seam 1.5e-3 beside the line it touches the rod along, inside the overlap: the flange's cut follows the
/// post's rim through the line's end and the seam's.
#[test]
fn a_seam_beside_the_touch_leaves_the_flanges_cut_whole() {
    let bad: Vec<String> = [-73.0, 73.0, 85.0]
        .into_iter()
        .flat_map(|degrees| wrong(degrees, 3e-4, 1.0, -9e-6))
        .collect();
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}
