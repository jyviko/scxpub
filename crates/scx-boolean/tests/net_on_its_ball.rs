// Written for solidcorex. Apache-2.0.
//! A ball given as a net met with a narrow ring of the same ball (rows `PF6508`, `PF6194`). With
//! geometry promotion on, the net is read as the ball it is proved to be and the two faces are
//! one surface; with it off the net is a net and the general intersection answers.
//!
//! **Truth.** The part of the ball of radius `r` between the heights `a` and `b` is
//! `pi (r^2 (b - a) - (b^3 - a^3) / 3)`.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

const R: f64 = 14.2;

fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, off: bool) -> Result<Brep, BooleanError> {
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(off);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|d| d.body)
}

/// The ball about the origin as a net, and the part of the analytic one between two heights.
fn ball_and_ring([low, high]: [f64; 2]) -> (Brep, Brep) {
    let (doc, mm) = (Document::default(), Length::from_mm);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&frame, mm(R), &doc).unwrap().body;
    let at = Frame::new(Point3::new(-20.0, -20.0, low), Vec3::Z, Vec3::X).unwrap();
    let slab = block(&at, [mm(40.0), mm(40.0), mm(high - low)], &doc)
        .unwrap()
        .body;
    let ring = run(&ball, &slab, BooleanOp::Intersect, Proofs::Prove, false).unwrap();
    (scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body, ring)
}
