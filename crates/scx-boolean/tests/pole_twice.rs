// Written for solidcorex. Apache-2.0.
//! PF7889, the pin's #37341 (tangency-labs/solidcraft#37179): two balls of one size on one centre,
//! each less a wedge about the centre's upright, joined. The first ball's poles lie level, so its
//! wedge's side runs through one of them and leaves a face that passes the pole twice, its
//! seam between. That was refused as a horn torus's pole is. Volumes are the ball's by angle.

#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude, sphere};

/// The wedge of `wide` degrees from `from` about z, past the ball on every side.
fn wedge(from: f64, wide: f64) -> Brep {
    let doc = Document::default();
    let rim = |deg: f64| {
        let (s, c) = deg.to_radians().sin_cos();
        Point2::new(1200.0 * c, 1200.0 * s)
    };
    let axis = Point2::new(0.0, 0.0);
    let [p, q, r] = [0.0, 0.5, 1.0].map(|k| rim(from + wide * k));
    let sides = [(axis, p), (p, q), (q, r), (r, axis)]
        .map(|(from, to)| Segment::line(from, to))
        .to_vec();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(-600.0), Length::from_mm(1000.0));
    extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp, proofs: Proofs) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(a, b, how, &mut cx)
        .unwrap_or_else(|e| panic!("{how:?} {proofs:?}: {e:?}"))
        .body;
    let report = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{how:?} {proofs:?}: {report:?}"
    );
    got
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The first ball lacks 270 to 360 degrees, the second 210 to 270 and `over` more: the join lacks
/// the `over` both do, the common part `150`, and each less the other what the other lacks alone.
#[test]
fn balls_cut_through_a_pole_join_meet_and_part() {
    let over = 6.466_183_944_991_77_f64;
    let ball = |z: Vec3, x: Vec3| {
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
        sphere(&f, Length::from_mm(120.0), &Document::default())
            .unwrap()
            .body
    };
    let level = ball(Vec3::X, Vec3::new(0.0, FRAC_1_SQRT_2, -FRAC_1_SQRT_2));
    let (s, c) = 237.526_f64.to_radians().sin_cos();
    let upright = ball(Vec3::Z, Vec3::new(c, s, 0.0));
    let degree = 4.0 / 3.0 * PI * 120.0_f64.powi(3) / 360.0;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let a = op(&level, &wedge(270.0, 90.0), BooleanOp::Subtract, proofs);
        let b = op(
            &upright,
            &wedge(210.0, 60.0 + over),
            BooleanOp::Subtract,
            proofs,
        );
        for (p, q, how, degrees) in [
            (&a, &b, BooleanOp::Union, 360.0 - over),
            (&b, &a, BooleanOp::Union, 360.0 - over),
            (&a, &b, BooleanOp::Intersect, 210.0),
            (&b, &a, BooleanOp::Intersect, 210.0),
            (&a, &b, BooleanOp::Subtract, 60.0),
            (&b, &a, BooleanOp::Subtract, 90.0 - over),
        ] {
            let (v, want) = (vol(&op(p, q, how, proofs)), degrees * degree);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{how:?} {proofs:?}: {v}, want {want}"
            );
        }
    }
}
