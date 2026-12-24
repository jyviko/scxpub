// Written for solidcorex. Apache-2.0.
//! PF8328, the pin's #37341 with nets: two balls of radius 6 on one centre, their poles in
//! different places, each less a quarter wedge about the centre's upright, one or both turned to
//! NURBS, joined. Volumes are the ball's by angle.

#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

/// The turns of the first ball about z, y and z in degrees, the wedges' first sides, and the
/// degrees of the join.
const TURNS: [([f64; 3], [f64; 2], f64); 6] = [
    ([90.0, 90.0, 40.0], [60.0, 160.0], 360.0),
    ([210.0, 90.0, 200.0], [45.0, 120.0], 345.0),
    ([300.0, 90.0, 150.0], [75.0, 160.0], 355.0),
    ([300.0, 30.0, 150.0], [75.0, 160.0], 355.0),
    ([240.0, 90.0, 150.0], [60.0, 160.0], 360.0),
    ([300.0, 50.0, 200.0], [45.0, 135.0], 360.0),
];

fn about_z(v: Vec3, deg: f64) -> Vec3 {
    let (s, c) = deg.to_radians().sin_cos();
    Vec3::new(c * v.x - s * v.y, s * v.x + c * v.y, v.z)
}

fn about_y(v: Vec3, deg: f64) -> Vec3 {
    let (s, c) = deg.to_radians().sin_cos();
    Vec3::new(c * v.x + s * v.z, v.y, c * v.z - s * v.x)
}

/// The ball turned by `turns`, less the quarter from `from` degrees about z.
fn cut_ball(turns: [f64; 3], from: f64, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let turned = |v| about_z(about_y(about_z(v, turns[0]), turns[1]), turns[2]);
    let frame = Frame::new(origin, turned(Vec3::Z), turned(Vec3::X)).unwrap();
    let ball = sphere(&frame, Length::from_mm(6.0), &doc).unwrap().body;
    let low = Point3::new(0.0, 0.0, -40.0);
    let side = Frame::new(low, Vec3::Z, about_z(Vec3::X, from)).unwrap();
    let quarter = block(&side, [60.0, 60.0, 80.0].map(Length::from_mm), &doc);
    joined(&ball, &quarter.unwrap().body, BooleanOp::Subtract, proofs).unwrap()
}

fn joined(a: &Brep, b: &Brep, how: BooleanOp, proofs: Proofs) -> Result<Brep, String> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(a, b, how, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    let report = scx_check::check(&got, &mut cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    if report.is_clean() && report.class == Class::Solid {
        Ok(got)
    } else {
        Err(format!("{report:?}"))
    }
}

fn vol(b: &Brep) -> f64 {
    let (accuracy, stop) = (RelAccuracy::new(1e-10).unwrap(), Stop::new());
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

#[test]
fn look_pole_nets_sample() {
    look(Proofs::Sample);
}

#[test]
fn look_pole_nets_prove() {
    look(Proofs::Prove);
}

fn look(proofs: Proofs) {
    {
        for (i, (turns, [p, q], degrees)) in TURNS.into_iter().enumerate() {
            let a = cut_ball(turns, p, proofs);
            let b = cut_ball([0.0; 3], q, proofs);
            let twin = |x: &Brep| scx_bodyq::nurbs_twin(x, &[]).unwrap().body;
            let (na, nb) = (twin(&a), twin(&b));
            for (name, x, y) in [
                ("a b", &a, &b),
                ("b a", &b, &a),
                ("na b", &na, &b),
                ("a nb", &a, &nb),
                ("na nb", &na, &nb),
                ("nb a", &nb, &a),
                ("b na", &b, &na),
                ("nb na", &nb, &na),
            ] {
                let at = std::time::Instant::now();
                let got = joined(x, y, BooleanOp::Union, proofs);
                let took = at.elapsed().as_secs_f64();
                let want = degrees * 0.8 * PI;
                match got {
                    Ok(s) => println!(
                        "LOOK {proofs:?} {i} {name}: rel {:e} faces {} {took:.1}s",
                        vol(&s) / want - 1.0,
                        s.faces().count()
                    ),
                    Err(e) => println!(
                        "LOOK {proofs:?} {i} {name}: {} {took:.1}s",
                        &e[..e.len().min(330)]
                    ),
                }
            }
        }
    }
}
