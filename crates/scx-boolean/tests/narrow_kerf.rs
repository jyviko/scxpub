// Written for solidcorex. Apache-2.0.
//! Row `PF7630` (PR #328): a saw kerf `2e-5` wide, twice the resolution, sunk half way down a
//! rod by a blade leaning `0.001` off the rod's axis. The blade's end face crosses the rod's wall
//! all but square to it, over a height under the zone, in two short arcs; read as two lines along
//! the wall they left the blade's end by up to `1e-2`. The rod less the blade is one solid, checks
//! Full clean, and has lost the blade's width times the area of its middle plane inside the rod.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

const R: f64 = 2.0;
const HALF: f64 = 3.0;
const WIDTH: f64 = 2e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The integral of the chord `2 sqrt(R^2 - x^2)` from 0 to `x`.
fn under(x: f64) -> f64 {
    x * ((R - x) * (R + x)).sqrt() + R * R * fmath::asin(x / R)
}

fn kerf(proofs: Proofs, at: f64, slope: f64) {
    let name = format!("{proofs:?} at {at} slope {slope}");
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let base = Frame::new(Point3::new(0.0, 0.0, -HALF), Vec3::Z, Vec3::X).unwrap();
    let rod = cylinder(&base, mm(R), mm(2.0 * HALF), &doc).unwrap().body;
    let len = fmath::hypot(slope, 1.0);
    let z = Vec3::new(slope / len, 0.0, 1.0 / len);
    let x = Vec3::new(1.0 / len, 0.0, -slope / len);
    let corner = Point3::new(at, 0.0, 0.0) - x * (0.5 * WIDTH) - Vec3::Y * 2.5;
    let frame = Frame::new(corner, z, x).unwrap();
    let blade = block(&frame, [mm(WIDTH), mm(5.0), mm(5.0)], &doc)
        .unwrap()
        .body;
    let cut = boolean(&rod, &blade, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"))
        .body;
    let found = scx_check::check(&cut, &mut cx, Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid, "{name}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
    let v = volume(
        &cut,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    // The blade's middle plane runs from `x = at` at height 0 to `x = at + slope HALF` at the
    // rod's top; the terms odd in the width cancel, and those cubic in it are under 1e-14.
    let area = (under(at + slope * HALF) - under(at)) * len / slope;
    let want = core::f64::consts::PI * R * R * 2.0 * HALF - WIDTH * area;
    assert!(
        (v - want).abs() <= 2e-9,
        "{name}: {v} against {want}, the kerf {}",
        WIDTH * area
    );
}

#[test]
fn a_kerf_twice_the_resolution_wide_ends_square_in_a_rod() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for at in [0.0, 0.7] {
            for slope in [-0.001, 0.001] {
                kerf(proofs, at, slope);
            }
        }
    }
}
