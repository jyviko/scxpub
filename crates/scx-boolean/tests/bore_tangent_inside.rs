// Written for solidcorex. Apache-2.0.
//! A block 100 x 60 x 20 less a bore of radius 8, 5 deep, and a bore of radius 3 at (5, 0), 12
//! deep, tangent to the wider one's wall from inside; the narrow bore filled by its own cylinder.
//! The plug stands 5 up into the wide bore, touching its wall along a line: `120000 - 275 pi`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed form the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// The cylinders' seams, as the recorded operands have them: off the touch line.
const SEAM: f64 = -35.13;

fn cyl(c: [f64; 3], r: f64, h: f64) -> Brep {
    let (sin, cos) = SEAM.to_radians().sin_cos();
    let f = Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos, sin, 0.0),
    )
    .unwrap();
    cylinder(
        &f,
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{op:?}: {e}"))
        .body
}

/// The plug filling a bore tangent inside a wider, shallower one joins into one solid, the
/// touch line kept (radial contacts), the volume the closed form's.
#[test]
fn a_plug_filling_a_bore_tangent_inside_a_wider_one_joins() {
    let f = Frame::new(
        Point3::new(-50.0, -30.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let slab = block(
        &f,
        [100.0, 60.0, 20.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let part = run(&slab, &cyl([0.0, 0.0, 15.0], 8.0, 6.0), BooleanOp::Subtract);
    let part = run(&part, &cyl([5.0, 0.0, 8.0], 3.0, 13.0), BooleanOp::Subtract);
    let out = run(&part, &cyl([5.0, 0.0, 8.0], 3.0, 12.0), BooleanOp::Union);
    let doc = Document::default();
    scx_check::contract(&out, &mut PlainCx::new().cx(&doc), Contacts::Radial).unwrap();
    let v = scx_mass::volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = 120_000.0 - 275.0 * PI;
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}
