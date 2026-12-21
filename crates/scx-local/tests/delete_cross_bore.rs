// Written for solidcorex. Apache-2.0.
//! `delete_faces` of a bore another hole crosses: a block 60 x 40 x 20
//! less a bore r 4 along z through (30, 20) and a hole r 2 along x through y = 20, z = 10. The
//! bore's wall has two whole loops (its rims on the top and the bottom) and two mouths (where
//! the cross hole runs through it), both of the cross hole's wall, one surface. Deleted, the
//! top and bottom close over the rims and the cross hole's wall runs on through where the bore
//! was: the block less the cross hole alone, `60 40 20 - pi 2^2 60`, one shell, the cross
//! hole's wall one face.
#![allow(clippy::unwrap_used, clippy::panic)]

use crate::common;

use core::f64::consts::PI;

use common::{class, mm, rel, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::delete_faces;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The block less the bore and the cross hole.
fn crossed() -> Brep {
    let at =
        |o: [f64; 3], z: Vec3, x: Vec3| Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
    let block = with_cx(|cx| scx_make::block(&Frame::WORLD, [60.0, 40.0, 20.0].map(mm), cx))
        .unwrap()
        .body;
    let bore = with_cx(|cx| {
        scx_make::cylinder(
            &at([30.0, 20.0, -1.0], Vec3::Z, Vec3::X),
            mm(4.0),
            mm(22.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let cross = with_cx(|cx| {
        scx_make::cylinder(
            &at([-1.0, 20.0, 10.0], Vec3::X, Vec3::Y),
            mm(2.0),
            mm(62.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let b = with_cx(|cx| boolean(&block, &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&b, &cross, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

fn radius_of(b: &Brep, f: FaceId) -> Option<f64> {
    match b.face(f)?.surface() {
        Surface::Cylinder(c) => Some(c.radius().mm()),
        _ => None,
    }
}

#[test]
fn a_bore_a_hole_crosses_deletes_to_the_block_less_the_hole() {
    let b = crossed();
    let bore: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| radius_of(&b, f).is_some_and(|r| (r - 4.0).abs() < 1e-9))
        .collect();
    assert!(!bore.is_empty());
    let out = with_cx(|cx| delete_faces(&b, &bore, cx))
        .unwrap_or_else(|e| panic!("{e}"))
        .body;
    let want = 60.0 * 40.0 * 20.0 - PI * 4.0 * 60.0;
    let v = vol(&out);
    assert!(rel(v, want) <= 1e-9, "{v} != {want}");
    assert_eq!(class(&out), Class::Solid);
    let walls = out
        .faces()
        .filter(|f| radius_of(&out, f.id()).is_some())
        .count();
    assert_eq!(walls, 1, "the cross hole's wall is one face");
    assert_eq!(out.faces().count(), 7);
}
