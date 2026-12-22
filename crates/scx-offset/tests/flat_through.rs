// Written for solidcorex. Apache-2.0.
//! A pocket's flat floor offset out through the underside, or past a bore under it (row PF6995,
//! SolidCraft's `modify_history_tests.rs`, #36456, by Offset Face): the body less the space the
//! floor sweeps, never a pocket hung below the block or a bore whole inside the pocket.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    scx_make::block(&at, size, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn less(a: &Brep, b: &Brep) -> Brep {
    boolean(
        a,
        b,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The block with pockets 10 wide from `x`, their floors at z 5.
fn pocketed(at: &[f64]) -> Brep {
    at.iter()
        .fold(block([0.0; 3], [60.0, 50.0, 20.0]), |b, &x| {
            less(&b, &block([x, 20.0, 5.0], [x + 10.0, 30.0, 30.0]))
        })
}

/// A bore of radius 1 along x at y 25, z 2.5.
fn bored(b: &Brep) -> Brep {
    let at = Frame::new(Point3::new(-1.0, 25.0, 2.5), Vec3::X, Vec3::Y).unwrap();
    let bore = scx_make::cylinder(
        &at,
        mm(1.0),
        mm(62.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    less(b, &bore)
}

fn floors(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - 5.0).abs() < 1e-9)
        })
        .map(scx_brep::Face::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The floors of `b` offset together by `d`: the closed-form volume, and a sound body.
fn offset(b: &Brep, d: f64, want: f64, faces: usize) {
    let asks: Vec<(FaceId, Length)> = floors(b).into_iter().map(|f| (f, mm(d))).collect();
    let d = Document::default();
    let done = offset_faces(b, &asks, Join::Extend, &mut PlainCx::new().cx(&d))
        .unwrap_or_else(|e| panic!("{want}: {e:?}"));
    let v = vol(&done.body);
    assert!((v - want).abs() < 1e-9 * want, "{v} against {want}");
    assert_eq!(done.body.faces().count(), faces, "{want}");
    let report = scx_check::check(
        &done.body,
        &mut PlainCx::new().cx(&d),
        scx_check::Scope::Full,
    )
    .unwrap();
    assert!(report.is_clean(), "{report:?}");
}

/// Short of the underside a deeper pocket, onto it and past it a through hole.
#[test]
fn a_pockets_floor_offset_through_the_underside_leaves_a_through_hole() {
    let b = pocketed(&[20.0]);
    offset(&b, -4.5, 60000.0 - 1950.0, 11);
    offset(&b, -5.0, 58000.0, 10);
    offset(&b, -5.5, 58000.0, 10);
}

/// The bore's 60 less the pocket's 10 across it, however far the floor goes.
#[test]
fn a_pockets_floor_offset_past_a_bore_counts_the_bore_once() {
    let b = bored(&pocketed(&[20.0]));
    offset(&b, -4.5, 60000.0 - 1950.0 - 50.0 * PI, 13);
    offset(&b, -5.0, 58000.0 - 50.0 * PI, 12);
    offset(&b, -5.5, 58000.0 - 50.0 * PI, 12);
}

/// SolidCraft's `two_floors_offset_together_past_a_bore_count_it_once`.
#[test]
fn two_floors_offset_together_past_a_bore_count_it_once() {
    let b = bored(&pocketed(&[10.0, 40.0]));
    offset(&b, -4.5, 60000.0 - 3900.0 - 40.0 * PI, 19);
}
