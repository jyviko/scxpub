// Written for solidcorex. Apache-2.0.
//! PF5100: a slot thinner than its slant. A rectangle a tenth of a millimetre high, carried up a
//! helix, is cut through the wall of a tube (SolidCraft's helical seam of a rolled tube). The
//! coil's walls on its two cylinders are strips 160 long and 240 up, whose area is a
//! thousandth of the box round them; every one is bounded, and the cut has the volume of the
//! closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Scope, Undecided};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Helix, sweep_helix};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The tube's radii and height, and the coil's rise a turn.
const OUTER: f64 = 150.0;
const INNER: f64 = 147.0;
const TALL: f64 = 200.0;
const PITCH: f64 = 1500.0;

/// The heights of the slot: those up to 0.11 were refused, the next two and the last built.
const HEIGHTS: [f64; 7] = [0.05, 0.08, 0.1, 0.11, 0.12, 0.15, 1.0];

/// The tube, its cylinders' seams `seam` round from X.
fn tube(seam: f64) -> Brep {
    let doc = Document::default();
    let at = Vec3::new(cos(seam), sin(seam), 0.0);
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, at).unwrap();
    let cylinder = |r: f64| {
        let (r, h) = (Length::from_mm(r), Length::from_mm(TALL));
        scx_make::cylinder(&up, r, h, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let (outer, inner) = (cylinder(OUTER), cylinder(INNER));
    let cx = &mut PlainCx::new();
    boolean(&outer, &inner, BooleanOp::Subtract, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The rectangle from radius 140 to 160, `high` tall from `foot`, turned 0.16 of a turn about
/// Z: from 10 below the tube's foot it starts under the tube and ends over it.
fn coil(foot: f64, high: f64) -> Brep {
    let doc = Document::default();
    let at = [
        (140.0, foot),
        (160.0, foot),
        (160.0, foot + high),
        (140.0, foot + high),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let sides = (0..4).map(|i| Segment::line(at[i], at[(i + 1) % 4]));
    let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
    let upright = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let helix = Helix {
        pitch: PITCH,
        turns: 0.16,
        law: &[],
    };
    let cx = &mut PlainCx::new();
    sweep_helix(
        &region,
        &upright,
        Point3::ORIGIN,
        Vec3::Z,
        &helix,
        &mut cx.cx(&doc),
    )
    .unwrap()
    .body
}

/// `body` with its plane and cylinder faces written as the NURBS images of their surfaces over
/// their uv boxes, in the same uv.
fn twin(body: &Brep) -> Brep {
    let images: Vec<(FaceId, Surface)> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
        .map(|f| {
            let over = f.uv_box().expect("a bounded face");
            let image = f.surface().to_nurbs(&over).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in images {
        draft.face_mut(id).unwrap().surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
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

/// The tube less the slot. At every height of the tube the slot takes the angle
/// `2 pi high / PITCH`, so it takes `TALL` times that angle's share of the tube's section.
fn left(high: f64) -> f64 {
    let ring = 0.5 * (OUTER * OUTER - INNER * INNER);
    core::f64::consts::TAU * ring * TALL * (1.0 - high / PITCH)
}

/// `tube` less `coil`, whose volume is `want`, in `faces` faces.
fn cut(
    [tube, coil]: [&Brep; 2],
    (want, faces): (f64, usize),
    high: f64,
    proofs: Proofs,
    what: &str,
) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(tube, coil, BooleanOp::Subtract, cx)
        .unwrap_or_else(|e| panic!("{what} {high} {proofs:?}: {e}"));
    let got = volume(&done.body);
    assert!(
        (got - want).abs() < 1e-9 * want,
        "{what} {high} {proofs:?}: {got}, not {want}"
    );
    assert_eq!(done.body.faces().len(), faces, "{what} {high} {proofs:?}");
    // Full finds nothing wrong. What it may leave undecided is a flank against one of the
    // tube's flat ends: the surface intersector does not take a procedural sweep there.
    let found = scx_check::check(&done.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what} {high} {proofs:?}: {found:?}");
    let surface = |id: FaceId| done.body.face(id).unwrap().surface().clone();
    for u in &found.undecided {
        let Undecided::SsiRefused { a, b, .. } = u else {
            panic!("{what} {high} {proofs:?}: {u:?}");
        };
        assert!(
            matches!(
                (surface(*a), surface(*b)),
                (Surface::Plane(_), Surface::Procedural(_))
            ),
            "{what} {high} {proofs:?}: {u:?}"
        );
    }
}

#[test]
fn a_coils_thin_walls_are_bounded() {
    for high in HEIGHTS {
        for f in coil(-10.0, high).faces() {
            assert!(f.is_region_proved(), "{high}: {} is not proved", f.id());
            assert!(f.uv_box().is_some(), "{high}: {} has no box", f.id());
        }
    }
}

#[test]
fn a_thin_helical_slot_is_cut_through_a_tube() {
    let tube = tube(0.0);
    for high in HEIGHTS {
        let coil = coil(-10.0, high);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            // The slot's two flanks, the tube's two ends and its two walls.
            cut([&tube, &coil], (left(high), 6), high, proofs, "analytic");
        }
    }
}

#[test]
fn a_thin_helical_slot_is_cut_through_a_tubes_nurbs_twin() {
    let tube = twin(&tube(0.0));
    for high in HEIGHTS {
        let coil = twin(&coil(-10.0, high));
        for proofs in [Proofs::Sample, Proofs::Prove] {
            // A cylinder's wall is one face across its seam, a net's is cut there, as the pin
            // cuts every wall.
            cut([&tube, &coil], (left(high), 8), high, proofs, "twin");
        }
    }
}

/// A slot that starts inside the tube's wall and runs out of its top, across the cylinders'
/// seams on the way (SolidCraft's seam of a rolled tube: from 9.9 up, the seam 0.613 round).
/// One side of the slot is cut at the seam and the other is not, and the wall's loop, read as
/// a polygon of a few points a side, crossed itself in a slot narrower than their sag: the
/// cut was a defect. The slot takes the angle from its start to the top, at its middle height.
#[test]
fn a_thin_slot_from_inside_the_wall_is_cut_across_the_seam() {
    let ring = 0.5 * (OUTER * OUTER - INNER * INNER);
    for seam in [0.0, 0.3, 0.613] {
        let tube = tube(seam);
        for high in HEIGHTS {
            let foot = 10.0 - high;
            let coil = coil(foot, high);
            let round = core::f64::consts::TAU * (TALL - foot - 0.5 * high) / PITCH;
            let want = ring * (core::f64::consts::TAU * TALL - high * round);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                // Its two flanks and its end, the tube's two ends and its two walls.
                cut([&tube, &coil], (want, 7), high, proofs, "analytic");
            }
        }
    }
}
