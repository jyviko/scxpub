// Written for solidcorex. Apache-2.0.
//! What a ring torus and a rod across it share, meshed coarsely. The two faces cut the same
//! corners of the edges between them, and one chord across a corner may be a side of both. Each
//! is split until none is shared: splitting one may lay the face on another.
//!
//! **Truth.** The mesh is closed, each side between two triangles, and every triangle of the
//! torus and of the rod lies within the chord of its surface in closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_surface::Surface;
use scx_tess::{TessSpec, tessellate};
use scx_testkit::bodies::made::{cylinder, torus};
use scx_testkit::mesh as oracle;

/// What is wrong with the proved mesh at `chord` of the ring of tube 1 and hole `hole` about z
/// and the rod of radius `rod` along y through `(x, z)`, `None` for nothing.
fn wrong(hole: f64, [x, z]: [f64; 2], rod: f64, op: BooleanOp, chord: f64) -> Option<String> {
    let (mm, doc) = (Length::from_mm, Document::default());
    let flat = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&flat, mm(1.0 + hole), mm(1.0), &doc).unwrap().body;
    let along = Frame::new(Point3::new(x, -5.0, z), Vec3::Y, Vec3::X).unwrap();
    let tool = cylinder(&along, mm(rod), mm(10.0), &doc).unwrap().body;
    let body = boolean(&ring, &tool, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let spec = TessSpec::new(mm(chord), body.resolution()).unwrap();
    let m = match tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()) {
        Ok(m) => m,
        Err(e) => return Some(format!("{e:?}")),
    };
    let closed = oracle::Mesh {
        vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: m.triangles.clone(),
    };
    // Across the cut the solid's own edge may be as sharp as a fold.
    let mut bad = oracle::violations(&closed, oracle::Limits::default());
    bad.retain(|v| !matches!(v, oracle::Violation::Fold { .. }));
    let mut far = 0.0_f64;
    for (t, &f) in m.triangles.iter().zip(&m.face_of) {
        let on_ring = match body.face(scx_tess::face_id(f)).unwrap().surface() {
            Surface::Torus(_) => true,
            Surface::Cylinder(_) => false,
            other => panic!("{other:?}"),
        };
        let [a, b, c] = t.map(|i| m.positions[i as usize]);
        for i in 0..=8 {
            for j in 0..=(8 - i) {
                let q = a + (b - a) * (f64::from(i) / 8.0) + (c - a) * (f64::from(j) / 8.0);
                far = far.max(if on_ring {
                    let w = sqrt(q.x * q.x + q.y * q.y) - 1.0 - hole;
                    (sqrt(w * w + q.z * q.z) - 1.0).abs()
                } else {
                    let (u, w) = (q.x - x, q.z - z);
                    (sqrt(u * u + w * w) - rod).abs()
                });
            }
        }
    }
    (!bad.is_empty() || far > chord * (1.0 + 1e-9))
        .then(|| format!("{:?}, {far} off", &bad[..bad.len().min(4)]))
}

#[test]
fn a_ring_and_a_rod_across_it_are_meshed_coarsely() {
    let mut bad = Vec::new();
    for (hole, at, rod, op, chord) in [
        (0.5, [0.5, 0.6], 1.2, BooleanOp::Intersect, 0.2),
        (0.5, [0.5, 0.6], 1.2, BooleanOp::Intersect, 0.4),
        (0.2, [0.5, 0.3], 0.8, BooleanOp::Intersect, 0.15),
        // Holes wider than the tube, whose meshes the narrow holes' rules leave alone.
        (1.5, [0.5, 0.6], 1.2, BooleanOp::Intersect, 0.25),
        (1.5, [0.5, 0.6], 1.2, BooleanOp::Intersect, 0.4),
    ] {
        if let Some(w) = wrong(hole, at, rod, op, chord) {
            bad.push(format!(
                "hole {hole}, rod {rod} at {at:?}, chord {chord}: {w}"
            ));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
