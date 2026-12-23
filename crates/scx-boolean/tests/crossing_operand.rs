// Written for solidcorex. Apache-2.0.
//! A cut of a body whose own faces cross (the pin's #33403): the Boolean takes its operands as
//! valid and does not look for the crossing. Where the crossing survives the cut, the volume is
//! the signed integral over the faces and agrees with outside arithmetic, and the result is
//! still invalid: a Full check names both faces and a point. This is the small control for the
//! pin's 4,558-patch solid cut at z = 2, which is a user's and not checked in.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::{Finding, Findings, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;
use scx_testkit::bodies::{Kind, generate};

/// The box [0, 3]^3 whose void [1, 2]^3 is moved 1.5 along x, half of it out through the wall
/// x = 3: the wall crosses the void's faces y = 1, y = 2, z = 1 and z = 2.
fn poking_void() -> Brep {
    let mut d = generate(Kind::Cavity, 0, 1).unwrap().draft;
    let within = |p: Point3| [p.x, p.y, p.z].iter().all(|c| (0.5..2.5).contains(c));
    let corners: BTreeSet<VertexId> = d
        .vertices()
        .filter(|v| within(v.point()))
        .map(scx_brep::Vertex::id)
        .collect();
    let edges: BTreeSet<EdgeId> = d
        .edges()
        .filter(|e| e.ends().iter().all(|v| corners.contains(v)))
        .map(scx_brep::Edge::id)
        .collect();
    let faces: Vec<FaceId> = d
        .faces()
        .filter(|f| {
            let loops = &f.record().loops;
            loops
                .iter()
                .all(|l| l.uses.iter().all(|u| edges.contains(&u.edge)))
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!((corners.len(), edges.len(), faces.len()), (8, 12, 6));
    let out = Affine::translation(Vec3::new(1.5, 0.0, 0.0));
    for v in corners {
        let v = d.vertex_mut(v).unwrap();
        v.point = out.apply(v.point);
    }
    for e in edges {
        let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(e).unwrap().shape else {
            panic!("a cavity's edge is a curve");
        };
        *curve = curve.transformed(&out).unwrap().0;
    }
    for f in faces {
        let f = d.face_mut(f).unwrap();
        f.surface = f.surface.transformed(&out).unwrap().0;
    }
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// `body`'s part under `z`, its volume and its Full check.
fn under(body: &Brep, z: f64) -> (Brep, f64, Findings) {
    let doc = Document::default();
    let mm = Length::from_mm;
    let at = Frame::new(Point3::new(-1.0, -1.0, z), Vec3::Z, Vec3::X).unwrap();
    let above = block(&at, [mm(6.0), mm(6.0), mm(6.0)], &doc).unwrap().body;
    let plain = &mut PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let cut = boolean(body, &above, BooleanOp::Subtract, cx).unwrap().body;
    let report = scx_check::check(&cut, cx, Scope::Full).unwrap();
    let volume = scx_mass::volume(
        &cut,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (cut, volume, report)
}

/// The planes z = 2.5 and z = 0.5 meet neither the void nor the crossing. Under z = 2.5 the
/// crossing survives: the signed integral is 3 * 3 * 2.5 - 1 = 21.5 (the solid itself, less the
/// half of the void inside it, holds 22), and the check names the wall with each of the four
/// faces, at a point of the wall on both. Under z = 0.5 the crossing is cut away and the box
/// left is clean.
#[test]
fn a_crossing_that_survives_a_cut_is_named_by_the_check_not_by_the_volume() {
    let body = poking_void();
    let (cut, volume, report) = under(&body, 2.5);
    assert!((volume - 21.5).abs() < 1e-10, "{volume}");
    assert!(!report.is_clean(), "{report:?}");
    let spans = |f: FaceId| {
        let b = cut.face(f).unwrap().bounding_box().unwrap();
        (b.min(), b.max())
    };
    let mut sides = BTreeSet::new();
    for found in &report.list {
        let Finding::FacesCross { a, b, witness, .. } = found else {
            continue;
        };
        let wall = |f: FaceId| spans(f).0.x > 2.9 && spans(f).1.x < 3.1;
        assert!(wall(*a) != wall(*b), "{found:?}");
        let side = if wall(*a) { *b } else { *a };
        let (lo, hi) = spans(side);
        assert!(lo.x < 2.6 && hi.x > 3.4, "{found:?}");
        assert!((witness.x - 3.0).abs() < 1e-4, "{found:?}");
        for (w, lo, hi) in [(witness.y, lo.y, hi.y), (witness.z, lo.z, hi.z)] {
            assert!(lo - 1e-4 < w && w < hi + 1e-4, "{found:?}");
        }
        sides.insert(side);
    }
    assert_eq!(sides.len(), 4, "{report:?}");

    let (cut, volume, report) = under(&body, 0.5);
    assert!((volume - 4.5).abs() < 1e-10, "{volume}");
    assert!(report.is_clean(), "{report:?}");
    assert_eq!(cut.faces().count(), 6);
}
