// Written for solidcorex. Apache-2.0.
//! `delete_faces` of a bore another hole crosses: a block 60 x 40 x 20
//! less a bore r 4 along z through (30, 20) and a hole r 2 along x through y = 20, z = 10. The
//! bore's wall has two whole loops (its rims on the top and the bottom) and two mouths (where
//! the cross hole runs through it), both of the cross hole's wall, one surface. Deleted, the
//! top and bottom close over the rims and the cross hole's wall runs on through where the bore
//! was: the block less the cross hole alone, `60 40 20 - pi 2^2 60`, one shell, the cross
//! hole's wall one face.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use std::collections::BTreeMap;
use std::sync::Arc;

use common::{class, mm, rel, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Proofs;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_check::Class;
use scx_curve::Curve;
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, delete_faces, delete_faces_within};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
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

/// The block less the bore and the cross hole, along x through y 20, z 10.
fn crossed() -> Brep {
    crossed_by([-1.0, 20.0, 10.0], Vec3::X, 2.0)
}

/// The block less the bore and a hole of radius `r` from `from` along `dir`.
fn crossed_by(from: [f64; 3], dir: Vec3, r: f64) -> Brep {
    crossed_seams(from, dir, r, [(Vec3::Z, Vec3::X), (dir, Vec3::Y)])
}

/// [`crossed_by`] with the bore's and the hole's axis and seam directions given.
fn crossed_seams(from: [f64; 3], dir: Vec3, r: f64, on: [(Vec3, Vec3); 2]) -> Brep {
    crossed_long(from, dir, (r, 70.0), on)
}

/// [`crossed_seams`], the hole of radius `r` made `long`.
fn crossed_long(from: [f64; 3], dir: Vec3, (r, long): (f64, f64), on: [(Vec3, Vec3); 2]) -> Brep {
    let [(bore_z, bore_x), (hole_z, hole_x)] = on;
    let at =
        |o: [f64; 3], z: Vec3, x: Vec3| Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
    let block = with_cx(|cx| scx_make::block(&Frame::WORLD, [60.0, 40.0, 20.0].map(mm), cx))
        .unwrap()
        .body;
    let bore = with_cx(|cx| {
        scx_make::cylinder(
            &at(
                [30.0, 20.0, if bore_z.z > 0.0 { -1.0 } else { 21.0 }],
                bore_z,
                bore_x,
            ),
            mm(4.0),
            mm(22.0),
            cx,
        )
    })
    .unwrap()
    .body;
    // From its far end where its axis runs against `dir`.
    let from = if hole_z.dot(dir) > 0.0 {
        from
    } else {
        [
            from[0] + long * dir.x,
            from[1] + long * dir.y,
            from[2] + long * dir.z,
        ]
    };
    let cross = with_cx(|cx| scx_make::cylinder(&at(from, hole_z, hole_x), mm(r), mm(long), cx))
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

/// The faces of the cylinder of radius `r`.
fn walls(b: &Brep, r: f64) -> Vec<FaceId> {
    b.faces()
        .map(scx_brep::Face::id)
        .filter(|&f| radius_of(b, f).is_some_and(|x| (x - r).abs() < 1e-9))
        .collect()
}

/// Each face of the cross hole's wall grows at most its reach: together they must cover the
/// longest gap along a ruling, the bore's chord. That is the bore's 8 where a ruling meets its
/// axis; `2 sqrt(4^2 - 1.5^2)` where the nearest ruling passes 1.5 off it (a hole r 1, 2.5
/// off); and 8 over the sine of the angle between the axes where they are not square.
#[test]
fn a_crossed_bore_deletes_within_a_reach_that_covers_the_gap() {
    let lean = Vec3::new(60.0 / 61.0, 0.0, 11.0 / 61.0);
    for (from, dir, r, gap) in [
        ([-1.0, 20.0, 10.0], Vec3::X, 2.0, 8.0),
        ([-1.0, 22.5, 10.0], Vec3::X, 1.0, 2.0 * 13.75_f64.sqrt()),
        ([-1.0, 20.0, 4.3], lean, 2.0, 8.0 * 61.0 / 60.0),
    ] {
        let b = crossed_by(from, dir, r);
        let (bore, hole) = (walls(&b, 4.0), walls(&b, r));
        let [f, g] = hole[..] else { panic!("{hole:?}") };
        let within = |given: &[(FaceId, f64)]| {
            let reach: BTreeMap<_, _> = given.iter().map(|&(f, l)| (f, mm(l))).collect();
            with_cx(|cx| delete_faces_within(&b, &bore, &reach, cx))
        };
        let plain = vol(&with_cx(|cx| delete_faces(&b, &bore, cx)).unwrap().body);
        for given in [[0.1, 0.1], [0.5 * gap - 0.01; 2], [0.1, gap - 0.2]] {
            let err = within(&[(f, given[0]), (g, given[1])]).unwrap_err();
            let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
                supports,
                ..
            })) = err
            else {
                panic!("{err:?}");
            };
            let enough: Vec<_> = supports
                .iter()
                .map(|s| (s.face, s.sufficient.mm()))
                .collect();
            let sum: f64 = enough.iter().map(|s| s.1).sum();
            assert!((sum - gap).abs() < 1e-9, "{sum} != {gap}");
            // The reach reported is enough.
            assert!(rel(vol(&within(&enough).unwrap().body), plain) <= 1e-12);
        }
        // One face with no reach grows without bound and closes the gap alone.
        assert!(rel(vol(&within(&[(f, 0.1)]).unwrap().body), plain) <= 1e-12);
    }
}

/// The same cut with the hole's origin 1 and 1000 before the block along its axis: two reaches
/// that fall twice the tolerance short of the bore's 8 are refused, two of 4 are enough.
#[test]
fn a_crossed_bore_s_reach_does_not_hang_on_the_hole_s_origin() {
    for x in [-1.0, -1000.0] {
        let on = [(Vec3::Z, Vec3::X), (Vec3::X, Vec3::Y)];
        let b = crossed_long([x, 20.0, 10.0], Vec3::X, (2.0, 61.0 - x), on);
        let bore = walls(&b, 4.0);
        let hole = walls(&b, 2.0);
        assert_eq!(hole.len(), 2);
        let within = |each: f64| {
            let reach: BTreeMap<_, _> = hole.iter().map(|&f| (f, mm(each))).collect();
            with_cx(|cx| delete_faces_within(&b, &bore, &reach, cx))
        };
        let short = within(4.0 - 2e-5);
        assert!(
            matches!(
                short,
                Err(LocalError::Refused(LocalRefusal::Delete(
                    DeleteRefusal::InsufficientReach { .. }
                )))
            ),
            "{x}: {short:?}"
        );
        let v = vol(&within(4.0).unwrap_or_else(|e| panic!("{x}: {e}")).body);
        assert!(rel(v, 48_000.0 - PI * 4.0 * 60.0) <= 1e-9, "{x}: {v}");
    }
}

/// The hole's axis either way, so either of its two walls comes first, and each cylinder's seam
/// turned about its axis: the bore's through the mouths (which it splits) and clear of them, the
/// hole's anywhere on them. One answer.
#[test]
fn a_crossed_bore_deletes_alike_whatever_its_frames() {
    let want = 48_000.0 - PI * 4.0 * 60.0;
    let tilt = Vec3::new(0.0, 0.6, 0.8);
    for bore in [
        (Vec3::Z, Vec3::X),
        (Vec3::Z, Vec3::Y),
        (-Vec3::Z, Vec3::X),
        (-Vec3::Z, Vec3::new(0.96, 0.28, 0.0)),
    ] {
        for hole in [
            (Vec3::X, Vec3::Y),
            (Vec3::X, tilt),
            (-Vec3::X, Vec3::Z),
            (-Vec3::X, tilt),
        ] {
            let b = crossed_seams([-1.0, 20.0, 10.0], Vec3::X, 2.0, [bore, hole]);
            let out = with_cx(|cx| delete_faces(&b, &walls(&b, 4.0), cx))
                .unwrap_or_else(|e| panic!("{bore:?} {hole:?}: {e}"))
                .body;
            assert_eq!(class(&out), Class::Solid);
            assert_eq!((out.faces().count(), walls(&out, 2.0).len()), (7, 1));
            let v = vol(&out);
            assert!(rel(v, want) <= 1e-9, "{bore:?} {hole:?}: {v} != {want}");
        }
    }
}

/// A limit on a plane that only covers a rim is met, by the crossed bore as by a plain one: the
/// loop goes and the plane's outline stays, so the plane does not grow
/// ([`scx_local::delete_faces_within`]). A limit on a side the deletion does not touch too.
#[test]
fn a_reach_on_a_face_that_only_covers_a_rim_is_met_crossed_or_not() {
    let plain = crossed_by([-1.0, 200.0, 10.0], Vec3::X, 2.0);
    for (b, faces, want) in [
        (crossed(), 7, 48_000.0 - PI * 4.0 * 60.0),
        (plain, 6, 48_000.0),
    ] {
        let planes = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Plane(_)));
        let reach: BTreeMap<_, _> = planes.map(|f| (f.id(), mm(0.1))).collect();
        assert_eq!(reach.len(), 6);
        let bore = walls(&b, 4.0);
        let out = with_cx(|cx| delete_faces_within(&b, &bore, &reach, cx))
            .unwrap()
            .body;
        assert_eq!(out.faces().count(), faces);
        assert!(rel(vol(&out), want) <= 1e-9);
    }
}

/// `body` with the NURBS edges of `on` run at an uneven speed: `t = k s / (1 + (k - 1) s)` over
/// each edge's domain, which keeps every control point and scales its weight by the product of
/// `1 + (k - 1) s` over its knots, so the edge is the same curve exactly.
fn uneven(body: &Brep, on: &[EdgeId], k: f64) -> Brep {
    let doc = common::doc();
    let mut draft = body.edit();
    for &e in on {
        let edge = body.edge(e).unwrap();
        let EdgeShape::Curve {
            curve: Curve::Nurbs(old),
            interval,
        } = edge.shape()
        else {
            panic!("{:?}", edge.shape());
        };
        let (lo, len) = (old.domain().min(), old.domain().length());
        let to = |u: f64| {
            let x = (u - lo) / len;
            x / (k - (k - 1.0) * x)
        };
        let p = old.degree();
        let knots: Vec<f64> = old.knots().iter().map(|&u| to(u)).collect();
        let weights = (0..old.points().len())
            .map(|i| {
                let w = old.weights().map_or(1.0, |w| w[i]);
                w * knots[i + 1..=i + p]
                    .iter()
                    .map(|s| 1.0 + (k - 1.0) * s)
                    .product::<f64>()
            })
            .collect();
        let new = NurbsCurve::new(
            KnotVector::new(p, knots).unwrap(),
            old.points().to_vec(),
            Some(weights),
        )
        .unwrap();
        for i in 0..=8 {
            let u = lo + len * f64::from(i) / 8.0;
            let (a, b) = (
                old.point(u, Approach::Below).unwrap(),
                new.point(to(u), Approach::Below).unwrap(),
            );
            assert!(a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-9));
        }
        draft.edge_mut(e).unwrap().shape = EdgeShape::Curve {
            interval: Extent1d::new(to(interval.min()), to(interval.max())).unwrap(),
            curve: Curve::Nurbs(Arc::new(new)),
        };
    }
    for f in body.faces() {
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// The mouths' edges run so unevenly that the first sixteenth of one's parameter goes most of the
/// way round the hole: 87 parts in 100, over half a turn, so steps that even read its turn the
/// wrong way. One answer, whichever mouth is uneven.
#[test]
fn a_crossed_bore_deletes_alike_where_a_mouth_runs_at_an_uneven_speed() {
    // The bore's seam clear of the mouths, so each is one edge.
    let along = [(Vec3::Z, Vec3::Y), (Vec3::X, Vec3::Y)];
    let b = crossed_seams([-1.0, 20.0, 10.0], Vec3::X, 2.0, along);
    let bore = walls(&b, 4.0);
    let mouths: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let on = |r: f64| e.fins().any(|f| walls(&b, r).contains(&f.face));
            on(4.0) && on(2.0)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(mouths.len(), 2, "one edge once round each");
    for on in [&mouths[..1], &mouths[1..], &mouths[..]] {
        let b = uneven(&b, on, 100.0);
        assert_eq!(class(&b), Class::Solid);
        let out = with_cx(|cx| delete_faces(&b, &bore, cx))
            .unwrap_or_else(|e| panic!("{e}"))
            .body;
        assert_eq!(class(&out), Class::Solid);
        assert_eq!((out.faces().count(), walls(&out, 2.0).len()), (7, 1));
        assert!(rel(vol(&out), 48_000.0 - PI * 4.0 * 60.0) <= 1e-9);
    }
}

/// A hole that only grazes the bore (r 2, its axis 3 off): the bore opens a window in its wall,
/// which stays one face beside it, so no mouth goes round the hole. Deleted, the window closes.
#[test]
fn a_bore_a_hole_grazes_deletes_to_the_block_less_the_hole() {
    let b = crossed_by([-1.0, 23.0, 10.0], Vec3::X, 2.0);
    let out = with_cx(|cx| delete_faces(&b, &walls(&b, 4.0), cx))
        .unwrap()
        .body;
    assert_eq!(class(&out), Class::Solid);
    assert_eq!((out.faces().count(), walls(&out, 2.0).len()), (7, 1));
    assert!(rel(vol(&out), 48_000.0 - PI * 4.0 * 60.0) <= 1e-9);
}
