// Written for solidcorex. Apache-2.0.
//! A coil meshes at a chord past its wire's size: a spring (a Ø4 circle 20 out from
//! the axis in the meridian plane, screwed three turns at a pitch of 8) at chords 1000, 100, 10
//! and 1, every face with triangles, every edge sampled.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{Screw, ScrewAxis, screw};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_tess::{MeshTolerance, plan};

/// The spring: the circle on XZ (x along X, y along Z), screwed about Z.
fn spring() -> Brep {
    let doc = Document::default();
    let circle = Segment::circle_seamed_at(
        Point2::new(20.0, 0.0),
        2.0,
        Point2::new(22.0, 0.0),
        Sense::Forward,
    )
    .unwrap();
    let region = Region::new(vec![circle], Vec::new(), doc.resolution()).unwrap();
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let plane = Frame::new(Point3::ORIGIN, x.cross(y), x).unwrap();
    let axis = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: y,
    };
    let motion = Screw {
        pitch: 8.0,
        turns: 3.0,
        law: Vec::new(),
    };
    screw(&region, &plane, axis, &motion, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Every face meshed and every edge sampled at each chord.
#[test]
fn a_coil_meshes_at_a_chord_past_its_wire() {
    let body = spring();
    let mut refused = Vec::new();
    for chord in [1000.0, 100.0, 10.0, 1.0] {
        let spec = MeshTolerance::chord(chord)
            .spec(scx_tess::extent(&body), body.resolution())
            .unwrap();
        match plan(&body, &spec, &mut Budget::unlimited(), &Stop::new()) {
            Ok((_, stats)) if stats.unmeshed.is_empty() && stats.unsampled_edges.is_empty() => {}
            Ok((_, stats)) => refused.push(format!(
                "{chord}: {:?} {:?}",
                stats.unmeshed, stats.unsampled_edges
            )),
            Err(e) => refused.push(format!("{chord}: {e}")),
        }
    }
    assert!(refused.is_empty(), "{refused:#?}");
}
