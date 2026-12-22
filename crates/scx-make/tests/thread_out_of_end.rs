// Written for solidcorex. Apache-2.0.
//! Row `PF6294`: an internal thread cut by a screw-swept tool that runs out through a tube's
//! end face (SolidCraft's tee nut: the threaded bore's thread leaving the nut's end).
//!
//! `a` is a tube about the z axis, bore radius `BORE` and outside radius 3.85, from z = -12 to
//! 0. `b` is a trapezoid thread (root 2.3587, crest 3, pitch 1) screwed from z = -13, so its
//! flanks cross the bore's rim circle on the end plane z = -12. Each such crossing is a vertex
//! of the cut, where the rim circle, the flank's trace on the end plane and the flank's trace
//! on the bore meet. The rim met the flank where the flank's fitted net is, so the rim's point
//! there lay 2.9e-6 above the flank's foot; the vertex took the mean of the two, 1.5e-6 below
//! the end plane, and the body's tight box reached past the end plane. The vertex is now the
//! rim's own point, exact on the rim, and the flank's distance from it is its recorded gap.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, Entity};
use scx_check::Scope;
use scx_make::{Screw, ScrewAxis, Turn, revolve, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

/// The bore's radius, between the thread's root and crest.
const BORE: f64 = 2.458_734_122_634_726;
/// How far apart consecutive pcurves may meet in uv, as `rod_into_thread` asks of its joints.
const JOINT_UV: f64 = 7e-7;
/// The tube's end plane, which the thread runs out of.
const END: f64 = -12.0;

/// The plane the profiles are drawn in: x the radius, y the height (the z axis).
fn meridian() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap()
}

fn closed(points: &[(f64, f64)]) -> Region {
    let p: Vec<Point2> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = p
        .iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

fn tube() -> Brep {
    let region = closed(&[(BORE, END), (3.85, END), (3.85, 0.0), (BORE, 0.0)]);
    let doc = Document::default();
    revolve(
        &region,
        &meridian(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The thread tool: the tee nut's profile, screwed four turns from z = -13.
fn thread() -> Brep {
    let region = closed(&[
        (2.358_734_122_634_726, -13.432_735_026_918_962),
        (3.0, -13.0625),
        (3.0, -12.9375),
        (2.358_734_122_634_726, -12.567_264_973_081_038),
    ]);
    let motion = Screw {
        pitch: 1.0,
        turns: 4.0,
        law: vec![],
    };
    let doc = Document::default();
    let plane = meridian();
    screw(
        &region,
        &plane,
        ScrewAxis::of(&plane),
        &motion,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The boolean, warning nothing removed; checked Full clean under the same proofs, each
/// edge's ends and consecutive pcurves meeting ([`violations`]).
fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?} {proofs:?}: {e:?}"))
        .body;
    assert!(body.removed().is_empty(), "{op:?} {proofs:?}");
    let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{op:?} {proofs:?}: {found:?}"
    );
    let bad = violations(
        &body.edit(),
        Tolerance {
            space: 1e-5,
            uv: JOINT_UV,
        },
    );
    assert!(bad.is_empty(), "{op:?} {proofs:?}: {bad:?}");
    body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .value
}

/// Every vertex the cut makes on the end plane lies on the bore's rim circle there, so no
/// vertex and no tight box reaches below the end plane; the cut checks clean and the cut and
/// the common part add up to the tube.
#[test]
fn a_thread_running_out_of_an_end_face_keeps_its_vertices_on_the_rim() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        keeps_its_vertices_on_the_rim(&tube(), proofs);
    }
}

/// A rim with an accuracy of its own places the crossings all the same: one rule for every
/// edge, so the vertices are the rim's points still, not the mean with the fitted flank's.
#[test]
fn a_rim_with_a_recorded_accuracy_still_places_the_threads_crossings() {
    let a = recorded_rims(&tube());
    for proofs in [Proofs::Prove, Proofs::Sample] {
        keeps_its_vertices_on_the_rim(&a, proofs);
    }
}

/// `body`, each of its circles on the end plane recording an accuracy of 1e-7.
fn recorded_rims(body: &Brep) -> Brep {
    let rims: Vec<_> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.3, 0.7].iter().all(|k| {
                let t = interval.min() + k * (interval.max() - interval.min());
                (curve.point(t).z - END).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rims.len(), 2, "the end's two circles");
    let mut draft = body.edit();
    for e in rims {
        draft.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-7)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    let (out, _) = draft.finish(&Document::default()).unwrap();
    out
}

fn keeps_its_vertices_on_the_rim(a: &Brep, proofs: Proofs) {
    let t = thread();
    let doc = Document::default();
    let less = run(a, &t, BooleanOp::Subtract, proofs);
    // The rim crossings: vertices within 1e-5 of the end plane on the bore's radius. The
    // circle there is exact (z = END, radius BORE), so each lies on it to rounding.
    let mut rim = 0;
    for v in less.vertices() {
        let p = v.point();
        assert!(
            p.z >= END - 1e-9,
            "vertex {:?} at {p:?} below the end plane",
            v.id()
        );
        let r = Point3::new(p.x, p.y, 0.0).distance(Point3::ORIGIN);
        if (p.z - END).abs() <= 1e-5 && (r - BORE).abs() <= 1e-5 {
            rim += 1;
            assert!(
                (p.z - END).abs() <= 1e-12 && (r - BORE).abs() <= 1e-12,
                "rim vertex {:?} at {p:?}: {} off the plane, {} off the circle",
                v.id(),
                p.z - END,
                r - BORE
            );
            // And at the end of each of its edges that is this vertex's, within their
            // accuracies.
            let own = v.accuracy().map_or(0.0, |a| a.acc.length().mm());
            for e in v.edges() {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                let acc = e.accuracy().map_or(0.0, |a| a.acc.length().mm());
                let mut met = 0;
                for (w, t) in e.ends().into_iter().zip([interval.min(), interval.max()]) {
                    if w != v.id() {
                        continue;
                    }
                    met += 1;
                    let d = curve.point(t).distance(p);
                    assert!(
                        d <= acc.max(own) + 1e-9,
                        "rim vertex {:?}: edge {:?} ends {d} away (edge {acc}, vertex {own})",
                        v.id(),
                        e.id()
                    );
                }
                assert!(met > 0, "edge {:?} does not end at {:?}", e.id(), v.id());
            }
        }
    }
    // Both flanks cross the rim once each.
    assert_eq!(rim, 2, "rim crossings");
    // The box of each vertex, edge and face reaches no lower either: a box below the plane
    // names what carries it there.
    let entities = (less.vertices().map(|v| Entity::Vertex(v.id())))
        .chain(less.edges().map(|e| Entity::Edge(e.id())))
        .chain(less.faces().map(|f| Entity::Face(f.id())));
    let low: Vec<_> = entities
        .filter_map(|e| {
            let b = scx_bodyq::tight_boxes(&less, e, &mut PlainCx::new().cx(&doc)).unwrap();
            (b.inner.min().z < END - 1e-9).then(|| (e, b.inner.min().z - END))
        })
        .collect();
    assert!(low.is_empty(), "below the end plane: {low:?}");
    let boxes = scx_bodyq::tight_body_boxes(&less, &mut PlainCx::new().cx(&doc)).unwrap();
    assert!(
        boxes.inner.min().z >= END - 1e-9 && boxes.outer.min().z <= END + 1e-9,
        "tight box z {} .. {} against the end plane {END}",
        boxes.inner.min().z,
        boxes.outer.min().z
    );
    let common = run(a, &t, BooleanOp::Intersect, proofs);
    let other = run(&t, a, BooleanOp::Intersect, proofs);
    for v in common.vertices().chain(other.vertices()) {
        let z = v.point().z;
        assert!(z >= END - 1e-9, "common vertex {:?} at z {z}", v.id());
    }
    let (want, got) = (volume(a), volume(&less) + volume(&common));
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}
