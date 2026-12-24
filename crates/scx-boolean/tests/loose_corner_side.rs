// Written for solidcorex. Apache-2.0.
//! A plane that meets a straight edge of a face at both ends, at a corner held loosely (a
//! recorded accuracy of 0.0097), and stands up to 0.009 off it between them (PF7494). The
//! piece of the section beside the edge is a cut of the face where the face lies on that
//! side of the edge, and none where it does not (`faceface::settle_turns`): in a shallow
//! notch the piece runs outside the material.
//!
//! Every volume is the drawn polygon's, cut by the line in the plane here, not in the kernel.
#![allow(
    clippy::disallowed_methods, // the closed forms are the tests' own reference, not kernel arithmetic
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, VertexId};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

type Xy = [f64; 2];

/// The loose corner as drawn, and where its vertex is put: 0.0045 off its edges' ends.
const LOOSE: Xy = [3.0, -0.009];
const MOVED: Xy = [3.0, -0.0045];
/// How far the vertex answers for its edges' ends.
const HELD: f64 = 0.0097;
/// The prism's height.
const H: f64 = 1.0;
/// The outer square of the faces with a hole.
const PLATE: [Xy; 4] = [[-4.0, -5.0], [7.0, -5.0], [7.0, 5.0], [-4.0, 5.0]];

/// The material lies under the edge from (0, 0) to the loose corner: a notch.
const NOTCH: [Xy; 7] = [
    [-4.0, -5.0],
    [6.0, -5.0],
    [6.0, 3.0],
    [3.2, 0.4],
    LOOSE,
    [0.0, 0.0],
    [-3.0, 3.0],
];
/// The material lies over it, and goes on past the corner.
const OVER: [Xy; 5] = [[0.0, 0.0], LOOSE, [6.0, -1.0], [6.0, 4.0], [-1.0, 4.0]];
/// A hole whose floor is the edge, and one whose ceiling is.
const HOLE_OVER: [Xy; 5] = [[0.0, 0.0], LOOSE, [3.2, 0.4], [3.0, 2.0], [0.2, 2.0]];
const HOLE_UNDER: [Xy; 4] = [[0.0, 0.0], LOOSE, [2.8, -2.0], [0.2, -2.0]];

/// Twice the signed area of a polygon.
fn twice(p: &[Xy]) -> f64 {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
        .sum()
}

/// The area of a polygon where `y` is over (`up`) or under 0.
fn area(p: &[Xy], up: bool) -> f64 {
    let s = if up { 1.0 } else { -1.0 };
    let mut kept = Vec::new();
    for (a, b) in p.iter().zip(p.iter().cycle().skip(1)) {
        if s * a[1] >= 0.0 {
            kept.push(*a);
        }
        if a[1] * b[1] < 0.0 {
            kept.push([a[0] + (b[0] - a[0]) * a[1] / (a[1] - b[1]), 0.0]);
        }
    }
    twice(&kept).abs() / 2.0
}

struct Shape {
    name: &'static str,
    outer: Vec<Xy>,
    hole: Vec<Xy>,
}

fn shapes() -> [Shape; 4] {
    let of = |name, outer: &[Xy], hole: &[Xy]| Shape {
        name,
        outer: outer.to_vec(),
        hole: hole.to_vec(),
    };
    [
        of("notch", &NOTCH, &[]),
        of("over", &OVER, &[]),
        of("hole over", &PLATE, &HOLE_OVER),
        of("hole under", &PLATE, &HOLE_UNDER),
    ]
}

impl Shape {
    /// The volume over and under y = 0.
    fn sides(&self) -> [f64; 2] {
        [true, false].map(|up| H * (area(&self.outer, up) - area(&self.hole, up)))
    }
}

fn lines(p: &[Xy]) -> Vec<Segment> {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect()
}

fn prism(outer: Vec<Segment>, hole: &[Xy], span: Xy) -> Brep {
    let doc = Document::default();
    let holes = if hole.is_empty() {
        vec![]
    } else {
        vec![lines(hole)]
    };
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
    extrude(&region, &Frame::WORLD, span, &doc).unwrap().body
}

/// `body` with its two vertices on [`LOOSE`] put on [`MOVED`], held to [`HELD`].
fn loosened(body: &Brep) -> Brep {
    let mut d = body.edit();
    let at: Vec<(VertexId, Point3)> = body.vertices().map(|v| (v.id(), v.point())).collect();
    let mut moved = 0;
    for (id, p) in at {
        if (p.x - LOOSE[0]).abs() < 1e-9 && (p.y - LOOSE[1]).abs() < 1e-9 {
            let v = d.vertex_mut(id).unwrap();
            v.point = Point3::new(MOVED[0], MOVED[1], p.z);
            v.accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(HELD)).unwrap(),
                basis: Basis::Measured,
            }));
            moved += 1;
        }
    }
    assert_eq!(moved, 2);
    d.finish(&Document::default()).unwrap().0
}

/// `body` with every face on the NURBS image of its plane.
fn on_nets(body: &Brep) -> Brep {
    let mut d = body.clone().into_draft();
    for f in body.faces() {
        let b = f.uv_box().unwrap();
        let over = Extent2d::from_corners(b.min(), b.max()).unwrap();
        let net = f.surface().to_nurbs(&over).unwrap();
        d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    d.finish(&Document::default()).unwrap().0
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What is wrong with `body` against the volume `want`. The corner's ball of radius [`HELD`]
/// is all that is not settled: the cut's end is anywhere in it, over the height, twice where
/// the edges of both operands end there.
fn wrong(body: &Brep, want: f64, cx: &mut Cx<'_>) -> Option<String> {
    let r = scx_check::check(body, cx, scx_check::Scope::Full).unwrap();
    let v = volume(body);
    let held = 2.0 * core::f64::consts::PI * HELD * HELD * H;
    let list: String = format!("{:?}", r.list).chars().take(400).collect();
    (!r.is_clean() || (v - want).abs() > held).then(|| {
        format!(
            "volume {v} against {want} within {held:.1e}, undecided {}, {list}",
            r.undecided.len()
        )
    })
}

/// `body` split by y = 0 and cut by a box from y = 0 up, each op both ways round, under both
/// proof modes; what failed.
fn cuts(name: &str, body: &Brep, [up, down]: [f64; 2]) -> Vec<String> {
    let mut bad = Vec::new();
    // over the shape's half y > 0 and past it everywhere else
    let (block, tall) = ([-6.0, 0.0, 9.0, 6.0], [-1.0, 2.0]);
    let tool = prism(
        lines(&[
            [block[0], block[1]],
            [block[2], block[1]],
            [block[2], block[3]],
            [block[0], block[3]],
        ]),
        &[],
        tall,
    );
    let whole = 15.0 * 6.0 * 3.0;
    let plane = Surface::Plane(Plane::new(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut take = |what: &str, w: Option<String>| {
            println!(
                "TS1 {name} {proofs:?} {what}: {}",
                w.as_deref().unwrap_or("ok")
            );
            bad.extend(w.map(|w| format!("{name} {proofs:?} {what}: {w}")));
        };
        let got = match split(body, &Tool::Surface(&plane), &mut cx) {
            Ok(s) if s.front.is_empty() || s.back.is_empty() => Some("one side empty".into()),
            Ok(s) => wrong(&s.done.body, up + down, &mut cx),
            Err(e) => Some(format!("{e:?}")),
        };
        take("split", got);
        for (op, x, y, want) in [
            (BooleanOp::Intersect, body, &tool, up),
            (BooleanOp::Intersect, &tool, body, up),
            (BooleanOp::Subtract, body, &tool, down),
            (BooleanOp::Subtract, &tool, body, whole - up),
            (BooleanOp::Union, body, &tool, whole + down),
            (BooleanOp::Union, &tool, body, whole + down),
        ] {
            let got = match boolean(x, y, op, &mut cx) {
                Ok(d) => wrong(&d.body, want, &mut cx),
                Err(e) => Some(format!("{e:?}")),
            };
            let first = if core::ptr::eq(x, body) {
                "body"
            } else {
                "box"
            };
            take(&format!("{op:?} {first} first"), got);
        }
    }
    bad
}

#[test]
fn a_cut_beside_an_edge_is_kept_on_the_faces_side_alone() {
    let mut bad = Vec::new();
    for s in shapes() {
        let body = loosened(&prism(lines(&s.outer), &s.hole, [0.0, H]));
        bad.extend(cuts(s.name, &body, s.sides()));
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn a_cut_beside_an_edge_is_kept_on_the_faces_side_alone_on_nets() {
    let mut bad = Vec::new();
    for s in shapes() {
        let body = on_nets(&loosened(&prism(lines(&s.outer), &s.hole, [0.0, H])));
        bad.extend(cuts(s.name, &body, s.sides()));
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The notch with a round floor, bowed 0.02 under its chord: the cut stands off the floor by
/// more than anything recorded, and its piece over the floor is outside the material.
#[test]
fn a_cut_over_a_curved_edge_beside_a_loose_corner_stops_at_it() {
    let (dx, dy) = (LOOSE[0], LOOSE[1]);
    let chord = dx.hypot(dy);
    let sag = 0.02;
    let r = (chord * chord / 4.0 + sag * sag) / (2.0 * sag);
    // the centre over the chord's middle, the arc under it
    let up = [-dy / chord, dx / chord];
    let c = [dx / 2.0 + up[0] * (r - sag), dy / 2.0 + up[1] * (r - sag)];
    let half = (chord / (2.0 * r)).asin();
    let segment = r * r * (half - half.sin() * half.cos());
    let p = |q: Xy| Point2::new(q[0], q[1]);
    let outer: Vec<Segment> = NOTCH
        .iter()
        .zip(NOTCH.iter().cycle().skip(1))
        .map(|(a, b)| {
            if *a == LOOSE {
                Segment::arc(p(c), p(*a), p(*b), Sense::Reversed)
            } else {
                Segment::line(p(*a), p(*b))
            }
        })
        .collect();
    let body = loosened(&prism(outer, &[], [0.0, H]));
    let want = [H * area(&NOTCH, true), H * (area(&NOTCH, false) - segment)];
    let bad = cuts("round floor", &body, want);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
