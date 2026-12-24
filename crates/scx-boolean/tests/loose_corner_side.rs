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
use scx_brep::{Brep, Document, RegionId, VertexId};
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

/// The loose corner as drawn, 0.009 under the plane.
const LOOSE: Xy = [3.0, -0.009];
/// Where its vertex is put: half way up to the plane, or on it.
const HALF_UP: Xy = [3.0, -0.0045];
const ON_PLANE: Xy = [3.0, 0.0];
/// How far the vertex answers for its edges' ends.
const HELD: f64 = 0.0097;
/// PF4202's shape: an edge that ends 1.3e-3 along, 4.9e-6 under the plane, its vertex where its
/// edges end.
const SHORT: Xy = [1.3e-3, -4.9e-6];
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
    /// Where the loose corner's vertex is put, where the shape has one.
    moved: Option<Xy>,
}

fn shape(name: &'static str, outer: &[Xy], hole: &[Xy], moved: Option<Xy>) -> Shape {
    Shape {
        name,
        outer: outer.to_vec(),
        hole: hole.to_vec(),
        moved,
    }
}

/// `p` with its corner on [`LOOSE`] at [`SHORT`].
fn short(p: &[Xy]) -> Vec<Xy> {
    p.iter()
        .map(|&q| if q == LOOSE { SHORT } else { q })
        .collect()
}

/// The face on the other side of the edge than the piece.
fn off_the_face() -> Vec<Shape> {
    vec![
        shape("notch", &NOTCH, &[], Some(HALF_UP)),
        shape("notch on plane", &NOTCH, &[], Some(ON_PLANE)),
        shape("short notch", &short(&NOTCH), &[], None),
        shape("hole over", &PLATE, &HOLE_OVER, Some(HALF_UP)),
        shape("hole over on plane", &PLATE, &HOLE_OVER, Some(ON_PLANE)),
        shape("short hole over", &PLATE, &short(&HOLE_OVER), None),
    ]
}

/// The face on the piece's side, every vertex where its edges end.
fn on_the_face() -> Vec<Shape> {
    vec![
        shape("short over", &short(&OVER), &[], None),
        shape("short hole under", &PLATE, &short(&HOLE_UNDER), None),
    ]
}

/// The face on the piece's side, at a loose corner. Built on planes. On nets the section is cut
/// at the corner, the piece from it is kept, and the face's loop does not close (`Trace`,
/// before PF7494 and after it). "hole under" with its vertex on the plane is left out: split,
/// and taken from the box, it is refused `Build` on planes, before and after.
fn on_the_face_loose() -> Vec<Shape> {
    vec![
        shape("over", &OVER, &[], Some(HALF_UP)),
        shape("over on plane", &OVER, &[], Some(ON_PLANE)),
        shape("hole under", &PLATE, &HOLE_UNDER, Some(HALF_UP)),
    ]
}

impl Shape {
    /// The volume over and under y = 0.
    fn sides(&self) -> [f64; 2] {
        [true, false].map(|up| H * (area(&self.outer, up) - area(&self.hole, up)))
    }

    fn body(&self) -> Brep {
        let body = prism(lines(&self.outer), &self.hole, [0.0, H]);
        self.moved
            .map_or_else(|| body.clone(), |to| loosened(&body, to))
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

/// `body` with its two vertices on [`LOOSE`] put at `to`, held to [`HELD`].
fn loosened(body: &Brep, to: Xy) -> Brep {
    let mut d = body.edit();
    let at: Vec<(VertexId, Point3)> = body.vertices().map(|v| (v.id(), v.point())).collect();
    let mut moved = 0;
    for (id, p) in at {
        if (p.x - LOOSE[0]).abs() < 1e-9 && (p.y - LOOSE[1]).abs() < 1e-9 {
            let v = d.vertex_mut(id).unwrap();
            v.point = Point3::new(to[0], to[1], p.z);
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

/// The volume a cut's end anywhere in the corner's ball may move, over the height, twice where
/// the edges of both operands end there.
fn held() -> f64 {
    2.0 * core::f64::consts::PI * HELD * HELD * H
}

/// A region's volume: the midpoints of its shells' enclosures.
fn region_volume(b: &Brep, r: RegionId) -> f64 {
    let e =
        |s| scx_mass::enclose_shell(b, s, 1e-5, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let shells = b.region(r).unwrap().shells();
    shells.map(|s| e(s.id())).map(|e| 0.5 * (e.lo + e.hi)).sum()
}

/// What is wrong with `body` against the volume `want`. The corner's ball of radius [`HELD`]
/// is all that is not settled ([`held`]).
///
/// One finding is let by, the check's reading and not the body's: two faces nowhere farther apart
/// than the pair's coincidence are read as one surface, and the coincidence takes in the loose
/// vertex's [`HELD`], more than the 0.009 the floor and the cut stand apart (`FacesCross`, where
/// both are kept: a join over the notch, a cut that leaves the sliver).
fn wrong(body: &Brep, want: f64, cx: &mut Cx<'_>) -> Option<String> {
    let r = scx_check::check(body, cx, scx_check::Scope::Full).unwrap();
    let v = volume(body);
    let defects: Vec<String> = r
        .list
        .iter()
        .filter(|f| {
            !matches!(f, scx_check::Finding::FacesCross { allowed, .. } if allowed.mm() >= HELD)
        })
        .map(|f| format!("{f:?}"))
        .collect();
    (!defects.is_empty() || (v - want).abs() > held())
        .then(|| format!("volume {v} against {want}, {defects:?}, {:?}", r.undecided))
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
            bad.extend(w.map(|w| format!("{name} {proofs:?} {what}: {w}")));
        };
        let got = match split(body, &Tool::Surface(&plane), &mut cx) {
            Ok(s) if s.front.is_empty() || s.back.is_empty() => Some("one side empty".into()),
            // the two sides share the cut as walls, so the body is no one solid: each side's
            // volume, by its regions
            Ok(s) => [(&s.front, up), (&s.back, down)]
                .into_iter()
                .find_map(|(side, want)| {
                    let v: f64 = side.iter().map(|&r| region_volume(&s.done.body, r)).sum();
                    ((v - want).abs() > held()).then(|| format!("side {v} against {want}"))
                }),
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

/// What fails of every cut of `shapes`, on planes, or `nets`.
fn failed(shapes: &[Shape], nets: bool) -> Vec<String> {
    shapes
        .iter()
        .flat_map(|s| {
            let body = if nets { on_nets(&s.body()) } else { s.body() };
            cuts(s.name, &body, s.sides())
        })
        .collect()
}

/// Before PF7494 every one of these but the short ones was refused `Trace`: the piece was kept
/// in the notch, outside the material.
#[test]
fn a_cut_beside_an_edge_is_dropped_off_the_faces_side() {
    let bad = failed(&off_the_face(), false);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// A box joined over a short notch or hole is refused `NonManifold` on nets, before PF7494 and
/// after it: no piece of its sections is judged by the rule. A refusal by name is let by there,
/// never a wrong body.
#[test]
fn a_cut_beside_an_edge_is_dropped_off_the_faces_side_on_nets() {
    let mut bad = failed(&off_the_face(), true);
    bad.retain(|b| {
        !(b.starts_with("short ") && b.contains(" Union ") && b.contains("NonManifold"))
    });
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn a_cut_beside_an_edge_is_kept_on_the_faces_side() {
    let bad = failed(&on_the_face(), false);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn a_cut_beside_an_edge_is_kept_on_the_faces_side_on_nets() {
    let bad = failed(&on_the_face(), true);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn a_cut_over_an_edge_to_a_loose_corner_builds() {
    let bad = failed(&on_the_face_loose(), false);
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
    let body = loosened(&prism(outer, &[], [0.0, H]), HALF_UP);
    let want = [H * area(&NOTCH, true), H * (area(&NOTCH, false) - segment)];
    let bad = cuts("round floor", &body, want);
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// `p` where its coordinate `k` is at least `from`.
fn past(p: &[Xy], k: usize, from: f64) -> Vec<Xy> {
    let mut kept = Vec::new();
    for (a, b) in p.iter().zip(p.iter().cycle().skip(1)) {
        let (da, db) = (a[k] - from, b[k] - from);
        if da >= 0.0 {
            kept.push(*a);
        }
        if da * db < 0.0 {
            kept.push([0, 1].map(|i| a[i] + (b[i] - a[i]) * da / (da - db)));
        }
    }
    kept
}

/// The notch's loose corner put up to 0.0045 off its edges' ends, and a box with its own corner
/// there. Under the floor's end the box's corner stands 0.0045 inside the part; the box and the
/// part go on under the notch's rising side, so the intersection is one body with the closed
/// form's volume. Before PF7494 it was refused `ThinnerThanResolution`: the corner was read as
/// a lump of its own between the box and the floor, which ends at that corner.
#[test]
fn a_box_with_its_corner_on_a_loose_corner_cuts_meets_and_joins() {
    let mut bad = Vec::new();
    for off in [
        [0.0, -0.0045],
        [0.002, -0.0045],
        [-0.002, -0.0045],
        [0.0045, 0.0],
        [0.0, 0.003],
        [0.0, 0.0045],
    ] {
        let at = [LOOSE[0] + off[0], LOOSE[1] + off[1]];
        let body = loosened(&prism(lines(&NOTCH), &[], [0.0, H]), at);
        let block = [at, [9.0, at[1]], [9.0, 7.0], [at[0], 7.0]];
        let tool = prism(lines(&block), &[], [-1.0, 2.0]);
        let part = H * twice(&NOTCH) / 2.0;
        let boxed = 3.0 * twice(&block) / 2.0;
        let common = H * twice(&past(&past(&NOTCH, 0, at[0]), 1, at[1])) / 2.0;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            for (what, op, x, y, want) in [
                ("met", BooleanOp::Intersect, &body, &tool, common),
                ("box met", BooleanOp::Intersect, &tool, &body, common),
                ("cut", BooleanOp::Subtract, &body, &tool, part - common),
                ("box cut", BooleanOp::Subtract, &tool, &body, boxed - common),
                (
                    "joined",
                    BooleanOp::Union,
                    &body,
                    &tool,
                    part + boxed - common,
                ),
                (
                    "box joined",
                    BooleanOp::Union,
                    &tool,
                    &body,
                    part + boxed - common,
                ),
            ] {
                let got = match boolean(x, y, op, &mut cx) {
                    Ok(d) => wrong(&d.body, want, &mut cx),
                    Err(e) => Some(format!("{e:?}")),
                };
                bad.extend(got.map(|w| format!("{off:?} {proofs:?} {what}: {w}")));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
