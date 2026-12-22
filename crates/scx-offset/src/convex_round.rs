// Written for solidcorex. Apache-2.0.
//! A convex polyhedron grown with round joins, made piece by piece.
//!
//! Everything within `d` of a convex polyhedron is bounded by one piece for each of its faces,
//! edges and corners (Steiner): the face moved out by `d`, the cylinder of radius `d` about the
//! edge between the two moved faces, and the ball of radius `d` about the corner between the
//! cylinders there. All are trimmed by the same points and curves: a corner `v` of a face with
//! outward normal `n` goes to `v + d n`, an edge to its copy on each of its two faces, and at
//! each end of an edge the arc about the corner joins the two copies. So the ball's trims are
//! one arc for each edge of the corner, however many edges meet there.
//!
//! This is the pin's own construction (`offset_geometry_creation.rs`: `edge_offset`, and
//! `vertex_offset_with_backend`, whose cap is trimmed by the corner's three arcs, or four since
//! #33153). The other route of [`crate::round`] rolls the ball on the extended join, which needs
//! the moved faces of a corner to meet in one point. Moved planes of a corner of four or more
//! faces in general do not: the extended join has a short edge there that the body has not, and
//! no tube belongs on it. The route is chosen from the body before anything is built
//! ([`convex`]).

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, FaceSide, Origin, ShellId,
    VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::atan2;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};

use crate::error::{OffsetDefect, OffsetError};
use crate::join::Offset;

/// A face of the polyhedron: its outward unit normal, and its edges in loop order, each with
/// the corners the loop runs it from and to.
struct Side {
    out: Vec3,
    /// The shells outside and inside the solid.
    shells: [ShellId; 2],
    ring: Vec<(EdgeId, VertexId, VertexId)>,
}

/// The body as a convex polyhedron grown by `d`.
pub(crate) struct Convex {
    d: f64,
    sides: BTreeMap<FaceId, Side>,
    /// Each edge's two faces.
    edges: BTreeMap<EdgeId, [FaceId; 2]>,
}

/// `body` as a convex polyhedron that `asks` grows by one distance; `None` for any other body
/// or ask, one whose rounds are under the smallest round, and one with a turn across an edge
/// too slight for an arc longer than the resolution.
pub(crate) fn convex(body: &Brep, asks: &[(FaceId, Length)]) -> Option<Convex> {
    let res = body.resolution();
    let d = asks.first()?.1.mm();
    if d.is_nan()
        || d <= 0.0
        || !scx_blend::radius_supported(d, res.zone().mm())
        || asks.len() != body.faces().len()
        || asks.iter().any(|(_, a)| a.mm().to_bits() != d.to_bits())
        || body.regions().len() != 2
        || body.shells().len() != 2
    {
        return None;
    }
    let mut sides = BTreeMap::new();
    let mut edges: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    let mut corners: BTreeMap<VertexId, usize> = BTreeMap::new();
    for face in body.faces() {
        let Surface::Plane(p) = face.surface() else {
            return None;
        };
        let front = face.shell(FaceSide::Front);
        let back = face.shell(FaceSide::Back);
        let (out, shells) = match (front.region().is_solid(), back.region().is_solid()) {
            (false, true) => (p.frame().z().as_vec(), [front.id(), back.id()]),
            (true, false) => (-p.frame().z().as_vec(), [back.id(), front.id()]),
            _ => return None,
        };
        let mut loops = face.loops();
        let (Some(only), None) = (loops.next(), loops.next()) else {
            return None;
        };
        let mut ring = Vec::new();
        for u in only.uses() {
            let EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            } = u.edge().shape()
            else {
                return None;
            };
            // The corner stands on the plane as far as the body's geometry is told apart.
            let off = (u.start().point() - p.frame().origin()).dot(out);
            if off.is_nan() || off.abs() > res.approx().mm() {
                return None;
            }
            edges.entry(u.edge().id()).or_default().push(face.id());
            *corners.entry(u.start().id()).or_default() += 1;
            ring.push((u.edge().id(), u.start().id(), u.end().id()));
        }
        sides.insert(face.id(), Side { out, shells, ring });
    }
    if corners.values().any(|&n| n < 3)
        || corners.len() != body.vertices().len()
        || edges.len() != body.edges().len()
    {
        return None;
    }
    let mut pairs = BTreeMap::new();
    for (e, faces) in edges {
        let [f, g] = faces[..] else {
            return None;
        };
        let (a, b) = (sides.get(&f)?, sides.get(&g)?);
        // Convex: `g`'s material side of the edge lies behind `f`. The loop of `f` runs
        // counter-clockwise about its surface's normal, so the way into `g` across the edge
        // is read from a corner of `g` off the edge.
        let (_, v, w) = *a.ring.iter().find(|r| r.0 == e)?;
        let at = body.vertex(v)?.point();
        let along = (body.vertex(w)?.point() - at).normalized()?.as_vec();
        let turn = atan2(a.out.cross(b.out).length(), a.out.dot(b.out));
        if turn <= crate::round::SMOOTH || d * turn <= res.zone().mm() {
            return None;
        }
        // The deepest corner of `g` under `f`'s plane, by the furthest across the edge.
        let across = b
            .ring
            .iter()
            .filter_map(|r| body.vertex(r.1).map(|x| x.point() - at))
            .map(|x| (x - along * x.dot(along), x.dot(a.out)))
            .max_by(|x, y| x.0.length().total_cmp(&y.0.length()))?;
        if across.1 >= 0.0 {
            return None;
        }
        pairs.insert(e, [f, g]);
    }
    Some(Convex {
        d,
        sides,
        edges: pairs,
    })
}

fn geometry() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

fn table(e: scx_brep::TableFull) -> OffsetError {
    OffsetError::Defect(OffsetDefect::Table(e))
}

/// An edge of the result between two of its vertices, `from` where its curve starts.
#[derive(Clone, Copy)]
struct Made {
    edge: EdgeId,
    from: VertexId,
}

impl Made {
    /// The edge run from the vertex `v`.
    fn run(self, v: VertexId) -> (EdgeId, Sense) {
        let sense = if self.from == v {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        (self.edge, sense)
    }
}

/// `body` grown as `plan` read it (module docs). The faces keep their ids; each cylinder comes
/// from its edge and each ball from its corner.
///
/// # Errors
///
/// [`OffsetError::Stopped`]; a defect where a piece's geometry or the draft does not finish.
pub(crate) fn grown(
    body: &Brep,
    plan: &Convex,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    cx.stop.check().map_err(|_| OffsetError::Stopped)?;
    let d = plan.d;
    let radius = Length::from_mm(d);
    let mut draft = body.edit();
    let point = |v: VertexId| {
        body.vertex(v)
            .map(scx_brep::Vertex::point)
            .ok_or_else(geometry)
    };
    // Each corner of each face, moved with it.
    let mut feet: BTreeMap<(FaceId, VertexId), (VertexId, Point3)> = BTreeMap::new();
    for (&f, side) in &plan.sides {
        for &(_, v, _) in &side.ring {
            let p = point(v)? + side.out * d;
            let id = draft.add_vertex(VertexRecord::new(p)).map_err(table)?;
            feet.insert((f, v), (id, p));
        }
    }
    let foot = |f: FaceId, v: VertexId| feet.get(&(f, v)).copied().ok_or_else(geometry);
    // Each edge's copy on each of its faces.
    let mut lines: BTreeMap<(EdgeId, FaceId), Made> = BTreeMap::new();
    for (&f, side) in &plan.sides {
        for &(e, v, w) in &side.ring {
            let ((a, p), (b, q)) = (foot(f, v)?, foot(f, w)?);
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p).map_err(|_| geometry())?),
                interval: Extent1d::new(0.0, 1.0).ok_or_else(geometry)?,
            };
            let edge = draft
                .add_edge(EdgeGeom::new(shape, [a, b]))
                .map_err(table)?;
            lines.insert((e, f), Made { edge, from: a });
        }
    }
    let line = |e: EdgeId, f: FaceId| lines.get(&(e, f)).copied().ok_or_else(geometry);
    // The faces, moved.
    for (&f, side) in &plan.sides {
        let Some(Surface::Plane(p)) = body.face(f).map(scx_brep::Face::surface) else {
            return Err(geometry());
        };
        let fr = p.frame();
        let moved =
            Frame::new(fr.origin() + side.out * d, *fr.z(), *fr.x()).ok_or_else(geometry)?;
        let surface = Surface::Plane(Plane::new(moved));
        let mut ring = Vec::with_capacity(side.ring.len());
        for &(e, v, _) in &side.ring {
            ring.push(line(e, f)?.run(foot(f, v)?.0));
        }
        let loops = draft
            .exact_loops(&surface, &[ring], cx.doc)
            .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
        draft
            .edit_face(f, |rec| {
                rec.surface = surface;
                rec.loops = loops;
            })
            .ok_or_else(geometry)?;
    }
    // The cylinders, and the arcs about the corners that end them.
    let mut arcs: BTreeMap<(EdgeId, VertexId), Made> = BTreeMap::new();
    for (&e, &[f, g]) in &plan.edges {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        let side = plan.sides.get(&f).ok_or_else(geometry)?;
        let (_, a, b) = *side.ring.iter().find(|r| r.0 == e).ok_or_else(geometry)?;
        let other = plan.sides.get(&g).ok_or_else(geometry)?;
        for v in [a, b] {
            let ((from, p), (to, q)) = (foot(f, v)?, foot(g, v)?);
            let curve = arc(point(v)?, p, q, radius)?;
            let edge = draft
                .add_edge(EdgeGeom::new(curve, [from, to]))
                .map_err(table)?;
            arcs.insert((e, v), Made { edge, from });
        }
        // Along `out x other`, the turn from `f` to `g` is counter-clockwise from outside when
        // the line on `f` runs against it.
        let (pa, pb) = (point(a)?, point(b)?);
        let turn = side.out.cross(other.out);
        let (v, w) = if (pb - pa).dot(turn) > 0.0 {
            (a, b)
        } else {
            (b, a)
        };
        let axis = (pb - pa) * if v == a { 1.0 } else { -1.0 };
        let frame = Frame::new(pa, axis, side.out).ok_or_else(geometry)?;
        let surface = Surface::Cylinder(
            Cylinder::new(frame, radius, Sense::Forward).map_err(|_| geometry())?,
        );
        let end = |v: VertexId| arcs.get(&(e, v)).copied().ok_or_else(geometry);
        // The turn about the axis at its start, along it on `g`, back at its end, and home.
        let ring = vec![
            end(v)?.run(foot(f, v)?.0),
            line(e, g)?.run(foot(g, v)?.0),
            end(w)?.run(foot(g, w)?.0),
            line(e, f)?.run(foot(f, w)?.0),
        ];
        piece(&mut draft, surface, ring, side.shells, Origin::Edge(e), cx)?;
    }
    // The balls, each round the arcs of its corner's edges: across each edge to the next face,
    // and there to the face's other edge at the corner.
    let shells = plan.sides.values().next().ok_or_else(geometry)?.shells;
    for v in body.vertices().map(scx_brep::Vertex::id) {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        let around = |f: FaceId| -> Result<[EdgeId; 2], OffsetError> {
            let ring = &plan.sides.get(&f).ok_or_else(geometry)?.ring;
            let out = ring.iter().find(|r| r.1 == v).ok_or_else(geometry)?.0;
            let into = ring.iter().find(|r| r.2 == v).ok_or_else(geometry)?.0;
            Ok([out, into])
        };
        let first = *plan
            .sides
            .iter()
            .find(|(_, s)| s.ring.iter().any(|r| r.1 == v))
            .ok_or_else(geometry)?
            .0;
        let mut faces = vec![first];
        let mut ring = Vec::new();
        let [mut e, _] = around(first)?;
        let mut at = first;
        loop {
            ring.push(arcs.get(&(e, v)).ok_or_else(geometry)?.run(foot(at, v)?.0));
            let &[f, g] = plan.edges.get(&e).ok_or_else(geometry)?;
            at = if at == f { g } else { f };
            if at == first {
                break;
            }
            if ring.len() > plan.edges.len() {
                return Err(geometry());
            }
            let [x, y] = around(at)?;
            e = if x == e { y } else { x };
            faces.push(at);
        }
        let centre = point(v)?;
        let mut out = Vec::with_capacity(faces.len());
        for &f in &faces {
            out.push(foot(f, v)?.1 - centre);
        }
        // Counter-clockwise from outside: about the middle of the feet the loop turns left.
        let middle = out.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, &w| s + w);
        let turned: f64 = out
            .iter()
            .zip(out.iter().cycle().skip(1))
            .map(|(p, q)| p.cross(*q).dot(middle))
            .sum();
        if turned < 0.0 {
            ring.reverse();
            for u in &mut ring {
                u.1 = u.1.reversed();
            }
        }
        let ball = scx_blend::patch_sphere(centre, d, &out).ok_or_else(geometry)?;
        piece(&mut draft, ball, ring, shells, Origin::Vertex(v), cx)?;
    }
    for &e in plan.edges.keys() {
        draft.remove_edge(e).ok_or_else(geometry)?;
    }
    for v in body.vertices().map(scx_brep::Vertex::id) {
        draft.remove_vertex(v).ok_or_else(geometry)?;
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    // The pieces of a convex body lie on its parallel surface, which never meets itself, so
    // nothing is left for the join's gate to find.
    let work = (plan.sides.len() + plan.edges.len()) as u64;
    Ok(Done::new(made, changes, Report::empty(work)))
}

/// The arc about `centre` from `p` to `q`, the short way.
fn arc(centre: Point3, p: Point3, q: Point3, r: Length) -> Result<EdgeShape, OffsetError> {
    let (x, y) = (p - centre, q - centre);
    let normal = x.cross(y);
    let frame = Frame::new(centre, normal, x).ok_or_else(geometry)?;
    let turn = atan2(normal.length(), x.dot(y));
    Ok(EdgeShape::Curve {
        curve: Curve::Circle(Circle::new(frame, r, Sense::Forward).map_err(|_| geometry())?),
        interval: Extent1d::new(0.0, turn).ok_or_else(geometry)?,
    })
}

/// A new face on `surface`, its normal outward, round `ring`.
fn piece(
    draft: &mut Draft,
    surface: Surface,
    ring: Vec<(EdgeId, Sense)>,
    shells: [ShellId; 2],
    from: Origin,
    cx: &Cx<'_>,
) -> Result<(), OffsetError> {
    let loops = draft
        .exact_loops(&surface, &[ring], cx.doc)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
    let face = draft
        .add_face(FaceRecord::new(surface, shells, loops))
        .map_err(table)?;
    draft
        .derive(face, from)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Lineage(e)))
}
