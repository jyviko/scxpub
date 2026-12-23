// Written for solidcorex. Apache-2.0.
//! A cylinder's seam turned through a vertex of its face (pin #27115: the blend's
//! `seam_pieces::cylinder_seam_through`, the surface turned about its axis by the angle from
//! the seam to the point, given to `seam_turn::turn_seam`).
//!
//! The face wraps about its axis: its one seam is a ruling from a closed circle about the
//! axis (its rim) to a vertex on a feature (two tubes mitred: the mitre's ellipse, in pieces).
//! The seam is turned so that its ruling runs through a vertex `to` that the face's loop
//! already has (a point where the ellipse's halves meet): the rim's end of the seam turns
//! with the surface, as [`super::turn_seam`] turns it, and the feature's end is carried from
//! the vertex it ended at to `to`, the seam grown or shrunk along its ruling to `to`'s height
//! (the loop relinked as for a seam moved off a feature, [`super::lift`]). The two pieces of
//! the feature that the old seam end split are then joined there where the caller asks.
//!
//! A sphere's seam (row PF6154, beyond the pin, which turns only cylinders' seams) is a
//! meridian from its pole to a vertex on a feature (a box's foot on the sphere): turned the
//! same way, the pole (on the axis) stays, and the feature's end is carried to `to` along the
//! turned meridian, grown or shrunk to `to`'s height.
//!
//! A cone's seam is a ruling as a cylinder's is, and a torus's a circle of its tube, from a rim
//! about the axis to a vertex on a feature (row PF7211: a chamfer or round all the way round a
//! ball's flat, meeting its neighbours in sharp lines): both turned as a cylinder's.
//!
//! A sphere's NURBS twin (row PF6209), a closed B-spline whose seam runs from a pole of its
//! net, is moved in its parameter instead ([`super::spline`], "Through a vertex"): the seam
//! becomes the net's `u` iso line through `to`, with the same proofs read in `uv`.
//!
//! The turn crosses no other edge: every edge of the face not at `to` keeps its hull of
//! angles clear of the new seam's, and an edge ending at `to` is proved to reach the new
//! seam's angle only at `to` (its hull clear away from `to`, its angle about the axis strictly
//! monotone on the stretch next to `to`: the cross term of its point and its derivative's
//! enclosure keeps one sign).

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::lift::{Ends, at_height, meridian, move_end};
use super::{
    FaceRead, Hull, Layout, Rims, Rotation, SeamError, Turned, carried, chain, layout, moves,
    read_draft, seam_frame, turned_surface, write_all_fitting,
};
use crate::document::Document;
use crate::draft::Draft;
use crate::id::{FaceId, VertexId};
use crate::record::EdgeShape;

/// The most halvings of an edge's stretch next to `to` before its clearance is given up.
const HALVINGS: u32 = 16;
/// The most halvings of that stretch in search of a part within the zone of `to`: as many as a
/// double has bits.
const ZONE_HALVINGS: u32 = 52;

/// Turns cylinder, cone, torus or sphere face `face`'s seam about its axis so that it runs
/// through vertex `to` of the face's loop (module docs); a closed B-spline face's seam from a pole is moved in `u`
/// to `to` alike. Where `join` is set, the two edges the old seam's feature
/// end split are joined at the vertex it left ([`chain::join_inner`]: only where they run
/// on, the draft unchanged otherwise); the caller leaves them apart where their crease
/// closes there (the pin's `seam_turn::crease_closes_at`). A seam that already ends at `to`
/// is left as it is (a turn by 0).
///
/// # Errors
///
/// [`SeamError`], the draft unchanged: an absent face or vertex, a pending edge; a face that
/// is not a cylinder, a cone, a torus, a sphere or a closed B-spline ([`SeamError::NotClosed`] for a face
/// with no seam); a seam
/// other than one ruling or tube circle from a closed rim to a feature, or on a sphere one
/// meridian from a pole to a feature ([`SeamError::SeamShape`]); `to` not on the
/// face's loop, on the axis, or off the turned ruling ([`SeamError::OffRuling`]); an edge
/// the turned seam would cross, or one ending at `to` not proved clear
/// ([`SeamError::Crossing`]); the exact writer's refusal ([`SeamError::Pcurves`]).
pub fn turn_seam_through(
    draft: &mut Draft,
    face: FaceId,
    to: VertexId,
    join: bool,
    doc: &Document,
) -> Result<Turned, SeamError> {
    through(draft, face, to, join, *doc, Proofs::Prove, None)
}

/// [`turn_seam_through`], a face whose pcurves the exact writer cannot write (a fitted
/// intersection curve of a Boolean's draft) written by the fitting writer on `budget`
/// instead, each fitted use proved with no raise: its gap certified within D10's sum, its
/// edge's reach, the zone and its certified off-surface gap. The exact writer runs under the
/// caller's `proofs` ([`Draft::write_pcurves_under`]).
///
/// # Errors
///
/// As [`turn_seam_through`]; [`SeamError::Pcurves`] also where a fit is not proved or is
/// raised (past D10's sum).
#[allow(clippy::too_many_arguments)]
pub fn turn_seam_through_fitting(
    draft: &mut Draft,
    face: FaceId,
    to: VertexId,
    join: bool,
    doc: &Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Turned, SeamError> {
    through(draft, face, to, join, *doc, proofs, Some((budget, stop)))
}

/// [`turn_seam_through`], fitting where `fit` gives a budget.
fn through(
    draft: &mut Draft,
    face: FaceId,
    to: VertexId,
    join: bool,
    doc: Document,
    proofs: Proofs,
    fit: Option<(&mut Budget, &Stop)>,
) -> Result<Turned, SeamError> {
    let zone = doc.resolution().zone().mm();
    let read = read_draft(draft, face, zone)?;
    // a closed B-spline (a sphere's NURBS twin, row PF6209): moved in its parameter
    if let Some(c) = super::spline::closed(&read.surface) {
        return super::spline::through(draft, face, &read, &c, to, join, doc);
    }
    let off = || SeamError::OffRuling { face, vertex: to };
    let sphere = match read.surface {
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Torus(_) => false,
        Surface::Sphere(_) => true,
        _ => return Err(SeamError::NotClosed { face }),
    };
    let target = draft
        .vertex(to)
        .ok_or_else(|| SeamError::Absent { entity: to.into() })?
        .record()
        .point;
    if !read.edges.iter().any(|e| e.ends.contains(&to)) {
        return Err(off());
    }
    let frame = seam_frame(read.cut_surface(face)?, face)?;
    let whole = layout(&read, &frame);
    let seam = match whole.seams.as_slice() {
        [] => return Err(SeamError::NotClosed { face }),
        &[seam] => seam,
        &[first, ..] => {
            return Err(SeamError::SeamShape {
                face,
                edge: read
                    .edges
                    .get(first)
                    .ok_or(SeamError::NotClosed { face })?
                    .id,
            });
        }
    };
    let e = read.edges.get(seam).ok_or_else(off)?.clone();
    let shape_err = SeamError::SeamShape { face, edge: e.id };
    // a cylinder's seam is a ruling, a sphere's a meridian from its pole (row PF6154)
    let EdgeShape::Curve { curve, interval } = &e.shape else {
        return Err(shape_err);
    };
    let reach = e.reach.max(zone);
    match curve {
        Curve::Line(_) if matches!(read.surface, Surface::Cylinder(_) | Surface::Cone(_)) => {}
        // a tube circle: `cut_spread_of` proves below that it stands in a half-plane of the axis
        Curve::Circle(_) if matches!(read.surface, Surface::Torus(_)) => {}
        Curve::Circle(c) if sphere && meridian(c, &frame, reach) => {}
        _ => return Err(shape_err),
    }
    if e.ends.contains(&to) {
        return Ok(Turned {
            face,
            by: 0.0,
            was: read.surface.clone(),
            from: read.cut_surface(face)?.clone(),
            now: read.surface,
            edges: Vec::new(),
            vertices: Vec::new(),
            neighbours: Vec::new(),
            joins: Vec::new(),
            carried_whole: false,
            lifted: None,
            spline: None,
            slid: false,
        });
    }
    // The feature's end of the seam: the one end whose leaving makes the rest a layout the
    // turn carries (the other end on a closed rim about the axis, or a sphere's pole: on the
    // axis, so no vertex but the feature's end moves).
    let edges = || {
        draft
            .edges()
            .map(|x| (x.id(), x.ends(), x.fins().any(|f| f.face != face)))
    };
    let mut found = None;
    for (end, &left) in e.ends.iter().enumerate() {
        if !whole.moved.contains(&left) {
            continue;
        }
        let moved: Vec<VertexId> = whole.moved.iter().copied().filter(|&v| v != left).collect();
        // a sphere's seam from its pole: the pole stays where it is (on the axis)
        let at_pole = sphere && moved.is_empty();
        let (mut rims, mut rest) = (Vec::new(), Vec::new());
        for (i, g) in read.edges.iter().enumerate() {
            if i == seam {
                continue;
            }
            if g.ends.iter().any(|v| moved.contains(v)) {
                rims.push(i);
            } else {
                rest.push(i);
            }
        }
        let lay = Layout {
            seams: vec![seam],
            rims,
            rest,
            moved,
        };
        let others = edges().filter(|(id, ..)| *id != e.id);
        if (lay.moved.is_empty() && !at_pole)
            || carried(&read, &frame, &lay, face, Rims::Closed, others).is_err()
        {
            continue;
        }
        if found.is_some() {
            return Err(shape_err);
        }
        found = Some((end, left, lay));
    }
    let Some((end, left, mut lay)) = found else {
        return Err(shape_err);
    };
    // The turn: the angle of `to` about the axis from the seam, in turns.
    let w = target - frame.origin();
    let (x, y) = (w.dot(frame.x().as_vec()), w.dot(frame.y().as_vec()));
    if fmath::hypot(x, y) <= e.reach.max(zone) {
        return Err(off());
    }
    let by = (fmath::atan2(y, x) / TAU).rem_euclid(1.0);
    let rot = Rotation::new(frame, by);
    // The seam grown (or shrunk) along its ruling to `to`'s height, its feature end landing
    // on `to` once turned.
    let h = w.dot(frame.z().as_vec());
    let s = at_height(curve, *interval, &frame, h).ok_or_else(off)?;
    let grown_iv = if end == 0 {
        Extent1d::new(s, interval.max())
    } else {
        Extent1d::new(interval.min(), s)
    }
    .ok_or_else(off)?;
    if (rot.point(curve.point(s)) - target).length() > reach
        || (curve.point(grown_iv.max()) - curve.point(grown_iv.min())).length() <= reach
    {
        return Err(off());
    }
    let mut grown: FaceRead = read.clone();
    if let Some(g) = grown.edges.get_mut(seam) {
        g.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: grown_iv,
        };
    }
    // An edge is proved to meet the new seam only at `to` against the seam's one angle, the
    // seam's spread about it allowed for.
    let spread = super::cut_spread_of(&grown, &frame, &[seam], face)?;
    if !spread.on {
        return Err(SeamError::CutShape { face, edge: e.id });
    }
    // The edges ending at `to` meet the new seam there: each proved to meet it nowhere
    // farther from `to` than `to` is held within, then left out of the crossing test the moves make.
    let held = draft
        .vertex(to)
        .and_then(|v| v.accuracy().map(|a| a.acc.length().mm()))
        .map_or(zone, |a| a.max(zone));
    let mut at_to = Vec::new();
    for &i in &lay.rest {
        let Some(g) = read.edges.get(i) else { continue };
        if g.ends.contains(&to) {
            if !clear_but_at(g, &frame, (by, spread.most), (to, target, held)) {
                return Err(SeamError::Crossing { face, edge: g.id });
            }
            at_to.push(i);
        }
    }
    lay.rest.retain(|i| !at_to.contains(i));
    let (moved_edges, vertices, neighbours) = moves(draft, &grown, &frame, &lay, &rot, by, face)?;
    let now = turned_surface(read.cut_surface(face)?, &frame, by, face)?;
    let backup = draft.clone();
    let ends = Ends {
        seam: e.id,
        end,
        left,
        at: loop_of(draft, face, e.id).ok_or_else(off)?,
    };
    if move_end(draft, face, ends, to).is_none() {
        *draft = backup;
        return Err(off());
    }
    let shapes: Vec<_> = moved_edges
        .iter()
        .map(|(id, _, after)| (*id, after.clone()))
        .collect();
    let points: Vec<_> = vertices.iter().map(|&(id, _, after)| (id, after)).collect();
    if let Err(err) = write_all_fitting(
        draft,
        doc,
        (face, now.clone()),
        &neighbours,
        &shapes,
        &points,
        proofs,
        fit,
    ) {
        *draft = backup;
        return Err(err);
    }
    let joins = if join {
        chain::join_inner(draft, &[left], doc)
    } else {
        Vec::new()
    };
    Ok(Turned {
        face,
        by,
        from: read.cut_surface(face)?.clone(),
        was: read.surface,
        now,
        edges: moved_edges,
        vertices,
        neighbours,
        joins,
        carried_whole: false,
        slid: true,
        lifted: None,
        spline: None,
    })
}

/// The loop of `face` holding `seam`.
fn loop_of(draft: &Draft, face: FaceId, seam: crate::id::EdgeId) -> Option<usize> {
    draft
        .face(face)?
        .record()
        .loops
        .iter()
        .position(|l| l.uses.iter().any(|u| u.edge == seam))
}

/// Whether edge `g`, ending at vertex `to` (and not closed there), whose point `target` is held
/// within `zone`, meets a seam within `spread` of the half-plane at the angle `by` (turns)
/// about `frame`'s axis nowhere farther than `zone` from `target`. For some halving of the
/// stretch next to `to`:
/// - the hull of the rest of the edge, the spread added, is clear of `by`;
/// - on the stretch, ahead of the axis toward `by`, the angle is strictly monotone (the cross
///   term `x y' - y x'` of the enclosed point and derivative keeps one sign);
/// - where the edge has left the zone its angle from `by` is past any the seam reaches: the
///   seam's nominal angle alone would let the edge meet its actual ruling farther along. The
///   angle only grows from there, so the edge stays at least the least distance ahead of the
///   axis times that angle's tangent to the side.
fn clear_but_at(
    g: &super::FaceEdge,
    frame: &Frame,
    (by, spread): (f64, f64),
    (to, target, zone): (VertexId, Point3, f64),
) -> bool {
    let EdgeShape::Curve { curve, interval } = &g.shape else {
        return false;
    };
    if g.ends[0] == g.ends[1] {
        return false;
    }
    let at_hi = g.ends[1] == to;
    let (lo, hi) = (interval.min(), interval.max());
    let o = frame.origin();
    // toward the angle `by`, and across it the way the angle grows
    let ahead = Rotation::new(*frame, by).x();
    let aside = frame.z().as_vec().cross(ahead);
    let dot =
        |[a, b, c]: [Ivl; 3], v: Vec3| a * Ivl::from(v.x) + b * Ivl::from(v.y) + c * Ivl::from(v.z);
    let from = |p: &Point3<Ivl>, q: Point3| {
        [
            p.x - Ivl::from(q.x),
            p.y - Ivl::from(q.y),
            p.z - Ivl::from(q.z),
        ]
    };
    // The stretch `step` long next to `to`, and where it ends.
    let next_to = |step: f64| {
        if at_hi {
            (hi - step, hi, hi - step)
        } else {
            (lo, lo + step, lo + step)
        }
    };
    let leaves = |step: f64| {
        let (a, b, _) = next_to(step);
        let jet = curve.enclose_jet_over(a, b);
        let [d] = jet.d;
        let w = from(&jet.point, o);
        let (x, y) = (dot(w, ahead), dot(w, aside));
        let d = [d.x, d.y, d.z];
        let cross = x * dot(d, aside) - y * dot(d, ahead);
        if !(cross.is_finite() && cross.mig() > 0.0 && x.is_finite() && x.lo > 0.0) {
            return false;
        }
        // Which side of `by` the edge heads for, away from `to`.
        let side = if (cross.lo > 0.0) == at_hi { -1.0 } else { 1.0 };
        // The longest halving of the stretch proved within the zone.
        let mut inside = step;
        for _ in 0..ZONE_HALVINGS {
            let (a, b, end) = next_to(inside);
            let [u, v, w] = from(&curve.enclose_jet_over(a, b).point, target).map(Ivl::mag);
            if fmath::hypot(fmath::hypot(u, v), w) * (1.0 + 1e-12) <= zone {
                let w = from(&curve.enclose_jet_over(end, end).point, o);
                let (far, off) = (dot(w, ahead).hi, dot(w, aside));
                let off = if side > 0.0 { off.lo } else { -off.hi };
                return x.lo * off > spread * far * (1.0 + 1e-12);
            }
            inside *= 0.5;
        }
        false
    };
    let mut step = 0.5 * (hi - lo);
    for _ in 0..HALVINGS {
        let (a, b, _) = next_to(step);
        let far = if at_hi {
            Extent1d::new(lo, a)
        } else {
            Extent1d::new(b, hi)
        };
        let Some(far) = far else { return false };
        let mut hull = Hull::new();
        hull.add_curve(frame, curve, far, g.reach + spread);
        if !hull.holds(by) && leaves(step) {
            return true;
        }
        step *= 0.5;
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::id::EdgeId;
    use crate::seam::{FaceEdge, Spread, spread_on};
    use scx_curve::Line;

    /// An edge that leaves a vertex by less than the seam stands off its half-plane is met by
    /// the turned seam farther along, though its angle only grows: a ruling 2^-20 to either
    /// side of `u = 0` on a wall of radius 1 about an axis through (0, 2^26, 0), where that is
    /// within the coordinates' rounding, turned a quarter turn to the vertex a radius along y,
    /// and an edge leaving by 2^-10 a unit up, met 2^-10 up, 98 zones away. The exact ruling is
    /// met at the vertex only: by that edge on the wall at the origin, and by a steeper one on
    /// the far wall.
    #[test]
    fn an_edge_is_left_out_only_where_the_turned_seam_meets_it_at_the_vertex() {
        let (to, zone) = (VertexId::from_raw(1), 1e-5);
        let ask = |at: Vec3, seam: f64, lean: f64| {
            let o = Point3::ORIGIN + at;
            let frame = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let ruling = Line::new(o + Vec3::new(1.0, seam, 0.0), Vec3::Z).unwrap();
            let spread: Spread = spread_on(&ruling.into(), over, &frame, zone).unwrap();
            assert!(spread.on && spread.most >= seam.abs(), "{spread:?}");
            let target = o + Vec3::Y;
            let line = Line::new(target, Vec3::new(lean, 0.0, 1.0)).unwrap();
            // the turned seam is the ruling through (-seam, 1, 0)
            if seam != 0.0 && (seam > 0.0) == (lean < 0.0) {
                let t = seam.abs() / lean.abs();
                let turned = o + Vec3::new(-seam, 1.0, t);
                assert!((line.point(t) - turned).length() < 1e-12 && t > 90.0 * zone);
            }
            // from the vertex on, and up to it
            let back = Line::new(line.point(1.0), Vec3::new(-lean, 0.0, -1.0)).unwrap();
            [(line, 0), (back, 1)].map(|(line, at)| {
                let mut ends = [VertexId::from_raw(2); 2];
                ends[at] = to;
                let g = FaceEdge {
                    id: EdgeId::from_raw(0),
                    shape: EdgeShape::Curve {
                        curve: line.into(),
                        interval: over,
                    },
                    ends,
                    reach: zone,
                    uses: 1,
                };
                clear_but_at(&g, &frame, (0.25, spread.most), (to, target, zone))
            })
        };
        let far = Vec3::new(0.0, 67_108_864.0, 0.0);
        let (off, lean) = (1.0 / 1_048_576.0, 1.0 / 1024.0);
        for seam in [off, -off] {
            for lean in [lean, -lean] {
                assert_eq!(ask(far, seam, lean), [false; 2], "{seam} {lean}");
            }
        }
        for side in [1.0, -1.0] {
            assert_eq!(ask(Vec3::ZERO, 0.0, side * lean), [true; 2], "{side}");
            assert_eq!(ask(far, 0.0, side * 0.5), [true; 2], "{side}");
        }
    }
}
