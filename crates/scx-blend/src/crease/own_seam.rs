// Written for solidcorex. Apache-2.0.

//! Row `PF7130`, `PF7211`: a round's or chamfer's own seam put at a corner its face has anyway.
//!
//! A round that runs all the way round its flat needs one edge across it, from its rail on the
//! plane to the other side: its seam. Where the round meets its neighbours in sharp lines, that
//! edge ends in the middle of one of them, and cuts it in two for nothing. The seam is the
//! round's own and free to place, so in the finished body it is turned about the circle's axis
//! to the nearest corner of the face, where lines end anyway, and the line it left is joined
//! ([`turn_seam_through_fitting`], [`Draft::join_curves_at_fitting`]). The point set is the
//! same. A seam of the part's own faces is never moved here.
//!
//! A rim the Boolean left in two on a net is joined here as well ([`cut_in_two`], row `PF6508`): its
//! own join asks for an exact pcurve on both faces, which a net need not have, and leaves the
//! vertex. Here the pcurve is fitted, and the join taken only where the fit is proved.
//!
//! It is done on the finished body, not by starting the round's region at that corner: there
//! two rounds' surfaces, their crossing and both seams would all end at one point, which the
//! Boolean leaves unsettled at sizes it builds with the seam elsewhere (radius 14.2, round 4.3).

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::seam::{or_left, seam_frame, turn_seam_through_fitting};
use scx_brep::{Brep, Draft, EdgeId, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::Creased;
use crate::InsertError;

/// `made`, of `input`, with the own seam of each made face that ends in the middle of a line put at the
/// face's nearest corner (module docs). A seam that ends at a corner already, or on a face with
/// none, stays, and so does one whose turn or join is not proved: the body is then right as it
/// was, with the line in two.
///
/// # Errors
///
/// [`InsertError`] where the budget is spent or the call is stopped.
pub(super) fn at_corners(
    input: &Brep,
    made: Creased,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Creased, InsertError> {
    let (body, changes, faces, more) = made;
    let ours: BTreeSet<FaceId> = faces.iter().map(|m| m.face).collect();
    let mut draft: Option<Draft> = None;
    let mut seated = false;
    for &face in &ours {
        budget.charge(1)?;
        cx.stop.check()?;
        let now = draft.get_or_insert_with(|| body.edit());
        let Some((left, to)) = turn(now, face) else {
            continue;
        };
        let mut next = now.clone();
        let turned = or_left(
            turn_seam_through_fitting(
                &mut next,
                face,
                to,
                false,
                cx.doc,
                cx.settings.proofs,
                budget,
                cx.stop,
            ),
            cx.trace,
        );
        // where another round's seam still ends on the line there, the line is joined when that
        // one goes
        let shared = next.vertex(left).is_some_and(|v| v.edges().count() > 2);
        let joined = turned.is_ok()
            && (shared
                || next
                    .join_curves_at_fitting(left, cx.doc, cx.settings.proofs, budget, cx.stop)
                    .is_ok());
        if joined {
            *now = next;
            seated = true;
        }
    }
    // perf: a pass over the made faces' edges; a fit for each vertex found, none on analytic faces,
    // whose lines the Boolean joined
    let now = draft.get_or_insert_with(|| body.edit());
    for v in cut_in_two(input, now, &ours) {
        budget.charge(1)?;
        cx.stop.check()?;
        // refused: the line stays in two, the body right as it was
        seated |= now
            .join_curves_at_fitting(v, cx.doc, cx.settings.proofs, budget, cx.stop)
            .is_ok();
    }
    // a turn or join the budget or a stop cut short was not refused: said, not left
    budget.charge(0)?;
    cx.stop.check()?;
    let Some(Ok((out, moved))) = draft.filter(|_| seated).map(|d| d.finish(cx.doc)) else {
        return Ok((body, changes, faces, more));
    };
    let changes = changes.then(moved, &out, |o| o);
    Ok((out, changes, faces, more))
}

/// The vertices of `now` that `input` has not and where nothing ends but two pieces of one line
/// of a made face (`ours`), a net on its other side.
fn cut_in_two(input: &Brep, now: &Draft, ours: &BTreeSet<FaceId>) -> Vec<VertexId> {
    let faces = |e: EdgeId| -> Vec<FaceId> {
        let mut two: Vec<FaceId> = now
            .edge(e)
            .into_iter()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        two.sort_unstable();
        two
    };
    let net = |f: &FaceId| {
        now.face(*f)
            .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
    };
    now.vertices()
        .filter(|v| input.vertex(v.id()).is_none())
        .filter(|v| {
            let at: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
            let [a, b] = at.as_slice() else {
                return false;
            };
            let of = faces(*a);
            a != b
                && of == faces(*b)
                && of.first() != of.last()
                && of.iter().any(|f| ours.contains(f))
                && of.iter().any(net)
        })
        .map(scx_brep::Vertex::id)
        .collect()
}

/// The vertex the own seam of `face` leaves and the corner it goes to; `None` where it cuts no
/// line in two or the face has no corner.
fn turn(draft: &Draft, face: FaceId) -> Option<(VertexId, VertexId)> {
    let f = draft.face(face)?;
    let frame = seam_frame(f.surface(), face).ok()?;
    let mut edges: Vec<EdgeId> = Vec::new();
    let mut seam = None;
    for u in f.record().loops.iter().flat_map(|l| &l.uses) {
        if edges.contains(&u.edge) {
            // one seam only: a face cut open twice is not a band
            if seam.replace(u.edge).is_some() {
                return None;
            }
        } else {
            edges.push(u.edge);
        }
    }
    let ends = draft.edge(seam?)?.ends();
    // the lines that end at `v`, each by the faces it lies between: no face's own seam is one,
    // and two rounds' seams may end at one place of the line they meet in
    let lines = |v: VertexId| -> Vec<Vec<FaceId>> {
        let at: Vec<EdgeId> = draft
            .vertex(v)
            .into_iter()
            .flat_map(|x| x.edges().map(scx_brep::Edge::id).collect::<Vec<_>>())
            .collect();
        at.into_iter()
            .filter_map(|e| {
                let mut two: Vec<FaceId> = draft.edge(e)?.fins().map(|f| f.face).collect();
                two.sort_unstable();
                (two.first() != two.last()).then_some(two)
            })
            .collect()
    };
    // two pieces of one line between this face and one other. The one vertex of a closed rail
    // has its edge once or, as both its ends, twice: no line is cut there
    let cuts = |v: VertexId| {
        let closed = draft.vertex(v).is_some_and(|x| {
            x.edges()
                .any(|e| e.ends()[0] == e.ends()[1] && Some(e.id()) != seam)
        });
        !closed && matches!(lines(v).as_slice(), [a, b] if a == b && a.contains(&face))
    };
    let mut at = ends.into_iter().filter(|v| cuts(*v));
    let (Some(left), None) = (at.next(), at.next()) else {
        return None;
    };
    let angle = |p: Point3| {
        let w = p - frame.origin();
        fmath::atan2(w.dot(frame.y().as_vec()), w.dot(frame.x().as_vec()))
    };
    let from = angle(draft.vertex(left)?.point());
    let mut best: Option<(f64, VertexId)> = None;
    let mut seen = BTreeSet::from(ends);
    for v in edges.iter().filter_map(|e| Some(draft.edge(*e)?.ends())) {
        for v in v {
            // a corner: a third line ends there
            if !seen.insert(v) || lines(v).len() < 3 {
                continue;
            }
            let off = (angle(draft.vertex(v)?.point()) - from).rem_euclid(std::f64::consts::TAU);
            let off = off.min(std::f64::consts::TAU - off);
            if best.is_none_or(|(b, _)| off < b) {
                best = Some((off, v));
            }
        }
    }
    Some((left, best?.1))
}
