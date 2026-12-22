// Written for solidcorex. Apache-2.0.
//! The saddle passes (row `PF2160`; the pin's #26824 and its two follow-ups,
//! `blend::blend_corner::mixed_saddle::mixed_saddle_plan`): which corners of three plane
//! rounds are built in two passes, the corner's odd round first and the other two, with the
//! tangent arc the first pass leaves between them, second.
//!
//! **The corners.** A vertex of exactly three edges, all asked, each a circle round of one
//! radius along a line between two planes. Two of them (the pair) share the plane `A` and
//! one radius `r`; the third (`odd`, radius `R`) lies between the pair's other faces and stands
//! square to `A`, or leans on it where `R > r` in one convexity. `2 theta` is the angle between
//! the pair's edges at the vertex.
//!
//! - **Both convexities**: the odd round bends the other way from the pair. Rounding `odd`
//!   first leaves on `A` an arc of radius `R` tangent to both pair edges; rounding the pair
//!   and that arc at `r` rolls the ball around `odd`'s cylinder: the ring saddle torus of major
//!   radius `R + r` and minor `r`. Taken only at or past the fold, `R >= R_fold = r sin(theta)
//!   / (1 - sin(theta))` (less a part in 10^6, the pin's margin): below it the one pass already
//!   builds that torus inside `A` (BL11 and BL32's passes, or the concave N x N corner, row
//!   `PF1712`).
//! - **One convexity, unequal radii** (`R != r`): rounding `odd` first leaves the arc of
//!   radius `R` on `A`; rounding the pair and the arc at `r` builds the torus of major radius
//!   `R - r` and minor `r` where `R > r`, or the tight corner (row `PF102`, [`crate::tight`])
//!   where `R < r`. Where `R > r` the odd edge may lean (row `PF4949`, the pin's #31628: the
//!   upright edge between two drafted walls of a pocket): its cylinder meets `A` in an arc of
//!   an ellipse, still tangent to both pair edges, and the second pass rolls `r` round that
//!   foot as along any other edge, in place of the torus. A leaning odd edge with `R < r`
//!   stays the setback. Three distinct radii stay the setback; three equal ones the ball, except
//!   (row `PF5591`, the pin's #34256 `overflowing_equal_odd_slot`) a convex corner whose one
//!   edge square to the other two is no longer than the radius and ends on a cliff (its far
//!   vertex meets other edges, none concave): that edge goes first and the second pass rolls
//!   the ball of the same radius round its arc, so the sphere is clipped at the cliff (a
//!   plate's corner rounded at or past its thickness).
//!
//! **Room** (the pin's): each pair edge must run on past the odd round's setback `R cot(theta)`
//! by ten of the body's approximation tolerances, summed over every saddle corner on it; each
//! odd edge past the pair radii of its saddle corners, so the second pass does not take the
//! first pass's round whole (a plate rounded all round, `r_top + r_bot >= H`), except an odd
//! edge of one overflowing corner (above), whose round the second pass takes whole. An odd edge's
//! other end must be a saddle corner of the same edge or carry no other asked edge, and no odd
//! edge may be a pair edge elsewhere. A corner that fails any of these is not a saddle corner
//! and keeps its route.
//!
//! Decided from the plan and the body before anything is built. Work: one pass over the plan's
//! corners, three directions and two lengths each.

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use super::{away, ball_round, plane_round, size_of};
use crate::flat::Halt;
use crate::plan::{Bend, Plan};
use crate::{BlendAsk, CornerKind, InsertError};
use scx_num::budget::Stopped;
use scx_num::units::Accuracy;
use scx_nurbs::Approach;
use scx_surface::SurfaceError;

/// How near square (a cosine) to both pair edges the odd edge stands square to `A` (the pin's
/// `1e-6`): the first pass's cylinder then meets `A` on an exact circle square to the odd edge.
const SQUARE: f64 = 1e-6;

/// The least sine and cosine of the half wedge taken (the pin's `1e-4`).
const HALF_WEDGE: f64 = 1e-4;

/// Equal radii: to a part in 10^12 of the larger, at least of 1 mm (the pin's `eq_r`).
const SAME_R: f64 = 1e-12;

/// The pin's margin below the fold radius (`1 - 1e-6`).
const FOLD_MARGIN: f64 = 1e-6;

/// The room each pass leaves, in approximation tolerances (the pin's `10 * tol`).
const ROOM: f64 = 10.0;

/// A floor bends both ways where its lesser principal curvature is past this share of its
/// greater ([`rolled`]): a plane's and a cylinder's lesser is nought, their NURBS images' within
/// their nets' error of it.
const CURVED: f64 = 1e-3;

/// One saddle corner (module docs).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct SaddleCorner {
    /// The corner's vertex.
    pub(crate) vertex: VertexId,
    /// The odd round's edge, built in the first pass.
    pub(crate) odd: EdgeId,
    /// The pair's edges, built with the first pass's arc in the second.
    pub(crate) pair: [EdgeId; 2],
    /// Each pair edge run on through the vertices where only a seam parts its smooth curve
    /// ([`pair_run`], row `PF6274`), itself first: what the first pass leaves of the run is the
    /// pair's piece. A pair edge alone where no seam parts it.
    pub(crate) runs: [Vec<EdgeId>; 2],
    /// The pair's radius `r`.
    pub(crate) radius: f64,
    /// What the first pass leaves at the corner for the second to round with the pair.
    pub(crate) along: Along,
}

/// What a first pass leaves at a corner for the second pass to round with the corner's
/// remaining edges (the pin's `Along`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Along {
    /// The tangent arc the odd round leaves on the pair's shared face.
    Arc,
    /// The mitre of two rounds of the rim of `plane` over a wall edge, which is both edges of
    /// the corner's pair (row `PF6517`, [`super::curved_rim`]).
    Mitre {
        /// The rim's plane face, on the body asked.
        plane: FaceId,
        /// The two edges of the rim at the corner, whose rounds the mitre is between.
        rim: [EdgeId; 2],
    },
}

/// The saddle passes of a blend (module docs): the odd edges, first, and their corners.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Saddle {
    /// The odd edges, built in the first pass, in the order the corners were found.
    pub(crate) first: Vec<EdgeId>,
    /// Every saddle corner.
    pub(crate) corners: Vec<SaddleCorner>,
}

/// The convex rounds first where a convex round ends on a chain of concave ones (row
/// `PF6218`): a corner of three asked edges, each a ball's circular round, one convex (`odd`)
/// and two concave of one radius (the pair; the convex radius may differ), its other edges at
/// the vertex only seams (both sides one face). The convex edge is a line between two flat faces
/// (the sides, each proved a plane over its face: a plane or a NURBS image within the
/// resolution of one), each holding one pair edge; the pair's shared face (the floor) bends both ways
/// at the vertex, read from its own geometry, so a face and its NURBS image are one answer.
/// The convex round runs between the sides, so once it is built the floor meets it along an
/// arc tangent to both pair edges' pieces, and the concave ball rolls on along that arc round
/// the convex round: every edge rounded at its asked radius, the closing of the opened body
/// (a box's edges rounded, then its junction with a sphere, at any turn of the sphere's seam).
/// The pin's concave N x N patch there (`SmFilletCorner::Create`'s `ConcaveNByN`) is no round
/// of the asked radius on the sphere and leaves the corner a sharp notch where a seam runs
/// through it (bug:pin-sphere-box-mixed-corner-not-rolled). On a floor flat one way (a plane,
/// a cylinder, either's NURBS image) the pin's one pass stays: on a plane it is the ball's
/// own sweep (row `PF2308`); on a cylinder the two differ and are judged under row `PF6243`.
///
/// Room: the convex round leaves each side along a line parallel to the convex edge, at its
/// setback `R cot(phi / 2)` (`phi` the sides' wedge, read from the pair edges' far ends off
/// the convex edge's line); each pair edge must reach past every such line on it (the corners
/// at both its ends) by ten tolerances, so the first pass leaves it a piece ending on the arc.
/// A pair edge is read with the edges it runs on into through vertices where only a seam
/// parts its smooth curve ([`pair_run`]: never across a turn or the plan's chain break; row
/// `PF6274`: the sphere's seam ending on the junction a hair off the seam corner's turn leaves
/// a short link inside the setback, which is no feature of the solid), its span to the run's
/// far end; the second pass rounds what the first left of the whole run. A run that
/// does not reach past the setbacks leaves the plan on the pin's one pass.
///
/// Taken only where every Mixed corner of the plan is one, so each pass's corners are of one
/// convexity; the first pass is every convex asked edge. A corner whose style is the
/// setback's ([`crate::CornerChoice::Setback`]) is none. `None` where no corner is one or
/// another Mixed corner is not. With geometry promotion disabled (`promotes` false, row
/// `PF6194`) the convex edge must be a stored line and the sides stored planes: no NURBS edge
/// or side is recognized, and such a corner keeps the one pass. Work: topology, and one foot
/// of each corner's vertex on its floor (a NURBS floor's certified search).
///
/// # Errors
///
/// A spent budget or a stop in the floor's foot; [`InsertError::Full`] where a NURBS floor's
/// search fails inside (scx's own defect).
#[allow(clippy::too_many_lines)]
pub(crate) fn rolled(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &crate::BlendOptions,
    promotes: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Saddle>, InsertError> {
    let tol = body.resolution().approx().mm();
    let seam = |e: EdgeId| {
        body.edge(e).is_some_and(|edge| {
            let mut faces = edge.fins().map(|f| f.face);
            matches!((faces.next(), faces.next(), faces.next()), (Some(a), Some(b), None) if a == b)
        })
    };
    let faces_of = |e: EdgeId| -> Vec<FaceId> {
        body.edge(e)
            .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
    };
    let same = |a: f64, b: f64| (a - b).abs() <= SAME_R * a.max(b).max(1.0);
    // each corner, its setback and its pair edges' spans off its convex edge's line
    let mut found: Vec<(SaddleCorner, f64, [f64; 2])> = Vec::new();
    for c in plan.corners() {
        if !matches!(
            c.kind(),
            CornerKind::Mixed | CornerKind::Meet { bend: None }
        ) {
            continue;
        }
        let v = c.vertex();
        let blended = c.blended();
        let of = |bend: Bend| -> Vec<EdgeId> {
            blended
                .iter()
                .copied()
                .filter(|&e| super::bend_of(plan, e) == Some(bend))
                .collect()
        };
        let (convex, concave) = (of(Bend::Convex), of(Bend::Concave));
        let (&[odd], &[a, b]) = (convex.as_slice(), concave.as_slice()) else {
            return Ok(None);
        };
        if blended.len() != 3
            || !c.others().iter().all(|&e| seam(e))
            || !blended.iter().all(|&e| ball_round(plan, asks, e))
            || opts.corner_style(v) == crate::CornerChoice::Setback
        {
            return Ok(None);
        }
        let size = |e: EdgeId| size_of(plan, asks, e).map(Length::mm);
        let (Some(big_r), Some(r), Some(r_b)) = (size(odd), size(a), size(b)) else {
            return Ok(None);
        };
        // one radius along the pair, so the second pass rolls one ball along the arc
        if !same(r, r_b) {
            return Ok(None);
        }
        let (fa, fb, fo) = (faces_of(a), faces_of(b), faces_of(odd));
        let floor: Vec<FaceId> = fa
            .iter()
            .copied()
            .filter(|f| fb.contains(f) && !fo.contains(f))
            .collect();
        let &[floor] = floor.as_slice() else {
            return Ok(None);
        };
        let (Some(face), Some(at)) = (
            body.face(floor),
            body.vertex(v).map(scx_brep::Vertex::point),
        ) else {
            return Ok(None);
        };
        // the floor bends both ways at the vertex, whatever it is made of
        let Some(k) = bends(face.surface(), at, budget, stop)? else {
            return Ok(None);
        };
        if !bends_both_ways(k, r, tol) {
            return Ok(None);
        }
        // the sides' wedge and each pair edge's span, off the convex edge's line
        // with geometry promotion disabled (row PF6194) only a stored line is a line: a NURBS
        // edge is not read as one, and the corner stays on the one pass
        if !promotes
            && !body.edge(odd).is_some_and(|x| {
                matches!(
                    x.shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            })
        {
            return Ok(None);
        }
        let Ok((dir, _)) = away(body, odd, v) else {
            return Ok(None);
        };
        // each pair edge run on through the vertices where only a seam parts it, to the
        // run's far end (row PF6274)
        let (Some((run_a, end_a)), Some((run_b, end_b))) = (
            pair_run(body, plan, asks, v, a, r)?,
            pair_run(body, plan, asks, v, b, r)?,
        ) else {
            return Ok(None);
        };
        let off = |end: Point3| -> Vec3 {
            let w = end - at;
            w - dir * w.dot(dir)
        };
        let (ua, ub) = (off(end_a), off(end_b));
        // each side a plane over its whole face, read from its geometry: a plane, or a NURBS
        // surface proved within the resolution of one (`flat::proved_plane`), so the convex
        // round leaves it along a line at the setback off the convex edge's line
        for e in [a, b] {
            let side: Vec<FaceId> = faces_of(e).into_iter().filter(|f| fo.contains(f)).collect();
            let &[side] = side.as_slice() else {
                return Ok(None);
            };
            // with promotion disabled only a stored plane is a plane (no NURBS side is
            // recognized), and the corner stays on the one pass
            if !promotes
                && !body
                    .face(side)
                    .is_some_and(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
            {
                return Ok(None);
            }
            let Some(acc) = Accuracy::new(body.resolution().approx()) else {
                return Ok(None);
            };
            match crate::flat::proved_plane(body, side, acc, budget, stop) {
                Ok(Some(_)) => {}
                Ok(None) => return Ok(None),
                Err(Halt::Exhausted(x)) => return Err(x.into()),
                Err(Halt::Stopped) => return Err(Stopped.into()),
            }
        }
        let (la, lb) = (ua.length(), ub.length());
        if !(la > 0.0 && lb > 0.0) {
            return Ok(None);
        }
        // the half wedge from the sides' angle: cos phi = ua . ub
        let cos_phi = (ua.dot(ub) / (la * lb)).clamp(-1.0, 1.0);
        let (sin_h, cos_h) = (
            ((1.0 - cos_phi) / 2.0).sqrt(),
            ((1.0 + cos_phi) / 2.0).sqrt(),
        );
        if !(sin_h > HALF_WEDGE && cos_h > HALF_WEDGE) {
            return Ok(None);
        }
        let setback = big_r * cos_h / sin_h;
        found.push((
            SaddleCorner {
                vertex: v,
                odd,
                pair: [a, b],
                runs: [run_a, run_b],
                radius: r,
                along: Along::Arc,
            },
            setback,
            [la, lb],
        ));
    }
    if found.is_empty() {
        return Ok(None);
    }
    // room along each pair edge's run for every corner's setback on it, summed
    for (c, _, spans) in &found {
        for (run, span) in c.runs.iter().zip(spans) {
            let reach: f64 = found
                .iter()
                .filter(|(x, _, _)| x.runs.iter().any(|y| y.iter().any(|e| run.contains(e))))
                .map(|(_, setback, _)| setback)
                .sum();
            if !(reach + ROOM * tol < *span) {
                return Ok(None);
            }
        }
    }
    let first: Vec<EdgeId> = plan
        .chains()
        .iter()
        .filter(|c| c.bend() == Bend::Convex)
        .flat_map(|c| c.chain().links().iter().map(crate::chain::Link::edge))
        .collect();
    Ok(Some(Saddle {
        first,
        corners: found.into_iter().map(|(c, _, _)| c).collect(),
    }))
}

/// Pair edge `first` of the corner at `v` run on from its far end through every vertex where
/// only a seam parts its smooth curve (row `PF6274`): the step the blend's own side chains take
/// ([`crate::chain::seam_continuation`]: a seam's vertex, or a bare vertex a turned seam left,
/// the next edge between the same two faces running on without a turn), into an edge the
/// plan holds in the same chain (never across the plan's chain break), asked as a ball's
/// circular round of the pair radius `r`. The run, `first` first, and its far end's point;
/// `None` where the run comes back to `v` or onto itself (a closed curve: no far end).
///
/// # Errors
///
/// [`InsertError::Full`] where the run-on test fails inside on edges the plan already chained
/// by that test (scx's own defect).
fn pair_run(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    first: EdgeId,
    r: f64,
) -> Result<Option<(Vec<EdgeId>, Point3)>, InsertError> {
    let same = |a: f64, b: f64| (a - b).abs() <= SAME_R * a.max(b).max(1.0);
    let chain_of = |e: EdgeId| {
        plan.chains()
            .iter()
            .position(|c| c.chain().links().iter().any(|l| l.edge() == e))
    };
    let mut run = vec![first];
    let (mut from, mut cur) = (v, first);
    loop {
        let Some(edge) = body.edge(cur) else {
            return Ok(None);
        };
        let [s, t] = edge.ends();
        let o = if s == from { t } else { s };
        if o == from || o == v {
            return Ok(None);
        }
        let next = crate::chain::seam_continuation(body, cur, o).map_err(|_| InsertError::Full)?;
        let on = next.filter(|&n| {
            !run.contains(&n)
                && chain_of(n).is_some()
                && chain_of(n) == chain_of(cur)
                && ball_round(plan, asks, n)
                && size_of(plan, asks, n).is_some_and(|x| same(x.mm(), r))
        });
        match on {
            Some(n) => {
                run.push(n);
                (from, cur) = (o, n);
            }
            None => return Ok(body.vertex(o).map(|x| (run, x.point()))),
        }
    }
}

/// The principal curvatures of `surface` at `p`'s foot on it
/// ([`scx_surface::Surface::principal_curvatures`]); `None` where it has no normal there.
fn bends(
    surface: &scx_surface::Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, InsertError> {
    let uv = match surface.invert(p, None, None, budget, stop) {
        Ok(uv) => uv.into_foot().at,
        Err(SurfaceError::Exhausted(x)) => return Err(x.into()),
        Err(SurfaceError::Stopped) => return Err(Stopped.into()),
        Err(_) => return Err(InsertError::Full),
    };
    Ok(surface.principal_curvatures(uv, [Approach::Above; 2]))
}

/// Whether principal curvatures `k` bend a floor both ways for a ball of radius `r` at
/// tolerance `tol`: each resolved, bending the floor by more than twice the tolerance across
/// the ball's width (`|k| r^2 / 2 > 2 tol`, past any rounding of a flat direction: a plane's
/// NURBS image reads 1e-17), and the lesser past [`CURVED`] of the greater.
fn bends_both_ways(k: [f64; 2], r: f64, tol: f64) -> bool {
    let (lo, hi) = (k[0].abs().min(k[1].abs()), k[0].abs().max(k[1].abs()));
    lo * r * r / 2.0 > 2.0 * tol && lo > CURVED * hi
}

/// A corner read as a saddle before the room checks across corners.
struct Candidate {
    corner: SaddleCorner,
    /// How far the odd round reaches along each of the corner's pair edges from the vertex.
    setback: [f64; 2],
    /// An equal-radius convex corner whose ball reaches the odd edge's far cliff end (the
    /// pin's `overflows_odd`): the second pass takes the odd round whole on purpose.
    overflows: bool,
}

/// The saddle passes of `asks` planned as `plan` on `body` (module docs); `None` where no
/// corner is one. A corner whose style is the setback's ([`crate::CornerChoice::Setback`],
/// row `PF5508`) is none: it is set back and filled in the one pass. One whose style is the
/// rolling ball's reaches here only where the ball rolls there, the suitcase
/// (`crate::insert`'s `corner_styles_checked` refuses the others first).
///
/// # Errors
///
/// A spent budget or a stop, or an edge at an overflowing corner's cliff whose convexity
/// cannot be read ([`crate::rollover::cusp::is_concave`]; the pin's `is_concave_edge`).
pub(crate) fn saddle(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &crate::BlendOptions,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Saddle>, InsertError> {
    let tol = body.resolution().approx().mm();
    let asked = |e: EdgeId| {
        plan.chains()
            .iter()
            .any(|c| c.chain().links().iter().any(|l| l.edge() == e))
    };
    let mut candidates: Vec<Candidate> = Vec::new();
    for c in plan.corners() {
        if !matches!(c.kind(), CornerKind::Meet { .. } | CornerKind::Mixed)
            || !c.others().is_empty()
            || opts.corner_style(c.vertex()) == crate::CornerChoice::Setback
        {
            continue;
        }
        let overflow =
            overflowing_odd(body, plan, asks, c.vertex(), c.blended(), tol, budget, stop)?;
        if let Some(found) = candidate(body, plan, asks, c.vertex(), c.blended(), tol, overflow) {
            candidates.push(found);
        }
    }
    if candidates.is_empty() {
        return Ok(None);
    }
    // an odd edge's other end is a saddle corner of the same edge or has no other asked edge
    let mut odd: Vec<EdgeId> = Vec::new();
    for c in &candidates {
        if !odd.contains(&c.corner.odd) {
            odd.push(c.corner.odd);
        }
    }
    odd.retain(|&e| {
        body.edge(e).is_some_and(|edge| {
            edge.ends().into_iter().all(|v| {
                candidates
                    .iter()
                    .any(|c| c.corner.odd == e && c.corner.vertex == v)
                    || body
                        .vertex(v)
                        .is_some_and(|x| x.edges().all(|o| o.id() == e || !asked(o.id())))
            })
        })
    });
    // nor a pair edge of another corner, whose pair is not itself first
    candidates
        .retain(|c| odd.contains(&c.corner.odd) && !c.corner.pair.iter().any(|p| odd.contains(p)));
    // room along each edge for every corner on it, summed
    let length = |e: EdgeId| {
        body.edge(e).and_then(|edge| {
            let [a, b] = edge.ends();
            Some((body.vertex(a)?.point() - body.vertex(b)?.point()).length())
        })
    };
    let fits = |e: EdgeId, need: f64| length(e).is_some_and(|len| roomy(need, len, tol));
    let mut dropped: Vec<EdgeId> = Vec::new();
    for c in &candidates {
        let o = c.corner.odd;
        let reach: f64 = candidates
            .iter()
            .filter(|x| x.corner.odd == o)
            .map(|x| x.corner.radius)
            .sum();
        let crowded = c.corner.pair.iter().any(|&p| {
            let back: f64 = candidates
                .iter()
                .flat_map(|x| x.corner.pair.into_iter().zip(x.setback))
                .filter(|&(e, _)| e == p)
                .map(|(_, back)| back)
                .sum();
            !fits(p, back)
        });
        // one overflowing corner on the odd edge: the second pass takes its round whole
        let single_overflow =
            c.overflows && candidates.iter().filter(|x| x.corner.odd == o).count() == 1;
        if (crowded || !(single_overflow || fits(o, reach))) && !dropped.contains(&o) {
            dropped.push(o);
        }
    }
    candidates.retain(|c| !dropped.contains(&c.corner.odd));
    if candidates.is_empty() {
        return Ok(None);
    }
    let mut first: Vec<EdgeId> = Vec::new();
    for c in &candidates {
        if !first.contains(&c.corner.odd) {
            first.push(c.corner.odd);
        }
    }
    // every other asked edge goes second: none left means one pass
    if !plan
        .chains()
        .iter()
        .any(|c| c.chain().links().iter().any(|l| !first.contains(&l.edge())))
    {
        return Ok(None);
    }
    Ok(Some(Saddle {
        first,
        corners: candidates.into_iter().map(|c| c.corner).collect(),
    }))
}

/// Of a convex corner at `v` of three asked plane rounds of one radius `r`, the slot in
/// `blended` of its one edge that is no longer than `r` (ten tolerances over, the pin's), square
/// to the other two (the pin's `1e-6`), and whose far vertex meets other edges, none of them
/// concave (a cliff): the pin's `overflowing_equal_odd_slot` (#34256). `None` where the corner
/// is not such, or two edges are.
///
/// # Errors
///
/// As [`saddle`].
#[allow(clippy::too_many_arguments)]
fn overflowing_odd(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    blended: &[EdgeId],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, InsertError> {
    let &[e0, e1, e2] = blended else {
        return Ok(None);
    };
    let edges = [e0, e1, e2];
    let mut radius: Option<f64> = None;
    let mut dirs = [Vec3::new(0.0, 0.0, 0.0); 3];
    for (slot, &e) in edges.iter().enumerate() {
        if !ball_round(plan, asks, e) || !plane_round(body, e) {
            return Ok(None);
        }
        if super::bend_of(plan, e) != Some(Bend::Convex) {
            return Ok(None);
        }
        let Some(r) = size_of(plan, asks, e).map(Length::mm) else {
            return Ok(None);
        };
        let one = radius.is_none_or(|r0| (r - r0).abs() <= SAME_R * r.max(r0).max(1.0));
        if !(r.is_finite() && r > 0.0 && one) {
            return Ok(None);
        }
        radius.get_or_insert(r);
        let Ok((dir, _)) = away(body, e, v) else {
            return Ok(None);
        };
        if let Some(d) = dirs.get_mut(slot) {
            *d = dir;
        }
    }
    let Some(radius) = radius else {
        return Ok(None);
    };
    let mut found = None;
    for (slot, &e) in edges.iter().enumerate() {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        let [s, t] = edge.ends();
        let (Some(ps), Some(pt)) = (body.vertex(s), body.vertex(t)) else {
            continue;
        };
        let len = (ps.point() - pt.point()).length();
        if !(s != t && len.is_finite() && len <= radius + ROOM * tol) {
            continue;
        }
        let d = dirs.get(slot).copied().unwrap_or(Vec3::new(0.0, 0.0, 0.0));
        let square = dirs
            .iter()
            .enumerate()
            .all(|(i, other)| i == slot || d.dot(*other).abs() <= SQUARE);
        if !square {
            continue;
        }
        let far = if s == v { t } else { s };
        let Some(far) = body.vertex(far) else {
            continue;
        };
        let mut other = false;
        let mut concave = false;
        for o in far.edges().map(scx_brep::Edge::id).filter(|&o| o != e) {
            if crate::rollover::cusp::is_concave(body, o, radius, budget, stop)? {
                concave = true;
                break;
            }
            other = true;
        }
        if !other || concave {
            continue;
        }
        if found.is_some() {
            return Ok(None);
        }
        found = Some(slot);
    }
    Ok(found)
}

/// The corner at `v` of the three asked edges `blended` read as a saddle corner, with its odd
/// round's setback along each of the pair (`R cot(theta)`, or [`leaning_setbacks`]); `None` where it is not one (module docs).
/// `overflow` is the corner's [`overflowing_odd`] slot.
fn candidate(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    v: VertexId,
    blended: &[EdgeId],
    tol: f64,
    overflow: Option<usize>,
) -> Option<Candidate> {
    let &[e0, e1, e2] = blended else {
        return None;
    };
    if e0 == e1 || e1 == e2 || e0 == e2 {
        return None;
    }
    let edges = [e0, e1, e2];
    let mut read: Vec<(f64, Vec3, [FaceId; 2], bool)> = Vec::with_capacity(3);
    for &e in &edges {
        if !ball_round(plan, asks, e) || !plane_round(body, e) {
            return None;
        }
        let r = size_of(plan, asks, e).map(Length::mm)?;
        if !(r.is_finite() && r > 0.0) {
            return None;
        }
        let (dir, fs) = away(body, e, v).ok()?;
        if fs[0] == fs[1] {
            return None;
        }
        read.push((r, dir, fs, super::bend_of(plan, e)? == Bend::Concave));
    }
    let [(r0, _, _, c0), (r1, _, _, c1), (r2, _, _, c2)] = *read.as_slice() else {
        return None;
    };
    let radii = [r0, r1, r2];
    let concave = [c0, c1, c2];
    let concaves = concave.iter().filter(|&&c| c).count();
    let mixed = concaves == 1 || concaves == 2;
    let same = |a: f64, b: f64| (a - b).abs() <= SAME_R * a.max(b).max(1.0);
    let (odd, overflows) = if mixed {
        let odd_concave = concaves == 1;
        (concave.iter().position(|&c| c == odd_concave)?, false)
    } else {
        // one convexity: a unique radius beside an equal pair, or an equal convex corner whose
        // one short square edge ends on a cliff (row PF5591)
        if same(r0, r1) && !same(r2, r0) {
            (2, false)
        } else if same(r0, r2) && !same(r1, r0) {
            (1, false)
        } else if same(r1, r2) && !same(r0, r1) {
            (0, false)
        } else if concaves == 0 && same(r0, r1) && same(r0, r2) {
            (overflow?, true)
        } else {
            return None;
        }
    };
    let (a, b) = match odd {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    let (big_r, r, r_b) = (*radii.get(odd)?, *radii.get(a)?, *radii.get(b)?);
    // one radius along the pair, so the second pass rolls one ball along the arc
    if !same(r, r_b) {
        return None;
    }
    let (fa, fb, fo) = (read.get(a)?.2, read.get(b)?.2, read.get(odd)?.2);
    let (_, wall_a, wall_b) = shared_face(fa, fb)?;
    if !(fo == [wall_a, wall_b] || fo == [wall_b, wall_a]) {
        return None;
    }
    let (d_odd, d_a, d_b) = (read.get(odd)?.1, read.get(a)?.1, read.get(b)?.1);
    let lean = [d_odd.dot(d_a), d_odd.dot(d_b)];
    let square = lean.iter().all(|c| c.abs() <= SQUARE);
    // an equal overflowing corner has R = r, so it stays square
    if !square && (mixed || big_r <= r) {
        return None;
    }
    // the half wedge from the pair's angle: cos 2θ = d_a · d_b
    let cos_2t = d_a.dot(d_b).clamp(-1.0, 1.0);
    let sin_t = ((1.0 - cos_2t) / 2.0).sqrt();
    let cos_t = ((1.0 + cos_2t) / 2.0).sqrt();
    if !(sin_t > HALF_WEDGE && cos_t > HALF_WEDGE) {
        return None;
    }
    // both convexities: only at or past the fold
    if mixed {
        let fold = r * sin_t / (1.0 - sin_t);
        if !(big_r >= fold * (1.0 - FOLD_MARGIN)) {
            return None;
        }
    }
    let setback = if square {
        [big_r * cos_t / sin_t; 2]
    } else {
        leaning_setbacks(big_r, d_odd, [d_a, d_b])?
    };
    let length = |e: EdgeId| {
        body.edge(e).and_then(|edge| {
            let [s, t] = edge.ends();
            (s != t).then_some(())?;
            Some((body.vertex(s)?.point() - body.vertex(t)?.point()).length())
        })
    };
    let (ea, eb) = (*edges.get(a)?, *edges.get(b)?);
    let [back_a, back_b] = setback;
    if !(roomy(back_a, length(ea)?, tol) && roomy(back_b, length(eb)?, tol)) {
        return None;
    }
    Some(Candidate {
        corner: SaddleCorner {
            vertex: v,
            odd: *edges.get(odd)?,
            pair: [ea, eb],
            runs: [vec![ea], vec![eb]],
            radius: r,
            along: Along::Arc,
        },
        setback,
        overflows,
    })
}

/// Whether an edge of length `len` runs on past `need` by the room a pass leaves ([`ROOM`]).
fn roomy(need: f64, len: f64, tol: f64) -> bool {
    need + ROOM * tol < len
}

/// How far a leaning odd round of radius `big_r` reaches along each pair edge from the vertex:
/// its rail on a wall runs along the odd edge at `R cot(alpha / 2)` from it, `alpha` the walls'
/// angle measured square to the odd edge, and crosses the pair edge on that wall, which stands
/// at the sine of its own angle with the odd edge to it. `d_odd` and `pair` are the edges' unit
/// directions from the vertex. Square, both are `R cot(theta)`. `None` where an angle is too
/// thin to read ([`HALF_WEDGE`]).
///
/// The sines are lengths, never `1 - cos^2`: `|Z x A|` and `|Z x B|` for the pair edges' angles
/// with the odd edge `Z`, and half the length of the difference and of the sum of those two
/// crosses, made unit, for the sine and cosine of `alpha / 2`. Read from cosines, a thin angle
/// keeps only the square root of the rounding: at sine 1.01e-4 and `alpha` 2.4e-4 the reach came
/// out 3.6 per cent short (the pin's reading, bug:pin-saddle-room-from-cosines). Each reach is
/// given at the most its rounding leaves it, so a pair edge whose room that rounding does not
/// settle has none.
fn leaning_setbacks(big_r: f64, d_odd: Vec3, pair: [Vec3; 2]) -> Option<[f64; 2]> {
    let [cross_a, cross_b] = pair.map(|d| d_odd.cross(d));
    let [sin_a, sin_b] = [cross_a.length(), cross_b.length()];
    if !(sin_a > HALF_WEDGE && sin_b > HALF_WEDGE) {
        return None;
    }
    let (square_a, square_b) = (cross_a * (1.0 / sin_a), cross_b * (1.0 / sin_b));
    let sin_half = (square_a - square_b).length() / 2.0;
    let cos_half = (square_a + square_b).length() / 2.0;
    if !(sin_half > HALF_WEDGE && cos_half > HALF_WEDGE) {
        return None;
    }
    // the unit directions (four roundings each, one division more) and their cross (three) put
    // it within a few units of rounding of true, absolutely, so its length and direction within
    // that over the sine; the halves take the mean of the two directions'. Every guard above
    // passed, so `off` is under 1e-6
    let unit = gamma(16);
    let (off_a, off_b) = (unit / sin_a, unit / sin_b);
    let off_half = f64::midpoint(off_a, off_b) + unit;
    let off_rail = off_half / sin_half + off_half / cos_half + unit;
    let rail = big_r * cos_half / sin_half;
    Some([(sin_a, off_a), (sin_b, off_b)].map(|(sin, off)| rail / sin / (1.0 - (off + off_rail))))
}

/// The face two edges' face pairs share, and each one's other face; `None` where they share
/// none or both.
fn shared_face(f1: [FaceId; 2], f2: [FaceId; 2]) -> Option<(FaceId, FaceId, FaceId)> {
    let [a0, a1] = f1;
    let [b0, b1] = f2;
    if a0 == b0 && a1 != b1 {
        Some((a0, a1, b1))
    } else if a0 == b1 && a1 != b0 {
        Some((a0, a1, b0))
    } else if a1 == b0 && a0 != b1 {
        Some((a1, a0, b1))
    } else if a1 == b1 && a0 != b0 {
        Some((a1, a0, b0))
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    //! The pin's unit tests of `mixed_saddle_plan` (#26824 and its follow-ups), on a block.
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use scx_brep::{Brep, Document, EdgeShape};
    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;
    use scx_surface::blend::Section;
    use scx_testkit::bodies::made;

    use super::*;
    use crate::Size;

    fn block(x: f64, y: f64, z: f64) -> Brep {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        made::block(&frame, [x, y, z].map(Length::from_mm), &Document::default())
            .unwrap()
            .body
    }

    fn asks(edges: &[EdgeId], radii: &[f64]) -> Vec<BlendAsk> {
        edges
            .iter()
            .zip(radii)
            .map(|(&e, &r)| BlendAsk {
                edges: vec![e],
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            })
            .collect()
    }

    fn planned(body: &Brep, asks: &[BlendAsk]) -> Option<Saddle> {
        let plan = crate::plan::plan(
            body,
            asks,
            body.resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        saddle(
            body,
            &plan,
            asks,
            &crate::BlendOptions::default(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// The three edges at the block's corner at the origin.
    fn corner(body: &Brep) -> [EdgeId; 3] {
        let v = body
            .vertices()
            .find(|v| (v.point() - Point3::new(0.0, 0.0, 0.0)).length() < 1e-9)
            .unwrap();
        let edges: Vec<EdgeId> = v.edges().map(scx_brep::Edge::id).collect();
        [edges[0], edges[1], edges[2]]
    }

    /// The odd edge along z, the pair edges' sines with it `s`, their walls `alpha` apart square
    /// to it.
    fn leaning(s: [f64; 2], alpha: f64) -> [Vec3; 2] {
        let [sa, sb] = s;
        [
            Vec3::new(sa, 0.0, (1.0 - sa * sa).sqrt()),
            Vec3::new(
                sb * fmath::cos(alpha),
                sb * fmath::sin(alpha),
                (1.0 - sb * sb).sqrt(),
            ),
        ]
    }

    /// The reach along each pair edge is `R cot(alpha / 2) / s`, `s` its sine with the odd edge,
    /// whatever the angles: here a pair edge 1.01e-4 from the odd edge and one square to it,
    /// their walls 2.4e-4 apart. Both sines read from cosines gave 79,539.90 along the first,
    /// 3.6 per cent short of 82,508.25: an edge of 81,000 passed for long enough.
    #[test]
    fn a_thin_leaning_corner_s_reach_leaves_a_short_edge_no_room() {
        let (s, alpha, r) = (0.000_101, 0.000_24_f64, 0.001);
        let truth = r / fmath::tan(alpha / 2.0);
        let [along, square] = leaning_setbacks(r, Vec3::Z, leaning([s, 1.0], alpha)).unwrap();
        assert!((truth / s - 82_508.25).abs() < 0.01, "{}", truth / s);
        // never under the truth, and over it by the rounding alone
        for (got, want) in [(along, truth / s), (square, truth)] {
            assert!(got >= want && got < want * (1.0 + 1e-6), "{got} of {want}");
        }
        let tol = 1e-6;
        assert!(!roomy(along, 81_000.0, tol));
        assert!(roomy(along, 82_600.0, tol));
        // room by less than the reach's own rounding is none
        assert!(!roomy(along, truth / s + 11.0 * tol, tol));
    }

    /// An everyday lean (a pocket's walls drafted a degree, square to each other): the reach is
    /// the closed form's, and an edge with ample room has it.
    #[test]
    fn a_drafted_corner_s_reach_is_its_closed_form() {
        let (s, alpha, r) = (
            fmath::cos(1.0_f64.to_radians()),
            core::f64::consts::FRAC_PI_2,
            2.0,
        );
        let truth = r / fmath::tan(alpha / 2.0) / s;
        for got in leaning_setbacks(r, Vec3::Z, leaning([s, s], alpha)).unwrap() {
            assert!((got - truth).abs() < 1e-13 * truth, "{got} of {truth}");
            assert!(roomy(got, 20.0, 1e-6) && !roomy(got, truth, 1e-6));
        }
    }

    #[test]
    fn three_equal_radii_at_a_block_corner_are_not_a_saddle() {
        let b = block(10.0, 10.0, 10.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e, &[2.0, 2.0, 2.0])), None);
    }

    #[test]
    fn three_distinct_radii_are_not_a_saddle() {
        let b = block(20.0, 20.0, 20.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e, &[2.0, 3.0, 4.0])), None);
    }

    #[test]
    fn an_equal_pair_with_a_distinct_third_puts_the_third_first() {
        let b = block(20.0, 20.0, 20.0);
        let e = corner(&b);
        for radii in [[2.0, 2.0, 3.0], [2.0, 2.0, 1.0]] {
            let s = planned(&b, &asks(&e, &radii)).unwrap_or_else(|| panic!("{radii:?}"));
            assert_eq!(s.first, vec![e[2]], "{radii:?}");
            assert_eq!(s.corners.len(), 1);
            assert_eq!(s.corners[0].radius, 2.0);
        }
    }

    #[test]
    fn a_plate_rounded_all_round_that_takes_its_uprights_whole_is_not_a_saddle() {
        let b = block(40.0, 30.0, 6.0);
        let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
        assert_eq!(edges.len(), 12);
        let radii: Vec<f64> = b
            .edges()
            .map(|e| {
                let [s, t] = e.ends();
                let (ps, pt) = (b.vertex(s).unwrap().point(), b.vertex(t).unwrap().point());
                if (ps.z - pt.z).abs() > 1.0 { 2.0 } else { 3.0 }
            })
            .collect();
        assert!(
            b.edges()
                .all(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        );
        assert_eq!(planned(&b, &asks(&edges, &radii)), None);
    }

    /// The pin's `equal_radius_convex_corner_overflowing_short_upright_plans_two_passes`
    /// (#34256, row PF5591): a `10 x 10 x 3` block's corner rounded `r` at all three edges keeps
    /// the ball below the thickness; at and past it the upright goes first. With both ends of
    /// the upright asked the second pass would take it from both corners: no saddle.
    #[test]
    fn an_equal_corner_past_a_short_upright_puts_the_upright_first() {
        let b = block(10.0, 10.0, 3.0);
        let at = |q: Point3| {
            b.vertices()
                .find(|v| (v.point() - q).length() < 1e-9)
                .unwrap()
        };
        let top = at(Point3::new(0.0, 0.0, 3.0));
        let e: Vec<EdgeId> = top.edges().map(scx_brep::Edge::id).collect();
        assert_eq!(e.len(), 3);
        let upright = *e
            .iter()
            .find(|&&x| {
                let [s, t] = b.edge(x).unwrap().ends();
                (b.vertex(s).unwrap().point().z - b.vertex(t).unwrap().point().z).abs() > 1.0
            })
            .unwrap();
        assert_eq!(planned(&b, &asks(&e, &[2.9; 3])), None);
        for r in [3.0, 3.5, 5.0] {
            let s = planned(&b, &asks(&e, &[r; 3])).unwrap_or_else(|| panic!("r {r}"));
            assert_eq!(s.first, vec![upright], "r {r}");
            assert_eq!(s.corners.len(), 1);
            assert_eq!(s.corners[0].radius, r);
        }
        let mut both = e.clone();
        for x in at(Point3::new(0.0, 0.0, 0.0))
            .edges()
            .map(scx_brep::Edge::id)
        {
            if !both.contains(&x) {
                both.push(x);
            }
        }
        assert_eq!(planned(&b, &asks(&both, &vec![3.5; both.len()])), None);
    }

    #[test]
    fn fewer_than_three_asked_edges_are_not_a_saddle() {
        let b = block(10.0, 10.0, 10.0);
        let e = corner(&b);
        assert_eq!(planned(&b, &asks(&e[..2], &[1.0, 1.0])), None);
    }

    /// A V-notch block of the pin's test: a 45-degree notch of legs 30 cut into a block 10 high.
    fn notch_45() -> Brep {
        use scx_num::vector2d::Point2;
        use scx_testkit::bodies::made::{Region, Segment, Span};
        let doc = Document::default();
        let t = 22.5_f64.to_radians();
        let (ct, st) = (fmath::cos(t), fmath::sin(t));
        let (l, w) = (30.0, 12.0);
        let p1 = [-l * ct, l * st];
        let p2 = [-l * ct, -l * st];
        let q1 = [p1[0] + w * st, p1[1] + w * ct];
        let q2 = [p2[0] + w * st, p2[1] - w * ct];
        let pts = [p1, [0.0, 0.0], p2, q2, [25.0, q2[1]], [25.0, q1[1]], q1];
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    /// The pin's fold test: at 45 degrees with r = 2 the fold is at R = 1.2398; below it
    /// (R = 1) the mixed corner keeps one pass, past it (R = 1.5) it takes the two.
    #[test]
    fn a_mixed_corner_takes_the_passes_only_past_the_fold() {
        let b = notch_45();
        let t = 22.5_f64.to_radians();
        let near = |q: Point3| {
            b.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - q).length() < 1e-6
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        };
        let e = [
            near(Point3::new(
                -15.0 * fmath::cos(t),
                15.0 * fmath::sin(t),
                10.0,
            )),
            near(Point3::new(
                -15.0 * fmath::cos(t),
                -15.0 * fmath::sin(t),
                10.0,
            )),
            near(Point3::new(0.0, 0.0, 5.0)),
        ];
        assert_eq!(planned(&b, &asks(&e, &[2.0, 2.0, 1.0])), None);
        let s = planned(&b, &asks(&e, &[2.0, 2.0, 1.5])).unwrap();
        assert_eq!(s.first, vec![e[2]]);
    }

    /// A slab whose front is one face bent along a vertical knot line at x = 10: the outline
    /// (0, 0), (10, 0), (20, `d`), (20, 10), (0, 10) extruded 5 up, the two front planes
    /// replaced by the one degree-1 NURBS through both (a C0 knot at the bend) and merged
    /// across the vertical edge between them. The top's front edge is then two edges between
    /// the same two faces (the top and the bent front), parted at a bare vertex (10, 0, 5): a
    /// turn of atan(d / 10), or none at `d` 0. Returns the slab, the two front top edges
    /// (from x = 0, then on from x = 10), the vertex at (0, 0, 5) and the one at the bend.
    fn bent_front(d: f64) -> (Brep, [EdgeId; 2], VertexId, VertexId) {
        use scx_num::vector2d::Point2;
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::{Net, NurbsSurface};
        use scx_surface::Surface;
        use scx_testkit::bodies::made::{Region, Segment, Span};
        use std::sync::Arc;
        let doc = Document::default();
        let pts = [
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, d],
            [20.0, 10.0],
            [0.0, 10.0],
        ];
        let segs = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let body = made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body;
        let near_edge = |b: &Brep, q: Point3| {
            b.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - q).length() < 1e-9
                    }
                    EdgeShape::Collapsed => false,
                })
                .unwrap()
                .id()
        };
        let near_vertex = |b: &Brep, q: Point3| {
            b.vertices()
                .find(|v| (v.point() - q).length() < 1e-9)
                .unwrap()
                .id()
        };
        let upright = near_edge(&body, Point3::new(10.0, 0.0, 2.5));
        let fronts: Vec<FaceId> = body.edge(upright).unwrap().fins().map(|f| f.face).collect();
        // the one surface through both fronts: u along the outline 0 to 2, v up 0 to 5
        let knots_u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let knots_v = KnotVector::new(1, vec![0.0, 0.0, 5.0, 5.0]).unwrap();
        let mut points = Vec::new();
        for [x, y] in [[0.0, 0.0], [10.0, 0.0], [20.0, d]] {
            for z in [0.0, 5.0] {
                points.push([x, y, z]);
            }
        }
        let net =
            NurbsSurface::new(knots_u, knots_v, Net::new(3, 2, points).unwrap(), None).unwrap();
        let bent = Surface::Nurbs(Arc::new(net));
        let above = [Approach::Above, Approach::Above];
        let out = bent.normal(Point2::new(0.5, 2.5), above).unwrap().as_vec();
        let mut draft = body.edit();
        for f in fronts {
            let rec = draft.face_mut(f).unwrap();
            let was = rec
                .surface
                .normal(Point2::new(0.0, 0.0), above)
                .unwrap()
                .as_vec();
            // the face's sides kept against the net's normal (both fronts face near -y)
            if was.dot(out) < 0.0 {
                rec.sides.swap(0, 1);
            }
            rec.surface = bent.clone();
        }
        draft
            .merge_faces_across(upright, &std::collections::BTreeSet::new(), &doc)
            .unwrap();
        let slab = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let e = [
            near_edge(&slab, Point3::new(5.0, 0.0, 5.0)),
            near_edge(&slab, Point3::new(15.0, d / 2.0, 5.0)),
        ];
        let (start, bend) = (
            near_vertex(&slab, Point3::new(0.0, 0.0, 5.0)),
            near_vertex(&slab, Point3::new(10.0, 0.0, 5.0)),
        );
        (slab, e, start, bend)
    }

    /// Row `PF6274` (t2 1221zzRX): a pair edge's run goes on only where a seam parts its
    /// smooth curve. On the bent front's top edge, the same two faces and one asked radius
    /// either side of the bare vertex: at a turn (`d` 3, 16.7 degrees) the run stops there and
    /// the step finds no continuation; with no turn (`d` 0) it runs on into the next edge.
    #[test]
    fn a_pair_run_stops_at_a_turn_between_the_same_two_faces() {
        for (d, on) in [(3.0, false), (0.0, true)] {
            let (slab, [e1, e2], start, bend) = bent_front(d);
            let faces = |e: EdgeId| {
                let mut f: Vec<FaceId> = slab.edge(e).unwrap().fins().map(|f| f.face).collect();
                f.sort_unstable();
                f
            };
            assert_eq!(faces(e1), faces(e2), "d {d}");
            assert_eq!(slab.vertex(bend).unwrap().edges().count(), 2, "d {d}");
            assert_eq!(
                crate::chain::seam_continuation(&slab, e1, bend),
                Ok(on.then_some(e2)),
                "d {d}"
            );
            let asked = [BlendAsk {
                edges: vec![e1, e2],
                size: Size::Radius(Length::from_mm(1.0)),
                section: Section::Circle,
            }];
            let plan = crate::plan::plan(
                &slab,
                &asked,
                slab.resolution().approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let (run, end) = pair_run(&slab, &plan, &asked, start, e1, 1.0)
                .unwrap()
                .unwrap();
            let (want, far) = if on {
                (vec![e1, e2], Point3::new(20.0, 0.0, 5.0))
            } else {
                (vec![e1], Point3::new(10.0, 0.0, 5.0))
            };
            assert_eq!(run, want, "d {d}");
            assert!((end - far).length() < 1e-9, "d {d}: {end:?}");
        }
    }

    /// The floor's reading is one answer for a surface and its NURBS image (row `PF6218`, t2
    /// 1221zzQA): a tilted plane (its image's curvatures read 1e-17) and a cylinder (one way
    /// flat) never bend both ways, in either form; a sphere of radius 10 does, in either form.
    /// Read at a point inside each image's box, a ball of radius 1 at tolerance 1e-6.
    #[test]
    fn a_floor_bends_both_ways_alike_in_either_form() {
        use scx_num::extent2d::Extent2d;
        use scx_num::frame::Sense;
        use scx_num::units::Length;
        use scx_num::vector3d::Vec3;
        use scx_surface::{Cylinder, Plane, Sphere, Surface};
        use std::sync::Arc;
        let f = Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.2, 0.3, 1.0),
            Vec3::new(1.0, 0.0, -0.2),
        )
        .unwrap();
        let mm = Length::from_mm;
        let boxed = |u0, v0, u1, v1| Extent2d::from_bounds(u0, v0, u1, v1).unwrap();
        let plane = Plane::new(f);
        let cyl = Cylinder::new(f, mm(2.0), Sense::Forward).unwrap();
        let ball = Sphere::new(f, mm(10.0), Sense::Forward).unwrap();
        let (pb, cb, sb) = (
            boxed(0.0, 0.0, 6.0, 6.0),
            boxed(0.2, 0.0, 1.2, 5.0),
            boxed(0.1, 0.2, 0.6, 0.9),
        );
        let kinds = [
            (
                Surface::Plane(plane),
                Surface::Nurbs(Arc::new(plane.to_nurbs(&pb).unwrap())),
                pb,
                false,
            ),
            (
                Surface::Cylinder(cyl),
                Surface::Nurbs(Arc::new(cyl.to_nurbs(&cb).unwrap())),
                cb,
                false,
            ),
            (
                Surface::Sphere(ball),
                Surface::Nurbs(Arc::new(ball.to_nurbs(&sb).unwrap())),
                sb,
                true,
            ),
        ];
        for (exact, image, over, both) in kinds {
            for at in [0.0, 0.3, 0.7] {
                // (0, 0), (0.3, 0.3), (0.7, 0.3) of the box
                let uv = over.evaluate(at, at.min(1.0 - at));
                let p = exact.point(uv);
                for s in [&exact, &image] {
                    let k = bends(s, p, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                        .unwrap();
                    assert_eq!(bends_both_ways(k, 1.0, 1e-6), both, "{s:?} at {p:?}: {k:?}");
                }
            }
        }
    }
}
