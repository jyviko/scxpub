// Written for solidcorex. Apache-2.0.
//! A round that runs into chamfers at a corner, in two passes (row `PF8759`): the chamfers
//! first, then the round on what they leave of its edge, which ends on them.
//!
//! **The corners.** A vertex where three or more blends of one convexity meet, one of them a
//! round and all the others chamfers (or another chord). A chamfer is a plane cut that no ball
//! touches along a tangent there, so the round ends where its surface runs out over the nearest
//! chamfer: the body is the one the same two asks give one after the other, chamfers first. The
//! one call's patch between the blends' set back ends (the pin's convex N x N corner,
//! [`crate::mixed::convex_nxn`]) bulged past the chamfers and could add to the body it cut.
//!
//! **The line to that patch.** Two or more rounds with a chamfer (row `PF2442`) keep the pin's
//! patch. What decides is how many of the corner's blends are rounds, never a size.
//!
//! A setback asked at the corner, by its style or as a distance, is kept: the corner is then
//! set back as asked. So is a round of a law, whose radii are placed from the vertex the
//! chamfers take away.
//!
//! **Which picks go first**: the chamfers of these corners, and every pick joined to them at a
//! vertex that is not one of these corners, so that no other corner is parted. Where that
//! brings in the round of one of these corners there is no order, and the blend is refused
//! ([`crate::InsertError::MixedOrder`]).
//!
//! Decided from the plan and the body before anything is built. Work: a read of each corner's
//! asks, and one walk over the asked edges' ends.

use scx_brep::{Brep, EdgeId, VertexId};
use scx_surface::blend::Section;

use super::ask_of;
use super::saddle::Saddle;
use crate::plan::Plan;
use crate::{BlendAsk, BlendOptions, CornerChoice, CornerKind, Size};

/// The passes of `asks` planned as `plan` on `body` (module docs); `None` where no corner is
/// one.
///
/// # Errors
///
/// The vertex of the first of these corners whose round would have to go before its chamfers.
pub(crate) fn bevel_rim(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
) -> Result<Option<Saddle>, VertexId> {
    let chord = |e: EdgeId| ask_of(plan, asks, e).is_some_and(|a| a.section == Section::Chord);
    let law = |e: EdgeId| ask_of(plan, asks, e).is_some_and(|a| matches!(a.size, Size::Law(_)));
    let mut held: Vec<(VertexId, EdgeId)> = Vec::new();
    let mut chamfers: Vec<EdgeId> = Vec::new();
    for c in plan.corners() {
        let v = c.vertex();
        if !matches!(c.kind(), CornerKind::Meet { bend: Some(_) })
            || opts.corner_style(v) == CornerChoice::Setback
            || c.blended().iter().any(|&e| opts.asked(e, v).is_some())
        {
            continue;
        }
        let (chords, rounds): (Vec<EdgeId>, Vec<EdgeId>) =
            c.blended().iter().partition(|&&e| chord(e));
        if let &[round] = rounds.as_slice()
            && chords.len() > 1
            && !law(round)
        {
            held.push((v, round));
            chamfers.extend(chords);
        }
    }
    if chamfers.is_empty() {
        return Ok(None);
    }
    let first = joined(body, asks, chamfers, &held);
    if let Some(&(v, _)) = held.iter().find(|(_, round)| first.contains(round)) {
        return Err(v);
    }
    Ok(Some(Saddle {
        first,
        corners: Vec::new(),
        rolled: false,
        owed: Vec::new(),
        doubt: None,
    }))
}

/// `from`, and every edge asked joined to them at a vertex that is not one of `held`'s, each
/// once.
fn joined(
    body: &Brep,
    asks: &[BlendAsk],
    from: Vec<EdgeId>,
    held: &[(VertexId, EdgeId)],
) -> Vec<EdgeId> {
    let (mut out, mut next) = (Vec::new(), from);
    while let Some(e) = next.pop() {
        if out.contains(&e) {
            continue;
        }
        out.push(e);
        let ends = body.edge(e).map_or_else(Vec::new, |x| x.ends().to_vec());
        for v in ends {
            if held.iter().any(|&(h, _)| h == v) {
                continue;
            }
            if let Some(x) = body.vertex(v) {
                next.extend(
                    x.edges()
                        .map(scx_brep::Edge::id)
                        .filter(|o| asks.iter().any(|a| a.edges.contains(o))),
                );
            }
        }
    }
    out
}
