// Written for solidcorex. Apache-2.0.
//! A round running into chamfers at a corner, in two passes (row `PF8759`): the chamfers
//! first, then the round on what they leave of its edge.

use scx_brep::{Brep, EdgeId, VertexId};
use scx_surface::blend::Section;

use super::ask_of;
use super::saddle::Saddle;
use crate::plan::Plan;
use crate::{BlendAsk, BlendOptions, CornerChoice, CornerKind, Size};

/// The passes of `asks` planned as `plan` on `body` (module docs); `None` where no corner is
/// one.
pub(crate) fn bevel_rim(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
) -> Option<Saddle> {
    let chord = |e: EdgeId| ask_of(plan, asks, e).is_some_and(|a| a.section == Section::Chord);
    let law = |e: EdgeId| ask_of(plan, asks, e).is_some_and(|a| matches!(a.size, Size::Law(_)));
    let mut held: Vec<VertexId> = Vec::new();
    let mut first: Vec<EdgeId> = Vec::new();
    for c in plan.corners() {
        let v = c.vertex();
        let (chords, rounds): (Vec<EdgeId>, Vec<EdgeId>) =
            c.blended().iter().partition(|&&e| chord(e));
        let &[round] = rounds.as_slice() else {
            continue;
        };
        if chords.is_empty()
            || !matches!(c.kind(), CornerKind::Meet { bend: Some(_) })
            || law(round)
            || opts.corner_style(v) == CornerChoice::Setback
            || c.blended().iter().any(|&e| opts.asked(e, v).is_some())
        {
            continue;
        }
        held.push(v);
        first.extend(chords);
    }
    if first.is_empty() {
        return None;
    }
    let picked: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.clone()).collect();
    let first = joined(body, &picked, first, &held);
    Some(Saddle {
        first,
        corners: Vec::new(),
        rolled: false,
        owed: Vec::new(),
        doubt: None,
    })
}

/// `from`, and every edge of `picked` joined to them at a vertex that is not one of `held`,
/// each once.
fn joined(body: &Brep, picked: &[EdgeId], from: Vec<EdgeId>, held: &[VertexId]) -> Vec<EdgeId> {
    let (mut out, mut next) = (Vec::new(), from);
    while let Some(e) = next.pop() {
        if out.contains(&e) {
            continue;
        }
        out.push(e);
        let ends = body.edge(e).map_or_else(Vec::new, |x| x.ends().to_vec());
        for v in ends.into_iter().filter(|v| !held.contains(v)) {
            if let Some(x) = body.vertex(v) {
                next.extend(
                    x.edges()
                        .map(scx_brep::Edge::id)
                        .filter(|o| picked.contains(o)),
                );
            }
        }
    }
    out
}
