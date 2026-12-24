// Written for solidcorex. Apache-2.0.
//! A chamfer of held distances that narrows into an end where its walls turn tangent (ruling
//! D75, row `PF5703`), blended on its edge cut where it starts to narrow (row `PF1992`).
//!
//! Up to there its feet stand at their distances, past it at the ends of the widest chord clear
//! of the walls: the rails turn a corner between the two, by about `d / R` on a bar of radius
//! `R`, and so does the face between them. That is a crease of the chamfer itself, no seam of a
//! support, so it is an edge between two of its faces, as a law's corner is
//! ([`crate::law_split`]); left inside one face it was a kink in both of that face's rails.
//!
//! Only the direction breaks there, not the width: the whole distance is itself the widest chord
//! at the station where the two meet. Where neither rail turns by more than the angle two faces
//! are told smooth by, there is no crease and the face stays one.
//!
//! Where it starts is the trace's own reading of the edge alone
//! ([`scx_surface::blend::Blend::narrows_from`]), sampled as the chamfer is. An edge that does
//! not trace alone is not cut: the blend answers as it would have.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, SplitError};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_surface::blend::Blend;

use crate::chain::Chain;
use crate::error::TraceError;
use crate::law_split::Cut;
use crate::{BlendAsk, Chamfer, InsertError, Size};

/// `asks` on `body` with each chamfered edge cut where its chamfer starts to narrow into a
/// tangent end; `None` where none does.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`]; [`InsertError::Full`] and
/// [`InsertError::Finish`] for the draft.
// perf: PF1992: on a chamfer of distances only, a read of each edge's two ends; an edge with a
// tangent end is traced alone once more
pub(crate) fn cut(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Cut>, InsertError> {
    let mut at = Vec::new();
    for (i, ask) in asks.iter().enumerate() {
        let most = match ask.size {
            Size::Chamfer(Chamfer::Equal(d)) => d,
            Size::Chamfer(Chamfer::Distances { first, second, .. }) => first.max(second),
            _ => continue,
        };
        for (n, &e) in ask.edges.iter().enumerate() {
            if let Some(t) = starts(body, ask, e, most.mm(), cx)? {
                at.push((i, n, e, t));
            }
        }
    }
    if at.is_empty() {
        return Ok(None);
    }
    let mut draft = body.clone().into_draft();
    let mut out = asks.to_vec();
    let mut back = BTreeMap::new();
    // from the last edge back, so that a place in an ask's list stays that edge's
    for (i, n, e, mut breaks) in at.into_iter().rev() {
        // from the top of the parameter down: `e` keeps the bottom each time
        breaks.sort_by(|a, b| b.total_cmp(a));
        for t in breaks {
            let new = match draft.split_edge(e, t) {
                Ok((_, new)) => new,
                Err(SplitError::Full(_)) => return Err(InsertError::Full),
                // no point of the edge to cut it at: the chamfer keeps its crease in one face
                Err(_) => continue,
            };
            back.insert(new, e);
            if let Some(ask) = out.get_mut(i) {
                ask.edges.insert(n + 1, new);
            }
        }
    }
    if back.is_empty() {
        return Ok(None);
    }
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(crate::pole_fault::unfinished(cx.doc.resolution()))?;
    Ok(Some(Cut {
        body,
        changes,
        asks: out,
        back,
        mapped: false,
        not_mapped: Vec::new(),
    }))
}

/// Where on edge `e`, inside it, `ask`'s chamfer starts to narrow into an end; `None` where it
/// has no tangent end or narrows nowhere.
fn starts(
    body: &Brep,
    ask: &BlendAsk,
    e: scx_brep::EdgeId,
    size: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<f64>>, InsertError> {
    let Ok((curve, [ta, tb])) = crate::chain::curve_of(body, e) else {
        return Ok(None);
    };
    let tolerance = body.resolution().approx();
    let mut budget = cx.budget();
    let stopped = |cause: TraceError| match cause {
        TraceError::Exhausted(x) => Some(InsertError::Exhausted(x)),
        TraceError::Stopped => Some(InsertError::Stopped),
        _ => None,
    };
    let mut tangent = false;
    for t in [ta, tb] {
        match crate::trace::tangent_end(body, e, t, tolerance.mm() / size, &mut budget, cx.stop) {
            Ok(is) => tangent |= is,
            Err(cause) => {
                return match stopped(cause) {
                    Some(x) => Err(x),
                    None => Ok(None),
                };
            }
        }
    }
    if !tangent {
        return Ok(None);
    }
    let traced = Chain::new(body, &[e]).and_then(|chain| {
        crate::trace::trace(
            body,
            &chain,
            &ask.size,
            ask.section,
            tolerance,
            &mut budget,
            cx.stop,
        )
    });
    let traced = match traced {
        Ok(traced) => traced,
        Err(cause) => {
            return match stopped(cause) {
                Some(x) => Err(x),
                None => Ok(None),
            };
        }
    };
    let on = |t: f64| -> Point3 { curve.point(t) };
    let clear = |t: f64| {
        let zone = body.resolution().zone().mm();
        (on(t) - on(ta)).length() > zone && (on(t) - on(tb)).length() > zone
    };
    let middle = 0.5 * (ta + tb);
    let mut breaks = Vec::new();
    for r in traced.runs() {
        let blend = r.blend();
        let seeds = blend.supports().each_ref().map(|s| s.rail().point(middle));
        for end in [ta, tb] {
            if let Some(t) = blend.narrows_from(middle, end, seeds, tolerance.mm())
                && clear(t)
                && creased(blend, t, end - middle)
            {
                breaks.push(t);
            }
        }
    }
    Ok((!breaks.is_empty()).then_some(breaks))
}

/// The step along the edge a rail's direction is read over at either side of `t` ([`creased`]),
/// as a share of half the edge.
const STEP: f64 = 1e-3;

/// Whether a rail of `blend` turns at `t` by more than [`PARALLEL_ANGLE_RAD`]: its direction in
/// space just before against just after, each over a step of `half` the edge's [`STEP`] that
/// starts one step off `t`, so that a rail fitted over the corner reads as one with a joint there.
fn creased(blend: &Blend, t: f64, half: f64) -> bool {
    let h = STEP * half;
    blend.supports().iter().any(|s| {
        let at = |k: f64| s.surface().point(s.rail().point(t + k * h));
        let (a, b) = (at(-1.0) - at(-2.0), at(2.0) - at(1.0));
        fmath::atan2(a.cross(b).length(), a.dot(b)) > PARALLEL_ANGLE_RAD
    })
}
