// Written for solidcorex. Apache-2.0.
//! The least distance along a rim (row PF7091): an edge of one side's face walked against a
//! feature of the other.
//!
//! Where two faces run side by side and the gap between them changes slowly (a tube's cope whose
//! axis leans 2.5e-5 from the other tube's), a round of alternating projections moves by the
//! gap times the slope, 5e-5 mm there, and stops wherever it started. The least of two such
//! faces is at a facing pair inside both ([`super::facing`]) or on a rim of one, so every edge
//! of a seeded face is walked against the other face, wherever the seed lies: the distance is a
//! function of the edge's one parameter, read at points spread over the edge and at the seed's,
//! and the least of them is closed in on by golden sections. Nothing here depends on how the
//! rounds ended.
//!
//! A point of the walk is the edge's point put on the edge's own faces, not the edge's: a fitted
//! edge lies off its faces within its record, and its nearest point would be the deepest place
//! of the fit. Put on one face it still slides along that face by the fit; the rim itself is on
//! all of them, so the face that reads farthest is taken. Where the least has its foot off the
//! other face, a point with its foot off it counts as infinitely far, and the walk ends at that
//! face's own boundary.
//!
//!
//! perf: every edge of a seeded face pair is walked unless its box is no nearer than the best pair:
//! nine points, then the sections where they could still end nearer. 1.0 to 3.3 times the arm's
//! instructions before on nine pairs, all fewer than the pin's rounds take (88, PF7091).
//!
//! The answer is a least distance among the points read, a local least of the edge: a second,
//! narrower valley between two of the spread points is missed (`Owed::SeededNearest`).

use core::ops::ControlFlow;

use scx_brep::{Edge, EdgeShape, Entity};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Licence;
use scx_num::vector3d::Point3;

use super::super::{EDGE_STARTS, Ends, GOLD, ROUND, onto_edge_at};
use super::{Feature, Hint, Near, SETTLED, on, project};
use crate::error::BodyqError;

/// Most golden sections of a walk: they leave `GOLD^64 = 4e-14` of the bracket, a double's
/// rounding of the parameter.
const SECTIONS: usize = 64;

/// A point of the walk: the parameter, the distance (infinite where there is no pair), the pair.
#[derive(Clone, Copy)]
struct Step<'a> {
    t: f64,
    far: f64,
    pair: Option<Pair<'a>>,
}

/// A point of the walked edge, a face of it, and the point of the other feature.
pub(super) type Pair<'a> = (Feature<'a>, Near, Near);

/// Gives `take` the nearest pairs of `edge`, as points of its faces, and `other`: the least
/// about the spread point nearest `other`, and about the edge's point nearest `seed`. `size` is
/// the larger body's; a pair not nearer than `wanted` is of no use.
#[allow(clippy::too_many_arguments)]
pub(super) fn walk<'a>(
    licence: &Licence<'_>,
    edge: Edge<'a>,
    other: Feature<'_>,
    seed: Point3,
    (size, wanted): (f64, f64),
    take: &mut dyn FnMut(Pair<'a>) -> ControlFlow<()>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ControlFlow<()>, BodyqError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(ControlFlow::Continue(()));
    };
    let (t0, t1) = (interval.min(), interval.max());
    let mut owns: Vec<(Feature<'a>, Hint, Hint)> = Vec::new();
    for u in edge.uses() {
        let face = u.face();
        if !owns
            .iter()
            .any(|(f, ..)| matches!(f, Feature::Face(g) if g.id() == face.id()))
        {
            owns.push((Feature::Face(face), Hint::default(), Hint::default()));
        }
    }
    let mut read = |t: f64, budget: &mut Budget| -> Result<Step<'a>, BodyqError> {
        stop.check()?;
        let mut step = Step {
            t,
            far: f64::INFINITY,
            pair: None,
        };
        for (own, hint, hint_other) in &mut owns {
            let Some(p) = project(licence, *own, curve.point(t), hint, budget, stop)? else {
                continue;
            };
            let Some(q) = project(licence, other, p.point, hint_other, budget, stop)? else {
                continue;
            };
            let far = p.point.distance(q.point);
            if step.pair.is_none() || far > step.far {
                (step.far, step.pair) = (far, Some((*own, p, q)));
            }
        }
        Ok(step)
    };
    // `step`, infinitely far if its foot is off the other face.
    // perf: whether a point is on a face with fitted rims is the dear part (a coped tube's end:
    // nine tenths of the walk), so it is asked only of a step nearer than what is compared.
    let held = |step: Step<'a>| match step.pair {
        Some((_, _, q)) if on(licence, other, q) => step,
        _ => Step {
            t: step.t,
            far: f64::INFINITY,
            pair: None,
        },
    };
    let near = onto_edge_at(edge, seed, None, &mut Ends::default(), budget, stop)?;
    let beside = near.and_then(|(_, t)| t).filter(|t| t0 < *t && *t < t1);
    let mut at: Vec<f64> = (0..=EDGE_STARTS)
        .map(|k| t0 + (t1 - t0) * (k as f64 / EDGE_STARTS as f64))
        .chain(beside)
        .collect();
    at.sort_by(f64::total_cmp);
    let mut steps = Vec::with_capacity(at.len());
    for t in at {
        steps.push(read(t, budget)?);
    }
    let round = ROUND * (size + curve.point(t0).to_vec().length());
    // Whether the walk about point `i` can give nothing nearer than `wanted`: the distance holds
    // all along to both neighbours, or neither is as far off as it would have to fall (a
    // distance changes by no more than the point moves, and an eighth of an edge is taken to
    // stay within its own chord of its end).
    // perf: this comes before any question of what is on the face, which costs far more.
    let idle = |steps: &[Step<'a>], i: usize| {
        let Some(at) = steps.get(i) else { return true };
        let sides = [i.checked_sub(1), Some(i + 1)].map(|k| k.and_then(|k| steps.get(k)));
        let mut sides = sides.iter().flatten();
        let spare = at.far - wanted;
        spare >= 0.0
            && sides.all(|s| {
                (s.far - at.far).abs() <= round
                    || curve.point(s.t).distance(curve.point(at.t)) <= spare
            })
    };
    // the nearest of the points on the other face; the ones nearer than it are off
    let mut order: Vec<usize> = (0..steps.len()).collect();
    order.sort_by(|&i, &j| {
        let far = |k: usize| steps.get(k).map_or(f64::INFINITY, |s| s.far);
        far(i).total_cmp(&far(j))
    });
    let mut first = None;
    for i in order {
        if idle(&steps, i) {
            continue;
        }
        if steps.get(i).is_some_and(|&s| held(s).pair.is_some()) {
            first = Some(i);
            break;
        }
    }
    let Some(least) = first else {
        return Ok(ControlFlow::Continue(()));
    };
    let mut from = vec![least];
    // A closed edge runs on past its seam: the least there may lie to either side.
    let last = steps.len() - 1;
    let [start, end] = edge.ends();
    if start == end && (least == 0 || least == last) {
        from.push(last - least);
    }
    from.extend(steps.iter().position(|s| Some(s.t) == beside));
    from.dedup();
    for i in from {
        if idle(&steps, i) {
            continue;
        }
        let Some(&middle) = steps.get(i) else {
            continue;
        };
        let near = |k: Option<usize>| k.and_then(|k| steps.get(k)).copied().unwrap_or(middle);
        let sides = (near(i.checked_sub(1)), near(Some(i + 1)));
        // First the least distance from the other face's surface: where its foot is on the face
        // it is the face's too. Else the least is where the feet leave the face, and only points
        // with their foot on it count.
        // perf: whether a foot is on the face is asked once for the first, and for the second of
        // each point nearer than the best.
        let mut found = None;
        for trimmed in [false, true] {
            let mut best = if trimmed { held(middle) } else { middle };
            if best.pair.is_none() {
                break;
            }
            let (mut lo, mut hi) = sides;
            for _ in 0..SECTIONS {
                let reach = |s: &Step<'_>| curve.point(s.t).distance(curve.point(best.t));
                // both sides as near as the best point, to a distance's rounding (a gap that
                // holds all along), or no point between them near enough to be of use
                if (lo.far - best.far).abs().max((hi.far - best.far).abs()) <= round
                    || reach(&lo).max(reach(&hi)) <= best.far - wanted
                {
                    break;
                }
                // the longer side of the best point is cut
                let below = best.t - lo.t > hi.t - best.t;
                let span = if below { lo.t } else { hi.t } - best.t;
                let mut next = read(best.t + span * (1.0 - GOLD), budget)?;
                if trimmed && next.far < best.far {
                    next = held(next);
                }
                let moved = curve.point(next.t).distance(curve.point(best.t));
                if next.far < best.far {
                    *(if below { &mut hi } else { &mut lo }) = best;
                    best = next;
                } else {
                    *(if below { &mut lo } else { &mut hi }) = next;
                }
                if moved <= SETTLED * size {
                    break;
                }
            }
            // no nearer than what is known, on the face or not
            if best.far >= wanted {
                break;
            }
            found = held(best).pair;
            if found.is_some() {
                break;
            }
        }
        // The point is the rim's own, so on its faces: beside the rim, rounding alone says
        // which side of a face's loops it falls on (a leaning rod's end over a plate was found
        // at 1.006 and dropped for the far end's 2.475).
        let pair = found.map(|(own, p, q)| {
            let rim = Near {
                entity: Entity::Edge(edge.id()),
                uv: None,
                ..p
            };
            (own, rim, q)
        });
        if let Some(pair) = pair
            && take(pair).is_break()
        {
            return Ok(ControlFlow::Break(()));
        }
    }
    Ok(ControlFlow::Continue(()))
}
