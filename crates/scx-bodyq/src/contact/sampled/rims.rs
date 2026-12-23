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
//! A point of the walk is read where the edge's use puts it on a face (its pcurve there), not on
//! the edge's curve: a fitted edge lies off its faces within its record, and its nearest point
//! would be the deepest place of the fit. Read on one face it still slides along that face by the
//! fit; the rim itself is on all of them, so of the asked faces that have the edge the one that
//! reads farthest is taken. The point returned is that image, on that face's own boundary, and the
//! face is its entity: the edge's curve may pass it by the use's recorded bound, so it is no
//! point of the curve. It has no uv ([`Near`]), for nothing need ask whether it is on the face.
//! The other face's foot is a free one, its surface's: it counts only once it is asked whether it
//! is on the face. Where the least has its foot off the other face, a point with its foot off it
//! counts as infinitely far, and the walk ends at that face's own boundary.
//!
//! perf: every edge of a seeded face pair is walked unless its box is no nearer than the best pair:
//! nine points, then the sections where they could still end nearer. 1.0 to 3.3 times the arm's
//! instructions before on nine pairs, all fewer than the pin's rounds take (88, PF7091).
//!
//! The answer is a least distance among the points read, no more. What lies between two of them is
//! not bounded: a walk is given up where the neighbours' chords, or their equal readings, make a
//! nearer point unlikely, and a valley between two of them is missed, a wide one too where the
//! edge's parameter runs unevenly along it (`Owed::SeededNearest`). Nor is it the least of the
//! images read: each would do as a witness, and of two asked faces the farther is taken before the
//! other face's foot is asked for, so the nearer image is passed over, and both are lost where only
//! the farther one's foot is off the other face. Of a seam, one of its face's two uses is read.

use core::ops::ControlFlow;

use scx_brep::{Edge, EdgeShape, Entity, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Licence;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::super::{EDGE_STARTS, Ends, GOLD, ROUND, onto_edge_at};
use super::{Feature, Hint, Near, SETTLED, on, project};
use crate::error::BodyqError;

/// Most golden sections of a walk: they leave `GOLD^64 = 4e-14` of the bracket, a double's
/// rounding of the parameter.
const SECTIONS: usize = 64;

/// A point of the walk: the parameter, the distance (infinite where there is no pair), the pair.
#[derive(Clone, Copy)]
struct Step {
    t: f64,
    far: f64,
    pair: Option<Pair>,
}

/// A point of the walked edge, as its image on one of its faces, and the point of the other
/// feature.
pub(super) type Pair = (Near, Near);

/// Gives `take` the nearest pairs of `edge`, as points of its faces among `asked`, and `other`:
/// the least about the spread point nearest `other`, and about the edge's point nearest `seed`.
/// `size` is the larger body's; a pair not nearer than `wanted` is of no use.
#[allow(clippy::too_many_arguments)]
pub(super) fn walk(
    licence: &Licence<'_>,
    (edge, asked): (Edge<'_>, &[FaceId]),
    other: Feature<'_>,
    seed: Point3,
    (size, wanted): (f64, f64),
    take: &mut dyn FnMut(Pair) -> ControlFlow<()>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ControlFlow<()>, BodyqError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(ControlFlow::Continue(()));
    };
    let (t0, t1) = (interval.min(), interval.max());
    let mut owns: Vec<(FaceId, &Surface, &Curve2, Hint)> = Vec::new();
    for u in edge.uses() {
        let face = u.face();
        if let UseGeom::Pcurve { curve, .. } = u.geom()
            && asked.contains(&face.id())
            && !owns.iter().any(|&(id, ..)| id == face.id())
        {
            owns.push((face.id(), face.surface(), curve, Hint::default()));
        }
    }
    let mut read = |t: f64, budget: &mut Budget| -> Result<Step, BodyqError> {
        stop.check()?;
        let mut step = Step {
            t,
            far: f64::INFINITY,
            pair: None,
        };
        for (face, surface, pcurve, hint) in &mut owns {
            let point = surface.point(pcurve.point(t));
            if !point.is_finite() {
                continue;
            }
            let Some(q) = project(licence, other, point, hint, budget, stop)? else {
                continue;
            };
            let far = point.distance(q.point);
            if step.pair.is_none() || far > step.far {
                let p = Near {
                    point,
                    entity: Entity::Face(*face),
                    uv: None,
                };
                (step.far, step.pair) = (far, Some((p, q)));
            }
        }
        Ok(step)
    };
    // `step`, infinitely far if its foot is off the other face.
    // perf: whether a point is on a face with fitted rims is the dear part (a coped tube's end:
    // nine tenths of the walk), so it is asked only of a step nearer than what is compared.
    let held = |step: Step| match step.pair {
        Some((_, q)) if on(licence, other, q) => step,
        _ => Step {
            t: step.t,
            far: f64::INFINITY,
            pair: None,
        },
    };
    let near = onto_edge_at(edge, seed, None, &mut Ends::default(), budget, stop)?;
    let beside = near.and_then(|(_, t)| t).filter(|t| t0 < *t && *t < t1);
    let mut at: Vec<f64> = (0..=EDGE_STARTS)
        .map(|k| match k {
            // `t0 + (t1 - t0)` may round past the end
            EDGE_STARTS => t1,
            _ => t0 + (t1 - t0) * (k as f64 / EDGE_STARTS as f64),
        })
        .chain(beside)
        .collect();
    at.sort_by(f64::total_cmp);
    let mut steps = Vec::with_capacity(at.len());
    for t in at {
        steps.push(read(t, budget)?);
    }
    let round = ROUND * (size + curve.point(t0).to_vec().length());
    // Whether the walk about point `i` is given up: it reads the same as both neighbours, or
    // neither is as far off as the distance would have to fall to be of use. A guess, not a bound
    // (`Owed::SeededNearest`): between two points read the edge may go farther than their chord,
    // and the distance may fall between equal readings, in a valley of any width.
    // perf: this comes before any question of what is on the face, which costs far more.
    let idle = |steps: &[Step], i: usize| {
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
                let reach = |s: &Step| curve.point(s.t).distance(curve.point(best.t));
                // both sides as near as the best point, to a distance's rounding, or neither
                // farther off than the distance would have to fall: the same guess as `idle`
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
        if let Some(pair) = found
            && take(pair).is_break()
        {
            return Ok(ControlFlow::Break(()));
        }
    }
    Ok(ControlFlow::Continue(()))
}
