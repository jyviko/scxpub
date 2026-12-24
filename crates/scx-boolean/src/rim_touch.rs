// Written for solidcorex. Apache-2.0.
//! A seam's crossing of a cap past the rim where its wall's touch ends (PF7776).
//!
//! Two walls whose lens is thinner than the resolution are one touch, and every operation leaves the
//! lens out. Where a slanted cap ends one of them, the other wall meets that cap at the cap's own rim,
//! for the rim is where the touch ends (PF6397, `faceface::along_a_touch`). A seam of the other wall on
//! the line they touch along does the same: it runs along the capped wall, and leaves it at the rim. But it
//! crosses the cap's plane past the rim, by the lens's depth over the sine of the cap's angle to the wall:
//! two rods of radius 5 sunk 5e-6, one capped at 73 degrees, 1.7e-5 from the rim. Under the resolution
//! that crossing merges with the rim's point. Past it the two stood as two places, and the cap was cut open
//! between them: the two rods joined there into one solid, or no body closed at all.
//!
//! So such a crossing is no place of its own, however far along the seam it stands, and is taken out of
//! the merged points. The rim's point on the seam stays, and says where the seam leaves the wall.

use scx_brep::{Edge, EdgeId, EdgeShape, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_ssi::analytic::{self, Contact, Intersection, ThinLens};
use scx_surface::Closed;

use crate::boolean::Interference;
use crate::contact::On;
use crate::error::BooleanError;
use crate::geom::{Operands, Side, recorded};
use crate::points::Point;

/// How the closed form reads two walls: how they touch, or not at all, or anything else.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Walls {
    /// They touch, and cross nowhere.
    Touch,
    /// They meet nowhere.
    Apart,
    /// They cross, or the closed form does not say.
    Other,
}

/// How the face `w` of `side` and the face `g` of the other meet over their boxes, by their closed form
/// under `lens`.
///
/// # Errors
///
/// The budget spent.
pub(crate) fn walls(
    ops: Operands<'_>,
    side: Side,
    (w, we): (Face<'_>, &Extent2d),
    (g, ge): (Face<'_>, &Extent2d),
    lens: ThinLens,
    budget: &mut Budget,
) -> Result<Walls, BooleanError> {
    budget.charge(1)?;
    let [(a, ae), (b, be)] = match side {
        Side::A => [(w, we), (g, ge)],
        Side::B => [(g, ge), (w, we)],
    };
    let met = ops.closed_form_lens(
        [a.surface(), b.surface()],
        [ae, be],
        a.accuracy(),
        b.accuracy(),
        analytic::Rims::default(),
        lens,
    )?;
    Ok(match met {
        Closed::Solved(Intersection::Empty) => Walls::Apart,
        Closed::Solved(Intersection::Pieces { curves, points }) => {
            if curves.is_empty() && points.is_empty() {
                Walls::Apart
            } else if curves.iter().all(|c| c.contact == Contact::Tangent) {
                Walls::Touch
            } else {
                Walls::Other
            }
        }
        _ => Walls::Other,
    })
}

/// What `p` is on, on `side`.
fn on(p: &Point, side: Side) -> &[On] {
    let [a, b] = &p.on;
    match side {
        Side::A => a,
        Side::B => b,
    }
}

/// Where the merged point `p` is on the edge `e` of `side`, by the edge's parameter.
fn along(p: &Point, side: Side, e: Edge<'_>) -> Option<f64> {
    let EdgeShape::Curve { interval, .. } = e.shape() else {
        return None;
    };
    let [v0, v1] = e.ends();
    on(p, side).iter().find_map(|o| match *o {
        On::Edge { edge, t } => (edge == e.id()).then_some(t),
        // a closed edge's one vertex is at both its ends
        On::Vertex(v) if v0 != v1 && v == v0 => Some(interval.min()),
        On::Vertex(v) if v0 != v1 && v == v1 => Some(interval.max()),
        On::Vertex(_) | On::Face { .. } => None,
    })
}

/// Takes out of `found`'s points each crossing of an edge with a cap that the rim's own point on that edge
/// stands for (module docs). Such a crossing `p` is of one edge `e` with one face or its rim, and
///
/// - another point `q` of `e`, a touch, is on a rim of that face, no other point of `e` between them;
/// - `e` lies all the way from `q` to `p` on the wall `w` across that rim, read by stage 2 within its reach;
/// - every face at `e` touches `w` or stays apart from it, one of them touching, by the closed form.
///
/// An edge whose own faces cross `w` meets the cap where they do, and is left alone.
///
/// # Errors
///
/// The budget spent or a stop asked.
// perf: one pass over the points for each point where one edge alone crosses a face or a rim; a closed form for each
// face at that edge only where the edge lies on the wall there and has a point on the rim.
pub(crate) fn fold(
    ops: Operands<'_>,
    found: &mut Interference,
    lens: ThinLens,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    if found.spans.is_empty() {
        return Ok(());
    }
    let mut gone = Vec::with_capacity(found.points.len());
    for (i, p) in found.points.iter().enumerate() {
        stop.check()?;
        let mut stands = false;
        for side in Side::BOTH {
            let ([On::Edge { edge, t }], [far]) = (on(p, side), on(p, side.other())) else {
                continue;
            };
            if !p.tangent
                && stands_past_a_rim(ops, found, (i, side), (*edge, *t), *far, lens, budget)?
            {
                stands = true;
                break;
            }
        }
        gone.push(stands);
    }
    let mut gone = gone.into_iter();
    found.points.retain(|_| !gone.next().unwrap_or(false));
    Ok(())
}

/// Whether the point `i` of `found`, where the edge `e` of `side` at `t` crosses `far` of the other side alone,
/// is the end of a touch that a rim's point stands for ([`fold`]).
fn stands_past_a_rim(
    ops: Operands<'_>,
    found: &Interference,
    (i, side): (usize, Side),
    (e, t): (EdgeId, f64),
    far: On,
    lens: ThinLens,
    budget: &mut Budget,
) -> Result<bool, BooleanError> {
    let (own, other) = (ops.of(side), ops.of(side.other()));
    let Some(ed) = own.edge(e) else {
        return Ok(false);
    };
    // the caps the crossing is on: a face, or those a rim bounds
    let caps: Vec<FaceId> = match far {
        On::Face { face, .. } => vec![face],
        On::Edge { edge, .. } => (other.edge(edge).iter())
            .flat_map(|r| r.fins())
            .map(|fin| fin.face)
            .collect(),
        On::Vertex(_) => return Ok(false),
    };
    // the points of `e` next to it on either side
    let mut next: [Option<(f64, &Point)>; 2] = [None, None];
    for (j, q) in found.points.iter().enumerate() {
        let Some(s) = (j != i).then(|| along(q, side, ed)).flatten() else {
            continue;
        };
        let [below, above] = &mut next;
        if s <= t && below.is_none_or(|(x, _)| s > x) {
            *below = Some((s, q));
        } else if s > t && above.is_none_or(|(x, _)| s < x) {
            *above = Some((s, q));
        }
    }
    for (s, q) in next.into_iter().flatten().filter(|(_, q)| q.tangent) {
        let rims = on(q, side.other());
        let bounds = |r: Edge<'_>| {
            rims.iter().any(|o| match *o {
                On::Edge { edge, .. } => edge == r.id(),
                On::Vertex(v) => r.ends().contains(&v),
                On::Face { .. } => false,
            })
        };
        let (lo, hi) = (s.min(t), s.max(t));
        for cap in caps.iter().filter_map(|&f| other.face(f)) {
            for r in cap.uses().map(scx_brep::Use::edge).filter(|&r| bounds(r)) {
                for w in r.fins().filter(|fin| fin.face != cap.id()) {
                    let lies = found.spans.iter().any(|x| {
                        (x.side, x.edge, x.face) == (side, e, w.face)
                            && !x.ranged
                            && x.t.min() <= lo
                            && hi <= x.t.max()
                    });
                    if let Some(w) = other.face(w.face).filter(|_| lies)
                        && only_touched(ops, side, ed, (lo, hi), w, lens, budget)?
                    {
                        return Ok(true);
                    }
                }
            }
        }
    }
    Ok(false)
}

/// Whether every face at `ed` of `side` touches `w` of the other side or stays apart from it, and one touches
/// it, asked over `w`'s box grown to hold the edge's piece over `[lo, hi]`.
fn only_touched(
    ops: Operands<'_>,
    side: Side,
    ed: Edge<'_>,
    (lo, hi): (f64, f64),
    w: Face<'_>,
    lens: ThinLens,
    budget: &mut Budget,
) -> Result<bool, BooleanError> {
    let EdgeShape::Curve { curve, .. } = ed.shape() else {
        return Ok(false);
    };
    let Some(t) = Extent1d::new(lo, hi) else {
        return Ok(false);
    };
    // the piece starts at the rim, on `w`'s boundary: no point of it is farther along `w` than twice its length
    // and the reach it lies within (`faceface::along_a_touch`)
    let Some(far) = crate::faceface::farthest(curve, t, curve.point(lo)) else {
        return Ok(false);
    };
    let reach = ops.coincidence(recorded(ed.accuracy()), w.accuracy());
    let Some(we) =
        (w.uv_box()).and_then(|b| scx_surface::grown_to_hold(w.surface(), b, 2.0 * far + reach))
    else {
        return Ok(false);
    };
    let mut touched = false;
    let mut own: Vec<FaceId> = ed.fins().map(|fin| fin.face).collect();
    own.sort_unstable();
    own.dedup();
    for f in own {
        let Some(g) = ops.of(side).face(f) else {
            return Ok(false);
        };
        let Some(ge) = g.uv_box() else {
            return Ok(false);
        };
        match walls(ops, side, (g, &ge), (w, &we), lens, budget)? {
            Walls::Touch => touched = true,
            Walls::Apart => {}
            Walls::Other => return Ok(false),
        }
    }
    Ok(touched)
}
