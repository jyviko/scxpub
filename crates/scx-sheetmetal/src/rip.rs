// Written for solidcorex. Apache-2.0.
//! A rip in the flat (research 78 §4.6, row SH4): what it takes from each of its panels, worked
//! out on the panel's own surface and carried into its neutral chart ([`rip_bands`]), and each
//! panel's outline with the rip's stretch replaced by the new edge ([`cut_by_rips`]).
//!
//! | pin (`develop/layout.rs`) | here |
//! |---|---|
//! | a curved panel's cut, or an uneven one, through the points by an uncertified spline | the same spline, recorded [`FitBound::Unproven`] in [`Development::fits`](crate::Development::fits) |
//! | an even cut of a straight edge on a roll by the spline | a line, exactly: the roll's chart is affine |
//! | `join` tries a crossing, then each edge carried on, then both, then a step | the case picked first by what the edges do ([`Corner`]), and that one built |
//! | `crossings` over every pair of edges | the pairs a box tree keeps ([`crossings`]) |

use scx_num::budget::Budget;
use scx_num::vector2d::{Point2, Vec2};

use crate::cross::{self, Crossing, ON_OUTLINE, Unresolved, crossings, part, place_on, portion};
use crate::develop::{EdgeFrom, FitBound, FlatPanel};
use crate::joint::{Lap, Rip};
use crate::outline::Outline;
use crate::refusal::{JointRefusal, Refusal, SheetDefect, SheetError};
use crate::rigid::Rigid2;
use crate::seg::SegMeasure;
use crate::sheet::{JointId, PanelId, Sheet};
use crate::surface::Surface;
use scx_planar::Segment;

/// How near (mm) two of a rip's cuts are one depth, and its points one line.
pub(crate) const RIP_TOL: f64 = 1e-9;

/// How near (mm) the middle of a rip's edge, drawn by its points, lies to the outline's curve.
const MIDDLE_TOL: f64 = 1e-3;

/// How far, in gaps it closes, a join carries two edges on to where they meet. Past that they
/// run on nearly straight, and are stepped across instead of carried on in a long sliver.
const MITER_LIMIT: f64 = 4.0;

/// How far, in gaps it closes, a join finds two edges crossing: a crossing farther from the
/// corner is another part of the outline, not this corner's.
const CROSSING_LIMIT: f64 = 50.0;

/// What a rip takes from one of its panels, in the panel's neutral chart: the new edge, the
/// edge's ends and middle on the outline, and how near the new edge is to the cut it stands for.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct RipBand {
    pub(crate) inner: Vec<Segment>,
    pub(crate) ends: [Point2; 2],
    pub(crate) middle: Point2,
    /// `None` where the new edge is the cut exactly.
    pub(crate) bound: Option<FitBound>,
}

/// What rip `rip` of joint `id` takes from each of its panels `(a, b)`: `None` for a side it
/// cuts nothing from. Each panel is cut back square to the edge on its own surface toward its
/// material (the `a` panel's on the left of the edge's way, the `b` panel's on its right), by
/// its lap's cut where the sheet turns as it does there. Exactly where the closed form holds: in
/// a plane an even cut moves lines to lines and arcs to arcs about the same centre, and on a
/// roll an even cut of a straight edge is a line in the roll's affine chart. Anywhere else the
/// cut's points are joined by a cubic spline, recorded unproven.
///
/// # Errors
/// [`JointRefusal::RipOffSurface`] where an edge has no way, or no square to it, at a point.
pub(crate) fn rip_bands(
    sheet: &Sheet,
    id: JointId,
    panels: [PanelId; 2],
    rip: &Rip,
) -> Result<[Option<RipBand>; 2], Refusal> {
    let thickness = sheet.thickness();
    let cuts: Vec<(f64, f64)> = rip
        .turns
        .iter()
        .map(|turn| {
            let (a, b) = rip.lap.cuts(*turn, thickness);
            (a.mm(), b.mm())
        })
        .collect();
    let off = || Refusal::Joint {
        joint: id,
        why: JointRefusal::RipOffSurface,
    };
    let mut out = [None, None];
    for (slot, (panel, edge, curve, side)) in out.iter_mut().zip([
        (panels[0], &rip.edges.0, &rip.curves.0, 1.0),
        (panels[1], &rip.edges.1, &rip.curves.1, -1.0),
    ]) {
        let depth: Vec<f64> = cuts
            .iter()
            .map(|c| if side > 0.0 { c.0 } else { c.1 })
            .collect();
        // An overlap's cut below 0 moves the edge too: out, past where it was.
        if depth.iter().all(|d| *d == 0.0) {
            continue;
        }
        let surface = sheet.panel(panel).ok_or(Refusal::NoPanel(panel))?.surface;
        let chart = sheet.chart(panel)?;
        let (Some(&first), Some(&last)) = (edge.first(), edge.last()) else {
            return Err(off());
        };
        let middle = if edge.len() == 2 {
            first + (last - first) * 0.5
        } else {
            edge.get(edge.len() / 2).copied().unwrap_or(first)
        };
        let (ends, middle) = ([chart.point(first), chart.point(last)], chart.point(middle));
        let even = depth
            .first()
            .copied()
            .filter(|d0| depth.iter().all(|d| (*d - d0).abs() <= RIP_TOL));
        let line;
        let curve: &[Segment] = if curve.is_empty() && edge.len() == 2 {
            line = [Segment::Line {
                start: first,
                end: last,
            }];
            &line
        } else {
            curve
        };
        let exact = match (surface, even) {
            (Surface::Plane, Some(d)) => {
                let offset = side * d;
                // A full overlap's arc must keep a radius to move to: refused by name, not
                // fitted past its centre.
                if matches!(rip.lap, Lap::Overlap { amount: None, .. }) {
                    for span in curve {
                        if let Segment::Arc {
                            centre,
                            start,
                            end,
                            sense,
                        } = *span
                        {
                            let [radius, _, sweep] =
                                crate::seg::arc_angles(centre, start, end, sense);
                            if radius - offset * sweep.signum() <= 0.0 {
                                return Err(Refusal::Joint {
                                    joint: id,
                                    why: JointRefusal::OverlapArcRadius,
                                });
                            }
                        }
                    }
                }
                moved(curve, offset)
            }
            (Surface::Cylinder { .. }, Some(d)) => match curve {
                [Segment::Line { start, end }] => {
                    let shift = square(&surface, *start, *end - *start, side).ok_or_else(off)?;
                    let (a, b) = (
                        chart.point(*start + shift * d),
                        chart.point(*end + shift * d),
                    );
                    (a != b).then(|| vec![Segment::Line { start: a, end: b }])
                }
                _ => None,
            },
            _ => None,
        };
        if let Some(inner) = exact {
            *slot = Some(RipBand {
                inner,
                ends,
                middle,
                bound: None,
            });
            continue;
        }
        let mut inner = Vec::with_capacity(edge.len());
        for (k, (q, d)) in edge.iter().zip(&depth).enumerate() {
            let way = edge_way(edge, k).ok_or_else(off)?;
            let shift = square(&surface, *q, way, side).ok_or_else(off)?;
            inner.push(chart.point(*q + shift * *d));
        }
        let (inner, exact) = curve_through(&inner);
        *slot = Some(RipBand {
            inner,
            ends,
            middle,
            bound: (!exact).then_some(FitBound::Unproven(None)),
        });
    }
    Ok(out)
}

/// The parameter step at `q` square to `way` on `surface`, toward `side` of it (1 its left, −1
/// its right), a unit long on the surface. `None` where there is none.
fn square(surface: &Surface, q: Point2, way: Vec2, side: f64) -> Option<Vec2> {
    let [e, f, g] = surface.metric(q);
    let dot = |x: Vec2, y: Vec2| x.x * y.x * e + (x.x * y.y + x.y * y.x) * f + x.y * y.y * g;
    let across = way.perp() * side;
    let ww = dot(way, way);
    if ww.is_nan() || ww <= 0.0 {
        return None;
    }
    let sq = across - way * (dot(across, way) / ww);
    let length = dot(sq, sq).sqrt();
    (length > 0.0).then(|| sq * (1.0 / length))
}

/// `curve` moved `d` to the left of its way (to its right for `d` below 0), exactly: in a plane
/// a line moves to a line and a circular arc to an arc about the same centre. `None` for a
/// free-form span, for an arc that would turn inside out, and for pieces that would come apart.
fn moved(curve: &[Segment], d: f64) -> Option<Vec<Segment>> {
    let out: Vec<Segment> = curve
        .iter()
        .map(|s| match *s {
            Segment::Line { start, end } => {
                let u = (end - start).normalized()?;
                let left = (*u).perp() * d;
                Some(Segment::Line {
                    start: start + left,
                    end: end + left,
                })
            }
            // Turning counter-clockwise, the left is toward the centre.
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let [radius, _, sweep] = crate::seg::arc_angles(centre, start, end, sense);
                let to = radius - d * sweep.signum();
                if !(to > 0.0 && radius > 0.0) {
                    return None;
                }
                let k = to / radius;
                Some(Segment::Arc {
                    centre,
                    start: centre + (start - centre) * k,
                    end: centre + (end - centre) * k,
                    sense,
                })
            }
            _ => None,
        })
        .collect::<Option<_>>()?;
    let whole = out
        .iter()
        .zip(out.iter().skip(1))
        .all(|(p, q)| p.end().distance(q.start()) <= RIP_TOL);
    (whole && !out.is_empty()).then_some(out)
}

/// The way an edge given as points runs at its `k`th point: across its neighbours, and at its
/// ends to second order, `(-3 p0 + 4 p1 - p2) / 2`, so that a curve's ends lean no more than its
/// middle.
fn edge_way(edge: &[Point2], k: usize) -> Option<Vec2> {
    let at = |i: usize| edge.get(i).map(|p| p.to_vec());
    let n = edge.len();
    match (k, n) {
        (_, 0 | 1) => None,
        (_, 2) => Some(at(1)? - at(0)?),
        (0, _) => Some((at(1)? * 4.0 - at(0)? * 3.0 - at(2)?) * 0.5),
        (k, n) if k + 1 == n => {
            Some((at(k)? * 3.0 - at(k.checked_sub(1)?)? * 4.0 + at(k.checked_sub(2)?)?) * 0.5)
        }
        (k, _) => Some((at(k + 1)? - at(k.checked_sub(1)?)?) * 0.5),
    }
}

/// A curve through `points`, and whether it is exactly their line: a line where every point
/// lies within [`RIP_TOL`] of the line through the first and last; otherwise the clamped cubic
/// spline through them (its ends' ways to second order), which no bound ties to the curve the
/// points were read from.
pub(crate) fn curve_through(points: &[Point2]) -> (Vec<Segment>, bool) {
    let (Some(&a), Some(&b)) = (points.first(), points.last()) else {
        return (Vec::new(), false);
    };
    let Some(d) = (b - a).normalized() else {
        return (Vec::new(), false);
    };
    if points.iter().all(|p| (*p - a).cross(*d).abs() <= RIP_TOL) {
        return (vec![Segment::Line { start: a, end: b }], true);
    }
    let n = points.len();
    let back = |k: usize| n.checked_sub(k).and_then(|i| points.get(i));
    let (start, end) = match (points.get(1), points.get(2), back(2), back(3)) {
        (Some(p1), Some(p2), Some(q1), Some(q2)) if n > 2 => (
            (*p1 - a) * 2.0 - (*p2 - a) * 0.5,
            (b - *q1) * 2.0 - (b - *q2) * 0.5,
        ),
        _ => (b - a, b - a),
    };
    let rates = clamped_rates(points, start, end);
    let segs = points
        .iter()
        .zip(points.iter().skip(1))
        .zip(rates.iter().zip(rates.iter().skip(1)))
        .map(|((p0, p1), (m0, m1))| {
            Segment::cubic(*p0, *p0 + *m0 * (1.0 / 3.0), *p1 - *m1 * (1.0 / 3.0), *p1)
        })
        .collect();
    (segs, false)
}

/// The rates at each of `points` of the clamped cubic spline through them, a unit of parameter
/// apart, leaving the first at `start` and reaching the last at `end`: the tridiagonal system
/// `m[k-1] + 4 m[k] + m[k+1] = 3 (p[k+1] - p[k-1])`, solved by Thomas's method.
fn clamped_rates(points: &[Point2], start: Vec2, end: Vec2) -> Vec<Vec2> {
    let n = points.len();
    if n < 3 {
        return vec![start, end].into_iter().take(n.max(2)).collect();
    }
    let mut c = vec![0.0; n];
    let mut r = vec![Vec2::new(0.0, 0.0); n];
    if let (Some(c0), Some(r0)) = (c.first_mut(), r.first_mut()) {
        *c0 = 0.0;
        *r0 = start;
    }
    for k in 1..n - 1 {
        let (Some(&prev), Some(&next)) = (points.get(k - 1), points.get(k + 1)) else {
            continue;
        };
        let (cp, rp) = (
            c.get(k - 1).copied().unwrap_or(0.0),
            r.get(k - 1).copied().unwrap_or(start),
        );
        let m = 4.0 - cp;
        if let (Some(ck), Some(rk)) = (c.get_mut(k), r.get_mut(k)) {
            *ck = 1.0 / m;
            *rk = ((next - prev) * 3.0 - rp) * (1.0 / m);
        }
    }
    let mut out = vec![Vec2::new(0.0, 0.0); n];
    if let Some(last) = out.last_mut() {
        *last = end;
    }
    for k in (1..n - 1).rev() {
        let next = out.get(k + 1).copied().unwrap_or(end);
        let (ck, rk) = (
            c.get(k).copied().unwrap_or(0.0),
            r.get(k).copied().unwrap_or(end),
        );
        if let Some(o) = out.get_mut(k) {
            *o = rk - next * ck;
        }
    }
    if let Some(o) = out.first_mut() {
        *o = start;
    }
    out
}

/// A rip's cut on one of its panels, in the flat frame, run the way the panel's loops run (its
/// material on the left): the panel's edge along the rip from `ends[0]` through `middle` to
/// `ends[1]`, and the panel's new edge in its place.
#[derive(Debug, Clone)]
pub(crate) struct RipSide {
    pub(crate) joint: JointId,
    pub(crate) ends: [Point2; 2],
    pub(crate) middle: Point2,
    pub(crate) cut: Vec<Segment>,
}

impl RipSide {
    /// `band`'s cut placed by `place`, run along the rip (`along`, the `a` panel's) or against it.
    pub(crate) fn of(joint: JointId, band: &RipBand, place: &Rigid2, along: bool) -> Self {
        let cut: Vec<Segment> = band.inner.iter().map(|s| s.moved(place)).collect();
        let [e0, e1] = band.ends.map(|p| place.point(p));
        let middle = place.point(band.middle);
        if along {
            Self {
                joint,
                ends: [e0, e1],
                middle,
                cut,
            }
        } else {
            Self {
                joint,
                ends: [e1, e0],
                middle,
                cut: cut.iter().rev().map(Segment::reversed).collect(),
            }
        }
    }
}

/// A rip's side whose edge is straight and is cut back along one line: the edge from `start`
/// along `way` for `length`, and the new edge from `cut[0]`, beside the edge's start, to
/// `cut[1]`, beside its end.
struct Straight {
    start: Point2,
    way: Vec2,
    length: f64,
    cut: [Point2; 2],
}

impl Straight {
    fn of(side: &RipSide) -> Option<Self> {
        let [Segment::Line { start: a, end: b }] = side.cut.as_slice() else {
            return None;
        };
        let [start, end] = side.ends;
        let way = *(end - start).normalized()?;
        if (side.middle - start).cross(way).abs() > ON_OUTLINE {
            return None;
        }
        Some(Self {
            start,
            way,
            length: start.distance(end),
            cut: [*a, *b],
        })
    }

    /// Whether `p` lies on the edge's line, within [`ON_OUTLINE`].
    fn on(&self, p: Point2) -> bool {
        (p - self.start).cross(self.way).abs() <= ON_OUTLINE
    }
}

/// The stretches of loop `segs` that run along the straight rip edge `line`, its way, within its
/// ends: each from and to (as places on the loop, see [`place_on`]), with the part of the rip's
/// new edge beside it. Edges one after another along the line are one stretch.
fn stretches_along(segs: &[Segment], line: &Straight) -> Vec<(f64, f64, Segment)> {
    let along = |p: Point2| (p - line.start).dot(line.way);
    let mut runs: Vec<(f64, f64, f64, f64)> = Vec::new();
    for (k, g) in segs.iter().enumerate() {
        let Segment::Line { start: a, end: b } = *g else {
            continue;
        };
        if !(line.on(a) && line.on(b)) || (b - a).dot(line.way) <= 0.0 {
            continue;
        }
        let (sa, sb) = (along(a), along(b));
        let (lo, hi) = (sa.max(0.0), sb.min(line.length));
        if hi - lo <= ON_OUTLINE {
            continue;
        }
        let place = |s: f64| k as f64 + (s - sa) / (sb - sa);
        let (from, to) = (place(lo), place(hi));
        match runs.last_mut() {
            Some(run) if run.1 == from => {
                run.1 = to;
                run.3 = hi;
            }
            _ => runs.push((from, to, lo, hi)),
        }
    }
    let at = |s: f64| line.cut[0] + (line.cut[1] - line.cut[0]) * (s / line.length);
    runs.into_iter()
        .map(|(from, to, lo, hi)| {
            (
                from,
                to,
                Segment::Line {
                    start: at(lo),
                    end: at(hi),
                },
            )
        })
        .collect()
}

/// A stretch of a loop's new outline, each edge with what it is.
type Stretch = Vec<(Segment, EdgeFrom)>;

/// A stretch of a loop a rip cuts back: from and to (as places on the loop), the rip's joint and
/// its new edge there.
type CutBack = (f64, f64, JointId, Vec<Segment>);

/// The rip's refusal `why` for `side`.
const fn refuse(side: &RipSide, why: JointRefusal) -> Refusal {
    Refusal::Joint {
        joint: side.joint,
        why,
    }
}

/// A crossing search's limit as the joint's refusal.
const fn unresolved(joint: JointId) -> impl Fn(Unresolved) -> Refusal {
    move |Unresolved| Refusal::Joint {
        joint,
        why: JointRefusal::CrossingsUnresolved,
    }
}

/// Panel `panel` with each rip's stretch of its outline replaced by the rip's new edge. Each new
/// edge is joined to the edge before and after it by what the two do there ([`join`]), so the
/// outline is made whole by what each edge is, never by cutting pieces away, and every edge of
/// it says what it is. Where a cut took part of a straight rip's edge out to the rip's line, the
/// outline runs along the edge in stretches, and each is cut back on its own
/// ([`stretches_along`]).
///
/// # Errors
/// [`JointRefusal::RipOffOutline`] where a rip's edge is not on the outline,
/// [`JointRefusal::RipAgainstOutline`] where it runs against it,
/// [`JointRefusal::CrossingsUnresolved`] where a join's crossings are, and
/// [`SheetDefect::Panel`] where the outline made is not one.
pub(crate) fn cut_by_rips(
    panel: PanelId,
    flat: &FlatPanel,
    sides: &[RipSide],
    budget: &mut Budget,
) -> Result<FlatPanel, SheetError> {
    let loops: Vec<&[Segment]> = flat.outline.loops().collect();
    let far = flat.outline.outer().iter().map(cross::reach).sum::<f64>() + 1.0;
    let mut on: Vec<Vec<CutBack>> = vec![Vec::new(); loops.len()];
    for side in sides {
        let lost = || refuse(side, JointRefusal::RipOffOutline);
        let mut found = None;
        for (li, l) in loops.iter().enumerate() {
            let un = unresolved(side.joint);
            let (Some(s), Some(e)) = (
                place_on(l, side.ends[0], ON_OUTLINE, budget).map_err(&un)?,
                place_on(l, side.ends[1], ON_OUTLINE, budget).map_err(&un)?,
            ) else {
                continue;
            };
            if let Some(m) = place_on(l, side.middle, MIDDLE_TOL, budget).map_err(&un)? {
                found = Some((li, s, e, m));
                break;
            }
        }
        let straight = Straight::of(side);
        if let Some((li, s, e, m)) = found {
            let n = loops.get(li).map_or(1.0, |l| l.len() as f64);
            if (m - s).rem_euclid(n) > (e - s).rem_euclid(n) && (e - s).rem_euclid(n) > 0.0 {
                return Err(refuse(side, JointRefusal::RipAgainstOutline).into());
            }
            let along = |g: &Segment, line: &Straight| {
                matches!(g, Segment::Line { .. }) && line.on(g.start()) && line.on(g.end())
            };
            let whole = match (&straight, loops.get(li)) {
                (Some(line), Some(l)) => portion(l, s, e).iter().all(|(g, _)| along(g, line)),
                _ => true,
            };
            if whole {
                on.get_mut(li)
                    .ok_or_else(lost)?
                    .push((s, e, side.joint, side.cut.clone()));
                continue;
            }
        }
        let Some(line) = straight else {
            return Err(lost().into());
        };
        let mut any = false;
        for (li, l) in loops.iter().enumerate() {
            let runs = stretches_along(l, &line);
            any |= !runs.is_empty();
            on.get_mut(li).ok_or_else(lost)?.extend(
                runs.into_iter()
                    .map(|(s, e, cut)| (s, e, side.joint, vec![cut])),
            );
        }
        if !any {
            return Err(lost().into());
        }
    }
    let mut new_loops: Vec<Vec<Segment>> = loops.iter().map(|l| l.to_vec()).collect();
    let mut from = flat.from.clone();
    for (li, rips) in on.iter_mut().enumerate() {
        let (Some(lp), Some(was)) = (loops.get(li), flat.from.get(li)) else {
            continue;
        };
        rips.sort_by(|x, y| x.0.total_cmp(&y.0));
        // A join's search limit is charged to the loop's first rip.
        let Some(&(_, _, first_rip, _)) = rips.first() else {
            continue;
        };
        let mut stretches: Vec<Stretch> = Vec::new();
        for (i, (_, e, joint, cut)) in rips.iter().enumerate() {
            stretches.push(cut.iter().map(|c| (*c, EdgeFrom::Rip(*joint))).collect());
            let next = rips
                .get((i + 1).checked_rem(rips.len()).unwrap_or(0))
                .map_or(*e, |r| r.0);
            stretches.push(
                portion(lp, *e, next)
                    .into_iter()
                    .map(|(seg, k)| (seg, was.get(k).copied().unwrap_or(EdgeFrom::Own(k))))
                    .collect(),
            );
        }
        stretches.retain(|s| !s.is_empty());
        let count = stretches.len();
        for i in 0..count {
            let next = (i + 1).checked_rem(count).unwrap_or(0);
            if next == i {
                continue;
            }
            let mut b = stretches
                .get_mut(next)
                .map_or_else(Vec::new, core::mem::take);
            if let Some(a) = stretches.get_mut(i) {
                join(a, &mut b, far, count == 2, budget).map_err(unresolved(first_rip))?;
            }
            if let Some(slot) = stretches.get_mut(next) {
                *slot = b;
            }
        }
        // An edge the joins trimmed to a hair (a rip's new edge meeting a step its own cut was
        // drawn for) goes, the edges beside it closed up on each other; every edge then starts
        // exactly where the one before it ends.
        let hair = RIP_TOL * 10.0;
        let edges: Stretch = stretches
            .into_iter()
            .flatten()
            .filter(|(s, _)| cross::reach(s) > hair)
            .collect();
        let count = edges.len();
        let ends: Vec<Point2> = edges.iter().map(|e| e.0.end()).collect();
        // Only starts move, so each edge starts where the one before it ended all along. The pieces
        // of an edge that had to be split keep its source.
        let mut edges: Stretch = ends
            .iter()
            .cycle()
            .skip(count.saturating_sub(1))
            .zip(edges)
            .flat_map(|(&start, (s, from))| {
                let moved = s.moved_to([start, s.end()]);
                moved
                    .segments()
                    .iter()
                    .map(|&s| (s, from))
                    .collect::<Vec<_>>()
            })
            .collect();
        edges.retain(|(s, _)| crate::seg::check_segment(s).is_ok());
        if let Some(l) = new_loops.get_mut(li) {
            *l = edges.iter().map(|e| e.0).collect();
        }
        if let Some(o) = from.get_mut(li) {
            *o = edges.iter().map(|e| e.1).collect();
        }
    }
    let mut it = new_loops.into_iter();
    let outer = it.next().unwrap_or_default();
    let outline = Outline::of_segments(outer, it.collect()).map_err(|e| {
        SheetError::Defect(SheetDefect::Panel {
            panel,
            fault: e.fault,
        })
    })?;
    Ok(FlatPanel { outline, from })
}

/// `s` with its start moved to `a` and its end to `b`, where given: a line's, an arc's, an
/// ellipse arc's and a hyperbola's ends, a curve's end control points (an arc's on its circle
/// within its own check). A whole circle, which has no ends, is kept.
pub(crate) fn with_ends(s: &Segment, a: Option<Point2>, b: Option<Point2>) -> Segment {
    s.with_ends([a.unwrap_or_else(|| s.start()), b.unwrap_or_else(|| s.end())])
}

/// What two stretches do where one ends and the next starts (see [`join`]).
enum Corner {
    /// They meet already.
    Meet,
    /// They cross near the corner: each trimmed back to the crossing.
    Cross(Crossing),
    /// `a`'s last edge carried on along its way reaches `b`'s first edge, at its parameter `v`
    /// and the point.
    Reaches(f64, Point2),
    /// `b`'s first edge carried back along its way reaches `a`'s last edge, at its parameter `u`
    /// and the point.
    Reached(f64, Point2),
    /// Both carried on meet at the point.
    Both(Point2),
    /// Neither reaches the other near the corner: a step across.
    Step,
}

/// Joins the stretch `a` to the stretch `b` after it (see [`cut_by_rips`]). The case is picked
/// first by a predicate on the two ([`Corner`]): they meet; they cross within
/// [`CROSSING_LIMIT`] gaps of the corner; one carried on along its way reaches the other within
/// [`MITER_LIMIT`] gaps; both carried on meet within it; or neither, and a step joins them. Each
/// case is then built exactly. An edge the join adds is the rip's that made the corner: `a`'s
/// where both are rips' and it carries `a` on. `twice` where `b` runs on round the loop to `a`
/// again, so that the two are joined at both their ends.
///
/// # Errors
/// [`Unresolved`] where the crossings are.
fn join(
    a: &mut Stretch,
    b: &mut Stretch,
    far: f64,
    twice: bool,
    budget: &mut Budget,
) -> Result<(), Unresolved> {
    let (Some((last, from_a)), Some((first, from_b))) = (a.last().copied(), b.first().copied())
    else {
        return Ok(());
    };
    let made = |x: EdgeFrom, y: EdgeFrom| if matches!(x, EdgeFrom::Rip(_)) { x } else { y };
    let (pa, pb) = (last.end(), first.start());
    let corner = classify(a, b, (&last, &first), far, twice, budget)?;
    let line = |start: Point2, end: Point2| Segment::Line { start, end };
    match corner {
        Corner::Meet => {}
        Corner::Cross(c) => {
            trim_end(a, c.ia, c.u);
            trim_start(b, c.ib, c.v);
        }
        Corner::Reaches(v, x) => {
            a.push((line(pa, x), made(from_a, from_b)));
            trim_start(b, 0, v);
        }
        Corner::Reached(u, x) => {
            trim_end(a, a.len().saturating_sub(1), u);
            b.insert(0, (line(x, pb), made(from_b, from_a)));
        }
        Corner::Both(x) => {
            a.push((line(pa, x), made(from_a, from_b)));
            b.insert(0, (line(x, pb), made(from_b, from_a)));
        }
        Corner::Step => a.push((line(pa, pb), made(from_a, from_b))),
    }
    Ok(())
}

/// Which [`Corner`] `a` and `b` make, `(last, first)` their edges at it.
fn classify(
    a: &Stretch,
    b: &Stretch,
    (last, first): (&Segment, &Segment),
    far: f64,
    twice: bool,
    budget: &mut Budget,
) -> Result<Corner, Unresolved> {
    let (pa, pb) = (last.end(), first.start());
    let gap = pa.distance(pb);
    if gap <= ON_OUTLINE {
        return Ok(Corner::Meet);
    }
    let (a_far, b_far) = (
        a.first().map_or(pa, |e| e.0.start()),
        b.last().map_or(pb, |e| e.0.end()),
    );
    let near = |c: &Crossing, limit: f64| {
        c.at.distance(pa) <= limit * gap
            && c.at.distance(pb) <= limit * gap
            && c.at.distance(a_far) > ON_OUTLINE
            && c.at.distance(b_far) > ON_OUTLINE
    };
    let nearest = |found: Vec<Crossing>, limit: f64| {
        found.into_iter().filter(|c| near(c, limit)).min_by(|p, q| {
            (p.at.distance(pa) + p.at.distance(pb))
                .total_cmp(&(q.at.distance(pa) + q.at.distance(pb)))
        })
    };
    // Two stretches joined at both their ends may cross at each: a crossing nearer the far ends
    // than this corner is the join's there.
    let here = |c: &Crossing| {
        !twice
            || c.at.distance(pa) + c.at.distance(pb) <= c.at.distance(a_far) + c.at.distance(b_far)
    };
    let segs = |s: &Stretch| s.iter().map(|e| e.0).collect::<Vec<Segment>>();
    let found: Vec<Crossing> = crossings(&segs(a), &segs(b), budget)?
        .into_iter()
        .filter(here)
        .collect();
    if let Some(c) = nearest(found, CROSSING_LIMIT) {
        return Ok(Corner::Cross(c));
    }
    let (Some(ta), Some(tb)) = (
        last.derivative_at(1.0).normalized(),
        first.derivative_at(0.0).normalized(),
    ) else {
        return Ok(Corner::Step);
    };
    let (ta, tb) = (*ta, *tb);
    let ray = |start: Point2, end: Point2| [Segment::Line { start, end }];
    if let Some(c) = nearest(
        crossings(
            &ray(pa, pa + ta * far),
            core::slice::from_ref(first),
            budget,
        )?,
        MITER_LIMIT,
    ) {
        return Ok(Corner::Reaches(c.v, c.at));
    }
    if let Some(c) = nearest(
        crossings(core::slice::from_ref(last), &ray(pb - tb * far, pb), budget)?,
        MITER_LIMIT,
    ) {
        return Ok(Corner::Reached(c.u, c.at));
    }
    let across = ta.cross(tb);
    if across.abs() > 1e-12 {
        let (u, v) = ((pb - pa).cross(tb) / across, (pb - pa).cross(ta) / across);
        if u > 0.0 && v > 0.0 && u <= MITER_LIMIT * gap && v <= MITER_LIMIT * gap {
            return Ok(Corner::Both(pa + ta * u));
        }
    }
    Ok(Corner::Step)
}

/// `a` ending at parameter `u` of its edge `ia`.
fn trim_end(a: &mut Stretch, ia: usize, u: f64) {
    a.truncate(ia + 1);
    if let Some(last) = a.last_mut() {
        if u <= 0.0 {
            a.pop();
        } else if let Some(p) = part(&last.0, 0.0, u) {
            last.0 = p;
        }
    }
}

/// `b` starting at parameter `v` of its edge `ib`.
fn trim_start(b: &mut Stretch, ib: usize, v: f64) {
    b.drain(..ib.min(b.len()));
    if let Some(first) = b.first_mut() {
        if v >= 1.0 {
            b.remove(0);
        } else if let Some(p) = part(&first.0, v, 1.0) {
            first.0 = p;
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::indexing_slicing,
        clippy::cast_precision_loss,
        clippy::disallowed_methods
    )]
    use super::*;
    use crate::seg::SegMeasure;

    /// The spline through points read off a circle stays near the circle, but by no proved bound:
    /// the measured deviation is what a proof of the carried curve would have to beat.
    #[test]
    fn a_curve_through_a_circles_points_stays_near_it() {
        let r = 25.0;
        for n in [5_usize, 9, 17] {
            let points: Vec<Point2> = (0..n)
                .map(|k| {
                    let a = core::f64::consts::FRAC_PI_2 * k as f64 / (n - 1) as f64;
                    Point2::new(r * a.cos(), r * a.sin())
                })
                .collect();
            let (segs, line) = curve_through(&points);
            assert!(!line);
            assert_eq!(segs.len(), n - 1);
            let worst = segs
                .iter()
                .flat_map(|s| (0..=32).map(move |i| s.at(f64::from(i) / 32.0)))
                .map(|p| (p.distance(Point2::new(0.0, 0.0)) - r).abs())
                .fold(0.0_f64, f64::max);
            let h = r * core::f64::consts::FRAC_PI_2 / (n - 1) as f64;
            // A clamped cubic spline's error is O(h⁴/R³); its ends' rates are read to second order.
            assert!(worst < 2.0 * h.powi(3) / (r * r), "n {n}: {worst}");
        }
    }
}
