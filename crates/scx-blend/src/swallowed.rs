// Written for solidcorex. Apache-2.0.
//! A strip or a short edge narrower than the blends beside it, taken whole by them (row
//! `PF7422`, the pin's `run_out::plan_past_swallowed_edges`).
//!
//! Where two rounds or chamfers meet at a sharp side edge, each runs on until they cross: what
//! each takes off is its wedge's prism, and the corner is where the prisms overlap. Two events
//! make a blend of such prisms that no corner builds, and [`plan`] reads both from the lines
//! alone, before anything is built:
//!
//! - **A short edge of a chain** ([`swallows`]): on a face it shares with a pick at each of its
//!   ends, its band is crossed whole by theirs, and the two neighbours meet each other over it.
//! - **A strip** ([`strips`]): two picks on parallel sides of a flat whose bands on it overlap,
//!   the faces past it meeting in a convex corner ([`Corner::of`]).
//!
//! [`crate::carry_on`] then cuts every pick's prism out of the body as it was, each ending with
//! its picks where it reaches an edge on its line that was not picked.
//!
//! **One corner** ([`Corner::run_out`]). A strip's two picks are one corner, as a whole flat's are
//! ([`crate::flat_corner`], the owner's 12-14 rulings): one round of the larger radius tangent to
//! the faces past the strip, or one chamfer set back from the strip's own edges. The two routes
//! part on the flat's outline, read up front: `flat_corner::find` takes a flat of four edges, whose
//! deletion leaves the corner's edge to blend; a flat that notches or openings cut has no such
//! deletion where the strip goes on past the picks, and comes here. The pin cuts one round so too,
//! where the radii are equal and nothing else is picked; else it lets each pick stand alone.
//!
//! **Chamfers** ([`ridges`], row `PF8849`, Brett D159, which turned the 12-14 ruling round): each
//! stands alone, as the pin has it, and the two meet in a ridge, on a whole flat as on a split one,
//! whatever the faces past it do. One corner only under [`ChamfersMeet::OnePlane`].
//!
//! **Not planned** (the blend answers): a pick that is no straight convex edge between planes, or
//! that ends at a concave edge; a vertex or a face with every edge picked (a ball corner, a polygon
//! the bands take whole); a band off its own faces; two picks within reach of each other that no
//! chain joins; several strips in a row ([`crate::flat_corner::each_alone`]); a strip whose picks
//! run on into others; and a line with three spans or more, some not picked.

use scx_brep::op::{Cx, Mm, NotHonoured, Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};

use crate::BlendAsk;
use crate::carry_on::{
    Definition, Kind, ONE_PRISM_ANGLE, RunOut, Strip, Wedge, band_fits, band_inside, bound_run,
    concave_edge, ends_convex, line_distance, one, one_apart, one_prism, wedge_between,
};
use crate::corner::ChamfersMeet;
use crate::insert::InsertError;

/// Whether the picks can hold either event at all, read off the topology: every pick is straight
/// within `tol`, with two faces and two ends, none of its faces or ends has every edge picked, and one pick shares a
/// face with a pick at each of its ends, or two picks that do not meet share a face.
pub(crate) fn may(body: &Brep, asks: &[BlendAsk], tol: f64) -> bool {
    let picks: Vec<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    if picks.len() < 2 {
        return false;
    }
    let mut read: Vec<([FaceId; 2], [VertexId; 2])> = Vec::with_capacity(picks.len());
    for &e in &picks {
        let Some(edge) = body.edge(e) else {
            return false;
        };
        let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let ends = [edge.start().id(), edge.end().id()];
        let &[a, b] = faces.as_slice() else {
            return false;
        };
        if a == b || ends[0] == ends[1] || taken_whole(body, &picks, [a, b], ends) {
            return false;
        }
        let line = matches!(edge.shape(), EdgeShape::Curve { curve, interval }
            if crate::flat::line_of(curve, *interval, tol).is_some());
        if !line {
            return false;
        }
        read.push(([a, b], ends));
    }
    read.iter().enumerate().any(|(i, (faces, ends))| {
        faces.iter().any(|f| {
            let others = || {
                let on =
                    |&(j, (g, _)): &(usize, &([FaceId; 2], [VertexId; 2]))| j != i && g.contains(f);
                read.iter().enumerate().filter(on).map(|(_, (_, v))| v)
            };
            ends.iter().all(|v| others().any(|o| o.contains(v)))
                || others().any(|o| !o.iter().any(|v| ends.contains(v)))
        })
    })
}

/// Whether every edge of one of `faces` or at one of `ends` is picked.
fn taken_whole(body: &Brep, picks: &[EdgeId], faces: [FaceId; 2], ends: [VertexId; 2]) -> bool {
    let face = faces.into_iter().filter_map(|f| body.face(f)).any(|f| {
        f.loops()
            .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
            .all(|e| picks.contains(&e))
    });
    face || ends
        .into_iter()
        .filter_map(|v| body.vertex(v))
        .any(|v| v.edges().all(|e| picks.contains(&e.id())))
}

/// The run-outs of the picks `each` (edge and size), cut together, where they swallow a strip or
/// a short edge (the module docs); `None` where they do not.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped, and [`InsertError::TooLarge`]
/// where one chamfer beside a strip leaves nothing of the other at one end ([`ridges`]).
pub(crate) fn plan(
    body: &Brep,
    kind: Kind,
    each: &[(EdgeId, f64)],
    meet: ChamfersMeet,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<RunOut>>, InsertError> {
    // the lines first, each pick taken as convex: the bends are the dearer reads
    let tol = cx.doc.resolution().approx().mm();
    let mut wedges = Vec::with_capacity(each.len());
    let mut plans = Vec::with_capacity(each.len());
    for &(e, d) in each {
        let normal = |f| crate::runout::outward(body, f);
        let Some(w) = wedge_between(body, e, false, normal, tol) else {
            return Ok(None);
        };
        let Some(p) = one(&w, kind, d) else {
            return Ok(None);
        };
        wedges.push(w);
        plans.push(p);
    }
    let Some(bounds) = body.bounding_box() else {
        return Ok(None);
    };
    let size = bounds.size().length();
    if !(size > 0.0 && size.is_finite()) {
        return Ok(None);
    }
    // the pin's tolerance for the plan's points: a billionth of the part's size
    let tolerance = (size * 1e-9).max(1e-9);
    // chamfers either side of a strip each stand alone, unless one plane is asked for (row PF8849)
    // perf: PF8849: between upright walls 25 M to 44 M instructions in Sample, 27 M to 36 M in Prove
    // (10 wide, 5.5), where the blend tied the two; solidcore 456 M between walls leaning out 20
    let alone_each = kind == Kind::Chamfer && meet.is_ridge();
    let strips = if alone_each {
        ridges(body, &wedges, &plans, size, tolerance)?
    } else {
        strips(&wedges, &plans, tolerance)
    };
    if strips.is_empty() && !swallows(&wedges, &plans, tolerance) {
        return Ok(None);
    }
    let chain = chains(&wedges);
    let alone = |i: usize| chain.iter().filter(|c| chain.get(i) == Some(*c)).count() == 1;
    let of = |i: usize| strips.iter().filter(move |s| s.0 == i || s.1 == i);
    if !alone_each
        && strips
            .iter()
            .any(|&(i, j, _)| [i, j].into_iter().any(|k| of(k).count() > 1 || !alone(k)))
    {
        return Ok(None);
    }
    // one pick beside the strip of the other's line, further along it: the spans of a split flat
    let on_one = |i: usize, j: usize| {
        let (Some(a), Some(c), Some(x), Some(y)) =
            (wedges.get(i), wedges.get(j), each.get(i), each.get(j))
        else {
            return false;
        };
        let apart = line_distance(a.start, a.along, c.start, c.along);
        one_prism([a, c], [x.1, y.1], apart, tolerance)
    };
    let across_a_strip = |i: usize, j: usize| {
        strips
            .iter()
            .any(|&(k, l, _)| (on_one(i, k) && on_one(j, l)) || (on_one(i, l) && on_one(j, k)))
    };
    for (i, ((a, pa), &(_, da))) in wedges.iter().zip(&plans).zip(each).enumerate() {
        for (j, ((c, pc), &(_, dc))) in wedges.iter().zip(&plans).zip(each).enumerate().skip(i + 1)
        {
            let apart = line_distance(a.start, a.along, c.start, c.along);
            if apart <= pa.reach + pc.reach + tolerance
                && !one_prism([a, c], [da, dc], apart, tolerance)
                && chain.get(i) != chain.get(j)
                && !strips.iter().any(|s| (s.0, s.1) == (i, j))
                && !(alone_each && across_a_strip(i, j))
            {
                return Ok(None);
            }
        }
    }
    for (i, (w, p)) in wedges.iter().zip(&mut plans).enumerate() {
        p.run_on(size, tolerance);
        // a strip the band shares with its neighbour's is taken whole: the band need not end on it
        let skip: Vec<FaceId> = of(i).map(|s| s.2).collect();
        if !band_fits(body, w, p.reach, &skip, budget, cx)? {
            return Ok(None);
        }
    }
    if alone_each {
        for (i, (w, &(_, d))) in wedges.iter().zip(each).enumerate() {
            if of(i).next().is_some() && foot_in_band(body, w, d, budget, cx)? {
                return Ok(None);
            }
        }
    }
    for (w, &(e, d)) in wedges.iter().zip(each) {
        if concave_edge(body, e, d, budget, cx)? != Some(false)
            || !ends_convex(body, w, d, budget, cx)?
        {
            return Ok(None);
        }
    }
    for ((p, w), &(_, d)) in plans.iter_mut().zip(&wedges).zip(each) {
        // sizes can differ along one line in a chain: each pick leaves the others' spans to them
        let group: Vec<Wedge> = wedges
            .iter()
            .zip(each)
            .filter(|&(o, &(_, x))| {
                let apart = line_distance(w.start, w.along, o.start, o.along);
                one_prism([w, o], [d, x], apart, tolerance)
            })
            .map(|(o, _)| *o)
            .collect();
        bound_run(body, &group, w, p);
        p.cut_together = true;
    }
    let mut out: Vec<RunOut> = Vec::with_capacity(plans.len());
    for (i, p) in plans.iter().enumerate() {
        if alone_each || of(i).next().is_none() {
            out.push(*p);
        }
    }
    if alone_each {
        for p in &mut out {
            let beside = |k: &usize| plans.get(*k).is_some_and(|q| q.edge == p.edge);
            if strips.iter().any(|(i, j, _)| beside(i) || beside(j)) {
                p.definition = Definition::Lines;
            }
        }
        return Ok(Some(out));
    }
    for &(i, j, face) in &strips {
        let (Some(a), Some(c), Some(pa), Some(pc)) =
            (wedges.get(i), wedges.get(j), plans.get(i), plans.get(j))
        else {
            return Ok(None);
        };
        // another pair on the same two lines, with an unpicked span past them
        let paired = strips
            .iter()
            .filter(|s| s.2 == face && (s.0, s.1) != (i, j))
            .count();
        if paired > 0 && (pa.has_stops() || pc.has_stops()) {
            return Ok(None);
        }
        let (Some(&(_, da)), Some(&(_, dc))) = (each.get(i), each.get(j)) else {
            return Ok(None);
        };
        let Some(corner) = Corner::of([a, c], face, tolerance) else {
            return Ok(None);
        };
        let Some(mut p) = corner.run_out([a, c], [da, dc], kind, size, tolerance) else {
            return Ok(None);
        };
        if !corner.feet_on(body, [a, c], &p, budget, cx)? {
            return Ok(None);
        }
        // the corner can itself go on as a straight edge past the strip
        let lone = corner.wedge([a, c], corner.span);
        bound_run(body, &[lone], &lone, &mut p);
        p.limit_to_strip([a, c], [pa, pc]);
        out.push(p);
    }
    // a corner's round reaches further than its picks' own: clear of every other prism
    for (i, p) in out.iter().enumerate() {
        for q in out.iter().skip(i + 1) {
            if p.strip.is_none() && q.strip.is_none() {
                continue;
            }
            let (u, v) = (p.x.cross(p.y), q.x.cross(q.y));
            let apart = line_distance(p.origin, u, q.origin, v);
            let on_one_strip =
                matches!((&p.strip, &q.strip), (Some(s), Some(t)) if s.face == t.face);
            if apart <= p.reach + q.reach + tolerance && !on_one_strip {
                return Ok(None);
            }
        }
    }
    Ok(Some(out))
}

/// Whether the band of a pick is crossed whole by its neighbours' (the pin's `swallows`): on a
/// face it shares with a pick at each of its ends, its band's line meets the start neighbour's
/// later along it than the end neighbour's. Lines that cross at one point leave the band's width
/// at nothing: that limit is the blend's.
fn swallows(wedges: &[Wedge], plans: &[RunOut], tolerance: f64) -> bool {
    wedges.iter().zip(plans).enumerate().any(|(i, (w, p))| {
        let sides = w.faces.into_iter().zip(w.into).zip(w.normals);
        sides.into_iter().any(|((face, into), normal)| {
            let from = w.start + into * p.reach;
            let crossing = |v: VertexId| -> Option<f64> {
                wedges
                    .iter()
                    .zip(plans)
                    .enumerate()
                    .filter(|&(j, (o, _))| j != i && o.vertices.contains(&v))
                    .find_map(|(_, (o, q))| {
                        let at = o.faces.iter().position(|&f| f == face)?;
                        let to = o.start + *o.into.get(at)? * q.reach;
                        line_crossing((from, w.along), (to, o.along), normal)
                    })
            };
            matches!(w.vertices.map(crossing), [Some(s), Some(t)] if s > t + tolerance)
        })
    })
}

/// The strips two picks share whose bands on them overlap, with the picks' places (the pin's
/// `swallowed_strips`): the picks parallel, side by side along some of their length, the face as
/// wide as their lines lie apart, and the faces past it a corner.
fn strips(wedges: &[Wedge], plans: &[RunOut], tolerance: f64) -> Vec<(usize, usize, FaceId)> {
    let mut out = Vec::new();
    for (i, (a, pa)) in wedges.iter().zip(plans).enumerate() {
        for (j, (c, pc)) in wedges.iter().zip(plans).enumerate().skip(i + 1) {
            if a.along.cross(c.along).length() > ONE_PRISM_ANGLE {
                continue;
            }
            let Some(&face) = a.faces.iter().find(|f| c.faces.contains(f)) else {
                continue;
            };
            let apart = line_distance(a.start, a.along, c.start, c.along);
            if apart > tolerance
                && pa.reach + pc.reach > apart + tolerance
                && Corner::of([a, c], face, tolerance).is_some()
            {
                out.push((i, j, face));
            }
        }
    }
    out
}

/// The strips two chamfers share whose bands on them overlap or just meet, with the picks'
/// places, each chamfer to stand alone (row `PF8849`, Brett D159; the pin's `plan_past_swallowed_edges` for chamfers):
/// the picks side by side, facing each other across the strip, parallel or not, whatever the faces
/// past it do and whatever the two sizes are. The bands are read on the strip as it is bounded
/// ([`bands_meet`]), so the picks' order does not matter.
///
/// # Errors
///
/// [`InsertError::TooLarge`] where one chamfer takes the other's contact line on the face past the
/// strip at one end or along it ([`Bevel::most`]): there nothing of that pick would be left, and the
/// two make no ridge.
fn ridges(
    body: &Brep,
    wedges: &[Wedge],
    plans: &[RunOut],
    size: f64,
    tolerance: f64,
) -> Result<Vec<(usize, usize, FaceId)>, InsertError> {
    let mut out = Vec::new();
    for (i, (a, pa)) in wedges.iter().zip(plans).enumerate() {
        for (j, (c, pc)) in wedges.iter().zip(plans).enumerate().skip(i + 1) {
            if a.vertices.iter().any(|v| c.vertices.contains(v)) {
                continue;
            }
            let Some(&face) = a.faces.iter().find(|f| c.faces.contains(f)) else {
                continue;
            };
            let (Some(one), Some(other)) = (Bevel::of(a, face, pa), Bevel::of(c, face, pc)) else {
                continue;
            };
            if one.strip.dot(other.strip) >= 0.0
                || beside(a, c).max(beside(c, a)) <= tolerance
                || !bands_meet(body, face, [(a, one), (c, other)], tolerance)
            {
                continue;
            }
            for (near, far) in [((a, one), (c, other)), ((c, other), (a, one))] {
                let least = near.1.most(body, near.0, far, [None; 2], tolerance);
                if least.is_none_or(|fits| near.1.size < fits - tolerance) {
                    continue;
                }
                // the chamfer stops at an unpicked span of its line: only as far as it runs
                let stops = stops_of(body, wedges, plans, near.0, size, tolerance);
                let Some(fits) = near.1.most(body, near.0, far, stops, tolerance) else {
                    continue;
                };
                if near.1.size >= fits - tolerance {
                    // open: at the bound the other chamfer is a line, or ends in a point
                    let edge = near.0.edge;
                    let accuracy = body
                        .edge(edge)
                        .map_or(tolerance, |e| crate::chain::accuracy(body, e));
                    let named = (fits - crate::plan::FIT_MARGIN * accuracy).max(0.0);
                    let site = crate::FitSite { face, at: None };
                    return Err(InsertError::too_large_at(edge, named, Some(site)));
                }
            }
            out.push((i, j, face));
        }
    }
    Ok(out)
}

/// How much of the pick `w` the pick `o` lies beside, along `w`.
fn beside(w: &Wedge, o: &Wedge) -> f64 {
    let along = [o.start, o.end].map(|p| (p - w.start).dot(w.along));
    along[0].max(along[1]).min((w.end - w.start).length()) - along[0].min(along[1]).max(0.0)
}

/// Where along `w`'s line, from its start, its chamfer stops short of unpicked spans of that line
/// ([`bound_run`]); `None` on a side it runs on.
fn stops_of(
    body: &Brep,
    wedges: &[Wedge],
    plans: &[RunOut],
    w: &Wedge,
    size: f64,
    tolerance: f64,
) -> [Option<f64>; 2] {
    let Some(p) = plans.iter().find(|p| p.edge == w.edge) else {
        return [None; 2];
    };
    let group: Vec<Wedge> = wedges
        .iter()
        .zip(plans)
        .filter(|(o, q)| {
            let apart = line_distance(w.start, w.along, o.start, o.along);
            one_prism([w, o], [p.reach, q.reach], apart, tolerance)
        })
        .map(|(o, _)| *o)
        .collect();
    let mut p = *p;
    p.run_on(size, tolerance);
    bound_run(body, &group, w, &mut p);
    p.stops.map(|s| s.map(|s| s.end))
}

/// Whether the bands of two chamfers on `strip` overlap or just meet on the strip itself: a point of
/// it within both sizes of their edges. Two bands that face each other and share a point of the strip
/// share one of its boundary, so each of its edges is read, holes' too: a straight one exactly, any
/// other by boxes over its spans. A box can say yes to bands a little apart, which costs only the
/// blend's shorter way: chamfers that do not meet, each cut alone, are the same body.
fn bands_meet(body: &Brep, strip: FaceId, two: [(&Wedge, Bevel); 2], tolerance: f64) -> bool {
    const SPANS: u32 = 16;
    let Some(face) = body.face(strip) else {
        return false;
    };
    face.uses().any(|u| {
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return false;
        };
        if crate::flat::line_of(curve, *interval, tolerance).is_some() {
            let ends = [edge.start().point(), edge.end().point()];
            // the part of the edge, 0 to 1, each of the two bands holds
            let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
            for (w, b) in two {
                let [from, to] = ends.map(|p| (p - w.start).dot(b.strip));
                for (s, t) in [(from, to), (b.size - from, b.size - to)] {
                    let (s, t) = (s + tolerance, t + tolerance);
                    if s < 0.0 && t < 0.0 {
                        return false;
                    }
                    if s < 0.0 {
                        lo = lo.max(s / (s - t));
                    } else if t < 0.0 {
                        hi = hi.min(s / (s - t));
                    }
                }
            }
            return lo <= hi;
        }
        let at = |k: u32| {
            let part = f64::from(k) / f64::from(SPANS);
            interval.min() + (interval.max() - interval.min()) * part
        };
        (0..SPANS).any(|k| {
            let p = curve.enclose_over(at(k), at(k + 1));
            two.iter().all(|(w, b)| {
                let off = (p.x - Ivl::from(w.start.x)) * Ivl::from(b.strip.x)
                    + (p.y - Ivl::from(w.start.y)) * Ivl::from(b.strip.y)
                    + (p.z - Ivl::from(w.start.z)) * Ivl::from(b.strip.z);
                // a box that is no number holds anything
                !(off.lo > b.size + tolerance || off.hi < -tolerance)
            })
        })
    })
}

/// How the end at `v` of the contact line of `w`'s chamfer on the face past the strip moves as the
/// chamfer grows, a unit of it: along the edge of the face there where that edge is straight and
/// reaches `size` into the face, else square to `w` (`into`).
fn end_moves(body: &Brep, w: &Wedge, v: VertexId, b: Bevel, tolerance: f64) -> Vec3 {
    let along = |e: scx_brep::Edge<'_>| -> Option<Vec3> {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        if e.id() == w.edge || !e.ends().contains(&v) || !e.fins().any(|f| f.face == b.past) {
            return None;
        }
        crate::flat::line_of(curve, *interval, tolerance)?;
        let whole = e.end().point() - e.start().point();
        let whole = if e.start().id() == v { whole } else { -whole };
        let deep = whole.dot(b.beyond);
        (deep >= b.size && deep > 0.0).then(|| whole * (1.0 / deep))
    };
    body.vertex(v)
        .and_then(|v| v.edges().find_map(along))
        .unwrap_or(b.beyond)
}

/// Whether the foot of a wall standing on a face of `w` can come into the band of the chamfer `d`
/// there: a concave edge of the face, by the box of its curve, nearer the pick than `d`. A prism cuts
/// under such a wall; the blend keeps what it stands on, as [`crate::WallFoot`] asks.
fn foot_in_band(
    body: &Brep,
    w: &Wedge,
    d: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    for (face, into) in w.faces.into_iter().zip(w.into) {
        let Some(face) = body.face(face) else {
            return Ok(true);
        };
        for u in face.uses() {
            let edge = u.edge();
            let near = if let EdgeShape::Curve { curve, interval } = edge.shape() {
                let p = curve.enclose_over(interval.min(), interval.max());
                let along = (p.x - Ivl::from(w.start.x)) * Ivl::from(into.x)
                    + (p.y - Ivl::from(w.start.y)) * Ivl::from(into.y)
                    + (p.z - Ivl::from(w.start.z)) * Ivl::from(into.z);
                // a box that is no number holds anything
                along.lo < d || along.lo.is_nan()
            } else {
                true
            };
            if near
                && edge.id() != w.edge
                && concave_edge(body, edge.id(), d, budget, cx)? != Some(false)
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// One chamfer beside a strip: the unit directions square to its edge into the strip and into its
/// other face, and its size.
#[derive(Clone, Copy)]
struct Bevel {
    strip: Vec3,
    beyond: Vec3,
    /// That other face.
    past: FaceId,
    size: f64,
}

impl Bevel {
    /// That of the pick `w`, planned as `p`, on `strip`.
    fn of(w: &Wedge, strip: FaceId, p: &RunOut) -> Option<Self> {
        let s = w.faces.iter().position(|&f| f == strip)?;
        Some(Self {
            strip: *w.into.get(s)?,
            beyond: *w.into.get(1 - s)?,
            past: *w.faces.get(1 - s)?,
            size: p.reach,
        })
    }

    /// The size of this chamfer, of the edge of `w`, at which its plane first reaches the contact
    /// line of the chamfer `far` of `o` on the face past the strip: at one end of that line where the
    /// two edges are not parallel, along the whole of it where they are. Two chamfers of one size
    /// grow together; else `far` stays as it is. Only the part of the line within `stops` along `w`
    /// counts, where this chamfer stops. `None` where no size does.
    fn most(
        self,
        body: &Brep,
        w: &Wedge,
        (o, far): (&Wedge, Self),
        stops: [Option<f64>; 2],
        tolerance: f64,
    ) -> Option<f64> {
        // the plane holds the edge's direction and lies as far along both faces, so it is square
        // to the two directions' sum, `n`, at `size (strip . n)` from the edge
        let n = self.strip + self.beyond;
        let per = self.strip.dot(n);
        let together = (self.size - far.size).abs() <= tolerance;
        let [mut from, mut to] = [(o.vertices[0], o.start), (o.vertices[1], o.end)]
            .map(|(v, p)| (p, end_moves(body, o, v, far, tolerance)));
        // the line cut back to the stops: its points lie evenly between its ends
        let place = |(p, g): (Point3, Vec3)| (p + g * far.size - w.start).dot(w.along);
        for (stop, side) in stops.into_iter().zip([1.0, -1.0]) {
            let Some(stop) = stop else { continue };
            let past = [from, to].map(|e| side * (stop - place(e)));
            let cut = |t: f64| (from.0 + (to.0 - from.0) * t, from.1 + (to.1 - from.1) * t);
            match past.map(|p| p > 0.0) {
                [true, true] => return None,
                [true, false] => from = cut(past[0] / (past[0] - past[1])),
                [false, true] => to = cut(past[0] / (past[0] - past[1])),
                [false, false] => {}
            }
        }
        let reach = |(p, moves): (Point3, Vec3)| {
            let (across, gain) = ((p - w.start).dot(n), moves.dot(n));
            let fits = if together {
                across / (per - gain)
            } else {
                (across + gain * far.size) / per
            };
            (fits.is_finite() && fits > 0.0).then_some(fits)
        };
        [from, to].into_iter().filter_map(reach).reduce(f64::min)
    }
}

/// Where along the line through `p` along unit `u` it crosses the line through `q` along `v`, both
/// square to `n`; `None` for lines too near parallel (the pin's `line_crossing`).
fn line_crossing((p, u): (Point3, Vec3), (q, v): (Point3, Vec3), n: Vec3) -> Option<f64> {
    let den = u.cross(v).dot(n);
    // the pin's floor
    if !(den.abs() > 1e-9 && den.is_finite()) {
        return None;
    }
    let t = (q - p).cross(v).dot(n) / den;
    t.is_finite().then_some(t)
}

/// The chain each of `wedges` is in, by its first wedge: those that share a vertex are in one.
fn chains(wedges: &[Wedge]) -> Vec<usize> {
    let mut chain: Vec<usize> = (0..wedges.len()).collect();
    for (i, a) in wedges.iter().enumerate() {
        for (j, c) in wedges.iter().enumerate().skip(i + 1) {
            if !a.vertices.iter().any(|v| c.vertices.contains(v)) {
                continue;
            }
            if let (Some(&x), Some(&y)) = (chain.get(i), chain.get(j)) {
                for k in &mut chain {
                    if *k == x.max(y) {
                        *k = x.min(y);
                    }
                }
            }
        }
    }
    chain
}

/// The convex corner the faces past a strip make (the pin's `BeyondCorner`).
struct Corner {
    /// The point of the line where the two faces' planes meet, square to the first pick's start.
    at: Point3,
    /// How far each pick lies from that line along its face.
    back: [f64; 2],
    /// Each pick's other face, the direction into it, and its outward normal.
    faces: [FaceId; 2],
    into: [Vec3; 2],
    normals: [Vec3; 2],
    /// The strip and its outward normal.
    strip: FaceId,
    out: Vec3,
    /// Where both picks lie side by side, along the first from its start.
    span: [f64; 2],
}

impl Corner {
    /// The corner past `strip` between the parallel picks `a` and `c`: `None` where the faces past
    /// it are parallel or turn away, or the picks do not lie side by side.
    fn of([a, c]: [&Wedge; 2], strip: FaceId, tolerance: f64) -> Option<Self> {
        let beyond = |w: &Wedge| {
            let s = w.faces.iter().position(|&f| f == strip)?;
            let o = 1 - s;
            Some((
                *w.faces.get(o)?,
                *w.into.get(o)?,
                *w.normals.get(o)?,
                *w.normals.get(s)?,
            ))
        };
        let ((fa, ia, na, out), (fc, ic, nc, _)) = (beyond(a)?, beyond(c)?);
        let den = ia.dot(nc);
        // the pin's floor
        if !(den.abs() > 1e-9 && den.is_finite()) {
            return None;
        }
        let back = (a.start - c.start).dot(nc) / den;
        let at = a.start - ia * back;
        let ahead = (c.start - at).dot(ic);
        if ia.dot(nc) >= 0.0 || ic.dot(na) >= 0.0 || back <= tolerance || ahead <= tolerance {
            return None;
        }
        let along = |p: Point3| (p - at).dot(a.along);
        let (s, t) = (along(c.start), along(c.end));
        let span = [s.min(t).max(0.0), s.max(t).min(along(a.end))];
        (span[1] > span[0] + tolerance).then_some(Self {
            at,
            back: [back, ahead],
            faces: [fa, fc],
            into: [ia, ic],
            normals: [na, nc],
            strip,
            out,
            span,
        })
    }

    /// The corner's line over `span` as a wedge of the first pick's.
    fn wedge(&self, [a, _]: [&Wedge; 2], [from, to]: [f64; 2]) -> Wedge {
        Wedge {
            edge: a.edge,
            start: self.at + a.along * from,
            end: self.at + a.along * to,
            along: a.along,
            into: self.into,
            normals: self.normals,
            faces: self.faces,
            vertices: a.vertices,
            concave: false,
        }
    }

    /// The one blend across the strip (the pin's `onto_faces_beyond`): the round of the larger
    /// radius, its feet past both picks and its ball clear of the strip; or the chamfer set back
    /// the size asked from both picks. `None` where it is none, or the chamfers' sizes differ.
    fn run_out(
        &self,
        [a, c]: [&Wedge; 2],
        [da, dc]: [f64; 2],
        kind: Kind,
        size: f64,
        tolerance: f64,
    ) -> Option<RunOut> {
        let lone = self.wedge([a, c], self.span);
        let mut p = match kind {
            Kind::Round => one(&lone, kind, da.max(dc))?,
            Kind::Chamfer if (da - dc).abs() <= tolerance => {
                one_apart(&lone, self.back.map(|b| b + da))?
            }
            Kind::Chamfer => return None,
        };
        p.run_on(size, tolerance);
        if let Some((centre, r)) = p.ball()
            && (self.back.iter().any(|b| p.reach < b + tolerance)
                || (centre - a.start).dot(self.out) > -(r - tolerance))
        {
            return None;
        }
        // a point in what the blend takes: on the bisector, halfway from the strip to its face
        let mid = lone.start + (lone.end - lone.start) * 0.5;
        let (_, bisector) = (self.into[0] + self.into[1]).length_and_unit()?;
        let bisector = Vec3::from(bisector);
        let towards = bisector.dot(self.out);
        if !(towards.abs() > 1e-9 && towards.is_finite()) {
            return None;
        }
        let to_strip = (a.start - mid).dot(self.out) / towards;
        let to_face = (p.face_point - mid).dot(bisector);
        if to_face <= to_strip + tolerance {
            return None;
        }
        p.inside = mid + bisector * (0.5 * (to_strip + to_face));
        let (edge, smaller) = if dc > da + tolerance {
            (c.edge, Some((a.edge, da, dc)))
        } else {
            (a.edge, (da > dc + tolerance).then_some((c.edge, dc, da)))
        };
        p.edge = edge;
        p.cut_together = true;
        p.strip = Some(Strip {
            face: self.strip,
            smaller,
            stops: [p.line_stops(); 2],
        });
        Some(p)
    }

    /// Whether the blend's two contact lines lie on the faces past the strip, each along its own
    /// pick (the pin's `holds_contact_line`).
    fn feet_on(
        &self,
        body: &Brep,
        picks: [&Wedge; 2],
        p: &RunOut,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, InsertError> {
        for ((w, face), into) in picks.into_iter().zip(self.faces).zip(self.into) {
            let Some(foot) = p.foot(face) else {
                return Ok(false);
            };
            let start = foot + w.along * (w.start - foot).dot(w.along);
            let length = (w.end - w.start).length();
            let inset = p.reach.min(length * 0.5);
            let line = [start + w.along * inset, start + w.along * (length - inset)];
            if !band_inside(body, w.edge, face, line, into, budget, cx)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// The strips of `plans` no part of which the blend left, each with its record: its area at most
/// [`area_within`]'s, and bound 0, since the result is exact. `None` where an area cannot be
/// bounded: no record is made that could be false.
pub(crate) fn gone(
    body: &Brep,
    plans: &[RunOut],
    changes: &Changes,
    resolution: Resolution,
) -> Option<Vec<(FaceId, Removed)>> {
    let mut out: Vec<(FaceId, Removed)> = Vec::new();
    for p in plans {
        let Some(strip) = p.strip else { continue };
        if out.iter().any(|g| g.0 == strip.face) || !changes.faces.kept(strip.face).is_empty() {
            continue;
        }
        let removed = Removed {
            how: Removal::Rounded,
            area: area_within(body, strip.face, p.x.cross(p.y), resolution)?,
            bound: 0.0,
            owed: None,
        };
        out.push((strip.face, removed));
    }
    Some(out)
}

/// The parts a curved edge is enclosed in, each by its own box: a box is wider than its part by at
/// most about the part's length.
const PARTS: u32 = 32;

/// An upper bound on the area of the plane face `face`: the rectangle along `along` and across it
/// that holds its whole boundary, its product rounded up. A straight edge is held by its ends, any
/// other by certified boxes of its parts, so a trim's farthest point between its ends (under a dome,
/// on a hump) is inside, and so is one past the picks' lines. The boundary is let stand off its
/// curves by the resolution or the rim's recorded accuracy, and off a line read for one by the
/// tolerance of that read. `None` where the face is no plane or a box is not finite.
fn area_within(body: &Brep, face: FaceId, along: Vec3, resolution: Resolution) -> Option<f64> {
    let across = crate::runout::outward(body, face)?.cross(along);
    let face = body.face(face)?;
    let from = face.uses().next()?.start().point();
    let mut reach: [Option<Ivl>; 2] = [None; 2];
    let tol = resolution.approx().mm();
    let rim = face.rim_accuracy().map_or(0.0, |a| a.length().mm());
    let off = rim.max(resolution.zone().mm()) + tol;
    let mut hold = |p: Point3<Ivl>| {
        for (r, d) in reach.iter_mut().zip([along, across]) {
            let t = (p.x - Ivl::from(from.x)) * Ivl::from(d.x)
                + (p.y - Ivl::from(from.y)) * Ivl::from(d.y)
                + (p.z - Ivl::from(from.z)) * Ivl::from(d.z)
                + Ivl::new(-off, off);
            *r = Some(r.map_or(t, |r| r.hull(t)));
        }
    };
    for u in face.uses() {
        let edge = u.edge();
        for v in [edge.start(), edge.end()] {
            let p = v.point();
            let p = Point3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z));
            hold(p);
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        if crate::flat::line_of(curve, *interval, tol).is_some() {
            continue;
        }
        let (lo, hi) = (interval.min(), interval.max());
        let at = |i: u32| {
            if i == PARTS {
                hi
            } else {
                lo + (hi - lo) * (f64::from(i) / f64::from(PARTS))
            }
        };
        for i in 0..PARTS {
            hold(curve.enclose_over(at(i), at(i + 1)));
        }
    }
    let [Some(a), Some(b)] = reach else {
        return None;
    };
    let side = |r: Ivl| Ivl::from(r.hi) - Ivl::from(r.lo);
    let area = (side(a) * side(b)).hi;
    area.is_finite().then_some(area)
}

/// What the run-outs `plans` did to the picks: each strip of `gone` reported removed, and a
/// smaller round's pick built at the larger radius named.
pub(crate) fn warnings(plans: &[RunOut], gone: &[(FaceId, Removed)]) -> Vec<Warning> {
    let removed = gone.iter().map(|&(face, removed)| Warning {
        entity: Entity::Face(face),
        kind: WarningKind::FeatureRemoved { how: removed.how },
    });
    let larger = plans.iter().filter_map(|p| {
        let (edge, asked, built) = p.strip?.smaller?;
        Some(Warning {
            entity: Entity::Edge(edge),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::CornerAtLarger {
                    by: p.edge,
                    asked: Mm::new(asked),
                    built: Mm::new(built),
                },
            },
        })
    });
    removed.chain(larger).collect()
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    /// The block 10 x 10 x 20 under `z` 0, its far side cut so that the top narrows to 8 at `x` 10.
    fn narrowing() -> Brep {
        let doc = Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let (up, mm) = (Vec3::new(0.0, 0.0, 1.0), Length::from_mm);
        let f = Frame::new(Point3::new(0.0, 0.0, -20.0), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let block = scx_make::block(&f, [mm(10.0), mm(10.0), mm(20.0)], &mut plain.cx(&doc));
        let slope = Vec3::new(10.0, -2.0, 0.0);
        let back = Point3::new(-10.0, 12.0, -30.0);
        let f = Frame::new(back, up, slope * (1.0 / slope.length())).unwrap();
        let off = scx_make::block(&f, [mm(40.0), mm(20.0), mm(40.0)], &mut plain.cx(&doc));
        let less = scx_boolean::BooleanOp::Subtract;
        let (block, off) = (block.unwrap().body, off.unwrap().body);
        scx_boolean::boolean(&block, &off, less, &mut plain.cx(&doc))
            .unwrap()
            .body
    }

    /// Between edges that are not parallel the two chamfers are found to meet in both pick orders, from
    /// the size `8 / (1 + sqrt 1.04)` on, where their bands first touch at the narrow end.
    #[test]
    fn chamfers_that_meet_at_the_narrow_end_are_a_pair_in_both_orders() {
        let b = narrowing();
        let edge = |q: Point3| {
            let mid = |e: &scx_brep::Edge<'_>| {
                (e.start().point() + (e.end().point() - e.start().point()) * 0.5 - q).length()
            };
            b.edges().find(|e| mid(e) < 1e-6).unwrap().id()
        };
        let two = [
            edge(Point3::new(5.0, 0.0, 0.0)),
            edge(Point3::new(5.0, 9.0, 0.0)),
        ];
        let doc = Document::default();
        let mut plain = scx_brep::op::PlainCx::new();
        let first = 8.0 / (1.0 + 1.04_f64.sqrt());
        for picks in [two, [two[1], two[0]]] {
            for (d, meets) in [(first - 1e-3, false), (first + 1e-3, true), (3.98, true)] {
                let mut cx = plain.cx(&doc);
                let mut budget = cx.budget();
                let each = picks.map(|e| (e, d));
                let made = plan(
                    &b,
                    Kind::Chamfer,
                    &each,
                    ChamfersMeet::Ridge,
                    &mut budget,
                    &mut cx,
                );
                let made = made.unwrap().map(|p| p.len());
                assert_eq!(made, meets.then_some(2), "{picks:?} {d}");
            }
        }
    }
}
