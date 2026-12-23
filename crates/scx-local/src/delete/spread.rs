// Written for solidcorex. Apache-2.0.
//! How far a neighbour given a reach grows, over the whole of what it gains (PF6441).
//!
//! A reach bounds every point a neighbour gains, not only the edges it ends at: a flat run on
//! across a pocket with a narrow mouth stands farthest from its old boundary in the middle of the
//! pocket, away from every new edge. The closures record what each neighbour with a reach grows to
//! ([`super::grown_reach`]); once the body is built, [`held_to`] bounds each such neighbour's new
//! face against the old ones it came from, and refuses with a reach that is enough. The refusal
//! comes last on purpose: the reach it names has built this very body, so asking again with it
//! gives it. A closure refused for another reason is refused for that reason.
//!
//! **What is bounded.** With `O` the old boundary of the faces the new face `F'` came from (every
//! edge, over its own interval), the farthest any point of `F'` outside those faces lies from
//! `O`. Never less than its distance from the old faces, since `O` is on them. A loop filled in
//! whole (a hole's rim, [`super::Plan::filled`]) is part of the old face here: filling it extends
//! nothing.
//!
//! **How.** The distance to `O` has its greatest value over what `F'` gained either on an edge of
//! `F'`, which [`super::farthest`] bounds, or at a point inside, where no direction along the
//! surface leaves every nearest point of `O` behind. So a branch and bound over `F'`'s uv box
//! ([`inside`]) drops a cell
//! - that holds no point of `F'` ([`scx_brep::CellSides`]);
//! - that lies in an old face: its middle does, and no edge of the old faces' outline comes near;
//! - over which one direction along the surface leads away from every point of `O` that can be
//!   nearest to a point of the cell ([`rises`], in interval arithmetic);
//! - whose bound ([`bound_over`]) is within the reach;
//!
//! and halves the others, the greatest bound first, until the bounds decide. Every cell left out
//! is left out by a proof; a surface that cannot be enclosed is refused, and where the search is
//! cut off ([`MOST`]) the greatest bound still open is the answer, which can only refuse.
//!
//! **Work.** One unit of the caller's budget a cell and one a stretch of the old boundary read
//! against it ([`step`]), besides what the queries charge. A budget that runs out and a query that
//! fails are the caller's, never a cell read as gained or as clear.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::BodyqError;
use scx_brep::{Brep, Changes, EdgeShape, FaceId, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::Exhausted;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{DeleteRefusal, DeleteUnsupported, enclose, face_curves, farthest};
use crate::error::{LocalDefect, LocalError};
use crate::reach::SupportReach;
use crate::replace::{Work, absent};

/// The most cells [`inside`] reads.
// perf: only a face whose growth is as far from its old boundary all along a line comes near it (a
// slot of parallel walls held to exactly half its width); the answer is then the bound reached.
const MOST: usize = 20_000;

/// The most stretches of the old boundary [`rises`] reads for one cell.
const STRETCHES: usize = 256;

/// The steps [`balanced`] takes toward the least of a convex function; any of them is a bound.
const STEPS: usize = 24;

/// A neighbour's reach and the growth its closure measured over its new edges.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Measured {
    /// The reach given.
    pub(crate) available: Length,
    /// How far its new edges need, where that is more ([`super::farthest`]).
    pub(crate) need: Option<f64>,
}

/// The neighbours given a reach that a closure grows, by the piece's deleted faces, each once.
pub(crate) type Kept = BTreeMap<Vec<FaceId>, BTreeMap<FaceId, Measured>>;

/// [`DeleteRefusal::InsufficientReach`] where a neighbour in `kept` grows in `made` beyond its
/// reach (module docs): for every such piece together, each neighbour given a reach with one that
/// is enough. `filled` are the loops filled in whole, `gone` the deleted faces.
pub(super) fn held_to(
    work: &mut Work<'_, '_>,
    kept: &Kept,
    filled: &BTreeSet<(FaceId, usize)>,
    gone: &BTreeSet<FaceId>,
    (made, changes): (&Brep, &Changes),
) -> Result<(), LocalError> {
    let mut needs: BTreeMap<FaceId, Option<f64>> = BTreeMap::new();
    for (&f, m) in kept.values().flatten() {
        let need = needs.entry(f).or_default();
        *need = greater(*need, m.need);
    }
    for (f, need) in &mut needs {
        let Some(m) = kept.values().find_map(|by| by.get(f)) else {
            continue;
        };
        for image in changes.faces.kept(*f) {
            if made.face(image).is_none() {
                continue;
            }
            let mut from: BTreeSet<FaceId> = changes
                .faces
                .merged
                .iter()
                .filter(|m| m.survivor == image)
                .flat_map(|m| m.absorbed.iter().copied())
                .chain([*f, image])
                .collect();
            from.retain(|g| work.body.face(*g).is_some() && !gone.contains(g));
            let cap = need.map_or(m.available.mm(), |n| n.max(m.available.mm()));
            let more = gained(work, (made, image), (&from, filled), cap)?;
            *need = greater(*need, more);
        }
    }
    let mut faces = BTreeSet::new();
    let mut supports: BTreeMap<FaceId, SupportReach> = BTreeMap::new();
    for (piece, by) in kept {
        if !by.keys().any(|f| needs.get(f).is_some_and(Option::is_some)) {
            continue;
        }
        faces.extend(piece.iter().copied());
        for (&face, m) in by {
            let need = needs.get(&face).copied().flatten();
            supports.insert(
                face,
                SupportReach {
                    face,
                    available: Some(m.available),
                    sufficient: need.map_or(m.available, Length::from_mm),
                },
            );
        }
    }
    if supports.is_empty() {
        return Ok(());
    }
    Err(DeleteRefusal::InsufficientReach {
        faces: faces.into_iter().collect(),
        supports: supports.into_values().collect(),
    }
    .into())
}

fn greater(a: Option<f64>, b: Option<f64>) -> Option<f64> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.max(b)),
        (a, b) => a.or(b),
    }
}

/// How far face `image` of `made` grew from the old faces `from`, where that is more than `cap`
/// (module docs): over its edges, then inside.
fn gained(
    work: &mut Work<'_, '_>,
    (made, image): (&Brep, FaceId),
    (from, filled): (&BTreeSet<FaceId>, &BTreeSet<(FaceId, usize)>),
    cap: f64,
) -> Result<Option<f64>, LocalError> {
    let mut old: Vec<(Curve, Extent1d)> = Vec::new();
    for &g in from {
        old.extend(face_curves(work.body, g)?);
    }
    let face = made.face(image).ok_or_else(|| absent(image.into()))?;
    // The edges that are not an old one as it was.
    let mut pieces: Vec<(Curve, f64, f64)> = Vec::new();
    let mut seen = BTreeSet::new();
    for u in face.uses() {
        let edge = u.edge();
        if !seen.insert(edge.id()) {
            continue;
        }
        match edge.shape() {
            EdgeShape::Curve { curve, interval } => {
                if !old.iter().any(|(c, i)| i == interval && c == curve) {
                    pieces.push((curve.clone(), interval.min(), interval.max()));
                }
            }
            // A pole or an apex: the end of the meridian or ruling that runs to it.
            EdgeShape::Collapsed => {}
        }
    }
    if pieces.is_empty() {
        return Ok(None);
    }
    let edges = farthest(work, &pieces, &old, cap)?;
    let cap = edges.map_or(cap, |e| e.max(cap));
    let within = inside(work, (made, image), (from, filled), &old, cap)?;
    Ok(greater(edges, within))
}

/// A cell of the search: its uv box, its middle's distance from the old boundary where the middle
/// is proved to be gained, and the bound of every gained point in it.
struct Cell {
    uv: Extent2d,
    far: f64,
    bound: f64,
}

/// What [`inside`] reads each cell against.
struct Against<'a> {
    /// The new face.
    image: FaceId,
    surface: &'a Surface,
    from: &'a BTreeSet<FaceId>,
    filled: &'a BTreeSet<(FaceId, usize)>,
    /// The old boundary.
    old: &'a [(Curve, Extent1d)],
    /// The old faces' outline: the old boundary less the filled loops and the edges the old faces
    /// have on both sides.
    outline: Vec<(Curve, Extent1d)>,
    /// The reach, with the tolerance.
    cap: f64,
}

/// An upper bound of how far the points gained inside face `image` lie from `old`, where that is
/// more than `cap`, which its edges keep to (module docs).
fn inside(
    work: &mut Work<'_, '_>,
    (made, image): (&Brep, FaceId),
    (from, filled): (&BTreeSet<FaceId>, &BTreeSet<(FaceId, usize)>),
    old: &[(Curve, Extent1d)],
    cap: f64,
) -> Result<Option<f64>, LocalError> {
    let face = made.face(image).ok_or_else(|| absent(image.into()))?;
    let refuse = || LocalError::from(DeleteUnsupported::Surface { face: image });
    let whole = face
        .uv_enclosure()
        .or_else(|| face.uv_box())
        .ok_or_else(refuse)?;
    let against = Against {
        image,
        surface: face.surface(),
        from,
        filled,
        old,
        outline: outline(work.body, from, filled)?,
        cap: cap + work.tol,
    };
    let mut sides = face.cell_sides();
    // By bound, greatest last: a bound is positive, so its bits are in its order.
    let mut open: BTreeMap<(u64, usize), Cell> = BTreeMap::new();
    let (mut read, mut least) = (0_usize, 0.0_f64);
    let mut todo = vec![whole];
    loop {
        for uv in todo.drain(..) {
            step(work)?;
            read += 1;
            if sides.side_of(uv) == Some(UvSide::Outside) {
                continue;
            }
            let on = |p| sides.side_of_point(p) == Some(UvSide::Inside);
            if let Some(cell) = cell(work, &against, uv, on)? {
                least = least.max(cell.far);
                open.insert((cell.bound.to_bits(), read), cell);
            }
        }
        let Some((_, worst)) = open.pop_last() else {
            return Ok((least > against.cap).then_some(least));
        };
        // Past the reach for certain: only the figure to name is left, to a millionth.
        let named = least > against.cap && worst.bound <= least + work.tol.max(1e-6 * least);
        let halves = halved(against.surface, worst.uv);
        let (Some(halves), false, true) = (halves, named, read < MOST) else {
            return Ok(Some(worst.bound.max(least)));
        };
        todo.extend(halves);
    }
}

/// One unit of work of the caller's budget, and its stop.
fn step(work: &mut Work<'_, '_>) -> Result<(), LocalError> {
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    work.budget.charge(1).map_err(CurveError::Exhausted)?;
    Ok(())
}

/// The old faces' outline ([`Against::outline`]).
fn outline(
    body: &Brep,
    from: &BTreeSet<FaceId>,
    filled: &BTreeSet<(FaceId, usize)>,
) -> Result<Vec<(Curve, Extent1d)>, LocalError> {
    let mut out = Vec::new();
    for &g in from {
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        for (i, l) in face.record().loops.iter().enumerate() {
            if filled.contains(&(g, i)) {
                continue;
            }
            for u in &l.uses {
                let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
                let mut fins = 0;
                let shared = edge.fins().all(|x| {
                    fins += 1;
                    from.contains(&x.face)
                });
                if shared && fins > 1 {
                    continue;
                }
                if let EdgeShape::Curve { curve, interval } = edge.shape() {
                    out.push((curve.clone(), *interval));
                }
            }
        }
    }
    Ok(out)
}

/// The surface's first partials at `m`.
fn partials(surface: &Surface, m: Point2) -> (Vec3, Vec3) {
    let jet = surface.jet::<1>(m, [Approach::Above; 2]);
    let at = |i, j| jet.get(i, j).unwrap_or(Vec3::ZERO);
    (at(1, 0), at(0, 1))
}

/// `uv` in two across its side longer in space, `None` where neither side has a number between.
fn halved(surface: &Surface, uv: Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, hi, m) = (uv.min(), uv.max(), uv.mid());
    let (su, sv) = partials(surface, m);
    let along_u = su.length() * (hi.x - lo.x) >= sv.length() * (hi.y - lo.y);
    let u = || {
        (lo.x < m.x && m.x < hi.x)
            .then(|| {
                Some([
                    Extent2d::from_bounds(lo.x, lo.y, m.x, hi.y)?,
                    Extent2d::from_bounds(m.x, lo.y, hi.x, hi.y)?,
                ])
            })
            .flatten()
    };
    let v = || {
        (lo.y < m.y && m.y < hi.y)
            .then(|| {
                Some([
                    Extent2d::from_bounds(lo.x, lo.y, hi.x, m.y)?,
                    Extent2d::from_bounds(lo.x, m.y, hi.x, hi.y)?,
                ])
            })
            .flatten()
    };
    if along_u {
        u().or_else(v)
    } else {
        v().or_else(u)
    }
}

/// The cell `uv`, `None` where nothing gained in it needs more than the reach (module docs);
/// refused where the surface has no enclosure there. `on` is whether a uv point is proved inside
/// the new face.
fn cell(
    work: &mut Work<'_, '_>,
    a: &Against<'_>,
    uv: Extent2d,
    mut on: impl FnMut(Point2) -> bool,
) -> Result<Option<Cell>, LocalError> {
    let m = uv.mid();
    let p = a.surface.point(m);
    let Some(around) = a.surface.box_over(uv) else {
        return Err(DeleteUnsupported::Surface { face: a.image }.into());
    };
    let r = around.max_distance_to_point(p);
    let (mut was, mut unsure) = (false, false);
    for &g in a.from {
        let loops: Vec<usize> = a
            .filled
            .iter()
            .filter(|(f, _)| *f == g)
            .map(|(_, i)| *i)
            .collect();
        match scx_bodyq::face_contains_except(work.body, g, p, &loops, work.budget, work.stop) {
            Ok(holds) => was |= holds,
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { limit }) => {
                return Err(CurveError::Exhausted(Exhausted { limit }).into());
            }
            Err(e @ BodyqError::Defect(_)) => return Err(LocalDefect::Query(e).into()),
            // Not placed: read as gained in the bound, but no witness of a growth.
            Err(_) => unsure = true,
        }
    }
    if was && !meets(work, &a.outline, &around, 0.25 * r)? {
        return Ok(None);
    }
    let mut near: Vec<Point3> = Vec::with_capacity(a.old.len());
    let mut d = f64::INFINITY;
    for (c, ivl) in a.old {
        step(work)?;
        work.calls += 1;
        let inv = work.foot_within(c, p, Some(ivl))?;
        let foot = c.foot_within(ivl, p, inv);
        d = d.min(foot.distance);
        near.push(foot.point);
    }
    let mut bound = if was { r } else { d + r };
    if bound > a.cap && d > r {
        if rises(work, a, (uv, m), (p, &around), d + 2.0 * r)? {
            return Ok(None);
        }
        bound = bound.min(bound_over(a.surface, (uv, m), (p, r), &near));
    }
    if bound <= a.cap {
        return Ok(None);
    }
    let far = if !was && !unsure && on(m) { d } else { 0.0 };
    Ok(Some(Cell { uv, far, bound }))
}

/// Whether a curve of `curves` may come within the tolerance of the box `b`, read down to
/// stretches of `size`.
fn meets(
    work: &mut Work<'_, '_>,
    curves: &[(Curve, Extent1d)],
    b: &Extent3d,
    size: f64,
) -> Result<bool, LocalError> {
    for (c, ivl) in curves {
        let mut todo = vec![(ivl.min(), ivl.max())];
        while let Some((lo, hi)) = todo.pop() {
            step(work)?;
            let s = enclose(c, lo, hi)?;
            if s.min_distance(b) > work.tol {
                continue;
            }
            let mid = 0.5 * (lo + hi);
            if s.size().length() <= size || !(lo < mid && mid < hi) {
                return Ok(true);
            }
            todo.extend([(lo, mid), (mid, hi)]);
        }
    }
    Ok(false)
}

/// Whether one direction along the surface leads away, at every point of the cell, from every
/// point of the old boundary that can be nearest to it: then none of its points is where the
/// distance is greatest, unless on an edge of the new face.
///
/// A point of the cell lies within `r` of its middle `p`, so its nearest points lie within
/// `d + 2 r` of `p` (`within`). The old boundary's stretches that near are boxed, and with
/// `W = a S_u + b S_v` the direction, `(x - q) . W > 0` is shown over the cell's box, its
/// partials' enclosures and each stretch's box at once.
fn rises(
    work: &mut Work<'_, '_>,
    a: &Against<'_>,
    (uv, m): (Extent2d, Point2),
    (p, around): (Point3, &Extent3d),
    within: f64,
) -> Result<bool, LocalError> {
    let Some(jet) = a.surface.jet1_over(uv) else {
        return Ok(false);
    };
    let at = Extent3d::from_corners(p, p).ok_or(LocalDefect::NoBox)?;
    let size = 0.125 * within;
    let mut near: Vec<Extent3d> = Vec::new();
    for (c, ivl) in a.old {
        let mut todo = vec![(ivl.min(), ivl.max())];
        while let Some((lo, hi)) = todo.pop() {
            step(work)?;
            let s = enclose(c, lo, hi)?;
            if s.min_distance(&at) > within {
                continue;
            }
            let mid = 0.5 * (lo + hi);
            if s.size().length() <= size || !(lo < mid && mid < hi) {
                near.push(s);
                if near.len() > STRETCHES {
                    return Ok(false);
                }
            } else {
                todo.extend([(lo, mid), (mid, hi)]);
            }
        }
    }
    let units: Vec<(f64, Vec3)> = near
        .iter()
        .filter_map(|s| (p - s.mid()).normalized().map(|u| (0.0, *u)))
        .collect();
    if units.is_empty() || units.len() != near.len() {
        return Ok(false);
    }
    let (_, g) = balanced(&units, Vec3::length);
    // `g`'s part along the surface, in the partials at the middle.
    let (su, sv) = partials(a.surface, m);
    let (e, f, h) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (x, y) = (g.dot(su), g.dot(sv));
    let det = e * h - f * f;
    // At a pole only one partial is left.
    let (s, t) = if det > 1e-9 * e.max(h) * e.max(h) {
        ((h * x - f * y) / det, (e * y - f * x) / det)
    } else if e > h {
        (x.signum(), 0.0)
    } else {
        (0.0, y.signum())
    };
    let w = jet.su * Ivl::from(s) + jet.sv * Ivl::from(t);
    let cell = over(around);
    Ok(near.iter().all(|q| (cell - over(q)).dot(w).is_positive()))
}

/// The box as intervals.
fn over(b: &Extent3d) -> Vec3<Ivl> {
    let (lo, hi) = (b.min(), b.max());
    Vec3::new(
        Ivl::new(lo.x, hi.x),
        Ivl::new(lo.y, hi.y),
        Ivl::new(lo.z, hi.z),
    )
}

/// An upper bound of the distance from any point `x` of the cell to the nearest of `near`, points
/// of the old boundary.
///
/// With `p` the cell's middle, `r` how far its points lie from it and `g_i = p - q_i`,
/// `|x - q_i|^2 = |g_i|^2 + 2 (x - p) . g_i + |x - p|^2`, so for any weights `w_i >= 0` of sum 1
/// the least of them is at most `sum w_i |g_i|^2 + 2 |(x - p) . G| + r^2`, `G = sum w_i g_i`. By
/// Taylor's formula `(x - p) . G` is `(S_u . G) du + (S_v . G) dv` and half the second partials'
/// part, so between two walls, where `G` can be 0, the bound is second order in the cell's size.
fn bound_over(
    surface: &Surface,
    (uv, m): (Extent2d, Point2),
    (p, r): (Point3, f64),
    near: &[Point3],
) -> f64 {
    let Some(jet) = surface.jet_over(uv) else {
        return f64::INFINITY;
    };
    let (su, sv) = partials(surface, m);
    let mag = |v: &Vec3<Ivl>| scx_num::interval::norm3_upper([v.x.mag(), v.y.mag(), v.z.mag()]);
    let (hu, hv) = (
        (uv.max().x - m.x).max(m.x - uv.min().x),
        (uv.max().y - m.y).max(m.y - uv.min().y),
    );
    let bend = mag(&jet.suu) * hu * hu + 2.0 * mag(&jet.suv) * hu * hv + mag(&jet.svv) * hv * hv;
    let gaps: Vec<(f64, Vec3)> = near
        .iter()
        .map(|q| {
            let g = p - *q;
            (g.dot(g), g)
        })
        .collect();
    let (least, _) = balanced(&gaps, |g| {
        2.0 * (g.dot(su).abs() * hu + g.dot(sv).abs() * hv) + g.length() * bend
    });
    // The rounding of a few sums and products of coordinates this large, far below the tolerance
    // the reach is read to.
    let big = p.x.abs().max(p.y.abs()).max(p.z.abs()) + r;
    (least + r * r).sqrt() * (1.0 + 1e-12) + 1e-14 * big
}

/// Weights of sum 1 on `parts` that make `sum w_i c_i + extra(sum w_i g_i)` small (`extra` convex
/// and even), with that value and the sum of the `g_i`: from the part least alone, steps toward
/// the part that lowers it most, each as far as it falls. Any weights serve its callers, so how
/// near the least it comes only costs cells.
fn balanced(parts: &[(f64, Vec3)], extra: impl Fn(Vec3) -> f64) -> (f64, Vec3) {
    let value = |(c, g): (f64, Vec3)| c + extra(g);
    let mut at = (f64::INFINITY, Vec3::ZERO);
    let mut best = f64::INFINITY;
    for &q in parts {
        let v = value(q);
        if v < best {
            (at, best) = (q, v);
        }
    }
    let mix = |a: (f64, Vec3), b: (f64, Vec3), t: f64| {
        (a.0 * (1.0 - t) + b.0 * t, a.1 * (1.0 - t) + b.1 * t)
    };
    for _ in 0..STEPS {
        // the part a short step toward which falls most
        let Some(&toward) = parts
            .iter()
            .min_by(|a, b| value(mix(at, **a, 1e-3)).total_cmp(&value(mix(at, **b, 1e-3))))
        else {
            break;
        };
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..STEPS {
            let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if value(mix(at, toward, a)) <= value(mix(at, toward, b)) {
                hi = b;
            } else {
                lo = a;
            }
        }
        let next = mix(at, toward, 0.5 * (lo + hi));
        let v = value(next);
        if v >= best {
            break;
        }
        (at, best) = (next, v);
    }
    (best, at.1)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;

    use super::*;
    use crate::delete::{Distances, planning};

    /// Reads with `limit` units, over the top of a cube of 10.
    fn over_a_top<R>(limit: u64, read: impl FnOnce(&mut Work<'_, '_>, FaceId) -> R) -> R {
        let doc = Document::default();
        let size = [10.0; 3].map(Length::from_mm);
        let body = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let top = body
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z > 9.0))
            .unwrap()
            .id();
        let res = doc.resolution();
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        let tol = res.xsect().mm();
        let mut work = planning(&body, (res, tol), &mut budget, &stop, Distances::Automatic);
        read(&mut work, top)
    }

    /// Whether a cell in the middle of face `top` is read as gained, the face being its own old one.
    fn read_middle(work: &mut Work<'_, '_>, top: FaceId) -> Result<bool, LocalError> {
        let face = work.body.face(top).unwrap();
        let (from, filled) = (BTreeSet::from([top]), BTreeSet::new());
        let old = face_curves(work.body, top).unwrap();
        let against = Against {
            image: top,
            surface: face.surface(),
            from: &from,
            filled: &filled,
            old: &old,
            outline: outline(work.body, &from, &filled).unwrap(),
            cap: 0.1,
        };
        let m = face.uv_box().unwrap().mid();
        let uv = Extent2d::from_bounds(m.x - 0.1, m.y - 0.1, m.x + 0.1, m.y + 0.1).unwrap();
        cell(work, &against, uv, |_| true).map(|c| c.is_some())
    }

    fn ran_out<T>(out: &Result<T, LocalError>, limit: u64) -> bool {
        matches!(
            out,
            Err(LocalError::Defect(LocalDefect::Curve(CurveError::Exhausted(x)))) if x.limit == limit
        )
    }

    /// A query that runs out inside a cell is the caller's budget run out: neither a cell in the
    /// old face, which it is, nor one gained.
    #[test]
    fn a_query_that_runs_out_is_never_a_cell_read() {
        let read = |limit| over_a_top(limit, read_middle);
        assert!(matches!(read(u64::MAX), Ok(false)));
        assert!(ran_out(&read(0), 0));
    }

    /// A stop set while a cell is read ends the search there, in its query and in the halving of the
    /// boundary, with budget left.
    #[test]
    fn a_stop_set_in_the_search_ends_it() {
        over_a_top(u64::MAX, |work, top| {
            let old = face_curves(work.body, top).unwrap();
            let near = Extent3d::from_bounds(-1.0, -1.0, 9.0, 1.0, 1.0, 11.0).unwrap();
            assert!(matches!(meets(work, &old, &near, 1e-3), Ok(true)));
            let spent = work.budget.used();
            work.stop.set();
            let out = meets(work, &old, &near, 1e-3);
            assert!(matches!(out, Err(LocalError::Stopped)));
            assert_eq!(work.budget.used(), spent);
            assert!(matches!(read_middle(work, top), Err(LocalError::Stopped)));
        });
    }

    /// Row PF7052: a neighbour that grew and is held only by the face its piece was merged into
    /// (its own id removed) is held to its reach all the same. The top of a cube of 10, run on
    /// to `x = 30`, stands 20 past its old boundary: refused at a reach of 5, with one of 20.
    #[test]
    fn growth_in_a_face_that_took_the_neighbour_in_is_held_to_its_reach() {
        over_a_top(u64::MAX, |work, top| {
            let doc = Document::default();
            let size = [30.0, 10.0, 10.0].map(Length::from_mm);
            let made = scx_make::block(&Frame::WORLD, size, &mut PlainCx::new().cx(&doc)).unwrap();
            let mut changes = Changes::default();
            changes.faces.removed.push(top);
            changes.faces.merged.push(scx_brep::Merge {
                survivor: made.faces.top,
                absorbed: Vec::new(),
                taken: vec![scx_brep::Origin::Face(top)],
            });
            let held = Measured {
                available: Length::from_mm(5.0),
                need: None,
            };
            let kept = Kept::from([(Vec::new(), BTreeMap::from([(top, held)]))]);
            let out = held_to(
                work,
                &kept,
                &BTreeSet::new(),
                &BTreeSet::new(),
                (&made.body, &changes),
            );
            let Err(LocalError::Refused(crate::error::LocalRefusal::Delete(
                DeleteRefusal::InsufficientReach { supports, .. },
            ))) = out
            else {
                panic!("{out:?}")
            };
            let [s] = supports.as_slice() else {
                panic!("{supports:?}")
            };
            assert_eq!(s.face, top);
            assert!((s.sufficient.mm() - 20.0).abs() < 1e-3, "{s:?}");
        });
    }

    /// Halving a stretch of the boundary down is work, and stops when it runs out.
    #[test]
    fn halving_the_boundary_draws_on_the_budget() {
        let read = |limit| {
            over_a_top(limit, |work, top| {
                let old = face_curves(work.body, top).unwrap();
                let near = Extent3d::from_bounds(-1.0, -1.0, 9.0, 1.0, 1.0, 11.0).unwrap();
                meets(work, &old, &near, 1e-3)
            })
        };
        assert!(matches!(read(u64::MAX), Ok(true)));
        assert!(ran_out(&read(3), 3));
    }
}
