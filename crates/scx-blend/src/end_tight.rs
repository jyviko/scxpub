// Written for solidcorex. Apache-2.0.
//! The two proofs that let an end face cut a round where a rail crosses onto it (rows
//! `PF6408`, `PF6355`, `plan::ends_on_end_faces`): the face crossed onto curves tighter than
//! the ball at the crossing, and the crossing lies past the End's plane. Each is shown over
//! everywhere the exact crossing may be, in outward intervals, the same in every proof mode;
//! what is not shown is answered `false`, and the end is left as it was without the rule.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceSide, VertexId};
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_surface::patch::Jet;
use std::sync::Arc;

use crate::trace::FOCAL;
use crate::{Bend, Leave, Run};

/// The most cells of the face looked at. The cube corners' and the pocket's crossings
/// (`tests/law_on_round.rs`) are settled in a few tens.
const CELLS: usize = 512;

/// A cell is asked for a witness once its box is this part of the ball's radius: over a
/// larger one the face's own turn hides its curvature.
const CELL: f64 = 0.125;

fn lifted(p: Vec3) -> Vec3<Ivl> {
    p.map(Ivl::from)
}

/// An upper bound on the length of any vector `v` holds.
fn longest(v: Vec3<Ivl>) -> f64 {
    (v.x.square() + v.y.square() + v.z.square()).sqrt().hi
}

/// How far from [`Leave::point`] the crossing's place on the face crossed onto may stand. A
/// smooth seam's crossing is certified against the edge's fence or an iso line of the rail's
/// own face, which says nothing of the face across, so each step to that face's trim is paid:
/// - to the edge's curve, or the end vertex the rail leaves through: the crossing's `bound` and
///   the edge's accuracy, as [`Leave`] admits a crossing (its `offer`);
/// - from that vertex to the curve's end: the vertex's accuracy;
/// - from the curve to its image on the face across: the edge's accuracy or that face's own
///   record of its pcurves, the larger.
fn reach(body: &Brep, l: &Leave) -> Option<f64> {
    let zone = body.resolution().zone().mm();
    let to_edge = crate::chain::accuracy(body, body.edge(l.edge())?);
    let across = body
        .face(l.onto())?
        .accuracy()
        .map_or(to_edge, |a| a.length().mm().max(to_edge));
    let end = match l.vertex() {
        Some(v) => body
            .vertex(v)?
            .accuracy()
            .map_or(zone, |r| r.acc.length().mm().max(zone)),
        None => 0.0,
    };
    Some(whole_reach(l.bound(), to_edge, end, across))
}

/// The steps of [`reach`] end to end, rounded up.
fn whole_reach(bound: f64, to_edge: f64, end: f64, across: f64) -> f64 {
    round_up(round_up(round_up(bound + to_edge) + end) + across)
}

/// Whether the run's sections are its balls' own: a circle section, which only a size with
/// one ball touching both supports takes ([`scx_surface::blend::Blend::new`]). A chamfer's or a
/// conic's feet are no ball's, and no radius says whether a face is too tight for them.
pub(crate) fn rolls_a_ball(run: &Run) -> bool {
    run.blend().section() == Section::Circle
}

/// Whether the face the crossing `l` of a rail of `run` is onto is shown to curve tighter
/// there than the ball, on the ball's side, by more than [`FOCAL`] ([`tighter_near`]).
pub(crate) fn tighter_than_ball(
    body: &Brep,
    run: &Run,
    l: &Leave,
    bend: Option<&Bend>,
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    let (Some(face), Some(&bend), Some(reach)) = (body.face(l.onto()), bend, reach(body, l)) else {
        return Ok(false);
    };
    let Some(least) = least_radius(run, l, budget)? else {
        return Ok(false);
    };
    let Some(region) = face.uv_enclosure() else {
        return Ok(false);
    };
    // the ball is on the inner side of a convex edge's faces, the outer side of a concave one's
    let outward = !face.shell(FaceSide::Front).region().is_solid();
    let along = outward == (bend == Bend::Concave);
    tighter_near(
        face.surface(),
        region,
        (l.point(), reach),
        (least, along),
        budget,
    )
}

/// A lower bound on the ball's radius at the exact crossing `l`: from its centre, enclosed
/// over the crossing's stretch of the spine, to the crossing. `None` where the stations are
/// not proved one branch there.
fn least_radius(run: &Run, l: &Leave, budget: &mut Budget) -> Result<Option<f64>, Exhausted> {
    let blend = run.blend();
    let [s0, s1] = blend.supports();
    let [a, b] = l.t();
    // a stretch of one value is widened: the enclosure is over a stretch
    let (a, b) = if a < b {
        (a, b)
    } else {
        (a.next_down(), b.next_up())
    };
    budget.charge(3)?;
    let at = |t: f64| {
        blend
            .station_from(t, [s0.rail().point(t), s1.rail().point(t)])
            .ok()
    };
    let (Some(lo), Some(mid), Some(hi)) = (at(a), at(0.5 * (a + b)), at(b)) else {
        return Ok(None);
    };
    let Some(centre) = blend.centre_over([a, b], &mid, [&lo, &hi]) else {
        return Ok(None);
    };
    let off = centre - lifted(l.point() - Point3::ORIGIN);
    let away = (off.x.square() + off.y.square() + off.z.square()).sqrt();
    let least = (away - Ivl::from(l.bound())).lo;
    Ok((least > 0.0).then_some(least))
}

/// Whether `surface` is shown, wherever a point of it over `region` is within `reach` of `p`, to have a tangent direction in which it curves toward the side
/// `S_u x S_v` points to (`along`; else the other) by more than `(1 + FOCAL) / radius`.
///
/// `region` is cut into cells; one whose box stays farther than `reach` from `p` holds no
/// such point, and every other must show its witness ([`curves_tighter`]). So nothing hangs on
/// which foot an inversion of `p` found, nor on which side of a knot line it stands.
fn tighter_near(
    surface: &Surface,
    region: Extent2d,
    (p, reach): (Point3, f64),
    (radius, along): (f64, bool),
    budget: &mut Budget,
) -> Result<bool, Exhausted> {
    // a blend's face is its net, exactly
    let net = match surface {
        Surface::Procedural(q) => q.exact_shared_net().map(|n| Surface::Nurbs(Arc::clone(n))),
        _ => None,
    };
    let surface = net.as_ref().unwrap_or(surface);
    let mut cells = vec![region];
    let mut shown = false;
    for _ in 0..CELLS {
        let Some(cell) = cells.pop() else {
            return Ok(shown);
        };
        budget.charge(1)?;
        let Some(b) = surface.box_over(cell) else {
            return Ok(false);
        };
        let side = b.size();
        if round_up(reach) < b.min_distance_to_point(p) * (1.0 - 1e-12) {
            continue;
        }
        if side.x.max(side.y).max(side.z) <= CELL * radius
            && surface
                .swept_jet_over(cell)
                .is_some_and(|j| curves_tighter(&j, radius, along))
        {
            shown = true;
            continue;
        }
        let Some(halves) = halved(surface, cell) else {
            return Ok(false);
        };
        cells.extend(halves);
    }
    Ok(false)
}

/// `cell` cut across its longer side on the surface; `None` where it cannot be cut further.
fn halved(surface: &Surface, cell: Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, m, hi) = (cell.min(), cell.mid(), cell.max());
    let jet = surface.jet::<1>(m, [Approach::Above; 2]);
    let u = jet.get(1, 0)?.length() * cell.x_length();
    let v = jet.get(0, 1)?.length() * cell.y_length();
    if u >= v {
        (lo.x < m.x && m.x < hi.x).then_some(())?;
        Some([
            Extent2d::from_corners(lo, Point2::new(m.x, hi.y))?,
            Extent2d::from_corners(Point2::new(m.x, lo.y), hi)?,
        ])
    } else {
        (lo.y < m.y && m.y < hi.y).then_some(())?;
        Some([
            Extent2d::from_corners(lo, Point2::new(hi.x, m.y))?,
            Extent2d::from_corners(Point2::new(lo.x, m.y), hi)?,
        ])
    }
}

/// Whether one direction `(a, b)` of the parameters has, for every jet `j` holds,
/// `II(a, b) radius > (1 + FOCAL) I(a, b)`: with `T = a S_u + b S_v` and `n = S_u x S_v`,
/// turned to the ball's side,
///
/// `(a^2 S_uu + 2 a b S_uv + b^2 S_vv) . n radius > (1 + FOCAL) |T|^2 |n|`.
///
/// The right side is not negative, so where it holds the surface is regular and curves tighter
/// than the ball in the direction `T`. Any direction will do for a proof; the one tried is
/// the principal one at the box's middle. The first form is `T`'s own length, never
/// `E G - F^2`, which a long shear of the parameters rounds away.
fn curves_tighter(j: &Jet, radius: f64, along: bool) -> bool {
    let Some([a, b]) = tightest(j, along) else {
        return false;
    };
    let (a, b) = (Ivl::from(a), Ivl::from(b));
    let t = j.su * a + j.sv * b;
    let bent = j.suu * a.square() + j.suv * (a * b * Ivl::from(2.0)) + j.svv * b.square();
    let n = j.normal();
    let toward = bent.dot(n) * Ivl::from(if along { 1.0 } else { -1.0 });
    let first = longest(t);
    let need = Ivl::from(first).square() * Ivl::from(longest(n)) * (Ivl::from(1.0) + FOCAL.into());
    (toward * Ivl::from(radius)).lo > need.hi
}

/// The direction of the parameters, of unit length on the surface, in which the jet at the
/// middle of `j` curves most toward the side `along` names: read in a frame square on the
/// surface, in `f64`; it proves nothing.
fn tightest(j: &Jet, along: bool) -> Option<[f64; 2]> {
    let mid = |v: Vec3<Ivl>| v.map(Ivl::mid);
    let (su, sv) = (mid(j.su), mid(j.sv));
    let n = su.cross(sv).normalized()?.as_vec();
    let n = if along { n } else { -n };
    let (long, e1) = su.length_and_unit()?;
    let e1 = e1.as_vec();
    let lean = sv.dot(e1);
    let (wide, _) = (sv - e1 * lean).length_and_unit()?;
    // e1 and the unit square to it, each in the parameters
    let p = [1.0 / long, 0.0];
    let q = [-lean / (long * wide), 1.0 / wide];
    let (uu, uv, vv) = (mid(j.suu).dot(n), mid(j.suv).dot(n), mid(j.svv).dot(n));
    let form = |[a, b]: [f64; 2], [c, d]: [f64; 2]| uu * a * c + uv * (a * d + b * c) + vv * b * d;
    let (h11, h12, h22) = (form(p, p), form(p, q), form(q, q));
    let half = 0.5 * (h11 - h22);
    let root = (half * half + h12 * h12).sqrt();
    // the larger root's vector, from the row that does not cancel
    let (x, y) = if half >= 0.0 {
        (half + root, h12)
    } else {
        (h12, root - half)
    };
    let l = (x * x + y * y).sqrt();
    // every direction the same: any
    let (x, y) = if l > 0.0 { (x / l, y / l) } else { (1.0, 0.0) };
    let [[p0, p1], [q0, q1]] = [p, q];
    let d = [x * p0 + y * q0, x * p1 + y * q1];
    d.iter().all(|c| c.is_finite()).then_some(d)
}

/// Whether the crossing `l` of a rail of the run on `e` is shown to lie past the End's plane
/// at `v`, square to `e` there, by more than the approximation tolerance.
pub(crate) fn past_end_plane(body: &Brep, e: EdgeId, v: VertexId, l: &Leave) -> bool {
    let (Some(edge), Some(vertex)) = (body.edge(e), body.vertex(v)) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return false;
    };
    // the edge leaving `v` points back along the run
    let (t, side, back) = if edge.start().id() == v {
        (interval.min(), Approach::Above, 1.0)
    } else if edge.end().id() == v {
        (interval.max(), Approach::Below, -1.0)
    } else {
        return false;
    };
    let [d] = curve.jet_over::<Ivl, 1>(Ivl::from(t), side).d;
    let zone = body.resolution().zone().mm();
    let vertex_within = vertex
        .accuracy()
        .map_or(zone, |r| r.acc.length().mm().max(zone));
    past_plane(
        (l.point(), l.bound()),
        (vertex.point(), vertex_within),
        d * Ivl::from(back),
        body.resolution().approx().mm(),
    )
}

/// Whether every point within `p`'s bound lies past the plane through every point within
/// `v`'s bound, square to any direction `into` holds, by more than `tol` (`into` points to the
/// side before the plane, of any length).
fn past_plane(
    (p, p_within): (Point3, f64),
    (v, v_within): (Point3, f64),
    into: Vec3<Ivl>,
    tol: f64,
) -> bool {
    let off = lifted(p - Point3::ORIGIN) - lifted(v - Point3::ORIGIN);
    let slack = Ivl::from(p_within) + Ivl::from(v_within) + Ivl::from(tol);
    // over the direction's length, which is positive where this holds
    (off.dot(into) + slack * Ivl::from(longest(into))).hi < 0.0
}

#[cfg(test)]
mod tests;
