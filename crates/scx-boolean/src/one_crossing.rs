// Written for solidcorex. Apache-2.0.
//! One crossing of two edges, found from several sides (PF8437).
//!
//! Two edges that cross with a gap between them, under the reach, are within the reach of each
//! other over a stretch: `sqrt(reach^2 - gap^2) / sin(angle)` to each side of their closest
//! approach. Each of the four faces beside them crosses the other operand's edge somewhere
//! inside that stretch, and each such crossing is named edge against edge, at its own place. The
//! places can stand farther apart than the reach, and still the edges cross once. Two torus slits'
//! chamfer rails, `3e-6` apart at `0.24` radians, give four contacts over `2.1e-5`; at `6e-6` apart
//! four over `7.1e-5`.
//!
//! The merge refuses such a group where its places spread past twice the reach. There, contacts that
//! all name the same two edges are one crossing where the edges
//!
//! - stay within the reach of each other over the whole stretch between the contacts, on either
//!   edge, shown by an enclosure ([`piece_near`]), never at stations;
//! - cross exactly once there: they never run parallel ([`never_parallel`]) and the stretch's ends
//!   stand on opposite sides ([`crosses`]);
//! - and no other place lies in the ball the vertex then states ([`OneCrossing`]).
//!
//! The crossing's place is the edges' closest approach. Everything else is refused as before.

use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;

use crate::contact::{Contact, Member, On};
use crate::error::BooleanError;
use crate::geom::{Operands, Side};
use crate::points::{as_vertex, curve_error, piece_near};

/// A group of contacts that is one crossing of the same two edges.
#[derive(Debug, Clone)]
pub(crate) struct OneCrossing {
    /// The edges' closest approach: `a`'s member, then `b`'s.
    pub(crate) members: [Member; 2],
    /// The middle of the two members' points.
    pub(crate) at: Point3,
    /// The farthest a contact's member stands from `at`, in mm: what the vertex states.
    pub(crate) off: f64,
}

/// Newton steps of [`approach`]. They only place the point: what the crossing states is
/// measured from wherever they end.
const STEPS: usize = 8;

/// The one crossing the contacts `group` are, `None` where that is not shown (module docs).
///
/// perf: asked only of a group whose places spread past the merge's cap, which is refused without
/// it. Two pieces' feet per neighbouring pair of contacts, halved as [`piece_near`] needs, and a
/// pass over the other contacts and the operands' vertices.
///
/// # Errors
///
/// Those of the feet on the edges, and [`BooleanError::Cancelled`].
pub(crate) fn one_crossing(
    ops: Operands<'_>,
    group: &[usize],
    contacts: &[Contact],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<OneCrossing>, BooleanError> {
    let mut pair = None;
    // Each contact's parameter on `a`'s edge and on `b`'s, and its reach.
    let mut hits: Vec<([f64; 2], f64)> = Vec::with_capacity(group.len());
    for c in group.iter().filter_map(|&i| contacts.get(i)) {
        let [On::Edge { edge: a, t: ta }, On::Edge { edge: b, t: tb }] = c.members.map(|m| m.on)
        else {
            return Ok(None);
        };
        if c.tangent
            || c.off_end.is_some()
            || *pair.get_or_insert((a, b)) != (a, b)
            || Side::BOTH
                .into_iter()
                .any(|s| as_vertex(ops, s, c).is_some())
        {
            return Ok(None);
        }
        hits.push(([ta, tb], c.reach));
    }
    let Some((a, b)) = pair else {
        return Ok(None);
    };
    let (Some(ca), Some(cb)) = (curve_of(ops.a, a), curve_of(ops.b, b)) else {
        return Ok(None);
    };
    let range = |k: usize| {
        let ts = hits.iter().filter_map(move |h| h.0.get(k).copied());
        ts.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| {
            (lo.min(t), hi.max(t))
        })
    };
    let (ra, rb) = (range(0), range(1));
    if !never_parallel((ca, ra), (cb, rb)) {
        return Ok(None);
    }
    let Some([ta, tb]) = approach((ca, ra), (cb, rb)) else {
        return Ok(None);
    };
    if !crosses((ca, ra), (cb, rb), tb) || !crosses((cb, rb), (ca, ra), ta) {
        return Ok(None);
    }
    hits.sort_by(|p, q| p.0[0].total_cmp(&q.0[0]));
    let (on_a, on_b) = ((a, Side::A, ca), (b, Side::B, cb));
    for pair in hits.windows(2) {
        let [(p, rp), (q, rq)] = *pair else { continue };
        let reach = rp.max(rq);
        let (sa, sb) = ((p[0], q[0]), (p[1], q[1]));
        if !stays_near(on_a, sa, on_b, sb, reach, budget, stop)?
            || !stays_near(on_b, sb, on_a, sa, reach, budget, stop)?
        {
            return Ok(None);
        }
    }
    let (pa, pb) = (ca.point(ta), cb.point(tb));
    let at = pa + (pb - pa) * 0.5;
    let off = group
        .iter()
        .filter_map(|&i| contacts.get(i))
        .flat_map(|c| c.members)
        .map(|m| m.point.distance(at))
        .fold(pa.distance(at), f64::max);
    // The vertex's ball, as every reader of a merged point's gap takes it.
    let ball = off + hits.iter().map(|h| h.1).fold(0.0, f64::max);
    let other = |p: Point3| p.distance(at) <= ball;
    let holds_another = contacts.iter().enumerate().any(|(i, c)| {
        !group.contains(&i) && (other(c.mid()) || c.members.iter().any(|m| other(m.point)))
    }) || [ops.a, ops.b]
        .into_iter()
        .any(|body| body.vertices().any(|v| other(v.point())));
    if holds_another || off > ops.capture() {
        return Ok(None);
    }
    let member = |edge, t, point| Member {
        on: On::Edge { edge, t },
        point,
    };
    Ok(Some(OneCrossing {
        members: [member(a, ta, pa), member(b, tb, pb)],
        at,
        off,
    }))
}

/// The curve of `body`'s edge `e`; `None` for a collapsed edge.
fn curve_of(body: &Brep, e: EdgeId) -> Option<&Curve> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, .. } => Some(curve),
        EdgeShape::Collapsed => None,
    }
}

/// An edge, its side and its curve.
type Of<'c> = (EdgeId, Side, &'c Curve);

/// Whether the piece of the first edge between its parameters `ts` is proved within `reach` of
/// the second edge's own piece between `us` ([`piece_near`]): a place where the second edge
/// comes back near the first elsewhere says nothing of this stretch.
fn stays_near(
    (e, side, curve): Of<'_>,
    ts: (f64, f64),
    (g, other, to): Of<'_>,
    us: (f64, f64),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let (lo, hi) = (us.0.min(us.1), us.0.max(us.1));
    let piece = Extent1d::new(lo, hi).filter(|_| lo < hi);
    // Every distance is to a point of the piece, so an upper bound.
    let near = |p: Point3, budget: &mut Budget| -> Result<f64, BooleanError> {
        let ends = [lo, hi].map(|t| to.point(t).distance(p));
        let ends = ends[0].min(ends[1]);
        let Some(piece) = piece else {
            return Ok(ends);
        };
        let inv = to
            .invert_within(p, Some(&piece), budget, stop)
            .map_err(|x| curve_error(x, g, other))?;
        Ok(if inv.is_inside() {
            inv.foot().distance.min(ends)
        } else {
            ends
        })
    };
    piece_near(curve, ts, reach, &near, budget).map_err(|x| x.into_boolean(e, side))
}

/// Whether the two curves are proved to run in different directions at every pair of parameters in
/// the given ranges, their derivatives enclosed over the whole of each. Two curves that cross
/// twice within the reach of each other (a line over a flat arc) run parallel somewhere between
/// the two crossings: those stay two places, however near the curves stay.
fn never_parallel(
    (a, (a0, a1)): (&Curve, (f64, f64)),
    (b, (b0, b1)): (&Curve, (f64, f64)),
) -> bool {
    if !(a0 < a1 && b0 < b1) {
        return false;
    }
    let (u, v) = (
        a.enclose_jet_over(a0, a1).d[0],
        b.enclose_jet_over(b0, b1).d[0],
    );
    let uv = u.dot(v);
    (u.dot(u) * v.dot(v) - uv * uv).lo > 0.0
}

/// Whether the ends of the first curve's range are proved to stand on opposite sides of the second,
/// seen along the direction square to both: the side of `p` is the sign of
/// `(p - b(t)) . (v x (u x v))`, `u` and `v` the two derivatives enclosed over their ranges.
fn crosses(
    (a, (a0, a1)): (&Curve, (f64, f64)),
    (b, (b0, b1)): (&Curve, (f64, f64)),
    t: f64,
) -> bool {
    let (u, v) = (
        a.enclose_jet_over(a0, a1).d[0],
        b.enclose_jet_over(b0, b1).d[0],
    );
    let across = v.cross(u.cross(v));
    let from = b.point_over(Ivl::from(t));
    let [p, q] = [a0, a1].map(|s| (a.point_over(Ivl::from(s)) - from).dot(across));
    (p.hi < 0.0 && q.lo > 0.0) || (p.lo > 0.0 && q.hi < 0.0)
}

/// The parameters where two curves are nearest each other, within the given ranges: Newton's
/// steps on the two tangent lines, from the ranges' middles. `None` where the curves run
/// parallel to rounding, so no one place is nearest.
fn approach(
    (a, (a0, a1)): (&Curve, (f64, f64)),
    (b, (b0, b1)): (&Curve, (f64, f64)),
) -> Option<[f64; 2]> {
    let (mut s, mut t) = (0.5 * (a0 + a1), 0.5 * (b0 + b1));
    for _ in 0..STEPS {
        let (ja, jb) = (
            a.jet::<1>(s, Approach::Above),
            b.jet::<1>(t, Approach::Above),
        );
        let (u, v, d) = (ja.d[0], jb.d[0], jb.point - ja.point);
        let (uu, vv, uv) = (u.dot(u), v.dot(v), u.dot(v));
        let det = uu * vv - uv * uv;
        if det.is_nan() || det <= f64::EPSILON * uu * vv {
            return None;
        }
        let (du, dv) = (d.dot(u), d.dot(v));
        s = (s + (du * vv - dv * uv) / det).clamp(a0, a1);
        t = (t + (du * uv - dv * uu) / det).clamp(b0, b1);
    }
    Some([s, t])
}
