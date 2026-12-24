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
//! - have one nearest pair of points there ([`nearest`]), the stretch's ends on opposite sides
//!   ([`crosses`]). Two skew edges can cross once as seen along the direction square to both and
//!   still have two nearest places, with a local maximum between them: those are not one place;
//! - and no other place lies in the ball the vertex then states ([`OneCrossing`]).
//!
//! The place is that nearest pair. Everything else is refused as before (docs/09 section 2).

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
    let Some([ta, tb]) = nearest((ca, ra), (cb, rb)) else {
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
        .fold(pa.distance(at).max(pb.distance(at)), f64::max);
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

/// The parameters where two curves are nearest each other over the given ranges, where they are
/// proved to have one nearest pair there, inside; `None` where that is not proved.
///
/// Half the squared separation, `F(s, t) = |a(s) - b(t)|^2 / 2`, is strictly convex over the whole
/// rectangle: its second derivatives, curvature terms included, are enclosed over it. So it has at
/// most one minimum there, and [`minimum_within`] brackets one about [`approach`]'s place. A curve
/// with a knot inside its range is not proved: its second derivative may jump there.
fn nearest(
    (a, (a0, a1)): (&Curve, (f64, f64)),
    (b, (b0, b1)): (&Curve, (f64, f64)),
) -> Option<[f64; 2]> {
    let knot_in = |c: &Curve, lo: f64, hi: f64| matches!(c, Curve::Nurbs(n) if n.knots().iter().any(|&k| lo < k && k < hi));
    if !(a0 < a1 && b0 < b1) || knot_in(a, a0, a1) || knot_in(b, b0, b1) {
        return None;
    }
    // The points and first derivatives by the control hull, tighter than the second's jet.
    let over = |c: &Curve, lo: f64, hi: f64| {
        let first = c.enclose_jet_over(lo, hi);
        let bend = c.jet_over::<Ivl, 2>(Ivl::new(lo, hi), Approach::Above).d[1];
        (first.point, first.d[0], bend)
    };
    let ((pa, u, uu), (pb, v, vv)) = (over(a, a0, a1), over(b, b0, b1));
    let d = pa - pb;
    let (ss, tt, st) = (u.dot(u) + d.dot(uu), v.dot(v) - d.dot(vv), u.dot(v));
    if ss.lo.is_nan() || ss.lo <= 0.0 || tt.lo.is_nan() || tt.lo <= 0.0 {
        return None;
    }
    let det = ss * tt - st * st;
    if det.lo.is_nan() || det.lo <= 0.0 {
        return None;
    }
    let at = approach((a, (a0, a1)), (b, (b0, b1)))?;
    minimum_within((a, (a0, a1)), (b, (b0, b1)), at).then_some(at)
}

/// Whether half the squared separation of the two curves is proved to grow outward on every side of
/// a box about `[s, t]` inside the ranges, as long on one curve as on the other: a minimum
/// lies in the box.
fn minimum_within(
    (a, (a0, a1)): (&Curve, (f64, f64)),
    (b, (b0, b1)): (&Curve, (f64, f64)),
    [s, t]: [f64; 2],
) -> bool {
    let speed = |c: &Curve, x: f64| c.jet::<1>(x, Approach::Above).d[0].length();
    let (sa, sb) = (speed(a, s), speed(b, t));
    let half = 0.5 * (sa * (s - a0).min(a1 - s)).min(sb * (t - b0).min(b1 - t));
    let (hs, ht) = (half / sa, half / sb);
    if hs.is_nan() || hs <= 0.0 || ht.is_nan() || ht <= 0.0 {
        return false;
    }
    // On the side `x = at +- h` of the box: `(p(x) - q(y)) . p'(x)`, `q` by its mean value from the
    // middle, for every `y` of the other curve's side.
    let outward = |p: &Curve, (at, h): (f64, f64), q: &Curve, (mid, w): (f64, f64)| {
        let along = q.enclose_jet_over(mid - w, mid + w).d[0];
        let from = q.point_over(Ivl::from(mid));
        let off = Ivl::new(mid - w, mid + w) - Ivl::from(mid);
        [-1.0, 1.0].into_iter().all(|way| {
            let x = p.jet_over::<Ivl, 1>(Ivl::from(at + way * h), Approach::Above);
            let grows = (x.point - from).dot(x.d[0]) - along.dot(x.d[0]) * off;
            (grows * Ivl::from(way)).lo > 0.0
        })
    };
    outward(a, (s, hs), b, (t, ht)) && outward(b, (t, ht), a, (s, hs))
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

/// The place [`nearest`] proves: Newton's steps on the squared separation from the ranges' middles,
/// kept inside them. `None` where a step meets no convex place.
fn approach(
    (a, (a0, a1)): (&Curve, (f64, f64)),
    (b, (b0, b1)): (&Curve, (f64, f64)),
) -> Option<[f64; 2]> {
    let (mut s, mut t) = (0.5 * (a0 + a1), 0.5 * (b0 + b1));
    for _ in 0..STEPS {
        let (ja, jb) = (
            a.jet::<2>(s, Approach::Above),
            b.jet::<2>(t, Approach::Above),
        );
        let (d, [u, uu], [v, vv]) = (ja.point - jb.point, ja.d, jb.d);
        let (ss, tt, st) = (u.dot(u) + d.dot(uu), v.dot(v) - d.dot(vv), u.dot(v));
        let det = ss * tt - st * st;
        if det.is_nan() || det <= 0.0 {
            return None;
        }
        let (gs, gt) = (d.dot(u), -d.dot(v));
        s = (s - (gs * tt + gt * st) / det).clamp(a0, a1);
        t = (t - (gt * ss + gs * st) / det).clamp(b0, b1);
    }
    Some([s, t])
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]
mod tests {
    use scx_curve::Curve;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{crosses, nearest};

    /// One reach, in mm.
    const REACH: f64 = 1e-5;

    /// The degree 2 curve through `points`, in reaches, on `knots`.
    fn quadratic(knots: Vec<f64>, points: &[[f64; 3]]) -> Curve {
        let points = points.iter().map(|p| p.map(|x| x * REACH)).collect();
        let knots = KnotVector::new(2, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
    }

    /// The line along `x`, a parameter one reach.
    fn straight() -> Curve {
        quadratic(
            vec![-2.0, -2.0, -2.0, 2.0, 2.0, 2.0],
            &[[-2.0, 0.0, 0.0], [0.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
        )
    }

    /// The 1268P review's pair, in reaches: the line `(s, 0, 0)` and `(t, t / 8, h(t))`, which cross
    /// once in projection and stand `h` apart there, `5/8 - t^2 / 16`, with a nearest place to each
    /// side of it. First its spline, straight past `t = 1/4` either way, then the one parabola,
    /// with no knot. The middle is a local maximum of the distance.
    #[test]
    fn two_nearest_places_are_not_one_crossing() {
        let q = 0.25;
        let far = |t: f64| 161.0 / 256.0 - t / 32.0;
        let spline = quadratic(
            vec![-4.0, -4.0, -4.0, -q, q, 4.0, 4.0, 4.0],
            &[
                [-4.0, -0.5, far(4.0)],
                [-2.125, -2.125 / 8.0, far(2.125)],
                [0.0, 0.0, far(0.0)],
                [2.125, 2.125 / 8.0, far(2.125)],
                [4.0, 0.5, far(4.0)],
            ],
        );
        let parabola = quadratic(
            vec![-2.0, -2.0, -2.0, 2.0, 2.0, 2.0],
            &[[-2.0, -0.25, 0.375], [0.0, 0.0, 0.875], [2.0, 0.25, 0.375]],
        );
        let line = straight();
        let ends = (-23.0 / 16.0, 23.0 / 16.0);
        // Neither the ends' sides nor the projected crossing tells the spline's two places apart.
        assert!(crosses((&line, ends), (&spline, ends), 0.0));
        for (curve, beside) in [(&spline, far(1.0)), (&parabola, 0.5625)] {
            let p = curve.point(1.0);
            let want = Point3::new(REACH, 0.125 * REACH, beside * REACH);
            assert!(p.distance(want) < 1e-17, "{p:?}");
            assert!((curve.point(0.0).z / REACH - 0.625).abs() < 1e-12);
            assert_eq!(nearest((&line, ends), (curve, ends)), None);
            assert_eq!(nearest((curve, ends), (&line, ends)), None);
        }
    }

    /// The same line and a parabola that bends away from it, `5/8 + t^2 / 16`: one nearest pair, at
    /// the crossing.
    #[test]
    fn one_nearest_place_of_a_skew_pair_is_found() {
        let parabola = quadratic(
            vec![-2.0, -2.0, -2.0, 2.0, 2.0, 2.0],
            &[[-2.0, -0.25, 0.875], [0.0, 0.0, 0.375], [2.0, 0.25, 0.875]],
        );
        let line = straight();
        let ends = (-23.0 / 16.0, 21.0 / 16.0);
        for [s, t] in [
            nearest((&line, ends), (&parabola, ends)).unwrap(),
            nearest((&parabola, ends), (&line, ends)).unwrap(),
        ] {
            assert!(s.abs() < 1e-9 && t.abs() < 1e-9, "{s} {t}");
        }
    }
}
