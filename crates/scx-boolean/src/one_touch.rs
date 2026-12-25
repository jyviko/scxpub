// Written for solidcorex. Apache-2.0.
//! Two contacts that are one touch of the same two edges (PF8742).
//!
//! **The case.** Two edges that touch are met from both sides: each edge's tangent hit on a face
//! beside the other gives a contact. Where along the edges a touch stands is badly conditioned:
//! two edges a gap `e` apart whose curvatures differ by `k` stand within `e` of their nearest over
//! `sqrt(2 e / k)` either way. A bore's rim on a round, traced and fitted, came 3.3e-7 mm from the
//! arc of the prism it touches; the two hits stood 1.5e-5 mm apart, past the merge's reach, and made
//! two points with an edge between them. The next Boolean then read a wall 1.6e-11 mm thick along
//! that edge and refused the body.
//!
//! **The rule.** The two contacts give way to one, at a representative: the middle of the two places on
//! each curve. It stands for both only where all of this is shown, with either curve read over the
//! other's stretch as well (so the operands' order does not matter), and what is not shown stays two:
//!
//! - **A bounded move.** Each contact's point on each curve is within the contacts' reach of the
//!   representative's point on it, and the representative's two points are within it of each other: the
//!   merge would join either contact with it. However alike a longer stretch is, its two ends are two.
//! - **Nothing meets between them.** Take `u` along the edges, `w` across, in the direction their
//!   curvatures differ, and `v` square to both. As long as each edge goes on along `u`, the two at one
//!   place `x` along it differ by `h(x) = f(x) w + g(x) v`, and a function whose second derivative is at
//!   most `k` in size stays within `k L^2 / 8` of the straight run between its values at the two hits, `L`
//!   apart. `f` has one sign at both hits and is more than its `k L^2 / 8` there, so it keeps that sign.
//!   Two edges that cross at a hit have no gap there: two crossings stay two, however shallow the dip
//!   between them (two circles that overlap by a zone cross 0.015 mm apart, and the build needs both).
//!   Nor is there a crossing recorded between them.
//! - **They are near all the way.** `f` and `g` together stay within the reach over the whole stretch.
//! - **No second nearest place.** The squared distance of `a` at `x` and `b` at `y` is
//!   `F = (x - y)^2 + |h|^2`, `h` the difference of their heights. Where the edges bend away from each other
//!   (`h.h'' > 0`) `F` is shown strictly convex over the stretch: one nearest pair. Its second derivative
//!   along `(1 + d, 1)` is at least `2 (h.h'' - 2 m d + (1 - m) d^2)` with `m >= |h| |a''|`, so
//!   `h.h'' > m^2 / (1 - m)` does. Where they overlap, bending toward each other, `|h'|^2 + h.h'' < 0`
//!   at every pair: along `(1, 1)` `F` bends down, so no pair of the stretch, its two ends included, is a
//!   nearest one, and none is lost. Both contacts are then of the overlap's one deep stretch. The bore's
//!   rims are this case. Where neither is shown, two nearest places can stand there, and stay two.
//!
//! Two edges running along each other have no sign of `f''`, and keep both ends.
//!
//! **What it is a proof of.** The curves as they are held. An edge with a recorded accuracy stands for
//! a true curve within it, and that bounds no curvature: how often the true curves touch is not proved.
//! So a fitted edge is read as it is held only in the sampled arm of [`DecisionSite::OneTouchHeld`], whose mark
//! goes on the result; the operation that ran this one inside it takes the mark over even where the edge
//! is cut away. In the other modes the two contacts of a fitted edge stay two.

use scx_brep::{Edge, EdgeId};
use scx_curve::Curve;
use scx_num::cert::DecisionSite;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use crate::contact::{Contact, Member, On, Refusal, Sampling};
use crate::error::BooleanError;
use crate::geom::{Operands, Side, recorded};
use crate::one_crossing::curve_of;
use crate::points::as_vertex;
use crate::sampled;

/// A tangent contact of two edges away from their ends: the edges and its parameters on them.
fn touch(ops: Operands<'_>, c: &Contact) -> Option<([EdgeId; 2], [f64; 2])> {
    let [On::Edge { edge: a, t: ta }, On::Edge { edge: b, t: tb }] = c.members.map(|m| m.on) else {
        return None;
    };
    let inside = c.tangent
        && c.off_end.is_none()
        && Side::BOTH
            .into_iter()
            .all(|s| as_vertex(ops, s, c).is_none());
    inside.then_some(([a, b], [ta, tb]))
}

/// `contacts` with two places of one touch of two edges made one contact at their
/// representative (see the module), owing what either did. A contact stands for two at most.
pub(crate) fn without_twin_touches(
    ops: Operands<'_>,
    mut contacts: Vec<Contact>,
    sampling: &mut Sampling,
) -> Result<Vec<Contact>, BooleanError> {
    // perf: one pass over the contacts; the pairs are of tangent contacts of two edges only, and
    // the edges' curvatures are enclosed only where two of one pair of edges stand past the
    // merge's reach and within twice it.
    let touches: Vec<_> = contacts
        .iter()
        .enumerate()
        .filter_map(|(i, c)| touch(ops, c).map(|(edges, at)| (i, edges, at)))
        .collect();
    if touches.len() < 2 {
        return Ok(contacts);
    }
    // Whether either edge is held as a fitted curve.
    let fitted = |edges: &[EdgeId; 2]| {
        Side::BOTH.into_iter().zip(edges).any(|(s, &e)| {
            ops.of(s)
                .edge(e)
                .and_then(|x| recorded(x.accuracy()))
                .is_some_and(|a| a.length().mm() > 0.0)
        })
    };
    // The faces about both edges, which a later proof of the touch asks again.
    let faces = |edges: &[EdgeId; 2]| {
        let of = |(s, &e): (Side, &EdgeId)| {
            let fins = ops.of(s).edge(e).into_iter().flat_map(Edge::fins);
            fins.map(move |fin| (s, fin.face)).collect::<Vec<_>>()
        };
        Side::BOTH.into_iter().zip(edges).flat_map(of).collect()
    };
    // Whether a contact of the two edges that is no touch stands between two places on either.
    let between = |edges: [EdgeId; 2], [p, q]: [[f64; 2]; 2]| {
        contacts.iter().any(|c| {
            let [On::Edge { edge: a, t: ta }, On::Edge { edge: b, t: tb }] =
                c.members.map(|m| m.on)
            else {
                return false;
            };
            let in_it = |t: f64, s: f64, e: f64| s.min(e) < t && t < s.max(e);
            [a, b] == edges
                && touch(ops, c).is_none()
                && (in_it(ta, p[0], q[0]) || in_it(tb, p[1], q[1]))
        })
    };
    let mut done = vec![false; touches.len()];
    let mut joined: Vec<(usize, usize, Contact)> = Vec::new();
    for (n, &(j, edges, at)) in touches.iter().enumerate() {
        for (m, &(i, theirs, near)) in touches.iter().enumerate().take(n) {
            let free = |k: usize| done.get(k) == Some(&false);
            let (Some(c), Some(d)) = (contacts.get(j), contacts.get(i)) else {
                continue;
            };
            let reach = c.reach.min(d.reach);
            if theirs != edges || !free(m) || !free(n) || c.mid().distance(d.mid()) <= reach {
                continue;
            }
            let Some(members) = one_touch(ops, edges, [near, at], reach) else {
                continue;
            };
            if between(edges, [near, at]) {
                continue;
            }
            // Of exact edges proved, in every mode. Of a fitted one the Prove arm answers no, and the
            // two contacts stay two; the sampled arm takes the curve as held.
            let held = fitted(&edges);
            let one = sampling.proofs().fork_decision_when(
                DecisionSite::OneTouchHeld,
                &mut (),
                (),
                |(), ()| Ok(held),
                |(), ()| Ok::<_, Refusal>(!held),
                |(), l, ()| sampled::touch_as_held(l),
            );
            if !sampling.keep(one, || faces(&edges))? {
                continue;
            }
            for k in [m, n] {
                if let Some(x) = done.get_mut(k) {
                    *x = true;
                }
            }
            let ([a, b], [x, y]) = (c.sampled, d.sampled);
            let one = Contact {
                members,
                reach,
                sampled: [a.or(x), b.or(y)],
                ..*d
            };
            joined.push((i, j, one));
        }
    }
    if joined.is_empty() {
        return Ok(contacts);
    }
    let mut gone = vec![false; contacts.len()];
    for (i, j, one) in joined {
        if let Some(c) = contacts.get_mut(i) {
            *c = one;
        }
        if let Some(g) = gone.get_mut(j) {
            *g = true;
        }
    }
    let mut gone = gone.into_iter();
    contacts.retain(|_| !gone.next().unwrap_or(false));
    Ok(contacts)
}

/// The representative of two contacts of edge `a` of `ops.a` and `b` of `ops.b`, at the parameter
/// pairs `at`, where they are proved one touch (see the module).
fn one_touch(
    ops: Operands<'_>,
    [a, b]: [EdgeId; 2],
    [p, q]: [[f64; 2]; 2],
    reach: f64,
) -> Option<[Member; 2]> {
    let (ca, cb) = (curve_of(ops.a, a)?, curve_of(ops.b, b)?);
    let [s, t] = one_place(ca, [p[0], q[0]], cb, [p[1], q[1]], reach)?;
    let on = |edge: EdgeId, c: &Curve, t: f64| Member {
        on: On::Edge { edge, t },
        point: c.point(t),
    };
    Some([on(a, ca, s), on(b, cb, t)])
}

/// [`one_touch`] on the curves, `ta` and `tb` the two places' parameters on each: the
/// representative's.
fn one_place(a: &Curve, ta: [f64; 2], b: &Curve, tb: [f64; 2], reach: f64) -> Option<[f64; 2]> {
    let mid = |[s, t]: [f64; 2]| 0.5 * (s + t);
    let (s, t) = (mid(ta), mid(tb));
    let (p, q) = (a.point(s), b.point(t));
    let moved = p.distance(q) <= reach
        && ta.iter().all(|&t| a.point(t).distance(p) <= reach)
        && tb.iter().all(|&t| b.point(t).distance(q) <= reach);
    // each curve read over the other's stretch
    (moved && one_event(a, ta, b, tb, reach) && one_event(b, tb, a, ta, reach)).then_some([s, t])
}

/// A curve over a stretch as two heights, along `w` and along `v`, over its place along `u`,
/// enclosed.
struct Heights {
    /// Each height's slope and second derivative over the place.
    slope: [Ivl; 2],
    second: [Ivl; 2],
    /// How far along `u` the inner part of the stretch goes.
    length: Ivl,
}

/// Whether `a` and `b` stay near each other over `a`'s stretch between the two places, with no
/// meeting and no second nearest place in it (see the module).
fn one_event(a: &Curve, ta: [f64; 2], b: &Curve, tb: [f64; 2], reach: f64) -> bool {
    // Read as far again past either place: the two hits of one place stand a little apart along
    // the edges, and each edge is read over the other's stretch.
    let wide = |[s, t]: [f64; 2]| {
        let (lo, hi) = (s.min(t), s.max(t));
        (lo - (hi - lo), hi + (hi - lo))
    };
    let (ra, rb) = (wide(ta), wide(tb));
    // on one span of a net: a knot may break the slope, and past the last there is no curve
    let one_span = |c: &Curve, (lo, hi): (f64, f64)| match c {
        Curve::Nurbs(n) => {
            let k = n.knots();
            !k.iter().any(|&k| lo < k && k < hi)
                && k.iter().any(|&k| k <= lo)
                && k.iter().any(|&k| k >= hi)
        }
        _ => true,
    };
    if !one_span(a, ra) || !one_span(b, rb) {
        return false;
    }
    // The directions, from the middles: any two would do, these make the test succeed.
    let bend = |c: &Curve, (lo, hi): (f64, f64)| {
        let d = c.jet::<2>(0.5 * (lo + hi), Approach::Above).d;
        let speed = d[0].length();
        let u = d[0] / speed;
        (u, (d[1] - u * d[1].dot(u)) / (speed * speed))
    };
    let ((u, ka), (_, kb)) = (bend(a, ra), bend(b, rb));
    let across = ka - kb;
    let square = across - u * across.dot(u);
    let w = square / square.length();
    let v = u.cross(w);
    let exact = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let (u, sides) = (exact(u), [exact(w), exact(v)]);
    let heights = |c: &Curve, (lo, hi): (f64, f64), [s, t]: [f64; 2]| {
        let d = c.enclose_derivs_over::<2>(Ivl::new(lo, hi)).d;
        let along = d[0].dot(u);
        if !(along.lo > 0.0 || along.hi < 0.0) {
            return None;
        }
        let turn = |w: Vec3<Ivl>| d[1].dot(w) * along - d[0].dot(w) * d[1].dot(u);
        Some(Heights {
            slope: sides.map(|w| d[0].dot(w) / along),
            second: sides.map(|w| turn(w) / (along * along * along)),
            length: along * (Ivl::from(t) - Ivl::from(s)),
        })
    };
    let (Some(ha), Some(hb)) = (heights(a, ra, ta), heights(b, rb, tb)) else {
        return false;
    };
    let least = |l: Ivl| if l.lo > 0.0 { l.lo } else { -l.hi };
    let margin = least(ha.length).min(least(hb.length));
    let off = |s: f64, t: f64| a.point_over(Ivl::from(s)) - b.point_over(Ivl::from(t));
    let [at0, at1] = [off(ta[0], tb[0]), off(ta[1], tb[1])];
    // past the stretch `b` was read over
    if at0.dot(u).mag() >= margin || at1.dot(u).mag() >= margin {
        return false;
    }
    // Along each of the two sides: `a`'s height over `b`'s at `a`'s two places (the two points'
    // difference, and what `b` climbs from its own place to `a`'s), its second derivative, and
    // how far it can stand from the straight run between the two values.
    let [slope_w, slope_v] = hb.slope;
    let [w, v] = sides;
    let ends = |w: Vec3<Ivl>, slope: Ivl| [at0, at1].map(|p| p.dot(w) - slope * p.dot(u));
    let (f, g) = (ends(w, slope_w), ends(v, slope_v));
    let bends = [ha.second[0] - hb.second[0], ha.second[1] - hb.second[1]];
    let [sag_f, sag_g] = bends.map(|k| {
        let k = Ivl::from(k.mag());
        (k * ha.length * ha.length).hi / 8.0
    });
    // the least `|f|` over the stretch where it keeps its sign, and the most of both
    let signed = f.iter().all(|x| x.lo > 0.0) || f.iter().all(|x| x.hi < 0.0);
    let low = f[0].mig().min(f[1].mig()) - sag_f;
    let most = |x: [Ivl; 2], sag: f64| x[0].mag().max(x[1].mag()) + sag;
    // the three directions are square to rounding
    let near = fmath::hypot(most(f, sag_f), most(g, sag_g)) * (1.0 + 1e-12) <= reach;
    if !(signed && low > 0.0 && near) {
        return false;
    }
    // `h` of `a` at any place of the stretch and `b` at any other: `b` climbs between them.
    let any = |x: [Ivl; 2], sag: f64, slope: Ivl| {
        let slip = (Ivl::from(slope.mag()) * Ivl::from(ha.length.mag())).hi;
        x[0].hull(x[1]) + Ivl::new(-sag, sag) + Ivl::new(-slip, slip)
    };
    let h = [any(f, sag_f, slope_w), any(g, sag_g, slope_v)];
    let bent = h[0] * bends[0] + h[1] * bends[1];
    let tilt = [ha.slope[0] - hb.slope[0], ha.slope[1] - hb.slope[1]];
    let size = |x: [Ivl; 2]| (x[0].square() + x[1].square()).sqrt();
    let m = Ivl::from((size(h) * size(ha.second)).hi);
    let one_nearest = m.hi < 1.0 && (bent - m.square() / (Ivl::from(1.0) - m)).lo > 0.0;
    let none_nearest = (tilt[0].square() + tilt[1].square() + bent).hi < 0.0;
    one_nearest || none_nearest
}

#[cfg(test)]
mod tests {
    use scx_curve::{Circle, Curve, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::one_place;

    /// One reach, in mm.
    const REACH: f64 = 1e-5;

    /// The circle of radius `r` in the plane `x = 0`, its angle 0 at height `gap` over the origin,
    /// its centre above that or below.
    fn circle(r: f64, above: bool, gap: f64) -> Curve {
        let way = if above { 1.0 } else { -1.0 };
        let frame = Frame::new(
            Point3::new(0.0, 0.0, gap + way * r),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -way),
        )
        .unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// Whether the two places are one, asked in both orders of the curves and of the places; the
    /// four agree.
    fn joined(a: &Curve, ta: [f64; 2], b: &Curve, tb: [f64; 2]) -> bool {
        let back = |[s, t]: [f64; 2]| [t, s];
        let all = [
            one_place(a, ta, b, tb, REACH).is_some(),
            one_place(b, tb, a, ta, REACH).is_some(),
            one_place(a, back(ta), b, back(tb), REACH).is_some(),
            one_place(b, back(tb), a, back(ta), REACH).is_some(),
        ];
        assert_eq!(all, [all[0]; 4], "{ta:?} {tb:?}");
        all[0]
    }

    /// The line `x`, `z` along y.
    fn along_y(x: f64, z: f64) -> Curve {
        let from = Point3::new(x, 0.0, z);
        Curve::Line(Line::new(from, Vec3::new(0.0, 1.0, 0.0)).unwrap())
    }

    /// The unit circle `(b sin t, c sin t, h - cos t)`, `c^2 = 1 - b^2`, and its y at `t`.
    fn leaning(b: f64, h: f64) -> (Curve, f64) {
        let c = (1.0 - b * b).sqrt();
        let z = Vec3::new(0.0, 0.0, -1.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, h), z.cross(Vec3::new(b, c, 0.0)), z).unwrap();
        let round = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        (Curve::Circle(round), c)
    }

    /// t2's control in 1288W: a circle leaning `b` off the plane over a line, nearest it at two
    /// places, `t = +-acos((1 - a) / c^2)`, and farthest between them. The common normals are true
    /// ones, so the two places are two whatever their distance: 3.5e-3 mm apart, and 1.4e-5, where
    /// the move alone would let them be one.
    #[test]
    fn two_nearest_places_stay_two_however_close() {
        let a: f64 = 6e-6;
        // t^2 is 2 (a - b^2) to first order
        for b2 in [0.75 * a, a - 0.5 * (7e-6 * 7e-6)] {
            let (round, c) = leaning(b2.sqrt(), 1.0 - a);
            let t = scx_num::fmath::acos((1.0 - a) / (c * c));
            assert!(t > 6e-6, "{t}");
            let (on, y) = ([-t, t], c * scx_num::fmath::sin(t));
            let line = along_y(0.0, 0.0);
            // nearer than the reach at both, and no farther than between them, to rounding
            let off = |t: f64, y: f64| round.point(t).distance(line.point(y));
            assert!(off(t, y) < 1e-5 && off(t, y) <= off(0.0, 0.0) + 1e-15);
            assert!(!joined(&round, on, &line, [-y, y]), "{b2}");
        }
    }

    /// t2's second control in 1288W: two radial feet of one circle and a line, taken with the
    /// circle first and refused with the line first, whose own stretch leaves the reach
    /// (10.03e-6 at y = 0.1). Not shown on both stretches, so two in either order.
    #[test]
    fn the_order_of_the_operands_does_not_matter() {
        let h = 0.99_f64.sqrt() - 10.03e-6;
        let (round, _) = leaning(0.0, h);
        let ys = [0.1, 0.100_015];
        let on = ys.map(|y: f64| scx_num::fmath::atan2(y, h));
        let line = along_y(0.0, 0.0);
        for (t, y) in on.into_iter().zip(ys) {
            assert!(round.point(t).distance(line.point(y)) < REACH);
        }
        assert!(!joined(&round, on, &line, ys));
    }

    /// An arc below its chord line, 9e-6 from it at 0.003 mm either way and 1.35e-5 in the middle,
    /// past the reach of 1e-5: the two are near twice, not once (t2's control on PF8742). So are
    /// two that bend apart and pass the reach at the hits, and two that stand apart sideways,
    /// square to the way they bend, though their gap in that way is small. A small gap sideways
    /// beside it is one touch still.
    #[test]
    fn two_curves_near_twice_or_apart_sideways_are_no_one_touch() {
        let once = |round: &Curve, x: f64, ends: [f64; 2]| {
            let way = round.point(1e-3).y.signum();
            let on = ends.map(|y| way * scx_num::fmath::asin(y));
            joined(round, on, &along_y(x, 0.0), ends)
        };
        let wide = [-0.003, 0.003];
        for ends in [wide, [0.003, -0.003]] {
            assert!(!once(&circle(1.0, true, -1.35e-5), 0.0, ends));
            assert!(!once(&circle(1.0, false, 1.35e-5), 0.0, ends));
            assert!(!once(&circle(1.0, true, 9e-6), 0.0, ends));
            // near all the way, and still 600 reaches apart
            assert!(!once(&circle(1.0, true, -9.5e-6), 0.0, ends));
        }
        assert!(once(&circle(1.0, true, -9.5e-6), 0.0, [-7e-6, 7e-6]));
        // each contact moves by half the stretch, no farther than the reach
        assert!(once(&circle(1.0, true, 3.3e-7), 0.0, [-9.9e-6, 9.9e-6]));
        assert!(!once(&circle(1.0, true, 3.3e-7), 0.0, [-1.01e-5, 1.01e-5]));
        let short = [0.0, 1.5e-5];
        for x in [1.2e-5, -1.2e-5] {
            assert!(!once(&circle(1.0, true, 3.3e-7), x, short));
        }
        assert!(once(&circle(1.0, true, 3.3e-7), 5e-7, short));
    }

    /// A round 3.3e-7 mm off a line, two places on them 1.5e-5 apart as PF8742's rim had: one
    /// touch, whichever way either runs, whether they stand clear or overlap by as much, and with
    /// the hits of one place a little apart along the line.
    /// Two crossings are two, though the dip between them is a hundredth of a zone; so are a
    /// crossing and the deepest place beside it, as two circles overlapping by a zone gave
    /// (PF8742's first rule joined those). A circle run along itself has no one touch.
    #[test]
    fn two_places_of_one_touch_are_told_from_a_run_and_from_two_crossings() {
        let line =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let (s, gap) = (1.5e-5, 3.3e-7);
        for (r, above) in [(0.6, true), (0.6, false), (4.0, true), (4.0, false)] {
            let up = if above { 1.0 } else { -1.0 };
            let way = circle(r, above, 0.0).point(1e-3).y.signum();
            let at = |y: f64| way * scx_num::fmath::asin(y / r);
            for off in [gap, -gap] {
                let round = circle(r, above, up * off);
                for ends in [[0.0, s], [s, 0.0], [-0.5 * s, 0.5 * s]] {
                    let on = ends.map(at);
                    assert!(joined(&round, on, &line, ends), "{r} {off}");
                    let beside = ends.map(|y| y + 1e-7);
                    assert!(joined(&round, on, &line, beside), "{r} {off}");
                }
            }
            for deep in [1e-11, 1e-7, 1e-5] {
                let round = circle(r, above, -up * deep);
                let cross = (2.0 * r * deep).sqrt();
                for ends in [[-cross, cross], [0.0, cross], [cross, 0.0]] {
                    let on = ends.map(at);
                    assert!(!joined(&round, on, &line, ends), "{r} {deep}");
                }
            }
            let round = circle(r, above, 0.0);
            let on = [0.0, at(s)];
            assert!(!joined(&round, on, &round, on), "{r}");
        }
    }
}
