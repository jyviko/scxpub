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
//! **The proof.** Take `u` along the edges, `w` across, in the direction their curvatures differ, and `v`
//! square to both. As long as each edge goes on along `u`, the two at one place `x` along it differ by
//! `f(x) w + g(x) v`, and a function whose second derivative is at most `k` in size stays within
//! `k L^2 / 8` of the straight run between its values at the two hits, `L` apart. The two are one touch
//! where all of this is shown:
//!
//! - **Nothing meets between them.** `f` has one sign at both hits and is more than its `k L^2 / 8` there,
//!   so it keeps that sign. Two edges that cross at a hit have no gap there: two crossings stay two,
//!   however shallow the dip between them (two circles that overlap by a zone cross 0.015 mm apart, and
//!   the build needs both).
//! - **They are near all the way.** `f` and `g` together stay within the contacts' reach over the whole
//!   stretch. Near only about each hit and apart in between, as an arc and a chord of it can be, they are
//!   near twice.
//! - **One event.** Where the edges bend away from each other (`f f'' > 0`), `f f''` is more than
//!   `|g g''|`, so the squared distance is strictly convex and they are nearest once. Where they bend
//!   toward each other they overlap in `w`, and the claim is less: not that one place is the nearest
//!   (between the two hits they stand farthest apart), but that both hits lie in one unbroken stretch
//!   within the reach, no deeper than it, with no meeting between them. A contact says two edges are
//!   within the reach at a place, and one says it for that stretch. The bore's rims are this case.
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

use crate::contact::{Contact, On, Refusal, Sampling};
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

/// `contacts` with each touch of two edges kept once (see the module): the contact whose two
/// members are nearest each other, the first of equals, owing what either did.
pub(crate) fn without_twin_touches(
    ops: Operands<'_>,
    mut contacts: Vec<Contact>,
    sampling: &mut Sampling,
) -> Result<Vec<Contact>, BooleanError> {
    // perf: the edges' curvatures are enclosed only where two tangent contacts of one pair of
    // edges stand farther apart than the merge joins.
    let touches: Vec<_> = contacts.iter().map(|c| touch(ops, c)).collect();
    let apart = |c: &Contact| {
        let [a, b] = c.members;
        a.point.distance(b.point)
    };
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
    let mut gone = vec![false; contacts.len()];
    let mut owing: Vec<(usize, usize)> = Vec::new();
    for (j, (c, of)) in contacts.iter().zip(&touches).enumerate() {
        let Some((edges, at)) = of else { continue };
        for (i, (d, other)) in contacts.iter().zip(&touches).enumerate().take(j) {
            let Some((theirs, near)) = other else {
                continue;
            };
            let kept = |k: usize| gone.get(k) == Some(&false);
            let reach = c.reach.min(d.reach);
            if theirs != edges
                || !kept(i)
                || !kept(j)
                || c.mid().distance(d.mid()) <= reach
                || !one_touch(ops, *edges, [*near, *at], reach)
            {
                continue;
            }
            // Of exact edges proved, in every mode. Of a fitted one the Prove arm answers no, and the
            // two contacts stay two; the sampled arm takes the curve as held.
            let held = fitted(edges);
            let one = sampling.proofs().fork_decision_when(
                DecisionSite::OneTouchHeld,
                &mut (),
                (),
                |(), ()| Ok(held),
                |(), ()| Ok::<_, Refusal>(!held),
                |(), l, ()| sampled::touch_as_held(l),
            );
            if !sampling.keep(one, || faces(edges))? {
                continue;
            }
            let (keep, drop) = if apart(c) < apart(d) { (j, i) } else { (i, j) };
            if let Some(g) = gone.get_mut(drop) {
                *g = true;
            }
            owing.push((keep, drop));
        }
    }
    for (keep, drop) in owing {
        let Some(theirs) = contacts.get(drop).map(|c| c.sampled) else {
            continue;
        };
        if let Some(c) = contacts.get_mut(keep) {
            for (mine, other) in c.sampled.iter_mut().zip(theirs) {
                *mine = mine.or(other);
            }
        }
    }
    let mut gone = gone.into_iter();
    contacts.retain(|_| !gone.next().unwrap_or(false));
    Ok(contacts)
}

/// Whether edge `a` of `ops.a` and `b` of `ops.b` are proved to touch once over the stretch between
/// the two parameter pairs `at`, near each other within `reach` all along it (see the module).
fn one_touch(ops: Operands<'_>, [a, b]: [EdgeId; 2], [p, q]: [[f64; 2]; 2], reach: f64) -> bool {
    let (Some(ca), Some(cb)) = (curve_of(ops.a, a), curve_of(ops.b, b)) else {
        return false;
    };
    curves_touch_once(ca, [p[0], q[0]], cb, [p[1], q[1]], reach)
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

/// [`one_touch`] on the curves, `ta` and `tb` the two places' parameters on each.
fn curves_touch_once(a: &Curve, ta: [f64; 2], b: &Curve, tb: [f64; 2], reach: f64) -> bool {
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
    let clear = f.iter().all(|x| x.lo > 0.0);
    let over = f.iter().all(|x| x.hi < 0.0);
    // the least `|f|` over the stretch, if it keeps its sign, and the most of both
    let low = f[0].mig().min(f[1].mig()) - sag_f;
    let most = |x: [Ivl; 2], sag: f64| x[0].mag().max(x[1].mag()) + sag;
    let (high_f, high_g) = (most(f, sag_f), most(g, sag_g));
    // the three directions are square to rounding
    let near = fmath::hypot(high_f, high_g) * (1.0 + 1e-12) <= reach;
    let once = over || (clear && low * bends[0].lo > high_g * bends[1].mag());
    bends[0].lo > 0.0 && low > 0.0 && near && once
}

#[cfg(test)]
mod tests {
    use scx_curve::{Circle, Curve, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::curves_touch_once;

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

    /// An arc below its chord line, 9e-6 from it at 0.003 mm either way and 1.35e-5 in the middle,
    /// past the reach of 1e-5: the two are near twice, not once (t2's control on PF8742). So are
    /// two that bend apart and pass the reach at the hits, and two that stand apart sideways,
    /// square to the way they bend, though their gap in that way is small. A small gap sideways
    /// beside it is one touch still.
    #[test]
    fn two_curves_near_twice_or_apart_sideways_are_no_one_touch() {
        let line = |x: f64| {
            let from = Point3::new(x, 0.0, 0.0);
            Curve::Line(Line::new(from, Vec3::new(0.0, 1.0, 0.0)).unwrap())
        };
        let once = |round: &Curve, x: f64, ends: [f64; 2]| {
            let way = round.point(1e-3).y.signum();
            let on = ends.map(|y| way * scx_num::fmath::asin(y));
            let line = line(x);
            let one = curves_touch_once(round, on, &line, ends, REACH);
            let other = curves_touch_once(&line, ends, round, on, REACH);
            assert_eq!(one, other, "{x} {ends:?}");
            one
        };
        let wide = [-0.003, 0.003];
        for ends in [wide, [0.003, -0.003]] {
            assert!(!once(&circle(1.0, true, -1.35e-5), 0.0, ends));
            assert!(!once(&circle(1.0, false, 1.35e-5), 0.0, ends));
            assert!(!once(&circle(1.0, true, 9e-6), 0.0, ends));
            // the same places no deeper than the reach in the middle are one overlap
            assert!(once(&circle(1.0, true, -9.5e-6), 0.0, ends));
        }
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
                    assert!(
                        curves_touch_once(&round, on, &line, ends, REACH),
                        "{r} {off}"
                    );
                    assert!(
                        curves_touch_once(&line, ends, &round, on, REACH),
                        "{r} {off}"
                    );
                    let beside = ends.map(|y| y + 1e-7);
                    assert!(
                        curves_touch_once(&round, on, &line, beside, REACH),
                        "{r} {off}"
                    );
                }
            }
            for deep in [1e-7, 1e-5] {
                let round = circle(r, above, -up * deep);
                let cross = (2.0 * r * deep).sqrt();
                for ends in [[-cross, cross], [0.0, cross], [cross, 0.0]] {
                    let on = ends.map(at);
                    assert!(
                        !curves_touch_once(&round, on, &line, ends, REACH),
                        "{r} {deep}"
                    );
                    assert!(
                        !curves_touch_once(&line, ends, &round, on, REACH),
                        "{r} {deep}"
                    );
                }
            }
            let round = circle(r, above, 0.0);
            let on = [0.0, at(s)];
            assert!(!curves_touch_once(&round, on, &round, on, REACH), "{r}");
        }
    }
}
