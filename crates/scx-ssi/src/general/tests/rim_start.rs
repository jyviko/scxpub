// Written for solidcorex. Apache-2.0.
//! A curve that leaves one patch just past a knot line of the other (row PF6573). The survey
//! cuts a patch at its knots and seeds the curve on each piece's sides, so the curve has two
//! seeds there: one on the knot line and one on the extent's edge. Where they are within four
//! coincidences both read as on the rim, and an arc started from the first ended on the knot
//! line, inside both extents, its end called a rim. A round's cut by a cylinder's net, whose old
//! rim is a knot line of its continuation, ended 2.0167e-5 before the rail's end so.
//!
//! The pair: `a = (u, v, u^2 + 0.3 v^2)` over the unit square with a knot at `u = 1/2`, and
//! `b = (s, 0.5 + 0.1 s^2 + 0.05 t^2, t)` from `s = 1/2 - gap` to 0.9 (and its mirror, from 0.1
//! to `1/2 + gap`). They cross along `v = 0.5 + 0.1 u^2 + 0.05 t^2`, `t = u^2 + 0.3 v^2`: one
//! arc from edge to edge of `b`, nowhere tangent.
//!
//! The second pair has the curve touch an edge at the knot line too: `a` moved up, `(u, 0.5 + v,
//! u^2 + 0.3 v^2)`, and `b = (s, 0.5 + (s - 0.5)^2, t)`. They cross along `v = (s - 0.5)^2`,
//! `t = s^2 + 0.3 v^2`, which touches `a`'s side `v = 0` at `s = 0.5` and stays inside `a` either
//! side of it: the seed there is on an extent's edge, but the curve ends only on `b`'s.
//!
//! The third is the second with `(s - 0.5)^4`: a touch with no curvature towards the inside, which
//! the march's second-order reading takes for a crossing.
//!
//! The last pair crosses along a segment between one and four coincidences long, with a knot of
//! both patches at its middle ([`a_short_segment_is_whole_whatever_its_knots`]).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::{End, Ends, SsiError, intersect, intersect_sampled};

/// The biquadratic net on `ku` and `[0, 0, 0, 1, 1, 1]` of the points `f(blossom u, blossom v)`,
/// each parameter given as its knot pair.
fn net(ku: &[f64], f: impl Fn([f64; 2], [f64; 2]) -> [f64; 3]) -> Surface {
    let kv = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let rows = ku.len() - 3;
    let mut pts = Vec::new();
    for i in 0..rows {
        for j in 0..3 {
            pts.push(f([ku[i + 1], ku[i + 2]], [kv[j + 1], kv[j + 2]]));
        }
    }
    let n = NurbsSurface::new(
        KnotVector::new(2, ku.to_vec()).unwrap(),
        KnotVector::new(2, kv.to_vec()).unwrap(),
        Net::new(rows, 3, pts).unwrap(),
        None,
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The blossoms of `x` and `x^2`.
fn mean(x: [f64; 2]) -> f64 {
    0.5 * (x[0] + x[1])
}
fn square(x: [f64; 2]) -> f64 {
    x[0] * x[1]
}

/// `a` against `b(lo, hi)` over `s` in `[lo, hi]`, for ends `gap` past `u = 1/2` on either side,
/// in both operand orders: one arc from edge to edge of `b`, where `x = s`.
fn ends_on_both_edges(a: &Surface, b: impl Fn(f64, f64) -> Surface) {
    let ae = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // The curve's speed over `s` is about 1.5 there: the seeds are 1.5 to 7.5 coincidences
    // apart, within the four a rim is read in and past them.
    for gap in [1e-5, 1.5e-5, 2e-5, 2.5e-5, 5e-5] {
        for (lo, hi) in [(0.5 - gap, 0.9), (0.1, 0.5 + gap)] {
            let b = b(lo, hi);
            let be = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
            for (p, q) in [((a, &ae), (&b, &be)), ((&b, &be), (a, &ae))] {
                let t = intersect(
                    p.0,
                    p.1,
                    q.0,
                    q.1,
                    [Accuracy::ZERO; 2],
                    Resolution::DEFAULT,
                    Length::from_mm(5e-6),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert_eq!(t.branches.len(), 1, "{gap} {lo} {hi}: {:?}", t.branches);
                assert!(t.nodes.is_empty() && t.touches.is_empty());
                let br = &t.branches[0];
                assert!(
                    matches!(
                        br.ends,
                        Ends::Open {
                            start: End::Rim(_),
                            end: End::Rim(_)
                        }
                    ),
                    "{:?}",
                    br.ends
                );
                let k = br.curve.knots();
                let mut x =
                    [k[0], k[k.len() - 1]].map(|t| br.curve.point(t, Approach::Above).unwrap()[0]);
                x.sort_by(f64::total_cmp);
                // each end on `b`'s edge, to the corrector's quarter coincidence
                assert!(
                    (x[0] - lo).abs() < 2.5e-6 && (x[1] - hi).abs() < 2.5e-6,
                    "gap {gap}: {x:?} for {lo} to {hi}"
                );
            }
        }
    }
}

/// `(u, up + v, u^2 + 0.3 v^2)` over the unit square, with a knot at `u = 1/2`.
fn cut_at_the_middle(up: f64) -> Surface {
    net(&[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], |u, v| {
        [mean(u), up + mean(v), square(u) + 0.3 * square(v)]
    })
}

#[test]
fn an_arc_that_ends_just_past_a_knot_line_ends_on_the_edge() {
    ends_on_both_edges(&cut_at_the_middle(0.0), |lo, hi| {
        net(&[lo, lo, lo, hi, hi, hi], |s, t| {
            [mean(s), 0.5 + 0.1 * square(s) + 0.05 * square(t), mean(t)]
        })
    });
}

#[test]
fn an_arc_that_ends_just_past_a_touch_of_an_edge_ends_on_the_other_edge() {
    ends_on_both_edges(&cut_at_the_middle(0.5), |lo, hi| {
        net(&[lo, lo, lo, hi, hi, hi], |s, t| {
            [mean(s), 0.5 + (s[0] - 0.5) * (s[1] - 0.5), mean(t)]
        })
    });
}

/// `b = (s, 0.5 + (s - 0.5)^4, t)` over `s` in `[lo, hi]`: the curve touches `a`'s side `v = 0` to
/// the fourth order at `s = 0.5`. The survey does not settle where the curve meets that side, and
/// says so with the place: no arc with a piece missing is answered.
#[test]
fn a_flat_touch_of_an_edge_is_refused_with_its_place() {
    let a = cut_at_the_middle(0.5);
    let ae = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for (lo, hi) in [(0.5 - 1e-5, 0.9), (0.5 - 5e-5, 0.9), (0.1, 0.9)] {
        // the blossoms of `s` and `(s - 0.5)^4` at `lo` `4 - i` times and `hi` `i` times
        let mut pts = Vec::new();
        for i in 0..5 {
            let (l, h) = (f64::from(4 - i), f64::from(i));
            let y = fmath::powi(lo - 0.5, 4 - i) * fmath::powi(hi - 0.5, i);
            for t in [0.0, 1.0] {
                pts.push([0.25 * (l * lo + h * hi), 0.5 + y, t]);
            }
        }
        let knots = |d: usize, a: f64, b: f64| {
            KnotVector::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
        };
        let net = Net::new(5, 2, pts).unwrap();
        let n = NurbsSurface::new(knots(4, lo, hi), knots(1, 0.0, 1.0), net, None).unwrap();
        let b = Surface::Nurbs(Arc::new(n));
        let be = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
        for (p, q) in [((&a, &ae), (&b, &be)), ((&b, &be), (&a, &ae))] {
            let t = intersect(
                p.0,
                p.1,
                q.0,
                q.1,
                [Accuracy::ZERO; 2],
                Resolution::DEFAULT,
                Length::from_mm(5e-6),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let Err(SsiError::Unresolved { at, .. }) = t else {
                panic!("{lo} {hi}: {t:?}");
            };
            // where the curve is within the coincidence of the edge
            let x = at.x - 0.5;
            assert!(
                fmath::powi(x, 4) < 1e-5 && (at.y - 0.5).abs() < 1e-5,
                "{lo} {hi}: {at:?}"
            );
        }
    }
}

/// The surfaces `(u, t, 0.1 t^2)` and `(L - w, 0.1 s^2, s)`, `t = v - 1/2` and `s = j - 1/2`, over
/// the unit squares: they cross along `x` from 0 to `L` and nowhere else. A knot of both at the
/// crossing's middle puts the survey's first seed there, and it stood for both ends, as each is
/// within the coincidence of it where `L` is under two: the crossing was answered as one touch.
/// Either surface with its knot or without, and with `u` or `w` run the other way.
/// Sampled, every case is whole. Proved, those 1.9 coincidences long with a knot may be refused
/// with their place.
#[test]
fn a_short_segment_is_whole_whatever_its_knots() {
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let half = |x: [f64; 2]| (mean(x) - 0.5, 0.1 * (x[0] - 0.5) * (x[1] - 0.5));
    let mut wrong = Vec::new();
    let mut run = 0;
    for long in [1.5e-5, 1.9e-5, 2.1e-5, 3.25e-5] {
        for case in 0..16 {
            let [ku, kw, ru, rw] = [1, 2, 4, 8].map(|bit| case & bit != 0);
            // the surface over its first parameter from the edge of the crossing, which is the
            // parameter's low end, or its high end when `back`
            let patch = |knot: bool, back: bool, at: &dyn Fn(f64, [f64; 2]) -> [f64; 3]| {
                let k = if back { 1.0 - 0.5 * long } else { 0.5 * long };
                let mut ks = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
                if knot {
                    ks.insert(3, k);
                }
                net(&ks, |u, v| {
                    at(if back { 1.0 - mean(u) } else { mean(u) }, v)
                })
            };
            let a = patch(ku, ru, &|u, v| {
                let (t, tt) = half(v);
                [u, t, tt]
            });
            let b = patch(kw, rw, &|w, j| {
                let (s, ss) = half(j);
                [long - w, ss, s]
            });
            for (flip, [p, q]) in [(false, [&a, &b]), (true, [&b, &a])] {
                for sampled in [false, true] {
                    run += 1;
                    let (acc, res) = ([Accuracy::ZERO; 2], Resolution::DEFAULT);
                    let aim = Length::from_mm(5e-6);
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let got = if sampled {
                        intersect_sampled(p, &e, q, &e, acc, res, aim, &mut budget, &stop)
                            .map(|(t, _)| t)
                    } else {
                        intersect(p, &e, q, &e, acc, res, aim, &mut budget, &stop)
                    };
                    let case = format!(
                        "{long:e} knots {ku} {kw} back {ru} {rw} flip {flip} sampled {sampled}"
                    );
                    let t = match got {
                        Ok(t) => t,
                        // Prove's span test does not close on the halves 0.95 of a coincidence
                        // long, which a knot at the middle makes it cut: refused with its place
                        // on the segment, never lost. With no knot there is nothing to cut.
                        Err(SsiError::Uncertified { at })
                            if !sampled
                                && long == 1.9e-5
                                && (ku || kw)
                                && at.x > 0.0
                                && at.x < long =>
                        {
                            continue;
                        }
                        Err(e) => {
                            wrong.push(format!("{case}: {e:?}"));
                            continue;
                        }
                    };
                    let mut ends: Vec<[[f64; 3]; 2]> = Vec::new();
                    for br in &t.branches {
                        let k = br.curve.knots();
                        let mut x = [k[0], k[k.len() - 1]]
                            .map(|t| br.curve.point(t, Approach::Above).unwrap());
                        x.sort_by(|a, b| a[0].total_cmp(&b[0]));
                        ends.push(x);
                    }
                    // each end on its edge and on the line, to the corrector's quarter coincidence
                    let at = |q: [f64; 3], x: f64| {
                        [q[0] - x, q[1], q[2]].iter().all(|d| d.abs() < 2.5e-6)
                    };
                    let whole = matches!(ends[..], [[a, b]] if at(a, 0.0) && at(b, long));
                    if !(whole && t.touches.is_empty() && t.nodes.is_empty()) {
                        let (n, m) = (t.touches.len(), t.nodes.len());
                        wrong.push(format!("{case}: arcs {ends:?}, touches {n}, nodes {m}"));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of {run}:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}
