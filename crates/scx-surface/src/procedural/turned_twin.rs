// Written for solidcorex. Apache-2.0.
//! [`revolution_twin`]: whether two procedural revolutions are one surface up to where their
//! seams stand, and the map between their uv (PF7134).
//!
//! A revolution turned about its own axis is the same point set under another record: its
//! generator starts the turn in another half plane. The same goes for one drawn with its axis
//! the other way, or its generator run backwards (a body turned end for end). The two are one
//! surface when their axis lines agree and one generator, carried round the axis, is the
//! other; that is read here from the axes and the generators' control nets, with a bound, and
//! nothing is sampled.
//!
//! **The bound.** Let `M` be the least rigid move of the second's axis onto the first's line,
//! heights kept. It moves a point at height `h` and distance `r` from the axis by at most the
//! axes' distance at `h` (greatest at an end of the heights, being convex) plus `|n' - n| r`.
//! `M` carries the second surface to the revolution of `M G_b` about the first's axis, at the
//! same angles. Turned back by the angle `phi` between the two generators, `M G_b` and `G_a`
//! are rational curves on one knot vector: each point of the one is a weighted mean of its
//! control points, so the curves are apart, at one parameter, by at most the greatest distance
//! of paired control points plus the net's span times how far the weights' ratios part. A turn
//! keeps distances, so the surfaces are within the sum of those of each other at paired uv.
//!
//! The nets must pair point for point: one generator split or raised otherwise, or another
//! arc of the same circle, is not read here ([`super::same_revolution`] proves such meridians
//! one, with no map between their parameters).

use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;

use super::Revolution;

/// How the uv of two revolutions that are one surface map to each other ([`revolution_twin`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RevolutionTwin {
    /// 1 where the axes point the same way, -1 where they are opposed: the first's angle
    /// (radians about its axis from its generator) is `shift + turn * ` the second's.
    pub turn: f64,
    /// The second's generator's angle about the first's axis, from the first's generator.
    pub shift: f64,
    /// A bound on the distance between the two surfaces at paired uv (mm).
    pub gap: f64,
    /// The greatest distance of either generator's control points from the axis (mm).
    pub reach: f64,
    ranges: [Extent1d; 2],
    backwards: bool,
}

impl RevolutionTwin {
    /// The first's `v` at the second's `v`.
    #[must_use]
    pub fn v_on_a(&self, v: f64) -> f64 {
        let [a, b] = self.ranges;
        self.carry(v, b, a)
    }

    /// The second's `v` at the first's `v`.
    #[must_use]
    pub fn v_on_b(&self, v: f64) -> f64 {
        let [a, b] = self.ranges;
        self.carry(v, a, b)
    }

    fn carry(&self, v: f64, from: Extent1d, to: Extent1d) -> f64 {
        if self.backwards {
            to.max() - (v - from.min()) * (to.length() / from.length())
        } else if from == to {
            v
        } else {
            to.min() + (v - from.min()) * (to.length() / from.length())
        }
    }
}

/// Whether `a` and `b` are one surface within `tol` (mm) up to where their seams stand, and
/// the map between their uv (module docs). `None` where the axes or the generators part by
/// more, or the generators' nets do not pair point for point.
#[must_use]
pub fn revolution_twin(a: &Revolution, b: &Revolution, tol: f64) -> Option<RevolutionTwin> {
    let (n, axis_b) = (a.axis().as_vec(), b.axis().as_vec());
    let turn = if n.dot(axis_b) < 0.0 { -1.0 } else { 1.0 };
    let nb = axis_b * turn;
    // Axes at an angle no zone could hold: no net is read.
    if n.dot(nb).is_nan() || n.dot(nb) < 0.5 {
        return None;
    }
    let (ca, cb) = (a.generator_nurbs()?, b.generator_nurbs()?);
    if ca.points().len() != cb.points().len() {
        return None;
    }
    // The second's heights are counted from the first's origin.
    let h0 = (b.origin() - a.origin()).dot(n);
    let pa: Vec<Vec3> = offsets(&ca, a.origin());
    let pb: Vec<Vec3> = offsets(&cb, b.origin());
    let height = |w: &Vec3| w.dot(nb);
    let radial = |w: Vec3, k: Vec3| w - k * w.dot(k);
    let (lo, hi) = pb
        .iter()
        .map(height)
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), h| {
            (lo.min(h), hi.max(h))
        });
    let reach = |p: &[Vec3], k: Vec3| p.iter().map(|&w| radial(w, k).length()).fold(0.0, f64::max);
    let reach = reach(&pa, n).max(reach(&pb, nb));
    let apart = |h: f64| (b.origin() + nb * h - (a.origin() + n * (h0 + h))).length();
    let tilt = (nb - n).length();
    // (the angle read off the first's axis is the moved generator's but for the square of the tilt)
    let drift = apart(lo).max(apart(hi)) + (tilt + tilt * tilt) * reach;
    if drift.is_nan() || drift > tol {
        return None;
    }
    // The generator's farthest control point gives its half plane.
    let far = (0..pa.len()).max_by(|&i, &j| {
        let r = |i: usize| pa.get(i).map_or(0.0, |&w| radial(w, n).length_squared());
        r(i).total_cmp(&r(j))
    })?;
    let ea = radial(*pa.get(far)?, n).normalized()?.as_vec();
    let ya = n.cross(ea);
    for backwards in [false, true] {
        let Some(bend) = parted(&ca, &cb, backwards) else {
            continue;
        };
        let mate = |i: usize| pb.get(if backwards { pb.len() - 1 - i } else { i });
        let Some(eb) = mate(far).and_then(|&w| radial(w, nb).normalized()) else {
            continue;
        };
        let eb = eb.as_vec();
        let yb = nb.cross(eb);
        let mut net = 0.0_f64;
        let mut span = 0.0_f64;
        let first = *pa.first()?;
        for (i, &p) in pa.iter().enumerate() {
            let q = mate(i)?;
            let d = Vec3::new(
                q.dot(eb) - p.dot(ea),
                q.dot(yb) - p.dot(ya),
                height(q) + h0 - p.dot(n),
            );
            net = net.max(d.length());
            span = span.max((p - first).length());
        }
        // The curve is in its points' hull, so no two of its points are farther apart than
        // twice the farthest point from the first.
        let gap = drift + net + 2.0 * (span + net) * bend;
        if gap <= tol {
            return Some(RevolutionTwin {
                turn,
                shift: fmath::atan2(eb.dot(ya), eb.dot(ea)),
                gap,
                reach,
                ranges: [a.range(), b.range()],
                backwards,
            });
        }
    }
    None
}

/// `c`'s control points from `o`.
fn offsets(c: &NurbsCurve<3>, o: Point3) -> Vec<Vec3> {
    c.points()
        .iter()
        .map(|&p| Point3::from_array(p) - o)
        .collect()
}

/// How far apart two curves with equal control points and these knots and weights can run, as
/// a part of the hull's width: `None` where the degrees or the knots' pattern differ, or a
/// weight is not above 0. `b` is read from its end when `backwards`.
///
/// - Weights in ratios `[m, M]` of each other move the mean of the control points by at most
///   `M / m - 1` of the hull's width.
/// - Knots, carried to `[0, 1]`, that part by `g` move each of the `p` rounds of de Boor's
///   blending ratios by at most `3 g / d`, `d` the least stretch between two of them. Those of
///   one body moved are equal to the bit; read backwards they part by a rounding.
fn parted(a: &NurbsCurve<3>, b: &NurbsCurve<3>, backwards: bool) -> Option<f64> {
    let unit = |c: &NurbsCurve<3>| -> Option<Vec<f64>> {
        let k = c.knots();
        let (&lo, &hi) = (k.first()?, k.last()?);
        (hi > lo).then(|| k.iter().map(|&t| (t - lo) / (hi - lo)).collect())
    };
    let (ka, mut kb) = (unit(a)?, unit(b)?);
    if backwards {
        kb.reverse();
        for t in &mut kb {
            *t = 1.0 - *t;
        }
    }
    if ka.len() != kb.len() {
        return None;
    }
    let least = ka
        .iter()
        .zip(ka.iter().skip(1))
        .map(|(s, t)| t - s)
        .filter(|&d| d > KNOT_ROUNDING)
        .fold(f64::INFINITY, f64::min);
    let off = ka
        .iter()
        .zip(&kb)
        .map(|(s, t)| (s - t).abs())
        .fold(0.0, f64::max);
    if off > KNOT_ROUNDING {
        return None;
    }
    let degree = u32::try_from(a.degree()).ok()?;
    let knots = 3.0 * f64::from(degree) * off / least;
    let len = a.points().len();
    let weight = |c: &NurbsCurve<3>, i: usize| c.weights().map_or(Some(1.0), |w| w.get(i).copied());
    let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
    for i in 0..len {
        let (wa, wb) = (
            weight(a, i)?,
            weight(b, if backwards { len - 1 - i } else { i })?,
        );
        let ratio = wb / wa;
        if !(wa > 0.0 && wb > 0.0 && ratio.is_finite()) {
            return None;
        }
        (lo, hi) = (lo.min(ratio), hi.max(ratio));
    }
    let ratio = hi / lo;
    Some((ratio - 1.0) + ratio * knots)
}

/// The rounding of a knot carried to `[0, 1]`: a subtraction and a division, and one
/// subtraction more read backwards.
const KNOT_ROUNDING: f64 = 8.0 * f64::EPSILON;
