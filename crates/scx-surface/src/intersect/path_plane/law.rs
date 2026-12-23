// Written for solidcorex. Apache-2.0.
//! The laws of a path: the analytic curves it follows, whatever pieces it comes in.
//!
//! A law is a line, a conic or the polynomial of one spline span. Two neighbouring stretches
//! follow one law where the longer one, continued over the whole of the shorter one, gives its
//! points to the rounding of both, all along and whatever their degrees and weights. So a law does not depend on
//! where the path is cut, on its parameters or on its direction, and its longest stretch, the best
//! known, tells for all of it.
//!
//! How far a law stays in the zone past a place is a length along it, given as a bracket: up to
//! the first the control points prove it within the zone, at the second a point of it is proved
//! out. The search ends at the length asked, not after a number of steps.

use core::cmp::Ordering;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::super::{Path, PathKind, TAU, Target, nurbs_curve};
use super::joint::Side;
use super::{Off, ReadPiece, Reading};
use crate::certificate::curve_spans;
use crate::error::SurfaceError;
use crate::nurbs_invert::{Hb, up};
use nurbs_curve::restrict;

const EPS: f64 = f64::EPSILON;

/// The work a call may do: each step is charged and asks whether to stop.
pub(super) struct Work<'a> {
    pub(super) budget: &'a mut Budget,
    pub(super) stop: &'a Stop,
}

impl Work<'_> {
    pub(super) fn step(&mut self) -> Result<(), SurfaceError> {
        self.stop.check().map_err(|_| SurfaceError::Stopped)?;
        self.budget.charge(1).map_err(SurfaceError::Exhausted)
    }
}

/// One stretch of a law. Its own parameter is `0..1` over a line's piece or a spline's span, and
/// the curve's on another curve.
pub(super) struct Law<'a> {
    curve: &'a Curve,
    /// The curve's parameters the stretch runs over.
    over: [f64; 2],
    /// Its homogeneous Bézier points in the plane's axes, each with its rounding; none on a
    /// conic, whose own form tells more.
    net: Option<Vec<Hb>>,
    /// Its length, about: which of two is the longer is all it says.
    length: f64,
}

impl Law<'_> {
    pub(super) const fn length(&self) -> f64 {
        self.length
    }

    /// The law's own parameter at the curve's `t`.
    pub(super) fn own(&self, t: f64) -> f64 {
        let [lo, hi] = self.over;
        match self.net {
            Some(_) => (t - lo) / (hi - lo),
            None => t,
        }
    }

    /// The law's point and velocity there, in the plane's axes.
    fn at(&self, target: &Target, own: f64) -> Option<(Vec3, Vec3)> {
        if let Some(net) = &self.net {
            return net_at(net, own);
        }
        let jet = self.curve.jet::<1>(own, Approach::Above);
        let ax = &target.axes;
        let (x, y, z) = ax.local(jet.point);
        let d = jet.d[0];
        Some((
            Vec3::new(x, y, z),
            Vec3::new(d.dot(ax.x), d.dot(ax.y), d.dot(ax.z)),
        ))
    }

    /// The law's direction at its place `at`, whose rounding is `off`, for the side of a place.
    pub(super) fn side(&self, target: &Target, at: f64, off: Off) -> Option<Side> {
        let (_, velocity) = self.at(target, at)?;
        let speed = velocity.length();
        if !(speed > 0.0 && speed.is_finite()) {
            return None;
        }
        // The length the direction is given by: a control leg, or a radius.
        let legs = self.net.as_ref().map_or(1, |net| net.len() - 1);
        let direction = velocity / speed;
        let length = (speed / legs as f64).min(self.length);
        Some(Side::of(direction, direction.z, length, off))
    }

    /// The law's own parameter of its point nearest to `p`, a point at or beyond one of its ends.
    pub(super) fn locate(&self, target: &Target, p: Point3) -> Option<f64> {
        let (x, y, z) = target.axes.local(p);
        let p = Vec3::new(x, y, z);
        let ends = if self.net.is_some() {
            [0.0, 1.0]
        } else {
            self.over
        };
        let far = |u: f64| {
            self.at(target, u)
                .map_or(f64::INFINITY, |(q, _)| (q - p).length())
        };
        let from = if far(ends[0]) <= far(ends[1]) {
            ends[0]
        } else {
            ends[1]
        };
        nearest(|u| self.at(target, u), p, from)
    }

    /// The law's net on the side of its place `at` that the path arrives by (`before`) or leaves
    /// by, and the place's parameter in it. A conic's is made for the place, a radian at most.
    fn net_beside(&self, target: &Target, at: f64, before: bool) -> Option<(Vec<Hb>, f64)> {
        if let Some(net) = &self.net {
            return Some((net.clone(), at));
        }
        let [lo, hi] = self.over;
        let long = (hi - lo).min(1.0);
        let (over, u) = if before {
            (Extent1d::new(at - long, at)?, 1.0)
        } else {
            (Extent1d::new(at, at + long)?, 0.0)
        };
        let off = Path::of(self.curve, &over).map(|p| rounding(&p.kind, at.abs() + long));
        let n = self.curve.nurbs_over(over).ok()?;
        let ax = &target.axes;
        let mut spans = curve_spans(&n, ax.o, [ax.x, ax.y, ax.z]);
        let (_, _, mut net) = spans.pop().filter(|_| spans.is_empty())?;
        let off = Off::of(target, off?);
        for p in &mut net {
            widen(p, off);
        }
        Some((net, u))
    }

    /// How far along the law from its place `at` it stays in the zone, ahead or back: at least
    /// the first, at most the second. A law that stays there for `limit` is not followed on. `off` is
    /// the rounding of the place's height.
    pub(super) fn stays(
        &self,
        target: &Target,
        (at, ahead): (f64, bool),
        (tol, off): (f64, f64),
        limit: f64,
        work: &mut Work<'_>,
    ) -> Result<[f64; 2], SurfaceError> {
        let Some(net) = &self.net else {
            return Ok(self.conic_stays(target, (at, ahead), (tol, off)));
        };
        let mut net = net.clone();
        for (p, e) in &mut net {
            e[2] = up(e[2] + off * p[3].abs());
        }
        let way = if ahead { 1.0 } else { -1.0 };
        let part = |a: f64, b: f64| restrict(&net, at + way * a, at + way * b);
        // What is behind: its length, and whether all of it is proved within the zone.
        let (mut a, mut step, mut behind, mut sure) = (0.0, 1.0, [0.0, 0.0], true);
        let mut least = 0.0;
        loop {
            work.step()?;
            let b: f64 = a + step;
            if !b.is_finite() {
                return Ok([least, f64::INFINITY]);
            }
            let all = part(a, b);
            let mut out = None;
            if !all.iter().all(|p| within(p, tol)) {
                // By halving, the nearest first.
                let mut cells = vec![(a, b, 40_u32)];
                while let Some((c, d, depth)) = cells.pop() {
                    work.step()?;
                    let here = part(c, d);
                    if here.iter().all(|p| within(p, tol)) {
                        continue;
                    }
                    let mid = 0.5 * (c + d);
                    let open = here.iter().any(|p| beyond(p, tol));
                    if open && depth > 0 && c < mid && mid < d {
                        cells.push((mid, d, depth - 1));
                        cells.push((c, mid, depth - 1));
                        continue;
                    }
                    if sure {
                        sure = false;
                        least = behind[0] + length(&part(a, c), work)?[0];
                    }
                    if here.last().is_some_and(|p| beyond(p, tol)) {
                        out = Some(d);
                        break;
                    }
                }
            }
            if let Some(d) = out {
                return Ok([least, up(behind[1] + length(&part(a, d), work)?[1])]);
            }
            let more = length(&all, work)?;
            behind = [behind[0] + more[0], up(behind[1] + more[1])];
            if sure {
                least = behind[0];
            }
            // Past here the error alone is as large as the zone, or the length asked is behind.
            let blind = all.iter().all(|(p, e)| e[2] > tol * p[3] || p[3] <= e[3]);
            if behind[0] >= limit || blind {
                return Ok([least, f64::INFINITY]);
            }
            (a, step) = (b, 2.0 * step);
        }
    }

    /// [`Self::stays`] of a conic: its heights are solved for in closed form.
    fn conic_stays(
        &self,
        target: &Target,
        (at, ahead): (f64, bool),
        (tol, off): (f64, f64),
    ) -> [f64; 2] {
        const UNKNOWN: [f64; 2] = [0.0, f64::INFINITY];
        let over = Extent1d::new(self.over[0], self.over[1]);
        let Some(path) = over.and_then(|e| Path::of(self.curve, &e)) else {
            return UNKNOWN;
        };
        let turning = matches!(path.kind, PathKind::Conic { .. });
        let along = |to: f64| {
            let d = if ahead { to - at } else { at - to };
            if turning { d.rem_euclid(TAU) } else { d }
        };
        let exit = |level: f64| {
            [level, -level]
                .into_iter()
                .flat_map(|h| path.meets(target, [0.0, 0.0, 1.0], h))
                .flatten()
                .map(along)
                .filter(|d| *d > 0.0)
                .min_by(f64::total_cmp)
        };
        let far = |d: f64| {
            let over = if ahead {
                Extent1d::new(at, at + d)
            } else {
                Extent1d::new(at - d, at)
            };
            over.and_then(|e| self.curve.length_bracket(e, 1e-9 * self.length).ok())
                .map_or(UNKNOWN, |l| [l.lower, l.upper])
        };
        let start = self
            .at(target, at)
            .map_or(f64::INFINITY, |(p, _)| p.z.abs());
        let least = if start >= tol - off {
            0.0
        } else {
            exit(tol - off).map_or(f64::INFINITY, |d| far(d)[0])
        };
        [least, exit(tol + off).map_or(f64::INFINITY, |d| far(d)[1])]
    }
}

/// The largest coordinates of what gives a conic's points up to `|t| = s`.
pub(super) fn rounding(kind: &PathKind, s: f64) -> Vec3 {
    let point = |p: Point3| abs(Vec3::new(p.x, p.y, p.z));
    match *kind {
        PathKind::Line { origin, direction } => point(origin) + abs(direction) * s,
        PathKind::Conic { centre, a, b } => point(centre) + abs(a) + abs(b),
        PathKind::Parabola { vertex, a, b } => point(vertex) + abs(a) * (s * s) + abs(b) * s,
        PathKind::Hyperbola { centre, a, b } => point(centre) + (abs(a) + abs(b)) * fmath::cosh(s),
    }
}

fn abs(v: Vec3) -> Vec3 {
    Vec3::new(v.x.abs(), v.y.abs(), v.z.abs())
}

impl Reading<'_> {
    /// The law of the curve on its side of `t`; none on a point or a net with no direction.
    pub(super) fn law<'a>(&self, r: &'a ReadPiece<'a>, t: f64, side: Approach) -> Option<Law<'a>> {
        let whole = [r.extent.min(), r.extent.max()];
        let ax = &self.target.axes;
        let (over, net) = match r.curve {
            Curve::Line(_) => {
                let point = |p: Point3| {
                    let (x, y, z) = ax.local(p);
                    let mut q = ([x, y, z, 1.0], [0.0; 4]);
                    widen(&mut q, Off::of(self.target, abs(Vec3::new(p.x, p.y, p.z))));
                    q
                };
                (whole, Some(r.ends.map(point).to_vec()))
            }
            Curve::Nurbs(n) => {
                let (lo, hi, poles) = nurbs_curve::poles_beside(n, t, side)?;
                let net = poles
                    .iter()
                    .map(|&(p, h)| {
                        let (x, y, z) = ax.local(p);
                        let mut q = ([x * h, y * h, z * h, h], [0.0, 0.0, 0.0, 4.0 * EPS * h]);
                        widen(&mut q, Off::of(self.target, abs(Vec3::new(p.x, p.y, p.z))));
                        q
                    })
                    .collect();
                ([lo, hi], Some(net))
            }
            _ => (whole, None),
        };
        let length = if let Some(net) = &net {
            polygon(net)[1]
        } else {
            r.curve.length_bracket(r.extent, f64::MAX).ok()?.upper
        };
        (length > 0.0 && over[0] < over[1]).then_some(Law {
            curve: r.curve,
            over,
            net,
            length,
        })
    }

    /// The rounding of the law's point nearest to `p`, a point of a stretch that follows it.
    pub(super) fn law_off(&self, law: &Law<'_>, p: Point3) -> Option<Off> {
        let at = law.locate(self.target, p)?;
        let size = match law.curve {
            Curve::Nurbs(n) => {
                let [lo, hi] = law.over;
                let (_, _, poles) = nurbs_curve::poles_beside(n, 0.5 * (lo + hi), Approach::Above)?;
                nurbs_curve::size_of(&poles, p)
            }
            Curve::Line(_) => return None,
            c => {
                let over = Extent1d::new(law.over[0], law.over[1])?;
                rounding(&Path::of(c, &over)?.kind, at.abs())
            }
        };
        Some(Off::of(self.target, size))
    }

    /// Whether `a` up to its place `at_a` and `b` from its place `at_b`, the same point, are one law:
    /// the longer, continued over the shorter, is it, to rounding and to their points moved by `slack`.
    pub(super) fn one_law(
        &self,
        (a, at_a): (&Law<'_>, f64),
        (b, at_b): (&Law<'_>, f64),
        slack: f64,
    ) -> bool {
        self.fits((a, at_a), (b, at_b), slack).unwrap_or(false)
    }

    /// perf: whether the shorter of two laws ends out of the zone of the longer, continued, by far
    /// more than rounding: two laws, told without their nets.
    fn parts_far(&self, (a, at_a): (&Law<'_>, f64), (b, at_b): (&Law<'_>, f64)) -> Option<bool> {
        let ((long, from), (short, at), way) = if a.length >= b.length {
            ((a, at_a), (b, at_b), 1.0)
        } else {
            ((b, at_b), (a, at_a), -1.0)
        };
        let end = match &short.net {
            Some(_) => at + way,
            None => at + way * (short.over[1] - short.over[0]).min(1.0),
        };
        let (p, _) = short.at(self.target, end)?;
        let (start, velocity) = long.at(self.target, from)?;
        let guess = from + way * (p - start).length() / velocity.length();
        let near = nearest(|u| long.at(self.target, u), p, guess)?;
        let (q, _) = long.at(self.target, near)?;
        let o = self.target.axes.o;
        let size = p.length() + Vec3::new(o.x, o.y, o.z).length();
        Some((p - q).length() > self.tol + 65536.0 * EPS * size)
    }

    fn fits(
        &self,
        (a, at_a): (&Law<'_>, f64),
        (b, at_b): (&Law<'_>, f64),
        slack: f64,
    ) -> Option<bool> {
        // perf: two extents of one conic.
        if a.net.is_none() && at_a == at_b && a.curve == b.curve {
            return Some(true);
        }
        if self.parts_far((a, at_a), (b, at_b)) == Some(true) {
            return Some(false);
        }
        let (long, short) = if a.length >= b.length {
            (
                a.net_beside(self.target, at_a, true)?,
                b.net_beside(self.target, at_b, false)?,
            )
        } else {
            (
                b.net_beside(self.target, at_b, false)?,
                a.net_beside(self.target, at_a, true)?,
            )
        };
        let ((mut long, from), (mut short, _)) = (long, short);
        // perf: two extents of one span have one net.
        if long == short {
            return Some(true);
        }
        // The slack is what each point may have been moved by, so it grows as the law goes on.
        for q in long.iter_mut().chain(&mut short).filter(|_| slack > 0.0) {
            widen(
                q,
                Off {
                    height: slack,
                    point: slack,
                },
            );
        }
        let (start, speed) = net_at(&long, from)?;
        let place = |p: Option<&Hb>| p.and_then(placed).map(|(p, _)| p);
        let (p, q) = (place(short.first())?, place(short.last())?);
        let on = |p: Vec3, back: f64| {
            let guess = from + back * (p - start).length() / speed.length();
            nearest(|u| net_at(&long, u), p, guess)
        };
        let (lo, hi) = (on(p, -1.0)?, on(q, 1.0)?);
        if lo.partial_cmp(&hi) != Some(Ordering::Less) {
            return Some(false);
        }
        let mut over = restrict(&long, lo, hi);
        // The same curve may run at another rate between the same ends, by a projective change of
        // parameter: the short one's middle tells which.
        let (middle, _) = net_at(&short, 0.5)?;
        let at = nearest(|u| net_at(&long, u), middle, 0.5 * (lo + hi))?;
        let share = (at - lo) / (hi - lo);
        if share > 0.0 && share < 1.0 {
            let rate = share / (1.0 - share);
            let mut by = 1.0;
            for (p, e) in &mut over {
                for (p, e) in p.iter_mut().zip(e) {
                    *p *= by;
                    *e = up(*e * by);
                }
                by *= rate;
            }
        }
        Some(same_curve(&over, &short))
    }
}

/// Whether two nets give one point at each parameter, to their errors: `P w - Q v` is zero of the
/// homogeneous curves `(P, v)` and `(Q, w)`. Neither their degrees nor a common factor of a
/// curve's coordinates count.
fn same_curve(a: &[Hb], b: &[Hb]) -> bool {
    let (Some(p), Some(q)) = (a.len().checked_sub(1), b.len().checked_sub(1)) else {
        return false;
    };
    let binomials = |n: usize| -> Vec<f64> {
        let step = |c: &mut f64, k: usize| {
            let now = *c;
            *c *= (n - k) as f64 / (k + 1) as f64;
            Some(now)
        };
        (0..=n).scan(1.0, step).collect()
    };
    let (cp, cq) = (binomials(p), binomials(q));
    // Per coefficient of the product, its difference in each direction and what that may be.
    let mut sums = vec![([0.0; 3], [0.0; 3]); p + q + 1];
    for (i, ((x, ex), c)) in a.iter().zip(&cp).enumerate() {
        for (j, ((y, ey), d)) in b.iter().zip(&cq).enumerate() {
            let Some((sum, most)) = sums.get_mut(i + j) else {
                return false;
            };
            let share = c * d;
            let ([.., v], [.., ev], [.., w], [.., ew]) = (x, ex, y, ey);
            let points = x.iter().zip(ex).zip(y.iter().zip(ey));
            for ((s, m), ((x, ex), (y, ey))) in sum.iter_mut().zip(most).zip(points) {
                *s += share * (x * w - y * v);
                let size = (x * w).abs() + (y * v).abs();
                let error = ex * (w + ew) + x.abs() * ew + ey * (v.abs() + ev) + y.abs() * ev;
                *m += share * (error + 64.0 * EPS * size);
            }
        }
    }
    sums.iter()
        .all(|(sum, most)| sum.iter().zip(most).all(|(s, m)| s.abs() <= *m))
}

/// The parameter nearest to `p` on a law, by Newton's steps along its tangent from `u`, each halved
/// until it comes nearer.
fn nearest(at: impl Fn(f64) -> Option<(Vec3, Vec3)>, p: Vec3, u: f64) -> Option<f64> {
    let step = |(q, d): (Vec3, Vec3)| (p - q).dot(d) / d.length_squared();
    let here = at(u)?;
    let (mut best, mut far, mut by) = (u, (p - here.0).length(), step(here));
    for _ in 0..60 {
        let to = best + by;
        if to == best || !to.is_finite() {
            break;
        }
        match at(to).map(|here| ((p - here.0).length(), here)) {
            Some((now, here)) if now < far => (best, far, by) = (to, now, step(here)),
            _ => by *= 0.5,
        }
    }
    Some(best)
}

/// The net's point and velocity at `u`.
fn net_at(net: &[Hb], u: f64) -> Option<(Vec3, Vec3)> {
    let mut d: Vec<[f64; 4]> = net.iter().map(|(p, _)| *p).collect();
    let p = d.len().checked_sub(1).filter(|p| *p > 0)?;
    let mix = |a: &[f64; 4], b: &[f64; 4]| {
        let mut out = [0.0; 4];
        for ((o, a), b) in out.iter_mut().zip(a).zip(b) {
            *o = (1.0 - u) * a + u * b;
        }
        out
    };
    while d.len() > 2 {
        d = d
            .windows(2)
            .filter_map(|w| Some(mix(w.first()?, w.get(1)?)))
            .collect();
    }
    let (a, b) = (d.first()?, d.get(1)?);
    let [x, y, z, h] = mix(a, b);
    if h.is_nan() || h <= 0.0 {
        return None;
    }
    let at = Vec3::new(x / h, y / h, z / h);
    let side = |q: &[f64; 4]| Vec3::new(q[0], q[1], q[2]) - at * q[3];
    Some((at, (side(b) - side(a)) * (p as f64 / h)))
}

/// Adds a point's rounding to its error.
fn widen((p, e): &mut Hb, off: Off) {
    let h = p[3].abs();
    for (e, off) in e.iter_mut().zip([off.point, off.point, off.height]) {
        *e = up(*e + off * h);
    }
}

/// A homogeneous point's place and its error there; none where its weight may be zero.
fn placed(&([x, y, z, h], [ex, ey, ez, eh]): &Hb) -> Option<(Vec3, Vec3)> {
    let least = h - eh;
    if least.is_nan() || least <= 0.0 {
        return None;
    }
    let one = |x: f64, e: f64| {
        let q = x / h;
        (q, up((e + q.abs() * eh) / least + 2.0 * EPS * q.abs()))
    };
    let ((x, ex), (y, ey), (z, ez)) = (one(x, ex), one(y, ey), one(z, ez));
    Some((Vec3::new(x, y, z), Vec3::new(ex, ey, ez)))
}

/// Whether the point is within the zone whatever its error.
fn within(&([_, _, z, h], [_, _, ez, eh]): &Hb, tol: f64) -> bool {
    h > eh && z.abs() + ez <= tol * (h - eh)
}

/// Whether the point is out of the zone whatever its error.
fn beyond(&([_, _, z, h], [_, _, ez, eh]): &Hb, tol: f64) -> bool {
    h > eh && z.abs() - ez > tol * (h + eh)
}

/// The length of the curve of a net: the chord bounds it from below and the polygon from above.
fn polygon(net: &[Hb]) -> [f64; 2] {
    let apart = |a: &Hb, b: &Hb| {
        let ((p, ep), (q, eq)) = (placed(a)?, placed(b)?);
        let (d, e) = ((p - q).length(), (ep + eq).length());
        Some([(d - e) * (1.0 - 8.0 * EPS), (d + e) * (1.0 + 8.0 * EPS)])
    };
    let most = net
        .iter()
        .zip(net.iter().skip(1))
        .map(|(a, b)| apart(a, b).map_or(f64::INFINITY, |d| d[1]))
        .fold(0.0, |s, d| up(s + d));
    let least = net.first().zip(net.last()).and_then(|(a, b)| apart(a, b));
    [least.map_or(0.0, |d| d[0].max(0.0)), most]
}

/// [`polygon`], halved until the two agree to 1e-9 of the length, or no longer come nearer.
fn length(net: &[Hb], work: &mut Work<'_>) -> Result<[f64; 2], SurfaceError> {
    let whole = polygon(net);
    let width = 1e-9 * whole[1];
    let mut cells = vec![(net.to_vec(), whole, width, 12_u32)];
    let mut sum = [0.0, 0.0];
    while let Some((net, [lo, hi], width, depth)) = cells.pop() {
        if hi - lo <= width || depth == 0 || !hi.is_finite() {
            sum = [sum[0] + lo, up(sum[1] + hi)];
            continue;
        }
        work.step()?;
        let halves = [(0.0, 0.5), (0.5, 1.0)].map(|(a, b)| {
            let net = restrict(&net, a, b);
            let l = polygon(&net);
            (net, l)
        });
        let [(_, l), (_, r)] = &halves;
        if l[1] - l[0] + r[1] - r[0] > 0.5 * (hi - lo) {
            // The error of the points, not the bend, holds them apart.
            sum = [
                sum[0] + lo.max(l[0] + r[0]),
                up(sum[1] + hi.min(l[1] + r[1])),
            ];
            continue;
        }
        cells.extend(halves.map(|(net, l)| (net, l, 0.5 * width, depth - 1)));
    }
    Ok([sum[0] * (1.0 - 1e-12), sum[1]])
}
