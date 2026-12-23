// Written for solidcorex. Apache-2.0.
//! The sharp line where one rolled round crosses itself (row `PF7108`).
//!
//! Where the ball's centre curve bends tighter than the ball along part of a run, the round
//! folds: an oval of its strip, between the two rails, lies inside other balls. The round's
//! outside is the strip less a wider oval, whose two halves are one curve in space: the
//! crease. It ends at two points where the two halves meet, and past them the round is
//! smooth.
//!
//! With `c(s)` the centre and `g(s, X) = |X - c(s)|^2 - r^2` (derivatives in `s`, `X` fixed) a
//! point of the round has `g = g' = 0`. A point of the crease has them at two stations
//! `m - d` and `m + d`; divided through by `d` those four conditions are ([`Centres::contact`])
//! the mean of `g` at the two stations, and the means between them of `g'`, of `g''`, and of
//! `g'''` weighted by `(1 - x^2) / 2`, each zero. They are smooth in `q = d^2`, and at `q = 0`
//! are the end's own conditions `g = g' = g'' = g''' / 3 = 0`, so the line is marched from
//! one end to the other through a system whose only solutions with equal stations are its ends.
//!
//! The face is cut in two along one line across it ([`cut`]): the ball's circle from one rail
//! to the crease's near end, the crease, and the ball's circle from its far end to the other
//! rail.
//!
//! **The ends.** At an end the ball's section stands still, so the written net's own fit
//! decides which way it faces there, and a cut to the end itself leaves a reversed speck of the
//! net beside it (row `PF7108`). The cut therefore stops short of the ends, where its images
//! part by a small known distance ([`opened`]), and each runs on along its own direction to
//! where the two meet, clear of the fold by two thirds of its depth ([`knots`]). What that
//! moves the edge off the two images is inside the bound recorded on it.
//!
//! **What is proved of the net**: that the crease's edge is within its recorded bound of both
//! images; from the net's own bounds over boxes, that its normal nowhere on a kept part turns from
//! the ball's ([`one_facing`]), and that a kept part beside each tip is one to one
//! ([`one_sheet`]). **What is sampled** (`Owed::BallsCover`): that the fold is one oval with
//! these two ends, that no ball covers a kept part, and that the removed part is covered
//! ([`exposed`]).

mod sampled;

use std::convert::Infallible;
use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, UseGeom, VertexId,
    VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{DecisionSite, Mark, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::matrix::Matrix;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{Blend, FeetNear, Section, Size, StationCache};
use scx_surface::{BlendSurface, Definition, Surface};

use crate::TraceError;
use crate::geom::GeomError;
use crate::trace::Run;

/// The stations the centre curve is read through.
const NODES: usize = 48;
/// The stations marched to bracket them.
const MARCH: usize = 64;
/// The derivatives of the centre curve kept: the crease's own derivative reads the fifth.
const DERIVS: usize = 6;
/// The stations of each half of the fold's oval its ends are looked for between.
const OVAL: usize = 64;
/// The march's step, in ball radii.
const STEP: f64 = 0.05;
/// The most steps of a march.
const STEPS: usize = 4096;
/// The boxes each polynomial piece of the cut is read over.
const PARTS: u32 = 32;
/// Gauss's nodes and weights on `[-1, 1]`, eight of them (one half).
const GAUSS: [[f64; 2]; 4] = [
    [0.183_434_642_495_649_8, 0.362_683_783_378_362],
    [0.525_532_409_916_329, 0.313_706_645_877_887_3],
    [0.796_666_477_413_626_7, 0.222_381_034_453_374_5],
    [0.960_289_856_497_536_3, 0.101_228_536_290_376_3],
];

const ZERO: Vec3 = Vec3::new(0.0, 0.0, 0.0);
const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

/// Why a folded round is given no crease.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum NoCrease {
    /// The centre curve is not had, or not one way along the run's chord.
    Centres,
    /// The fold's oval has not two ends, or reaches an end of the run.
    Ends,
    /// The march does not arrive at the other end.
    March,
    /// The crease is not within the tolerance of the net at both its images.
    Fit,
    /// The face is not one strip between two rails.
    Face,
    /// The net's bounds do not show a kept part one sheet facing one way.
    Turned,
    /// A ball covers a point of a kept part, or the removed part is not covered.
    Covered,
    /// The budget ran out, or the search was stopped.
    Halt(TraceError),
}

/// The stop's or the budget's end, as the trace names it.
fn halted(stop: &Stop) -> Result<(), NoCrease> {
    stop.check()
        .map_err(|_| NoCrease::Halt(TraceError::Stopped))
}

/// The ball's centre along a run, in its own parameter `s` (its reach along the run's chord),
/// with its derivatives.
#[derive(Debug)]
pub(crate) struct Centres {
    origin: Point3,
    along: Vec3,
    span: [f64; 2],
    radius: f64,
    /// The Chebyshev coefficients of each derivative over `span`.
    series: [Vec<Vec3>; DERIVS],
    /// Stations of the spine: `s`, the spine's `t` and the feet's parameters.
    stations: Vec<(f64, f64, [Point2; 2])>,
    /// The solved centre at each of them.
    marks: Vec<Ball>,
}

/// A point of the crease: where, its stations' middle and the square of half their distance.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Meet {
    at: Point3,
    m: f64,
    q: f64,
}

/// A ball of a run: its centre from the origin, and its radius.
#[derive(Debug, Clone, Copy)]
struct Ball {
    centre: Vec3,
    radius: f64,
}

/// Another round near a folded one: its balls in order, and points of it, foot to foot.
type Near = (Vec<Ball>, Vec<Vec3>);

/// A piece of a round written in several faces: its ball and the spine parameters it spans.
type Piece<'a> = (&'a Blend, [f64; 2]);

/// The stations of `blend` at [`MARCH`] equal steps of `[t0, t1]`, in order.
fn marched_stations(
    blend: &Blend,
    [t0, t1]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FeetNear>, NoCrease> {
    budget
        .charge(MARCH as u64)
        .map_err(|x| NoCrease::Halt(TraceError::Exhausted(x)))?;
    let at = |k: usize| t0 + (t1 - t0) * k as f64 / MARCH as f64;
    let mid = blend
        .station_in(at(MARCH / 2), &mut StationCache::new())
        .map_err(|_| NoCrease::Centres)?
        .near();
    let mut read = vec![mid];
    for up in [true, false] {
        let mut seed = mid.uv;
        for i in 1..=MARCH / 2 {
            halted(stop)?;
            let k = if up { MARCH / 2 + i } else { MARCH / 2 - i };
            let s = blend
                .feet_settled_from(at(k), seed)
                .map_err(|_| NoCrease::Centres)?;
            seed = s.uv;
            read.push(s);
        }
    }
    read.sort_by(|a, b| a.t.total_cmp(&b.t));
    Ok(read)
}

/// How far outside the balls of `marks`, a run's in order, the point `x` stands (below zero:
/// how deep inside one): the least at the marks, and between the neighbours of each local
/// least a ball could reach past, on the quartic through the five marks about it.
///
/// Sampled: a least that two neighbouring marks do not show is not seen (`Owed::BallsCover`).
// perf: the quartic is read only beside a ball that comes near
fn outside(marks: &[Ball], x: Vec3) -> f64 {
    let off = |m: &Ball| (x - m.centre).length() - m.radius;
    let read: Vec<f64> = marks.iter().map(off).collect();
    let mut least = f64::INFINITY;
    for (k, &g) in read.iter().enumerate() {
        let before = k.checked_sub(1);
        if before.and_then(|i| read.get(i)).is_some_and(|b| *b < g)
            || read.get(k + 1).is_some_and(|a| *a < g)
        {
            continue;
        }
        least = least.min(g);
        let first = k.saturating_sub(2).min(marks.len().saturating_sub(5));
        let Some(near) = marks.get(first..first + 5) else {
            continue;
        };
        let step = near
            .windows(2)
            .filter_map(|w| match w {
                [a, b] => Some((b.centre - a.centre).length()),
                _ => None,
            })
            .fold(0.0, f64::max);
        if g > step {
            continue;
        }
        let y = (k - first) as f64;
        let between = [(y - 1.0).max(0.0), (y + 1.0).min(4.0)];
        least = least.min(closed_on(between, |y| off(&through(near, y))));
    }
    least
}

/// The ball at `y` on the polynomial through `near`, one a unit from `0`.
fn through(near: &[Ball], y: f64) -> Ball {
    let mut out = Ball {
        centre: ZERO,
        radius: 0.0,
    };
    for (i, m) in near.iter().enumerate() {
        let w = (0..near.len())
            .filter(|j| *j != i)
            .map(|j| (y - j as f64) / (i as f64 - j as f64))
            .product::<f64>();
        out.centre += m.centre * w;
        out.radius += m.radius * w;
    }
    out
}

/// The crease as marched: its points and their directions in `(X, m, q)`, end to end.
type March = Vec<(Meet, [f64; 5])>;

impl Centres {
    /// The centre curve of `blend`'s ball of `radius` over the spine parameters `over`.
    pub(crate) fn of(
        blend: &Blend,
        [t0, t1]: [f64; 2],
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NoCrease> {
        budget
            .charge(8 * NODES as u64)
            .map_err(|x| NoCrease::Halt(TraceError::Exhausted(x)))?;
        let read: Vec<_> = marched_stations(blend, [t0, t1], budget, stop)?
            .into_iter()
            .map(|s| (s.t, s.centre, s.uv))
            .collect();
        let (first, last) = (
            read.first().ok_or(NoCrease::Centres)?.1,
            read.last().ok_or(NoCrease::Centres)?.1,
        );
        let along = (last - first)
            .normalized()
            .ok_or(NoCrease::Centres)?
            .as_vec();
        let stations: Vec<_> = read
            .iter()
            .map(|&(t, c, uv)| ((c - first).dot(along), t, uv))
            .collect();
        if !stations.is_sorted_by(|a, b| a.0 < b.0) {
            return Err(NoCrease::Centres);
        }
        let span = [
            stations.first().ok_or(NoCrease::Centres)?.0,
            stations.last().ok_or(NoCrease::Centres)?.0,
        ];
        let marks = read
            .iter()
            .map(|r| Ball {
                centre: r.1 - ORIGIN,
                radius,
            })
            .collect();
        let mut found = Self {
            origin: first,
            along,
            span,
            radius,
            series: Default::default(),
            stations,
            marks,
        };
        let mut nodes = Vec::with_capacity(NODES);
        for j in 0..NODES {
            halted(stop)?;
            let x = fmath::cos(PI * (j as f64 + 0.5) / NODES as f64);
            let s = 0.5 * (span[0] + span[1]) + 0.5 * (span[1] - span[0]) * x;
            nodes.push(found.station(blend, s).ok_or(NoCrease::Centres)?.1 - ORIGIN);
        }
        let mut series: Vec<Vec3> = (0..NODES)
            .map(|k| {
                let sum = nodes.iter().enumerate().fold(ZERO, |a, (j, c)| {
                    a + *c * fmath::cos(PI * k as f64 * (j as f64 + 0.5) / NODES as f64)
                });
                sum * (if k == 0 { 1.0 } else { 2.0 } / NODES as f64)
            })
            .collect();
        // the coefficients past the solves' rounding only roughen the high derivatives: what the
        // last quarter still holds is that rounding, and the series ends where it is reached
        let floor = series
            .iter()
            .skip(NODES - NODES / 4)
            .fold(0.0_f64, |a, c| a.max(c.length()));
        let kept = series
            .iter()
            .rposition(|c| c.length() > 4.0 * floor)
            .map_or(1, |k| k + 1);
        series.truncate(kept.max(DERIVS + 1));
        for slot in &mut found.series {
            let next = differentiated(&series, 2.0 / (span[1] - span[0]));
            *slot = core::mem::replace(&mut series, next);
        }
        Ok(found)
    }

    /// Whether the edge's normal planes meet before the centre at a marched station
    /// (`Tracer::folds`, its formula): the march of the rails stops there.
    fn planes_meet(&self, blend: &Blend) -> bool {
        self.stations.iter().any(|&(s, t, _)| {
            let j = blend.spine().jet::<2>(t, Approach::Above);
            let [d1, d2] = j.d;
            let [c, ..] = self.at(s);
            let g = d1.length_squared() - (ORIGIN + c - j.point).dot(d2);
            g.is_nan() || g <= 0.0
        })
    }

    /// The spine's parameter, the centre and the rate `dt/ds` where the centre is at `s`.
    fn station(&self, blend: &Blend, s: f64) -> Option<(f64, Point3, f64)> {
        let i = self
            .stations
            .partition_point(|p| p.0 < s)
            .clamp(1, self.stations.len() - 1);
        let (&(mut s0, mut t0, uv), &(mut s1, mut t1, _)) =
            (self.stations.get(i - 1)?, self.stations.get(i)?);
        let rate = (t1 - t0) / (s1 - s0);
        let mut seed = uv;
        let mut best: Option<(f64, f64, Point3)> = None;
        for _ in 0..24 {
            let t = t0 + (s - s0) * (t1 - t0) / (s1 - s0);
            let n = blend.feet_settled_from(t, seed).ok()?;
            seed = n.uv;
            let got = (n.centre - self.origin).dot(self.along);
            let off = (got - s).abs();
            if best.is_some_and(|b| b.0 <= off) {
                break;
            }
            best = Some((off, t, n.centre));
            // the secant through the new station and the nearer of the two kept
            if (s0 - s).abs() > (s1 - s).abs() {
                (s0, t0) = (got, t);
            } else {
                (s1, t1) = (got, t);
            }
            if off == 0.0 || s0 == s1 {
                break;
            }
        }
        let (_, t, c) = best?;
        // the rate, from stations a hundredth of the marched ones' spacing either side
        let h = 1e-2 * (self.span[1] - self.span[0]) / MARCH as f64 * rate;
        let a = blend.feet_settled_from(t - h, seed).ok()?;
        let b = blend.feet_settled_from(t + h, seed).ok()?;
        Some((t, c, 2.0 * h / (b.centre - a.centre).dot(self.along)))
    }

    /// The centre, from the origin, and its derivatives at `s`.
    fn at(&self, s: f64) -> [Vec3; DERIVS] {
        let [a, b] = self.span;
        let x = (2.0 * s - a - b) / (b - a);
        self.series.each_ref().map(|c| clenshaw(c, x))
    }

    /// `g` and its derivatives at `s` for the point `x`, with the centre's.
    fn g(&self, s: f64, x: Vec3) -> ([Vec3; DERIVS], [f64; DERIVS]) {
        let c = self.at(s);
        let [c0, c1, c2, c3, c4, c5] = c;
        let u = x - c0;
        let r = self.radius;
        (
            c,
            [
                u.dot(u) - r * r,
                -2.0 * u.dot(c1),
                2.0 * (c1.dot(c1) - u.dot(c2)),
                2.0 * (3.0 * c1.dot(c2) - u.dot(c3)),
                2.0 * (3.0 * c2.dot(c2) + 4.0 * c1.dot(c3) - u.dot(c4)),
                2.0 * (10.0 * c2.dot(c3) + 5.0 * c1.dot(c4) - u.dot(c5)),
            ],
        )
    }

    /// The four contact conditions at `z` and their derivatives in `(X, m, q)` (module docs).
    fn contact(&self, z: &Meet) -> ([f64; 4], [[f64; 5]; 4]) {
        let d = z.q.max(0.0).sqrt();
        let x = z.at - ORIGIN;
        let mut h = [0.0; 4];
        let mut j = [[0.0; 5]; 4];
        let mut add = |i: usize, w: f64, v: f64, dx: Vec3, dm: f64, dq: f64| {
            if let (Some(h), Some(j)) = (h.get_mut(i), j.get_mut(i)) {
                *h += w * v;
                for (slot, by) in j.iter_mut().zip([dx.x, dx.y, dx.z, dm, dq]) {
                    *slot += w * by;
                }
            }
        };
        for side in [-1.0, 1.0] {
            let ([c0, ..], [g0, g1, ..]) = self.g(z.m + side * d, x);
            add(0, 0.5, g0, (x - c0) * 2.0, g1, 0.0);
            for [a, w] in GAUSS {
                let a = side * a;
                let ([_, c1, c2, c3, ..], [_, g1, g2, g3, g4, g5]) = self.g(z.m + a * d, x);
                let b = 1.0 - a * a;
                add(0, 0.25 * w, 0.0, ZERO, 0.0, g2);
                add(1, 0.5 * w, g1, c1 * -2.0, g2, 0.25 * b * g3);
                add(2, 0.5 * w, g2, c2 * -2.0, g3, 0.25 * b * g4);
                add(3, 0.25 * w * b, g3, c3 * -2.0, g4, 0.125 * b * g5);
            }
        }
        (h, j)
    }

    /// The angle from the centre curve's bend, either way, at which the round at `s` stops
    /// moving forward, with the frame it is read in; `None` where it does not fold there.
    fn fold(&self, s: f64) -> Option<(f64, Vec3, Vec3)> {
        let [_, c1, c2, ..] = self.at(s);
        let t = c1.normalized()?.as_vec();
        let e = (c2 - t * c2.dot(t)).normalized()?.as_vec();
        let x = c1.dot(c1) / (self.radius * c2.dot(e));
        (x < 1.0 && x > 0.0).then(|| (fmath::acos(x), e, t.cross(e)))
    }

    /// Whether the round folds at one of the steps [`Self::ends`] looks at.
    fn folds(&self) -> bool {
        let [a, b] = self.span;
        let n = 16 * OVAL;
        (0..=n).any(|k| self.fold(a + (b - a) * k as f64 / n as f64).is_some())
    }

    /// The fold's two ends: the zeros of `g'''` round the oval where `g'' = 0`, each with
    /// `g'''' > 0`.
    pub(crate) fn ends(&self) -> Result<[Meet; 2], NoCrease> {
        let [a, b] = self.span;
        let n = 16 * OVAL;
        let at = |k: usize| a + (b - a) * k as f64 / n as f64;
        let folded: Vec<usize> = (0..=n).filter(|&k| self.fold(at(k)).is_some()).collect();
        let (Some(&k0), Some(&k1)) = (folded.first(), folded.last()) else {
            return Err(NoCrease::Ends);
        };
        if k0 == 0 || k1 == n || folded.len() != k1 - k0 + 1 {
            return Err(NoCrease::Ends);
        }
        let edge = |mut out: f64, mut inn: f64| {
            for _ in 0..60 {
                let m = 0.5 * (out + inn);
                if self.fold(m).is_some() {
                    inn = m;
                } else {
                    out = m;
                }
            }
            inn
        };
        let (lo, hi) = (edge(at(k0 - 1), at(k0)), edge(at(k1 + 1), at(k1)));
        // round the oval: up one half and down the other
        let round = |x: f64| -> Option<(f64, f64, f64, Vec3)> {
            let s = 0.5 * (lo + hi) - 0.5 * (hi - lo) * fmath::cos(x);
            let s = s.clamp(lo, hi);
            let (th, e, f) = self.fold(s)?;
            let th = if x % (2.0 * PI) <= PI { th } else { -th };
            let [c, ..] = self.at(s);
            let p = c + (e * fmath::cos(th) + f * fmath::sin(th)) * self.radius;
            let (_, [_, _, _, g3, g4, _]) = self.g(s, p);
            Some((s, g3, g4, p))
        };
        let x = |k: usize| PI * (k as f64 + 0.5) / OVAL as f64;
        let mut found = Vec::new();
        for k in 0..2 * OVAL {
            let (mut x0, mut x1) = (x(k), x(k + 1));
            let (Some(g0), Some(g1)) = (round(x0), round(x1)) else {
                return Err(NoCrease::Ends);
            };
            let up = g0.1 > 0.0;
            if up == (g1.1 > 0.0) {
                continue;
            }
            for _ in 0..60 {
                let m = 0.5 * (x0 + x1);
                if round(m).is_some_and(|g| (g.1 > 0.0) == up) {
                    x0 = m;
                } else {
                    x1 = m;
                }
            }
            let (s, _, g4, p) = round(x0).ok_or(NoCrease::Ends)?;
            if g4.is_nan() || g4 <= 0.0 {
                return Err(NoCrease::Ends);
            }
            found.push(Meet {
                at: ORIGIN + p,
                m: s,
                q: 0.0,
            });
        }
        <[Meet; 2]>::try_from(found).map_err(|_| NoCrease::Ends)
    }

    /// The scale of `(X, m, q)` the march steps in.
    fn scale(&self) -> [f64; 5] {
        let r = self.radius;
        [r, r, r, r, r * r]
    }

    /// The direction of the line at `z`, unit in the march's scale, on the side of `like`.
    fn heading(&self, z: &Meet, like: &[f64; 5]) -> Option<[f64; 5]> {
        let (_, j) = self.contact(z);
        let v = self.solved(&j, like, [0.0; 4], 1.0)?;
        let n = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        Some(v.map(|x| x / n))
    }

    /// `x` with `J S x = b` and `row . x = c`, `S` the march's scale.
    fn solved(&self, j: &[[f64; 5]; 4], row: &[f64; 5], b: [f64; 4], c: f64) -> Option<[f64; 5]> {
        let mut m = Vec::with_capacity(25);
        let mut rhs = Vec::with_capacity(5);
        for (r, b) in j.iter().zip(b) {
            let r: Vec<f64> = r.iter().zip(self.scale()).map(|(a, s)| a * s).collect();
            // each condition by its own size
            let big = r.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
            m.extend(r.iter().map(|x| x / big));
            rhs.push(b / big);
        }
        m.extend(row);
        rhs.push(c);
        let x = Matrix::from_row_major(5, 5, m)
            .ok()?
            .solve_linear_system(&rhs)
            .ok()?
            .x;
        let x = <[f64; 5]>::try_from(x).ok()?;
        x.iter().all(|x| x.is_finite()).then_some(x)
    }

    /// `z` put on the line, in the plane through it square to `row` (in the march's scale).
    fn corrected(&self, mut z: Meet, row: &[f64; 5]) -> Option<Meet> {
        let mut last = f64::INFINITY;
        for _ in 0..20 {
            let (h, j) = self.contact(&z);
            let x = self.solved(&j, row, h.map(|h| -h), 0.0)?;
            z = self.moved(&z, &x, 1.0);
            let by = x.iter().map(|x| x * x).sum::<f64>().sqrt();
            // to the rounding of the system: the step no longer falls
            if by >= last {
                return (by < 1e-9).then_some(z);
            }
            last = by;
        }
        None
    }

    fn moved(&self, z: &Meet, by: &[f64; 5], h: f64) -> Meet {
        let r = self.radius * h;
        let [x, y, w, m, q] = *by;
        Meet {
            at: z.at + Vec3::new(x, y, w) * r,
            m: z.m + m * r,
            q: z.q + q * r * self.radius,
        }
    }

    /// The line from `from` to `to`, its two ends (module docs).
    pub(crate) fn marched(&self, [from, to]: [Meet; 2], stop: &Stop) -> Result<March, NoCrease> {
        let off = |z: &Meet| (to.at - z.at).length() / self.radius;
        let mut dir = self
            .heading(&from, &[0.0, 0.0, 0.0, 0.0, 1.0])
            .ok_or(NoCrease::March)?;
        let mut out = vec![(from, dir)];
        let mut z = from;
        for _ in 0..STEPS {
            halted(stop)?;
            let ahead = self.moved(&z, &dir, STEP);
            let next = if ahead.q > 0.0 {
                Some(self.corrected(ahead, &dir).ok_or(NoCrease::March)?).filter(|n| n.q > 0.0)
            } else {
                None
            };
            let Some(next) = next else {
                // the step passes an end: solved onto it with the stations equal, it must be
                // the other one found on the oval
                let [.., dq] = dir;
                let h = -z.q / (dq * self.radius * self.radius);
                let mut end = self.moved(&z, &dir, h);
                end.q = 0.0;
                let end = self
                    .corrected(end, &[0.0, 0.0, 0.0, 0.0, 1.0])
                    .ok_or(NoCrease::March)?;
                if !(off(&end) < 1e-6 && out.len() > 1) {
                    return Err(NoCrease::March);
                }
                let last = self.heading(&to, &dir).ok_or(NoCrease::March)?;
                out.push((to, last));
                return Ok(out);
            };
            dir = self.heading(&next, &dir).ok_or(NoCrease::March)?;
            z = next;
            out.push((z, dir));
        }
        Err(NoCrease::March)
    }
}

impl Centres {
    /// The least of `f` over the stations in `[a, b]`: read at the marched ones' spacing, each
    /// local least (an end's too) then closed on by golden section between its neighbours.
    ///
    /// Sampled: a least that two neighbouring stations do not show is not seen
    /// (`Owed::BallsCover`).
    fn least(&self, [a, b]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
        if a >= b {
            return f64::INFINITY;
        }
        let n = ((b - a) / (self.span[1] - self.span[0]) * MARCH as f64)
            .ceil()
            .max(4.0) as usize;
        let at = |k: usize| a + (b - a) * k as f64 / n as f64;
        let read: Vec<f64> = (0..=n).map(|k| f(at(k))).collect();
        let mut least = f64::INFINITY;
        for (k, &g) in read.iter().enumerate() {
            let before = k.checked_sub(1);
            if before.and_then(|i| read.get(i)).is_some_and(|b| *b < g)
                || read.get(k + 1).is_some_and(|a| *a < g)
            {
                continue;
            }
            least = least.min(g);
            let (lo, hi) = (at(before.unwrap_or(k)), at((k + 1).min(n)));
            least = least.min(closed_on([lo, hi], &f));
        }
        least
    }

    /// `g` alone at `s` for the point `x`.
    fn off(&self, s: f64, x: Vec3) -> f64 {
        let [a, b] = self.span;
        let [c, ..] = &self.series;
        let u = x - clenshaw(c, (2.0 * s - a - b) / (b - a));
        u.dot(u) - self.radius * self.radius
    }

    /// The least over the run of `g(u, X) / (u - s)^2` for a point `x` the ball at `s`
    /// touches: above zero, no other ball of the run covers `x`. Within three marched steps of
    /// `s` it is the mean of `g''` between weighted by `1 - y` (no difference of near values).
    fn clear_of(&self, x: Vec3, s: f64) -> f64 {
        let [a, b] = self.span;
        let by = 3.0 * (b - a) / MARCH as f64;
        let near = (0..=12)
            .map(|k| s + by * (f64::from(k) / 6.0 - 1.0))
            .filter(|u| (a..=b).contains(u))
            .map(|u| {
                GAUSS
                    .iter()
                    .flat_map(|[y, w]| [[0.5 - 0.5 * y, 0.5 * w], [0.5 + 0.5 * y, 0.5 * w]])
                    .map(|[y, w]| {
                        let (_, [_, _, g2, ..]) = self.g(s + y * (u - s), x);
                        w * (1.0 - y) * g2
                    })
                    .sum::<f64>()
            })
            .fold(f64::INFINITY, f64::min);
        let r = self.radius;
        self.stations
            .iter()
            .zip(&self.marks)
            .filter(|((u, ..), _)| (u - s).abs() > by)
            .map(|((u, ..), c)| ((x - c.centre).length_squared() - r * r) / ((u - s) * (u - s)))
            .fold(near, f64::min)
    }

    /// The least of the fourth derivative of `g` between and beside the two stations of the
    /// crease's point `z`: above zero, `g / ((u - a)^2 (u - b)^2)`, a value of that over 24
    /// there, is too, and neither contact's neighbours cover the point; and the least of `g`
    /// over the rest of the run.
    fn clear_of_both(&self, z: &Meet) -> [f64; 2] {
        let x = z.at - ORIGIN;
        let [a, b] = self.span;
        let d = z.q.max(0.0).sqrt();
        let by = d.max((b - a) / MARCH as f64);
        let (lo, hi) = ((z.m - d - by).max(a), (z.m + d + by).min(b));
        let near = self.least([lo, hi], |u| {
            let (_, [.., g4, _]) = self.g(u, x);
            g4
        });
        let rest = self
            .least([a, lo], |u| self.off(u, x))
            .min(self.least([hi, b], |u| self.off(u, x)));
        [near, rest]
    }

    /// The reach of the ball solved at the spine's `t`.
    fn reach_solved(&self, blend: &Blend, t: f64) -> Option<f64> {
        let seed = self
            .stations
            .iter()
            .min_by(|a, b| (a.1 - t).abs().total_cmp(&(b.1 - t).abs()))?
            .2;
        let c = blend.feet_settled_from(t, seed).ok()?.centre;
        Some((c - self.origin).dot(self.along))
    }

    /// The point of the ball at `s` nearest `x`.
    fn on_ball(&self, s: f64, x: Vec3) -> Option<Vec3> {
        let [c, c1, ..] = self.at(s);
        let along = c1.normalized()?.as_vec();
        let u = x - c;
        let n = (u - along * u.dot(along)).normalized()?.as_vec();
        Some(c + n * self.radius)
    }
}

/// What the balls of a pass leave of a round cut along its crease.
#[derive(Debug)]
struct Exposed {
    /// The least of [`Centres::clear_of`] over the kept parts' points: above zero.
    kept: f64,
    /// The least of [`Centres::clear_of_both`] over the crease's: both above zero.
    crease: [f64; 2],
    /// The greatest over the removed part's points of the least `g`: below zero, each is
    /// inside another ball of the run.
    removed: f64,
    /// The least `g` of the kept parts' points in any other run's balls, in mm deep.
    others: f64,
    /// The least `g` of the other rounds' points in this run's, in mm deep.
    inside: f64,
}

impl Exposed {
    /// Whether the cut round is the balls' outside: a kept point no ball of its own run
    /// covers, the crease's both contacts apart from every other ball, each removed point
    /// inside one, and no other run's ball deeper over the kept parts, or this one's over
    /// theirs, than `tol`, the runs' joints sharing a ball.
    fn holds(&self, tol: f64) -> bool {
        let [near, rest] = self.crease;
        self.kept > 0.0
            && near > 0.0
            && rest > 0.0
            && self.removed < 0.0
            && self.others >= -tol
            && self.inside >= -tol
    }
}

/// Reads the balls of `centres`' run and of `others` against the round `net` cut at `images`.
fn exposed(
    (centres, blend): (&Centres, &Blend),
    (net, turn): (&NurbsSurface<3>, f64),
    [u0, u1]: [f64; 2],
    rails: Extent1d,
    (images, over): ([&Curve2; 2], Extent1d),
    line: &March,
    others: &[Near],
) -> Option<Exposed> {
    let of = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
    let mut out = Exposed {
        kept: f64::INFINITY,
        crease: [f64::INFINITY; 2],
        removed: f64::NEG_INFINITY,
        others: f64::INFINITY,
        inside: f64::INFINITY,
    };
    // the stations the crease's images take at `v`: the removed part lies between them
    let [low, high] = if turn > 0.0 {
        images
    } else {
        [images[1], images[0]]
    };
    let (v0, v1) = (low.point(over.min()).y, low.point(over.max()).y);
    let at = |c: &Curve2, v: f64| {
        let (mut lo, mut hi) = (over.min(), over.max());
        for _ in 0..50 {
            let m = 0.5 * (lo + hi);
            if c.point(m).y < v { lo = m } else { hi = m }
        }
        c.point(0.5 * (lo + hi)).x
    };
    let columns = (0..=48)
        .map(|i| {
            let u = u0 + (u1 - u0) * f64::from(i) / 48.0;
            Some((u, centres.reach_solved(blend, u * turn)?))
        })
        .collect::<Option<Vec<_>>>()?;
    let mut points = Vec::new();
    for k in 0..=32 {
        let v = rails.min() + rails.length() * f64::from(k) / 32.0;
        let gap = (v0 < v && v < v1).then(|| (at(low, v), at(high, v)));
        for &(u, s) in &columns {
            let x = of(net.jet::<1>([u, v], [Approach::Above; 2]).ok()?.point());
            let x = centres.on_ball(s, x)?;
            if gap.is_some_and(|(a, b)| a < u && u < b) {
                out.removed = out.removed.max(outside(&centres.marks, x));
            } else {
                out.kept = out.kept.min(centres.clear_of(x, s));
                points.push(x);
            }
        }
    }
    for (z, _) in line {
        let [near, rest] = centres.clear_of_both(z);
        out.crease = [out.crease[0].min(near), out.crease[1].min(rest)];
        points.push(z.at - ORIGIN);
    }
    for (c, theirs) in others {
        for x in &points {
            out.others = out.others.min(outside(c, *x));
        }
        for x in theirs {
            out.inside = out.inside.min(outside(&centres.marks, *x));
        }
    }
    Some(out)
}

/// The balls of the other runs of the pass that come near `centres`' run, each run with points of
/// its round, foot to foot.
fn beside(
    centres: &Centres,
    this: &Run,
    (runs, rest): (&[&Run], &[Piece<'_>]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Near>, NoCrease> {
    let mut out = Vec::new();
    // each run where its ball touches both faces; this round's own edge by its pieces
    let theirs = runs
        .iter()
        .filter(|r| !r.pieces().same(this.pieces()))
        .map(|r| {
            let [[a0, a1], [b0, b1]] = r.rails();
            (r.blend(), [a0.max(b0), a1.min(b1)])
        });
    for (blend, along) in theirs.chain(rest.iter().copied()) {
        if blend.section() != Section::Circle || along[0] >= along[1] {
            continue;
        }
        let read = marched_stations(blend, along, budget, stop)?;
        let marks: Vec<Ball> = read
            .iter()
            .map(|s| Ball {
                centre: s.centre - ORIGIN,
                radius: s.offsets[0].abs(),
            })
            .collect();
        // runs whose marked balls all stand a diameter clear of each other share no point
        let near = |m: &Ball| {
            centres
                .marks
                .iter()
                .any(|c| (c.centre - m.centre).length() < 2.0 * (c.radius + m.radius))
        };
        if !marks.iter().any(near) {
            continue;
        }
        let mut points = Vec::new();
        for s in &read {
            let [a, b] = s.feet.map(|p| p - s.centre);
            let w = fmath::atan2(a.cross(b).length(), a.dot(b));
            for k in 0..=12 {
                let y = f64::from(k) / 12.0;
                // along the arc between the feet
                points.push(if w > 0.0 {
                    s.centre - ORIGIN
                        + (a * fmath::sin((1.0 - y) * w) + b * fmath::sin(y * w))
                            * (1.0 / fmath::sin(w))
                } else {
                    s.centre - ORIGIN + a
                });
            }
        }
        out.push((marks, points));
    }
    Ok(out)
}

/// The least `f` read closing on a least in `[lo, hi]` by golden section.
fn closed_on([mut lo, mut hi]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
    let share = 0.5 * (5f64.sqrt() - 1.0);
    let mut least = f64::INFINITY;
    for _ in 0..24 {
        let (x, y) = (hi - share * (hi - lo), lo + share * (hi - lo));
        let (fx, fy) = (f(x), f(y));
        least = least.min(fx).min(fy);
        if fx < fy {
            hi = y;
        } else {
            lo = x;
        }
    }
    least
}

/// The Chebyshev coefficients of `rate` times the derivative.
fn differentiated(a: &[Vec3], rate: f64) -> Vec<Vec3> {
    let mut out = Vec::with_capacity(a.len());
    // d_{k-1} = d_{k+1} + 2 k a_k, down from the last
    let (mut d1, mut d2) = (ZERO, ZERO);
    for (k, c) in a.iter().enumerate().skip(1).rev() {
        let d = d2 + *c * (2.0 * k as f64);
        out.push(d * (if k == 1 { 0.5 } else { 1.0 } * rate));
        (d1, d2) = (d, d1);
    }
    out.reverse();
    out
}

/// The Chebyshev series `a` at `x`.
fn clenshaw(a: &[Vec3], x: f64) -> Vec3 {
    let (mut b1, mut b2) = (ZERO, ZERO);
    for c in a.iter().skip(1).rev() {
        (b1, b2) = (*c + b1 * (2.0 * x) - b2, b1);
    }
    a.first().map_or(ZERO, |c| *c) + b1 * x - b2
}

/// One image of a knot of the crease's fit: the net's parameters and their rates.
#[derive(Debug, Clone, Copy)]
struct Image {
    uv: Point2,
    rate: Vec2,
}

/// A knot of the crease's fit: the point, its unit direction and its two images.
#[derive(Debug, Clone, Copy)]
struct Knot {
    w: f64,
    at: Point3,
    dir: Vec3,
    before: Image,
    after: Image,
}

/// `v` of the net's section at `u` nearest `x`, with the partials there.
fn across(net: &Surface, rails: Extent1d, u: f64, x: Point3) -> Option<(f64, Vec3, Vec3)> {
    let read = |v: f64| {
        let uv = Point2::new(u, v);
        let j = net.jet::<2>(uv, [Approach::Above; 2]);
        Some((net.point(uv) - x, j.get(1, 0)?, j.get(0, 1)?, j.get(0, 2)?))
    };
    let far = |v: f64| (net.point(Point2::new(u, v)) - x).length();
    let mut v = (0..=64)
        .map(|k| rails.min() + rails.length() * f64::from(k) / 64.0)
        .min_by(|a, b| far(*a).total_cmp(&far(*b)))?;
    for _ in 0..12 {
        let (p, _, sv, svv) = read(v)?;
        let by = p.dot(sv) / (sv.dot(sv) + p.dot(svv));
        v = (v - by).clamp(rails.min(), rails.max());
        if by.abs() <= f64::EPSILON {
            break;
        }
    }
    let (_, su, sv, _) = read(v)?;
    Some((v, su, sv))
}

/// The line without the reach `apart` of its ends: from each end's own direction, the point
/// whose two stations stand `apart` either side of their middle.
fn opened(centres: &Centres, line: &March, apart: [f64; 2]) -> Option<March> {
    let equal = [0.0, 0.0, 0.0, 0.0, 1.0];
    let open = |&(z, dir): &(Meet, [f64; 5]), apart: f64| -> Option<(Meet, [f64; 5])> {
        let [.., dq] = dir;
        let q = apart * apart;
        let mut on = centres.moved(&z, &dir, q / (dq * centres.radius * centres.radius));
        on.q = q;
        let on = centres.corrected(on, &equal)?;
        Some((on, centres.heading(&on, &dir)?))
    };
    let (first, last) = (line.first()?, line.last()?);
    let (a, b) = (open(first, apart[0])?, open(last, apart[1])?);
    // the marched points between the two, along the line
    let after = |z: &Meet, of: &(Meet, [f64; 5])| {
        let [x, y, w, ..] = of.1;
        (z.at - of.0.at).dot(Vec3::new(x, y, w)) > 0.0
    };
    let mut out = vec![a];
    out.extend(
        line.iter()
            .filter(|p| p.0.q > a.0.q.max(b.0.q) && after(&p.0, &a) && !after(&p.0, &b))
            .copied(),
    );
    out.push(b);
    Some(out)
}

/// `n + 3` knots of the crease: `n + 1` along the open line (closer toward its ends, where the
/// images run as the root of the length), and one past each of its ends, where the two
/// images, run on along their own directions, meet.
///
/// Near an end the images stand on a parabola of the strip, the fold inside it. A direction of
/// a parabola is wholly outside it, so the round between is regular: with `P` the section's
/// speed, `P >= (2 / 3) b y^2` for images `y` apart where it was opened and the end's `b`,
/// and the two images part in space by no more than `(8 / 27) b y^3`.
fn knots(
    centres: &Centres,
    blend: &Blend,
    (net, rails, turn): (&Surface, Extent1d, f64),
    line: &March,
    n: usize,
) -> Option<Vec<Knot>> {
    let mut whole = 0.0;
    let mut long = vec![0.0];
    for w in line.windows(2) {
        if let [a, b] = w {
            whole += (b.0.at - a.0.at).length();
            long.push(whole);
        }
    }
    // the root of the length from each end, evenly: how far each end was opened
    let past = |(z, dir): &(Meet, [f64; 5])| {
        let [x, y, w, _, dq] = *dir;
        (z.q * Vec3::new(x, y, w).length() / (dq * centres.radius)).abs()
    };
    let (p0, p1) = (past(line.first()?), past(line.last()?));
    let all = whole + p0 + p1;
    let angle = |w: f64| fmath::acos((1.0 - 2.0 * w / all).clamp(-1.0, 1.0));
    let (a0, a1) = (angle(p0), angle(all - p1));
    let mut out: Vec<Knot> = Vec::with_capacity(n + 3);
    for k in 0..=n {
        let a = a0 + (a1 - a0) * k as f64 / n as f64;
        let w = (0.5 * all * (1.0 - fmath::cos(a)) - p0).clamp(0.0, whole);
        let (z, dir) = if k == 0 {
            *line.first()?
        } else if k == n {
            *line.last()?
        } else {
            let i = long.partition_point(|x| *x < w).clamp(1, long.len() - 1);
            let (&(a, da), &(b, _)) = (line.get(i - 1)?, line.get(i)?);
            let (wa, wb) = (*long.get(i - 1)?, *long.get(i)?);
            let f = (w - wa) / (wb - wa);
            let start = Meet {
                at: a.at + (b.at - a.at) * f,
                m: a.m + (b.m - a.m) * f,
                q: a.q + (b.q - a.q) * f,
            };
            let z = centres.corrected(start, &da)?;
            (z, centres.heading(&z, &da)?)
        };
        let [x, y, zz, dm, dq] = dir;
        let size = Vec3::new(x, y, zz).length();
        let t = Vec3::new(x, y, zz) * (1.0 / size);
        let (dm, dq) = (dm / size, dq * centres.radius / size);
        let d = z.q.sqrt();
        let image = |side: f64| -> Option<Image> {
            let (t_at, _, dt) = centres.station(blend, z.m + side * d)?;
            let (u, dt) = (t_at * turn, dt * turn);
            let (v, su, sv) = across(net, rails, u, z.at)?;
            let du = (dm + side * dq / (2.0 * d)) * dt;
            Some(Image {
                uv: Point2::new(u, v),
                rate: Vec2::new(du, (t - su * du).dot(sv) / sv.dot(sv)),
            })
        };
        // the length between two knots, from the chord and how far the directions turn
        let w = out.last().map_or(0.0, |p| {
            let turn = p.dir.cross(t).length();
            p.w + (z.at - p.at).length() * (1.0 + turn * turn / 24.0)
        });
        out.push(Knot {
            w,
            at: z.at,
            dir: t,
            before: image(-1.0)?,
            after: image(1.0)?,
        });
    }
    let first = met(net, rails, out.first()?, -1.0)?;
    let last = met(net, rails, out.last()?, 1.0)?;
    out.insert(0, first);
    out.push(last);
    for k in &mut out {
        k.w -= first.w;
    }
    Some(out)
}

/// The knot past `k` (on the side `way`) where its two images, run on along their directions,
/// come to one station: the net's point there nearest the run-on crease.
fn met(net: &Surface, rails: Extent1d, k: &Knot, way: f64) -> Option<Knot> {
    let (a, b) = (k.before, k.after);
    let run = (b.uv.x - a.uv.x) / (a.rate.x - b.rate.x);
    let past = run * way;
    if past.is_nan() || past <= 0.0 {
        return None;
    }
    let u = 0.5 * ((a.uv.x + a.rate.x * run) + (b.uv.x + b.rate.x * run));
    let (v, ..) = across(net, rails, u, k.at + k.dir * run)?;
    let uv = Point2::new(u, v);
    let at = net.point(uv);
    let run = way * (at - k.at).length();
    let back = |i: &Image| Image {
        uv,
        rate: (uv - i.uv) * (2.0 / run) - i.rate,
    };
    Some(Knot {
        w: k.w + run,
        at,
        dir: (at - k.at) * (2.0 / run) - k.dir,
        before: back(&a),
        after: back(&b),
    })
}

/// The cubic through values and rates at `ws`, its interior knots double.
fn hermite<const D: usize>(ws: &[f64], at: &[([f64; D], [f64; D])]) -> Option<NurbsCurve<D>> {
    let (first, last) = (*ws.first()?, *ws.last()?);
    let mut knots = vec![first; 4];
    let mut points = vec![at.first()?.0];
    let along = |p: &[f64; D], d: &[f64; D], h: f64| -> [f64; D] {
        let mut out = *p;
        for (x, d) in out.iter_mut().zip(d) {
            *x += d * h;
        }
        out
    };
    for (w, a) in ws.windows(2).zip(at.windows(2)) {
        if let ([w0, w1], [(p, dp), (q, dq)]) = (w, a) {
            let h = (w1 - w0) / 3.0;
            points.extend([along(p, dp, h), along(q, dq, -h)]);
            if *w1 < last {
                knots.extend([*w1; 2]);
            }
        }
    }
    points.push(at.last()?.0);
    knots.extend([last; 4]);
    NurbsCurve::new(KnotVector::new(3, knots).ok()?, points, None).ok()
}

/// A cut edge with its image and interval.
type Cut = (EdgeId, Curve2, Extent1d);

fn used((edge, curve, interval): &Cut, sense: Sense) -> EdgeUse {
    EdgeUse::new(
        *edge,
        sense,
        UseGeom::Pcurve {
            curve: curve.clone(),
            interval: *interval,
        },
    )
}

/// The least and greatest station of the uses' ends.
fn reach(uses: &[EdgeUse]) -> [f64; 2] {
    let mut e = [f64::INFINITY, f64::NEG_INFINITY];
    for u in uses {
        if let UseGeom::Pcurve { curve, interval } = &u.geom {
            for t in [interval.min(), interval.max()] {
                let x = curve.point(t).x;
                e = [e[0].min(x), e[1].max(x)];
            }
        }
    }
    e
}

/// A round's strip as its face holds it: the net, whether its `u` runs against the spine's
/// parameter, and the stations it spans, in `u` and along the spine.
struct Strip {
    record: FaceRecord,
    turn: f64,
    u: [f64; 2],
    along: [f64; 2],
}

impl Strip {
    fn of(draft: &Draft, face: FaceId) -> Option<Self> {
        let record = draft.face(face)?.record().clone();
        let turn = if held(&record.surface)?.flip()[0] {
            -1.0
        } else {
            1.0
        };
        let [outer] = record.loops.as_slice() else {
            return None;
        };
        let u = reach(&outer.uses);
        let along = if turn > 0.0 { u } else { [-u[1], -u[0]] };
        (u[0] < u[1]).then_some(Self {
            record,
            turn,
            u,
            along,
        })
    }
}

/// The blend a round's face on its certified net holds.
fn held(surface: &Surface) -> Option<&BlendSurface> {
    let Surface::Procedural(p) = surface else {
        return None;
    };
    let Definition::Blend(held) = p.definition() else {
        return None;
    };
    Some(held)
}

/// Of the pieces `faces` a folded round is written in, each with its own ball, the one that
/// folds, with the spans of the others: each of them folds at no marched station, and faces as
/// its ball does over its whole strip, from its net's own bounds.
///
/// # Errors
///
/// Where two fold, or none, or another is not shown to face one way.
pub(crate) fn folding<'a>(
    draft: &Draft,
    faces: &[(FaceId, &'a Blend)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(FaceId, Vec<Piece<'a>>), NoCrease> {
    if let [(one, _)] = faces {
        return Ok((*one, Vec::new()));
    }
    let (mut found, mut rest) = (None, Vec::new());
    for &(face, blend) in faces {
        let Size::Constant(radius) = blend.size() else {
            return Err(NoCrease::Face);
        };
        let strip = Strip::of(draft, face).ok_or(NoCrease::Face)?;
        let centres = Centres::of(blend, strip.along, radius.mm(), budget, stop)?;
        if centres.folds() {
            if found.replace(face).is_some() {
                return Err(NoCrease::Ends);
            }
            continue;
        }
        let net = held(&strip.record.surface).ok_or(NoCrease::Face)?.net();
        let shown = one_facing(&centres, (net, strip.turn), None, strip.u, true, stop);
        halted(stop)?;
        if shown != Some(true) {
            return Err(NoCrease::Turned);
        }
        rest.push((blend, strip.along));
    }
    Ok((found.ok_or(NoCrease::Ends)?, rest))
}

/// Cuts the folded round `face` along its crease (module docs): the face made of the part cut
/// off. `runs` are the pass's, `this` its own among them, and `rest` the other pieces of its
/// round ([`folding`]), whose balls are asked for cover.
/// The draft is left part cut on an error past the crease's proofs, which refuses the pass.
// perf: the crease's fit, the kept parts' boxes and the balls' cover, on a folded round only
pub(crate) fn cut(
    draft: &mut Draft,
    (face, rest): (FaceId, &[Piece<'_>]),
    this: &Run,
    runs: &[&Run],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceId, NoCrease> {
    let blend = this.blend();
    let Size::Constant(radius) = blend.size() else {
        return Err(NoCrease::Face);
    };
    let radius = radius.mm();
    let Strip {
        record: rec,
        turn,
        u: [u0, u1],
        along,
    } = Strip::of(draft, face).ok_or(NoCrease::Face)?;
    let [outer] = rec.loops.as_slice() else {
        return Err(NoCrease::Face);
    };
    let net = held(&rec.surface).ok_or(NoCrease::Face)?.net();
    let rails = net.knot_vector(ParamAxis::V).domain();
    let centres = Centres::of(blend, along, radius, budget, stop)?;
    let mut ends = centres.ends()?;
    let place = |z: &Meet| -> Option<f64> {
        let u = centres.station(blend, z.m)?.0 * turn;
        Some(across(&rec.surface, rails, u, z.at)?.0)
    };
    let [a, b] = ends.each_ref().map(|z| place(z).ok_or(NoCrease::Ends));
    if a? > b? {
        ends.reverse();
    }
    let line = centres.marched(ends, stop)?;
    // the ends opened to where the images part by a sixteenth of the tolerance
    let apart = ends.each_ref().map(|z| {
        let ([_, c1, ..], [.., g4, _]) = centres.g(z.m, z.at - ORIGIN);
        let b = g4 / (12.0 * c1.length());
        fmath::cbrt(27.0 / 8.0 * tol / 16.0 / b)
    });
    let line = opened(&centres, &line, apart).ok_or(NoCrease::March)?;
    let mut made = None;
    for n in [16, 32, 64, 128] {
        let ks =
            knots(&centres, blend, (&rec.surface, rails, turn), &line, n).ok_or(NoCrease::March)?;
        let ws: Vec<f64> = ks.iter().map(|k| k.w).collect();
        let space: Vec<_> = ks
            .iter()
            .map(|k| ([k.at.x, k.at.y, k.at.z], [k.dir.x, k.dir.y, k.dir.z]))
            .collect();
        let image = |of: fn(&Knot) -> Image| {
            let at: Vec<_> = ks
                .iter()
                .map(of)
                .map(|i| ([i.uv.x, i.uv.y], [i.rate.x, i.rate.y]))
                .collect();
            hermite(&ws, &at)
                .map(|c| Curve2::Nurbs(Arc::new(c)))
                .ok_or(NoCrease::Fit)
        };
        let curve = Curve::Nurbs(Arc::new(hermite(&ws, &space).ok_or(NoCrease::Fit)?));
        let images = [image(|k| k.before)?, image(|k| k.after)?];
        let over = Extent1d::new(0.0, *ws.last().ok_or(NoCrease::Fit)?).ok_or(NoCrease::Fit)?;
        let on = images.each_ref().map(|i| (&rec.surface, i));
        let got =
            crate::geom::on_surfaces(&on, &curve, over, tol, budget, stop).map_err(
                |e| match e {
                    GeomError::Exhausted(x) => NoCrease::Halt(TraceError::Exhausted(x)),
                    GeomError::Stopped => NoCrease::Halt(TraceError::Stopped),
                    _ => NoCrease::Fit,
                },
            )?;
        if let Some(bound) = got {
            made = Some((curve, over, images, bound));
            break;
        }
    }
    let (curve, over, [before, after], bound) = made.ok_or(NoCrease::Fit)?;
    let (a, b) = (before.point(over.min()), before.point(over.max()));
    let shown = |proved: Option<bool>| {
        halted(stop)?;
        proved
            .is_some_and(|p| p)
            .then_some(())
            .ok_or(NoCrease::Turned)
    };
    for (image, low) in [(&before, turn > 0.0), (&after, turn < 0.0)] {
        shown(one_facing(
            &centres,
            (net, turn),
            Some(image),
            [u0, u1],
            low,
            stop,
        ))?;
        for reach in [[0.0, 0.25], [0.75, 1.0]] {
            shown(one_sheet(
                net,
                (&curve, image),
                over,
                reach,
                [u0, u1],
                low,
                stop,
            ))?;
        }
    }
    let others = beside(&centres, this, (runs, rest), budget, stop)?;
    let cover = exposed(
        (&centres, blend),
        (net, turn),
        [u0, u1],
        rails,
        ([&before, &after], over),
        &line,
        &others,
    )
    .ok_or(NoCrease::Covered)?;
    if !cover.holds(tol) {
        return Err(NoCrease::Covered);
    }
    let near_rail = split_rail(draft, outer, a, rails.min())?;
    let far_rail = split_rail(draft, outer, b, rails.max())?;
    let mut tip = |p: Point3| {
        let mut v = VertexRecord::new(p);
        v.accuracy = Some(Arc::clone(&bound));
        draft.add_vertex(v).map_err(|_| NoCrease::Face)
    };
    let near_tip = tip(curve.point(over.min()))?;
    let far_tip = tip(curve.point(over.max()))?;
    let shape = EdgeShape::Curve {
        curve,
        interval: over,
    };
    let mut edge = EdgeGeom::new(shape, [near_tip, far_tip]);
    edge.accuracy = Some(Arc::clone(&bound));
    let crease = draft.add_edge(edge).map_err(|_| NoCrease::Face)?;
    let near = connector(draft, net, a.x, [rails.min(), a.y], [near_rail, near_tip])?;
    let far = connector(draft, net, b.x, [b.y, rails.max()], [far_tip, far_rail])?;
    // the loop as it stands now, its rails cut
    let now = draft.face(face).ok_or(NoCrease::Face)?.record().clone();
    let uses = &now.loops.first().ok_or(NoCrease::Face)?.uses;
    let starts = |v: VertexId| {
        uses.iter().position(|u| {
            draft
                .edge(u.edge)
                .is_some_and(|e| e.geometry().start(u.sense) == v)
        })
    };
    let (Some(i), Some(j)) = (starts(near_rail), starts(far_rail)) else {
        return Err(NoCrease::Face);
    };
    let run = |from: usize, to: usize| -> Vec<EdgeUse> {
        let n = uses.len();
        let len = (to + n - from) % n;
        uses.iter().cycle().skip(from).take(len).cloned().collect()
    };
    // `kept` closed along the cut, the crease at the image on the side `kept` lies
    let closed = |mut kept: Vec<EdgeUse>, sense: Sense| {
        let [lo, hi] = reach(&kept);
        let low = lo - u0 < u1 - hi;
        let image = if low == (turn > 0.0) { &before } else { &after };
        let mut c = used(&(crease, image.clone(), over), sense);
        c.bound = Some(Arc::clone(&bound));
        let (n, f) = (used(&near, sense), used(&far, sense));
        kept.extend(match sense {
            Sense::Forward => [n, c, f],
            Sense::Reversed => [f, c, n],
        });
        LoopRecord::new(kept)
    };
    // from the near rail round to the far one, closed back down the cut; and the rest, up it
    let one = closed(run(i, j), Sense::Reversed);
    let two = closed(run(j, i), Sense::Forward);
    let _edited = draft.edit_face(face, |f| f.loops = vec![one]);
    let mut second = FaceRecord::new(now.surface.clone(), now.sides, vec![two]);
    second.made_over.clone_from(&now.made_over);
    let other = draft.add_face(second).map_err(|_| NoCrease::Face)?;
    Ok(other)
}

/// The rail of `outer` at the net's side `v` = `side` cut at the station `at.x`: the vertex
/// made.
fn split_rail(
    draft: &mut Draft,
    outer: &LoopRecord,
    at: Point2,
    side: f64,
) -> Result<VertexId, NoCrease> {
    for u in &outer.uses {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            continue;
        };
        let (mut lo, mut hi) = (interval.min(), interval.max());
        let (p, q) = (curve.point(lo), curve.point(hi));
        if !((p.y - side).abs() < 0.25
            && (q.y - side).abs() < 0.25
            && (p.x - at.x) * (q.x - at.x) < 0.0)
        {
            continue;
        }
        let up = p.x < q.x;
        for _ in 0..80 {
            let m = 0.5 * (lo + hi);
            if (curve.point(m).x < at.x) == up {
                lo = m;
            } else {
                hi = m;
            }
        }
        return draft
            .split_edge(u.edge, 0.5 * (lo + hi))
            .map(|(v, _)| v)
            .map_err(|_| NoCrease::Face);
    }
    Err(NoCrease::Face)
}

/// The net's section at `u` over `v`, as an edge between `ends`.
fn connector(
    draft: &mut Draft,
    net: &NurbsSurface<3>,
    u: f64,
    [v0, v1]: [f64; 2],
    ends: [VertexId; 2],
) -> Result<Cut, NoCrease> {
    let curve = net.iso(ParamAxis::U, u).map_err(|_| NoCrease::Fit)?;
    let interval = Extent1d::new(v0, v1).ok_or(NoCrease::Fit)?;
    let shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(curve)),
        interval,
    };
    let edge = draft
        .add_edge(EdgeGeom::new(shape, ends))
        .map_err(|_| NoCrease::Face)?;
    let image = Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).map_err(|_| NoCrease::Fit)?;
    Ok((edge, Curve2::Line(image), interval))
}

/// The boxes `[u0, u1, v0, v1]` a curve's pieces lie in, `parts` to each polynomial piece.
fn boxes(curve: &Curve2, parts: u32) -> Option<Vec<[f64; 4]>> {
    let Curve2::Nurbs(c) = curve else {
        return None;
    };
    let mut out = Vec::new();
    let breaks: Vec<f64> = c.knot_vector().breakpoints().map(|b| b.0).collect();
    for w in breaks.windows(2) {
        let [a, b] = w else { continue };
        for i in 0..parts {
            let at = |i: u32| a + (b - a) * f64::from(i) / f64::from(parts);
            let over = scx_num::interval::Ivl::checked(at(i), at(i + 1));
            let (p, _) = c.jet_over::<scx_num::interval::Ivl, 1>(over, Approach::Above);
            out.push([p[0].lo, p[0].hi, p[1].lo, p[1].hi]);
        }
    }
    Some(out)
}

/// Halvings of a box before a proof gives up. A tip whose images stand a share `y` of the strip
/// apart is `y^2` of it from its fold: two halvings to each binary digit of `y^2`, so this
/// reaches `y` of about `5e-4`.
const DEPTH: u32 = 48;

/// The least share of a knot span a box is read over: on a narrower one (a sliver between a knot
/// and a crease that runs beside it) the bounds of a partial are all the points' rounding.
const SLIVER: f64 = 1.0 / 1_048_576.0;

/// `[a, b]` of the span `k` of `knots`, grown inside the span to [`SLIVER`] of it where it is
/// narrower: bounds over more than was asked hold over what was. And whether it was.
fn roomy(knots: &[f64], k: usize, [a, b]: [f64; 2]) -> Option<([f64; 2], bool)> {
    let (k0, k1) = (*knots.get(k)?, *knots.get(k + 1)?);
    let w = (k1 - k0) * SLIVER;
    if b - a >= w {
        return Some(([a, b], false));
    }
    let lo = (0.5 * (a + b) - 0.5 * w).min(k1 - w).max(k0);
    Some(([lo.min(a), (lo + w).min(k1).max(b)], true))
}

/// Whether the net faces as the ball does at every point of the kept part of the strip beside
/// `image` (`low`: the part of the lower `u`): over each box of it, from the net's own Bernstein
/// bounds, `N_u x N_v` lies within a quarter turn of the ball's normal at the box's middle,
/// on one side everywhere. No sample decides it. With no `image`, the whole strip.
fn one_facing(
    centres: &Centres,
    (net, turn): (&NurbsSurface<3>, f64),
    image: Option<&Curve2>,
    [u0, u1]: [f64; 2],
    low: bool,
    stop: &Stop,
) -> Option<bool> {
    use scx_num::interval::Ivl;
    let edge = image.map_or(Some(Vec::new()), |i| boxes(i, PARTS))?;
    let v0 = edge.iter().fold(f64::INFINITY, |a, b| a.min(b[2]));
    let v1 = edge.iter().fold(f64::NEG_INFINITY, |a, b| a.max(b[3]));
    let ends = edge.first().zip(edge.last());
    // the kept part's reach in `u` over a range of `v`, at the most
    let reach = |a: f64, b: f64| -> f64 {
        let Some((first, last)) = ends else {
            return if low {
                f64::INFINITY
            } else {
                f64::NEG_INFINITY
            };
        };
        let far = |x: f64, y: f64| if low { x.max(y) } else { x.min(y) };
        let none = if low {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        };
        let mut out = edge
            .iter()
            .filter(|e| e[2] <= b && a <= e[3])
            .fold(none, |m, e| far(m, if low { e[1] } else { e[0] }));
        if a <= first[3] || a <= v0 {
            out = far(out, if low { first[1] } else { first[0] });
        }
        if b >= last[2] || b >= v1 {
            out = far(out, if low { last[1] } else { last[0] });
        }
        out
    };
    let cuts = |axis: ParamAxis| -> Vec<(usize, f64, f64)> {
        net.knots(axis)
            .windows(2)
            .enumerate()
            .filter_map(|(k, w)| match w {
                [a, b] if a < b => Some((k, *a, *b)),
                _ => None,
            })
            .collect()
    };
    let mut stack = Vec::new();
    for &(ku, a, b) in &cuts(ParamAxis::U) {
        let (a, b) = (a.max(u0), b.min(u1));
        if a < b {
            for &(kv, c, d) in &cuts(ParamAxis::V) {
                stack.push(([ku, kv], [a, b, c, d], 0_u32));
            }
        }
    }
    let mut way = 0.0;
    while let Some((span, [mut a, mut b, c, d], depth)) = stack.pop() {
        stop.check().ok()?;
        // clipped to the kept part's reach
        let r = reach(c, d);
        let gone = if low { r < a } else { r > b };
        if gone {
            continue;
        }
        // no further than half: the bounds of a sliver are all rounding
        if low {
            b = b.min(r.max(0.5 * (a + b)));
        } else {
            a = a.max(r.min(0.5 * (a + b)));
        }
        let (um, vm) = (0.5 * (a + b), 0.5 * (c + d));
        let (over_u, thin_u) = roomy(net.knots(ParamAxis::U), span[0], [a, b])?;
        let (over_v, thin_v) = roomy(net.knots(ParamAxis::V), span[1], [c, d])?;
        let mid = net.jet::<1>([um, vm], [Approach::Above; 2]).ok()?;
        let found = (|| {
            let x = mid.point();
            let of = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
            let [c0, c1, ..] = centres.at(centres.reach_at(um * turn)?);
            let n = (of(x) - c0).normalized()?.as_vec();
            let t = (c1 - n * c1.dot(n)).normalized()?.as_vec();
            let w = n.cross(t);
            let row = |v: Vec3| [v.x, v.y, v.z];
            let j = net.partials_over_piece_mapped::<1>(
                span,
                [over_u, over_v].map(|x| Ivl::checked(x[0], x[1])),
                &[row(t), row(w), row(n)],
            )?;
            let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
            // the part of `N_u x N_v` along `n`, `t x w = n`
            Some(su[0] * sv[1] - su[1] * sv[0])
        })();
        match found {
            Some(f) if f.lo > 0.0 && way >= 0.0 => way = 1.0,
            Some(f) if f.hi < 0.0 && way <= 0.0 => way = -1.0,
            _ if depth >= DEPTH || (thin_u && thin_v) => {
                return Some(false);
            }
            _ => {
                // the side that is longer in space
                let of =
                    |p: Option<[f64; 3]>| p.map_or(0.0, |p| Vec3::new(p[0], p[1], p[2]).length());
                let along = (b - a) * centres.pace(u0, u1);
                let round = (d - c) * of(mid.get(0, 1));
                if along > round {
                    stack.push((span, [a, um, c, d], depth + 1));
                    stack.push((span, [um, b, c, d], depth + 1));
                } else {
                    stack.push((span, [a, b, c, vm], depth + 1));
                    stack.push((span, [a, b, vm, d], depth + 1));
                }
            }
        }
    }
    Some(true)
}

impl Centres {
    /// The reach of the ball at the spine's `t`, along the chord between two marched stations:
    /// what a proof or a sample is read at, not a solution.
    fn reach_at(&self, t: f64) -> Option<f64> {
        let last = self.stations.len().checked_sub(1)?;
        let up = self.stations.first()?.1 < self.stations.last()?.1;
        let i = self
            .stations
            .partition_point(|p| (p.1 < t) == up)
            .clamp(1, last);
        let (a, b) = (self.stations.get(i - 1)?, self.stations.get(i)?);
        Some(a.0 + (b.0 - a.0) * (t - a.1) / (b.1 - a.1))
    }

    /// The run's reach to a unit of the face's `u`.
    fn pace(&self, u0: f64, u1: f64) -> f64 {
        (self.span[1] - self.span[0]) / (u1 - u0)
    }
}

/// Whether the kept part of the strip beside `image`, over the `v` the crease runs through in
/// the share `reach` of its length, is one to one.
///
/// Read along two directions of space: `w` the crease's own at that end, `t` the strip's way
/// along the run. Where, over the part, `W = S . w` rises with `v`, the determinant of
/// `(T, W)` by `(u, v)` keeps one sign, and `W` rises along the crease, no two points are one:
/// a line `W = const` is a graph over `u` there, it leaves the part (every `u` short of the
/// crease's image) once, and `T` is monotone along it.
fn one_sheet(
    net: &NurbsSurface<3>,
    (curve, image): (&Curve, &Curve2),
    over: Extent1d,
    reach: [f64; 2],
    [u0, u1]: [f64; 2],
    low: bool,
    stop: &Stop,
) -> Option<bool> {
    use scx_num::interval::Ivl;
    let at = |x: f64| over.min() + over.length() * x;
    let end = if reach[0] == 0.0 {
        over.min()
    } else {
        over.max()
    };
    let w = curve.jet::<1>(end, Approach::Above).d[0]
        .normalized()?
        .as_vec();
    let tip = image.point(end);
    let far = net
        .jet::<1>([if low { u0 } else { u1 }, tip.y], [Approach::Above; 2])
        .ok()?;
    let p = net.jet::<1>([tip.x, tip.y], [Approach::Above; 2]).ok()?;
    let of = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
    let run = of(p.point()) - of(far.point());
    let t = (run - w * run.dot(w)).normalized()?.as_vec();
    let n = t.cross(w);
    let row = |v: Vec3| [v.x, v.y, v.z];
    let map = [row(t), row(w), row(n)];
    // along the crease
    let Curve::Nurbs(c) = curve else {
        return Some(false);
    };
    // each polynomial piece on its own, `PARTS` boxes to it
    let breaks: Vec<f64> = c.knot_vector().breakpoints().map(|b| b.0).collect();
    for pair in breaks.windows(2) {
        let [a, b] = pair else { continue };
        let (a, b) = (a.max(at(reach[0])), b.min(at(reach[1])));
        if a >= b {
            continue;
        }
        for k in 0..PARTS {
            let on = |k: u32| a + (b - a) * f64::from(k) / f64::from(PARTS);
            let (_, d) = c.jet_over::<Ivl, 1>(Ivl::checked(on(k), on(k + 1)), Approach::Above);
            let [x, y, z] = d[0];
            let rise = x * Ivl::from(w.x) + y * Ivl::from(w.y) + z * Ivl::from(w.z);
            if rise.lo.is_nan() || rise.lo <= 0.0 {
                return Some(false);
            }
        }
    }
    let (v0, v1) = (image.point(at(reach[0])).y, image.point(at(reach[1])).y);
    let edge: Vec<[f64; 4]> = boxes(image, PARTS)?;
    let mut stack = Vec::new();
    // as far along the strip as the crease's image reaches past its end, on the kept side
    let wide = edge.iter().fold(0.0_f64, |m, e| {
        m.max((e[1] - tip.x).abs()).max((e[0] - tip.x).abs())
    });
    let (ua, ub) = if low {
        ((tip.x - 2.0 * wide).max(u0), tip.x)
    } else {
        (tip.x, (tip.x + 2.0 * wide).min(u1))
    };
    let knots = |axis: ParamAxis, lo: f64, hi: f64| -> Vec<(usize, f64, f64)> {
        net.knots(axis)
            .windows(2)
            .enumerate()
            .filter_map(|(k, w)| match w {
                [a, b] if a < b && a.max(lo) < b.min(hi) => Some((k, a.max(lo), b.min(hi))),
                _ => None,
            })
            .collect()
    };
    for (ku, a, b) in knots(ParamAxis::U, ua, ub) {
        for &(kv, c, d) in &knots(ParamAxis::V, v0, v1) {
            stack.push(([ku, kv], [a, b, c, d], 0_u32));
        }
    }
    let mut way = 0.0;
    while let Some((span, [mut a, mut b, c, d], depth)) = stack.pop() {
        stop.check().ok()?;
        let near = edge.iter().filter(|e| e[2] <= d && c <= e[3]);
        let r = if low {
            near.fold(f64::NEG_INFINITY, |m, e| m.max(e[1]))
        } else {
            near.fold(f64::INFINITY, |m, e| m.min(e[0]))
        };
        let gone = if low { r < a } else { r > b };
        if gone {
            continue;
        }
        // no further than half: the bounds of a sliver are all rounding
        if low {
            b = b.min(r.max(0.5 * (a + b)));
        } else {
            a = a.max(r.min(0.5 * (a + b)));
        }
        let (over_u, thin_u) = roomy(net.knots(ParamAxis::U), span[0], [a, b])?;
        let (over_v, thin_v) = roomy(net.knots(ParamAxis::V), span[1], [c, d])?;
        let boxed = [over_u, over_v].map(|x| Ivl::checked(x[0], x[1]));
        let got = net
            .partials_over_piece_mapped::<1>(span, boxed, &map)
            .and_then(|j| {
                let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
                Some((su[0] * sv[1] - su[1] * sv[0], sv[1]))
            });
        match got {
            Some((f, up)) if f.lo > 0.0 && way >= 0.0 && up.lo > 0.0 => way = 1.0,
            Some((f, up)) if f.hi < 0.0 && way <= 0.0 && up.lo > 0.0 => way = -1.0,
            _ if depth >= DEPTH || (thin_u && thin_v) => {
                return Some(false);
            }
            _ => {
                let (um, vm) = (0.5 * (a + b), 0.5 * (c + d));
                if (b - a) * (v1 - v0) > (d - c) * wide {
                    stack.push((span, [a, um, c, d], depth + 1));
                    stack.push((span, [um, b, c, d], depth + 1));
                } else {
                    stack.push((span, [a, b, c, vm], depth + 1));
                    stack.push((span, [a, b, vm, d], depth + 1));
                }
            }
        }
    }
    Some(true)
}

/// The one fork of the decision site `BallsCover` (row PF7108): whether the ball of `blend`, which
/// folds over the spine parameters `over`, is traced on, its round to be cut along its crease:
/// the mark for the body the cut makes. `None` where the fold is refused, as Prove and Defer
/// refuse every one.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn creases(
    proofs: Proofs,
    blend: &Blend,
    over: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Mark>, TraceError> {
    let cut = proofs
        .fork_decision(
            DecisionSite::BallsCover,
            budget,
            (),
            |_, ()| Ok(Ok(false)),
            |budget, lic, ()| sampled::creases(lic, blend, over, budget, stop),
        )
        .unwrap_or_else(|never: Infallible| match never {});
    let mark = cut.mark();
    Ok(cut.settle_with(|_| ())?.then_some(mark).flatten())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_nurbs_surface::Net;

    /// The flat sheet `(c (v u + u^3), v, 0)` over `[-1, 1]^2`: its normal is `c (v + 3 u^2)`
    /// up, so it is folded inside the parabola `u^2 = -v / 3`, and it crosses itself on `x = 0`,
    /// at the images `u = -+sqrt(-v)`, which end at `u = v = 0`: a round's end in its own terms.
    fn sheet(c: f64) -> NurbsSurface<3> {
        let u3 = [-1.0, 1.0, -1.0, 1.0];
        let u1 = [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0];
        let mut points = Vec::new();
        for (cube, line) in u3.into_iter().zip(u1) {
            for v in [-1.0, 1.0] {
                points.push([c * (v * line + cube), v, 0.0]);
            }
        }
        let clamped = |p: usize| {
            let k = [vec![-1.0; p + 1], vec![1.0; p + 1]].concat();
            KnotVector::new(p, k).unwrap()
        };
        NurbsSurface::new(
            clamped(3),
            clamped(1),
            Net::new(4, 2, points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// A ball's centre on a line along `x`, `s = u`, far under the sheet.
    fn under() -> Centres {
        let mut series: [Vec<Vec3>; DERIVS] = Default::default();
        let [c, c1, ..] = &mut series;
        *c = vec![Vec3::new(0.0, 0.0, -100.0), Vec3::new(2.0, 0.0, 0.0)];
        *c1 = vec![Vec3::new(1.0, 0.0, 0.0)];
        Centres {
            origin: Point3::new(-2.0, 0.0, -100.0),
            along: Vec3::new(1.0, 0.0, 0.0),
            span: [-2.0, 2.0],
            radius: 100.0,
            series,
            stations: vec![
                (-2.0, -2.0, [Point2::ORIGIN; 2]),
                (2.0, 2.0, [Point2::ORIGIN; 2]),
            ],
            marks: [-2.0, 2.0]
                .map(|x| Ball {
                    centre: Vec3::new(x, 0.0, -100.0),
                    radius: 100.0,
                })
                .to_vec(),
        }
    }

    /// The crease up to where its images stand `y` off the tip, and then run on: to the tip
    /// itself (`met` false, the ends as they were first cut) or to where their directions meet.
    fn image(y: f64, side: f64, met: bool) -> (Curve, Curve2, Extent1d) {
        let mut at: Vec<([f64; 2], [f64; 2])> = Vec::new();
        let mut ws = Vec::new();
        let mut z = 1.0;
        while z > 1.0001 * y {
            ws.push(-z * z);
            z *= 0.8;
        }
        ws.push(-y * y);
        for w in &ws {
            let u = (-w).sqrt();
            at.push(([side * u, *w], [-side * 0.5 / u, 1.0]));
        }
        let tip = if met { y * y } else { 0.0 };
        let slope = -2.0 * side * y / (tip + y * y) + side * 0.5 / y;
        ws.push(tip);
        at.push(([0.0, tip], [slope, 1.0]));
        let line: Vec<_> = ws
            .iter()
            .map(|w| ([0.0, *w, 0.0], [0.0, 1.0, 0.0]))
            .collect();
        (
            Curve::Nurbs(Arc::new(hermite(&ws, &line).unwrap())),
            Curve2::Nurbs(Arc::new(hermite(&ws, &at).unwrap())),
            Extent1d::new(-1.0, tip).unwrap(),
        )
    }

    /// Run on to where its images' directions meet, the crease keeps clear of the fold, and both
    /// parts are shown to face one way and to be one sheet beside the tip; ended at the tip
    /// itself, a reversed speck is left in each, a hundredth of a millimetre long, `4e-9` deep,
    /// far under any tolerance on the edge, and no part passes.
    #[test]
    fn a_reversed_speck_beside_the_tip_is_seen_under_the_tolerance() {
        let (net, centres, stop) = (sheet(1.0), under(), Stop::new());
        for y in [0.3, 0.01] {
            for (met, side) in [(true, -1.0), (true, 1.0), (false, -1.0), (false, 1.0)] {
                let (curve, image, over) = image(y, side, met);
                let low = side < 0.0;
                let ends = [-1.0, 1.0];
                assert_eq!(
                    one_facing(&centres, (&net, 1.0), Some(&image), ends, low, &stop),
                    Some(met),
                    "{y} {side}"
                );
                let sheet = one_sheet(&net, (&curve, &image), over, [0.75, 1.0], ends, low, &stop);
                assert_eq!(sheet, Some(met), "{y} {side}");
            }
        }
    }

    /// The whole sheet is not one-facing: a cut that keeps the fold is refused.
    #[test]
    fn a_part_that_keeps_the_fold_is_refused() {
        let (net, centres, stop) = (sheet(1.0), under(), Stop::new());
        let (_, image, _) = image(0.3, 1.0, true);
        let got = one_facing(
            &centres,
            (&net, 1.0),
            Some(&image),
            [-1.0, 1.0],
            true,
            &stop,
        );
        assert_eq!(got, Some(false));
    }
}
