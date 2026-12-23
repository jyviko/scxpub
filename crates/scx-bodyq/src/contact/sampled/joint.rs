// Written for solidcorex. Apache-2.0.
//! The nearest pair of a free-form face or a cone and another feature, both points moved at
//! once (row PF6726).
//!
//! Projecting the points onto the features in turn ([`super::settle`]) closes on a contact
//! slower than any fixed ratio: between `z = x^2 / 2` and `z = -x^2 / 2`, `x` goes to about
//! `x - x^3` a round, and 400 rounds from `x = 0.1` still read 5.9e-4. Such a face keeps no
//! distance from an axis, a centre or a plane that the search could start from instead
//! ([`super::facing`]). So half the squared distance is minimised over the parameters of both
//! features together, by Newton's step on its own second derivatives, damped until it goes
//! down (Levenberg): where the features touch, and that second derivative vanishes, each step
//! still takes a third of what is left; where they are apart it closes as a square. A step is
//! taken along the faces' tangent planes and each point put back on its face ([`Sheet::landed`]), with the faces' curvature for second
//! derivatives, not the parameters': beside a pole, where a straight way in `u` and `v` is a
//! tight arc on the face, a step in the parameters pulls the two points apart sideways, and was
//! refused until it hardly moved (1e-4 too far a hair from a ball's pole).
//!
//! Which pairs are searched so is read from the stored kinds alone ([`takes`]), before
//! anything is searched. A NURBS face is not recognised as the cylinder or ball it may be (row
//! PF6194).
//!
//! The parameters stay in the box of the face's trims and of the edge's interval, so a side
//! of a trim that runs along `u` or `v` is itself searched; another trim is searched as the
//! edge it is. A step that ends on a seam or at a pole goes on from its other side, or along
//! the meridian that goes down fastest ([`Joint::across`]).
//!
//! One search finds one low place, or stalls short of one; either way its pair of points lies
//! on the features and is an upper bound. Two faces may have several low places, and the seeds
//! give one start a pair of faces, so a search also starts at the middles of pairs of the
//! faces' spans (the pieces between a NURBS face's knots, a quarter turn of a cone) whose boxes
//! are nearer than the nearest pair kept: the [`MAX_STARTS`] nearest boxes, in the order of
//! [`Start`], whether or not a search has been in those spans before ([`spans`],
//! [`shortlist`]).

use core::ops::ControlFlow;

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_brep::{EdgeShape, Face, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Licence;
use scx_num::certified::boxes_apart;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::{Feature, Hint, MAX_FACE_PAIRS, Near, SETTLED, project};
use crate::error::BodyqError;
use crate::geom::surface_foot;

/// Most steps of one search. A contact is reached in about 30 from a body's size away.
const STEPS: usize = 128;

/// The least damping: a step along a line the features touch in has no second derivative.
const LEAST_DAMPING: f64 = 1e-14;

/// Dampings tried for one step, each four times the last: from a rounding of the second
/// derivative to past it.
const DAMPINGS: usize = 40;

/// The least sine between a face's two partials that gives it a normal.
const LEAST_SQUARE: f64 = 1e-9;

/// Meridians looked along from a pole. A sample: on a cone the slope along them is a constant
/// and a cosine of the turn, which may go down over a range too narrow for any of these.
const MERIDIANS: usize = 8;

/// Most pairs of spans a search of two faces starts from, and most kept while they are listed.
const MAX_STARTS: usize = MAX_FACE_PAIRS;

/// The parameters of a pair: the first feature's two, then the second's.
type Params = [f64; 4];

/// Whether the pair `a`, `b` is searched here: one is a free-form face or a cone and neither
/// is a fitted or collapsed edge, whose nearest point is the deepest place of the fit.
pub(super) fn takes(_: &Licence<'_>, a: Feature<'_>, b: Feature<'_>) -> bool {
    let bent = |f| match f {
        Feature::Face(face) => matches!(
            Face::surface(face),
            Surface::Cone(_) | Surface::Nurbs(_) | Surface::Procedural(_)
        ),
        Feature::Edge(_) => false,
    };
    let fitted = |f| match f {
        Feature::Face(_) => false,
        Feature::Edge(edge) => !matches!(
            scx_brep::Edge::shape(edge),
            EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Nurbs(_))
        ),
    };
    (bent(a) || bent(b)) && !fitted(a) && !fitted(b)
}

/// A feature's points by two parameters in a box; an edge's second is held at nought.
struct Sheet<'a> {
    of: Feature<'a>,
    lo: [f64; 2],
    hi: [f64; 2],
}

/// A point of a feature with its first partials (`u`, `v`) and second (`uu`, `uv`, `vv`), a
/// face's second only along its normal, where it has one.
struct Jet {
    point: Point3,
    d: [Vec3; 2],
    dd: [Vec3; 3],
}

impl<'a> Sheet<'a> {
    fn new(of: Feature<'a>) -> Option<Self> {
        let (lo, hi) = match of {
            Feature::Face(face) => {
                let uv = face.uv_extent().or_else(|| face.uv_box())?;
                (uv.min().to_array(), uv.max().to_array())
            }
            Feature::Edge(edge) => match edge.shape() {
                EdgeShape::Curve { interval, .. } => ([interval.min(), 0.0], [interval.max(), 0.0]),
                EdgeShape::Collapsed => return None,
            },
        };
        Some(Self { of, lo, hi })
    }

    fn point(&self, [u, v]: [f64; 2]) -> Option<Point3> {
        let p = match self.of {
            Feature::Face(face) => face.surface().point(Point2::new(u, v)),
            Feature::Edge(edge) => match edge.shape() {
                EdgeShape::Curve { curve, .. } => curve.point(u),
                EdgeShape::Collapsed => return None,
            },
        };
        p.is_finite().then_some(p)
    }

    /// The jet at `(u, v)`, from inside the box at its upper sides.
    fn jet(&self, [u, v]: [f64; 2]) -> Option<Jet> {
        let side = |x: f64, hi: f64| {
            if x >= hi {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let [hu, hv] = self.hi;
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let jet = match self.of {
            Feature::Face(face) => {
                let at = Point2::new(u, v);
                let j = face.surface().jet::<2>(at, [side(u, hu), side(v, hv)]);
                let d = [j.get(1, 0)?, j.get(0, 1)?];
                let mut dd = [j.get(2, 0)?, j.get(1, 1)?, j.get(0, 2)?];
                if let [Some(u), Some(v)] = d.map(Vec3::normalized)
                    && let square = u.as_vec().cross(v.as_vec())
                    && square.length() > LEAST_SQUARE
                    && let Some(n) = square.normalized()
                {
                    dd = dd.map(|x| n.as_vec() * n.as_vec().dot(x));
                }
                Jet {
                    point: face.surface().point(at),
                    d,
                    dd,
                }
            }
            Feature::Edge(edge) => {
                let EdgeShape::Curve { curve, .. } = edge.shape() else {
                    return None;
                };
                let j = curve.jet::<2>(u, side(u, hu));
                let [d, dd] = j.d;
                Jet {
                    point: curve.point(u),
                    d: [d, zero],
                    dd: [dd, zero, zero],
                }
            }
        };
        let finite = |v: &Vec3| v.length().is_finite();
        (jet.point.is_finite() && jet.d.iter().chain(&jet.dd).all(finite)).then_some(jet)
    }
}

impl Sheet<'_> {
    /// The parameters nearest `p`, and their point, by the first projection of the rounds.
    fn start(
        &self,
        licence: &Licence<'_>,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, [f64; 2])>, BodyqError> {
        let mut hint = Hint::default();
        let Some(near) = project(licence, self.of, p, &mut hint, budget, stop)? else {
            return Ok(None);
        };
        let ([lo, _], [hi, _]) = (self.lo, self.hi);
        let uv = match (near.uv, hint.t) {
            (Some(uv), _) => uv.to_array(),
            (None, Some(t)) => [t, 0.0],
            // An end of the edge: the nearer.
            (None, None) => {
                let far = |t| {
                    self.point([t, 0.0])
                        .map_or(f64::INFINITY, |q| q.distance(near.point))
                };
                [if far(lo) <= far(hi) { lo } else { hi }, 0.0]
            }
        };
        Ok(Some((near.point, uv)))
    }

    /// The parameters, in the box, of the face's point nearest `p`, from `near`; an edge's or a
    /// plane's are `near` itself.
    fn landed(
        &self,
        p: Point3,
        near: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[f64; 2], BodyqError> {
        let Feature::Face(face) = self.of else {
            return Ok(near);
        };
        let at = match face.surface() {
            Surface::Plane(_) => return Ok(near),
            s @ (Surface::Nurbs(_) | Surface::Procedural(_)) => {
                let [u, v] = near;
                let at = s.point_near(p, Point2::new(u, v), budget, stop);
                at.map_err(|e| BodyqError::of_surface(e, face.id()))?
            }
            _ => Some(surface_foot(face, p, budget, stop)?.0),
        };
        let mut out = at.map_or(near, Point2::to_array);
        for ((x, lo), hi) in out.iter_mut().zip(self.lo).zip(self.hi) {
            *x = x.max(lo).min(hi);
        }
        Ok(out)
    }
}

/// Half the squared distance over both features' parameters, with lengths for units.
struct Slope {
    /// The two points, and the first less the second.
    at: [Point3; 2],
    apart: Vec3,
    /// How `apart` goes with each parameter.
    x: [Vec3; 4],
    /// The length each parameter's unit moves its point, at least a rounding of the size over
    /// the parameter's range (a pole's turn moves nothing).
    unit: Params,
    /// The first and second derivatives, by length moved.
    g: Params,
    h: [Params; 4],
}

/// The search of one pair of features.
pub(super) struct Joint<'a> {
    a: Sheet<'a>,
    b: Sheet<'a>,
    /// The features, bent faces' spans apart.
    size: f64,
    /// How near is a contact, which ends a search.
    contact: f64,
}

impl<'a> Joint<'a> {
    /// The search of features `a` and `b` of bodies of `size`; `None` for a feature with no
    /// box of parameters.
    pub(super) fn new(
        _: &Licence<'_>,
        a: Feature<'a>,
        b: Feature<'a>,
        size: f64,
        contact: f64,
    ) -> Option<Self> {
        Some(Self {
            a: Sheet::new(a)?,
            b: Sheet::new(b)?,
            size,
            contact,
        })
    }

    /// Each parameter's range.
    fn range(&self) -> [(f64, f64); 4] {
        let ([a0, a1], [b0, b1]) = (self.a.lo, self.b.lo);
        let ([c0, c1], [d0, d1]) = (self.a.hi, self.b.hi);
        [(a0, c0), (a1, c1), (b0, d0), (b1, d1)]
    }

    fn clamped(&self, w: Params) -> Params {
        let mut out = w;
        for (x, (lo, hi)) in out.iter_mut().zip(self.range()) {
            *x = x.max(lo).min(hi);
        }
        out
    }

    fn slope(&self, [u, v, s, t]: Params) -> Option<Slope> {
        let (p, q) = (self.a.jet([u, v])?, self.b.jet([s, t])?);
        let apart = p.point - q.point;
        let ([pu, pv], [qs, qt]) = (p.d, q.d);
        let x = [pu, pv, -qs, -qt];
        let mut unit = [0.0; 4];
        for ((n, x), (lo, hi)) in unit.iter_mut().zip(x).zip(self.range()) {
            let least = if hi > lo {
                SETTLED * self.size / (hi - lo)
            } else {
                1.0
            };
            *n = x.length().max(least).max(f64::MIN_POSITIVE);
        }
        let ([puu, puv, pvv], [qss, qst, qtt]) = (p.dd, q.dd);
        let (r, none) = (apart, 0.0);
        let bend = [
            [r.dot(puu), r.dot(puv), none, none],
            [r.dot(puv), r.dot(pvv), none, none],
            [none, none, -r.dot(qss), -r.dot(qst)],
            [none, none, -r.dot(qst), -r.dot(qtt)],
        ];
        let mut h = [[0.0; 4]; 4];
        for (((row, bend), xi), ni) in h.iter_mut().zip(bend).zip(x).zip(unit) {
            for (((e, c), xj), nj) in row.iter_mut().zip(bend).zip(x).zip(unit) {
                *e = (xi.dot(xj) + c) / ni / nj;
            }
        }
        let mut g = [0.0; 4];
        for ((e, x), n) in g.iter_mut().zip(x).zip(unit) {
            *e = apart.dot(x) / n;
        }
        Some(Slope {
            at: [p.point, q.point],
            apart,
            x,
            unit,
            g,
            h,
        })
    }

    /// The parameters reached from `start`, no farther apart than there: a low place, or where
    /// no step went down any more or [`STEPS`] ran out. A unit of `budget` a step.
    pub(super) fn descend(
        &self,
        _: &Licence<'_>,
        start: Params,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Params>, BodyqError> {
        let mut w = self.clamped(start);
        let Some(mut at) = self.slope(w) else {
            return Ok(None);
        };
        let mut damping = 0.0_f64;
        for _ in 0..STEPS {
            stop.check()?;
            budget.charge(1)?;
            let apart = at.apart.length();
            if apart <= self.contact {
                break;
            }
            // How far the point is pushed, by length, where it may go.
            let mut push = 0.0_f64;
            for ((x, g), (lo, hi)) in w.iter().zip(at.g).zip(self.range()) {
                if !stays(*x, g, lo, hi) {
                    push = push.max(g.abs());
                }
            }
            let Some((step, used)) = self.step(w, &at, damping.max(LEAST_DAMPING), push) else {
                break;
            };
            damping = used;
            let long = step.iter().fold(0.0_f64, |m, s| m.max(s.abs()));
            let mut to = w;
            for ((x, s), n) in to.iter_mut().zip(step).zip(at.unit) {
                *x += s / n;
            }
            let to = self.landed(&at, step, self.clamped(to), budget, stop)?;
            let next = self.slope(to);
            if let Some(next) = next.filter(|n| n.apart.length() < apart) {
                (w, at) = (to, next);
                damping /= 16.0;
            } else if long <= SETTLED * self.size {
                let Some(beyond) = self.across(w, &at) else {
                    break;
                };
                let Some(next) = self.slope(beyond) else {
                    break;
                };
                (w, at, damping) = (beyond, next, 0.0);
            } else {
                // The damping under which the same push goes a quarter as far.
                damping = 4.0 * damping.max(push / long);
            }
        }
        Ok(Some(w))
    }

    /// `step` taken along the features' tangents at `at` and put back on them, `near` the same
    /// step taken in their parameters.
    fn landed(
        &self,
        at: &Slope,
        step: Params,
        near: Params,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Params, BodyqError> {
        let mut moves = [Vec3::new(0.0, 0.0, 0.0); 4];
        for (((m, x), s), n) in moves.iter_mut().zip(at.x).zip(step).zip(at.unit) {
            *m = x * (s / n);
        }
        let ([pu, pv, qs, qt], [p, q], [u, v, s, t]) = (moves, at.at, near);
        let [u, v] = self.a.landed(p + pu + pv, [u, v], budget, stop)?;
        let [s, t] = self.b.landed(q - qs - qt, [s, t], budget, stop)?;
        Ok([u, v, s, t])
    }

    /// The step from `w` to the low point of the second order there, kept in the parameters'
    /// box and no longer than the size, and the damping it took, at least `damping`. A
    /// parameter the step would take past its side goes to the side, and the others' step is
    /// taken again with it there: cut short by itself it would leave the points apart.
    fn step(&self, w: Params, at: &Slope, damping: f64, push: f64) -> Option<(Params, f64)> {
        let mut damping = damping;
        for _ in 0..DAMPINGS {
            let mut fixed = [None; 4];
            for (((f, x), g), (lo, hi)) in fixed.iter_mut().zip(w).zip(at.g).zip(self.range()) {
                *f = stays(x, g, lo, hi).then_some(0.0);
            }
            let mut step = damped(at, fixed, damping);
            for _ in 0..4 {
                let Some(s) = step else { break };
                let mut past = false;
                for ((((f, x), s), n), (lo, hi)) in fixed
                    .iter_mut()
                    .zip(w)
                    .zip(s)
                    .zip(at.unit)
                    .zip(self.range())
                {
                    if f.is_none() && !(lo..=hi).contains(&(x + s / n)) {
                        *f = Some((if s < 0.0 { lo - x } else { hi - x }) * n);
                        past = true;
                    }
                }
                if !past {
                    break;
                }
                step = damped(at, fixed, damping);
            }
            if let Some(s) = step
                && s.iter().all(|x| x.abs() <= self.size)
            {
                return Some((s, damping));
            }
            damping = 4.0 * damping.max(push / self.size);
        }
        None
    }

    /// The same two points by other parameters, from which the distance goes down: across a
    /// seam (the two sides of the range of `u` or `v` are one line there), or along another
    /// meridian of a pole (the point does not move with `u` or `v`). `None` where there are
    /// none.
    fn across(&self, w: Params, at: &Slope) -> Option<Params> {
        let same = SETTLED * self.size;
        let [u, v, s, t] = w;
        let away = at.apart;
        let turned = |sheet: &Sheet<'_>, uv: [f64; 2], away: Vec3| -> Option<[f64; 2]> {
            let here = sheet.point(uv)?;
            let (lo, hi) = (sheet.lo, sheet.hi);
            // The slope into the box at `uv` along its parameter `k`, where that is at a side.
            let inward = |uv: [f64; 2], k: usize| -> Option<f64> {
                let (x, lo, hi) = (*uv.get(k)?, *lo.get(k)?, *hi.get(k)?);
                let d = sheet.jet(uv)?.d.get(k)?.normalized()?.as_vec();
                let slope = away.dot(d);
                if x <= lo {
                    Some(slope)
                } else if x >= hi {
                    Some(-slope)
                } else {
                    None
                }
            };
            // A slope past what rounding makes of a level one.
            let down = |slope: f64| slope < -1e-9 * away.length();
            for (k, other) in [(0, 1), (1, 0)] {
                let (x, lo, hi) = (*uv.get(k)?, *lo.get(k)?, *hi.get(k)?);
                if lo >= hi {
                    continue;
                }
                let with = |x: f64| {
                    let mut to = uv;
                    if let Some(e) = to.get_mut(k) {
                        *e = x;
                    }
                    to
                };
                let is_here = |uv| sheet.point(uv).is_some_and(|p| p.distance(here) <= same);
                // Two samples, not a proof that the whole row is one point: the meridian gone to
                // is asked as well.
                if is_here(with(0.5 * (lo + hi))) && is_here(with(0.75 * lo + 0.25 * hi)) {
                    let step = (hi - lo) / MERIDIANS as f64;
                    let least = (0..MERIDIANS)
                        .map(|i| with(lo + step * (i as f64 + 0.5)))
                        .filter(|&to| is_here(to))
                        .filter_map(|to| Some((inward(to, other)?, to)))
                        .min_by(|x, y| x.0.total_cmp(&y.0));
                    if let Some((slope, to)) = least
                        && down(slope)
                    {
                        return Some(to);
                    }
                } else if x <= lo || x >= hi {
                    let to = with(if x <= lo { hi } else { lo });
                    if is_here(to) && inward(to, k).is_some_and(down) {
                        return Some(to);
                    }
                }
            }
            None
        };
        if let Some([u, v]) = turned(&self.a, [u, v], away) {
            return Some([u, v, s, t]);
        }
        turned(&self.b, [s, t], -away).map(|[s, t]| [u, v, s, t])
    }

    /// The pair of points at `w`. An edge's end is its vertex.
    fn pair(
        &self,
        licence: &Licence<'_>,
        [u, v, s, t]: Params,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Near, Near)>, BodyqError> {
        let mut near = |sheet: &Sheet<'_>, uv: [f64; 2]| -> Result<Option<Near>, BodyqError> {
            let Some(point) = sheet.point(uv) else {
                return Ok(None);
            };
            let [u, v] = uv;
            match sheet.of {
                Feature::Face(_) => Ok(Some(Near {
                    point,
                    entity: super::entity(licence, sheet.of),
                    uv: Some(Point2::new(u, v)),
                })),
                Feature::Edge(_) => {
                    let mut hint = Hint {
                        uv: None,
                        t: Some(u),
                    };
                    project(licence, sheet.of, point, &mut hint, budget, stop)
                }
            }
        };
        let (Some(p), Some(q)) = (near(&self.a, [u, v])?, near(&self.b, [s, t])?) else {
            return Ok(None);
        };
        Ok(Some((p, q)))
    }
}

/// Whether a parameter `x` in `[lo, hi]` with slope `g` is held at a side: it would go on out.
fn stays(x: f64, g: f64, lo: f64, hi: f64) -> bool {
    lo >= hi || (x <= lo && g >= 0.0) || (x >= hi && g <= 0.0)
}

/// The step to the low point of the slope's own second order, each parameter's second
/// derivative raised by `damping`, those `fixed` taking the step given; `None` where that has
/// none.
fn damped(at: &Slope, fixed: [Option<f64>; 4], damping: f64) -> Option<Params> {
    let mut m = [[0.0_f64; 5]; 4];
    for (i, (((row, h), g), own)) in m.iter_mut().zip(at.h).zip(at.g).zip(fixed).enumerate() {
        let mut to = own.unwrap_or(-g);
        for (j, ((e, x), other)) in row.iter_mut().zip(h).zip(fixed).enumerate() {
            *e = match (own, other) {
                (None, None) if i == j => x + damping,
                (None, None) => x,
                (Some(_), _) if i == j => 1.0,
                (Some(_), _) => 0.0,
                (None, Some(s)) => {
                    to -= x * s;
                    0.0
                }
            };
        }
        if let Some(e) = row.last_mut() {
            *e = to;
        }
    }
    // Elimination on the diagonal: every pivot is above nought just where the form has a low
    // point.
    for c in 0..4 {
        let row = *m.get(c)?;
        let pivot = *row.get(c)?;
        if pivot.is_nan() || pivot <= 0.0 {
            return None;
        }
        for below in m.iter_mut().skip(c + 1) {
            let k = *below.get(c)? / pivot;
            for (x, y) in below.iter_mut().zip(row).skip(c) {
                *x -= k * y;
            }
        }
    }
    let mut out = [0.0; 4];
    for c in (0..4).rev() {
        let row = m.get(c)?;
        let known: f64 = row.iter().zip(out).skip(c + 1).map(|(x, y)| x * y).sum();
        *out.get_mut(c)? = (row.last()? - known) / row.get(c)?;
    }
    out.iter().all(|x| x.is_finite()).then_some(out)
}

/// A piece of a face's box of parameters with a box of its points.
struct Span {
    uv: Extent2d,
    bx: Extent3d,
}

/// The pieces of `sheet`'s face that may hold a point of it: a NURBS face's between its knots,
/// another's by quarters of a turn, or of the box, in each direction. None for an edge. A unit
/// of `budget` a piece.
fn spans(sheet: &Sheet<'_>, budget: &mut Budget, stop: &Stop) -> Result<Vec<Span>, BodyqError> {
    let Feature::Face(face) = sheet.of else {
        return Ok(Vec::new());
    };
    let cuts = |lo: f64, hi: f64, knots: Option<&[f64]>| -> Vec<f64> {
        let mut at = vec![lo];
        match knots {
            Some(knots) => {
                for &k in knots {
                    if k < hi && at.last().is_some_and(|&l| k > l) {
                        at.push(k);
                    }
                }
            }
            None => at.extend([0.25, 0.5, 0.75].map(|f| lo + f * (hi - lo))),
        }
        at.push(hi);
        at
    };
    let exact = face.surface().exact();
    let ([u0, v0], [u1, v1]) = (sheet.lo, sheet.hi);
    let (us, vs) = match exact.as_ref() {
        Surface::Nurbs(n) => (
            cuts(u0, u1, Some(n.knots(ParamAxis::U))),
            cuts(v0, v1, Some(n.knots(ParamAxis::V))),
        ),
        // A cone is straight along `v`.
        Surface::Cone(_) => (cuts(u0, u1, None), vec![v0, v1]),
        Surface::Plane(_) => (vec![u0, u1], vec![v0, v1]),
        _ => (cuts(u0, u1, None), cuts(v0, v1, None)),
    };
    let mut sides = face.cell_sides();
    let mut out = Vec::new();
    for u in us.windows(2) {
        for v in vs.windows(2) {
            let (&[u0, u1], &[v0, v1]) = (u, v) else {
                continue;
            };
            stop.check()?;
            budget.charge(1)?;
            let Some(uv) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                continue;
            };
            if sides.side_of(uv) == Some(UvSide::Outside) {
                continue;
            }
            if let Some(bx) = face.surface().box_over(uv) {
                out.push(Span { uv, bx });
            }
        }
    }
    Ok(out)
}

/// A pair of spans to start from: the distance of their boxes, that of the boxes' middles, and
/// the spans' places in their lists. Nearer comes first by those four in turn.
#[derive(Clone, Copy, Debug)]
struct Start {
    gap: f64,
    middles: f64,
    spans: (usize, usize),
}

impl Start {
    fn before(&self, other: &Self) -> bool {
        self.gap
            .total_cmp(&other.gap)
            .then(self.middles.total_cmp(&other.middles))
            .then(self.spans.cmp(&other.spans))
            .is_lt()
    }
}

/// The first [`MAX_STARTS`] of the pairs of a span of `sa` and one of `sb` whose boxes are
/// nearer than `least`, in the order of [`Start`]. No more are ever held: the pairs are read one
/// by one, a unit of `budget` each and one a span of `sa`.
fn shortlist(
    sa: &[Span],
    sb: &[Span],
    least: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Start>, BodyqError> {
    let mut unit = || -> Result<(), BodyqError> {
        stop.check()?;
        Ok(budget.charge(1)?)
    };
    let tree = BoxTree::new(&sb.iter().map(|s| s.bx).collect::<Vec<_>>());
    let mut space = Overlaps::new();
    let mut kept: Vec<Start> = Vec::with_capacity(MAX_STARTS + 1);
    for (i, x) in sa.iter().enumerate() {
        unit()?;
        let end = tree.visit(&x.bx, least, &mut space, |j, bx| {
            if let Err(e) = unit() {
                return ControlFlow::Break(e);
            }
            let start = Start {
                gap: boxes_apart(&x.bx, bx),
                middles: x.bx.mid().distance(bx.mid()),
                spans: (i, j),
            };
            let full = kept.len() == MAX_STARTS;
            if start.gap < least && !(full && kept.last().is_some_and(|l| l.before(&start))) {
                kept.insert(kept.partition_point(|k| k.before(&start)), start);
                kept.truncate(MAX_STARTS);
            }
            ControlFlow::Continue(())
        });
        if let ControlFlow::Break(e) = end {
            return Err(e);
        }
    }
    Ok(kept)
}

/// Gives `take` the pairs of points that searches of `joint` end at: from the seed point `pb`
/// near the second feature, and for two faces from the middles of the pairs of their spans in
/// [`shortlist`] whose boxes are nearer than the nearest pair kept, until it breaks off. `take`
/// answers with the nearest distance kept, and `seeded` is how far apart the features may be
/// by their seed. A pair is given as soon as it is found, so a budget that ends or a stop
/// loses none.
pub(super) fn nearest(
    licence: &Licence<'_>,
    joint: &Joint<'_>,
    pb: Point3,
    seeded: f64,
    take: &mut dyn FnMut(Near, Near) -> ControlFlow<(), f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ControlFlow<()>, BodyqError> {
    let mut least = seeded;
    let mut run = |w: Params, least: &mut f64, budget: &mut Budget| {
        let Some(w) = joint.descend(licence, w, budget, stop)? else {
            return Ok(ControlFlow::Continue(()));
        };
        let Some((p, q)) = joint.pair(licence, w, budget, stop)? else {
            return Ok(ControlFlow::Continue(()));
        };
        Ok::<_, BodyqError>(match take(p, q) {
            ControlFlow::Break(()) => ControlFlow::Break(()),
            ControlFlow::Continue(d) => {
                *least = least.min(d);
                ControlFlow::Continue(())
            }
        })
    };
    if let Some((q, [s, t])) = joint.b.start(licence, pb, budget, stop)?
        && let Some((_, [u, v])) = joint.a.start(licence, q, budget, stop)?
        && run([u, v, s, t], &mut least, budget)?.is_break()
    {
        return Ok(ControlFlow::Break(()));
    }
    let (Feature::Face(fa), Feature::Face(fb)) = (joint.a.of, joint.b.of) else {
        return Ok(ControlFlow::Continue(()));
    };
    // Two faces farther apart than the nearest pair have nothing nearer.
    if let (Some(x), Some(y)) = (fa.bounding_box(), fb.bounding_box())
        && boxes_apart(&x, &y) >= least
    {
        return Ok(ControlFlow::Continue(()));
    }
    let (sa, sb) = (
        spans(&joint.a, budget, stop)?,
        spans(&joint.b, budget, stop)?,
    );
    for start in shortlist(&sa, &sb, least, budget, stop)? {
        if start.gap >= least {
            break;
        }
        let (i, j) = start.spans;
        let (Some(x), Some(y)) = (sa.get(i), sb.get(j)) else {
            continue;
        };
        let (m, n) = (x.uv.mid(), y.uv.mid());
        if run([m.x, m.y, n.x, n.y], &mut least, budget)?.is_break() {
            return Ok(ControlFlow::Break(()));
        }
    }
    Ok(ControlFlow::Continue(()))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    const SIDE: usize = 12;

    /// The boxes of a flat unit square at `z` cut into [`SIDE`] by [`SIDE`].
    fn grid(z: f64) -> Vec<Span> {
        let at = |i: usize| i as f64 / SIDE as f64;
        (0..SIDE * SIDE)
            .map(|k| {
                let (i, j) = (k / SIDE, k % SIDE);
                let (x0, y0, x1, y1) = (at(i), at(j), at(i + 1), at(j + 1));
                Span {
                    uv: Extent2d::from_bounds(x0, y0, x1, y1).unwrap(),
                    bx: Extent3d::from_corners(Point3::new(x0, y0, z), Point3::new(x1, y1, z))
                        .unwrap(),
                }
            })
            .collect()
    }

    /// Two squares 2 apart with a bound of 2.5: every pair of pieces is nearer than that, and
    /// the first of them all in the order of [`Start`] are given.
    #[test]
    fn the_shortlist_is_the_first_of_every_pair() {
        let (a, b, least) = (grid(0.0), grid(2.0), 2.5);
        let mut budget = Budget::new(1 << 20);
        let kept = shortlist(&a, &b, least, &mut budget, &Stop::new()).unwrap();
        let mut every: Vec<Start> = Vec::new();
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                every.push(Start {
                    gap: boxes_apart(&x.bx, &y.bx),
                    middles: x.bx.mid().distance(y.bx.mid()),
                    spans: (i, j),
                });
            }
        }
        assert!(every.iter().all(|s| s.gap < least));
        every.sort_by(|x, y| {
            (x.gap.total_cmp(&y.gap))
                .then(x.middles.total_cmp(&y.middles))
                .then(x.spans.cmp(&y.spans))
        });
        let spans = |s: &[Start]| s.iter().map(|s| s.spans).collect::<Vec<_>>();
        assert_eq!(kept.len(), MAX_STARTS);
        assert_eq!(spans(&kept), spans(every.get(..MAX_STARTS).unwrap()));
        assert_eq!(budget.used(), (a.len() + a.len() * b.len()) as u64);
    }

    #[test]
    fn a_shortlist_ends_with_its_budget_and_when_stopped() {
        let (a, b) = (grid(0.0), grid(2.0));
        let mut budget = Budget::new(100);
        let short = shortlist(&a, &b, 2.5, &mut budget, &Stop::new());
        assert!(matches!(short, Err(BodyqError::Exhausted { limit: 100 })));
        let stop = Stop::new();
        stop.set();
        let stopped = shortlist(&a, &b, 2.5, &mut Budget::new(100), &stop);
        assert!(matches!(stopped, Err(BodyqError::Cancelled)));
    }
}
