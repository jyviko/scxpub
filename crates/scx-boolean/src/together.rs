// Written for solidcorex. Apache-2.0.
//! Every place two curves are within a distance of each other, proved to be all of them
//! ([`together`], row PF7867).
//!
//! [`Curve::meetings`] proves its list where the curves only cross. It does not where they run
//! together, or leave a common end at a small angle, though each such stretch can be proved by
//! itself. So here:
//!
//! 1. The runs it proves are taken. Two neighbours are one run where the piece between them is
//!    proved within the distance too (two copies of one traced curve, whose breaks a few
//!    distances apart end a run at each).
//! 2. At an end of either curve that lies on the other, the stretch from it along which the two
//!    are proved within the distance is one contact, that end's.
//! 3. What is left of the first curve is searched again, each part by itself, and has to be
//!    proved. If any is not, there is no answer.
//!
//! That a stretch of the first curve runs along one part of the second does not say that no
//! other part of the second is near it. It says so only where the second curve is proved never
//! to come back near itself ([`single`]): every point of it near the stretch is then the one the
//! stretch is paired with. A second curve that does come back (an edge out along a line and back
//! beside it) is read from the other curve instead, and where both do there is no answer.
//!
//! Decided in that order for every pair; the second search is of other ranges than the first.

use scx_curve::circle_gap::one_circle;
use scx_curve::proximity::TangentCone;
use scx_curve::{Curve, CurveError, Meeting, Meetings};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::sin_cos;
use scx_num::units::Length;

use crate::contact::farthest;
use crate::error::BooleanError;

/// The halvings that find how far a contact at an end reaches ([`Pair::contact_at`]): to a
/// millionth of the range. Where it stops decides nothing, the stretch is proved after.
const HALVINGS: u32 = 20;

/// The half angle of the tangent cones [`single`] cuts a curve into pieces for, rounding over a
/// 32nd of a turn: a circle's sixteenths.
const FLAT: f64 = 0.2;

/// The most halvings to such a piece.
const PIECE_HALVINGS: u32 = 10;

/// The most pieces, each tried against each.
const PIECES: usize = 64;

/// The most two tangents of two pieces that follow each other may differ by. Two flat pieces
/// that join smoothly never differ by more; a corner does.
const MOST_TURN: f64 = 4.0 * FLAT;

/// The farthest the two ends of a closed curve may be apart, as a part of the distance.
const CLOSED: f64 = 0.01;

/// Where two curves are within a distance of each other, all of it proved ([`together`]).
#[derive(Debug, Clone, Default)]
pub(crate) struct Together {
    /// The points they meet at, by the parameter of each.
    pub(crate) points: Vec<[f64; 2]>,
    /// The stretches they run together along.
    pub(crate) runs: Vec<Run>,
    /// The stretches they are within the distance of each other along from an end of one of
    /// them that lies on the other.
    pub(crate) from_ends: Vec<Run>,
}

impl Together {
    /// The same read from the other curve.
    pub(crate) fn turned(&self) -> Self {
        let turn = |x: &[Run]| x.iter().map(Run::turned).collect();
        Self {
            points: self.points.iter().map(|&[t, u]| [u, t]).collect(),
            runs: turn(&self.runs),
            from_ends: turn(&self.from_ends),
        }
    }

    /// Every stretch the two are within the distance of each other along.
    pub(crate) fn stretches(&self) -> impl Iterator<Item = &Run> {
        self.runs.iter().chain(&self.from_ends)
    }

    /// The ends of the runs, by the parameter of each of the two curves `c`, those within `r`.
    pub(crate) fn run_ends(&self, [c, d]: [&Curve; 2], r: f64) -> Vec<[f64; 2]> {
        self.runs
            .iter()
            .flat_map(Run::ends)
            .filter(|&[t, u]| c.point(t).distance(d.point(u)) <= r)
            .collect()
    }
}

/// Every place two curves over their ranges are within `r` of each other in space (module
/// docs). `None` where that is not proved, which is never the same as no place.
///
/// Two arcs of one circle within `r` ([`one_circle`]) need no second search: what they share is
/// the overlap of the two arcs.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`] from the searches.
pub(crate) fn together(
    [(c, over), (d, d_over)]: [(&Curve, Extent1d); 2],
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Together>, BooleanError> {
    let mut pair = Pair {
        c: (c, over),
        d: (d, d_over),
        r,
        budget,
        stop,
    };
    let Some(met) = pair.search(over)? else {
        return Ok(None);
    };
    let runs = runs(&met);
    let one = match (c, d) {
        (Curve::Circle(a), Curve::Circle(b)) => one_circle(a, over, b, d_over, r),
        _ => false,
    };
    if met.proved || one {
        return Ok(Some(Together {
            points: points(&met),
            runs,
            from_ends: Vec::new(),
        }));
    }
    if met.owed.is_some() {
        return Ok(None);
    }
    pair.complete(runs)
}

/// Whether `c` over `over` is proved never to come back near itself: no point is within `r` of
/// two places of it that are not one contact. It is cut into pieces whose tangents are known to
/// a cone; two pieces that follow each other (the last and the first of a closed one too) turn
/// by less than [`MOST_TURN`] together, and any other two are proved [`Curve::proved_apart`] by
/// `4 r`. `false` proves nothing.
///
/// Let `x` be within `r` of the places `p` and `q`. They are within `2 r` of each other, so on
/// one piece or on two that follow each other. The directions from `p` to any place `o` between
/// them and on to `q` differ by at most the turn `T`, so `o` lies within `h tan(T / 2)` of the
/// middle of `pq`, `h` half its length, and `x` within `sqrt(r^2 - h^2)`: `o` is within
/// `r / cos(T / 2)`, 1.09 `r`, of `x`. So a stretch of another curve paired with one of this has
/// no second contact with it: whatever is near both is, all along between, within 1.09 `r`. At a
/// corner that bound is of no use (a V of 48 degrees has two contacts `2.4 r` from its corner,
/// each `r` from its own limb), so a curve with a corner sharper than that is not single.
///
/// A corner is only ever between two pieces: a curve is cut first where one may stand.
// perf: at most `PIECES` squared halves, a unit each, most told apart by their boxes, only for
// two curves whose meetings are not proved at once
fn single(
    c: &Curve,
    over: Extent1d,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let gap = 4.0 * r;
    let mut pieces: Vec<(Extent1d, TangentCone)> = Vec::new();
    let mut work = vec![(over, 0)];
    while let Some((x, halved)) = work.pop() {
        let cone = c.tangent_cone(x.min(), x.max());
        if let Some(cone) = cone.filter(|k| k.half_angle < FLAT) {
            pieces.push((x, cone));
        } else {
            let (at, deeper) = corner_in(c, x).map_or_else(|| (x.mid(), 1), |t| (t, 0));
            let halves = Extent1d::new(x.min(), at).zip(Extent1d::new(at, x.max()));
            let Some((lo, hi)) = halves.filter(|_| halved + deeper <= PIECE_HALVINGS) else {
                return Ok(false);
            };
            // the first half next, so the pieces come in the curve's order
            work.extend([(hi, halved + deeper), (lo, halved + deeper)]);
        }
        if pieces.len() + work.len() > PIECES {
            return Ok(false);
        }
    }
    let on = |x: &TangentCone, y: &TangentCone| {
        let (_, least) = sin_cos(MOST_TURN - x.half_angle - y.half_angle);
        x.axis.dot(y.axis) > least
    };
    let closed = c.point(over.min()).distance(c.point(over.max())) <= CLOSED * r;
    let last = pieces.len().saturating_sub(1);
    for (i, (x, along)) in pieces.iter().enumerate() {
        for (j, (y, next)) in pieces.iter().enumerate().skip(i + 1) {
            budget.charge(1)?;
            let held = if j == i + 1 {
                on(along, next)
            } else if closed && i == 0 && j == last {
                on(next, along)
            } else {
                match c.proved_apart(*x, c, *y, Length::from_mm(gap), stop) {
                    Ok(apart) => apart,
                    Err(CurveError::Stopped) => return Err(BooleanError::Cancelled),
                    Err(_) => false,
                }
            };
            if !held {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The place inside `x` where `c` may have a corner that is nearest its middle: a knot as often
/// repeated as the degree.
fn corner_in(c: &Curve, x: Extent1d) -> Option<f64> {
    let Curve::Nurbs(n) = c else {
        return None;
    };
    let mid = x.mid();
    n.knot_vector()
        .breakpoints_from(x.min())
        .take_while(|&(t, _)| t < x.max())
        .filter(|&(t, times)| t > x.min() && times >= n.degree())
        .map(|(t, _)| t)
        .min_by(|s, t| (s - mid).abs().total_cmp(&(t - mid).abs()))
}

/// A stretch two curves run together along, and whether they run opposite ways.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Run {
    /// The range of each.
    pub(crate) over: [Extent1d; 2],
    /// Whether the second runs along it against the first.
    pub(crate) reversed: bool,
}

impl Run {
    /// The same read from the other curve.
    const fn turned(&self) -> Self {
        let [t, u] = self.over;
        Self {
            over: [u, t],
            reversed: self.reversed,
        }
    }

    /// Its two ends in the first curve's order, by the parameter of each curve.
    const fn ends(&self) -> [[f64; 2]; 2] {
        let [t, u] = self.over;
        if self.reversed {
            [[t.min(), u.max()], [t.max(), u.min()]]
        } else {
            [[t.min(), u.min()], [t.max(), u.max()]]
        }
    }
}

fn runs(met: &Meetings) -> Vec<Run> {
    met.meets
        .iter()
        .filter_map(|m| match *m {
            Meeting::Overlap { over, reversed, .. } => Some(Run { over, reversed }),
            Meeting::Point { .. } => None,
        })
        .collect()
}

fn points(met: &Meetings) -> Vec<[f64; 2]> {
    met.meets
        .iter()
        .filter_map(|m| match *m {
            Meeting::Point { t, .. } => Some(t),
            Meeting::Overlap { .. } => None,
        })
        .collect()
}

/// The two curves over their ranges, the distance, and what the searches run under.
struct Pair<'a> {
    c: (&'a Curve, Extent1d),
    d: (&'a Curve, Extent1d),
    r: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Pair<'_> {
    /// `x`, the curves' own refusals as `None`.
    fn read<T>(x: Result<T, CurveError>) -> Result<Option<T>, BooleanError> {
        match x {
            Ok(x) => Ok(Some(x)),
            Err(CurveError::Exhausted(x)) => Err(BooleanError::of_budget(x)),
            Err(CurveError::Stopped) => Err(BooleanError::Cancelled),
            Err(_) => Ok(None),
        }
    }

    /// Where the first curve over `over` meets the second.
    fn search(&mut self, over: Extent1d) -> Result<Option<Meetings>, BooleanError> {
        let (d, d_over) = self.d;
        Self::read(
            self.c
                .0
                .meetings(over, d, d_over, self.r, self.budget, self.stop),
        )
    }

    /// Whether the two are proved within the distance along a path from `from` to `to`.
    fn near(&mut self, from: [f64; 2], to: [f64; 2]) -> Result<bool, BooleanError> {
        let along = self
            .c
            .0
            .proved_along(self.d.0, from, to, self.r, self.budget, self.stop);
        Ok(Self::read(along)?.unwrap_or(false))
    }

    /// The point of `on` nearest `p`, and how far it is.
    fn foot(
        &mut self,
        (on, over): (&Curve, Extent1d),
        p: scx_num::vector3d::Point3,
    ) -> Result<Option<(f64, f64)>, BooleanError> {
        let inv = Self::read(on.invert_within(p, Some(&over), self.budget, self.stop))?;
        Ok(inv.map(|inv| {
            let f = on.foot_within(&over, p, inv);
            (f.at, f.distance)
        }))
    }

    /// Every place the two are within the distance, `runs` stretches along which they are found
    /// to run together: read against whichever is proved [`single`], the second first.
    fn complete(mut self, runs: Vec<Run>) -> Result<Option<Together>, BooleanError> {
        let ((c, over), (d, d_over)) = (self.c, self.d);
        if single(d, d_over, self.r, self.budget, self.stop)? {
            return self.whole(runs);
        }
        if !single(c, over, self.r, self.budget, self.stop)? {
            return Ok(None);
        }
        // the second comes back near itself, the first does not: read from the second, whose
        // every other stretch is then searched
        (self.c, self.d) = (self.d, self.c);
        match self.search(d_over)? {
            Some(met) if met.owed.is_none() => {
                Ok(self.whole(self::runs(&met))?.map(|x| x.turned()))
            }
            _ => Ok(None),
        }
    }

    /// Every place the two are within the distance, `runs` those along which they are found to
    /// run together (module docs), the second curve proved [`single`].
    fn whole(&mut self, runs: Vec<Run>) -> Result<Option<Together>, BooleanError> {
        let (c, over) = self.c;
        let runs = self.joined(runs)?;
        let mut out = Together {
            points: Vec::new(),
            runs,
            from_ends: Vec::new(),
        };
        self.at_ends(&mut out)?;
        let mut held: Vec<Extent1d> = out.stretches().map(|x| x.over[0]).collect();
        held.sort_by(|x, y| x.min().total_cmp(&y.min()));
        let mut from = over.min();
        let last = [over.max(), over.max()];
        for [to, next] in held.iter().map(|t| [t.min(), t.max()]).chain([last]) {
            if let Some(rest) = Extent1d::new(from, to).filter(|x| x.min() < x.max())
                // what is left within `r` of one end of it is that end
                && ![from, to].into_iter().any(|t| farthest(c, rest, c.point(t)) <= self.r)
            {
                match self.search(rest)? {
                    // a meeting where a stretch ends is that stretch's
                    Some(met) if met.proved => out.points.extend(
                        points(&met)
                            .into_iter()
                            .filter(|&[t, _]| !held.iter().any(|x| x.contains_value(t, 0.0))),
                    ),
                    _ => return Ok(None),
                }
            }
            from = from.max(next);
        }
        Ok(Some(out))
    }

    /// `runs` in the first curve's order, two neighbours as one where the piece between them
    /// is proved within the distance.
    fn joined(&mut self, mut runs: Vec<Run>) -> Result<Vec<Run>, BooleanError> {
        runs.sort_by(|x, y| x.over[0].min().total_cmp(&y.over[0].min()));
        let mut out: Vec<Run> = Vec::with_capacity(runs.len());
        for run in runs {
            if let Some(last) = out.last_mut().filter(|x| x.reversed == run.reversed) {
                let ([_, from], [to, _]) = (last.ends(), run.ends());
                // onwards in both, never back over the second curve's seam
                let on = from[0] <= to[0] && (from[1] <= to[1]) != last.reversed;
                if on && (from == to || self.near(from, to)?) {
                    let ([t, u], [t1, u1]) = (last.over, run.over);
                    last.over = [t.union(t1), u.union(u1)];
                    continue;
                }
            }
            out.push(run);
        }
        Ok(out)
    }

    /// Adds to `out` the contacts at the ends of either curve that lie on the other and in no
    /// stretch of `out` yet, each as far along the first curve as it is proved.
    // perf: at most 8 stretches, each `HALVINGS` feet and one proof, only for two curves whose
    // meetings are not proved at once
    fn at_ends(&mut self, out: &mut Together) -> Result<(), BooleanError> {
        let ((c, over), (d, d_over)) = (self.c, self.d);
        let mut at: Vec<f64> = vec![over.min(), over.max()];
        for u in [d_over.min(), d_over.max()] {
            if let Some((t, gap)) = self.foot((c, over), d.point(u))?
                && gap <= self.r
            {
                at.push(t);
            }
        }
        for t in at {
            for end in [over.min(), over.max()] {
                // in a stretch that goes on that way: held already
                let beyond = |x: &Extent1d| if end > t { x.max() > t } else { x.min() < t };
                if out
                    .stretches()
                    .any(|Run { over: [x, _], .. }| x.contains_value(t, 0.0) && beyond(x))
                {
                    continue;
                }
                if let Some(x) = self.contact_at(t, end)? {
                    out.from_ends.push(x);
                }
            }
        }
        Ok(())
    }

    /// The stretch of the first curve from `t` towards `end` proved within the distance of the
    /// second: as far as it is within half of it, so that what is left starts clear of the
    /// proof's own bound. `None` where the curves are not proved within it at all.
    fn contact_at(&mut self, t: f64, end: f64) -> Result<Option<Run>, BooleanError> {
        let ((c, _), (d, d_over)) = (self.c, self.d);
        if t == end {
            return Ok(None);
        }
        let Some((start, gap)) = self.foot((d, d_over), c.point(t))? else {
            return Ok(None);
        };
        if gap > 0.5 * self.r {
            return Ok(None);
        }
        let (mut on, mut off) = ((t, start), end);
        for _ in 0..HALVINGS {
            let mid = 0.5 * (on.0 + off);
            match self.foot((d, d_over), c.point(mid))? {
                Some((u, gap)) if gap <= 0.5 * self.r => on = (mid, u),
                _ => off = mid,
            }
        }
        if on.0 == t {
            return Ok(None);
        }
        // the start's other name, where the second curve is closed there
        let p = c.point(t);
        for u in [start, d_over.min(), d_over.max()] {
            if d.point(u).distance(p) <= self.r && u != on.1 && self.near([t, u], [on.0, on.1])? {
                let range = |x: f64, y: f64| Extent1d::new(x.min(y), x.max(y));
                let reversed = (on.0 > t) != (on.1 > u);
                let over = range(t, on.0).zip(range(u, on.1));
                return Ok(over.map(|(t, u)| Run {
                    over: [t, u],
                    reversed,
                }));
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_curve::{Circle, Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath::sin_cos;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{Pair, Run, Together, single, together};

    const R: f64 = 1e-5;

    fn over(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// The circle of radius 10 about `(0, 10 + up, 0)`, its start at the lowest point.
    fn wheel(up: f64) -> Curve {
        let f = Frame::new(Point3::new(0.0, 10.0 + up, 0.0), Vec3::Z, -Vec3::Y).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap())
    }

    fn floor() -> Curve {
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap())
    }

    fn read(c: (&Curve, Extent1d), d: (&Curve, Extent1d)) -> Option<Together> {
        together([c, d], R, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// An arc that starts on a line it is tangent to is within the distance `r` of it as far as
    /// `sqrt(2 * 10 r)`: one contact, the end's, and nothing past it. Raised past the distance
    /// it has none, proved.
    #[test]
    fn an_arc_leaving_a_line_it_touches_at_its_end_has_that_contact_alone() {
        let (line, along) = (floor(), over(-5.0, 5.0));
        let (arc, turn) = (wheel(0.0), over(0.0, 1.0));
        for swapped in [false, true] {
            let got = if swapped {
                read((&line, along), (&arc, turn)).unwrap().turned()
            } else {
                read((&arc, turn), (&line, along)).unwrap()
            };
            assert!(got.runs.is_empty(), "{got:?}");
            let far = (20.0 * R).sqrt();
            for Run { over: [t, _], .. } in got.stretches() {
                assert!(t.min() == 0.0 && 10.0 * t.max() <= far, "{got:?}");
            }
            for [t, _] in &got.points {
                assert!(10.0 * t <= far, "{got:?}");
            }
            assert!(got.stretches().count() + got.points.len() == 1, "{got:?}");
        }
        let clear = read((&wheel(1e-4), turn), (&line, along)).unwrap();
        assert!(
            clear.points.is_empty() && clear.stretches().count() == 0,
            "{clear:?}"
        );
    }

    /// A U on the sphere of radius 100 about the origin: out along the parallel `z = heights[0]`
    /// from the angle `-0.05` to `0.05`, by a meridian to `z = heights[1]` and back along that
    /// parallel, a quadratic arc each, the pieces' breaks at `breaks` of `0..1`.
    fn there_and_back(heights: [f64; 2], breaks: [f64; 2]) -> Curve {
        let (sin, cos) = sin_cos(0.05);
        let at = |z: f64, side: f64| {
            let rho = (1e4 - z * z).sqrt();
            Vec3::new(rho * cos, side * rho * sin, z)
        };
        let [out, back] = heights;
        let ends = [at(out, -1.0), at(out, 1.0), at(back, 1.0), at(back, -1.0)];
        // each arc's centre, and the middle control point where its end tangents meet
        let centres = [
            Vec3::new(0.0, 0.0, out),
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, back),
        ];
        let (mut points, mut weights) = (vec![ends[0]], vec![1.0]);
        for (k, o) in centres.into_iter().enumerate() {
            let (a, b) = (ends[k] - o, ends[k + 1] - o);
            let half = (a + b) * 0.5;
            // cos^2 of half the angle
            let c2 = half.dot(half) / a.dot(a);
            points.extend([o + half * (1.0 / c2), ends[k + 1]]);
            weights.extend([c2.sqrt(), 1.0]);
        }
        let [p, q] = breaks;
        let knots = vec![0.0, 0.0, 0.0, p, p, q, q, 1.0, 1.0, 1.0];
        let knots = KnotVector::new(2, knots).unwrap();
        let points = points.into_iter().map(|v| [v.x, v.y, v.z]).collect();
        let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        Curve::Nurbs(Arc::new(c))
    }

    /// A limb of a U along another copy of the U whose limbs, 0.05 apart, take other parts of
    /// the range: at the middle of the limb a coarse look along the copy finds its other limb
    /// nearer. The run is read the way the two really go, from either of them.
    #[test]
    fn a_limb_of_a_curve_out_and_back_runs_along_its_own_copy() {
        let x = there_and_back([0.025, -0.025], [0.8, 0.84]);
        let y = there_and_back([0.025, -0.025], [0.16, 0.2]);
        let against = there_and_back([-0.025, 0.025], [0.16, 0.2]);
        let whole = over(0.0, 1.0);
        for (limb, on_y, on_against) in [
            (over(0.0, 0.8), over(0.0, 0.16), over(0.2, 1.0)),
            (over(0.84, 1.0), over(0.2, 1.0), over(0.0, 0.16)),
        ] {
            for (mate, on, reversed) in [(&y, on_y, false), (&against, on_against, true)] {
                for swapped in [false, true] {
                    let got = if swapped {
                        read((mate, whole), (&x, limb)).unwrap().turned()
                    } else {
                        read((&x, limb), (mate, whole)).unwrap()
                    };
                    let at = |r: &&Run| r.over[0].contains_value(limb.mid(), 0.0);
                    let runs: Vec<&Run> = got.stretches().filter(at).collect();
                    assert_eq!(runs.len(), 1, "{got:?}");
                    assert_eq!(runs[0].reversed, reversed, "{got:?}");
                    assert!(runs[0].over[1].contains_value(on.mid(), 0.0), "{got:?}");
                    assert!(on.contains_value(runs[0].over[1].mid(), 0.0), "{got:?}");
                }
            }
        }
    }

    /// An edge out along the equator `0.35 R` above it, round past its end and back `0.9 R`
    /// below. Either leg runs along the whole of the equator, so a run found along one of them
    /// leaves none of the equator to search and says nothing of the other: no answer, from
    /// either curve, and never one leg alone.
    #[test]
    fn an_edge_out_and_back_along_another_is_not_read_as_one_of_its_legs() {
        let legs = there_and_back([0.35 * R, -0.9 * R], [0.45, 0.55]);
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let equator =
            Curve::Circle(Circle::new(f, Length::from_mm(100.0), Sense::Forward).unwrap());
        let (whole, arc) = (over(0.0, 1.0), over(-0.04, 0.04));
        assert!(read((&legs, whole), (&equator, arc)).is_none());
        assert!(read((&equator, arc), (&legs, whole)).is_none());
    }

    /// Two such edges, each with its legs near both of the other's: which leg runs along which
    /// is not told, so there is no answer.
    #[test]
    fn two_edges_out_and_back_within_the_distance_are_not_told_apart() {
        let x = there_and_back([0.35 * R, -0.35 * R], [0.45, 0.55]);
        let y = there_and_back([0.3 * R, -0.3 * R], [0.3, 0.4]);
        let whole = over(0.0, 1.0);
        for (a, b) in [(&x, &y), (&y, &x)] {
            assert!(read((a, whole), (b, whole)).is_none());
        }
    }

    /// A V whose limbs stand 24 degrees either side of a segment along its middle, from 1.12 to
    /// 2.4 of the distance from the corner: the whole segment is near either limb, and the
    /// corner near none of it. Told of one limb's run alone, neither curve's reading ends with
    /// that one.
    #[test]
    fn one_limb_of_a_bend_never_stands_for_both() {
        let (sin, cos) = sin_cos(24.0_f64.to_radians());
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let points = vec![[cos, -sin, 0.0], [0.0; 3], [cos, sin, 0.0]];
        let bend = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let (line, whole) = (floor(), over(0.0, 1.0));
        let part = over(1.12 * R, 2.4 * R);
        // the feet on a limb of the segment's ends, by the parameter of either limb
        let foot = [part.min(), part.max()].map(|x| 0.5 * x * cos);
        let limbs = [
            Run {
                over: [part, over(0.5 - foot[1], 0.5 - foot[0])],
                reversed: true,
            },
            Run {
                over: [part, over(0.5 + foot[0], 0.5 + foot[1])],
                reversed: false,
            },
        ];
        for known in limbs {
            for swapped in [false, true] {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let (c, d) = ((&line, part), (&bend, whole));
                let (c, d, run) = if swapped {
                    (d, c, known.turned())
                } else {
                    (c, d, known)
                };
                let pair = Pair {
                    c,
                    d,
                    r: R,
                    budget: &mut budget,
                    stop: &stop,
                };
                let got = pair.complete(vec![run]).unwrap();
                // no answer, or the bend searched whole: both limbs its one meeting there
                let alone = got.is_some_and(|x| x.stretches().count() > 0);
                assert!(!alone, "swapped {swapped}, known {known:?}");
            }
        }
        assert!(!single(&bend, whole, R, &mut Budget::unlimited(), &Stop::new()).unwrap());
    }
}
