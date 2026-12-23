// Written for solidcorex. Apache-2.0.
//! Whether the sides of two patches meet the other patch along or at the rims of both alone
//! ([`Candidates::sides_on_sides`], row PF4788). scx's own: the pin has no such proof.
//!
//! With `Z` the coincidence, each side of each patch is cut into parts in order, and each part is
//!
//! - **off**: proved more than `Z` from the whole other patch, its rims too;
//! - on a **rim** of both: every point of it proved within `Z` of a rim of the other patch, as far as
//!   that patch has it (`Curve::coincident_within`). That is what makes the two one edge, and nothing
//!   wider does: the edges' own meeting has what lies there;
//! - on a **slope**: the height of the side over the other patch, the signed distance from its foot
//!   there, is proved to grow all along it, or to fall. Its derivative along the side is the other
//!   patch's normal at the foot times the side's tangent, and both are enclosed;
//! - **clear**: proved more than `Z / 2` from the whole other patch;
//! - or **open**, none of these.
//!
//! A run of parts that are neither off nor on a rim holds no meeting in two cases ([`Stretch`]):
//!
//! - It is at most `Z / 2` long and next to a part that is off. Every point of it is then at least
//!   `Z / 2` from the other patch.
//! - It leaves a rim of both on a slope, from a height that is not on the far side of nought by more than the
//!   rounding of evaluating it, and goes off. From there the height only grows, so the side does not
//!   come back to the other patch. The last of the way, where the height is near `Z`, may be clear parts: a side
//!   that leaves tangent to the other patch is long at that height. Clear parts with no slope from a
//!   rim are no such run: a side that stays within `Z` is undecided at any height.
//!
//! Why a slope from nought does not come back: the foot of a point within `Z` of the other patch moves
//! continuously as the point moves along the side, and the derivative of the height is the normal at that foot times
//! the side's tangent, with nothing from the foot's own motion. Each part's product is proved over every
//! piece its feet can be on, so the height is monotone over the whole run. Past a rim the patch is taken
//! to go on along its tangents, with the rim's normals. This asks that the patch bends no tighter than `Z`,
//! and is nowhere within `Z` of another part of itself with the normal the same way: no face is so.
//!
//! Anything else is undecided: a stretch that lies on the other patch's inside, whether or not it
//! leaves it further on; one that touches that inside at a point, or pierces it; one that stays within `Z`
//! from rim to rim. No use is made of a patch that may go on from the side: there may be none.

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::Approach;
use scx_nurbs::arc_length::point_rounding;
use scx_nurbs_surface::ParamAxis;

use super::{Candidates, Piece, PiecePair, boxes_apart, exact, sides_of, square_to_sides};
use crate::error::SsiError;

/// The most pairs looked at for one side of a patch: a limit of effort, not of proof.
const MOST_SIDES: usize = 1 << 16;

/// The most pieces of the other patch one part's slope is asked over: a limit of effort.
const MOST_SLOPE: usize = 1 << 8;

/// The longest run next to a part that is off that needs no proof of its own, in coincidences: what is
/// left of one between the two is the least distance of its points from the other patch.
const SHORT: f64 = 0.5;

/// The size below which a part of a side is not cut, in coincidences: eight make [`SHORT`].
const PART: f64 = 1.0 / 16.0;

/// The size below which a piece of the other patch is not cut to prove a part off, in coincidences.
const OVER: f64 = 0.5;

/// What is proved of a part of a side (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(in super::super) enum Part {
    Off,
    Rim,
    Slope { grows: bool },
    Clear,
    Open,
}

/// What a run of parts neither off nor on a rim began beside.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Since {
    /// The side's own start.
    Start,
    Off,
    Rim,
}

/// The run of parts neither off nor on a rim that the look along a side is in (module docs).
#[derive(Debug)]
pub(in super::super) struct Stretch {
    since: Since,
    /// The longest run that is far from the other patch for being next to a part that is off.
    short: f64,
    /// The length of the first parts, that near to a part before them that is off.
    head: f64,
    /// The length of the clear parts after those, before any slope.
    clear: f64,
    /// The length of the parts on one slope after those, clear ones among them too, and which way it goes.
    slope: Option<(bool, f64)>,
    /// The length from the first part that has no proof yet: it has to be off after this.
    tail: f64,
}

impl Stretch {
    pub(in super::super) const fn new(short: f64) -> Self {
        Self::after(Since::Start, short)
    }

    const fn after(since: Since, short: f64) -> Self {
        Self {
            since,
            short,
            head: 0.0,
            clear: 0.0,
            slope: None,
            tail: 0.0,
        }
    }

    const fn is_empty(&self) -> bool {
        self.head == 0.0 && self.clear == 0.0 && self.slope.is_none() && self.tail == 0.0
    }

    /// Takes the next part, `long` at most. `height` is the side's height over the other patch where the part begins,
    /// with its rounding, `None` where it is not known. `false` where the run can no longer be proved
    /// to hold no meeting.
    pub(in super::super) fn next(
        &mut self,
        part: Part,
        long: f64,
        height: impl FnOnce() -> Option<(f64, f64)>,
    ) -> bool {
        // Whether the height there has the sign of one that grows (or falls) from nought.
        let from_nought = |grows: bool| {
            height().is_some_and(|(h, slack)| if grows { h >= -slack } else { h <= slack })
        };
        match part {
            Part::Off => {
                let kept = self.slope.map_or(self.clear, |(_, l)| l);
                // A slope between two parts that are off may cross the other patch.
                let free = self.since == Since::Rim || self.tail > 0.0 || kept <= self.short;
                *self = Self::after(Since::Off, self.short);
                free
            }
            Part::Rim => {
                let free = match self.since {
                    _ if self.is_empty() => true,
                    // Read from the rim the slope goes the other way.
                    Since::Off if self.tail == 0.0 => match self.slope {
                        Some((grows, _)) => from_nought(!grows),
                        None => self.clear == 0.0,
                    },
                    _ => false,
                };
                *self = Self::after(Since::Rim, self.short);
                free
            }
            Part::Slope { .. } | Part::Clear | Part::Open => {
                if self.tail > 0.0 {
                    self.tail += long;
                    return self.tail <= self.short;
                }
                if self.since == Since::Off
                    && self.slope.is_none()
                    && self.clear == 0.0
                    && self.head + long <= self.short
                {
                    self.head += long;
                    return true;
                }
                if part == Part::Clear {
                    match &mut self.slope {
                        Some((_, l)) => {
                            *l += long;
                            return true;
                        }
                        None if self.since == Since::Off => {
                            self.clear += long;
                            return true;
                        }
                        None => {}
                    }
                }
                if let Part::Slope { grows } = part {
                    let (goes_on, so_far) = match (self.slope, self.since) {
                        (Some((way, l)), _) => (way == grows, l),
                        (None, Since::Off) => (true, self.clear),
                        (None, Since::Rim) => (from_nought(grows), 0.0),
                        (None, Since::Start) => (false, 0.0),
                    };
                    if goes_on {
                        self.slope = Some((grows, so_far + long));
                        return true;
                    }
                }
                // From a rim the slope before this holds no meeting; from a part that is off it
                // has to be short too.
                let before = match (self.since, self.slope) {
                    (Since::Off, Some((_, l))) => l,
                    (Since::Off, None) => self.clear,
                    _ => 0.0,
                };
                self.tail = before + long;
                self.tail <= self.short
            }
        }
    }

    /// Whether the run holds no meeting where the side ends with it.
    pub(in super::super) fn ends(&self) -> bool {
        self.slope.is_none() && self.clear == 0.0 && self.tail == 0.0
    }
}

/// A side of a patch as a curve.
struct Rim {
    curve: Curve,
    over: Extent1d,
    /// How far the side and the curve may be apart.
    off: f64,
}

/// The side being looked along.
struct Side<'r> {
    /// The patch it is a side of.
    of: usize,
    along_v: bool,
    rim: Option<&'r Rim>,
}

/// A place on a patch nearest a point, as far as Newton's steps find it.
struct Foot {
    /// How far the point is from it.
    apart: f64,
    /// The part of that along the normal, signed, and the rest.
    height: f64,
    aside: f64,
}

impl Candidates<'_> {
    /// Whether the patches are proved to meet along no side of either, and at no place of one, but where it is
    /// on a rim of both (module docs). `false` is "not proved". A side no longer than the coincidence is
    /// a point (a pole), which is on the sides beside it.
    ///
    /// # Errors
    ///
    /// [`SsiError::Budget`] and [`SsiError::Stopped`].
    pub(super) fn sides_on_sides(
        &self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let rims = [0, 1].map(|k| [0, 1, 2, 3].map(|at| self.rim(k, at)));
        let [ra, rb] = &rims;
        for (k, (own, other)) in [(ra, rb), (rb, ra)].into_iter().enumerate() {
            let Some(e) = self.extents.get(k) else {
                return Ok(false);
            };
            for ((at, line), rim) in sides_of(e, e).into_iter().enumerate().zip(own) {
                let Some(line) = line.and_then(|line| self.piece(k, line, None)) else {
                    return Ok(false);
                };
                if line.bbox.max_length() <= self.tol {
                    continue;
                }
                let side = Side {
                    of: k,
                    along_v: at < 2,
                    rim: rim.as_ref(),
                };
                if !self.side_free(&side, line, other, budget, stop)? {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }

    /// Side `at` of patch `side` ([`sides_of`]'s order) as a curve, a circle where it is proved one.
    fn rim(&self, side: usize, at: usize) -> Option<Rim> {
        let (s, e) = (self.surfaces.get(side)?, self.extents.get(side)?);
        let net = s.to_nurbs(e).ok()?;
        let axis = if at < 2 { ParamAxis::U } else { ParamAxis::V };
        let (lo, hi) = net.knot_vector(axis).ends();
        let curve = net.iso(axis, if at % 2 == 0 { lo } else { hi }).ok()?;
        let over = curve.domain();
        let curve = Curve::Nurbs(curve.into());
        Some(match curve.as_arc_within(over, self.tol / 1024.0) {
            Some((circle, over, off)) => Rim {
                curve: Curve::Circle(circle),
                over,
                off,
            },
            None => Rim {
                curve,
                over,
                off: 0.0,
            },
        })
    }

    /// Whether the side `line` holds no meeting off the rims of both. Its parts are looked at in order, each
    /// halved until something is proved of it or it is as small as [`PART`], and the look
    /// ends with the first run that shows nothing.
    ///
    /// perf: a part within the coincidence of the other patch asks for the nearest place on each of its rims, and, on none
    /// of them, for the slope over the pieces near its foot.
    fn side_free(
        &self,
        side: &Side<'_>,
        line: Piece,
        rims: &[Option<Rim>; 4],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let mut overs: Vec<Piece> = Vec::new();
        for pair in &self.pairs {
            budget.charge(1)?;
            stop.check()?;
            let p = if side.of == 0 { pair.b } else { pair.a };
            if !overs.iter().any(|o| o.uv == p.uv) {
                overs.push(p);
            }
        }
        let (mut run, mut looked) = (Stretch::new(SHORT * self.tol), 0);
        let mut stack = vec![(line, overs)];
        while let Some((line, overs)) = stack.pop() {
            let Some(near) = self.near(side.of, &line, overs, &mut looked, budget, stop)? else {
                return Ok(false);
            };
            let long = line.bbox.max_length();
            let small = long <= PART * self.tol;
            let part = if near.is_empty() {
                Part::Off
            } else if self.on_rim(side, &line, rims, budget, stop)? {
                Part::Rim
            } else {
                // Near a rim a part is cut to the end, so that where the side passes it, it is seen on it.
                // A clear part there too: what is between a rim and a part that is off is to be short.
                let by_rim = self.extents.get(1 - side.of).is_none_or(|e| {
                    let by = |p: &Piece| sides_of(&p.uv, e).iter().any(Option::is_some);
                    near.iter().any(by)
                });
                match self.slope(side, &line, &near, budget, stop)? {
                    Some(grows) if small || !by_rim => Part::Slope { grows },
                    _ if (small || !by_rim) && self.line_clear(side.of, &line, &near) => {
                        Part::Clear
                    }
                    _ if small => Part::Open,
                    _ => {
                        let Some([first, then]) = self.halved(side.of, &line) else {
                            return Ok(false);
                        };
                        stack.push((then, near.clone()));
                        stack.push((first, near));
                        continue;
                    }
                }
            };
            let height = || self.height(side.of, line.uv.min(), &near);
            // The longest way through the part's box.
            let long = line.bbox.min().distance(line.bbox.max());
            if !run.next(part, long, height) {
                return Ok(false);
            }
        }
        Ok(run.ends())
    }

    /// The pieces of `overs`, of the other patch, not proved more than the coincidence off the part `line` of a side of patch
    /// `k`, cut to its size or to [`OVER`]. `None` past [`MOST_SIDES`] or where a piece cannot be cut.
    fn near(
        &self,
        k: usize,
        line: &Piece,
        mut overs: Vec<Piece>,
        looked: &mut usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Piece>>, SsiError> {
        let long = line.bbox.max_length().max(OVER * self.tol);
        let mut near = Vec::new();
        while let Some(over) = overs.pop() {
            budget.charge(1)?;
            stop.check()?;
            *looked += 1;
            if *looked > MOST_SIDES {
                return Ok(None);
            }
            if self.line_apart(k, line, &over) {
                continue;
            }
            if over.bbox.max_length() <= long {
                near.push(over);
                continue;
            }
            let Some(halves) = self.halved(1 - k, &over) else {
                return Ok(None);
            };
            overs.extend(halves);
        }
        Ok(Some(near))
    }

    /// Whether the part `line` of a side of patch `k` and the piece `over` of the other patch are
    /// proved apart by more than the coincidence.
    fn line_apart(&self, k: usize, line: &Piece, over: &Piece) -> bool {
        let pair = if k == 0 {
            PiecePair::new(*line, *over)
        } else {
            PiecePair::new(*over, *line)
        };
        self.prove(&pair).is_none() || self.apart_sideways(&pair)
    }

    /// Whether the part `line` of a side of patch `k` is proved more than half the coincidence off every
    /// piece of `near`, and so off the other patch, whose other pieces are further.
    fn line_clear(&self, k: usize, line: &Piece, near: &[Piece]) -> bool {
        let (Some(s), Some(o)) = (self.surfaces.get(k), self.surfaces.get(1 - k)) else {
            return false;
        };
        near.iter().all(|over| {
            let own = [(*s, line), (*o, over)];
            let slabs = own
                .iter()
                .flat_map(|(_, p)| p.slabs.iter().flatten().map(|s| s.axis));
            let across = own
                .iter()
                .flat_map(|(s, p)| square_to_sides(s, p))
                .flatten();
            slabs.chain(across).any(|m| {
                let (Some(a), Some(b)) = (self.range(k, line, m), self.range(1 - k, over, m))
                else {
                    return false;
                };
                let gap = (Ivl::from(0.5 * self.tol) * exact(m).norm()).hi;
                (b - a).lo > gap || (a - b).lo > gap
            })
        })
    }

    /// Whether every point of the part `line` is proved within the coincidence of one of `rims`, the other
    /// patch's, between the feet of the part's ends on it.
    fn on_rim(
        &self,
        side: &Side<'_>,
        line: &Piece,
        rims: &[Option<Rim>; 4],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let (Some(s), Some(own)) = (self.surfaces.get(side.of), side.rim) else {
            return Ok(false);
        };
        let ends = [line.uv.min(), line.uv.mid(), line.uv.max()].map(|uv| s.point(uv));
        let mut part = None;
        for rim in rims.iter().flatten() {
            let Some((on, _)) = between(rim, ends, self.tol, budget, stop)? else {
                continue;
            };
            // The part's ends on its own curve, asked for once: `gap` is how far they are off it, which the
            // curve between them may lack of the part.
            if part.is_none() {
                part = between(own, ends, self.tol, budget, stop)?;
            }
            let Some((of, gap)) = part else {
                return Ok(false);
            };
            let within = (Ivl::from(self.tol)
                - Ivl::from(own.off)
                - Ivl::from(rim.off)
                - Ivl::from(gap) * Ivl::from(2.0))
            .lo;
            if within <= 0.0 {
                continue;
            }
            let at = rim.curve.point(on.mid());
            if own.curve.stays_within(of.min(), of.max(), at, within)
                || own
                    .curve
                    .coincident_within(&of, &rim.curve, &on, within)
                    .is_some()
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Which way the height of the side over the other patch goes all along the part `line`:
    /// `Some(true)` where it is proved to grow, `Some(false)` to fall. `near` holds every piece within the coincidence of the part.
    ///
    /// The derivative is the normal at the foot times the side's tangent. A foot is no further from its point
    /// than any place of the patch is, so the feet of the part's points are within the part's size and the
    /// distance of its middle from one such place; only the pieces that near are asked.
    fn slope(
        &self,
        side: &Side<'_>,
        line: &Piece,
        near: &[Piece],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, SsiError> {
        let other = 1 - side.of;
        let (Some(s), Some(o)) = (self.surfaces.get(side.of), self.surfaces.get(other)) else {
            return Ok(None);
        };
        let p = s.point(line.uv.mid());
        let (Some(foot), Some(jet)) = (self.foot(other, p, near), s.swept_jet_over(line.uv)) else {
            return Ok(None);
        };
        let along = if side.along_v { jet.sv } else { jet.su };
        let size = line.bbox.min().distance(line.bbox.max());
        let reach = foot.apart + size + rounding(p);
        // Past the coincidence there may be a nearer piece that is not in `near`.
        if reach.is_nan() || reach > self.tol {
            return Ok(None);
        }
        let (mut stack, mut way, mut asked) = (near.to_vec(), None, 0);
        while let Some(over) = stack.pop() {
            budget.charge(1)?;
            stop.check()?;
            asked += 1;
            if asked > MOST_SLOPE {
                return Ok(None);
            }
            if boxes_apart(&line.bbox, &over.bbox, reach) {
                continue;
            }
            let grows = match o.normal_over(over.uv).map(|n| n.dot(along)) {
                Some(d) if d.lo > 0.0 => true,
                Some(d) if d.hi < 0.0 => false,
                _ => {
                    if over.bbox.max_length() <= 0.5 * size {
                        return Ok(None);
                    }
                    let Some(halves) = self.halved(other, &over) else {
                        return Ok(None);
                    };
                    stack.extend(halves);
                    continue;
                }
            };
            if way.is_some_and(|w| w != grows) {
                return Ok(None);
            }
            way = Some(grows);
        }
        Ok(way)
    }

    /// The height of patch `k` at `uv` over the other patch, with the rounding of both points; `None` where no
    /// foot is found to that rounding.
    fn height(&self, k: usize, uv: Point2, near: &[Piece]) -> Option<(f64, f64)> {
        let p = self.surfaces.get(k)?.point(uv);
        let foot = self.foot(1 - k, p, near)?;
        let slack = 2.0 * rounding(p);
        (foot.aside <= slack).then_some((foot.height, slack))
    }

    /// The place on patch `side` nearest `p`, by Newton's steps from the nearest middle of the pieces `near`, kept on the
    /// patch. Wherever they end is a place of the patch.
    fn foot(&self, side: usize, p: Point3, near: &[Piece]) -> Option<Foot> {
        let (s, e) = (self.surfaces.get(side)?, self.extents.get(side)?);
        let far = |q: &Piece| s.point(q.uv.mid()).distance(p);
        let first = near.iter().min_by(|a, b| far(a).total_cmp(&far(b)))?;
        let mut uv = first.uv.mid();
        let mut best: Option<Foot> = None;
        for _ in 0..16 {
            let jet = s.jet::<1>(uv, [Approach::Above; 2]);
            let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
            let n = su.cross(sv).normalized().map(UnitVec3::as_vec)?;
            let to = p - s.point(uv);
            let height = to.dot(n);
            let now = Foot {
                apart: to.length(),
                height,
                aside: (to - n * height).length(),
            };
            if best.as_ref().is_some_and(|b| b.aside <= now.aside) {
                break;
            }
            best = Some(now);
            // `su du + sv dv + n t = to`
            let det = su.cross(sv).dot(n);
            let next = Point2::new(
                uv.x + to.cross(sv).dot(n) / det,
                uv.y + su.cross(to).dot(n) / det,
            );
            if !(next.x.is_finite() && next.y.is_finite()) {
                break;
            }
            uv = Point2::new(
                next.x.clamp(e.x_min(), e.x_max()),
                next.y.clamp(e.y_min(), e.y_max()),
            );
        }
        best
    }
}

/// How far an evaluated point near `p` may be from the exact one.
fn rounding(p: Point3) -> f64 {
    point_rounding(6, p.x.abs().max(p.y.abs()).max(p.z.abs()))
}

/// The part of `rim` between the feet of the first and the last of three points in order along another
/// curve, on either side of the middle one's, and how far those two are from their feet at most.
/// `None` where a foot is more than `within` off.
fn between(
    rim: &Rim,
    [first, mid, last]: [Point3; 3],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent1d, f64)>, SsiError> {
    let mut foot = |p: Point3, over: Extent1d| -> Result<Option<(f64, f64)>, SsiError> {
        budget.charge(1)?;
        stop.check()?;
        match rim.curve.invert_within(p, Some(&over), budget, stop) {
            Ok(at) => {
                let t = at.foot().at.clamp(over.min(), over.max());
                Ok(Some((t, rim.curve.point(t).distance(p))))
            }
            Err(CurveError::Exhausted(x)) => Err(x.into()),
            Err(CurveError::Stopped) => Err(SsiError::Stopped),
            Err(_) => Ok(None),
        }
    };
    let Some((at, off)) = foot(mid, rim.over)? else {
        return Ok(None);
    };
    let (Some(before), Some(after)) = (
        Extent1d::new(rim.over.min(), at),
        Extent1d::new(at, rim.over.max()),
    ) else {
        return Ok(None);
    };
    if off.is_nan() || off > within {
        return Ok(None);
    }
    let mut best: Option<(Extent1d, f64)> = None;
    // The two curves may run either way along each other.
    for (p, q) in [(first, last), (last, first)] {
        let (Some((lo, a)), Some((hi, b))) = (foot(p, before)?, foot(q, after)?) else {
            continue;
        };
        let gap = a.max(b);
        if gap <= within
            && best.is_none_or(|(_, g)| gap < g)
            && let Some(on) = Extent1d::new(lo, hi)
        {
            best = Some((on, gap));
        }
    }
    Ok(best)
}
