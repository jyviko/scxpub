// Written for solidcorex. Apache-2.0.
//! The lines of the members a joint plate lies over, in the plate's plane (PF5076, research 107
//! slice S10; the rest of SolidCraft's `cad_geom::plate_layout`): the joint they meet at, and
//! whether each runs through it or ends there.
//!
//! | SolidCraft (`cad_geom::plate_layout`) | here |
//! |---|---|
//! | `line_in_plane`, a tuple | [`MemberLine::in_plane`] |
//! | `line_at_origin`, a direction and a flag | [`MemberLine::at_joint`], an [`AtJoint`] |
//! | `meets_mean` | [`mean_of_meetings`], for saved joints; [`joint_point`], the least-squares point within a tolerance, for the rest |
//! | `lines_pass_near` | [`MemberLine::passes_within`] |
//! | `plane_is_orthonormal` | a [`Frame`] is |
//! | `plane_point`, `lifted` | [`Frame::to_world`], [`Frame::offset`] |
//! | `member_frame`, a matrix | [`Frame::new`] on the member's direction, then [`Frame::to_local`] |

use crate::joint_plate::{PARALLEL, meet};
use scx_num::error::ErrorKind;
use scx_num::expansion::Expansion;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

/// Why a line has no place in a plane.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum MemberLineError {
    /// An end, or its place in the plane, is not finite.
    NotFinite,
    /// Its ends are one point.
    NoLength,
    /// It rises out of the plane.
    Tilted {
        /// The sine of its angle to the plane.
        sine: f64,
    },
}

impl MemberLineError {
    /// Always [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite => "member_line_not_finite",
            Self::NoLength => "member_line_no_length",
            Self::Tilted { .. } => "member_line_tilted",
        }
    }
}

impl core::fmt::Display for MemberLineError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NotFinite => f.write_str("a member's line is not finite"),
            Self::NoLength => f.write_str("a member's line has no length"),
            Self::Tilted { sine } => {
                write!(f, "a member's line rises {sine} per unit out of the plate")
            }
        }
    }
}

impl core::error::Error for MemberLineError {}

/// A member's line in a plate's plane: its two ends and its direction from the first.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MemberLine {
    ends: [Point2; 2],
    dir: UnitVec2,
}

/// How a member's line sits at the joint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AtJoint {
    /// It runs through, in this direction from its first end to its second.
    Through(UnitVec2),
    /// It ends there, and leaves in this direction.
    Ends(UnitVec2),
}

impl MemberLine {
    /// The line from `a` to `b` seen square onto `frame`'s plane, when the sine of its angle to
    /// the plane is at most `flat`.
    ///
    /// # Errors
    ///
    /// [`MemberLineError`]. A `flat` that is NaN admits no line.
    pub fn in_plane(
        frame: &Frame,
        a: Point3,
        b: Point3,
        flat: f64,
    ) -> Result<Self, MemberLineError> {
        let along = b - a;
        if !(a.is_finite() && b.is_finite() && along.is_finite()) {
            return Err(MemberLineError::NotFinite);
        }
        let along = along.normalized().ok_or(MemberLineError::NoLength)?;
        let d = frame.dir_to_local(along.as_vec());
        let tilted = MemberLineError::Tilted { sine: d.z.abs() };
        if !(d.z.abs() <= flat) {
            return Err(tilted);
        }
        let dir = Vec2::from_xy(d).normalized().ok_or(tilted)?;
        let ends = [a, b].map(|p| {
            let q = frame.to_local(p);
            Point2::new(q.x, q.y)
        });
        if !ends.iter().all(|p| p.is_finite()) {
            return Err(MemberLineError::NotFinite);
        }
        Ok(Self { ends, dir })
    }

    /// Its two ends.
    #[must_use]
    pub const fn ends(&self) -> [Point2; 2] {
        self.ends
    }

    /// Its direction, from its first end to its second.
    #[must_use]
    pub const fn dir(&self) -> UnitVec2 {
        self.dir
    }

    /// An order of lines by their numbers.
    fn total_cmp(&self, o: &Self) -> core::cmp::Ordering {
        let numbers = |l: &Self| {
            let [a, b] = l.ends;
            [a.x, a.y, b.x, b.y, l.dir.x, l.dir.y]
        };
        let (a, b) = (numbers(self), numbers(o));
        let unequal = a.iter().zip(&b).map(|(x, y)| x.total_cmp(y));
        unequal.fold(core::cmp::Ordering::Equal, core::cmp::Ordering::then)
    }

    /// How it sits at the joint at the frame's origin, within `tol`: through when the origin is
    /// within `tol` of it and farther than that inside both ends; ending there when an end is
    /// within `tol` of the origin, the first end asked first. `None` when it does neither.
    #[must_use]
    pub fn at_joint(&self, tol: f64) -> Option<AtJoint> {
        let ([a, b], u) = (self.ends.map(Point2::to_vec), self.dir.as_vec());
        if a.cross(u).abs() <= tol && a.dot(u) < -tol && b.dot(u) > tol {
            Some(AtJoint::Through(self.dir))
        } else if a.length() <= tol {
            Some(AtJoint::Ends(self.dir))
        } else if b.length() <= tol {
            Some(AtJoint::Ends(-self.dir))
        } else {
            None
        }
    }

    /// Whether it passes within `tol` of `q`, carried on past its ends.
    #[must_use]
    pub fn passes_within(&self, tol: f64, q: Point2) -> bool {
        self.miss(q).abs() <= tol
    }

    /// Its signed distance from `q`, carried on past its ends.
    fn miss(&self, q: Point2) -> f64 {
        (q - self.ends[0]).cross(self.dir.as_vec())
    }
}

/// Why lines have no joint.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NoJoint {
    /// Fewer than two lines.
    TooFew,
    /// Every two are parallel: nothing says where along them the joint is.
    Parallel {
        /// The largest sine between two of them, under 1e-9.
        sine: f64,
    },
    /// No point `q` has `|(q - a) x d| <= tol` for every line, `a` its first end and `d` its
    /// direction as stored: proved in exact arithmetic. That is not a proof that no f64 place
    /// [passes](MemberLine::passes_within): `d` is a unit vector only to rounding and the test
    /// rounds, so it can pass a place a rounding outside.
    Apart {
        /// How far the farthest line passes from the point nearest them all by least squares.
        farthest: f64,
    },
    /// Some point is within the tolerance of every line, but the search found no f64 place that
    /// passes. It does not prove there is none.
    Unresolved,
    /// The numbers are too large for f64.
    NotFinite,
}

impl NoJoint {
    /// [`ErrorKind::Unsupported`] for [`NoJoint::Unresolved`], else [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Unresolved => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooFew => "joint_too_few_lines",
            Self::Parallel { .. } => "joint_lines_parallel",
            Self::Apart { .. } => "joint_lines_apart",
            Self::Unresolved => "joint_unresolved",
            Self::NotFinite => "joint_not_finite",
        }
    }
}

impl core::fmt::Display for NoJoint {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::TooFew => f.write_str("a joint needs two members' lines or more"),
            Self::Parallel { .. } => {
                f.write_str("the members' lines are parallel, so they meet nowhere")
            }
            Self::Apart { farthest } => write!(
                f,
                "the members' lines do not meet: one passes {farthest} from the point nearest them all"
            ),
            Self::Unresolved => f.write_str(
                "the members' lines leave a joint so little room that no place for it was found",
            ),
            Self::NotFinite => f.write_str("the members' lines meet too far out for a number"),
        }
    }
}

impl core::error::Error for NoJoint {}

/// The joint the lines, carried on past their ends, meet at: of the points within `tol` of every
/// line, the one whose squared distances from them sum least. That is their least-squares point
/// wherever it is within `tol` of them all.
///
/// Every line [passes within](MemberLine::passes_within) `tol` of the point returned. Where `tol`
/// decides it, it is the place of the least sum among the f64 places looked at. Lines that leave a
/// stretch narrower than the spacing of f64, or of no width (two parallel lines `2 tol` apart), have
/// their joint at the best place found along it, which can be some way from the exact least. The
/// search is long but not endless: [`NoJoint::Unresolved`] says it found no place, and only
/// [`NoJoint::Apart`] is a proof, of the lines as stored: the mean of the meetings can pass by a
/// rounding where it is said.
///
/// The order of the lines changes no bit of the answer, and which end is a line's first changes it
/// by rounding. The point moves smoothly with the lines, except where `tol` decides it.
///
/// Where `tol` decides it, a line is `tol` from the point to rounding: asked again from a frame
/// moved there ([`MemberLine::at_joint`]), the tolerance needs room for the rounding of the move.
///
/// For a joint being made or edited. A joint saved with SolidCraft's older rule is at
/// [`mean_of_meetings`].
///
/// # Errors
///
/// [`NoJoint`]. A `tol` that is negative or NaN admits no point.
pub fn joint_point(lines: &[MemberLine], tol: f64) -> Result<Point2, NoJoint> {
    let mut lines = lines.to_vec();
    lines.sort_by(MemberLine::total_cmp);
    let near = least_squares(&lines)?;
    let admits = |q: Point2| lines.iter().all(|l| l.passes_within(tol, q));
    if admits(near) {
        return Ok(near);
    }
    if tol.is_infinite() {
        return Err(NoJoint::NotFinite);
    }
    // perf: from here on, for the few joints the tolerance decides, some microseconds; a refusal
    // is decided in exact arithmetic.
    least_held(&lines, near, tol).ok_or_else(|| {
        if leave_a_point(&lines, tol) {
            NoJoint::Unresolved
        } else {
            let miss = lines.iter().map(|l| l.miss(near).abs());
            NoJoint::Apart {
                farthest: miss.fold(0.0, f64::max),
            }
        }
    })
}

/// The joint `tol` holds off `near`, the lines' least-squares point; `None` where no place looked at
/// passes.
///
/// The points within `tol` of every line are a convex polygon that leaves `near` out, so the least
/// sum is on one of its sides, and grows either way along that side and inwards from it.
/// [`Shore::first_admitted`] looks along that side at the f64 places in the polygon. First the
/// polygon is taken a few roundings wider than `tol`, to hold every place
/// [`MemberLine::passes_within`] admits. Where too many of its places are outside by a rounding, it
/// is taken at `tol`, then as much narrower, where every place passes; last wide again, at places as
/// fine as f64 has near zero. The mean of the meetings of the lines as sorted, and its neighbours up
/// to eight away, are compared with the one found: of those that pass, none has a lesser sum than
/// the joint. That is not said of places not looked at, such as the mean of another order farther
/// from it than that.
fn least_held(lines: &[MemberLine], near: Point2, tol: f64) -> Option<Point2> {
    // Distances are taken again from `near`: small numbers, and the sum of squares there is only
    // its second-order part.
    let sides: Vec<Side> = lines.iter().map(|l| Side::of(l, near)).collect();
    let reach = lines.iter().map(|l| near.distance(l.ends[0]));
    let reach = reach.fold(0.0, f64::max);
    let rounding = 4.0 * f64::EPSILON * (reach + tol);
    let (coarse, fine) = (reach.max(tol), f64::EPSILON * reach);
    let held = [
        (tol + rounding, coarse),
        (tol, coarse),
        (tol - rounding, coarse),
        (tol + rounding, fine),
    ]
    .into_iter()
    .find_map(|(within, size)| {
        let shore = Shore::nearest(&sides, near, within)?;
        shore.first_admitted(lines, tol, size, rounding)
    });
    let sum = |q: &Point2| squares(&sides, *q - near);
    let admits = |q: &Point2| lines.iter().all(|l| l.passes_within(tol, *q));
    held.into_iter()
        .chain(beside_mean(lines).filter(admits))
        .min_by(|a, b| sum(a).total_cmp(&sum(b)))
}

/// The mean of the places two of the lines meet, in the order given, and its neighbours at f64 up to
/// eight away in x and in y. The mean of another order is most often one of them, but near zero it
/// can be farther.
fn beside_mean(lines: &[MemberLine]) -> impl Iterator<Item = Point2> {
    let away = || (-8..=8).map(f64::from);
    mean_of_meetings(lines).into_iter().flat_map(move |mean| {
        let step = |c: f64| c.abs().next_up() - c.abs();
        let (x, y) = (step(mean.x), step(mean.y));
        away().flat_map(move |i| away().map(move |j| mean + Vec2::new(i * x, j * y)))
    })
}

/// The side of the polygon `within` of every line that the least sum of squares is on.
struct Shore<'a> {
    sides: &'a [Side],
    near: Point2,
    within: f64,
    /// Where the sum is least, from `near`.
    at: Vec2,
    /// How long the side is.
    length: f64,
    /// Square to the side, out of the polygon.
    out: Vec2,
}

impl<'a> Shore<'a> {
    /// How many places are looked at from one side.
    const PLACES: u32 = 2048;

    fn nearest(sides: &'a [Side], near: Point2, within: f64) -> Option<Self> {
        let mut best: Option<(f64, Self)> = None;
        for (i, side) in sides.iter().enumerate() {
            for sign in [1.0, -1.0] {
                let Some([at, from, to]) = lowest_on(sides, i, sign * within, within) else {
                    continue;
                };
                let sum = squares(sides, at);
                if best.as_ref().is_none_or(|(least, _)| sum < *least) {
                    let (length, out) = ((to - from).length(), side.across * sign);
                    let shore = Self {
                        sides,
                        near,
                        within,
                        at,
                        length,
                        out,
                    };
                    best = Some((sum, shore));
                }
            }
        }
        best.map(|(_, shore)| shore)
    }

    /// The place of the least sum of squares that every line passes within `tol` of, among those on
    /// the grid of f64 numbers of `size`, or of the coordinates here where they are larger: looked
    /// for in a stretch of the side about the least sum, then in stretches four times as long. In a
    /// stretch, the lines together bound how far in from the side a place can be, so a strip far
    /// narrower than the grid is asked only at the places in it. `rounding` is how far past `tol`
    /// a place that passes can be.
    fn first_admitted(
        &self,
        lines: &[MemberLine],
        tol: f64,
        size: f64,
        rounding: f64,
    ) -> Option<Point2> {
        let at = self.near + self.at;
        let along = self.out.perp();
        // A stretch longer than the coordinates here are large runs out to where f64 is coarser.
        let spacing = |far: f64| {
            let step = |c: f64| {
                let c = c.abs().max(size).max(far);
                c.next_up() - c
            };
            Vec2::new(step(at.x), step(at.y))
        };
        let mut grid = Grid::at(at, spacing(0.0));
        let mut left = Self::PLACES;
        let mut far = 8.0 * grid.step.x * (grid.step.y / self.deep(grid.step, rounding));
        loop {
            let step = spacing(far);
            if step != grid.step {
                grid = Grid::at(at, step);
            }
            let base = grid.base;
            let deep = self.deep(step, rounding);
            let misses: Vec<f64> = lines.iter().map(|l| l.miss(base)).collect();
            let (low, high) = self.depths(&misses, far);
            let low = low.max(high - deep);
            let half = (0.5 * (high - low)).max(f64::EPSILON * deep);
            let mut best: Option<(f64, Point2)> = None;
            if low <= high {
                let window = Window {
                    axes: [along * (1.0 / far), self.out * (1.0 / half)],
                    middle: 0.5 * (low + high) / half,
                };
                grid.each_in(&window, &mut left, |off| {
                    let q = base + off;
                    if lines.iter().all(|l| l.passes_within(tol, q)) {
                        let sum = squares(self.sides, q - self.near);
                        if best.is_none_or(|(least, _)| sum < least) {
                            best = Some((sum, q));
                        }
                    }
                });
            }
            if best.is_some() || left == 0 || !(far <= self.length + deep) {
                return best.map(|(_, q)| q);
            }
            far *= 4.0;
        }
    }

    /// How far in from the side places are looked for: past what rounding decides, and two steps of
    /// the grid.
    fn deep(&self, step: Vec2, rounding: f64) -> f64 {
        2.0 * (rounding + self.out.x.abs() * step.x + self.out.y.abs() * step.y)
    }

    /// Between which distances out from a place on the side, up to `far` along it either way, a
    /// point can be within every line's reach; the lines miss that place by `misses`.
    fn depths(&self, misses: &[f64], far: f64) -> (f64, f64) {
        let along = self.out.perp();
        let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
        for (side, &miss) in self.sides.iter().zip(misses) {
            let rate = side.across.dot(self.out);
            if rate == 0.0 {
                continue;
            }
            let miss = miss * rate.signum();
            let slack = self.within + side.across.dot(along).abs() * far;
            low = low.max((-slack - miss) / rate.abs());
            high = high.min((slack - miss) / rate.abs());
        }
        (low, high)
    }
}

/// Offsets `v` with `axes[0] . v` in -1 to 1 and `axes[1] . v` within 1 of `middle`.
struct Window {
    axes: [Vec2; 2],
    middle: f64,
}

/// The grid of whole multiples of a step in x and in y, by a place on it and two offsets that make
/// all of it from there.
struct Grid {
    base: Point2,
    step: Vec2,
    /// In steps.
    made_by: [Vec2; 2],
}

impl Grid {
    /// With its base the place nearest `at`.
    fn at(at: Point2, step: Vec2) -> Self {
        let round = |c: f64, step: f64| (c / step).round() * step;
        Self {
            base: Point2::new(round(at.x, step.x), round(at.y, step.y)),
            step,
            made_by: [Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0)],
        }
    }

    fn offset(&self, steps: Vec2) -> Vec2 {
        Vec2::new(steps.x * self.step.x, steps.y * self.step.y)
    }

    /// Calls `ask` with the grid's offsets in `window`, at most `left` of them, which it counts
    /// down. The two offsets are first made short as the window measures (Gauss's reduction), so
    /// the rows of the grid that reach a window are about as many as its places there.
    fn each_in(&mut self, window: &Window, left: &mut u32, mut ask: impl FnMut(Vec2)) {
        let seen = |g: &Self, steps: Vec2| {
            let off = g.offset(steps);
            Vec2::new(window.axes[0].dot(off), window.axes[1].dot(off))
        };
        let [mut a, mut b] = self.made_by;
        let (mut p, mut q) = (seen(self, a), seen(self, b));
        loop {
            if p.length_squared() > q.length_squared() {
                ((a, p), (b, q)) = ((b, q), (a, p));
            }
            let shorter = b - a * (p.dot(q) / p.length_squared()).round();
            let off = seen(self, shorter);
            // Each turn makes one of the two shorter, so this ends.
            if !(off.length_squared() < q.length_squared()) {
                break;
            }
            (b, q) = (shorter, off);
        }
        self.made_by = [a, b];
        let area = p.cross(q);
        let row = p.x * window.middle / area;
        let rows = (p.x.abs() + p.y.abs()) / area.abs();
        let (mut j, last) = ((row - rows).ceil(), (row + rows).floor());
        while j <= last && *left > 0 {
            *left -= 1;
            let (mut from, mut to) = (f64::NEG_INFINITY, f64::INFINITY);
            for (rate, middle) in [(p.x, -q.x * j), (p.y, window.middle - q.y * j)] {
                if rate != 0.0 {
                    let (m, r) = (middle / rate, 1.0 / rate.abs());
                    (from, to) = (from.max(m - r), to.min(m + r));
                } else if middle.abs() > 1.0 {
                    to = f64::NEG_INFINITY;
                }
            }
            let mut i = from.ceil();
            while i <= to && *left > 0 {
                *left -= 1;
                ask(self.offset(a * i + b * j));
                i += 1.0;
            }
            j += 1.0;
        }
    }
}

/// The sum of the squares of the distances from the lines at `w` from their least-squares point,
/// over the sum there.
fn squares(sides: &[Side], w: Vec2) -> f64 {
    let square = |s: &Side| s.across.dot(w) * s.across.dot(w);
    sides.iter().map(square).sum()
}

/// The mean of the places where two of the lines meet, parallel pairs left out: where SolidCraft
/// put a joint before [`joint_point`] (its `cad_geom::plate_layout::meets_mean`, to the bit for
/// the same ends and directions in the same order). `None` when no two meet.
///
/// Only for a joint saved under that rule, so that its plate, holes and welds stay where they were
/// when the model is opened again. Not for a new joint, nor one a user edits: two members a hair
/// out of line meet far from the joint and pull the mean there (docs/12
/// `pin-joint-of-members-nearly-in-line`). As there, the caller asks whether every line
/// [passes within](MemberLine::passes_within) its tolerance of the mean.
#[must_use]
pub fn mean_of_meetings(lines: &[MemberLine]) -> Option<Point2> {
    let (mut sum, mut count) = (Vec2::ZERO, 0.0);
    for (i, l) in lines.iter().enumerate() {
        for m in lines.iter().skip(i + 1) {
            if let Some(q) = meet(l.ends[0], l.dir, m.ends[0], m.dir) {
                sum += q.to_vec();
                count += 1.0;
            }
        }
    }
    (count > 0.0).then(|| (sum * (1.0 / count)).to_point())
}

/// The point whose squared distances from the lines sum least: the mean of the places where two
/// lines meet, each weighted by the square of the sine between them.
fn least_squares(lines: &[MemberLine]) -> Result<Point2, NoJoint> {
    let [first, _, ..] = lines else {
        return Err(NoJoint::TooFew);
    };
    // From the first end, so lines far from the origin keep their digits.
    let base = first.ends[0];
    let (mut sum, mut weight, mut widest) = (Vec2::ZERO, 0.0, 0.0f64);
    for (i, l) in lines.iter().enumerate() {
        let (p, u) = (l.ends[0] - base, l.dir.as_vec());
        for m in lines.iter().skip(i + 1) {
            let (q, v) = (m.ends[0] - base, m.dir.as_vec());
            let sine = u.cross(v);
            // sine^2 times the place they meet, `p + u (q - p) x v / sine`
            sum += p * (sine * sine) + u * (sine * (q - p).cross(v));
            weight += sine * sine;
            widest = widest.max(sine.abs());
        }
    }
    if widest < PARALLEL {
        return Err(NoJoint::Parallel { sine: widest });
    }
    let at = base + sum / weight;
    at.is_finite().then_some(at).ok_or(NoJoint::NotFinite)
}

/// A line by its signed distance from a place `w` off a point near it: `off + across . w`.
#[derive(Clone, Copy)]
struct Side {
    off: f64,
    across: Vec2,
}

impl Side {
    fn of(line: &MemberLine, near: Point2) -> Self {
        let u = line.dir.as_vec();
        Self {
            off: (near - line.ends[0]).cross(u),
            across: -u.perp(),
        }
    }

    fn at(&self, w: Vec2) -> f64 {
        self.off + self.across.dot(w)
    }
}

/// The places at the signed distance `at` from line `i` that are `within` of every other: the one of
/// the least sum of squares, then the two ends. `None` where there is none.
fn lowest_on(sides: &[Side], i: usize, at: f64, within: f64) -> Option<[Vec2; 3]> {
    let line = sides.get(i)?;
    let (n, along) = (line.across, line.across.perp());
    let foot = n * (at - line.off);
    let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
    let (mut slope, mut bend) = (0.0, 0.0);
    for (_, s) in sides.iter().enumerate().filter(|&(j, _)| j != i) {
        let (here, rate) = (s.at(foot), s.across.dot(along));
        if rate == 0.0 {
            if here.abs() > within {
                return None;
            }
            continue;
        }
        let ends = [(-within - here) / rate, (within - here) / rate];
        lo = lo.max(ends[0].min(ends[1]));
        hi = hi.min(ends[0].max(ends[1]));
        slope += s.across.dot(foot) * rate;
        bend += rate * rate;
    }
    let places = [(-slope / bend).max(lo).min(hi), lo, hi].map(|t| foot + along * t);
    (lo <= hi && places.iter().all(|w| w.is_finite())).then_some(places)
}

/// Whether some point `q` has `|(q - a) x d| <= tol` for every line, `a` its first end and `d` its
/// direction as stored, two of them not parallel: exactly, a single point or a stretch of no width
/// included.
fn leave_a_point(lines: &[MemberLine], tol: f64) -> bool {
    if !(tol >= 0.0) {
        return false;
    }
    let strips: Vec<Strip> = lines.iter().map(Strip::of).collect();
    let tol = Expansion::of(tol);
    // The points are a polygon, which has a side on the edge of a strip.
    let holds = |on: &Strip| {
        [on.c.add(&tol), on.c.sub(&tol)]
            .iter()
            .any(|d| on.leaves(d, &strips, &tol))
    };
    strips.iter().any(holds)
}

/// A line as its exact signed distance `n . q - c` from a point `q`: what
/// [`MemberLine::passes_within`] rounds.
struct Strip {
    n: [Expansion; 2],
    c: Expansion,
}

impl Strip {
    fn of(line: &MemberLine) -> Self {
        let ([a, _], u) = (line.ends, line.dir);
        let n = [Expansion::of(u.y), Expansion::of(-u.x)];
        let c = dot(&n, &[Expansion::of(a.x), Expansion::of(a.y)]);
        Self { n, c }
    }

    /// Whether a point of `n . q = d` is within `tol` of every line. Its points are
    /// `(n d + r t) / n . n` with `r` square to `n`, and a line is `(h + k t) / n . n` from them.
    fn leaves(&self, d: &Expansion, strips: &[Self], tol: &Expansion) -> bool {
        let n = &self.n;
        let r = [n[1].neg(), n[0].clone()];
        let square = dot(n, n);
        let room = square.mul(tol);
        // The ends of the stretch of `t`, each over a positive denominator.
        let (mut lo, mut hi): (Option<[Expansion; 2]>, Option<[Expansion; 2]>) = (None, None);
        // The sign of `a - b`.
        let sign =
            |[a, p]: &[Expansion; 2], [b, q]: &[Expansion; 2]| a.mul(q).sub(&b.mul(p)).sign();
        for s in strips {
            let (mut h, mut k) = (dot(&s.n, n).mul(d).sub(&square.mul(&s.c)), dot(&s.n, &r));
            if k.sign() < 0 {
                (h, k) = (h.neg(), k.neg());
            }
            let (from, to) = (room.add(&h).neg(), room.sub(&h));
            if k.sign() == 0 {
                if from.sign() > 0 || to.sign() < 0 {
                    return false;
                }
                continue;
            }
            let (from, to) = ([from, k.clone()], [to, k]);
            if lo.as_ref().is_none_or(|lo| sign(&from, lo) > 0) {
                lo = Some(from);
            }
            if hi.as_ref().is_none_or(|hi| sign(&to, hi) < 0) {
                hi = Some(to);
            }
        }
        lo.zip(hi).is_none_or(|(lo, hi)| sign(&lo, &hi) <= 0)
    }
}

fn dot(a: &[Expansion; 2], b: &[Expansion; 2]) -> Expansion {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1]))
}

/// The frame of a member leaving `frame`'s origin along `dir` in its plane: x along the member,
/// y to its left in the plane, z the plane's normal. `None` where `frame` has no such frame at
/// f64 (never, for a frame of finite coordinates).
#[must_use]
pub fn member_frame(frame: &Frame, dir: UnitVec2) -> Option<Frame> {
    let x = frame.dir_to_world(Vec3::new(dir.x, dir.y, 0.0));
    Frame::new(frame.origin(), frame.z().as_vec(), x)
}
