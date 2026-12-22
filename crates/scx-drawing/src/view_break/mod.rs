// Written for solidcorex. Apache-2.0.
//! A drawing view shortened by parallel breaks (PF5075, research 107 slice S9; SolidCraft's
//! `cad_geom::drawing_break`): the strips of the view between pairs of parallel break lines are
//! left out, and what lies beyond each moves up along a shortening axis to a gap of a fixed
//! width on paper.
//!
//! - [`BreakMap`]: the map from the view's plane (model mm) to paper about the plane's origin,
//!   and back;
//! - [`BrokenView`]: that map at the view's place on the sheet. It cuts the view's strokes
//!   ([`CutStroke`]) and its box, and finds where the break marks go;
//! - [`Placement`]: the place alone, for a view with no breaks yet.
//!
//! [`Band`]s are in the view plane's model mm along the normal of the break lines; the shift is
//! along the shortening axis, so whatever runs along that axis stays in line. Gaps are paper mm
//! along it. A point in a removed strip has no place on paper, nor one in a gap a place in the
//! model. The map is for drawing: measurements read the model, never this.
//!
//! **Roundoff.** Whether a point is on a break line, or a strip, a kept strip or a gap is wide
//! enough to tell apart, is decided at 16 machine epsilons of the largest paper coordinate the
//! breaks and the sheet reach plus the shortening (the pin's rule); a break is refused where its
//! strips are not four of those wide. A point that near a line is on it, so
//! [`BreakMap::to_paper`] keeps it. A step or an arc is on a line only where the whole of it is
//! that near; any other is cut where it crosses the line, and each piece is kept or removed by
//! the side it is on, however near. So whatever a stroke shows, `to_paper` shows at the same
//! place, but for a speck at an end of a step or an arc (at most 1e-9 mm long on paper, or the
//! roundoff), which goes with the piece beside it; and what `to_paper` shows of a removed piece
//! is on a break line, or such a speck.
//!
//! | SolidCraft (`cad_geom::drawing_break`) | here |
//! |---|---|
//! | `BreakMap::*` | the same names; the axis is a [`UnitVec2`] |
//! | `Invalid(&str)` | [`BreakError`], typed |
//! | `placed::Placement`, and `model_point`, `marker` with no map | [`Placement`] |
//! | `placed::{paper_point, model_point, keeps_direction, line, arc, stroke, boundary, marker}` of a frame and a map | [`BrokenView`]'s methods: its scale is the map's, so the two cannot differ |
//! | `placed::{end_markers, cut_end_markers}` | [`BrokenView::end_marks`] |
//! | `placed::{same_shortening_axis, cut_coordinate, zigzag}` | the same names |
//! | `stroke`'s `left: &mut usize` | a `limit` in, [`CutStroke::work`] out |

use core::f64::consts::{PI, TAU};
use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_profile::ProfileError;

mod marks;
mod placed;

pub use marks::zigzag;
pub use placed::{BrokenView, CutStroke, MAX_CUT_WORK, Placement};

/// The most breaks one view takes.
pub const MAX_BREAKS: usize = 64;

/// The largest coordinate of a point or a break line in the view's plane (mm).
const MAX_MODEL: f64 = 1e9;

/// The length (mm) up to which a band, a gap or a step has no width or direction (the pin's).
const EPS: f64 = 1e-9;

/// The sine of the largest turn [`BreakMap::keeps_direction`] takes for roundoff: far below
/// what any angle's shown decimals can tell.
const DIRECTION_TOLERANCE: f64 = 1e-9;

/// The least sine between the break lines and the shortening axis.
const LEAST_CROSSING: f64 = 1e-6;

/// The sine of the turn within which two shortening axes are one.
const SAME_AXIS: f64 = 1e-12;

/// What a break of a view refuses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BreakError {
    /// The scale, the paper's largest coordinate or the view's place is not finite, or one of
    /// the first two is not above 0.
    Placement,
    /// The break lines' angle is not finite or is more than 1e6 radians.
    Angle,
    /// More than [`MAX_BREAKS`] breaks.
    TooManyBreaks,
    /// The break lines run along the shortening axis.
    AlongAxis,
    /// A break's lines are not finite, not within 1e9 mm or not apart, its gap is not above 0
    /// and within the paper, or it takes out no more paper than its gap puts back.
    Band,
    /// Two breaks overlap, or too little lies between them to tell apart.
    Overlap,
    /// A break or its gap is too narrow to tell apart at these coordinates.
    Indistinct,
    /// A point is not finite or lies past the plane's or the paper's largest coordinate.
    Coordinate,
    /// The two ends of a line are one point.
    NoLength,
    /// An arc is not one the paper takes.
    Arc(ProfileError),
    /// A segment to cut as an arc is not an arc.
    NotAnArc,
    /// A curve has no chords: it is not a curve, or the chord tolerance is not above 0.
    Curve,
    /// The view's strokes take more cutting than the limit given.
    TooMuchWork,
    /// The breaks remove the whole view.
    NothingLeft,
    /// A break line crosses the view's kept outline at more than two places.
    ManyCrossings,
    /// A break line does not cross the view's kept outline at two places.
    NoCrossing,
}

impl BreakError {
    /// The cause's kind: the caller's input, but for an outline a mark is not made for yet.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::ManyCrossings => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }
}

impl fmt::Display for BreakError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Placement => {
                "a broken view needs a finite place and a positive, finite scale and paper size"
            }
            Self::Angle => "the break lines' angle is not finite or is past 1e6 radians",
            Self::TooManyBreaks => "a view takes at most 64 breaks",
            Self::AlongAxis => "the break lines run along the shortening axis",
            Self::Band => {
                "a break needs two finite lines apart that remove more paper than its positive gap"
            }
            Self::Overlap => "two breaks overlap or leave nothing between them",
            Self::Indistinct => {
                "a break or its gap is too narrow to tell apart at these coordinates"
            }
            Self::Coordinate => "a point is not finite or is past the largest coordinate",
            Self::NoLength => "the two ends of a line are one point",
            Self::Arc(why) => return write!(f, "an arc of a broken view: {why}"),
            Self::NotAnArc => "only a circular arc can be cut as an arc",
            Self::Curve => "a curve of a broken view has no chords",
            Self::TooMuchWork => "a broken view has too many lines to cut",
            Self::NothingLeft => "the breaks remove the whole view",
            Self::ManyCrossings => {
                "a break line crosses the view's outline at more than two places"
            }
            Self::NoCrossing => "a break line does not cross the view's outline",
        })
    }
}

impl core::error::Error for BreakError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Arc(why) => Some(why),
            _ => None,
        }
    }
}

/// Two parallel break lines of the unbroken view, and the gap left for them on paper.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Band {
    /// One line's coordinate along the lines' normal (model mm).
    pub start: f64,
    /// The other's.
    pub end: f64,
    /// How far apart the two are on paper, along the shortening axis (mm).
    pub gap: f64,
}

/// A view's breaks at its scale, checked: the bands in order, each with its lines in order.
#[derive(Debug, Clone, PartialEq)]
pub struct BreakMap {
    normal: UnitVec2,
    axis: UnitVec2,
    /// `normal . axis`: how far along the normal a step along the axis goes.
    projection: f64,
    factor: f64,
    bands: Vec<Band>,
    /// The roundoff of a paper coordinate.
    tolerance: f64,
    /// The largest paper coordinate.
    limit: f64,
}

/// One line of a band.
#[derive(Debug, Clone, Copy)]
struct BreakLine {
    /// Its coordinate along the normal (model mm).
    at: f64,
    /// Whether it is its band's second: what is on it is then kept with what is past it, and
    /// else with what is before it.
    ends_band: bool,
}

/// The part of a circle past a break line.
#[derive(Debug, Clone, Copy)]
enum Past {
    None,
    /// What is within this angle (radians) of the break lines' normal, seen from the centre.
    Within(f64),
    All,
}

impl Past {
    /// Whether the point at the angle `off` from the normal is past the line.
    fn at(self, off: f64) -> bool {
        match self {
            Self::None => false,
            Self::Within(half) => off < half,
            Self::All => true,
        }
    }
}

/// One stretch of a straight step or a turn between the break lines it crosses.
struct Stretch {
    /// Where it starts and ends, as fractions of the step or radians along the turn.
    at: [f64; 2],
    /// How far it moves along the normal, on paper; `None` where it is removed.
    shift: Option<f64>,
}

fn point_ok(p: Point2, limit: f64) -> bool {
    p.is_finite() && p.x.abs() <= limit && p.y.abs() <= limit
}

fn at_boundary(value: f64, boundary: f64, tolerance: f64) -> bool {
    let round_off = 16.0 * f64::EPSILON * value.abs().max(boundary.abs()).max(1.0);
    (value - boundary).abs() <= tolerance.max(round_off)
}

fn strictly_inside(value: f64, low: f64, high: f64, tolerance: f64) -> bool {
    value > low
        && value < high
        && !at_boundary(value, low, tolerance)
        && !at_boundary(value, high, tolerance)
}

/// The unit normal of a break line at `angle` radians: `(-sin, cos)`.
fn normal_at(angle: f64) -> Option<UnitVec2> {
    UnitVec2::from_angle(angle).map(UnitVec2::perp)
}

/// A point's coordinate along the normal of a break line at `angle` radians, `None` for an
/// angle that is not finite.
#[must_use]
pub fn cut_coordinate(angle: f64, point: Point2) -> Option<f64> {
    normal_at(angle).map(|normal| point.to_vec().dot(*normal))
}

/// Whether two shortening axes give one break: the order of the bands says which side stays, so
/// an axis and its reverse are the same.
#[must_use]
pub fn same_shortening_axis(a: UnitVec2, b: UnitVec2) -> bool {
    a.cross(*b).abs() <= SAME_AXIS
}

impl BreakMap {
    /// The breaks `bands`, their lines at `line_angle` (counter-clockwise from x, radians), of
    /// a view drawn at `factor` paper mm to a model mm: what is kept moves along `axis`, and no
    /// paper coordinate is larger than `limit` (mm). Bands and their lines may come in any order.
    ///
    /// # Errors
    ///
    /// [`BreakError::Placement`] for `factor` and `limit`; [`BreakError::Angle`];
    /// [`BreakError::TooManyBreaks`]; [`BreakError::AlongAxis`]; [`BreakError::Band`],
    /// [`BreakError::Indistinct`] or [`BreakError::Overlap`] for the bands.
    pub fn new(
        line_angle: f64,
        axis: UnitVec2,
        factor: f64,
        bands: &[Band],
        limit: f64,
    ) -> Result<Self, BreakError> {
        if !(factor.is_finite() && factor > 0.0 && limit.is_finite() && limit > 0.0) {
            return Err(BreakError::Placement);
        }
        let normal = normal_at(line_angle)
            .filter(|_| line_angle.abs() <= 1e6)
            .ok_or(BreakError::Angle)?;
        if bands.len() > MAX_BREAKS {
            return Err(BreakError::TooManyBreaks);
        }
        let projection = normal.dot(*axis);
        if projection.abs() < LEAST_CROSSING {
            return Err(BreakError::AlongAxis);
        }
        let mut checked = Vec::with_capacity(bands.len());
        for band in bands {
            let (start, end) = (band.start.min(band.end), band.start.max(band.end));
            let lines_ok = [band.start, band.end]
                .into_iter()
                .all(|v| v.is_finite() && v.abs() <= MAX_MODEL)
                && end - start > EPS;
            let gap_ok = band.gap.is_finite() && band.gap > EPS && band.gap <= limit;
            if !(lines_ok && gap_ok && band.gap * projection.abs() < (end - start) * factor) {
                return Err(BreakError::Band);
            }
            checked.push(Band {
                start,
                end,
                gap: band.gap,
            });
        }
        checked.sort_by(|a, b| a.start.total_cmp(&b.start));
        let mut map = Self {
            normal,
            axis,
            projection,
            factor,
            bands: checked,
            tolerance: 0.0,
            limit,
        };
        // A small gap can follow a large shift, so the roundoff is that of the coordinates
        // and the shift, not of the gap's place on paper.
        let extent = map.bands.iter().fold(limit, |extent, b| {
            extent.max(b.start.abs() * factor).max(b.end.abs() * factor)
        });
        map.tolerance = 16.0 * f64::EPSILON * (extent + map.shortening());
        let least = 4.0 * map.tolerance;
        let narrow =
            |b: &Band| (b.end - b.start) * factor <= least || b.gap * projection.abs() <= least;
        if map.bands.iter().any(narrow) {
            return Err(BreakError::Indistinct);
        }
        let kept = map.bands.iter().zip(map.bands.iter().skip(1));
        if kept
            .into_iter()
            .any(|(a, b)| (b.start - a.end) * factor <= least)
        {
            return Err(BreakError::Overlap);
        }
        Ok(map)
    }

    /// The break lines' unit normal in the view's plane.
    #[must_use]
    pub const fn normal(&self) -> UnitVec2 {
        self.normal
    }

    /// The shortening axis. Its reverse gives the same map.
    #[must_use]
    pub const fn axis(&self) -> UnitVec2 {
        self.axis
    }

    /// Paper mm to a model mm.
    #[must_use]
    pub const fn factor(&self) -> f64 {
        self.factor
    }

    /// The bands in order along the normal, each with its lines in order.
    #[must_use]
    pub fn bands(&self) -> &[Band] {
        &self.bands
    }

    /// Each band's two break lines, in order.
    fn lines(&self) -> impl Iterator<Item = [BreakLine; 2]> {
        self.bands.iter().map(|b| {
            [(b.start, false), (b.end, true)].map(|(at, ends_band)| BreakLine { at, ends_band })
        })
    }

    /// How much shorter the view is, along the shortening axis (paper mm).
    #[must_use]
    pub fn shortening(&self) -> f64 {
        let removed = self
            .bands
            .iter()
            .fold(0.0, |sum, b| sum + self.removed_along_normal(b));
        removed / self.projection.abs()
    }

    fn removed_along_normal(&self, band: &Band) -> f64 {
        (band.end - band.start) * self.factor - band.gap * self.projection.abs()
    }

    /// Each band's two lines as the paper shows them: their coordinates along the normal, in
    /// paper mm.
    #[must_use]
    pub fn paper_gaps(&self) -> Vec<[f64; 2]> {
        let mut shift = 0.0;
        self.bands
            .iter()
            .map(|b| {
                let low = b.start * self.factor - shift;
                shift += self.removed_along_normal(b);
                [low, low + b.gap * self.projection.abs()]
            })
            .collect()
    }

    /// How far (paper mm along the normal) what is kept moves, given whether it is past each
    /// band's two lines; `None` inside a removed band.
    fn shift_past(&self, past: impl Iterator<Item = [bool; 2]>) -> Option<f64> {
        let mut shift = 0.0;
        for ([start, end], band) in past.zip(&self.bands) {
            if end {
                shift += self.removed_along_normal(band);
            } else if start {
                return None;
            } else {
                break;
            }
        }
        Some(shift)
    }

    /// Whether `value`, a coordinate along the normal, is that of `line` to the paper's roundoff.
    fn is_on(&self, value: f64, line: BreakLine) -> bool {
        at_boundary(value, line.at, self.tolerance / self.factor)
    }

    /// How far (paper mm along the normal) a kept point at `coordinate` moves; `None` inside a
    /// removed band. A point on a break line is kept, with what is on the line's kept side.
    fn shift_at(&self, coordinate: f64) -> Option<f64> {
        let past = |line: BreakLine| {
            if self.is_on(coordinate, line) {
                line.ends_band
            } else {
                coordinate > line.at
            }
        };
        self.shift_past(self.lines().map(|lines| lines.map(past)))
    }

    /// The step along the axis that moves a point by `shift` along the normal.
    fn moved_by(&self, shift: f64) -> Vec2 {
        *self.axis * (shift / self.projection)
    }

    fn translated(&self, point: Point2, shift: f64) -> Result<Point2, BreakError> {
        let at = (point.to_vec() * self.factor - self.moved_by(shift)).to_point();
        if point_ok(at, self.limit) {
            Ok(at)
        } else {
            Err(BreakError::Coordinate)
        }
    }

    /// Where a point of the view's plane is on paper, about the plane's origin: `None` in a
    /// removed band, whose two lines are kept.
    ///
    /// # Errors
    ///
    /// [`BreakError::Coordinate`] for a point not finite or past 1e9 mm, or a place past the
    /// paper's largest coordinate.
    pub fn to_paper(&self, point: Point2) -> Result<Option<Point2>, BreakError> {
        if !point_ok(point, MAX_MODEL) {
            return Err(BreakError::Coordinate);
        }
        self.shift_at(point.to_vec().dot(*self.normal))
            .map(|shift| self.translated(point, shift))
            .transpose()
    }

    /// The point of the view's plane shown at `paper`, for picking: `None` in a gap, which
    /// shows nothing.
    ///
    /// # Errors
    ///
    /// [`BreakError::Coordinate`] for a point not finite or past the paper's largest
    /// coordinate, or a model point past 1e9 mm.
    pub fn to_model(&self, paper: Point2) -> Result<Option<Point2>, BreakError> {
        if !point_ok(paper, self.limit) {
            return Err(BreakError::Coordinate);
        }
        let coordinate = paper.to_vec().dot(*self.normal);
        let mut shift = 0.0;
        for (band, [low, high]) in self.bands.iter().zip(self.paper_gaps()) {
            if strictly_inside(coordinate, low, high, self.tolerance) {
                return Ok(None);
            }
            if coordinate >= high || at_boundary(coordinate, high, self.tolerance) {
                shift += self.removed_along_normal(band);
            } else {
                break;
            }
        }
        let model = (paper.to_vec() + self.moved_by(shift)) * (1.0 / self.factor);
        let model = model.to_point();
        if point_ok(model, MAX_MODEL) {
            Ok(Some(model))
        } else {
            Err(BreakError::Coordinate)
        }
    }

    /// Whether the line through `a` and `b` is shown in its own direction: both ends are kept,
    /// and either they move together or the line runs along the shortening axis. A line across a
    /// break at a slant is turned by it, so an angle laid out on it would not show as it
    /// measures. Two ends at one point have no direction to keep.
    ///
    /// # Errors
    ///
    /// [`BreakError::Coordinate`], as [`BreakMap::to_paper`].
    pub fn keeps_direction(&self, a: Point2, b: Point2) -> Result<bool, BreakError> {
        let (Some(paper_a), Some(paper_b)) = (self.to_paper(a)?, self.to_paper(b)?) else {
            return Ok(false);
        };
        let (Some(model), Some(paper)) = ((b - a).normalized(), (paper_b - paper_a).normalized())
        else {
            return Ok(false);
        };
        Ok(model.dot(*paper) > 0.0 && model.cross(*paper).abs() <= DIRECTION_TOLERANCE)
    }

    /// The most (mm in the view's plane) that may lie past a break line at a step's or a turn's
    /// end and still go with the rest of it, as the length the paper shows of it: no longer than
    /// 1e-9 mm, or than the roundoff of the paper's coordinates.
    fn speck(&self) -> f64 {
        self.tolerance.max(EPS) / self.factor
    }

    /// The step from `a` to `b` cut where it crosses a break line, each stretch kept or removed
    /// by the side of every line its middle is on. A step on a break line for the whole of its
    /// length does not cross that line.
    ///
    /// A crossing leaves out what is past it at the step's end only where that is a speck, by its
    /// length along the step. How near the end is to the break line does not say: a step at a
    /// shallow angle to the line may run far before it crosses it.
    fn stretches(&self, a: Point2, b: Point2) -> Result<Vec<Stretch>, BreakError> {
        if !(point_ok(a, MAX_MODEL) && point_ok(b, MAX_MODEL)) {
            return Err(BreakError::Coordinate);
        }
        let delta = b - a;
        let (origin, step) = (a.to_vec().dot(*self.normal), delta.dot(*self.normal));
        let (length, speck) = (delta.length(), self.speck());
        let on = |line| self.is_on(origin, line) && self.is_on(origin + step, line);
        // Sides are told by the order of the crossings along the step: at a shallow angle a
        // stretch's coordinates may all be a roundoff from the line.
        let crossing = |line: BreakLine| (line.at - origin) / step;
        let mut cuts = vec![0.0, 1.0];
        if step != 0.0 {
            let crossed = self.lines().flatten().filter(|&line| !on(line));
            let crossed = crossed.map(crossing);
            cuts.extend(crossed.filter(|t| t.min(1.0 - t) * length > speck));
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let stretch = |(&from, &to): (&f64, &f64)| {
            let middle = from + (to - from) * 0.5;
            let past = |line: BreakLine| {
                if on(line) {
                    line.ends_band
                } else if step == 0.0 {
                    origin > line.at
                } else {
                    (middle > crossing(line)) == (step > 0.0)
                }
            };
            Stretch {
                at: [from, to],
                shift: self.shift_past(self.lines().map(|lines| lines.map(past))),
            }
        };
        Ok(cuts.iter().zip(cuts.iter().skip(1)).map(stretch).collect())
    }

    /// The kept pieces of the line from `a` to `b` in the view's plane, in its order, as the
    /// paper shows them. A line that shows up to 2e-9 mm long is kept or removed whole, by its
    /// middle.
    ///
    /// # Errors
    ///
    /// [`BreakError::Coordinate`], as [`BreakMap::to_paper`]; [`BreakError::NoLength`] where
    /// `a` is `b`.
    pub fn line(&self, a: Point2, b: Point2) -> Result<Vec<[Point2; 2]>, BreakError> {
        if a == b {
            return Err(BreakError::NoLength);
        }
        let delta = b - a;
        let mut pieces = Vec::new();
        for stretch in self.stretches(a, b)? {
            if let Some(shift) = stretch.shift {
                let [from, to] = stretch.at.map(|t| a + delta * t);
                pieces.push([self.translated(from, shift)?, self.translated(to, shift)?]);
            }
        }
        Ok(pieces)
    }

    /// The roundoff of a coordinate along the normal, as an angle on a circle of `radius` in the
    /// view's plane that starts at `start` radians: crossings nearer than that are one.
    fn angle_tolerance(&self, radius: f64, start: f64) -> f64 {
        let round_off = 64.0 * f64::EPSILON * (1.0 + start.abs());
        (self.tolerance / self.factor / radius).max(round_off)
    }

    /// The turn along the circle of `radius` about `centre` from `start` radians by `sweep`, cut
    /// where it crosses a break line, each stretch in radians along the turn and kept or removed
    /// as a step's is ([`BreakMap::stretches`]). A line the circle only touches is not crossed:
    /// one it reaches past, at its farthest, by no more than the paper's roundoff.
    fn turn(&self, centre: Point2, radius: f64, start: f64, sweep: f64) -> Vec<Stretch> {
        let tolerance = self.angle_tolerance(radius, start);
        let speck = tolerance.max(self.speck() / radius);
        let towards = self.normal.angle();
        let (turn, way) = (sweep.abs(), sweep.signum());
        let middle = centre.to_vec().dot(*self.normal);
        let along = |angle: f64| ((angle - start) * way).rem_euclid(TAU);
        // The turn's least and largest coordinates are at its ends, or where it passes the
        // circle's own.
        let ends = [start, start + sweep].map(|at| middle + radius * fmath::cos(at - towards));
        let extremes = [(towards, radius), (towards + PI, -radius)]
            .into_iter()
            .filter(|&(angle, _)| along(angle) <= turn)
            .map(|(_, reach)| middle + reach);
        let reached: Vec<f64> = ends.into_iter().chain(extremes).collect();
        let past = |line: BreakLine| {
            // normal . (centre + radius (cos t, sin t)) > line where cos(t - towards) > reach.
            let reach = (line.at - middle) / radius;
            if reached.iter().all(|&value| self.is_on(value, line)) {
                if line.ends_band {
                    Past::All
                } else {
                    Past::None
                }
            } else if reach >= 1.0 || (reach > 0.0 && self.is_on(middle + radius, line)) {
                Past::None
            } else if reach <= -1.0 || (reach < 0.0 && self.is_on(middle - radius, line)) {
                Past::All
            } else {
                Past::Within(fmath::acos(reach))
            }
        };
        let past: Vec<[Past; 2]> = self.lines().map(|lines| lines.map(past)).collect();
        let mut cuts = vec![0.0];
        for line in past.iter().flatten() {
            if let Past::Within(half) = *line {
                let crossings = [towards + half, towards - half].map(along);
                cuts.extend(
                    crossings
                        .into_iter()
                        .filter(|&at| at > speck && at < turn - speck),
                );
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup_by(|later, earlier| *later - *earlier <= tolerance);
        cuts.push(turn);
        let stretch = |(&from, &to): (&f64, &f64)| {
            let middle = start + way * (from + (to - from) * 0.5);
            let round = (middle - towards).rem_euclid(TAU);
            let off = round.min(TAU - round);
            Stretch {
                at: [from, to],
                shift: self.shift_past(past.iter().map(|lines| lines.map(|line| line.at(off)))),
            }
        };
        cuts.iter().zip(cuts.iter().skip(1)).map(stretch).collect()
    }
}
