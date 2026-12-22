// Written for solidcorex. Apache-2.0.
//! A profile's segment: a straight line, a circular or elliptical arc, or a cubic Bézier
//! between two given points, or a whole circle, which is a loop on its own.

use std::sync::Arc;

/// The highest derivative order [`Segment::derivatives`] gives (SolidCraft's
/// `MAX_DERIVATIVE_ORDER`): what a G4 blend reads.
pub const MAX_DERIVATIVE_ORDER: usize = 4;

use scx_curve::Curve;
use scx_num::frame::Sense;
use scx_num::predicates::orient2d;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};

/// A segment of a profile loop, from `start` to `end`.
///
/// The ends are data, not computed: closure and touching between segments are decided on
/// the points given, so a profile whose joints are exact stays exact (research 72 §14.6).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Segment {
    /// The straight segment.
    Line {
        /// First end.
        start: Point2,
        /// Second end.
        end: Point2,
    },
    /// The circular arc about `centre` from `start` to `end`: counter-clockwise for
    /// [`Sense::Forward`] (about the plane's z axis), clockwise for [`Sense::Reversed`]. The
    /// ends lie on one circle within the resolution. Equal ends are a degenerate arc, not
    /// a whole circle: that is [`Segment::Circle`].
    Arc {
        /// The circle's centre.
        centre: Point2,
        /// First end.
        start: Point2,
        /// Second end.
        end: Point2,
        /// The sense of travel about the centre.
        sense: Sense,
    },
    /// The whole circle about `centre` of `radius`, counter-clockwise for
    /// [`Sense::Forward`]: a loop on its own, with no ends. Its seam, where
    /// [`Segment::start`] and [`Segment::end`] put it, is the point `centre + radius seam`:
    /// the pin's `Loop2::circle_from(centre, radius, start)`, `seam` the direction at angle
    /// `start` ([`Segment::circle`]: angle 0, [`UnitVec2::X`]).
    Circle {
        /// The centre.
        centre: Point2,
        /// The radius, above the resolution.
        radius: f64,
        /// The direction from the centre to the seam.
        seam: UnitVec2,
        /// The sense of travel about the centre.
        sense: Sense,
    },
    /// The arc of the ellipse `centre + major cos φ + ratio perp(major) sin φ` (`perp` the
    /// quarter turn counter-clockwise) from `start` to `end`: `φ` rising for
    /// [`Sense::Forward`] (counter-clockwise), falling for [`Sense::Reversed`]. The ends lie
    /// on the ellipse within the resolution; the segment stands for the ellipse between
    /// their parameters `φ = atan2(y / b, x / a)` in the ellipse's axes. Equal ends are a
    /// degenerate arc: a whole ellipse is two arcs.
    Ellipse {
        /// The ellipse's centre.
        centre: Point2,
        /// The semi-axis along `φ = 0`, its length `a`.
        major: Vec2,
        /// `b / a`, the other semi-axis's length over `major`'s (any positive ratio: above
        /// 1 the `major` axis is the shorter one).
        ratio: f64,
        /// First end.
        start: Point2,
        /// Second end.
        end: Point2,
        /// The sense of travel about the centre.
        sense: Sense,
    },
    /// The polynomial cubic Bézier `(1-s)^3 start + 3 (1-s)^2 s c1 + 3 (1-s) s^2 c2 + s^3 end`,
    /// `s` from 0 to 1: a non-rational NURBS span. Its tangent must keep within an open half
    /// turn (its control polygon's legs within one open half-plane of directions), so it
    /// never crosses itself.
    Cubic {
        /// First end.
        start: Point2,
        /// The control point after `start`.
        c1: Point2,
        /// The control point before `end`.
        c2: Point2,
        /// Second end.
        end: Point2,
    },
    /// A conic's arc held as its rational quadratic Bézier from `start` to `end` with control
    /// point `apex` and middle weight `weight` (end weights 1), `s` from 0 to 1,
    /// `(B0 start + w B1 apex + B2 end) / (B0 + w B1 + B2)`: the pin's `Seg2::Conic`. Any
    /// weight above [`MIN_CONIC_WEIGHT`] but 1. Above 1 a hyperbola's arc, always held so.
    /// Below 1 an ellipse's arc: [`Segment::conic`] holds it so only where it cannot certify
    /// the ellipse's axes ([`crate::conic_ellipse`] refuses: the weight within its margin of
    /// 1, the control points in line, or the construction's rounding not bounded) or
    /// where the ellipse is too thin for its ends to place the arc on it, and
    /// [`Segment::rational`] (parts and
    /// trims of a held conic) keeps it so; elsewhere an ellipse arc is a
    /// [`Segment::Ellipse`], but nothing stops a caller of [`Segment::rational`] holding a
    /// certifiable one this way (PF1614). A parabola (weight 1) is a [`Segment::Cubic`]. Its
    /// tangent turns less than a half turn (the arc lies in the triangle `start, apex, end`).
    Conic {
        /// First end.
        start: Point2,
        /// The control point, where the end tangents meet.
        apex: Point2,
        /// Second end.
        end: Point2,
        /// The middle weight: above [`MIN_CONIC_WEIGHT`], not 1.
        weight: f64,
    },
    /// The polynomial Bézier of degree 4 to [`crate::MAX_BEZIER_DEGREE`] of `controls`, `s`
    /// from 0 to 1: the pin's `Seg2::Bezier`. A lower degree is a [`Segment::Cubic`] (raised
    /// exactly); [`Segment::bezier`] refuses it, so each curve has one form.
    // perf: held inline (`Segment` is `Copy`), its ten control points make this the largest
    // variant, so every `Segment` grows from 80 to about 192 bytes; measured by case-cost
    Bezier(scx_profile::Bezier),
}

/// The least middle weight a conic may have, exclusive: the pin's `check_regions` bar
/// (`w > 1e-9`). Below it the arc hugs its chord within rounding and its measures' closed
/// forms overflow (`1 / w^2`); [`Segment::conic`] and [`Segment::rational`] refuse it.
pub const MIN_CONIC_WEIGHT: f64 = 1e-9;

/// Which kind of [`Segment`] one is: what a reader that takes only some kinds names when it
/// refuses the others.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SegmentKind {
    /// [`Segment::Line`].
    Line,
    /// [`Segment::Arc`].
    Arc,
    /// [`Segment::Circle`].
    Circle,
    /// [`Segment::Ellipse`].
    Ellipse,
    /// [`Segment::Cubic`].
    Cubic,
    /// [`Segment::Conic`].
    Conic,
    /// [`Segment::Bezier`].
    Bezier,
}

/// An arc's or an ellipse arc's rational quadratic pieces ([`Segment::conic_pieces`]): `2n + 1`
/// controls along the segment, piece `k` the conic of `controls[2k..=2k + 2]` with weights
/// `1, weight, 1`.
#[derive(Debug, Clone, PartialEq)]
pub struct ConicPieces {
    /// The controls: the ends and joints on the curve, each middle one off it.
    pub controls: Vec<Point2>,
    /// The middle weight of every piece.
    pub weight: f64,
}

impl ConicPieces {
    /// How many pieces.
    #[must_use]
    pub fn pieces(&self) -> usize {
        self.controls.len() / 2
    }
}

/// A segment put between other ends ([`Segment::moved_to`]): itself moved, or the pieces it was split
/// into, end to end the way it runs, each starting exactly where the one before it ends.
#[derive(Debug, Clone, PartialEq)]
pub enum Moved {
    /// One segment still.
    One(Segment),
    /// Two or more pieces of the one segment: a caller that keeps where a segment came from
    /// gives each piece the segment's own source and direction.
    Split(Vec<Segment>),
}

impl Moved {
    /// The segments, in order.
    #[must_use]
    pub fn segments(&self) -> &[Segment] {
        match self {
            Self::One(s) => core::slice::from_ref(s),
            Self::Split(pieces) => pieces,
        }
    }
}

impl SegmentKind {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Line => "line",
            Self::Arc => "arc",
            Self::Circle => "circle",
            Self::Ellipse => "ellipse",
            Self::Cubic => "cubic",
            Self::Conic => "conic",
            Self::Bezier => "bezier",
        }
    }
}

impl core::fmt::Display for SegmentKind {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(self.name())
    }
}

impl Segment {
    /// Which kind of segment it is.
    #[must_use]
    pub const fn kind(&self) -> SegmentKind {
        match self {
            Self::Line { .. } => SegmentKind::Line,
            Self::Arc { .. } => SegmentKind::Arc,
            Self::Circle { .. } => SegmentKind::Circle,
            Self::Ellipse { .. } => SegmentKind::Ellipse,
            Self::Cubic { .. } => SegmentKind::Cubic,
            Self::Conic { .. } => SegmentKind::Conic,
            Self::Bezier(_) => SegmentKind::Bezier,
        }
    }

    /// The straight segment from `start` to `end`.
    #[must_use]
    pub const fn line(start: Point2, end: Point2) -> Self {
        Self::Line { start, end }
    }

    /// The arc about `centre` from `start` to `end`, counter-clockwise when `sense` is
    /// [`Sense::Forward`].
    #[must_use]
    pub const fn arc(centre: Point2, start: Point2, end: Point2, sense: Sense) -> Self {
        Self::Arc {
            centre,
            start,
            end,
            sense,
        }
    }

    /// This arc read on one circle through both its ends, where they carry a record `held`
    /// (the larger of its ends' certified distances from its circle, from the body that
    /// holds it): its centre moved along the chord onto the ends' bisector, so both ends
    /// stand at one radius, where that move is no larger than `held`. That is the arc as the
    /// body holds it, to its records; read as given, the two radii are compared against the
    /// zone ([`crate::Degenerate::EndOffCircle`]), which rounds either way where an end
    /// stands just the zone off its circle (a closed crevice's mouth foot 100 from the
    /// origin: ruling A, 12-12). Any other segment, no record (`held` zero) or a larger move
    /// returns it as it is.
    #[must_use]
    pub fn held_on_circle(self, held: f64) -> Self {
        let Self::Arc {
            centre,
            start,
            end,
            sense,
        } = self
        else {
            return self;
        };
        let chord = end - start;
        let len = chord.length();
        if !(len > 0.0 && held > 0.0) {
            return self;
        }
        let u = chord * (1.0 / len);
        let along = (centre - (start + chord * 0.5)).dot(u);
        if along.abs() <= held {
            Self::arc(centre - u * along, start, end, sense)
        } else {
            self
        }
    }

    /// The whole circle about `centre` of `radius`, counter-clockwise when `sense` is
    /// [`Sense::Forward`].
    #[must_use]
    pub const fn circle(centre: Point2, radius: f64, sense: Sense) -> Self {
        Self::circle_from(centre, radius, UnitVec2::X, sense)
    }

    /// The whole circle about `centre` of `radius` with its seam at `centre + radius seam`,
    /// counter-clockwise when `sense` is [`Sense::Forward`]: the pin's
    /// `Loop2::circle_from(centre, radius, start)` with `seam` the direction at angle `start`.
    #[must_use]
    pub const fn circle_from(centre: Point2, radius: f64, seam: UnitVec2, sense: Sense) -> Self {
        Self::Circle {
            centre,
            radius,
            seam,
            sense,
        }
    }

    /// The whole circle about `centre` of `radius` seamed in the direction of `at` from the
    /// centre, counter-clockwise when `sense` is [`Sense::Forward`]: a whole circle read from a
    /// body's closed circle edge, `at` the edge's vertex, so the circle starts where the edge
    /// does, as the pin's readers start a whole turn at its vertex (PF1373). `None` where `at`
    /// gives no direction (at the centre, or not finite).
    #[must_use]
    pub fn circle_seamed_at(centre: Point2, radius: f64, at: Point2, sense: Sense) -> Option<Self> {
        let seam = (at - centre).normalized()?;
        Some(Self::circle_from(centre, radius, seam, sense))
    }

    /// The arc of the ellipse about `centre` with semi-axis `major` and the other semi-axis
    /// `ratio` times its length, from `start` to `end`, counter-clockwise when `sense` is
    /// [`Sense::Forward`].
    #[must_use]
    pub const fn ellipse(
        centre: Point2,
        major: Vec2,
        ratio: f64,
        [start, end]: [Point2; 2],
        sense: Sense,
    ) -> Self {
        Self::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        }
    }

    /// The cubic Bézier from `start` to `end` with inner control points `c1` and `c2`.
    #[must_use]
    pub const fn cubic(start: Point2, c1: Point2, c2: Point2, end: Point2) -> Self {
        Self::Cubic { start, c1, c2, end }
    }

    /// The parabola arc from `start` through the control point `apex` to `end` (a rational
    /// quadratic of weights 1, 1, 1, so the polynomial quadratic of those control points),
    /// raised exactly to its [`Segment::Cubic`]: one form per curve.
    ///
    /// It keeps the conic's own parameter wherever `apex` lies, on the chord too, where
    /// [`Segment::conic`] gives the line: what a part of a curve, or a piece taken as it was given,
    /// is built by.
    #[must_use]
    pub fn parabola(start: Point2, apex: Point2, end: Point2) -> Self {
        let third = |p: Point2, q: Point2| p + (q - p) * (2.0 / 3.0);
        Self::cubic(start, third(start, apex), third(end, apex), end)
    }

    /// The conic arc from `start` through the control point `apex` to `end` of middle weight
    /// `weight` (end weights 1: the pin's `Seg2::Conic`), as the one segment kind that holds
    /// it: below 1 the arc of the ellipse it is ([`crate::conic_ellipse`]'s exact construction,
    /// which certifies its own rounding) where that certifies, else the [`Segment::Conic`]
    /// (an ellipse too near a parabola, or whose axes' rounding is not bounded, or so thin that
    /// the arc read back from its two ends would not end at them); exactly 1
    /// the parabola raised to its [`Segment::Cubic`]; above 1 the [`Segment::Conic`].
    ///
    /// Where `apex` lies on the chord, between the ends or at one, the conic is the straight run
    /// between them at any weight: a [`Segment::Line`]. On the chord's line past an end the conic
    /// goes out and back along it, and is held. The line's parameter is its length's, not the
    /// conic's: a caller that carries fractions of the conic over keeps its form
    /// ([`Segment::rational`], [`Segment::parabola`]).
    ///
    /// `None` for a weight not finite or not above [`MIN_CONIC_WEIGHT`], or a point not
    /// finite.
    #[must_use]
    pub fn conic(start: Point2, apex: Point2, end: Point2, weight: f64) -> Option<Self> {
        Self::conic_between([start, apex, end], weight, [start, end])
    }

    /// [`Segment::conic`] of the control points `[a, apex, b]`, its ends put at `ends` (within
    /// the caller's reading zone of `a` and `b`, which they replace).
    pub(crate) fn conic_between(
        [a, apex, b]: [Point2; 3],
        weight: f64,
        [start, end]: [Point2; 2],
    ) -> Option<Self> {
        if !(weight.is_finite() && weight > MIN_CONIC_WEIGHT) {
            return None;
        }
        if on_chord([a, apex, b]) {
            return Some(Self::line(start, end));
        }
        if weight > 1.0 {
            // past 1 the conic is a hyperbola's arc, carried as its rational form exactly
            return Self::rational(start, apex, end, weight);
        }
        if weight == 1.0 {
            // at 1 a parabola: the polynomial quadratic of the same control points (the
            // weights only reparametrise it), raised exactly to the cubic
            let finite = [start, apex, end]
                .iter()
                .all(|p| p.x.is_finite() && p.y.is_finite());
            return finite.then(|| Self::parabola(start, apex, end));
        }
        let ellipse = crate::conic_ellipse(a, apex, b, weight)
            .and_then(|arc| ellipse_of(&arc, [a, b], [start, end]));
        let Some(ellipse) = ellipse else {
            // below 1 an ellipse's arc whose axes are not certified (the weight within
            // `conic_ellipse`'s margin of 1, or its rounding unbounded), or one so thin that its
            // ends do not say closely enough where on it they are: held as the rational form it
            // is, exactly, as the pin keeps its `Seg2::Conic` (PF1614). Chosen by what the
            // certificates decide, not a retry: nothing is attempted again.
            return Self::rational(start, apex, end, weight);
        };
        Some(ellipse)
    }

    /// The conic arc from `start` through the control point `apex` to `end` of middle weight
    /// `weight`, held as its rational form ([`Segment::Conic`]) whatever the weight's side of
    /// 1: what a part, a trim or a re-ended copy of a held conic is built by, so it keeps its
    /// parent's form. `None` unless every point and the weight are finite and the weight is
    /// above [`MIN_CONIC_WEIGHT`] and not 1 (at 1 a parabola, which a cubic holds exactly).
    /// Loose data goes through [`Segment::conic`], which prefers the certified
    /// [`Segment::Ellipse`] below 1.
    #[must_use]
    pub fn rational(start: Point2, apex: Point2, end: Point2, weight: f64) -> Option<Self> {
        let finite = [start, apex, end]
            .iter()
            .all(|p| p.x.is_finite() && p.y.is_finite());
        (finite && weight.is_finite() && weight > MIN_CONIC_WEIGHT && weight != 1.0).then_some(
            Self::Conic {
                start,
                apex,
                end,
                weight,
            },
        )
    }

    /// The polynomial Bézier of `controls` ([`Segment::Bezier`]); `None` unless its degree
    /// (one less than the count) is 4 to [`crate::MAX_BEZIER_DEGREE`]: a lower degree is a
    /// [`Segment::Cubic`] or a line, one form per curve.
    #[must_use]
    pub fn bezier(controls: &[Point2]) -> Option<Self> {
        (controls.len() >= 5)
            .then(|| scx_profile::Bezier::new(controls).ok())
            .flatten()
            .map(Self::Bezier)
    }

    /// Whether it is an ellipse arc, a cubic, a held conic ([`Segment::Conic`]) or a Bézier: a
    /// segment the offset, the Boolean and the join do not take (they refuse it by name), and a taper
    /// builds as a drafted wall.
    #[must_use]
    pub const fn is_general(&self) -> bool {
        matches!(
            self,
            Self::Ellipse { .. } | Self::Cubic { .. } | Self::Conic { .. } | Self::Bezier(_)
        )
    }

    /// The point at `s` in `[0, 1]` along it, the one parameter every kind shares: a line's
    /// fraction of its length, an arc's, a circle's or an ellipse arc's fraction of its
    /// sweep (an ellipse's parameter `φ` running from its start's to its end's), a cubic's
    /// Bernstein parameter.
    #[must_use]
    pub fn point_at(&self, s: f64) -> Point2 {
        crate::general::Param::of(self).at(s)
    }

    /// The derivative along it at `s` in `[0, 1]`, by the parameter of
    /// [`Segment::point_at`]: it points the way the segment runs.
    #[must_use]
    pub fn derivative_at(&self, s: f64) -> Vec2 {
        let d = crate::general::Param::of(self).deriv(crate::cert::Iv::exact(s));
        Vec2::new(d.x.0.mid(), d.y.0.mid())
    }

    /// The derivatives of orders 1 to `order` along it at `s`, by the parameter of
    /// [`Segment::point_at`], each by its kind's exact rule ([`MAX_DERIVATIVE_ORDER`] at
    /// most): a line's direction then zeros; an arc's, a circle's and an ellipse arc's from
    /// the turning of their angle (`sweep^j` times the axes at a phase a quarter further per
    /// order); a cubic's and a Bezier's from the forward differences of their controls; a
    /// held conic's through the quotient rule of its rational form. Each is the nearest float
    /// to the middle of its enclosure, as [`Segment::derivative_at`]. `None`, never a wrong
    /// number, past [`MAX_DERIVATIVE_ORDER`], for an `s` not finite or for a value not finite.
    /// SolidCraft's `Seg2Geom::derivatives` (its G4 blend curve reads them).
    #[must_use]
    pub fn derivatives(&self, s: f64, order: usize) -> Option<Vec<Vec2>> {
        if !s.is_finite() || order > MAX_DERIVATIVE_ORDER {
            return None;
        }
        let d = crate::general::Param::of(self).derivs(crate::cert::Iv::exact(s));
        let out: Vec<Vec2> = d
            .iter()
            .take(order)
            .map(|q| Vec2::new(q.x.0.mid(), q.y.0.mid()))
            .collect();
        out.iter().all(|v| v.is_finite()).then_some(out)
    }

    /// An ellipse arc's parameter `φ` at its start and its signed sweep (positive
    /// counter-clockwise), the arc being `centre + A cos φ + B sin φ` with `A` its major
    /// axis and `B` that turned a quarter turn counter-clockwise and scaled by its ratio, as
    /// a region reads it ([`Segment::point_at`]); `None` for any other kind.
    #[must_use]
    pub fn ellipse_angles(&self) -> Option<(f64, f64)> {
        match *self {
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => {
                let p0 = crate::general::ellipse_phi(centre, major, ratio, start);
                let p1 = crate::general::ellipse_phi(centre, major, ratio, end);
                Some((p0, crate::general::sweep(p0, p1, sense)))
            }
            _ => None,
        }
    }

    /// An arc's or an ellipse arc's rational quadratic pieces, the one rule a taper's rows
    /// and its certificate read: `n = ceil(|sweep| / (π/2))` pieces (at least one) of equal
    /// sweep, each at most a quarter turn of the parameter, so every middle weight
    /// `cos(sweep / 2n)` is at least `cos(π/4)`. Piece `k` runs from the point at `φ0 + k step`
    /// through the point at its middle angle pushed out by `1 / w` to the point at
    /// `φ0 + (k + 1) step` (an arc read as the ellipse of major axis `(r, 0)`, ratio 1, `r` its
    /// two ends' mean radius). The controls run along the segment; `None` for any other kind.
    #[must_use]
    pub fn conic_pieces(&self) -> Option<ConicPieces> {
        let (centre, major, ratio, phi0, sweep) = match *self {
            Self::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let (phi0, sweep) = self.ellipse_angles()?;
                (centre, major, ratio, phi0, sweep)
            }
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let r = 0.5
                    * (scx_num::fmath::hypot(start.x - centre.x, start.y - centre.y)
                        + scx_num::fmath::hypot(end.x - centre.x, end.y - centre.y));
                let major = Vec2::new(r, 0.0);
                let p0 = crate::general::ellipse_phi(centre, major, 1.0, start);
                let p1 = crate::general::ellipse_phi(centre, major, 1.0, end);
                (centre, major, 1.0, p0, crate::general::sweep(p0, p1, sense))
            }
            _ => return None,
        };
        let minor = Vec2::new(-major.y * ratio, major.x * ratio);
        let on = |phi: f64, scale: f64| {
            let (sn, cs) = scx_num::fmath::sin_cos(phi);
            Point2::new(
                centre.x + scale * (major.x * cs + minor.x * sn),
                centre.y + scale * (major.y * cs + minor.y * sn),
            )
        };
        let n = (sweep.abs() / core::f64::consts::FRAC_PI_2).ceil().max(1.0);
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "n is 1 to 4: a sweep is at most a whole turn"
        )]
        let pieces = n as usize;
        let step = sweep / n;
        let weight = scx_num::fmath::cos(0.5 * step);
        let mut controls = Vec::with_capacity(2 * pieces + 1);
        controls.push(on(phi0, 1.0));
        for i in 0..pieces {
            #[allow(clippy::cast_precision_loss, reason = "i is at most 3")]
            let a = phi0 + step * i as f64;
            controls.push(on(a + 0.5 * step, 1.0 / weight));
            controls.push(on(a + step, 1.0));
        }
        Some(ConicPieces { controls, weight })
    }

    /// Where it starts: a circle's seam.
    #[must_use]
    pub fn start(&self) -> Point2 {
        match *self {
            Self::Line { start, .. }
            | Self::Arc { start, .. }
            | Self::Ellipse { start, .. }
            | Self::Cubic { start, .. }
            | Self::Conic { start, .. } => start,
            Self::Bezier(b) => b.start(),
            Self::Circle {
                centre,
                radius,
                seam: dir,
                ..
            } => seam(centre, radius, dir),
        }
    }

    /// Where it ends: a circle's seam, where it starts.
    #[must_use]
    pub fn end(&self) -> Point2 {
        match *self {
            Self::Line { end, .. }
            | Self::Arc { end, .. }
            | Self::Ellipse { end, .. }
            | Self::Cubic { end, .. }
            | Self::Conic { end, .. } => end,
            Self::Bezier(b) => b.end(),
            Self::Circle {
                centre,
                radius,
                seam: dir,
                ..
            } => seam(centre, radius, dir),
        }
    }

    /// The same segment moved by `by`: every point, centre and control point shifted, the
    /// axes, radius and sense kept.
    #[must_use]
    pub fn translated(&self, by: Vec2) -> Self {
        match *self {
            Self::Line { start, end } => Self::line(start + by, end + by),
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => Self::arc(centre + by, start + by, end + by, sense),
            Self::Circle {
                centre,
                radius,
                seam,
                sense,
            } => Self::circle_from(centre + by, radius, seam, sense),
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => Self::ellipse(centre + by, major, ratio, [start + by, end + by], sense),
            Self::Cubic { start, c1, c2, end } => {
                Self::cubic(start + by, c1 + by, c2 + by, end + by)
            }
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => Self::Conic {
                start: start + by,
                apex: apex + by,
                end: end + by,
                weight,
            },
            Self::Bezier(b) => Self::Bezier(b.translated(by)),
        }
    }

    /// A length the segment does not exceed: a line's, an arc's and a circle's own (the
    /// radius times the angle swept), an elliptical arc's longer semi-axis times its swept
    /// angle, a cubic's control polygon (the curve lies in the polygon's convex hull, so is
    /// no longer).
    #[must_use]
    pub fn length_bound(&self) -> f64 {
        match *self {
            Self::Line { start, end } => start.distance(end),
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let r = start.distance(centre).max(end.distance(centre));
                r * crate::winding::arc_sweep(centre, start, end, sense).abs()
            }
            Self::Circle { radius, .. } => core::f64::consts::TAU * radius,
            Self::Ellipse { major, ratio, .. } => {
                let sweep = self
                    .ellipse_angles()
                    .map_or(core::f64::consts::TAU, |(_, sweep)| sweep.abs());
                major.length() * ratio.max(1.0) * sweep
            }
            Self::Cubic { start, c1, c2, end } => {
                start.distance(c1) + c1.distance(c2) + c2.distance(end)
            }
            // the curve lies in the triangle `start, apex, end`, convex, so is no longer than
            // the two legs about it
            Self::Conic {
                start, apex, end, ..
            } => start.distance(apex) + apex.distance(end),
            Self::Bezier(b) => b
                .controls()
                .windows(2)
                .map(|w| match w {
                    [p, q] => p.distance(*q),
                    _ => 0.0,
                })
                .sum(),
        }
    }

    /// The same point set traversed the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match *self {
            Self::Line { start, end } => Self::line(end, start),
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => Self::arc(centre, end, start, sense.reversed()),
            Self::Circle {
                centre,
                radius,
                seam,
                sense,
            } => Self::circle_from(centre, radius, seam, sense.reversed()),
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => Self::ellipse(centre, major, ratio, [end, start], sense.reversed()),
            Self::Cubic { start, c1, c2, end } => Self::cubic(end, c2, c1, start),
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => Self::Conic {
                start: end,
                apex,
                end: start,
                weight,
            },
            Self::Bezier(b) => Self::Bezier(b.reversed()),
        }
    }

    /// The same segment ending at `end` instead: [`Segment::with_ends`] with its start kept.
    pub(crate) fn with_end(self, end: Point2) -> Self {
        self.with_ends([self.start(), end])
    }

    /// [`Segment::with_ends`], with an ellipse arc that would not end there and has no single
    /// rational form split so that it does (PF6690).
    ///
    /// The pieces are of [`Segment::conic_pieces`], each at most a quarter turn. The one at an end
    /// that the arc would miss is its rational form with its end control point moved, so the curve
    /// keeps its tangent at the cut and no point of it moves further than the end does. The rest is
    /// one ellipse arc still where that ends at its own ends, else rational pieces too. A piece moved
    /// again is one segment, so it is not split further.
    #[must_use]
    pub fn moved_to(self, ends: [Point2; 2]) -> Moved {
        if self.kind() != SegmentKind::Ellipse {
            return Moved::One(self.with_ends(ends));
        }
        if [self.start(), self.end()] == ends {
            return Moved::One(self);
        }
        if let Some(one) = self.ellipse_between(ends) {
            return Moved::One(one);
        }
        // Where even the pieces are out of an `f64`'s range, the ends are the caller's to refuse.
        self.split_between(ends)
            .map_or_else(|| Moved::One(self.with_ends(ends)), Moved::Split)
    }

    /// The pieces [`Segment::moved_to`] splits an ellipse arc into; `None` for any other kind, for an
    /// arc of one piece, and out of an `f64`'s range.
    fn split_between(&self, ends: [Point2; 2]) -> Option<Vec<Self>> {
        let Self::Ellipse {
            centre,
            major,
            ratio,
            ..
        } = *self
        else {
            return None;
        };
        let (phi0, sweep) = self.ellipse_angles()?;
        let ConicPieces {
            mut controls,
            weight,
        } = self.conic_pieces()?;
        let n = controls.len() / 2;
        if n < 2 {
            return None;
        }
        let on = controls.clone();
        *controls.first_mut()? = ends[0];
        *controls.last_mut()? = ends[1];
        #[allow(clippy::cast_precision_loss, reason = "a sweep has at most 4 pieces")]
        let angle = |k: usize| phi0 + sweep / n as f64 * k as f64;
        // The pieces from the `i`th to before the `j`th as one ellipse arc, where it ends at its ends.
        let kept = |i: usize, j: usize| {
            let at = |c: &[Point2]| Some([*c.get(2 * i)?, *c.get(2 * j)?]);
            let arc = crate::DirectedEllipseArc {
                centre,
                major,
                ratio,
                start: angle(i),
                end: angle(j),
            };
            Some((i, j, ellipse_of(&arc, at(&on)?, at(&controls)?)?))
        };
        // perf: at most three more endpoint tests, on an arc that is split only.
        let middle = [(0, n - 1), (1, n), (1, n - 1)]
            .into_iter()
            .filter(|(i, j)| i < j)
            .find_map(|(i, j)| kept(i, j));
        let mut pieces = Vec::with_capacity(n);
        let mut k = 0;
        while k < n {
            if let Some((i, j, arc)) = middle
                && i == k
            {
                pieces.push(arc);
                k = j;
                continue;
            }
            let [a, apex, b] = *controls.get(2 * k..2 * k + 3)? else {
                return None;
            };
            pieces.push(Self::rational(a, apex, b, weight)?);
            k += 1;
        }
        Some(pieces)
    }

    /// The same segment between `ends` instead, the first its start: a line's, an arc's (on its
    /// circle, within its own check) and a curve's end control points; a circle has no end to move.
    ///
    /// An ellipse arc stays one while it ends where it is put ([`ellipse_of`]): it reads its angles
    /// back from its ends, and on a thin one an end moved a little across the curve reads far along
    /// it. Else it is the rational form of the arc it was, with its end control points moved, so it
    /// ends there and no point of it moves further than its ends do; the pin moves its `Seg2::Conic`
    /// so. The form needs a middle weight, the cosine of half the sweep, above [`MIN_CONIC_WEIGHT`]:
    /// an arc within 2e-9 of a half turn, or of more, has none, and is an ellipse arc still, which
    /// can miss its end: [`Segment::moved_to`] splits such an arc.
    #[must_use]
    pub fn with_ends(self, [start, end]: [Point2; 2]) -> Self {
        match self {
            Self::Line { .. } => Self::line(start, end),
            Self::Arc { centre, sense, .. } => Self::arc(centre, start, end, sense),
            Self::Ellipse {
                centre,
                major,
                ratio,
                start: from,
                end: to,
                sense,
            } => {
                if [from, to] == [start, end] {
                    return self;
                }
                self.ellipse_between([start, end])
                    .unwrap_or_else(|| Self::ellipse(centre, major, ratio, [start, end], sense))
            }
            Self::Cubic { c1, c2, .. } => Self::cubic(start, c1, c2, end),
            Self::Conic { apex, weight, .. } => Self::Conic {
                start,
                apex,
                end,
                weight,
            },
            Self::Bezier(b) => Self::Bezier(b.reversed().with_end(start).reversed().with_end(end)),
            Self::Circle { .. } => self,
        }
    }

    /// An ellipse arc between other ends, as [`Segment::with_ends`] says. `None` for any other kind,
    /// and for an arc that would not end there and has no single rational form: of a half turn or
    /// more, of a middle weight not above [`MIN_CONIC_WEIGHT`], or out of an `f64`'s range.
    fn ellipse_between(&self, ends: [Point2; 2]) -> Option<Self> {
        let Self::Ellipse {
            centre,
            major,
            ratio,
            ..
        } = *self
        else {
            return None;
        };
        let (phi0, sweep) = self.ellipse_angles()?;
        let minor = major.perp() * ratio;
        let from_centre = |phi: f64| {
            let (sin, cos) = scx_num::fmath::sin_cos(phi);
            major * cos + minor * sin
        };
        let arc = crate::DirectedEllipseArc {
            centre,
            major,
            ratio,
            start: phi0,
            end: phi0 + sweep,
        };
        // How far an end moves is told from the arc's own points, so an end that lay off its
        // ellipse and is not moved stays: the endpoint test's limit there takes in that distance.
        let on = [arc.start, arc.end].map(|phi| centre + from_centre(phi));
        // perf: two enclosed points an ellipse arc whose end moves.
        if let Some(kept) = ellipse_of(&arc, on, ends) {
            return Some(kept);
        }
        if sweep.abs() >= core::f64::consts::PI {
            return None;
        }
        let weight = scx_num::fmath::cos(0.5 * sweep);
        let apex = centre + from_centre(phi0 + 0.5 * sweep) * (1.0 / weight);
        let [start, end] = ends;
        if weight == 1.0 {
            // An arc this short is its parabola's, to rounding.
            return Some(Self::parabola(start, apex, end));
        }
        Self::rational(start, apex, end, weight)
    }

    /// The line or arc a general segment is within `zone`, proved; otherwise itself.
    ///
    /// - A cubic whose control points all lie within its straight bound of its chord, their
    ///   positions along the chord never falling back by more, is that chord
    ///   ([`Curve::line_within`]): the curve lies in its control points' hull. The bound is
    ///   [`STRAIGHT_ULPS`] units in the last place of the cubic's largest coordinate (at least
    ///   1), the rounding a line held in a cubic carries, and never more than a thousandth of
    ///   `zone` (the pin's `p3::sweeps::straight_bound`, #26596). A cubic bending further off
    ///   its chord, or turning back, stays the cubic: any piece short enough lies within the
    ///   zone of its chord (one of chord `c` bending at radius `r` lies `c^2 / 8r` off it,
    ///   2.8e-9 at `c = 1.5e-4`, `r = 1`), and taken for a line it would put a crease in the
    ///   smooth curve it is a piece of.
    /// - An ellipse arc whose semi-axes differ by at most `zone` lies within `zone` of the
    ///   circle of its major semi-axis about its centre: the arc of that circle between its
    ///   ends, the same way round; a whole ellipse stays one (a circle has its own seam).
    /// - A conic arc held as its rational form with a weight below 1 that is proved within
    ///   `zone` of the circle through its ends and its middle is that circle's arc between its
    ///   ends, the way it turns (the pin's `prism::read::circle_span`, a Bernstein bound on
    ///   the radial residual and on the turn, PF2146); a hyperbola's arc (weight past 1) is
    ///   never a circle's.
    ///
    /// A polynomial cubic is never a circular arc, so it is not tried as one; an ellipse
    /// arc is read off its own semi-axes, no curve test needed. Ported from the pin's
    /// profile read (`prism/read.rs` `line_span`, `circle_span`), which proves a rational
    /// span's circle because its pieces carry no axes.
    #[must_use]
    pub fn exact_form(&self, zone: f64) -> Self {
        match *self {
            Self::Cubic { start, c1, c2, end } => {
                let bound = straight_bound(&[start, c1, c2, end], zone);
                controls_line(&[start, c1, c2, end], [zone, bound])
                    .map_or(*self, |()| Self::line(start, end))
            }
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } if start != end => {
                let semi = major.length();
                let off = semi * (1.0 - ratio).abs();
                let rounding = scx_num::certified::gamma(4) * semi * ratio.max(1.0);
                if off.is_finite() && off + rounding <= zone {
                    Self::arc(centre, start, end, sense)
                } else {
                    *self
                }
            }
            // A circle's arc held as its rational form (its ellipse not certified, the
            // weight near 1, or kept so by `Segment::rational`): the arc it is, proved (PF2146).
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => crate::sketch_projection::conic_circle_arc(start, apex, end, weight, zone)
                .unwrap_or(*self),
            _ => *self,
        }
    }

    /// A cubic that lies within `zone` of its chord, running one way, as that line; any other
    /// segment as it is. The read of a drafted profile: the pin's `prism::read` (`line_span`
    /// within `min(tol, zone)`), which its taper extrusion takes a profile by (#23378,
    /// #23598): a nearly straight spline's walls are drafted planes meeting their neighbours
    /// on their corners. [`Segment::exact_form`] is the tighter read every region makes
    /// (rounding only, #26596).
    #[must_use]
    pub fn read_line(&self, zone: f64) -> Self {
        match *self {
            Self::Cubic { start, c1, c2, end } => {
                controls_line(&[start, c1, c2, end], [zone, zone])
                    .map_or(*self, |()| Self::line(start, end))
            }
            _ => *self,
        }
    }

    /// Whether it is a straight line to rounding: a line, or a cubic or polynomial Bézier
    /// that lies within its straight bound of its chord running one way (as
    /// [`Segment::exact_form`] reads a cubic: [`STRAIGHT_ULPS`] units in the last place of its
    /// largest coordinate, never more than a thousandth of `zone`), its chord longer than
    /// `zone`. The pin's `p.is_line(16, straight_bound(p, tol))` in
    /// `p3::sweeps::joined_free_form` (#26596). Any other kind is not.
    #[must_use]
    pub fn is_straight(&self, zone: f64) -> bool {
        let controls: &[Point2] = match self {
            Self::Line { .. } => return true,
            Self::Cubic { start, c1, c2, end } => &[*start, *c1, *c2, *end],
            Self::Bezier(b) => b.controls(),
            _ => return false,
        };
        controls_line(controls, [zone, straight_bound(controls, zone)]).is_some()
    }

    /// Every coordinate it holds, a circle's radius, an ellipse's ratio and a held conic's
    /// weight among them (zeros after).
    pub(crate) fn coordinates(&self) -> [f64; COORDINATES] {
        let mut out = [0.0; COORDINATES];
        let mut put = |i: usize, x: f64| {
            if let Some(slot) = out.get_mut(i) {
                *slot = x;
            }
        };
        let mut points = |first: usize, pts: &[Point2]| {
            for (k, p) in pts.iter().enumerate() {
                put(first + 2 * k, p.x);
                put(first + 2 * k + 1, p.y);
            }
        };
        match *self {
            Self::Line { start, end } => points(0, &[start, end]),
            Self::Arc {
                centre, start, end, ..
            } => points(0, &[start, end, centre]),
            // the seam is a checked unit direction, not a coordinate
            Self::Circle { centre, radius, .. } => points(0, &[centre, Point2::new(radius, 0.0)]),
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                ..
            } => points(
                0,
                &[
                    start,
                    end,
                    centre,
                    Point2::new(major.x, major.y),
                    Point2::new(ratio, 0.0),
                ],
            ),
            Self::Cubic { start, c1, c2, end } => points(0, &[start, c1, c2, end]),
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => points(0, &[start, apex, end, Point2::new(weight, 0.0)]),
            Self::Bezier(b) => points(0, b.controls()),
        }
        out
    }
}

/// The most coordinates a segment holds: a Bézier's control points.
const COORDINATES: usize = 2 * scx_profile::MAX_BEZIER_CTRL;

/// A circle's seam: `centre + radius dir`.
fn seam(centre: Point2, radius: f64, dir: UnitVec2) -> Point2 {
    circle_point(centre, dir, radius, 0.0)
}

/// A whole circle's seam direction placed in space, its plane's axes `x` and `y`
/// ([`Segment::Circle`]): `x` itself for the seam [`UnitVec2::X`], so a circle seamed at angle
/// 0 is placed as before it had a seam.
#[must_use]
pub fn seam_axis(x: Vec3, y: Vec3, seam: UnitVec2) -> Vec3 {
    seam_axes(x, y, seam).0
}

/// [`seam_axis`] and the quarter turn after it in the plane (`perp(seam)` placed): `(x, y)`
/// themselves for the seam [`UnitVec2::X`].
#[must_use]
pub fn seam_axes(x: Vec3, y: Vec3, seam: UnitVec2) -> (Vec3, Vec3) {
    if seam == UnitVec2::X {
        (x, y)
    } else {
        (x * seam.x + y * seam.y, y * seam.x - x * seam.y)
    }
}

/// The point `centre + along seam + across perp(seam)` (`perp` the quarter turn
/// counter-clockwise): a point given in a whole circle's own axes, its first along the
/// direction to its seam ([`Segment::Circle`]). For the seam [`UnitVec2::X`] it is
/// `(centre.x + along, centre.y + across)`, a zero leaving its coordinate as it is, so a circle
/// seamed at angle 0 gives the points it gave before it had a seam.
#[must_use]
pub fn circle_point(centre: Point2, seam: UnitVec2, along: f64, across: f64) -> Point2 {
    let plus = |c: f64, d: f64| if d == 0.0 { c } else { c + d };
    if seam == UnitVec2::X {
        Point2::new(plus(centre.x, along), plus(centre.y, across))
    } else {
        let v = seam.perp();
        Point2::new(
            centre.x + along * seam.x + across * v.x,
            centre.y + along * seam.y + across * v.y,
        )
    }
}

/// How far from its chord, in units in the last place of its largest coordinate, a cubic
/// that is a line held in a spline lies: rounding (the pin's `p3::sweeps::STRAIGHT_ULPS`, the
/// allowance a joint knot's removal has in a loft's section curves).
pub const STRAIGHT_ULPS: f64 = 128.0;

/// How far the cubic with control points `points` may lie from its chord and still be that
/// line ([`Segment::exact_form`]): [`STRAIGHT_ULPS`] units in the last place of its largest
/// coordinate (at least 1), never more than a thousandth of `zone`. The pin's
/// `p3::sweeps::straight_bound` (#26596), its body tolerance here the zone.
fn straight_bound(points: &[Point2], zone: f64) -> f64 {
    let size = points
        .iter()
        .fold(1.0_f64, |m, q| m.max(q.x.abs()).max(q.y.abs()));
    (STRAIGHT_ULPS * f64::EPSILON * size).min(zone * 1e-3)
}

/// Whether the polynomial Bézier over `controls` (at least two) is the line from its first
/// control to its last within `bound`: its chord longer than `zone`, and the curve on the
/// line within `bound` running one way, by [`scx_curve::Curve::line_within`] (the one line
/// test of a curve: every control point within `bound` of the chord, their positions along
/// it never falling back by more).
fn controls_line(controls: &[Point2], [zone, bound]: [f64; 2]) -> Option<()> {
    let (&a, &b) = (controls.first()?, controls.last()?);
    let length = a.distance(b);
    if !(length.is_finite() && length > zone && bound > 0.0) {
        return None;
    }
    let degree = controls.len().checked_sub(1).filter(|&d| d >= 1)?;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(core::iter::repeat_n(1.0, degree + 1));
    let knots = KnotVector::new(degree, knots).ok()?;
    let points = controls.iter().map(|p| [p.x, p.y, 0.0]).collect();
    let nurbs = NurbsCurve::new(knots, points, None).ok()?;
    let over = nurbs.domain();
    Curve::Nurbs(Arc::new(nurbs))
        .line_within(over, bound)
        .map(|_| ())
}
/// Whether the conic of the control points `[a, apex, b]` is the straight run from `a` to `b`:
/// `apex` exactly on the chord, its ends counted, and the two ends apart.
fn on_chord([a, apex, b]: [Point2; 3]) -> bool {
    let between = |p: f64, q: f64, r: f64| p.min(r) <= q && q <= p.max(r);
    [a, apex, b].iter().all(|p| p.is_finite())
        && a != b
        && between(a.x, apex.x, b.x)
        && between(a.y, apex.y, b.y)
        && orient2d(a, apex, b).is_eq()
}

/// The arc `arc`, worked out from a conic with its ends at `controls`, as the [`Segment::Ellipse`]
/// between `ends`, those ends or where they were moved to; `None` where the ellipse is not known to
/// end there.
///
/// A [`Segment::Ellipse`] keeps its two ends and reads their angles back from them. On a thin ellipse
/// a last bit across it turns an angle by far more than its share along it, so the arc may stop short
/// of its end or run past it. Each end is bounded on its own, everything rounded outward:
///
/// - the point the arc has there, at the angle read (the second end's the first's and the sweep's
///   together), is at its end;
/// - from the angle meant to the angle read, `d` apart, whole turns out of both ends alike, the
///   ellipse moves by no more than `|E'| d + major d^2 / 2`, `E'` its derivative at the angle read
///   and `major` the most its second one comes to. Near a tip, where `|E'|` is little, the second
///   term is how far the arc may go round the tip and past its end.
///
/// Both must come within a limit. It is the sum of two parts:
///
/// - 16 roundings of the ellipse's largest coordinate. That is a selection limit: it says which
///   ellipses are kept, not how large the rounding can get. The bounds above are what is proved; an
///   arc whose bounds go past the limit is held as its rational form, which is exact;
/// - twice the distance the caller moved this end, 0 where it did not. That is a cap which the two
///   tests enforce. It does not follow from how the angle of a point off an ellipse is read, and an
///   end that reads further along than that is declined.
///
/// A bound or a limit that is not finite is declined.
fn ellipse_of(
    arc: &crate::DirectedEllipseArc,
    controls: [Point2; 2],
    ends: [Point2; 2],
) -> Option<Segment> {
    use crate::cert::{IP, Iv};
    use crate::general::Param;
    use scx_num::interval::Ivl;
    use scx_num::trig::Trig;
    let sense = if arc.end > arc.start {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let held = Segment::ellipse(arc.centre, arc.major, arc.ratio, ends, sense);
    let param = Param::of(&held);
    let Param::Conic { phi0, sweep, .. } = param else {
        return None;
    };
    let reach = arc.major.length() + arc.centre.x.abs().max(arc.centre.y.abs());
    let selection = 16.0 * f64::EPSILON * reach;
    let major = IP::exact(arc.major.to_point()).norm2().sqrt();
    let turn = core::f64::consts::TAU;
    let turns = ((phi0.hi() - arc.start) / turn).round();
    // 2 pi is `TAU` and 2.449e-16.
    let whole = Iv::exact(turns * turn) + Iv::exact(turns) * Iv(Ivl::new(2.4e-16, 2.5e-16));
    let placed = |i: usize, s: f64, read: Iv, meant: f64| {
        let (Some(&control), Some(&end)) = (controls.get(i), ends.get(i)) else {
            return false;
        };
        let displacement = 2.0 * control.distance(end);
        let limit = selection + displacement;
        let off = param.point(Iv::exact(s)).sub(IP::exact(end)).norm2().sqrt();
        let d = Iv::exact((read - Iv::exact(meant) - whole).0.mag());
        let (sin, cos) = Trig::sin_cos(read.0);
        let speed = major * (Iv(sin).sq() + (Iv(cos) * Iv::exact(arc.ratio)).sq()).sqrt();
        let moved = speed * d + major * d.sq() * Iv::exact(0.5);
        limit.is_finite() && off.hi() <= limit && moved.hi() <= limit
    };
    (placed(0, 0.0, phi0, arc.start) && placed(1, 1.0, phi0 + sweep, arc.end)).then_some(held)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The quarter ellipse, 2 by 1 times `size`, from the end of its long axis.
    fn quarter(size: f64) -> (crate::DirectedEllipseArc, [Point2; 2]) {
        let arc = crate::DirectedEllipseArc {
            centre: Point2::ORIGIN,
            major: Vec2::new(2.0 * size, 0.0),
            ratio: 0.5,
            start: 0.0,
            end: core::f64::consts::FRAC_PI_2,
        };
        (arc, [Point2::new(2.0 * size, 0.0), Point2::new(0.0, size)])
    }

    /// An ellipse is kept on finite bounds only: an infinite one is not within an infinite limit.
    #[test]
    fn an_ellipse_whose_bounds_are_not_finite_is_declined() {
        let (arc, ends) = quarter(1.0);
        assert!(ellipse_of(&arc, ends, ends).is_some());
        // Its squares overflow, and with them the bounds.
        let (huge, huge_ends) = quarter(1e200);
        assert_eq!(ellipse_of(&huge, huge_ends, huge_ends), None);
        // And an end moved by more than an f64 holds: the limit overflows as well.
        let (widest, [a, b]) = quarter(0.75e308);
        let far = [Point2::new(-a.x, 0.0), b];
        assert_eq!(far[0].distance(a), f64::INFINITY);
        assert_eq!(ellipse_of(&widest, far, [a, b]), None);
        for bad in [f64::NAN, f64::INFINITY] {
            let moved = [Point2::new(bad, 0.0), ends[1]];
            assert_eq!(ellipse_of(&arc, ends, moved), None, "{bad}");
            assert_eq!(ellipse_of(&arc, moved, ends), None, "{bad}");
        }
    }
}
