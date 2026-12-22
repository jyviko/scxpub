// Written for solidcorex. Apache-2.0.
//! The checked forms of loose profile data (docs/07 §11, PF1589): [`Segment::from_loose`] and
//! [`Region::from_loose`] build a [`Segment`] and a [`Region`] from scx-profile's [`Seg2`] and
//! [`Region2`], the one path from what a sketch or file gives to what the kernel builds on.
//!
//! The loose data holds any value; here each value is decided, with a typed refusal:
//!
//! | loose | checked |
//! |---|---|
//! | `Seg2::Line { a, b }` | [`Segment::line`] |
//! | `Seg2::Arc` ending within the resolution of its start (a whole turn) | [`Segment::circle_from`], its seam at the start angle |
//! | `Seg2::Arc` past a whole turn by more than the resolution at its end | refused, [`Degenerate::PastTurn`] |
//! | `Seg2::Arc`, otherwise | [`Segment::arc`] between its end points |
//! | `Seg2::Cubic` | [`Segment::cubic`] |
//! | `Seg2::Conic` | [`Segment::conic`]: a line where its control is on its chord, an ellipse arc, the parabola's cubic or the rational form ([`Segment::Conic`]: a hyperbola's arc, or an ellipse's whose axes are not certified) |
//! | `Seg2::Bezier` of degree 1, 2, 3 | the line, the parabola's cubic, the cubic: one form per curve |
//! | `Seg2::Bezier` of degree 4 to 9 | [`Segment::Bezier`] |
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `check_regions`: an arc whose `|sweep|` is past `largest_arc_sweep` (`TAU + zone / radius`) is refused | the same rule: [`Degenerate::PastTurn`] |
//! | `arc_build`: within 0.01 degrees of a whole turn (SMLib's circle builder closes it) the arc is the closed circle when its end is within the zone of its start, else refused | the closed circle when its end is within the zone of its start; otherwise the arc, however near a turn (the 0.01 degree window is SMLib's, not the geometry's) |
//! | `arc_build`: `|sweep|` at most `smallest_arc_sweep` is refused | [`Region::new`]'s [`Degenerate::Short`] (ends within the resolution) |
//! | `check_regions`: a radius not above 0, a conic weight not above 1e-9 | [`Degenerate::Radius`], [`Degenerate::Weight`] for a weight not above 1e-9 ([`crate::MIN_CONIC_WEIGHT`]); a weight [`Segment::conic`] cannot certify is held as [`Segment::Conic`] |
//!
//! The way back, [`Segment::to_loose`] (PF1638): a checked segment as the loose segments that
//! are the same curve, so a caller that tidies or measures checked pieces
//! ([`crate::tidy`]) hands loose data back to a sketch or a file:
//!
//! | checked | loose |
//! |---|---|
//! | [`Segment::Line`], [`Segment::Cubic`], [`Segment::Conic`], [`Segment::Bezier`] | the one `Seg2` of the same data, bit for bit |
//! | [`Segment::Arc`] | `Seg2::Arc`: its centre, the mean of its ends' radii, its start's angle and its signed sweep |
//! | [`Segment::Circle`] | `Seg2::Arc` of a whole signed turn from its seam's angle (which [`Segment::from_loose`] reads as the circle seamed there) |
//! | [`Segment::Ellipse`] | the fewest `Seg2::Conic` pieces each under a half turn of its angle (one for an arc under a half turn, so a conic's arc comes back as one conic), the first starting and the last ending exactly at its ends: `Seg2` has no ellipse, and a rational quadratic holds an ellipse's arc exactly |
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | the outline is held as `OutlinePiece` / `Seg2` throughout, so `tidy_stretch` and `tidy_silhouette` hand back loose pieces | [`crate::tidy`] works on checked [`Segment`]s; [`Segment::to_loose`] is the way back |

use core::f64::consts::TAU;

use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_profile::{Loop2, Region2, Seg2};

use crate::drawn::Reading;
use crate::error::{Degenerate, LoopId, PlanarError, SegmentRef};
use crate::region::Region;
use crate::segment::Segment;

/// Why a loose segment makes no [`Segment`] ([`Segment::from_loose`]). In a region it becomes
/// the [`PlanarError`] that names the segment ([`LooseFault::at`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LooseFault {
    /// A number the segment's shape is decided from (an arc's centre, radius or angles, a
    /// conic's points or weight) is not finite: [`PlanarError::NotFinite`].
    NotFinite,
    /// The segment is no segment: [`PlanarError::Degenerate`].
    Degenerate(Degenerate),
}

impl LooseFault {
    /// The region's cause for this fault in the segment `at`.
    #[must_use]
    pub const fn at(self, at: SegmentRef) -> PlanarError {
        match self {
            Self::NotFinite => PlanarError::NotFinite { at },
            Self::Degenerate(why) => PlanarError::Degenerate { at, why },
        }
    }
}

fn finite(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite()
}

/// The point at `angle` on the circle about `centre` of `radius`.
fn arc_point(centre: Point2, radius: f64, angle: f64) -> Point2 {
    let (s, c) = scx_num::fmath::sin_cos(angle);
    Point2::new(centre.x + radius * c, centre.y + radius * s)
}

impl Segment {
    /// The checked segment of the loose `seg` at resolution `res`, by the table in this
    /// module's docs. A coordinate that is not finite or out of range, and a segment too short,
    /// are left to [`Region::new`] (its checks are the region's); what is refused here is
    /// what decides the segment's kind.
    ///
    /// An arc is a whole circle when its end lies within the resolution of its start: the
    /// chord between them is at most `radius | |sweep| - TAU |` (the pin's `largest_arc_sweep`
    /// rule).
    ///
    /// # Errors
    ///
    /// [`LooseFault::NotFinite`] for an arc's centre, radius, start or sweep, or a conic's
    /// point or weight, not finite; [`LooseFault::Degenerate`] with [`Degenerate::Radius`] for
    /// an arc's radius not above 0, [`Degenerate::PastTurn`] for an arc past a whole turn by
    /// more than the resolution, [`Degenerate::Weight`] for a conic's weight not above
    /// [`crate::MIN_CONIC_WEIGHT`] (the pin's `check_regions` bar). A
    /// conic below weight 1 whose ellipse is not certified is held as its rational form
    /// ([`Segment::Conic`], PF1614), not refused.
    pub fn from_loose(seg: &Seg2, res: Resolution) -> Result<Self, LooseFault> {
        match *seg {
            Seg2::Line { a, b } => Ok(Self::line(a, b)),
            Seg2::Arc {
                centre,
                radius,
                start,
                sweep,
            } => {
                if !(finite(centre) && radius.is_finite() && start.is_finite() && sweep.is_finite())
                {
                    return Err(LooseFault::NotFinite);
                }
                if radius <= 0.0 {
                    return Err(LooseFault::Degenerate(Degenerate::Radius));
                }
                let sense = if sweep < 0.0 {
                    Sense::Reversed
                } else {
                    Sense::Forward
                };
                let over = sweep.abs() - TAU;
                if radius * over.abs() <= res.zone().mm() {
                    let (s, c) = scx_num::fmath::sin_cos(start);
                    let seam = Vec2::new(c, s).normalized().ok_or(LooseFault::NotFinite)?;
                    return Ok(Self::circle_from(centre, radius, seam, sense));
                }
                if over > 0.0 {
                    return Err(LooseFault::Degenerate(Degenerate::PastTurn));
                }
                Ok(Self::arc(
                    centre,
                    arc_point(centre, radius, start),
                    arc_point(centre, radius, start + sweep),
                    sense,
                ))
            }
            Seg2::Cubic { p0, p1, p2, p3 } => Ok(Self::cubic(p0, p1, p2, p3)),
            Seg2::Conic { a, apex, b, w } => {
                if !(finite(a) && finite(apex) && finite(b) && w.is_finite()) {
                    return Err(LooseFault::NotFinite);
                }
                // finite points and a finite weight above the floor always make a segment
                Self::conic(a, apex, b, w).ok_or(LooseFault::Degenerate(Degenerate::Weight))
            }
            Seg2::Bezier(ref bezier) => Ok(match *bezier.controls() {
                [a, b] => Self::line(a, b),
                [a, apex, b] => Self::parabola(a, apex, b),
                [p0, p1, p2, p3] => Self::cubic(p0, p1, p2, p3),
                _ => Self::Bezier(*bezier),
            }),
        }
    }
}

/// The checked segments of the loose loop `lp`, the loop `id`.
fn loop_segments(lp: &Loop2, id: LoopId, res: Resolution) -> Result<Vec<Segment>, PlanarError> {
    lp.segs
        .iter()
        .enumerate()
        .map(|(segment, s)| {
            Segment::from_loose(s, res).map_err(|f| {
                f.at(SegmentRef {
                    in_loop: id,
                    segment,
                })
            })
        })
        .collect()
}

impl Region {
    /// The region of the loose `region` at resolution `res`: each segment made checked by
    /// [`Segment::from_loose`] (the outer loop first, then the holes, each segment in order),
    /// then the region by [`Region::new`].
    ///
    /// # Errors
    ///
    /// The first segment's [`LooseFault`] as its [`PlanarError`] ([`LooseFault::at`]), else
    /// [`Region::new`]'s cause.
    pub fn from_loose(region: &Region2, res: Resolution) -> Result<Self, PlanarError> {
        let outer = loop_segments(&region.outer, LoopId::Outer, res)?;
        let holes = region
            .holes
            .iter()
            .enumerate()
            .map(|(i, h)| loop_segments(h, LoopId::Hole(i), res))
            .collect::<Result<Vec<_>, _>>()?;
        Self::new(outer, holes, res)
    }

    /// The loose `region` read as the pin's planar readers read a profile (its
    /// `prism::sheet::region_loops_with_data`, PF4605), at two scales as the pin's: the loops
    /// are read at the caller's tolerance `read`, the region checked at `res` (the pin reads a
    /// planar boolean's operands at the call's tolerance and builds and combines them in a
    /// kernel at its own zone, PF4662).
    ///
    /// Each segment is made checked as by [`Region::from_loose`] at `res`; each loop's
    /// segments no longer than the resolution merged away with the sliver they leave
    /// ([`crate::without_short`] at `res.zone()`, as [`Region::new_collapsing`]); then the
    /// loops put in the form a region holds by [`Region::drawn`], read at `read`: each joint
    /// within `10 read` closed (the pin's `near`, `tol * 10`, the closure its `check_regions`
    /// allows), a loop passing a point twice (two starts within `10 read`, or within `read` for
    /// two starts of one run of segments shorter than `10 read`) split there into loops pinched
    /// at it; a whole circle with others taken out, a cubic past a half turn halved. A `read`
    /// under the resolution is the resolution: points within the zone are one point.
    ///
    /// # Errors
    ///
    /// The first segment's [`LooseFault`] as its [`PlanarError`] ([`LooseFault::at`]), else
    /// [`Region::drawn`]'s cause (segments numbered as left after the merge), or
    /// [`PlanarError::CircleWithOthers`] where a whole circle lies outside the outer loop (a
    /// lobe, which is no one region: [`crate::Drawn::into_region`]).
    pub fn from_loose_drawn(
        region: &Region2,
        read: Length,
        res: Resolution,
    ) -> Result<Self, PlanarError> {
        let zone = res.zone().mm();
        // the pin's `region_loops_with_data`: `let near = tol * 10.0`
        let reading = Reading {
            tol: read.mm().max(zone),
            near: (10.0 * read.mm()).max(zone),
        };
        let outer = loop_segments(&region.outer, LoopId::Outer, res)?;
        let holes = region
            .holes
            .iter()
            .enumerate()
            .map(|(i, h)| loop_segments(h, LoopId::Hole(i), res))
            .collect::<Result<Vec<_>, _>>()?;
        Self::drawn_reading(
            crate::without_short(outer, zone),
            holes
                .into_iter()
                .map(|h| crate::without_short(h, zone))
                .collect(),
            reading,
            res,
        )?
        .into_region()
    }
}

/// The arc about `centre` from `start` to `end` in `sense` as a loose arc: the mean of its
/// ends' radii, its start's angle, and its signed sweep, in `(0, 2π)` forward and `(-2π, 0)`
/// reversed, `0` for equal ends (a degenerate arc stays one: a sweep of a whole turn would make
/// [`Segment::from_loose`] read a circle).
fn loose_arc(centre: Point2, start: Point2, end: Point2, sense: Sense) -> Seg2 {
    let (u, v) = (start - centre, end - centre);
    let turn = scx_num::fmath::atan2(u.cross(v), u.dot(v));
    let sweep = if start == end {
        0.0
    } else {
        match sense {
            Sense::Forward if turn <= 0.0 => turn + TAU,
            Sense::Reversed if turn >= 0.0 => turn - TAU,
            _ => turn,
        }
    };
    Seg2::Arc {
        centre,
        radius: 0.5 * (u.length() + v.length()),
        start: scx_num::fmath::atan2(u.y, u.x),
        sweep,
    }
}

/// The ellipse arc `centre + m cos φ + n sin φ`, `φ` from `a0` over the signed `sweep`, from
/// `start` to `end`, as the fewest rational quadratic pieces each under a half turn of `φ`: the
/// unit circle's pieces (apex at the mid angle over `cos(h / 2)`, weight `cos(h / 2)` for a
/// piece of `h`) mapped by the ellipse's axes, an affine map, which keeps a rational form and
/// its weights. The first piece starts at `start` and the last ends at `end`, exactly.
fn loose_ellipse(
    centre: Point2,
    (m, n): (Vec2, Vec2),
    (a0, sweep): (f64, f64),
    (start, end): (Point2, Point2),
) -> Vec<Seg2> {
    let map = |c: f64, s: f64| centre + m * c + n * s;
    // the fewest pieces each under a half turn (a rational quadratic's arc must be), so a
    // conic's arc comes back as one conic: at most three, `sweep` being within a whole turn;
    // a NaN sweep makes one
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let count = ((sweep.abs() / core::f64::consts::PI).floor() + 1.0).clamp(1.0, 3.0) as usize;
    #[allow(clippy::cast_precision_loss)]
    let step = sweep / count as f64;
    let w = scx_num::fmath::cos(0.5 * step);
    #[allow(clippy::cast_precision_loss)]
    let on = |k: usize| match k {
        0 => start,
        k if k == count => end,
        k => {
            let (s, c) = scx_num::fmath::sin_cos(a0 + step * k as f64);
            map(c, s)
        }
    };
    (0..count)
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let (s, c) = scx_num::fmath::sin_cos(a0 + step * (k as f64 + 0.5));
            Seg2::Conic {
                a: on(k),
                apex: map(c / w, s / w),
                b: on(k + 1),
                w,
            }
        })
        .collect()
}

impl Segment {
    /// The loose segments that are this curve, in the order it runs, by the second table in
    /// this module's docs (PF1638): one `Seg2` for every kind but [`Segment::Ellipse`], which
    /// is one to three `Seg2::Conic` pieces (`Seg2` holds no ellipse). Lines, cubics, held
    /// conics and Béziers keep their data bit for bit. An arc or a circle is held by angles
    /// (as `Seg2::Arc` is), so [`Segment::from_loose`] gives its ends back within the rounding
    /// of an angle and its sine and cosine, and an arc's within half the difference of its
    /// ends' radii (at most half the resolution for a checked arc). A degenerate arc (equal
    /// ends) is the loose arc of no sweep, a degenerate ellipse arc the line of no length:
    /// [`Region::new`] refuses either, as it refuses the segment itself.
    #[must_use]
    pub fn to_loose(&self) -> Vec<Seg2> {
        match *self {
            Self::Line { start, end } => vec![Seg2::Line { a: start, b: end }],
            Self::Arc {
                centre,
                start,
                end,
                sense,
            } => vec![loose_arc(centre, start, end, sense)],
            Self::Circle {
                centre,
                radius,
                seam,
                sense,
            } => vec![Seg2::Arc {
                centre,
                radius,
                start: scx_num::fmath::atan2(seam.y, seam.x),
                sweep: sense.sign() * TAU,
            }],
            Self::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                ..
            } => match self.ellipse_angles() {
                Some(angles) if start != end => {
                    loose_ellipse(centre, (major, major.perp() * ratio), angles, (start, end))
                }
                _ => vec![Seg2::Line { a: start, b: end }],
            },
            Self::Cubic { start, c1, c2, end } => vec![Seg2::Cubic {
                p0: start,
                p1: c1,
                p2: c2,
                p3: end,
            }],
            Self::Conic {
                start,
                apex,
                end,
                weight,
            } => vec![Seg2::Conic {
                a: start,
                apex,
                b: end,
                w: weight,
            }],
            Self::Bezier(bezier) => vec![Seg2::Bezier(bezier)],
        }
    }
}
