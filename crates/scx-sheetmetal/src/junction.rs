// Written for solidcorex. Apache-2.0.
// After SolidCraft at commit 54472e42f5 (`cad-geom` `junction.rs`).
//! Where two bends of a sheet's split edge meet, laid out flat: the line their zones end on
//! ([`JunctionLine`]), how far a flange reaches along it ([`flange_reach`]), the notch that
//! relieves it, and the thin strip that tries a cut with no width ([`slit_strip`]).
//!
//! | SolidCraft's `cad_geom::junction` | here |
//! |---|---|
//! | `junction_line(near, far, axis) -> (Vec2, f64)` | [`JunctionLine::between`] |
//! | `junction_slit(origin, axis, reach, depth)` | [`JunctionLine::slit`] |
//! | `room_behind(&outline.polyline(1e-3), origin, axis)` | [`JunctionLine::room_behind`], read off the outline's own curves |
//! | `notch(origin, axis, reach, width, depth, obround) -> Region2` | [`JunctionLine::notch`]: an [`Outline`], or a [`NotchRefusal`] |
//! | `flange_reach`, `slit_strip` | [`flange_reach`], [`slit_strip`] |
//! | `junction_axis(near, far)` | `(far - near).normalized()` |
//! | `point_along(origin, axis, d)` | `origin + *axis * d` |

use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, UnitVec2};
use scx_planar::Segment;

use crate::cross::extent_along;
use crate::outline::Outline;

/// How near (mm) a corner lies to the line square to a bend to count as on it: the pin's
/// `vec_geom::EPS`.
const ON_LINE: f64 = 1e-9;

/// How closely (mm) [`JunctionLine::room_behind`] measures a free curve's reach; lines and
/// arcs are closed forms.
const REACH: f64 = 1e-9;

/// The line two bends of a split edge end on, in the flat: from the deeper of their two
/// tangent lines out to the nearer of their flanges' far edges.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JunctionLine {
    /// Its point on the deeper tangent line.
    pub origin: Point2,
    /// Its way out, from the panel the bends stand on toward their flanges.
    pub axis: UnitVec2,
    /// How far out from `origin` the nearer far edge lies: not above 0 where the bends leave
    /// no material between.
    pub reach: f64,
}

/// How a junction's notch ends inside the panel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NotchEnd {
    /// Square across.
    Square,
    /// By a half round as wide as the notch.
    Round,
}

/// Why [`JunctionLine::notch`] cuts no notch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum NotchRefusal {
    /// The width is not above 0, or the notch has no length, or a number is not finite.
    Size,
    /// The notch is shorter than the half round that ends it.
    Round,
}

impl core::fmt::Display for NotchRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Size => "the notch has no width or no length",
            Self::Round => "the notch is shorter than the half round that ends it",
        })
    }
}

impl core::error::Error for NotchRefusal {}

/// How far along `axis` a flange reaches on the line through `corner` square to `dir`: the
/// farthest of the corners of `outline` on that line (within 1e-9 mm), each moved by `place`
/// first. `None` where none lies on it.
#[must_use]
pub fn flange_reach(
    outline: impl IntoIterator<Item = Point2>,
    corner: Point2,
    dir: UnitVec2,
    place: impl Fn(Point2) -> Point2,
    axis: UnitVec2,
) -> Option<f64> {
    outline
        .into_iter()
        .filter(|&v| (v - corner).dot(*dir).abs() <= ON_LINE)
        .map(|v| place(v).to_vec().dot(*axis))
        .reduce(f64::max)
}

/// The corners of the strip `width` wide about the segment from `a` to `b`, reaching `width`
/// past `b`, counter-clockwise: a cut of no width as a planar boolean can try it. `None` where
/// the two ends coincide.
#[must_use]
pub fn slit_strip(a: Point2, b: Point2, width: f64) -> Option<[Point2; 4]> {
    let along = (b - a).normalized()?;
    let side = *along.perp() * (width / 2.0);
    let tip = b + *along * width;
    Some([a - side, tip - side, tip + side, a + side])
}

impl JunctionLine {
    /// The junction's line along `axis`, from the two bends' points `near` on their tangent
    /// lines and how far their flanges reach along it (`far`, from [`flange_reach`]). It runs
    /// through the first of `near`.
    #[must_use]
    pub fn between(near: [Point2; 2], far: [f64; 2], axis: UnitVec2) -> Self {
        let [first, second] = near.map(|p| p.to_vec().dot(*axis));
        let start = first.min(second);
        let [near, _] = near;
        Self {
            origin: near + *axis * (start - first),
            axis,
            reach: far[0].min(far[1]) - start,
        }
    }

    /// The ends of the slit along it, from `depth` inside its origin out to its reach.
    #[must_use]
    pub fn slit(&self, depth: f64) -> [Point2; 2] {
        [-depth, self.reach].map(|d| self.origin + *self.axis * d)
    }

    /// How far `outline` runs behind the origin, against the axis: below 0 where it lies
    /// wholly ahead. An arc's own edge is read, not its chords. `None` where a curve's reach
    /// is not measured.
    #[must_use]
    pub fn room_behind(&self, outline: &Outline) -> Option<f64> {
        let (nearest, _) = extent_along(outline.outer(), *self.axis, REACH)?;
        Some(self.origin.to_vec().dot(*self.axis) - nearest)
    }

    /// The notch that relieves the junction: `width` across its line, centred on it, from
    /// `depth` inside the origin out to the reach, its inner end as `end` says.
    ///
    /// # Errors
    /// [`NotchRefusal`]: a notch of no width or no length; a half round longer than the notch
    /// (the pin turns such a notch inside out).
    pub fn notch(&self, width: f64, depth: f64, end: NotchEnd) -> Result<Outline, NotchRefusal> {
        let (half, inner, outer) = (width / 2.0, -depth, self.reach);
        if !(half > 0.0 && half.is_finite() && outer - inner > 0.0) {
            return Err(NotchRefusal::Size);
        }
        // Across the line to its right, then out along it: counter-clockwise.
        let right = -self.axis.perp();
        let at = |across: f64, along: f64| self.origin + *right * across + *self.axis * along;
        let line = |start, end| Segment::Line { start, end };
        let (out_right, out_left) = (at(half, outer), at(-half, outer));
        let segs = match end {
            NotchEnd::Square => {
                let (in_left, in_right) = (at(-half, inner), at(half, inner));
                vec![
                    line(in_left, in_right),
                    line(in_right, out_right),
                    line(out_right, out_left),
                    line(out_left, in_left),
                ]
            }
            NotchEnd::Round => {
                let middle = inner + half;
                if middle >= outer {
                    return Err(NotchRefusal::Round);
                }
                let (in_left, in_right) = (at(-half, middle), at(half, middle));
                vec![
                    Segment::Arc {
                        centre: at(0.0, middle),
                        start: in_left,
                        end: in_right,
                        sense: Sense::Forward,
                    },
                    line(in_right, out_right),
                    line(out_right, out_left),
                    line(out_left, in_left),
                ]
            }
        };
        Outline::of_segments(segs, Vec::new()).map_err(|_| NotchRefusal::Size)
    }
}
