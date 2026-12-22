// Written for solidcorex. Apache-2.0.
//! A drawing view's line of sight and its turn on paper (PF5075, research 107 slice S9;
//! SolidCraft's `cad_geom::view_orientation`). A view's paper is a [`Frame`]: paper x and y, and z
//! out of the paper at the reader, so the view looks along `-z`.
//!
//! | SolidCraft (`cad_geom::view_orientation`) | here |
//! |---|---|
//! | `paper_sight(x, y)` | [`paper_sight`] of the paper's frame |
//! | `turned_looking(x, y, sin, cos)` | [`paper_sight`], and [`turned_up`] for its `up` |
//! | `in_plane_degrees` | [`turn_between`], `None` where it has no turn |
//! | `same_sight`, `longest_straight`, `aligned_rotation` | the same names |
//! | `AlignmentRefused(&str)` | [`AlignError`], typed |

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Axis2, Point2, UnitVec2};
use scx_num::vector3d::{UnitVec3, Vec3};

/// Two sights are one view where one less their dot product is under this (the pin's): about
/// 0.08 degrees apart.
const SAME_SIGHT: f64 = 1e-6;

/// The least part of a direction in a paper's plane that turns on it.
const LEAST_IN_PLANE: f64 = 1e-12;

/// Why a view cannot be turned to a line.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum AlignError {
    /// A point or an angle is not finite, or a line is too long to measure.
    NotFinite,
    /// There is no straight edge with a length.
    NoStraightEdge,
    /// The line's two ends are one point.
    NoDirection,
}

impl AlignError {
    /// The cause's kind: always the caller's input.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }
}

impl fmt::Display for AlignError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotFinite => "a point or an angle of the alignment is not finite",
            Self::NoStraightEdge => "there is no straight edge to align to",
            Self::NoDirection => "the line to align to has no direction",
        })
    }
}

impl core::error::Error for AlignError {}

/// The way a view drawn on `paper` looks: into the paper, `y x x`.
#[must_use]
pub fn paper_sight(paper: &Frame) -> UnitVec3 {
    -paper.z()
}

/// What points up the sheet once a view drawn on `paper` is turned counter-clockwise by the angle
/// whose cosine and sine are `turn`'s x and y: `x sin + y cos`, unit to roundoff and paper y for
/// no turn. The view's sight stays ([`paper_sight`]).
#[must_use]
pub fn turned_up(paper: &Frame, turn: UnitVec2) -> Vec3 {
    paper.dir_to_world(Vec3::new(turn.y, turn.x, 0.0))
}

/// How far a view drawn on `paper` is turned counter-clockwise when `up` points up the sheet, in
/// degrees from -180 to 180: the turn [`turned_up`] takes to `up`. `None` for an `up` straight out
/// of or into the paper, which is no turn of this view.
#[must_use]
pub fn turn_between(up: UnitVec3, paper: &Frame) -> Option<f64> {
    let on_paper = paper.dir_to_local(*up);
    (fmath::hypot(on_paper.x, on_paper.y) > LEAST_IN_PLANE)
        .then(|| fmath::atan2(on_paper.x, on_paper.y).to_degrees())
}

/// Whether two views look the same way, to about 0.08 degrees.
#[must_use]
pub fn same_sight(a: UnitVec3, b: UnitVec3) -> bool {
    a.dot(*b) > 1.0 - SAME_SIGHT
}

/// The longest of `edges`, the first of those as long: the straight outer edges of a flat, never
/// chords of a curve nor the edges of a hole.
///
/// # Errors
///
/// [`AlignError::NotFinite`]; [`AlignError::NoStraightEdge`] where none has a length.
pub fn longest_straight(
    edges: impl IntoIterator<Item = [Point2; 2]>,
) -> Result<[Point2; 2], AlignError> {
    let mut best: Option<([Point2; 2], f64)> = None;
    for edge in edges {
        let [a, b] = edge;
        let length = a.distance(b);
        if !(a.is_finite() && b.is_finite() && length.is_finite()) {
            return Err(AlignError::NotFinite);
        }
        if length > best.map_or(0.0, |(_, longest)| longest) {
            best = Some((edge, length));
        }
    }
    best.map(|(edge, _)| edge).ok_or(AlignError::NoStraightEdge)
}

/// `degrees` as an angle of 0 or more and under 360.
fn within_turn(degrees: f64) -> f64 {
    // A small negative angle's remainder rounds up to the whole turn.
    let r = degrees.rem_euclid(360.0);
    if r >= 360.0 { 0.0 } else { r }
}

/// The turn that lays `edge` of a flat along `axis` of the paper, in degrees, 0 or more and under
/// 360: `rotation`, the turn the flat has on top of its first turn `first_turn`, moved the least
/// way. A line lies along an axis at two turns half a turn apart; where both are as near, the
/// clockwise one.
///
/// # Errors
///
/// [`AlignError::NotFinite`]; [`AlignError::NoDirection`].
pub fn aligned_rotation(
    edge: [Point2; 2],
    axis: Axis2,
    first_turn: f64,
    rotation: f64,
) -> Result<f64, AlignError> {
    let [a, b] = edge;
    let delta = b - a;
    if !(delta.is_finite() && first_turn.is_finite() && rotation.is_finite()) {
        return Err(AlignError::NotFinite);
    }
    if a == b {
        return Err(AlignError::NoDirection);
    }
    let target = match axis {
        Axis2::X => 0.0,
        Axis2::Y => 90.0,
    };
    let now = delta.angle().to_degrees() + within_turn(first_turn) + within_turn(rotation);
    let by = (target - now + 90.0).rem_euclid(180.0) - 90.0;
    Ok(within_turn(within_turn(rotation) + by))
}
