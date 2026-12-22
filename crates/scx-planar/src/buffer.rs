// Written for solidcorex. Apache-2.0.
// After SolidCraft at commit 54472e42f5 (`cad-geom` `buffer.rs`).
//! [`buffer`]: every point within a radius of a line or an arc, as regions whose union it is
//! (a drawn track of a width, a slot along a path).
//!
//! | SolidCraft's `cad_geom::buffer` | here |
//! |---|---|
//! | `segment(&Seg2, radius) -> Result<Vec<Region2>, Refused>` | [`buffer`], refused by a [`BufferError`] |
//! | `rounded_rectangle`, `faceted_loop` | [`Loop2::rounded_rectangle`], [`Loop2::faceted`] |
//! | `rounded_rectangle_relative(w, h, ratio)` | `Loop2::rounded_rectangle(w, h, ratio * w.min(h))` |

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath::sin_cos;
use scx_num::vector2d::Point2;
use scx_profile::{Loop2, Region2, Seg2};

/// How far past a whole turn an arc's sweep may end, or short of one and still be one: a
/// turn worked out as a difference of angles (the pin's constant).
const TURN: f64 = 1e-12;

/// Why [`buffer`] gives no regions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BufferError {
    /// The radius is not finite and above 0.
    Radius,
    /// The segment is malformed: a number that is not finite, an arc whose radius is not above
    /// 0 or that sweeps more than a turn, or one too large to measure.
    Malformed,
    /// A curve that is neither a line nor an arc: its edge at a distance is no line or arc.
    NotLineOrArc,
}

impl BufferError {
    /// How the failure is classified.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Radius | Self::Malformed => ErrorKind::Refused,
            Self::NotLineOrArc => ErrorKind::Unsupported,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Radius => "buffer_radius",
            Self::Malformed => "buffer_malformed",
            Self::NotLineOrArc => "buffer_not_line_or_arc",
        }
    }
}

impl fmt::Display for BufferError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Radius => "the radius is not finite and above 0",
            Self::Malformed => "the segment is not a finite line or an arc of at most a turn",
            Self::NotLineOrArc => "the curve is neither a line nor an arc",
        })
    }
}

impl core::error::Error for BufferError {}

/// The points within `radius` of `seg`, its ends rounded, as loose regions whose union they
/// are: exact lines and arcs. The regions overlap; a planar boolean joins them.
///
/// A line gives one stadium (a disc where it has no length). An arc gives its band between the
/// circles `radius` either side of it, reaching to its centre where `radius` is the larger,
/// and a disc at each end; a whole turn gives the ring, or the disc, alone.
///
/// # Errors
/// [`BufferError`].
pub fn buffer(seg: &Seg2, radius: f64) -> Result<Vec<Region2>, BufferError> {
    if !(radius.is_finite() && radius > 0.0) {
        return Err(BufferError::Radius);
    }
    match *seg {
        Seg2::Line { a, b } => {
            let along = b - a;
            let length = along.length();
            if !(a.is_finite() && length.is_finite()) {
                return Err(BufferError::Malformed);
            }
            if length == 0.0 {
                return Ok(vec![disc(a, radius)]);
            }
            let angle = along.angle();
            let (right, left) = (angle - FRAC_PI_2, angle + FRAC_PI_2);
            let round = |centre, start| Seg2::Arc {
                centre,
                radius,
                start,
                sweep: PI,
            };
            Ok(vec![filled(vec![
                Seg2::Line {
                    a: on(a, radius, right),
                    b: on(b, radius, right),
                },
                round(b, right),
                Seg2::Line {
                    a: on(b, radius, left),
                    b: on(a, radius, left),
                },
                round(a, left),
            ])])
        }
        Seg2::Arc {
            centre,
            radius: middle,
            start,
            sweep,
        } => {
            let finite = centre.is_finite() && start.is_finite() && (middle + radius).is_finite();
            if !(finite && middle > 0.0 && sweep.abs() <= TAU + TURN) {
                return Err(BufferError::Malformed);
            }
            // Counter-clockwise, whichever way it runs.
            let start = if sweep < 0.0 { start + sweep } else { start };
            Ok(arc_buffer(centre, middle, [start, sweep.abs()], radius))
        }
        Seg2::Cubic { .. } | Seg2::Conic { .. } | Seg2::Bezier(_) => Err(BufferError::NotLineOrArc),
    }
}

/// [`buffer`] of the counter-clockwise arc of radius `middle`.
fn arc_buffer(centre: Point2, middle: f64, [start, sweep]: [f64; 2], radius: f64) -> Vec<Region2> {
    let (outer, inner) = (middle + radius, middle - radius);
    if sweep >= TAU - TURN {
        let hole = (inner > 0.0).then(|| Loop2::circle(centre, inner).reversed());
        let holes = hole.into_iter().collect();
        return vec![Region2::new(Loop2::circle(centre, outer), holes)];
    }
    if sweep == 0.0 {
        return vec![disc(on(centre, middle, start), radius)];
    }
    let end = start + sweep;
    let arc = |radius, start, sweep| Seg2::Arc {
        centre,
        radius,
        start,
        sweep,
    };
    let (out_start, out_end) = (on(centre, outer, start), on(centre, outer, end));
    let mut segs = vec![arc(outer, start, sweep)];
    if inner > 0.0 {
        let (in_start, in_end) = (on(centre, inner, start), on(centre, inner, end));
        segs.extend([
            Seg2::Line {
                a: out_end,
                b: in_end,
            },
            arc(inner, end, -sweep),
            Seg2::Line {
                a: in_start,
                b: out_start,
            },
        ]);
    } else {
        segs.extend([
            Seg2::Line {
                a: out_end,
                b: centre,
            },
            Seg2::Line {
                a: centre,
                b: out_start,
            },
        ]);
    }
    vec![
        filled(segs),
        disc(on(centre, middle, start), radius),
        disc(on(centre, middle, end), radius),
    ]
}

const fn filled(segs: Vec<Seg2>) -> Region2 {
    Region2::new(Loop2 { segs }, Vec::new())
}

fn disc(centre: Point2, radius: f64) -> Region2 {
    Region2::new(Loop2::circle(centre, radius), Vec::new())
}

/// The point of the circle at `angle`, as a loose arc's ends are worked out.
fn on(centre: Point2, radius: f64, angle: f64) -> Point2 {
    let (s, c) = sin_cos(angle);
    Point2::new(centre.x + radius * c, centre.y + radius * s)
}
