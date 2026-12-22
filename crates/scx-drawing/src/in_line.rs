// Written for solidcorex. Apache-2.0.
// After SolidCraft at commit 54472e42f5 (`cad-geom` `in_line.rs`).
//! Straight strokes in line with a ray on a drawing's paper: what an extension line or a leader
//! from a point would be drawn over (ASME Y14.5: an extension line is never drawn over an
//! object line). An ordinate leader goes on past them, and a linear dimension's extension line
//! starts past the outer end of the edge it would run along.
//!
//! | SolidCraft's `cad_geom::in_line` | here |
//! |---|---|
//! | `along_line(p, u, seg) -> Option<(f64, f64)>` | [`along_line`] |
//! | `in_line_reach`, at most 64 passes over the lines, a longer chain cut short | [`in_line_reach`]: one pass, the strokes in line then sorted, a chain of any length |

use scx_num::vector2d::{Point2, UnitVec2};
use scx_profile::Seg2;

/// How near the line of a ray a straight stroke's ends lie when it runs along that line, and
/// how near two strokes' ends lie when they are one line, in paper millimetres: drawn over it.
pub const ALONG_MM: f64 = 0.01;

/// The sine of the angle a stroke may turn from a ray and still run along it.
const PARALLEL: f64 = 1e-9;

/// Where `seg` lies along the line through `p` along `u`: its two ends' distances from `p`, in
/// its own order, when it is straight, runs along `u` either way and both its ends lie within
/// [`ALONG_MM`] of that line. `None` otherwise: a curve, a stroke off the line or across it, or
/// one with no length.
#[must_use]
pub fn along_line(p: Point2, u: UnitVec2, seg: &Seg2) -> Option<[f64; 2]> {
    let Seg2::Line { a, b } = *seg else {
        return None;
    };
    let side = u.perp();
    // The ends first: most strokes of a view lie off the line, and this costs no square root.
    let near = |q: Point2| side.dot(q - p).abs() <= ALONG_MM;
    if !(near(a) && near(b)) {
        return None;
    }
    let way = (b - a).normalized()?;
    (way.cross(*u).abs() <= PARALLEL).then(|| [a, b].map(|q| u.dot(q - p)))
}

/// The span of the line through `p` along `u` that the straight strokes of `strokes` lying
/// along it ([`along_line`]) cover from `p`: those that hold `p`, and those that meet them end
/// to end, each within [`ALONG_MM`], chained on both ways, so an edge drawn in pieces counts as
/// one. Its two ends, on that line, the one behind `p` first. `None` where no stroke holds `p`.
#[must_use]
pub fn in_line_reach<'a>(
    p: Point2,
    u: UnitVec2,
    strokes: impl IntoIterator<Item = &'a Seg2>,
) -> Option<[Point2; 2]> {
    let mut spans: Vec<[f64; 2]> = strokes
        .into_iter()
        .filter_map(|seg| along_line(p, u, seg))
        .map(|[s, t]| [s.min(t), s.max(t)])
        .collect();
    if spans.is_empty() {
        return None;
    }
    // `p` itself is the span [0, 0]: the run of touching spans it joins is the one asked for.
    spans.push([0.0, 0.0]);
    spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut run = [f64::NEG_INFINITY; 2];
    for [from, to] in spans {
        if from <= run[1] + ALONG_MM {
            run[1] = run[1].max(to);
        } else if run[1] >= 0.0 {
            break;
        } else {
            run = [from, to];
        }
    }
    (run != [0.0, 0.0]).then(|| run.map(|t| p + *u * t))
}
