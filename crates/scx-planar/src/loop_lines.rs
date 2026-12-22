// Written for solidcorex. Apache-2.0.
// After SolidCraft at commit 54472e42f5 (`cad-geom` `loop_lines.rs`).
//! A loop's straight runs and the corners where two of them meet ([`Loop::straight_runs`]),
//! and where two parallel lines face each other ([`facing`]): what a flat pattern's own lines
//! and points are named and measured by.
//!
//! | SolidCraft's `cad_geom::loop_lines` | here |
//! |---|---|
//! | `straight_runs(&Loop2, material_inside)` | [`Loop::straight_runs`]: a region's loop has its material on the left, so nothing is told |
//! | pieces meeting within 1e-6, lines under 1e-9 left out | none: a region's loop is closed and has no degenerate segment |
//! | a run's normal taken from its first line | from the run's own two ends |
//! | `same_way`, `parallel`, `foot`, `facing` | [`same_way`], [`parallel`], [`foot`], [`facing`] |
//! | `loop_circle` | [`crate::loop_circle`] |
//! | `circle_marks(centre, radius)` | `Seg2::point` at 0, 0.5 and 1 of `Loop2::circle` |

use scx_num::vector2d::{Point2, UnitVec2};

use crate::{Loop, Segment};

/// The cosine two unit directions are above when they point the same way: within about
/// 4.5e-5 radians of each other (the pin's `SAME_WAY`).
pub const SAME_WAY: f64 = 1.0 - 1e-9;

/// A straight run of a loop: its consecutive lines along one line, as one, in the way the loop
/// runs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StraightRun {
    /// Its two ends.
    pub ends: [Point2; 2],
    /// Its unit normal, pointing away from the material.
    pub away: UnitVec2,
}

/// Where two straight runs of a loop meet at an angle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LoopCorner {
    /// The point they meet at.
    pub at: Point2,
    /// Each run's normal away from the material, the run into the point first.
    pub away: [UnitVec2; 2],
}

/// The straight runs of a loop and the corners between them, each in the loop's order.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct LoopLines {
    /// The runs.
    pub runs: Vec<StraightRun>,
    /// The corners.
    pub corners: Vec<LoopCorner>,
}

impl Loop {
    /// The loop's straight runs and the corners where two of them meet. Lines are one run while
    /// each goes the way the run's first line does ([`SAME_WAY`]), across the loop's start too;
    /// a curve parts two runs, and has no corner with either.
    ///
    /// The loop is a region's, so the material is on its left: a run's normal points out of an
    /// outer loop and into a hole. A region turns a loop given the other way round
    /// ([`crate::Region::outer_reversed`], [`crate::Region::holes_reversed`]), and the runs
    /// follow the loop as the region holds it.
    #[must_use]
    pub fn straight_runs(&self) -> LoopLines {
        // Each run's ends and the way its first line goes; `None` for a curve.
        let mut pieces: Vec<Option<([Point2; 2], UnitVec2)>> = Vec::new();
        for seg in self.segments() {
            let line = match *seg {
                Segment::Line { start, end } => {
                    (end - start).normalized().map(|way| ([start, end], way))
                }
                _ => None,
            };
            match (pieces.last_mut(), line) {
                (Some(Some((ends, run))), Some(([_, end], way))) if same_way(*run, way) => {
                    ends[1] = end;
                }
                _ => pieces.push(line),
            }
        }
        // The last run goes on into the first across the loop's start.
        if let [Some((first, way)), .., Some((last, run))] = pieces.as_mut_slice()
            && same_way(*run, *way)
        {
            first[0] = last[0];
            pieces.pop();
        }
        let runs: Vec<Option<StraightRun>> = pieces
            .into_iter()
            .map(|piece| {
                let ([a, b], way) = piece?;
                let along = (b - a).normalized().unwrap_or(way);
                Some(StraightRun {
                    ends: [a, b],
                    away: -along.perp(),
                })
            })
            .collect();
        let next = runs.iter().cycle().skip(1);
        let corners = runs
            .iter()
            .zip(next)
            .filter_map(|(into, out)| {
                let (into, out) = (into.as_ref()?, out.as_ref()?);
                Some(LoopCorner {
                    at: out.ends[0],
                    away: [into.away, out.away],
                })
            })
            .collect();
        LoopLines {
            runs: runs.into_iter().flatten().collect(),
            corners,
        }
    }
}

/// Whether two directions point the same way ([`SAME_WAY`]).
#[must_use]
pub fn same_way(a: UnitVec2, b: UnitVec2) -> bool {
    a.dot(*b) > SAME_WAY
}

/// Whether the lines through two pairs of points run the same way or opposite ways
/// ([`SAME_WAY`]): `false` where either pair is one point.
#[must_use]
pub fn parallel(a: [Point2; 2], b: [Point2; 2]) -> bool {
    match (way(a), way(b)) {
        (Some(a), Some(b)) => a.dot(*b).abs() > SAME_WAY,
        _ => false,
    }
}

/// The point nearest `p` on the endless line through `line`'s two points: `None` where they
/// are one.
#[must_use]
pub fn foot(p: Point2, line: [Point2; 2]) -> Option<Point2> {
    let along = way(line)?;
    let [from, _] = line;
    Some(from + *along * (p - from).dot(*along))
}

/// Where parallel lines `a` and `b` face each other: a point on `a`, in the middle of the
/// stretch of it that `b` lies square across from, or `a`'s end nearer `b` where there is none;
/// and its foot on `b`'s line. `None` unless they are [`parallel`].
#[must_use]
pub fn facing(a: [Point2; 2], b: [Point2; 2]) -> Option<[Point2; 2]> {
    if !parallel(a, b) {
        return None;
    }
    let along = way(a)?;
    let [from, to] = a;
    let length = (to - from).dot(*along);
    let [s, t] = b.map(|q| (q - from).dot(*along));
    // The stretch's two ends, each held on `a`: one point, its nearer end, where `b` is past it.
    let [low, high] = [s.min(t), s.max(t)].map(|x| x.clamp(0.0, length.max(0.0)));
    let on_a = from + *along * f64::midpoint(low, high);
    Some([on_a, foot(on_a, b)?])
}

fn way([a, b]: [Point2; 2]) -> Option<UnitVec2> {
    (b - a).normalized()
}
