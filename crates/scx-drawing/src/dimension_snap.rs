// Written for solidcorex. Apache-2.0.
//! Where a dimension's text snaps while it is dragged on a drawing's paper (PF5075, research 107
//! slice S9; SolidCraft's `cad_geom::dimension_snap`), in paper mm. Its line snaps across: to an
//! offset from the part, to whole spacings beyond each parallel dimension beside it, and to
//! fractions of the gap between two of them. Its text snaps along: to the middle between its
//! extension lines.
//!
//! The snaps are worked out once, when a drag starts ([`snaps`]); each frame only takes the
//! nearest within a zone ([`Snaps::snapped`]). They are for the text's centre, the point the drag
//! moves, so the line is where a snap says once the text is there.
//!
//! | SolidCraft (`cad_geom::dimension_snap`) | here |
//! |---|---|
//! | `snaps`, `across_snaps`, `extension_moved`, `line_moved_by` | the same names |
//! | `snapped`, `side` of a direction, lists and a reach | [`Snaps`]'s methods |
//! | a side as 1 or -1 | [`Side`] |
//! | `snaps_counted`, `Work` | none: each list is read once, in one loop |

use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_profile::Seg2;

use crate::chords::chords;

/// The sine of the most two lines may turn from each other and still be parallel.
const PARALLEL: f64 = 1e-6;

/// The most dimensions beside the dragged one that give snaps, the nearest first: enough for any
/// stack a sheet draws, and a bound on a sheet crowded with them.
pub const MAX_NEIGHBOURS: usize = 32;

/// The whole spacings a dimension beside gives, on each side of it.
pub const STEPS: u8 = 3;

/// The fractions of the gap between two dimensions beside that snap, as numerator and
/// denominator.
pub const FRACTIONS: [(u8, u8); 5] = [(1, 2), (1, 3), (2, 3), (1, 4), (3, 4)];

/// Two snaps nearer than this are one.
const SAME: f64 = 1e-6;

/// How far the chords that follow a curved outline may be inside it: the part offset may be that
/// much nearer the part, far below what anyone sees.
const OUTLINE_CHORD: f64 = 0.01;

/// What a snap is. Of two at one place, the lesser is kept.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum SnapKind {
    /// The part offset, from the outermost point on the dimension's side.
    PartOffset,
    /// Whole spacings from a parallel dimension beside it.
    Spacing {
        /// How many.
        steps: u8,
    },
    /// A fraction of the gap between two parallel dimensions beside it.
    Fraction {
        /// The fraction's numerator.
        num: u8,
        /// Its denominator.
        den: u8,
    },
    /// The middle between its extension lines, along its line.
    Centre,
}

/// A place the text's centre snaps to.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Snap {
    /// How far across or along the dimension's line it is from the paper's origin.
    pub at: f64,
    /// Why it is there.
    pub kind: SnapKind,
}

/// A side of a line along a direction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// The side [`UnitVec2::perp`] points to.
    Left,
    /// The other.
    Right,
}

impl Side {
    const fn sign(self) -> f64 {
        match self {
            Self::Left => 1.0,
            Self::Right => -1.0,
        }
    }

    /// Whether `a` is farther out on this side than `b`, both across the line.
    fn is_past(self, a: f64, b: f64) -> bool {
        self.sign() * a > self.sign() * b
    }
}

/// A dragged dimension's snaps.
#[derive(Debug, Clone, PartialEq)]
pub struct Snaps {
    /// The direction of its line.
    pub unit: UnitVec2,
    /// The places across its line (along `unit.perp()`), in order.
    pub across: Vec<Snap>,
    /// The places along its line.
    pub along: Vec<Snap>,
    /// How far across its line the outermost point it measures on its line's side is. `None`
    /// with no extension lines.
    pub reach: Option<f64>,
}

/// Where a point goes ([`Snaps::snapped`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Snapped {
    /// The point's place.
    pub at: Point2,
    /// The snap it took across the line.
    pub across: Option<Snap>,
    /// The snap it took along it.
    pub along: Option<Snap>,
}

/// What a dimension draws, for [`snaps`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Drawn<'a> {
    /// Its dimension line's two ends.
    pub line: [Point2; 2],
    /// Its extension lines, each from its end by the part to its end past the line.
    pub extensions: &'a [[Point2; 2]],
    /// The part's visible outline as its view draws it, empty where that is not known: the part
    /// offset stands clear of it.
    pub outline: &'a [Seg2],
    /// Its text's centre.
    pub text: Point2,
}

/// The distances that set the snaps. One not finite and above 0 gives none of its snaps.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Distances {
    /// From the part to the nearest dimension line.
    pub part_offset: f64,
    /// Between parallel dimension lines.
    pub spacing: f64,
    /// From what is measured to where its extension line starts.
    pub gap: f64,
}

/// The snaps of `dragged` beside the dimension lines `others` (each its two ends), `None` for a
/// line of no direction or a number of `dragged`'s lines or text that is not finite.
///
/// - Across: the part offset beyond the outermost point on the line's side within its span, what
///   it measures (an extension line's start less the gap) or the outline there, where it has
///   extension lines; [`STEPS`] spacings either side of each parallel line of `others` whose
///   span along it overlaps its own; and [`FRACTIONS`] of the gap between each two of those
///   next to each other.
/// - Along: the middle between its extension lines, or of its line where it has none.
#[must_use]
pub fn snaps(dragged: Drawn<'_>, others: &[[Point2; 2]], distances: Distances) -> Option<Snaps> {
    let [a, b] = dragged.line;
    let unit = (b - a).normalized()?;
    let along = |p: Point2| p.to_vec().dot(*unit);
    let across = |p: Point2| p.to_vec().dot(*unit.perp());
    let own = across(a);
    let lift = across(dragged.text) - own;
    let lines = if dragged.extensions.is_empty() {
        core::slice::from_ref(&dragged.line)
    } else {
        dragged.extensions
    };
    if !(lift.is_finite() && lines.iter().flatten().all(|p| p.is_finite())) {
        return None;
    }
    let span = lines
        .iter()
        .flatten()
        .map(|&p| along(p))
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
            [lo.min(x), hi.max(x)]
        });
    let [lo, hi] = span;
    // What is measured is a gap before each extension line's start; the outermost on the line's
    // side is the nearest to the line. An extension line's start is its end by the part, though a
    // short one's end past the line may be the farther from it.
    let feet = dragged.extensions.iter().map(|&[start, _]| across(start));
    let reach = feet
        .map(|foot| foot - (own - foot).signum() * distances.gap)
        .filter(|foot| foot.is_finite())
        .min_by(|x, y| (x - own).abs().total_cmp(&(y - own).abs()));
    let side = side_of(own, reach);
    let clear = reach.map(|measured| {
        let outline = outline_reach(dragged.outline, unit, span, side);
        outline
            .filter(|&o| side.is_past(o, measured))
            .unwrap_or(measured)
    });
    let beside: Vec<f64> = others
        .iter()
        .filter_map(|&[p, q]| {
            let theirs = (q - p).normalized()?;
            let (from, to) = (along(p).min(along(q)), along(p).max(along(q)));
            let overlaps = from < hi && to > lo;
            (unit.cross(*theirs).abs() <= PARALLEL && overlaps).then(|| across(p))
        })
        .collect();
    let mut across = across_snaps(clear, side, own, &beside, distances);
    for snap in &mut across {
        snap.at += lift;
    }
    Some(Snaps {
        unit,
        across,
        along: vec![Snap {
            at: f64::midpoint(lo, hi),
            kind: SnapKind::Centre,
        }],
        reach,
    })
}

/// The places across a dimension's line that the line (not its text) snaps to, in order, as
/// [`snaps`] lists them: `reach` is the outermost point on `side`, `own` where the line is now, and
/// `beside` where each parallel line beside it is. One to a place, the least [`SnapKind`] there,
/// and none where a line beside already is.
#[must_use]
pub fn across_snaps(
    reach: Option<f64>,
    side: Side,
    own: f64,
    beside: &[f64],
    distances: Distances,
) -> Vec<Snap> {
    let usable = |d: f64| d.is_finite() && d > 0.0;
    let mut found = Vec::new();
    if let Some(reach) = reach
        && usable(distances.part_offset)
    {
        found.push(Snap {
            at: reach + side.sign() * distances.part_offset,
            kind: SnapKind::PartOffset,
        });
    }
    let mut taken: Vec<f64> = beside.iter().copied().filter(|x| x.is_finite()).collect();
    let mut near = taken.clone();
    near.sort_by(|x, y| (x - own).abs().total_cmp(&(y - own).abs()));
    near.truncate(MAX_NEIGHBOURS);
    if usable(distances.spacing) {
        for &line in &near {
            for steps in 1..=STEPS {
                let by = f64::from(steps) * distances.spacing;
                let kind = SnapKind::Spacing { steps };
                found.extend([line - by, line + by].map(|at| Snap { at, kind }));
            }
        }
    }
    near.sort_by(f64::total_cmp);
    near.dedup_by(|x, y| (*x - *y).abs() <= SAME);
    for (&low, &high) in near.iter().zip(near.iter().skip(1)) {
        found.extend(FRACTIONS.map(|(num, den)| Snap {
            at: low + (high - low) * f64::from(num) / f64::from(den),
            kind: SnapKind::Fraction { num, den },
        }));
    }
    // Any line beside, not only the nearest ones the snaps are from.
    taken.sort_by(f64::total_cmp);
    let stands_at = |at: f64| {
        let next = taken.partition_point(|&line| line < at - SAME);
        taken.get(next).is_some_and(|&line| line <= at + SAME)
    };
    found.retain(|s| s.at.is_finite() && !stands_at(s.at));
    found.sort_by(|x, y| x.at.total_cmp(&y.at));
    let mut kept: Vec<Snap> = Vec::with_capacity(found.len());
    for snap in found {
        match kept.last_mut() {
            Some(last) if snap.at - last.at <= SAME => {
                if snap.kind < last.kind {
                    *last = snap;
                }
            }
            _ => kept.push(snap),
        }
    }
    kept
}

/// How far across a line along `unit` the pieces of `outline` reach on `side`, within `span` along
/// it; `None` where none is within it. A piece that is not a curve is passed over.
fn outline_reach(outline: &[Seg2], unit: UnitVec2, span: [f64; 2], side: Side) -> Option<f64> {
    let [lo, hi] = span;
    let mut best: Option<f64> = None;
    for points in outline.iter().filter_map(|seg| chords(seg, OUTLINE_CHORD)) {
        for (&p, &q) in points.iter().zip(points.iter().skip(1)) {
            if !(p.is_finite() && q.is_finite()) {
                continue;
            }
            let (u, v) = (p.to_vec().dot(*unit), q.to_vec().dot(*unit));
            // The part of the chord within the span.
            let (from, to) = if u == v {
                (0.0, if (lo..=hi).contains(&u) { 1.0 } else { -1.0 })
            } else {
                let (x, y) = ((lo - u) / (v - u), (hi - u) / (v - u));
                (x.min(y).max(0.0), x.max(y).min(1.0))
            };
            if from > to {
                continue;
            }
            for t in [from, to] {
                let x = (p + (q - p) * t).to_vec().dot(*unit.perp());
                if best.is_none_or(|b| side.is_past(x, b)) {
                    best = Some(x);
                }
            }
        }
    }
    best
}

/// The side of `reach` that a point `across` a line is on; on it, or with none, the left.
fn side_of(across: f64, reach: Option<f64>) -> Side {
    match reach {
        Some(reach) if across < reach => Side::Right,
        _ => Side::Left,
    }
}

impl Snaps {
    /// The side of what the dimension measures that `p` is on. The line snaps on its own side
    /// only, so one moved to the other asks for its snaps again.
    #[must_use]
    pub fn side(&self, p: Point2) -> Side {
        side_of(p.to_vec().dot(*self.unit.perp()), self.reach)
    }

    /// `p` moved onto the nearest snap within `zone` across the line, and onto the nearest within
    /// `zone` along it, each on its own. A `zone` not finite and above 0 snaps nothing.
    #[must_use]
    pub fn snapped(&self, p: Point2, zone: f64) -> Snapped {
        let normal = self.unit.perp();
        let (x, y) = (p.to_vec().dot(*self.unit), p.to_vec().dot(*normal));
        let near = |snaps: &[Snap], at: f64| {
            snaps
                .iter()
                .filter(|s| zone.is_finite() && zone > 0.0 && (s.at - at).abs() <= zone)
                .min_by(|s, t| (s.at - at).abs().total_cmp(&(t.at - at).abs()))
                .copied()
        };
        let (across, along) = (near(&self.across, y), near(&self.along, x));
        let by = |snap: Option<Snap>, from: f64| snap.map_or(0.0, |s| s.at - from);
        Snapped {
            at: p + *normal * by(across, y) + *self.unit * by(along, x),
            across,
            along,
        }
    }
}

/// How far a dimension's line along `unit` moves when its text moves by `by`: the part of it
/// across the line. The rest slides the text along the line.
#[must_use]
pub fn line_moved_by(unit: UnitVec2, by: Vec2) -> Vec2 {
    *unit.perp() * by.dot(*unit.perp())
}

/// An extension line once its dimension line has moved by `shift`: its end past the line, its
/// second, goes with the line; its end by the part stays.
#[must_use]
pub fn extension_moved([by_part, at_line]: [Point2; 2], shift: Vec2) -> [Point2; 2] {
    [by_part, at_line + shift]
}
