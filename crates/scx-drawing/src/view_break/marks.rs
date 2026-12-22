// Written for solidcorex. Apache-2.0.
//! Where a broken view's break marks go, and the zigzag drawn there.

use scx_num::vector2d::Point2;
use scx_profile::Seg2;

use super::placed::ON_LINE;
use super::{BreakError, BrokenView};

/// How near (paper mm) along a break line two crossings are one.
const SAME_CROSSING: f64 = 1e-9;

/// How high (paper mm) a zigzag's teeth stand, and how many steps it takes.
const TOOTH: f64 = 0.7;
const STEPS: u8 = 12;

impl BrokenView {
    /// Where each break line is marked: from one of its two crossings with the view's kept
    /// outline to the other, two marks for a band, in the bands' order. A crossing is an end of
    /// one of `parts`, the kept strokes' straight pieces, that is on the line and goes on into
    /// the kept side: a stroke along the line encloses nothing there.
    ///
    /// `cut_points` are where a removed part of a stroke met a line ([`CutStroke::cut_points`]
    /// beside [`CutStroke::outline`]): only an end at one of them is then a crossing, so a stroke
    /// that only touches a line, or two pieces that meet on it (a slot's round end drawn as two
    /// arcs), crosses nothing. `None` where they are not known: every end on a line counts.
    ///
    /// # Errors
    ///
    /// [`BreakError::NoCrossing`] for a line with fewer than two crossings;
    /// [`BreakError::ManyCrossings`] for one with more.
    ///
    /// [`CutStroke::cut_points`]: super::CutStroke::cut_points
    /// [`CutStroke::outline`]: super::CutStroke::outline
    pub fn end_marks(
        &self,
        parts: &[[Point2; 2]],
        cut_points: Option<&[Point2]>,
    ) -> Result<Vec<[Point2; 2]>, BreakError> {
        let gaps = self.map.paper_gaps();
        let lines = gaps
            .into_iter()
            .flat_map(|[low, high]| [(low, -1.0), (high, 1.0)]);
        lines
            .map(|(coordinate, kept)| self.mark(coordinate, kept, parts, cut_points))
            .collect()
    }

    /// The mark on the line at `coordinate`, whose kept side is `kept` (1 or -1) along the
    /// normal.
    fn mark(
        &self,
        coordinate: f64,
        kept: f64,
        parts: &[[Point2; 2]],
        cut_points: Option<&[Point2]>,
    ) -> Result<[Point2; 2], BreakError> {
        let normal = self.map.normal();
        let tangent = normal.perp();
        let on_line = |p: Point2| {
            let local = p - self.origin;
            ((local.dot(*normal) - coordinate).abs() <= ON_LINE).then(|| local.dot(*tangent))
        };
        // Where along the line a removed part met it, in order.
        let cuts = cut_points.map(|points| {
            let mut along: Vec<f64> = points.iter().copied().filter_map(on_line).collect();
            along.sort_by(f64::total_cmp);
            along
        });
        // The cut an end is at, so that other ends near it are the same crossing.
        let crossing_at = |along: f64| match &cuts {
            None => Some(along),
            Some(cuts) => {
                let from = cuts.partition_point(|&cut| cut < along - ON_LINE);
                let nearest = cuts.get(from).copied();
                nearest.filter(|&cut| cut <= along + ON_LINE)
            }
        };
        let mut found: Vec<f64> = Vec::with_capacity(2);
        for &[a, b] in parts {
            for (p, other) in [(a, b), (b, a)] {
                let Some(along) = on_line(p) else { continue };
                let (from, to) = (p - self.origin, other - self.origin);
                let round_off = 32.0 * f64::EPSILON * (from.length() + to.length()).max(1.0);
                if kept * (to - from).dot(*normal) <= round_off {
                    continue;
                }
                let Some(along) = crossing_at(along) else {
                    continue;
                };
                if found
                    .iter()
                    .all(|other| (along - other).abs() > SAME_CROSSING)
                {
                    if found.len() == 2 {
                        return Err(BreakError::ManyCrossings);
                    }
                    found.push(along);
                }
            }
        }
        let &[a, b] = found.as_slice() else {
            return Err(BreakError::NoCrossing);
        };
        Ok([a.min(b), a.max(b)].map(|along| self.origin + *normal * coordinate + *tangent * along))
    }
}

/// The zigzag drawn along a break mark: teeth 0.7 paper mm high, lower on a mark under 16.8 mm.
/// Nothing for a mark of no length or not finite.
#[must_use]
pub fn zigzag([a, b]: [Point2; 2]) -> Vec<Seg2> {
    let delta = b - a;
    let length = delta.length();
    if !length.is_finite() || length <= SAME_CROSSING {
        return Vec::new();
    }
    let height = TOOTH.min(length / 24.0);
    let up = delta.perp() / length * height;
    let point = |i: u8| {
        let at = a + delta * (f64::from(i) / f64::from(STEPS));
        match i {
            0 => a,
            STEPS => b,
            _ if i.is_multiple_of(2) => at - up,
            _ => at + up,
        }
    };
    (0..STEPS)
        .map(|i| Seg2::Line {
            a: point(i),
            b: point(i + 1),
        })
        .collect()
}
