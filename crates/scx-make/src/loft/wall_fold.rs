// Written for solidcorex. Apache-2.0.
//! Whether a loft's flat wall folds over itself, read from the curves of its sides (PF6572).
//!
//! - **The area** the sides run round ([`twice_area`]) is enclosed: every term, straight or
//!   curved, and their sum count their roundings. A rational side is read roughly first and to
//!   the last digit only where that leaves the sign open.
//! - **Clear.** Two sides whose control points stand apart do not cross ([`apart`]), which settles
//!   most walls. Else [`Curve::meetings`] gives every place where one side comes within the zone of
//!   another. Where it proves them to be all, and each is a corner the two sides share, no side
//!   crosses another by more than the zone.
//! - **Folded.** Anywhere else a fold is looked for, and proved by the winding number: a wall that
//!   does not fold covers each point of its plane once or not at all, so a disc wider than the
//!   zone, clear of the sides, that they go round any other number of times (its area counted
//!   positive) is covered the wrong way round or twice. Two sides that cross always leave such a
//!   place beside the crossing: of the four sectors there, one is right of both and one left of
//!   both, and their winding numbers differ by two. Where the disc was looked for decides nothing
//!   but whether it is found.
//! - **Unread.** Neither: the sides touch, or pass each other by no more than about the zone, or
//!   run together, or the search is not proved. The caller owes for it.
//!
//! Not read: a side that crosses itself and comes near no other.

use scx_curve::{Curve, CurveError, Meeting};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{atan2, powi};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::bezier::bezier_spans;

use super::error::{LoftDefect, LoftError};
use super::grid::one_point;

/// The points of a stretch between two meetings, evenly spaced, at which a fold is looked for.
const EVEN: u32 = 16;
/// The halvings toward each end of a stretch, past the even points, at which one is looked for.
const TOWARD: core::ops::RangeInclusive<i32> = 5..=20;
/// The steps to the farthest point of a side between two of those points: each leaves 0.62 of it.
const FARTHEST: usize = 30;
/// The most pieces a side is cut into to read how far it turns round a point.
const PIECES: usize = 4096;

/// What the queries on a loft's walls run under, and what their answers owe.
pub(super) struct Asked<'a> {
    pub(super) budget: &'a mut Budget,
    pub(super) stop: &'a Stop,
    /// Each kind once.
    pub(super) owed: Vec<Owed>,
}

impl Asked<'_> {
    pub(super) fn owe(&mut self, owed: Owed) {
        if !self.owed.contains(&owed) {
            self.owed.push(owed);
        }
    }
}

/// A side of a wall as the skin's iso-curve over its whole range, and whether the loop round
/// the wall runs against it.
pub(super) struct Side {
    pub(super) curve: Curve,
    pub(super) over: Extent1d,
    pub(super) against: bool,
}

/// What is known of a flat wall's fold (module docs).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Fold {
    /// Proved: its sides meet at the corners they share only.
    Clear,
    /// Proved: it covers a disc wider than the zone the wrong way round, or twice.
    Folded,
    /// Neither.
    Unread,
}

/// Twice the area the sides run round, seen along `normal`: a straight side's part is its
/// control points' own, a curved side's the integral along the curve ([`Curve::area_part`]), whose
/// control polygon bounds another area and can cancel where the curve does not. `None` where a
/// part is not bounded. `curves` may be empty where every side is straight. `rest` is how far a
/// rational side's part is taken ([`Curve::area_part_to`]).
pub(super) fn twice_area(
    sides: &[Vec<Point3>; 4],
    straight: [bool; 4],
    curves: &[Side],
    about: Point3,
    normal: Vec3,
    rest: f64,
) -> Option<Ivl> {
    let (mut twice, mut rounding, mut size, mut terms) = (0.0, 0.0, 0.0, 0_usize);
    for (k, (points, straight)) in sides.iter().zip(straight).enumerate() {
        if straight {
            for (&p, &q) in points.iter().zip(points.iter().skip(1)) {
                let (p, q) = (p - about, q - about);
                twice += p.cross(q).dot(normal);
                size += p.length() * q.length();
                terms += 1;
            }
            continue;
        }
        let side = curves.get(k)?;
        let part = side.curve.area_part_to(about, side.over, rest)?;
        let along = part.twice_area.dot(normal);
        twice += if side.against { -along } else { along };
        rounding += part.rounding;
        size += part.twice_area.length();
        terms += 1;
    }
    // Each term is a cross product of two differences, or a part, and its product with the
    // normal, no more than twelve roundings of its size (twice: the products of a cross stand
    // against each other); the sum takes one more a term. All of it over the normal's length.
    let off = (rounding + 2.0 * gamma(terms.saturating_add(16)) * (size + rounding))
        * normal.length()
        * (1.0 + gamma(8));
    let area = Ivl::checked(twice - off, twice + off);
    (area.lo.is_finite() && area.hi.is_finite()).then_some(area)
}

/// Whether two sides are shown not to cross by their control points alone, whose hulls hold
/// them: opposite sides with more than the zone between their hulls across some line, or
/// neighbours whose hulls part from their corner on either side of a line through it, by more
/// than the zone over their length. It is [`sides_cross`]' first look, and says nothing where it
/// is `false`.
fn apart([a, b]: [&[Point3]; 2], neighbours: bool, frame: &Frame, zone: f64) -> bool {
    let dots = |side: &[Point3], about: Point3, d: Vec3| {
        side.iter()
            .map(|&p| (p - about).dot(d))
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], x| {
                [lo.min(x), hi.max(x)]
            })
    };
    let (Some(&a0), Some(&a1), Some(&b0), Some(&b1)) = (a.first(), a.last(), b.first(), b.last())
    else {
        return false;
    };
    if !neighbours {
        return [a1 - a0, b1 - b0]
            .into_iter()
            .filter_map(|chord| frame.z().as_vec().cross(chord).normalized())
            .any(|d| {
                let ([a_lo, a_hi], [b_lo, b_hi]) =
                    (dots(a, a0, d.as_vec()), dots(b, a0, d.as_vec()));
                a_lo - b_hi > zone || b_lo - a_hi > zone
            });
    }
    // the loop runs from one into the other, whichever comes first
    let corner = if a1.distance(b0) <= b1.distance(a0) {
        a1
    } else {
        a0
    };
    // the control points past the corner: the net's own corner is in both sides to the bit
    let ways = |side: &[Point3]| -> Vec<Vec3> {
        side.iter()
            .filter_map(|&p| (p - corner).normalized().map(UnitVec3::as_vec))
            .collect()
    };
    let (ways_a, ways_b) = (ways(a), ways(b));
    let nearest = ways_a
        .iter()
        .flat_map(|&p| ways_b.iter().map(move |&q| (p.dot(q), p - q)))
        .max_by(|x, y| x.0.total_cmp(&y.0));
    let Some(d) = nearest.and_then(|(_, d)| d.normalized()) else {
        return false;
    };
    let longest = a
        .iter()
        .chain(b)
        .map(|p| p.distance(corner))
        .fold(0.0, f64::max);
    let least = zone / longest;
    ways_a.iter().all(|w| w.dot(d.as_vec()) > least)
        && ways_b.iter().all(|w| w.dot(d.as_vec()) < -least)
}

/// Whether the sides of a flat wall cross (module docs), in the plane of `frame`, about whose `z`
/// the area they run round is positive. A side that is one point crosses nothing. Two straight
/// sides next to each other meet at their corner only, and two opposite ones beside a curved side
/// are asked like the rest.
pub(super) fn sides_cross(
    sides: &[Vec<Point3>; 4],
    curves: &[Side],
    straight: [bool; 4],
    frame: &Frame,
    zone: f64,
    asked: &mut Asked<'_>,
) -> Result<Fold, LoftError> {
    let real: Vec<_> = sides
        .iter()
        .zip(curves)
        .zip(straight)
        .enumerate()
        .filter(|(_, ((points, _), _))| !one_point(points, zone))
        .map(|(i, ((points, side), straight))| (i, points, side, straight))
        .collect();
    let mut fold = Fold::Clear;
    let mut ring = None;
    for (k, &(i, a_points, a, a_straight)) in real.iter().enumerate() {
        for &(j, b_points, b, b_straight) in real.iter().skip(k + 1) {
            if a_straight && b_straight && j - i != 2 {
                continue;
            }
            if apart([a_points, b_points], j - i != 2, frame, zone) {
                continue;
            }
            // perf: a pair not shown apart costs a proved search, and 1e7 instructions a wall where
            // the sides touch or cross, against 1.6e5 for the whole loft unasked
            let met = a
                .curve
                .meetings(a.over, &b.curve, b.over, zone, asked.budget, asked.stop)
                .map_err(failed)?;
            let at_end = |s: &Side, t: f64| t <= s.over.min() || t >= s.over.max();
            let corners = met.meets.iter().all(|m| match *m {
                Meeting::Point { t: [t, s], .. } => at_end(a, t) && at_end(b, s),
                Meeting::Overlap { .. } => false,
            });
            if met.proved && met.owed.is_none() && corners {
                continue;
            }
            fold = Fold::Unread;
            if let Some(owed) = met.owed {
                asked.owe(owed);
            }
            if ring.is_none() {
                ring = Ring::new(curves, frame);
            }
            // (no ring: a side that is not cut into Bezier pieces, so nothing is proved)
            if let Some(ring) = &ring
                && ring.folded_between([a, b], &met.meets, zone, asked)?
            {
                return Ok(Fold::Folded);
            }
        }
    }
    Ok(fold)
}

/// A curve query failing: the budget, the stop, or our defect.
fn failed(e: CurveError) -> LoftError {
    match e {
        CurveError::Exhausted(x) => LoftError::Exhausted(x),
        CurveError::Stopped => LoftError::Stopped(Stopped),
        other => LoftError::Defect(LoftDefect::Inversion(other)),
    }
}

/// A Bezier piece in the wall's plane: each control point times its weight, and the weight.
type Piece = Vec<(Vec2, f64)>;

/// The loop round a wall in its plane.
struct Ring {
    origin: Point3,
    axes: [Vec3; 2],
    /// Each side's pieces, and whether the loop runs against them.
    sides: Vec<(Vec<Piece>, bool)>,
}

impl Ring {
    fn new(curves: &[Side], frame: &Frame) -> Option<Self> {
        let (origin, axes) = (frame.origin(), [frame.x().as_vec(), frame.y().as_vec()]);
        let sides = curves
            .iter()
            .map(|side| {
                let Curve::Nurbs(n) = &side.curve else {
                    return None;
                };
                let pieces = bezier_spans(n)?
                    .into_iter()
                    .map(|piece| {
                        piece
                            .into_iter()
                            .map(|(p, w)| {
                                let from = Vec3::from(p) - (origin - Point3::ORIGIN) * w;
                                (w > 0.0).then(|| (flat(from, axes), w))
                            })
                            .collect()
                    })
                    .collect::<Option<Vec<Piece>>>()?;
                Some((pieces, side.against))
            })
            .collect::<Option<Vec<_>>>()?;
        Some(Self {
            origin,
            axes,
            sides,
        })
    }

    /// How many times the loop goes round `p`, where every side is proved to stay farther than
    /// `clear` from it; `None` where that is not proved. The rounding of the pieces and of their
    /// angles is far under `clear`, so it moves no side across `p`.
    fn winding(&self, p: Vec2, clear: f64) -> Option<i32> {
        let mut turned = 0.0;
        for (pieces, against) in &self.sides {
            let mut left = PIECES;
            for piece in pieces {
                let piece: Piece = piece.iter().map(|&(q, w)| (q - p * w, w)).collect();
                let turn = turn(piece, clear, &mut left)?;
                turned += if *against { -turn } else { turn };
            }
        }
        let rounds = turned / core::f64::consts::TAU;
        let whole = rounds.round();
        // the sides close up at the corners to rounding
        ((rounds - whole).abs() < 1.0e-6 && whole.abs() < 1.0e6).then_some(whole as i32)
    }

    /// Whether a fold is proved beside `a`, where it comes near `b` (`meets`): in each stretch
    /// between the meetings, and along each they share, at points spread over it and at those
    /// where it is farthest from `b`.
    fn folded_between(
        &self,
        pair: [&Side; 2],
        meets: &[Meeting],
        zone: f64,
        asked: &mut Asked<'_>,
    ) -> Result<bool, LoftError> {
        let over = pair[0].over;
        let mut ends = vec![over.min(), over.max()];
        for m in meets {
            match m {
                Meeting::Point { t, .. } => ends.push(t[0]),
                Meeting::Overlap { over, .. } => ends.extend([over[0].min(), over[0].max()]),
            }
        }
        ends.sort_by(f64::total_cmp);
        for (&lo, &hi) in ends.iter().zip(ends.iter().skip(1)) {
            let long = hi - lo;
            let mut at: Vec<f64> = (1..=EVEN)
                .map(|i| lo + long * f64::from(i) / f64::from(EVEN + 1))
                .chain(TOWARD.flat_map(|k| {
                    let d = long * powi(0.5, k);
                    [lo + d, hi - d]
                }))
                .filter(|&t| t > lo && t < hi)
                .collect();
            at.sort_by(f64::total_cmp);
            let mut off = Vec::with_capacity(at.len());
            for &t in &at {
                let gap = self.gap(pair, t, asked)?;
                if self.folded_beside(gap, zone) {
                    return Ok(true);
                }
                off.push((t, gap[1].length()));
            }
            for three in off.windows(3) {
                if let &[(before, x), (_, y), (after, z)] = three
                    && y >= x
                    && y >= z
                    && self.folded_at_farthest(pair, [before, after], zone, asked)?
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The first side's point at `t` in the plane, and the way there from the nearest point of
    /// the second.
    fn gap(
        &self,
        [a, b]: [&Side; 2],
        t: f64,
        asked: &mut Asked<'_>,
    ) -> Result<[Vec2; 2], LoftError> {
        let p = a.curve.point(t);
        let foot = *b
            .curve
            .invert_within(p, None, asked.budget, asked.stop)
            .map_err(failed)?
            .foot();
        let off = p - b.curve.point(foot.at);
        Ok([flat(p - self.origin, self.axes), flat(off, self.axes)])
    }

    /// Whether the disc of half the zone's radius is covered wrongly half way across a gap wider
    /// than the zone, or past either end of it by half of it.
    fn folded_beside(&self, [p, off]: [Vec2; 2], zone: f64) -> bool {
        off.length() > zone
            && [0.5, -0.5, 1.5].into_iter().any(|k| {
                self.winding(p - off * k, 0.5 * zone)
                    .is_some_and(|w| w != 0 && w != 1)
            })
    }

    /// [`Ring::folded_beside`] where the first side is farthest from the second between two of
    /// its parameters, found by golden sections.
    fn folded_at_farthest(
        &self,
        pair: [&Side; 2],
        [mut lo, mut hi]: [f64; 2],
        zone: f64,
        asked: &mut Asked<'_>,
    ) -> Result<bool, LoftError> {
        const GOLDEN: f64 = 0.618_033_988_749_894_9;
        let (s, t) = (hi - GOLDEN * (hi - lo), lo + GOLDEN * (hi - lo));
        let mut low = (s, self.gap(pair, s, asked)?);
        let mut high = (t, self.gap(pair, t, asked)?);
        for _ in 0..FARTHEST {
            if low.1[1].length() < high.1[1].length() {
                lo = low.0;
                low = high;
                let t = lo + GOLDEN * (hi - lo);
                high = (t, self.gap(pair, t, asked)?);
            } else {
                hi = high.0;
                high = low;
                let s = hi - GOLDEN * (hi - lo);
                low = (s, self.gap(pair, s, asked)?);
            }
        }
        Ok(self.folded_beside(low.1, zone) || self.folded_beside(high.1, zone))
    }
}

fn flat(v: Vec3, [x, y]: [Vec3; 2]) -> Vec2 {
    Vec2::new(v.dot(x), v.dot(y))
}

/// The angle a piece turns through about the origin, where it is proved to stay farther than
/// `clear` from it: cut until each part's control points, and so the part, lie past a line that
/// far off, where the angle is the one between its ends. `left` counts the parts still allowed.
fn turn(piece: Piece, clear: f64, left: &mut usize) -> Option<f64> {
    let mut turned = 0.0;
    let mut open = vec![piece];
    while let Some(piece) = open.pop() {
        *left = left.checked_sub(1)?;
        let at: Vec<Vec2> = piece.iter().map(|&(q, w)| q / w).collect();
        let (&p, &q) = (at.first()?, at.last()?);
        let (far_p, far_q) = (p.length(), q.length());
        if far_p <= clear || far_q <= clear {
            return None;
        }
        let way = p / far_p + q / far_q;
        let size = way.length();
        if size > 0.0 && at.iter().all(|c| c.dot(way) > clear * size) {
            turned += atan2(p.cross(q), p.dot(q));
            continue;
        }
        let mut row = piece;
        let (mut first, mut last) = (Vec::new(), Vec::new());
        while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
            first.push(a);
            last.push(b);
            row = row
                .iter()
                .zip(row.iter().skip(1))
                .map(|(a, b)| ((a.0 + b.0) * 0.5, 0.5 * (a.1 + b.1)))
                .collect();
        }
        last.reverse();
        open.extend([first, last]);
    }
    Some(turned)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The square of side 2 about the origin, one degree 1 piece a side, run round `times`.
    fn square(times: usize) -> Ring {
        let at = [
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
        ];
        let pieces: Vec<Piece> = at
            .windows(2)
            .map(|w| w.iter().map(|&[x, y]| (Vec2::new(x, y), 1.0)).collect())
            .collect();
        Ring {
            origin: Point3::ORIGIN,
            axes: [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)],
            sides: vec![(pieces, false); times],
        }
    }

    /// The rounds are counted with their way and number, outside is none, and nothing is said of
    /// a point within the clearance of a side.
    #[test]
    fn a_ring_is_counted_round_a_point_clear_of_it() {
        let (one, two) = (square(1), square(2));
        for p in [
            Vec2::new(0.0, 0.0),
            Vec2::new(0.9, -0.95),
            Vec2::new(0.99, 0.0),
        ] {
            assert_eq!(one.winding(p, 1.0e-3), Some(1), "{p:?}");
            assert_eq!(two.winding(p, 1.0e-3), Some(2), "{p:?}");
        }
        assert_eq!(one.winding(Vec2::new(1.01, 0.0), 1.0e-3), Some(0));
        assert_eq!(one.winding(Vec2::new(0.9995, 0.1), 1.0e-3), None);
        let mut back = square(1);
        for (_, against) in &mut back.sides {
            *against = true;
        }
        assert_eq!(back.winding(Vec2::new(0.3, 0.2), 1.0e-3), Some(-1));
    }

    /// A rational arc's weights are read: the quarter circle turns a right angle about its
    /// centre, at any scale of its weights.
    #[test]
    fn a_weighted_piece_turns_as_its_curve() {
        let h = 0.5_f64.sqrt();
        for scale in [1.0, 1.0e3] {
            let piece: Piece = [([1.0, 0.0], 1.0), ([1.0, 1.0], h), ([0.0, 1.0], 1.0)]
                .map(|([x, y], w)| (Vec2::new(x, y) * (w * scale), w * scale))
                .to_vec();
            let turned = turn(piece, 0.5, &mut 64).unwrap();
            assert!((turned - core::f64::consts::FRAC_PI_2).abs() < 1.0e-14);
        }
    }
}
