// Written for solidcorex. Apache-2.0.
//! A loft whose slices are all copies of one shape, and whether they shrink through their centre
//! (PF7644).
//!
//! Where every slice of a skin across its sections is `P(v) + s(v) E`, one shape `E` moved by `P`
//! and scaled by the one number `s`, that number says all there is to say of a neck: circles on
//! any centres, and copies of one profile set down alike. `s` keeps its sign. A radius, an area or
//! a box does not: a circle of radius `-r` goes round `pi r^2` too, the same way.
//!
//! - **Read.** `E` is the control points' way from the first control line at the row where they
//!   are widest, and `s_j` each row's share of it, so `s` is the mean of the `s_j` by the first
//!   line's weights. What the rows differ from `s_j E` by, and the weights from one profile, moves
//!   no point of a slice by more than [`Copies::off`], bounded in interval arithmetic.
//! - **Decided.** The numerator of `s` and its denominator, both from the control points in
//!   interval arithmetic, are polynomials on each span between two knots. `s` is past the margin
//!   where the numerator less the margin times the denominator **there** is proved above 0: the
//!   two are halved together until that has a sign ([`signs`]). So weights that fall away between
//!   two sections do not make a wide slice look narrow. Each place has a sign that is proved or
//!   none, so no zero between two samples is missed, nor one at a knot.
//! - **Crossed.** Between two sections the sign changes and changes back, or between two of one
//!   sign at all: the wall runs through its centre, and comes back through it, which no section
//!   asks for.
//! - **One point.** The sign changes once between two sections turned half round to each other, or
//!   between a section and the point the loft ends in next to it, which asks for neither sign. Two
//!   solids share a point there, and each is a loft of its own that ends in it. Opposite signs on
//!   either side of a stretch that has none prove an odd number of zeros in it, not one: it is one
//!   where the numerator is proved to rise, or to fall, all along the stretch, and with it every
//!   numerator whose coefficients are within the margin of its own. So is the zero at the point a
//!   loft ends in the only one near it where the numerator runs to it all along the stretch
//!   beside it.
//! - **Unsure.** The sign is the same on both sides of a place where none is proved, or it changes
//!   there and is not proved to change once. The slice is within the margin of a point there, or
//!   the halving did not tell. Two solids that touch, a neck too narrow to tell and a crossing as
//!   small all look so, and nothing is claimed of it: a touch is a double zero, which no skin
//!   rounded to doubles is proved to have.
//!
//! A neck wider than the margin, however narrow, is open, and one that goes past 0 by more is
//! crossed.

use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::crossing::{length, less};
use super::slices::stored;

/// The rounding of the skin's solve over the size of its slices, with room to spare: a scale nearer
/// 0 than this may be 0 in the loft that was asked for.
const ROUNDING: f64 = 1.0e-12;
/// How often a span is halved toward a zero: to 6e-8 of it.
const HALVED: u32 = 24;

/// What the scale of a skin's slices does between its sections.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum Scale {
    /// It is proved clear of 0 all along.
    Open,
    /// It goes through 0 where the sections do not ask for it, first about here.
    Crosses(f64),
    /// It is proved to be 0 once about each of these places, in order, and nowhere else.
    Points {
        at: Vec<f64>,
        /// Whether the slices are copies of one shape to the rounding of a skin's solve. Where
        /// not, the scale is a mean's: the shape's own widths may be 0 one after another there,
        /// within what the slices differ by.
        exact: bool,
    },
    /// It is not proved clear of 0 here, nor to go through it.
    Unsure(f64),
}

/// What the scale of the slices of `skin` does between its sections at `stations`, in order;
/// `None` where its slices are not proved copies of one shape to an eighth of `zone`.
///
/// `points`: whether the first station and the last are points the loft ends in, where the scale
/// is 0.
// perf: every control point read twice in interval arithmetic; the halving only where the rows'
// own scales come near 0 (PF7644).
pub(super) fn scale(
    skin: &NurbsSurface<3>,
    stations: &[f64],
    points: [bool; 2],
    zone: f64,
) -> Option<Scale> {
    let copies = Copies::of(skin)?;
    if copies.off > 0.125 * zone {
        return None;
    }
    let mut cells = copies.signs()?;
    let mut unsure = None;
    if points[1] && cells.last()?.sign.is_none() {
        // Down to the point it ends in, or through 0 before it as well.
        let end = cells.pop()?;
        if end.rises.is_none() || end.rises == cells.last()?.sign {
            unsure = Some(f64::midpoint(end.from, end.to));
        }
    }
    if points[0] && cells.first()?.sign.is_none() {
        // Up from it, the same.
        let end = cells.remove(0);
        if end.rises.is_none() || end.rises != cells.first()?.sign {
            unsure = Some(f64::midpoint(end.from, end.to));
        }
    }
    let zeros = copies.numerator()?;
    // An end that has no sign is a section shrunk to nothing.
    cells.first()?.sign?;
    cells.last()?.sign?;
    let sign_at = |v: f64| {
        let at = cells.iter().find(|c| v <= c.to).or_else(|| cells.last());
        at.and_then(|c| c.sign)
    };
    let mut necks = Vec::new();
    for pair in stations.windows(2) {
        let &[from, to] = pair else { continue };
        let (a, b) = (sign_at(from)?, sign_at(to)?);
        // From a section that has a sign on: where it changes, and where it has none.
        let (mut last, mut last_from, mut open) = (a, from, None::<Cell>);
        let mut changes = Vec::new();
        for c in cells.iter().filter(|c| from < c.to && c.from < to) {
            match c.sign {
                None => open = Some(*c),
                Some(sign) => {
                    if sign != last {
                        changes.push(zero(&zeros, [last_from, c.to], sign));
                    }
                    let once = sign != last && open.is_some_and(|o| o.rises == Some(sign));
                    if !once && (sign != last || open.is_some()) {
                        let (from, to) = open.map_or((c.from, c.from), |o| (o.from, o.to));
                        unsure = unsure.or_else(|| Some(f64::midpoint(from, to)));
                    }
                    last_from = c.from;
                    (last, open) = (sign, None);
                }
            }
        }
        let forced = usize::from(a != b);
        if changes.len() > forced {
            return changes.first().map(|&v| Scale::Crosses(v));
        }
        necks.append(&mut changes);
    }
    necks.sort_by(f64::total_cmp);
    Some(match unsure {
        Some(v) => Scale::Unsure(v),
        None if necks.is_empty() => Scale::Open,
        None => Scale::Points {
            at: necks,
            exact: copies.margin() <= 2.0 * ROUNDING,
        },
    })
}

/// The slices of a skin as copies of one shape.
struct Copies {
    /// The knots across the sections, and the degree.
    knots: KnotVector,
    /// The control points of the scale's numerator over the first control line's weights.
    over: Vec<Ivl>,
    /// Those weights, all positive.
    under: Vec<Ivl>,
    /// The size of the shape: its farthest control point from its first.
    size: Ivl,
    /// How far a point of a slice may be from the copy's.
    off: f64,
}

/// Between two places across the sections, the sign the scale is proved to have all along.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Cell {
    from: f64,
    to: f64,
    /// Whether it is positive; `None` for not proved.
    sign: Option<bool>,
    /// Where it has no sign, whether its numerator is proved to rise all along, or to fall.
    rises: Option<bool>,
}

impl Copies {
    /// `None` for weights that are not positive, and for a skin of no width.
    fn of(skin: &NurbsSurface<3>) -> Option<Self> {
        let (points, weights) = stored(skin);
        let (lines, rows) = (points.nrows(), points.ncols());
        let weight = |i: usize, j: usize| weights.map_or(Some(1.0), |w| w.get(i, j).copied());
        let at = |i: usize, j: usize| -> Option<[Ivl; 3]> {
            let (p, w) = (points.get(i, j)?, weight(i, j)?);
            let over = |x: f64| match weights {
                Some(_) => Ivl::from(x) / Ivl::from(w),
                None => Ivl::from(x),
            };
            (w > 0.0).then(|| p.map(over))
        };
        // Each row's control points from its first.
        let mut across: Vec<Vec<[Ivl; 3]>> = Vec::with_capacity(rows);
        let (mut reach, mut ratio) = (0.0_f64, Ivl::from(1.0));
        let w00 = Ivl::from(weight(0, 0)?);
        for j in 0..rows {
            let (p0, w0) = (at(0, j)?, Ivl::from(weight(0, j)?));
            let mut row = Vec::with_capacity(lines);
            for i in 0..lines {
                let p = at(i, j)?;
                reach = p.iter().fold(reach, |m, x| m.max(x.mag()));
                ratio =
                    ratio.hull(Ivl::from(weight(i, j)?) * w00 / (Ivl::from(weight(i, 0)?) * w0));
                row.push(less(p, p0));
            }
            across.push(row);
        }
        let mid = |row: &[[Ivl; 3]]| -> Vec<Vec3> {
            row.iter().map(|p| Vec3::from(p.map(Ivl::mid))).collect()
        };
        let total = |row: &[Vec3]| row.iter().map(|p| p.length_squared()).sum::<f64>();
        let shape = across
            .iter()
            .map(|row| mid(row))
            .max_by(|a, b| total(a).total_cmp(&total(b)))?;
        let whole = total(&shape);
        let size = shape
            .iter()
            .map(|p| length(p.to_array().map(Ivl::from)))
            .fold(Ivl::from(0.0), |m, d| {
                Ivl::new(m.lo.max(d.lo), m.hi.max(d.hi))
            });
        if !(whole > 0.0 && whole.is_finite() && size.lo > 0.0 && size.is_finite()) {
            return None;
        }
        // Each row's share, and how far its points are from that share of the shape.
        let (mut shares, mut off) = (Vec::with_capacity(rows), 0.0_f64);
        for row in &across {
            let along: f64 = mid(row).iter().zip(&shape).map(|(p, e)| p.dot(*e)).sum();
            let share = along / whole;
            for (&p, e) in row.iter().zip(&shape) {
                let copy = e.to_array().map(|x| Ivl::from(x) * Ivl::from(share));
                off = off.max(length(less(p, copy)).hi);
            }
            shares.push(share);
        }
        // Weights not of one profile: a line's shares in its points are off by the ratio's spread
        // of the first line's, and so are a row's in its own. No point is farther from another
        // than twice the reach, times the root of three.
        let uneven = Ivl::from(ratio.hi) / Ivl::from(ratio.lo) - Ivl::from(1.0);
        if !(ratio.lo > 0.0 && uneven.is_finite()) {
            return None;
        }
        off = (Ivl::from(off) + uneven * (Ivl::from(4.0) * Ivl::from(reach) + size)).hi;
        let under: Vec<Ivl> = (0..rows)
            .map(|j| weight(0, j).map(Ivl::from))
            .collect::<Option<_>>()?;
        let over = shares.iter().zip(&under);
        let over = over.map(|(&s, w)| Ivl::from(s).mul_ulp(*w)).collect();
        Some(Self {
            knots: skin.knot_vector(ParamAxis::V).clone(),
            over,
            under,
            size,
            off,
        })
    }

    /// The numerator of the scale as a curve.
    fn numerator(&self) -> Option<NurbsCurve<1>> {
        let points = self.over.iter().map(|x| [x.mid()]).collect();
        NurbsCurve::new(self.knots.clone(), points, None).ok()
    }

    /// The scale nearer 0 than this has no sign: a slice is then not proved more than twice
    /// [`off`](Self::off) from a point.
    fn margin(&self) -> f64 {
        (Ivl::from(4.0) * Ivl::from(self.off) / self.size + Ivl::from(ROUNDING)).hi
    }

    /// The signs of the scale from the first section to the last, neighbours of one sign as one.
    /// `None` where a knot parts the skin.
    fn signs(&self) -> Option<Vec<Cell>> {
        let margin = self.margin();
        let mut cells = Vec::new();
        let places: Vec<(f64, usize)> = self.knots.breakpoints().collect();
        let inner = places.get(1..places.len().checked_sub(1)?)?;
        if inner.iter().any(|&(_, m)| m > self.knots.degree()) {
            return None;
        }
        let places: Vec<f64> = places.into_iter().map(|(t, _)| t).collect();
        for ends in places.windows(2) {
            let &[from, to] = ends else { continue };
            let (over, under) = (
                bernstein(&self.knots, &self.over, [from, to])?,
                bernstein(&self.knots, &self.under, [from, to])?,
            );
            let past = |sign: f64| -> Vec<Ivl> {
                let by = Ivl::from(sign * margin);
                let of = over.iter().zip(&under);
                of.map(|(&n, &d)| n.add_ulp(by.mul_ulp(d))).collect()
            };
            let (less, more) = (past(-1.0), past(1.0));
            // The steps between the coefficients of every numerator from the one to the other,
            // which are its derivative's but for a positive factor.
            let any: Vec<Ivl> = less.iter().zip(&more).map(|(a, b)| a.hull(*b)).collect();
            let steps: Vec<Ivl> = any
                .windows(2)
                .filter_map(|w| Some(w.last()?.sub_ulp(*w.first()?)))
                .collect();
            signs([&less, &more, &steps], [from, to], HALVED, &mut cells);
        }
        Some(cells)
    }
}

/// Where `scale` changes to `sign` for good within `ends`, to the last bit.
fn zero(scale: &NurbsCurve<1>, [mut from, mut to]: [f64; 2], sign: bool) -> f64 {
    loop {
        let mid = f64::midpoint(from, to);
        if mid <= from || mid >= to {
            return mid;
        }
        let at = scale.point(mid, Approach::Above);
        if at.is_ok_and(|[s]| (s > 0.0) == sign) {
            to = mid;
        } else {
            from = mid;
        }
    }
}

/// The Bernstein coefficients over `[from, to]`, two neighbouring knots, of the spline of `points`:
/// its blossom at so many of the one and so many of the other, each a mean of the points of that
/// span alone.
fn bernstein(knots: &KnotVector, points: &[Ivl], [from, to]: [f64; 2]) -> Option<Vec<Ivl>> {
    let (p, t) = (knots.degree(), knots.knots());
    // The span is after the last knot at `from`.
    let first = t.partition_point(|&k| k <= from).checked_sub(p + 1)?;
    let own = points.get(first..=first + p)?;
    (0..=p)
        .map(|ends| {
            let mut d = own.to_vec();
            for round in 1..=p {
                let at = Ivl::from(if round <= ends { to } else { from });
                for j in (round..=p).rev() {
                    let i = first + j;
                    let (a, b) = (Ivl::from(*t.get(i)?), Ivl::from(*t.get(i + p + 1 - round)?));
                    let (&before, &here) = (d.get(j - 1)?, d.get(j)?);
                    let sum = b
                        .sub_ulp(at)
                        .mul_ulp(before)
                        .add_ulp(at.sub_ulp(a).mul_ulp(here));
                    *d.get_mut(j)? = sum.div_ulp(b.sub_ulp(a));
                }
            }
            d.last().copied()
        })
        .collect()
}

/// The Bernstein coefficients of the two halves of the span of `points`.
fn halves(points: &[Ivl]) -> [Vec<Ivl>; 2] {
    let (mut work, mut left, mut right) = (points.to_vec(), Vec::new(), Vec::new());
    while let (Some(&a), Some(&b)) = (work.first(), work.last()) {
        left.push(a);
        right.push(b);
        work = work
            .windows(2)
            .filter_map(|w| Some(w.first()?.add_ulp(*w.last()?).mul_ulp(Ivl::from(0.5))))
            .collect();
    }
    right.reverse();
    [left, right]
}

/// The signs of the scale over `ends`, added to `cells`. `less` and `more` are the Bernstein
/// coefficients of its numerator less and plus the margin times its denominator: it is proved past
/// the margin where all of the one are above 0 or all of the other below, and has no sign where it
/// is all within the margin or `halvings` do not tell. `steps` are the derivative's coefficients
/// but for a positive factor: whether the numerator rises or falls where it has no sign.
fn signs(
    [less, more, steps]: [&[Ivl]; 3],
    [from, to]: [f64; 2],
    halvings: u32,
    cells: &mut Vec<Cell>,
) {
    let sign = if less.iter().all(|x| x.lo > 0.0) {
        Some(true)
    } else if more.iter().all(|x| x.hi < 0.0) {
        Some(false)
    } else if halvings == 0 || less.iter().all(|x| x.hi <= 0.0) && more.iter().all(|x| x.lo >= 0.0)
    {
        None
    } else {
        let mid = f64::midpoint(from, to);
        let ([la, lb], [ma, mb], [sa, sb]) = (halves(less), halves(more), halves(steps));
        signs([&la, &ma, &sa], [from, mid], halvings - 1, cells);
        return signs([&lb, &mb, &sb], [mid, to], halvings - 1, cells);
    };
    let rises = if sign.is_some() || steps.is_empty() {
        None
    } else if steps.iter().all(|x| x.lo > 0.0) {
        Some(true)
    } else if steps.iter().all(|x| x.hi < 0.0) {
        Some(false)
    } else {
        None
    };
    match cells.last_mut() {
        Some(last) if last.sign == sign => {
            last.to = to;
            last.rises = last.rises.filter(|r| rises == Some(*r));
        }
        _ => cells.push(Cell {
            from,
            to,
            sign,
            rises,
        }),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_num::fmath;
    use scx_nurbs_surface::Net;

    use super::*;

    const ZONE: f64 = 1.0e-5;
    /// 2^-46.
    const TINY: f64 = 1.0 / (1_u64 << 46) as f64;
    /// Between two places of any even sampling: no small fraction.
    const A: f64 = 0.387_298_334_620_741_7;

    /// A skin of a five point ring, open or closed alike, turned by `angle`, whose scale is
    /// `(t - A)^2 + e`, with a knot at each of `knots`; its middle goes along a slanted line, and
    /// each control point is moved by up to `noise`.
    fn skin(e: f64, angle: f64, knots: &[f64], noise: f64) -> NurbsSurface<3> {
        let ring = [
            [3.0, 1.0],
            [-2.0, 2.0],
            [-1.0, -2.0],
            [2.0, -1.0],
            [3.0, 1.0],
        ];
        let across: Vec<f64> = [&[0.0; 3][..], knots, &[1.0; 3]].concat();
        let rows: Vec<[f64; 2]> = across
            .get(1..across.len() - 1)
            .unwrap()
            .windows(2)
            .map(|w| [w[0], w[1]])
            .collect();
        let (sin, cos) = fmath::sin_cos(angle);
        let mut points = Vec::new();
        for (i, [x, y]) in ring.into_iter().enumerate() {
            let (x, y) = (x * cos - y * sin, x * sin + y * cos);
            for (j, &[p, q]) in rows.iter().enumerate() {
                // The blossoms of the scale and of the parameter.
                let s = p * q - A * (p + q) + A * A + e;
                let t = 0.5 * (p + q);
                let off = noise * if (i + j).is_multiple_of(2) { 1.0 } else { -1.0 };
                points.push([
                    20.0 * s * x + 7.0 * t + off,
                    20.0 * s * y - 3.0 * t,
                    30.0 * t,
                ]);
            }
        }
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
            KnotVector::new(2, across).unwrap(),
            Net::new(ring.len(), rows.len(), points).unwrap(),
            None,
        )
        .unwrap()
    }

    /// A scale that touches 0, and one that misses it or goes past it by less than a skin's
    /// rounding: nothing tells them apart, and none is claimed. A little more and it is open or
    /// crossed. Its zeros are between samples or at a knot, turned and split.
    #[test]
    fn a_touch_is_neither_a_neck_nor_a_crossing() {
        for angle in [0.0, 0.3] {
            for knots in [&[][..], &[0.5], &[A], &[A, A], &[0.2, A, 0.7]] {
                let of = |e: f64| {
                    scale(&skin(e, angle, knots, 0.0), &[0.0, 1.0], [false; 2], ZONE).unwrap()
                };
                for e in [0.0, TINY, -TINY] {
                    let Scale::Unsure(at) = of(e) else {
                        panic!("{angle} {knots:?} {e} {:?}", of(e));
                    };
                    assert!((at - A).abs() < 1.0e-5, "{at}");
                }
                for e in [1.0e-9, 1.0e-6, 1.0e-3] {
                    assert_eq!(of(e), Scale::Open, "{angle} {knots:?} {e}");
                    let Scale::Crosses(at) = of(-e) else {
                        panic!("{angle} {knots:?} {e} {:?}", of(-e));
                    };
                    assert!((at - (A - e.sqrt())).abs() < 1.0e-6, "{e} {at}");
                }
            }
        }
    }

    /// A square whose row `j` is `rows[j].0` times as wide, all of its weights `rows[j].1`.
    fn squares(rows: &[(f64, f64)], across: &[f64], degree: usize) -> NurbsSurface<3> {
        let ring = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
        let last = (rows.len() - 1) as f64;
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for [x, y] in ring {
            for (j, &(s, w)) in rows.iter().enumerate() {
                points.push([s * x, s * y, j as f64 / last]);
                weights.push(w);
            }
        }
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
            KnotVector::new(degree, across.to_vec()).unwrap(),
            Net::new(ring.len(), rows.len(), points).unwrap(),
            Some(Net::new(ring.len(), rows.len(), weights).unwrap()),
        )
        .unwrap()
    }

    /// A prism whose weights fall to 2^-48 between its ends is as wide there as anywhere: the scale
    /// is its numerator over its denominator at the same place. So is a neck of a tenth that has
    /// them open, and one of a tenth turned round crossed.
    #[test]
    fn weights_that_fall_away_are_no_neck() {
        let small = 0.25 * TINY;
        let across = [0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0];
        let of = |s: f64| {
            let rows = [(1.0, 1.0), (s, small), (s, small), (1.0, 1.0)];
            scale(&squares(&rows, &across, 1), &[0.0, 1.0], [false; 2], ZONE)
        };
        assert_eq!(of(1.0), Some(Scale::Open));
        assert_eq!(of(0.1), Some(Scale::Open));
        assert!(
            matches!(of(-0.1), Some(Scale::Crosses(_))),
            "{:?}",
            of(-0.1)
        );
    }

    /// `(v - 1/2)^2 + e`, by rows that are its Bernstein coefficients exactly: 2^-46 above 0 it is
    /// open, 2^-46 below it has two zeros, and at 0 it touches. All three are within a skin's
    /// rounding of each other, so of none is a touch claimed.
    #[test]
    fn a_neck_of_two_to_the_minus_46_is_no_touch() {
        for e in [0.0, TINY, -TINY] {
            let rows = [(0.25 + e, 1.0), (-0.25 + e, 1.0), (0.25 + e, 1.0)];
            let skin = squares(&rows, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2);
            let got = scale(&skin, &[0.0, 1.0], [false; 2], ZONE);
            assert!(
                matches!(got, Some(Scale::Unsure(at)) if (at - 0.5).abs() < 1.0e-5),
                "{e} {got:?}"
            );
        }
    }

    /// `x^3 - 3 h x` with `x = 1 - 2 v` and `h = 2^-32` changes sign between its ends and has three
    /// zeros, 1.5e-5 apart, with less than a skin's rounding between them: not one point. `x`
    /// itself, in the same coefficients, is 0 once.
    #[test]
    fn three_zeros_close_together_are_not_one() {
        let h = 1.0 / (1_u64 << 32) as f64;
        let across = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let of = |rows: [f64; 4]| {
            let rows = rows.map(|s| (s, 1.0));
            scale(&squares(&rows, &across, 3), &[0.0, 1.0], [false; 2], ZONE)
        };
        let got = of([1.0 - 3.0 * h, -1.0 - h, 1.0 + h, -1.0 + 3.0 * h]);
        assert!(
            matches!(got, Some(Scale::Unsure(at)) if (at - 0.5).abs() < 1.0e-4),
            "{got:?}"
        );
        let got = of([1.0, 1.0 / 3.0, -1.0 / 3.0, -1.0]);
        let Some(Scale::Points { at, exact: true }) = got else {
            panic!("{got:?}")
        };
        assert!(at.len() == 1 && (at[0] - 0.5).abs() < 1.0e-12, "{at:?}");
    }

    /// Down to the point a loft ends in: `(1 - v)(1 - c v)` is 0 at `1 / c` too. Well before the
    /// end that is a neck, past the end there is none, and 2^-30 before it the two are not told
    /// apart.
    #[test]
    fn a_zero_beside_the_end_point_is_not_the_end_point() {
        let of = |other: f64| {
            let c = 1.0 / other;
            let rows = [(1.0, 1.0), (0.5 - 0.5 * c, 1.0), (0.0, 1.0)];
            let skin = squares(&rows, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2);
            scale(&skin, &[0.0, 1.0], [false, true], ZONE).unwrap()
        };
        let Scale::Points { at, exact: true } = of(0.8) else {
            panic!("{:?}", of(0.8))
        };
        assert!(at.len() == 1 && (at[0] - 0.8).abs() < 1.0e-12, "{at:?}");
        assert_eq!(of(1.5), Scale::Open);
        let near = of(1.0 - 1.0 / f64::from(1_u32 << 30));
        assert!(matches!(near, Scale::Unsure(at) if at > 0.999), "{near:?}");
        // From the point on, the same.
        let from = |other: f64| {
            let c = 1.0 / other;
            let rows = [(0.0, 1.0), (0.5 - 0.5 * c, 1.0), (1.0, 1.0)];
            let skin = squares(&rows, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2);
            scale(&skin, &[0.0, 1.0], [true, false], ZONE).unwrap()
        };
        let Scale::Points { at, exact: true } = from(0.8) else {
            panic!("{:?}", from(0.8))
        };
        assert!(at.len() == 1 && (at[0] - 0.2).abs() < 1.0e-12, "{at:?}");
        assert_eq!(from(1.5), Scale::Open);
        let near = from(1.0 - 1.0 / f64::from(1_u32 << 30));
        assert!(matches!(near, Scale::Unsure(at) if at < 0.001), "{near:?}");
    }

    /// The Bernstein coefficients hold the spline they are taken from, at every place.
    #[test]
    fn a_span_is_read_as_the_spline_it_is_of() {
        let t = [0.0, 0.0, 0.0, 0.0, 0.2, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
        let knots = KnotVector::new(3, t.to_vec()).unwrap();
        let points = [1.0, -2.0, 0.5, 3.0, -1.0, 2.0, 0.25];
        let net = points.iter().map(|&x| [x]).collect();
        let curve = NurbsCurve::new(knots.clone(), net, None).unwrap();
        let points = points.map(Ivl::from);
        for ends in [[0.0, 0.2], [0.2, 0.5], [0.5, 1.0]] {
            let whole = bernstein(&knots, &points, ends).unwrap();
            let [a, b] = halves(&whole);
            for (c, v) in [
                (whole.first(), ends[0]),
                (a.last(), f64::midpoint(ends[0], ends[1])),
                (b.last(), ends[1]),
            ] {
                let (c, [want]) = (c.unwrap(), curve.point(v, Approach::Below).unwrap());
                let close = c.lo - 1.0e-14 <= want && want <= c.hi + 1.0e-14;
                assert!(close && c.hi - c.lo < 1.0e-13, "{v} {c:?} {want}");
            }
        }
    }

    /// Slices that are copies to 1e-7 only: a neck wider than that is still open or crossed, and
    /// of a narrower one nothing is said.
    #[test]
    fn a_neck_within_what_the_slices_differ_by_is_undecided() {
        let of = |e: f64| scale(&skin(e, 0.3, &[0.5], 1.0e-7), &[0.0, 1.0], [false; 2], ZONE);
        assert!(matches!(of(0.0), Some(Scale::Unsure(_))), "{:?}", of(0.0));
        assert_eq!(of(1.0e-6), Some(Scale::Open));
        assert!(matches!(of(-1.0e-6), Some(Scale::Crosses(_))));
        let rough = skin(-1.0e-2, 0.0, &[], 1.0e-4);
        assert_eq!(scale(&rough, &[0.0, 1.0], [false; 2], ZONE), None);
    }

    /// The same skin read with a section between the two zeros: that section is turned half round
    /// itself, so each change of sign is its own, and none is a crossing.
    #[test]
    fn sections_turned_half_round_change_its_sign_once() {
        let s = skin(-0.04, 0.0, &[], 0.0);
        let Some(Scale::Points { at, exact: true }) = scale(&s, &[0.0, A, 1.0], [false; 2], ZONE)
        else {
            panic!("no points")
        };
        assert_eq!(at.len(), 2);
        assert!((at[0] - (A - 0.2)).abs() < 1.0e-12, "{at:?}");
        assert!((at[1] - (A + 0.2)).abs() < 1.0e-12, "{at:?}");
        let crossed = scale(&s, &[0.0, 1.0], [false; 2], ZONE);
        assert!(matches!(crossed, Some(Scale::Crosses(_))), "{crossed:?}");
    }
}
