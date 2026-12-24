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
//! - **Decided.** The numerator of `s` over its positive denominator is a polynomial on each span
//!   between two knots, halved until its Bernstein coefficients have one sign or all of them are
//!   within the margin of 0 ([`signs`]). Each place has a sign that is proved or none, so no zero
//!   between two samples is missed, nor one at a knot.
//! - **Crossed.** Between two sections the sign changes and changes back, or between two of one
//!   sign at all: the wall runs through its centre and is turned round from there to the next
//!   change.
//! - **One point.** The sign is the same on both sides of a place where it is not proved; or it
//!   changes once between two sections turned half round to each other, or between the last section
//!   and the point the loft ends in, which asks for neither sign. Two solids share a point there,
//!   and each is a loft of its own that ends in it.
//!
//! A neck wider than the margin, however narrow, is open, and one that goes past 0 by more is
//! crossed: neither is a touch.

use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::bezier::{bezier_spans, split};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::crossing::{length, less};
use super::slices::stored;

/// The rounding of the skin's solve and of the halving here, over what is read, with room to spare.
const ROUNDING: f64 = 1.0e-12;
/// How often a span is halved toward a zero: to 6e-8 of it.
const HALVED: u32 = 24;
/// How near the point a loft ends in the scale may be without a sign, over the whole way.
const NEAR_END: f64 = 1.0e-6;

/// What the scale of a skin's slices does between its sections.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum Scale {
    /// It is proved clear of 0 all along.
    Open,
    /// It goes through 0 where the sections do not ask for it, first about here.
    Crosses(f64),
    /// It is 0 at these places alone, in order, as near as the skin is written: one point each.
    Points(Vec<f64>),
    /// It is not proved clear of 0 here, on a skin whose slices are copies only to within more
    /// than its rounding.
    Unsure(f64),
}

/// What the scale of the slices of `skin` does between its sections at `stations`, in order;
/// `None` where its slices are not proved copies of one shape to an eighth of `zone`.
///
/// `point`: the last station is the point the loft ends in, where the scale is 0.
// perf: every control point read twice in interval arithmetic; the halving only where the rows'
// own scales come near 0 (PF7644).
pub(super) fn scale(
    skin: &NurbsSurface<3>,
    stations: &[f64],
    point: bool,
    zone: f64,
) -> Option<Scale> {
    let copies = Copies::of(skin)?;
    if copies.off > 0.125 * zone {
        return None;
    }
    let mut cells = copies.signs()?;
    if point && cells.last()?.sign.is_none() {
        // Down to the point it ends in: no further off it than a simple zero is told from none.
        let end = cells.pop()?;
        let whole = end.to - cells.first()?.from;
        if end.to - end.from > NEAR_END * whole {
            return None;
        }
    }
    let exact = copies.off <= ROUNDING * copies.reach;
    // An end that has no sign is a section shrunk to nothing.
    cells.first()?.sign?;
    cells.last()?.sign?;
    let sign_at = |v: f64| {
        let at = cells.iter().find(|c| v <= c.to).or_else(|| cells.last());
        at.and_then(|c| c.sign)
    };
    let (mut necks, mut unsure) = (Vec::new(), None);
    for pair in stations.windows(2) {
        let &[from, to] = pair else { continue };
        let (a, b) = (sign_at(from)?, sign_at(to)?);
        // From a section that has a sign on: where it changes, and where it has none.
        let (mut last, mut last_from, mut open) = (a, from, None::<f64>);
        let mut changes = Vec::new();
        for c in cells.iter().filter(|c| from < c.to && c.from < to) {
            match c.sign {
                None => open = Some(f64::midpoint(c.from, c.to)),
                Some(sign) => {
                    if sign != last {
                        changes.push(copies.zero([last_from, c.to], sign));
                    } else if let Some(v) = open {
                        necks.push(v);
                        unsure = unsure.or_else(|| open.filter(|_| !exact));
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
        None => Scale::Points(necks),
    })
}

/// The slices of a skin as copies of one shape.
struct Copies {
    /// The numerator of the scale, over the first control line's weights.
    scale: NurbsCurve<1>,
    /// The most of those weights.
    weight: f64,
    /// The size of the shape: its farthest control point from its first.
    size: f64,
    /// How far a point of a slice may be from the copy's.
    off: f64,
    /// The most of any coordinate.
    reach: f64,
}

/// Between two places across the sections, the sign the scale is proved to have all along.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Cell {
    from: f64,
    to: f64,
    /// Whether it is positive; `None` for not proved.
    sign: Option<bool>,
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
        let (whole, size) = (
            total(&shape),
            shape.iter().fold(0.0_f64, |m, p| m.max(p.length())),
        );
        if !(whole > 0.0 && whole.is_finite()) {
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
        let uneven = (Ivl::from(ratio.hi) / Ivl::from(ratio.lo) - Ivl::from(1.0)).hi;
        if !(ratio.lo > 0.0 && uneven.is_finite()) {
            return None;
        }
        off += uneven * (4.0 * reach + size);
        let first: Vec<f64> = (0..rows).map(|j| weight(0, j)).collect::<Option<_>>()?;
        let numerator = shares.iter().zip(&first).map(|(s, w)| [s * w]).collect();
        Some(Self {
            scale: NurbsCurve::new(skin.knot_vector(ParamAxis::V).clone(), numerator, None).ok()?,
            weight: first.iter().fold(0.0, |m, &w| m.max(w)),
            size,
            off,
            reach,
        })
    }

    /// Where the scale changes to `sign` for good within `ends`, to the last bit.
    fn zero(&self, [mut from, mut to]: [f64; 2], sign: bool) -> f64 {
        loop {
            let mid = f64::midpoint(from, to);
            if mid <= from || mid >= to {
                return mid;
            }
            let at = self.scale.point(mid, Approach::Above);
            if at.is_ok_and(|[s]| (s > 0.0) == sign) {
                to = mid;
            } else {
                from = mid;
            }
        }
    }

    /// The signs of the scale from the first section to the last, neighbours of one sign as one.
    /// It has one where a slice is proved more than twice [`off`](Self::off) from a point.
    fn signs(&self) -> Option<Vec<Cell>> {
        let margin = self.weight * (4.0 * self.off / self.size + ROUNDING);
        let places: Vec<f64> = self
            .scale
            .knot_vector()
            .breakpoints()
            .map(|(t, _)| t)
            .collect();
        let spans = bezier_spans(&self.scale)?;
        if spans.len() + 1 != places.len() {
            return None;
        }
        let mut cells = Vec::new();
        for (span, ends) in spans.iter().zip(places.windows(2)) {
            let &[from, to] = ends else { continue };
            let points: Vec<[f64; 1]> = span.iter().map(|&(p, _)| p).collect();
            signs(&points, [from, to], margin, HALVED, &mut cells)?;
        }
        Some(cells)
    }
}

/// The signs of the polynomial of the Bernstein coefficients `points` over `ends`, added to
/// `cells`: proved past `margin`, or none where all of it is within that of 0 or `halvings` do not
/// tell.
fn signs(
    points: &[[f64; 1]],
    [from, to]: [f64; 2],
    margin: f64,
    halvings: u32,
    cells: &mut Vec<Cell>,
) -> Option<()> {
    let all = |is: &dyn Fn(f64) -> bool| points.iter().all(|&[x]| is(x));
    let sign = if all(&|x| x > margin) {
        Some(true)
    } else if all(&|x| x < -margin) {
        Some(false)
    } else if halvings == 0 || all(&|x| x.abs() <= margin) {
        None
    } else {
        let mid = f64::midpoint(from, to);
        let (a, b) = split(points, 0.5).ok()?;
        signs(&a, [from, mid], margin, halvings - 1, cells)?;
        return signs(&b, [mid, to], margin, halvings - 1, cells);
    };
    match cells.last_mut() {
        Some(last) if last.sign == sign => last.to = to,
        _ => cells.push(Cell { from, to, sign }),
    }
    Some(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_num::fmath;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    const ZONE: f64 = 1.0e-5;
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

    /// The three controls of the review: a scale that touches 0, one a little above it and one a
    /// little below, its zeros between samples or at a knot, turned and split.
    #[test]
    fn a_touch_is_neither_a_neck_nor_a_crossing() {
        for angle in [0.0, 0.3] {
            for knots in [&[][..], &[0.5], &[A], &[A, A], &[0.2, A, 0.7]] {
                let of =
                    |e: f64| scale(&skin(e, angle, knots, 0.0), &[0.0, 1.0], false, ZONE).unwrap();
                let Scale::Points(at) = of(0.0) else {
                    panic!("{angle} {knots:?} {:?}", of(0.0));
                };
                assert!(at.len() == 1 && (at[0] - A).abs() < 1.0e-6, "{at:?}");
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

    /// Slices that are copies to 1e-7 only: a neck wider than that is still open or crossed, and
    /// of a narrower one nothing is said.
    #[test]
    fn a_neck_within_what_the_slices_differ_by_is_undecided() {
        let of = |e: f64| scale(&skin(e, 0.3, &[0.5], 1.0e-7), &[0.0, 1.0], false, ZONE);
        assert!(matches!(of(0.0), Some(Scale::Unsure(_))), "{:?}", of(0.0));
        assert_eq!(of(1.0e-6), Some(Scale::Open));
        assert!(matches!(of(-1.0e-6), Some(Scale::Crosses(_))));
        let rough = skin(-1.0e-2, 0.0, &[], 1.0e-4);
        assert_eq!(scale(&rough, &[0.0, 1.0], false, ZONE), None);
    }

    /// The same skin read with a section between the two zeros: that section is turned half round
    /// itself, so each change of sign is its own, and none is a crossing.
    #[test]
    fn sections_turned_half_round_change_its_sign_once() {
        let s = skin(-0.04, 0.0, &[], 0.0);
        let Some(Scale::Points(at)) = scale(&s, &[0.0, A, 1.0], false, ZONE) else {
            panic!("no points")
        };
        assert_eq!(at.len(), 2);
        assert!((at[0] - (A - 0.2)).abs() < 1.0e-12, "{at:?}");
        assert!((at[1] - (A + 0.2)).abs() < 1.0e-12, "{at:?}");
        let crossed = scale(&s, &[0.0, 1.0], false, ZONE);
        assert!(matches!(crossed, Some(Scale::Crosses(_))), "{crossed:?}");
    }
}
