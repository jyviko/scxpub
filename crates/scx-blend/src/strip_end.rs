// Written for solidcorex. Apache-2.0.
//! Row `PF6353`: a fitted section curve made to leave its end in a given direction.
//!
//! A traced section is a run of cubic pieces, each good to a bound in place; its direction at a
//! place inside a piece may be out by several times that bound over the piece's length. Where the
//! direction at an end is known exactly ([`leaving`]) the first piece is laid again: the cubic
//! from the end, in that direction, to a knot of the curve, its place and direction there. The
//! start commonly lies inside a piece, and as near its far knot as the cut happens to fall, so a
//! piece with under half the length of the one after it is taken together with that: on a
//! shorter one the poles would be too near each other for doubles to hold a direction.

use scx_curve::apart_at_most;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

/// The cubic `c` over `over`, its start leaving along the unit `way`, on its own parameter, and
/// how far the curve returned is from `c` at one parameter, at most, over all of `over`. The end
/// keeps its place and direction, inside a piece too: the new piece runs no farther than there, and
/// past it the curve is the old one, on beyond `over` where that ran on.
///
/// `fit` is how far `c` may be from the curve it stands for. An error that is itself a cubic of
/// that size over a piece `h` of the parameter is out in its derivative by `18 fit / h` at most
/// (Markov's bound, `9 * 2 / h`). The curve stood for is no cubic, so this is a scale and no proof:
/// a greater turn to `way` is taken not to be the fit's and refused, and one within it is not
/// shown to be the fit's. How far the curve moves is bounded apart, whatever the turn. `None` for
/// a refused turn, and for a curve that is not a polynomial cubic.
pub(crate) fn leaving(
    c: &NurbsCurve<3>,
    over: Extent1d,
    way: Vec3,
    fit: f64,
) -> Option<(NurbsCurve<3>, f64)> {
    if c.degree() != 3 || c.weights().is_some() {
        return None;
    }
    let (at, end) = (over.min(), over.max());
    let mut breaks: Vec<f64> = c
        .knots()
        .iter()
        .copied()
        .filter(|&k| k > at && k < end)
        .collect();
    breaks.push(end);
    breaks.dedup();
    // the first knot whose piece from `at` is no shorter than half the next one's
    let n = breaks
        .iter()
        .zip(breaks.iter().skip(1))
        .position(|(k, next)| k - at >= 0.5 * (next - k))
        .or_else(|| breaks.len().checked_sub(1))?;
    let to = *breaks.get(n)?;
    let long = to - at;
    let third = |p: [f64; 3], d: Vec3, by: f64| (Point3::from_array(p) + d * (by / 3.0)).to_array();
    let (p0, [d0]) = c.jet::<1>(at, Approach::Above).ok()?;
    let turn = way * Vec3::from_array(d0).length() - Vec3::from_array(d0);
    // the piece of `c` that holds `at`, whole
    let before = c.knots().iter().copied().filter(|&k| k <= at);
    let start = before.fold(c.domain().min(), f64::max);
    let after = c.knots().iter().copied().filter(|&k| k > at);
    let h = after.fold(c.domain().max(), f64::min) - start;
    let out = turn.length() * h;
    if out.is_nan() || out > 18.0 * fit {
        return None;
    }
    let (p3, [d1]) = c.jet::<1>(to, Approach::Below).ok()?;
    let piece = [
        p0,
        third(p0, way * Vec3::from_array(d0).length(), long),
        third(p3, Vec3::from_array(d1), -long),
        p3,
    ];
    let curve = if to >= end {
        let alone = KnotVector::new(3, vec![at, at, at, at, to, to, to, to]).ok()?;
        NurbsCurve::new(alone, piece.to_vec(), None).ok()?
    } else {
        // all of the old curve past `to`, never cut at `end`: a cut a hair past a knot leaves a
        // piece too short for the curve check and for its own direction
        let rest = c.trimmed(Extent1d::new(to, c.domain().max())?).ok()?;
        // smooth at `to` where the curve is: a double knot, whose place the poles either side give
        let times = c
            .knots()
            .iter()
            .filter(|k| k.to_bits() == to.to_bits())
            .count();
        let smooth = times <= 2;
        let mut knots = vec![at; 4];
        knots.extend(core::iter::repeat_n(to, if smooth { 2 } else { 3 }));
        knots.extend(rest.knots().iter().skip(4));
        let mut points = piece.get(..if smooth { 3 } else { 4 })?.to_vec();
        points.extend(rest.points().iter().skip(1));
        NurbsCurve::new(KnotVector::new(3, knots).ok()?, points, None).ok()?
    };
    // the joined curve itself against the old one, both as stored, so the place the double knot
    // gives at `to`, the far end and the rounding of the cuts are in it
    let off = apart_at_most(&curve, c, over)?;
    Some((curve, off))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_testkit::Rat;
    use scx_testkit::nurbs::{Curve, Side};

    /// A smooth cubic on knots 0, 1, 2, 3, each inner one double.
    fn cubic() -> NurbsCurve<3> {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0];
        let points = vec![
            [0.0, 0.0, 0.0],
            [0.3, 0.1, 0.0],
            [0.6, 0.15, 0.1],
            [1.3, 0.2, 0.1],
            [1.7, 0.1, 0.2],
            [2.3, 0.0, 0.2],
            [2.7, 0.1, 0.3],
            [3.0, 0.1, 0.3],
        ];
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
    }

    /// A smooth cubic on knots 0, 1, 2, 3, cut anywhere in its first piece, a hair before its
    /// first knot too: the new curve starts at the same point in the direction asked, has no
    /// piece shorter than half the next, runs on unchanged past the knot it joins at, and is
    /// within the bound it states everywhere.
    #[test]
    fn a_curve_leaves_in_the_direction_asked_wherever_it_is_cut() {
        let c = cubic();
        for at in [0.0, 0.4, 0.9, 1.0 - 1e-6, 1.0 - 1e-12] {
            let (_, [d]) = c.jet::<1>(at, Approach::Above).unwrap();
            let d = Vec3::from_array(d);
            let way = d / d.length() + Vec3::new(0.0, 0.0, 1e-7);
            let way = way / way.length();
            let (new, off) = leaving(&c, Extent1d::new(at, 3.0).unwrap(), way, 1e-7).unwrap();
            let (_, [got]) = new.jet::<1>(at, Approach::Above).unwrap();
            let got = Vec3::from_array(got);
            assert!(got.cross(way).length() / got.length() < 1e-14, "{at}");
            let mut breaks = new.knots().to_vec();
            breaks.dedup();
            let [a, b, next] = breaks.get(..3).unwrap() else {
                unreachable!()
            };
            assert!(b - a >= 0.5 * (next - b), "{at}: {breaks:?}");
            for i in 1..=3000 {
                let t = at + (3.0 - at) * f64::from(i) / 3000.0;
                let [p, q] = [&new, &c].map(|x| x.point(t, Approach::Below).unwrap());
                let far = Point3::from_array(p).distance(Point3::from_array(q));
                assert!(far <= off, "{at}, {t}: {far} past {off}");
                assert!(t < 2.0 || far < 1e-14, "{at}, {t}: {far}");
            }
        }
    }

    /// A turn of a milliradian is refused where the fit is good to 1e-8, on a short curve too,
    /// whose pole would move by less than the approximation tolerance; one within the scale of
    /// the fit's error is laid straight.
    #[test]
    fn a_turn_past_the_scale_of_the_fit_is_refused() {
        for size in [1.0, 1e-3] {
            let c = cubic();
            let points = c.points().iter().map(|p| p.map(|x| x * size)).collect();
            let knots = KnotVector::new(3, c.knots().to_vec()).unwrap();
            let c = NurbsCurve::new(knots, points, None).unwrap();
            let (_, [d]) = c.jet::<1>(0.0, Approach::Above).unwrap();
            let d = Vec3::from_array(d);
            let over = Extent1d::new(0.0, 3.0).unwrap();
            let turned = |by: f64| {
                let way = d / d.length() + Vec3::new(0.0, 0.0, by);
                leaving(&c, over, way / way.length(), 1e-8 * size)
            };
            assert!(turned(1e-3).is_none() && turned(1e-6).is_none(), "{size}");
            assert!(turned(1e-8).is_some(), "{size}");
        }
    }

    /// Run the other way and trimmed short: the stored interval ends inside a piece, before the knot
    /// the new piece would run to, in the first piece, in a later one and a hair past a knot, 4096
    /// out too, where a last place is 9e-13. The far end keeps its place and direction, the curve
    /// covers the interval, and the bound stated holds for the curve returned, the
    /// place its double knot gives included.
    #[test]
    fn a_reversed_short_trim_keeps_its_far_end() {
        for out in [0.0, 4096.0] {
            let c = cubic();
            let points = c.points().iter().map(|p| [p[0] + out, p[1] - out, p[2]]);
            let knots = KnotVector::new(3, c.knots().to_vec()).unwrap();
            let c = NurbsCurve::new(knots, points.collect(), None).unwrap();
            for (from, end) in [
                (0.3, 0.7),
                (0.9, 1.4),
                (0.4, 2.5),
                (1.2, 2.0 + 1e-9),
                (0.9999, 1.1),
            ] {
                // the edge's end at `end` of the forward curve is the start of the reversed one
                let back = c.reversed();
                let over = Extent1d::new(-end, -from).unwrap();
                let (_, [d]) = back.jet::<1>(-end, Approach::Above).unwrap();
                let d = Vec3::from_array(d);
                let way = d / d.length() + Vec3::new(0.0, 0.0, 1e-7);
                let way = way / way.length();
                let (new, off) = leaving(&back, over, way, 1e-7).unwrap();
                let case = format!("{out} {from} {end}");
                let domain = new.domain();
                assert!(domain.min() == -end && domain.max() >= -from, "{case}");
                assert!(off < 1e-7, "{case}: {off}");
                let place = 8.0 * f64::EPSILON * out.max(1.0);
                let far = [&new, &back].map(|x| x.jet::<1>(-from, Approach::Below).unwrap());
                let [(p, [a]), (q, [b])] = far;
                let moved = Point3::from_array(p).distance(Point3::from_array(q));
                assert!(moved <= place, "{case}: {moved}");
                let [a, b] = [a, b].map(Vec3::from_array);
                assert!((a - b).length() <= 1e2 * place, "{case}: {a:?} {b:?}");
                let forward = new.reversed();
                for i in 0..=3000 {
                    let t = from + (end - from) * f64::from(i) / 3000.0;
                    let t = t.min(end);
                    let [p, q] = [&forward, &c].map(|x| x.point(t, Approach::Below).unwrap());
                    let far = Point3::from_array(p).distance(Point3::from_array(q));
                    assert!(far <= off, "{case}, {t}: {far} past {off}");
                }
            }
        }
    }

    /// How far two curves are apart at `t`, by de Boor on their stored poles in rationals.
    fn exactly_apart(a: &NurbsCurve<3>, b: &NurbsCurve<3>, t: f64, side: Side) -> f64 {
        let [p, q] = [a, b].map(|c| {
            let c = Curve::new(3, c.knots(), c.points(), None).unwrap();
            c.point(t, side).unwrap().exact
        });
        let [x, y, z] = [0, 1, 2].map(|i| (&p[i] - &q[i]).to_f64());
        Vec3::new(x, y, z).length()
    }

    /// Poles of 100 and a cut where the curve passes the origin: the cut's place is 1e-2 and
    /// carries the rounding of the poles, not its own. The bound holds against the polynomials
    /// themselves, at the start, along the piece, at the far end and in the tail past the joint,
    /// run forward and back, and stays some last places of the poles.
    #[test]
    fn the_bound_holds_where_a_cut_cancels() {
        let line = |knots: Vec<f64>, x: &[f64]| {
            let points = x.iter().map(|&x| [x, 0.0, 0.0]).collect();
            NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
        };
        let whole = line(
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            &[-100.0, 0.0, 100.0, 200.0],
        );
        // the same line in two pieces, joined at a quarter
        let two = line(
            vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.25, 1.0, 1.0, 1.0, 1.0],
            &[-100.0, -75.0, -50.0, 50.0, 125.0, 200.0],
        );
        let step = 1.0 / 1_048_576.0;
        let a = 1.0 / 3.0 - 34.0 * step;
        let b = a + 1e-5;
        // `whole` is 300 t - 100, exactly
        let rat = |x: f64| Rat::from_f64(x).unwrap();
        let start = &(&rat(300.0) * &rat(a)) - &rat(100.0);
        let (new, off) = leaving(
            &whole,
            Extent1d::new(a, b).unwrap(),
            Vec3::new(1.0, 0.0, 0.0),
            1e-7,
        )
        .unwrap();
        let first = new.points().first().unwrap()[0];
        let out = (&rat(first) - &start).to_f64();
        assert!(out.abs() <= off, "{first} {out} {off}");
        // an enclosed point goes through three levels, each some five last places either side, of
        // poles up to 300 from the one they are read about: two points are 32 of them, and the
        // new curve's own poles are rounded by no more
        let tight = 64.0 * f64::EPSILON * 300.0;
        for i in -40..=40 {
            let near = 1.0 / 3.0 + f64::from(i) * step;
            for (c, from, end) in [
                (&whole, near, near + 1e-5),
                (&whole, 0.1, near),
                (&two, 0.1, near),
                (&two, 0.1, 0.9),
            ] {
                let back = c.reversed();
                for (c, from, end, x) in [(c, from, end, 1.0), (&back, -end, -from, -1.0)] {
                    let over = Extent1d::new(from, end).unwrap();
                    let (new, off) = leaving(c, over, Vec3::new(x, 0.0, 0.0), 1e-7).unwrap();
                    assert!(off < tight, "{from} {end}: {off}");
                    for k in 0..=8 {
                        let t = (from + (end - from) * f64::from(k) / 8.0).min(end);
                        let side = if k == 0 { Side::Above } else { Side::Below };
                        let far = exactly_apart(&new, c, t, side);
                        assert!(far <= off, "{from} {end}, {t}: {far} past {off}");
                    }
                }
            }
        }
    }
}
