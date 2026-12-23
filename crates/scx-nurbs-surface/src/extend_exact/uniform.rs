// Written for solidcorex. Apache-2.0.
//! Whether one parameter step past a side is one distance all along it (the pin's
//! `surface/extend/uniform.rs`): [`SideRows::is_square_translates`].
//!
//! The rows across a side are one row moved exactly where the surface is `R(r) + T(s)`. Its
//! metric is then `|R'|^2 dr^2 + 2 R' . T' dr ds + |T'|^2 ds^2`, and where every leg of `R` is
//! square to every leg of `T` the cross term is zero: the rows are the surface's shortest paths
//! from the side, so one length on each is one distance from the side. Every continuation
//! ([`SideRows::grown`]) keeps a row's extension in the affine span of the row and commutes
//! with moving the row, so what is proved on the source's net holds past the side.
//!
//! Both are proved exactly, in expansions, so a net that is that but for a rounding (a net turned
//! in space, weighted points stored rounded) is said not to be. For such a net, [`uneven_by`]
//! bounds what it comes to in the distance itself, on the piece the surface was grown by.

use scx_num::certified::UNIT;
use scx_num::eft::two_prod;
use scx_num::expansion::Expansion;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use super::{H, SideRows};
use crate::{Net, NurbsSurface, ParamAxis};

impl SideRows {
    /// Whether the rows across the side are translates of one another, square to the direction
    /// they are moved in: a step past the side is then the same distance across the surface at
    /// every point of it, in every continuity (module docs; the pin's
    /// `rows_are_square_translates`).
    #[must_use]
    pub fn is_square_translates(&self) -> bool {
        let rows = &self.local.rows;
        translates(rows) && square_to_their_translation(rows)
    }
}

/// How far a net is from the rows of one curve `R` moved by vectors `T_i`: its control points
/// (row `i` along the side, `j` across it) read as `R_j + T_i`, `R` the first row and `T_i` the way
/// the first point of row `i` is from the first row's.
struct Moved {
    /// `R_j - R_0`.
    row: Vec<Vec3>,
    /// `T_i`.
    by: Vec<Vec3>,
    /// The farthest a control point is from its `R_j + T_i`, the reading's rounding included, and
    /// with weights how far the stored `w P`, which the surface is evaluated from, is from `P`.
    off: f64,
    /// The most a weight is from its row's times its column's over the first, over that.
    weight_off: f64,
}

impl Moved {
    /// `net`'s, its rows across the side running along `across`; `None` where a weight or a
    /// coordinate is not fit to read.
    fn of(net: &NurbsSurface<3>, across: ParamAxis) -> Option<Self> {
        let (points, weights) = (net.points(), net.weights());
        let (nu, nv) = (points.nrows(), points.ncols());
        let (rows, long) = match across {
            ParamAxis::U => (nv, nu),
            ParamAxis::V => (nu, nv),
        };
        let at = |i: usize, j: usize| {
            let (a, b) = match across {
                ParamAxis::U => (j, i),
                ParamAxis::V => (i, j),
            };
            let w = weights.map_or(Some(1.0), |w| w.get(a, b).copied())?;
            let p = Point3::from_array(*points.get(a, b)?);
            (w.is_finite() && w > 0.0).then_some((p, w))
        };
        let (p00, w00) = at(0, 0)?;
        let row = (0..long)
            .map(|j| at(0, j).map(|(p, _)| p - p00))
            .collect::<Option<Vec<Vec3>>>()?;
        let by = (0..rows)
            .map(|i| at(i, 0).map(|(p, _)| p - p00))
            .collect::<Option<Vec<Vec3>>>()?;
        let (mut off, mut weight_off) = (0.0_f64, 0.0_f64);
        for (i, &t) in by.iter().enumerate() {
            let (_, wi) = at(i, 0)?;
            for j in 0..long {
                let ((p, w), (q, wj)) = (at(i, j)?, at(0, j)?);
                off = off.max(((p - q) - t).length());
                weight_off = weight_off.max(((w * w00) / (wi * wj) - 1.0).abs());
            }
        }
        // each difference and product above rounds once
        let read = 8.0 * UNIT;
        off += read * (longest(&row) + longest(&by));
        if let Some((weights, weighted)) = weights.zip(net.weighted_points()) {
            weight_off += read;
            off += (1.0 + read) * restated(net.points(), weights, weighted)?;
        }
        (off.is_finite() && weight_off < 0.01).then_some(Self {
            row,
            by,
            off,
            weight_off,
        })
    }
}

/// The farthest a stored `w P` is from `w` times the stored `P`, over `w`.
fn restated(points: &Net<[f64; 3]>, weights: &Net<f64>, weighted: &Net<[f64; 3]>) -> Option<f64> {
    let mut most = 0.0_f64;
    for i in 0..points.nrows() {
        for j in 0..points.ncols() {
            let (p, &w, h) = (points.get(i, j)?, weights.get(i, j)?, weighted.get(i, j)?);
            let [(ax, bx), (ay, by), (az, bz)] = p.map(|x| two_prod(x, w));
            let [hx, hy, hz] = *h;
            // `w P` as stored is a rounding of the product, so each first difference is exact
            let apart = Vec3::new((hx - ax) - bx, (hy - ay) - by, (hz - az) - bz);
            most = most.max(apart.length() / w);
        }
    }
    Some(most)
}

fn longest(v: &[Vec3]) -> f64 {
    v.iter().fold(0.0_f64, |m, x| m.max(x.length()))
}

/// Whether `net`'s rows across a side, running along `across`, are one row moved to within
/// `slack` in place: what [`uneven_by`] could bound by `slack` at the best, read before anything
/// is grown.
#[must_use]
pub fn rows_moved_within(net: &NurbsSurface<3>, across: ParamAxis, slack: f64) -> bool {
    Moved::of(net, across).is_some_and(|m| m.off + m.weight_off * longest(&m.row) <= slack)
}

/// How far the distance across the surface `strip` from one of its sides to the opposite one can
/// be, at any point of either, from the length of any of its rows across, which run along `across`
/// (`strip`: the piece a surface was grown by). `None` where nothing is bounded, or where the first
/// row's polygon is short of `least`: its points then round together, and what is read is not it.
///
/// With `e` how far a control point is from `R_j + T_i` ([`Moved`]) and `m` the same of the weights,
/// `D` the reach of `R` and `F` of the `T_i`, `n` the points of a row:
///
/// - **The rows' lengths.** The row at any place along the side is `R` moved by one vector, its
///   control points off by at most `e' = e + 2.1 m F` (a mean of the `T_i` by weights `m` apart) and
///   its weights by `m`. A rational curve with positive weights is no longer than its polygon, so
///   what is added to `R` has a length of at most `(n - 1)(2 e' + 8 m D)`, and no row's length is
///   farther than that from `R`'s.
/// - **The shortest way.** Every point of the strip is within `e + 2.1 m (D + F)` of `R(r) + T`,
///   `T` in the hull of the `T_i`. See it along the directions square to the longest `T_i` (rows that
///   bend, moved along a line), or along the longest leg of `R` only (straight rows, moved round a
///   bend): a way across from the one side to the other is then a curve within
///   `b`, that and the most any `T_i` shows, of what `R` shows, in order. Such a curve is no shorter
///   than `R` shows less `b (2 + K)`, `K` the turning of `R` as seen: sum its chords between its
///   first passings of `r_0 < r_1 < ...` along the unit chords of `R`, and take the sum of the `b`
///   terms by parts. `K` is at most the control polygon's turning, as a plane crosses the curve no
///   oftener than it. What `R` does not show is at most what its polygon's legs do not.
///
/// Linear in every error, with no allowance: a net as uneven as its rounding gives a bound as small as
/// that, wherever it stands, and a coordinate all its points share adds nothing.
#[must_use]
pub fn uneven_by(strip: &NurbsSurface<3>, across: ParamAxis, least: f64) -> Option<f64> {
    let m = Moved::of(strip, across)?;
    let (reach, far) = (longest(&m.row), longest(&m.by));
    let legs: Vec<Vec3> = m
        .row
        .iter()
        .zip(m.row.iter().skip(1))
        .map(|(&a, &b)| b - a)
        .collect();
    if legs.iter().map(|l| l.length()).sum::<f64>() < least {
        return None;
    }
    let count = legs.iter().fold(0.0, |n, _| n + 1.0);
    let rows = count * (2.0 * (m.off + 2.1 * m.weight_off * far) + 8.0 * m.weight_off * reach);
    let place = m.off + 2.1 * m.weight_off * (reach + far);
    let farthest = |v: &[Vec3]| {
        v.iter()
            .copied()
            .max_by(|a, b| a.length().total_cmp(&b.length()))
            .and_then(Vec3::normalized)
            .map(UnitVec3::as_vec)
    };
    let along = |a: Vec3, x: Vec3| a * x.dot(a);
    let square = |a: Vec3, x: Vec3| x - a * x.dot(a);
    // what is lost of a way across, seen by `shows` (and not by `hides`)
    let lost = |shows: &dyn Fn(Vec3) -> Vec3, hides: &dyn Fn(Vec3) -> Vec3| -> f64 {
        let seen: Vec<Vec3> = legs
            .iter()
            .filter_map(|&l| shows(l).normalized())
            .map(UnitVec3::as_vec)
            .collect();
        // an angle is at most pi / 2 times its chord
        let turning = seen
            .iter()
            .zip(seen.iter().skip(1))
            .map(|(&a, &b)| (b - a).length())
            .sum::<f64>()
            * core::f64::consts::FRAC_PI_2;
        let apart = m.by.iter().fold(0.0_f64, |x, &t| x.max(shows(t).length()));
        let hidden = legs.iter().map(|&l| hides(l).length()).sum::<f64>();
        (place + apart) * (2.0 + turning) + hidden
    };
    let bent = farthest(&m.by).map(|a| lost(&|x| square(a, x), &|x| along(a, x)));
    let straight = farthest(&m.row).map(|a| lost(&|x| along(a, x), &|x| square(a, x)));
    let least = match (bent, straight) {
        (Some(a), Some(b)) => a.min(b),
        (a, b) => a.or(b)?,
    };
    let all = 2.0 * rows + least;
    all.is_finite().then_some(all)
}

/// Whether every leg of the row `points` with `weights` (from its first point to each other)
/// is square to `along`, proved exactly: the curve lies in a plane square to `along`, so its
/// extrusion along it has square rows both ways (the pin's `legs_square_to` on a generator's
/// own net).
#[must_use]
pub fn square_to(points: &[[f64; 3]], along: [f64; 3]) -> bool {
    let finite = |p: &[f64; 3]| p.iter().all(|x| x.is_finite());
    let Some((first, rest)) = points.split_first() else {
        return false;
    };
    finite(first)
        && finite(&along)
        && rest.iter().all(|p| {
            finite(p)
                && first
                    .iter()
                    .zip(p)
                    .zip(along)
                    .fold(Expansion::default(), |sum, ((&a, &b), t)| {
                        sum.add(&Expansion::difference(b, a).mul(&Expansion::of(t)))
                    })
                    .sign()
                    == 0
        })
}

/// `a b c d`, exactly.
fn product4(a: f64, b: f64, c: f64, d: f64) -> Expansion {
    let of = Expansion::of;
    of(a).mul(&of(b)).mul(&of(c)).mul(&of(d))
}

/// `a b - c d`, exactly.
fn cross_diff(a: f64, b: f64, c: f64, d: f64) -> Expansion {
    let of = Expansion::of;
    of(a).mul(&of(b)).sub(&of(c).mul(&of(d)))
}

/// Whether every coordinate of `h` is finite and its weight positive.
fn proper(h: &H) -> bool {
    h.iter().all(|x| x.is_finite()) && h[3] > 0.0
}

/// Whether `rows` (homogeneous, each along the extended direction) are one row moved in 3D and
/// weighted as one (the pin's `translates`): every row as long as the first, every weight
/// positive, each row's weights the first's times one factor (`w_ij w_00 = w_i0 w_0j`), and
/// each point the first row's moved by the vector its first point is (`P_ij - P_0j = P_i0 -
/// P_00`, decided times the four weights).
fn translates(rows: &[Vec<H>]) -> bool {
    let Some((first, rest)) = rows.split_first() else {
        return false;
    };
    let Some(&h00) = first.first() else {
        return false;
    };
    if !first.iter().all(proper) {
        return false;
    }
    let w00 = h00[3];
    rest.iter().all(|row| {
        let Some(&hi0) = row.first() else {
            return false;
        };
        let wi0 = hi0[3];
        row.len() == first.len()
            && row.iter().all(proper)
            && row.iter().zip(first).all(|(&hij, &h0j)| {
                let (wij, w0j) = (hij[3], h0j[3]);
                cross_diff(wij, w00, wi0, w0j).sign() == 0
                    && hij
                        .into_iter()
                        .zip(h0j)
                        .zip(hi0.into_iter().zip(h00))
                        .take(3)
                        .all(|((pij, p0j), (pi0, p00))| {
                            let moved =
                                product4(pij, w0j, wi0, w00).sub(&product4(p0j, wij, wi0, w00));
                            let by =
                                product4(pi0, wij, w0j, w00).sub(&product4(p00, wij, w0j, wi0));
                            moved.sub(&by).sign() == 0
                        })
            })
    })
}

/// Whether every leg of the first of `rows` is square to the vector each other row is moved by
/// (the pin's `square_to_their_translation`): `(P_0k - P_00) . (P_i0 - P_00) = 0` for every
/// point `k` of the first row and every row `i`, decided times the positive weights.
fn square_to_their_translation(rows: &[Vec<H>]) -> bool {
    let Some((first, rest)) = rows.split_first() else {
        return false;
    };
    let Some(&h00) = first.first() else {
        return false;
    };
    let legs: Vec<[Expansion; 3]> = first.iter().skip(1).map(|&h| from(h00, h)).collect();
    rest.iter().all(|row| {
        row.first().is_some_and(|&h| {
            let t = from(h00, h);
            legs.iter().all(|leg| {
                leg.iter()
                    .zip(&t)
                    .fold(Expansion::default(), |sum, (a, b)| sum.add(&a.mul(b)))
                    .sign()
                    == 0
            })
        })
    })
}

/// The point of `h` less that of `h0`, times both weights, exactly (the pin's `from_first`).
fn from(h0: H, h: H) -> [Expansion; 3] {
    let ([x0, y0, z0, w0], [x, y, z, w]) = (h0, h);
    [(x, x0), (y, y0), (z, z0)].map(|(a, a0)| cross_diff(w0, a, w, a0))
}

#[cfg(test)]
mod tests {
    //! The pin's own tests (`surface/extend/uniform.rs`, solidcore#33017).
    use super::{
        H, rows_moved_within, square_to, square_to_their_translation, translates, uneven_by,
    };
    use crate::{Net, NurbsSurface, ParamAxis};
    use scx_nurbs::KnotVector;

    fn row(points: &[[f64; 3]], w: &[f64]) -> Vec<H> {
        points
            .iter()
            .zip(w)
            .map(|(p, &w)| [p[0] * w, p[1] * w, p[2] * w, w])
            .collect()
    }

    const BENT: [[f64; 3]; 3] = [[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 2.0, 0.25]];
    const QUARTER: [[f64; 3]; 3] = [[2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]];

    fn moved(p: [[f64; 3]; 3], by: [f64; 3]) -> [[f64; 3]; 3] {
        p.map(|q| [q[0] + by[0], q[1] + by[1], q[2] + by[2]])
    }

    #[test]
    fn rows_moved_by_one_vector_are_translates() {
        let w = [1.0; 3];
        let rows = [
            row(&BENT, &w),
            row(&moved(BENT, [0.0, 0.0, 3.0]), &w),
            row(&moved(BENT, [0.5, -1.0, 6.0]), &w),
        ];
        assert!(translates(&rows));
    }

    /// Two lines up z, at (0.1, 0.7) and (0.3, 0.2): the differences round, but each point of
    /// the second is the first's moved by the same vector.
    #[test]
    fn rows_whose_differences_round_are_still_translates() {
        let a = row(&[[0.1, 0.7, 0.0], [0.1, 0.7, 30.0]], &[1.0; 2]);
        let b = row(&[[0.3, 0.2, 0.0], [0.3, 0.2, 30.0]], &[1.0; 2]);
        assert!(translates(&[a, b]));
    }

    #[test]
    fn rational_rows_with_one_weight_row_moved_are_translates() {
        let w = [1.0, 0.5, 1.0];
        let up = moved(QUARTER, [0.0, 0.0, 4.0]);
        assert!(translates(&[row(&QUARTER, &w), row(&up, &w)]));
    }

    /// The second row's homogeneous points are the moved first's times 2.
    #[test]
    fn rows_weighted_as_one_are_translates() {
        let up = moved(QUARTER, [0.0, 0.0, 4.0]);
        let (a, b) = (row(&QUARTER, &[1.0, 0.5, 1.0]), row(&up, &[2.0, 1.0, 2.0]));
        assert!(translates(&[a, b]));
    }

    /// A quarter circle in z = 0 moved up z is square; moved up z and along x, at a slant.
    #[test]
    fn rows_moved_square_to_their_legs_are_square() {
        let w = [1.0, 0.5, 1.0];
        let a = row(&QUARTER, &w);
        let up = row(&moved(QUARTER, [0.0, 0.0, 4.0]), &w);
        assert!(square_to_their_translation(&[a.clone(), up]));
        let slant = row(&moved(QUARTER, [1.0, 0.0, 4.0]), &w);
        assert!(translates(&[a.clone(), slant.clone()]));
        assert!(!square_to_their_translation(&[a, slant]));
        assert!(square_to(&QUARTER, [0.0, 0.0, 20.0]));
        assert!(!square_to(&QUARTER, [1.0, 0.0, 2.0]));
    }

    #[test]
    fn rows_with_other_weights_are_not_translates() {
        let up = moved(QUARTER, [0.0, 0.0, 4.0]);
        let (a, b) = (row(&QUARTER, &[1.0, 0.5, 1.0]), row(&up, &[1.0, 0.75, 1.0]));
        assert!(!translates(&[a, b]));
    }

    #[test]
    fn a_point_one_ulp_off_is_not_a_translate() {
        let a = row(&BENT, &[1.0; 3]);
        let mut b = row(&moved(BENT, [0.0, 0.0, 3.0]), &[1.0; 3]);
        b[1][1] = b[1][1].next_up();
        assert!(!translates(&[a, b]));
    }

    #[test]
    fn rows_that_turn_are_not_translates() {
        let a = row(&[[1.0, 0.0, 0.0], [1.0, 0.0, 1.0]], &[1.0; 2]);
        let b = row(&[[0.0, 1.0, 0.0], [0.0, 1.0, 2.0]], &[1.0; 2]);
        assert!(!translates(&[a, b]));
    }

    #[test]
    fn rows_of_other_lengths_are_not_translates() {
        let a = row(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], &[1.0; 2]);
        let b = row(
            &[[0.0, 1.0, 0.0], [1.0, 1.0, 0.0], [2.0, 1.0, 0.0]],
            &[1.0; 3],
        );
        assert!(!translates(&[a, b]));
    }

    /// The net of `rows` (each across the side), of the least degrees that take its points, at
    /// most 2, clamped over `[0, 1]`.
    fn net(rows: &[Vec<[f64; 3]>], weights: Option<&[f64]>) -> NurbsSurface<3> {
        let knots = |n: usize| {
            let p = (n - 1).min(2);
            KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap()
        };
        let (n, long) = (rows.len(), rows[0].len());
        let net = Net::new(n, long, rows.concat()).unwrap();
        let w = weights.map(|w| Net::new(n, long, w.repeat(n)).unwrap());
        NurbsSurface::new(knots(n), knots(long), net, w).unwrap()
    }

    /// `p` turned by two angles whose sines round, and moved.
    fn placed(p: [f64; 3]) -> [f64; 3] {
        let ([x, y, z], (s, c)) = (p, (0.6_f64.sqrt(), 0.4_f64.sqrt()));
        let (x, y) = (c * x - s * y, s * x + c * y);
        let (y, z) = (c * y - s * z, s * y + c * z);
        [x + 0.1, y - 7.3, z + 2.9]
    }

    /// Row `PF6493`, review 1222mR: the rows (0, 0, z), (0, .001, z) and (10, 0, z), (10, .001005, z)
    /// are 5e-6 apart in length, whatever `z` is, both ways round.
    #[test]
    fn rows_of_two_lengths_are_as_uneven_wherever_they_stand() {
        for z in [0.0, 1e3, 1e9] {
            let long = [
                vec![[0.0, 0.0, z], [10.0, 0.0, z]],
                vec![[0.0, 0.001, z], [10.0, 0.001_005, z]],
            ];
            let short = [
                vec![[0.0, 0.0, z], [0.0, 0.001, z]],
                vec![[10.0, 0.0, z], [10.0, 0.001_005, z]],
            ];
            for rows in [long, short] {
                let n = net(&rows, None);
                let by = uneven_by(&n, ParamAxis::V, 0.0).unwrap();
                assert!((5e-6..1e-4).contains(&by), "{by} at {z}");
                assert!(!rows_moved_within(&n, ParamAxis::V, 1e-9), "{z}");
            }
        }
    }

    /// Row `PF6493`: a quarter circle weighted 1, cos 45, 1 moved 10 square to itself, turned in
    /// space so that every coordinate rounds: even to its rounding, taken along the arc and along
    /// the lines. Moved 1e-6 out of square it is not even along the arc: the ways across are
    /// shorter than the rows; and one point off by 1e-6 is no less.
    #[test]
    fn a_turned_arch_is_even_to_its_rounding_both_ways() {
        let w = [1.0, std::f64::consts::FRAC_1_SQRT_2, 1.0];
        let arch = |lean: f64, off: f64| {
            let mut up = moved(QUARTER, [lean, 0.0, 10.0]);
            up[1][1] += off;
            [QUARTER.map(placed).to_vec(), up.map(placed).to_vec()]
        };
        let by = |rows: &[Vec<[f64; 3]>], w: Option<&[f64]>, axis: ParamAxis| {
            uneven_by(&net(rows, w), axis, 0.0).unwrap()
        };
        let along_arc = by(&arch(0.0, 0.0), Some(&w), ParamAxis::V);
        assert!(along_arc < 1e-12, "{along_arc}");
        let up = arch(0.0, 0.0);
        let lines: Vec<Vec<[f64; 3]>> = (0..3).map(|j| vec![up[0][j], up[1][j]]).collect();
        let along_lines = by(&lines, None, ParamAxis::V);
        assert!(along_lines < 1e-12, "{along_lines}");
        for rows in [arch(1e-6, 0.0), arch(0.0, 1e-6)] {
            let b = by(&rows, Some(&w), ParamAxis::V);
            assert!((1e-7..1e-4).contains(&b), "{b}");
        }
    }

    /// Row `PF6493`, review 1222sE: the surface is evaluated from the stored `w P`. At `K = 0.6 2^30`
    /// the points of these rows are one row moved by 1, but `5 K` rounds by `2^-23`: no less uneven
    /// than a fifth of that.
    #[test]
    fn weighted_points_stored_rounded_are_uneven_by_it() {
        let far = 0.6 * 1_073_741_824.0;
        let row = |y: f64| [-1.0, 0.0, 1.0].map(|z| [1.0, y, z / 8192.0]).to_vec();
        let n = net(&[row(far), row(far + 1.0)], Some(&[1.0, 1.0, 5.0]));
        assert_eq!(
            n.weighted_points().unwrap().get(0, 2).unwrap()[1],
            3_221_225_472.0
        );
        let by = uneven_by(&n, ParamAxis::V, 0.0).unwrap();
        assert!((0.2 / 8_388_608.0..1e-5).contains(&by), "{by}");
    }

    /// Weights that differ from row to row by a millionth are as uneven as that.
    #[test]
    fn rows_weighted_apart_are_uneven_by_it() {
        let w = [1.0, 0.7, 1.0, 1.0, 0.7 * (1.0 + 1e-6), 1.0];
        let up = moved(QUARTER, [0.0, 0.0, 10.0]);
        let points = Net::new(2, 3, [QUARTER.to_vec(), up.to_vec()].concat()).unwrap();
        let one = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let two = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let weights = Net::new(2, 3, w.to_vec()).unwrap();
        let n = NurbsSurface::new(one, two, points, Some(weights)).unwrap();
        let by = uneven_by(&n, ParamAxis::V, 0.0).unwrap();
        assert!((1e-6..1e-3).contains(&by), "{by}");
    }
}
