// Written for solidcorex. Apache-2.0.
//! How far a net's normals lean from a direction over one piece, enclosed however small the
//! lean is (row `PF6826`, [`Surface::normal_within`](crate::Surface::normal_within)).
//!
//! For any partials `a = S_u`, `b = S_v` and direction `d`, `(a x b) x d = b (a . d) - a (b . d)`
//! and `(a x b) . d` is the triple product, so the tangent of the angle between the normal and
//! `d` is `|b (a . d) - a (b . d)| / (a x b) . d`. The small numbers are `a . d` and `b . d`:
//! each is enclosed from the control points' differences along `d`, not from a box of `a`,
//! which would lose what its components share.
//!
//! Every step is in intervals from the stored control points on, so nothing is rounded before
//! it is enclosed. A difference of two control points carries its own rounding only. A net fine
//! beside its distance from the origin, whose differences do not say how it leans, comes out
//! wide, and is not proved.
//!
//! A rational net `A / w` is read about one of its own points `c`: with `B = A - c w`,
//! `w^2 S_u = B_u w - B w_u`, and the factor `w^2` is positive wherever `w` is not nothing. `B` is
//! small near `c`, so its products carry the piece's size and not its place.
//!
//! The range of a derivative over the piece is the hull of its Bezier ordinates there, the
//! blossoms of its own control points (differences first, then blossoms, so a short piece costs
//! no accuracy).

use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// Whether every normal of `n` over `r`, a box inside one knot span each way, is proved within
/// `angle` (radians, under a quarter turn) of `d`. `false` where it is not proved.
pub(crate) fn leans_within(n: &NurbsSurface<3>, r: Extent2d, d: Vec3, angle: f64) -> bool {
    lean(n, r, d).is_some_and(|most| most <= angle)
}

/// The most any normal of `n` over `r` leans from `d`; `None` where no bound is proved.
fn lean(n: &NurbsSurface<3>, r: Extent2d, d: Vec3) -> Option<f64> {
    let [a, b] = partials(n, r, d)?;
    let across = (b.v.map(|x| x * a.along) - a.v.map(|x| x * b.along))
        .norm()
        .hi;
    let along = a.v.cross(b.v).dot(d.map(Ivl::from)).lo;
    if !(across.is_finite() && along.is_finite() && along > f64::MIN_POSITIVE / f64::EPSILON) {
        return None;
    }
    let ratio = (Ivl::from(across) / Ivl::from(along)).hi;
    let most = fmath::atan(ratio) * (1.0 + gamma(8));
    most.is_finite().then_some(most)
}

/// A vector over a piece: its components, and its product with the direction asked about.
struct Ranged {
    v: Vec3<Ivl>,
    along: Ivl,
}

/// A positive multiple, the same at each point for both, of the partials `S_u` and `S_v` over
/// `r`.
fn partials(n: &NurbsSurface<3>, r: Extent2d, d: Vec3) -> Option<[Ranged; 2]> {
    let piece = Piece::new(n, r)?;
    let (at, w) = match (n.weighted_points(), n.weights()) {
        (Some(at), Some(w)) => (at, Some(w)),
        _ => (n.points(), None),
    };
    let c = Vec3::from_array(*n.points().get(piece.first[0], piece.first[1])?);
    // the control points about `c`, homogeneous, each with its part along `d`
    let mut net: [Vec<Ivl>; 5] = core::array::from_fn(|_| Vec::new());
    for i in 0..=piece.degree[0] {
        for j in 0..=piece.degree[1] {
            let [i, j] = [piece.first[0] + i, piece.first[1] + j];
            let p = Vec3::from_array(*at.get(i, j)?).map(Ivl::from);
            let w = match w {
                Some(w) => Ivl::from(*w.get(i, j)?),
                None => Ivl::from(1.0),
            };
            let b = p - c.map(|c| {
                if w == Ivl::from(1.0) {
                    Ivl::from(c)
                } else {
                    w * Ivl::from(c)
                }
            });
            let along = b.dot(d.map(Ivl::from));
            for (to, x) in net.iter_mut().zip([b.x, b.y, b.z, along, w]) {
                to.push(x);
            }
        }
    }
    let [x, y, z, along, weight] = &net;
    let over = |by: [bool; 2]| -> Option<Ranged> {
        let v = Vec3::new(
            piece.range(x, by)?,
            piece.range(y, by)?,
            piece.range(z, by)?,
        );
        let along = piece.range(along, by)?;
        Some(Ranged { v, along })
    };
    let [u, v] = [over([true, false])?, over([false, true])?];
    if w.is_none() {
        return Some([u, v]);
    }
    let whole = over([false, false])?;
    let w0 = piece.range(weight, [false, false])?;
    if !(w0.lo > 0.0 || w0.hi < 0.0) {
        return None;
    }
    let turned = |a: &Ranged, by: [bool; 2]| -> Option<Ranged> {
        let dw = piece.range(weight, by)?;
        Some(Ranged {
            v: a.v.map(|x| x * w0) - whole.v.map(|x| x * dw),
            along: a.along * w0 - whole.along * dw,
        })
    };
    Some([turned(&u, [true, false])?, turned(&v, [false, true])?])
}

/// A box of one knot span each way, with what its polynomials are made of.
struct Piece<'a> {
    knots: [&'a [f64]; 2],
    degree: [usize; 2],
    /// The knot span each way, and the first control point that acts on it.
    span: [usize; 2],
    first: [usize; 2],
    /// The box, each way.
    over: [[f64; 2]; 2],
}

impl<'a> Piece<'a> {
    /// `r` on `n`; `None` where it is not inside one span each way.
    fn new(n: &'a NurbsSurface<3>, r: Extent2d) -> Option<Self> {
        let over = [[r.min().x, r.max().x], [r.min().y, r.max().y]];
        let side = |axis: ParamAxis, [lo, hi]: [f64; 2]| {
            let kv = n.knot_vector(axis);
            let span = kv.span(0.5 * (lo + hi), Approach::Above).ok()?;
            let inside = *kv.knots().get(span)? <= lo && hi <= *kv.knots().get(span + 1)?;
            inside.then_some((kv.knots(), kv.degree(), span))
        };
        let [u, v] = over;
        let (ku, p, su) = side(ParamAxis::U, u)?;
        let (kv, q, sv) = side(ParamAxis::V, v)?;
        Some(Self {
            knots: [ku, kv],
            degree: [p, q],
            span: [su, sv],
            first: [su.checked_sub(p)?, sv.checked_sub(q)?],
            over,
        })
    }

    /// The range over the box of the polynomial with the ordinates `net` (this piece's, a row
    /// along `v` after another), or of its derivative along each axis `by` names.
    fn range(&self, net: &[Ivl], by: [bool; 2]) -> Option<Ivl> {
        let [ku, kv] = self.knots;
        let [p, q] = self.degree;
        let [su, sv] = self.span;
        let [u, v] = self.over;
        let [du, dv] = by;
        // along `v` first: a row of Bezier ordinates for each row of the net
        let rows: Vec<Vec<Ivl>> = net
            .chunks_exact(q + 1)
            .map(|row| ordinates(row, kv, q, sv, v, dv))
            .collect::<Option<_>>()?;
        let columns = rows.first()?.len();
        let mut out: Option<Ivl> = None;
        for j in 0..columns {
            let column: Vec<Ivl> = rows
                .iter()
                .map(|r| r.get(j).copied())
                .collect::<Option<_>>()?;
            for x in ordinates(&column, ku, p, su, u, du)? {
                out = Some(out.map_or(x, |o| o.hull(x)));
            }
        }
        out.filter(|x| x.is_finite())
    }
}

/// The Bezier ordinates over `over`, inside the span `span` of `knots`, of the spline of degree
/// `p` whose ordinates there are `row`; of its derivative where `derived`.
fn ordinates(
    row: &[Ivl],
    knots: &[f64],
    p: usize,
    span: usize,
    over: [f64; 2],
    derived: bool,
) -> Option<Vec<Ivl>> {
    if !derived {
        return blossoms(row, knots, p, span, over);
    }
    let q = p.checked_sub(1)?;
    // the derivative's ordinates `p (P_(i+1) - P_i) / (U_(i+p+1) - U_(i+1))`, on the knots less
    // the first
    let degree = f64::from(u32::try_from(p).ok()?);
    let differences: Vec<Ivl> = row
        .windows(2)
        .enumerate()
        .map(|(k, w)| {
            let [a, b] = *w else { return None };
            let i = span.checked_sub(p)? + k;
            let step = Ivl::from(*knots.get(i + p + 1)?) - Ivl::from(*knots.get(i + 1)?);
            step.is_positive()
                .then(|| (b - a) * Ivl::from(degree) / step)
        })
        .collect::<Option<_>>()?;
    blossoms(&differences, knots.get(1..)?, q, span.checked_sub(1)?, over)
}

/// The blossoms of the polynomial the spline of degree `p` with the ordinates `row` is on the span
/// `span` of `knots`, at `p - i` times the first and `i` times the second of `over`.
fn blossoms(
    row: &[Ivl],
    knots: &[f64],
    p: usize,
    span: usize,
    [a, b]: [f64; 2],
) -> Option<Vec<Ivl>> {
    (0..=p)
        .map(|i| {
            let mut d = row.to_vec();
            for level in 1..=p {
                let t = Ivl::from(if level <= i { b } else { a });
                // from the span's last knot down, as de Boor's
                let mut next = Vec::with_capacity(d.len());
                for (j, w) in d.windows(2).enumerate() {
                    let [x, y] = *w else { return None };
                    let from = (span + level + j).checked_sub(p)?;
                    let lo = Ivl::from(*knots.get(from)?);
                    let hi = Ivl::from(*knots.get(from + p + 1 - level)?);
                    next.push(x + (y - x) * ((t - lo) / (hi - lo)));
                }
                d = next;
            }
            d.first().copied()
        })
        .collect()
}
