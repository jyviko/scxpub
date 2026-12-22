// Written for solidcorex. Apache-2.0.
//! Whether a curve's point and a NURBS surface's are within a tolerance of each other, decided
//! exactly (PF6533): for a pair whose enclosures leave it open, which includes every pair
//! exactly the tolerance apart.

use core::cmp::Ordering;

use scx_curve::Curve;
use scx_num::rational::Rational;
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// A homogeneous point `(w x, w y, w z, w)`.
type Hom = [Rational; 4];

/// Whether `c` at `t` lies within `tol` of `n` at `uv`, the points being those the two stand
/// for at these parameters in exact arithmetic, with no rounding: a line's `o + t d`, and de
/// Boor's recurrence on the homogeneous net. `None` where that is not to be had: another kind
/// of curve (its points are not rational in its numbers), or a number past the bound of
/// [`Rational`].
// perf: some `degree^2` exact operations a direction, only for a pair the enclosures leave open.
pub(super) fn is_within(
    c: &Curve,
    t: f64,
    n: &NurbsSurface<3>,
    uv: Point2,
    tol: f64,
) -> Option<bool> {
    let [sx, sy, sz, sw] = surface_point(n, uv)?;
    let [cx, cy, cz, cw] = curve_point(c, t)?;
    let w = sw.checked_mul(&cw)?;
    if w.is_zero() {
        return None;
    }
    let mut gap = Rational::zero();
    for (s, c) in [(sx, cx), (sy, cy), (sz, cz)] {
        let d = s.checked_mul(&cw)?.checked_sub(&c.checked_mul(&sw)?)?;
        gap = gap.checked_add(&d.checked_mul(&d)?)?;
    }
    let reach = exact(tol)?.checked_mul(&w)?;
    Some(gap.checked_cmp(&reach.checked_mul(&reach)?)? != Ordering::Greater)
}

fn exact(x: f64) -> Option<Rational> {
    Rational::from_f64(x).ok()
}

/// The homogeneous point of the control point `p` (`w P` where `w` is given).
fn pole(p: [f64; 3], w: Option<f64>) -> Option<Hom> {
    let [x, y, z] = p;
    Some([exact(x)?, exact(y)?, exact(z)?, exact(w.unwrap_or(1.0))?])
}

fn curve_point(c: &Curve, t: f64) -> Option<Hom> {
    match c {
        Curve::Line(l) => {
            let (o, d, t) = (l.origin(), l.direction(), exact(t)?);
            let at = |o: f64, d: f64| exact(o)?.checked_add(&t.checked_mul(&exact(d)?)?);
            Some([at(o.x, d.x)?, at(o.y, d.y)?, at(o.z, d.z)?, Rational::one()])
        }
        Curve::Nurbs(n) => {
            let (kv, side) = (n.knot_vector(), Approach::Above);
            let first = kv.span(t, side).ok()?.checked_sub(kv.degree())?;
            let poles = (first..=first + kv.degree())
                .map(|i| match n.weighted_points().zip(n.weights()) {
                    Some((wp, w)) => pole(*wp.get(i)?, Some(*w.get(i)?)),
                    None => pole(*n.points().get(i)?, None),
                })
                .collect::<Option<Vec<_>>>()?;
            de_boor(kv, t, side, poles)
        }
        _ => None,
    }
}

fn surface_point(n: &NurbsSurface<3>, uv: Point2) -> Option<Hom> {
    let side = Approach::Above;
    let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
    let i0 = ku.span(uv.x, side).ok()?.checked_sub(ku.degree())?;
    let j0 = kv.span(uv.y, side).ok()?.checked_sub(kv.degree())?;
    let at = |i: usize, j: usize| match n.weighted_points().zip(n.weights()) {
        Some((wp, w)) => pole(*wp.get(i, j)?, Some(*w.get(i, j)?)),
        None => pole(*n.points().get(i, j)?, None),
    };
    let rows = (i0..=i0 + ku.degree())
        .map(|i| {
            let row = (j0..=j0 + kv.degree())
                .map(|j| at(i, j))
                .collect::<Option<Vec<_>>>()?;
            de_boor(kv, uv.y, side, row)
        })
        .collect::<Option<Vec<_>>>()?;
    de_boor(ku, uv.x, side, rows)
}

/// The point at `t` of the span holding it whose `degree + 1` poles are `d`, by de Boor's
/// recurrence: `d_i <- (1 - a) d_(i-1) + a d_i`, `a = (t - U_i) / (U_(i+p-r+1) - U_i)`.
fn de_boor(kv: &KnotVector, t: f64, side: Approach, mut d: Vec<Hom>) -> Option<Hom> {
    let p = kv.degree();
    let first = kv.span(t, side).ok()?.checked_sub(p)?;
    let (at, one) = (exact(t)?, Rational::one());
    let knot = |i: usize| exact(*kv.knots().get(i)?);
    for r in 1..=p {
        for j in (r..=p).rev() {
            let lo = knot(first + j)?;
            let width = knot(first + j + p + 1 - r)?.checked_sub(&lo)?;
            let a = at.checked_sub(&lo)?.checked_div(&width)?;
            let b = one.checked_sub(&a)?;
            let mut next = d.get(j)?.clone();
            for (x, y) in next.iter_mut().zip(d.get(j - 1)?) {
                *x = x.checked_mul(&a)?.checked_add(&y.checked_mul(&b)?)?;
            }
            *d.get_mut(j)? = next;
        }
    }
    d.pop()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_curve::Line;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs_surface::Net;

    use super::*;

    /// A biquadratic patch over two spans of `u`, polynomial and with weights all 2, whose
    /// control points stand at the knots' averages (so `x = u`, `y = v`) in the plane `z = 1`:
    /// a point `tol` over any `uv` of short doubles is exactly `tol` off it, and one an ulp
    /// higher is farther.
    #[test]
    fn a_point_one_tolerance_off_is_within_it_and_one_ulp_more_is_not() {
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut net = Vec::new();
        for u in [0.0, 0.25, 0.75, 1.0] {
            for v in [0.0, 0.5, 1.0] {
                net.push([u, v, 1.0]);
            }
        }
        let tol = scx_num::fmath::powi(2.0, -20);
        for weights in [None, Some(vec![2.0; 12])] {
            let weights = weights.map(|w| Net::new(4, 3, w).unwrap());
            let net = Net::new(4, 3, net.clone()).unwrap();
            let n = NurbsSurface::new(ku.clone(), kv.clone(), net, weights).unwrap();
            for uv in [
                Point2::new(0.0, 0.0),
                Point2::new(0.375, 0.25),
                Point2::new(0.5, 0.5),
                Point2::new(0.875, 0.75),
                Point2::new(1.0, 1.0),
            ] {
                for (z, want) in [(1.0 + tol, true), ((1.0 + tol).next_up(), false)] {
                    let o = Point3::new(uv.x, uv.y, z);
                    let c = Curve::Line(Line::new(o, Vec3::new(1.0, 0.0, 1.0)).unwrap());
                    assert_eq!(is_within(&c, 0.0, &n, uv, tol), Some(want), "{uv:?} {z:e}");
                }
            }
        }
    }
}
