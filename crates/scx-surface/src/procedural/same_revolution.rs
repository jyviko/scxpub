// Written for solidcorex. Apache-2.0.
//! [`same_revolution`]: whether two surfaces of revolution are one surface with one outward
//! side (PF1392).
//!
//! From solidcore at 303f928276: `query::same_surface::same_revolution` with its helpers
//! `resolve_revolution`, `meridian_bounds`, `same_meridian_control_net` and
//! `curve_interval`, and `surface::face_surface::meridian_direction`; the ops wrapper
//! `face_surface::same_revolution` that SolidCraft calls to group faces.
//!
//! | pin | here |
//! |---|---|
//! | `PlacedRevolution` (profile, origin, axis, a rigid matrix, `forward`) | a procedural [`Revolution`]: already in world coordinates; its natural normal `S_u x S_v` stands for `forward` |
//! | `RationalSpline` recognised (`recognise_placed_revolution`), outward parity flipped where recognition reverses the normal | a NURBS net read as a revolution ([`super::revolved`]): turning along `u`, same parametrisation, so no flip; turning along `v`, read swapped and the outward side flipped; its reading gap is taken from the tolerance |
//! | the profile as a record curve, its control points or a conic's five points | the generator as a NURBS curve ([`Revolution::generator_nurbs`]), its control points: the hull holds the curve |
//! | `tol` refused when negative or not finite | a [`Resolution`] |
//! | `Curve::proved_together` | [`Curve::proved_together`] under the caller's budget and stop |
//!
//! The axes are parallel within the pin's `1e-9` of a unit dot product; their drift over the
//! profiles' axial and radial region is taken from the tolerance, and what is left bounds
//! the meridians' gap, each measured from its own axis in one shared half-plane.

use std::sync::Arc;

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::Revolution;
use super::revolved::as_revolution;
use crate::Surface;

/// The pin's bound on `1 - |a . b|` for two axes read as parallel.
const PARALLEL: f64 = 1e-9;

/// Whether `a` and `b` are one surface of revolution within `within`, with one outward
/// side: `a_out` (`b_out`) when the face's outward side is along its surface's natural
/// normal `S_u x S_v`. Each is a procedural revolution or a NURBS net read as one; any other
/// surface is `false`, as is a pair whose axes are not parallel or apart, whose meridians
/// differ, or whose outward sides oppose. The meridians are proved within the tolerance the
/// axes leave: a matching control net at once, else [`Curve::proved_together`].
///
/// # Errors
///
/// [`CurveError::Exhausted`] and [`CurveError::Stopped`] from `budget` and `stop`.
pub fn same_revolution(
    a: &Surface,
    a_out: bool,
    b: &Surface,
    b_out: bool,
    within: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    let tol = within.zone().mm();
    let (Some(ra), Some(rb)) = (as_revolution(a), as_revolution(b)) else {
        return Ok(false);
    };
    // The outward sides as seen on each revolution's own natural normal (the pin's
    // `resolve_revolution`: `out ^ flip`).
    let (a_out, b_out) = (a_out != ra.reversed, b_out != rb.reversed);
    let (gap_a, gap_b) = (ra.gap, rb.gap);
    let (ra, rb) = (ra.revolution, rb.revolution);
    let (Some(pa), Some(pb)) = (ra.generator_nurbs(), rb.generator_nurbs()) else {
        return Ok(false);
    };
    let (axis_a, axis_b) = (ra.axis().as_vec(), rb.axis().as_vec());
    let dot = axis_a.dot(axis_b);
    if dot.abs().is_nan() || dot.abs() <= 1.0 - PARALLEL {
        return Ok(false);
    }
    let flipped = dot < 0.0;
    let axis_b = if flipped { -axis_b } else { axis_b };
    let tol = tol - gap_a - gap_b;
    let (Some(ma), Some(mb)) = (
        Meridian::of(&ra, axis_a, &pa, tol),
        Meridian::of(&rb, axis_b, &pb, tol),
    ) else {
        return Ok(false);
    };
    let Some(axis_mid) = (axis_a + axis_b)
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(false);
    };
    let mid = |m: &Meridian| m.origin + m.axis * (0.5 * (m.h.0 + m.h.1));
    let (oa, ob) = (mid(&ma), mid(&mb));
    let o_mid = oa + (ob - oa) * 0.5;
    let ends = [
        ma.origin + ma.axis * ma.h.0,
        ma.origin + ma.axis * ma.h.1,
        mb.origin + mb.axis * mb.h.0,
        mb.origin + mb.axis * mb.h.1,
    ];
    let heights = ends.map(|p| (p - o_mid).dot(axis_mid));
    let h_min = heights.iter().copied().fold(f64::INFINITY, f64::min);
    let h_max = heights.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    // The point of the axis through `o` along `ax` at height `h` along the mean axis.
    let axis_pt =
        |o: Point3, ax: Vec3, h: f64| o + ax * ((h - (o - o_mid).dot(axis_mid)) / ax.dot(axis_mid));
    let sep = |h: f64| (axis_pt(oa, ma.axis, h) - axis_pt(ob, mb.axis, h)).length();
    let r_max = ma.r_max.max(mb.r_max);
    let drift = sep(h_min).max(sep(h_max)) + ma.axis.cross(mb.axis).length() * r_max;
    if !(drift.is_finite() && drift <= tol) {
        return Ok(false);
    }
    let meridian_tol = (tol - drift).max(0.0);
    // One half-plane (x_ref, axis_mid) at o_mid; each profile placed in it from its own.
    let seed = if axis_mid.x.abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let Some(x_ref) = (seed - axis_mid * seed.dot(axis_mid))
        .normalized()
        .map(scx_num::math::UnitVec3::as_vec)
    else {
        return Ok(false);
    };
    let y_ref = axis_mid.cross(x_ref);
    let place = |m: &Meridian, o: Point3, p: &NurbsCurve<3>| {
        let base = axis_pt(o, m.axis, 0.0);
        let turn = |v: Vec3| x_ref * v.dot(m.e) + y_ref * v.dot(m.y) + axis_mid * v.dot(m.axis);
        let pts = p
            .points()
            .iter()
            .map(|q| (o_mid + turn(Point3::from_array(*q) - base)).to_array())
            .collect();
        NurbsCurve::new(
            p.knot_vector().clone(),
            pts,
            p.weights().map(<[f64]>::to_vec),
        )
        .ok()
    };
    let (Some(ca), Some(cb)) = (place(&ma, oa, &pa), place(&mb, ob, &pb)) else {
        return Ok(false);
    };
    let same_dir = (a_out == b_out) != flipped;
    let (ia, ib) = (ca.domain(), cb.domain());
    let at = |c: &NurbsCurve<3>, t: f64| c.point(t, Approach::Above).ok().map(Point3::from_array);
    let (Some(a0), Some(a1), Some(b0), Some(b1)) = (
        at(&ca, ia.min()),
        at(&ca, ia.max()),
        at(&cb, ib.min()),
        at(&cb, ib.max()),
    ) else {
        return Ok(false);
    };
    let ends_match = if same_dir {
        (a0 - b0).length() <= meridian_tol && (a1 - b1).length() <= meridian_tol
    } else {
        (a0 - b1).length() <= meridian_tol && (a1 - b0).length() <= meridian_tol
    };
    if !ends_match {
        return Ok(false);
    }
    if (a0 - a1).length() <= meridian_tol {
        // A closed meridian: its ends say nothing of its direction; the tangents do.
        let tangent = |c: &NurbsCurve<3>, t: f64| {
            c.derivs::<2>(t, Approach::Above)
                .ok()
                .map(|[_, d]| Vec3::from_array(d))
        };
        let (Some(da), Some(db)) = (tangent(&ca, ia.mid()), tangent(&cb, ib.mid())) else {
            return Ok(false);
        };
        let aligned = da.dot(db);
        if !(if same_dir {
            aligned > 0.0
        } else {
            aligned < 0.0
        }) {
            return Ok(false);
        }
    }
    if same_control_net(&ca, &cb, same_dir, meridian_tol) {
        return Ok(true);
    }
    let (ka, kb) = (Curve::Nurbs(Arc::new(ca)), Curve::Nurbs(Arc::new(cb)));
    ka.proved_together(&ia, &kb, &ib, meridian_tol, &[], budget, stop)
}

/// A revolution's profile in its own meridian half-plane: the plane's radial direction `e`
/// and normal `y`, and the control points' axial range and largest radius.
struct Meridian {
    origin: Point3,
    axis: Vec3,
    e: Vec3,
    y: Vec3,
    h: (f64, f64),
    r_max: f64,
}

impl Meridian {
    /// The pin's `meridian_direction` (the radial direction of the control point farthest
    /// from the axis) and `meridian_bounds` (every control point within `tol` of that
    /// half-plane); `None` where the profile leaves it or a value is not finite.
    fn of(r: &Revolution, axis: Vec3, profile: &NurbsCurve<3>, tol: f64) -> Option<Self> {
        let origin = r.origin();
        let pts: Vec<Vec3> = profile
            .points()
            .iter()
            .map(|q| Point3::from_array(*q) - origin)
            .collect();
        let radial = |d: Vec3| d - axis * d.dot(axis);
        let far = pts
            .iter()
            .map(|&d| radial(d))
            .filter(|r| r.length_squared().is_finite())
            .max_by(|p, q| p.length_squared().total_cmp(&q.length_squared()))?;
        let e = far.normalized()?.as_vec();
        let y = axis.cross(e);
        let (mut h0, mut h1, mut r_max) = (f64::INFINITY, f64::NEG_INFINITY, 0.0_f64);
        for d in pts {
            let (off, rad, h) = (d.dot(y).abs(), d.dot(e), d.dot(axis));
            if !(off <= tol && rad >= -tol) {
                return None;
            }
            h0 = h0.min(h);
            h1 = h1.max(h);
            r_max = r_max.max(rad.max(0.0));
        }
        (h0.is_finite() && h1.is_finite() && r_max.is_finite()).then_some(Self {
            origin,
            axis,
            e,
            y,
            h: (h0, h1),
            r_max,
        })
    }
}

/// Normalised knots, a lower bound on their least stretch that is not empty, and points with
/// weights.
type Net = (Vec<f64>, f64, Vec<(Vec3, f64)>);

/// The pin's `same_meridian_control_net`: the two nets' knots, normalised to `[0, 1]` (one
/// reversed where the meridians run against each other), and their points and weight ratios
/// close enough that the curves are within `tol`.
///
/// The pin allows knots `1e-12` apart and bounds what they do by `degree * gap * span`
/// (docs/12 `pin-same-revolution-knots-in-a-short-stretch`): over a stretch between knots no
/// longer than that the curve depends on the gaps' ratios, and its shape changes by the size
/// of the net. Here, with `d` the most two knots differ, `h` the least stretch that is not
/// empty, `p` the degree and `W` the greatest weight over the least:
/// - Points are paired at one place of one stretch. Each of de Boor's `p` steps mixes
///   neighbours by a ratio `(t - x) / (y - x)`, `y - x >= h`, which the knots move by at most
///   `4 d / h`. So the points' basis values, not negative and of sum 1, move by at most
///   `8 p d / h` in all, and once weighted by at most `16 p d W / h`.
/// - The curve's point is the control points' mean by those, all within `span` of the first
///   one, so it moves by at most `16 p d W span / h`.
///
/// A stretch empty in one net alone is no longer than `2 d` in the other, both its ends moving:
/// `h <= 2 d`. `h` is read off the knots as they are stored, since the normalising may round a
/// short stretch away (four knots about 0 between ends at `2^58` all fall on 0.5).
fn same_control_net(a: &NurbsCurve<3>, b: &NurbsCurve<3>, same_dir: bool, tol: f64) -> bool {
    let unpack = |c: &NurbsCurve<3>| -> Option<Net> {
        let k = c.knots();
        let (&k0, &k1) = (k.first()?, k.last()?);
        let span = k1 - k0;
        if !(span.is_finite() && span > 0.0) {
            return None;
        }
        let w = |i: usize| c.weights().map_or(Some(1.0), |w| w.get(i).copied());
        let pts = c
            .points()
            .iter()
            .enumerate()
            .map(|(i, p)| Some((Vec3::from_array(*p), w(i)?)))
            .collect::<Option<Vec<_>>>()?;
        // The difference of two unequal knots is not 0 and off by a rounding, as the range is.
        let least = k
            .windows(2)
            .filter_map(|w| match w {
                [x, y] if y > x => Some(y - x),
                _ => None,
            })
            .fold(span, f64::min);
        let stretch = least / span * (1.0 - 8.0 * f64::EPSILON);
        Some((k.iter().map(|&t| (t - k0) / span).collect(), stretch, pts))
    };
    let (Some((ka, ha, pa)), Some((mut kb, hb, mut pb))) = (unpack(a), unpack(b)) else {
        return false;
    };
    if !same_dir {
        kb.reverse();
        for t in &mut kb {
            *t = 1.0 - *t;
        }
        pb.reverse();
    }
    if ka.len() != kb.len() || pa.len() != pb.len() || pa.is_empty() {
        return false;
    }
    // One knot vector is read alike in both; else the normalising rounds too.
    let knot_gap = if same_dir && a.knots() == b.knots() {
        0.0
    } else {
        let gap = ka.iter().zip(&kb).map(|(x, y)| (x - y).abs());
        gap.fold(0.0_f64, f64::max) + 8.0 * f64::EPSILON
    };
    // (a net run backwards has the same stretches)
    let stretch = ha.min(hb);
    let (Some(&(p0, wa0)), Some(&(_, wb0))) = (pa.first(), pb.first()) else {
        return false;
    };
    if !(wa0 > 0.0 && wb0 > 0.0) {
        return false;
    }
    let (mut pt_gap, mut weight_gap, mut span) = (0.0_f64, 0.0_f64, 0.0_f64);
    let (mut light, mut heavy) = (f64::INFINITY, 0.0_f64);
    for (&(p, wa), &(q, wb)) in pa.iter().zip(&pb) {
        let (ra, rb) = (wa / wa0, wb / wb0);
        let least = ra.min(rb);
        if !(least.is_finite() && least > 0.0) {
            return false;
        }
        (light, heavy) = (light.min(least), heavy.max(ra.max(rb)));
        pt_gap = pt_gap.max((p - q).length());
        weight_gap = weight_gap.max((ra - rb).abs() / least);
        span = span.max((p - p0).length()).max((q - p0).length());
    }
    #[allow(clippy::cast_precision_loss)]
    let degree = ka.len().saturating_sub(pa.len() + 1).max(1) as f64;
    let knots = if knot_gap == 0.0 {
        0.0
    } else if stretch >= f64::MIN_POSITIVE {
        16.0 * degree * (knot_gap / stretch) * (heavy / light)
    } else {
        // No stretch is bounded away from 0.
        return false;
    };
    let param = span * (2.0 * weight_gap + knots);
    param.is_finite() && pt_gap.is_finite() && pt_gap + param <= tol
}
