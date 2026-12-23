// Written for solidcorex. Apache-2.0.
//! A two-fin circle edge about the axis its faces turn about (PF5220, not the pin's: the pin
//! reads every edge's order at one point, `assert_valid/edge.rs::radial_order`).
//!
//! **Why.** A ball a hair past touching a cone's or cylinder's wall round it meets the wall in
//! two circles about the wall's axis, the faces leaving each a few `1e-5` rad apart all round
//! (`4.08e-5` for a ball of radius 12,000 `1e-5` past touching). Boxes cannot show such a pair (the leavings' common turn about
//! the edge does not cancel in a box), and the centred form's slope there is the formula's own
//! interval dependency (terms about `1e26` cancelling to zero): it needs about 16k pieces, past
//! [`super::MAX_PIECES`], and the edge was [`Why::Ceiling`].
//!
//! **The closed form.** Where the edge's curve is a circle and each face's surface is one of
//! revolution about its axis (a plane square to it, a cylinder, cone, sphere or torus about it,
//! [`revolved_off`]), a turn about that axis by any angle carries each surface onto itself, the
//! circle onto itself and its tangent `T` at one point onto `T` at the point the turn reaches.
//! Each face's normal goes with it, so the leavings `sense (N x T)` do, and the angle between
//! the two fins' leavings is the same at every point of the circle: read at the middle, it
//! is the angle all round. Nothing is sampled: the symmetry is the surfaces' kinds and axes.
//!
//! **The bound.** The symmetry holds to within:
//! - each surface's axis leaning off the circle's by `lean` (a sine, at most
//!   [`AXIS_LEAN`](super::sections), so the angle to rounding) and standing off it, near the
//!   circle, by `off` ([`revolved_off`], plus `gamma(32)` of its scale for the rounding of its
//!   products, as [`super::sections`] allows);
//! - each use's pcurve lying within its reach `lift` of the circle ([`super::Leg::lift`]);
//! - the circle's frame being orthonormal only to its rounding `eps` (the axes' lengths off
//!   one and their dot products, enclosed).
//!
//! A face's unit normal at its use's point anywhere round the circle then lies within `e =
//! 2 (lean + eps + k (off + lift))` of its normal at the middle carried round (`k` the
//! surface's largest curvature at the middle, as the spread reads it: the bound is first
//! order in distances within the reach, as the spread is), and `T` within `tau = 2 eps` of
//! its own. A vector `v` moved by `d < |v|` turns by at most `asin(d / |v|)`, so each unit
//! leaving `N x T / |N x T|` turns by at most `dev = asin((e + tau) / s)`, `s = |N x T| /
//! (|N| |T|)` enclosed at the middle; the two leavings, both square to `T`, part by an angle
//! that moves by at most `delta = dev_a + dev_b`.
//!
//! **The verdict.** Two fins swap only where their angle passes zero, so the edge keeps its
//! order when the angle at the middle, enclosed, lies past `delta` from zero (its cosine
//! negative, or its sine past `delta` either way: [`super::Leaves::parts`] with `delta` as
//! the spread). Otherwise no piece could show more, the angle being the middle's all round,
//! and the edge is [`Why::Precision`] over its interval.
//!
//! **Chosen up front, by the geometry** ([`Coaxial::read`]): a circle, two fins, both
//! surfaces revolutions about its axis by [`revolved_off`], and `delta` within the pair's
//! spread and under a quarter turn. Every pair the certificate reaches lies past its spread at
//! the middle (a pair within it is tied, the contact classifier's), so past `delta` too: the
//! middle decides it as the pieces would, in one enclosure. Every other edge is certified
//! piece by piece.

use core::f64::consts::FRAC_PI_2;

use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::certified::gamma;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use super::sections::{Axis, Stand, revolved_off};
use super::{Edgewise, Leaves, Verdict, length_hi, length_lo, open};
use crate::findings::Why;

/// A two-fin circle edge read by its symmetry: the leavings at the middle and how far their
/// angle may move round the circle (module doc).
pub(super) struct Coaxial {
    at: Leaves,
    delta: f64,
}

impl Coaxial {
    /// The edge `w` read so, where its geometry allows (module doc); `None` for every other
    /// edge, and where the middle's leavings cannot be enclosed. Two units of `budget`.
    // perf: one enclosure at the middle, in place of the pieces' (PF5220: about 16k past
    // MAX_PIECES on the ball's contact circles).
    pub(super) fn read(w: &Edgewise<'_>, budget: &mut Budget) -> Option<Self> {
        let ([pair], 2) = (w.pairs.as_slice(), w.legs.len()) else {
            return None;
        };
        let Curve::Circle(circle) = w.curve else {
            return None;
        };
        let s = 0.5 * (w.lo + w.hi);
        let p = w.curve.point(s);
        let (axis, _) = Axis::of_circle(circle, p)?;
        let eps = frame_rounding(circle.frame());
        let tau = 2.0 * eps;
        let at = w.enclose(s, s, &[0], budget).ok()?;
        let mut delta = Ivl::from(0.0);
        for (i, leg) in w.legs.iter().enumerate() {
            if leg.stalled {
                return None;
            }
            let Stand { lean, off, scale } = revolved_off(leg.surface, p, axis)?;
            let k = leg.leave.kmax.abs();
            let off = Ivl::from(off) + Ivl::from(gamma(32)) * Ivl::from(scale);
            let e = Ivl::from(2.0)
                * (Ivl::from(lean) + Ivl::from(eps) + Ivl::from(k) * (off + Ivl::from(leg.lift)));
            let (Some(&leave), Some(Some(n))) = (at.p.get(i), at.normals.get(i)) else {
                return None;
            };
            let sine = length_lo(leave) / (length_hi(n.vec()) * length_hi(at.t));
            let x = (e + Ivl::from(tau)) / Ivl::from(sine);
            if !x.is_finite() || x.hi >= 1.0 {
                return None;
            }
            // asin x <= x / sqrt(1 - x^2) on [0, 1)
            delta = delta + x / (Ivl::from(1.0) - x * x).sqrt();
        }
        let delta = delta.hi;
        (delta.is_finite() && delta <= pair.spread && delta < FRAC_PI_2)
            .then_some(Self { at, delta })
    }

    /// The edge's order (module doc): kept where the middle's angle lies past `delta` from
    /// zero, else not decided over the interval.
    pub(super) fn verdict(&self, w: &Edgewise<'_>) -> Verdict {
        let (Some(pair), Some(&pa), Some(&pb)) =
            (w.pairs.first(), self.at.p.first(), self.at.p.get(1))
        else {
            return open(w.lo, w.hi, Why::Precision);
        };
        debug_assert!(pair.a == 0 && pair.b == 1);
        let (sine, cosine, m) = self.at.parts(pa, pb, self.delta);
        if cosine.hi < 0.0 || sine.lo > m || sine.hi < -m {
            Verdict::Kept
        } else {
            open(w.lo, w.hi, Why::Precision)
        }
    }
}

/// How far `frame`'s axes are from orthonormal, enclosed: their lengths' squares off one and
/// their dot products, summed.
fn frame_rounding(frame: &Frame) -> f64 {
    let ivl = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let (x, y, z) = (
        ivl(frame.x().as_vec()),
        ivl(frame.y().as_vec()),
        ivl(frame.z().as_vec()),
    );
    let one = Ivl::from(1.0);
    [
        x.dot(x) - one,
        y.dot(y) - one,
        z.dot(z) - one,
        x.dot(y),
        y.dot(z),
        z.dot(x),
    ]
    .iter()
    .map(|d| d.mag())
    .sum()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};

    use super::frame_rounding;

    /// An axis-aligned frame and one turned about a skew axis are both orthonormal to a few
    /// roundings of one (the enclosure rounds outward), which the symmetry's bound carries.
    #[test]
    fn a_circles_frame_is_orthonormal_to_its_rounding() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let square = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        // enclosed, so a few outward roundings of one even where the axes are exact
        let exact = frame_rounding(&square);
        assert!(exact < 1e-14, "{exact}");
        let z = Vec3::new(1.0, 2.0, 2.0).normalized().unwrap().as_vec();
        let x = Vec3::new(2.0, -2.0, 1.0).normalized().unwrap().as_vec();
        let turned = Frame::new(o, z, x).unwrap();
        let eps = frame_rounding(&turned);
        assert!(eps < 1e-14, "{eps}");
    }
}
