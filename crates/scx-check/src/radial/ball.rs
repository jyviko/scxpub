// Written for solidcorex. Apache-2.0.
//! A tie read by the sides of a ball (PF4414, not the pin's).
//!
//! **Why.** A ball inscribed in a ring torus's tube touches its wall along the meridian
//! through the ball's centre; a Boolean that keeps both sides of the tube (the torus less
//! the ball) builds that circle as an edge of four fins (D5), the torus's face and the ball's
//! leaving it in one direction on each side. [`super::sections`] reads such a circle only
//! where every face is revolved about its axis, and the torus is not (its axis is square to
//! the circle's). The pin builds the cut as two coincident edge rings, one per side, and has
//! no tie to read.
//!
//! **The certificate.** The torus about the axis through `o` along `z`, of radii `R > r`,
//! is the set of points at distance `r` from its centre circle `C`. For the ball's centre
//! `c` at distance `d` from `C` and any torus point `q`, `|q - c| >= dist(q, C) - d = r - d`:
//! the torus lies outside the open ball `B(c, r - d)`, so it dips into the ball's face of
//! radius `s` by at most `band = max(0, s - r + d)`. Where `band` is within the contact
//! tolerance the torus stands on the ball's outer side, and the two fins of a tied pair part
//! in that order: the torus's outward of the ball's along the ball's normal, as two faces on
//! either side of their shared tangent plane do ([`super::sides`]). Read only where the
//! edge is the torus's meridian: its circle's centre on `C`, its radius the tube's, its plane
//! through the torus's axis, each within the contact tolerance. Any other pair, a tie of a
//! ball with anything but such a torus, or two ties in a row stay
//! [`crate::findings::Why::Tangent`]. A closed form, no sampling, no new constant; a fixed
//! amount of work per tied pair.

use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::tol::within_contact_tol;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_surface::{Sphere, Surface, Torus};

use super::Edgewise;

/// The largest absolute coordinate of `p`.
fn max_dimension(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// How deep the torus `k` may dip into the ball's face (centre `c`, radius `s`) anywhere:
/// `max(0, s - r + d)` (see the module doc), with the rounding of the coordinates read.
pub(super) fn dip(k: &Torus, c: Point3, s: f64) -> f64 {
    let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
    let (big, r) = (k.major().mm().abs(), k.minor().mm().abs());
    let w = c - o;
    let along = z.dot(w);
    let out = (w - z * along).length();
    let d = sqrt((out - big) * (out - big) + along * along);
    let size = max_dimension(o).max(max_dimension(c)) + big + r + s;
    (s - r + d).max(0.0) + gamma(32) * size
}

/// How far the circle `(centre, n, rho)` stands from the torus's meridian nearest it: its
/// centre's distance from that meridian's, its radius's from the tube's, and its farthest
/// reach off the meridian's plane. `None` where the centre stands on the torus's axis or the
/// torus is no ring.
pub(super) fn off_meridian(k: &Torus, centre: Point3, n: Vec3, rho: f64) -> Option<f64> {
    let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
    let (big, r) = (k.major().mm().abs(), k.minor().mm().abs());
    if !(big > r && r > 0.0) {
        return None;
    }
    let w = centre - o;
    let e = (w - z * z.dot(w)).normalized()?.as_vec();
    let c0 = o + e * big;
    let t0 = z.cross(e);
    Some(centre.distance(c0) + (rho - r).abs() + rho * t0.cross(n).length())
}

/// The ball and torus of a tied pair's two faces, with whether the torus is the first.
fn ball_and_torus<'a>(a: &'a Surface, b: &'a Surface) -> Option<(&'a Sphere, &'a Torus, bool)> {
    match (a, b) {
        (Surface::Torus(k), Surface::Sphere(s)) => Some((s, k, true)),
        (Surface::Sphere(s), Surface::Torus(k)) => Some((s, k, false)),
        _ => None,
    }
}

/// The angles of `w`'s pairs round a circle edge, a tied pair of a ball and a ring torus
/// along its meridian read from the torus's side of the ball (see the module doc), the
/// others' at the middle: `None` keeps the tie undecided. `contact` is the body's contact
/// tolerance.
pub(super) fn tie_angles(w: &Edgewise<'_>, contact: Length) -> Option<Vec<f64>> {
    let Curve::Circle(circle) = w.curve else {
        return None;
    };
    let count = w.pairs.len();
    let tied = |k: usize| w.pairs.get(k).is_some_and(|q| q.tied());
    if (0..count).any(|k| tied(k) && tied((k + 1) % count)) {
        return None;
    }
    let (centre, n_c) = (circle.frame().origin(), circle.frame().z().as_vec());
    let rho = circle.radius().mm().abs();
    let s_mid = 0.5 * (w.lo + w.hi);
    let p = w.curve.point(s_mid);
    let tan = w.curve.tangent_dir(s_mid, Approach::Above)?.as_vec();
    w.pairs
        .iter()
        .map(|q| {
            if !q.tied() {
                return Some(w.untied_theta(q));
            }
            let (la, lb) = (w.legs.get(q.a)?, w.legs.get(q.b)?);
            let (ball, ring, torus_first) = ball_and_torus(la.surface, lb.surface)?;
            let (c, s) = (ball.frame().origin(), ball.radius().mm().abs());
            let size = max_dimension(p)
                .max(max_dimension(centre))
                .max(max_dimension(c))
                + s;
            let off = off_meridian(ring, centre, n_c, rho)?;
            if !within_contact_tol(off, contact, size) {
                return None;
            }
            if !within_contact_tol(dip(ring, c, s), contact, size) {
                return None;
            }
            let na = la
                .surface
                .normal(la.pc.point(s_mid), [Approach::Above; 2])?
                .as_vec();
            let na = (na - tan * na.dot(tan)).normalized()?.as_vec();
            let d = na.cross(tan) * la.sense.lo;
            // The ball's outward normal at the edge point: the torus's fin stands on its
            // `+n` side, the ball's on the ball.
            let n = (p - c).normalized()?.as_vec();
            let rel = if torus_first { 1.0 } else { -1.0 };
            let turn = -(d.cross(n).dot(tan)).signum() * rel;
            Some(turn * q.spread)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::frame::{Frame, Sense};

    use scx_num::fmath;

    use super::*;

    /// The contact tolerance the tests read against (the default resolution's zone).
    const TOL: f64 = 1e-5;

    /// The ring torus `R = 10, r = 3` about `z`.
    fn ring() -> Torus {
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        Torus::new(
            f,
            Length::from_mm(10.0),
            Length::from_mm(3.0),
            Sense::Forward,
        )
        .unwrap()
    }

    /// The point of the centre circle at `angle` about the axis, moved by `off`.
    fn on_circle(angle: f64, off: Vec3) -> Point3 {
        Point3::new(10.0 * fmath::cos(angle), 10.0 * fmath::sin(angle), 0.0) + off
    }

    fn within(x: f64) -> bool {
        within_contact_tol(x, Length::from_mm(TOL), 16.0)
    }

    #[test]
    fn an_inscribed_ball_dips_into_the_torus_by_nothing() {
        for angle in [0.0, 0.7, core::f64::consts::PI] {
            assert!(dip(&ring(), on_circle(angle, Vec3::ZERO), 3.0) < 1e-12);
            // A ball a hair smaller stands inside the tube: no dip either.
            assert!(dip(&ring(), on_circle(angle, Vec3::ZERO), 3.0 - 3e-9) < 1e-12);
        }
    }

    /// Just inside and just outside the band: a ball moved off the centre circle, or larger
    /// than the tube, dips by the move plus the excess, read within the tolerance only up to
    /// it.
    #[test]
    fn a_ball_off_the_centre_circle_dips_by_its_move() {
        let moved = |off: Vec3, s: f64| dip(&ring(), on_circle(0.7, off), s);
        let x = Vec3::new(fmath::cos(0.7_f64), fmath::sin(0.7_f64), 0.0);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let d = moved(x * 4e-6, 3.0);
        assert!((d - 4e-6).abs() < 1e-12 && within(d), "{d}");
        let d = moved(z * 9e-6, 3.0);
        assert!((d - 9e-6).abs() < 1e-12 && within(d), "{d}");
        let d = moved(x * 6e-6, 3.0 + 6e-6);
        assert!(!within(d), "{d}");
        let d = moved(Vec3::ZERO, 3.0 + 1.1e-5);
        assert!(!within(d), "{d}");
    }

    #[test]
    fn only_the_torus_s_meridian_reads_as_one() {
        let k = ring();
        let tangent = |a: f64| Vec3::new(-fmath::sin(a), fmath::cos(a), 0.0);
        for a in [0.0, 0.7, core::f64::consts::PI] {
            let off = off_meridian(&k, on_circle(a, Vec3::ZERO), tangent(a), 3.0).unwrap();
            assert!(off < 1e-12, "{a}: {off}");
        }
        // Just inside and just outside: the circle's radius off the tube's.
        assert!(within(
            off_meridian(&k, on_circle(0.7, Vec3::ZERO), tangent(0.7), 3.0 + 9e-6).unwrap()
        ));
        assert!(!within(
            off_meridian(&k, on_circle(0.7, Vec3::ZERO), tangent(0.7), 3.0 + 1.1e-5).unwrap()
        ));
        // A parallel of the torus (its plane square to the axis) is no meridian.
        let parallel = off_meridian(
            &k,
            Point3::new(0.0, 0.0, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            10.0,
        );
        assert!(parallel.is_none_or(|o| !within(o)));
        // Nor a circle turned off the meridian's plane by a thousandth.
        let n = (tangent(0.7) + Vec3::new(0.0, 0.0, 1e-3))
            .normalized()
            .unwrap()
            .as_vec();
        assert!(!within(
            off_meridian(&k, on_circle(0.7, Vec3::ZERO), n, 3.0).unwrap()
        ));
    }
}
