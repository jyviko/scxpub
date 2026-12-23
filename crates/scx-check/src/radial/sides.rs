// Written for solidcorex. Apache-2.0.
//! A tie read by the sides of the shared tangent plane (PF3355, not the pin's).
//!
//! **Why.** [`super::sections`] reads a tie past the tangent band only where every face is a
//! plane, a cylinder or an extrusion along the edge, whose sections square to the edge are
//! the same along it. A cone tangent to a cylinder along a ruling (PF3335) has neither: its
//! section square to the ruling grows along it. Its order is still decided by which side of
//! the faces' shared tangent plane each face lies on: two faces leaving the edge in one
//! direction, one proved to lie on the plane's `+n` side and the other on its `-n` side,
//! part in that order however far in they are read.
//!
//! **The certificate.** For a tied pair `a`, `b` the plane `Π` is the one through the edge
//! point `P` at the middle with `n` the first fin's normal there, made square to the line. A
//! cylinder or cone face is the union of the circles of its surface about its axis; near a
//! line edge on it (a ruling, at unit radial direction `e` from the axis, read at the
//! middle), each circle through a point of the ruling at radius `ρ` has signed distance to
//! `Π`, at a turn `ψ` from the ruling, exactly
//!
//! `h(ψ) = h0 + A (1 - cos ψ) + B sin ψ`, `A = -ρ n.e`, `B = ρ n.f`, `f = z x e`,
//!
//! with `h0` the ruling point's own distance. `A`, `B` and `h0` are linear in the height
//! along the axis, so their bounds over the edge are taken at its two ends, widened by the
//! rounding allowance (PF3412: of the terms of the radius `r + k v`, not only of the
//! coordinates). Since `1 - cos ψ >= 2 ψ^2 / π^2` for `|ψ| <= π`, `h` has the sign of
//! `A` wherever `|ψ|` is past `ψ*`, the larger root of `2 |A| ψ^2 / π^2 = |h0| + |B| ψ`;
//! inside `ψ*` it is within `|h0| + |B| ψ* + |A| ψ*^2 / 2` of the plane (the face's band).
//! The pair is decided when the faces' sides differ, `ψ*` is under a quarter turn for both,
//! and the two bands together are within the contact tolerance: the faces then meet only
//! within the tolerance of each other near the edge (as [`super::sections`] allows) and
//! stand on opposite sides of `Π` past it. Faces on the same side, any other surface, an
//! edge through a cone's apex, or a tie among three or more fins in one direction stay
//! [`crate::findings::Why::Tangent`]. A closed form, no sampling, no new constant; a fixed
//! amount of work per tied pair.

use core::f64::consts::PI;

use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::tol::within_contact_tol;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::Edgewise;

/// The largest absolute coordinate of `p`.
fn max_dimension(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// The axis and radius law of a face that is a union of circles about an axis whose
/// meridian is a line: a cylinder (radius fixed) or a cone (radius `r + k v` at height `v`).
struct Revolved {
    o: Point3,
    z: Vec3,
    r: f64,
    k: f64,
}

impl Revolved {
    fn of(surface: &Surface) -> Option<Self> {
        match surface {
            Surface::Cylinder(c) => Some(Self {
                o: c.frame().origin(),
                z: c.frame().z().as_vec() * c.sense().sign(),
                r: c.radius().mm().abs(),
                k: 0.0,
            }),
            Surface::Cone(c) => Some(Self {
                o: c.frame().origin(),
                z: c.frame().z().as_vec() * c.sense().sign(),
                r: c.radius().mm(),
                k: c.slope(),
            }),
            _ => None,
        }
    }
}

/// The rounding allowance of one end's `[h0, A, B]` (PF3412), given `size`, the largest
/// coordinate met so far. Every one of the three carries the coordinates' share
/// `gamma(32) size` (what the allowance was before PF3412, so none is narrower than it was),
/// plus the share of the radius' own terms: `rho = r + k along` cancels where `r` and
/// `k along` are large against the coordinates, so its error is that of its terms. `along` is
/// off by the coordinates' allowance, which `k` multiplies, and the sum and product add their
/// own share of `|r|` and `|k along|`. A radius error moves the point along `e`, which `n.e`
/// (the distance `h0` and `A`) and `n.f` (`B`) project; the direction `e` itself is off by a
/// relative share of `rho`, unprojected. The coordinate share is added unprojected to all
/// three: `A` and `B` are read off the same points as `h0`, so their coordinates carry the
/// same rounding.
fn end_slack(rev: &Revolved, along: f64, rho: f64, size: f64, ne: f64, nf: f64) -> [f64; 3] {
    let coord = gamma(32) * size;
    let rho_err = rev.k.abs() * coord + gamma(8) * (rev.r.abs() + (rev.k * along).abs());
    let dir_err = gamma(16) * rho;
    [
        coord + ne.abs() * rho_err + dir_err,
        coord + ne.abs() * rho_err + dir_err,
        coord + nf.abs() * rho_err + dir_err,
    ]
}

/// One face's side of the plane through `p` with unit normal `n` (containing the line), over
/// the edge's piece from `ends[0]` to `ends[1]`: `+1.0` or `-1.0`, with the face's band (how
/// far within the plane it may stand inside `ψ*`, see the module doc). `None` where the face
/// is not a cylinder or cone, the edge leaves the nappe or stands on the axis, or no `ψ*`
/// under a quarter turn exists.
fn side(surface: &Surface, p: Point3, n: Vec3, ends: [Point3; 2]) -> Option<(f64, f64)> {
    let rev = Revolved::of(surface)?;
    // The ruling's radial direction, read at the middle.
    let w = p - rev.o;
    let radial = w - rev.z * rev.z.dot(w);
    let e = radial.normalized()?.as_vec();
    let f = rev.z.cross(e);
    let (ne, nf) = (n.dot(e), n.dot(f));
    let coords = max_dimension(p).max(max_dimension(rev.o));
    let (mut h0, mut b, mut a_lo, mut a_hi) = (0.0_f64, 0.0_f64, f64::INFINITY, 0.0_f64);
    let (mut size, mut slack_h, mut slack_a, mut slack_b) = (coords, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut sign = 0.0;
    for x in ends {
        let along = rev.z.dot(x - rev.o);
        let rho = rev.r + rev.k * along;
        if !(rho > 0.0 && rho.is_finite()) {
            return None;
        }
        let on = rev.o + rev.z * along + e * rho;
        size = size.max(max_dimension(on)).max(max_dimension(x));
        h0 = h0.max(n.dot(on - p).abs());
        b = b.max((rho * nf).abs());
        let a = -rho * ne;
        sign = a.signum();
        a_lo = a_lo.min(a.abs());
        a_hi = a_hi.max(a.abs());
        let [sh, sa, sb] = end_slack(&rev, along, rho, size, ne, nf);
        slack_h = slack_h.max(sh);
        slack_a = slack_a.max(sa);
        slack_b = slack_b.max(sb);
    }
    let (h0, b, a_lo, a_hi) = (h0 + slack_h, b + slack_b, a_lo - slack_a, a_hi + slack_a);
    if a_lo.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let q = 2.0 * a_lo / (PI * PI);
    let psi = (b + sqrt(b * b + 4.0 * q * h0)) / (2.0 * q);
    if !(psi.is_finite() && psi < 0.5 * PI) {
        return None;
    }
    let band = h0 + b * psi + 0.5 * a_hi * psi * psi;
    band.is_finite().then_some((sign, band))
}

/// The angles of `w`'s pairs round `edge`, a tied pair's read from its faces' sides of their
/// shared tangent plane (see the module doc), the others' at the middle: `None` keeps the
/// tie undecided. `contact` is the body's contact tolerance.
pub(super) fn tie_angles(w: &Edgewise<'_>, contact: Length) -> Option<Vec<f64>> {
    if !matches!(w.curve, Curve::Line(_)) {
        return None;
    }
    let count = w.pairs.len();
    // A tie among three or more fins in one direction: two sides cannot order it.
    let tied = |k: usize| w.pairs.get(k).is_some_and(|q| q.tied());
    if (0..count).any(|k| tied(k) && tied((k + 1) % count)) {
        return None;
    }
    let s = 0.5 * (w.lo + w.hi);
    let p = w.curve.point(s);
    let tan = w.curve.tangent_dir(s, Approach::Above)?.as_vec();
    let ends = [w.curve.point(w.lo), w.curve.point(w.hi)];
    w.pairs
        .iter()
        .map(|q| {
            if !q.tied() {
                return Some(w.untied_theta(q));
            }
            let (la, lb) = (w.legs.get(q.a)?, w.legs.get(q.b)?);
            let na = la
                .surface
                .normal(la.pc.point(s), [Approach::Above; 2])?
                .as_vec();
            let n = (na - tan * na.dot(tan)).normalized()?.as_vec();
            let d = n.cross(tan) * la.sense.lo;
            let (sa, band_a) = side(la.surface, p, n, ends)?;
            let (sb, band_b) = side(lb.surface, p, n, ends)?;
            let size = max_dimension(p)
                .max(max_dimension(ends[0]))
                .max(max_dimension(ends[1]));
            if sa == sb || !within_contact_tol(band_a + band_b, contact, size) {
                return None;
            }
            // `a` leaves at `d + ε n` on its side, `b` at `d - ε n`: the angle from `a` to
            // `b` about the edge has the sign of `-(d x n) . t` times `sa - sb`.
            let turn = -(d.cross(n).dot(tan)).signum() * (sa - sb).signum();
            Some(turn * q.spread)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::frame::{Frame, Sense};
    use scx_surface::{Cone, Cylinder};

    use super::*;

    /// The test's cone (radius 4 to 1 over height 6 about `z`) and its ruling through
    /// `(0, 4, 0)`, with the outward normal along it.
    fn cone() -> (Surface, [Point3; 2], Point3, Vec3) {
        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = Cone::new(
            f,
            Length::from_mm(4.0),
            -scx_num::fmath::atan(0.5),
            Sense::Forward,
        )
        .unwrap();
        let s5 = 5.0f64.sqrt();
        let d = Vec3::new(0.0, -1.0 / s5, 2.0 / s5);
        let n = Vec3::new(0.0, 2.0 / s5, 1.0 / s5);
        let x0 = Point3::new(0.0, 4.0, 0.0) + d * 1.5;
        (Surface::Cone(c), [x0, x0 + d * 3.0], x0 + d * 1.5, n)
    }

    fn cylinder(off: f64) -> Surface {
        let (_, [x0, x1], _, n) = cone();
        let f = Frame::new(x0 + n * off, (x1 - x0).normalized().unwrap().as_vec(), n).unwrap();
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(1.0), Sense::Forward).unwrap())
    }

    #[test]
    fn a_cone_and_a_cylinder_on_its_ruling_lie_on_opposite_sides() {
        let (c, ends, p, n) = cone();
        let (sc, bc) = side(&c, p, n, ends).unwrap();
        let (sy, by) = side(&cylinder(1.0), p, n, ends).unwrap();
        assert_eq!((sc, sy), (-1.0, 1.0));
        assert!(bc + by < 1e-12, "{bc} {by}");
    }

    #[test]
    fn a_cylinder_inside_the_cone_s_ruling_is_on_the_cone_s_side() {
        // The cylinder's axis 1 inside the ruling: both faces curve away from `n`, so the
        // sides cannot order them and the tie stays undecided.
        let (c, ends, p, n) = cone();
        let (sc, _) = side(&c, p, n, ends).unwrap();
        let (sy, _) = side(&cylinder(-1.0), p, n, ends).unwrap();
        assert_eq!(sc, sy);
    }

    #[test]
    fn a_cylinder_tilted_off_the_plane_has_no_side() {
        // A plane turned 1e-3 about the ruling: the cylinder crosses it a few thousandths of a turn
        // in, its band about 1e-5, far past the contact tolerance.
        let (_, ends, p, n) = cone();
        let t = (ends[1] - ends[0]).normalized().unwrap().as_vec();
        let tilted = (n + t.cross(n) * 1e-3).normalized().unwrap().as_vec();
        let (_, band) = side(&cylinder(1.0), p, tilted, ends).unwrap();
        assert!(
            !within_contact_tol(band, Length::from_mm(1e-7), 10.0),
            "{band}"
        );
    }

    #[test]
    fn a_plane_has_no_side() {
        let (_, ends, p, n) = cone();
        let f = Frame::new(p, n, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(f));
        assert!(side(&plane, p, n, ends).is_none());
    }

    /// PF3412: a steep cone (radius 1000, slope -1000) read near its apex, where the radius law
    /// `r + k v` cancels two terms of size 1000 against each other while every coordinate is
    /// about 1 (the plane's normal is nearly square to the radial direction there, so the radius
    /// error shows little in the distance). The band must cover the rounding of the ruling's
    /// points, checked against the exact distance of the same points (an expansion sum) from the plane.
    #[test]
    fn the_band_covers_the_rounding_of_a_radius_that_cancels() {
        use scx_num::expansion::Expansion;

        let f = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let cone = Cone::new(
            f,
            Length::from_mm(1000.0),
            -scx_num::fmath::atan(1000.0),
            Sense::Forward,
        )
        .unwrap();
        let (r, k) = (cone.radius().mm(), cone.slope());
        let surface = Surface::Cone(cone);
        let rho = |v: f64| r + k * v;
        let mut worst: f64 = 0.0;
        let mut checked = 0;
        for i in 0..400 {
            let (v0, v1) = (0.999 + 1e-7 * f64::from(i), 0.9992 + 1e-7 * f64::from(i));
            let ends = [Point3::new(rho(v0), 0.0, v0), Point3::new(rho(v1), 0.0, v1)];
            let p = Point3::new(0.5 * (ends[0].x + ends[1].x), 0.0, 0.5 * (v0 + v1));
            let d = (ends[1] - ends[0]).normalized().unwrap().as_vec();
            let n = Vec3::new(d.z, 0.0, -d.x);
            let Some((_, band)) = side(&surface, p, n, ends) else {
                continue;
            };
            checked += 1;
            // The exact distance of the ruling's true points `(r + k v, 0, v)` from the plane.
            let exact = |v: f64| {
                let radius = Expansion::of(r).add(&Expansion::of(k).mul(&Expansion::of(v)));
                let x = radius.sub(&Expansion::of(p.x)).mul(&Expansion::of(n.x));
                let z = Expansion::difference(v, p.z).mul(&Expansion::of(n.z));
                x.add(&z).enclosure().mag()
            };
            let truth = exact(v0).max(exact(v1));
            worst = worst.max(truth);
            assert!(
                band >= truth,
                "{i}: band {band} under the exact distance {truth}"
            );
        }
        assert!(checked > 100 && worst > 1e-17, "{checked} {worst}");
    }

    /// PF3412 review: each of the `h0`, `A` and `B` allowances is at least the coordinates'
    /// share `gamma(32) size` they had before the radius terms were added, on a cylinder
    /// (`k = 0`, small `r`, where the radius share is nearly nil) and on the cone.
    #[test]
    fn every_slack_keeps_the_coordinate_share() {
        for surface in [cylinder(1.0), cone().0] {
            let rev = Revolved::of(&surface).unwrap();
            for size in [1.0, 6.0, 1e3] {
                for (ne, nf) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (0.6, 0.8)] {
                    let old = gamma(32) * size;
                    let got = end_slack(&rev, 1.5, 2.0, size, ne, nf);
                    for (i, g) in got.into_iter().enumerate() {
                        assert!(g >= old, "{i}: {g} under the old {old} ({size} {ne} {nf})");
                    }
                }
            }
        }
    }
}
