// Written for solidcorex. Apache-2.0.
//! A straight side of a profile turned about an axis (row `PF7446`): when it is laid on a plane
//! instead of the cone it turns, and what that does to the volume.
//!
//! **The rule, one for the sweep and the revolve.** A side whose ends' heights along the axis
//! agree within the resolution turns the plane square to the axis at its middle height
//! ([`lies_flat`]). That plane is nowhere farther from the true wall than half the rise, so what
//! it leaves out or fills is thinner than the resolution at every point; it is recorded on the
//! body with the volume it can hold ([`flattened`]), as every feature that thin is. A side that
//! rises by nothing but the rounding of its places turns that plane exactly, and records nothing.
//!
//! **Why not the cone at every rise.** A cone carries its half-angle, and beside a right angle one
//! rounding of it moves a rim by about `width^2 eps / rise`: past the resolution for a rise of
//! 1e-6 over 400. From the resolution up the cone is carried, and is the wall.

use scx_brep::op::{Removal, Removed};
use scx_num::certified::gamma;
use scx_num::vector3d::{Point3, Vec3};

/// Whether a side whose ends stand at `ha` and `hb` along the axis turns the plane at its middle
/// height: they agree within `zone`.
pub(crate) fn lies_flat(ha: f64, hb: f64, zone: f64) -> bool {
    (ha - hb).abs() <= zone
}

/// The distances of `points` from the origin added up: the size [`flattened`] and [`onto_axis`]
/// round by.
pub(crate) fn sizes(points: &[Point3]) -> f64 {
    points.iter().map(|&p| (p - Point3::ORIGIN).length()).sum()
}

/// What laying the side from `a` to `b` on the plane at its middle height leaves out or fills,
/// turned through `theta` about the line through `foot` along the unit `axis`; `None` where it
/// rises by no more than its places round by (the plane is then its own), which is `gamma_8` of
/// `size`, the sizes they are made of added up: their distances from the origin and the axis's.
///
/// Of rise `h`, `R` from the axis at its farther end and `l` across it, the side stands
/// `h |t - 1/2|` off the plane at the fraction `t` along it. What lies between them holds at most
/// `theta R l h` times the integral of `|t - 1/2|`, a quarter. That is of what lies above the plane
/// and below it added, not one less the other, so it still bounds the change to a body that later
/// loses a part of the wall. The body's own change is the difference, `theta h l^2 / 12`. Every
/// length is taken wider by the rounding of the places it is read from, and the plane's own height
/// is rounded too, which moves it by that much over the whole area.
pub(crate) fn flattened(
    [a, b]: [Point3; 2],
    (foot, axis): (Point3, Vec3),
    theta: f64,
    size: f64,
) -> Option<Removed> {
    let (va, vb) = (a - foot, b - foot);
    let (ha, hb) = (va.dot(axis), vb.dot(axis));
    let rounding = gamma(8) * size;
    let rise = (ha - hb).abs();
    if rise <= rounding {
        return None;
    }
    let (wa, wb) = (va - axis * ha, vb - axis * hb);
    let far = wa.length().max(wb.length()) + rounding;
    let area = theta.abs() * far * ((wa - wb).length() + rounding);
    Some(Removed {
        how: Removal::Collapsed,
        area,
        bound: area * (0.25 * (rise + rounding) + rounding),
    })
}

/// What putting an end of a side on the axis leaves out or fills, turned through `theta`: its
/// ends' distances from the axis as `given` and as `put` (0 for one put on it), `high` apart along
/// the axis. `None` where neither end moved by more than its place rounds by (`gamma_8` of `size`,
/// as [`flattened`]'s), or the side is square to the axis.
///
/// The side moves towards the axis by at most the distance `e` of the farther-moved end, at most
/// `R` from the axis, over the height `h` between its ends: `theta e R h`.
pub(crate) fn onto_axis(
    given: [f64; 2],
    put: [f64; 2],
    high: f64,
    theta: f64,
    size: f64,
) -> Option<Removed> {
    let e = given
        .iter()
        .zip(put)
        .filter(|&(_, p)| p == 0.0)
        .fold(0.0, |m: f64, (&g, _)| m.max(g));
    if e <= gamma(8) * size || high == 0.0 {
        return None;
    }
    let area = theta.abs() * given[0].max(given[1]) * high.abs() * (1.0 + gamma(8));
    Some(Removed {
        how: Removal::Collapsed,
        area,
        bound: area * e * (1.0 + gamma(8)),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    const AXIS: (Point3, Vec3) = (Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));

    /// The record holds what a part of the wall loses, not only the whole: the outer half's
    /// change, `theta h` times the integral of `(r - m) r / l` from the middle `m` out, is more
    /// than the whole wall's.
    #[test]
    fn a_flattened_sides_record_holds_each_halfs_change() {
        for (near, far, rise) in [(1.0, 42.0, 9e-6), (1.0, 402.0, 1e-6), (400.0, 442.0, 9e-6)] {
            let r = flattened(
                [Point3::new(near, 0.0, 0.0), Point3::new(far, 0.0, rise)],
                AXIS,
                2.0,
                near + far,
            )
            .unwrap();
            let (l, m) = (far - near, 0.5 * (near + far));
            let whole = 2.0 * rise * l * l / 12.0;
            let half = 2.0 * rise / l * (l * l * l / 24.0 + m * l * l / 8.0);
            assert!(whole <= r.bound && half <= r.bound, "{whole} {half} {r:?}");
            assert!(r.bound <= 4.0 * half, "{half} {r:?}");
        }
    }

    #[test]
    fn a_side_square_to_the_axis_records_nothing() {
        let (a, b) = (Point3::new(1.0, 0.0, 0.1), Point3::new(42.0, 0.0, 0.1));
        assert!(flattened([a, b], AXIS, 2.0, 43.0).is_none());
        let b = Point3::new(42.0, 0.0, 0.1_f64.next_up());
        assert!(flattened([a, b], AXIS, 2.0, 43.0).is_none());
        assert!(lies_flat(0.0, 1e-5, 1e-5) && !lies_flat(0.0, 1.1e-5, 1e-5));
    }

    /// A tip `e` from the axis put on it: the ring between the two sides, exactly.
    #[test]
    fn a_tip_put_on_the_axis_records_what_it_gains() {
        let (e, far) = (3e-6, 1.0);
        let r = onto_axis([e, far], [0.0, far], 3.0, 1.0, 5.0).unwrap();
        // the frustum's sector less the cone's: h / 6 (e^2 + e R)
        let gained = 3.0 / 6.0 * (e * e + e * far);
        assert!(
            gained <= r.bound && r.bound <= 7.0 * gained,
            "{gained} {r:?}"
        );
        assert!(onto_axis([0.0, far], [0.0, far], 3.0, 1.0, 5.0).is_none());
        assert!(onto_axis([2e-5, far], [2e-5, far], 3.0, 1.0, 5.0).is_none());
        // an end the cut at the axis left there but for its rounding
        assert!(onto_axis([8.9e-16, far], [0.0, far], 3.0, 1.0, 5.0).is_none());
        assert!(onto_axis([4e-13, far], [0.0, far], 3.0, 1.0, 1.2e4).is_none());
    }
}
