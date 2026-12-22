// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_stud_tests.rs`: a stud's collar is a profile under one arc turned about the
//! stud, the arc square to the plate where the collar is narrower than it is high, else level
//! with its top at the stud. The table of collars, the foot's gap and the picks are the app's.

use core::f64::consts::{PI, TAU};

use scx_num::fmath;
use scx_planar::{Segment, Sense};

use super::{along, line, moved, moving, turn};
use crate::sc_b12::{inside, near, p2, reach_box, sound, vol};

/// The arc's centre `(across, up)` and its radius, for the stud's radius `r`, the collar's `ro`
/// and its height `h`.
fn arc([r, ro, h]: [f64; 3]) -> ([f64; 2], f64) {
    let w = ro - r;
    if w < h {
        let c = (ro * ro - r * r - h * h) / (2.0 * w);
        ([c, 0.0], ro - c)
    } else {
        let k = (h * h - w * w) / (2.0 * h);
        ([r, k], h - k)
    }
}

/// `2 pi` times the integral of `rho z(rho)` under the arc from the stud to the toe.
fn volume([r, ro, h]: [f64; 3]) -> f64 {
    let ([c, k], big) = arc([r, ro, h]);
    // the antiderivative of (u + c) sqrt(R^2 - u^2), u from the arc's middle
    let part = |u: f64| {
        let s = (big * big - u * u).max(0.0).sqrt();
        c * (u * s + big * big * fmath::asin((u / big).clamp(-1.0, 1.0))) / 2.0 - s * s * s / 3.0
    };
    TAU * (k * (ro * ro - r * r) / 2.0 + part(ro - c) - part(r - c))
}

/// `a_collar_is_its_profile_revolved`, `the_collar_is_the_same_from...` (its body) and
/// `a_leaning_stud_builds_round_its_axis...`: ISO 13918's collar on studs of 10 and 3, the short
/// cycle's on 16, the tip ignition's on 8, and a wide flat one; upright, leaning 2 degrees, and
/// moved and read back.
#[test]
fn a_collar_is_its_profile_turned_about_the_stud() {
    let lean = 2f64.to_radians();
    let places = [
        ([1.0, 2.0, 3.0], [0.0, 0.0, 1.0]),
        ([0.0; 3], [fmath::sin(lean), 0.0, fmath::cos(lean)]),
    ];
    for [d, outer, h] in [
        [10.0, 13.0, 4.0],
        [3.0, 4.25, 2.0],
        [16.0, 18.4, 2.4],
        [8.0, 8.4, 0.4],
        [10.0, 20.0, 1.0],
    ] {
        let size = [d / 2.0, outer / 2.0, h];
        let [r, ro, _] = size;
        let ([c, k], _) = arc(size);
        for (at, u) in places {
            let case = format!("{d}, {outer} x {h} along {u:?}");
            let body = turn(
                at,
                u,
                vec![
                    line([r, 0.0], [ro, 0.0]),
                    Segment::arc(p2(c, k), p2(ro, 0.0), p2(r, h), Sense::Forward),
                    line([r, h], [r, 0.0]),
                ],
            );
            sound(&case, &body);
            near(&case, vol(&body), volume(size), 1e-9);
            // the hole the stud stands in is open
            assert!(!inside(&body, along(at, u, h / 2.0)), "{case}");
            if u[0] == 0.0 {
                let (lo, hi) = reach_box(&body);
                for (got, want) in [(hi[0] - lo[0], outer), (lo[2], at[2]), (hi[2], at[2] + h)] {
                    assert!((got - want).abs() < 1e-9, "{case}: {got} for {want}");
                }
            }
            let there = moved(&body, &moving());
            sound(&case, &there);
            near(&case, vol(&there), volume(size), 1e-9);
        }
    }
    // the closed form against the disc of a ring torus: a quarter circle standing on the plate
    let quarter = PI * PI * 4.0 * 6.0 / 2.0 + TAU * 8.0 / 3.0;
    near("quarter circle", volume([6.0, 8.0, 2.0]), quarter, 1e-12);
}
