// Written for solidcorex. Apache-2.0.
//! A curve that starts on a patch's side a fraction of the resolution from a side that lies
//! along the other patch (row PF7324). The patches: the unit square `z = 0` over `x` in 0..1,
//! `y` in -1..1, and the net `z = h + c x y^3` over `x` in -1..1, `y` in -1.5..1.5. Where
//! `h > 0` they cross where `x = h / (c |y|^3)`, `y < 0`: from the side `y = -1` at `x = h / c`,
//! round, and out through `x = 1` at `y = -(h / c)^(1/3)`, a curve over half a millimetre
//! long. Along the square's side `x = 0` the net stands `h` off it, within the resolution.
//!
//! The curve was found on the sides, its march stalled, and the pair was answered as holding
//! no intersection. It stalled because the side `x = 1`, which goes through the net at the
//! curve's exit, was read as meeting it at `y = 0`, where it runs level with the net `h` off
//! it: a start where the two do not meet. At `c = 1e-4` the ends were taken for touches too,
//! the crossing's angle under the pin's limit of tangent.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::{Branch, SsiError, Traced, intersect_crossing_under};

/// The net of `degree` in `v` on one Bezier span each way.
fn patch(u: [f64; 2], v: [f64; 2], degree: usize, pts: Vec<[f64; 3]>) -> (Surface, Extent2d) {
    let ends = |[lo, hi]: [f64; 2], d: usize| {
        let mut k = vec![lo; d + 1];
        k.extend(vec![hi; d + 1]);
        KnotVector::new(d, k).unwrap()
    };
    let net = Net::new(2, degree + 1, pts).unwrap();
    let n = NurbsSurface::new(ends(u, 1), ends(v, degree), net, None).unwrap();
    let e = Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap();
    (Surface::Nurbs(Arc::new(n)), e)
}

/// `t` holds one curve off the side `x = 0`, and it is the crossing: its ends are the closed
/// form's, and between them it lies in the square's plane and on the net.
fn crosses(t: &Traced, h: f64, c: f64) {
    let ends = |b: &Branch| {
        let (lo, hi) = b.curve.knot_vector().ends();
        [lo, hi].map(|t| b.curve.point(t, Approach::Above).unwrap())
    };
    let through: Vec<&Branch> = t
        .branches
        .iter()
        .filter(|b| ends(b).iter().any(|p| p[0] > 0.5))
        .collect();
    let [b] = through[..] else {
        panic!("h {h} c {c}: {} curves through the patches", through.len());
    };
    let mut got = ends(b);
    got.sort_by(|p, q| p[0].total_cmp(&q[0]));
    let want = [[h / c, -1.0], [1.0, -fmath::cbrt(h / c)]];
    // An arc ends at its start point on a side to four coincidences (the march's own reach).
    for (p, w) in got.iter().zip(want) {
        let off = (p[0] - w[0]).abs().max((p[1] - w[1]).abs());
        assert!(off <= 4e-6, "h {h} c {c}: end {p:?}, not {w:?}");
    }
    let (lo, hi) = b.curve.knot_vector().ends();
    for i in 0..=64 {
        let t = lo + (hi - lo) * f64::from(i) / 64.0;
        let [x, y, z] = b.curve.point(t, Approach::Above).unwrap();
        let net = h + c * x * y * y * y;
        assert!(
            z.abs() <= 1e-6 && net.abs() <= 1e-6,
            "h {h} c {c}: ({x} {y} {z})"
        );
    }
}

/// A crossing a quarter and three quarters of the resolution off the square's side is one curve
/// from end to end in both modes and orders, on the closed form; the slightest twist at the
/// lesser height may be refused, and none is answered with no curve in it.
#[test]
fn a_crossing_beside_a_side_within_the_resolution_is_traced() {
    let mm = Length::from_mm;
    let square = patch(
        [0.0, 1.0],
        [-1.0, 1.0],
        1,
        vec![
            [0.0, -1.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
    );
    let reach = 1.5_f64;
    // The blossom of y^3 at the ends' mixes.
    let cube = [-1.0, 1.0, -1.0, 1.0].map(|s| s * reach * reach * reach);
    for h in [0.25e-6, 0.75e-6] {
        for c in [0.05, 1e-2, 1e-3, 1e-4] {
            let mut pts = Vec::new();
            for x in [-1.0, 1.0] {
                for (y, k) in [-reach, -0.5, 0.5, reach].into_iter().zip(cube) {
                    pts.push([x, y, h + c * x * k]);
                }
            }
            let twist = patch([-1.0, 1.0], [-reach, reach], 3, pts);
            for [p, q] in [[&square, &twist], [&twist, &square]] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let got = intersect_crossing_under(
                        &p.0,
                        &p.1,
                        &q.0,
                        &q.1,
                        [Accuracy::new(mm(1e-6)).unwrap(); 2],
                        [mm(0.0); 2],
                        &[],
                        Resolution::new(mm(1e-6)).unwrap(),
                        mm(1e-3),
                        true,
                        proofs,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    );
                    match got {
                        Ok(d) => {
                            let (t, _) = d.settle_with(|_| {});
                            crosses(&t, h, c);
                        }
                        Err(e) => assert!(
                            (h, c) == (0.25e-6, 1e-4)
                                && !matches!(e.error, SsiError::Budget(_) | SsiError::Stopped),
                            "h {h} c {c} {proofs:?}: {:?}",
                            e.error
                        ),
                    }
                }
            }
        }
    }
}
