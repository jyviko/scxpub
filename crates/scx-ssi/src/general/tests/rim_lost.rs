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

use super::super::loops::Side;
use super::super::rims::{Rims, rims};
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

/// What `t` has wrong of the crossing, if anything: it holds one curve off the side `x = 0`,
/// whose ends are the closed form's, and between them it lies in the square's plane and on the
/// net.
fn wrong_of(t: &Traced, h: f64, c: f64) -> Option<String> {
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
        return Some(format!(
            "{} curves through the patches of {}, {} touches, {} regions",
            through.len(),
            t.branches.len(),
            t.touches.len(),
            t.coincident.len()
        ));
    };
    let mut got = ends(b);
    got.sort_by(|p, q| p[0].total_cmp(&q[0]));
    let want = [[h / c, -1.0], [1.0, -fmath::cbrt(h / c)]];
    // An arc ends at its start point on a side to four coincidences (the march's own reach).
    for (p, w) in got.iter().zip(want) {
        let off = (p[0] - w[0]).abs().max((p[1] - w[1]).abs());
        if off > 4e-6 {
            return Some(format!("end {p:?}, not {w:?}"));
        }
    }
    let (lo, hi) = b.curve.knot_vector().ends();
    (0..=64).find_map(|i| {
        let t = lo + (hi - lo) * f64::from(i) / 64.0;
        let [x, y, z] = b.curve.point(t, Approach::Above).unwrap();
        let net = h + c * x * y * y * y;
        (z.abs() > 1e-6 || net.abs() > 1e-6).then(|| format!("({x} {y} {z}) is off the patches"))
    })
}

/// What the crossing of height `h` and twist `c` comes to, for each order and mode: `Ok(true)`
/// where it is traced on the closed form, `Ok(false)` where it is refused.
fn outcomes(h: f64, c: f64) -> Vec<(String, Result<bool, String>)> {
    let mm = Length::from_mm;
    let square = square();
    let reach = 1.5_f64;
    // The blossom of y^3 at the ends' mixes.
    let cube = [-1.0, 1.0, -1.0, 1.0].map(|s| s * reach * reach * reach);
    let mut pts = Vec::new();
    for x in [-1.0, 1.0] {
        for (y, k) in [-reach, -0.5, 0.5, reach].into_iter().zip(cube) {
            pts.push([x, y, h + c * x * k]);
        }
    }
    let twist = patch([-1.0, 1.0], [-reach, reach], 3, pts);
    let mut out = Vec::new();
    for (order, [p, q]) in [
        ("square first", [&square, &twist]),
        ("net first", [&twist, &square]),
    ] {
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
            let got = match got {
                Ok(d) => wrong_of(&d.settle_with(|_| {}).0, h, c).map_or(Ok(true), Err),
                Err(e) if matches!(e.error, SsiError::Budget(_) | SsiError::Stopped) => {
                    Err(format!("{:?}", e.error))
                }
                Err(_) => Ok(false),
            };
            out.push((format!("h {h:e} c {c:e}, {order}, {proofs:?}"), got));
        }
    }
    out
}

/// A crossing a quarter and three quarters of the resolution off the square's side is one curve
/// from end to end in both modes and orders, on the closed form; the slightest twist at the
/// lesser height may be refused, and none is answered with no curve in it. Every pair that is
/// not is named.
#[test]
fn a_crossing_beside_a_side_within_the_resolution_is_traced() {
    let mut wrong = Vec::new();
    for h in [0.25e-6, 0.75e-6] {
        for c in [0.05, 1e-2, 1e-3, 1e-4] {
            for (at, got) in outcomes(h, c) {
                match got {
                    Ok(true) => {}
                    Ok(false) if (h, c) == (0.25e-6, 1e-4) => {}
                    Ok(false) => wrong.push(format!("{at}: refused")),
                    Err(e) => wrong.push(format!("{at}: {e}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Pairs whose crossing leaves by a side that stays within the tolerance of the net for over a
/// hundredth of its length, down to a hundredth of the resolution off it: one curve on the closed
/// form in both modes and orders (row PF2812: with that range read as a stretch, Sample refused
/// them, and answered the last with a curve that ends off the crossing). One may be refused.
#[test]
fn a_crossing_out_through_a_long_near_range_is_traced() {
    let mut wrong = Vec::new();
    for (h, c) in [
        (1e-7, 1e-2),
        (1e-7, 1e-3),
        (0.25e-6, 3e-4),
        (0.75e-6, 5e-5),
        (0.99e-6, 3e-4),
        (0.99e-6, 1e-4),
        (1e-8, 1e-3),
    ] {
        for (at, got) in outcomes(h, c) {
            match got {
                Ok(true) => {}
                // Both its ends are found; the side `x = 0` is read as coincident there.
                Ok(false) if (h, c) == (0.25e-6, 3e-4) => {}
                Ok(false) => wrong.push(format!("{at}: refused")),
                Err(e) => wrong.push(format!("{at}: {e}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// What the sides of `a` and `b` hold ([`rims`]), in `proofs`.
fn sides(a: &(Surface, Extent2d), b: &(Surface, Extent2d), proofs: Proofs) -> Rims {
    let res = Resolution::new(Length::from_mm(1e-6)).unwrap();
    rims(
        [&a.0, &b.0],
        [&a.1, &b.1],
        res,
        res.zone(),
        proofs,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap()
}

/// The square `z = 0` over `x` in 0..1 and `y` in -1..1.
fn square() -> (Surface, Extent2d) {
    patch(
        [0.0, 1.0],
        [-1.0, 1.0],
        1,
        vec![
            [0.0, -1.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
    )
}

/// The square's side `x = 1` lies along the end of the net `z = h + c x y^3`, within the
/// tolerance of it for a tenth of its length, and goes through it once, across the crossing: a
/// point there, no stretch, though the range is long (row PF2812: the stretch took the crossing's
/// start with it). So does the net's own side.
#[test]
fn a_range_the_crossing_runs_across_is_a_point() {
    let reach = 1.5_f64;
    let cube = [-1.0, 1.0, -1.0, 1.0].map(|s| s * reach * reach * reach);
    for (h, c) in [
        (0.25e-6, 1e-2),
        (0.25e-6, 1e-3),
        (0.75e-6, 5e-5),
        // The surfaces cross at 1.4e-6 there, under the angle taken for parallel.
        (1e-8, 1e-3),
    ] {
        let mut pts = Vec::new();
        for x in [-1.0, 1.0] {
            for (y, k) in [-reach, -0.5, 0.5, reach].into_iter().zip(cube) {
                pts.push([x, y, h + c * x * k]);
            }
        }
        let twist = patch([-1.0, 1.0], [-reach, reach], 3, pts);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for r in [
                sides(&square(), &twist, proofs),
                sides(&twist, &square(), proofs),
            ] {
                let at = format!("h {h} c {c} {proofs:?}: {r:?}");
                assert!(r.undecided.is_empty(), "{at}");
                assert!(r.stretches.iter().all(|s| s.on.1 != Side::UHigh), "{at}");
                let there: Vec<_> = r.points.iter().filter(|p| p.point.x > 0.5).collect();
                assert!(!there.is_empty(), "{at}");
                // The root, to a height of 1e-15 over the slope there.
                let y = -fmath::cbrt(h / c);
                let slack = 1e-15 / (3.0 * c * y * y);
                for p in there {
                    assert!((p.point.y - y).abs() <= slack.max(1e-12), "{y}, {at}");
                }
            }
        }
    }
}

/// A wall standing on the curve `z = h + c y^3` crosses the plane `z = 0` along the plane's end,
/// `x = 1`, as far as its foot is below it: from the corner to where the foot comes through. That
/// range stays a stretch, for the crossing runs along it.
#[test]
fn a_range_the_crossing_runs_along_is_a_stretch() {
    let (h, c, reach) = (0.25e-6, 1e-2, 1.5_f64);
    let cube = [-1.0, 1.0, -1.0, 1.0].map(|s| s * reach * reach * reach);
    let mut pts = Vec::new();
    for z in [0.0, 1.0] {
        for (y, k) in [-reach, -0.5, 0.5, reach].into_iter().zip(cube) {
            pts.push([1.0, y, z + h + c * k]);
        }
    }
    let wall = patch([0.0, 1.0], [-reach, reach], 3, pts);
    let through = -fmath::cbrt(h / c);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let r = sides(&wall, &square(), proofs);
        assert!(!r.stretches.is_empty(), "{proofs:?}: {r:?}");
        let mut whole = false;
        for s in &r.stretches {
            assert_eq!(s.on, (1, Side::UHigh), "{proofs:?}");
            let [from, to] = [&s.ends[0], &s.ends[1]].map(|e| e.point.y);
            if from <= -1.0 + 1e-12 {
                whole = (to - through).abs() <= 1e-6;
                continue;
            }
            // Past there the foot is off the plane: a further piece is one within the tolerance.
            for y in [from, to] {
                let foot = (h + c * y * y * y).abs();
                assert!(
                    y >= through - 1e-6 && foot <= 1e-6,
                    "{proofs:?}: {from} to {to}"
                );
            }
        }
        assert!(whole, "{proofs:?}: {r:?}");
    }
}
