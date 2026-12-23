// Written for solidcorex. Apache-2.0.
//! [`same_revolution`] (PF1392): ported from solidcore 303f928276's
//! `same_revolution_matches_rotated_and_reversed_halves_and_rejects_opposite_sides`
//! (`query/same_surface.rs`). The pin's `forward` flag is the natural normal's sense here: a
//! profile run the other way flips it, so the reversed half's outward side is `false`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Procedural, Revolution, Surface, same_revolution};

fn rev_w(origin: [f64; 3], axis: [f64; 3], pts: [[f64; 3]; 3], w: Option<[f64; 3]>) -> Surface {
    let c = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        pts.to_vec(),
        w.map(|w| w.to_vec()),
    )
    .unwrap();
    let g = Curve::Nurbs(Arc::new(c));
    let r = Revolution::new(
        &g,
        scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
        Point3::from_array(origin),
        Vec3::from_array(axis),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

fn rev(origin: [f64; 3], axis: [f64; 3], pts: [[f64; 3]; 3]) -> Surface {
    rev_w(origin, axis, pts, None)
}

fn same(a: &Surface, ao: bool, b: &Surface, bo: bool, tol: f64) -> bool {
    same_revolution(
        a,
        ao,
        b,
        bo,
        Resolution::new(Length::from_mm(tol)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

const Z: [f64; 3] = [0.0, 0.0, 1.0];
const O: [f64; 3] = [0.0, 0.0, 0.0];

#[test]
fn same_revolution_matches_rotated_and_reversed_halves_and_rejects_opposite_sides() {
    let half_pos = rev(
        O,
        Z,
        [[20.0, 0.0, 0.0], [24.0, 0.0, 15.0], [20.0, 0.0, 30.0]],
    );
    // The same wall's profile in the -X half-plane.
    let half_neg = rev(
        O,
        Z,
        [[-20.0, 0.0, 0.0], [-24.0, 0.0, 15.0], [-20.0, 0.0, 30.0]],
    );
    // The same wall with its profile run the other way: its natural normal flipped.
    let half_rev_v = rev(
        O,
        Z,
        [[0.0, 20.0, 30.0], [0.0, 24.0, 15.0], [0.0, 20.0, 0.0]],
    );
    let thicker = rev(
        O,
        Z,
        [[20.0, 0.0, 0.0], [25.0, 0.0, 15.0], [20.0, 0.0, 30.0]],
    );
    assert!(same(&half_pos, true, &half_neg, true, 1e-6));
    assert!(same(&half_pos, true, &half_rev_v, false, 1e-6));
    // Opposite outward sides must not merge.
    assert!(!same(&half_pos, true, &half_neg, false, 1e-6));
    assert!(!same(&half_pos, true, &half_rev_v, true, 1e-6));
    // A different bulge must not merge.
    assert!(!same(&half_pos, true, &thicker, true, 1e-6));

    // The axis gap is symmetric when the origins sit far apart along the axis.
    let tilt = 1e-6_f64;
    let tilted = [tilt, 0.0, (1.0 - tilt * tilt).sqrt()];
    let high = [
        [20.0, 0.0, 1000.0],
        [20.0, 0.0, 1000.5],
        [20.0, 0.0, 1001.0],
    ];
    let high_a = rev(O, Z, high);
    let high_b = rev([0.0, 0.0, 1000.0], tilted, high);
    assert_eq!(
        same(&high_a, true, &high_b, true, 1e-4),
        same(&high_b, true, &high_a, true, 1e-4)
    );

    // Parallel axes 0.75 tol apart sharing a profile differ by 1.5 tol on the far side.
    let tol = 1e-3;
    let line = [[20.0, 0.0, 0.0], [20.0, 0.0, 15.0], [20.0, 0.0, 30.0]];
    let off_a = rev(O, Z, line);
    let off_b = rev([0.75 * tol, 0.0, 0.0], Z, line);
    assert!(!same(&off_a, true, &off_b, true, tol));

    // Profiles far from the origin under a small axis tilt drift by about 1 at z = 1e6.
    let far = [
        [20.0, 0.0, 1e6],
        [20.0, 0.0, 1e6 + 15.0],
        [20.0, 0.0, 1e6 + 30.0],
    ];
    let far_a = rev(O, Z, far);
    let far_b = rev(O, tilted, far);
    assert!(!same(&far_a, true, &far_b, true, 1e-3));

    // A small middle-weight change moves the barrel's middle past tol = 1e-12: not the
    // control-net shortcut.
    let w1 = 1.0 + f64::from_bits(0x3E00_0000_0000_0000); // 1 + 2^-31
    let rat_b = rev_w(
        O,
        Z,
        [[20.0, 0.0, 0.0], [24.0, 0.0, 15.0], [20.0, 0.0, 30.0]],
        Some([1.0, w1, 1.0]),
    );
    assert!(!same(&half_pos, true, &rat_b, true, 1e-12));
}

#[test]
fn a_revolution_is_itself_and_its_own_net() {
    let a = rev(
        O,
        Z,
        [[20.0, 0.0, 0.0], [24.0, 0.0, 15.0], [20.0, 0.0, 30.0]],
    );
    assert!(same(&a, true, &a, true, 1e-9));
    assert!(!same(&a, true, &a, false, 1e-9));
    // Turned about its own axis: the same surface.
    let turned = rev(
        O,
        Z,
        [[0.0, -20.0, 0.0], [0.0, -24.0, 15.0], [0.0, -20.0, 30.0]],
    );
    assert!(same(&a, true, &turned, true, 1e-9));
    // The axis given the other way: u turns the other way, so the natural normal flips.
    let down = rev(
        O,
        [0.0, 0.0, -1.0],
        [[20.0, 0.0, 0.0], [24.0, 0.0, 15.0], [20.0, 0.0, 30.0]],
    );
    assert!(same(&a, true, &down, false, 1e-9));
    assert!(!same(&a, true, &down, true, 1e-9));
    // A procedural revolution's exact NURBS net reads back as the revolution.
    let Surface::Procedural(p) = &a else { panic!() };
    if let Some(net) = p.exact_net() {
        let n = Surface::Nurbs(Arc::new(net.clone()));
        assert!(same(&a, true, &n, true, 1e-6));
    }
}

#[test]
fn other_kinds_are_not_revolutions_here() {
    let a = rev(
        O,
        Z,
        [[20.0, 0.0, 0.0], [24.0, 0.0, 15.0], [20.0, 0.0, 30.0]],
    );
    let plane = Surface::Plane(scx_surface::Plane::new(scx_num::frame::Frame::WORLD));
    assert!(!same(&a, true, &plane, true, 1e-6));
    assert!(!same(&plane, true, &plane, true, 1e-6));
}

/// The exact net of the revolution `s` over the half turn, `u` in `[0, 1/2]` (`u` counts turns).
fn half_net(s: &Surface) -> scx_nurbs_surface::NurbsSurface<3> {
    let p = match s {
        Surface::Procedural(p) => Some(p),
        _ => None,
    }
    .expect("a procedural revolution");
    p.to_nurbs(&scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap())
        .unwrap()
}

/// A net whose turn runs along `v` (the pin's `derive_revolution` reads `u`, then `v`) is the
/// same revolution as the net turning along `u` it transposes, with its natural normal the
/// other way: its outward side is the other flag.
#[test]
fn a_net_turning_along_v_is_read_with_its_normal_reversed() {
    let a = rev(
        O,
        Z,
        [[20.0, 0.0, 0.0], [24.0, 0.0, 15.0], [20.0, 0.0, 30.0]],
    );
    let net = half_net(&a);
    // The net as made, turning along `u`: the revolution's own normal.
    let along_u = Surface::Nurbs(Arc::new(net.clone()));
    assert!(same(&a, true, &along_u, true, 1e-6));
    let swapped = Surface::Nurbs(Arc::new(net.swapped()));
    assert!(same(&a, true, &swapped, false, 1e-6));
    assert!(!same(&a, true, &swapped, true, 1e-6));
    assert!(same(&along_u, true, &swapped, false, 1e-6));
    // Two nets, each turning along `v`: their flags compare as they are.
    assert!(same(&swapped, true, &swapped, true, 1e-6));
    assert!(!same(&swapped, true, &swapped, false, 1e-6));
    // The other half, turning along `v` too, from the -X half-plane.
    let b = rev(
        O,
        Z,
        [[-20.0, 0.0, 0.0], [-24.0, 0.0, 15.0], [-20.0, 0.0, 30.0]],
    );
    let other = Surface::Nurbs(Arc::new(half_net(&b).swapped()));
    assert!(same(&swapped, false, &other, false, 1e-6));
    assert!(same(&a, true, &other, false, 1e-6));
    // A thicker barrel turning along `v` is another surface.
    let thicker = rev(
        O,
        Z,
        [[20.0, 0.0, 0.0], [25.0, 0.0, 15.0], [20.0, 0.0, 30.0]],
    );
    let fat = Surface::Nurbs(Arc::new(half_net(&thicker).swapped()));
    assert!(!same(&swapped, true, &fat, true, 1e-6));
    // A net turning along neither direction is no revolution: a bent sheet.
    let sheet = Surface::Nurbs(Arc::new(
        scx_nurbs_surface::NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            scx_nurbs_surface::Net::new(
                2,
                2,
                vec![
                    [0.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [1.0, 1.0, 1.0],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap(),
    ));
    assert!(!same(&sheet, true, &sheet, true, 1e-6));
}

/// A revolution about `z` of a quadratic net in the `x`, `z` plane.
fn turned(knots: Vec<f64>, pts: &[[f64; 2]]) -> (NurbsCurve<3>, Surface) {
    let ends = (knots[0], knots[knots.len() - 1]);
    let pts = pts.iter().map(|&[x, z]| [x, 0.0, z]).collect();
    let c = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, None).unwrap();
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(c.clone())),
        scx_num::extent1d::Extent1d::new(ends.0, ends.1).unwrap(),
        Point3::from_array(O),
        Vec3::from_array(Z),
    )
    .unwrap();
    (
        c,
        Surface::Procedural(Arc::new(Procedural::new(r).unwrap())),
    )
}

/// A net whose bulge depends on the four knots between its ends.
const BULGED: [[f64; 2]; 7] = [
    [20.0, 0.0],
    [20.0, 5.0],
    [20.0, 10.0],
    [30.0, 15.0],
    [20.0, 20.0],
    [20.0, 25.0],
    [20.0, 30.0],
];

/// [`BULGED`] on the knots `inner` between `ends`, its bulge at `mid` out to `reach`.
fn bulged(ends: [f64; 2], inner: [f64; 4], mid: f64, reach: f64) -> Surface {
    let knots = [&[ends[0]; 3][..], &inner, &[ends[1]; 3]].concat();
    let (c, s) = turned(knots, &BULGED);
    let at = c.point(mid, scx_nurbs::Approach::Above).unwrap()[0];
    assert!((at - reach).abs() < 0.01, "{at}");
    s
}

/// The two are never told one surface, in either order; `out` is the second's outward side.
fn never_one(a: &Surface, b: &Surface, out: bool) {
    let zone = Resolution::new(Length::from_mm(1e-5)).unwrap();
    for ((a, ao), (b, bo)) in [((a, true), (b, out)), ((b, out), (a, true))] {
        let budget = &mut Budget::new(100_000);
        let said = same_revolution(a, ao, b, bo, zone, budget, &Stop::new());
        assert!(!matches!(said, Ok(true)), "{said:?}");
    }
}

/// PF7361: one net on knots less than 1e-12 apart, four of them within a stretch of 9e-13: the
/// bulge there reaches 29 from the axis on the one and 25.6 on the other. Two surfaces.
#[test]
fn knots_a_little_apart_in_a_short_stretch_are_two_surfaces() {
    let near = |at: [f64; 4]| at.map(|k| 0.5 + k * 1e-13);
    let mid = 0.5 + 4.5e-13;
    let a = bulged([0.0, 1.0], near([0.0, 4.0, 5.0, 9.0]), mid, 29.0);
    let b = bulged([0.0, 1.0], near([0.0, 1.0, 8.0, 9.0]), mid, 25.625);
    never_one(&a, &b, true);
}

/// Review 1227D: the same two bulges, their knots whole numbers between ends so far off that
/// all four are 0.5 of the range to a rounding; and the second net run backwards.
#[test]
fn stretches_lost_to_the_range_of_the_knots_are_two_surfaces() {
    // 2^58
    let t = 288_230_376_151_711_744.0;
    let a = bulged([-t, t], [0.0, 4.0, 5.0, 9.0], 4.5, 29.0);
    let b = bulged([-t, t], [0.0, 1.0, 8.0, 9.0], 4.5, 25.625);
    never_one(&a, &b, true);
    let mut back = BULGED;
    back.reverse();
    let knots = [-t, -t, -t, -9.0, -8.0, -1.0, 0.0, t, t, t];
    never_one(&a, &turned(knots.to_vec(), &back).1, false);
}

/// Knots a rounding apart, as one net carried to another range has them, are still read as one
/// from the nets, with no search.
#[test]
fn knots_a_rounding_apart_are_one_surface_at_once() {
    let pts = [[20.0, 0.0], [24.0, 10.0], [22.0, 20.0], [20.0, 30.0]];
    let on = |to: f64| {
        let knots = [0.0, 0.0, 0.0, 1.0 / 3.0, 1.0, 1.0, 1.0];
        turned(knots.map(|k| 0.1 + k * to).to_vec(), &pts).1
    };
    let zone = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let budget = &mut Budget::new(0);
    let said = same_revolution(&on(1.0), true, &on(7.3), true, zone, budget, &Stop::new());
    assert!(matches!(said, Ok(true)), "{said:?}");
}
