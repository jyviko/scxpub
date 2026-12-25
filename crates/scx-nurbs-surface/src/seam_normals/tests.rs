// Written for solidcorex. Apache-2.0.
//! The seam test of [`NurbsSurface::seam_normals_within`]: the pin's
//! `seam_normals_within_accepts_smooth_cylinder_and_refuses_creased_tube`, a sphere whose seam
//! runs through its two poles (the factored normal), and a seam turned by a small angle.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::fmath::powi;
use scx_nurbs::KnotVector;

use crate::{Net, NurbsSurface, ParamAxis};

/// The unit circle's nine control points (x, y, w), a quarter per span.
const CIRCLE: [(f64, f64, f64); 9] = [
    (1.0, 0.0, 1.0),
    (1.0, 1.0, FRAC_1_SQRT_2),
    (0.0, 1.0, 1.0),
    (-1.0, 1.0, FRAC_1_SQRT_2),
    (-1.0, 0.0, 1.0),
    (-1.0, -1.0, FRAC_1_SQRT_2),
    (0.0, -1.0, 1.0),
    (1.0, -1.0, FRAC_1_SQRT_2),
    (1.0, 0.0, 1.0),
];

fn circle_knots() -> KnotVector {
    KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap()
}

/// The full-turn cylinder of radius 1 and height 2, the turn along u, its points `at`.
fn cylinder(at: impl Fn(usize, f64, f64) -> (f64, f64)) -> NurbsSurface<3> {
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (i, &(x, y, w)) in CIRCLE.iter().enumerate() {
        let (x, y) = at(i, x, y);
        for z in [0.0, 2.0] {
            points.push([x, y, z]);
            weights.push(w);
        }
    }
    NurbsSurface::new(
        circle_knots(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(9, 2, points).unwrap(),
        Some(Net::new(9, 2, weights).unwrap()),
    )
    .unwrap()
}

/// A closed full-turn cylinder (u closed, degree 2 rational) has one normal either side of
/// its seam; a square tube has a right-angled crease there (the pin's test).
#[test]
fn the_cylinders_seam_is_within_and_the_square_tubes_is_creased() {
    let cyl = cylinder(|_, x, y| (x, y));
    assert!(cyl.seam_normals_within(ParamAxis::U, 3.0, 1e-5).unwrap());
    assert!(cyl.seam_normals_within(ParamAxis::U, -0.5, 1e-5).unwrap());

    let sq = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)];
    let points: Vec<[f64; 3]> = sq
        .iter()
        .flat_map(|&(x, y)| [[x, y, 0.0], [x, y, 2.0]])
        .collect();
    let tube = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(5, 2, points).unwrap(),
        None,
    )
    .unwrap();
    assert!(!tube.seam_normals_within(ParamAxis::U, 0.25, 1e-4).unwrap());
    assert!(tube.seam_normals_within(ParamAxis::U, 0.0, 1e-4).unwrap());
    // no distance or tolerance to prove against
    assert!(
        !tube
            .seam_normals_within(ParamAxis::U, f64::NAN, 1e-4)
            .unwrap()
    );
    assert!(!cyl.seam_normals_within(ParamAxis::U, 1.0, 0.0).unwrap());
}

/// The unit sphere, a half circle (along v, pole to pole) turned a full turn (along u): its
/// seam's patches each have a side collapsed to a pole, where the reduced normal vanishes;
/// the factored normal proves the seam.
#[test]
fn a_spheres_seam_through_its_poles_is_within() {
    let half = [
        (0.0, -1.0, 1.0),
        (1.0, -1.0, FRAC_1_SQRT_2),
        (1.0, 0.0, 1.0),
        (1.0, 1.0, FRAC_1_SQRT_2),
        (0.0, 1.0, 1.0),
    ];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for &(cx, cy, cw) in &CIRCLE {
        for &(r, z, hw) in &half {
            points.push([cx * r, cy * r, z]);
            weights.push(cw * hw);
        }
    }
    let sphere = NurbsSurface::new(
        circle_knots(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(9, 5, points).unwrap(),
        Some(Net::new(9, 5, weights).unwrap()),
    )
    .unwrap();
    assert!(sphere.seam_normals_within(ParamAxis::U, 1.0, 1e-6).unwrap());
    assert!(
        sphere
            .seam_normals_within(ParamAxis::U, -0.25, 1e-6)
            .unwrap()
    );
}

/// A cylinder whose net leaves its seam turned by about `e` (the first leg after the seam
/// tilted out of the circle's tangent): within where `|d| e` is well under `tol / 2`, not
/// where it is well over.
#[test]
fn a_seam_turned_by_a_small_angle_is_within_only_a_wide_enough_tolerance() {
    let e = 1e-4;
    let kinked = cylinder(|i, x, y| if i == 1 { (x + e, y) } else { (x, y) });
    assert!(kinked.seam_normals_within(ParamAxis::U, 1.0, 1e-2).unwrap());
    assert!(!kinked.seam_normals_within(ParamAxis::U, 1.0, 1e-6).unwrap());
}

/// A wall 50 high over one span of degree 5, closed in `u`: at the bottom its two legs at the
/// cut run one way, at the top they are `b` long and square to each other.
fn near_pole(b: f64) -> NurbsSurface<3> {
    let a = powi(2.0, -20);
    let bottom = [
        (0.0, 0.0),
        (a, 0.0),
        (1.0, 1.0),
        (-1.0, 1.0),
        (-a, 0.0),
        (0.0, 0.0),
    ];
    let top = [
        (0.0, 0.0),
        (b, 0.0),
        (0.0, 0.0),
        (0.0, 0.0),
        (0.0, -b),
        (0.0, 0.0),
    ];
    let points = bottom
        .iter()
        .zip(&top)
        .flat_map(|(p, q)| [[1.0 + p.0, 1.0 + p.1, 0.0], [1.0 + q.0, 1.0 + q.1, 50.0]])
        .collect();
    NurbsSurface::new(
        KnotVector::new(5, [[0.0; 6], [1.0; 6]].concat()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(6, 2, points).unwrap(),
        None,
    )
    .unwrap()
}

/// Row `PF7311` (review 1274B): a top within rounding of one point is not one. The legs there are
/// at a right angle, and beside it the normals are 9.8e-4 apart, over a limit of 1e-4. With the
/// top one point exactly the legs run one way all along the cut. Whichever parameter closes.
#[test]
fn a_side_near_one_point_is_not_read_as_a_pole() {
    for (b, within) in [(powi(2.0, -50), false), (0.0, true)] {
        let n = near_pole(b);
        for (n, axis) in [(n.swapped(), ParamAxis::V), (n, ParamAxis::U)] {
            assert!(n.closes(axis), "{b} {axis:?}");
            let got = n.seam_normals_within(axis, 1.0, 2e-4).unwrap();
            assert_eq!(got, within, "{b} {axis:?}");
        }
    }
}

/// The wall of [`near_pole`] made of its products at the weight 1.5, its foot on `(y, y)` and
/// its top `y` but for the second point's `x` and the last but one's `y`, both `x`.
fn of_products([x, y]: [f64; 2]) -> NurbsSurface<3> {
    let a = powi(2.0, -20);
    let foot = [
        (0.0, 0.0),
        (a, 0.0),
        (1.0, 1.0),
        (-1.0, 1.0),
        (-a, 0.0),
        (0.0, 0.0),
    ];
    let top = [(y, y), (x, y), (y, y), (y, y), (y, x), (y, y)];
    let products = foot
        .iter()
        .zip(&top)
        .flat_map(|(p, q)| [[y + p.0, y + p.1, 0.0], [q.0, q.1, 75.0]])
        .collect();
    NurbsSurface::from_homogeneous(
        KnotVector::new(5, [[0.0; 6], [1.0; 6]].concat()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(6, 2, products).unwrap(),
        Net::new(6, 2, vec![1.5; 12]).unwrap(),
    )
    .unwrap()
}

/// Row `PF7311` (review 1274T): products an ulp apart divide to one point and are not one. The
/// legs at the top are that ulp, at a right angle, and just below it the normals are 2.4e-4
/// apart, over a limit of 1e-4. With one product all along the top the cut is smooth. Whichever
/// parameter closes.
#[test]
fn products_that_divide_to_one_point_are_not_a_pole_by_that() {
    let x = 1.875 + f64::EPSILON;
    let y = x + f64::EPSILON;
    for (top, within) in [([x, y], false), ([y, y], true)] {
        let n = of_products(top);
        let first = n.points().get(0, 1).unwrap();
        assert!((0..6).all(|i| n.points().get(i, 1) == Some(first)));
        for (n, axis) in [(n.swapped(), ParamAxis::V), (n, ParamAxis::U)] {
            assert!(n.closes(axis), "{within} {axis:?}");
            let got = n.seam_normals_within(axis, 1.0, 2e-4).unwrap();
            assert_eq!(got, within, "{axis:?}");
        }
    }
}
