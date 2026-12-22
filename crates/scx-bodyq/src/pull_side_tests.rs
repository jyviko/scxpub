// Written for solidcorex. Apache-2.0. Cases ported from solidcore's `query/pull_side.rs` tests.
//! Which surfaces touch and which planes are one, on the surfaces alone.
#![allow(clippy::unwrap_used)]

use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface, Torus};

use super::{grouped, one_plane, tangent};

const Z: [f64; 3] = [0.0, 0.0, 1.0];

fn vec([x, y, z]: [f64; 3]) -> Vec3 {
    Vec3::new(x, y, z)
}

fn at([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let across = if z[0].abs() < 0.9 { Vec3::X } else { Vec3::Y };
    Frame::new(at(o), vec(z), across).unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn cylinder(o: [f64; 3], axis: [f64; 3], r: f64) -> Surface {
    Surface::Cylinder(Cylinder::new(frame(o, axis), mm(r), Sense::Forward).unwrap())
}

fn torus(o: [f64; 3], major: f64, minor: f64) -> Surface {
    Surface::Torus(Torus::new(frame(o, Z), mm(major), mm(minor), Sense::Forward).unwrap())
}

fn flat(n: [f64; 3], o: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

/// A box of half size `half` about `c`.
fn around(c: [f64; 3], half: f64) -> Extent3d {
    let h = Vec3::new(half, half, half);
    Extent3d::from_corners(at(c) - h, at(c) + h).unwrap()
}

fn plane(n: [f64; 3], o: [f64; 3]) -> (Point3, Vec3) {
    let n = vec(n);
    (at(o), n * (1.0 / n.length()))
}

/// A cylinder and a plane along its side, a torus and the coaxial cylinder its tube meets, and a
/// torus and a square plane its tube touches are tangent, either way round; moved by a
/// thousandth, or turned, none is.
#[test]
fn a_round_touches_a_plane_and_a_torus_what_its_tube_meets() {
    let side = cylinder([0.0; 3], Z, 3.0);
    let ring = torus([0.0, 0.0, 5.0], 2.0, 1.0);
    for (a, b, touch) in [
        (&side, flat([1.0, 0.0, 0.0], [3.0, 7.0, 0.0]), true),
        (&side, flat([1.0, 0.0, 0.0], [3.001, 7.0, 0.0]), false),
        (&side, flat([1.0, 0.0, 0.001], [3.0, 7.0, 0.0]), false),
        (&ring, cylinder([0.0; 3], Z, 3.0), true),
        (&ring, cylinder([0.0; 3], Z, 1.0), true),
        (&ring, cylinder([0.0; 3], Z, 2.0), false),
        (&ring, cylinder([0.001, 0.0, 0.0], Z, 3.0), false),
        (&ring, cylinder([0.0; 3], [0.0, 0.001, 1.0], 3.0), false),
        (&ring, flat(Z, [0.0, 0.0, 6.0]), true),
        (&ring, flat(Z, [9.0, 0.0, 4.0]), true),
        (&ring, flat(Z, [0.0, 0.0, 5.0]), false),
        (&side, flat(Z, [0.0, 0.0, 3.0]), false),
    ] {
        assert_eq!(tangent(a, &b), touch, "{a:?} {b:?}");
        assert_eq!(tangent(&b, a), touch, "{b:?} {a:?}");
    }
}

/// Two planes are one where they lie within the tolerance all over the box: near the origin and
/// far from it, and tilted by 5e-7 rad, which 5e-4 mm holds over 2 m and 5e-6 mm over 20 mm.
/// Points far from the box make them one only at a tolerance their rounding allows.
#[test]
fn planes_are_one_within_a_tolerance_all_over_the_box() {
    let small = around([0.0, 0.0, 6.0], 10.0);
    let (level, tilted) = (
        plane(Z, [0.0, 0.0, 6.0]),
        plane([5e-7, 0.0, 1.0], [0.0, 0.0, 6.0]),
    );
    let wide = around([0.0, 0.0, 6.0], 1000.0);
    let far = 1e8;
    let distant = around([0.0, 0.0, far], 10.0);
    let foot = plane(Z, [-1e9, 0.0, 6.0]);
    let other = plane(Z, [0.0, 1e9, 6.0]);
    let corner = [1.0, 1.0, 0.0];
    let slant = [1.0, 1.0, 1.0];
    for (a, b, tol, bx, one) in [
        (
            level,
            plane([0.0, 0.0, -1.0], [4.0, 2.0, 6.0]),
            1e-6,
            &small,
            true,
        ),
        (level, plane(Z, [0.0, 0.0, 5.0]), 1e-6, &small, false),
        (
            plane(Z, [0.0, 0.0, far]),
            plane(Z, [3.0, 1.0, far]),
            1e-6,
            &distant,
            true,
        ),
        (
            plane(Z, [0.0, 0.0, far]),
            plane(Z, [0.0, 0.0, far + 1.0]),
            1e-6,
            &distant,
            false,
        ),
        (level, tilted, 5.1e-4, &wide, true),
        (level, tilted, 4.9e-4, &wide, false),
        (level, tilted, 5.1e-6, &small, true),
        (level, tilted, 4.9e-6, &small, false),
        (foot, other, 1e-4, &small, true),
        (foot, other, 1e-6, &small, false),
        // about 1.08e-5 mm and 4.1e-7 mm apart
        (
            plane(corner, [0.0; 3]),
            plane(corner, [1e11, -99_999_999_999.999_98, 0.0]),
            3.46e-6,
            &around([0.0; 3], 10.0),
            false,
        ),
        (
            plane(slant, [1e10, -1.25e9, -8.75e9]),
            plane(slant, [1e10, -1_249_999_999.999_999_3, -8.75e9]),
            3.46e-7,
            &around([0.0; 3], 1.0),
            false,
        ),
    ] {
        assert_eq!(one_plane(a, b, tol, bx), one, "{a:?} {b:?} at {tol}");
        assert_eq!(one_plane(b, a, tol, bx), one, "{b:?} {a:?} at {tol}");
    }
}

/// Every plane of a group lies on its first: three 0, 0.75 and 1.5 tolerances up make two groups
/// in that order, and one with the middle one first.
#[test]
fn a_group_of_planes_is_within_the_tolerance_of_its_first() {
    let (tol, bx) = (1e-3, around([0.0; 3], 5.0));
    let up = |t: f64| Some(plane(Z, [0.0, 0.0, t * tol]));
    let groups = |p: &[_]| grouped(p, tol, &bx);
    assert_eq!(
        groups(&[up(0.0), up(0.75), up(1.5)]),
        [Some(0), Some(0), Some(2)]
    );
    assert_eq!(groups(&[up(0.75), up(0.0), up(1.5)]), [Some(0); 3]);
    assert_eq!(groups(&[None, up(0.0), None]), [None, Some(1), None]);
}
