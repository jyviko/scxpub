// Written for solidcorex. Apache-2.0.
//! A Boolean reads a NURBS face as a cylinder, cone or sphere only where its iso curves are
//! circles within the pin's scaled zero (row `PF5121`, Brett's `stacked_ovals`): the pin's
//! `Cone::is_nurb_surface_cone` and `Sphere::is_nurb_surface_sphere` require that before they
//! take a net as the analytic, and [`analytic_reading`] carries the test.
//!
//! **The ellipse sliver.** The ellipse `x = 10 cos t, y = 15 sin t` from `y = 0` to `y = 1`
//! (control points `(10, 0)`, `(10, 0.5005568)`, `(9.977753, 1)`, middle weight `cos(t1 / 2)`,
//! `t1 = asin(1 / 15)`) extruded 10 stays within 1.3e-6 of its circle of curvature, radius
//! 22.5, near the axis: inside the zone, so the zone's bound alone read it as a cylinder of
//! radius 22.475. Its legs differ by 6e-4, so it is no circular arc, and the pin keeps the net.
//!
//! **The arc sliver.** The circle of radius 22.5 through `(10, 0)` (centre `(-12.5, 0)`) over
//! the same height is a circular arc by its control points, and stays a cylinder of radius
//! 22.5.
//!
//! **The ellipsoid.** A sphere's octant of radius 5 stretched along its axis by `1 + 2e-7`
//! (1e-6 at the pole) has meridians that are no circles: it keeps its net, where the sphere's
//! octant reads as its sphere.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::analytic_reading;
use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, ParamAxis};
use scx_surface::{Sphere, Surface};

fn read(net: NurbsSurface<3>) -> Option<Surface> {
    analytic_reading(
        &Surface::Nurbs(Arc::new(net)),
        Document::default().resolution(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The rational quadratic from `p0` with corner `p1` to `p2`, middle weight `w`, in the
/// `z = 0` plane, extruded to `z = 10`: rows along u (two, degree 1), columns along v.
fn extruded(p: [[f64; 2]; 3], w: f64) -> NurbsSurface<3> {
    let at = |z: f64| p.map(|[x, y]| [x, y, z]);
    let points: Vec<[f64; 3]> = at(0.0).into_iter().chain(at(10.0)).collect();
    let weights = vec![1.0, w, 1.0, 1.0, w, 1.0];
    NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(2, 3, points).unwrap(),
        Some(Net::new(2, 3, weights).unwrap()),
    )
    .unwrap()
}

#[test]
fn an_ellipse_sliver_near_its_axis_keeps_its_net() {
    let t1 = fmath::asin(1.0_f64 / 15.0);
    let p2 = [10.0 * fmath::cos(t1), 1.0];
    // the corner: where the tangent at p2, (-10 sin t1, 15 cos t1), meets x = 10
    let s = (10.0 - p2[0]) / (-10.0 * fmath::sin(t1));
    let p1 = [10.0, 1.0 + s * 15.0 * fmath::cos(t1)];
    assert!((p1[1] - 0.500_556_8).abs() < 1e-7, "{p1:?}");
    let net = extruded([[10.0, 0.0], p1, p2], fmath::cos(0.5 * t1));
    assert_eq!(read(net), None);
}

#[test]
fn a_circular_arc_sliver_is_still_its_cylinder() {
    let r = 22.5;
    let t1 = fmath::asin(1.0_f64 / r);
    let c = [-12.5, 0.0];
    let p2 = [c[0] + r * fmath::cos(t1), r * fmath::sin(t1)];
    let p1 = [10.0, r * fmath::tan(0.5 * t1)];
    let net = extruded([[10.0, 0.0], p1, p2], fmath::cos(0.5 * t1));
    match read(net) {
        Some(Surface::Cylinder(cyl)) => {
            assert!((cyl.radius().mm() - r).abs() < 1e-9, "{cyl:?}");
        }
        other => panic!("not the cylinder: {other:?}"),
    }
}

fn octant() -> NurbsSurface<3> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ball = Sphere::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
    // u in turns (a quarter turn), v from the equator (0.5) to the pole
    let over = Extent2d::from_bounds(0.0, 0.5, 0.25, 1.0).unwrap();
    ball.to_nurbs(&over).unwrap()
}

/// `octant` with its pole's control points moved to `at(i)` for the `i`th of them, the pole at `z` 5.
fn octant_to(at: impl Fn(usize, [f64; 3]) -> [f64; 3]) -> NurbsSurface<3> {
    let net = octant();
    let cols = net.points().ncols();
    let mut k = 0;
    let points = net.points().map(|&p| {
        let (i, j) = (k / cols, k % cols);
        k += 1;
        if j + 1 == cols { at(i, p) } else { p }
    });
    net.with_points(points).unwrap()
}

/// An octant whose pole is one point as numbers is its sphere.
#[test]
fn a_spheres_octant_is_its_sphere() {
    match read(octant_to(|_, _| [0.0, 0.0, 5.0])) {
        Some(Surface::Sphere(s)) => assert!((s.radius().mm() - 5.0).abs() < 1e-9, "{s:?}"),
        other => panic!("not the sphere: {other:?}"),
    }
}

/// Row `PF6664`: a Boolean writes a face as the sphere in the net's place, side and all, so it keeps a
/// net whose side is not proved to its pole. The octant's own pole is a point by rounding only (its
/// control points there are some `1e-16` mm apart); with those points on the far side of the axis the
/// net does face the other way beside the pole. The sphere was read in both.
#[test]
fn an_octant_whose_pole_is_a_point_by_rounding_keeps_its_net() {
    let ends = |n: &NurbsSurface<3>| {
        let d = n.domain();
        [
            n.one_point_exactly(ParamAxis::U, d.y_max()),
            n.boundary_collapsed(Boundary::VMax, 0.0).unwrap(),
        ]
    };
    let own = octant();
    assert_eq!(ends(&own), [false, true]);
    assert_eq!(read(own), None);
    let e = 5.0 * f64::EPSILON;
    let turned = octant_to(|i, _| match i {
        0 => [-e, 0.0, 5.0],
        1 => [-e, -e, 5.0],
        _ => [0.0, -e, 5.0],
    });
    assert_eq!(ends(&turned), [false, true]);
    assert_eq!(read(turned), None);
}

#[test]
fn an_ellipsoids_octant_within_the_zone_keeps_its_net() {
    let net = octant();
    let stretched = net.points().map(|&[x, y, z]| [x, y, z * (1.0 + 2e-7)]);
    let net = net.with_points(stretched).unwrap();
    assert_eq!(read(net), None);
}
