// Written for solidcorex. Apache-2.0.
//! What a wall's trim says of a film beside it, and not where its frame's origin lies.
#![allow(clippy::unwrap_used)]

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Cylinder, Plane};

use super::*;

/// A rod of radius `r` along `z`, its origin at `from` along the axis through `at`.
fn rod(at: Point3, z: Vec3, r: f64, from: f64) -> Cylinder {
    let f = Frame::new(at + z * from, z, Vec3::Y).unwrap();
    Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()
}

/// The box from `lo` to `hi`.
fn over(lo: [f64; 3], hi: [f64; 3]) -> Extent3d {
    let p = |a: [f64; 3]| Point3::new(a[0], a[1], a[2]);
    Extent3d::from_corners(p(lo), p(hi)).unwrap()
}

/// t2's rod (1232E): its axis rises 1e-6 and passes the plane at the frame's origin, a kilometre
/// from the trim, where it stands 0.99999 over the plane. There 1e-5 of height moves the side by
/// 0.00185, and the bound holds that wherever along the axis the origin lies.
#[test]
fn a_rod_trimmed_far_from_its_origin_is_read_at_its_trim() {
    let rise: f64 = 1e-6;
    let z = Vec3::new((1.0 - rise * rise).sqrt(), 0.0, rise);
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    let trim = over([999_986.0, -1.0, -0.1], [999_994.0, 1.0, 2.0]);
    let band = 2e-5;
    let side = |h: f64| (1.0 - h * h).sqrt();
    let moved = side(0.99999 - 1e-5 * 2.0) - side(0.99999 - 1e-5);
    let moved = moved.abs().max(side(0.99998) - side(0.99999));
    assert!(moved > 0.00185);
    let read = |from: f64| {
        let wall = Surface::Cylinder(rod(Point3::ORIGIN, z, 1.0, from));
        aside(&on, &wall, band, Some(&trim)).unwrap()
    };
    let (far, near) = (read(0.0), read(999_990.0));
    assert!(far >= moved && near >= moved, "{far} {near} {moved}");
    assert!((far - near).abs() <= 1e-6 * near, "{far} {near}");
}

/// The same for a rod beside a rod whose axes turn 1e-6 apart: 3 between them at the trim, 2 at
/// the far origins.
#[test]
fn a_rod_beside_a_rod_is_read_at_its_trim() {
    let on = Surface::Cylinder(rod(Point3::ORIGIN, Vec3::X, 2.0, 0.0));
    let turn: f64 = 1e-6;
    let z = Vec3::new((1.0 - turn * turn).sqrt(), turn, 0.0);
    let trim = over([999_996.0, 1.0, -2.0], [1_000_004.0, 5.0, 2.0]);
    let read = |from: f64| {
        let wall = Surface::Cylinder(rod(Point3::new(0.0, 2.0, 0.0), z, 2.0, from));
        aside(&on, &wall, 2e-5, Some(&trim)).unwrap()
    };
    let (far, near) = (read(0.0), read(1e6));
    assert!((far - near).abs() <= 1e-6 * near, "{far} {near}");
}

/// Two walls of one lean that meet at the angle `2 half` move their corner by `drift / sin(half)`.
#[test]
fn an_acute_corner_reaches_farther_than_its_walls() {
    let (band, lean) = (1e-5, 0.5);
    for half in [0.01, 0.2, 1.0] {
        let (sin, cos) = scx_num::fmath::sin_cos(half);
        let wall = |s: f64| {
            let n = Vec3::new(-sin, s * cos, lean);
            n * (1.0 / n.length())
        };
        let reach = corner_reach(Vec3::Z, [wall(1.0), wall(-1.0)], band);
        let want = band * lean / sin;
        assert!(
            reach >= want && reach <= want * (1.0 + 1e-9),
            "{reach} {want}"
        );
    }
    // Two that meet along the film have no reach of their own.
    let along = [Vec3::new(0.0, 0.6, 0.8), Vec3::new(0.0, -0.6, 0.8)];
    assert!(corner_reach(Vec3::Z, along, band).is_infinite());
}
