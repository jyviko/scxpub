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

/// What a wall shows the plane or rod `on` in closed form.
fn read(on: &Surface, wall: &Surface, band: f64, trim: &Extent3d) -> f64 {
    by_lean(on, wall, band, trim).unwrap()
}

/// t2's rod (1232E): its axis rises 1e-6 and passes the plane at the frame's origin, a kilometre
/// from the trim, where it stands 0.99999 over the plane. There 1e-5 of height moves each side
/// by 0.00185 over all of its length of 8, and the bound holds that wherever along the axis the
/// origin lies.
#[test]
fn a_rod_trimmed_far_from_its_origin_is_read_at_its_trim() {
    let rise: f64 = 1e-6;
    let z = Vec3::new((1.0 - rise * rise).sqrt(), 0.0, rise);
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    let trim = over([999_986.0, -1.0, -0.1], [999_994.0, 1.0, 2.0]);
    let side = |h: f64| (1.0 - h * h).sqrt();
    let moved = side(0.99998) - side(0.99999);
    assert!(moved > 0.00185);
    let at = |from: f64| {
        let wall = Surface::Cylinder(rod(Point3::ORIGIN, z, 1.0, from));
        read(&on, &wall, 2e-5, &trim)
    };
    let (far, near) = (at(0.0), at(999_990.0));
    let want = 2.0 * 8.0 * moved;
    assert!(far >= want && near >= want, "{far} {near} {want}");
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
    let at = |from: f64| {
        let wall = Surface::Cylinder(rod(Point3::new(0.0, 2.0, 0.0), z, 2.0, from));
        read(&on, &wall, 2e-5, &trim)
    };
    let (far, near) = (at(0.0), at(1e6));
    assert!((far - near).abs() <= 1e-6 * near, "{far} {near}");
}

/// t2's first control (1234X): a unit rod that rises 1e-7, its foot on z = 0 only from x 0 to
/// 0.1, beside a face at 9e-6. The film goes on under the rod to x 90. Its volume is counted by
/// columns: the rod stands `a (x - 0.1) + (1 + a^2)^(1/2) (1 - (1 - y^2)^(1/2))` over the foot.
#[test]
fn a_rod_that_gains_length_across_the_film_is_bounded_over_all_of_it() {
    let (a, top): (f64, f64) = (1e-7, 9e-6);
    let up = (1.0 + a * a).sqrt();
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    let axis = Vec3::new(1.0 / up, 0.0, a / up);
    let wall = Surface::Cylinder(rod(Point3::new(0.0, 0.0, up - 0.1 * a), axis, 1.0, 0.0));
    let trim = over([0.0, -1.0, 0.0], [100.0, 1.0, 2.0 + 1e-5]);
    let (nx, ny, wide) = (1000_u32, 400_u32, 0.005);
    let (dx, dy) = (100.0 / f64::from(nx), 2.0 * wide / f64::from(ny));
    let mut counted = 0.0;
    for i in 0..nx {
        for j in 0..ny {
            let x = (f64::from(i) + 0.5) * dx;
            let y = (f64::from(j) + 0.5) * dy - wide;
            let bottom = a * (x - 0.1) + up * (1.0 - (1.0 - y * y).sqrt());
            counted += (top - bottom.max(0.0)).max(0.0) * dx * dy;
        }
    }
    // The box t2 names in it.
    assert!(counted > 2.925e-7, "{counted}");
    let zone = 1e-5;
    let bound = read(&on, &wall, 2.0 * zone, &trim) * zone;
    // Twice the band, twice the height and the whole length: loose, and no more than that.
    assert!(
        bound >= counted && bound <= 40.0 * counted,
        "{bound} {counted}"
    );
}

/// t2's second control (1234X): an upright cylinder and a ball whose corner sweeps nearly all
/// of the cylinder's rim, in two branches, while the film rises 7.96e-6. What the sections gain on
/// the first, counted round the rim, is in the two walls' shadows.
#[test]
fn a_corner_that_sweeps_round_in_two_branches_is_in_the_walls_shadows() {
    let (r, delta, turn): (f64, f64, f64) = (10.0, 4e-6, 0.1);
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    let post = Surface::Cylinder(rod(Point3::ORIGIN, Vec3::Z, r, 0.0));
    let squared = 200.0 + delta * delta + 20.0 * delta * scx_num::fmath::cos(turn);
    let centre = Frame::new(Point3::new(delta, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let ball = scx_surface::Sphere::new(centre, Length::from_mm(squared.sqrt()), Sense::Forward);
    let ball = Surface::Sphere(ball.unwrap());
    // How far out the ball goes from the cylinder's axis at the angle `t` and the height `z`.
    let out = |t: f64, z: f64| {
        let flat = squared - (z + 10.0) * (z + 10.0);
        let (sin, cos) = scx_num::fmath::sin_cos(t);
        let aside = delta * sin;
        delta * cos + (flat - aside * aside).sqrt()
    };
    let top = 7.96e-6;
    let n = 100_000_u32;
    let step = 2.0 * PI / f64::from(n);
    let (mut lost, mut swept) = (0.0, 0.0);
    for i in 0..n {
        let t = (f64::from(i) + 0.5) * step;
        // The region is inside both; what one section has and the other has not.
        let (low, high) = (out(t, 0.0).min(r), out(t, top).min(r));
        lost += 0.5 * (low * low - high * high).abs() * step;
        if (out(t, 0.0) < r) != (out(t, top) < r) {
            swept += r * step;
        }
    }
    // Both branches: longer than the diagonal of the cylinder's box, charged once before.
    assert!(swept > 2.0 * 801.0_f64.sqrt(), "{swept}");
    let trim = over([-10.0, -10.0, 0.0], [10.0, 10.0, 1.0]);
    let cap = over([-10.0, -10.0, 0.0], [10.0, 10.0, 4.15]);
    let bound = read(&on, &post, top, &trim) + read(&on, &ball, top, &cap);
    assert!(lost > 0.0 && bound >= lost, "{bound} {lost}");
}

/// Two flat walls that meet at the angle `2 half` gain the corner between them within their
/// shadows: `band lean / tan(half)` more on each of the triangle's two sides.
#[test]
fn an_acute_corner_is_in_its_walls_shadows() {
    let (band, lean) = (1e-5, 0.5);
    let on = Surface::Plane(Plane::new(Frame::WORLD));
    for half in [0.01, 0.2, 1.0] {
        let (sin, cos) = scx_num::fmath::sin_cos(half);
        // The triangle's tip at the origin, its base at x = 1, and 1 high.
        let trim = over([-1.0, -sin / cos, 0.0], [1.0, sin / cos, 1.0]);
        let shadows: f64 = [1.0, -1.0]
            .map(|s| {
                let n = Vec3::new(-sin, s * cos, lean);
                let f = Frame::new(Point3::ORIGIN, n * (1.0 / n.length()), Vec3::X).unwrap();
                read(&on, &Surface::Plane(Plane::new(f)), band, &trim)
            })
            .iter()
            .sum();
        let tip = band * lean / sin;
        let gained = sin / cos * ((1.0 + tip) * (1.0 + tip) - 1.0);
        assert!(shadows >= gained, "{half}: {shadows} {gained}");
    }
}
