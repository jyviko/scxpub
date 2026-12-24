// Written for solidcorex. Apache-2.0.
//! [`Surface::normal_angle_over`] against closed forms: the pin's net cases (#23138 review:
//! a paraboloid, a rational half cylinder, an extruded parabola, a net's pole) and the
//! analytic kinds.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use crate::{Cylinder, Plane, Sphere, Surface};

fn uv(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn at(s: &Surface, r: Extent2d, d: Vec3) -> Option<[f64; 2]> {
    s.normal_angle_over(r, d, &mut |_| false, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// `got` holds `exact` and is within `slack` of it at both ends.
fn holds(got: Option<[f64; 2]>, exact: [f64; 2], slack: f64) {
    let [lo, hi] = got.unwrap_or_else(|| panic!("no interval for {exact:?}"));
    assert!(
        (exact[0] - slack..=exact[0]).contains(&lo) && (exact[1]..=exact[1] + slack).contains(&hi),
        "{lo} {hi} against {exact:?}"
    );
}

/// `2^-e`, exactly.
fn two_to_minus(e: u64) -> f64 {
    f64::from_bits((1023 - e) << 52)
}

/// The surface of the homogeneous net `rows` (`[x w, y w, z w, w]`, `i` along `u`),
/// rational unless every weight is 1.
fn net(rows: &[Vec<[f64; 4]>], p: usize, q: usize, uk: &[f64], vk: &[f64]) -> Surface {
    let (nu, nv) = (rows.len(), rows[0].len());
    let all: Vec<[f64; 4]> = rows.iter().flatten().copied().collect();
    let u = KnotVector::new(p, uk.to_vec()).unwrap();
    let v = KnotVector::new(q, vk.to_vec()).unwrap();
    let weights: Vec<f64> = all.iter().map(|c| c[3]).collect();
    let n = if weights.iter().all(|&w| w == 1.0) {
        let pts = all.iter().map(|c| [c[0], c[1], c[2]]).collect();
        NurbsSurface::new(u, v, Net::new(nu, nv, pts).unwrap(), None)
    } else {
        let wp = all.iter().map(|c| [c[0], c[1], c[2]]).collect();
        NurbsSurface::from_homogeneous(
            u,
            v,
            Net::new(nu, nv, wp).unwrap(),
            Net::new(nu, nv, weights).unwrap(),
        )
    };
    Surface::Nurbs(Arc::new(n.unwrap()))
}

/// Every homogeneous coordinate of `rows` times `s`, the weights kept at 1 for a
/// polynomial net (its points scaled about the origin) and scaled with the rest for a
/// rational one (the same surface).
fn scaled(rows: &[Vec<[f64; 4]>], s: f64) -> Vec<Vec<[f64; 4]>> {
    rows.iter()
        .map(|row| {
            row.iter()
                .map(|c| {
                    let w = if c[3] == 1.0 { 1.0 } else { c[3] * s };
                    [c[0] * s, c[1] * s, c[2] * s, w]
                })
                .collect()
        })
        .collect()
}

/// The paraboloid `z = x^2 + y^2` over `[-a, a]^2`, an exact biquadratic Bezier net
/// (normal `S_u x S_v` along `(-2 x, -2 y, 1)`).
fn paraboloid(a: f64) -> Vec<Vec<[f64; 4]>> {
    let xs = [-a, 0.0, a];
    let zs = [a * a, -a * a, a * a];
    xs.iter()
        .zip(zs)
        .map(|(&x, zx)| {
            xs.iter()
                .zip(zs)
                .map(|(&y, zy)| [x, y, zx + zy, 1.0])
                .collect()
        })
        .collect()
}

/// The pin's paraboloid: from `+z` its normals turn `0` to `atan(2 a sqrt 2)` (at the
/// corners), from `-z` the same from `pi`, from `+x` a quarter turn less to more
/// `atan(2 a)`; each interval holds its closed form within `0.05`. Scaled to `2^-1000` (its
/// normals near `2^-2000` were it not rescaled) the intervals are the same.
#[test]
fn a_paraboloid_s_interval_holds_its_closed_form() {
    let a = 0.25;
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let s = net(&paraboloid(a), 2, 2, &knots, &knots);
    let tiny = net(
        &scaled(&paraboloid(a), two_to_minus(1000)),
        2,
        2,
        &knots,
        &knots,
    );
    let whole = uv(0.0, 0.0, 1.0, 1.0);
    let corner = fmath::atan(2.0 * a * 2.0_f64.sqrt());
    let side = fmath::atan(2.0 * a);
    for (d, exact) in [
        (Vec3::new(0.0, 0.0, 1.0), [0.0, corner]),
        (Vec3::new(0.0, 0.0, -1.0), [PI - corner, PI]),
        (
            Vec3::new(1.0, 0.0, 0.0),
            [FRAC_PI_2 - side, FRAC_PI_2 + side],
        ),
    ] {
        let got = at(&s, whole, d);
        holds(got, exact, 0.05);
        assert_eq!(at(&tiny, whole, d), got, "{d:?}");
    }
}

/// The half cylinder of radius 1 about z: two rational quadratic quarter arcs from `(1, 0)`
/// to `(-1, 0)`, extruded 1 along z (normal radial, outward).
fn half_cylinder() -> Vec<Vec<[f64; 4]>> {
    let row = |x: f64, y: f64, w: f64| vec![[x * w, y * w, 0.0, w], [x * w, y * w, w, w]];
    vec![
        row(1.0, 0.0, 1.0),
        row(1.0, 1.0, FRAC_1_SQRT_2),
        row(0.0, 1.0, 1.0),
        row(-1.0, 1.0, FRAC_1_SQRT_2),
        row(-1.0, 0.0, 1.0),
    ]
}

/// The pin's rational case: over `u` in `[0.25, 0.5]` (45 to 90 degrees) the half
/// cylinder's normals are `0` to 45 degrees from `+y`; over the whole half they are `0` to
/// `pi` from `+x`, exactly that. Its homogeneous net times `2^-600` (the same surface, its
/// weights tiny) gives the same intervals, times `1e-200` (rounded) intervals that still
/// hold the closed form.
#[test]
fn a_rational_cylinder_s_interval_holds_its_closed_form() {
    let uk = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let vk = [0.0, 0.0, 1.0, 1.0];
    let eighth = uv(0.25, 0.0, 0.5, 1.0);
    let half = uv(0.0, 0.0, 1.0, 1.0);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let s = net(&half_cylinder(), 2, 1, &uk, &vk);
    let got = at(&s, eighth, y);
    let [lo, hi] = got.unwrap();
    assert!(
        lo == 0.0 && (FRAC_PI_4..=FRAC_PI_4 + 0.05).contains(&hi),
        "{got:?}"
    );
    assert_eq!(at(&s, half, x), Some([0.0, PI]));
    // the weights scaled too: `scaled` keeps a weight of 1, so scale every one here
    let homogeneous = |k: f64| -> Vec<Vec<[f64; 4]>> {
        half_cylinder()
            .iter()
            .map(|row| row.iter().map(|c| c.map(|t| t * k)).collect())
            .collect()
    };
    let exact_scale = net(&homogeneous(two_to_minus(600)), 2, 1, &uk, &vk);
    assert_eq!(at(&exact_scale, eighth, y), got);
    let rounded = net(&homogeneous(1e-200), 2, 1, &uk, &vk);
    let [lo, hi] = at(&rounded, eighth, y).unwrap();
    assert!(
        lo == 0.0 && (FRAC_PI_4..=FRAC_PI_4 + 0.05).contains(&hi),
        "{lo} {hi}"
    );
    assert_eq!(at(&rounded, half, x), Some([0.0, PI]));
}

/// The parabola `y = x^2` over `[-a, a]` extruded 1 along z, the profile along `u` or (swapped)
/// along `v`: from `+y` the normals of the one sense turn `0` to `atan(2 a)`, of the other
/// `pi - atan(2 a)` to `pi` (the pin's extrusion case, as a net).
#[test]
fn an_extruded_parabola_s_interval_holds_its_closed_form_swapped_or_not() {
    let a = 0.5;
    let profile = [[-a, a * a], [0.0, -a * a], [a, a * a]];
    let quad = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let line = [0.0, 0.0, 1.0, 1.0];
    let along_u: Vec<Vec<[f64; 4]>> = profile
        .iter()
        .map(|p| vec![[p[0], p[1], 0.0, 1.0], [p[0], p[1], 1.0, 1.0]])
        .collect();
    let along_v: Vec<Vec<[f64; 4]>> = [0.0, 1.0]
        .iter()
        .map(|&z| profile.iter().map(|p| [p[0], p[1], z, 1.0]).collect())
        .collect();
    let y = Vec3::new(0.0, 1.0, 0.0);
    let turn = fmath::atan(2.0 * a);
    let whole = uv(0.0, 0.0, 1.0, 1.0);
    // u along the profile: S_u x z points down the parabola's axis
    holds(
        at(&net(&along_u, 2, 1, &quad, &line), whole, y),
        [PI - turn, PI],
        0.05,
    );
    holds(
        at(&net(&along_v, 1, 2, &line, &quad), whole, y),
        [0.0, turn],
        0.05,
    );
}

/// A sphere's polar cap as a net has no cone at its pole (its normal vanishes there, the
/// pin's `None`); the sphere itself has one, the radial cone of the piece's box, so the cap
/// from `v = 0.9` to the pole is `0` to its edge's angle from `+z`.
#[test]
fn a_polar_cap_is_bounded_on_the_sphere_and_not_on_its_net() {
    let sphere = Sphere::new(Frame::WORLD, Length::from_mm(5.0), Sense::Forward).unwrap();
    let cap = uv(0.0, 0.9, 0.25, 1.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    // the latitude's arcs are rational, so the cap's edge is read from the surface
    let edge = fmath::acos(sphere.normal(Point2::new(0.0, 0.9)).as_vec().z);
    holds(at(&Surface::Sphere(sphere), cap, z), [0.0, edge], 0.05);
    let as_net = Surface::Nurbs(Arc::new(sphere.to_nurbs(&cap).unwrap()));
    assert_eq!(at(&as_net, cap, z), None);
}

/// The analytic kinds in closed form: a plane's one normal; a whole cylinder's normals
/// every way square to its axis (`[0, pi]` across it, a quarter turn along it), which the
/// pin's one cone refuses; a reversed sense through the negated direction.
#[test]
fn the_analytic_kinds_hold_their_closed_forms() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let z = Vec3::new(0.0, 0.0, 2.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let [lo, hi] = at(&plane, uv(-1.0, -1.0, 1.0, 1.0), z).unwrap();
    assert!(lo == 0.0 && hi <= 1e-9, "{lo} {hi}");
    let [lo, hi] = at(&plane, uv(-1.0, -1.0, 1.0, 1.0), -z).unwrap();
    assert!(lo >= PI - 1e-9 && hi == PI, "{lo} {hi}");
    let tube_of = Cylinder::new(Frame::WORLD, Length::from_mm(40.0), Sense::Forward).unwrap();
    let tube = uv(0.0, 0.0, 2.0 * PI * 40.0, 2.0);
    let cyl = Surface::Cylinder(tube_of);
    assert_eq!(at(&cyl, tube, x), Some([0.0, PI]));
    // a piece stops splitting once its cone is within FINE_ANGLE
    holds(at(&cyl, tube, z), [FRAC_PI_2, FRAC_PI_2], 0.03);
    // a strip of the tube about +x; its arcs are rational, so the edge is read from the
    // surface (about asin(10 / 40) from +x)
    let end = 40.0 * fmath::asin(0.25);
    let strip = uv(-end, 0.0, end, 2.0);
    let turn = fmath::acos(tube_of.normal(Point2::new(end, 1.0)).as_vec().x);
    holds(at(&cyl, strip, x), [0.0, turn], 0.03);
    holds(at(&cyl, strip, -x), [PI - turn, PI], 0.03);
}

/// A cone's normal keeps its direction along `v` (its length grows with the radius): the
/// interval over a whole wall is its one angle, within the fine angle, where the box over a
/// tall piece once widened it by half a radian at every split.
#[test]
fn a_cone_wall_s_interval_is_its_one_angle() {
    for sense in [Sense::Forward, Sense::Reversed] {
        let of = crate::Cone::new(Frame::WORLD, Length::from_mm(10.0), 0.4, sense).unwrap();
        let cone = Surface::Cone(of);
        let z = Vec3::new(0.0, 0.0, 1.0);
        let n = of.normal(Point2::new(0.3, 5.0)).unwrap().as_vec();
        let exact = fmath::acos(n.dot(z));
        holds(at(&cone, uv(0.0, 0.0, 1.0, 10.0), z), [exact, exact], 0.05);
    }
}

/// PF4606 (SolidCraft's countersink overhang at its angle limit): a cone wall's normals all
/// make one angle `phi` with its axis, so the interval from the axis is `[phi, phi]` and from
/// a direction tilted `t` off it `[|phi - t|, phi + t]`, to the pin's rounding (`gamma(16) pi`,
/// under `1e-14`), not to the pieces' fine angle: a 45 degree countersink reads exactly 135
/// degrees from the build direction. Both senses, both signs of the half-angle.
#[test]
fn a_cone_wall_s_interval_is_its_closed_form_to_rounding() {
    for sense in [Sense::Forward, Sense::Reversed] {
        for angle in [FRAC_PI_4, -FRAC_PI_4, 0.4] {
            let of = crate::Cone::new(Frame::WORLD, Length::from_mm(4.5), angle, sense).unwrap();
            let cone = Surface::Cone(of);
            // a wall on the radius's side of the apex, away from it
            let wall = if angle > 0.0 {
                uv(0.0, -2.0, 1.0, 0.0)
            } else {
                uv(0.0, 0.0, 1.0, 2.0)
            };
            let z = Vec3::new(0.0, 0.0, 1.0);
            let n = of.normal(Point2::new(0.3, wall.mid().y)).unwrap().as_vec();
            let phi = fmath::acos(n.dot(z));
            holds(at(&cone, wall, z), [phi, phi], 1e-14);
            holds(at(&cone, wall, -z), [PI - phi, PI - phi], 1e-14);
            let t = 0.3_f64;
            let tilted = Vec3::new(fmath::sin(t), 0.0, fmath::cos(t));
            holds(at(&cone, wall, tilted), [(phi - t).abs(), phi + t], 1e-14);
        }
    }
}

/// No interval for a direction of no length or not finite, or a box not finite; a budget
/// that runs out is an error.
#[test]
fn a_degenerate_ask_has_no_interval() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let r = uv(0.0, 0.0, 1.0, 1.0);
    assert_eq!(at(&plane, r, Vec3::new(0.0, 0.0, 0.0)), None);
    assert_eq!(at(&plane, r, Vec3::new(f64::NAN, 0.0, 1.0)), None);
    // a subnormal direction is scaled up, not refused
    let tiny = Vec3::new(0.0, 0.0, f64::MIN_POSITIVE / 8.0);
    assert_eq!(at(&plane, r, tiny), at(&plane, r, Vec3::new(0.0, 0.0, 1.0)));
    let cyl = Surface::Cylinder(
        Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap(),
    );
    let out = cyl.normal_angle_over(
        uv(0.0, 0.0, 2.0 * PI, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        &mut |_| false,
        &mut Budget::new(2),
        &Stop::new(),
    );
    assert!(
        matches!(out, Err(crate::SurfaceError::Exhausted(_))),
        "{out:?}"
    );
}

/// A sphere's pole lines have one proved normal each, along its axis; a cone's apex (steep
/// or shallow, either sense) has none: its normals turn all round it.
#[test]
fn a_pole_line_has_a_proved_normal_on_a_sphere_and_none_at_a_cones_apex() {
    let line = |s: &Surface, k: usize| {
        let pole = s.pole_lines()[k].unwrap();
        let u = s.domain().u.working(scx_num::domain::Clamp::Sample);
        Extent2d::from_intervals(u, scx_num::extent1d::Extent1d::point(pole.v).unwrap())
    };
    for sense in [Sense::Forward, Sense::Reversed] {
        let sphere =
            Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(5.0), sense).unwrap());
        for k in 0..2 {
            let pole = sphere.pole_lines()[k].unwrap();
            let (axis, half) = sphere.normal_cone_over(line(&sphere, k)).unwrap();
            let want = pole.point.to_vec() * sense.sign();
            let off = fmath::atan2(axis.cross(want).length(), axis.dot(want));
            assert!(off <= half && half < 1e-9, "{off} {half}");
        }
        for angle in [0.2, FRAC_PI_4, 1.4] {
            let cone = Surface::Cone(
                crate::Cone::new(Frame::WORLD, Length::from_mm(2.0), angle, sense).unwrap(),
            );
            assert!(cone.pole_lines()[1].is_none());
            assert!(cone.normal_cone_over(line(&cone, 0)).is_none());
        }
    }
    let flat = Surface::Plane(Plane::new(Frame::WORLD));
    assert_eq!(flat.pole_lines(), [None, None]);
}

/// [`Surface::normal_proved_over`] (row PF2933): a ruled cusp `(t^2, t^3, z)`, `t` in
/// `[-1, 1.5]` over `u` in `[0, 1]` (the cusp at `u = 0.4`), has a proved normal over
/// `u <= 0.3` and none over a box holding the cusp, unless the pieces there are left out.
#[test]
fn a_normal_is_proved_off_a_cusp_and_not_over_it() {
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for [x, y] in [
        [1.0, -1.0],
        [-2.0 / 3.0, 1.5],
        [-0.25, -2.25],
        [2.25, 3.375],
    ] {
        for z in [0.0, 1.0] {
            pts.push([x, y, z]);
        }
    }
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap(),
    ));
    let proved = |r: Extent2d, outside: &mut dyn FnMut(Extent2d) -> bool| {
        s.normal_proved_over(r, outside, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    };
    assert!(proved(uv(0.0, 0.0, 0.3, 1.0), &mut |_| false));
    assert!(!proved(uv(0.0, 0.0, 1.0, 1.0), &mut |_| false));
    assert!(proved(uv(0.0, 0.0, 1.0, 1.0), &mut |r| r.min().x >= 0.3));
}

/// [`Surface::normal_side_over`] is the closed form's side: the paraboloid's normals, up to
/// `atan(2 a sqrt 2)` from `+z`, are within a quarter turn of it at any `a`, and either side of
/// one of `+x`; the half cylinder's reach a quarter turn from `+y` exactly, which is not
/// within one, and over its middle half (45 degrees either way) are. It takes no more pieces
/// than it needs: one for the shallow paraboloid, which [`Surface::normal_angle_over`] cuts
/// down to its fine angle.
#[test]
fn a_side_is_told_without_the_fine_cut() {
    let side = |s: &Surface, r: Extent2d, d: Vec3| {
        s.normal_side_over(r, d, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    };
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let whole = uv(0.0, 0.0, 1.0, 1.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    for a in [0.25, 1.0, 4.0] {
        let s = net(&paraboloid(a), 2, 2, &knots, &knots);
        assert_eq!(side(&s, whole, z), Some(true), "{a}");
        assert_eq!(side(&s, whole, -z), Some(false), "{a}");
        assert_eq!(side(&s, whole, x), None, "{a}");
    }
    let uk = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let vk = [0.0, 0.0, 1.0, 1.0];
    let s = net(&half_cylinder(), 2, 1, &uk, &vk);
    let y = Vec3::new(0.0, 1.0, 0.0);
    assert_eq!(side(&s, whole, y), None);
    assert_eq!(side(&s, uv(0.25, 0.0, 0.75, 1.0), y), Some(true));
    assert_eq!(side(&s, whole, Vec3::new(0.0, 0.0, 0.0)), None);

    let s = net(&paraboloid(0.25), 2, 2, &knots, &knots);
    let mut few = Budget::unlimited();
    s.normal_side_over(whole, z, &mut few, &Stop::new())
        .unwrap();
    let mut many = Budget::unlimited();
    s.normal_angle_over(whole, z, &mut |_| false, &mut many, &Stop::new())
        .unwrap();
    assert_eq!(few.used(), 1);
    assert!(many.used() > 16, "{}", many.used());
}

/// Each round kind's interval over a box is its normals' own range, to rounding: a grid of the
/// surface's normals lies inside it (the range is outward), and each end is within `1e-6` of a
/// normal's angle on the grid refined at that end (the range is tight), where the pieces'
/// cones alone reached some `FINE_ANGLE` past. Both senses, directions along, across and at a
/// slant to the axis, boxes inside a quarter arc, across its breaks and over most of a turn.
#[test]
fn a_round_kind_s_interval_is_its_own_normals_range() {
    let mm = Length::from_mm;
    let frame = Frame::new(
        scx_num::vector3d::Point3::new(3.0, -2.0, 5.0),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    )
    .unwrap();
    let axis = frame.z().as_vec();
    let side = frame.x().as_vec();
    let slant = Vec3::new(0.3, -0.7, 0.5);
    for sense in [Sense::Forward, Sense::Reversed] {
        let turn = 2.0 * PI * 4.0;
        let kinds = [
            (
                Surface::Cylinder(Cylinder::new(frame, mm(4.0), sense).unwrap()),
                turn,
                [0.0, 3.0],
            ),
            (
                Surface::Cone(crate::Cone::new(frame, mm(4.0), 0.4, sense).unwrap()),
                1.0,
                [-2.0, 3.0],
            ),
            (
                Surface::Sphere(Sphere::new(frame, mm(4.0), sense).unwrap()),
                1.0,
                [0.2, 0.7],
            ),
            (
                Surface::Torus(crate::Torus::new(frame, mm(9.0), mm(2.0), sense).unwrap()),
                1.0,
                [0.55, 0.95],
            ),
        ];
        for (s, turn, [v0, v1]) in &kinds {
            for [a, b] in [[0.02, 0.2], [0.1, 0.4], [0.05, 0.9]] {
                let (u0, u1) = (a * turn, b * turn);
                for d in [axis, -axis, side, slant] {
                    let [lo, hi] = at(s, uv(u0, *v0, u1, *v1), d).unwrap();
                    let angle = |x: f64, y: f64| {
                        let p = Point2::new(u0 + (u1 - u0) * x, v0 + (v1 - v0) * y);
                        let n = s
                            .normal(p, [scx_nurbs::Approach::Above; 2])
                            .unwrap()
                            .as_vec();
                        fmath::atan2(n.cross(d).length(), n.dot(d))
                    };
                    for (end, sign) in [(lo, 1.0), (hi, -1.0)] {
                        // the grid's extreme, then finer grids about it
                        let (mut c, mut half) = ([0.5, 0.5], 0.5);
                        let mut best = f64::INFINITY;
                        while half > 1e-9 {
                            let about = c;
                            for i in 0..=20 {
                                for j in 0..=20 {
                                    let to = |m: f64, k: i32| {
                                        (m + half * (f64::from(k) / 10.0 - 1.0)).clamp(0.0, 1.0)
                                    };
                                    let q = [to(about[0], i), to(about[1], j)];
                                    let t = sign * angle(q[0], q[1]);
                                    if t < best {
                                        (best, c) = (t, q);
                                    }
                                }
                            }
                            half *= 0.25;
                        }
                        let over = best - sign * end;
                        assert!(
                            (-1e-14..1e-6).contains(&over),
                            "{s:?} [{a}, {b}] {d:?}: {end} against {}",
                            sign * best
                        );
                    }
                }
            }
        }
    }
}

/// Row `PF6826`: normals held to an angle far below [`FINE_ANGLE`]. A flat net turned out of
/// every axis, its points unevenly spaced so that its partials vary, is held to 1e-12. The
/// paraboloid over `[-a, a]^2` leans `atan(2 sqrt(2) a)` at its corners and half that at the
/// corners of its middle half: it is held to an angle just where that is over the first, and,
/// the rest proved outside, just where it is over the second.
#[test]
fn normals_are_held_to_an_angle_far_below_the_fine_one() {
    let within = |s: &Surface, d: Vec3, angle: f64, outside: &mut dyn FnMut(Extent2d) -> bool| {
        s.normal_within(
            uv(0.0, 0.0, 1.0, 1.0),
            d,
            angle,
            outside,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let unit = |v: Vec3| v / v.length();
    let x = unit(Vec3::new(2.0, -1.0, 0.5));
    let n = unit(x.cross(Vec3::new(0.3, 0.7, -0.6)));
    let y = n.cross(x);
    let steps = [0.0, 0.2, 7.0];
    let flat: Vec<Vec<[f64; 4]>> = steps
        .iter()
        .map(|&i| {
            steps
                .iter()
                .map(|&j| {
                    let p = Vec3::new(1.0, 2.0, 3.0) + x * i + y * j;
                    [p.x, p.y, p.z, 1.0]
                })
                .collect()
        })
        .collect();
    let s = net(&flat, 2, 2, &knots, &knots);
    assert!(within(&s, n, 1e-12, &mut |_| false));
    assert!(!within(&s, -n, 1e-6, &mut |_| false));
    assert!(!within(&s, unit(n + x * 1e-5), 1e-6, &mut |_| false));

    let a = 1e-6;
    let corner = 2.0 * 2.0_f64.sqrt() * a;
    let s = net(&paraboloid(a), 2, 2, &knots, &knots);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let mut past_middle = |r: Extent2d| {
        let (lo, hi) = (r.min(), r.max());
        lo.x > 0.75 || hi.x < 0.25 || lo.y > 0.75 || hi.y < 0.25
    };
    for (share, holds) in [(1.03, true), (0.97, false)] {
        let angle = share * corner;
        assert_eq!(within(&s, z, angle, &mut |_| false), holds, "{share}");
        assert_eq!(
            within(&s, z, 0.5 * angle, &mut past_middle),
            holds,
            "{share}"
        );
    }
}

/// Row `PF6826` (the reviewer's control): a patch 1e-3 across whose normal turns 7.63e-6 rad
/// from one corner to the other, set 1e8 from the origin, where its lean is one unit in the last
/// place of its points. It is told as it is near the origin: not held to 5e-6, held to 8e-6. The
/// same net with every weight 2 is told alike near the origin; far out its points' products
/// round by more than it leans, so it is not proved, and never wrongly held.
#[test]
fn a_fine_net_far_from_the_origin_is_not_held_to_less_than_it_turns() {
    let (w, e) = (two_to_minus(10), two_to_minus(26));
    let within = |x: f64, weight: f64, angle: f64| {
        let k = |p: [f64; 3]| [p[0] * weight, p[1] * weight, p[2] * weight, weight];
        let rows = [
            vec![k([x, -x, 0.0]), k([x, -x, -1.0])],
            vec![k([x + w, -x - w, 0.0]), k([x + w, -x - w + e, -1.0])],
        ];
        let flat = [0.0, 0.0, 1.0, 1.0];
        net(&rows, 1, 1, &flat, &flat)
            .normal_within(
                uv(0.0, 0.0, 1.0, 1.0),
                Vec3::new(1.0, 1.0, 0.0),
                angle,
                &mut |_| false,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
    };
    let far = 100_663_296.0;
    for x in [1.0, far, far + 2.0 * e] {
        assert!(!within(x, 1.0, 5e-6), "{x}");
        assert!(within(x, 1.0, 8e-6), "{x}");
        assert!(!within(x, 2.0, 5e-6), "{x}");
    }
    assert!(within(1.0, 2.0, 8e-6));
    assert!(!within(far, 2.0, 8e-6));
}

/// Row `PF6826`: a flat net whose weights differ is held to 1e-12 as an unweighted one is, and
/// one whose weights differ and whose middle stands off by 1e-6 is held to no less than it
/// leans.
#[test]
fn a_weighted_net_is_held_to_what_it_leans() {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let made = |h: f64| {
        let rows: Vec<Vec<[f64; 4]>> = (0..3)
            .map(|i| {
                (0..3)
                    .map(|j| {
                        let w = 1.0 + 0.5 * f64::from(i) + 0.25 * f64::from(j * j);
                        let z = if (i, j) == (1, 1) { h } else { 0.0 };
                        let (x, y) = (f64::from(i), f64::from(j));
                        [x * w, y * w, z * w, w]
                    })
                    .collect()
            })
            .collect();
        net(&rows, 2, 2, &knots, &knots)
    };
    let within = |s: &Surface, angle: f64| {
        s.normal_within(
            uv(0.0, 0.0, 1.0, 1.0),
            Vec3::new(0.0, 0.0, 1.0),
            angle,
            &mut |_| false,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    assert!(within(&made(0.0), 1e-12));
    let bowed = made(1e-6);
    // the most it leans, by its own normals on a grid
    let mut most = 0.0_f64;
    for i in 0..=64 {
        for j in 0..=64 {
            let at = Point2::new(f64::from(i) / 64.0, f64::from(j) / 64.0);
            let n = bowed.normal(at, [scx_nurbs::Approach::Above; 2]).unwrap();
            most = most.max(fmath::atan2(fmath::hypot(n.x, n.y), n.z));
        }
    }
    assert!(most > 1e-7);
    assert!(!within(&bowed, 0.97 * most));
    assert!(within(&bowed, 1.05 * most));
}
