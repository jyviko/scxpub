// Written for solidcorex. Apache-2.0.
//! Pole sides of turned surfaces, whose iso-lines leave the pole along closed-form directions.

use scx_nurbs::{Approach, KnotVector};

use super::*;
use crate::Net;

const MID: f64 = core::f64::consts::FRAC_1_SQRT_2;

/// The quarter turn about z of `profile` ((radius, height) control points with weights,
/// degree one less than their count): u the profile on [0, 1], v the quarter arc.
fn turned(profile: &[([f64; 2], f64)]) -> NurbsSurface<3> {
    let arc = [([1.0, 0.0], 1.0), ([1.0, 1.0], MID), ([0.0, 1.0], 1.0)];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for ([r, z], wp) in profile {
        for ([ax, ay], wa) in arc {
            points.push([r * ax, r * ay, *z]);
            weights.push(wp * wa);
        }
    }
    let p = profile.len() - 1;
    let mut ku = vec![0.0; p + 1];
    ku.extend(vec![1.0; p + 1]);
    NurbsSurface::new(
        KnotVector::new(p, ku).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(profile.len(), 3, points.clone()).unwrap(),
        Some(Net::new(profile.len(), 3, weights).unwrap()),
    )
    .unwrap()
}

/// The angle about z of the surface's point at `(u, v)`.
fn angle(s: &NurbsSurface<3>, u: f64, v: f64) -> f64 {
    let [x, y, _] = s.point([u, v], [Approach::Above; 2]).unwrap();
    scx_num::fmath::atan2(y, x)
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn a_cone_apex_picks_the_meridian_along_the_direction() {
    // Apex at the origin, rim at radius 1, height 1: the meridian at angle θ leaves the
    // apex along (cos θ, sin θ, 1).
    let cone = turned(&[([0.0, 0.0], 1.0), ([1.0, 1.0], 1.0)]);
    let th = core::f64::consts::PI / 6.0;
    let dir = [scx_num::fmath::cos(th), scx_num::fmath::sin(th), 1.0];
    let got = cone
        .pole_param_toward(Boundary::UMin, dir, 0.0, 0.0)
        .unwrap();
    assert!(close(got.alignment, 1.0, 1e-12), "{got:?}");
    assert!(close(angle(&cone, 0.5, got.param), th, 1e-9), "{got:?}");
}

#[test]
fn a_sphere_pole_at_a_max_side_picks_the_bisecting_meridian() {
    // The quarter circle from the equator (u = 0) to the north pole (u = 1): at the pole
    // the meridian at angle θ leaves along (cos θ, sin θ, 0), so (1, 1, 0) is v = 1/2.
    let sphere = turned(&[([1.0, 0.0], 1.0), ([1.0, 1.0], MID), ([0.0, 1.0], 1.0)]);
    let got = sphere
        .pole_param_toward(Boundary::UMax, [1.0, 1.0, 0.0], 0.0, 0.0)
        .unwrap();
    assert!(close(got.alignment, 1.0, 1e-12), "{got:?}");
    assert!(close(got.param, 0.5, 1e-12), "{got:?}");
}

#[test]
fn a_direction_off_the_meridians_picks_the_nearest_end() {
    // (1, -1, 0) is past the v = 0 meridian (angle 0): the best is the end, at 45°.
    let sphere = turned(&[([1.0, 0.0], 1.0), ([1.0, 1.0], MID), ([0.0, 1.0], 1.0)]);
    let got = sphere
        .pole_param_toward(Boundary::UMax, [1.0, -1.0, 0.0], 0.5, 0.0)
        .unwrap();
    assert!(close(got.param, 0.0, 0.0), "{got:?}");
    assert!(close(got.alignment, MID, 1e-12), "{got:?}");
}

#[test]
fn a_direction_away_from_every_meridian_is_refused_by_name() {
    let cone = turned(&[([0.0, 0.0], 1.0), ([1.0, 1.0], 1.0)]);
    let err = cone
        .pole_param_toward(Boundary::UMin, [-1.0, -1.0, -1.0], 0.0, 0.0)
        .unwrap_err();
    assert_eq!(err.name(), "pole_no_tangent_toward");
}

#[test]
fn a_side_that_is_not_a_pole_or_a_zero_direction_is_refused_by_name() {
    let cone = turned(&[([0.0, 0.0], 1.0), ([1.0, 1.0], 1.0)]);
    let rim = cone.pole_param_toward(Boundary::UMax, [1.0, 0.0, 0.0], 0.0, 0.0);
    assert_eq!(rim.unwrap_err().name(), "pole_side_not_a_pole");
    let zero = cone.pole_param_toward(Boundary::UMin, [0.0; 3], 0.0, 0.0);
    assert_eq!(zero.unwrap_err().name(), "pole_toward_invalid");
}

/// The quarter turn of a sphere leaves its pole level, its meridians turning one way: every
/// normal is along z and none is zero. A cone's normals turn with its meridians, square to each:
/// at the angle `t`, along `(cos t, sin t, -1)`.
#[test]
fn a_poles_normals_are_the_closed_forms() {
    let sphere = turned(&[([1.0, 0.0], 1.0), ([1.0, 1.0], MID), ([0.0, 1.0], 1.0)]);
    let read = |s: &NurbsSurface<3>, side| s.pole_normals(side)?.collect::<Result<Vec<_>>>();
    let level = read(&sphere, Boundary::UMax).unwrap();
    assert_eq!(level.len(), 1);
    for n in &level {
        assert!(n.x.f.max_abs_coefficient() <= n.x.err, "{n:?}");
        assert!(n.y.f.max_abs_coefficient() <= n.y.err, "{n:?}");
        assert!(n.z.f.min_coefficient() > 0.5 && n.z.err < 1e-10, "{n:?}");
    }
    let cone = turned(&[([0.0, 0.0], 1.0), ([1.0, 1.0], 1.0)]);
    let turning = read(&cone, Boundary::UMin).unwrap();
    for s in [0.0, 0.3, 1.0] {
        let t = angle(&cone, 0.5, s);
        let n = turning[0].map(|c| c.f.eval(s, 0.0));
        let (x, y) = (-n.x / n.z, -n.y / n.z);
        assert!(close(x, scx_num::fmath::cos(t), 1e-12), "{s}: {n:?}");
        assert!(close(y, scx_num::fmath::sin(t), 1e-12), "{s}: {n:?}");
    }
    let rim = read(&cone, Boundary::UMax);
    assert_eq!(rim.unwrap_err().name(), "pole_side_not_a_pole");
}

/// `(s t, t, 1 + d s)` is the plane `z = 1` for `d = 0`. For `d` one unit in the last place its
/// side `t = 0` is one point to rounding, and its normal there, `(-d, 0, 0)`, is square to the
/// field's: the normals are read at the first and refused at the second. A ball's pole at a height
/// whose products with the weights round is one control point and is read, though not one point
/// exactly by those products.
#[test]
fn a_poles_normals_need_the_side_to_be_one_control_point() {
    let bilinear = |d: f64| {
        let ends = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = vec![
            [0.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [0.0, 0.0, 1.0 + d],
            [1.0, 1.0, 1.0 + d],
        ];
        NurbsSurface::new(ends(), ends(), Net::new(2, 2, net).unwrap(), None).unwrap()
    };
    let (still, moved) = (bilinear(0.0), bilinear(f64::EPSILON));
    for s in [&still, &moved] {
        assert!(s.boundary_collapsed(Boundary::VMin, 0.0).unwrap());
    }
    let pole = still.one_control_point(ParamAxis::U, 0.0);
    assert_eq!(pole, Some([0.0, 0.0, 1.0]));
    let normals: Vec<_> = still.pole_normals(Boundary::VMin).unwrap().collect();
    assert_eq!(normals.len(), 1);
    let n = normals[0].as_ref().unwrap().map(|c| c.f.eval(0.5, 0.0));
    assert!(close(n.x, 0.0, 0.0) && close(n.y, 0.0, 0.0), "{n:?}");
    assert!(close(n.z, -1.0, 1e-15), "{n:?}");
    assert_eq!(moved.one_control_point(ParamAxis::U, 0.0), None);
    let refused = moved.pole_normals(Boundary::VMin).err().unwrap();
    assert_eq!(refused.name(), "pole_side_not_a_pole");

    let ball = turned(&[([10.0, 0.0], 1.0), ([10.0, 10.0], MID), ([0.0, 10.0], 1.0)]);
    assert!(!ball.one_point_exactly(ParamAxis::V, 1.0));
    let pole = ball.one_control_point(ParamAxis::V, 1.0);
    assert_eq!(pole, Some([0.0, 0.0, 10.0]));
    assert!(ball.pole_normals(Boundary::UMax).is_ok());
    // a side that is no pole, and a line inside a span
    assert_eq!(ball.one_control_point(ParamAxis::V, 0.0), None);
    assert_eq!(ball.one_control_point(ParamAxis::V, 0.5), None);
}
