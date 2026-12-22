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

/// `(s t, t, 1 + d s)`.
fn fan(d: f64) -> NurbsSurface<3> {
    let ends = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = vec![
        [0.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
        [0.0, 0.0, 1.0 + d],
        [1.0, 1.0, 1.0 + d],
    ];
    NurbsSurface::new(ends(), ends(), Net::new(2, 2, net).unwrap(), None).unwrap()
}

/// The patch of the homogeneous rows `(0, 0, 10, 1), (0, 0, 7, w)` and `(0, 1, 10, 1), (w, w, 7, w)`
/// at `w = 0.7` (t2, 1222tO). Both points of its first row are `(0, 0, 10)` as numbers, and
/// `7 - 10 w` is `2^-51`.
fn rounded_row() -> NurbsSurface<3> {
    let ends = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let w = 0.7;
    let net = vec![
        [0.0, 0.0, 10.0],
        [0.0, 1.0, 10.0],
        [0.0, 0.0, 7.0],
        [w, w, 7.0],
    ];
    let net = Net::new(2, 2, net).unwrap();
    let weights = Net::new(2, 2, vec![1.0, 1.0, w, w]).unwrap();
    NurbsSurface::from_homogeneous(ends(), ends(), net, weights).unwrap()
}

/// The quarter of a ball of 10 in an octant, its pole at `u = 1`.
fn octant() -> NurbsSurface<3> {
    turned(&[([10.0, 0.0], 1.0), ([10.0, 10.0], MID), ([0.0, 10.0], 1.0)])
}

/// `(s t, t, 1 + d s)` is the plane `z = 1` for `d = 0`. For `d` one unit in the last place its
/// side `t = 0` is one point to rounding, and its normal there, `(-d, 0, 0)`, is square to the
/// field's: the normals are read at the first and refused at the second. So they are where only the
/// stored products tell, the control points being one: at `rounded_row`, whose normal at the side is
/// level, and at the pole of a ball of 10.
#[test]
fn a_poles_normals_need_the_side_to_be_one_point_exactly() {
    let still = fan(0.0);
    let normals: Vec<_> = still.pole_normals(Boundary::VMin).unwrap().collect();
    assert_eq!(normals.len(), 1);
    let n = normals[0].as_ref().unwrap().map(|c| c.f.eval(0.5, 0.0));
    assert!(close(n.x, 0.0, 0.0) && close(n.y, 0.0, 0.0), "{n:?}");
    assert!(close(n.z, -1.0, 1e-15), "{n:?}");
    let row = rounded_row();
    assert_eq!(row.points().get(0, 0), row.points().get(1, 0));
    for (s, side) in [
        (fan(f64::EPSILON), Boundary::VMin),
        (row, Boundary::VMin),
        (octant(), Boundary::UMax),
    ] {
        assert!(s.boundary_collapsed(side, 0.0).unwrap());
        let refused = s.pole_normals(side).err().unwrap();
        assert_eq!(refused.name(), "pole_side_not_a_pole");
    }
}

/// Beside a pole that is one by rounding the normals are the surface's own: a ball's run through its
/// centre, by `(S - o)`, wherever it lies, and the two flat patches' are upright to the row's spread
/// over the strip's depth. The far line stands past the distance asked for.
#[test]
fn the_strip_beside_a_rounded_pole_has_the_surfaces_own_normals() {
    let clear = 2e-6;
    let moved = |by: [f64; 3]| {
        let ball = octant();
        let points = ball.points().map(|p| {
            let ([x, y, z], [a, b, c]) = (*p, by);
            [x + a, y + b, z + c]
        });
        let knots = |axis| ball.knot_vector(axis).clone();
        let weights = ball.weights().cloned();
        NurbsSurface::new(knots(ParamAxis::U), knots(ParamAxis::V), points, weights).unwrap()
    };
    for (s, side, about, centre) in [
        (octant(), Boundary::UMax, [0.0, 0.0, 10.0], Some([0.0; 3])),
        (
            moved([900.0, -700.0, 300.0]),
            Boundary::UMax,
            [900.0, -700.0, 310.0],
            Some([900.0, -700.0, 300.0]),
        ),
        (fan(f64::EPSILON), Boundary::VMin, [0.0, 0.0, 1.0], None),
        (rounded_row(), Boundary::VMin, [0.0, 0.0, 10.0], None),
    ] {
        let strip: Vec<_> = s.beside_pole(side, about, clear).unwrap().collect();
        assert_eq!(strip.len(), 1);
        let piece = strip[0].as_ref().unwrap();
        for x in [0.0, 0.25, 0.5, 1.0] {
            let w = piece.far_weight.f.eval(x, 0.0);
            let y = piece.far.map(|c| c.f.eval(x, 0.0) / w);
            let away = (y.x * y.x + y.y * y.y + y.z * y.z).sqrt();
            assert!(away > clear && away < 1e-4, "{about:?} {x}: {away:e}");
            let n = piece.normals.map(|c| c.f.eval(x, 0.0));
            // the slopes of the normal wanted and of the one read
            let want = centre.map_or([0.0; 2], |[a, b, c]| {
                let [px, py, pz] = about;
                let up = pz + y.z - c;
                [(px + y.x - a) / up, (py + y.y - b) / up]
            });
            for (got, want) in [n.x / n.z, n.y / n.z].into_iter().zip(want) {
                assert!(close(got, want, 1e-8), "{about:?} {x}: {got:e} {want:e}");
            }
            // and the bound counted leaves them so
            for c in [&piece.normals.x, &piece.normals.y] {
                assert!(c.err < 1e-5 * n.z.abs(), "{about:?} {x}: {:e} {n:?}", c.err);
            }
        }
    }
}
