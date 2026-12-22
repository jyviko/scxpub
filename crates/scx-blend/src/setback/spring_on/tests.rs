// Written for solidcorex. Apache-2.0.
//! The pin's `spring.rs` test, `spring_curves_lie_on_a_cylinder_a_cone_and_a_sphere`, against
//! each face's closed form.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

/// The distance of `x` from `face`, in closed form.
fn distance(face: CurvedFace, x: Point3) -> f64 {
    match face {
        CurvedFace::Round {
            origin,
            axis,
            radius,
            slope,
        } => {
            let y = x - origin;
            let h = y.dot(axis);
            let rho = (y - axis * h).length();
            // the distance in the meridian half-plane from the line `rho = radius + slope h`
            (rho - radius - slope * h) / fmath::hypot(1.0, slope)
        }
        CurvedFace::Sphere { centre, radius } => (x - centre).length() - radius,
    }
}

/// The spring from `p` (leaving along `tp`) to `q` (arriving along `tq`) on `face` lies on it
/// to 1e-12 of `size` (65 stations), starts at P and ends at Q, its base point its middle,
/// and leaves and reaches them along their tangents to 1e-10 rad (each tangent passes
/// through the parameter plane's map and back, the pin's bound).
fn on_face(face: CurvedFace, p: Point3, tp: Vec3, q: Point3, tq: Vec3, size: f64) {
    let s = spring_on(face, p, tp, q, tq).unwrap();
    let Curve::Nurbs(c) = &s.curve else {
        panic!("not a NURBS spring")
    };
    for i in 0..=64 {
        let x = Point3::from_array(c.point(f64::from(i) / 64.0, Approach::Above).unwrap());
        let d = distance(face, x).abs();
        assert!(d <= 1e-12 * size, "{face:?}: {d} off at {i}");
    }
    let at = |u: f64| Point3::from_array(c.point(u, Approach::Above).unwrap());
    assert!(at(0.0).distance(p) <= 1e-12 * size);
    assert!(at(1.0).distance(q) <= 1e-12 * size);
    assert!(at(0.5).distance(s.base) <= 1e-12 * size);
    let angle = |a: Vec3, b: Vec3| fmath::atan2(a.cross(b).length(), a.dot(b));
    let h = c.points();
    let e = |k: usize| Point3::from_array(h[k]);
    let n = h.len() - 1;
    let leave = e(1) - e(0);
    let reach = e(n) - e(n - 1);
    assert!(angle(leave, tp) <= 1e-10, "{}", angle(leave, tp));
    assert!(angle(reach, tq) <= 1e-10, "{}", angle(reach, tq));
}

/// A point and the unit tangent of the curve `(theta, h)(s)` on a surface of revolution about
/// z of radius `rho(h)`, at `s` (central differences of the closed form, 1e-6).
fn on_revolution(
    rho: impl Fn(f64) -> f64,
    theta: impl Fn(f64) -> f64,
    h: impl Fn(f64) -> f64,
    s: f64,
) -> (Point3, Vec3) {
    let x = |s: f64| {
        let (t, z) = (theta(s), h(s));
        Point3::new(rho(z) * fmath::cos(t), rho(z) * fmath::sin(t), z)
    };
    let d = 1e-6;
    (x(s), unit(x(s + d) - x(s - d)).unwrap())
}

#[test]
fn spring_curves_lie_on_a_cylinder_a_cone_and_a_sphere() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let cylinder = CurvedFace::Round {
        origin,
        axis: z,
        radius: 10.0,
        slope: 0.0,
    };
    let theta = |s: f64| 0.3 + 0.6 * s;
    let h = |s: f64| 2.0 + s + 0.5 * s * (1.0 - s);
    let (p, tp) = on_revolution(|_| 10.0, theta, h, 0.0);
    let (q, tq) = on_revolution(|_| 10.0, theta, h, 1.0);
    on_face(cylinder, p, tp, q, tq, 10.0);

    // a cone of apex the origin, radius h / 2 at h along z
    let cone = CurvedFace::Round {
        origin,
        axis: z,
        radius: 0.0,
        slope: 0.5,
    };
    let h = |s: f64| 6.0 + 2.0 * s + 0.5 * s * (1.0 - s);
    let (p, tp) = on_revolution(|z| 0.5 * z, theta, h, 0.0);
    let (q, tq) = on_revolution(|z| 0.5 * z, theta, h, 1.0);
    on_face(cone, p, tp, q, tq, 8.0);

    // a sphere of radius 10: latitude phi, longitude theta
    let sphere = CurvedFace::Sphere {
        centre: origin,
        radius: 10.0,
    };
    let x = |s: f64| {
        let (t, f) = (0.3 + 0.6 * s, 0.2 + 0.3 * s + 0.2 * s * (1.0 - s));
        Point3::new(
            10.0 * fmath::cos(f) * fmath::cos(t),
            10.0 * fmath::cos(f) * fmath::sin(t),
            10.0 * fmath::sin(f),
        )
    };
    let d = 1e-6;
    let tan = |s: f64| unit(x(s + d) - x(s - d)).unwrap();
    on_face(sphere, x(0.0), tan(0.0), x(1.0), tan(1.0), 10.0);
}

/// Ends that leave no corner region between the rails, or a half turn apart, are refused
/// with the pin's reasons.
#[test]
fn springs_with_no_corner_region_are_refused() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let cylinder = CurvedFace::Round {
        origin: Point3::new(0.0, 0.0, 0.0),
        axis: z,
        radius: 10.0,
        slope: 0.0,
    };
    let theta = |s: f64| 0.3 + 0.6 * s;
    let h = |s: f64| 2.0 + s;
    let (p, tp) = on_revolution(|_| 10.0, theta, h, 0.0);
    let (q, tq) = on_revolution(|_| 10.0, theta, h, 1.0);
    // a helix maps to a line: the rails' images run parallel, or (their directions taken
    // by differences) cross far off, behind one end
    assert!(matches!(
        spring_on(cylinder, p, tp, q, tq).err(),
        Some(SpringWhy::Parallel | SpringWhy::Behind)
    ));
    // reversed tangents cross behind the ends
    let (p, tp) = on_revolution(|_| 10.0, theta, |s| 2.0 + s * s, 0.0);
    let (q, tq) = on_revolution(|_| 10.0, theta, |s| 2.0 + s * s, 1.0);
    assert_eq!(
        spring_on(cylinder, p, -tp, q, -tq).err(),
        Some(SpringWhy::Behind)
    );
    // a half turn apart
    let far = Point3::new(-10.0, 0.0, 3.0);
    let near = Point3::new(10.0, 0.0, 2.0);
    assert!(matches!(
        spring_on(cylinder, near, z, far, z).err(),
        Some(SpringWhy::Frame | SpringWhy::HalfTurn)
    ));
}

/// A spring's two ends: each point and the unit tangent there, along the spring.
type Ends = [(Point3, Vec3); 2];

/// The spring between `ends` on the cylinder of radius 10 about `axis` through `origin`, at 33
/// stations and at its two handles' directions.
fn stations(origin: Point3, axis: Vec3, [(p, tp), (q, tq)]: Ends) -> (Vec<Point3>, [Vec3; 2]) {
    let face = CurvedFace::Round {
        origin,
        axis,
        radius: 10.0,
        slope: 0.0,
    };
    let s = spring_on(face, p, tp, q, tq).unwrap();
    let Curve::Nurbs(c) = &s.curve else {
        panic!("not a NURBS spring")
    };
    let at = |i: i32| c.point(f64::from(i) / 32.0, Approach::Above).unwrap();
    let h = c.points();
    let e = |k: usize| Point3::from_array(h[k]);
    let n = h.len() - 1;
    (
        (0..=32).map(|i| Point3::from_array(at(i))).collect(),
        [unit(e(1) - e(0)).unwrap(), unit(e(n) - e(n - 1)).unwrap()],
    )
}

/// The D prism's spring (`tests/curved_setback.rs`): from the top arc's round's foot, the ball
/// of radius 3 on the circle of radius 7 at height 7, `4.5` along the arc of radius 10 from
/// `(4, sqrt 84)`, down to the upright's round's, the ball of radius 2.5 beside the flat.
fn d_prism_ends() -> Ends {
    let a = fmath::atan2(84.0_f64.sqrt(), 4.0) + 0.45;
    let (sin, cos) = fmath::sin_cos(a);
    [
        (
            Point3::new(10.0 * cos, 10.0 * sin, 7.0),
            Vec3::new(sin, -cos, 0.0),
        ),
        (
            Point3::new(2.0, 96.0_f64.sqrt(), 6.25),
            Vec3::new(0.0, 0.0, -1.0),
        ),
    ]
}

/// A cylinder's spring is its ends' and the cylinder's alone (row `PF6565`, t2 review
/// 1221zzYV): the same curve wherever the origin lies along the axis, whichever way the axis
/// points, and run from its other end; on ends at two heights and at one. The pin's moves with
/// the origin, 0.003 mm on the D prism's for 7 mm. The D prism's quarter points are the law's,
/// evaluated apart from the kernel.
#[test]
fn a_cylinder_s_spring_does_not_follow_its_origin() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let [top, side] = d_prism_ends();
    // both ends at height 7, leaving down and arriving up
    let slant = |x: Point3, down: f64| {
        let around = Vec3::new(x.y, -x.x, 0.0) * 0.1;
        (x, unit(around + z * down).unwrap())
    };
    let level: Ends = [
        slant(top.0, -0.7),
        slant(Point3::new(2.0, 96.0_f64.sqrt(), 7.0), 0.4),
    ];
    for ends in [[top, side], level] {
        let (want, turned) = stations(Point3::ORIGIN, z, ends);
        assert!(turned[0].dot(ends[0].1) > 1.0 - 1e-12 && turned[1].dot(ends[1].1) > 1.0 - 1e-12);
        for a in [-1.0, 7.0, -10.0, 100.0, -1.0e3, 1.0e6] {
            for axis in [z, -z] {
                let (got, _) = stations(Point3::new(0.0, 0.0, a), axis, ends);
                for (i, (x, y)) in got.iter().zip(&want).enumerate() {
                    let off = x.distance(*y);
                    let held = 1e-12 * 10.0 + 8.0 * f64::EPSILON * f64::abs(a);
                    assert!(off <= held, "origin {a}, {axis:?}: {off} at {i}");
                }
            }
        }
        let back = [(ends[1].0, -ends[1].1), (ends[0].0, -ends[0].1)];
        let (got, _) = stations(Point3::ORIGIN, z, back);
        for (x, y) in got.iter().rev().zip(&want) {
            assert!(x.distance(*y) <= 1e-12 * 10.0);
        }
    }
    let (got, _) = stations(Point3::ORIGIN, z, [top, side]);
    for (i, want) in [
        (8, [0.663_807_608_047, 9.977_943_648_844, 6.939_633_338_369]),
        (
            16,
            [1.409_803_581_044, 9.900_123_931_693, 6.788_324_090_678],
        ),
        (
            24,
            [1.853_198_299_282, 9.826_782_589_614, 6.564_480_179_842],
        ),
    ] {
        let off = got[i].distance(Point3::from_array(want));
        assert!(off <= 1e-11, "{off} at {i}");
    }
}

/// The same on a cylinder leaning along `(1, 2, 2) / 3`, its origin near and up to 1e6 mm away
/// along the axis: the upright cylinder's spring, carried there. An axis is held to its own
/// rounding, so a far origin's line stands off the near one's by that share of its distance.
#[test]
fn a_leaning_cylinder_s_spring_is_the_upright_one_s() {
    let z = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let x = Vec3::new(2.0, 1.0, -2.0) * (1.0 / 3.0);
    let y = z.cross(x);
    let at = Point3::new(30.0, -20.0, 5.0);
    let dir = |v: Vec3| x * v.x + y * v.y + z * v.z;
    let to = |q: Point3| at + dir(q - Point3::ORIGIN);
    let up = d_prism_ends();
    let (want, _) = stations(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), up);
    let ends = up.map(|(q, t)| (to(q), dir(t)));
    for a in [0.0, -10.0, 1.0e3, -1.0e6] {
        let (got, _) = stations(at + z * a, z, ends);
        for (i, (p, q)) in got.iter().zip(&want).enumerate() {
            let off = p.distance(to(*q));
            let held = 1e-12 * 50.0 + 8.0 * f64::EPSILON * f64::abs(a);
            assert!(off <= held, "origin {a}: {off} at {i}");
        }
    }
}

/// As the ends come together, their tangents held, the spring shrinks with them: `d` times the
/// same shape in the limit, never farther from its first end than the chord.
#[test]
fn a_cylinder_s_spring_shrinks_with_its_ends() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let end = |angle: f64, h: f64, rise: f64| {
        let (sin, cos) = fmath::sin_cos(angle);
        let around = Vec3::new(-sin, cos, 0.0);
        (
            Point3::new(10.0 * cos, 10.0 * sin, h),
            unit(around + z * rise).unwrap(),
        )
    };
    // across the plane of angle and height, from (0, 0) along (1, 0) to (d, d) along (1, 3)
    let spring = |d: f64| {
        let ends = [end(0.3, 2.0, 0.0), end(0.3 + 0.1 * d, 2.0 + d, 3.0)];
        let (s, _) = stations(Point3::new(0.0, 0.0, -50.0), z, ends);
        let chord = ends[0].0.distance(ends[1].0);
        let p = ends[0].0;
        assert!(
            s.iter().all(|x| x.distance(p) <= chord * (1.0 + 1e-6)),
            "at {d}"
        );
        // the middle's share of the rise
        (s[16].z - 2.0) / d
    };
    let limit = spring(1e-3);
    for d in [1.0, 0.1, 1e-2, 1e-4, 1e-5, 1e-6] {
        let share = spring(d);
        assert!(
            (share - limit).abs() <= 0.1 * d.max(1e-3) + 1e-13 / d * 10.0,
            "at {d}: {share} is not {limit}"
        );
    }
}

/// A function of a point.
type Field<T> = Box<dyn Fn(Point3) -> T>;

/// A homogeneous Bezier curve's homogeneous value at `t`.
fn hom_at(h: &[[f64; 4]], t: f64) -> [f64; 4] {
    let mut work = h.to_vec();
    for k in (1..work.len()).rev() {
        for i in 0..k {
            work[i] = core::array::from_fn(|c| (1.0 - t) * work[i][c] + t * work[i + 1][c]);
        }
    }
    work[0]
}

/// The spring's halves (the curved graph fill's columns): the first from P, the second from
/// Q, both ending at the base point; each on its face to 1e-12 of `size` (17 stations); the
/// face's partials along each span its tangent plane there (projectively: `T - w_T X` normal
/// to the face, to 1e-12 of `|T|`) and are independent.
#[test]
fn spring_halves_lie_on_their_face_with_its_tangent_partials() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let origin = Point3::new(0.0, 0.0, 0.0);
    let theta = |s: f64| 0.3 + 0.6 * s;
    let plane = SpringFace::Plane {
        point: Point3::new(0.0, 0.0, 2.0),
        normal: z,
    };
    let flat = |s: f64| {
        let t = theta(s);
        Point3::new(10.0 * fmath::cos(t), 10.0 * fmath::sin(t), 2.0)
    };
    let d = 1e-6;
    let flat_t = |s: f64| unit(flat(s + d) - flat(s - d)).unwrap();
    let cylinder = CurvedFace::Round {
        origin,
        axis: z,
        radius: 10.0,
        slope: 0.0,
    };
    let cone = CurvedFace::Round {
        origin,
        axis: z,
        radius: 0.0,
        slope: 0.5,
    };
    let sphere = CurvedFace::Sphere {
        centre: origin,
        radius: 10.0,
    };
    let h = |s: f64| 2.0 + s + 0.5 * s * (1.0 - s);
    let hc = |s: f64| 6.0 + 2.0 * s + 0.5 * s * (1.0 - s);
    let ball = |s: f64| {
        let (t, f) = (theta(s), 0.2 + 0.3 * s + 0.2 * s * (1.0 - s));
        Point3::new(
            10.0 * fmath::cos(f) * fmath::cos(t),
            10.0 * fmath::cos(f) * fmath::sin(t),
            10.0 * fmath::sin(f),
        )
    };
    let ball_t = |s: f64| unit(ball(s + d) - ball(s - d)).unwrap();
    let ends = |rho: &dyn Fn(f64) -> f64, h: &dyn Fn(f64) -> f64| {
        let (p, tp) = on_revolution(rho, theta, h, 0.0);
        let (q, tq) = on_revolution(rho, theta, h, 1.0);
        (p, tp, q, tq)
    };
    let cases: [(SpringFace, (Point3, Vec3, Point3, Vec3)); 4] = [
        (plane, (flat(0.0), flat_t(0.0), flat(1.0), flat_t(1.0))),
        (SpringFace::Curved(cylinder), ends(&|_| 10.0, &h)),
        (SpringFace::Curved(cone), ends(&|z| 0.5 * z, &hc)),
        (
            SpringFace::Curved(sphere),
            (ball(0.0), ball_t(0.0), ball(1.0), ball_t(1.0)),
        ),
    ];
    for (face, (p, tp, q, tq)) in cases {
        let (dist, normal): (Field<f64>, Field<Vec3>) = match face {
            SpringFace::Plane { point, normal } => (
                Box::new(move |x| (x - point).dot(normal)),
                Box::new(move |_| normal),
            ),
            SpringFace::Curved(c) => (
                Box::new(move |x| distance(c, x)),
                Box::new(move |x| match c {
                    CurvedFace::Round {
                        origin,
                        axis,
                        slope,
                        ..
                    } => {
                        let y = x - origin;
                        let radial = unit(y - axis * y.dot(axis)).unwrap();
                        unit(radial - axis * slope).unwrap()
                    }
                    CurvedFace::Sphere { centre, .. } => unit(x - centre).unwrap(),
                }),
            ),
        };
        let halves = spring_halves(face, p, tp, q, tq).unwrap();
        let pt = |h: [f64; 4]| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
        assert!(
            pt(halves[0].curve[0]).distance(p) <= 1e-12 * 10.0,
            "{face:?}"
        );
        assert!(
            pt(halves[1].curve[0]).distance(q) <= 1e-12 * 10.0,
            "{face:?}"
        );
        let (b0, b1) = (
            pt(*halves[0].curve.last().unwrap()),
            pt(*halves[1].curve.last().unwrap()),
        );
        assert!(b0.distance(b1) <= 1e-12 * 10.0, "{face:?}");
        for half in &halves {
            for i in 0..=16 {
                let t = f64::from(i) / 16.0;
                let x = pt(hom_at(&half.curve, t));
                assert!(dist(x).abs() <= 1e-12 * 10.0, "{face:?}: off at {i}");
                let n = normal(x);
                let tangents = half.partials.clone().map(|p| {
                    let h = hom_at(&p, t);
                    Vec3::new(h[0] - h[3] * x.x, h[1] - h[3] * x.y, h[2] - h[3] * x.z)
                });
                for v in tangents {
                    assert!(
                        v.dot(n).abs() <= 1e-12 * v.length(),
                        "{face:?}: a partial leaves the face at {i}"
                    );
                }
                let span = tangents[0].cross(tangents[1]).length();
                assert!(
                    span > 1e-6 * tangents[0].length() * tangents[1].length(),
                    "{face:?}: partials dependent at {i}"
                );
            }
        }
    }
}
