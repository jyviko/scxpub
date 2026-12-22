// Written for solidcorex. Apache-2.0.
//! `revolved` and `extruded`, the public home of swept-quadric recognition: the quadrics a
//! line or a circle sweeps, the typed refusals. The STEP reader's swept-surface tests and the
//! SolidCraft record build's placed-revolution tests cover every kind and normal.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::{Clamp, ParamDomain};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Crossing, OffsetError, RevolvedError, Surface, SweptCurve, SweptError, axis_offset, extruded,
    revolved, revolved_halves,
};

fn swept(curve: Curve) -> SweptCurve {
    SweptCurve {
        curve,
        mid: None,
        ends: None,
    }
}

fn line(a: Point3, b: Point3) -> SweptCurve {
    swept(Curve::Line(Line::through(a, b).unwrap()))
}

fn turn(g: &SweptCurve, axis: Vec3) -> Result<Surface, SweptError> {
    revolved(
        g,
        Point3::ORIGIN,
        axis,
        Length::from_mm(1e-9),
        None,
        &[],
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|(s, d)| {
        assert!(d.is_some_and(|d| d.mm() == 0.0), "{d:?}");
        s
    })
}

#[test]
fn a_line_or_circle_turns_into_its_quadric() {
    let up = line(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 3.0));
    assert!(matches!(turn(&up, Vec3::Z), Ok(Surface::Cylinder(_))));
    let flat = line(Point3::new(1.0, 0.0, 1.0), Point3::new(3.0, 0.0, 1.0));
    assert!(matches!(turn(&flat, Vec3::Z), Ok(Surface::Plane(_))));
    let slant = line(Point3::new(1.0, 0.0, 0.0), Point3::new(2.0, 0.0, 2.0));
    assert!(matches!(turn(&slant, Vec3::Z), Ok(Surface::Cone(_))));
    let xz = |c: Point3| Frame::new(c, -Vec3::Y, Vec3::X).unwrap();
    let circle = |c: Point3, r: f64| {
        swept(Curve::Circle(
            Circle::new(xz(c), Length::from_mm(r), Sense::Forward).unwrap(),
        ))
    };
    let ball = circle(Point3::new(0.0, 0.0, 1.0), 1.5);
    assert!(matches!(turn(&ball, Vec3::Z), Ok(Surface::Sphere(_))));
    let ring = circle(Point3::new(4.0, 0.0, 0.0), 1.0);
    assert!(matches!(turn(&ring, Vec3::Z), Ok(Surface::Torus(_))));
    let tube = extruded(
        &ring,
        Vec3::new(0.0, 5.0, 0.0),
        Length::from_mm(1e-9),
        None,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(matches!(tube, Ok((Surface::Cylinder(_), _))));
}

/// No quadric and no box is `Unbounded` (the caller keeps its own form); an axis or vector of
/// no direction is `Placement`.
#[test]
fn a_sweep_that_is_no_quadric_without_a_box_is_unbounded() {
    let skew = line(Point3::new(2.0, -1.0, 0.0), Point3::new(2.0, 1.0, 3.0));
    assert_eq!(turn(&skew, Vec3::Z), Err(SweptError::Unbounded));
    let up = line(Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 0.0, 3.0));
    assert_eq!(turn(&up, Vec3::ZERO), Err(SweptError::Placement));
    let e = extruded(
        &up,
        Vec3::new(f64::NAN, 0.0, 1.0),
        Length::from_mm(1e-9),
        None,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert_eq!(e, Err(SweptError::Placement));
    assert_eq!(SweptError::Unbounded.name(), "swept_unbounded");
}

/// t2 1218zzFE: a whole ellipse in a plane parallel to the axis but off it, `G(t) = (1 + 5 cos
/// t, 1, -3 sin t)` about `z`, never meets the axis (every point at least 1 off it), though
/// its offset along the corner's radial way crosses zero: it keeps its whole turn, `v`
/// periodic, both its equatorial points' circles (radii `sqrt(37)` and `sqrt(17)`) on it.
#[test]
fn an_ellipse_off_its_axis_keeps_its_whole_turn() {
    let f = Frame::new(
        Point3::new(1.0, 1.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let e = Ellipse::new(
        f,
        Length::from_mm(5.0),
        Length::from_mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let g = swept(e.into());
    let reach =
        Extent3d::from_corners(Point3::new(-7.0, -7.0, -7.0), Point3::new(7.0, 7.0, 7.0)).unwrap();
    let (s, _) = revolved(
        &g,
        Point3::ORIGIN,
        Vec3::Z,
        Length::from_mm(1e-6),
        Some(&reach),
        &[Point3::new(6.0, 1.0, 0.0)],
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let d = s.domain();
    let (Some(pv), Some(pu)) = (d.v.period(), d.u.period()) else {
        panic!("not a whole turn of the whole ellipse: {d:?}");
    };
    // The surface's points at height zero, read along its generator's turns.
    let (n, m) = (4, 4096);
    let mut radii = Vec::new();
    for i in 0..n {
        for j in 0..m {
            let uv = Point2::new(
                pu * f64::from(i) / f64::from(n),
                pv * f64::from(j) / f64::from(m),
            );
            let p = s.point(uv);
            if p.z.abs() < 1e-3 {
                radii.push(fmath::hypot(p.x, p.y));
            }
        }
    }
    for r in [37.0_f64.sqrt(), 17.0_f64.sqrt()] {
        let near = radii.iter().any(|&x| (x - r).abs() < 1e-3);
        assert!(near, "no point at radius {r} on the surface");
    }
}

/// The surface turning the conic `curve` (trimmed middle `mid`) about `z` through `(0, 0, h)`,
/// its face's points `corners`, in the box `reach`, allowance 1e-5 mm.
fn conic_turned(curve: Curve, mid: f64, h: f64, corners: &[Point3], reach: [f64; 3]) -> Surface {
    conic_turning(curve, mid, h, corners, reach).unwrap()
}

/// [`conic_turned`], or its refusal.
fn conic_turning(
    curve: Curve,
    mid: f64,
    h: f64,
    corners: &[Point3],
    reach: [f64; 3],
) -> Result<Surface, SweptError> {
    let g = SweptCurve {
        curve,
        mid: Some(mid),
        ends: None,
    };
    let [x, y, z] = reach;
    let reach =
        Extent3d::from_corners(Point3::new(-x, -y, h - z), Point3::new(x, y, h + z)).unwrap();
    revolved(
        &g,
        Point3::new(0.0, 0.0, h),
        Vec3::Z,
        Length::from_mm(1e-5),
        Some(&reach),
        corners,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|(s, _)| s)
}

/// The generator's `n + 1` points of a turned surface (`u = 0`, `v` across its bounded range,
/// first to last), and the surface's own normal `du x dv` (unnormalised, central differences)
/// at its middle.
fn generator(s: &Surface, n: u32) -> (Vec<Point3>, Vec3) {
    let ParamDomain::Bounded(r) = s.domain().v else {
        panic!("the generator is not an arc: {:?}", s.domain());
    };
    let v = |i: u32| r.min() + r.length() * f64::from(i) / f64::from(n);
    let points = (0..=n).map(|i| s.point(Point2::new(0.0, v(i)))).collect();
    let (vm, d) = (0.5 * (r.min() + r.max()), 1e-6);
    let du = s.point(Point2::new(d, vm)) - s.point(Point2::new(-d, vm));
    let dv = s.point(Point2::new(0.0, vm + d)) - s.point(Point2::new(0.0, vm - d));
    (points, du.cross(dv))
}

/// t2 1218zzFH: the ellipse `(4.8 cos t + 0.84 sin t, 0, 1.4 cos t - 2.88 sin t)` (frame normal
/// `+y`, reference `(0.96, 0, 0.28)`, semi-axes 5 and 3) about `z`, the face's corners its
/// poles and the point `(-M, 0, 4.3008 / M)` (`M = hypot(4.8, 0.84)`) of the other half turned
/// onto the profile's plane, which lands on the written ellipse's `+x` side (its widest point).
/// Tilted, the ellipse is no mirror of itself across the axis, so the turn is that side's arc
/// wherever the axis's origin sits along it: the widest circle at height `+4.3008 / M`. Before
/// (row PF5745 r2), a symmetry bound scaled with the origin's height and from `h = 430075`
/// the other half of the ellipse was turned, its widest circle at `-4.3008 / M`.
#[test]
fn a_tilted_ellipse_turns_its_own_side_wherever_its_axis_starts() {
    let m = fmath::hypot(4.8, 0.84);
    let phi = fmath::atan2(0.84, 4.8);
    let at = |t: f64| {
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        Point3::new(4.8 * c + 0.84 * s, 0.0, 1.4 * c - 2.88 * s)
    };
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.96, 0.0, 0.28),
    )
    .unwrap();
    let e = Ellipse::new(
        f,
        Length::from_mm(5.0),
        Length::from_mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let turned = |p: Point3| Point3::new(-p.x, -p.y, p.z);
    let split = turned(at(phi));
    assert!((split.x + m).abs() < 1e-12 && (split.z - 4.3008 / m).abs() < 1e-12);
    for h in [0.0, 430_074.0, 430_076.0, 500_000.0] {
        let lift = |p: Point3| Point3::new(p.x, p.y, p.z + h);
        let corners = [
            lift(turned(at(phi - FRAC_PI_2))),
            lift(turned(at(phi + FRAC_PI_2))),
            lift(split),
        ];
        let frame = Frame::new(
            Point3::new(0.0, 0.0, h),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.96, 0.0, 0.28),
        )
        .unwrap();
        let curve = Ellipse::new(frame, e.semi_x(), e.semi_y(), Sense::Forward).unwrap();
        let s = conic_turned(curve.into(), phi, h, &corners, [6.0, 6.0, 6.0]);
        let widest = generator(&s, 20_000)
            .0
            .into_iter()
            .max_by(|p, q| fmath::hypot(p.x, p.y).total_cmp(&fmath::hypot(q.x, q.y)))
            .unwrap();
        let (r, z) = (fmath::hypot(widest.x, widest.y), widest.z - h);
        assert!((r - m).abs() < 1e-6, "h {h}: widest radius {r} vs {m}");
        assert!((z - 4.3008 / m).abs() < 1e-3, "h {h}: widest at z {z}");
    }
}

/// Row PF5745 r6 (t2 1218zzGD): t2 1218zzFH's tilted ellipse, its piece written through `+x`
/// (middle `phi`). That half is widest, radius `M = hypot(4.8, 0.84)`, at height
/// `+4.3008 / M`; the other half at `-4.3008 / M`. A face whose farthest corner is the written
/// half's widest point, at any angle about the axis, turns the written half. One whose
/// farthest corner is the other half's widest point `(-M, 0, -4.3008 / M)` lies on the other
/// half: at that height the written half is narrower than `M` (it reaches `M` only at `phi`,
/// at `+4.3008 / M`), so the face cannot lie on it, and the surface refuses rather than turn
/// either half.
#[test]
fn a_written_piece_keeps_its_side_and_a_boundary_on_the_other_half_refuses() {
    let m = fmath::hypot(4.8, 0.84);
    let top = 4.3008 / m;
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.96, 0.0, 0.28),
    )
    .unwrap();
    let e = Ellipse::new(
        f,
        Length::from_mm(5.0),
        Length::from_mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let phi = fmath::atan2(0.84, 4.8);
    for turn in [0.0, 1.0, 2.5, PI] {
        let corner = Point3::new(m * fmath::cos(turn), m * fmath::sin(turn), top);
        let s = conic_turned(e.into(), phi, 0.0, &[corner], [6.0, 6.0, 6.0]);
        let widest = generator(&s, 20_000)
            .0
            .into_iter()
            .max_by(|p, q| fmath::hypot(p.x, p.y).total_cmp(&fmath::hypot(q.x, q.y)))
            .unwrap();
        assert!(
            (widest.x - m).abs() < 1e-6 && (widest.z - top).abs() < 1e-3,
            "turned {turn}: widest point {widest:?}, not (+{m}, 0, +{top})"
        );
    }
    let other = Point3::new(-m, 0.0, -top);
    assert_eq!(
        conic_turning(e.into(), phi, 0.0, &[other], [6.0, 6.0, 6.0]).err(),
        Some(SweptError::Side)
    );
    assert_eq!(SweptError::Side.name(), "swept_side");
}

/// Row PF5745 r8 (t2 1218zzGS, 1218zzHF): t2 1218zzFH's tilted ellipse whole (no piece
/// written). A face bounded where its two halves are equally wide, the circle of radius
/// `r = 4.8 cos t0 + 0.84 sin t0` at `z = 0` (`1.4 cos t0 = 2.88 sin t0`), lies on either
/// half: its boundary does not say which is turned, so both halves are given, each with its
/// middle at its widest point `M` from the axis, one each side. One with a corner at the `+x`
/// half's widest point `(M, 0, 4.3008 / M)` lies on that half alone; one at the `-x` half's
/// widest point on that half alone. An ellipse off the axis's plane has no half, nor does a
/// written piece. Each half crosses the rim's plane once, the generator running opposite
/// ways there (the ellipse is centrally symmetric: `g(t + pi) = -g(t)`, `g'(t + pi) =
/// -g'(t)`); a plane past a pole meets neither. The same ellipse upright is its own mirror in
/// the axis, its halves one locus, but its halves still run opposite ways at the rim, so they
/// are given too (t2 1218zzHF: `#61 = -X` turned the shell to the lower solid).
#[test]
fn a_whole_ellipse_bounded_where_its_halves_are_equally_wide_lies_on_either() {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.96, 0.0, 0.28),
    )
    .unwrap();
    let e = Ellipse::new(
        f,
        Length::from_mm(5.0),
        Length::from_mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let g = swept(e.into());
    let t0 = fmath::atan2(1.4, 2.88);
    let r = 4.8 * fmath::cos(t0) + 0.84 * fmath::sin(t0);
    let m = fmath::hypot(4.8, 0.84);
    let halves = |g: &SweptCurve, corners: &[Point3]| {
        revolved_halves(g, Point3::ORIGIN, Vec3::Z, corners, 1e-5)
    };
    let rim: Vec<Point3> = [0.0, 1.0, 2.0, 4.0]
        .iter()
        .map(|&a| Point3::new(r * fmath::cos(a), r * fmath::sin(a), 0.0))
        .collect();
    let [h0, h1] = halves(&g, &rim).expect("the rim at z = 0 holds on either half");
    let (p0, p1) = (g.curve.point(h0.mid()), g.curve.point(h1.mid()));
    for p in [p0, p1] {
        assert!(
            (p.x.abs() - m).abs() < 1e-9 && p.y.abs() < 1e-9,
            "middle {p:?}"
        );
    }
    assert!(p0.x * p1.x < 0.0, "middles {p0:?} {p1:?}");
    assert!(halves(&g, &[Point3::new(m, 0.0, 4.3008 / m)]).is_none());
    assert!(halves(&g, &[Point3::new(-m, 0.0, -4.3008 / m)]).is_none());
    assert!(halves(&g, &[]).is_none());
    assert!(revolved_halves(&g, Point3::new(0.0, 1.0, 0.0), Vec3::Z, &rim, 1e-5).is_none());
    let written = SweptCurve {
        mid: Some(h1.mid()),
        ..swept(e.into())
    };
    assert!(halves(&written, &rim).is_none());
    let at = |x: Crossing| match x {
        Crossing::At(rise) => Some(rise),
        _ => None,
    };
    let ways = [h0, h1].map(|h| at(h.crossing(&g, Point3::ORIGIN, Vec3::Z, 0.0, r, 1e-5)));
    assert!(
        ways[0].is_some() && ways[1] == ways[0].map(|w| !w),
        "{ways:?}"
    );
    // Past the north pole (`4.3008 / M`... the pole is below `3.1`) no half crosses.
    assert_eq!(
        h0.crossing(&g, Point3::ORIGIN, Vec3::Z, 3.2, r, 1e-5),
        Crossing::Unknown
    );
    // Upright: the halves sweep one locus, but run opposite ways at its equator.
    let upright = Ellipse::new(
        Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), Vec3::X).unwrap(),
        Length::from_mm(5.0),
        Length::from_mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let up = swept(upright.into());
    let rim5: Vec<Point3> = [0.0, 1.0, 2.0, 4.0]
        .iter()
        .map(|&a| Point3::new(5.0 * fmath::cos(a), 5.0 * fmath::sin(a), 0.0))
        .collect();
    let [u0, u1] = halves(&up, &rim5).expect("the upright ellipse's equator is on either half");
    let ways = [u0, u1].map(|h| at(h.crossing(&up, Point3::ORIGIN, Vec3::Z, 0.0, 5.0, 1e-5)));
    assert!(
        ways[0].is_some() && ways[1] == ways[0].map(|w| !w),
        "{ways:?}"
    );
    // A rim more than the allowance outside the equator's circle is off both.
    let wide = [u0, u1].map(|h| h.crossing(&up, Point3::ORIGIN, Vec3::Z, 0.0, 5.0 + 2e-5, 1e-5));
    assert_eq!(wide, [Crossing::Off, Crossing::Off]);
    // The axis's point written far along the axis, either way, says the same: the height is
    // over the conic's centre, and the rounding allowed is the conic's own, not that
    // distance's (t2 1220zzL1, 1220zzL3).
    for far in [2e8, -2e8] {
        let c = Point3::new(0.0, 0.0, far);
        let near = [u0, u1].map(|h| h.crossing(&up, c, Vec3::Z, 0.0, 5.0, 1e-5));
        assert_eq!(near.map(at), ways, "{far}");
        let wide = [u0, u1].map(|h| h.crossing(&up, c, Vec3::Z, 0.0, 5.0 + 1.2e-5, 1e-5));
        assert_eq!(wide, [Crossing::Off, Crossing::Off], "{far}");
    }
}

/// t2 1218zzFM/zzFT: the ellipse `(x0 + 0.002 sin t, 0, 50 cos t)` (frame at `(x0, 0, 0)`,
/// normal `+y`, reference `+z`, semi-axes 50 and 0.002) about `z`, the face's corners on its
/// arc through `+x` (the poles, at `t0 = asin(-x0 / 0.002)` and `pi - t0`, and the equator).
/// The surface is that arc, run the conic's own way, whether the ellipse is centred on the
/// axis (a mirror of itself) or off it by `4e-6` either way: its first point the north pole
/// `(0, 0, 50 cos t0)`, its last the south pole, its middle `(0.002 + x0, 0, 0)`; highest
/// `50 cos t0`, or 50 where the arc passes `t = 0` (`x0 > 0`); the surface's own normal at the
/// middle `-x` (the generator runs down, the turn goes `+y`). The other arc (through `-x`)
/// reaches 1e-4 mm past the written one off the axis, and run its own way starts at the south
/// pole with the normal out: each is caught.
#[test]
fn an_ellipse_on_or_just_off_its_axis_turns_its_written_arc_its_own_way() {
    for x0 in [-4e-6, 0.0, 4e-6] {
        let f = Frame::new(Point3::new(x0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), Vec3::Z).unwrap();
        let e = Ellipse::new(
            f,
            Length::from_mm(50.0),
            Length::from_mm(0.002),
            Sense::Forward,
        )
        .unwrap();
        let t0 = fmath::asin(-x0 / 0.002);
        let at = |t: f64| Point3::new(x0 + 0.002 * fmath::sin(t), 0.0, 50.0 * fmath::cos(t));
        let corners = [at(t0), at(PI - t0), at(FRAC_PI_2)];
        let s = conic_turned(e.into(), FRAC_PI_2, 0.0, &corners, [1.0, 1.0, 51.0]);
        let (points, normal) = generator(&s, 20_000);
        let (first, last) = (points[0], points[points.len() - 1]);
        let pole = 50.0 * fmath::cos(t0);
        assert!(
            first.x.abs() < 1e-9 && (first.z - pole).abs() < 1e-9,
            "x0 {x0}: first point {first:?}, not the north pole"
        );
        assert!(
            last.x.abs() < 1e-9 && (last.z + pole).abs() < 1e-9,
            "x0 {x0}: last point {last:?}, not the south pole"
        );
        // Sampled every 1.6e-4 of `t`: within 1.6e-7 mm of the arc's highest point, against
        // the other arc's 1e-4 mm.
        let top = points.iter().map(|p| p.z).fold(f64::NEG_INFINITY, f64::max);
        let height = if t0 < 0.0 { 50.0 } else { pole };
        assert!(
            (top - height).abs() < 1e-6,
            "x0 {x0}: highest {top} vs {height}"
        );
        let mid = generator(&s, 2).0[1];
        let r = 0.002 + x0;
        assert!(
            (mid.x - r).abs() < 1e-12 && mid.y.abs() < 1e-12 && mid.z.abs() < 1e-9,
            "x0 {x0}: the middle at {mid:?}, not (+{r}, 0, 0)"
        );
        assert!(
            normal.x < 0.0
                && normal.y.abs() < 1e-3 * normal.length()
                && normal.z.abs() < 1e-3 * normal.length(),
            "x0 {x0}: the surface's normal at the middle {normal:?}, not -x"
        );
    }
}

/// t2 1220zzL3: the offset from an axis written through `(1e7, 0, 3e7)` along the ratios
/// `(1, 0, 3)` is read from those ratios, not a rounded unit axis: the origin, on the axis,
/// is exactly on it, and `(3, 0, -1)`, square to it, is that far off it, where projecting by
/// the rounded unit axis cancels to about `4e-9`.
#[test]
fn an_offset_from_an_axis_written_far_away_is_read_from_its_ratios() {
    let (c, u) = (Point3::new(1e7, 0.0, 3e7), Vec3::new(1.0, 0.0, 3.0));
    assert_eq!(axis_offset(Point3::ORIGIN, c, u), Some(Vec3::ZERO));
    let r = axis_offset(Point3::new(3.0, 0.0, -1.0), c, u).unwrap();
    assert!((r - Vec3::new(3.0, 0.0, -1.0)).length() < 1e-14, "{r:?}");
    let far = axis_offset(
        Point3::new(0.0, 4.0, 0.0),
        Point3::new(0.0, 0.0, 2e8),
        Vec3::Z,
    );
    assert_eq!(far, Some(Vec3::new(0.0, 4.0, 0.0)));
}

/// t2 1220zzL4: the offset's error is a few units in its own last place plus an absolute
/// part of about `16 eps^2` of the distance to the axis's point: `(1e-14, 0, 0)` off the axis
/// along `(1.1, 0, 3.3)` read from `2^25` along it is that offset within `1e-21`. Ratios as
/// large as `1e155` do not overflow.
#[test]
fn an_offset_from_an_axis_is_good_to_its_stated_bound_and_does_not_overflow() {
    let u = Vec3::new(1.1, 0.0, 3.3);
    let p = Point3::new(1e-14, 0.0, 0.0);
    let near = axis_offset(p, Point3::ORIGIN, u).unwrap();
    let far = axis_offset(p, Point3::ORIGIN + u * 33_554_432.0, u).unwrap();
    // The part of `(1e-14, 0, 0)` square to `(1, 0, 3)`: `(9e-15, 0, -3e-15)`.
    let want = Vec3::new(9e-15, 0.0, -3e-15);
    assert!((near - want).length() < 1e-28, "{near:?}");
    assert!((far - want).length() < 1e-21, "{far:?}");
    let huge = axis_offset(
        Point3::new(3.0, 0.0, 0.0),
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 1e155),
    );
    let huge = huge.expect("ratios of 1e155 are scaled, not squared");
    assert!(
        (huge - Vec3::new(3.0, 0.0, 0.0)).length() < 1e-12,
        "{huge:?}"
    );
    assert_eq!(axis_offset(p, Point3::ORIGIN, Vec3::ZERO), None);
    // Subnormal ratios are scaled too (t2 1220zzL6).
    let sub = axis_offset(
        Point3::new(1e-300, 0.0, 0.0),
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, f64::from_bits(1)),
    )
    .unwrap();
    assert!(
        (sub.x - 1e-300).abs() < 1e-315 && sub.y == 0.0 && sub.z == 0.0,
        "{sub:?}"
    );
}

/// t2 1220zzL4: a crossing is decided against the allowance itself, its angles enclosed.
/// Upright `500 x 0.002` and `5 x 0.002` spheroids (and `5 x 3`) about `z`: a rim at their
/// equator `1.2e-5` (`1.00002e-5`) wider than the whole surface is off both halves, where
/// r18 widened the allowance by its rounding over the rise and took it as on both. And an
/// upright `50 x 30` one cut `7.8e-13` below its pole, the rim's radius
/// `1.141342053122916e-5`: the height's rounding reaches the pole, so neither half is on it.
#[test]
fn a_crossing_is_decided_against_the_allowance_with_its_angles_enclosed() {
    let upright = |a: f64, b: f64| {
        let e = Ellipse::new(
            Frame::new(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), Vec3::X).unwrap(),
            Length::from_mm(a),
            Length::from_mm(b),
            Sense::Forward,
        )
        .unwrap();
        swept(e.into())
    };
    let rim = |r: f64, z: f64| -> Vec<Point3> {
        [0.0, 1.0, 2.0, 4.0]
            .iter()
            .map(|&t| Point3::new(r * fmath::cos(t), r * fmath::sin(t), z))
            .collect()
    };
    for (a, b, r) in [
        (500.0, 0.002, 500.000012),
        (5.0, 0.002, 5.0000100002),
        (5.0, 3.0, 5.0000100002),
    ] {
        let g = upright(a, b);
        let [h0, h1] = revolved_halves(&g, Point3::ORIGIN, Vec3::Z, &rim(a, 0.0), 1e-5)
            .unwrap_or_else(|| panic!("{a} x {b}: no halves"));
        let both = [h0, h1].map(|h| h.crossing(&g, Point3::ORIGIN, Vec3::Z, 0.0, r, 1e-5));
        assert_eq!(both, [Crossing::Off, Crossing::Off], "{a} x {b}, rim {r}");
        // Inside the allowance by as much, on both, opposite ways.
        let inside = [h0, h1].map(|h| h.crossing(&g, Point3::ORIGIN, Vec3::Z, 0.0, a + 9e-6, 1e-5));
        assert!(
            matches!(inside, [Crossing::At(p), Crossing::At(q)] if p != q),
            "{a} x {b}: {inside:?}"
        );
    }
    // A long flat one, `5000 x 0.0002`, at its equator: its rise there is small, but the
    // angles are enclosed far inside `m d <= rise / 2`, so no fixed cut-off of the
    // enclosure's width vetoes it (t2 1220zzL6).
    let g = upright(5000.0, 0.0002);
    let [h0, h1] = revolved_halves(&g, Point3::ORIGIN, Vec3::Z, &rim(5000.0, 0.0), 1e-5)
        .expect("the long ellipse's equator is on either half");
    let both = [h0, h1].map(|h| h.crossing(&g, Point3::ORIGIN, Vec3::Z, 0.0, 5000.0, 1e-5));
    assert!(
        matches!(both, [Crossing::At(p), Crossing::At(q)] if p != q),
        "{both:?}"
    );
    let g = upright(50.0, 30.0);
    let (h, r) = (29.999_999_999_999_22, 1.141_342_053_122_916e-5);
    let [h0, h1] = revolved_halves(&g, Point3::ORIGIN, Vec3::Z, &rim(r, h), 1e-5)
        .expect("the rim near the pole is on either half");
    let near = [h0, h1].map(|x| x.crossing(&g, Point3::ORIGIN, Vec3::Z, h, r, 1e-5));
    assert!(
        near.iter().all(|x| !matches!(x, Crossing::At(_))),
        "{near:?}"
    );
}

/// t2 1220zzL6: the side of the half turned is read from the axis as written, not from the
/// foot of the conic's centre as a rounded world point. The `5 x 3` ellipse centred at
/// `(C, 0, 0)`, `C = 2e8` (normal `+y`, reference `(3, 0, -1)`), about the axis through
/// `(C - k 2^-25, 0, 0)` along `(1, 0, 3)`, its face's corner at `(C - k 2^-25, y, 0)` just
/// inside the allowance of the equator, is turned on the half round `0` for `k` 3 and 4, and
/// for `k = 4` with the axis's point slid along the axis by `(1e8, 0, 3e8)` (exact): r19 read the side about the
/// rounded foot (k = 3) or, refusing that, from the normalised ratios at the distant point
/// (k = 4), and refused one of each pair (`Side`).
#[test]
fn a_far_conic_turns_its_half_whatever_foot_or_point_its_axis_is_read_from() {
    let big = 2e8;
    let e = Ellipse::new(
        Frame::new(
            Point3::new(big, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(3.0, 0.0, -1.0),
        )
        .unwrap(),
        Length::from_mm(5.0),
        Length::from_mm(3.0),
        Sense::Forward,
    )
    .unwrap();
    let g = SweptCurve {
        curve: e.into(),
        mid: Some(0.0),
        ends: None,
    };
    let reach = Extent3d::from_corners(
        Point3::new(big - 7.0, -7.0, -7.0),
        Point3::new(big + 7.0, 7.0, 7.0),
    )
    .unwrap();
    let u = Vec3::new(1.0, 0.0, 3.0);
    for (k, y) in [(3.0, 4.999_990_086_818_897), (4.0, 4.999_990_115_091_863)] {
        let q = big - k * 2.980_232_238_769_531_2e-8;
        // Slid only where the slide is exact (`k = 4`: `3e8 - 2^-23`).
        let slides = if k == 4.0 { 2 } else { 1 };
        for slid in [Vec3::ZERO, Vec3::new(1e8, 0.0, 3e8)]
            .into_iter()
            .take(slides)
        {
            let made = revolved(
                &g,
                Point3::new(q, 0.0, 0.0) + slid,
                u,
                Length::from_mm(1e-5),
                Some(&reach),
                &[Point3::new(q, y, 0.0)],
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert!(made.is_ok(), "k {k}, slid {slid:?}: {:?}", made.err());
        }
    }
}

/// t2 1220zzL7: the side of a half is read from the root's offset square to the axis. The
/// ellipse with semi-axes `10000` and `1` (normal `+y`) about the axis through the origin
/// along `(0, 0, 1)` or `(3, 0, 4)` (reference `(A x + z, 0, A z - x)`), cut just above the
/// height `H = sqrt((A^2 + 1) / 2)` where it is steepest, meets the plane at two points on
/// the same side of the axis, one `8e-10` from it, so neither half holds one crossing. r20
/// read the side from the whole point, its height times the side's tilt off square
/// (`1.8e-9`) swamping the near root's offset, and found `(Off, At)` on `(3, 0, 4)`.
#[test]
fn a_crossing_reads_its_side_square_to_the_axis() {
    let big = 10000.0_f64;
    let h = ((big * big + 1.0) / 2.0).sqrt();
    for (x, z) in [(0.0, 1.0), (3.0, 4.0)] {
        let u = Vec3::new(x, 0.0, z);
        let unit = u * (1.0 / u.length());
        let e = Ellipse::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(big * x + z, 0.0, big * z - x),
            )
            .unwrap(),
            Length::from_mm(big),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let g = swept(e.into());
        let [h0, h1] = revolved_halves(&g, Point3::ORIGIN, u, &[Point3::ORIGIN + unit * h], 1e-5)
            .expect("the corner on the axis is on either half");
        let pair = [h0, h1]
            .map(|x| x.crossing(&g, Point3::ORIGIN, u, h + 4e-6, 1.414_213_562_370_1, 1e-5));
        assert_eq!(pair, [Crossing::Unknown, Crossing::Unknown], "u {u:?}");
    }
}

/// t2 1220zzL7: ring or spindle is decided from the circle's offset from the axis as written,
/// not from a foot made in world space. The circle of radius `r` in the frame
/// `((C, 0, 0), +y, +x)` about the axis through `(C - d, 0, 0)` along `(1, 0, 3)`, its
/// distance from the axis `3 d / sqrt 10`: at `C = 2e8`, `d = 2`, `r = 1.8973666` (just over
/// that distance) it is a spindle, no torus (without a box, `Unbounded`); at `d = 3`,
/// `r = 2.846049889` (just under) a ring. r20 made each from the rounded foot and swapped
/// them. At `C = 128`, `d = 3`, `r = 1` the ring's foot is off the written axis by its
/// storage rounding only, which a quadric's frame does not count (`Some(0)`).
#[test]
fn a_circle_is_a_ring_or_spindle_by_its_written_offset() {
    let turn = |big: f64, d: f64, r: f64| {
        let k = Circle::new(
            Frame::new(
                Point3::new(big, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::X,
            )
            .unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        revolved(
            &swept(k.into()),
            Point3::new(big - d, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 3.0),
            Length::from_mm(1e-5),
            None,
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let spindle = turn(2e8, 2.0, 1.897_366_6);
    assert!(matches!(spindle, Err(SweptError::Unbounded)), "{spindle:?}");
    let ring = turn(2e8, 3.0, 2.846_049_889);
    assert!(matches!(ring, Ok((Surface::Torus(_), _))), "{ring:?}");
    let near = turn(128.0, 3.0, 1.0);
    // Its foot is off the written axis by about `2.7e-15`, the storage rounding of a frame
    // centred near `125` (whose coordinates' last place is `1.4e-14`): the torus is exact
    // under that convention, its radii from the written axis.
    let Ok((Surface::Torus(_), Some(bound))) = near else {
        panic!("{near:?}");
    };
    assert_eq!(bound.mm(), 0.0, "{bound:?}");
}

/// t2 1220zzL9, 1220zzLF: the circle of radius `r` at `(25, 0, 0)` (normal `+y`) about the
/// axis through the origin along `(7, 0, 24)`, exactly 24 from it, is the same surface at
/// every scale of the axis's ratios, and one unit in the last place of a ratio changes no ring:
/// - `r = 24`, the horn: its circle touches the axis and never crosses it, so its whole turn
///   is kept, one parameter turn. Without a box it waits for one; its offset by 0.1 refuses as
///   a periodic generator's. With five times the ratios times `2^501` the squares pass the
///   doubles' range, and a rounded split made two poles of the touch (r22).
/// - `r = 1` and `23.999`: a ring, major radius 24, and so its offset, with and without a box.
#[test]
fn a_horn_or_ring_is_the_same_at_every_scale_of_its_axis_ratios() {
    let reach = Extent3d::from_corners(
        Point3::new(-35.0, -60.0, -60.0),
        Point3::new(85.0, 60.0, 60.0),
    )
    .unwrap();
    let turned = |r: f64, u: Vec3, reach: Option<&Extent3d>| {
        let k = Circle::new(
            Frame::new(
                Point3::new(25.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::X,
            )
            .unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        revolved(
            &swept(k.into()),
            Point3::ORIGIN,
            u,
            Length::from_mm(1e-5),
            reach,
            &[],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let moved = |s: &Surface| {
        let over = s.domain().working(Clamp::Sample, Clamp::Sample);
        s.offset(
            Length::from_mm(0.1),
            over,
            1e-5,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .map(|(o, _)| o)
    };
    let ring = |s: &Surface, minor: f64, what: &str| {
        let Surface::Torus(t) = s else {
            panic!("{what}: {s:?}");
        };
        assert!((t.major().mm() - 24.0).abs() < 1e-13, "{what}: {t:?}");
        assert!((t.minor().mm() - minor).abs() < 1e-13, "{what}: {t:?}");
    };
    for ratios in [Vec3::new(7.0, 0.0, 24.0), Vec3::new(35.0, 0.0, 120.0)] {
        for k in [0, 501, 510, -20] {
            let u = ratios * fmath::powi(2.0, k);
            let what = format!("{ratios:?} 2^{k}");
            let bare = turned(24.0, u, None);
            assert!(
                matches!(bare, Err(SweptError::Unbounded)),
                "{what}: {bare:?}"
            );
            let (horn, bound) = turned(24.0, u, Some(&reach)).unwrap();
            assert!(matches!(horn, Surface::Procedural(_)), "{what}: {horn:?}");
            assert_eq!(bound, None, "{what}");
            let whole = match horn.domain().v {
                ParamDomain::Periodic { period, base, .. } => (base, base + period),
                ParamDomain::Bounded(r) => (r.min(), r.max()),
                other => panic!("{what}: {other:?}"),
            };
            assert_eq!(whole, (0.0, 1.0), "{what}: the horn's circle is cut");
            let off = moved(&horn);
            assert!(
                matches!(off, Err(OffsetError::Revolved(RevolvedError::Periodic))),
                "{what}: {off:?}"
            );
            for r in [1.0, 23.999] {
                for nudged in [
                    u,
                    Vec3::new(u.x.next_up(), u.y, u.z),
                    Vec3::new(u.x, u.y, u.z.next_down()),
                ] {
                    for reach in [None, Some(&reach)] {
                        let what = format!("{what} r {r}, {nudged:?}");
                        let (s, bound) = turned(r, nudged, reach).unwrap();
                        ring(&s, r, &what);
                        assert_eq!(bound.map(Length::mm), Some(0.0), "{what}");
                        // The turn's own normal points into the tube: `y` by the circle's
                        // tangent `-z` at its reference point is `-x`.
                        ring(&moved(&s).unwrap(), r - 0.1, &what);
                    }
                }
            }
        }
    }
}
