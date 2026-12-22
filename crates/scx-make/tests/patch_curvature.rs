// Written for solidcorex. Apache-2.0.
//! The curvature jump across an n-sided patch's sides (research 80 `BL14c`) and the sweep
//! neighbour, judged against truth:
//!
//! - a round's cylinder given as the sweep of its section circle ([`Neighbour::Sweep`]) makes
//!   the same patch, proved G1 the same, as the cylinder;
//! - a flat square on its own plane has no curvature jump anywhere, bounded below 1e-9;
//! - at a rounded corner every side's bound holds every jump sampled along it by the
//!   fundamental forms, independently of the certificate's formula, and repeats bit for bit;
//! - [`n_sided_curvature`]'s patch and tangency are [`n_sided_tangent`]'s.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::FRAC_PI_2;
use scx_brep::op::PlainCx;
use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_make::{
    CurvatureJump, CurvedFaces, Made, Neighbour, PatchSide, Tangency, TangentFaces,
    n_sided_curvature, n_sided_tangent,
};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> PatchSide {
    PatchSide::new(
        Curve::Line(Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

fn quarter(origin: Point3, normal: Vec3, x: Vec3, r: f64) -> PatchSide {
    let frame = Frame::new(origin, normal, x).unwrap();
    PatchSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(0.0, FRAC_PI_2).unwrap(),
    )
}

fn quadratic(a: Point3, b: Point3, c: Point3) -> PatchSide {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = NurbsCurve::new(k, vec![a.to_array(), b.to_array(), c.to_array()], None).unwrap();
    PatchSide::new(
        Curve::Nurbs(Arc::new(curve)),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The hole where three rounds of radius `r` set back `s` meet at the corner of the solid
/// `x, y, z <= 0` (as `patch_tangent`'s), each section's neighbour its cylinder, or its
/// sweep along the round's edge where `sweep`.
fn corner(r: f64, s: f64, sweep: bool) -> (Vec<PatchSide>, Vec<Neighbour>) {
    let (x, y, z) = (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let sides = vec![
        quarter(p(-s, -r, -r), x, y, r),
        quadratic(p(-s, -r, 0.0), p(-r, -r, 0.0), p(-r, -s, 0.0)),
        quarter(p(-r, -s, -r), y, z, r),
        quadratic(p(0.0, -s, -r), p(0.0, -r, -r), p(0.0, -r, -s)),
        quarter(p(-r, -r, -s), z, x, r),
        quadratic(p(-r, 0.0, -s), p(-r, 0.0, -r), p(-s, 0.0, -r)),
    ];
    let round = |origin: Point3, axis: Vec3| {
        if sweep {
            Neighbour::Sweep { axis: axis * 3.0 }
        } else {
            Neighbour::Cylinder { origin, axis }
        }
    };
    let neighbours = vec![
        round(p(-s, -r, -r), x),
        Neighbour::Plane { normal: z },
        round(p(-r, -s, -r), y),
        Neighbour::Plane { normal: x },
        round(p(-r, -r, -s), z),
        Neighbour::Plane { normal: y },
    ];
    (sides, neighbours)
}

fn tangent(sides: &[PatchSide], neighbours: &[Neighbour]) -> Made<TangentFaces> {
    n_sided_tangent(
        sides,
        neighbours,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

fn curved(sides: &[PatchSide], neighbours: &[Neighbour]) -> (Made<CurvedFaces>, u64) {
    let budget = Budget::unlimited();
    let m = n_sided_curvature(
        sides,
        neighbours,
        &mut PlainCx::with_budget(budget.remaining()).cx(&Document::default()),
    )
    .unwrap();
    (m, budget.used())
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(n) => (**n).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

fn side(x: f64) -> Approach {
    if x >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The normal curvature of `s` at `uv` in the tangent direction square to the parameter
/// line along `u` (`along_u`) or `v`, against `S_u x S_v`, from the fundamental forms:
/// `II(d, d) / I(d, d)` with `d` the solution of `I(d, t) = 0` for the line's direction `t`.
fn across(s: &NurbsSurface<3>, uv: [f64; 2], along_u: bool) -> f64 {
    let j = s.jet::<2>(uv, [side(uv[0]), side(uv[1])]).unwrap();
    let g = |a, b| Vec3::from_array(j.get(a, b).unwrap());
    let (su, sv) = (g(1, 0), g(0, 1));
    let n = su.cross(sv);
    let n = n * (1.0 / n.length());
    let (e, f, gg) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (l, m, nn) = (n.dot(g(2, 0)), n.dot(g(1, 1)), n.dot(g(0, 2)));
    // t = (1, 0) along u: d = (-F, E); along v: t = (0, 1), d = (G, -F).
    let (a, b) = if along_u { (-f, e) } else { (gg, -f) };
    (l * a * a + 2.0 * m * a * b + nn * b * b) / (e * a * a + 2.0 * f * a * b + gg * b * b)
}

/// How far apart two nets may be that differ only by the rounding of an axis's length, in mm (the
/// weights' own unit for theirs): a regression tolerance for this fixture, not a derived bound.
/// The worst gap measured is 2.2e-16, one rounding at 1, and this is 45 times that.
const SWEEP_DRIFT: f64 = 1e-14;

/// The largest difference between two surfaces' points and weights, which are finite; their
/// degrees, knots and net sizes are the same, and both or neither have weights.
fn apart(x: &NurbsSurface<3>, y: &NurbsSurface<3>) -> f64 {
    for axis in [ParamAxis::U, ParamAxis::V] {
        assert_eq!(x.degree(axis), y.degree(axis));
        assert_eq!(x.knots(axis), y.knots(axis));
    }
    let (p, q) = (x.points(), y.points());
    assert_eq!((p.nrows(), p.ncols()), (q.nrows(), q.ncols()));
    let mut pairs: Vec<(f64, f64)> = p
        .points()
        .iter()
        .flatten()
        .copied()
        .zip(q.points().iter().flatten().copied())
        .collect();
    match (x.weights(), y.weights()) {
        (Some(w), Some(z)) => {
            assert_eq!((w.nrows(), w.ncols()), (z.nrows(), z.ncols()));
            pairs.extend(w.points().iter().copied().zip(z.points().iter().copied()));
        }
        (None, None) => {}
        (w, z) => panic!("weights on one only: {} {}", w.is_some(), z.is_some()),
    }
    pairs.iter().fold(0.0_f64, |m, &(c, d)| {
        assert!(c.is_finite() && d.is_finite(), "{c} {d}");
        m.max((c - d).abs())
    })
}

/// A round's cylinder and the sweep of its section along the round's edge are one surface:
/// the same patch, to the rounding of the axis's length, and the same proof (the sweep's normal `axis x T` may face
/// the other way from the cylinder's radial one; `flipped` says which).
#[test]
fn a_cylinder_given_as_a_sweep_makes_the_same_patch() {
    let (sides, cylinders) = corner(1.0, 2.0, false);
    let (_, sweeps) = corner(1.0, 2.0, true);
    let a = tangent(&sides, &cylinders);
    let b = tangent(&sides, &sweeps);
    assert!(b.faces.is_g1());
    let (fill, swept) = (&a.faces.fill.faces, &b.faces.fill.faces);
    assert_eq!(fill.len(), swept.len());
    let worst = fill
        .iter()
        .zip(swept)
        .map(|(x, y)| apart(&nurbs_of(&a.body, *x), &nurbs_of(&b.body, *y)))
        .fold(0.0_f64, f64::max);
    assert!(worst <= SWEEP_DRIFT, "{worst:e} past {SWEEP_DRIFT:e}");
    assert_eq!(a.faces.outer.len(), b.faces.outer.len());
    for (k, (x, y)) in a.faces.outer.iter().zip(&b.faces.outer).enumerate() {
        let (Tangency::Within { angle: p }, Tangency::Within { angle: q }) =
            (x.tangency, y.tangency)
        else {
            panic!("side {k}: {:?} {:?}", x.tangency, y.tangency);
        };
        eprintln!("side {k}: cylinder {p:.3e}, sweep {q:.3e}");
        assert!((p - q).abs() < 1e-9, "side {k}: {p} {q}");
    }
}

/// A flat square whose sides' neighbours are the sweeps of the sides along the square's
/// own plane (the plane itself) and planes: tangent, and no curvature anywhere.
#[test]
fn a_flat_square_has_no_curvature_jump() {
    let c = [
        p(0.0, 0.0, 0.0),
        p(6.0, 0.0, 0.0),
        p(6.0, 6.0, 0.0),
        p(0.0, 6.0, 0.0),
    ];
    let sides: Vec<PatchSide> = (0..4).map(|k| line(c[k], c[(k + 1) % 4])).collect();
    let up = Neighbour::Plane {
        normal: v(0.0, 0.0, 1.0),
    };
    let neighbours = [
        Neighbour::Sweep {
            axis: v(0.0, 1.0, 0.0),
        },
        up,
        Neighbour::Sweep {
            axis: v(0.0, -2.0, 0.0),
        },
        up,
    ];
    let (m, _) = curved(&sides, &neighbours);
    assert!(m.faces.tangent.is_g1());
    for j in m.faces.outer.iter().chain(&m.faces.inner) {
        assert!(
            matches!(j, CurvatureJump::Within { jump, .. } if *jump < 1e-9),
            "{j:?}"
        );
    }
    assert!(m.faces.jump().unwrap() < 1e-9);
}

/// At the rounded corner each side's bound holds the jumps sampled along it at 65 points
/// from the fundamental forms (the neighbours' cross curvature is zero), the patch and its
/// tangency are `n_sided_tangent`'s, and a second run repeats it all bit for bit.
#[test]
fn a_rounded_corner_bounds_every_sampled_jump() {
    let (sides, neighbours) = corner(1.0, 2.0, false);
    let plain = tangent(&sides, &neighbours);
    let (m, units) = curved(&sides, &neighbours);
    assert_eq!(m.faces.tangent, plain.faces);
    let n = sides.len();
    let faces: Vec<NurbsSurface<3>> = m
        .faces
        .tangent
        .fill
        .faces
        .iter()
        .map(|f| nurbs_of(&m.body, *f))
        .collect();
    for k in 0..n {
        let (before, this) = (&faces[(k + n - 1) % n], &faces[k]);
        let (mut outer, mut inner): (f64, f64) = (0.0, 0.0);
        let facing = {
            let jt = this.jet::<1>([0.0, 0.5], [side(0.0), side(0.5)]).unwrap();
            let jb = before.jet::<1>([0.5, 1.0], [side(0.5), side(1.0)]).unwrap();
            let nt = Vec3::from_array(jt.get(1, 0).unwrap())
                .cross(Vec3::from_array(jt.get(0, 1).unwrap()));
            let nb = Vec3::from_array(jb.get(1, 0).unwrap())
                .cross(Vec3::from_array(jb.get(0, 1).unwrap()));
            if nt.dot(nb) < 0.0 { -1.0 } else { 1.0 }
        };
        for i in 0..=64 {
            let t = f64::from(i) / 64.0;
            outer = outer
                .max(across(before, [1.0, t], false).abs())
                .max(across(this, [t, 0.0], true).abs());
            inner = inner.max(
                (across(this, [0.0, t], false) - facing * across(before, [1.0 - t, 1.0], true))
                    .abs(),
            );
        }
        let (o, i) = (m.faces.outer[k], m.faces.inner[k]);
        eprintln!("corner side {k}: outer seen {outer:.4} {o:?}; inner seen {inner:.4} {i:?}");
        let o = o.bound().unwrap();
        let i = i.bound().unwrap();
        assert!(o >= outer * (1.0 - 1e-9), "side {k}: {o} {outer}");
        assert!(i >= inner * (1.0 - 1e-9), "side {k}: {i} {inner}");
    }
    eprintln!("corner: {units} units, largest bound {:?}", m.faces.jump());
    let (again, again_units) = curved(&sides, &neighbours);
    assert_eq!(again.faces, m.faces);
    assert_eq!(again_units, units);
}
