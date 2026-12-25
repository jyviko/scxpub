// Written for solidcorex. Apache-2.0.
//! PF8675: a circle of radius 1 leaning out of square to a line, swept 20 along it, joined to
//! the ball of radius 1 at the line's end. The end's circle is a great circle of the ball, so
//! the wall meets the ball along it and along its mirror image in the plane square to the line.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, sphere, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The circle about `at` leaning `deg` from square to x, swept along x from 0 to 20.
fn tube(deg: f64, at: Point3) -> Brep {
    let doc = Document::default();
    let (s, c) = fmath::sin_cos(deg.to_radians());
    let circle = Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward);
    let line = Piece::Line {
        from: Point3::ORIGIN,
        to: Point3::new(20.0, 0.0, 0.0),
    };
    sweep(
        &Region::new(vec![circle], Vec::new(), doc.resolution()).unwrap(),
        &Frame::new(at, Vec3::new(c, s, 0.0), Vec3::Z).unwrap(),
        &Path::new(&[line], doc.resolution()).unwrap(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The tube's volume and the ball's less what they share. With `p` a unit vector of the
/// circle's plane, a point of the tube is `rho p + t x`, `rho <= 1`, `t <= 0` from the ball's
/// centre; with `q = p . x` it is in the ball where `t^2 + 2 rho t q + rho^2 <= 1`, a length of
/// `sqrt(1 - rho^2 (1 - q^2)) + rho q`. The second term adds to nothing over a turn; the first,
/// with the volume element `cos(deg) rho`, gives `cos(deg) (1 - |q|^3) / (3 (1 - q^2))` at each
/// angle, `|q| = sin(deg) |sin h|`.
fn joined(deg: f64) -> f64 {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    let n = 4000_u32;
    let h = TAU / f64::from(n);
    let shared: f64 = (0..n)
        .map(|i| {
            let q = (s * fmath::sin(f64::from(i) * h)).abs();
            c * (1.0 + q + q * q) / (3.0 * (1.0 + q)) * h
        })
        .sum();
    20.0 * PI * c + 4.0 * PI / 3.0 - shared
}

/// The wall of a leaning circle along one line is the oblique prism of its exact form, not the
/// procedural sweep's net fitted to the resolution: started on the line or beside it, each
/// section square to x is the circle's shadow, so the volume is `20 pi cos(deg)`.
#[test]
fn a_leaning_circle_along_a_line_is_its_exact_oblique_prism() {
    for (deg, at) in [
        (0.5, Point3::ORIGIN),
        (30.0, Point3::ORIGIN),
        (30.0, Point3::new(0.0, 5.0, 3.0)),
    ] {
        let b = tube(deg, at);
        let walls: Vec<bool> = b
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .map(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .collect();
        assert_eq!(walls, [true], "{deg} {at:?}");
        let want = 20.0 * PI * fmath::cos(deg.to_radians());
        let got = volume(&b);
        assert!((got - want).abs() < 1e-9 * want, "{deg}: {got}, not {want}");
    }
}

/// Joined to the ball in either order. On the fitted wall, 3e-6 off the ball all round, half a
/// degree and one had no answer in minutes and two degrees was refused.
fn joins(proofs: Proofs) {
    let doc = Document::default();
    let at = Frame::new(Point3::new(20.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at, Length::from_mm(1.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    for deg in [0.5, 1.0, 2.0, 5.0] {
        let t = tube(deg, Point3::ORIGIN);
        let want = joined(deg);
        for (order, x, y) in [("tube first", &t, &ball), ("ball first", &ball, &t)] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = boolean(x, y, BooleanOp::Union, cx)
                .unwrap_or_else(|e| panic!("{deg} {proofs:?} {order}: {e}"));
            let got = volume(&done.body);
            assert!(
                (got - want).abs() < 1e-9 * want,
                "{deg} {proofs:?} {order}: {got}, not {want}"
            );
            assert_eq!(done.body.faces().len(), 3, "{deg} {proofs:?} {order}");
        }
    }
}

#[test]
fn a_leaning_swept_tube_joins_the_ball_at_its_end_sampled() {
    joins(Proofs::Sample);
}

#[test]
fn a_leaning_swept_tube_joins_the_ball_at_its_end_proved() {
    joins(Proofs::Prove);
}
