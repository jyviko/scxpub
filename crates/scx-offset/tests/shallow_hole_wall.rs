// Written for solidcorex. Apache-2.0.
//! The pin's #35260 (solidcraft#32230): a block 60 x 40 x 25 (times `s`) with a hole of radius 5
//! down through it, its axis `g` short of 11 from the side x = 0, hollowed 3 with its top open.
//! The wall round the hole reaches radius 8, `g` past the side wall's inner face, and crosses it
//! at a shallow angle; the pin refused that as walls that touch. With `u = g / s`,
//! `h = sqrt(16 u - u^2)` and `t = atan(h / (8 - u))` the cavity is the box
//! 54 x 34 x 22 less the tube's disc inside it, `64 pi - (64 t - (8 - u) h)`.
//! The pin's result has 15 faces, 36 edges and 24 vertices.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// The bored block and its top face.
fn bored(s: f64, g: f64) -> (Brep, FaceId) {
    let body = with_cx(|cx| {
        let size = [60.0, 40.0, 25.0].map(|x| mm(x * s));
        let block = scx_make::block(&at([0.0; 3]), size, cx).unwrap().body;
        let axis = at([11.0 * s - g, 20.0 * s, 0.0]);
        let hole = scx_make::cylinder(&axis, mm(5.0 * s), mm(25.0 * s), cx)
            .unwrap()
            .body;
        boolean(&block, &hole, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let top = body
        .faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .all(|u| (u.start().point().z - 25.0 * s).abs() < 1e-6 * s)
        })
        .unwrap()
        .id();
    (body, top)
}

fn moved(b: &Brep, map: &Affine) -> Brep {
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

#[test]
fn a_holes_wall_crossing_the_side_wall_at_a_shallow_angle_shells_to_its_closed_form() {
    let (x, y, z) = (
        Vec3::new(0.6, 0.8, 0.0),
        Vec3::new(-0.224, 0.168, 0.96),
        Vec3::new(0.768, -0.576, 0.28),
    );
    let far = Point3::new(1e5, -2e5, 5e4);
    let poses = [
        ("as built", None),
        ("turned", Some(Affine::from_axes(x, y, z, Point3::ORIGIN))),
        (
            "far",
            Some(Affine::from_axes(Vec3::X, Vec3::Y, Vec3::Z, far)),
        ),
        ("turned far", Some(Affine::from_axes(x, y, z, far))),
    ];
    let mut failures = Vec::new();
    for (s, g) in [
        (1.0_f64, 2e-5_f64),
        (1.0, 1e-4),
        (1000.0, 2e-5),
        (1000.0, 1e-4),
        (1000.0, 0.01),
    ] {
        let u = g / s;
        let h = (16.0 * u - u * u).sqrt();
        let disc = 64.0 * PI - (64.0 * fmath::atan2(h, 8.0 - u) - (8.0 - u) * h);
        let solid = 60.0 * 40.0 * 25.0 - 625.0 * PI - 22.0 * (54.0 * 34.0 - disc);
        let want = solid * s * s * s;
        let (body, top) = bored(s, g);
        for (pose, map) in &poses {
            let body = map
                .as_ref()
                .map_or_else(|| body.clone(), |m| moved(&body, m));
            let what = format!("scale {s} overlap {g:e} {pose}");
            let out = match with_cx(|cx| shell(&body, &[top], mm(-3.0 * s), Join::Extend, cx)) {
                Ok(d) => d.body,
                Err(e) => {
                    let e: String = format!("{e:?}").chars().take(400).collect();
                    failures.push(format!("{what}: {e}"));
                    continue;
                }
            };
            let counts = [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            ];
            let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
            let v = volume(
                &out,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let off = (v - want).abs() / want;
            let sound = report.is_clean() && report.class == Class::Solid;
            let measured = v > 0.0 && off < 1e-11;
            if !sound || !measured || counts != [15, 36, 24] {
                let r: String = format!("{report:?}").chars().take(500).collect();
                failures.push(format!("{what}: {counts:?} off {off:e} {r}"));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
