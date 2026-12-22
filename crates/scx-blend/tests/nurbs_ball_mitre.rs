// Written for solidcorex. Apache-2.0.
//! Row `PF6450` (case-lab point `small_ball_nurbs`): the cube `[-10, 10]^3` and the ball of
//! radius 14.5 about its centre in common, every face its exact NURBS image, the 24 arcs
//! rounded 1. Beside each cube edge's end two rounds of one height meet at a mitre rib, which
//! ends where both touch the ball's face, tangent to each other. By symmetry the rib lies in
//! the plane midway between its two cube faces, so its distance from that plane is its error.
//! The volume is the analytic body's, 7807.129433, to the rounds' area (24 of 8.2161 mm2)
//! times the approximation tolerance their nets are fitted to the balls' surfaces within,
//! 5e-6: 1e-3 mm3.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_curve::Curve;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// Each curved edge that runs beside a plane midway between two cube faces (the straight ones
/// are what is left of the cube's), and how far it leaves it.
fn ribs(body: &Brep) -> Vec<(EdgeId, f64)> {
    body.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            if matches!(curve, Curve::Line(_)) {
                return None;
            }
            let at: Vec<[f64; 3]> = (0..=40_u32)
                .map(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 40.0;
                    let p = curve.point(t);
                    [p.x.abs(), p.y.abs(), p.z.abs()]
                })
                .collect();
            let off = |f: fn(&[f64; 3]) -> f64| at.iter().map(f).fold(0.0, f64::max);
            let least = off(|[x, y, _]| (x - y).abs() * 0.5_f64.sqrt())
                .min(off(|[_, y, z]| (y - z).abs() * 0.5_f64.sqrt()))
                .min(off(|[x, _, z]| (x - z).abs() * 0.5_f64.sqrt()));
            (least < 0.05).then_some((e.id(), least))
        })
        .collect()
}

#[test]
fn the_nurbs_ball_s_mitres_lie_midway_between_the_cube_s_faces() {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mm = Length::from_mm;
    let corner = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let cube = block(&corner, [mm(20.0); 3], cx).unwrap().body;
    let ball = sphere(&Frame::WORLD, mm(14.5), cx).unwrap().body;
    let body = boolean(&cube, &ball, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    // the arcs read on the analytic body; the twin keeps every id
    let flat = |f| matches!(body.face(f).unwrap().surface(), Surface::Plane(_));
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let on: Vec<bool> = e.fins().map(|f| flat(f.face)).collect();
            matches!(on.as_slice(), [a, b] if a != b)
        })
        .map(scx_brep::Edge::id)
        .collect();
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let out = blend_with(&twin, &[ask], &BlendOptions::default(), cx)
        .unwrap_or_else(|e| panic!("{e}"))
        .done
        .body;
    let v = volume(
        &out,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let found = scx_check::check(&out, cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    assert!((v - 7_807.129_433).abs() <= 1e-3, "volume {v:.9}");
    let ribs = ribs(&out);
    assert_eq!(ribs.len(), 24, "{ribs:?}");
    for (e, off) in ribs {
        assert!(off <= 1e-5, "{e:?} leaves its plane by {off:e}");
    }
}
