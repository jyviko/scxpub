// Written for solidcorex. Apache-2.0.
//! A cone cut by a plane beside its axis (a slit, a half with its kerf): the cut's edge is a
//! hyperbola far out on its branch, nearly straight. Sweeping that edge builds a NURBS wall
//! from the edge's NURBS form (PF7103: the form's middle control point came from intersecting
//! the two end tangents, which are nearly parallel there, so the wall ran along the right line
//! at the wrong parameters).
//!
//! The frustum has radius `200 - z`, `z` from 0 to 100, and the cut is `y = d`: its edge is `z =
//! 200 - sqrt(x^2 + d^2)`. Slid square to the cut by 10 the edge sweeps 10 times its length.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::{Curve, Line};
use scx_make::{Join, Motion, RuledSide, Selection, block, cone, ruled, sweep_selected};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

fn frame(o: Point3) -> Frame {
    Frame::new(o, Vec3::Z, Vec3::X).unwrap()
}

/// The half of the frustum on `y <= d`.
fn half(d: f64) -> Brep {
    let mm = Length::from_mm;
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let radii = [mm(200.0), mm(100.0)];
    let whole = cone(&frame(Point3::ORIGIN), radii, mm(100.0), &mut cx)
        .unwrap()
        .body;
    let off = block(
        &frame(Point3::new(-300.0, d, -10.0)),
        [mm(600.0), mm(300.0), mm(120.0)],
        &mut cx,
    )
    .unwrap()
    .body;
    boolean(&whole, &off, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{d}: {e:?}"))
        .body
}

#[test]
fn a_cone_s_cut_edge_beside_its_axis_sweeps_a_wall_along_it() {
    for d in [20.0, 1.0, 0.1, 0.03, 0.01, 0.002] {
        let body = half(d);
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let Curve::Hyperbola(_) = curve else { continue };
            println!(
                "d {d}: edge {interval:?} from {:?}",
                curve.point(interval.min())
            );
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            // a ruled sheet from the edge to a line leaning across it: the ruling at the middle
            let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
            let (p1, q1) = (
                p + Vec3::new(0.0, 10.0, 0.0),
                q + Vec3::new(0.0, 10.0, 60.0),
            );
            let sheet = ruled(
                &RuledSide::new(curve.clone(), *interval),
                &RuledSide::new(
                    Line::new(p1, q1 - p1).unwrap().into(),
                    Extent1d::new(0.0, 1.0).unwrap(),
                ),
                Join::Same,
                &mut cx,
            );
            match sheet {
                Err(e) => println!("  ruled refused {e:?}"),
                Ok(made) => {
                    let on = curve.point(0.5 * (interval.min() + interval.max()));
                    let want = on + (p1 + (q1 - p1) * 0.5 - on) * 0.5;
                    let face = made.body.faces().next().unwrap();
                    if let scx_surface::Surface::Nurbs(n) = face.surface() {
                        let uv = n.domain();
                        let mid = Point2::new(
                            0.5 * (uv.min().x + uv.max().x),
                            0.5 * (uv.min().y + uv.max().y),
                        );
                        println!(
                            "  ruled mid off {:e}",
                            face.surface().point(mid).distance(want)
                        );
                    }
                    let bad = scx_testkit::bodies::check::violations(
                        &made.body.edit(),
                        scx_testkit::bodies::check::Tolerance::default(),
                    );
                    println!(
                        "  ruled violations {:?}",
                        bad.iter().take(2).collect::<Vec<_>>()
                    );
                }
            }
            let edges = [e.id()];
            let pick = Selection {
                edges: &edges,
                ..Selection::default()
            };
            let motion = Motion::Translate(Vec3::new(0.0, 10.0, 0.0));
            let made = match sweep_selected(&body, &pick, &motion, &mut cx) {
                Ok(made) => made.into_body(),
                Err(e) => {
                    println!("  refused {e:?}");
                    continue;
                }
            };
            let bad = scx_testkit::bodies::check::violations(
                &made.edit(),
                scx_testkit::bodies::check::Tolerance::default(),
            );
            println!("  violations {:?}", bad.iter().take(2).collect::<Vec<_>>());
            let full = scx_check::check(&made, &mut cx, scx_check::Scope::Full).unwrap();
            println!(
                "  full {:?} undecided {}",
                full.list.iter().take(2).collect::<Vec<_>>(),
                full.undecided.len()
            );
            for f in made.faces().filter(|f| body.face(f.id()).is_none()) {
                let area = scx_mass::face_area(
                    f,
                    scx_mass::RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &stop,
                );
                println!("  new wall area {area:?} want {}", wall_area(d));
                for u in f.uses() {
                    println!("   use pcurve {:.300}", format!("{:?}", u.geom()));
                }
            }
        }
    }
}

/// 10 times the edge's length: Simpson on `sqrt(1 + (dz/dx)^2)`.
fn wall_area(d: f64) -> f64 {
    let (a, b) = (
        (100.0_f64 * 100.0 - d * d).sqrt(),
        (200.0_f64 * 200.0 - d * d).sqrt(),
    );
    let n = 4000;
    let h = (b - a) / f64::from(n);
    let speed = |x: f64| (1.0 + x * x / (x * x + d * d)).sqrt();
    let inner: f64 = (1..n)
        .map(|i| speed(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    10.0 * (speed(a) + inner + speed(b)) * h / 3.0
}
