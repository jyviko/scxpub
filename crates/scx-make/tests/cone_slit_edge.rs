// Written for solidcorex. Apache-2.0.
//! A cone cut by a plane beside its axis (a slit, a half with its kerf): the cut's edge is a
//! hyperbola far out on its branch, nearly straight. A ruled sheet from it and its reading
//! into a sketch both take the edge's NURBS form (PF7103: the form's middle control point came
//! from intersecting the two end tangents, nearly parallel there, so the sheet's rulings left
//! the edge at the wrong places, or the form was refused and neither was made).
//!
//! The frustum has radius `200 - z`, `z` from 0 to 100, and the cut is `y = d`: its edges are
//! `z = 200 - sqrt(x^2 + d^2)`, one on each side of the axis.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::{Curve, Line};
use scx_make::{Join, RuledSide, block, cone, ruled};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::check::{Tolerance, violations};

fn frame(o: Point3) -> Frame {
    Frame::new(o, Vec3::Z, Vec3::X).unwrap()
}

/// The half of the frustum on `y <= d`.
fn half(d: f64, cx: &mut Cx<'_>) -> Brep {
    let mm = Length::from_mm;
    let radii = [mm(200.0), mm(100.0)];
    let whole = cone(&frame(Point3::ORIGIN), radii, mm(100.0), cx)
        .unwrap()
        .body;
    let off = block(
        &frame(Point3::new(-300.0, d, -10.0)),
        [mm(600.0), mm(300.0), mm(120.0)],
        cx,
    )
    .unwrap()
    .body;
    boolean(&whole, &off, BooleanOp::Subtract, cx)
        .unwrap_or_else(|e| panic!("{d}: {e:?}"))
        .body
}

/// A sheet ruled from each cut edge to a line across from it starts on the edge at the edge's
/// own middle halfway along (the form of an arc `m - h..m + h` is at `m` halfway), and is
/// valid; and the edge is read in the cut's plane. The truth is the cone's equation: the edge's
/// middle parameter `m` is at `x = d sinh m`, `z = 200 - d cosh m`.
#[test]
fn a_cone_s_cut_edge_beside_its_axis_is_ruled_from_and_projected() {
    let mut wrong = Vec::new();
    for d in [20.0, 1.0, 0.1, 0.03, 0.01, 0.002] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = half(d, &mut cx);
        let mut seen = 0;
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let Curve::Hyperbola(_) = curve else { continue };
            seen += 1;
            let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));

            // the edge's middle parameter, from its ends' x = d sinh t
            let t = |p: Point3| scx_num::fmath::asinh(p.x / d);
            let (s, c) = scx_num::fmath::sinh_cosh(0.5 * (t(p) + t(q)));
            let middle = Point3::new(d * s, d, 200.0 - d * c);
            let (p1, q1) = (
                p + Vec3::new(0.0, 10.0, 0.0),
                q + Vec3::new(0.0, 10.0, 60.0),
            );
            let line = Line::new(p1, q1 - p1).unwrap();
            let sheet = ruled(
                &RuledSide::new(curve.clone(), *interval),
                &RuledSide::new(line.into(), Extent1d::new(0.0, 1.0).unwrap()),
                Join::Same,
                &mut cx,
            );
            match sheet {
                Err(e) => wrong.push(format!("{d} at x {:.0}: no sheet, {e:?}", p.x)),
                Ok(made) => {
                    let bad = violations(&made.body.edit(), Tolerance::default());
                    assert!(bad.is_empty(), "{d}: {bad:?}");
                    let face = made.body.faces().next().unwrap();
                    let scx_surface::Surface::Nurbs(n) = face.surface() else {
                        panic!("{d}: not a ruled net");
                    };
                    let uv = n.domain();
                    let half_way = Point2::new(0.5 * (uv.min().x + uv.max().x), uv.min().y);
                    let off = face.surface().point(half_way).distance(middle);
                    if off > 1e-10 {
                        wrong.push(format!("{d} at x {:.0}: sheet {off:.1e} off", p.x));
                    }
                }
            }

            let plane = Frame::new(Point3::new(0.0, d, 0.0), Vec3::Y, Vec3::X).unwrap();
            let flat = |p: Point3| {
                let w = p - plane.origin();
                Point2::new(w.dot(plane.x().as_vec()), w.dot(plane.y().as_vec()))
            };
            let zone = doc.resolution().zone().mm();
            if scx_planar::edge_segment(curve, *interval, &plane, [flat(p), flat(q)], zone)
                .is_none()
            {
                wrong.push(format!("{d} at x {:.0}: not projected", p.x));
            }
        }
        assert_eq!(seen, 2, "{d}");
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
