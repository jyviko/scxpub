// Written for solidcorex. Apache-2.0.
//! PF8269. The arc where a round ends on a wall, blended by more than reaches the corner of the
//! round's two faces: the rail on the wall meets each face's line twice, as far either side of
//! the vertex, and ends on the edge, not on its line past it.
#![allow(clippy::unwrap_used)]
use core::f64::consts::PI;
use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edge between the two points.
fn edge(b: &Brep, ends: [Point3; 2]) -> EdgeId {
    let near = |p: Point3, q: Point3| (p - q).length() < 1e-6;
    b.edges()
        .find(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            (near(p, ends[0]) && near(q, ends[1])) || (near(p, ends[1]) && near(q, ends[0]))
        })
        .unwrap()
        .id()
}

fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(
        c.is_clean() && c.class == scx_check::Class::Solid,
        "{:?}",
        c.list
    );
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A block with a corner cut out, the bottom edge of the cut's wall rounded at 1 and the arc
/// where the round ends chamfered by `d`. The chamfer adds a quarter turn of the ring between
/// the radii 1 and 1 + t, t growing from 0 to d: pi/4 (d^2 + d^3/3), whatever was done to the
/// wall's far edge. Past d = sqrt 2 - 1 the ring passes the corner of the wall and the bottom.
#[test]
fn a_wide_chamfer_on_the_end_of_a_round_ends_on_the_edges() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for far in [0., 0.05, 0.4, 1.] {
            for d in [0.3, 0.41, 0.42, 0.5, 0.66] {
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (stop, mut scratch) = (Stop::new(), Scratch::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let block = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
                    .unwrap()
                    .body;
                let at = Frame::new(Point3::new(12., 12., -2.), Vec3::Z, Vec3::X).unwrap();
                let tool = scx_make::block(&at, [mm(25.); 3], cx).unwrap().body;
                let mut b = boolean(&block, &tool, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body;
                let put = |b: &Brep, ends, size, section, cx: &mut Cx<'_>| {
                    let ask = BlendAsk {
                        edges: vec![edge(b, ends)],
                        size,
                        section,
                    };
                    blend(b, &[ask], cx).unwrap().done.body
                };
                let point = Point3::new;
                let chamfer = |d| Size::Chamfer(Chamfer::Equal(mm(d)));
                if far > 0. {
                    let ends = [point(20., 12., 0.), point(20., 12., 20.)];
                    b = put(&b, ends, chamfer(far), Section::Chord, cx);
                }
                let ends = [point(12., 12., 0.), point(20. - far, 12., 0.)];
                let b = put(&b, ends, Size::Radius(mm(1.)), Section::Circle, cx);
                let before = volume(&b, cx);
                let ends = [point(12., 11., 0.), point(12., 12., 1.)];
                let out = put(&b, ends, chamfer(d), Section::Chord, cx);
                let added = volume(&out, cx) - before;
                let truth = 0.25 * PI * (d * d + d * d * d / 3.);
                assert!(
                    (added - truth).abs() < 1e-6,
                    "{proofs:?} far {far} d {d}: {added} for {truth}"
                );
                assert_eq!(out.faces().len(), b.faces().len() + 1);
            }
        }
    }
}
