// Written for solidcorex. Apache-2.0.
//! Row `PF6449` (Brett's case-lab case `box_sphere_cap`, the ball off centre): the arcs where a
//! ball cuts a cube's faces, chamfered. Beside a sharp cube edge two chamfers meet whose faces
//! stand at unequal distances from the ball's centre, so they reach the edge at unequal
//! heights: the shallower one ends on the deeper, and the deeper runs on to the shallower one's
//! cube face, which cuts its cone in a branch of a hyperbola.
//!
//! Truth: the cube `[-10, 10]^3` and the ball of radius 15 about `c`, in common, less the
//! chamfers (each foot the setback `s` along its face, Brett D59). About the axis through `c`
//! square to a cube face at distance `d < 15`, with `h` the height along it and `r` the distance
//! from it, the chamfer is the segment from `(sqrt(15^2 - d^2) - s, d)` to the ball's point
//! `s` of arc further from the pole, and it takes what lies beyond the segment, over heights
//! from the ball's foot to `d`. One chamfer's part is the integral of `r` times the angle the
//! other cube faces leave at `r` (a closed form of `r` alone); two of neighbouring faces share,
//! at each end of their cube edge, the integral over both heights of `sqrt(15^2 - h^2 - k^2) -
//! sqrt(max(L(h)^2 - k^2, M(k)^2 - h^2))` where that is positive, `L` and `M` the segments'
//! `r`. By adaptive Gauss-Kronrod quadrature to about 1e-8. With the feet at the chord `s` in
//! place of the arc the same integrals give the pin's volumes (5466.548223 at the first).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The cube and the ball about `c` in common.
fn cube_and_ball(c: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let corner = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let cube = block(&corner, [mm(20.0); 3], cx).unwrap().body;
    let [x, y, z] = c;
    let centre = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&centre, mm(15.0), cx).unwrap().body;
    boolean(&cube, &ball, BooleanOp::Intersect, cx)
        .unwrap()
        .body
}

/// The edges between a cube face and the ball.
fn arcs(body: &Brep) -> Vec<EdgeId> {
    let flat = |f| matches!(body.face(f).unwrap().surface(), Surface::Plane(_));
    body.edges()
        .filter(|e| {
            let on: Vec<bool> = e.fins().map(|f| flat(f.face)).collect();
            matches!(on.as_slice(), [a, b] if a != b)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The chamfer builds, is Full-clean, and has the true volume to 1e-6 mm3.
fn chamfered(c: [f64; 3], s: f64, truth: f64) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let body = cube_and_ball(c, cx);
    let ask = BlendAsk {
        edges: arcs(&body),
        size: Size::Chamfer(Chamfer::Equal(mm(s))),
        section: Section::Chord,
    };
    let out = blend_with(&body, &[ask], &BlendOptions::default(), cx)
        .unwrap_or_else(|e| panic!("{c:?} chamfered {s}: {e}"))
        .done
        .body;
    let found = scx_check::check(&out, cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{c:?} chamfered {s}: {found:?}"
    );
    let v = volume(
        &out,
        RelAccuracy::new(1e-11).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        (v - truth).abs() <= 1e-6,
        "{c:?} chamfered {s}: {v:.9}, truth {truth:.9}"
    );
}

/// Two cube faces and the top and bottom cut: four chamfers, unequal at every meeting.
#[test]
fn chamfers_of_unequal_height_meet_at_a_sharp_edge() {
    chamfered([6.0, 6.0, 0.0], 1.0, 5_466.555_865_920);
    chamfered([6.0, 6.0, 0.0], 0.5, 5_496.945_193_243);
    chamfered([6.0, 6.0, 0.0], 0.1, 5_506.669_241_473);
    chamfered([5.0, 6.0, 0.0], 1.0, 5_806.566_300_658);
    chamfered([7.0, 7.0, 0.0], 1.0, 4_794.308_112_393);
}

/// Meetings of equal and of unequal height on one body, some cube edges between two arcs of
/// their own.
#[test]
fn chamfers_of_equal_and_unequal_height_on_one_body() {
    chamfered([2.0, 0.0, 0.0], 0.5, 7_761.135_221_838);
    chamfered([2.0, 0.0, 0.0], 0.25, 7_774.238_845_178);
    chamfered([2.0, 3.0, 0.0], 0.25, 7_479.507_661_546);
    chamfered([4.0, 4.0, 0.0], 0.25, 6_838.546_253_752);
}
