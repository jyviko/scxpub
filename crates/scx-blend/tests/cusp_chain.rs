// Written for solidcorex. Apache-2.0.
//! The pin's `chamfer_chain_ending_at_single_branch_tangent_cusp_builds_both_hands`
//! (b0c98072c6, which also brought the planar anchor kept within tolerance, row `NG9`): a
//! 20 mm cube's top right edge chamfered 6, a vertical edge at the front or the back rounded
//! 1.5, the bevel's lower edge rounded 1, then the tangent chain through the bevel's top
//! corner chamfered 0.4. The chain runs onto a degenerate tangent cusp between the two
//! rounds, at its start or its end. The pin builds both hands.
//!
//! Refused by name since a chamfer holds its distances all along (row PF1992): the trace stops
//! one step short of the cusp and no rail reaches the end face. The body built before took
//! 0.620563 off where the held chamfer takes 0.714460. To be built by a later slice.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, GeomError, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

/// What the chain's chamfer removes: each foot 0.4 along its own side in the plane square to the
/// edge (D59), integrated apart from both kernels over the sections of the three edges.
const REMOVED: f64 = 0.714_460;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

fn run(body: &Brep, edges: Vec<EdgeId>, size: Size) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    blend(body, &asks, &mut cx).map(|d| d.done.body)
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(what: &str, b: &Brep) {
    let doc = Document::default();
    let class = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid, "{what}");
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused).unwrap();
}

/// The unit tangent of `e` at its end `end` (0 start, 1 end), along the edge (central
/// difference).
fn end_tangent(b: &Brep, e: EdgeId, end: usize) -> Vec3 {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        return Vec3::new(0.0, 0.0, 0.0);
    };
    let h = 1e-6 * (interval.max() - interval.min());
    let t = if end == 0 {
        interval.min() + h
    } else {
        interval.max() - h
    };
    (curve.point(t + h) - curve.point(t - h))
        .normalized()
        .unwrap()
        .as_vec()
}

/// `pick` and the edges that run on from it tangent within `degrees` at shared vertices.
fn tangent_chain(b: &Brep, pick: EdgeId, degrees: f64) -> Vec<EdgeId> {
    let cos = fmath::sin_cos(degrees.to_radians()).1;
    let mut chain = vec![pick];
    let mut i = 0;
    while i < chain.len() {
        let e = chain[i];
        let ends = b.edge(e).unwrap().ends();
        for (k, v) in ends.into_iter().enumerate() {
            let out = end_tangent(b, e, k) * if k == 1 { 1.0 } else { -1.0 };
            for n in b.edges() {
                if chain.contains(&n.id()) {
                    continue;
                }
                for (m, w) in n.ends().into_iter().enumerate() {
                    if w != v {
                        continue;
                    }
                    let on = end_tangent(b, n.id(), m) * if m == 0 { 1.0 } else { -1.0 };
                    if out.dot(on) > cos {
                        chain.push(n.id());
                    }
                }
            }
        }
        i += 1;
    }
    chain
}

#[test]
fn chamfer_chain_ending_at_single_branch_tangent_cusp_is_refused_both_hands() {
    for (y_face, label) in [(0.0, "front"), (20.0, "back")] {
        let doc = Document::default();
        let cube = block(
            &Frame::WORLD,
            [mm(20.0), mm(20.0), mm(20.0)],
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let b = run(
            &cube,
            vec![edge_at(&cube, [20.0, 10.0, 20.0])],
            chamfer(6.0),
        )
        .unwrap();
        let b = run(
            &b,
            vec![edge_at(&b, [20.0, y_face, 7.0])],
            Size::Radius(mm(1.5)),
        )
        .unwrap_or_else(|e| panic!("{label} vertical: {e:?}"));
        let b = run(
            &b,
            vec![edge_at(&b, [20.0, 10.0, 14.0])],
            Size::Radius(mm(1.0)),
        )
        .unwrap_or_else(|e| panic!("{label} bevel wall: {e:?}"));
        let before = vol(&b);
        let chain = tangent_chain(&b, edge_at(&b, [16.25, y_face, 17.75]), 2.0);
        assert_eq!(chain.len(), 3, "{label}: {chain:?}");
        match run(&b, chain, chamfer(0.4)) {
            // no size is named: none is known to build
            Err(InsertError::Geom {
                cause: GeomError::RunOut { .. },
                ..
            }) => {}
            Err(e) => panic!("{label}: refused otherwise: {e:?}"),
            Ok(got) => {
                sound(label, &got);
                let removed = before - vol(&got);
                panic!("{label} builds and removes {removed}, the truth {REMOVED}: assert that");
            }
        }
    }
}
