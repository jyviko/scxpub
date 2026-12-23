// Written for solidcorex. Apache-2.0.
//! Row `PF6586`: the stated contact of a round with the cone it was rolled in
//! (`Fact::TangentAlong`), and the cones it must not be proved against.
//!
//! The cone has radius 100 at z 0 and 50 at z 100, the flat y = 60 cuts it below its top (the
//! outline turns at z 80), and the outline is rounded 5.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, BooleanUnsupported, Fact, Incidences, Standing,
    boolean, boolean_given,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId, Operand};
use scx_mass::{RelAccuracy, volume};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};
use scx_testkit::bodies::made;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The cone from the height `lo` to `hi`, its radius `grown` over the module's, `slope` its
/// change with the height, its axis `aside` from z along x.
fn cone([lo, hi]: [f64; 2], grown: f64, slope: f64, aside: f64) -> Brep {
    let r = |z: f64| Length::from_mm(100.0 + grown + slope * z);
    let frame = Frame::new(Point3::new(aside, 0.0, lo), Vec3::Z, Vec3::X).unwrap();
    made::cone(
        &frame,
        [r(lo), r(hi)],
        Length::from_mm(hi - lo),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The cone with everything beyond y = 60 cut off (`Subtract`), or filled in (`Union`).
fn with_flat(how: BooleanOp, proofs: Proofs) -> Brep {
    let frame = Frame::new(Point3::new(-150.0, 60.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let beyond = made::block(
        &frame,
        [300.0, 90.0, 100.0].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let whole = cone([0.0, 100.0], 0.0, -0.5, 0.0);
    with_cx(proofs, |cx| boolean(&whole, &beyond, how, cx))
        .unwrap()
        .body
}

fn is_cone(b: &Brep, f: FaceId) -> bool {
    matches!(b.face(f).unwrap().surface(), Surface::Cone(_))
}

/// The edges of `b` between its cone and the plane y = 60.
fn outline(b: &Brep) -> Vec<EdgeId> {
    let flat = |f: FaceId| match b.face(f).unwrap().surface() {
        Surface::Plane(p) => {
            Vec3::from(p.frame().z()).y.abs() > 0.5 && (p.frame().origin().y - 60.0).abs() < 1e-9
        }
        _ => false,
    };
    b.edges()
        .filter(|e| e.fins().any(|f| flat(f.face)) && e.fins().any(|f| is_cone(b, f.face)))
        .map(scx_brep::Edge::id)
        .collect()
}

/// `whole` with its outline rounded `r`, the round's face and its rail on the cone.
fn rounded(whole: &Brep, r: f64, proofs: Proofs) -> (Brep, FaceId, EdgeId) {
    let ask = BlendAsk {
        edges: outline(whole),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let out = with_cx(proofs, |cx| blend(whole, &[ask], cx))
        .unwrap()
        .done
        .body;
    let round = out
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(_)))
        .unwrap();
    let rail = round
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().any(|f| is_cone(&out, f.face)))
        .unwrap()
        .id();
    let round = round.id();
    (out, round, rail)
}

/// The contact of `round` along `rail` with the cone of `on`, the round on operand 1.
fn contact(on: &Brep, round: FaceId, rail: EdgeId) -> Fact {
    let face = on.faces().find(|f| is_cone(on, f.id())).unwrap().id();
    Fact::TangentAlong {
        operand: Operand::from_raw(1),
        edge: rail,
        own: round,
        face,
        order: 1,
    }
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Every debt `b`'s edges and their uses record.
fn owed(b: &Brep) -> Vec<Owed> {
    b.edges()
        .flat_map(|e| {
            e.accuracy()
                .into_iter()
                .chain(e.uses().filter_map(scx_brep::Use::bound))
                .map(|r| r.basis)
                .filter_map(|x| x.owed().or_else(|| x.decided()).or_else(|| x.deferred()))
                .collect::<Vec<_>>()
        })
        .collect()
}

/// Stated against its own cone, also one whose frame stands elsewhere on the axis, and the
/// Boolean that is told so takes off what the round did. The net is no certified one, so the
/// contact is no proof: the result names it ([`Owed::TangentContact`]), whatever the proofs.
#[test]
fn a_round_touches_its_own_cone_along_the_rail_alone() {
    for proofs in Proofs::ALL {
        let whole = with_flat(BooleanOp::Subtract, proofs);
        let (tool, round, rail) = rounded(&whole, 5.0, proofs);
        let carried = cone([-10.0, 90.0], 0.0, -0.5, 0.0);
        assert!(
            contact(&carried, round, rail).stands_alone(&tool, &carried) == Standing::Estimated,
            "{proofs:?}: carried"
        );
        let fact = contact(&whole, round, rail);
        // it stands by the net's sampled distance, which is no proof
        assert_eq!(fact.stands_alone(&tool, &whole), Standing::Estimated);
        assert!(!fact.proved_alone(&tool, &whole), "{proofs:?}");
        let facts: Incidences = [fact].into_iter().collect();
        let off = with_cx(proofs, |cx| {
            boolean_given(&whole, &tool, BooleanOp::Subtract, &facts, cx)
        })
        .unwrap()
        .body;
        let (got, want) = (vol(&off), vol(&whole) - vol(&tool));
        assert!((got - want).abs() < 1e-3, "{proofs:?}: {got} for {want}");
        let debts = owed(&off);
        assert!(
            debts.contains(&Owed::TangentContact),
            "{proofs:?}: {debts:?}"
        );
    }
}

/// The round's rail parted in two by a slot across it, and the cone cut by a slot of its own
/// across the other part, whose edges on the cone cross that part of the rail. Told of both parts
/// the Boolean takes off what the round did; told of one alone it may refuse, but never loses the
/// crossings of the other.
#[test]
fn a_contact_stated_of_a_part_of_the_rail_loses_no_crossing_of_the_rest() {
    let slot = |x: f64| {
        let frame = Frame::new(Point3::new(x, 0.0, -10.0), Vec3::Z, Vec3::X).unwrap();
        let size = [4.0, 150.0, 120.0].map(Length::from_mm);
        made::block(&frame, size, &Document::default())
            .unwrap()
            .body
    };
    let cut = |a: &Brep, b: &Brep| {
        with_cx(Proofs::Sample, |cx| boolean(a, b, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let whole = with_flat(BooleanOp::Subtract, Proofs::Sample);
    let (tool, ..) = rounded(&whole, 5.0, Proofs::Sample);
    let (tool, whole) = (cut(&tool, &slot(-34.0)), cut(&whole, &slot(30.0)));
    // the slot's slab, which the parted tool leaves, and what the round takes off beside it
    let truth = {
        let left = cut(&whole, &slot(-34.0));
        let ask = BlendAsk {
            edges: outline(&left),
            size: Size::Radius(Length::from_mm(5.0)),
            section: Section::Circle,
        };
        let out = with_cx(Proofs::Sample, |cx| blend(&left, &[ask], cx)).unwrap();
        vol(&whole) - vol(&out.done.body)
    };
    let rails: Vec<(FaceId, EdgeId)> = tool
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .flat_map(|f| {
            f.uses()
                .map(scx_brep::Use::edge)
                .filter(|e| e.fins().any(|g| is_cone(&tool, g.face)))
                .map(move |e| (f.id(), e.id()))
        })
        .collect();
    assert_eq!(rails.len(), 2, "{rails:?}");
    // each piece names its own contact line, the one that starts far along the round too
    for &(f, e) in &rails {
        let stands = contact(&whole, f, e).stands_alone(&tool, &whole);
        assert_eq!(stands, Standing::Estimated, "{e:?}");
    }
    let told = |rails: &[(FaceId, EdgeId)]| {
        let facts: Incidences = rails.iter().map(|&(f, e)| contact(&whole, f, e)).collect();
        with_cx(Proofs::Sample, |cx| {
            boolean_given(&whole, &tool, BooleanOp::Subtract, &facts, cx)
        })
        .map(|d| vol(&d.body))
    };
    let all = told(&rails).unwrap();
    assert!((all - truth).abs() < 1e-2, "all: {all} for {truth}");
    for one in &rails {
        match told(&[*one]) {
            Ok(v) => assert!((v - truth).abs() < 1e-2, "{one:?}: {v} for {truth}"),
            Err(e) => assert!(
                matches!(e, BooleanError::Unsupported(_) | BooleanError::Refused(_)),
                "{one:?}: {e:?}"
            ),
        }
    }
}

/// A hundredth of a millimetre wider, narrower or aside, or a little steeper, the round crosses
/// or leaves the cone: not proved, and a Boolean told of it refuses.
#[test]
fn a_round_is_not_proved_against_another_cone() {
    let whole = with_flat(BooleanOp::Subtract, Proofs::Sample);
    let (tool, round, rail) = rounded(&whole, 5.0, Proofs::Sample);
    for (what, other) in [
        ("wider", cone([0.0, 100.0], 0.01, -0.5, 0.0)),
        ("narrower", cone([0.0, 100.0], -0.01, -0.5, 0.0)),
        ("steeper", cone([0.0, 100.0], 0.0, -0.500_1, 0.0)),
        ("aside", cone([0.0, 100.0], 0.0, -0.5, 0.01)),
    ] {
        let fact = contact(&other, round, rail);
        assert_eq!(
            fact.stands_alone(&tool, &other),
            Standing::NoProof,
            "{what}"
        );
        let facts: Incidences = [fact].into_iter().collect();
        let told = with_cx(Proofs::Sample, |cx| {
            boolean_given(&other, &tool, BooleanOp::Subtract, &facts, cx)
        });
        assert!(
            matches!(
                told,
                Err(BooleanError::Refused(BooleanRefusal::FalseFact { .. })
                    | BooleanError::Unsupported(BooleanUnsupported::TangentFact { .. }))
            ),
            "{what}: {:?}",
            told.err()
        );
    }
}

/// A ball outside the cone, in the corner of a wall set on it: its round touches the cone from
/// the other side, where it may cross it elsewhere. The proof is for a ball inside. Rounded 3: 5
/// does not fit at the wall's top.
#[test]
fn a_ball_outside_the_cone_is_not_proved() {
    let whole = with_flat(BooleanOp::Union, Proofs::Sample);
    let (tool, round, rail) = rounded(&whole, 3.0, Proofs::Sample);
    let stands = contact(&whole, round, rail).stands_alone(&tool, &whole);
    assert_eq!(stands, Standing::NoProof);
}

/// The same round rolled on the cone's NURBS image, which the blend reads as standing for the
/// cone: the ball is tangent to the image and its rail is in the image's parameters, so the
/// contact is not proved against the cone, and a Boolean told of it refuses. The support's own
/// cone is [`a_round_touches_its_own_cone_along_the_rail_alone`].
#[test]
fn a_cone_the_support_only_stands_for_is_not_proved() {
    let whole = with_flat(BooleanOp::Subtract, Proofs::Sample);
    let wall = whole.faces().find(|f| is_cone(&whole, f.id())).unwrap();
    let edges = outline(&whole);
    let image = {
        let net = wall.surface().to_nurbs(&wall.uv_box().unwrap()).unwrap();
        let mut draft = whole.clone().into_draft();
        draft.face_mut(wall.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
        draft
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    };
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(5.0)),
        section: Section::Circle,
    };
    let tool = with_cx(Proofs::Sample, |cx| blend(&image, &[ask], cx))
        .unwrap()
        .done
        .body;
    let on_image = |f: FaceId| matches!(tool.face(f).unwrap().surface(), Surface::Nurbs(_));
    let (round, stand_ins) = tool
        .faces()
        .find_map(|f| {
            let Surface::Procedural(p) = f.surface() else {
                return None;
            };
            let Definition::Blend(b) = p.definition() else {
                return None;
            };
            let cones = b.base().blend().supports().iter().filter(|s| {
                matches!(s.surface(), Surface::Nurbs(_))
                    && matches!(s.analytic(), Some(Surface::Cone(_)))
            });
            Some((f, cones.count()))
        })
        .unwrap();
    assert_eq!(
        stand_ins, 1,
        "the support is the image, standing for the cone"
    );
    let rail = round
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| e.fins().any(|f| on_image(f.face)))
        .unwrap()
        .id();
    let fact = contact(&whole, round.id(), rail);
    assert_eq!(fact.stands_alone(&tool, &whole), Standing::NoProof);
    let facts: Incidences = [fact].into_iter().collect();
    let told = with_cx(Proofs::Sample, |cx| {
        boolean_given(&whole, &tool, BooleanOp::Subtract, &facts, cx)
    });
    assert!(
        matches!(
            told,
            Err(BooleanError::Refused(BooleanRefusal::FalseFact { .. })
                | BooleanError::Unsupported(BooleanUnsupported::TangentFact { .. }))
        ),
        "{:?}",
        told.err()
    );
}
