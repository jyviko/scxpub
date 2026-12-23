// Written for solidcorex. Apache-2.0.
//! A hole's rim chamfered so far that the chamfer runs out through the bottom of the hole's
//! wall, on a body turned in space (row `PF7147`). The body is that of `toilet_rim_chamfer.rs`:
//! a block `[0, 50] x [0, 50] x [0, 10]`, its top edge at `x = 0` rounded r 10, a through hole
//! r 5 about the vertical axis at `(10, 25)`. A chamfer of 9.9 leaves a strip of the wall round
//! the top plane's side and none under the round.
//!
//! The chamfer's foot is drawn on the wall in pieces, one of which starts on the wall's seam.
//! A rounding of that start puts the piece's image in one period of the wall or the next, and
//! the piece's other end was met only with the wall's edges of its own period: the design was
//! built as drawn and refused once turned.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The volumes with the chamfers of 9.9, 9.99 and 9.999: the body without one,
/// 23154.281738, less the chamfer's wedge, integrated apart from the kernel. Each section
/// square to the rim is bounded by the wall's and the round's curves, the size
/// long from the rim, the chord between their ends, and the bottom; it sweeps
/// `|P'| - r . T'` a unit of area (`P` the rim, `T` its tangent), Gauss-Legendre round the
/// rim split where the wall's foot passes the bottom; round the plane's half, the revolved
/// triangle in closed form. 16 and 28 nodes agree to 1e-6; at 9.8 and 9.9 it is within 3e-5 of
/// the truths of `toilet_rim_chamfer.rs`.
const CHAMFERED: [(f64, f64); 3] = [
    (9.9, 20_801.185_517),
    (9.99, 20_754.626_499),
    (9.999, 20_749.957_630),
];

/// How near those a volume is held: the NURBS twins' is 2.8e-5 off, their nets' fit.
const NEAR: f64 = 1e-4;

/// The volume with the rim rounded 2.3: `TRUTH_ROUND_2_3` there, by the divergence theorem.
const ROUNDED: f64 = 23_062.731_629_476;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + interval.length() * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Which of the hole and the edge's round is made first.
#[derive(Clone, Copy, Debug)]
enum First {
    Hole,
    Round,
}

/// The body, its hole's seam `seam` degrees round from `x`, and the hole's top rim.
fn rimmed(first: First, seam: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let axes = |o: Point3, deg: f64| {
        let a = deg.to_radians();
        let x = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        Frame::new(o, Vec3::new(0.0, 0.0, 1.0), x).unwrap()
    };
    let made = block(
        &axes(Point3::ORIGIN, 0.0),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    );
    let tool = cylinder(
        &axes(Point3::new(10.0, 25.0, -1.0), seam),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let holed = |b: &Brep| {
        boolean(b, &tool, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let rounded = |b: &Brep| {
        let edges = edges(b, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
        assert_eq!(edges.len(), 1);
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(10.0)),
            section: Section::Circle,
        };
        blend_with(
            b,
            &[ask],
            &BlendOptions::default(),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .done
        .body
    };
    let b = made.unwrap().body;
    let b = match first {
        First::Hole => rounded(&holed(&b)),
        First::Round => holed(&rounded(&b)),
    };
    let rim = edges(&b, |q| {
        (fmath::hypot(q.x - 10.0, q.y - 25.0) - 5.0).abs() < 1e-7 && q.z > 1.0
    });
    (b, rim)
}

fn moved(body: &Brep, by: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    draft.transform(by, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// What does not depend on where the body stands or where the hole's seam lies: how many faces
/// lie off the hole's wall besides the blend's own, one for each edge of the rim asked (the
/// seam cuts the edge it ends on in two, and on a joint of the rim cuts none), and the wall's
/// area.
#[derive(Debug)]
struct Shape {
    others: usize,
    wall: f64,
}

/// `rim` blended to `size`: Full clean, one solid, at `truth` within `tol`.
fn blended(
    what: &str,
    (b, rim): (&Brep, &[EdgeId]),
    size: &Size,
    (truth, tol): (f64, f64),
    settings: &Settings,
) -> Shape {
    let section = if matches!(size, Size::Radius(_)) {
        Section::Circle
    } else {
        Section::Chord
    };
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: rim.to_vec(),
        size: size.clone(),
        section,
    };
    let made = blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body;
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.is_clean(), "{what}: {:?}", report.list);
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let mut scratch = Scratch::new();
    let mut budget = Budget::unlimited();
    let v = volume(&made, accuracy, &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    assert!((v - truth).abs() < tol, "{what}: {v} {truth}");
    let on_wall =
        |s: &Surface| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - 5.0).abs() < 1e-9);
    let (walls, others): (Vec<_>, Vec<_>) = made.faces().partition(|f| on_wall(f.surface()));
    let wall = walls
        .iter()
        .map(|f| {
            face_area(*f, accuracy, &mut scratch, &mut budget, &stop)
                .unwrap()
                .value
        })
        .sum();
    Shape {
        others: others.len() - rim.len(),
        wall,
    }
}

fn same(what: &str, got: &Shape, want: &Shape) {
    assert_eq!(got.others, want.others, "{what}: {got:?} {want:?}");
    assert!(
        (got.wall - want.wall).abs() < 1e-3,
        "{what}: {got:?} {want:?}"
    );
}

/// Turns about each axis, an oblique one, and the body moved to `x = 2000`.
fn places() -> Vec<(String, Affine)> {
    let turn = |x: f64, y: f64, z: f64, deg: f64| {
        let by = Affine::rotation(Point3::ORIGIN, Vec3::new(x, y, z), deg.to_radians()).unwrap();
        (format!("{deg} about {x} {y} {z}"), by)
    };
    vec![
        turn(1.0, 0.0, 0.0, 37.0),
        turn(1.0, 0.0, 0.0, 90.0),
        turn(0.0, 1.0, 0.0, 37.0),
        turn(0.0, 1.0, 0.0, 200.0),
        turn(0.0, 0.0, 1.0, 37.0),
        turn(0.0, 0.0, 1.0, 135.0),
        turn(1.0, 2.0, 3.0, 37.0),
        (
            "x 2000".to_owned(),
            Affine::translation(Vec3::new(2_000.0, 0.0, 0.0)),
        ),
    ]
}

fn sampled() -> Settings {
    Settings::new().with_proofs(Proofs::Sample)
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// 37 degrees about (1, 2, 3).
fn oblique() -> Affine {
    let axis = Vec3::new(1.0, 2.0, 3.0);
    Affine::rotation(Point3::ORIGIN, axis, 37_f64.to_radians()).unwrap()
}

fn at_every_place(first: First, size: &Size, truth: (f64, f64)) {
    let (b, rim) = rimmed(first, 0.0);
    let want = blended("as drawn", (&b, &rim), size, truth, &sampled());
    for (what, by) in places() {
        let got = blended(&what, (&moved(&b, &by), &rim), size, truth, &sampled());
        same(&what, &got, &want);
    }
}

#[test]
fn a_chamfer_through_its_walls_foot_turns_with_its_body_round_first() {
    let [(d, truth), ..] = CHAMFERED;
    at_every_place(First::Round, &chamfer(d), (truth, NEAR));
}

#[test]
fn a_chamfer_through_its_walls_foot_turns_with_its_body_hole_first() {
    let [(d, truth), ..] = CHAMFERED;
    at_every_place(First::Hole, &chamfer(d), (truth, NEAR));
}

/// The oblique turn under `Prove`, both orders.
#[test]
fn a_chamfer_through_its_walls_foot_is_proved_on_a_turned_body() {
    let [(d, truth), ..] = CHAMFERED;
    let settings = Settings::new().with_proofs(Proofs::Prove);
    for first in [First::Round, First::Hole] {
        let (b, rim) = rimmed(first, 0.0);
        let at = moved(&b, &oblique());
        let what = format!("{first:?}");
        blended(&what, (&at, &rim), &chamfer(d), (truth, NEAR), &settings);
    }
}

/// The hole's seam at every 30 degrees, in two tests of six, on the drawn body and on a turned
/// one: the wall may be one face or two where the seam cuts it, and nothing else changes.
#[test]
fn a_chamfer_through_its_walls_foot_does_not_see_the_walls_seam() {
    with_the_seam_at([0, 60, 120, 180, 240, 300]);
}

/// The other six.
#[test]
fn a_chamfer_through_its_walls_foot_does_not_see_the_walls_seam_between() {
    with_the_seam_at([30, 90, 150, 210, 270, 330]);
}

fn with_the_seam_at(seams: [i32; 6]) {
    let [(d, truth), ..] = CHAMFERED;
    let mut want: Option<Shape> = None;
    for seam in seams {
        let (b, rim) = rimmed(First::Round, f64::from(seam));
        for (place, at) in [("drawn", b.clone()), ("turned", moved(&b, &oblique()))] {
            let what = format!("seam at {seam}, {place}");
            let got = blended(&what, (&at, &rim), &chamfer(d), (truth, NEAR), &sampled());
            match &want {
                Some(want) => same(&what, &got, want),
                None => want = Some(got),
            }
        }
    }
}

/// The body with every face stored as its NURBS form, promotion disabled (row `PF7148`): the
/// same solid, so the same chamfer. At 9.99 the foot on the round comes to the joint with the
/// plane's almost at rest, a rounding short of it or past it, and the run's change of face was
/// not found there unless it lay past it.
#[test]
fn a_chamfer_through_its_walls_foot_is_built_on_nurbs_faces() {
    let settings = sampled().with_geometry_promotion_disabled(true);
    for first in [First::Hole, First::Round] {
        let (b, rim) = rimmed(first, 0.0);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (d, truth) in CHAMFERED.into_iter().take(2) {
            for (place, at) in [
                ("drawn", twin.clone()),
                ("turned", moved(&twin, &oblique())),
            ] {
                let what = format!("{first:?} {d} {place}");
                blended(&what, (&at, &rim), &chamfer(d), (truth, NEAR), &settings);
            }
        }
    }
}

/// The NURBS form under `Prove`, drawn and turned, both orders. (9.99 is built there too, at the
/// truth; turned, its check leaves two pairs of faces undecided and finds nothing.)
#[test]
fn a_chamfer_through_its_walls_foot_is_proved_on_nurbs_faces() {
    let [(d, truth), ..] = CHAMFERED;
    let settings = Settings::new()
        .with_proofs(Proofs::Prove)
        .with_geometry_promotion_disabled(true);
    for first in [First::Hole, First::Round] {
        let (b, rim) = rimmed(first, 0.0);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (place, at) in [
            ("drawn", twin.clone()),
            ("turned", moved(&twin, &oblique())),
        ] {
            let what = format!("{first:?} {d} {place}");
            blended(&what, (&at, &rim), &chamfer(d), (truth, NEAR), &settings);
        }
    }
}

/// A chamfer of 9.999, a hair short of the wall's height and of the rim's radius of curvature,
/// 10, where the round's foot comes to its joint with the plane's almost at rest: which side
/// of the joint each foot lies on was read from its direction alone, which a rounding turns,
/// and the cut was undecided. The one solid wherever it stands, on either form of its faces.
/// (A foot that slow is a finding of the check, as drawn too: row `PF5548`.)
#[test]
fn a_chamfer_a_hair_short_of_its_walls_height_turns_with_its_body() {
    let [.., (d, truth)] = CHAMFERED;
    for first in [First::Hole, First::Round] {
        let (b, rim) = rimmed(first, 0.0);
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let volume_at = |what: &str, b: &Brep, nurbs: bool| {
            let doc = Document::default();
            let settings = sampled().with_geometry_promotion_disabled(nurbs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = BlendAsk {
                edges: rim.clone(),
                size: chamfer(d),
                section: Section::Chord,
            };
            let made = blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|e| panic!("{first:?} {what}: {e:?}"))
                .done
                .body;
            let accuracy = RelAccuracy::new(1e-12).unwrap();
            let v = volume(
                &made,
                accuracy,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap()
            .value;
            assert!((v - truth).abs() < NEAR, "{first:?} {what}: {v} {truth}");
        };
        volume_at("as drawn", &b, false);
        for (what, by) in places() {
            volume_at(&what, &moved(&b, &by), false);
        }
        volume_at("twin", &twin, true);
        volume_at("twin, turned", &moved(&twin, &oblique()), true);
    }
}

/// The rim rounded 2.3, whose contact on the wall crosses the same seam.
#[test]
fn a_rim_round_turns_with_its_body() {
    at_every_place(First::Round, &Size::Radius(mm(2.3)), (ROUNDED, 1e-5));
}
