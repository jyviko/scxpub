// Written for solidcorex. Apache-2.0.
//! A hole's rim chamfered past a round's tangent line (row `PF6113`, D59), its chamfer split
//! at the rim's joints `x = 10` into pieces with their own nets, then offset and shelled. The
//! body: a block `[0, 50] x [0, 50] x [0, 10]`, its top edge at `x = 0` rounded r 10, a
//! through hole r 5 about the vertical axis at `(hx, 25)`, its top rim chamfered d (scx-blend's
//! `rim_tangent_chamfer` tests build it at its D59 volume).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_make::{block, cylinder};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn blend(body: &Brep, ask: BlendAsk) -> Brep {
    with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// The rim of the hole about `(hx, 25)` chamfered d.
fn chamfered(hx: f64, d: f64) -> Brep {
    let doc = Document::default();
    let b = block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top_edge = edges(&b, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    let rounded = blend(
        &b,
        BlendAsk {
            edges: top_edge,
            size: Size::Radius(mm(10.0)),
            section: Section::Circle,
        },
    );
    let hole = cylinder(
        &up(Point3::new(hx, 25.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let holed = with_cx(|cx| boolean(&rounded, &hole, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let rim = edges(&holed, |q| {
        (((q.x - hx) * (q.x - hx) + (q.y - 25.0) * (q.y - 25.0)).sqrt() - 5.0).abs() < 1e-7
            && q.z > 1.0
    });
    blend(
        &holed,
        BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        },
    )
}

/// Every face of `b` moved `d` along its normal.
fn grown(b: &Brep, d: f64) -> Result<Brep, OffsetError> {
    let asks: Vec<(FaceId, Length)> = b.faces().map(|f| (f.id(), mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|done| done.body)
}

/// Whether `e` says by name what the offset can't do, and is no fault of its own.
fn refused_by_name(e: &OffsetError) -> bool {
    e.kind() != ErrorKind::Defect
}

/// The chamfer split at both of its rim's joints (hx 13, d 8.1) is Full clean; offset either
/// way, and shelled inward 0.5 with no face open, it is refused by name (so too at hx 12, d 1, whose
/// pieces turn 0.03 degrees): never a body across the new edges that is not one, and never a defect
/// (row `PF1992`: the offset net's fit ran in on a place of the held net it can't follow until its
/// breaks were a few roundings apart).
#[test]
fn a_rim_chamfer_split_at_its_joints_is_refused_by_offset_by_name() {
    for (hx, d) in [(13.0, 8.1), (12.0, 1.0)] {
        let body = chamfered(hx, d);
        let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
        // row `PF8080`: at hx 12, d 1 the proof of the chamfer's cone against its two pieces on
        // the round is owed where they share a rib (scx-blend's `rim_tangent_chamfer`,
        // `owed_at_a_rib`, which also holds the body to its volume and to a clean Sample check)
        let owed = |u: &Undecided| {
            let Undecided::SsiRefused { a, b, cause } = u else {
                return false;
            };
            let kinds = [*a, *b].map(|f| match body.face(f).unwrap().surface() {
                Surface::Cone(_) => 1,
                Surface::Procedural(_) => 2,
                _ => 0,
            });
            let shares = body
                .face(*a)
                .unwrap()
                .uses()
                .any(|u| u.edge().fins().any(|fin| fin.face == *b));
            (hx, d) == (12.0, 1.0)
                && (kinds == [1, 2] || kinds == [2, 1])
                && shares
                && matches!(cause, SsiError::Unresolved { size, .. } if size.mm() <= 1e-5)
        };
        assert!(
            report.list.is_empty()
                && report.undecided.iter().all(owed)
                && report.class == Class::Solid,
            "hx {hx} d {d}: {report:?}"
        );
        for t in [0.1, -0.1] {
            let e = grown(&body, t).map(|_| ()).unwrap_err();
            assert!(refused_by_name(&e), "hx {hx} d {d} offset {t}: {e:?}");
        }
        let e = with_cx(|cx| shell(&body, &[], mm(-0.5), Join::Extend, cx))
            .map(|_| ())
            .unwrap_err();
        assert!(refused_by_name(&e), "hx {hx} d {d} shell: {e:?}");
    }
}
