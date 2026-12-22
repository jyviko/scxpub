// Written for solidcorex. Apache-2.0.
//! A NURBS face that is a quadric stands for it (the pin's `BlendQuadric::from_surface`, read
//! by `fillet_exact/class.rs` and `blend_corner/setback.rs` `quadric_face`): the exact
//! round's class reads the quadric the plan proved, so a round beside a NURBS cylinder is
//! the exact round the analytic cylinder gets, within the recognised deviation.
//!
//! The part: a wall along `y = 0` running on into a quarter cylinder of radius 5 about
//! `(10, 5)`, closed by two lines, 4 high; its cylinder replaced by its exact NURBS image.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const H: f64 = 4.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The wall and quarter cylinder, `H` high.
fn line_and_arc() -> Brep {
    let doc = Document::default();
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(H)), &doc)
        .unwrap()
        .body
}

/// The same part with its cylinder the NURBS image over the face's box.
fn with_nurbs_wall(body: &Brep) -> Brep {
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let image = wall.surface().to_nurbs(&wall.uv_box().unwrap()).unwrap();
    let id: FaceId = wall.id();
    let mut draft = body.clone().into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn run(body: &Brep, edge: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx)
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

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// The made round faces' surfaces.
fn rounds(got: &Blended) -> Vec<Surface> {
    let out = &got.done.body;
    got.made
        .iter()
        .map(|m| out.face(m.face()).unwrap().surface().clone())
        .collect()
}

/// Rounded on the NURBS wall and on the analytic one, the edge at `q` gives the same exact
/// round (`same` compares the two), the same volume within the recognised deviation over
/// the round's area, and a sound solid.
fn rounds_as_the_analytic(q: Point3, r: f64, same: impl Fn(&Surface, &Surface)) {
    let analytic = line_and_arc();
    let nurbs = with_nurbs_wall(&analytic);
    let a = run(&analytic, edge_at(&analytic, q), r).unwrap();
    let n = run(&nurbs, edge_at(&nurbs, q), r).unwrap();
    sound(&n.done.body);
    let (ra, rn) = (rounds(&a), rounds(&n));
    assert_eq!(ra.len(), 1);
    assert_eq!(rn.len(), 1);
    same(&ra[0], &rn[0]);
    let (va, vn) = (vol(&a.done.body), vol(&n.done.body));
    // the deviation is within the approximation tolerance, over a round of area under 20
    let tol = a.done.body.resolution().approx().mm();
    assert!((va - vn).abs() <= 20.0 * tol, "{va} {vn}");
}

/// The upright edge where the NURBS quarter cylinder meets the back plane at right angles: a
/// line-class round, the exact cylinder of radius `r`, as on the analytic wall (it was the
/// trace's net before).
#[test]
fn an_upright_round_beside_a_nurbs_cylinder_is_the_exact_cylinder() {
    for r in [0.5, 1.0] {
        rounds_as_the_analytic(Point3::new(15.0, 5.0, H / 2.0), r, |a, n| {
            let (Surface::Cylinder(a), Surface::Cylinder(n)) = (a, n) else {
                panic!("not two cylinders: {a:?} {n:?}")
            };
            assert!((a.radius().mm() - n.radius().mm()).abs() < 1e-9);
            let (oa, on) = (a.frame().origin(), n.frame().origin());
            let za = a.frame().z().as_vec();
            let d = on - oa;
            assert!((d - za * d.dot(za)).length() < 1e-6, "{oa:?} {on:?}");
            assert!(za.cross(n.frame().z().as_vec()).length() < 1e-9);
        });
    }
}

/// The top's arc edge, where the NURBS quarter cylinder meets the top plane: a circle-class
/// round, the exact torus about the cylinder's axis, as on the analytic wall. The round
/// removes `(1 - pi/4) r^2` turned about the axis, the same on both.
#[test]
fn a_top_round_beside_a_nurbs_cylinder_is_the_exact_torus() {
    let c = Point3::new(10.0 + 5.0 * FRAC_1_SQRT_2, 5.0 - 5.0 * FRAC_1_SQRT_2, H);
    rounds_as_the_analytic(c, 1.0, |a, n| {
        let (Surface::Torus(a), Surface::Torus(n)) = (a, n) else {
            panic!("not two tori: {a:?} {n:?}")
        };
        assert!((a.major().mm() - n.major().mm()).abs() < 1e-6);
        assert!((a.minor().mm() - n.minor().mm()).abs() < 1e-9);
        assert!((a.frame().origin() - n.frame().origin()).length() < 1e-6);
    });
}

/// Row `PF6347`: the top's arc edge rounded with a conic section (rho 0.5) beside the NURBS
/// quarter cylinder: no exact class, so the face is the trace's net, its blend's wall
/// support standing for the cylinder the plan proved ([`Support::standing_for`]). The body's
/// record keeps that cylinder (format version 25): read back, every blend face's supports
/// are the ones built, the cylinder included, and so their exact class ([`Blend::exact`]);
/// the body is the body built, Full clean, written again to the same bytes. Before, the
/// support read back as its NURBS surface alone.
///
/// [`Support::standing_for`]: scx_surface::blend::Support::standing_for
/// [`Blend::exact`]: scx_surface::blend::Blend::exact
#[test]
fn a_conic_round_beside_a_nurbs_cylinder_reads_back_standing_for_it() {
    let nurbs = with_nurbs_wall(&line_and_arc());
    let c = Point3::new(10.0 + 5.0 * FRAC_1_SQRT_2, 5.0 - 5.0 * FRAC_1_SQRT_2, H);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(&nurbs, c)],
        size: Size::Radius(mm(1.0)),
        section: Section::Conic(scx_surface::blend::Rho::new(0.5).unwrap()),
    };
    let made = blend(&nurbs, &[ask], &mut cx).unwrap().done.body;
    let nets = |b: &Brep| -> Vec<scx_surface::blend::BlendNet> {
        b.faces()
            .filter_map(|f| match f.surface() {
                Surface::Procedural(p) => match p.definition() {
                    scx_surface::Definition::Blend(b) => Some(b.base().clone()),
                    _ => None,
                },
                _ => None,
            })
            .collect()
    };
    let built = nets(&made);
    let standing: Vec<_> = built
        .iter()
        .flat_map(|n| n.blend().supports().iter().filter_map(|s| s.analytic()))
        .collect();
    assert!(
        !standing.is_empty() && standing.iter().all(|a| matches!(a, Surface::Cylinder(_))),
        "no support stands for the cylinder: {standing:?}"
    );
    let bytes = scx_record::encode(&made).unwrap();
    let back = scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap();
    assert_eq!(scx_record::encode(&back).unwrap(), bytes);
    let read = nets(&back);
    assert_eq!(built.len(), read.len());
    for (n, r) in built.iter().zip(&read) {
        assert_eq!(n.blend().supports(), r.blend().supports());
        for (s, t) in n.blend().supports().iter().zip(r.blend().supports()) {
            assert_eq!(s.stand_in(), t.stand_in());
        }
        assert_eq!(n.blend().exact(), r.blend().exact());
    }
    assert_eq!(made.faces().count(), back.faces().count());
    assert_eq!(made.edges().count(), back.edges().count());
    assert_eq!(made.vertices().count(), back.vertices().count());
    let (v, w) = (vol(&made), vol(&back));
    assert!((v - w).abs() <= 1e-9 * v, "{v} -> {w}");
    let report = scx_check::check(&back, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.is_clean(), "{report:?}");

    // row PF6347: the body with the cylinder its wall stands for made a tenth wider, nothing
    // else touched, is refused, not read with the claim as written
    let record = |s: &Surface| {
        let mut w = scx_record::Writer::new();
        scx_record::Record::put(s, &mut w).unwrap();
        w.finish()
    };
    let Some(Surface::Cylinder(k)) = standing.first() else {
        panic!("no cylinder")
    };
    let wider = scx_surface::Cylinder::new(*k.frame(), mm(k.radius().mm() + 0.1), k.sense());
    let (own, wider) = (
        record(&Surface::Cylinder(*k)),
        record(&Surface::Cylinder(wider.unwrap())),
    );
    let mut edited = bytes;
    let at = edited.windows(own.len()).position(|w| w == own).unwrap();
    edited[at..at + own.len()].copy_from_slice(&wider);
    let e = scx_record::decode(&edited, &doc, scx_record::Limits::default()).unwrap_err();
    assert!(
        matches!(e.cause, scx_record::ReadCause::StandIn(_)),
        "{e:?}"
    );
}
