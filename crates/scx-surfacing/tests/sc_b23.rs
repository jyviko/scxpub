// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel law-extension tests off offset sheets (`surface_extend.rs`) and its
//! hexagonal rim fill (`fill_general_tests.rs`) (PF3018, batch B23), restated on
//! [`law_extend`] over [`offset_sheets`] and on [`patch_edges`]. The law extensions' areas are
//! closed forms or the integral of the strip's own formulas; the fill is held to its points and
//! to the volumes it seals. (The law extension at 0 and 30 degrees off the square, and off the
//! cylinder strip, are `law.rs`'s `a_law_extension_off_a_plane` and
//! `a_law_extension_off_a_cylinder`.)
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use scx_boolean::{BooleanOp, Tool, boolean, trim_by};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_local::{Continuation, Measure, extend_sheet};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::{Plane, Surface};
use scx_surfacing::fill::{Continuity, PatchSpec, patch_edges};
use scx_surfacing::law::law_extend;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn doc() -> Document {
    Document::default()
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge whose curve's middle is nearest `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            Some((curve.point(interval.mid()).distance(q), e.id()))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The box of the vertices, `[x0, y0, z0, x1, y1, z1]`.
fn vbox(b: &Brep) -> [f64; 6] {
    let mut o = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for v in b.vertices() {
        let q = v.point();
        for (i, c) in [q.x, q.y, q.z].into_iter().enumerate() {
            o[i] = o[i].min(c);
            o[i + 3] = o[i + 3].max(c);
        }
    }
    o
}

/// The sheet's one face offset by `d` (`offset_sheets`, SolidCraft's `offset_surface`).
fn offset(b: &Brep, d: f64) -> Brep {
    let f = b.faces().next().unwrap().id();
    with_cx(|cx| scx_offset::offset_sheets(b, &[(f, mm(d))], 1e-3, cx))
        .unwrap()
        .done
        .body
}

fn law(b: &Brep, e: EdgeId, deg: f64, d: f64) -> Brep {
    with_cx(|cx| law_extend(b, &[e], deg.to_radians(), d, cx))
        .unwrap_or_else(|err| panic!("{deg}: {err}"))
        .body
}

/// SolidCraft's `a_law_extension_of_an_offset_sheets_arc`
/// (`crates/kernel-solidcore/src/surface_extend.rs`): the square 0..10 cut to the quarter disc
/// of radius 8 (16 pi) and offset 2. The law extension off the arc, 2 long: at 0 degrees the
/// quarter ring from radius 8 to 10, the quarter disc of radius 10 in all (25 pi), flat, two
/// faces; at 30 degrees a quarter of the cone frustum from radius 8 to 8 + 2 cos 30, slant 2,
/// pi/2 (16 + 2 cos 30) more, rising 2 sin 30 = 1.
#[test]
fn a_law_extension_of_an_offset_sheets_arc() {
    let quarter = Region::new(
        vec![
            Segment::line(p2(0.0, 0.0), p2(8.0, 0.0)),
            Segment::arc(p2(0.0, 0.0), p2(8.0, 0.0), p2(0.0, 8.0), Sense::Forward),
            Segment::line(p2(0.0, 8.0), p2(0.0, 0.0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let disc = with_cx(|cx| scx_make::sheet(&[quarter], &Frame::WORLD, cx))
        .unwrap()
        .body;
    assert!(rel(area_of(&disc), 16.0 * PI) < 1e-12);
    let off = offset(&disc, 2.0);
    let bb = vbox(&off);
    assert!(
        (bb[5].abs() - 2.0).abs() < 1e-9 && (bb[3] - 8.0).abs() < 1e-9,
        "{bb:?}"
    );
    let z = bb[5];
    let c = fmath::cos(FRAC_PI_4);
    let rim = edge_at(&off, p(8.0 * c, 8.0 * c, z));
    let flat = law(&off, rim, 0.0, 2.0);
    assert!(rel(area_of(&flat), 25.0 * PI) < 1e-9, "{}", area_of(&flat));
    let bb = vbox(&flat);
    assert!(
        (bb[3] - 10.0).abs() < 1e-9 && (bb[4] - 10.0).abs() < 1e-9 && (bb[5] - bb[2]).abs() < 1e-9,
        "{bb:?}"
    );
    assert_eq!(flat.faces().count(), 2);
    let tilted = law(&off, rim, 30.0, 2.0);
    let c30 = fmath::cos(30f64.to_radians());
    let want = 16.0 * PI + FRAC_PI_2 * (16.0 + 2.0 * c30);
    assert!(
        rel(area_of(&tilted), want) < 1e-9,
        "{} vs {want}",
        area_of(&tilted)
    );
    let bb = vbox(&tilted);
    assert!(
        (bb[3] - (8.0 + 2.0 * c30)).abs() < 1e-9 && (bb[5] - bb[2] - 1.0).abs() < 1e-9,
        "{bb:?}"
    );
}

/// SolidCraft's `cylinder_strip(pi/2)`: the quarter cylinder of radius 10 about z, from the x
/// axis to the y axis, heights 0..20.
fn quarter_cylinder() -> Brep {
    let arc = Segment::arc(p2(0.0, 0.0), p2(10.0, 0.0), p2(0.0, 10.0), Sense::Forward);
    let profile = Polycurve::new(vec![arc], doc().resolution()).unwrap();
    with_cx(|cx| {
        scx_make::extrude_sheet(
            &profile,
            &Frame::WORLD,
            scx_make::Span::new(mm(0.0), mm(20.0)),
            cx,
        )
    })
    .unwrap()
    .body
}

/// The quarter cylinder cut by the plane z = 15 - y/2 and offset 2 outward: the cylinder of
/// radius 12 under the edge C(phi) = (12 cos phi, 12 sin phi, 15 - 5 sin phi), area
/// int 12 (15 - 5 sin phi) dphi = 90 pi - 60.
fn trimmed_offset() -> Brep {
    let c = quarter_cylinder();
    let cut = Surface::Plane(Plane::new(
        Frame::new(
            p(0.0, 0.0, 15.0),
            Vec3::new(0.0, 0.5, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let trimmed = with_cx(|cx| trim_by(&c, Tool::Surface(&cut), &[p(7.0, 7.0, 1.0)], cx))
        .unwrap()
        .body;
    // Outward: radius 12.
    let off = [2.0, -2.0]
        .into_iter()
        .map(|d| offset(&trimmed, d))
        .find(|b| {
            b.vertices()
                .all(|v| (fmath::hypot(v.point().x, v.point().y) - 12.0).abs() < 1e-9)
        })
        .unwrap();
    let base = 90.0 * PI - 60.0;
    assert!(
        rel(area_of(&off), base) < 1e-9,
        "{} vs {base}",
        area_of(&off)
    );
    off
}

/// The trimmed edge of [`trimmed_offset`] at `phi`.
fn on_trimmed_edge(phi: f64) -> Point3 {
    p(
        12.0 * fmath::cos(phi),
        12.0 * fmath::sin(phi),
        15.0 - 5.0 * fmath::sin(phi),
    )
}

/// SolidCraft's `a_law_extension_of_a_trimmed_curved_edge` (`surface_extend.rs`, #17384): on
/// [`trimmed_offset`], the law extension at 0 degrees, 3 long, is the ruled strip
/// C(phi) + v D(phi), D the unit direction tangent to the cylinder, square to the edge and away
/// from the face; its area int int |C' x D + v D' x D| dv dphi is integrated here from those
/// formulas. The strip's corner over phi = 0 is (12, 0, 15) + 3 (0, 5, 12) / 13. (The other
/// continuations of that edge, which the pin builds since #30989:
/// [`a_trimmed_curved_edge_grows_its_trim_in_every_continuation`].)
#[test]
fn a_law_extension_of_a_trimmed_curved_edge() {
    let (base, on_edge) = (90.0 * PI - 60.0, on_trimmed_edge);
    let off = trimmed_offset();
    let e = edge_at(&off, on_edge(FRAC_PI_4));
    let out = law(&off, e, 0.0, 3.0);
    let dc = |phi: f64| {
        Vec3::new(
            -12.0 * fmath::sin(phi),
            12.0 * fmath::cos(phi),
            -5.0 * fmath::cos(phi),
        )
    };
    let dir = |phi: f64| {
        let n = Vec3::new(fmath::cos(phi), fmath::sin(phi), 0.0);
        let d = n.cross(dc(phi));
        let d = d * (1.0 / d.length());
        if d.z < 0.0 { d * -1.0 } else { d }
    };
    let (m, k) = (4000, 60);
    let mut strip = 0.0;
    for i in 0..m {
        let phi = FRAC_PI_2 * (f64::from(i) + 0.5) / f64::from(m);
        let h = 1e-6;
        let (d, dd) = (dir(phi), (dir(phi + h) - dir(phi - h)) * (0.5 / h));
        for j in 0..k {
            let v = 3.0 * (f64::from(j) + 0.5) / f64::from(k);
            strip += (dc(phi).cross(d) + dd.cross(d) * v).length()
                * (FRAC_PI_2 / f64::from(m))
                * (3.0 / f64::from(k));
        }
    }
    let got = area_of(&out);
    assert!(
        rel(got, base + strip) < 1e-6,
        "{got} vs {} (strip {strip})",
        base + strip
    );
    let corner = on_edge(0.0) + Vec3::new(0.0, 5.0, 12.0) * (3.0 / 13.0);
    assert!(
        out.vertices().any(|v| v.point().distance(corner) < 1e-6),
        "{corner:?}"
    );
}

/// SolidCraft's `a_law_extension_of_a_trimmed_curved_edge` at 22d4cd3e4c (#30989): on
/// [`trimmed_offset`] the edge is no side of the surface's box, and the natural, tangent and
/// curvature continuations grow its trim across the cylinder. Unrolled (s = 12 phi) the edge
/// is z = 15 - 5 sin(s/12), s from 0 to 6 pi; moved 3 it is its parallel curve 3 above: at
/// phi = 0 (slope -5/12, normal (5, 12)/13) it ends at s = 15/13 and is carried on along its
/// tangent to the side s = 0, at z = 15 + 36/13 + 25/52 = 18.25; at phi = pi/2 (slope 0) it
/// meets the side itself, at z = 13. Area: 90 pi - 60 under the edge, plus the band
/// 3 L - (9/2) atan(5/12) (L the edge's length, the band turning atan(5/12) toward its far
/// side), less what lies before the end normal at phi = 0 (15 s0 + (6/5) s0^2, s0 = 15/13),
/// plus the carried end's trapezoid under it: 281.7702. One face. (The pin checks it to 1e-3 on
/// meshes.) scx refuses every continuation of an edge that is no side of the box.
#[test]
#[ignore = "PF4939: Surface Extend of a trimmed edge of a curved sheet in Natural, Tangent and Curvature (pin #30989)"]
fn a_trimmed_curved_edge_grows_its_trim_in_every_continuation() {
    let off = trimmed_offset();
    let e = edge_at(&off, on_trimmed_edge(FRAC_PI_4));
    let n = 4000;
    let length = (0..n)
        .map(|i| FRAC_PI_2 * (f64::from(i) + 0.5) / f64::from(n))
        .map(|phi| {
            let slope = 5.0 / 12.0 * fmath::cos(phi);
            12.0 * (1.0 + slope * slope).sqrt()
        })
        .sum::<f64>()
        * (FRAC_PI_2 / f64::from(n));
    let s0 = 15.0 / 13.0;
    let corner = 15.0 + 36.0 / 13.0 + 5.0 / 12.0 * s0;
    assert!((corner - 18.25_f64).abs() < 1e-12);
    let grown = 90.0 * PI - 60.0 + 3.0 * length
        - 4.5 * fmath::atan(5.0 / 12.0)
        - (15.0 * s0 + 1.2 * s0 * s0)
        + s0 * (corner + 15.0 + 36.0 / 13.0) / 2.0;
    assert!((grown - 281.7702).abs() < 1e-4, "{grown}");
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = with_cx(|cx| extend_sheet(&off, &[e], mm(3.0), how, Measure::AllAlong, cx))
            .unwrap_or_else(|x| panic!("{how:?}: {x:?}"))
            .body;
        assert_eq!(out.faces().len(), 1, "{how:?}");
        assert!(
            rel(area_of(&out), grown) < 1e-6,
            "{how:?}: {} vs {grown}",
            area_of(&out)
        );
    }
}

/// The midpoint of the hexagon's side `k` (corners at radius 20, angles 0.3 + k tau / 6).
fn side_middle(k: u32) -> Point2 {
    let corner = |k: u32| {
        let a = 0.3 + f64::from(k) * TAU / 6.0;
        p2(20.0 * fmath::cos(a), 20.0 * fmath::sin(a))
    };
    let (a, b) = (corner(k), corner((k + 1) % 6));
    p2(0.5 * (a.x + b.x), 0.5 * (a.y + b.y))
}

/// SolidCraft's hexagonal prism (corners at radius 20, z 0..20) less the sideways cylinder
/// (axis along y through z = 50, radius 40), its curved top removed: an open cup of six walls
/// meeting at 120 degrees, and a point on each rim edge (on the cylinder over each side's
/// middle).
fn hex_cup() -> (Brep, Vec<Point3>) {
    let corners: Vec<Point2> = (0..6)
        .map(|k| {
            let a = 0.3 + f64::from(k) * TAU / 6.0;
            p2(20.0 * fmath::cos(a), 20.0 * fmath::sin(a))
        })
        .collect();
    let outer = (0..6)
        .map(|k| Segment::line(corners[k], corners[(k + 1) % 6]))
        .collect();
    let r = Region::new(outer, vec![], doc().resolution()).unwrap();
    let prism = scx_make::extrude(
        &r,
        &Frame::WORLD,
        scx_make::Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let axis = Frame::new(
        p(0.0, -60.0, 50.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tool = scx_make::cylinder(&axis, mm(40.0), mm(120.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let cut = with_cx(|cx| boolean(&prism, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top: Vec<FaceId> = cut
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(top.len(), 1);
    let open = with_cx(|cx| scx_local::remove_faces(&cut, &top, cx))
        .unwrap()
        .done
        .body;
    let rim = (0..6)
        .map(|k| {
            let m = side_middle(k);
            p(m.x, m.y, 50.0 - (1600.0 - m.x * m.x).sqrt())
        })
        .collect();
    (open, rim)
}

/// The foot of `q` on the nearest of the patch's `faces` (SolidCraft's `Faces::nearest`): a
/// fill of several patches meets a point where they meet, and a face it does not lie over
/// has its foot past its side.
fn foot(b: &Brep, faces: &[FaceId], q: Point3) -> (Point3, f64) {
    faces
        .iter()
        .map(|&face| {
            let inverted = b
                .face(face)
                .unwrap()
                .surface()
                .invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            let f = inverted.foot();
            (f.point, f.distance)
        })
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .unwrap()
}

/// SolidCraft's
/// `a_hexagonal_rim_fills_through_a_point_and_g1_to_walls_meeting_at_angles_holds_away_from_the_corners`
/// (`crates/kernel-solidcore/src/fill_general_tests.rs`): the hexagonal cup's rim filled plain,
/// then G0 through the point 3 above the plain fill's middle: the fill passes through the
/// point (within its tolerance) and seals the cup into a solid holding more than the plain
/// fill's. G1 to the walls either holds, sealing more than the plain fill, or is refused as
/// not supported (SolidCraft's two outcomes: no surface is tangent to both walls at a corner).
///
/// Through the point the fill is the pin's general fill (six patches about the middle, which
/// the point is): the point is checked against the nearest of them (SolidCraft's
/// `Faces::of(..).nearest`), within 1e-5 mm, the floor of the fill's own tolerance (the pin's
/// `face_tolerance`, 1e-6 of the body's size and at least 1e-5 mm), and the fill reports
/// meeting it as closely (PF3218: the last face alone, beside the middle, is 3e-5 from it).
#[test]
fn a_hexagonal_rim_fills_through_a_point_and_g1_to_walls_meeting_at_angles_holds_away_from_the_corners()
 {
    let (open, rim) = hex_cup();
    let plain = with_cx(|cx| patch_edges(&open, &rim, &PatchSpec::default(), cx)).unwrap();
    let pb = plain.body.solid().unwrap().body.body().clone();
    let sealed_plain = vol(&pb);
    assert!(sealed_plain > 0.0);
    let point = foot(&pb, &plain.hole.faces, p(0.0, 0.0, 12.0)).0 + Vec3::new(0.0, 0.0, 3.0);
    let spec = PatchSpec {
        points: vec![point],
        ..PatchSpec::default()
    };
    let lifted = with_cx(|cx| patch_edges(&open, &rim, &spec, cx)).unwrap();
    let lb = lifted.body.solid().unwrap().body.body().clone();
    let tol = 1e-5;
    let off = foot(&lb, &lifted.hole.faces, point).1;
    assert!(
        off <= tol,
        "the point is {off} off the patch (tolerance {tol})"
    );
    let reported = match (&lifted.hole.matched, &lifted.hole.iso) {
        (Some(m), _) => m.points,
        (None, Some(i)) => i.point_deviation,
        (None, None) => panic!("{:?}: no fill through points", lifted.hole.fill),
    };
    assert!(reported <= tol, "the fill reports the point {reported} off");
    assert!(vol(&lb) > sealed_plain, "{} vs {sealed_plain}", vol(&lb));
    let g1 = PatchSpec {
        continuity: Continuity::G1,
        ..PatchSpec::default()
    };
    match with_cx(|cx| patch_edges(&open, &rim, &g1, cx)) {
        Ok(fill) => assert!(vol(fill.body.solid().unwrap().body.body()) > sealed_plain),
        Err(e) => assert_eq!(e.kind(), scx_num::error::ErrorKind::Unsupported, "{e:?}"),
    }
}
