// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel `surface_extend.rs` and `surfaces.rs` extension tests (PF3018, batch B23),
//! restated on [`extend_sheet`] and [`mate_sheet_edge`] (SolidCraft's `extend_surface` by a
//! distance and up to a plane), with [`stop_at_bodies`] for its extension up to a whole body,
//! and the mutual trim of two sheets that first have to meet (`surface_trim.rs`) on
//! [`extend_sheet`] and [`trim`]. SolidCraft's picks are points; here they are the edges
//! through those points. Every expected value is a closed form (a rectangle's or a cylinder
//! strip's area, a box), never a number read from SolidCraft.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing
)]

use crate::common;

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use std::sync::Arc;

use common::{class, doc, edge_through, mm, plain, rel, total_area, with_cx};
use scx_boolean::stop::{
    MetFirsts, Reach, SIDE_SAMPLES, Start, Stop, StopCause, faces_met_first, stop_at_bodies,
};
use scx_boolean::trim;
use scx_brep::op::{Done, PlainCx};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendRefusal, Extended, Holes, LocalError, LocalRefusal, Measure, Untrim,
    extend_sheet, mate_sheet_edge, untrim,
};
use scx_make::{Bound, Span, extrude_sheet, face, sheet};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::{Plane, Surface};

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// The one-face sheet of the rectangle `[x0, x1] x [y0, y1]` in `frame`'s x, y plane.
fn rect_in(frame: &Frame, x0: f64, y0: f64, x1: f64, y1: f64) -> Brep {
    let r = Region::new(
        polygon(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]]),
        vec![],
        doc().resolution(),
    )
    .unwrap();
    sheet(&[r], frame, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// SolidCraft's `square()`: the sheet 0..10 x 0..10 in z = 0.
fn square() -> Brep {
    rect_in(&plain(), 0.0, 0.0, 10.0, 10.0)
}

/// `chain` in the plane z = 0, extruded along z from `z0` to `z1` (SolidCraft's
/// `extrude_sheet(&Plane::XY, ..)`).
fn walls(chain: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let profile = Polycurve::new(chain, doc().resolution()).unwrap();
    extrude_sheet(
        &profile,
        &plain(),
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// SolidCraft's `cylinder_strip(pi/2)`: the quarter cylinder of radius 10 about z, from the x
/// axis to the y axis, heights 0..20 (area 100 pi), the arc extruded.
fn cylinder_strip() -> Brep {
    let arc = Segment::arc(p2(0.0, 0.0), p2(10.0, 0.0), p2(0.0, 10.0), Sense::Forward);
    walls(vec![arc], 0.0, 20.0)
}

/// The plane through `at` with normal `n`.
fn plane(at: [f64; 3], n: [f64; 3]) -> Surface {
    let n = Vec3::new(n[0], n[1], n[2]);
    let x = if n.z.abs() > 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let x = x - n * (x.dot(n) / n.dot(n));
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(at[0], at[1], at[2]), n, x).unwrap(),
    ))
}

fn run(b: &Brep, edges: &[EdgeId], d: f64) -> Result<Done<Extended>, LocalError> {
    with_cx(|cx| {
        extend_sheet(
            b,
            edges,
            mm(d),
            Continuation::Natural,
            Measure::AllAlong,
            cx,
        )
    })
}

fn natural(b: &Brep, through: &[[f64; 3]], d: f64) -> Brep {
    let edges: Vec<EdgeId> = through.iter().map(|&p| edge_through(b, p)).collect();
    run(b, &edges, d)
        .unwrap_or_else(|e| panic!("{through:?}: {e}"))
        .body
}

fn mated(b: &Brep, through: [f64; 3], s: &Surface) -> Result<Done<Extended>, LocalError> {
    let e = edge_through(b, through);
    with_cx(|cx| mate_sheet_edge(b, e, s, cx))
}

/// The box of the vertices, `[x0, y0, z0, x1, y1, z1]`.
fn vbox(b: &Brep) -> [f64; 6] {
    let mut out = [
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
            out[i] = out[i].min(c);
            out[i + 3] = out[i + 3].max(c);
        }
    }
    out
}

fn counts(b: &Brep) -> (usize, usize) {
    (b.faces().count(), b.edges().count())
}

fn refusal(e: LocalError) -> ExtendRefusal {
    match e {
        LocalError::Refused(LocalRefusal::Extend(r)) => r,
        other => panic!("not an extend refusal: {other:?}"),
    }
}

/// SolidCraft's `faces_apart_extend_without_taking_each_other_in`
/// (`crates/kernel-solidcore/src/surface_extend.rs`): two faces of one sheet in the plane
/// y = 0, x 1.5..10 and -10..-1.5 by z 1.5..10, 3 apart (144.5). The first face's two corner
/// edges grown 1.5 (it is 10 x 10: 100 + 72.25), then the second's (200); each corner extended
/// lands on x = 0 where the other reaches too, and they stay two faces of four edges each. The
/// one edge that reaches the other face leaves two faces as well.
#[test]
fn faces_apart_extend_without_taking_each_other_in() {
    // The frame's x along x and its y along z: its plane is y = 0.
    let xz = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let regions = [
        Region::new(
            polygon(&[[1.5, 1.5], [10.0, 1.5], [10.0, 10.0], [1.5, 10.0]]),
            vec![],
            doc().resolution(),
        )
        .unwrap(),
        Region::new(
            polygon(&[[-10.0, 1.5], [-1.5, 1.5], [-1.5, 10.0], [-10.0, 10.0]]),
            vec![],
            doc().resolution(),
        )
        .unwrap(),
    ];
    let two = sheet(&regions, &xz, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    assert!(rel(total_area(&two), 144.5) < 1e-12, "{}", total_area(&two));
    let first = natural(&two, &[[1.5, 0.0, 5.0], [5.0, 0.0, 1.5]], 1.5);
    assert!(
        rel(total_area(&first), 172.25) < 1e-12,
        "{}",
        total_area(&first)
    );
    assert_eq!(counts(&first), (2, 8));
    let both = natural(&first, &[[-1.5, 0.0, 5.0], [-5.0, 0.0, 1.5]], 1.5);
    assert!(
        rel(total_area(&both), 200.0) < 1e-12,
        "{}",
        total_area(&both)
    );
    assert_eq!(counts(&both), (2, 8));
    assert_eq!(class(&both), Class::Sheet);
    let inner = natural(&first, &[[-1.5, 0.0, 5.0]], 1.5);
    assert_eq!(counts(&inner), (2, 8));
    assert!(rel(total_area(&inner), 172.25 + 8.5 * 1.5) < 1e-12);
}

/// SolidCraft's `a_planar_extension_is_unchanged` (`surface_extend.rs`): the square's edge
/// x = 10 grown 5 is the 15 x 10 (150, four edges); up to the plane x = 15 it is the same 15 x
/// 10 with its lengthened sides one edge each; up to x = 17, 170 reaching x = 17. (SolidCraft
/// compares its old planar route with its general one; scx has one route.)
#[test]
fn a_planar_extension_is_unchanged() {
    let s = square();
    let by = natural(&s, &[[10.0, 5.0, 0.0]], 5.0);
    assert!(rel(total_area(&by), 150.0) < 1e-12);
    assert_eq!(counts(&by), (1, 4));
    let up = mated(
        &s,
        [10.0, 5.0, 0.0],
        &plane([15.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
    )
    .unwrap()
    .body;
    assert!(rel(total_area(&up), 150.0) < 1e-12, "{}", total_area(&up));
    assert_eq!(counts(&up), (1, 4));
    assert_eq!(vbox(&up), vbox(&by));
    let up = mated(
        &s,
        [10.0, 5.0, 0.0],
        &plane([17.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
    )
    .unwrap()
    .body;
    assert!(rel(total_area(&up), 170.0) < 1e-12, "{}", total_area(&up));
    assert!((vbox(&up)[3] - 17.0).abs() < 1e-9, "{:?}", vbox(&up));
}

/// SolidCraft's `extend_a_planar_surface` (`crates/kernel-solidcore/src/surfaces.rs`): the
/// square's edge x = 10 out 5 is 150; with the edge y = 10 too the two meet at the corner,
/// 15 x 15 = 225; a negative distance is refused.
#[test]
fn extend_a_planar_surface() {
    let s = square();
    assert!(rel(total_area(&natural(&s, &[[10.0, 5.0, 0.0]], 5.0)), 150.0) < 1e-12);
    let two = natural(&s, &[[10.0, 5.0, 0.0], [5.0, 10.0, 0.0]], 5.0);
    assert!(rel(total_area(&two), 225.0) < 1e-12, "{}", total_area(&two));
    let e = edge_through(&s, [10.0, 5.0, 0.0]);
    assert_eq!(
        refusal(run(&s, &[e], -1.0).unwrap_err()),
        ExtendRefusal::NotPositive
    );
}

/// The top arc of [`cylinder_strip`] and its straight side at angle pi/2.
const TOP: [f64; 3] = [7.071_067_811_865_475, 7.071_067_811_865_475, 20.0];
const SIDE: [f64; 3] = [0.0, 10.0, 10.0];

/// SolidCraft's `a_cylinder_strip_extended_along_its_axis_and_around` (`surface_extend.rs`):
/// the quarter cylinder (radius 10, heights 0..20) grown 5 along its axis, 10 (pi/2) 25; 5
/// round its circumference (5 mm of arc, the side at angle pi/2 + 1/2, x = -10 sin 1/2),
/// 10 (pi/2 + 1/2) 20; both, meeting at the box's corner, 10 (pi/2 + 1/2) 25; up to the plane
/// z = 30, 10 (pi/2) 30. Each stays one cylindrical face of four edges, its face the one it
/// was (replaced, not made).
#[test]
fn a_cylinder_strip_extended_along_its_axis_and_around() {
    let c = cylinder_strip();
    assert!(rel(total_area(&c), 100.0 * PI) < 1e-12);
    let cylinder = |b: &Brep| {
        b.faces().count() == 1
            && b.faces()
                .all(|f| matches!(f.surface(), Surface::Cylinder(_)))
    };
    let up = run(&c, &[edge_through(&c, TOP)], 5.0).unwrap();
    let want = 10.0 * FRAC_PI_2 * 25.0;
    assert!(
        rel(total_area(&up.body), want) < 1e-12,
        "{}",
        total_area(&up.body)
    );
    assert!((vbox(&up.body)[5] - 25.0).abs() < 1e-9);
    assert!(cylinder(&up.body) && counts(&up.body) == (1, 4));
    let f = c.faces().next().unwrap().id();
    assert!(up.changes.faces.created.is_empty() && up.changes.faces.removed.is_empty());
    assert!(up.body.face(f).is_some(), "the face keeps its id");

    let round = natural(&c, &[SIDE], 5.0);
    let want = 10.0 * (FRAC_PI_2 + 0.5) * 20.0;
    assert!(
        rel(total_area(&round), want) < 1e-12,
        "{}",
        total_area(&round)
    );
    assert!(cylinder(&round) && counts(&round) == (1, 4));
    assert!(
        (vbox(&round)[0] + 10.0 * fmath::sin(0.5)).abs() < 1e-9,
        "{:?}",
        vbox(&round)
    );

    let both = natural(&c, &[TOP, SIDE], 5.0);
    let want = 10.0 * (FRAC_PI_2 + 0.5) * 25.0;
    assert!(
        rel(total_area(&both), want) < 1e-12,
        "{}",
        total_area(&both)
    );

    let to = mated(&c, TOP, &plane([0.0, 0.0, 30.0], [0.0, 0.0, 1.0]))
        .unwrap()
        .body;
    let want = 10.0 * FRAC_PI_2 * 30.0;
    assert!(rel(total_area(&to), want) < 1e-12, "{}", total_area(&to));
    assert!((vbox(&to)[5] - 30.0).abs() < 1e-9);
}

/// The same quarter strip as one rational B-spline face: the arc from (10, 0) to (0, 10)
/// (controls (10, 0), (10, 10), (0, 10), weights 1, 1/sqrt 2, 1) in u, heights 0..20 in v
/// (SolidCraft's `cylinder_strip` swept as a B-spline sheet).
fn rational_strip() -> Brep {
    let w = FRAC_1_SQRT_2;
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        3,
        2,
        vec![
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 20.0],
            [10.0, 10.0, 0.0],
            [10.0, 10.0, 20.0],
            [0.0, 10.0, 0.0],
            [0.0, 10.0, 20.0],
        ],
    )
    .unwrap();
    let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(ku, kv, net, Some(weights)).unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// SolidCraft's `an_extruded_cylinder_strip_continues_on_its_cylinder` (`surface_extend.rs`):
/// the strip as a rational B-spline face ([`rational_strip`]): its end spans continue as
/// themselves, so grown 5 up it is 10 (pi/2) 25 and grown 5 round (5 of arc), 10 (pi/2 + 1/2)
/// 20, every corner still at radius 10.
#[test]
fn an_extruded_cylinder_strip_continues_on_its_cylinder() {
    let sheet = rational_strip();
    assert!(
        sheet
            .faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    assert!(rel(total_area(&sheet), 100.0 * PI) < 1e-9);
    let on_cylinder = |b: &Brep| {
        b.vertices().all(|v| {
            let q = v.point();
            (fmath::hypot(q.x, q.y) - 10.0).abs() < 1e-9
        })
    };
    let up = natural(&sheet, &[TOP], 5.0);
    let want = 10.0 * FRAC_PI_2 * 25.0;
    assert!(
        rel(total_area(&up), want) < 1e-9,
        "{} vs {want}",
        total_area(&up)
    );
    assert!((vbox(&up)[5] - 25.0).abs() < 1e-9 && on_cylinder(&up));
    let round = natural(&sheet, &[SIDE], 5.0);
    let want = 10.0 * (FRAC_PI_2 + 0.5) * 20.0;
    assert!(
        rel(total_area(&round), want) < 1e-9,
        "{} vs {want}",
        total_area(&round)
    );
    assert!(on_cylinder(&round), "{:?}", vbox(&round));
}

/// SolidCraft's saddle (`extended_back_to_the_surfaces_bounds`): the bilinear patch
/// z = x y / 10 over 0..10 x 0..10, `x = 10 u`, `y = 10 v`.
fn saddle() -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 10.0],
        ],
    )
    .unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

/// SolidCraft's `extended_back_to_the_surfaces_bounds` (`surface_extend.rs`, natural "back to
/// the bounds", which is the face untrimmed to its surface's box): the saddle's half x 0..5
/// goes back to the whole patch, x and z up to 10. A face already its surface's whole box has
/// nothing to restore: its outer loop is put back as it was. (The second half, the half
/// cylinder trimmed by a slanted plane restored to 150 pi, is `tp_kernel_untrim`'s
/// `a_cylinder_face_cut_aslant_is_restored_to_its_span`.)
#[test]
fn extended_back_to_the_surfaces_bounds() {
    let half = Region::new(
        polygon(&[[0.0, 0.0], [0.5, 0.0], [0.5, 1.0], [0.0, 1.0]]),
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let m = face(
        &saddle(),
        &Bound::Region(half),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert!((vbox(&m.body)[3] - 5.0).abs() < 1e-9);
    let whole = with_cx(|cx| untrim(&m.body, m.faces, Untrim::Outer { holes: Holes::All }, cx))
        .unwrap()
        .done
        .body;
    let bb = vbox(&whole);
    assert!(
        bb[..3].iter().all(|c| c.abs() < 1e-9)
            && (bb[3] - 10.0).abs() < 1e-9
            && (bb[4] - 10.0).abs() < 1e-9
            && (bb[5] - 10.0).abs() < 1e-9,
        "{bb:?}"
    );
    assert_eq!(counts(&whole), (1, 4));
    let again = with_cx(|cx| untrim(&whole, m.faces, Untrim::Outer { holes: Holes::All }, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(vbox(&again), bb);
    assert!(rel(total_area(&again), total_area(&whole)) < 1e-12);
}

/// Three cubic spans of a spline meeting tangent, extruded 0..20 along z: a sheet of three
/// faces (SolidCraft's `spline_spans`, #3830).
fn spline_spans() -> Brep {
    let c = |a: [f64; 2], b: [f64; 2], d: [f64; 2], e: [f64; 2]| {
        Segment::cubic(
            p2(a[0], a[1]),
            p2(b[0], b[1]),
            p2(d[0], d[1]),
            p2(e[0], e[1]),
        )
    };
    walls(
        vec![
            c([0.0, 0.0], [5.0, 0.0], [10.0, 5.0], [15.0, 5.0]),
            c([15.0, 5.0], [20.0, 5.0], [25.0, 0.0], [30.0, 0.0]),
            c([30.0, 0.0], [35.0, 0.0], [40.0, 5.0], [45.0, 5.0]),
        ],
        0.0,
        20.0,
    )
}

/// SolidCraft's `a_sheet_of_tangent_faces_grows_face_by_face` (`surface_extend.rs`, #3830):
/// the end generator (x = 45) grown 10, the last span continued as itself: 10 x 20 more, past
/// x = 50, the faces and edges as many as before; the middle span's top edge grown 5 takes its
/// tangent neighbours with it: the whole spline 25 tall, the area 25/20 of the sheet's. Each
/// face grows on its own surface (PF3217, SolidCraft's `continued`), the seams shared, and the
/// Full check finds nothing.
#[test]
fn a_sheet_of_tangent_faces_grows_face_by_face() {
    let s = spline_spans();
    assert_eq!(s.faces().count(), 3);
    let base = total_area(&s);
    let end = natural(&s, &[[45.0, 5.0, 10.0]], 10.0);
    assert!(
        rel(total_area(&end), base + 200.0) < 1e-9,
        "{} vs {}",
        total_area(&end),
        base + 200.0
    );
    assert_eq!(counts(&end), counts(&s));
    assert!(vbox(&end)[3] > 50.0, "{:?}", vbox(&end));
    full_clean(&end);
    let up = natural(&s, &[[22.5, 2.5, 20.0]], 5.0);
    assert!(
        rel(total_area(&up), base * 1.25) < 1e-9,
        "{} vs {}",
        total_area(&up),
        base * 1.25
    );
    assert_eq!(counts(&up), counts(&s));
    assert!((vbox(&up)[5] - 25.0).abs() < 1e-9);
    full_clean(&up);
}

/// Two cubic spans meeting at a right angle at (15, 5), extruded 0..20: NURBS faces across a
/// crease, grown face by face (PF3217, SolidCraft's `grown`). One top edge alone would run its
/// face up past the other's: refused, naming the other face's top edge to pick too. Both
/// picked, both grow 5: the area 25/20 of the sheet's, the counts kept, 25 tall.
#[test]
fn a_crease_between_spline_faces_grows_only_when_both_edges_are_picked() {
    let c = |a: [f64; 2], b: [f64; 2], d: [f64; 2], e: [f64; 2]| {
        Segment::cubic(
            p2(a[0], a[1]),
            p2(b[0], b[1]),
            p2(d[0], d[1]),
            p2(e[0], e[1]),
        )
    };
    let s = walls(
        vec![
            c([0.0, 0.0], [5.0, 0.0], [10.0, 5.0], [15.0, 5.0]),
            c([15.0, 5.0], [15.0, 10.0], [20.0, 15.0], [25.0, 15.0]),
        ],
        0.0,
        20.0,
    );
    assert_eq!(s.faces().count(), 2);
    let first = edge_through(&s, [7.5, 2.5, 20.0]);
    let second = edge_through(&s, [18.125, 11.875, 20.0]);
    match refusal(run(&s, &[first], 5.0).unwrap_err()) {
        ExtendRefusal::PickAcross(e) => assert_eq!(e, second),
        other => panic!("{other:?}"),
    }
    let base = total_area(&s);
    let up = run(&s, &[first, second], 5.0).unwrap().body;
    assert!(
        rel(total_area(&up), base * 1.25) < 1e-9,
        "{} vs {}",
        total_area(&up),
        base * 1.25
    );
    assert_eq!(counts(&up), counts(&s));
    assert!((vbox(&up)[5] - 25.0).abs() < 1e-9);
    full_clean(&up);
}

/// The Full check finds nothing on `b`, a sheet.
fn full_clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(
        found.is_clean() && found.class == Class::Sheet,
        "{:?}",
        found.list
    );
}

/// SolidCraft's `a_crease_grows_only_when_both_edges_are_picked` (`surface_extend.rs`): an L of
/// two planes (x 0..10 on y = 0, then y 0..10 on x = 10, 20 tall), both top edges grown 5: 25
/// x 20 = 500, the counts kept. One top edge alone would run its wall up past the other's
/// top along the crease: refused, as SolidCraft's `grown` refuses it, naming the other wall's
/// top edge to pick too (PF5287, the rule of the spline walls above).
#[test]
fn a_crease_grows_only_when_both_edges_are_picked() {
    let s = walls(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 10.0]),
        ],
        0.0,
        20.0,
    );
    assert_eq!(s.faces().count(), 2);
    let both = natural(&s, &[[5.0, 0.0, 20.0], [10.0, 5.0, 20.0]], 5.0);
    assert!(
        rel(total_area(&both), 500.0) < 1e-12,
        "{}",
        total_area(&both)
    );
    assert_eq!(counts(&both), counts(&s));
    let first = edge_through(&s, [5.0, 0.0, 20.0]);
    let second = edge_through(&s, [10.0, 5.0, 20.0]);
    for (pick, across) in [(first, second), (second, first)] {
        match refusal(run(&s, &[pick], 5.0).unwrap_err()) {
            ExtendRefusal::PickAcross(e) => assert_eq!(e, across),
            other => panic!("{other:?}"),
        }
    }
}

/// The walls of `points` (a chain in z = 0) from z -5 to 5.
fn upright(points: &[[f64; 2]]) -> Brep {
    let chain = points.windows(2).map(|w| line(w[0], w[1])).collect();
    walls(chain, -5.0, 5.0)
}

/// SolidCraft's `extends_up_to_every_face_of_a_whole_body` (`surface_extend.rs`): its natural
/// extension up to a whole body is the extension run on and cut where it first meets the body
/// (SolidCraft's `stop_extension`; here [`extend_sheet`] then [`stop_at_bodies`] with
/// [`Reach::Extension`]). The square grown in x under a stair of two risers, x = 15 for y < 5
/// and x = 18 for y > 5, stops on each: 5 15 + 5 18 = 165, from x = 0 to 18. A wall at x = 1000
/// (past 50 times the sheet's size) is reached too: 10 x 1000. A wall beside the extension
/// (y 20 to 30, SolidCraft's case at 22d4cd3e4c) is met nowhere ([`Stop::Clear`]); a wall
/// through the square itself is refused. (A wall over half the edge, which the pin stops on
/// since #31077: [`extends_up_to_a_wall_over_half_the_edge`].)
#[test]
fn extends_up_to_every_face_of_a_whole_body() {
    let s = square();
    let long = natural(&s, &[[10.0, 5.0, 0.0]], 1100.0);
    let start = [edge_through(&long, [0.0, 5.0, 0.0])];
    let to = |body: &Brep| {
        with_cx(|cx| {
            stop_at_bodies(
                &long,
                Start {
                    edges: &start,
                    along: Vec3::new(1.0, 0.0, 0.0),
                },
                Reach::Extension { original: &s },
                &[body],
                cx,
            )
        })
    };
    let stopped = |r| match r {
        Ok(Stop::Stopped(done)) => done.body,
        other => panic!("not stopped: {other:?}"),
    };
    let stair = upright(&[[15.0, -1.0], [15.0, 5.0], [18.0, 5.0], [18.0, 11.0]]);
    let out = stopped(to(&stair));
    assert!(rel(total_area(&out), 165.0) < 1e-12, "{}", total_area(&out));
    let bb = vbox(&out);
    assert!(bb[0].abs() < 1e-9 && (bb[3] - 18.0).abs() < 1e-9, "{bb:?}");
    let distant = upright(&[[1000.0, -1.0], [1000.0, 11.0]]);
    let out = stopped(to(&distant));
    assert!(
        rel(total_area(&out), 10_000.0) < 1e-12,
        "{}",
        total_area(&out)
    );
    let aside = upright(&[[15.0, 20.0], [15.0, 30.0]]);
    assert!(matches!(to(&aside), Ok(Stop::Clear { .. })));
    let through = upright(&[[5.0, -1.0], [5.0, 11.0]]);
    assert!(to(&through).is_err());
}

/// The faces of `body` the extension `long` of `original` meets first ([`faces_met_first`],
/// seeded with every face of `long` holding a point of `original`'s inside at `inside`).
fn met_first(long: &Brep, original: &Brep, inside: [f64; 3], body: &Brep) -> MetFirsts {
    let p = Point3::new(inside[0], inside[1], inside[2]);
    with_cx(|cx| faces_met_first(long, original, &[p], body, cx)).unwrap()
}

/// The face of `b` at `p` (nearest it, within 1e-9).
fn face_at(b: &Brep, p: [f64; 3]) -> FaceId {
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let near = with_cx(|cx| {
        scx_bodyq::closest_to_point(
            b,
            &all,
            &[],
            Point3::new(p[0], p[1], p[2]),
            &mut cx.budget(),
            cx.stop,
        )
        .unwrap()
        .unwrap()
    });
    assert!(near.distance.mm() < 1e-9, "{near:?}");
    match near.member {
        scx_brep::Entity::Face(f) => f,
        other => panic!("{other:?}"),
    }
}

/// The box `[x0, x0 + dx] x [y0, y0 + dy] x [z0, z0 + dz]`.
fn cuboid(at: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(
        &frame,
        [mm(size[0]), mm(size[1]), mm(size[2])],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// SolidCraft's `extends_up_to_every_face_of_a_whole_body` at 22d4cd3e4c (#31077, pin #31350):
/// the square grown in x up to a wall over half its edge (x = 15, y -1 to 5). The stop on the
/// wall as it is leaves the other half clear ([`Stop::Clear`]); the face it meets first is the
/// wall's ([`faces_met_first`]), and that face's plane x = 15, extended, stops the whole edge:
/// 10 x 15 = 150, from x = 0 to 15 (SolidCraft cuts by it; here [`mate_sheet_edge`] up to it).
#[test]
fn extends_up_to_a_wall_over_half_the_edge() {
    let s = square();
    let long = natural(&s, &[[10.0, 5.0, 0.0]], 1100.0);
    let start = [edge_through(&long, [0.0, 5.0, 0.0])];
    let half = upright(&[[15.0, -1.0], [15.0, 5.0]]);
    let r = with_cx(|cx| {
        stop_at_bodies(
            &long,
            Start {
                edges: &start,
                along: Vec3::new(1.0, 0.0, 0.0),
            },
            Reach::Extension { original: &s },
            &[&half],
            cx,
        )
    });
    assert!(matches!(r, Ok(Stop::Clear { .. })), "{r:?}");
    let met = met_first(&long, &s, [5.0, 5.0, 0.0], &half);
    let wall = face_at(&half, [15.0, 2.0, 0.0]);
    assert_eq!(
        met.faces.iter().map(|m| m.face).collect::<Vec<_>>(),
        vec![wall]
    );
    assert_eq!(met.owed, Some(Owed::ExtensionSide));
    let out = mated(
        &s,
        [10.0, 5.0, 0.0],
        &plane([15.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
    )
    .unwrap()
    .body;
    assert!(rel(total_area(&out), 150.0) < 1e-12, "{}", total_area(&out));
    let bb = vbox(&out);
    assert!(bb[0].abs() < 1e-9 && (bb[3] - 15.0).abs() < 1e-9, "{bb:?}");
    for p in &met.faces[0].points {
        assert!(
            (p.x - 15.0).abs() < 1e-9 && p.y > 0.0 && p.y < 5.0 && p.z.abs() < 1e-9,
            "{p:?}"
        );
    }
}

/// The pin's `the_faces_an_extension_meets_first` (solidcore-ops `stop.rs`, #31077): the sheet
/// 0..20 x 0..20 at z = 0 extended to x = 100 meets the box x 30..34, y 5..11, z -2..2 first on
/// its face x = 30: that face alone, not its far face x = 34 (the extension runs on past it)
/// nor its sides y = 5 and y = 11 (the extension runs along them), with points along the
/// section there (x = 30, y 5..11, z = 0). The box covers only part of the edge, so the stop on
/// it as it is leaves the rest clear. A box across the whole edge is met first on the same
/// plane; a box beside the extension is met nowhere.
#[test]
fn the_faces_an_extension_meets_first() {
    let s = rect_in(&plain(), 0.0, 0.0, 20.0, 20.0);
    let long = natural(&s, &[[20.0, 10.0, 0.0]], 80.0);
    let inside = [10.0, 10.0, 0.0];
    let stop = cuboid([30.0, 5.0, -2.0], [4.0, 6.0, 4.0]);
    let met = met_first(&long, &s, inside, &stop);
    assert_eq!(
        met.faces.iter().map(|m| m.face).collect::<Vec<_>>(),
        vec![face_at(&stop, [30.0, 8.0, 0.0])]
    );
    assert_eq!(met.faces[0].points.len(), SIDE_SAMPLES.len());
    for p in &met.faces[0].points {
        assert!(
            (p.x - 30.0).abs() < 1e-9 && p.y > 5.0 && p.y < 11.0 && p.z.abs() < 1e-9,
            "{p:?}"
        );
    }
    let wide = cuboid([30.0, -5.0, -2.0], [4.0, 30.0, 4.0]);
    let met = met_first(&long, &s, inside, &wide);
    assert_eq!(
        met.faces.iter().map(|m| m.face).collect::<Vec<_>>(),
        vec![face_at(&wide, [30.0, 8.0, 0.0])]
    );
    let aside = cuboid([30.0, 40.0, -2.0], [4.0, 6.0, 4.0]);
    let met = met_first(&long, &s, inside, &aside);
    assert!(met.faces.is_empty(), "{met:?}");
    assert_eq!(met.owed, None);
    let none = with_cx(|cx| faces_met_first(&long, &s, &[], &stop, cx)).unwrap_err();
    assert_eq!(none.cause, StopCause::NoStart);
}

/// The pin's `a_sheet_ending_inside_the_extension_is_met_first` (solidcore-ops `stop.rs`,
/// #31077): a sheet that ends inside the extension cuts it only along a slit (the imprint places
/// an edge but cuts no face, PF5179): the wall x = 30, y 5..11, z -5..5 in front of the sheet
/// 0..20 x 0..20 extended to x = 100 is still met first, on its one face, along x = 30. The
/// side of the slit facing the sheet counts; the other, facing away, does not keep it out. The
/// stop on the wall as it is leaves the extension whole ([`Stop::Clear`]: a slit cuts no face).
#[test]
fn a_sheet_ending_inside_the_extension_is_met_first() {
    let s = rect_in(&plain(), 0.0, 0.0, 20.0, 20.0);
    let long = natural(&s, &[[20.0, 10.0, 0.0]], 80.0);
    let wall = upright(&[[30.0, 5.0], [30.0, 11.0]]);
    let met = met_first(&long, &s, [10.0, 10.0, 0.0], &wall);
    assert_eq!(
        met.faces.iter().map(|m| m.face).collect::<Vec<_>>(),
        vec![face_at(&wall, [30.0, 8.0, 0.0])]
    );
    assert_eq!(met.owed, Some(Owed::ExtensionSide));
    for p in &met.faces[0].points {
        assert!(
            (p.x - 30.0).abs() < 1e-9 && p.y > 5.0 && p.y < 11.0 && p.z.abs() < 1e-9,
            "{p:?}"
        );
    }
    let start = [edge_through(&long, [0.0, 10.0, 0.0])];
    let r = with_cx(|cx| {
        stop_at_bodies(
            &long,
            Start {
                edges: &start,
                along: Vec3::new(1.0, 0.0, 0.0),
            },
            Reach::Extension { original: &s },
            &[&wall],
            cx,
        )
    });
    assert!(matches!(r, Ok(Stop::Clear { .. })), "{r:?}");
}

/// SolidCraft's `hostile_requests_are_refused` (`surface_extend.rs`), the kernel's part: a
/// distance of 0, negative, NaN or infinite, no edge, and a solid's edge (between two faces)
/// are refused; up to a plane behind the edge (x = -5, past the sheet's far side) the
/// neighbours run back past each other, refused. SolidCraft's other checks are of its picks
/// (points not finite, too many, on no edge) and of its 1e6 mm distance cap and mode table:
/// scx takes edges and has no such cap; scx also grows a hole's edge (`extend.rs`'s
/// `circles_grow_and_holes_shrink`), which SolidCraft refuses.
#[test]
fn hostile_requests_are_refused() {
    let s = square();
    let e = edge_through(&s, [10.0, 5.0, 0.0]);
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            refusal(run(&s, &[e], d).unwrap_err()),
            ExtendRefusal::NotPositive,
            "{d}"
        );
    }
    assert_eq!(
        refusal(run(&s, &[], 1.0).unwrap_err()),
        ExtendRefusal::NoEdges
    );
    let b = scx_make::block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let top = edge_through(&b, [10.0, 5.0, 10.0]);
    assert_eq!(
        refusal(run(&b, &[top], 1.0).unwrap_err()),
        ExtendRefusal::NotBoundary(top)
    );
    assert!(
        mated(
            &s,
            [10.0, 5.0, 0.0],
            &plane([-5.0, 0.0, 0.0], [1.0, 0.0, 0.0])
        )
        .is_err()
    );
}

/// SolidCraft's `a_short_sheet_is_extended_to_meet` (`surface_trim.rs`): the sheet on x = 0
/// (y 0..10, z 3..10) stops 3 short of the sheet on z = 0 (x -10..10, y 0..10), so a trim of
/// one by the other cuts nothing and is refused. Its edge z = 3 grown 5 (to z = -2, past the
/// other: SolidCraft's extension to meet), each trims the other: the flat sheet to its x > 0
/// half and the grown one to its z > 0 part, 100 each; the two stitch into the L of two faces
/// sharing one edge, 200.
#[test]
fn a_short_sheet_is_extended_to_meet() {
    let a = rect_in(&plain(), -10.0, 0.0, 10.0, 10.0);
    // x along y, y along z: the plane x = 0.
    let yz = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let b = rect_in(&yz, 0.0, 3.0, 10.0, 10.0);
    let (ka, kb) = ([Point3::new(5.0, 5.0, 0.0)], [Point3::new(0.0, 5.0, 5.0)]);
    assert!(with_cx(|cx| trim(&a, &b, &ka, cx)).is_err());
    assert!(with_cx(|cx| trim(&b, &a, &kb, cx)).is_err());
    let long = natural(&b, &[[0.0, 5.0, 3.0]], 5.0);
    assert!(
        rel(total_area(&long), 120.0) < 1e-12,
        "{}",
        total_area(&long)
    );
    let ta = with_cx(|cx| trim(&a, &long, &ka, cx)).unwrap().body;
    let tb = with_cx(|cx| trim(&long, &a, &kb, cx)).unwrap().body;
    assert!(rel(total_area(&ta), 100.0) < 1e-12, "{}", total_area(&ta));
    assert!(rel(total_area(&tb), 100.0) < 1e-12, "{}", total_area(&tb));
    let l = with_cx(|cx| scx_stitch::stitch(&[&ta, &tb], scx_stitch::Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(counts(&l), (2, 7));
    assert!(rel(total_area(&l), 200.0) < 1e-12);
    assert_eq!(class(&l), Class::Sheet);
}

/// SolidCraft's `crossing_sheets_trim_each_other_into_an_l` (`surface_trim.rs`): two 20 x 10
/// sheets crossing at right angles (z = 0 and x = 0, both y 0..10) trimmed by each other, each
/// keeping its x > 0 / z > 0 half (100 each), stitched: an L of two faces sharing their edge,
/// 200, a sheet in the box x 0..10, z 0..10.
#[test]
fn crossing_sheets_trim_each_other_into_an_l() {
    let a = rect_in(&plain(), -10.0, 0.0, 10.0, 10.0);
    let yz = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let b = rect_in(&yz, 0.0, -10.0, 10.0, 10.0);
    let ta = with_cx(|cx| trim(&a, &b, &[Point3::new(5.0, 5.0, 0.0)], cx))
        .unwrap()
        .body;
    let tb = with_cx(|cx| trim(&b, &a, &[Point3::new(0.0, 5.0, 5.0)], cx))
        .unwrap()
        .body;
    assert!(rel(total_area(&ta), 100.0) < 1e-12 && rel(total_area(&tb), 100.0) < 1e-12);
    let l = with_cx(|cx| scx_stitch::stitch(&[&ta, &tb], scx_stitch::Want::Sheets, cx))
        .unwrap()
        .done
        .body;
    assert_eq!(counts(&l), (2, 7), "one shared edge");
    assert!(rel(total_area(&l), 200.0) < 1e-12);
    assert_eq!(class(&l), Class::Sheet);
    let bb = vbox(&l);
    assert!(
        bb[0].abs() < 1e-9
            && bb[2].abs() < 1e-9
            && (bb[3] - 10.0).abs() < 1e-9
            && (bb[5] - 10.0).abs() < 1e-9,
        "{bb:?}"
    );
}

/// SolidCraft's half cylinder (`extend_a_trimmed_edge_of_a_half_cylinder`, #30989, PF5254):
/// radius 10 about z, angles 0 to pi, 0..20 high, cut by the plane through (0, 0, 15) with
/// normal (0, 0.5, 1), the part below kept. Its top is the ellipse z = 15 - y / 2.
fn slanted_half_cylinder() -> Brep {
    let arc = Segment::arc(p2(0.0, 0.0), p2(10.0, 0.0), p2(-10.0, 0.0), Sense::Forward);
    let half = walls(vec![arc], 0.0, 20.0);
    let cut = plane([0.0, 0.0, 15.0], [0.0, 0.5, 1.0]);
    with_cx(|cx| {
        scx_boolean::trim_by(
            &half,
            scx_boolean::Tool::Surface(&cut),
            &[Point3::new(0.0, 10.0, 1.0)],
            cx,
        )
    })
    .unwrap()
    .body
}

/// The slanted top extended 5 up its cylinder (SolidCraft's
/// `extend_a_trimmed_edge_of_a_half_cylinder`, the pin's `trim_extend::curved`). Unrolled
/// (s = 10 theta) the top is z = 15 - 5 sin(s / 10), the new top its parallel curve 5 above,
/// carried on along its end tangents (slope -/+ 1/2) to the rulings, which are lengthened: the
/// area is 150 pi - 100 + 5 L - 25 atan(1/2) + 12.5 (the strip 5 L less the turn of the
/// tangent, 2 atan(1/2), times 5^2 / 2, plus the two corner triangles 5 by 2.5), L the old
/// top's length, 10 times the integral over 0..pi of sqrt(1 + cos^2 t / 4) (Simpson's rule
/// on 4096 spans, exact to far below the bound). One face of six edges (the arc, two rulings,
/// the two carried ends, the new top), the same in every continuation, and Full clean.
#[test]
fn a_slanted_trimmed_top_of_a_half_cylinder_grows_up_its_cylinder() {
    let cut = slanted_half_cylinder();
    assert!(rel(total_area(&cut), 150.0 * PI - 100.0) < 1e-9);
    let n = 4096;
    let f = |t: f64| (1.0 + fmath::cos(t) * fmath::cos(t) / 4.0).sqrt();
    let h = PI / f64::from(n);
    let mut sum = f(0.0) + f(PI);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * f(h * f64::from(i));
    }
    let l = 10.0 * sum * h / 3.0;
    assert!((l - 33.295_836_1).abs() < 1e-6, "{l}");
    let want = 150.0 * PI - 100.0 + 5.0 * l - 25.0 * fmath::atan(0.5) + 12.5;
    assert!((want - 538.626_888_4).abs() < 1e-6, "{want}");
    let e = edge_through(&cut, [0.0, 10.0, 10.0]);
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let grown = with_cx(|cx| extend_sheet(&cut, &[e], mm(5.0), how, Measure::AllAlong, cx))
            .unwrap_or_else(|err| panic!("{how:?}: {err}"))
            .body;
        let a = total_area(&grown);
        assert!(rel(a, want) < 1e-6, "{how:?}: {a} vs {want}");
        assert_eq!(counts(&grown), (1, 6), "{how:?}");
        full_clean(&grown);
    }
}

/// The slanted top extended 25: past 20, its radius of curvature on the cylinder (unrolled,
/// z'' = sin(s / 10) / 20 at its lowest point, s = 5 pi), its offset folds over itself and the
/// extension is refused as such (SolidCraft's "folds over itself"); 15, the most an extension
/// up to z = 25 needs, builds.
#[test]
fn a_slanted_trimmed_top_extended_past_its_fold_is_refused() {
    let cut = slanted_half_cylinder();
    let e = edge_through(&cut, [0.0, 10.0, 10.0]);
    assert!(matches!(
        refusal(run(&cut, &[e], 25.0).unwrap_err()),
        ExtendRefusal::Folds(x) if x == e
    ));
    let grown = run(&cut, &[e], 15.0).unwrap().body;
    assert_eq!(counts(&grown).0, 1);
    full_clean(&grown);
}

/// PF4939 (the pin's `trim_extend::curved::trimmed`, on its probe): the slanted top extended
/// 1250, as an up-to search's first try reaches (50 times the body's size). The geodesics from
/// the top's middle run up the cylinder at a slant and round it into the face's other side long
/// before 1250, so the extension is refused for the face lapping itself, not as an offset that
/// cannot be built. The pin stops at a quarter of the half turn left open and says "leaves the
/// surface".
#[test]
fn a_slanted_trimmed_top_extended_far_past_its_cylinders_turn_laps_itself() {
    let cut = slanted_half_cylinder();
    let e = edge_through(&cut, [0.0, 10.0, 10.0]);
    let err = run(&cut, &[e], 1250.0).unwrap_err();
    assert!(
        matches!(refusal(err.clone()), ExtendRefusal::Laps(_)),
        "{err:?}"
    );
}

/// The half cylinder of radius 10 about z, 12 high, cut by z = 18 - y, the part below kept:
/// the cut's ellipse dips below the top circle where y > 6, so the top is the circle z = 12
/// from x = 10 to x = 8, the ellipse between x = 8 and x = -8, and the circle again to
/// x = -10.
fn capped_slanted_half_cylinder() -> Brep {
    let arc = Segment::arc(p2(0.0, 0.0), p2(10.0, 0.0), p2(-10.0, 0.0), Sense::Forward);
    let half = walls(vec![arc], 0.0, 12.0);
    let cut = plane([0.0, 0.0, 18.0], [0.0, 1.0, 1.0]);
    with_cx(|cx| {
        scx_boolean::trim_by(
            &half,
            scx_boolean::Tool::Surface(&cut),
            &[Point3::new(0.0, 10.0, 1.0)],
            cx,
        )
    })
    .unwrap()
    .body
}

/// Row PF5269 (the pin's `trim_extend::curved::trimmed`, a curved neighbour): the capped
/// slanted cut's ellipse extended 1 up its cylinder. Its neighbours are the top circle's two
/// arcs, which are kept, each carried on round the axis (its geodesic, the same circle) to the
/// moved ellipse by an added arc. Unrolled (s = 10 theta, the cylinder is developable, so areas
/// are the plane's) the top is min(12, g(s)), g = 18 - 10 sin(s / 10), and the grown top is
/// min(12, the parallel curve of g 1 above): (t - g'(t) / w, g(t) + 1 / w), w = sqrt(1 +
/// g'^2), which meets z = 12 at t0 (bisection; pz falls on [s1, 5 pi]). Area: 12 on each side
/// out to the corner, plus the integral of pz ps' over [t0, 10 pi - t0], ps' = 1 - g'' / w^3
/// (Simpson's rule on 4096 spans). Before: 180 pi - 12 s1 - 160, s1 = 10 asin(3/5). The ellipse meets each arc at
/// atan(4/5) = 38.7 degrees, its corner 1.64 along the arc carried on, within the reach 2. One face of
/// eight edges (the bottom, two rulings, the two kept arcs, the two added arcs, the new top),
/// every continuation, Full clean.
#[test]
fn a_slanted_top_between_arcs_grows_with_the_arcs_carried_on() {
    let cut = capped_slanted_half_cylinder();
    let s1 = 10.0 * fmath::asin(0.6);
    assert!(rel(total_area(&cut), 180.0 * PI - 12.0 * s1 - 160.0) < 1e-9);
    assert_eq!(counts(&cut), (1, 6));
    let d = 1.0;
    let g = |t: f64| 18.0 - 10.0 * fmath::sin(t / 10.0);
    let gp = |t: f64| -fmath::cos(t / 10.0);
    let gpp = |t: f64| 0.1 * fmath::sin(t / 10.0);
    let w = |t: f64| (1.0 + gp(t) * gp(t)).sqrt();
    let ps = |t: f64| t - d * gp(t) / w(t);
    let pz = |t: f64| g(t) + d / w(t);
    let (mut lo, mut hi) = (s1, 5.0 * PI);
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if pz(m) > 12.0 {
            lo = m;
        } else {
            hi = m;
        }
    }
    let t0 = 0.5 * (lo + hi);
    let t1 = 10.0 * PI - t0;
    let n = 4096;
    let h = (t1 - t0) / f64::from(n);
    let f = |t: f64| pz(t) * (1.0 - d * gpp(t) / (w(t) * w(t) * w(t)));
    let mut sum = f(t0) + f(t1);
    for i in 1..n {
        let k = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += k * f(t0 + h * f64::from(i));
    }
    let want = 12.0 * ps(t0) + sum * h / 3.0 + 12.0 * (10.0 * PI - ps(t1));
    assert!((want - 346.916_939_9).abs() < 1e-6, "{want}");
    let e = edge_through(&cut, [0.0, 10.0, 8.0]);
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let grown = with_cx(|cx| extend_sheet(&cut, &[e], mm(d), how, Measure::AllAlong, cx))
            .unwrap_or_else(|err| panic!("{how:?}: {err}"))
            .body;
        let a = total_area(&grown);
        assert!(rel(a, want) < 1e-6, "{how:?}: {a} vs {want}");
        assert_eq!(counts(&grown), (1, 8), "{how:?}");
        assert!((vbox(&grown)[5] - 12.0).abs() < 1e-6, "{how:?}");
        full_clean(&grown);
    }
}

/// The slanted cut's top given again as a rational quadratic NURBS curve of two quarters, from
/// (10, 0, 15) over (0, 10, 10) to (-10, 0, 15), the second quarter on the plane
/// z = 15.01 - 0.501 y + `kink` x (through the same ends; `kink` 0 the slanted plane itself,
/// any other a turn of about `kink` radians at the joint, a double knot).
fn slanted_with_nurbs_top(kink: f64) -> Brep {
    use scx_brep::EdgeShape;
    use scx_nurbs::NurbsCurve;
    let cut = slanted_half_cylinder();
    let e = edge_through(&cut, [0.0, 10.0, 10.0]);
    let second = |x: f64, y: f64| {
        if kink == 0.0 {
            15.0 - 0.5 * y
        } else {
            15.01 - 0.501 * y + kink * x
        }
    };
    let r = FRAC_1_SQRT_2;
    let mut pts = vec![
        [10.0, 0.0, 15.0],
        [10.0, 10.0, 10.0],
        [0.0, 10.0, 10.0],
        [-10.0, 10.0, second(-10.0, 10.0)],
        [-10.0, 0.0, 15.0],
    ];
    let mut weights = vec![1.0, r, 1.0, r, 1.0];
    let edge = cut.edge(e).unwrap();
    let first = cut.vertex(edge.ends()[0]).unwrap().point();
    if first.distance(Point3::new(-10.0, 0.0, 15.0)) < 1e-6 {
        pts.reverse();
        weights.reverse();
    }
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let curve = NurbsCurve::new(knots, pts, Some(weights)).unwrap();
    let face = edge.fins().next().unwrap().face;
    let doc = doc();
    let mut draft = cut.edit();
    draft.edge_mut(e).unwrap().shape = EdgeShape::Curve {
        curve: scx_curve::Curve::Nurbs(curve.into()),
        interval: scx_num::extent1d::Extent1d::new(0.0, 2.0).unwrap(),
    };
    let (mut budget, stop) = (
        scx_num::budget::Budget::unlimited(),
        scx_num::budget::Stop::new(),
    );
    draft
        .write_pcurves_fitting(face, &doc, scx_num::cert::Proofs::Prove, &mut budget, &stop)
        .unwrap();
    draft.finish(&doc).unwrap().0
}

/// Row PF5269 (the pin's `offset_by_pieces`): the slanted top as two rational quarters with a
/// double knot between them (a joint where the curve is only once differentiable in its
/// parameter, smooth in space) is offset quarter by quarter and the offsets joined: extended
/// 5 it grows as the ellipse does (538.6268884, `a_slanted_trimmed_top_...`), one face of six
/// edges, Full clean.
#[test]
fn a_slanted_top_of_two_rational_quarters_grows_as_the_ellipse_does() {
    let cut = slanted_with_nurbs_top(0.0);
    assert!(rel(total_area(&cut), 150.0 * PI - 100.0) < 1e-6);
    let e = edge_through(&cut, [0.0, 10.0, 10.0]);
    let grown = run(&cut, &[e], 5.0).unwrap().body;
    let a = total_area(&grown);
    assert!(rel(a, 538.626_888_4) < 1e-6, "{a}");
    assert_eq!(counts(&grown), (1, 6));
    full_clean(&grown);
}

/// Row PF5269 (the pin's `an_edge_with_a_corner_within_it_is_refused`): the second quarter
/// tilted a thousandth (`slanted_with_nurbs_top(0.001)`): the top turns about a thousandth of a
/// radian at its joint, and its quarters' offsets 5 across end about 2 5 sin(1/2000) = 0.005
/// apart there, far past the tolerance: refused as a corner within the edge, not joined over
/// the gap.
#[test]
fn a_slanted_top_with_a_corner_within_it_is_refused() {
    let cut = slanted_with_nurbs_top(0.001);
    let e = edge_through(&cut, [0.0, 10.0, 10.0]);
    match run(&cut, &[e], 5.0) {
        Err(LocalError::Unsupported(scx_local::LocalCause::Extend(
            scx_local::ExtendUnsupported::Kinked(x),
        ))) => assert_eq!(x, e),
        other => panic!("{:?}", other.map(|_| ())),
    }
}

/// Ported from the pin (`a_shallow_neighbour_is_refused`): the half cylinder 30 high cut by
/// z = 25 - 2 y (slope 2 unrolled at the sides: each ruling meets the moved top's end tangent
/// at atan(1/2) = 26.6 degrees, its corner d sqrt 5 = 2.24 d up, past the reach 2 d): the
/// top extended 2 is refused, its neighbour never meeting the moved edge.
#[test]
fn a_shallow_neighbour_of_a_slanted_top_is_refused() {
    let arc = Segment::arc(p2(0.0, 0.0), p2(10.0, 0.0), p2(-10.0, 0.0), Sense::Forward);
    let half = walls(vec![arc], 0.0, 30.0);
    let cut = plane([0.0, 0.0, 25.0], [0.0, 2.0, 1.0]);
    let steep = with_cx(|cx| {
        scx_boolean::trim_by(
            &half,
            scx_boolean::Tool::Surface(&cut),
            &[Point3::new(0.0, 10.0, 1.0)],
            cx,
        )
    })
    .unwrap()
    .body;
    let e = edge_through(&steep, [0.0, 10.0, 5.0]);
    assert!(matches!(
        refusal(run(&steep, &[e], 2.0).unwrap_err()),
        ExtendRefusal::NeverMeets(_)
    ));
}

/// Row PF5269 (the pin's `trimmed`, a curved neighbour met past the moved edge's end): a
/// quarter of the radius-10 cylinder 12 high cut by z = 6 + y, the part above kept: one face
/// between the ruling at x = 10 (z 6 to 12), the top circle out to y = 6 and the ellipse back
/// down. Unrolled (s = 10 theta) the ellipse is g(s) = 6 + 10 sin(s / 10), meeting the top at
/// s1 = 10 asin(3/5) at an acute angle (slope 4/5). Extended 1 down across it, the moved
/// ellipse is g's parallel curve 1 below: (t + g' / w, g - 1 / w), w = sqrt(1 + g'^2). At the
/// ruling end (slope 1) the moved end is carried back along its tangent to the ruling, which
/// is lengthened to z = 6 - sqrt 2 (A). At the top end the circle is kept and carried on
/// round the axis (an arc) to where the moved end carried on along its tangent meets it (B),
/// that carried end added too (two edges one after the other). Area by Green's theorem:
/// the straight pieces' shoelace terms, the parallel curve's half integral of
/// ps pz' - pz ps' (Simpson's rule on 4096 spans) and the top back from B (6 sB). One face of
/// six edges, every continuation, Full clean.
#[test]
fn a_slanted_bottom_meeting_an_arc_at_an_acute_corner_adds_both_carried_ends() {
    let arc = Segment::arc(p2(0.0, 0.0), p2(10.0, 0.0), p2(0.0, 10.0), Sense::Forward);
    let quarter = walls(vec![arc], 0.0, 12.0);
    let cut = plane([0.0, 0.0, 6.0], [0.0, -1.0, 1.0]);
    let wedge = with_cx(|cx| {
        scx_boolean::trim_by(
            &quarter,
            scx_boolean::Tool::Surface(&cut),
            &[Point3::new(10.0, 0.0, 11.0)],
            cx,
        )
    })
    .unwrap()
    .body;
    let s1 = 10.0 * fmath::asin(0.6);
    assert!(rel(total_area(&wedge), 6.0 * s1 - 20.0) < 1e-9);
    assert_eq!(counts(&wedge), (1, 3));
    let d = 1.0;
    let g = |t: f64| 6.0 + 10.0 * fmath::sin(t / 10.0);
    let gp = |t: f64| fmath::cos(t / 10.0);
    let gpp = |t: f64| -0.1 * fmath::sin(t / 10.0);
    let w = |t: f64| (1.0 + gp(t) * gp(t)).sqrt();
    let ps = |t: f64| t + d * gp(t) / w(t);
    let pz = |t: f64| g(t) - d / w(t);
    let k = |t: f64| 1.0 + d * gpp(t) / (w(t) * w(t) * w(t));
    let seg = |p: (f64, f64), q: (f64, f64)| 0.5 * (p.0 * q.1 - q.0 * p.1);
    let m0 = (ps(0.0), pz(0.0));
    let a = (0.0, m0.1 - m0.0 * gp(0.0));
    assert!((a.1 - (6.0 - 2f64.sqrt())).abs() < 1e-12, "{a:?}");
    let m1 = (ps(s1), pz(s1));
    let b = (m1.0 + (12.0 - m1.1) / gp(s1), 12.0);
    let n = 4096;
    let h = s1 / f64::from(n);
    let f = |t: f64| (ps(t) * gp(t) - pz(t)) * k(t);
    let mut sum = f(0.0) + f(s1);
    for i in 1..n {
        let c = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += c * f(h * f64::from(i));
    }
    let want = seg(a, m0) + 0.5 * sum * h / 3.0 + seg(m1, b) + 6.0 * b.0;
    assert!((want - 28.482_607_45).abs() < 1e-6, "{want}");
    let e = edge_through(&wedge, [91f64.sqrt(), 3.0, 9.0]);
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let grown = with_cx(|cx| extend_sheet(&wedge, &[e], mm(d), how, Measure::AllAlong, cx))
            .unwrap_or_else(|err| panic!("{how:?}: {err}"))
            .body;
        let got = total_area(&grown);
        assert!(rel(got, want) < 1e-6, "{how:?}: {got} vs {want}");
        assert_eq!(counts(&grown), (1, 6), "{how:?}");
        assert!((vbox(&grown)[2] - a.1).abs() < 1e-6, "{how:?}");
        full_clean(&grown);
    }
}

/// The half cylinder of radius 10 about z as one rational B-spline surface: `u` 0..2 its two
/// rational quarters from (10, 0) over (0, 10) to (-10, 0) (middle weights 1/sqrt 2, a double
/// knot at 1), `v` 0..1 for z 0..20 (the pin's `half_cylinder_at(_, true, 0)`).
fn spline_half_cylinder() -> Surface {
    let w = FRAC_1_SQRT_2;
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let xy = [
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [-10.0, 10.0],
        [-10.0, 0.0],
    ];
    let wt = [1.0, w, 1.0, w, 1.0];
    let pts: Vec<[f64; 3]> = xy
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 20.0]])
        .collect();
    let weights: Vec<f64> = wt.iter().flat_map(|&a| [a, a]).collect();
    let net = Net::new(5, 2, pts).unwrap();
    let weights = Net::new(5, 2, weights).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(ku, kv, net, Some(weights)).unwrap(),
    ))
}

/// The face of `s` over the box `[u0, u1] x [v0, v1]` of its parameters.
fn box_face(s: &Surface, u: [f64; 2], v: [f64; 2]) -> Brep {
    let region = Region::new(
        polygon(&[[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]]),
        vec![],
        doc().resolution(),
    )
    .unwrap();
    face(s, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// Row PF5269 (b), the pin's `a_cylinder_continued_along_its_rulings_is_the_same_every_way`
/// on the cylinder's B-spline form: the spline half cylinder ([`spline_half_cylinder`], 20
/// high) cut flat at z = 18, its top (inside the surface's box: the face is trimmed within its
/// surface) moved 5 up: the top passes the surface's own top, which is continued past it by
/// its own net, straight along the rulings, the same line every continuation. Each gives one
/// face on the cylinder 23 high, pi 10 23 = 230 pi, four edges, Full clean. Cut at 10, the top
/// moved 5 stays within the box: the face keeps its surface, 150 pi.
#[test]
fn a_spline_half_cylinder_cut_flat_grows_past_its_surfaces_top() {
    let s = spline_half_cylinder();
    let cut = box_face(&s, [0.0, 2.0], [0.0, 0.9]);
    assert!(rel(total_area(&cut), 180.0 * PI) < 1e-9);
    let top = edge_through(&cut, [0.0, 10.0, 18.0]);
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let grown = with_cx(|cx| extend_sheet(&cut, &[top], mm(5.0), how, Measure::AllAlong, cx))
            .unwrap_or_else(|err| panic!("{how:?}: {err}"))
            .body;
        let a = total_area(&grown);
        assert!(rel(a, 230.0 * PI) < 1e-6, "{how:?}: {a}");
        assert!((vbox(&grown)[5] - 23.0).abs() < 1e-6, "{how:?}");
        assert_eq!(counts(&grown), (1, 4), "{how:?}");
        full_clean(&grown);
    }
    let low = box_face(&s, [0.0, 2.0], [0.0, 0.5]);
    let top = edge_through(&low, [0.0, 10.0, 10.0]);
    let grown = run(&low, &[top], 5.0).unwrap().body;
    assert!(rel(total_area(&grown), 150.0 * PI) < 1e-6);
    assert_eq!(counts(&grown), (1, 4));
    let same = grown.faces().all(|f| f.surface() == &s);
    assert!(same, "the face keeps its surface");
    full_clean(&grown);
}

/// The pin's `narrow_bump_sheet`: the cubic B-spline sheet over x in [-2, 18] and y in
/// [0, 10] (its parameters x and y, each control point at its Greville abscissae: the plane
/// z = 0), knots at the integers and a run 0.02 apart at x 8.30 to 8.38 and 0.04 apart at y
/// 6.92 to 7.08, the one control point whose basis lives on exactly that box raised `bump`:
/// the sheet rises 4/9 of `bump` at (8.34, 7) and is z = 0 off the box.
fn narrow_bump_sheet(bump: f64) -> Surface {
    let clamped = |lo: i32, hi: i32, extra: &[f64]| {
        let mut inner: Vec<f64> = ((lo + 1)..hi).map(f64::from).collect();
        inner.extend_from_slice(extra);
        inner.sort_by(f64::total_cmp);
        let mut k = vec![f64::from(lo); 4];
        k.extend(inner);
        k.extend([f64::from(hi); 4]);
        k
    };
    let u = clamped(-2, 18, &[8.30, 8.32, 8.34, 8.36, 8.38]);
    let v = clamped(0, 10, &[6.92, 6.96, 7.04, 7.08]);
    let greville = |t: &[f64]| -> Vec<f64> {
        (0..t.len() - 4)
            .map(|i| (t[i + 1] + t[i + 2] + t[i + 3]) / 3.0)
            .collect()
    };
    let (gu, gv) = (greville(&u), greville(&v));
    let iu = u.iter().position(|&x| x == 8.30).unwrap();
    let iv = v.iter().position(|&x| x == 6.92).unwrap();
    let mut pts = Vec::new();
    for (i, &x) in gu.iter().enumerate() {
        for (j, &y) in gv.iter().enumerate() {
            pts.push([x, y, if (i, j) == (iu, iv) { bump } else { 0.0 }]);
        }
    }
    let net = Net::new(gu.len(), gv.len(), pts).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(3, u).unwrap(),
            KnotVector::new(3, v).unwrap(),
            net,
            None,
        )
        .unwrap(),
    ))
}

/// The face x 0..16, y 0..5 of [`narrow_bump_sheet`], flat there, its four edges one span each
/// (the flat bilinear sheet's sides), where the sheet's own sides carry its knots.
fn plain_sided(s: &Surface) -> Brep {
    let k = |hi: f64| KnotVector::new(1, vec![0.0, 0.0, hi, hi]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 5.0, 0.0],
        [16.0, 0.0, 0.0],
        [16.0, 5.0, 0.0],
    ];
    let sides = NurbsSurface::new(k(16.0), k(5.0), Net::new(2, 2, pts).unwrap(), None).unwrap();
    let bx = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 16.0, 5.0).unwrap();
    scx_brep::iso_face::iso_sheet(
        s,
        &sides,
        scx_brep::iso_face::box_loops(&bx).unwrap(),
        true,
        &mut scx_num::budget::Budget::unlimited(),
        doc(),
    )
    .unwrap()
    .0
}

/// Row PF5269 (b), the pin's `a_moved_edge_off_its_surface_between_the_points_read_is_refused`
/// on the extension: the face x 0..16, y 0..5 of [`narrow_bump_sheet`] with plain sides
/// ([`plain_sided`]: the pin's edge is a line), its edge y = 5 moved 2 across it. On the flat
/// sheet the moved edge is the line y = 7 and the face 16 x 7 = 112, four edges. With a bump of
/// 1e-4 (the sheet 4.4e-5 above y = 7 at x = 8.34, about 22 tolerances, between every station
/// and quarter point the offset is measured at, all on the integers' spans) the measured gaps
/// pass but the moved edge is proved off the surface: refused under Prove (the pin's
/// `moved_edge_gap`), not built into a face off its surface; under Sample it is taken on its
/// measured gaps, owing the offset's proof, as the pin's kernel with its proofs off takes it.
#[test]
fn a_moved_edge_off_a_spline_between_the_points_read_is_refused_when_proved() {
    let flat = plain_sided(&narrow_bump_sheet(0.0));
    let e = edge_through(&flat, [8.0, 5.0, 0.0]);
    let grown = run(&flat, &[e], 2.0).unwrap().body;
    assert!(
        rel(total_area(&grown), 112.0) < 1e-9,
        "{}",
        total_area(&grown)
    );
    assert_eq!(counts(&grown), (1, 4));
    full_clean(&grown);

    let bumped = plain_sided(&narrow_bump_sheet(1e-4));
    let e = edge_through(&bumped, [8.0, 5.0, 0.0]);
    match run(&bumped, &[e], 2.0) {
        Err(LocalError::Unsupported(scx_local::LocalCause::Extend(
            scx_local::ExtendUnsupported::OffSurface(x),
        ))) => assert_eq!(x, e),
        other => panic!("{:?}", other.map(|_| ())),
    }
    let d = doc();
    let settings = scx_brep::op::Settings::new().with_proofs(scx_num::cert::Proofs::Sample);
    let (mut scratch, stop) = (scx_brep::op::Scratch::new(), scx_num::budget::Stop::new());
    let mut cx = scx_brep::op::Cx::new(&d, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
    let sampled = extend_sheet(
        &bumped,
        &[e],
        mm(2.0),
        Continuation::Natural,
        Measure::AllAlong,
        &mut cx,
    )
    .unwrap();
    assert_eq!(counts(&sampled.body), (1, 4));
}

/// The same bump under an edge that carries the sheet's own knots (row PF6493): the offset is
/// made piece by piece between them, so stations fall on the bump and the moved edge follows
/// it. Built under Prove, where an edge proved off its surface is refused, and every one of
/// 40000 points of it (50 to each of the bump's knot spans) is within the tolerance of the
/// sheet under it, which rises past 4e-5.
#[test]
fn a_moved_edge_with_the_splines_knots_follows_the_bump_between_them() {
    let s = narrow_bump_sheet(1e-4);
    let b = box_face(&s, [0.0, 16.0], [0.0, 5.0]);
    let e = edge_through(&b, [8.0, 5.0, 0.0]);
    let grown = run(&b, &[e], 2.0).unwrap().body;
    assert_eq!(counts(&grown), (1, 4));
    full_clean(&grown);
    let edge = grown.edge(e).unwrap();
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("no curve");
    };
    let (mut worst, mut top) = (0.0_f64, 0.0_f64);
    for i in 0..=40_000 {
        let p = curve.point(interval.evaluate(f64::from(i) / 40_000.0));
        // the sheet's parameters are x and y
        let under = s.point(Point2::new(p.x, p.y));
        worst = worst.max((p.z - under.z).abs());
        top = top.max(under.z);
    }
    assert!(top > 4e-5, "{top}");
    assert!(worst <= doc().resolution().approx().mm(), "{worst}");
}

/// The slanted half cylinder's quarter x >= 0 (`u` 0 to 90 degrees), its top the slanted
/// ellipse's two rational quarters over [0, 1 + 1e-13] (or the reverse): the quarter knot at 1
/// lies 1e-13 from the edge's end, within the tolerance along it.
fn quarter_with_a_knot_at_its_end() -> Brep {
    use scx_brep::EdgeShape;
    use scx_nurbs::NurbsCurve;
    let half = slanted_half_cylinder();
    let cut = with_cx(|cx| {
        scx_boolean::trim_by(
            &half,
            scx_boolean::Tool::Surface(&plane([0.0, 0.0, 0.0], [1.0, 0.0, 0.0])),
            &[Point3::new(5.0, 5.0, 1.0)],
            cx,
        )
    })
    .unwrap()
    .body;
    let e = edge_through(
        &cut,
        [
            10.0 * FRAC_1_SQRT_2,
            10.0 * FRAC_1_SQRT_2,
            15.0 - 5.0 * FRAC_1_SQRT_2,
        ],
    );
    let r = FRAC_1_SQRT_2;
    let mut pts = vec![
        [10.0, 0.0, 15.0],
        [10.0, 10.0, 10.0],
        [0.0, 10.0, 10.0],
        [-10.0, 10.0, 10.0],
        [-10.0, 0.0, 15.0],
    ];
    let mut weights = vec![1.0, r, 1.0, r, 1.0];
    let edge = cut.edge(e).unwrap();
    let first = cut.vertex(edge.ends()[0]).unwrap().point();
    let interval = if first.distance(Point3::new(10.0, 0.0, 15.0)) < 1e-6 {
        scx_num::extent1d::Extent1d::new(0.0, 1.0 + 1e-13).unwrap()
    } else {
        pts.reverse();
        weights.reverse();
        scx_num::extent1d::Extent1d::new(1.0 - 1e-13, 2.0).unwrap()
    };
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let curve = NurbsCurve::new(knots, pts, Some(weights)).unwrap();
    let face = edge.fins().next().unwrap().face;
    let doc = doc();
    let mut draft = cut.edit();
    draft.edge_mut(e).unwrap().shape = EdgeShape::Curve {
        curve: scx_curve::Curve::Nurbs(curve.into()),
        interval,
    };
    let (mut budget, stop) = (
        scx_num::budget::Budget::unlimited(),
        scx_num::budget::Stop::new(),
    );
    draft
        .write_pcurves_fitting(face, &doc, scx_num::cert::Proofs::Prove, &mut budget, &stop)
        .unwrap();
    draft.finish(&doc).unwrap().0
}

/// Ported from the pin (`a_knot_at_an_edges_end_makes_no_piece`): the slanted cut's quarter
/// ([`quarter_with_a_knot_at_its_end`]), its top's knot 1e-13 from its end making no piece.
/// Moved 5 up it grows as half the slanted cut does (the end at 90 degrees has its normal
/// straight up: no corner piece there): half of 538.6268884 (`a_slanted_trimmed_top_...`),
/// one face of five edges (the arc, the two rulings, the carried end at x = 10, the new top),
/// Full clean.
#[test]
fn a_knot_at_an_edges_end_makes_no_piece() {
    let cut = quarter_with_a_knot_at_its_end();
    assert!(
        rel(total_area(&cut), 75.0 * PI - 50.0) < 1e-6,
        "{}",
        total_area(&cut)
    );
    let e = edge_through(
        &cut,
        [
            10.0 * FRAC_1_SQRT_2,
            10.0 * FRAC_1_SQRT_2,
            15.0 - 5.0 * FRAC_1_SQRT_2,
        ],
    );
    let grown = run(&cut, &[e], 5.0).unwrap().body;
    let a = total_area(&grown);
    assert!(rel(a, 0.5 * 538.626_888_4) < 1e-6, "{a}");
    assert_eq!(counts(&grown), (1, 5));
    full_clean(&grown);
}
