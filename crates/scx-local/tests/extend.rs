// Written for solidcorex. Apache-2.0.
//! `extend_sheet` (research 78 LO8): every truth re-derived in closed form. A plane's edge
//! moved out by `d` adds `L·d` to its area where its neighbours stand square to it; the
//! trapezoid's top meets its leaning sides at `x = 2 + 5/3` and `x = 4.5` (the pin's
//! `trim_extend.rs:847-848`); the other boxes and areas are the elementary geometry each test
//! names.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing
)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{
    class, doc, edge_through, mm, one_area, parabola_arc, parabola_sheet_to, plain, procedural_box,
    procedural_sheet, rel, round_blend, total_area, with_cx,
};
use scx_brep::op::Done;
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendRefusal, ExtendUnsupported, Extended, LocalCause, LocalError, LocalRefusal,
    extend_sheet,
};
use scx_make::{Bound, Span, extrude, face, sheet};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::{Cone, Cylinder, Sphere, Surface, Torus};

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

fn arc(c: [f64; 2], a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::arc(
        Point2::new(c[0], c[1]),
        Point2::new(a[0], a[1]),
        Point2::new(b[0], b[1]),
        Sense::Forward,
    )
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// The one-face plane sheet of `outer` and `holes` in z = 0.
fn plate(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Brep {
    let r = Region::new(outer, holes, doc().resolution()).unwrap();
    sheet(&[r], &plain(), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn run(
    b: &Brep,
    edges: &[EdgeId],
    d: f64,
    how: Continuation,
) -> Result<Done<Extended>, LocalError> {
    with_cx(|cx| extend_sheet(b, edges, mm(d), how, cx))
}

fn natural(b: &Brep, e: EdgeId, d: f64) -> Brep {
    run(b, &[e], d, Continuation::Natural)
        .unwrap_or_else(|err| panic!("{err}"))
        .body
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
        let p = v.point();
        for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            out[i] = out[i].min(c);
            out[i + 3] = out[i + 3].max(c);
        }
    }
    out
}

fn near_box(got: [f64; 6], want: [f64; 6]) -> bool {
    got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9)
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

fn refusal(e: LocalError) -> ExtendRefusal {
    match e {
        LocalError::Refused(LocalRefusal::Extend(r)) => r,
        other => panic!("not an extend refusal: {other:?}"),
    }
}

/// Each side of the 9 x 8 rectangle moves 5 out with its neighbours lengthened: the area is
/// `72 + L·5`, the edges and vertices the same four.
#[test]
fn a_rectangle_grows_on_the_side_of_its_edge() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    for (p, l, want) in [
        ([4.5, 0.0], 9.0, [0.0, -5.0, 9.0, 8.0]),
        ([9.0, 4.0], 8.0, [0.0, 0.0, 14.0, 8.0]),
        ([4.5, 8.0], 9.0, [0.0, 0.0, 9.0, 13.0]),
        ([0.0, 4.0], 8.0, [-5.0, 0.0, 9.0, 8.0]),
    ] {
        let e = edge_through(&b, [p[0], p[1], 0.0]);
        let out = natural(&b, e, 5.0);
        let want = [want[0], want[1], 0.0, want[2], want[3], 0.0];
        assert!(near_box(vbox(&out), want), "{p:?}: {:?}", vbox(&out));
        assert!(rel(total_area(&out), 72.0 + l * 5.0) < 1e-12, "{p:?}");
        assert_eq!(counts(&out), (1, 4, 4));
        assert_eq!(class(&out), Class::Sheet);
        let f = out.faces().next().unwrap();
        assert!(matches!(f.surface(), Surface::Plane(_)));
    }
    // The input is read only.
    assert!(rel(total_area(&b), 72.0) < 1e-12);
}

/// Two adjacent sides picked together meet at the moved corner: `(9 + 5)(8 + 5)`.
#[test]
fn two_picked_sides_meet_at_their_corner() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    let (r, t) = (
        edge_through(&b, [9.0, 4.0, 0.0]),
        edge_through(&b, [4.5, 8.0, 0.0]),
    );
    let out = run(&b, &[r, t], 5.0, Continuation::Natural).unwrap().body;
    assert!(near_box(vbox(&out), [0.0, 0.0, 0.0, 14.0, 13.0, 0.0]));
    assert!(rel(total_area(&out), 14.0 * 13.0) < 1e-12);
}

/// The trapezoid (0, 0)-(10, 0)-(7, 6)-(2, 6). Its sides are `x = y/3` and `x = 10 - y/2`:
/// the top moved to y = 11 meets them at `x = 11/3 = 2 + 5/3` and `x = 4.5` (the pin's
/// `trim_extend.rs:847-848`); the bottom moved to y = -5 at `x = -5/3` and `x = 12.5`. The
/// left side's outward normal is `(-3, 1)/√10`: moved 5 it is `x = y/3 - 5√10/3`; the right
/// side's is `(2, 1)/√5`: `x = 10 - y/2 + 5√5/2`.
#[test]
fn a_trapezoid_s_sides_are_carried_along() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let out = natural(&b, top, 5.0);
    let mut xs: Vec<f64> = out
        .vertices()
        .map(scx_brep::Vertex::point)
        .filter(|p| (p.y - 11.0).abs() < 1e-9)
        .map(|p| p.x)
        .collect();
    xs.sort_by(f64::total_cmp);
    assert_eq!(xs.len(), 2, "{xs:?}");
    assert!((xs[0] - (2.0 + 5.0 / 3.0)).abs() < 1e-9, "{xs:?}");
    assert!((xs[1] - 4.5).abs() < 1e-9, "{xs:?}");
    // The new trapezoid: bottom 10, top 4.5 - 11/3, height 11.
    let want = (10.0 + (4.5 - 11.0 / 3.0)) / 2.0 * 11.0;
    assert!(rel(total_area(&out), want) < 1e-12);
    let s10 = 10f64.sqrt();
    let s5 = 5f64.sqrt();
    for (p, want) in [
        ([5.0, 0.0], [-5.0 / 3.0, -5.0, 12.5, 6.0]),
        ([1.0, 3.0], [-5.0 * s10 / 3.0, 0.0, 10.0, 6.0]),
        ([8.5, 3.0], [0.0, 0.0, 10.0 + 5.0 * s5 / 2.0, 6.0]),
    ] {
        let e = edge_through(&b, [p[0], p[1], 0.0]);
        let out = natural(&b, e, 5.0);
        let want = [want[0], want[1], 0.0, want[2], want[3], 0.0];
        assert!(near_box(vbox(&out), want), "{p:?}: {:?}", vbox(&out));
        assert_eq!(counts(&out), (1, 4, 4));
    }
}

/// Moved 7, the trapezoid's top would pass y = 12, where its sides cross: refused.
#[test]
fn sides_that_cross_before_the_distance_are_refused() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let e = run(&b, &[top], 7.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::Flips(_)));
}

/// The arched sheet: (0, 0)-(10, 0), up x = 10 to (10, 5), the quarter circle about (5, 0) of
/// radius `5√2` over to (0, 5), down x = 0. Its arc moved 5 out is the circle of radius
/// `R = 5√2 + 5`; the sides meet it at `y = √(R² - 25) = √(50 + 50√2)`; the area under it
/// is `5√(R² - 25) + R² asin(5/R)`. Its bottom moved down 5 adds `10·5`.
#[test]
fn an_arc_is_offset_and_its_neighbours_meet_it() {
    let r0 = 5.0 * 2f64.sqrt();
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 5.0]),
            arc([5.0, 0.0], [10.0, 5.0], [0.0, 5.0]),
            line([0.0, 5.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let top = edge_through(&b, [5.0, r0, 0.0]);
    let out = natural(&b, top, 5.0);
    let big = r0 + 5.0;
    let h = (50.0 + 50.0 * 2f64.sqrt()).sqrt();
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 10.0, h, 0.0]),
        "{:?}",
        vbox(&out)
    );
    edge_through(&out, [5.0, big, 0.0]);
    let want = 5.0 * (big * big - 25.0).sqrt() + big * big * fmath::asin(5.0 / big);
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} vs {want}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    let under = 5.0 * (r0 * r0 - 25.0).sqrt() + r0 * r0 * fmath::asin(5.0 / r0);
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(near_box(vbox(&out), [0.0, -5.0, 0.0, 10.0, 5.0, 0.0]));
    assert!(rel(total_area(&out), under + 50.0) < 1e-12);
}

/// The half circle of radius 5 about (5, 5) on the 10 x 5 box: moved 5 it is the circle of
/// radius 10, met by the sides at `y = 5 + √(100 - 25) = 5 + 5√3`. Its side x = 0 is
/// refused: the arc leaves (0, 5) along x = 0, so its end tangent never meets the moved side.
#[test]
fn a_half_arch_grows_and_its_side_is_refused() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 5.0]),
            arc([5.0, 5.0], [10.0, 5.0], [0.0, 5.0]),
            line([0.0, 5.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let top = edge_through(&b, [5.0, 10.0, 0.0]);
    let out = natural(&b, top, 5.0);
    let h = 5.0 + 5.0 * 3f64.sqrt();
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 10.0, h, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    let side = edge_through(&b, [0.0, 2.5, 0.0]);
    let e = run(&b, &[side], 5.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::NeverMeets(_)));
}

/// The quarter disc of radius 10: its bottom moved down 5 keeps the arc and adds a straight
/// edge along the arc's tangent at (10, 0) down to (10, -5). The area is `25π + 10·5`.
#[test]
fn a_curved_neighbour_gets_an_edge_along_its_tangent() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            arc([0.0, 0.0], [10.0, 0.0], [0.0, 10.0]),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(
        near_box(vbox(&out), [0.0, -5.0, 0.0, 10.0, 10.0, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    edge_through(&out, [10.0, -2.5, 0.0]);
    assert!(rel(total_area(&out), 25.0 * PI + 50.0) < 1e-12);
    assert_eq!(class(&out), Class::Sheet);
}

/// A disc's circle moved out is the larger disc; a hole's circle moved out of the face
/// shrinks toward its centre, and past it is refused.
#[test]
fn circles_grow_and_holes_shrink() {
    let disc = plate(
        vec![Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward)],
        vec![],
    );
    let e = edge_through(&disc, [5.0, 0.0, 0.0]);
    let out = natural(&disc, e, 3.0);
    assert!(rel(total_area(&out), 64.0 * PI) < 1e-12);
    let holed = plate(
        polygon(&[[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]]),
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            2.0,
            Sense::Reversed,
        )]],
    );
    let hole = edge_through(&holed, [2.0, 0.0, 0.0]);
    let out = natural(&holed, hole, 1.0);
    assert!(rel(total_area(&out), 400.0 - PI) < 1e-12);
    let e = run(&holed, &[hole], 3.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::PastCentre(_)));
}

/// On a plane every continuation is the plane itself.
#[test]
fn every_continuation_of_a_plane_is_the_same() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let base = natural(&b, top, 5.0);
    for how in [Continuation::Tangent, Continuation::Curvature] {
        let out = run(&b, &[top], 5.0, how).unwrap().body;
        assert_eq!(vbox(&out), vbox(&base));
        assert_eq!(total_area(&out), total_area(&base));
    }
}

/// The quarter cylinder of radius 10 and height 20, its top arc moved up 5: height 25, area
/// `(π/2)·10·25 = 125π`.
#[test]
fn a_quarter_cylinder_grows_along_its_axis() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let u = PI / 2.0 * r;
    let rect = polygon(&[[0.0, 0.0], [u, 0.0], [u, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let m = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc())).unwrap();
    let h = 0.5f64.sqrt() * r;
    let top = edge_through(&m.body, [h, h, 20.0]);
    let out = natural(&m.body, top, 5.0);
    assert!(
        rel(total_area(&out), 125.0 * PI) < 1e-12,
        "{}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    assert!((vbox(&out)[5] - 25.0).abs() < 1e-9);
}

/// The arch on legs: the profile (5, -5) up to (5, 0), the half circle of radius 5 about the
/// origin to (-5, 0), down to (-5, -5), extruded 10 with the caps and the closing wall taken
/// away. Three faces, 3 + 3 boundary edges along the profile, 2 outer sides, 2 seams.
fn legs_arch() -> Brep {
    let outer = vec![
        line([5.0, -5.0], [5.0, 0.0]),
        arc([0.0, 0.0], [5.0, 0.0], [-5.0, 0.0]),
        line([-5.0, 0.0], [-5.0, -5.0]),
        line([-5.0, -5.0], [5.0, -5.0]),
    ];
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let m = extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let gone = [m.faces.start, m.faces.end, m.faces.walls[0][3]];
    with_cx(|cx| scx_local::remove_faces(&m.body, &gone, cx))
        .unwrap()
        .done
        .body
}

/// Extended 5 at its top from the arc's edge or a leg's, the whole top rises to z = 15:
/// the area is `1.5 (2·50 + 50π)`, the counts kept. A leg's outer side moved 5 adds `10·5`.
#[test]
fn the_whole_top_of_an_arch_rises_from_any_pick() {
    let b = legs_arch();
    assert_eq!(counts(&b), (3, 10, 8));
    let a0 = 100.0 + 50.0 * PI;
    assert!(rel(total_area(&b), a0) < 1e-12);
    let w = 0.5f64.sqrt() * 5.0;
    for through in [[w, w, 10.0], [5.0, -2.5, 10.0], [-5.0, -2.5, 10.0]] {
        let e = edge_through(&b, through);
        let out = natural(&b, e, 5.0);
        assert_eq!(counts(&out), (3, 10, 8), "{through:?}");
        for v in out.vertices() {
            let z = v.point().z;
            assert!(
                z.abs() < 1e-9 || (z - 15.0).abs() < 1e-9,
                "{through:?}: z {z}"
            );
        }
        assert!(rel(total_area(&out), 1.5 * a0) < 1e-12, "{through:?}");
        assert_eq!(class(&out), Class::Sheet);
    }
    let side = edge_through(&b, [5.0, -5.0, 5.0]);
    let out = natural(&b, side, 5.0);
    assert!(rel(total_area(&out), a0 + 50.0) < 1e-12);
    assert!(
        near_box(vbox(&out), [-5.0, -10.0, 0.0, 5.0, 0.0, 10.0]),
        "{:?}",
        vbox(&out)
    );
}

#[test]
fn bad_distances_and_edges_are_refused() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    let e = edge_through(&b, [4.5, 0.0, 0.0]);
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let err = run(&b, &[e], d, Continuation::Natural).unwrap_err();
        assert_eq!(refusal(err), ExtendRefusal::NotPositive, "{d}");
    }
    let err = run(&b, &[e], 1e-9, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::BelowResolution);
    let err = run(&b, &[], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NoEdges);
    let err = run(&b, &[e, e], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::Repeated(e));
    let arch = legs_arch();
    let seam = edge_through(&arch, [5.0, 0.0, 5.0]);
    let err = run(&arch, &[seam], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NotBoundary(seam));
    let far = arch.edges().map(scx_brep::Edge::id).max().unwrap();
    let err = run(&b, &[far], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NoEdge(far));
}

/// The face of `s` over STEP's angles (or heights) `[u0, u1] x [v0, v1]`.
fn patch(s: &Surface, u: [f64; 2], v: [f64; 2]) -> Brep {
    let step = |a: f64, b: f64| -> Point2 {
        match s {
            Surface::Cone(k) => k.from_step(Point2::new(a, b)),
            Surface::Sphere(k) => k.from_step(Point2::new(a, b)),
            Surface::Torus(k) => k.from_step(Point2::new(a, b)),
            _ => panic!("not a patch kind"),
        }
    };
    let (lo, hi) = (step(u[0], v[0]), step(u[1], v[1]));
    let bx = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
    face(s, &Bound::Box(bx), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The quarter cylinder of radius 10 and height 20, its ruling at angle 0 turned out by
/// `5/10` rad: the area `10·(π/2 + 0.5)·20`, the ruling at angle `-0.5`. Turned by 5 rad the
/// arcs would close over themselves: refused.
#[test]
fn a_ruling_turns_round_its_cylinder() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let u = PI / 2.0 * r;
    let rect = polygon(&[[0.0, 0.0], [u, 0.0], [u, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let m = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc())).unwrap();
    let ruling = edge_through(&m.body, [r, 0.0, 10.0]);
    let out = natural(&m.body, ruling, 5.0);
    let want = r * (PI / 2.0 + 0.5) * 20.0;
    assert!(rel(total_area(&out), want) < 1e-12, "{}", total_area(&out));
    assert_eq!(counts(&out), (1, 4, 4));
    let (c, s) = (fmath::cos(-0.5), fmath::sin(-0.5));
    edge_through(&out, [r * c, r * s, 7.0]);
    assert_eq!(class(&out), Class::Sheet);
    let err = run(&m.body, &[ruling], 50.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
}

/// A quarter of the cone of radius 10 at height 0 opening at 30 degrees, heights 0 to 10.
/// The top parallel moved 4 along the generators rises `4·cos 30°`; the area is the quarter
/// frustum's `(π/4)(r0 + r1)·slant`. The bottom one moved 25 passes the apex (20 down the
/// generator): refused.
#[test]
fn a_cone_s_parallel_moves_along_its_generators() {
    let a = PI / 6.0;
    let k = fmath::tan(a);
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 10.0]);
    let rad = |v: f64| 10.0 + k * v;
    let top = edge_through(&b, [0.0, rad(10.0), 10.0]);
    let out = natural(&b, top, 4.0);
    let v1 = 10.0 + 4.0 * fmath::cos(a);
    let want = PI / 4.0 * (rad(0.0) + rad(v1)) * v1 / fmath::cos(a);
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} {want}",
        total_area(&out)
    );
    assert!((vbox(&out)[5] - v1).abs() < 1e-9);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let bottom = edge_through(&b, [0.0, 10.0, 0.0]);
    let err = run(&b, &[bottom], 25.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::PastCentre(bottom));
}

/// The quarter cone above, its ruling at angle 0 grown by 2: the pin's box extension, the
/// length across measured at the side's middle (height 5, radius `rad(5)`), so the face
/// turns by `2 / rad(5)` and its area is that sector's frustum `(θ/2)(r0 + r1)·slant`. The
/// new ruling is at the turned angle. Grown 100 (past a whole turn at the middle): refused.
#[test]
fn a_cone_s_ruling_turns_by_the_length_across_its_middle() {
    let a = PI / 6.0;
    let k = fmath::tan(a);
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 10.0]);
    let rad = |v: f64| 10.0 + k * v;
    let ruling = edge_through(&b, [rad(5.0), 0.0, 5.0]);
    let out = natural(&b, ruling, 2.0);
    let turn = 2.0 / rad(5.0);
    let want = (PI / 2.0 + turn) / 2.0 * (rad(0.0) + rad(10.0)) * 10.0 / fmath::cos(a);
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} {want}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let (c, s) = (fmath::cos(-turn), fmath::sin(-turn));
    edge_through(&out, [rad(5.0) * c, rad(5.0) * s, 5.0]);
    let err = run(&b, &[ruling], 100.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
}

/// The cap of the sphere of radius 4 above latitude 30 degrees (a seam, a pole) grown by 0.8
/// down its meridians: latitude `π/6 - 0.2`, area `2πR²(1 - sin lat)`. Grown past the far
/// pole: refused.
#[test]
fn a_sphere_s_cap_grows_down_its_meridians() {
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let b = patch(&sphere, [0.0, 2.0 * PI], [PI / 6.0, PI / 2.0]);
    let rim = edge_through(&b, [r * fmath::cos(PI / 6.0), 0.0, r * 0.5]);
    let out = natural(&b, rim, 0.8);
    let lat = PI / 6.0 - 0.2;
    let want = 2.0 * PI * r * r * (1.0 - fmath::sin(lat));
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} {want}",
        total_area(&out)
    );
    assert!((vbox(&out)[2] - r * fmath::sin(lat)).abs() < 1e-9);
    assert_eq!(counts(&out), counts(&b));
    assert_eq!(class(&out), Class::Sheet);
    let err = run(&b, &[rim], 4.0 * PI, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::PastCentre(rim));
}

/// The sphere of radius 4 between longitudes 0 and π/2 and latitudes 0 and π/3, its
/// meridian at longitude 0 grown by 1: the pin's box extension, the length across measured
/// at the side's middle (latitude π/6, on the parallel of radius `4 cos π/6`), so the face
/// turns by `1 / (4 cos π/6)` and its area is `θ·R²·sin(π/3)`. Grown 100: refused.
#[test]
fn a_sphere_s_meridian_turns_by_the_length_across_its_middle() {
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let b = patch(&sphere, [0.0, PI / 2.0], [0.0, PI / 3.0]);
    let at = |lon: f64, lat: f64| {
        let (cl, sl) = (fmath::cos(lat), fmath::sin(lat));
        [r * cl * fmath::cos(lon), r * cl * fmath::sin(lon), r * sl]
    };
    let meridian = edge_through(&b, at(0.0, 0.4));
    let out = natural(&b, meridian, 1.0);
    let turn = 1.0 / (r * fmath::cos(PI / 6.0));
    let want = (PI / 2.0 + turn) * r * r * fmath::sin(PI / 3.0);
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} {want}",
        total_area(&out)
    );
    assert_eq!(counts(&out), counts(&b));
    assert_eq!(class(&out), Class::Sheet);
    edge_through(&out, at(-turn, 0.4));
    let err = run(&b, &[meridian], 100.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
}

/// Rulings and meridians turned past half a turn, and a meridian just under and just over
/// one: the plane through the axis and the turned curve cuts the sides in two places each,
/// and past half a turn the one on the axis's far side is passed on the way. Each area is the turned angle's sector, the length across measured at the edge's
/// middle: a sphere's `θ·R²·(sin v1 - sin v0)`, a cone's `(θ/2)(r0 + r1)·slant`, a cylinder's
/// `θ·r·h`, a torus's `θ·r·[R w + r sin w]`.
#[test]
fn a_side_turned_past_half_a_turn_ends_on_the_turned_curve() {
    let grown = |b: &Brep, at: [f64; 3], d: f64, want: f64, to: [f64; 3]| {
        let out = natural(b, edge_through(b, at), d);
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-12, "{d}: {got} {want}");
        assert_eq!(counts(&out), counts(b));
        assert_eq!(class(&out), Class::Sheet);
        edge_through(&out, to);
    };
    let round = |rho: f64, turn: f64, z: f64| [rho * fmath::cos(turn), -rho * fmath::sin(turn), z];
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let b = patch(&sphere, [0.0, PI / 2.0], [0.0, PI / 3.0]);
    let (rho, z) = (r * fmath::cos(0.4), r * fmath::sin(0.4));
    // half a turn is 10.8828 across; the area is 21.7656 + 4 d
    for (d, past) in [(10.8, false), (11.0, true), (12.0, true), (16.0, true)] {
        let turn = d / (r * fmath::cos(PI / 6.0));
        assert_eq!(turn > PI, past);
        let want = (PI / 2.0 + turn) * r * r * fmath::sin(PI / 3.0);
        grown(&b, [rho, 0.0, z], d, want, round(rho, turn, z));
    }
    let a = PI / 6.0;
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 10.0]);
    let rad = |v: f64| 10.0 + fmath::tan(a) * v;
    let turn = 60.0 / rad(5.0);
    let want = (PI / 2.0 + turn) / 2.0 * (rad(0.0) + rad(10.0)) * 10.0 / fmath::cos(a);
    let (at, to) = ([rad(4.0), 0.0, 4.0], round(rad(4.0), turn, 4.0));
    grown(&b, at, 60.0, want, to);
    let b = quarter_cylinder();
    let want = 10.0 * (PI / 2.0 + 4.0) * 20.0;
    grown(&b, [10.0, 0.0, 9.0], 40.0, want, round(10.0, 4.0, 9.0));
    let torus = Surface::Torus(Torus::new(plain(), mm(10.0), mm(2.0), Sense::Forward).unwrap());
    let w = PI / 4.0;
    let b = patch(&torus, [0.0, PI / 2.0], [0.0, w]);
    let turn = 45.0 / (10.0 + 2.0 * fmath::cos(w / 2.0));
    let want = (PI / 2.0 + turn) * 2.0 * (10.0 * w + 2.0 * fmath::sin(w));
    let (rho, z) = (10.0 + 2.0 * fmath::cos(0.3), 2.0 * fmath::sin(0.3));
    grown(&b, [rho, 0.0, z], 45.0, want, round(rho, turn, z));
}

/// The cylinder of radius 10 between angles 0 and π/2 and heights 0 and 20.
fn quarter_cylinder() -> Brep {
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(10.0), Sense::Forward).unwrap());
    let u = PI / 2.0 * 10.0;
    let rect = polygon(&[[0.0, 0.0], [u, 0.0], [u, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// A ruling or meridian and the parallel beside it, both picked, the first turned past a
/// quarter turn and past half of one: the corner is on the turned curve, though the far side
/// of the axis is nearer to where it was. The areas are the closed forms of
/// [`a_side_turned_past_half_a_turn_ends_on_the_turned_curve`] with the parallel moved too.
#[test]
fn a_corner_of_two_picked_edges_turns_with_the_ruling() {
    let grown = |b: &Brep, picks: [[f64; 3]; 2], d: f64, want: f64| {
        let picks = picks.map(|p| edge_through(b, p));
        let out = run(b, &picks, d, Continuation::Natural)
            .unwrap_or_else(|err| panic!("{d}: {err}"))
            .body;
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-12, "{d}: {got} {want}");
        assert_eq!(counts(&out), counts(b));
        assert_eq!(class(&out), Class::Sheet);
    };
    let b = quarter_cylinder();
    let h = 10.0 * fmath::cos(PI / 4.0);
    for d in [25.0, 40.0] {
        let want = 10.0 * (PI / 2.0 + d / 10.0) * (20.0 + d);
        grown(&b, [[10.0, 0.0, 9.0], [h, h, 20.0]], d, want);
    }
    let picks = [[10.0, 0.0, 9.0], [h, h, 20.0]].map(|p| edge_through(&b, p));
    let err = run(&b, &picks, 48.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
    let a = PI / 6.0;
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 10.0]);
    let rad = |v: f64| 10.0 + fmath::tan(a) * v;
    let h = rad(10.0) * fmath::cos(PI / 4.0);
    for d in [30.0, 45.0] {
        let v1 = 10.0 + d * fmath::cos(a);
        let turned = PI / 2.0 + d / rad(5.0);
        let want = turned / 2.0 * (rad(0.0) + rad(v1)) * v1 / fmath::cos(a);
        grown(&b, [[rad(4.0), 0.0, 4.0], [h, h, 10.0]], d, want);
    }
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let b = patch(&sphere, [0.0, PI / 2.0], [1.2, 1.4]);
    let h = r * fmath::cos(1.2) * fmath::cos(PI / 4.0);
    let meridian = [r * fmath::cos(1.25), 0.0, r * fmath::sin(1.25)];
    for d in [2.5, 4.0] {
        let turned = PI / 2.0 + d / (r * fmath::cos(1.3));
        let want = turned * r * r * (fmath::sin(1.4) - fmath::sin(1.2 - d / r));
        grown(&b, [meridian, [h, h, r * fmath::sin(1.2)]], d, want);
    }
}

/// A sphere's octant and a quarter cone from its apex, both sides that meet at the pole or the
/// apex picked: not taken yet, and refused at that vertex.
#[test]
fn two_picked_edges_meeting_at_a_pole_or_an_apex_are_refused_there() {
    let q = PI / 2.0;
    let (r, k) = (4.0, fmath::tan(PI / 6.0));
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), PI / 6.0, Sense::Forward).unwrap());
    let (c, s) = (r * fmath::cos(0.7), r * fmath::sin(0.7));
    for (b, picks, tip) in [
        (
            patch(&sphere, [0.0, q], [0.0, q]),
            [[c, 0.0, s], [0.0, c, s]],
            r,
        ),
        (
            patch(&cone, [0.0, q], [-10.0 / k, 0.0]),
            [[4.0, 0.0, -6.0 / k], [0.0, 4.0, -6.0 / k]],
            -10.0 / k,
        ),
    ] {
        let picks = picks.map(|p| edge_through(&b, p));
        for d in [1.0, 4.0] {
            let err = run(&b, &picks, d, Continuation::Natural).unwrap_err();
            let LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::Vertex(v))) = err
            else {
                panic!("{d}: {err:?}")
            };
            let at = b.vertex(v).unwrap().point();
            assert!(at.distance(Point3::new(0.0, 0.0, tip)) < 1e-9, "{at:?}");
        }
    }
}

/// Quarter patches of a cone and a sphere that lie across the seam of their parallels'
/// parameter, on either side of the surface, each ruling or meridian turned in turn: the
/// parallels, one run with its curve and one against it, grow over the seam by the turn.
#[test]
fn a_parallel_across_its_seam_grows_its_own_way_round() {
    let q = PI / 2.0;
    let a = PI / 6.0;
    let rad = |v: f64| 10.0 + fmath::tan(a) * v;
    // the point at STEP's `(u, v)`, on a reversed surface too
    let at = |s: &Surface, u: f64, v: f64| {
        let uv = match s {
            Surface::Cone(k) => k.from_step(Point2::new(u, v)),
            Surface::Sphere(k) => k.from_step(Point2::new(u, v)),
            _ => panic!("not a patch kind"),
        };
        let p = s.point(uv);
        [p.x, p.y, p.z]
    };
    for sense in [Sense::Forward, Sense::Reversed] {
        let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, sense).unwrap());
        let ball = Surface::Sphere(Sphere::new(plain(), mm(4.0), sense).unwrap());
        let frustum = 0.5 * (rad(0.0) + rad(10.0)) * 10.0 / fmath::cos(a);
        let zone = 16.0 * fmath::sin(PI / 3.0);
        for (s, top, v, radius, strip) in [
            (&cone, 10.0, 4.0, rad(5.0), frustum),
            (&ball, PI / 3.0, 0.4, 4.0 * fmath::cos(PI / 6.0), zone),
        ] {
            for lon in [-q / 2.0, 0.0, 3.5 * q] {
                let b = patch(s, [lon, lon + q], [0.0, top]);
                for (end, way) in [(lon, -1.0), (lon + q, 1.0)] {
                    for by in [0.3, 2.0, 4.0] {
                        let what = format!("{sense:?} {lon} {end} {by}");
                        let out = natural(&b, edge_through(&b, at(s, end, v)), by * radius);
                        let (got, want) = (total_area(&out), (q + by) * strip);
                        assert!(rel(got, want) < 1e-12, "{what}: {got} {want}");
                        edge_through(&out, at(s, end + way * by, v));
                        assert_eq!(counts(&out), counts(&b), "{what}");
                        assert_eq!(class(&out), Class::Sheet, "{what}");
                    }
                }
            }
        }
    }
}

/// A steep meridian and a flat cone's ruling turned nearly half a turn point back against
/// where they ran, and still run from the same end: the areas are the closed forms above.
#[test]
fn a_flat_ruling_turned_across_the_axis_keeps_its_way() {
    let r = 4.0;
    let sphere = Surface::Sphere(Sphere::new(plain(), mm(r), Sense::Forward).unwrap());
    let (v0, v1) = (PI / 3.0, 5.0 * PI / 12.0);
    let b = patch(&sphere, [0.0, PI / 2.0], [v0, v1]);
    let meridian = edge_through(&b, [r * fmath::cos(1.1), 0.0, r * fmath::sin(1.1)]);
    let out = natural(&b, meridian, 4.5);
    let turned = PI / 2.0 + 4.5 / (r * fmath::cos(0.5 * (v0 + v1)));
    let want = turned * r * r * (fmath::sin(v1) - fmath::sin(v0));
    let got = total_area(&out);
    assert!(rel(got, want) < 1e-12, "{got} {want}");
    assert_eq!(class(&out), Class::Sheet);
    let a = 7.0 * PI / 18.0;
    let cone = Surface::Cone(Cone::new(plain(), mm(10.0), a, Sense::Forward).unwrap());
    let b = patch(&cone, [0.0, PI / 2.0], [0.0, 2.0]);
    let rad = |v: f64| 10.0 + fmath::tan(a) * v;
    let out = natural(&b, edge_through(&b, [rad(0.8), 0.0, 0.8]), 38.0);
    let turned = PI / 2.0 + 38.0 / rad(1.0);
    let want = turned / 2.0 * (rad(0.0) + rad(2.0)) * 2.0 / fmath::cos(a);
    let got = total_area(&out);
    assert!(rel(got, want) < 1e-12, "{got} {want}");
    assert_eq!(class(&out), Class::Sheet);
}

/// A quarter of the torus of radii 10 and 2, its tube angles 0 to π/4. The parallel at π/4
/// moved 1 round the tube goes to `π/4 + 0.5` (a cylinder for its wall), the one at 0 moved
/// 0.6 to `-0.3` (a plane, which meets the torus twice more): the area is
/// `(π/2)·r·[R w + r sin w]` over the new angles. Moved 12 the meridians would close over
/// themselves: refused.
#[test]
fn a_torus_s_parallels_move_round_its_tube() {
    let (big, r) = (10.0, 2.0);
    let torus = Surface::Torus(Torus::new(plain(), mm(big), mm(r), Sense::Forward).unwrap());
    let b = patch(&torus, [0.0, PI / 2.0], [0.0, PI / 4.0]);
    let ring = |w: f64| big + r * fmath::cos(w);
    let area =
        |w0: f64, w1: f64| PI / 2.0 * r * (big * (w1 - w0) + r * (fmath::sin(w1) - fmath::sin(w0)));
    let upper = edge_through(&b, [ring(PI / 4.0), 0.0, r * fmath::sin(PI / 4.0)]);
    let lower = edge_through(&b, [ring(0.0), 0.0, 0.0]);
    let out = natural(&b, upper, 1.0);
    let w1 = PI / 4.0 + 0.5;
    assert!(
        rel(total_area(&out), area(0.0, w1)) < 1e-12,
        "{}",
        total_area(&out)
    );
    assert!((vbox(&out)[5] - r * fmath::sin(w1)).abs() < 1e-9);
    assert_eq!(class(&out), Class::Sheet);
    let out = natural(&b, lower, 0.6);
    assert!(
        rel(total_area(&out), area(-0.3, PI / 4.0)) < 1e-12,
        "{}",
        total_area(&out)
    );
    assert!((vbox(&out)[2] - r * fmath::sin(-0.3)).abs() < 1e-9);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let both = run(&b, &[upper, lower], 0.6, Continuation::Natural)
        .unwrap()
        .body;
    assert!(rel(total_area(&both), area(-0.3, PI / 4.0 + 0.3)) < 1e-12);
    let err = run(&b, &[upper], 12.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
}

/// The quarter torus above, its meridian at angle 0 grown by 1: the pin's box extension, the
/// length across measured at the side's middle (tube angle π/8, on the parallel of radius
/// `ring(π/8)`), so the face turns by `1 / ring(π/8)` round the axis and its area is
/// `θ·r·[R w + r sin w]` over the tube angles. Grown 100: refused.
#[test]
fn a_torus_s_meridian_turns_by_the_length_across_its_middle() {
    let (big, r) = (10.0, 2.0);
    let torus = Surface::Torus(Torus::new(plain(), mm(big), mm(r), Sense::Forward).unwrap());
    let b = patch(&torus, [0.0, PI / 2.0], [0.0, PI / 4.0]);
    let ring = |w: f64| big + r * fmath::cos(w);
    let meridian = edge_through(&b, [ring(0.3), 0.0, r * fmath::sin(0.3)]);
    let out = natural(&b, meridian, 1.0);
    let turn = 1.0 / ring(PI / 8.0);
    let w1 = PI / 4.0;
    let want = (PI / 2.0 + turn) * r * (big * w1 + r * fmath::sin(w1));
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} {want}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let (c, s) = (fmath::cos(-turn), fmath::sin(-turn));
    edge_through(&out, [ring(0.3) * c, ring(0.3) * s, r * fmath::sin(0.3)]);
    let err = run(&b, &[meridian], 100.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(err), ExtendRefusal::Wraps(_)));
}

/// The J: a square with a cut-out whose lower arm turns up to a tip `(2, 5)-(0, 5)`. The tip
/// moved up 2 adds `2·2` to the area `100 - 42`; moved up 4 its sides run into the upper arm
/// (`y = 8`): the loop crosses itself and is refused.
#[test]
fn a_tip_grown_into_its_own_face_is_refused() {
    let b = plate(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 8.0],
            [8.0, 8.0],
            [8.0, 2.0],
            [2.0, 2.0],
            [2.0, 5.0],
            [0.0, 5.0],
        ]),
        vec![],
    );
    assert!(rel(total_area(&b), 58.0) < 1e-12);
    let tip = edge_through(&b, [1.0, 5.0, 0.0]);
    let out = natural(&b, tip, 2.0);
    assert!(rel(total_area(&out), 62.0) < 1e-12);
    let e = run(&b, &[tip], 4.0, Continuation::Natural).unwrap_err();
    let r = refusal(e.clone());
    assert!(matches!(r, ExtendRefusal::Crosses(_)), "{e:?}");
}

/// The J of the test above in the uv of the cylinder of radius 10: the tip (an arc of angle
/// `θ`) moved up 2 adds `2·10·θ`; moved up 4 it crosses the upper arm, and the face's uv
/// loop is refused as the plane's is.
#[test]
fn a_tip_grown_into_its_own_cylinder_face_is_refused() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let j = polygon(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [0.0, 8.0],
        [8.0, 8.0],
        [8.0, 2.0],
        [2.0, 2.0],
        [2.0, 5.0],
        [0.0, 5.0],
    ]);
    let region = Region::new(j, vec![], doc().resolution()).unwrap();
    let b = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let tip = edge_through(&b, [r * fmath::cos(0.1), r * fmath::sin(0.1), 5.0]);
    let out = natural(&b, tip, 2.0);
    let EdgeShape::Curve { interval, .. } = &b.edge(tip).unwrap().geometry().shape else {
        panic!("collapsed tip");
    };
    let grown = total_area(&b) + 2.0 * r * (interval.max() - interval.min());
    assert!(rel(total_area(&out), grown) < 1e-12, "{}", total_area(&out));
    let e = run(&b, &[tip], 4.0, Continuation::Natural).unwrap_err();
    assert_eq!(
        refusal(e),
        ExtendRefusal::Crosses(b.faces().next().unwrap().id())
    );
}

fn cubic(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> Segment {
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    Segment::cubic(p(a), p(b), p(c), p(d))
}

/// How far `p` lies from edge `e`'s curve of `b`.
fn off(b: &Brep, e: EdgeId, p: Point3) -> f64 {
    let EdgeShape::Curve { curve, .. } = &b.edge(e).unwrap().geometry().shape else {
        panic!("no curve");
    };
    curve
        .invert_within(p, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .foot()
        .distance
}

/// Points along each edge of `b` that is none of `old`'s, at its interval's quarters.
fn new_points(b: &Brep, old: &Brep) -> Vec<Point3> {
    let mut out = Vec::new();
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
            continue;
        };
        let mid = curve.point(interval.mid());
        if old.edges().any(|o| {
            let EdgeShape::Curve {
                curve: c,
                interval: i,
            } = &o.geometry().shape
            else {
                return false;
            };
            c.invert_within(mid, None, &mut Budget::unlimited(), &Stop::new())
                .is_ok_and(|f| {
                    let f = f.foot();
                    f.distance < 1e-9 && f.at >= i.min() - 1e-9 && f.at <= i.max() + 1e-9
                })
        }) {
            continue;
        }
        for k in 1..4 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0;
            out.push(curve.point(t));
        }
    }
    out
}

/// The 9-wide plate whose bottom is the cubic bowing down to `y = -1.5`, its bottom moved
/// down 2 (the pin's spline route: the edge to its offset in the plane, the vertical sides
/// lengthened to meet it): the new corners and the new bottom lie 2 from the old cubic, and
/// the plate is one face of four edges.
#[test]
fn a_cubic_edge_moves_to_its_offset() {
    let b = plate(
        vec![
            cubic([0.0, 0.0], [3.0, -2.0], [6.0, -2.0], [9.0, 0.0]),
            line([9.0, 0.0], [9.0, 8.0]),
            line([9.0, 8.0], [0.0, 8.0]),
            line([0.0, 8.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [4.5, -1.5, 0.0]);
    let out = natural(&b, bottom, 2.0);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let tol = doc().resolution().xsect().mm();
    let moved = new_points(&out, &b);
    assert!(moved.len() >= 3, "{moved:?}");
    for p in moved {
        let d = off(&b, bottom, p);
        assert!((d - 2.0).abs() <= 0.1 * tol, "{p:?}: {d}");
    }
    for v in out.vertices() {
        let p = v.point();
        if p.y < -1e-9 {
            assert!((off(&b, bottom, p) - 2.0).abs() <= 0.1 * tol, "{p:?}");
            assert!(p.x.abs() < 1e-9 || (p.x - 9.0).abs() < 1e-9, "{p:?}");
        }
    }
    assert!(total_area(&out) > total_area(&b) + 2.0 * 9.0);
}

/// A cubic whose control points lie on its chord is that line: it moves as the line does,
/// and the plate grows by exactly `9·5`.
#[test]
fn a_straight_cubic_moves_as_its_line() {
    let b = plate(
        vec![
            cubic([0.0, 0.0], [3.0, 0.0], [6.0, 0.0], [9.0, 0.0]),
            line([9.0, 0.0], [9.0, 8.0]),
            line([9.0, 8.0], [0.0, 8.0]),
            line([0.0, 8.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [4.5, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(
        near_box(vbox(&out), [0.0, -5.0, 0.0, 9.0, 8.0, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert!(rel(total_area(&out), 72.0 + 45.0) < 1e-12);
    assert_eq!(counts(&out), (1, 4, 4));
    // A straight cubic side is lengthened as its line too.
    let b2 = plate(
        vec![
            line([0.0, 0.0], [9.0, 0.0]),
            cubic([9.0, 0.0], [9.0, 2.0], [9.0, 6.0], [9.0, 8.0]),
            line([9.0, 8.0], [0.0, 8.0]),
            line([0.0, 8.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b2, [4.5, 0.0, 0.0]);
    let out = natural(&b2, bottom, 5.0);
    assert!(rel(total_area(&out), 72.0 + 45.0) < 1e-12);
    assert_eq!(counts(&out), (1, 4, 4));
    edge_through(&out, [9.0, -2.5, 0.0]);
}

/// The cubic quarter round from `(10, 0)` to `(0, 10)`: its bottom moved down 5 keeps the
/// cubic and adds a straight edge along its tangent at `(10, 0)` down to `(10, -5)`, and the
/// face's loops, the cubic among them, are checked: the area grows by `10·5`.
#[test]
fn a_cubic_neighbour_gets_an_edge_along_its_tangent() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            cubic([10.0, 0.0], [10.0, 5.0], [5.0, 10.0], [0.0, 10.0]),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert_eq!(counts(&out), (1, 4, 4));
    edge_through(&out, [10.0, -2.5, 0.0]);
    assert!(rel(total_area(&out), total_area(&b) + 50.0) < 1e-12);
    assert_eq!(class(&out), Class::Sheet);
}

/// The upper half of the ellipse of semi-axes 5 and 3 over its diameter: the arc moved out 1
/// meets the diameter, lengthened, at `(±6, 0)` (the arc stands square to it there), and the
/// area grows by Steiner's `L·1 + π/2` (`L` the half perimeter, the arc turning half a turn).
#[test]
fn an_ellipse_arc_moves_to_its_offset() {
    let b = plate(
        vec![
            Segment::ellipse(
                Point2::new(0.0, 0.0),
                scx_num::vector2d::Vec2::new(5.0, 0.0),
                0.6,
                [Point2::new(5.0, 0.0), Point2::new(-5.0, 0.0)],
                Sense::Forward,
            ),
            line([-5.0, 0.0], [5.0, 0.0]),
        ],
        vec![],
    );
    let arc = edge_through(&b, [0.0, 3.0, 0.0]);
    let out = natural(&b, arc, 1.0);
    assert_eq!(counts(&out), (1, 2, 2));
    assert!(
        near_box(vbox(&out), [-6.0, 0.0, 0.0, 6.0, 0.0, 0.0]),
        "{:?}",
        vbox(&out)
    );
    // The half perimeter, by the midpoint rule on `|(−5 sin t, 3 cos t)|` over `[0, π]`.
    let n = 200_000;
    let h = PI / f64::from(n);
    let half: f64 = (0..n)
        .map(|i| {
            let t = (f64::from(i) + 0.5) * h;
            let (s, c) = (fmath::sin(t), fmath::cos(t));
            (25.0 * s * s + 9.0 * c * c).sqrt() * h
        })
        .sum();
    let want = 7.5 * PI + half + PI / 2.0;
    assert!(
        rel(total_area(&out), want) < 1e-7,
        "{} {want}",
        total_area(&out)
    );
    assert_eq!(class(&out), Class::Sheet);
}

/// The sheet of the parabola `y = x^2`, `x` in `[0, 1]` along u, extruded along z over
/// `[0, 1]` in v (the pin's `parabola` surface), as one NURBS face.
fn parabola_sheet() -> Brep {
    parabola_sheet_to(1.0)
}

/// After the pin's `extend_sheet` on one B-spline face (`one_face`, Natural): the parabola
/// sheet grown 0.75 past its `x = 1` side stays one face of four edges on the parabola, and its
/// new side lies where the arc from `x = 1` is 0.75 (closed form); past its `z = 1` side, along
/// its straight rulings, it grows by exactly 0.75.
#[test]
fn a_nurbs_sheet_grows_on_its_own_surface_by_the_length_across() {
    let b = parabola_sheet();
    let side = edge_through(&b, [1.0, 1.0, 0.5]);
    let out = natural(&b, side, 0.75);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let end = vbox(&out)[3];
    assert!(
        (parabola_arc(end) - parabola_arc(1.0) - 0.75).abs() < 1e-7,
        "{end}"
    );
    for v in out.vertices() {
        let p = v.point();
        assert!((p.y - p.x * p.x).abs() < 1e-12, "{p:?}");
    }
    let top = edge_through(&b, [0.5, 0.25, 1.0]);
    let out = natural(&b, top, 0.75);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 1.0, 1.0, 1.75]),
        "{:?}",
        vbox(&out)
    );
}

/// A Tangent or Curvature continuation of a B-spline face is the pin's mirror construction:
/// the sheet grows past the side as it does naturally, one face of four edges.
#[test]
fn a_nurbs_sheet_grows_tangent_or_curvature_continuous() {
    let b = parabola_sheet();
    let side = edge_through(&b, [1.0, 1.0, 0.5]);
    for how in [Continuation::Tangent, Continuation::Curvature] {
        let out = run(&b, &[side], 0.75, how)
            .unwrap_or_else(|err| panic!("{how:?}: {err}"))
            .body;
        assert_eq!(counts(&out), (1, 4, 4));
        assert_eq!(class(&out), Class::Sheet);
    }
}

/// The pin takes an edge within ten tolerances of its box side as on it (`grown_side`): an
/// edge about five tolerances inside the parabola sheet's `x = 1` side grows the sheet as the
/// side does, the arc from `x = 1` to the new side 0.75. The band is decided by an enclosed
/// bound on the surface's speed across the strip, not by samples. Twenty tolerances in, the
/// face is trimmed within its surface (its box's `x = 1` side is on no edge of it) and grows
/// its trim instead (the pin's ops `one_face` over `trimmed_within`, row PF5269): the edge
/// moved 0.75 across the surface to where the arc from it is 0.75, the surface continued past
/// the side it crosses, and the top and bottom arcs kept, each carried on by its geodesic
/// (the parabola's own continuation) as an edge of its own: one face of six edges.
#[test]
fn a_nurbs_sheet_edge_near_its_box_side_grows_as_the_side() {
    let tol = doc().resolution().xsect().mm();
    // `|S_u|` is `√5` at `x = 1`: five tolerances in space.
    let u1 = 1.0 - 5.0 * tol / 5f64.sqrt();
    let b = parabola_sheet_to(u1);
    let side = edge_through(&b, [u1, u1 * u1, 0.5]);
    let out = natural(&b, side, 0.75);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let end = vbox(&out)[3];
    assert!(
        (parabola_arc(end) - parabola_arc(1.0) - 0.75).abs() < 1e-7,
        "{end}"
    );
    // Twenty tolerances in is past the band: not a side, the trim grows.
    let far = parabola_sheet_to(1.0 - 20.0 * tol / 5f64.sqrt());
    let u = 1.0 - 20.0 * tol / 5f64.sqrt();
    let side = edge_through(&far, [u, u * u, 0.5]);
    let out = natural(&far, side, 0.75);
    assert_eq!(counts(&out), (1, 6, 6));
    assert_eq!(class(&out), Class::Sheet);
    let end = vbox(&out)[3];
    assert!(
        (parabola_arc(end) - parabola_arc(u) - 0.75).abs() < 1e-6,
        "{end}"
    );
    let bb = vbox(&out);
    assert!(bb[2].abs() < 1e-9 && (bb[5] - 1.0).abs() < 1e-9, "{bb:?}");
}

/// The pin's legs arch (`brep_side_extend::legs_arch`), its top a polynomial cubic: at
/// `z = 0` and `z = 10` the leg from (5, -5) up to (5, 0), the cubic over to (-5, 0), the leg
/// down to (-5, -5), lofted: two plane legs and a NURBS top.
fn nurbs_legs_arch() -> Brep {
    use scx_make::PatchSide;
    use scx_nurbs::{KnotVector, NurbsCurve};
    let line = |a: [f64; 3], b: [f64; 3]| {
        let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
        let c = scx_curve::Line::new(a, b - a).unwrap();
        PatchSide::new(scx_curve::Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
    };
    let section = |z: f64| {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let top = NurbsCurve::new(
            knots,
            vec![
                [5.0, 0.0, z],
                [5.0, 20.0 / 3.0, z],
                [-5.0, 20.0 / 3.0, z],
                [-5.0, 0.0, z],
            ],
            None,
        )
        .unwrap();
        vec![
            line([5.0, -5.0, z], [5.0, 0.0, z]),
            PatchSide::new(
                scx_curve::Curve::Nurbs(top.into()),
                Extent1d::new(0.0, 1.0).unwrap(),
            ),
            line([-5.0, 0.0, z], [-5.0, -5.0, z]),
        ]
    };
    with_cx(|cx| {
        scx_make::loft::loft_sheet(
            &[section(0.0), section(10.0)],
            1,
            [scx_make::loft::Leave::default(); 2],
            cx,
        )
    })
    .unwrap()
    .body
}

fn planes(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count()
}

/// Ported from the pin (`the_whole_top_rises_from_the_arc_or_a_leg`): the arch extended 5 at
/// its top, picked on the curved top's edge or on a leg's, rises whole to `z = 15`; the legs
/// stay planes, each seam one edge, the bottom where it was.
#[test]
fn the_whole_top_of_a_legs_arch_rises_from_the_top_or_a_leg() {
    let b = nurbs_legs_arch();
    assert_eq!(counts(&b), (3, 10, 8));
    assert_eq!(planes(&b), 2);
    for through in [[0.0, 5.0, 10.0], [5.0, -2.5, 10.0]] {
        let e = edge_through(&b, through);
        let out = run(&b, &[e], 5.0, Continuation::Natural)
            .unwrap_or_else(|err| panic!("{through:?}: {err}"))
            .body;
        assert_eq!(counts(&out), (3, 10, 8), "{through:?}");
        assert_eq!(planes(&out), 2, "{through:?}");
        assert_eq!(class(&out), Class::Sheet, "{through:?}");
        for v in out.vertices() {
            let z = v.point().z;
            assert!(
                z.abs() < 1e-9 || (z - 15.0).abs() < 1e-9,
                "{through:?}: z {z}"
            );
        }
        for p in [
            [5.0, 0.0, 12.5],
            [-5.0, 0.0, 12.5],
            [5.0, -2.5, 15.0],
            [0.0, 5.0, 15.0],
            [-5.0, -2.5, 15.0],
            [5.0, -2.5, 0.0],
        ] {
            edge_through(&out, p);
        }
    }
}

/// Ported from the pin (`a_legs_outer_edge_is_refused`): a leg's outer edge does not run on
/// into the curved top.
#[test]
fn a_legs_outer_edge_is_unsupported() {
    let b = nurbs_legs_arch();
    let e = edge_through(&b, [5.0, -5.0, 5.0]);
    let err = run(&b, &[e], 5.0, Continuation::Natural).unwrap_err();
    assert!(
        matches!(err, LocalError::Unsupported(LocalCause::Extend(_))),
        "{err:?}"
    );
}

/// A side for [`loft`]: the line from `a` to `b`.
fn side_line(a: [f64; 3], b: [f64; 3]) -> scx_make::PatchSide {
    let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    let c = scx_curve::Line::new(a, b - a).unwrap();
    scx_make::PatchSide::new(scx_curve::Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
}

/// A side for [`loft`]: the quarter circle at height `z` from `p0` to `p2` about the corner
/// `p1`, one rational quadratic span (weights 1, 1/√2, 1).
fn side_quarter(p0: [f64; 2], p1: [f64; 2], p2: [f64; 2], z: f64) -> scx_make::PatchSide {
    use scx_nurbs::{KnotVector, NurbsCurve};
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(
        knots,
        vec![[p0[0], p0[1], z], [p1[0], p1[1], z], [p2[0], p2[1], z]],
        Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
    )
    .unwrap();
    scx_make::PatchSide::new(
        scx_curve::Curve::Nurbs(c.into()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The skin through `sections`, degree 1.
fn loft(sections: &[Vec<scx_make::PatchSide>]) -> Brep {
    with_cx(|cx| scx_make::loft::loft_sheet(sections, 1, [scx_make::loft::Leave::default(); 2], cx))
        .unwrap()
        .body
}

/// The pin's compound arch (`extend_split_sheet.rs`), 10 high: the quarter circle of radius 5
/// about the origin from (5, 0) to (0, 5) running on, tangent, into the quarter circle of
/// radius 3 about (0, 2) to (-3, 2). The skin splits the wall at the join: two NURBS faces,
/// the pieces of one surface.
fn compound_arch() -> Brep {
    let section = |z: f64| {
        vec![
            side_quarter([5.0, 0.0], [5.0, 5.0], [0.0, 5.0], z),
            side_quarter([0.0, 5.0], [-3.0, 5.0], [-3.0, 2.0], z),
        ]
    };
    loft(&[section(0.0), section(10.0)])
}

fn has_vertex(b: &Brep, p: [f64; 3]) -> bool {
    b.vertices().any(|v| {
        let q = v.point();
        (q.x - p[0]).abs() < 1e-6 && (q.y - p[1]).abs() < 1e-6 && (q.z - p[2]).abs() < 1e-6
    })
}

/// Ported from the pin (`the_arch_top_grows_whole_from_either_face`,
/// `pieces_of_one_surface_are_extended_as_that_surface`; ops `pieces_extended`): the arch's
/// top extended 5 from either face grows the whole top to z = 15, the faces stay two, split
/// where they were, and the seam stays one edge, grown with the top. The wall is
/// `(5π/2 + 3π/2)` long, so its area goes from `40π` to `60π`. The input is unchanged.
#[test]
fn the_pieces_of_one_surface_grow_as_that_surface_from_either_face() {
    use core::f64::consts::FRAC_1_SQRT_2 as W;
    let b = compound_arch();
    assert_eq!(counts(&b), (2, 7, 6));
    let before = b.content_hash();
    for through in [[5.0 * W, 5.0 * W, 10.0], [-3.0 * W, 2.0 + 3.0 * W, 10.0]] {
        let e = edge_through(&b, through);
        for how in [
            Continuation::Natural,
            Continuation::Tangent,
            Continuation::Curvature,
        ] {
            let out = run(&b, &[e], 5.0, how)
                .unwrap_or_else(|err| panic!("{through:?} {how:?}: {err}"))
                .body;
            assert_eq!(counts(&out), (2, 7, 6), "{through:?} {how:?}");
            assert_eq!(class(&out), Class::Sheet, "{through:?} {how:?}");
            assert!(
                rel(total_area(&out), 60.0 * PI) < 1e-9,
                "{through:?} {how:?}: {}",
                total_area(&out)
            );
            for p in [[5.0, 0.0], [0.0, 5.0], [-3.0, 2.0]] {
                assert!(has_vertex(&out, [p[0], p[1], 15.0]), "{p:?} {how:?}");
                assert!(has_vertex(&out, [p[0], p[1], 0.0]), "{p:?} {how:?}");
                assert!(!has_vertex(&out, [p[0], p[1], 10.0]), "{p:?} {how:?}");
            }
            edge_through(&out, [0.0, 5.0, 12.5]);
            edge_through(&out, [5.0 * W, 5.0 * W, 15.0]);
            edge_through(&out, [-3.0 * W, 2.0 + 3.0 * W, 15.0]);
        }
    }
    assert_eq!(b.content_hash(), before);
}

/// The pin's `pieces_extended` grows a side of the whole box only: an end edge of the arch
/// (its side at u = 0, which no piece but the first is on) grows that end along the circle,
/// the length across met at the first face; the second face is left as it was.
#[test]
fn an_end_of_the_pieces_grows_its_own_piece() {
    let b = compound_arch();
    let e = edge_through(&b, [5.0, 0.0, 5.0]);
    let out = natural(&b, e, 1.0);
    assert_eq!(counts(&out), (2, 7, 6));
    assert_eq!(class(&out), Class::Sheet);
    // The radius-5 quarter runs on along its circle by 1: 10 more of area.
    assert!(
        rel(total_area(&out), 40.0 * PI + 10.0) < 1e-7,
        "{}",
        total_area(&out)
    );
}

/// NURBS faces that are not the pieces of one surface (a biquadratic patch stitched beside a
/// bilinear one, each on its own `[0, 1]²`) grow face by face (PF3217, SolidCraft's
/// `continued`): the bump's free side at x = 0, its two sides beside it boundary edges, grows
/// alone, its surface continued until the length across the side's middle is 5, the flat
/// patch kept as it was: the same counts, more area, the sheet reaching past x = 0 but no
/// farther than 5 (a length of 5 along the middle's iso spans at most 5 across), and its far
/// side still at x = 20.
#[test]
fn nurbs_faces_that_are_not_one_surfaces_pieces_grow_face_by_face() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let patch = |d: usize, pts: Vec<[f64; 3]>| {
        let n = d + 1;
        let k = || {
            let mut v = vec![0.0; n];
            v.extend(vec![1.0; n]);
            KnotVector::new(d, v).unwrap()
        };
        let s = NurbsSurface::new(k(), k(), Net::new(n, n, pts).unwrap(), None).unwrap();
        scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let mut bump = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            let z = if i == 1 && j == 1 { 2.0 } else { 0.0 };
            bump.push([5.0 * f64::from(i), 5.0 * f64::from(j), z]);
        }
    }
    let a = patch(2, bump);
    let b = patch(
        1,
        vec![
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [20.0, 0.0, 0.0],
            [20.0, 10.0, 0.0],
        ],
    );
    let body = with_cx(|cx| scx_stitch::stitch(&[&a, &b], scx_stitch::Want::Sheets, cx).unwrap())
        .done
        .body;
    assert_eq!(body.faces().count(), 2);
    let e = edge_through(&body, [0.0, 5.0, 0.0]);
    let out = natural(&body, e, 5.0);
    assert_eq!(counts(&out), counts(&body));
    let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
    assert!(
        found.is_clean() && found.class == Class::Sheet,
        "{:?}",
        found.list
    );
    assert!(total_area(&out) > total_area(&body) + 1.0);
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for v in out.vertices() {
        lo = lo.min(v.point().x);
        hi = hi.max(v.point().x);
    }
    assert!((-5.0 - 1e-9..0.0).contains(&lo), "{lo}");
    assert!((hi - 20.0).abs() < 1e-12, "{hi}");
}

/// A bilinear NURBS patch through four net points (row-major `[u0v0, u0v1, u1v0, u1v1]`), a
/// one-face sheet.
fn bilinear_patch(pts: Vec<[f64; 3]>) -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let s = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// Two bilinear patches stitched along their shared side, a two-face sheet.
fn stitched(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| scx_stitch::stitch(&[a, b], scx_stitch::Want::Sheets, cx).unwrap())
        .done
        .body
}

/// The trapezoid in y = 0 (its top from x = 3 to x = 10 at z = 10, its seam side x = 10).
fn trapezoid() -> Brep {
    bilinear_patch(vec![
        [0.0, 0.0, 0.0],
        [3.0, 0.0, 10.0],
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
    ])
}

/// Face by face (PF3217), the trapezoid beside a wall standing at x = 10 (a crease along the
/// seam), both tops picked: the faces stop at 4.945 and 5 on the seam, so the grown faces do
/// not meet again and the extension is refused as `Parts`, naming the seam.
#[test]
fn faces_grown_across_a_crease_that_stop_apart_on_the_seam_are_refused_as_parts() {
    let a = trapezoid();
    let b = bilinear_patch(vec![
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [10.0, 10.0, 0.0],
        [10.0, 10.0, 10.0],
    ]);
    let s = stitched(&a, &b);
    assert_eq!(s.faces().count(), 2);
    let seam = edge_through(&s, [10.0, 0.0, 5.0]);
    let ea = edge_through(&s, [6.5, 0.0, 10.0]);
    let eb = edge_through(&s, [10.0, 5.0, 10.0]);
    let r = run(&s, &[ea, eb], 5.0, Continuation::Natural);
    assert_eq!(refusal(r.unwrap_err()), ExtendRefusal::Parts(seam));
}

/// Face by face (PF3217), a trapezoid beside a coplanar rectangle (one plane, a tangent
/// seam), the trapezoid's top picked alone: its seam side stops at 4.945 where the
/// rectangle's stops at 5, so the faces part along the seam: `Parts` naming it.
#[test]
fn coplanar_faces_grown_face_by_face_that_stop_apart_on_the_seam_are_refused_as_parts() {
    let a = trapezoid();
    let b = bilinear_patch(vec![
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [20.0, 0.0, 0.0],
        [20.0, 0.0, 10.0],
    ]);
    let s = stitched(&a, &b);
    assert_eq!(s.faces().count(), 2);
    let seam = edge_through(&s, [10.0, 0.0, 5.0]);
    let ea = edge_through(&s, [6.5, 0.0, 10.0]);
    let r = run(&s, &[ea], 5.0, Continuation::Natural);
    assert_eq!(refusal(r.unwrap_err()), ExtendRefusal::Parts(seam));
}

/// The same faces as equal rectangles beside each other, one top picked: both stop at 15 on
/// the seam, the faces meet again and the sheet builds with the same counts, 200 plus the
/// 10 x 5 grown on each: area 300, `Full` clean.
#[test]
fn equal_rectangles_grown_face_by_face_meet_on_the_seam() {
    let a = bilinear_patch(vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
    ]);
    let b = bilinear_patch(vec![
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [20.0, 0.0, 0.0],
        [20.0, 0.0, 10.0],
    ]);
    let s = stitched(&a, &b);
    let ea = edge_through(&s, [5.0, 0.0, 10.0]);
    let out = natural(&s, ea, 5.0);
    assert_eq!(counts(&out), counts(&s));
    assert!(
        (total_area(&out) - 300.0).abs() < 1e-6,
        "{}",
        total_area(&out)
    );
    let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
    assert!(
        found.is_clean() && found.class == Class::Sheet,
        "{:?}",
        found.list
    );
}

/// The pin's flat arch (`coplanar_faces_are_extended_as_one_plane_face`, ops
/// `merged_extended`): the line from (10, 0) to (0, 0) skinned to the half circle about
/// (5, 5) of radius 5, two plane faces of one plane with their seam at x = 5. Its bottom,
/// picked on either half, moves 5 out with the straight sides carried along, 10 by 5 more of
/// area. The pin merges the two faces into one first; here each keeps its face and the seam
/// runs on to the new bottom (the pin's result has one face of four edges).
#[test]
fn coplanar_plane_faces_grow_together_on_either_half() {
    let half = {
        let fr = scx_num::frame::Frame::new(
            Point3::new(5.0, 5.0, 0.0),
            scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
            scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = scx_curve::Circle::new(fr, mm(5.0), Sense::Forward).unwrap();
        scx_make::PatchSide::new(scx_curve::Curve::Circle(c), Extent1d::new(0.0, PI).unwrap())
    };
    let b = loft(&[
        vec![side_line([10.0, 0.0, 0.0], [0.0, 0.0, 0.0])],
        vec![half],
    ]);
    assert_eq!(counts(&b), (2, 7, 6));
    for through in [[2.5, 0.0, 0.0], [7.5, 0.0, 0.0]] {
        let e = edge_through(&b, through);
        let out = natural(&b, e, 5.0);
        assert_eq!(counts(&out), (2, 7, 6), "{through:?}");
        assert_eq!(class(&out), Class::Sheet, "{through:?}");
        for p in [[0.0, -5.0, 0.0], [10.0, -5.0, 0.0], [5.0, -5.0, 0.0]] {
            assert!(has_vertex(&out, p), "{through:?}: {p:?}");
        }
        assert!(!has_vertex(&out, [0.0, 0.0, 0.0]), "{through:?}");
        let grown = total_area(&out) - total_area(&b);
        assert!((grown - 50.0).abs() < 1e-9, "{through:?}: grew {grown}");
    }
}

/// The pin refuses two plane walls at a right angle (a skin of an L) as plane faces that do
/// not merge into one (`a_sheet_no_route_fits_is_refused_with_its_reason`). Here their top
/// rises whole when both walls' top edges are picked, the seam running on: `5·5` more on each
/// wall. One top edge alone would run its wall up past the other's along the crease:
/// refused, naming the other top edge (SolidCraft's `grown`, PF5287).
#[test]
fn an_l_of_walls_rises_whole_from_both_tops() {
    let b = loft(&[
        vec![
            side_line([0.0, 0.0, 0.0], [5.0, 0.0, 0.0]),
            side_line([5.0, 0.0, 0.0], [5.0, 5.0, 0.0]),
        ],
        vec![
            side_line([0.0, 0.0, 10.0], [5.0, 0.0, 10.0]),
            side_line([5.0, 0.0, 10.0], [5.0, 5.0, 10.0]),
        ],
    ]);
    assert_eq!(b.faces().count(), 2);
    let tops = [
        edge_through(&b, [2.5, 0.0, 10.0]),
        edge_through(&b, [5.0, 2.5, 10.0]),
    ];
    let out = run(&b, &tops, 5.0, Continuation::Natural).unwrap().body;
    assert_eq!(counts(&out), (2, 7, 6));
    assert!((total_area(&out) - 150.0).abs() < 1e-9);
    assert!(near_box(vbox(&out), [0.0, 0.0, 0.0, 5.0, 5.0, 15.0]));
    for (pick, across) in [(tops[0], tops[1]), (tops[1], tops[0])] {
        let err = run(&b, &[pick], 5.0, Continuation::Natural).unwrap_err();
        assert!(
            matches!(
                err,
                LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::PickAcross(e))) if e == across
            ),
            "{err:?}"
        );
    }
}

/// PF1794 (SolidCraft's `a_bspline_extended_naturally`): the sheet `z = x^2 / 20` over
/// `0 <= x, y <= 10` as SolidCraft writes it, cubic in `u in [0, 1]` and linear in
/// `v in [0, 10]`, its sides `x = 0` and `x = 10` straight lines on `t in [0, 1]` (so at
/// another pace than the rows they lie on). Grown past `x = 10` by 2 and 5, Natural, Tangent
/// or Curvature, it stays one face of four edges. Naturally the new side lies where the arc
/// from `x = 10` is the length asked, every vertex on the parabola, and the area is 10 times
/// the arc from `x = 0` (closed form).
#[test]
fn a_bspline_sheet_with_straight_sides_grows_past_its_side() {
    let b = scx_record::read_text(
        include_str!("data/pf1794-parabola-sheet.txt"),
        &doc(),
        scx_record::Limits::default(),
    )
    .unwrap();
    // The arc of `z = x^2 / 20` from `x = 0`: `10 (w sqrt(1 + w^2) + asinh w) / 2`, `w = x / 10`.
    let arc = |x: f64| {
        let w = x / 10.0;
        5.0 * (w * (1.0 + w * w).sqrt() + fmath::ln(w + (1.0 + w * w).sqrt()))
    };
    let side = edge_through(&b, [10.0, 5.0, 5.0]);
    for d in [2.0, 5.0] {
        let out = natural(&b, side, d);
        assert_eq!(counts(&out), (1, 4, 4));
        assert_eq!(class(&out), Class::Sheet);
        let end = vbox(&out)[3];
        assert!((arc(end) - arc(10.0) - d).abs() < 1e-7, "{d}: {end}");
        for v in out.vertices() {
            let p = v.point();
            assert!((p.z - p.x * p.x / 20.0).abs() < 1e-9, "{p:?}");
        }
        assert!(
            rel(total_area(&out), 10.0 * arc(end)) < 1e-7,
            "{d}: {}",
            total_area(&out)
        );
        for how in [Continuation::Tangent, Continuation::Curvature] {
            let out = run(&b, &[side], d, how)
                .unwrap_or_else(|err| panic!("{how:?} {d}: {err}"))
                .body;
            assert_eq!(counts(&out), (1, 4, 4));
            assert_eq!(class(&out), Class::Sheet);
        }
    }
}

/// PF1883 (the pin's ops `one_face` -> `surface_grown` over its B-spline form): a quarter
/// of the cylinder of radius 5, height 10, as a quarter circle extruded. Its top grown 3
/// Naturally rises to 13: area `(5 pi / 2) 13`; its straight side grown 2 Naturally runs
/// on round the circle (a rational quadratic's span continued is its circle): area
/// `(5 pi / 2 + 2) 10`, the new ruling at angle `2 / 5` past the quarter. Truth: closed form.
#[test]
fn a_one_face_extrusion_grows_by_its_exact_form() {
    let r = 5.0;
    let fr = plain();
    let c = scx_curve::Circle::new(fr, mm(r), Sense::Forward).unwrap();
    let e = scx_surface::Extrusion::new(
        &scx_curve::Curve::Circle(c),
        Extent1d::new(0.0, PI / 2.0).unwrap(),
        scx_num::vector3d::Vec3::new(0.0, 0.0, 10.0),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
    .unwrap();
    let s: Surface = scx_surface::Procedural::new(e).unwrap().into();
    let b = procedural_sheet(&s, procedural_box(&s));
    let quarter = PI / 2.0 * r;
    assert!(rel(total_area(&b), quarter * 10.0) < 1e-12);
    let top = edge_through(
        &b,
        [
            r * core::f64::consts::FRAC_1_SQRT_2,
            r * core::f64::consts::FRAC_1_SQRT_2,
            10.0,
        ],
    );
    let out = natural(&b, top, 3.0);
    assert!(
        rel(total_area(&out), quarter * 13.0) < 1e-9,
        "{}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    let side = edge_through(&b, [0.0, r, 5.0]);
    let out = natural(&b, side, 2.0);
    assert!(
        rel(total_area(&out), (quarter + 2.0) * 10.0) < 1e-9,
        "{}",
        total_area(&out)
    );
    let a = PI / 2.0 + 2.0 / r;
    edge_through(&out, [r * fmath::cos(a), r * fmath::sin(a), 5.0]);
    assert_eq!(class(&out), Class::Sheet);
}

/// PF1883: a quarter turn of the line `x = 5` (`z` 0 to 10) about the `z` axis, as a
/// revolution: the same quarter cylinder. Its top grown 3 Naturally: area `(5 pi / 2) 13`;
/// its side round the axis grown 2: `(5 pi / 2 + 2) 10`. Truth: closed form.
#[test]
fn a_one_face_revolution_grows_by_its_exact_form() {
    let r = 5.0;
    let line = scx_curve::Line::new(
        Point3::new(r, 0.0, 0.0),
        scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let rev = scx_surface::Revolution::new(
        &scx_curve::Curve::Line(line),
        Extent1d::new(0.0, 10.0).unwrap(),
        Point3::new(0.0, 0.0, 0.0),
        scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let s: Surface = scx_surface::Procedural::new(rev).unwrap().into();
    let b = procedural_sheet(&s, procedural_box(&s));
    let quarter = PI / 2.0 * r;
    assert!(
        rel(total_area(&b), quarter * 10.0) < 1e-12,
        "{}",
        total_area(&b)
    );
    let top = edge_through(
        &b,
        [
            r * core::f64::consts::FRAC_1_SQRT_2,
            r * core::f64::consts::FRAC_1_SQRT_2,
            10.0,
        ],
    );
    let out = natural(&b, top, 3.0);
    assert!(
        rel(total_area(&out), quarter * 13.0) < 1e-9,
        "{}",
        total_area(&out)
    );
    assert_eq!(class(&out), Class::Sheet);
    let side = edge_through(&b, [0.0, r, 5.0]);
    let out = natural(&b, side, 2.0);
    assert!(
        rel(total_area(&out), (quarter + 2.0) * 10.0) < 1e-9,
        "{}",
        total_area(&out)
    );
    assert_eq!(class(&out), Class::Sheet);
}

/// PF1883 (the pin's `offset_extended`): the plane `z = 0` over `[0, 10] x [0, 8]` as a
/// bilinear NURBS, offset 2 up: the plane `z = 2`. Its side `y = 8` grown 3 by its base:
/// area `10 x 11`, the new side at `y = 11`, `z = 2`. Truth: closed form.
#[test]
fn a_one_face_offset_grows_by_its_base() {
    let k = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, 8.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 8.0, 0.0],
    ];
    let net = scx_nurbs_surface::NurbsSurface::new(
        k(),
        k(),
        scx_nurbs_surface::Net::new(2, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    let base = Surface::Nurbs(std::sync::Arc::new(net));
    let bx = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut budget = Budget::new(50_000_000);
    let o = scx_surface::Offset::new(base, mm(2.0), bx, 1e-9, &mut budget, &Stop::new()).unwrap();
    let s: Surface = scx_surface::Procedural::new(o).unwrap().into();
    let b = procedural_sheet(&s, bx);
    assert!(rel(total_area(&b), 80.0) < 1e-12, "{}", total_area(&b));
    let side = edge_through(&b, [5.0, 8.0, 2.0]);
    let out = natural(&b, side, 3.0);
    assert!(rel(total_area(&out), 110.0) < 1e-9, "{}", total_area(&out));
    edge_through(&out, [5.0, 11.0, 2.0]);
    assert_eq!(class(&out), Class::Sheet);
}

/// PF1883 / test gap (ledger-surface-4): a one-face blend sheet grows by its definition
/// (`mirror::blend_by_distance`): the round of radius 2 between `z = 0` and `y = 0` over spine
/// run `[0, 4]`, its end `x = 4` grown 1.5 Naturally, is the quarter cylinder over `[0, 5.5]`:
/// area `π · 5.5`. Truth: closed form.
#[test]
fn a_one_face_blend_grows_along_its_spine() {
    let (s, dom) = round_blend(2.0, 4.0);
    let b = procedural_sheet(&s, dom);
    let c = 2.0 - 2.0 * core::f64::consts::FRAC_1_SQRT_2;
    let end = edge_through(&b, [4.0, c, c]);
    let out = natural(&b, end, 1.5);
    assert_eq!(counts(&out), (1, 4, 4));
    assert_eq!(class(&out), Class::Sheet);
    assert!(
        rel(total_area(&out), PI * 5.5) < 1e-6,
        "{}",
        total_area(&out)
    );
}

/// The one-face plane sheet of the polygon `pts` in `frame`'s x, y plane.
fn polygon_in(frame: &scx_num::frame::Frame, pts: &[[f64; 2]]) -> Brep {
    let r = Region::new(polygon(pts), vec![], doc().resolution()).unwrap();
    sheet(&[r], frame, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// PF5242 (c), SolidCraft's `two_walls`: wall A on x = 0 (its plane's (u, v) is (0, u, v)) and
/// wall B on y = 0 (its (u, v) is (u, 0, v)), each the outline (0, 0) (20, 0) `top[0]` `top[1]`
/// with `top[1]` on the z axis, stitched along the edge from the origin up the z axis: one
/// sheet of two faces.
fn two_walls(a: [[f64; 2]; 2], b: [[f64; 2]; 2]) -> Brep {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let fa = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let fb = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wa = polygon_in(&fa, &[[0.0, 0.0], [20.0, 0.0], a[0], a[1]]);
    let wb = polygon_in(&fb, &[[0.0, 0.0], [20.0, 0.0], b[0], b[1]]);
    let out = with_cx(|cx| scx_stitch::stitch(&[&wa, &wb], scx_stitch::Want::Sheets, cx).unwrap())
        .done
        .body;
    assert_eq!(out.faces().count(), 2);
    out
}

/// PF5242 (c), SolidCraft's `extend_both_sloping_tops_of_two_whole_box_flat_walls` (the pin's
/// corner solve, `trim_extend::corner::corner_distances`): wall A's top falls from (0, 0, 8) to
/// (0, 20, 2) (0.3 a unit), B's from (0, 0, 8) to (20, 0, 4) (0.2 a unit). Each top moved 5
/// across its plane carries the seam (the z axis) up by 5 times the secant of its slope's angle:
/// A to 8 + 5√1.09, B to 8 + 5√1.04. The farther wins: A moves 5, B moves on through
/// (0, 0, 8 + 5√1.09), its distance that rise over √1.04. Each wall gains its width (20) times
/// the rise, so the sheet's area goes from 100 + 120 to 220 + 40 · 5√1.09; A's far end rises to
/// 2 + 5√1.09 and B's to 4 + 5√1.09. Two faces, the same edges and vertices, in every
/// continuation (a plane's is itself).
#[test]
fn sloping_tops_of_two_walls_meet_at_the_farther_corner() {
    let rise = 5.0 * 1.09f64.sqrt();
    let b = two_walls([[20.0, 2.0], [0.0, 8.0]], [[20.0, 4.0], [0.0, 8.0]]);
    assert!((total_area(&b) - 220.0).abs() < 1e-9, "{}", total_area(&b));
    let tops = [
        edge_through(&b, [0.0, 10.0, 5.0]),
        edge_through(&b, [10.0, 0.0, 6.0]),
    ];
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = run(&b, &tops, 5.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e}"))
            .body;
        assert_eq!(counts(&out), (2, 7, 6), "{how:?}");
        let want = 220.0 + 40.0 * rise;
        assert!(
            (total_area(&out) - want).abs() < 1e-9 * want,
            "{how:?}: {} vs {want}",
            total_area(&out)
        );
        for p in [
            [0.0, 0.0, 8.0 + rise],
            [0.0, 20.0, 2.0 + rise],
            [20.0, 0.0, 4.0 + rise],
        ] {
            assert!(has_vertex(&out, p), "{how:?}: no vertex at {p:?}");
        }
        assert!((vbox(&out)[5] - (8.0 + rise)).abs() < 1e-9, "{how:?}");
    }
}

/// PF5242 (c), SolidCraft's `extend_refuses_a_face_that_must_move_on_with_a_second_pick`: the
/// walls above with B's far end (x = 20, z 0 to 4) picked too. B must move on to meet A's
/// corner, and it grows once past both its edges, so its far end would move on with it:
/// refused as the pin's corner solve refuses it (`TWO`), naming B.
#[test]
fn a_face_that_must_move_on_with_a_second_pick_is_refused() {
    let b = two_walls([[20.0, 2.0], [0.0, 8.0]], [[20.0, 4.0], [0.0, 8.0]]);
    let edges = [
        edge_through(&b, [0.0, 10.0, 5.0]),
        edge_through(&b, [10.0, 0.0, 6.0]),
        edge_through(&b, [20.0, 0.0, 2.0]),
    ];
    let err = run(&b, &edges, 5.0, Continuation::Natural).unwrap_err();
    assert!(
        matches!(
            err,
            LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::CornerSecondPick(_)))
        ),
        "{err:?}"
    );
    assert!(
        err.to_string().contains("can't meet at their corner"),
        "{err}"
    );
}

/// PF5242 (c), SolidCraft's `extend_both_tops_and_a_far_end_of_two_walls_that_meet`: both tops
/// fall 0.2 a unit, so each moved 5 carries the seam to 8 + 5√1.04: the corner already meets,
/// no face moves on, and B grows past its top and its far end by 5 (its far end to x = 25).
/// A gains 20 · 5√1.04; B, a trapezoid from x = 0 to 25 whose top runs from 8 + 5√1.04 at x = 0
/// down 0.2 a unit, is 25 · (8 + 5√1.04 − 2.5) .
#[test]
fn sloping_tops_that_already_meet_keep_their_distance() {
    let rise = 5.0 * 1.04f64.sqrt();
    let b = two_walls([[20.0, 4.0], [0.0, 8.0]], [[20.0, 4.0], [0.0, 8.0]]);
    let edges = [
        edge_through(&b, [0.0, 10.0, 6.0]),
        edge_through(&b, [10.0, 0.0, 6.0]),
        edge_through(&b, [20.0, 0.0, 2.0]),
    ];
    let out = run(&b, &edges, 5.0, Continuation::Natural)
        .unwrap_or_else(|e| panic!("{e}"))
        .body;
    assert_eq!(counts(&out), (2, 7, 6));
    assert!(has_vertex(&out, [0.0, 0.0, 8.0 + rise]));
    let want = 120.0 + 20.0 * rise + 25.0 * (8.0 + rise - 2.5);
    assert!(
        (total_area(&out) - want).abs() < 1e-9 * want,
        "{} vs {want}",
        total_area(&out)
    );
}

/// PF5242 (d), SolidCraft's `extend_a_wall_along_part_of_the_floor_s_edge` (#30988; the pin's
/// `Along`): the floor 0..20 × 0..20 in z = 0 and a wall 10 tall standing on its back edge over
/// x 0..10 (the plane y = 20), stitched into one sheet. The wall's free side x = 10 pushed 5
/// lengthens its bottom along the floor's edge, which does not grow: the wall grows to x 0..15
/// (400 + 15 · 10 = 550), its bottom sewn to the floor from x = 0 to 15 and the floor's free
/// part of that edge now from x = 15 to 20. Two faces, eight edges, seven vertices, as before.
/// Pushed 12 it would run 2 past the floor's corner: refused as `PastEnd`, naming the floor's
/// edge.
#[test]
fn a_wall_grows_along_part_of_the_floor_s_edge() {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let floor = plate(
        polygon(&[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 20.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ]),
        vec![],
    );
    let fw = Frame::new(
        Point3::new(0.0, 20.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wall = polygon_in(&fw, &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let b =
        with_cx(|cx| scx_stitch::stitch(&[&floor, &wall], scx_stitch::Want::Sheets, cx).unwrap())
            .done
            .body;
    assert_eq!(counts(&b), (2, 8, 7));
    assert!((total_area(&b) - 500.0).abs() < 1e-9);
    let side = edge_through(&b, [10.0, 20.0, 5.0]);
    for how in [Continuation::Natural, Continuation::Tangent] {
        let out = run(&b, &[side], 5.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e}"))
            .body;
        assert_eq!(counts(&out), (2, 8, 7), "{how:?}");
        assert!(
            (total_area(&out) - 550.0).abs() < 1e-9,
            "{how:?}: {}",
            total_area(&out)
        );
        let shared = edge_through(&out, [12.0, 20.0, 0.0]);
        let e = out.edge(shared).unwrap();
        assert_eq!(
            e.fins().len(),
            2,
            "{how:?}: the wall's bottom is sewn to the floor to x = 15"
        );
        assert!(
            has_vertex(&out, [15.0, 20.0, 0.0]) && has_vertex(&out, [15.0, 20.0, 10.0]),
            "{how:?}"
        );
        let free = edge_through(&out, [18.0, 20.0, 0.0]);
        assert_eq!(out.edge(free).unwrap().fins().len(), 1, "{how:?}");
    }
    let floor_edge = edge_through(&b, [15.0, 20.0, 0.0]);
    let err = run(&b, &[side], 12.0, Continuation::Natural).unwrap_err();
    assert!(err.to_string().contains("past the end"), "{err}");
    assert_eq!(refusal(err), ExtendRefusal::PastEnd(floor_edge));
}

/// The pin's `cylinder_corner` (`trim_extend::corner` tests): the half cylinder of radius 10
/// about the z axis over y >= 0 (from (10, 0) round to (-10, 0)), up to its level top
/// at z = 15, and a flat wall on y = 0 from x = 10 to 30 whose top runs from (10, 0, 15) down to
/// (30, 0, `far`), sharing the cylinder's ruling at (10, 0) up to 15: one sheet of two faces.
fn cylinder_corner(far: f64) -> Brep {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let rect = polygon(&[[0.0, 0.0], [PI * r, 0.0], [PI * r, 15.0], [0.0, 15.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let half = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    // the plane y = 0, its (u, v) the world's (x, z)
    let fw = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wall = polygon_in(&fw, &[[10.0, 0.0], [30.0, 0.0], [30.0, far], [10.0, 15.0]]);
    let out =
        with_cx(|cx| scx_stitch::stitch(&[&half, &wall], scx_stitch::Want::Sheets, cx).unwrap())
            .done
            .body;
    assert_eq!(out.faces().count(), 2);
    out
}

/// PF5255, the pin's `a_trimmed_cylinder_moves_on_to_meet_a_slanted_wall` (the corner solve's
/// secant arm, `trim_extend::corner::reach`, on a curved face that falls short): the half
/// cylinder's level top beside a flat wall whose top falls 0.5 a unit away from the corner (to
/// (30, 0, 5)). Alone the wall, moved 5 across its plane, carries the ruling up 5√1.25 = 2.5√5
/// and the cylinder (its top level, moved straight up its rulings) 5: the wall sets the corner
/// and the cylinder moves on 2.5√5 (its corner rises exactly as far as it moves, so the secant's
/// first step is exact). The cylinder becomes 10π (15 + 2.5√5) (half of 2π r h), the wall grows
/// from 200 by 20 · 2.5√5, the corner at (10, 0, 15 + 2.5√5) and the cylinder's far ruling's
/// top at (-10, 0, 15 + 2.5√5). Two faces, the same edges and vertices, in every continuation
/// (an analytic surface's is itself); Full clean.
#[test]
fn a_level_cylinder_top_moves_on_to_meet_a_sloping_wall() {
    let rise = 2.5 * 5f64.sqrt();
    let b = cylinder_corner(5.0);
    let was = counts(&b);
    let want0 = 150.0 * PI + 200.0;
    assert!(
        (total_area(&b) - want0).abs() < 1e-9 * want0,
        "{}",
        total_area(&b)
    );
    let tops = [
        edge_through(&b, [0.0, 10.0, 15.0]),
        edge_through(&b, [20.0, 0.0, 10.0]),
    ];
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = run(&b, &tops, 5.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e}"))
            .body;
        assert_eq!(counts(&out), was, "{how:?}");
        let want = 10.0 * PI * (15.0 + rise) + 200.0 + 20.0 * rise;
        assert!(
            (total_area(&out) - want).abs() < 1e-9 * want,
            "{how:?}: {} vs {want}",
            total_area(&out)
        );
        for p in [
            [10.0, 0.0, 15.0 + rise],
            [-10.0, 0.0, 15.0 + rise],
            [30.0, 0.0, 5.0 + rise],
        ] {
            assert!(has_vertex(&out, p), "{how:?}: no vertex at {p:?}");
        }
        let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
        assert!(
            found.is_clean() && found.class == Class::Sheet,
            "{how:?}: {:?}",
            found.list
        );
    }
}

/// The plane through `at` with normal `n`.
fn plane_through(at: [f64; 3], n: [f64; 3]) -> Surface {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let n = Vec3::new(n[0], n[1], n[2]);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let x = if n.z.abs() > 0.5 {
        x
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let x = x - n * (x.dot(n) / n.dot(n));
    Surface::Plane(scx_surface::Plane::new(
        Frame::new(Point3::new(at[0], at[1], at[2]), n, x).unwrap(),
    ))
}

/// `b` cut by `tool`, the part holding `keep` kept.
fn cut_by(b: &Brep, tool: &Surface, keep: [f64; 3]) -> Brep {
    with_cx(|cx| {
        scx_boolean::trim_by(
            b,
            scx_boolean::Tool::Surface(tool),
            &[Point3::new(keep[0], keep[1], keep[2])],
            cx,
        )
    })
    .unwrap()
    .body
}

/// The edge of `b` between the vertices at `p` and `q`.
fn edge_between(b: &Brep, p: [f64; 3], q: [f64; 3]) -> EdgeId {
    let at = |v: scx_brep::VertexId, w: [f64; 3]| {
        let x = b.vertex(v).unwrap().point();
        (x.x - w[0]).abs() < 1e-6 && (x.y - w[1]).abs() < 1e-6 && (x.z - w[2]).abs() < 1e-6
    };
    b.edges()
        .find(|e| {
            let [a, c] = e.ends();
            (at(a, p) && at(c, q)) || (at(a, q) && at(c, p))
        })
        .unwrap_or_else(|| panic!("no edge from {p:?} to {q:?}"))
        .id()
}

/// The pin's `cylinder_corner(slanted_top(), 15)` (`trim_extend::corner` tests): the half
/// cylinder of radius 10 about the z axis over y >= 0, 20 high, cut by the plane
/// z = 15 - y / 2 (its top the half ellipse from (10, 0, 15) over (0, 10, 10) to (-10, 0, 15)),
/// and the flat wall on y = 0 from x = 10 to 30 with its level top at 15, sharing the
/// cylinder's ruling at (10, 0) up to 15: one sheet of two faces.
fn slanted_cylinder_corner() -> Brep {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let rect = polygon(&[[0.0, 0.0], [PI * r, 0.0], [PI * r, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let half = face(&cyl, &Bound::Region(region), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let half = cut_by(
        &half,
        &plane_through([0.0, 0.0, 15.0], [0.0, 0.5, 1.0]),
        [0.0, 10.0, 1.0],
    );
    let fw = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let wall = polygon_in(&fw, &[[10.0, 0.0], [30.0, 0.0], [30.0, 15.0], [10.0, 15.0]]);
    let out =
        with_cx(|cx| scx_stitch::stitch(&[&half, &wall], scx_stitch::Want::Sheets, cx).unwrap())
            .done
            .body;
    assert_eq!(out.faces().count(), 2);
    out
}

/// PF5302, the pin's `a_level_wall_moves_on_to_meet_a_slanted_cylinder` (the corner solve on a
/// sheet grown face by face: SolidCraft's `continued` over `one_face`): the half cylinder cut
/// by z = 15 - y / 2 beside a level wall (top at 15), both tops picked. The cylinder's top, an
/// ellipse, grows its trim on the cylinder (the pin's `extend_trim_on_surface`); alone, moved
/// 5, it carries the ruling at (10, 0) up to 15 + 2.5√5 (unrolled, the top leaves the ruling
/// falling 1/2, so the ruling rises 5√1.25), higher than the wall's 20: the cylinder sets the
/// corner and moves 5, and the wall moves exactly 2.5√5 (a straight edge of a plane, the
/// pin's `through_distance`), to 20 (15 + 2.5√5) = 300 + 50√5. The cylinder grown 5 is
/// `a_slanted_trimmed_top_of_a_half_cylinder_grows_up_its_cylinder`'s 150π - 100 + 5 L -
/// 25 atan(1/2) + 12.5 (L the old top's length, Simpson's rule on 4096 spans), its two carried
/// ends added. Two faces, the corner at (10, 0, 15 + 2.5√5), every continuation (an analytic
/// surface's is itself), Full clean.
#[test]
fn a_level_wall_moves_on_to_meet_a_slanted_cylinder() {
    let rise = 2.5 * 5f64.sqrt();
    let b = slanted_cylinder_corner();
    let was = counts(&b);
    let want0 = 150.0 * PI - 100.0 + 300.0;
    assert!(rel(total_area(&b), want0) < 1e-9, "{}", total_area(&b));
    let n = 4096;
    let f = |t: f64| (1.0 + fmath::cos(t) * fmath::cos(t) / 4.0).sqrt();
    let h = PI / f64::from(n);
    let mut sum = f(0.0) + f(PI);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * f(h * f64::from(i));
    }
    let l = 10.0 * sum * h / 3.0;
    let cylinder = 150.0 * PI - 100.0 + 5.0 * l - 25.0 * fmath::atan(0.5) + 12.5;
    let want = cylinder + 300.0 + 50.0 * 5f64.sqrt();
    let tops = [
        edge_through(&b, [0.0, 10.0, 10.0]),
        edge_through(&b, [20.0, 0.0, 15.0]),
    ];
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = run(&b, &tops, 5.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e}"))
            .body;
        assert_eq!(counts(&out), (was.0, was.1 + 2, was.2 + 2), "{how:?}");
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-6, "{how:?}: {got} vs {want}");
        for p in [[10.0, 0.0, 15.0 + rise], [30.0, 0.0, 15.0 + rise]] {
            assert!(has_vertex(&out, p), "{how:?}: no vertex at {p:?}");
        }
        let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
        assert!(
            found.is_clean() && found.class == Class::Sheet,
            "{how:?}: {:?}",
            found.list
        );
    }
}

/// PF5302, PF5242 (b): SolidCraft's `extend_both_trimmed_tops_of_a_three_face_corner` (#31079)
/// from plain values: a floor in z = 0, a flat wall A on x = 0 and a spline wall B (a cubic
/// from (0, 0) to (20, 0) bowing to y < 0, raised 10 straight up: a NURBS surface), meeting
/// at the origin, the floor's edge along B its foot, the cubic, everything cut by the plane through (0, 0, 8) with normal (0.2, 0.3, 1):
/// the floor loses the corner past the line from (20, 40/3) to (10, 20), 400 - 100/3 and the
/// 141/4 between the cubic and its chord (its Bézier points (0, 0) (7, -4) (14, -3) (20, 0));
/// A is
/// the trapezoid under the top from (0, 0, 8) to (0, 20, 2), 100; B's top is a curve inside
/// its surface (B is trimmed within it). Both tops moved 5: A's top, falling 0.3 a unit,
/// carries the seam (the z axis) up to 8 + 5√1.09; B's, all but level where it leaves the
/// corner, lower: A sets the corner and is what it is alone, 100 + 20 · 5√1.09, its far end
/// at (0, 20, 2 + 5√1.09); B moves on (the secant rule on its grown trim) to meet it at
/// (0, 0, 8 + 5√1.09), past its surface's top (10), which is continued along its rulings;
/// the floor stays. Three faces, Full clean, every continuation. One top picked is refused:
/// the other's edge across the crease is not picked.
#[test]
fn both_trimmed_tops_of_a_three_face_corner_meet() {
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let rise = 5.0 * 1.09f64.sqrt();
    let xy = [[0.0, 0.0], [7.0, -4.0], [14.0, -3.0], [20.0, 0.0]];
    let q = |[x, y]: [f64; 2]| Point2::new(x, y);
    let mut outline = vec![Segment::cubic(q(xy[0]), q(xy[1]), q(xy[2]), q(xy[3]))];
    outline.extend(
        polygon(&[
            [20.0, 0.0],
            [20.0, 40.0 / 3.0],
            [10.0, 20.0],
            [0.0, 20.0],
            [0.0, 0.0],
        ])
        .into_iter()
        .take(4),
    );
    let floor = plate(outline, vec![]);
    let fa = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let wall_a = polygon_in(&fa, &[[0.0, 0.0], [20.0, 0.0], [20.0, 2.0], [0.0, 8.0]]);
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts: Vec<[f64; 3]> = xy
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 10.0]])
        .collect();
    let s = Surface::Nurbs(std::sync::Arc::new(
        NurbsSurface::new(ku, kv, Net::new(4, 2, pts).unwrap(), None).unwrap(),
    ));
    let bx = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let whole = face(&s, &Bound::Box(bx), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let cut = plane_through([0.0, 0.0, 8.0], [0.2, 0.3, 1.0]);
    // B at u = 1/2, z = 1
    let wall_b = cut_by(&whole, &cut, [10.375, -2.625, 1.0]);
    let b = with_cx(|cx| {
        scx_stitch::stitch(&[&floor, &wall_a, &wall_b], scx_stitch::Want::Sheets, cx).unwrap()
    })
    .done
    .body;
    assert_eq!(b.faces().count(), 3);
    let given = with_cx(|cx| scx_check::check(&b, cx, scx_check::Scope::Full)).unwrap();
    assert!(given.is_clean(), "{:?}", given.list);
    let floor_area = 400.0 - 100.0 / 3.0 + 141.0 / 4.0;
    let a_top = edge_through(&b, [0.0, 10.0, 5.0]);
    let b_top = edge_between(&b, [0.0, 0.0, 8.0], [20.0, 0.0, 4.0]);
    let err = run(&b, &[a_top], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::PickAcross(b_top));
    for how in [
        Continuation::Natural,
        Continuation::Tangent,
        Continuation::Curvature,
    ] {
        let out = run(&b, &[a_top, b_top], 5.0, how)
            .unwrap_or_else(|e| panic!("{how:?}: {e}"))
            .body;
        assert_eq!(out.faces().count(), 3, "{how:?}");
        let areas: Vec<f64> = out.faces().map(|f| one_area(&out, f.id())).collect();
        for want in [100.0 + 20.0 * rise, floor_area] {
            assert!(
                areas.iter().any(|&a| rel(a, want) < 1e-9),
                "{how:?}: no face of {want} in {areas:?}"
            );
        }
        for p in [[0.0, 0.0, 8.0 + rise], [0.0, 20.0, 2.0 + rise]] {
            assert!(has_vertex(&out, p), "{how:?}: no vertex at {p:?}");
        }
        assert!((vbox(&out)[5] - (8.0 + rise)).abs() < 1e-6, "{how:?}");
        let found = with_cx(|cx| scx_check::check(&out, cx, scx_check::Scope::Full)).unwrap();
        assert!(
            found.is_clean() && found.class == Class::Sheet,
            "{how:?}: {:?}",
            found.list
        );
    }
}
