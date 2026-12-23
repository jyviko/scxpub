// Written for solidcorex. Apache-2.0.
//! PT60: the wire edges and lone vertices of a Boolean's operands are kept or dropped by
//! where they lie against the other operand (the pin's `collect_wires_and_shell_vertices`).
//! Every case is worked by hand on the unit block `a` and the block `b` from 0.5 to 1.5, with
//! wires along x at y = z = 0.75, whose lengths in the result are the closed forms.
#![allow(clippy::float_cmp)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeGeom, EdgeShape, RegionId, ShellRecord, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_testkit::bodies::made::wire;

use super::{cuboid, pt, unit};
use crate::{BooleanOp, boolean};

fn line(x0: f64, x1: f64) -> (Curve, Extent1d) {
    let l = Line::new(
        pt([x0, 0.75, 0.75]),
        scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    (Curve::Line(l), Extent1d::new(0.0, x1 - x0).unwrap())
}

/// `body` with one more wire edge from `x0` to `x1`, in its solid region or the outside.
fn with_wire(body: &Brep, x0: f64, x1: f64, solid: bool, doc: Document) -> Brep {
    let (curve, interval) = line(x0, x1);
    let mut d = body.edit();
    let s = d
        .add_vertex(VertexRecord::new(curve.point(interval.min())))
        .unwrap();
    let e = d
        .add_vertex(VertexRecord::new(curve.point(interval.max())))
        .unwrap();
    let edge = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            [s, e],
        ))
        .unwrap();
    let region = if solid {
        body.regions().find(|r| r.is_solid()).unwrap().id()
    } else {
        RegionId::OUTSIDE
    };
    let mut sh = ShellRecord::new(region);
    sh.wires.push(edge);
    d.add_shell(sh).unwrap();
    d.finish(&doc)
        .map_err(|u| format!("{:?}", u.cause))
        .unwrap()
        .0
}

/// `body` with one lone vertex at `p`, in the outside region or its solid one.
fn with_lone(body: &Brep, p: [f64; 3], solid: bool, doc: Document) -> Brep {
    let mut d = body.edit();
    let v = d.add_vertex(VertexRecord::new(pt(p))).unwrap();
    let region = if solid {
        body.regions().find(|r| r.is_solid()).unwrap().id()
    } else {
        RegionId::OUTSIDE
    };
    let mut sh = ShellRecord::new(region);
    sh.lone_vertices.push(v);
    d.add_shell(sh).unwrap();
    d.finish(&doc)
        .map_err(|u| format!("{:?}", u.cause))
        .unwrap()
        .0
}

fn lone_body(p: [f64; 3], doc: Document) -> Brep {
    let mut d = scx_brep::Draft::new();
    let v = d.add_vertex(VertexRecord::new(pt(p))).unwrap();
    let mut sh = ShellRecord::new(RegionId::OUTSIDE);
    sh.lone_vertices.push(v);
    d.add_shell(sh).unwrap();
    d.finish(&doc)
        .map_err(|u| format!("{:?}", u.cause))
        .unwrap()
        .0
}

fn wire_body(x0: f64, x1: f64, doc: Document) -> Brep {
    let (curve, interval) = line(x0, x1);
    wire(&curve, interval, &doc).unwrap()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e}"))
        .body
}

/// The wire edges of `body`, as (length, whether in a solid region), by length.
fn wires(body: &Brep) -> Vec<(f64, bool)> {
    let mut out: Vec<(f64, bool)> = Vec::new();
    for s in body.shells() {
        for &e in &s.record().wires {
            let ed = body.edge(e).unwrap();
            let EdgeShape::Curve { interval, .. } = ed.shape() else {
                panic!("not a curve")
            };
            out.push((interval.length(), s.region().is_solid()));
        }
    }
    out.sort_by(|p, q| p.0.total_cmp(&q.0));
    out
}

fn lone(body: &Brep) -> Vec<bool> {
    body.shells()
        .flat_map(|s| {
            let solid = s.region().is_solid();
            s.record().lone_vertices.iter().map(move |_| solid)
        })
        .collect()
}

fn close(got: &[(f64, bool)], want: &[(f64, bool)]) {
    assert_eq!(got.len(), want.len(), "{got:?} against {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!(
            (g.0 - w.0).abs() < 1e-9 && g.1 == w.1,
            "{got:?} against {want:?}"
        );
    }
}

#[test]
fn a_wire_of_b_apart_from_a_is_kept_by_a_union_only() {
    let doc = Document::default();
    let (a, w) = (unit(doc), wire_body(2.0, 3.0, doc));
    close(&wires(&run(&a, &w, BooleanOp::Union, doc)), &[(1.0, false)]);
    assert!(wires(&run(&a, &w, BooleanOp::Subtract, doc)).is_empty());
    assert!(wires(&run(&a, &w, BooleanOp::Intersect, doc)).is_empty());
}

#[test]
fn a_wire_of_b_inside_a_is_kept_by_a_subtraction_and_an_intersection() {
    let doc = Document::default();
    let (a, w) = (unit(doc), wire_body(0.2, 0.8, doc));
    assert!(wires(&run(&a, &w, BooleanOp::Union, doc)).is_empty());
    // a - w is a, with w in its material; a ∩ w has no solid, w is in the outside.
    let sub = run(&a, &w, BooleanOp::Subtract, doc);
    assert_eq!(sub.faces().count(), 6);
    close(&wires(&sub), &[(0.6, true)]);
    let int = run(&a, &w, BooleanOp::Intersect, doc);
    assert_eq!(int.faces().count(), 0);
    close(&wires(&int), &[(0.6, false)]);
}

#[test]
fn a_wire_of_b_through_a_is_cut_at_the_faces() {
    let doc = Document::default();
    let (a, w) = (unit(doc), wire_body(-1.0, 2.0, doc));
    // [-1, 0] and [1, 2] outside, [0, 1] inside.
    close(
        &wires(&run(&a, &w, BooleanOp::Union, doc)),
        &[(1.0, false), (1.0, false)],
    );
    close(
        &wires(&run(&a, &w, BooleanOp::Subtract, doc)),
        &[(1.0, true)],
    );
}

#[test]
fn a_wire_of_a_is_cut_where_b_crosses_it() {
    let doc = Document::default();
    let a = with_wire(&unit(doc), 0.2, 0.8, true, doc);
    let b = cuboid([0.5; 3], [1.5; 3], doc);
    // The wire crosses b's face x = 0.5: [0.2, 0.5] outside b, [0.5, 0.8] inside b.
    for (op, faces) in [
        (BooleanOp::Union, 18),
        (BooleanOp::Subtract, 9),
        (BooleanOp::Intersect, 6),
    ] {
        let r = run(&a, &b, op, doc);
        assert!(
            r.faces().count() >= 6 && r.faces().count() <= faces,
            "{op:?}"
        );
        let w = wires(&r);
        close(&w, &[(0.3, true)]);
    }
}

#[test]
fn the_solid_part_is_what_the_operands_without_wires_give() {
    let doc = Document::default();
    let plain = unit(doc);
    let a = with_wire(&plain, 0.2, 0.8, true, doc);
    let b = cuboid([0.5; 3], [1.5; 3], doc);
    for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
        let (with, without) = (run(&a, &b, op, doc), run(&plain, &b, op, doc));
        assert_eq!(with.faces().count(), without.faces().count(), "{op:?}");
        assert_eq!(with.edges().count() - 1, without.edges().count(), "{op:?}");
    }
}

#[test]
fn lone_vertices_follow_the_same_rule() {
    let doc = Document::default();
    let a = unit(doc);
    let inside = lone_body([0.5; 3], doc);
    assert!(inside.faces().next().is_none());
    // b's lone vertex at the middle of a: dropped by a union, kept by a subtraction.
    assert!(lone(&run(&a, &inside, BooleanOp::Union, doc)).is_empty());
    assert_eq!(
        lone(&run(&a, &inside, BooleanOp::Subtract, doc)),
        vec![true]
    );
    // a's own lone vertex in b's void: kept by a union and a subtraction, dropped by an
    // intersection.
    let a2 = with_lone(&a, [0.25; 3], true, doc);
    let b = cuboid([0.5; 3], [1.5; 3], doc);
    assert_eq!(lone(&run(&a2, &b, BooleanOp::Union, doc)), vec![true]);
    assert_eq!(lone(&run(&a2, &b, BooleanOp::Subtract, doc)), vec![true]);
    assert!(lone(&run(&a2, &b, BooleanOp::Intersect, doc)).is_empty());
}

/// The unit block with a wire from its corner at the origin out along -x to (-1, 0, 0), in
/// the shell that holds the faces: the wire shares the face shell's vertex.
fn hanging_wire(doc: Document) -> Brep {
    let a = unit(doc);
    let mut d = a.edit();
    let s = a.vertices().find(|v| v.point() == pt([0.0; 3])).unwrap();
    let curve =
        Curve::Line(Line::new(s.point(), scx_num::vector3d::Vec3::new(-1.0, 0.0, 0.0)).unwrap());
    let interval = Extent1d::new(0.0, 1.0).unwrap();
    let e = d.add_vertex(VertexRecord::new(curve.point(1.0))).unwrap();
    let edge = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve { curve, interval },
            [s.id(), e],
        ))
        .unwrap();
    let shell = a
        .shells()
        .find(|s| s.faces().next().is_some() && !s.region().is_solid())
        .unwrap()
        .id();
    d.shell_mut(shell).unwrap().wires.push(edge);
    d.finish(&doc)
        .map_err(|u| format!("{:?}", u.cause))
        .unwrap()
        .0
}

/// The wire edges of `body` that share a vertex with a face, as (length, whether in a
/// solid region), each checked to lie in a shell that also holds faces.
fn attached(body: &Brep) -> Vec<(f64, bool)> {
    let mut out = Vec::new();
    for s in body.shells() {
        for &e in &s.record().wires {
            let ed = body.edge(e).unwrap();
            let at_face = [ed.start(), ed.end()]
                .iter()
                .any(|v| v.edges().any(|x| !x.is_wire()));
            if !at_face {
                continue;
            }
            assert!(
                s.faces().next().is_some(),
                "{e}: attached wire in a wire shell"
            );
            let EdgeShape::Curve { interval, .. } = ed.shape() else {
                panic!("not a curve")
            };
            out.push((interval.length(), s.region().is_solid()));
        }
    }
    out
}

/// PF1294 (the pin's `intersect_topology` meets wire edges in any shell): a wire hanging off
/// a vertex of a face shell is cut and placed as any wire; where the result keeps the vertex,
/// the kept stretch stays on it, in the result's face shell of the stretch's region.
#[test]
fn a_wire_hanging_off_a_kept_face_vertex_stays_on_it() {
    let doc = Document::default();
    let a = hanging_wire(doc);
    let b = cuboid([0.5; 3], [1.5; 3], doc);
    // The corner is far from b: a union and a subtraction keep it and the whole wire, in
    // the outside; an intersection drops both (the wire lies in b's void).
    for op in [BooleanOp::Union, BooleanOp::Subtract] {
        let r = run(&a, &b, op, doc);
        close(&attached(&r), &[(1.0, false)]);
        close(&wires(&r), &[(1.0, false)]);
    }
    assert!(wires(&run(&a, &b, BooleanOp::Intersect, doc)).is_empty());
}

/// A block over the corner takes the vertex away: the wire's stretch inside it goes, and the
/// stretch beyond is kept as a wire of its own shell.
#[test]
fn a_wire_whose_face_vertex_is_cut_away_is_kept_free() {
    let doc = Document::default();
    let a = hanging_wire(doc);
    let b = cuboid([-0.5; 3], [0.5; 3], doc);
    let r = run(&a, &b, BooleanOp::Subtract, doc);
    assert!(attached(&r).is_empty());
    close(&wires(&r), &[(0.5, false)]);
}

fn vertical_wire(at: [f64; 2], doc: Document) -> Brep {
    let l = Line::new(
        pt([at[0], at[1], 0.0]),
        scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    wire(&Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap(), &doc).unwrap()
}

fn with_cx<T>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

#[test]
fn combine_keeps_the_wires_as_boolean_does() {
    let doc = Document::default();
    let (a, w) = (unit(doc), wire_body(-1.0, 2.0, doc));
    let got = with_cx(doc, |cx| {
        crate::combine(&a, &w, &crate::Rule::of(BooleanOp::Union), cx).unwrap()
    });
    close(&wires(&got.body), &[(1.0, false), (1.0, false)]);
    let got = with_cx(doc, |cx| {
        crate::combine(&a, &w, &crate::Rule::of(BooleanOp::Subtract), cx).unwrap()
    });
    close(&wires(&got.body), &[(1.0, true)]);
}

#[test]
fn merge_keeps_the_wires_of_every_operand_its_selection_keeps() {
    let doc = Document::default();
    let a = unit(doc);
    let b = cuboid([3.0, 0.0, 0.0], [4.0, 1.0, 1.0], doc);
    // A wire from x = 0.5 to x = 3.5 along the middle: inside a, the gap, inside b.
    let w = wire_body(0.5, 3.5, doc);
    let merged = with_cx(doc, |cx| crate::merge(&[&a, &b, &w], cx).unwrap());
    let union = with_cx(doc, |cx| {
        merged
            .select(&crate::Rule::of(BooleanOp::Union), cx)
            .unwrap()
    });
    // Only the gap (x from 1 to 3) is outside both blocks.
    close(&wires(&union.body), &[(2.0, false)]);
}

#[test]
fn boolean_all_folds_operand_wires_through() {
    let doc = Document::default();
    let a = unit(doc);
    let b = cuboid([3.0, 0.0, 0.0], [4.0, 1.0, 1.0], doc);
    let w = wire_body(0.5, 3.5, doc);
    let got = with_cx(doc, |cx| {
        crate::boolean_all(&a, &[&b, &w], BooleanOp::Union, cx).unwrap()
    });
    close(&wires(&got.body), &[(2.0, false)]);
}

#[test]
fn a_wire_along_an_edge_the_selection_removes_is_kept_as_a_wire() {
    let doc = Document::default();
    // Two blocks sharing the face x = 1; their union removes the edge x = 1, y = 0.
    let a = unit(doc);
    let b = cuboid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0], doc);
    let w = vertical_wire([1.0, 0.0], doc);
    let merged = with_cx(doc, |cx| crate::merge(&[&a, &b, &w], cx).unwrap());
    let union = with_cx(doc, |cx| {
        merged
            .select(&crate::Rule::of(BooleanOp::Union), cx)
            .unwrap()
    });
    let kept = wires(&union.body);
    assert_eq!(kept.len(), 1, "{kept:?}");
    assert!((kept[0].0 - 1.0).abs() < 1e-9);
    // A subtraction does not keep the tool's wire along an edge.
    let sub = with_cx(doc, |cx| {
        merged
            .select(&crate::Rule::of(BooleanOp::Subtract), cx)
            .unwrap()
    });
    assert!(wires(&sub.body).is_empty());
}

/// The intervals of the wire edges of `body`, in order.
fn intervals(body: &Brep) -> Vec<(f64, f64)> {
    let mut out: Vec<(f64, f64)> = Vec::new();
    for s in body.shells() {
        for &e in &s.record().wires {
            let ed = body.edge(e).unwrap();
            let EdgeShape::Curve { interval, .. } = ed.shape() else {
                panic!("not a curve")
            };
            out.push((interval.min(), interval.max()));
        }
    }
    out.sort_by(|p, q| p.0.total_cmp(&q.0));
    out
}

fn circle_of(radius: f64) -> Curve {
    let r = Length::from_mm(radius);
    let sense = Sense::Forward;
    Curve::Circle(Circle::new(Frame::WORLD, r, sense).unwrap())
}

/// What the full check finds wrong with `body`.
fn checked(body: &Brep, doc: Document) -> Vec<scx_check::Finding> {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(body, &mut cx, scx_check::Scope::Full)
        .unwrap()
        .list
}

const OPS: [BooleanOp; 3] = [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect];

/// Whether `a op b` is refused for the turns of the wire of operand `n`.
fn turned_away(a: &Brep, b: &Brep, op: BooleanOp, n: u32, doc: Document) -> bool {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    matches!(
        boolean(a, b, op, &mut cx),
        Err(crate::BooleanError::Unsupported(crate::BooleanUnsupported::WireTurns {
            operand,
            ..
        })) if operand.raw() == n
    )
}

/// PF7263: a wire longer than its curve's period that another body crosses, or bounds a part of,
/// where it passes more than once, is refused by name in every operation and both orders: its two
/// passes would be two edges at one place. On the circle of radius 2 the block is crossed at
/// `asin(1/4)` and `pi / 6`, or lies over that arc on its bottom face; on the ellipse of
/// semi-axes 2 and 1 at `pi / 6` and `5 pi / 6`.
#[test]
fn a_wire_cut_where_it_passes_twice_is_refused() {
    use core::f64::consts::{FRAC_PI_6, PI, SQRT_2, TAU};

    let doc = Document::default();
    let (p, q) = (scx_num::fmath::asin(0.25), FRAC_PI_6);
    let mid = 0.5 * (p + q);
    let circle = circle_of(2.0);
    let ellipse = Curve::Ellipse(
        scx_curve::Ellipse::new(
            Frame::WORLD,
            Length::from_mm(2.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let through = cuboid([1.0, 0.5, -1.0], [3.0, 1.0, 1.0], doc);
    let under = cuboid([1.0, 0.5, 0.0], [3.0, 1.0, 1.0], doc);
    let corner = cuboid([0.0, SQRT_2, 0.0], [SQRT_2, 3.0, 1.0], doc);
    let above = cuboid([-3.0, 0.5, -1.0], [3.0, 2.0, 1.0], doc);
    let far = scx_num::fmath::powi(2.0, 54) * TAU;
    let cases: [(&str, &Curve, &Brep, f64, f64); 9] = [
        ("one and a half turns", &circle, &through, 0.0, 3.0 * PI),
        ("from a cut", &circle, &through, p, p + 3.0 * PI),
        ("many turns", &circle, &through, 3.0, 3.0 + 1e9),
        ("over by one cut", &circle, &through, p - 0.1, p + 0.1 + TAU),
        ("along the face", &circle, &under, 0.0, 3.0 * PI),
        // neither end of the stretch on the face is passed twice, a part of it is
        (
            "along it, from inside",
            &circle,
            &under,
            mid,
            mid + 0.01 + TAU,
        ),
        ("at the corner", &circle, &corner, 0.0, 3.0 * PI),
        ("an ellipse", &ellipse, &above, 0.0, 3.0 * PI),
        // a turn on is the same number there
        ("turns not told apart", &circle, &through, far, far + 512.0),
    ];
    for (what, curve, block, lo, hi) in cases {
        let w = wire(curve, Extent1d::new(lo, hi).unwrap(), &doc).unwrap();
        for op in OPS {
            assert!(
                turned_away(&w, block, op, 0, doc),
                "{what}: wire {op:?} block"
            );
            assert!(
                turned_away(block, &w, op, 1, doc),
                "{what}: block {op:?} wire"
            );
        }
    }
}

/// PF7263: just under a turn, a turn, a rounding over one, and over one by an arc with no cut in
/// it: the block cuts the wire once at each side, in every operation and both orders, and the
/// pieces are as long as the circle's angles say.
#[test]
fn a_wire_cut_only_where_it_passes_once_is_cut_there() {
    use core::f64::consts::{FRAC_PI_6, TAU};

    let doc = Document::default();
    let (p, q) = (scx_num::fmath::asin(0.25), FRAC_PI_6);
    let block = cuboid([1.0, 0.5, -1.0], [3.0, 1.0, 1.0], doc);
    let lo = p - 0.1;
    for over in [-0.05, 0.0, 1e-9, 0.05] {
        let hi = lo + TAU + over;
        let w = wire(&circle_of(2.0), Extent1d::new(lo, hi).unwrap(), &doc).unwrap();
        for op in OPS {
            for (a, b, wire_first) in [(&w, &block, true), (&block, &w, false)] {
                let body = run(a, b, op, doc);
                let free = [(lo, p), (q, hi)];
                let held = [(p, q)];
                let want: &[_] = match op {
                    BooleanOp::Union => &free,
                    BooleanOp::Subtract if wire_first => &free,
                    _ => &held,
                };
                let got = intervals(&body);
                assert!(
                    got.len() == want.len()
                        && got
                            .iter()
                            .zip(want)
                            .all(|(g, w)| (g.0 - w.0).abs() < 1e-9 && (g.1 - w.1).abs() < 1e-9),
                    "{over}, {op:?}, wire first {wire_first}: {got:?} against {want:?}"
                );
                // the ends of a wire of one turn are the two vertices at one place it came with
                if over.abs() > 1e-6 {
                    let found = checked(&body, doc);
                    assert!(found.is_empty(), "{over}, {op:?}, {wire_first}: {found:?}");
                }
            }
        }
    }
}

/// PF7263: a long wire that no operation cuts stays one edge with two vertices, wherever it
/// starts and however many its turns: one that touches a block's face from outside, at `pi / 2`
/// of each turn, one inside a block and one apart from it. Neither its turns nor the size of its
/// parameters refuse it.
#[test]
fn a_long_wire_nothing_cuts_stays_one_edge() {
    use core::f64::consts::{FRAC_PI_2, PI, TAU};

    let doc = Document::default();
    let touched = cuboid([-1.0, 2.0, -1.0], [1.0, 3.0, 1.0], doc);
    let round = cuboid([-3.0, -3.0, -1.0], [3.0, 3.0, 1.0], doc);
    let within = cuboid([-0.5, -0.5, -1.0], [0.5, 0.5, 1.0], doc);
    let far = scx_num::fmath::powi(2.0, 54) * TAU;
    for (lo, hi) in [
        (0.0, 3.0 * PI),
        (1.0, 1.0 + 3.0 * PI),
        (FRAC_PI_2, FRAC_PI_2 + 3.0 * PI),
        (0.0, 1e9),
        (far, far + 512.0),
    ] {
        let w = wire(&circle_of(2.0), Extent1d::new(lo, hi).unwrap(), &doc).unwrap();
        for (block, solid) in [(&touched, false), (&within, false), (&round, true)] {
            for (a, b) in [(&w, block), (block, &w)] {
                let body = run(a, b, BooleanOp::Union, doc);
                let want: &[_] = if solid { &[] } else { &[(lo, hi)] };
                assert_eq!(intervals(&body), want);
                assert_eq!(body.vertices().count(), 8 + 2 * want.len());
            }
        }
    }
}

/// PF7263: a long wire far along its parameters, whose cuts all lie where it passes once, is cut
/// there, as near as its parameters say.
#[test]
fn a_far_wire_cut_on_its_first_turn_alone_is_not_refused() {
    use core::f64::consts::TAU;

    let doc = Document::default();
    let block = cuboid([1.0, 0.5, -1.0], [3.0, 1.0, 1.0], doc);
    // from 1 radian on, past the block, to 1.5 a turn later: the block's one pass is between
    let lo = scx_num::fmath::powi(2.0, 34) * TAU + 1.0;
    let hi = lo + TAU + 0.5;
    let w = wire(&circle_of(2.0), Extent1d::new(lo, hi).unwrap(), &doc).unwrap();
    for (a, b) in [(&w, &block), (&block, &w)] {
        let body = run(a, b, BooleanOp::Union, doc);
        let got = intervals(&body);
        let start = lo - 1.0 + TAU;
        let want = [
            (lo, start + scx_num::fmath::asin(0.25)),
            (start + core::f64::consts::FRAC_PI_6, hi),
        ];
        // the parameters are 1.5e-5 apart there
        assert!(
            got.len() == 2
                && got
                    .iter()
                    .zip(want)
                    .all(|(g, w)| (g.0 - w.0).abs() < 5e-5 && (g.1 - w.1).abs() < 5e-5),
            "{got:?} against {want:?}"
        );
    }
}

/// `body` passes the full check, but for the vertices at `at` where that many wires hang off its
/// faces: the check lists each as not manifold, as it does for a wire's own body (PF1294), the
/// faces and each wire a piece.
fn clean(name: &str, body: &Brep, at: &[([f64; 3], usize)], doc: Document) {
    let r = scx_check::check(
        body,
        &mut scx_brep::op::PlainCx::new().cx(&doc),
        scx_check::Scope::Full,
    )
    .unwrap();
    assert!(r.undecided.is_empty(), "{name}: {r:?}");
    let got: Vec<_> = r
        .list
        .iter()
        .map(|f| match f {
            scx_check::Finding::VertexNotManifold { vertex, pieces } => {
                (body.vertex(*vertex).unwrap().point(), *pieces)
            }
            other => panic!("{name}: {other:?}"),
        })
        .collect();
    let want: Vec<_> = at.iter().map(|&(p, wires)| (pt(p), 1 + wires)).collect();
    assert_eq!(got, want, "{name}");
}

fn segment(a: [f64; 3], b: [f64; 3], doc: Document) -> Brep {
    let (a, d) = (pt(a), pt(b) - pt(a));
    // a unit direction, so that the parameter is the length
    let l = Line::new(a, d * (1.0 / d.length())).unwrap();
    wire(
        &Curve::Line(l),
        Extent1d::new(0.0, d.length()).unwrap(),
        &doc,
    )
    .unwrap()
}

/// The arc of radius `r` round `c` over `[t0, t1]`, from the direction `x` towards `y`.
fn arc(c: [f64; 3], x: [f64; 3], y: [f64; 3], r: f64, t: [f64; 2], doc: Document) -> Brep {
    let v = |a: [f64; 3]| scx_num::vector3d::Vec3::new(a[0], a[1], a[2]);
    let frame = Frame::new(pt(c), v(x).cross(v(y)), v(x)).unwrap();
    let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
    wire(&Curve::Circle(c), Extent1d::new(t[0], t[1]).unwrap(), &doc).unwrap()
}

/// Wires against the corner of the unit block at the origin: (name, wire, the lengths a union
/// keeps outside, the lengths inside that a subtraction from the block keeps). The lengths are
/// the closed forms; `true` where the kept stretches end at the corner.
type AtCorner = (&'static str, Brep, Vec<f64>, Vec<f64>);

fn at_the_corner(doc: Document) -> Vec<AtCorner> {
    let (o, q) = ([0.0; 3], std::f64::consts::FRAC_PI_2);
    let (r2, r3) = (2.0_f64.sqrt(), 3.0_f64.sqrt());
    // Towards the corner along (1, 1, 1) at angle 0, its centre 2 away square to that: it
    // leaves the block's corner outwards for angles below 0 and goes in for those above.
    let through = arc(
        [r2, -r2, 0.0],
        [-1.0, 1.0, 0.0],
        [1.0, 1.0, 1.0],
        2.0,
        [-0.5, 0.2],
        doc,
    );
    vec![
        (
            "along an axis to it",
            segment([-1.0, 0.0, 0.0], o, doc),
            vec![1.0],
            vec![],
        ),
        (
            "from it",
            segment(o, [-1.0, 0.0, 0.0], doc),
            vec![1.0],
            vec![],
        ),
        ("askew to it", segment([-1.0; 3], o, doc), vec![r3], vec![]),
        (
            "inside to it",
            segment([0.5; 3], o, doc),
            vec![],
            vec![0.5 * r3],
        ),
        (
            "through it into the block",
            segment([-1.0; 3], [0.5; 3], doc),
            vec![r3],
            vec![0.5 * r3],
        ),
        (
            "past it",
            segment([1.0, -1.0, 0.0], [-1.0, 1.0, 0.0], doc),
            vec![r2, r2],
            vec![],
        ),
        (
            "an arc to it",
            arc(
                [-1.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, -1.0, 0.0],
                1.0,
                [0.0, q],
                doc,
            ),
            vec![q],
            vec![],
        ),
        (
            "an arc past it",
            arc(
                [-1.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, -1.0, 0.0],
                1.0,
                [-q, q],
                doc,
            ),
            vec![q, q],
            vec![],
        ),
        ("an arc through it", through, vec![1.0], vec![0.4]),
    ]
}

/// PF7354: a wire that ends at a vertex of the other operand, or is cut there, shares that
/// vertex in the result, in the face shell of its region: every operation, both orders.
#[test]
fn a_wire_at_a_vertex_of_the_other_operand_shares_it() {
    let doc = Document::default();
    let a = unit(doc);
    for (name, w, out, inside) in at_the_corner(doc) {
        // without the block there is no corner to part the wire at
        let whole: Vec<f64> = match out[..] {
            [] => vec![],
            _ => vec![out.iter().sum()],
        };
        let want = |l: &[f64], solid: bool| l.iter().map(|&l| (l, solid)).collect::<Vec<_>>();
        for (op, block_first, kept, solid) in [
            (BooleanOp::Union, true, &out, false),
            (BooleanOp::Union, false, &out, false),
            (BooleanOp::Subtract, true, &inside, true),
            (BooleanOp::Subtract, false, &whole, false),
            (BooleanOp::Intersect, true, &inside, false),
            (BooleanOp::Intersect, false, &inside, false),
        ] {
            let (first, second) = if block_first { (&a, &w) } else { (&w, &a) };
            let name = format!("{name}: {op:?}, block first {block_first}");
            let r = run(first, second, op, doc);
            let mut got = wires(&r);
            // an arc's lengths are its angles times its radius
            if name.starts_with("an arc through") {
                for g in &mut got {
                    g.0 *= 2.0;
                }
            }
            close(&got, &want(kept, solid));
            let block = op == BooleanOp::Union || (op == BooleanOp::Subtract && block_first);
            assert_eq!(r.faces().len(), if block { 6 } else { 0 }, "{name}");
            let hung = if block { kept.len() } else { 0 };
            let at = [([0.0; 3], hung)];
            clean(&name, &r, if hung == 0 { &[] } else { &at }, doc);
            // no vertex of the block is doubled, and each stretch adds its far end alone
            if block {
                assert_eq!(r.vertices().len(), 8 + kept.len(), "{name}");
                assert_eq!(attached(&r).len(), kept.len(), "{name}");
            }
        }
    }
}

/// The report's own case (PF7354).
#[test]
fn a_wire_to_the_corner_of_an_offset_block_shares_it() {
    let doc = Document::default();
    let a = cuboid([0.0, 0.75, 0.75], [1.0, 2.0, 2.0], doc);
    let r = run(&a, &wire_body(-1.0, 0.0, doc), BooleanOp::Union, doc);
    clean("the report's", &r, &[([0.0, 0.75, 0.75], 1)], doc);
    assert_eq!(r.vertices().len(), 9);
    close(&attached(&r), &[(1.0, false)]);
}

/// Wires whose end is on an edge or a face, not at a vertex, end there at a vertex of their own.
#[test]
fn a_wire_on_an_edge_or_a_face_keeps_its_own_end() {
    let doc = Document::default();
    let a = unit(doc);
    for (name, from, to) in [
        ("edge", [0.5, -1.0, -1.0], [0.5, 0.0, 0.0]),
        ("face", [0.5, 0.5, -1.0], [0.5, 0.5, 0.0]),
    ] {
        let w = segment(from, to, doc);
        for (x, y) in [(&a, &w), (&w, &a)] {
            let r = run(x, y, BooleanOp::Union, doc);
            clean(name, &r, &[], doc);
            assert_eq!((r.vertices().len(), wires(&r).len()), (10, 1), "{name}");
        }
    }
}

/// The ends of wires that are at one place are one vertex: two edges of one path, the wires of
/// two operands end to end, and a closed wire's start and end.
#[test]
fn wire_ends_at_one_place_are_one_vertex() {
    let doc = Document::default();
    let far = cuboid([5.0; 3], [6.0; 3], doc);
    let (p, q, r) = ([0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]);
    let (first, second) = (segment(p, q, doc), segment(q, r, doc));
    let path = run(&first, &second, BooleanOp::Union, doc);
    clean("end to end", &path, &[], doc);
    assert_eq!((path.vertices().len(), path.shells().len()), (3, 1));
    let with_block = run(&far, &path, BooleanOp::Union, doc);
    clean("a path of two edges", &with_block, &[], doc);
    assert_eq!(with_block.vertices().len(), 8 + 3);
    let ring = arc(
        p,
        q,
        [0.0, 1.0, 0.0],
        1.0,
        [0.0, std::f64::consts::TAU],
        doc,
    );
    let ring = run(&far, &ring, BooleanOp::Union, doc);
    clean("a closed wire", &ring, &[], doc);
    assert_eq!(ring.vertices().len(), 8 + 1);
    // Far out, where a step of z is longer than the resolution; the common end is exact.
    let up = |p: [f64; 3]| [p[0], p[1], scx_num::fmath::powi(2.0, 36)];
    let (first, second) = (segment(up(p), up(q), doc), segment(up(q), up(r), doc));
    for (a, b) in [(&first, &second), (&second, &first)] {
        let path = run(a, b, BooleanOp::Union, doc);
        assert_eq!((path.vertices().len(), path.shells().len()), (3, 1));
    }
}

fn vertex_points(body: &Brep) -> Vec<scx_num::vector3d::Point3> {
    body.vertices().map(scx_brep::Vertex::point).collect()
}

/// An end a few microns off the corner, within the resolution, is at it.
#[test]
fn a_wire_ending_within_coincidence_of_a_vertex_shares_it() {
    let doc = Document::default();
    let a = unit(doc);
    for off in [-6e-6, 6e-6] {
        let w = segment([-1.0, 0.0, 0.0], [off, 0.0, 0.0], doc);
        let r = run(&a, &w, BooleanOp::Union, doc);
        clean(
            &format!("{off:e}: {:?}", vertex_points(&r)),
            &r,
            &[([0.0; 3], 1)],
            doc,
        );
        assert_eq!(r.vertices().len(), 9, "{off:e}");
        assert_eq!(attached(&r).len(), 1, "{off:e}");
    }
}

/// A wire from a corner of one block to a corner of another makes the outside shells of the two
/// one, as the pin does (three shells, 16 vertices, 25 edges).
#[test]
fn a_wire_between_the_corners_of_two_blocks_joins_their_shells() {
    let doc = Document::default();
    let (a, b) = (unit(doc), cuboid([3.0, 0.0, 0.0], [4.0, 1.0, 1.0], doc));
    let two = run(&a, &b, BooleanOp::Union, doc);
    assert_eq!(two.shells().len(), 4);
    let w = segment([1.0, 0.0, 0.0], [3.0, 0.0, 0.0], doc);
    for (x, y) in [(&two, &w), (&w, &two)] {
        let r = run(x, y, BooleanOp::Union, doc);
        clean(
            "a bridge",
            &r,
            &[([1.0, 0.0, 0.0], 1), ([3.0, 0.0, 0.0], 1)],
            doc,
        );
        assert_eq!(
            (r.vertices().len(), r.edges().len(), r.shells().len()),
            (16, 25, 3)
        );
        close(&attached(&r), &[(2.0, false)]);
    }
}

/// A wire edge of the tests of junctions: its ends' curve points, and each end's vertex as given
/// (its point and the accuracy it records, in mm).
type Given = ([[f64; 3]; 2], [([f64; 3], Option<f64>); 2]);

/// The wire from `a` to `b` whose vertices are at its ends, with no record.
fn exact(a: [f64; 3], b: [f64; 3]) -> Given {
    ([a, b], [(a, None), (b, None)])
}

/// A body of straight wires, each its own shell.
fn wires_of(given: &[Given], doc: Document) -> Brep {
    use scx_brep::{Draft, EdgeGeom, RegionId, ShellRecord, VertexRecord};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;

    let mut draft = Draft::new();
    for &([a, b], ends) in given {
        let v = ends.map(|(p, acc)| {
            let mut rec = VertexRecord::new(pt(p));
            rec.accuracy = acc.map(|mm| {
                std::sync::Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
                    basis: Basis::Measured,
                })
            });
            draft.add_vertex(rec).unwrap()
        });
        let d = pt(b) - pt(a);
        let line = Line::new(pt(a), d * (1.0 / d.length())).unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Line(line),
            interval: Extent1d::new(0.0, d.length()).unwrap(),
        };
        let e = draft.add_edge(EdgeGeom::new(shape, v)).unwrap();
        let mut shell = ShellRecord::new(RegionId::OUTSIDE);
        shell.wires.push(e);
        draft.add_shell(shell).unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// What a body of wires is, whatever the order of its parts: how many edges each shell of wires
/// has, each vertex's point and record, the ends' gaps, and the full check's findings by kind.
#[derive(Debug, PartialEq)]
struct Pieces {
    shells: Vec<usize>,
    vertices: Vec<([f64; 3], f64)>,
    gaps: Vec<f64>,
    not_manifold: usize,
    close: usize,
}

fn pieces(body: &Brep, doc: Document) -> Pieces {
    let acc = |v: scx_brep::Vertex<'_>| v.accuracy().map_or(0.0, |r| r.acc.length().mm());
    let mut shells: Vec<usize> = body
        .shells()
        .map(|s| s.record().wires.len())
        .filter(|&n| n > 0)
        .collect();
    shells.sort_unstable();
    let mut vertices: Vec<_> = body
        .vertices()
        .map(|v| ([v.point().x, v.point().y, v.point().z], acc(v)))
        .collect();
    vertices.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut gaps = Vec::new();
    for e in body.edges().filter(|e| e.is_wire()) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("not a curve")
        };
        for (t, v) in [interval.min(), interval.max()]
            .into_iter()
            .zip(e.geometry().ends)
        {
            gaps.push(curve.point(t).distance(body.vertex(v).unwrap().point()));
        }
    }
    gaps.sort_by(f64::total_cmp);
    let (mut not_manifold, mut close) = (0, 0);
    for f in checked(body, doc) {
        match f {
            scx_check::Finding::VertexNotManifold { .. } => not_manifold += 1,
            scx_check::Finding::VerticesWithinCoincidence { .. } => close += 1,
            other => panic!("{other:?}"),
        }
    }
    Pieces {
        shells,
        vertices,
        gaps,
        not_manifold,
        close,
    }
}

/// The union of the wires `a` and `b`, the same in either order of the two and of `a`'s edges.
fn joined_in_every_order(a: &[Given], b: &[Given], doc: Document) -> Pieces {
    let turned: Vec<Given> = a.iter().rev().copied().collect();
    let b = wires_of(b, doc);
    let mut all = Vec::new();
    for a in [a, &turned] {
        let a = wires_of(a, doc);
        for (x, y) in [(&a, &b), (&b, &a)] {
            all.push(pieces(&run(x, y, BooleanOp::Union, doc), doc));
        }
    }
    let first = all.remove(0);
    for other in all {
        assert_eq!(first, other);
    }
    first
}

/// Which ends of wires are one vertex does not hang on the order of the operands or of their
/// edges (PF7354). Three ends in a row, the middle one within coincidence of both others and those
/// not of each other, are no one place: each keeps its vertex, and the check names both pairs.
/// Nearer, they are one.
#[test]
fn wire_ends_in_a_row_are_joined_alike_in_every_order() {
    let doc = Document::default();
    let z = doc.resolution().zone().mm();
    let up = exact([0.0; 3], [0.0, 1.0, 0.0]);
    for (left, right, one) in [
        (-0.75, 0.75, false),
        (-0.7, 0.8, false),
        (-0.45, 0.45, true),
        (-0.3, 0.6, true),
    ] {
        let a = [
            exact([left * z, 0.0, 0.0], [-1.0, 0.0, 0.0]),
            exact([right * z, 0.0, 0.0], [1.0, 0.0, 0.0]),
        ];
        let got = joined_in_every_order(&a, &[up], doc);
        let what = format!("{left}, {right}: {got:?}");
        if one {
            assert_eq!(
                (&got.shells[..], got.vertices.len()),
                (&[3][..], 4),
                "{what}"
            );
            assert_eq!((got.not_manifold, got.close), (0, 0), "{what}");
            // the one of least coordinates stands for them
            assert!(
                got.gaps.iter().all(|&g| g <= (right - left) * z + 1e-12),
                "{what}"
            );
            assert!(
                got.vertices.contains(&([left * z, 0.0, 0.0], 0.0)),
                "{what}"
            );
        } else {
            assert_eq!(
                (&got.shells[..], got.vertices.len()),
                (&[1, 1, 1][..], 6),
                "{what}"
            );
            assert_eq!((got.not_manifold, got.close), (0, 2), "{what}");
            assert!(got.gaps.iter().all(|&g| g < 1e-12), "{what}");
        }
    }
}

/// An end moved to a junction's vertex is within what the check allows it there: the widest record
/// of the ends is kept, and an end whose own gap and the move are more than that is not joined.
#[test]
fn a_junction_keeps_the_widest_record_and_every_end_near_it() {
    let doc = Document::default();
    let z = doc.resolution().zone().mm();
    let at = |x: f64| [x * z, 0.0, 0.0];
    let left = exact(at(0.0), [-1.0, 0.0, 0.0]);
    // the second ray's start is known to 4 zones
    let wide = (
        [at(3.0), [1.0, 0.0, 0.0]],
        [(at(3.0), Some(4.0 * z)), ([1.0, 0.0, 0.0], None)],
    );
    let got = joined_in_every_order(&[wide], &[left], doc);
    assert_eq!(
        (&got.shells[..], got.vertices.len()),
        (&[2][..], 3),
        "{got:?}"
    );
    assert!(got.vertices.contains(&(at(3.0), 4.0 * z)), "{got:?}");
    assert_eq!((got.not_manifold, got.close), (0, 0), "{got:?}");
    assert!((got.gaps[3] - 3.0 * z).abs() < 1e-12, "{got:?}");

    // The left one's start is off its curve already, by its own record: at the other's vertex it
    // would be 7.4 zones off, with 5 allowed.
    let off = (
        [at(-4.4), [-1.0, 0.0, 0.0]],
        [(at(0.0), Some(3.5 * z)), ([-1.0, 0.0, 0.0], None)],
    );
    let got = joined_in_every_order(&[wide], &[off], doc);
    assert_eq!(
        (&got.shells[..], got.vertices.len()),
        (&[1, 1][..], 4),
        "{got:?}"
    );
    assert_eq!((got.not_manifold, got.close), (0, 1), "{got:?}");
}

/// The same at a vertex of a block's faces, which stays where it is: it takes a wire's wide record
/// where only that brings the wire's end to it.
#[test]
fn a_wide_wire_end_at_a_corner_gives_it_its_record() {
    let doc = Document::default();
    let z = doc.resolution().zone().mm();
    let block = unit(doc);
    let at = |x: f64| [-x * z, 0.0, 0.0];
    let far = [-1.0, 0.0, 0.0];
    for (acc, joined) in [(None, false), (Some(4.0 * z), true)] {
        let w = wires_of(&[([at(3.0), far], [(at(3.0), acc), (far, None)])], doc);
        for (a, b) in [(&block, &w), (&w, &block)] {
            let r = run(a, b, BooleanOp::Union, doc);
            let got = pieces(&r, doc);
            let what = format!("{acc:?}: {got:?}");
            assert_eq!(got.vertices.len(), if joined { 9 } else { 10 }, "{what}");
            assert_eq!(got.not_manifold, usize::from(joined), "{what}");
            assert_eq!(got.close, 0, "{what}");
            if joined {
                assert!(got.vertices.contains(&([0.0; 3], 4.0 * z)), "{what}");
                assert!((got.gaps[1] - 3.0 * z).abs() < 1e-12, "{what}");
            }
        }
    }
    // Two wires within a zone of the corner, on either side of it and not of each other: it is
    // the corner that both are at.
    let two = [
        exact([-0.75 * z, 0.0, 0.0], far),
        exact([0.0, -0.75 * z, 0.0], [0.0, -1.0, 0.0]),
    ];
    for given in [two, [two[1], two[0]]] {
        let w = wires_of(&given, doc);
        for (a, b) in [(&block, &w), (&w, &block)] {
            let r = run(a, b, BooleanOp::Union, doc);
            clean("two at a corner", &r, &[([0.0; 3], 2)], doc);
            assert_eq!(r.vertices().len(), 10);
        }
    }
}

/// The vertices of the faces that an end is within coincidence of as given have it before one that
/// takes another end's wider record, though that brings a nearer one within reach (the
/// coordinator's ruling on PF7354). Corners `A` at 0 and `B` at 5 zones along x, `B` known to 4: an
/// end at 2 is reached by `B` alone, and stays there when `A` takes the 3 of an end 3 zones off it
/// and is nearer. In every order of the operands, the wires and the blocks.
#[test]
fn a_corner_that_reaches_an_end_as_given_keeps_it() {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;

    let doc = Document::default();
    let z = doc.resolution().zone().mm();
    let b = [5.0 * z, 0.0, 0.0];
    let left = cuboid([-1.0, 0.0, 0.0], [0.0, 1.0, 1.0], doc);
    let right = cuboid(b, [1.0, 1.0, 1.0], doc);
    let (near, wide) = ([2.0 * z, 0.0, 0.0], [0.0, -3.0 * z, 0.0]);
    let (down, out) = ([2.0 * z, 0.0, -1.0], [0.0, -1.0, 0.0]);
    let given: [Given; 2] = [
        exact(near, down),
        ([wide, out], [(wide, Some(3.0 * z)), (out, None)]),
    ];
    let mut all = Vec::new();
    for (x, y) in [(&left, &right), (&right, &left)] {
        let two = run(x, y, BooleanOp::Union, doc);
        let v = two.vertices().find(|v| v.point() == pt(b)).unwrap().id();
        let mut draft = two.edit();
        draft.vertex_mut(v).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(4.0 * z)).unwrap(),
            basis: Basis::Measured,
        }));
        let two = draft.finish(&doc).unwrap().0;
        for given in [given, [given[1], given[0]]] {
            let w = wires_of(&given, doc);
            for (p, q) in [(&two, &w), (&w, &two)] {
                let r = run(p, q, BooleanOp::Union, doc);
                // the wire's vertex nearest the two corners
                let of = |end: [f64; 3]| {
                    let e = r
                        .edges()
                        .filter(|e| e.is_wire())
                        .find(|e| {
                            e.geometry()
                                .ends
                                .iter()
                                .any(|&v| r.vertex(v).unwrap().point().distance(pt(end)) < z)
                        })
                        .unwrap();
                    let at = e.geometry().ends.map(|v| r.vertex(v).unwrap().point());
                    if at[0].distance(pt(end)) < z {
                        at[1]
                    } else {
                        at[0]
                    }
                };
                assert_eq!((of(down), of(out)), (pt(b), pt([0.0; 3])));
                all.push(pieces(&r, doc));
            }
        }
    }
    let got = all.remove(0);
    assert_eq!(got.vertices.len(), 16 + 2, "{got:?}");
    assert!(got.vertices.contains(&([0.0; 3], 3.0 * z)), "{got:?}");
    assert!(got.vertices.contains(&(b, 4.0 * z)), "{got:?}");
    assert_eq!((got.not_manifold, got.close), (2, 0), "{got:?}");
    for other in all {
        assert_eq!(got, other);
    }
}

/// PF7263 with PF7354: a wire that passes a corner the result keeps more than once, with void on
/// both sides each time, would be cut there on each pass, so it is refused, in both unions. The
/// circle of radius 2 meets the block at that corner alone, at `pi / 4`. Also where the wire starts
/// at the corner. Passed once it is cut there; a face it touches, or a corner that goes, does not
/// cut it.
#[test]
fn a_wire_past_a_kept_corner_twice_is_refused() {
    use core::f64::consts::{FRAC_PI_4, PI, SQRT_2, TAU};

    let doc = Document::default();
    let block = cuboid([SQRT_2, SQRT_2, 0.0], [3.0, 3.0, 1.0], doc);
    let long =
        |lo: f64, hi: f64| wire(&circle_of(2.0), Extent1d::new(lo, hi).unwrap(), &doc).unwrap();
    for (lo, hi) in [
        (0.0, 3.0 * PI),
        (1.0, 1.0 + 5.0 * PI),
        (FRAC_PI_4, FRAC_PI_4 + 3.0 * PI),
        (FRAC_PI_4 - 1.0, FRAC_PI_4 + TAU),
    ] {
        let w = long(lo, hi);
        assert!(
            turned_away(&w, &block, BooleanOp::Union, 0, doc),
            "{lo}, {hi}"
        );
        assert!(
            turned_away(&block, &w, BooleanOp::Union, 1, doc),
            "{lo}, {hi}"
        );
        // the corner goes with its block
        let r = run(&w, &block, BooleanOp::Subtract, doc);
        assert_eq!(intervals(&r), [(lo, hi)]);
        // the wire goes
        assert_eq!(intervals(&run(&block, &w, BooleanOp::Subtract, doc)), []);
    }
    // a turn and a quarter that passes it once
    let w = long(1.0, 1.0 + 2.25 * PI);
    for (a, b) in [(&w, &block), (&block, &w)] {
        let got = intervals(&run(a, b, BooleanOp::Union, doc));
        assert_eq!(got.len(), 2, "{got:?}");
        assert!((got[0].1 - (FRAC_PI_4 + TAU)).abs() < 1e-9, "{got:?}");
        assert!(got[0].1 == got[1].0, "{got:?}");
    }
    // far out, where a step of z is longer than the resolution
    let far = scx_num::fmath::powi(2.0, 36);
    let block = cuboid([SQRT_2, SQRT_2, far], [3.0, 3.0, far + 1.0], doc);
    let (x, y) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let w = arc([0.0, 0.0, far], x, y, 2.0, [0.0, 3.0 * PI], doc);
    assert!(turned_away(&w, &block, BooleanOp::Union, 0, doc));
    assert!(turned_away(&block, &w, BooleanOp::Union, 1, doc));
    let face = cuboid([-1.0, 2.0, -1.0], [1.0, 3.0, 1.0], doc);
    let w = long(0.0, 3.0 * PI);
    assert_eq!(
        intervals(&run(&w, &face, BooleanOp::Union, doc)),
        [(0.0, 3.0 * PI)]
    );
}
