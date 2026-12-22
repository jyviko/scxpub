// Written for solidcorex. Apache-2.0.
//! PF3718: which two crossings of a section cut a corner of a face off
//! ([`crate::faceface::cuts_off_corner`]), on the corner at the origin of a unit block, where
//! three edges and three faces meet, and which of a section's cuts they are
//! ([`crate::faceface::cut_off`], the choice `faceface::sections` makes). The Boolean the rule is
//! for is `tests/wedge_tip.rs`.

use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, VertexId};
use scx_curve::{Curve, Line};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

use super::{pt, unit};
use crate::contact::On;
use crate::faceface::{cut_off, cuts_off_corner, on_edge_from};
use crate::geom::Operands;
use crate::points::Point;

fn vertex_at(body: &Brep, p: Point3) -> VertexId {
    body.vertices().find(|v| v.point() == p).unwrap().id()
}

/// The edge from the origin along axis `i`.
fn axis_edge(body: &Brep, i: usize) -> EdgeId {
    let mut far = [0.0; 3];
    far[i] = 1.0;
    let ends = [vertex_at(body, pt([0.0; 3])), vertex_at(body, pt(far))];
    body.edges()
        .find(|e| ends.iter().all(|v| e.ends().contains(v)))
        .unwrap()
        .id()
}

/// The face at the origin holding the edges along the axes `i` and `j`.
fn face_of(body: &Brep, i: usize, j: usize) -> Face<'_> {
    let (e, f) = (axis_edge(body, i), axis_edge(body, j));
    body.faces()
        .find(|g| {
            [e, f]
                .iter()
                .all(|&e| body.edge(e).unwrap().fins().any(|x| x.face == g.id()))
        })
        .unwrap()
}

/// Inside edge `edge`, `t` along it.
fn inside(edge: EdgeId, t: f64) -> On {
    On::Edge { edge, t }
}

#[test]
fn a_crossing_on_each_of_a_corner_s_two_edges_cuts_it_off() {
    let body = unit(Document::default());
    let corner = [On::Vertex(vertex_at(&body, pt([0.0; 3])))];
    let [x, y, _] = [0, 1, 2].map(|i| axis_edge(&body, i));
    let face = face_of(&body, 0, 1);
    let (on_x, on_y) = ([inside(x, 0.2)], [inside(y, 0.2)]);
    assert!(cuts_off_corner(face, &corner, [&on_x, &on_y]));
    assert!(cuts_off_corner(face, &corner, [&on_y, &on_x]));
}

/// A bowed edge can cross the section twice: that cuts a stretch of the edge off and leaves
/// the corner, whichever of the two edges it is.
#[test]
fn two_crossings_of_one_edge_do_not_cut_its_corner_off() {
    let body = unit(Document::default());
    let corner = [On::Vertex(vertex_at(&body, pt([0.0; 3])))];
    let face = face_of(&body, 0, 1);
    for i in [0, 1] {
        let e = axis_edge(&body, i);
        let (near, far) = ([inside(e, 0.2)], [inside(e, 0.7)]);
        assert!(!cuts_off_corner(face, &corner, [&near, &far]), "edge {i}");
    }
    // One crossing at both edges and one more on the first: the second edge has none of its own.
    let [x, y] = [0, 1].map(|i| axis_edge(&body, i));
    let (both, on_x) = ([inside(x, 0.2), inside(y, 0.2)], [inside(x, 0.7)]);
    assert!(!cuts_off_corner(face, &corner, [&both, &on_x]));
}

/// Two edges that end at the vertex but bound different corners there: the pair is a corner of
/// one of the three faces only. Nor is a crossing at the vertex's edge and one on none.
#[test]
fn crossings_on_edges_of_two_corners_cut_neither_off() {
    let body = unit(Document::default());
    let corner = [On::Vertex(vertex_at(&body, pt([0.0; 3])))];
    let [x, y, z] = [0, 1, 2].map(|i| axis_edge(&body, i));
    let (on_x, on_y, on_z) = ([inside(x, 0.2)], [inside(y, 0.2)], [inside(z, 0.2)]);
    let bottom = face_of(&body, 0, 1);
    assert!(!cuts_off_corner(bottom, &corner, [&on_x, &on_z]));
    assert!(!cuts_off_corner(bottom, &corner, [&on_z, &on_y]));
    assert!(cuts_off_corner(
        face_of(&body, 0, 2),
        &corner,
        [&on_x, &on_z]
    ));
    // The operand has a crossing on one side only; the other is on the other operand.
    assert!(!cuts_off_corner(bottom, &corner, [&on_x, &[]]));
    // The crossings are on the corner's edges, but the point cut obliquely is another vertex.
    let other = [On::Vertex(vertex_at(&body, pt([1.0, 0.0, 0.0])))];
    assert!(!cuts_off_corner(bottom, &other, [&on_x, &on_y]));
}

/// A merged point at `at` on `on` of the first operand, and in a face of the second.
fn point(at: Point3, on: On, gap: f64) -> Point {
    Point {
        at,
        anchor: None,
        gap,
        on: [vec![on], Vec::new()],
        tangent: false,
        banded: false,
        crossed: 0.0,
    }
}

/// The parameter of `p`'s foot on `curve`.
fn foot(curve: &Curve, p: Point3) -> f64 {
    curve.invert(p, None).unwrap().foot().at
}

/// The coincidence the sections are cut at.
const REACH: f64 = 1e-5;

/// Whether the line from `from` to `to` cuts `corner` off, `hits` the points it is cut at.
fn line_cuts_off(
    faces: [Face<'_>; 2],
    [from, to]: [Point3; 2],
    corner: &Point,
    hits: &[Point],
) -> bool {
    let line = Curve::Line(Line::through(from, to).unwrap());
    let points: Vec<Point> = std::iter::once(corner).chain(hits).cloned().collect();
    let at: Vec<(f64, usize)> = points
        .iter()
        .enumerate()
        .map(|(i, p)| (foot(&line, p.at), i))
        .collect();
    cut_off(faces, [&points, &[]], &line, REACH, at[0], &at[1..])
}

/// Two hits at one place on the section, one on it and one held there by its gap, are neither
/// of them the next one along it: the cut at the corner stands, whichever way the
/// section runs and whichever side of the corner they are on.
#[test]
fn two_hits_at_one_place_leave_the_corner_s_cut_either_way_along() {
    let body = unit(Document::default());
    let bottom = face_of(&body, 0, 1);
    let [x, y] = [0, 1].map(|i| axis_edge(&body, i));
    // The line x + y = d across the corner at the origin, which stands d / sqrt 2 off it.
    let d = 4e-5;
    let corner = point(
        pt([0.0; 3]),
        On::Vertex(vertex_at(&body, pt([0.0; 3]))),
        0.0,
    );
    let on_x = point(pt([d, 0.0, 0.0]), inside(x, d), 0.0);
    let on_y = point(pt([0.0, d, 0.0]), inside(y, d), 0.0);
    let uv = Point2::new(0.5, 0.5);
    let ends = [pt([2.0 * d, -d, 0.0]), pt([-d, 2.0 * d, 0.0])];
    for (way, ends) in [("one way", ends), ("the other", [ends[1], ends[0]])] {
        let off = |hits: &[Point]| line_cuts_off([bottom, bottom], ends, &corner, hits);
        assert!(off(&[on_x.clone(), on_y.clone()]), "{way}");
        for (at, name) in [(&on_x, "x"), (&on_y, "y")] {
            // Off the line square to it, so its foot is the same place; on a face alone.
            let beside = point(
                at.at + Vec3::new(0.0, 0.0, 3.0 * REACH),
                On::Face {
                    face: bottom.id(),
                    uv,
                },
                3.0 * REACH,
            );
            for hits in [
                [on_x.clone(), on_y.clone(), beside.clone()],
                [beside, on_x.clone(), on_y.clone()],
            ] {
                assert!(!off(&hits), "{way}, beside {name}");
            }
        }
    }
}

/// A hit that has nothing to do with the corner, held by its gap at the very place on the section
/// where the corner's oblique cut is, is on neither side of it: the cut stands, whichever way
/// the section runs. Without that hit the same two crossings cut the corner off.
#[test]
fn a_hit_at_the_corner_s_own_place_leaves_the_corner_s_cut() {
    let body = unit(Document::default());
    let bottom = face_of(&body, 0, 1);
    let [x, y] = [0, 1].map(|i| axis_edge(&body, i));
    let d = 4e-5;
    let corner = point(
        pt([0.0; 3]),
        On::Vertex(vertex_at(&body, pt([0.0; 3]))),
        0.0,
    );
    let on_x = point(pt([d, 0.0, 0.0]), inside(x, d), 0.0);
    let on_y = point(pt([0.0, d, 0.0]), inside(y, d), 0.0);
    // Straight above the corner, square to the line: the foot is the corner's own.
    let up = pt([0.0, 0.0, 1.5 * REACH]);
    let ends = [pt([2.0 * d, -d, 0.0]), pt([-d, 2.0 * d, 0.0])];
    for (way, ends) in [("one way", ends), ("the other", [ends[1], ends[0]])] {
        let line = Curve::Line(Line::through(ends[0], ends[1]).unwrap());
        let t = foot(&line, corner.at);
        assert_eq!(foot(&line, up).to_bits(), t.to_bits(), "{way}");
        let centred = point(
            up,
            On::Face {
                face: bottom.id(),
                uv: Point2::new(0.5, 0.5),
            },
            up.distance(line.point(t)),
        );
        let off = |hits: &[Point]| line_cuts_off([bottom, bottom], ends, &corner, hits);
        assert!(off(&[on_x.clone(), on_y.clone()]), "{way}");
        for hits in [
            [on_x.clone(), on_y.clone(), centred.clone()],
            [centred, on_y.clone(), on_x.clone()],
        ] {
            assert!(!off(&hits), "{way}");
        }
    }
}

/// A slab whose top is a disc of radius 2 cut by a chord: one edge an arc of nearly the whole
/// circle, the other the chord from its end back to its start, the corner `(0, tip)`.
fn bowed(tip: f64) -> (Brep, [Point3; 3]) {
    let r = 2.0;
    let lean = fmath::atan(0.1);
    let centre = Point2::new(r * fmath::sin(lean), tip - r * fmath::cos(lean));
    let corner = Point2::new(0.0, tip);
    let top = Point2::new(centre.x, centre.y + r);
    let doc = Document::default();
    let region = Region::new(
        vec![
            Segment::arc(centre, corner, top, Sense::Forward),
            Segment::line(top, corner),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(1.0));
    let body = extrude(
        &region,
        &Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        span,
        &doc,
    )
    .unwrap()
    .body;
    // Where the arc crosses y = 0.
    let half = (r * r - centre.y * centre.y).sqrt();
    let on = [-half, half].map(|h| Point3::new(centre.x + h, 0.0, 1.0));
    (body, [Point3::new(0.0, tip, 1.0), on[0], on[1]])
}

/// The section `y = 0` crosses the arc either side of a corner past it, and nothing says that
/// it crosses the corner's other edge: the corner keeps its cut, in either operand and either
/// way along. Each crossing alone lies on an edge from the corner, so asking the
/// two apart from each other ([`on_edge_from`], the first form of the rule) dropped it.
#[test]
fn a_bowed_edge_crossed_twice_leaves_the_corner_s_cut() {
    let (body, [tip, left, right]) = bowed(2e-5);
    let other = unit(Document::default());
    let v = vertex_at(&body, tip);
    let arc = body
        .edges()
        .find(|e| {
            e.ends().contains(&v)
                && matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                )
        })
        .unwrap()
        .id();
    let top = body
        .faces()
        .find(|f| {
            f.loops()
                .flat_map(scx_brep::Loop::uses)
                .any(|u| u.edge().id() == arc)
                && f.loops()
                    .flat_map(scx_brep::Loop::uses)
                    .all(|u| (u.start().point().z - 1.0).abs() < 1e-12)
        })
        .unwrap();
    let corner = point(tip, On::Vertex(v), 0.0);
    let hits = [left, right].map(|p| point(p, inside(arc, 0.5), 0.0));
    let ops = Operands {
        a: &body,
        b: &other,
    };
    assert!(hits.iter().all(|q| on_edge_from(ops, &corner, q)));
    let far = other.faces().next().unwrap();
    let swapped = |p: &Point| {
        let mut p = p.clone();
        p.on.reverse();
        p
    };
    for ends in [[left, right], [right, left]] {
        assert!(!line_cuts_off([top, far], ends, &corner, &hits));
        let turned = hits.each_ref().map(swapped);
        assert!(!line_cuts_off([far, top], ends, &swapped(&corner), &turned));
    }
}
