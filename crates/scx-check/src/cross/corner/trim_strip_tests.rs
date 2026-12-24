// Written for solidcorex. Apache-2.0.
//! A face whose trims lie off its edges (module doc, "A face ends at its trims"): what a corner
//! ball states against the distance of the two faces' common line, known in closed form.

#![allow(clippy::unwrap_used)]

use std::sync::Arc;

use super::*;
use scx_brep::{
    Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord, VertexRecord,
};
use scx_curve::{Line, Line2};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_surface::Plane;

/// The pair's allowance, in mm.
const REACH: f64 = 0.01;
/// The upright face's side.
const SIDE: f64 = 0.1;

fn record(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    })
}

/// Two plane faces sharing only the vertex at the origin: a triangle on `z = 0` about the x
/// axis, and a square on `y = 0` whose corners stand `off` from that plane, each `[x, y, z]`.
/// Every edge is straight, its trim its foot on the plane at equal parameters, both recorded
/// within `mm`.
fn upright(corners: [[f64; 3]; 3], mm: f64) -> (Brep, VertexId) {
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let tip = d.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
    let far = 2.0 * SIDE;
    let flat = [[far, -far, 0.0], [far, far, 0.0]];
    for (n, ring) in [(Vec3::Z, flat.to_vec()), (-Vec3::Y, corners.to_vec())] {
        // `u` along x and `v` along y on the triangle, along z on the square
        let on = |p: Point3| Point2::new(p.x, if n == Vec3::Z { p.y } else { p.z });
        let mut at = vec![(tip, Point3::ORIGIN)];
        for [x, y, z] in ring {
            let p = Point3::new(x, y, z);
            at.push((d.add_vertex(VertexRecord::new(p)).unwrap(), p));
        }
        let mut uses = Vec::new();
        for (i, &(a, p)) in at.iter().enumerate() {
            let (b, q) = at[(i + 1) % at.len()];
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            let curve = Curve::Line(Line::new(p, q - p).unwrap());
            let mut edge = EdgeGeom::new(EdgeShape::Curve { curve, interval }, [a, b]);
            edge.accuracy = Some(record(mm));
            let curve = Curve2::Line(Line2::new(on(p), on(q) - on(p)).unwrap());
            let mut x = EdgeUse::new(
                d.add_edge(edge).unwrap(),
                Sense::Forward,
                UseGeom::Pcurve { curve, interval },
            );
            x.bound = Some(record(mm));
            uses.push(x);
        }
        let plane = Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, n, Vec3::X).unwrap()));
        let loops = vec![LoopRecord::new(uses)];
        d.add_face(FaceRecord::new(plane, [shell; 2], loops))
            .unwrap();
    }
    let done = d.finish(&Document::default()).map_err(|u| u.cause);
    (done.unwrap().0, tip)
}

fn ball(body: &Brep, tip: VertexId) -> Local {
    let faces: Vec<Face<'_>> = body.faces().collect();
    let (a, b) = (faces[0], faces[1]);
    let (ba, bb) = (
        crate::cross::bounds(a).unwrap(),
        crate::cross::bounds(b).unwrap(),
    );
    local(
        body,
        [a, b],
        [a.surface(), b.surface()],
        [&ba, &bb],
        tip,
        0.0,
        REACH,
        0.0,
        0.0,
        &Trims::of(body, &[]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The square with its low corner `y` off its plane and `low` under the x axis.
fn lowered(y: f64, low: f64, mm: f64) -> (Brep, VertexId) {
    upright([[SIDE, y, -low], [SIDE, 0.0, SIDE], [0.0, 0.0, SIDE]], mm)
}

/// How far `(x, 0, 0)`, on both faces, lies from the square's low edge.
fn off_low_edge(x: f64, y: f64, low: f64) -> f64 {
    x * (y * y + low * low).sqrt() / (SIDE * SIDE + y * y + low * low).sqrt()
}

/// The common line runs between the square's low edge and that edge's trim: a ball about the
/// corner states at least the line's distance from the edge.
#[test]
fn a_common_line_between_an_edge_and_its_trim_is_within_the_bound_stated() {
    for y in [0.99 * REACH, -0.99 * REACH] {
        let low = 0.8 * y.abs();
        let (body, tip) = lowered(y, low, REACH);
        if let Local::Ball { r, inner, .. } = ball(&body, tip) {
            let far = off_low_edge(0.98 * r, y, low);
            assert!(
                far <= inner,
                "{far:e} from the edge, {inner:e} stated, {r:e}"
            );
        }
    }
}

/// The two planes stand at 45 degrees to the ball's, so the strip's bound is `1 + sqrt 2` times
/// the trim's distance: one it fits the allowance with keeps the ball, however wide the edge's
/// record, and one past that does not.
#[test]
fn a_wide_record_costs_no_ball_where_the_trim_lies_close() {
    let (y, low) = (0.4 * REACH, 0.1 * REACH);
    let (body, tip) = lowered(y, low, REACH);
    let Local::Ball { r, inner, .. } = ball(&body, tip) else {
        panic!("no ball")
    };
    assert!(off_low_edge(r, y, low) <= inner, "{inner:e}");
    let (body, tip) = lowered(0.42 * REACH, low, REACH);
    assert!(!matches!(ball(&body, tip), Local::Ball { .. }));
}

/// A trim as far off its edge, on the square's side away from the common line, costs no ball.
#[test]
fn a_strip_away_from_the_common_line_keeps_the_ball() {
    for y in [0.99 * REACH, -0.99 * REACH] {
        let slope = 0.2 * SIDE;
        let (body, tip) = upright(
            [[SIDE, 0.0, slope], [SIDE, 0.0, SIDE], [0.0, y, SIDE]],
            REACH,
        );
        assert!(matches!(ball(&body, tip), Local::Ball { .. }), "{y:e}");
    }
}
