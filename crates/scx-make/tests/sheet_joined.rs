// Written for solidcorex. Apache-2.0.
//! `scx_make::sheet_joined` (PF7366): a planar face whose loops' joined runs are one rim edge
//! each, the joins given by the segments the caller gave, also where the region holds one of them
//! as two pieces.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::sheet_joined;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// A thin ellipse's arc over more than a half turn, whose end is `2.5e-7` off the line after it
/// (past the rounding, within the resolution), and five lines round to its start, the third and
/// the fourth segment one straight side divided at `(6, -5)`.
fn outline() -> Vec<Segment> {
    let (a, b, from, sweep, moved) = (10.0, 0.2, 0.8, 4.0, 2.5e-7);
    let at = |t: f64, off: f64| {
        let (sin, cos) = fmath::sin_cos(t);
        let normal = Vec2::new(b * cos, a * sin).normalized().unwrap();
        Point2::new(a * cos, b * sin) + *normal * off
    };
    let (start, end) = (at(from, 0.0), at(from + sweep, 0.0));
    let arc = Segment::ellipse(
        Point2::new(0.0, 0.0),
        Vec2::new(a, 0.0),
        b / a,
        [start, end],
        Sense::Forward,
    );
    let corners = [
        at(from + sweep, moved),
        Point2::new(1.0, -5.0),
        Point2::new(6.0, -5.0),
        Point2::new(12.0, -5.0),
        Point2::new(12.0, 6.0),
        start,
    ];
    let mut out = vec![arc];
    out.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
    out
}

/// Asked for the divided side alone, the side is one edge and every corner stays a vertex,
/// whichever way round the outline is given. The arc, held in two pieces, is one edge.
#[test]
fn a_join_after_a_split_segment_joins_the_segments_asked_for() {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let back: Vec<Segment> = outline().iter().rev().map(Segment::reversed).collect();
    for given in [outline(), back] {
        // six segments: the side's halves are the third and the fourth either way round
        let region = Region::new(given, Vec::new(), doc.resolution()).unwrap();
        assert_eq!(region.outer().segments().len(), 7, "the arc in two pieces");
        let joins = vec![false, false, false, true, false, false];
        let made = sheet_joined(
            &[region],
            &[vec![Some(joins)]],
            &frame,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let body = made.body;
        assert_eq!((body.edges().count(), body.vertices().count()), (5, 5));
        let holds = |x: f64, y: f64| {
            let q = Point3::new(x, y, 0.0);
            body.vertices().any(|v| v.point().distance(q) < 1e-9)
        };
        assert!(holds(1.0, -5.0) && holds(12.0, -5.0) && holds(12.0, 6.0));
        assert!(!holds(6.0, -5.0), "the side is still divided");
    }
}
