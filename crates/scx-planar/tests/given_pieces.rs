// Written for solidcorex. Apache-2.0.
//! A segment the planar layer has to hold as several pieces (PF6690): the region, the chain and
//! the drawn region each say which given segment every piece came from and which way it runs, and
//! every other segment keeps the number it was given.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    LoopId, Polycurve, Region, RegionOp, Segment, SegmentKind, SegmentRef, SourceMap, Which,
    boolean_with_sources,
};

const A: f64 = 10.0;
const B: f64 = 0.2;
const FROM: f64 = 0.8;
const SWEEP: f64 = 4.0;
/// How far the joint is off the arc's end: past the rounding, within the resolution.
const MOVED: f64 = 2.5e-7;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn res() -> Resolution {
    Resolution::default()
}

/// The ellipse's point at `t`, moved `off` out along its normal.
fn at(t: f64, off: f64) -> Point2 {
    let (sin, cos) = fmath::sin_cos(t);
    let normal = Vec2::new(B * cos, A * sin).normalized().unwrap();
    p(A * cos, B * sin) + *normal * off
}

/// The arc over more than a half turn (0), then four lines round to its start. The arc's end
/// is off the first line where `forward`, its start off the last line where not.
fn outline(forward: bool) -> Vec<Segment> {
    let (start, end) = (at(FROM, 0.0), at(FROM + SWEEP, 0.0));
    let arc = Segment::ellipse(
        p(0.0, 0.0),
        Vec2::new(A, 0.0),
        B / A,
        [start, end],
        Sense::Forward,
    );
    let (from, to) = if forward {
        (at(FROM + SWEEP, MOVED), start)
    } else {
        (end, at(FROM, MOVED))
    };
    let corners = [from, p(1.0, -5.0), p(12.0, -5.0), p(12.0, 6.0), to];
    let mut out = vec![arc];
    out.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
    out
}

/// `segments` run the other way.
fn turned(segments: &[Segment]) -> Vec<Segment> {
    segments.iter().rev().map(Segment::reversed).collect()
}

/// Checks `sources` of the `stored` pieces against the segments `given`: the pieces of each,
/// walked the way it was given, run from its start to its end; only `split` has more than one.
fn check(sources: &SourceMap, stored: &[Segment], given: &[Segment], split: usize) {
    assert_eq!(sources.given_len(), given.len());
    assert_eq!(stored.len(), given.len() + 1);
    assert!(sources.is_split());
    let mut seen = 0;
    for (g, was) in given.iter().enumerate() {
        let of: Vec<_> = (0..stored.len())
            .filter(|&k| sources.given_index(k) == Some(g))
            .collect();
        assert_eq!(of.len(), if g == split { 2 } else { 1 }, "{g}");
        assert_eq!(sources.pieces(g).len(), of.len());
        seen += of.len();
        let mut ends = [None, None];
        for k in of {
            let piece = sources.given(k).unwrap();
            assert_eq!(piece.segment, g);
            assert_eq!(piece.reversed, sources.turned());
            let s = if piece.reversed {
                stored[k].reversed()
            } else {
                stored[k]
            };
            if piece.piece == 0 {
                ends[0] = Some(s.start());
            }
            if piece.piece + 1 == piece.pieces {
                ends[1] = Some(s.end());
            }
        }
        // a joint moves an end by the gap it was given with, and no more
        assert!(ends[0].unwrap().distance(was.start()) <= 2.0 * MOVED, "{g}");
        assert!(ends[1].unwrap().distance(was.end()) <= 2.0 * MOVED, "{g}");
    }
    assert_eq!(seen, stored.len());
}

fn rotated(mut segments: Vec<Segment>, by: usize) -> Vec<Segment> {
    segments.rotate_left(by);
    segments
}

/// The arc first, in the middle and last in its loop, the loop given each way: a clockwise one
/// is turned, so the pieces of the arc are stored last to first.
#[test]
fn a_region_knows_the_segment_and_the_way_of_every_piece() {
    for by in 0..5 {
        let given = rotated(outline(true), by);
        let region = Region::new(given.clone(), Vec::new(), res()).unwrap();
        let outer = region.outer();
        assert!(!outer.sources().turned());
        check(outer.sources(), outer.segments(), &given, (5 - by) % 5);

        let given = rotated(turned(&outline(false)), by);
        let split = given
            .iter()
            .position(|s| s.kind() == SegmentKind::Ellipse)
            .unwrap();
        let region = Region::new(given.clone(), Vec::new(), res()).unwrap();
        let outer = region.outer();
        assert!(outer.sources().turned() && region.outer_reversed());
        check(outer.sources(), outer.segments(), &given, split);
    }
}

/// The same outline as a hole, which a region stores clockwise; and an outline that is not
/// split, which has a number for a number.
#[test]
fn a_hole_is_mapped_as_the_outer_loop_and_an_unsplit_loop_is_as_given() {
    let square = |r: f64| {
        let c = [p(-r, -r), p(r, -r), p(r, r), p(-r, r)];
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let given = outline(true);
    let region = Region::new(square(50.0), vec![given.clone()], res()).unwrap();
    let hole = &region.holes()[0];
    assert!(hole.sources().turned());
    check(hole.sources(), hole.segments(), &given, 0);
    let sources = region.outer().sources();
    assert!(!sources.is_split());
    assert_eq!(sources.given_len(), 4);
    for segment in 0..4 {
        let at = SegmentRef {
            in_loop: LoopId::Outer,
            segment,
        };
        assert_eq!(region.given(at), Some(at));
    }
    // the arc with its joints on it needs no split and stays one ellipse arc
    let mut exact = outline(true);
    let (Segment::Line { end, .. }, start) = (exact[1], exact[0].end()) else {
        panic!("a line");
    };
    exact[1] = Segment::line(start, end);
    let region = Region::new(exact, Vec::new(), res()).unwrap();
    assert!(!region.outer().sources().is_split());
    assert_eq!(region.outer().segments().len(), 5);
    assert_eq!(region.outer().segments()[0].kind(), SegmentKind::Ellipse);
}

/// An open chain, whose ends stay free, and a closed one.
#[test]
fn a_chain_knows_the_segment_of_every_piece() {
    let closed = outline(true);
    let chain = Polycurve::new(closed.clone(), res()).unwrap();
    assert!(chain.closed());
    check(chain.sources(), chain.segments(), &closed, 0);
    let mut open = rotated(closed, 3);
    open.truncate(4);
    let chain = Polycurve::new(open.clone(), res()).unwrap();
    assert!(!chain.closed());
    check(chain.sources(), chain.segments(), &open, 2);
    let stored = chain.segments();
    assert_eq!(stored[0].start(), open[0].start());
    assert_eq!(stored[4].end(), open[3].end());
}

/// A region rebuilt from another's pieces counts those pieces; composed, it names the segments
/// first given, through each turn of the loop.
#[test]
fn maps_compose_through_a_region_rebuilt_from_pieces() {
    for forward in [true, false] {
        let given = if forward {
            outline(true)
        } else {
            turned(&outline(false))
        };
        let first = Region::new(given.clone(), Vec::new(), res()).unwrap();
        for back in [false, true] {
            let pieces = first.outer().segments();
            let again = if back {
                turned(pieces)
            } else {
                pieces.to_vec()
            };
            let second = Region::new(again, Vec::new(), res()).unwrap();
            assert_eq!(second.outer().sources().given_len(), 6);
            assert!(!second.outer().sources().is_split());
            if back {
                continue;
            }
            let through = second.through(&first);
            let split = if forward { 0 } else { 4 };
            check(
                through.outer().sources(),
                through.outer().segments(),
                &given,
                split,
            );
        }
    }
}

/// A Boolean names an operand's segments by the numbers they were given with: cutting the
/// corner of the outline off leaves every wall its own, the split arc's too.
#[test]
fn a_boolean_names_the_segments_an_operand_was_given() {
    let region = Region::new(outline(true), Vec::new(), res()).unwrap();
    let c = [p(8.0, -8.0), p(20.0, -8.0), p(20.0, 0.0), p(8.0, 0.0)];
    let cut: Vec<Segment> = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let cut = Region::new(cut, Vec::new(), res()).unwrap();
    let out = boolean_with_sources(
        &[&region],
        &[&cut],
        RegionOp::Subtract,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(out.len(), 1);
    let sources = &out[0].sources.as_ref().unwrap().outer;
    let named = |g: usize| {
        sources
            .iter()
            .flatten()
            .filter(move |s| s.operand == Which::A && s.segment == g)
            .count()
    };
    assert_eq!(sources.len(), out[0].region.outer().segments().len());
    assert!(named(0) >= 1);
    for g in 1..5 {
        assert_eq!(named(g), 1, "{g}: {sources:?}");
    }
    assert_eq!(named(5), 0);
    // the bottom and the right side are cut, the other two lines whole
    for s in sources.iter().flatten().filter(|s| s.operand == Which::A) {
        match s.segment {
            1 | 4 => assert!(s.whole, "{s:?}"),
            2 | 3 => assert!(!s.whole, "{s:?}"),
            _ => {}
        }
    }
}

/// Drawn with a whole circle touching the bottom line from inside at a vertex, which becomes a
/// hole pinched at its seam: the drawn region names the segments given past both the arc's
/// split and the circle taken out.
#[test]
fn a_drawn_region_names_its_segments_past_a_split_and_a_pinch() {
    let touch = p(8.0, -5.0);
    let mut given = outline(true);
    given.splice(
        2..3,
        [
            Segment::line(p(1.0, -5.0), touch),
            Segment::circle_seamed_at(p(8.0, -3.0), 2.0, touch, Sense::Reversed).unwrap(),
            Segment::line(touch, p(12.0, -5.0)),
        ],
    );
    let drawn = Region::drawn(given.clone(), Vec::new(), res()).unwrap();
    let region = drawn.region();
    assert_eq!(region.pinches(), &[touch]);
    let name = |in_loop, segment| drawn.given(SegmentRef { in_loop, segment }).unwrap();
    assert_eq!(name(LoopId::Hole(0), 0).segment, 3);
    let stored = region.outer().segments();
    assert_eq!(stored.len(), 7);
    let mut arcs = 0;
    for (k, s) in stored.iter().enumerate() {
        let g = name(LoopId::Outer, k).segment;
        if g == 0 {
            arcs += 1;
        } else {
            assert!(s.start().distance(given[g].start()) <= 2.0 * MOVED, "{k}");
            assert!(s.end().distance(given[g].end()) <= 2.0 * MOVED, "{k}");
        }
    }
    assert_eq!(arcs, 2);
}
