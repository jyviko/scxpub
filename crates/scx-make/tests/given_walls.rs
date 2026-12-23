// Written for solidcorex. Apache-2.0.
//! The walls of a profile holding a segment as several pieces (PF6690): each operation answers
//! with one place for every segment given, so the segment after the split one still finds its own
//! wall. Each wall is checked by the points of the segment it is named for, each solid by the
//! full check and its volume by the profile's area (Pappus's theorem for the turn).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::TAU;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{
    BlendedFault, MakeError, Path, PathFrame, Piece, Refusal, Screw, ScrewAxis, Shape, Span,
    SweepFaces, Turn, Wall, blended_revolve, extrude, extrude_joined, extrude_sheet, prism,
    revolve, screw, sweep, sweep_joined, sweep_open,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};

const FROM: f64 = 0.8;
const SWEEP: f64 = 4.0;
const MOVED: f64 = 2.5e-7;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn plain() -> Frame {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::ORIGIN, z, x).unwrap()
}

/// An arc of the ellipse `a` by `b` about `(cx, 0)` over more than a half turn, one of its ends
/// `MOVED` off the line it meets, then four lines round to its start; `turned`, all of it the
/// other way.
fn outline(cx: f64, [a, b]: [f64; 2], turned: bool) -> Vec<Segment> {
    let at = |t: f64, off: f64| {
        let (sin, cos) = fmath::sin_cos(t);
        let normal = Vec2::new(b * cos, a * sin).normalized().unwrap();
        p(cx + a * cos, b * sin) + *normal * off
    };
    let (start, end) = (at(FROM, 0.0), at(FROM + SWEEP, 0.0));
    let major = Vec2::new(a, 0.0);
    let arc = Segment::ellipse(p(cx, 0.0), major, b / a, [start, end], Sense::Forward);
    let (from, to) = if turned {
        (end, at(FROM, MOVED))
    } else {
        (at(FROM + SWEEP, MOVED), start)
    };
    let corners = [
        from,
        p(cx + 1.0, -5.0),
        p(cx + 12.0, -5.0),
        p(cx + 12.0, 6.0),
        to,
    ];
    let mut out = vec![arc];
    out.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
    if turned {
        out = out.iter().rev().map(Segment::reversed).collect();
    }
    out
}

/// The region of `given`, which must hold one segment more than it was given.
fn split(given: &[Segment]) -> Region {
    let region = Region::new(given.to_vec(), Vec::new(), Document::default().resolution()).unwrap();
    assert_eq!(region.outer().segments().len(), given.len() + 1);
    region
}

fn solid(b: &Brep) {
    let doc = Document::default();
    let class = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
}

fn volume(b: &Brep, want: f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = mass(b, &spec, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .volume;
    assert!((got - want).abs() <= 1e-7 * want, "{got} vs {want}");
}

/// Each of `given`'s segments, lifted by `lift` at some of its points, lies on the faces named
/// for it, within the resolution, and the faces of no two segments are one.
fn named(b: &Brep, walls: &[Vec<FaceId>], given: &[Segment], lift: impl Fn(Point2) -> Point3) {
    assert_eq!(walls.len(), given.len());
    let mut all = Vec::new();
    for (faces, s) in walls.iter().zip(given) {
        assert!(!faces.is_empty());
        for f in faces {
            assert!(!all.contains(f));
            all.push(*f);
        }
        for k in 1..8 {
            let q = lift(s.point_at(f64::from(k) / 8.0));
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let near = scx_bodyq::closest_to_point(b, faces, &[], q, &mut budget, &stop);
            let off = near.unwrap().unwrap().distance.mm();
            assert!(off <= 2e-6, "{s:?} at {k}: {off}");
        }
    }
}

/// The arc's wall is one face, whichever way the outline was given, for an ellipse whose joint
/// moves its curvature little and for one a hundredth of a millimetre long whose joint moves it
/// by far more than walls that are joined for their curvature may differ. A sheet is the same.
#[test]
fn an_extrusion_has_one_wall_for_each_segment_given() {
    let doc = Document::default();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(7.0));
    for axes in [[10.0, 0.2], [0.01, 0.0002]] {
        for turned in [false, true] {
            let given = outline(0.0, axes, turned);
            let region = split(&given);
            let lift = |q: Point2| Point3::new(q.x, q.y, 3.0);
            for joined in [false, true] {
                let mut plain_cx = PlainCx::new();
                let cx = &mut plain_cx.cx(&doc);
                let made = if joined {
                    extrude_joined(&region, &[vec![false; 5]], &plain(), span, cx)
                } else {
                    extrude(&region, &plain(), span, cx)
                }
                .unwrap();
                solid(&made.body);
                volume(&made.body, 7.0 * region.area());
                assert_eq!(made.body.faces().count(), 7);
                let walls: Vec<_> = made.faces.walls[0].iter().map(|&f| vec![f]).collect();
                named(&made.body, &walls, &given, lift);
            }
            let made = prism(
                core::slice::from_ref(&region),
                &plain(),
                span,
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap();
            let walls: Vec<_> = made.faces.solids[0].walls[0]
                .iter()
                .map(|&f| vec![f])
                .collect();
            named(&made.body, &walls, &given, lift);

            let chain = Polycurve::new(given.clone(), doc.resolution()).unwrap();
            let made = extrude_sheet(&chain, &plain(), span, &mut PlainCx::new().cx(&doc)).unwrap();
            let walls: Vec<_> = made.faces.walls.iter().map(|&f| vec![f]).collect();
            assert_eq!(made.body.faces().count(), 5);
            named(&made.body, &walls, &given, lift);
        }
    }
}

/// The region turned about a line beside it, whole and in part: the volume is the area times
/// the way of its centroid (Pappus).
#[test]
fn a_revolve_has_a_place_for_each_segment_given() {
    let doc = Document::default();
    for turned in [false, true] {
        let given = outline(20.0, [10.0, 0.2], turned);
        let region = split(&given);
        let moment = {
            // the first moment about the axis, by Green's theorem over the given outline
            let n = 20_000;
            let mut m = 0.0;
            for s in &given {
                for k in 0..n {
                    let q = |k: i32| s.point_at(f64::from(k) / f64::from(n));
                    let (u, v) = (q(k), q(k + 1));
                    m += (v.y - u.y) * (u.x * u.x + u.x * v.x + v.x * v.x) / 6.0;
                }
            }
            m.abs()
        };
        for turn in [Turn::Full, Turn::Partial { from: 0.0, to: 1.5 }] {
            let made = revolve(&region, &plain(), turn, &mut PlainCx::new().cx(&doc)).unwrap();
            solid(&made.body);
            let angle = if turn == Turn::Full { TAU } else { 1.5 };
            volume(&made.body, angle * moment);
            let walls: Vec<_> = made.faces.walls[0].iter().map(Wall::faces).collect();
            let (sin, cos) = fmath::sin_cos(0.7);
            named(&made.body, &walls, &given, |q| {
                Point3::new(q.x * cos, q.y, -q.x * sin)
            });
        }
    }
}

/// Screwed about the same line.
#[test]
fn a_screw_has_a_place_for_each_segment_given() {
    let doc = Document::default();
    let motion = Screw {
        pitch: 20.0,
        turns: 0.5,
        law: Vec::new(),
    };
    for turned in [false, true] {
        let given = outline(20.0, [10.0, 0.2], turned);
        let region = split(&given);
        let made = screw(
            &region,
            &plain(),
            ScrewAxis::of(&plain()),
            &motion,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        solid(&made.body);
        named(&made.body, &made.faces.walls[0], &given, |q| {
            Point3::new(q.x, q.y, 0.0)
        });
    }
}

/// Swept straight and then round a quarter turn: each piece of the path has a place for each
/// segment. The volume is the area times the way of its centroid, which the bend's own first
/// moment gives.
#[test]
fn a_sweep_has_a_place_for_each_segment_given_on_every_piece_of_its_path() {
    let doc = Document::default();
    let (up, rho) = (Point3::new(0.0, 0.0, 10.0), 40.0);
    let path = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: up,
        },
        Piece::Arc {
            centre: Point3::new(rho, 0.0, 10.0),
            axis: Vec3::new(0.0, 1.0, 0.0).normalized().unwrap(),
            start: up,
            angle: core::f64::consts::FRAC_PI_2,
        },
    ];
    let path = Path::new(&path, doc.resolution()).unwrap();
    for turned in [false, true] {
        let given = outline(0.0, [10.0, 0.2], turned);
        let region = split(&given);
        let made = sweep(
            &region,
            &plain(),
            &path,
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        solid(&made.body);
        assert_eq!(made.faces.walls.len(), 2);
        for (k, piece) in made.faces.walls.iter().enumerate() {
            let walls: Vec<_> = piece[0].iter().map(Wall::faces).collect();
            let (sin, cos) = fmath::sin_cos(0.7);
            named(&made.body, &walls, &given, |q| {
                if k == 0 {
                    Point3::new(q.x, q.y, 5.0)
                } else {
                    let r = rho - q.x;
                    Point3::new(rho - r * cos, q.y, 10.0 + r * sin)
                }
            });
        }
    }
}

/// `outline` at a fifth of its size about the origin and its ellipse thicker, its joint moved by `moved`.
fn small(moved: f64, turned: bool) -> Vec<Segment> {
    let (a, b) = (2.0, 0.08);
    let at = |t: f64, off: f64| {
        let (sin, cos) = fmath::sin_cos(t);
        let normal = Vec2::new(b * cos, a * sin).normalized().unwrap();
        p(a * cos, b * sin) + *normal * off
    };
    let (start, end) = (at(FROM, 0.0), at(FROM + SWEEP, 0.0));
    let arc = Segment::ellipse(
        p(0.0, 0.0),
        Vec2::new(a, 0.0),
        b / a,
        [start, end],
        Sense::Forward,
    );
    let (from, to) = if turned {
        (end, at(FROM, moved))
    } else {
        (at(FROM + SWEEP, moved), start)
    };
    let corners = [from, p(0.2, -1.0), p(2.4, -1.0), p(2.4, 1.2), to];
    let mut out = vec![arc];
    out.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
    if turned {
        out = out.iter().rev().map(Segment::reversed).collect();
    }
    out
}

/// 20 along x, then a corner into an arc of radius 12 that leaves along z: bending on in the
/// corner's plane, or out of it.
fn cornered(out: bool) -> Path {
    let at = Point3::new(20.0, 0.0, 0.0);
    let (centre, axis) = if out {
        (Point3::new(20.0, -12.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
    } else {
        (Point3::new(32.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0))
    };
    let pieces = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: at,
        },
        Piece::Arc {
            centre,
            axis: axis.normalized().unwrap(),
            start: at,
            angle: 1.2,
        },
    ];
    Path::new(&pieces, Document::default().resolution()).unwrap()
}

fn across() -> Frame {
    let (z, x) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    Frame::new(Point3::ORIGIN, z, x).unwrap()
}

/// What each segment leaves past the one corner of a sweep, by loop: the mean of each face's
/// boundary vertices.
fn left_past(body: &Brep, faces: &SweepFaces) -> Vec<Vec<Vec<Point3>>> {
    let [corner] = &faces.corners[..] else {
        panic!("{:?}", faces.corners);
    };
    let mean = |f: &FaceId| {
        let (mut sum, mut n) = (Vec3::ZERO, 0.0);
        for l in body.face(*f).unwrap().loops() {
            for u in l.uses() {
                sum += u.start().point() - Point3::ORIGIN;
                n += 1.0;
            }
        }
        Point3::ORIGIN + sum * (1.0 / n)
    };
    let leads = corner.leads.iter();
    leads
        .map(|l| l.iter().map(|s| s.iter().map(mean).collect()).collect())
        .collect()
}

/// `got` holds for each segment what `want` does, a place for one past the end being empty: the
/// same faces, but for the arc, segment `arc` of loop `l`, whose pieces may each leave one. And
/// `want` has something at another segment of that loop.
fn same_leads(got: &[Vec<Vec<Point3>>], want: &[Vec<Vec<Point3>>], (l, arc): (usize, usize)) {
    let mut others = want[l].iter().enumerate().filter(|(s, _)| *s != arc);
    assert!(others.any(|(_, faces)| !faces.is_empty()), "{want:?}");
    let at = |of: &[Vec<Vec<Point3>>], l: usize, s: usize| {
        let of = of.get(l).and_then(|l| l.get(s));
        of.cloned().unwrap_or_default()
    };
    for k in 0..got.len().max(want.len()) {
        for s in 0..8 {
            let (g, w) = (at(got, k, s), at(want, k, s));
            if (k, s) == (l, arc) {
                assert_eq!(g.is_empty(), w.is_empty(), "{got:?} vs {want:?}");
                continue;
            }
            assert_eq!(g.len(), w.len(), "{k} {s}: {got:?} vs {want:?}");
            for q in &w {
                assert!(
                    g.iter().any(|r| r.distance(*q) < 1e-5),
                    "{k} {s}: {g:?} {w:?}"
                );
            }
        }
    }
}

fn swept(
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    joins: &[Vec<bool>],
    path: &Path,
) -> (Region, Brep, SweepFaces) {
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let frame = PathFrame::Shaped(Shape::PLAIN);
    let cx = &mut PlainCx::new();
    let made = sweep_joined(&region, joins, &across(), path, &frame, &mut cx.cx(&doc)).unwrap();
    (region, made.body, made.faces)
}

/// What a segment leaves past a corner next to an arc (`SweepFaces::corners`) is at that segment's
/// place: the same as of the outline whose arc needs no cut, whichever way round it is given, as
/// the outer loop, as a hole, and as an open chain.
#[test]
fn what_is_left_past_a_corner_is_at_the_segment_given() {
    let doc = Document::default();
    let square = |lo: f64, hi: f64| -> Vec<Segment> {
        let c = [p(lo, lo), p(hi, lo), p(hi, hi), p(lo, hi)];
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect()
    };
    for turned in [false, true] {
        let arc = if turned { 4 } else { 0 };
        for out in [false, true] {
            let path = cornered(out);
            let of = |moved| {
                let (r, body, faces) = swept(small(moved, turned), Vec::new(), &[], &path);
                (r.outer().segments().len(), left_past(&body, &faces))
            };
            let ((n, got), (whole, want)) = (of(MOVED), of(0.0));
            assert_eq!([n, whole], [6, 5]);
            same_leads(&got, &want, (0, arc));

            let chain = |moved| {
                // open: without the last line given
                let given = small(moved, turned)[..4 + usize::from(turned)].to_vec();
                let chain = Polycurve::new(given, doc.resolution()).unwrap();
                let frame = PathFrame::Shaped(Shape::PLAIN);
                let cx = &mut PlainCx::new();
                let made = sweep_open(&chain, &across(), &path, &frame, &mut cx.cx(&doc)).unwrap();
                (chain.segments().len(), left_past(&made.body, &made.faces))
            };
            if !turned {
                let ((n, got), (whole, want)) = (chain(MOVED), chain(0.0));
                assert_eq!([n, whole], [5, 4]);
                same_leads(&got, &want, (0, 0));
            }
        }
        let path = cornered(false);
        let of = |moved| {
            let holes = vec![small(moved, turned), square(-2.6, -1.6)];
            let (r, body, faces) = swept(square(-3.0, 3.0), holes, &[], &path);
            assert_ne!(r.holes_reversed()[0], turned);
            (r.holes()[0].segments().len(), left_past(&body, &faces))
        };
        let ((n, got), (whole, want)) = (of(MOVED), of(0.0));
        assert_eq!([n, whole], [6, 5]);
        same_leads(&got, &want, (1, arc));
    }
}

/// So it is where a straight run asked for as one is merged before the corner: each of its
/// segments names what the one line leaves, and those after it keep their places.
#[test]
fn a_merged_run_leaves_the_same_past_a_corner_as_its_one_line() {
    let path = cornered(false);
    for turned in [false, true] {
        let (_, body, faces) = swept(small(0.0, turned), Vec::new(), &[], &path);
        let one = left_past(&body, &faces);
        // the line next to either end of the arc, in two
        for run in [0, 3] {
            let at = if turned { 3 - run } else { run + 1 };
            let halved = |moved| {
                let mut given = small(moved, turned);
                let line = given[at];
                let mid = line.point_at(0.5);
                given[at] = Segment::line(line.start(), mid);
                given.insert(at + 1, Segment::line(mid, line.end()));
                given
            };
            let joins = vec![(0..6).map(|i| i == at + 1).collect::<Vec<bool>>()];
            let (r, body, faces) = swept(halved(MOVED), Vec::new(), &joins, &path);
            assert_eq!(r.outer().segments().len(), 7);
            let got = left_past(&body, &faces);
            let mut want = one.clone();
            want[0].resize(5, Vec::new());
            let both = want[0][at].clone();
            want[0].insert(at, both);
            same_leads(&got, &want, (0, if turned { 5 } else { 0 }));
            for piece in &faces.walls {
                // a place for each of the six given, the two halves naming the one wall
                assert_eq!(piece[0].len(), 6);
                let wall = |s: usize| piece[0][s].faces();
                assert!(!wall(at).is_empty());
                for s in 0..6 {
                    assert_eq!(wall(s) == wall(at), s == at || s == at + 1, "{at} {s}");
                }
            }
        }
    }
}

/// A profile drawn part way along its path is carried back to its start, and one that faces back
/// along it is swept as its mirror image: the walls still are at the segments given, whichever way
/// round, split or not. So are an open chain's.
#[test]
fn a_profile_moved_before_it_is_swept_keeps_its_places() {
    let doc = Document::default();
    let up = Point3::new(0.0, 0.0, 10.0);
    let first = Piece::Line {
        from: Point3::ORIGIN,
        to: up,
    };
    let bend = Piece::Arc {
        centre: Point3::new(40.0, 0.0, 10.0),
        axis: Vec3::new(0.0, 1.0, 0.0).normalized().unwrap(),
        start: up,
        angle: core::f64::consts::FRAC_PI_2,
    };
    let corner = Piece::Line {
        from: up,
        to: Point3::new(30.0, 0.0, 10.0),
    };
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let along = Frame::new(Point3::new(0.0, 0.0, 6.0), z, x).unwrap();
    let aside = Frame::new(Point3::new(0.3, 0.2, 6.0), z, x).unwrap();
    let back = Frame::new(Point3::ORIGIN, z * -1.0, x).unwrap();
    for (name, plane, second) in [
        ("along", along, bend),
        ("aside", aside, bend),
        ("back", back, corner),
    ] {
        let path = Path::new(&[first, second], doc.resolution()).unwrap();
        for turned in [false, true] {
            for moved in [0.0, MOVED] {
                let given = small(moved, turned);
                let region = Region::new(given.clone(), Vec::new(), doc.resolution()).unwrap();
                let stored = region.outer().segments().len();
                assert_eq!(stored, 5 + usize::from(moved > 0.0));
                let made = sweep(
                    &region,
                    &plane,
                    &path,
                    &PathFrame::Shaped(Shape::PLAIN),
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap();
                solid(&made.body);
                let walls: Vec<_> = made.faces.walls[0][0].iter().map(Wall::faces).collect();
                eprintln!("{name}, turned {turned}, moved {moved}");
                let (o, y) = (plane.origin(), plane.y().as_vec());
                let lift = |q: Point2| Point3::new(o.x, o.y, 3.0) + x * q.x + y * q.y;
                named(&made.body, &walls, &given, lift);
                if name == "back" {
                    continue;
                }
                let open = &given[usize::from(turned)..4 + usize::from(turned)];
                let chain = Polycurve::new(open.to_vec(), doc.resolution()).unwrap();
                let frame = PathFrame::Shaped(Shape::PLAIN);
                let cx = &mut PlainCx::new();
                let made = sweep_open(&chain, &plane, &path, &frame, &mut cx.cx(&doc)).unwrap();
                let walls: Vec<_> = made.faces.walls[0][0].iter().map(Wall::faces).collect();
                named(&made.body, &walls, open, lift);
            }
        }
    }
}

/// Two arcs of thin ellipses facing one another, and the lines between their ends; the joint after
/// `off` of the two moved.
fn facing(off: usize) -> Vec<Segment> {
    let (a, b, cx) = (1.0, 0.02, 10.0);
    let at = |t: f64, off: f64| {
        let (sin, cos) = fmath::sin_cos(t);
        let normal = Vec2::new(b * cos, a * sin).normalized().unwrap();
        Vec2::new(a * cos, b * sin) + *normal * off
    };
    let end = FROM + SWEEP;
    let arc = |side: f64| {
        let centre = p(cx + side * 3.0 * a, 0.0);
        let q = |v: Vec2| centre - v * side;
        (centre, q(at(FROM, 0.0)), q(at(end, 0.0)), q(at(end, MOVED)))
    };
    // the one on the left opens to the right, the other to the left
    let (l, r) = (arc(-1.0), arc(1.0));
    let ellipse = |(c, from, to, _): (Point2, Point2, Point2, Point2), side: f64| {
        Segment::ellipse(
            c,
            Vec2::new(a * -side, 0.0),
            b / a,
            [from, to],
            Sense::Forward,
        )
    };
    let leave =
        |(_, _, to, moved): (Point2, Point2, Point2, Point2), i| if off == i { moved } else { to };
    vec![
        ellipse(l, -1.0),
        Segment::line(leave(l, 0), r.1),
        ellipse(r, 1.0),
        Segment::line(leave(r, 1), l.1),
    ]
}

/// A blended revolve pairs the pieces of the two regions only where both hold each segment given as
/// as many: as many pieces in all is not enough. A refusal of a segment names it as given.
#[test]
fn a_blended_revolve_pairs_no_pieces_of_different_segments() {
    let doc = Document::default();
    let of = |given: Vec<Segment>| Region::new(given, Vec::new(), doc.resolution()).unwrap();
    let (one, other) = (of(facing(0)), of(facing(1)));
    for r in [&one, &other] {
        assert_eq!(r.outer().segments().len(), 5);
    }
    let blend = |a: &Region, b: &Region| {
        blended_revolve(a, b, &plain(), 1.0, &mut PlainCx::new().cx(&doc)).map(|_| ())
    };
    assert_eq!(
        blend(&one, &other),
        Err(MakeError::Refused(Refusal::Blended(BlendedFault::Loops)))
    );
    // a box over the axis, given clockwise: up its left side, over it, and so on
    let c = [p(-1.0, 0.0), p(-1.0, 1.0), p(2.0, 1.0), p(2.0, 0.0)];
    let given = (0..4).map(|i| Segment::line(c[(i + 2) % 4], c[(i + 3) % 4]));
    let r = of(given.collect());
    assert!(r.outer_reversed());
    let Err(MakeError::Refused(Refusal::CrossesAxis { at })) = blend(&r, &r) else {
        panic!("not refused for the axis");
    };
    // the first across along the region's loop: whichever it is, it reaches past the axis
    let s = Segment::line(c[(at.segment + 2) % 4], c[(at.segment + 3) % 4]);
    assert!(s.start().x.min(s.end().x) < 0.0, "{at:?}");
}
