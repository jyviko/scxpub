// Written for solidcorex. Apache-2.0.
//! Extrusions of profiles as a sketch draws them, through `Region::drawn` (PF2595): the two
//! loop shapes the pin's profile takes and `Region::new` refuses. (a) A hook whose opening
//! touches the post, the opening's whole circle joined into the outer loop at the touch
//! (SolidCraft `a_hook_whose_opening_touches_the_post_extrudes_around_the_opening`, #16613):
//! the circle becomes a hole pinched at its seam, which the extrusion holds as a shared
//! vertex. (b) An SVG outline of two cubics each turning past a half turn (SolidCraft
//! `repeated_svg_cubic_outlines_keep_their_curves_and_extrude`, #15408): each cubic is halved
//! into parts proved under a half turn, and `extrude_joined` with `Drawn::joins` makes the
//! parts of one cubic its one wall again, as the pin's one face per cubic. Truths: the volumes
//! in closed form (two circles' lens; Green's theorem over the cubics, 1353/20), the full
//! check (one solid, no finding), the face counts.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude_drawn, extrude_drawn_arcs_joined, extrude_joined};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Drawn, Region, Segment};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// `drawn` extruded `h` along z, with its joins: the body, which must pass the full check as
/// one solid, its face count, and its volume.
fn extruded(drawn: &Drawn, h: f64) -> (Brep, usize, f64) {
    let doc = Document::default();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    let made = extrude_joined(
        drawn.region(),
        &drawn.joins(),
        &plain(),
        span,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    measured(made.body)
}

/// `body`, which must pass the full check as one solid: it, its face count, and its volume.
fn measured(body: Brep) -> (Brep, usize, f64) {
    let doc = Document::default();
    let check = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        check.list.is_empty() && check.undecided.is_empty() && check.class == Class::Solid,
        "{check:?}"
    );
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let v = mass(
        &body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    let faces = body.faces().len();
    (body, faces, v.abs())
}

#[test]
fn a_hook_whose_opening_touches_the_post_extrudes_around_the_opening() {
    let (post, arc, opening, d): (f64, f64, f64, f64) = (34.0, 23.0, 11.0, 45.0);
    let lens = arc * arc * fmath::acos((d * d + arc * arc - post * post) / (2.0 * d * arc))
        + post * post * fmath::acos((d * d + post * post - arc * arc) / (2.0 * d * post))
        - 0.5 * ((-d + arc + post) * (d + arc - post) * (d - arc + post) * (d + arc + post)).sqrt();
    let want = 10.0 * (PI * arc * arc - lens - PI * opening * opening);
    let x = (d * d + post * post - arc * arc) / (2.0 * d);
    let y = (post * post - x * x).sqrt();
    let (o, c, touch) = (p(0.0, 0.0), p(d, 0.0), p(post, 0.0));
    let outer = vec![
        Segment::arc(c, p(x, -y), p(x, y), Sense::Forward),
        Segment::arc(o, p(x, y), touch, Sense::Reversed),
        Segment::circle_seamed_at(c, opening, touch, Sense::Reversed).unwrap(),
        Segment::arc(o, touch, p(x, -y), Sense::Reversed),
    ];
    let drawn = Region::drawn(outer, Vec::new(), Document::default().resolution()).unwrap();
    let (_, faces, v) = extruded(&drawn, 10.0);
    // the arc's, the post's two arcs' and the opening's walls, and the two caps
    assert_eq!(faces, 6);
    assert!(rel(v, want) < 1e-9, "{v} vs {want}");
}

#[test]
fn svg_cubics_turning_past_a_half_turn_extrude_one_wall_each() {
    let outer = vec![
        Segment::cubic(p(0.0, 0.0), p(0.0, 5.0), p(12.0, 4.0), p(11.0, -1.0)),
        Segment::cubic(p(11.0, -1.0), p(10.0, -6.0), p(-1.0, -5.0), p(0.0, 0.0)),
    ];
    let drawn = Region::drawn(outer, Vec::new(), Document::default().resolution()).unwrap();
    assert!(drawn.region().outer().segments().len() > 2);
    let (_, faces, v) = extruded(&drawn, 2.0);
    // one wall per cubic, as the pin's, and the two caps
    assert_eq!(faces, 4);
    assert!(rel(v, 1353.0 / 20.0 * 2.0) < 1e-9, "{v}");
}

/// The square (0, 0) to (10, 10) drawn counter-clockwise with a disc of radius `sqrt 18`
/// about (13, 13) touching its corner (10, 10) from outside, as one loop through the corner
/// twice (the pin's `prism::profile` builds it as one face).
fn square_with_lobe() -> Vec<Segment> {
    let corner = p(10.0, 10.0);
    vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), corner),
        Segment::circle_seamed_at(p(13.0, 13.0), 18f64.sqrt(), corner, Sense::Forward).unwrap(),
        Segment::line(corner, p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ]
}

/// `drawn` extruded `h` along z (or down, `h` negative) by `extrude_drawn`.
fn extruded_drawn(drawn: &Drawn, h: f64) -> (Brep, usize, f64) {
    let doc = Document::default();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    let made = extrude_drawn(drawn, &plain(), span, &mut PlainCx::new().cx(&doc)).unwrap();
    assert_eq!(made.faces.lobes.len(), drawn.lobes().len());
    measured(made.body)
}

#[test]
fn an_outward_lobe_extrudes_to_a_cylinder_touching_the_prism_along_one_line() {
    let res = Document::default().resolution();
    let drawn = Region::drawn(square_with_lobe(), Vec::new(), res).unwrap();
    for h in [7.0, -7.0] {
        let (_, faces, v) = extruded_drawn(&drawn, h);
        // four sides and the disc's wall, and two caps for each component
        assert_eq!(faces, 9);
        let want = 7.0 * (100.0 + PI * 18.0);
        assert!(rel(v, want) < 1e-9, "{v} vs {want}");
    }
    // drawn clockwise: the same solid
    let turned: Vec<Segment> = square_with_lobe()
        .iter()
        .rev()
        .map(Segment::reversed)
        .collect();
    let back = Region::drawn(turned, Vec::new(), res).unwrap();
    let (_, faces, v) = extruded_drawn(&back, 7.0);
    assert_eq!(faces, 9);
    assert!(rel(v, 7.0 * (100.0 + PI * 18.0)) < 1e-9, "{v}");
}

/// [`square_with_lobe`] with its bottom side bulging down as two arcs of the circle about
/// (5, 5) through (0, 0) and (10, 0), split at its lowest point.
fn bulged_square_with_lobe() -> Vec<Segment> {
    let (c, low) = (p(5.0, 5.0), p(5.0, 5.0 - 50f64.sqrt()));
    let mut segs = square_with_lobe();
    segs.splice(
        0..1,
        [
            Segment::arc(c, p(0.0, 0.0), low, Sense::Forward),
            Segment::arc(c, low, p(10.0, 0.0), Sense::Forward),
        ],
    );
    segs
}

#[test]
fn a_lobed_profile_extruded_with_its_arcs_joined_sweeps_one_wall_per_circle_run() {
    // SolidCraft's straight extrusion joins the circle runs of its whole profile, lobes
    // included (`smlib_extrude`'s `join_circle_runs`, #18538): the bulge's two arcs are one
    // cylinder wall. As given (`extrude_drawn`, the pin's `sweep::extrude`), two.
    let res = Document::default().resolution();
    let drawn = Region::drawn(bulged_square_with_lobe(), Vec::new(), res).unwrap();
    assert_eq!(drawn.lobes().len(), 1);
    let doc = Document::default();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(7.0));
    let made =
        extrude_drawn_arcs_joined(&drawn, &plain(), span, &mut PlainCx::new().cx(&doc)).unwrap();
    let ws = &made.faces.region.walls[0];
    let bulge: Vec<_> = (0..ws.len())
        .filter(|&i| {
            drawn
                .given(scx_planar::SegmentRef {
                    in_loop: scx_planar::LoopId::Outer,
                    segment: i,
                })
                .is_some_and(|g| g.segment <= 1)
        })
        .collect();
    assert_eq!(bulge.len(), 2);
    assert_eq!(ws[bulge[0]], ws[bulge[1]]);
    let (_, faces, v) = measured(made.body);
    // the bulge's wall, three sides and the disc's wall, and two caps for each component
    assert_eq!(faces, 9);
    let want = 7.0 * (100.0 + 25.0 * (PI / 2.0 - 1.0) + PI * 18.0);
    assert!(rel(v, want) < 1e-9, "{v} vs {want}");
    let (_, faces, v) = extruded_drawn(&drawn, 7.0);
    assert_eq!(faces, 10);
    assert!(rel(v, want) < 1e-9, "{v} vs {want}");
}

#[test]
fn a_lobe_beside_a_pinched_hole_and_a_hole_extrudes_as_one_solid() {
    let res = Document::default().resolution();
    let mid = p(5.0, 0.0);
    let mut outer = square_with_lobe();
    outer.splice(
        0..1,
        [
            Segment::line(p(0.0, 0.0), mid),
            Segment::circle_seamed_at(p(5.0, 2.0), 2.0, mid, Sense::Reversed).unwrap(),
            Segment::line(mid, p(10.0, 0.0)),
        ],
    );
    let hole = vec![Segment::circle(p(2.0, 7.0), 1.0, Sense::Reversed)];
    let drawn = Region::drawn(outer, vec![hole], res).unwrap();
    assert_eq!(drawn.lobes().len(), 1);
    let (_, faces, v) = extruded_drawn(&drawn, 3.0);
    // five sides, the pinched circle's, the hole's and the disc's walls, four caps
    assert_eq!(faces, 12);
    let want = 3.0 * (100.0 - 4.0 * PI - PI + 18.0 * PI);
    assert!(rel(v, want) < 1e-9, "{v} vs {want}");
}

/// A thin ellipse arc of more than a half turn, 10 by 0.2, whose chord starts 2.5e-7 off its end is
/// split in the drawn region to end there; each piece and its wall name the arc, which is given either
/// way round.
///
/// **Truth.** The arc and its chord enclose the ellipse's sector and the triangle to its centre. No
/// point of the arc moves further than its end does, so the area is that to the move times the outline's
/// length, under 40.
#[test]
fn a_thin_major_ellipse_arc_split_at_its_joint_extrudes_with_walls_that_name_it() {
    let (a, b, t0, sweep, moved) = (10.0, 0.2, 0.8, 4.0, 2.5e-7);
    let at = |t: f64| p(a * fmath::cos(t), b * fmath::sin(t));
    let (from, to) = (at(t0), at(t0 + sweep));
    // The end at `t`, moved out along the normal there.
    let off = |t: f64| {
        let (sin, cos) = fmath::sin_cos(t);
        at(t) + *Vec2::new(b * cos, a * sin).normalized().unwrap() * moved
    };
    let arc = Segment::ellipse(
        p(0.0, 0.0),
        Vec2::new(a, 0.0),
        b / a,
        [from, to],
        Sense::Forward,
    );
    let want = 0.5 * (a * b * sweep + to.to_vec().cross(from.to_vec()));
    let res = Document::default().resolution();
    // A joint moves the end of the segment before it, so the arc's own end is the one that is off.
    for (given, which) in [
        (vec![arc, Segment::line(off(t0 + sweep), from)], 0),
        (vec![arc.reversed(), Segment::line(off(t0), to)], 0),
        (vec![Segment::line(off(t0), to), arc.reversed()], 1),
    ] {
        let drawn = Region::drawn(given, Vec::new(), res).unwrap();
        let segments = drawn.region().outer().segments();
        assert_eq!(segments.len(), 3);
        for (i, s) in segments.iter().enumerate() {
            assert_eq!(s.end(), segments[(i + 1) % 3].start());
            for (t, end) in [(0.0, s.start()), (1.0, s.end())] {
                assert!(s.point_at(t).distance(end) <= 1e-12, "{s:?}");
            }
        }
        let sources: Vec<usize> = (0..3)
            .map(|segment| {
                let in_loop = scx_planar::LoopId::Outer;
                let at = scx_planar::SegmentRef { in_loop, segment };
                drawn.given(at).unwrap().segment
            })
            .collect();
        assert_eq!(sources.iter().filter(|&&s| s == which).count(), 2);
        let area = drawn.region().area();
        assert!((area - want).abs() <= 40.0 * moved, "{area} vs {want}");
        let (_, faces, v) = extruded(&drawn, 7.0);
        assert!((4..=5).contains(&faces), "{faces}");
        assert!(rel(v, 7.0 * area) < 1e-9, "{v} vs {}", 7.0 * area);
    }
}
