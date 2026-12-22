// Written for solidcorex. Apache-2.0.
//! The corner Roll-over at a notch (row `PF5493`, the pin's #23148; `rollover::notch`): a
//! convex and a concave round at a vertex of four edges whose unasked seam is sharp and
//! concave and whose edge beyond is sharp and convex. A rib whose slope starts on a block's
//! edge has one at its foot (SolidCraft's `a_sloped_ribs_mirror_image_rounds_alike` and
//! `a_sloped_rib_turned_a_half_turn_rounds_alike`); a wall flush with a plate's notch has one
//! whose two rounds meet end to end.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The rib's four orientations: as drawn, its mirror images in x and y, and its half turn.
const TURNS: [(f64, f64); 4] = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What a Full check of `b` finds, `None` where it is clean and a solid.
fn unsound(b: &Brep) -> Option<String> {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    (!found.is_clean() || found.class != Class::Solid).then(|| format!("{found:?}"))
}

/// [`unsound`] of the rib 2 wide, sloped at 45 degrees, rounded `r`. Proved from 1.998 on, the
/// check may leave one pair undecided, just this one, unresolved: the slope, by then a strip
/// `2 - r` wide, against the corner's round, which touches it where the strip, the corner and
/// the slope's round meet (row PF6728). No defect, and a solid. Sampled, or up to 1.995, it is
/// clean.
fn unsound_wide(b: &Brep, r: f64, proofs: Proofs) -> Option<String> {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    if found.is_clean() && found.class == Class::Solid {
        return None;
    }
    let slope = |f: FaceId| {
        b.edges()
            .filter(|e| e.fins().any(|x| x.face == f))
            .flat_map(scx_brep::Edge::ends)
            .map(|v| b.vertex(v).unwrap().point())
            .all(|p| (p.x.abs() - p.z).abs() <= 1e-9)
    };
    let corner = |f: FaceId| matches!(b.face(f).unwrap().surface(), Surface::Procedural(_));
    let known = proofs == Proofs::Prove
        && r >= 1.998
        && found.list.is_empty()
        && found.class == Class::Solid
        && matches!(found.undecided.as_slice(),
            [Undecided::SsiRefused { a, b, cause: SsiError::Unresolved { .. } }]
                if (slope(*a) && corner(*b)) || (slope(*b) && corner(*a)));
    (!known).then(|| format!("{found:?}"))
}

fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-11 * b.abs(), "{a} {b}");
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_near(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let far = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 64.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
        .id()
}

fn round_in(proofs: Proofs, b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// Rounded with every proof, the default.
fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    round_in(Proofs::Prove, b, edges, r)
}

fn lines(points: &[[f64; 2]]) -> Vec<Segment> {
    (points.iter().zip(points.iter().cycle().skip(1)))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect()
}

/// `outline` (x and z, x mirrored where `sx` is -1) from `y = -half` to `y = half`. Mirrored
/// by the frame, whose x is then `-x` and whose sweep runs the other way.
fn along_y(outline: Vec<Segment>, sx: f64, half: f64) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, -sx, 0.0),
            Vec3::new(sx, 0.0, 0.0),
        )
        .unwrap();
        extrude(&region, &f, Span::new(mm(-half), mm(half)), cx)
            .unwrap()
            .body
    })
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body)
}

/// A rib 2 wide, of the profile `rib`, on the block `[-20, 0] x [-10, 10] x [-5, 0]`, whose
/// front leans out by `front` at its foot.
fn on_block(rib: Vec<Segment>, front: f64, sx: f64) -> Brep {
    let block = lines(&[[-20.0, -5.0], [front, -5.0], [0.0, 0.0], [-20.0, 0.0]]);
    union(&along_y(block, sx, 10.0), &along_y(rib, sx, 1.0))
}

/// The rib whose slope runs from `(0, 0)` to `(run, top)`, back to `x = -15`.
fn sloped_rib(sx: f64, top: f64, run: f64) -> Brep {
    let rib = lines(&[[0.0, 0.0], [run, top], [-15.0, top], [-15.0, 0.0]]);
    on_block(rib, 0.0, sx)
}

/// The rib's sloped edge, through `(x, z)`, and its foot, both on its side `y = sy`.
fn picks(b: &Brep, (sx, sy): (f64, f64), x: f64, z: f64) -> [EdgeId; 2] {
    [
        edge_near(b, [x * sx, sy, z]),
        edge_near(b, [-5.0 * sx, sy, 0.0]),
    ]
}

/// The volume of [`sloped_rib`] with its slope and its foot rounded `r`, apart from the kernel.
/// With `A = (1 - pi / 4) r^2` and `h` the slope's angle with the top:
///
/// - the slope's round takes `A` along the slope's whole length;
/// - the foot's round puts `A` from `x = -15` to `x0 = -r tan(h / 2)`, where its ball first
///   touches the slope's round;
/// - from there the ball rolls on the top and on the slope's round, its centre on the quarter
///   ellipse `(x0 + 2 r sin t / sin h, 1 - r + 2 r cos t, r)`. What it puts under it, on the
///   rib's side of the slope's plane, is `corner * r^3`: integrated along the rays of the
///   canal's normal sections, from the ball down to the top or the slope's round, and over the
///   pocket under the foot's round.
///
/// At 45 degrees the rays need two more bounds, which move none of the steeper slopes' values:
/// a ray stops at `y = 1 - r`, past which the slope's plane is rib, and one that crosses the
/// slope's round goes on in the air behind it (8.6e-5 of the `corner`). So bounded the integral
/// is 0.41330135. The test uses the pin's `0.003113903742 + 0.008045231` at 0.3 (0.41330129),
/// whose pocket is taken along lines parallel to the slope.
fn rounded_volume(top: f64, run: f64, r: f64, corner: f64) -> f64 {
    let slope = fmath::hypot(run, top);
    let area = (1.0 - FRAC_PI_4) * r * r;
    let x0 = r * (run - slope) / top;
    2000.0 + 2.0 * (15.0 * top + 0.5 * run * top) - slope * area
        + (15.0 + x0) * area
        + corner * r * r * r
}

/// [`rounded_volume`]'s `corner` at 45 degrees, at 6 to 2, 5 to 3 and 6 to 1.5.
const CORNER_45: f64 = (0.003_113_903_742 + 0.008_045_231) / 0.027;
const CORNER_6_2: f64 = 0.299_003_7;
const CORNER_5_3: f64 = 0.339_176_3;
const CORNER_6_15: f64 = 0.288_169_2;

/// The slope and the foot of each rib `(top, run, r, corner)` rounded in one call: they build in
/// all four orientations, Full clean, to one volume, the derived one ([`rounded_volume`]).
/// Sampled in every orientation, as SolidCraft asks it; proved in the first and its mirror image.
fn rounds_alike(cases: &[(f64, f64, f64, f64)]) {
    let mut wrong = Vec::new();
    for &(top, run, r, corner) in cases {
        let want = rounded_volume(top, run, r, corner);
        let mut first = [None; 2];
        let sampled = TURNS.map(|turn| (Proofs::Sample, turn));
        let proved = [TURNS[0], TURNS[2]].map(|turn| (Proofs::Prove, turn));
        for (proofs, turn) in sampled.into_iter().chain(proved) {
            let what = format!("{top}:{run} r{r} {turn:?} {proofs:?}");
            let b = sloped_rib(turn.0, top, run);
            let edges = picks(&b, turn, 0.5 * run, 0.5 * top);
            let out = match round_in(proofs, &b, &edges, r) {
                Ok(out) => out,
                Err(e) => {
                    wrong.push(format!("{what}: {e:?}"));
                    continue;
                }
            };
            if let Some(found) = unsound_wide(&out, r, proofs) {
                wrong.push(format!("{what}: {found}"));
            }
            let v = vol(&out);
            let [proved, sampled] = &mut first;
            let of_mode = if proofs == Proofs::Sample {
                sampled
            } else {
                proved
            };
            let v0 = *of_mode.get_or_insert(v);
            if (v - want).abs() > 2e-6 || (v - v0).abs() > 1e-8 {
                wrong.push(format!("{what}: {v}, the first {v0}, derived {want}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The pin's `a_sloped_rib_rounds_its_notch_as_a_roll_over` and the 6:6 case of both of
/// SolidCraft's tests; and rounded 1.5, three quarters of the rib's width.
#[test]
fn a_rib_sloped_at_45_degrees_rounds_alike_in_every_orientation() {
    rounds_alike(&[(6.0, 6.0, 0.3, CORNER_45), (6.0, 6.0, 1.5, CORNER_45)]);
}

/// Row `PF6638`: rounded nearly as wide as the rib, to the pin's 1.999. From 5 / 3 the foot's
/// rail, run on past the rib's end, reaches the block's back edge, where the rib's end face has
/// cut the round already: both sides of that size round alike.
#[test]
fn a_rib_rounded_nearly_its_whole_width_rounds_alike_in_every_orientation() {
    rounds_alike(&[1.666, 1.667, 1.995, 1.998, 1.999].map(|r| (6.0, 6.0, r, CORNER_45)));
}

/// Row `PF6638`: beside the rib a wall 7 long, its foot rounded in the same call. At 1.7 the
/// wall's rail too runs on past its end to the block's back edge, a leave of its own chain that
/// the rib's end does not run out. Each part adds what it adds alone.
#[test]
fn a_wall_beside_the_rib_rounds_as_it_does_alone() {
    let r = 1.7;
    let wall = lines(&[[-8.0, 0.0], [-8.0, 6.0], [-15.0, 6.0], [-15.0, 0.0]]);
    let wall = with_cx(|cx| {
        let region = Region::new(wall, Vec::new(), cx.doc.resolution()).unwrap();
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        extrude(&region, &f, Span::new(mm(5.0), mm(7.0)), cx)
            .unwrap()
            .body
    });
    let b = union(&sloped_rib(1.0, 6.0, 6.0), &wall);
    let rib = picks(&b, TURNS[0], 3.0, 3.0);
    let foot = edge_near(&b, [-11.5, -7.0, 0.0]);
    let fill = 7.0 * (1.0 - FRAC_PI_4) * r * r;
    let ribbed = rounded_volume(6.0, 6.0, r, CORNER_45) + 84.0;
    let mut wrong = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (what, edges, want) in [
            ("the wall", vec![foot], vol(&b) + fill),
            ("the rib", rib.to_vec(), ribbed),
            ("both", vec![rib[0], rib[1], foot], ribbed + fill),
            ("the wall first", vec![foot, rib[0], rib[1]], ribbed + fill),
        ] {
            match round_in(proofs, &b, &edges, r) {
                Ok(out) => {
                    let v = vol(&out);
                    if (v - want).abs() > 2e-6 {
                        wrong.push(format!("{what} {proofs:?}: {v}, derived {want}"));
                    }
                    if let Some(found) = unsound(&out) {
                        wrong.push(format!("{what} {proofs:?}: {found}"));
                    }
                }
                Err(e) => wrong.push(format!("{what} {proofs:?}: {e:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Row `PF6638`: the rib's far end stepped, its end face 1 high and the rib above it 1 shorter.
/// Rounded 0.9 the foot ends on the end face. Rounded 1.7 it leaves the rib's side over the step
/// before it reaches the end, so the end face does not cut all of it: refused, not run out.
#[test]
fn a_rib_with_a_stepped_end_is_not_run_out_past_the_step() {
    let b = on_block(
        lines(&[
            [0.0, 0.0],
            [6.0, 6.0],
            [-14.0, 6.0],
            [-14.0, 1.0],
            [-15.0, 1.0],
            [-15.0, 0.0],
        ]),
        0.0,
        1.0,
    );
    let edges = picks(&b, TURNS[0], 3.0, 3.0);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let out = round_in(proofs, &b, &edges, 0.9).unwrap();
        assert_eq!(unsound(&out), None, "{proofs:?}");
        let want = rounded_volume(6.0, 6.0, 0.9, CORNER_45) - 10.0;
        let v = vol(&out);
        assert!((v - want).abs() <= 2e-6, "{proofs:?}: {v}, derived {want}");
        let got = round_in(proofs, &b, &edges, 1.7).map(|out| vol(&out));
        assert!(got.is_err(), "{proofs:?}: {got:?}");
    }
}

/// The same rib with every face written as its NURBS image is refused at every size, below and
/// above 5 / 3 alike: a gap, not a rule. The notch asks for a common face that is a plane
/// (`corner::mixed_ring`), where the pin's `mixed_ring` asks nothing of its surface.
#[test]
fn a_rib_of_nurbs_planes_is_refused_at_the_notch() {
    let mut wrong = Vec::new();
    let b = sloped_rib(1.0, 6.0, 6.0);
    let faces: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    let b = nurbs_twin_of(&b, &faces).unwrap().body;
    let edges = picks(&b, TURNS[0], 3.0, 3.0);
    for r in [0.3, 1.666, 1.667, 1.999] {
        refused(&format!("r{r}"), &b, &edges, r, &mut wrong);
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// SolidCraft's 6:2 cases.
#[test]
fn a_rib_sloped_6_to_2_rounds_alike_in_every_orientation() {
    rounds_alike(&[(6.0, 2.0, 0.3, CORNER_6_2), (6.0, 2.0, 0.5, CORNER_6_2)]);
}

/// SolidCraft's 5:3 cases.
#[test]
fn a_rib_sloped_5_to_3_rounds_alike_in_every_orientation() {
    rounds_alike(&[(5.0, 3.0, 0.3, CORNER_5_3), (5.0, 3.0, 0.5, CORNER_5_3)]);
}

/// SolidCraft's 6:1.5 case.
#[test]
fn a_rib_sloped_6_to_1_5_rounds_alike_in_every_orientation() {
    rounds_alike(&[(6.0, 1.5, 0.3, CORNER_6_15)]);
}

/// The pin's `a_wall_on_a_plates_notch_rounds_its_two_edges_end_to_end`: the plate
/// `(0, 0), (15, 0), (15, 4), (27.5, 14), (0, 14)`, 4 thick, and the wall
/// `[0, 15] x [0, 4] x [0, 21.5]`. The wall's upright edge above the plate runs on into the
/// plate's notch edge below it, whose air opens by `alpha`. The two rounds meet end to end on
/// the plate's top: the wall's takes `(1 - pi / 4) r^2` over 17.5, the notch's puts
/// `r^2 (cot(alpha / 2) - (pi - alpha) / 2)` over 4.
#[test]
fn a_wall_on_a_plate_s_notch_rounds_its_two_edges_end_to_end() {
    let r = 0.5;
    let alpha = fmath::acos(-10.0 / fmath::hypot(12.5, 10.0));
    let fill = r * r * (1.0 / fmath::tan(0.5 * alpha) - 0.5 * (PI - alpha));
    let want = 2140.0 - 17.5 * (1.0 - FRAC_PI_4) * r * r + 4.0 * fill;
    let up = |points: &[[f64; 2]], (sx, sy): (f64, f64), height: f64| {
        let mut points: Vec<[f64; 2]> = points.iter().map(|p| [sx * p[0], sy * p[1]]).collect();
        if sx * sy < 0.0 {
            points.reverse();
        }
        with_cx(|cx| {
            let region = Region::new(lines(&points), Vec::new(), cx.doc.resolution()).unwrap();
            extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(height)), cx)
                .unwrap()
                .body
        })
    };
    for turn in TURNS {
        let plate = [
            [0.0, 0.0],
            [15.0, 0.0],
            [15.0, 4.0],
            [27.5, 14.0],
            [0.0, 14.0],
        ];
        let wall = [[0.0, 0.0], [15.0, 0.0], [15.0, 4.0], [0.0, 4.0]];
        let b = union(&up(&plate, turn, 4.0), &up(&wall, turn, 21.5));
        near(vol(&b), 2140.0);
        let at = |z: f64| edge_near(&b, [15.0 * turn.0, 4.0 * turn.1, z]);
        let out = round(&b, &[at(12.75), at(2.0)], r).unwrap_or_else(|e| panic!("{turn:?}: {e:?}"));
        assert_eq!(unsound(&out), None, "{turn:?}");
        near(vol(&out), want);
    }
}

/// That `b` with `edges` rounded `r` is refused as a vertex of four edges.
fn refused(what: &str, b: &Brep, edges: &[EdgeId], r: f64, wrong: &mut Vec<String>) {
    match round(b, edges, r) {
        Err(InsertError::MixedOfFourEdges { .. }) => {}
        Err(e) => wrong.push(format!("{what}: {e:?}")),
        Ok(out) => wrong.push(format!("{what}: built, {}", vol(&out))),
    }
}

/// The pin's `a_sloped_rib_at_full_width_refuses_in_every_orientation` (its refusals) and
/// `a_vertical_rib_on_a_sloped_front_refuses_at_full_width`: from the rib's width on the convex
/// round takes the whole face over the notch, no smooth edge is left for the chain to stop at,
/// and the corner is refused.
#[test]
fn a_rib_rounded_at_its_full_width_is_refused_at_the_notch() {
    let mut wrong = Vec::new();
    let front = 5.0 * fmath::tan(15.0_f64.to_radians());
    for turn in TURNS {
        let b = sloped_rib(turn.0, 6.0, 6.0);
        let edges = picks(&b, turn, 3.0, 3.0);
        for r in [2.0, 2.0001] {
            refused(&format!("{turn:?} r{r}"), &b, &edges, r, &mut wrong);
        }
        let rib = lines(&[[0.0, 0.0], [0.0, 6.0], [-15.0, 6.0], [-15.0, 0.0]]);
        let b = on_block(rib, front, turn.0);
        let edges = picks(&b, turn, 0.0, 3.0);
        refused(&format!("{turn:?} upright"), &b, &edges, 2.0, &mut wrong);
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The pin's `a_shallow_arc_or_planar_rib_without_an_end_arc_refuses_in_every_orientation`: a
/// slope that leaves the block's top at 8.13 degrees (an arc) or at 9 (a line).
#[test]
fn a_shallow_rib_is_refused_at_the_notch() {
    let mut wrong = Vec::new();
    let run = 6.0 / fmath::tan(9.0_f64.to_radians());
    let p = Point2::new;
    for turn in TURNS {
        let arc = vec![
            Segment::arc(p(-1.0, 7.0), p(0.0, 0.0), p(6.0, 6.0), Sense::Forward),
            Segment::line(p(6.0, 6.0), p(-15.0, 6.0)),
            Segment::line(p(-15.0, 6.0), p(-15.0, 0.0)),
            Segment::line(p(-15.0, 0.0), p(0.0, 0.0)),
        ];
        let b = on_block(arc, 0.0, turn.0);
        for r in [1.0, 2.0] {
            let edges = picks(&b, turn, 4.0, 2.0);
            refused(&format!("{turn:?} arc r{r}"), &b, &edges, r, &mut wrong);
        }
        let b = sloped_rib(turn.0, 6.0, run);
        let edges = picks(&b, turn, 0.5 * run, 3.0);
        refused(&format!("{turn:?} line"), &b, &edges, 1.0, &mut wrong);
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
