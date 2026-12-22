// Written for solidcorex. Apache-2.0.
//! A corner round whose rail ends past the top under a foot round (the pin's #15767,
//! `tangent_rollover.rs`, SolidCraft #15641's test9: Fillet4 alone with Fillet3 present).
//!
//! The arm: the profile `(0,-65) (0,-40) (-72,-40) (-72,-90)`, the arc about `(-54,-90)` of
//! radius 18 through `(-54,-108)` to `(-36,-90)`, then `(-36,-65)`, swept 5 along z. The boss:
//! the cylinder about `(-54,-90)` of radius 18 and height 20, joined on. The boss's foot on
//! the arm's top rounded 5 (Fillet3). Then the arm's inner corner C = `(-36,-65)` rounded
//! `r4`: its rails are the lines along z through `(-36 + r4, -65)` and `(-36, -65 - r4)`, and
//! the round fills the section `r4^2 (1 - pi/4)` over the arm's height 5. Past
//! `r4 = 25 - sqrt 205` the rail on the side x = -36 reaches z = 5 past W, where the top's
//! edge on the side ends under the foot round.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Finding, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Span};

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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn try_round(b: &Brep, e: EdgeId, r: f64) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

fn round(case: &str, b: &Brep, e: EdgeId, r: f64) -> Brep {
    try_round(b, e, r).unwrap_or_else(|err| panic!("{case}: {err:?}"))
}

/// Whether a line edge of `b` passes within `within` of `p`.
fn on_line_edge(b: &Brep, p: [f64; 3], within: f64) -> bool {
    let q = Point3::new(p[0], p[1], p[2]);
    b.edges().any(|e| match e.shape() {
        EdgeShape::Curve {
            curve: scx_curve::Curve::Line(l),
            interval,
        } => {
            let (a, c) = (l.point(interval.min()), l.point(interval.max()));
            let d = c - a;
            let t = ((q - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
            (a + d * t - q).length() < within
        }
        _ => false,
    })
}

/// The box `[at, at + size]`.
fn cube(at: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::block(&frame, size.map(mm), cx))
        .unwrap()
        .body
}

/// W's y on the side x = -36: where the foot round's contact circle (radius 23 about
/// (-54, -90)) crosses it.
fn top_end_on_side() -> f64 {
    -90.0 + 205.0_f64.sqrt()
}

/// The radius at which the corner round's rail on the side meets z = 5 at W.
const CORNER_ROUND_REACHES_W: f64 = 25.0 - 14.317_821_063_276_353;

/// The arm and the boss standing 20 tall over it, no foot round (the pin's
/// `arm_and_tall_boss`).
fn arm_tall_boss() -> Brep {
    arm_boss_seam_at(0.0)
}

/// [`arm_tall_boss`] with the boss cylinder's seam at `deg` degrees about its axis from +x
/// (the pin's `arm_and_tall_boss(Some(seam))`, its circle swept from that angle).
fn arm_boss_seam_at(deg: f64) -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, -65.0), p(0.0, -40.0)),
        Segment::line(p(0.0, -40.0), p(-72.0, -40.0)),
        Segment::line(p(-72.0, -40.0), p(-72.0, -90.0)),
        Segment::arc(
            p(-54.0, -90.0),
            p(-72.0, -90.0),
            p(-36.0, -90.0),
            Sense::Forward,
        ),
        Segment::line(p(-36.0, -90.0), p(-36.0, -65.0)),
        Segment::line(p(-36.0, -65.0), p(0.0, -65.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let arm = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc)
        .unwrap()
        .body;
    let (sin, cos) = fmath::sin_cos(deg.to_radians());
    let axis = Frame::new(
        Point3::new(-54.0, -90.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos, sin, 0.0),
    )
    .unwrap();
    let boss = with_cx(|cx| scx_make::cylinder(&axis, mm(18.0), mm(20.0), cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&arm, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The arm and boss, the boss's foot rounded 5 (the pin's `arm_boss_foot_only`).
fn arm_boss_foot() -> Brep {
    let b = arm_tall_boss();
    let foot = edge_at(&b, [-54.0, -72.0, 5.0]);
    round("the foot", &b, foot, 5.0)
}

/// The corner round `r4`: a sound solid, the round's section over the arm's height added.
fn corner_round_builds(r4: f64) {
    let b = arm_boss_foot();
    let before = vol(&b);
    let case = format!("r4 {r4}");
    let got = round(&case, &b, edge_at(&b, [-36.0, -65.0, 2.5]), r4);
    assert_eq!(class(&got), Class::Solid, "{case}");
    // past W by more than the tolerance, the cap edge from the rail's end to W on z = 5
    let w = top_end_on_side();
    if -65.0 - r4 < w - 1e-5 {
        let y = 0.5 * (-65.0 - r4 + w);
        assert!(
            on_line_edge(&got, [-36.0, y, 5.0], 1e-7),
            "{case}: no cap edge through (-36, {y}, 5)"
        );
    }
    let want = before + 5.0 * r4 * r4 * (1.0 - PI / 4.0);
    let after = vol(&got);
    assert!(
        (after - want).abs() < 1e-6,
        "{case}: the volume {after}, not {want}"
    );
}

/// #15767: past `r4 = 25 - sqrt 205` (10.68) the rail on the side ends past the top's edge,
/// inside the side's lobe under the foot round; up to 25, where it reaches the side's
/// tangent edge into the boss. The end is cut by the top's plane to the rail's end R, and a
/// cap edge from R to W on z = 5 bounds the side's lobe (the side's edge on the top goes).
/// Before, the end was read as the rail running onto the foot round: a sound solid whose
/// volume was off by up to 6.1 (r4 24).
#[test]
fn a_corner_round_whose_rail_ends_past_the_top_under_the_foot_round_builds() {
    for r4 in [10.8, 12.0, 15.0, 20.0, 24.0, 24.5, 24.9] {
        corner_round_builds(r4);
    }
}

/// Controls: below 10.68 the rail on the side meets the top on its edge, short of W.
#[test]
fn a_corner_round_whose_rail_ends_on_the_top_s_edge_builds() {
    for r4 in [8.0, 10.0, 10.6, CORNER_ROUND_REACHES_W - 1e-3] {
        corner_round_builds(r4);
    }
}

/// Next to `r4 = 25 - sqrt 205`, where the rail meets z = 5 at W: 5e-6 past it, within the
/// body's tolerance (1e-5), R is not past W and the rail ends on the top's edge as below it;
/// the pin builds it too (its volume 1.4e-5 off the closed form, here within 1e-6).
#[test]
fn a_corner_round_whose_rail_meets_the_top_within_the_tolerance_of_w_builds() {
    corner_round_builds(CORNER_ROUND_REACHES_W + 5e-6);
}

/// 1e-3 past W, where the side's lobe under the foot round is 3.9e-8 thick at R, the pin
/// builds the turned-back end, and so does scx, from 1e-4 to 1e-2 past (row `PF1117`). The rib on the top passes within
/// 5e-8 of W, where the foot round's edge on the top ends: that contact is the end's own
/// vertex on the cap edge, not the rib running onto the foot round (before, an end overflow,
/// `Unrolled` `Concave`).
#[test]
fn a_corner_round_whose_rail_ends_just_past_w_builds() {
    for past in [1e-4, 3e-4, 1e-3, 3e-3, 1e-2] {
        corner_round_builds(CORNER_ROUND_REACHES_W + past);
    }
}

/// The pin's `a_corner_round_whose_rail_meets_the_top_next_to_w_builds_where_the_rounds_meet`
/// asked of the loops rule alone (`scx_check::loops_cross`, row `PF776`, the pin's #21270). Next
/// to W the corner round's rail and the side's lobe under the foot round END at R, 3.9e-8 apart:
/// the rounds meet there, they do not cross. The meeting is the joint of the edges that end at
/// that vertex, however far it lies off the vertex within its accuracy, so no crossing and
/// nothing undecided is found. The closed form of the volume holds too (the input's plus
/// `5 r4^2 (1 - pi/4)`), so the body asked is the pin's.
///
/// The cap edge from R to W, `past` long, is tangent at W to the foot round's edge on the side
/// and at R to the round's on the top, and turns square away at its other end: under each a tip
/// `past^2 / (2 r)` thick (r 12.9 and 10.7; 3.9e-6 at 1e-2), within the edges' reach (1e-5) all
/// along. A tip longer than ten reaches is two edges along each other, one on either face
/// (row PF6521). For now: once the round leaves no such tips (row PF6727) every size is clean.
#[test]
fn a_corner_round_whose_rail_meets_the_top_next_to_w_has_no_crossing_loops() {
    for (past, tips) in [
        (5e-6, Some(0)),
        (0.9e-4, Some(0)),
        // Ten reaches to a rounding: the body is asked, and either answer of the length.
        (1e-4, None),
        (1.1e-4, Some(2)),
        (2e-4, Some(2)),
        (1e-3, Some(2)),
        (1e-2, Some(2)),
    ] {
        let r4 = CORNER_ROUND_REACHES_W + past;
        let b = arm_boss_foot();
        let before = vol(&b);
        let got = round("next to W", &b, edge_at(&b, [-36.0, -65.0, 2.5]), r4);
        let found = with_cx(|cx| scx_check::loops_cross(&got, cx)).unwrap();
        let what = format!("past {past}: {:?} {:?}", found.list, found.undecided);
        assert!(found.undecided.is_empty(), "{what}");
        let mut along = Vec::new();
        for f in &found.list {
            let Finding::EdgesOverlap {
                face,
                a,
                b,
                length,
                gap,
                ..
            } = f
            else {
                panic!("{what}")
            };
            assert!((length.lower() - past).abs() < 1e-3 * past, "{what}");
            along.push((*face, [*a, *b], [gap.lower(), gap.upper()]));
        }
        assert!(
            tips.map_or(along.is_empty() || along.len() == 2, |n| along.len() == n),
            "{what}"
        );
        if let [(f, p, g), (k, q, h)] = &along[..] {
            // One cap edge, from R to W, beside another edge on each of its two faces.
            assert!(f != k, "{what}");
            let shared: Vec<EdgeId> = p.iter().copied().filter(|e| q.contains(e)).collect();
            let [cap] = shared[..] else { panic!("{what}") };
            let ends = got.edge(cap).unwrap().ends();
            let [x, y] = ends.map(|v| got.vertex(v).unwrap().point());
            assert!((x.distance(y) - past).abs() < 1e-3 * past, "{what}");
            // The two tips' thicknesses, the bracket's width a thousandth of a reach.
            let mut tip = [*g, *h];
            tip.sort_by(|x, y| x[1].total_cmp(&y[1]));
            for ([lo, hi], r) in tip.into_iter().zip([12.9, 10.7]) {
                let thick = past * past / (2.0 * r);
                assert!(
                    lo <= 1.01 * thick + 1e-8 && hi >= 0.99 * thick - 1e-8,
                    "{r}: {what}"
                );
                assert!(hi < 1.01 * thick + 3e-8, "{r}: {what}");
            }
        }
        let want = before + 5.0 * r4 * r4 * (1.0 - PI / 4.0);
        assert!((vol(&got) - want).abs() < 1e-6, "past {past}");
    }
}

/// The input with the box `[at, at + (7, 1, 1)]` cut out of it, through the side.
fn arm_boss_foot_less(at: [f64; 3]) -> Brep {
    let b = arm_boss_foot();
    let cut = cube(at, [7.0, 1.0, 1.0]);
    let h = with_cx(|cx| boolean(&b, &cut, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    assert_eq!(class(&h), Class::Solid);
    h
}

/// The pin's real miss: a hole 1 x 1 through the side round R = (-36, -80, 5), y -80.5 to
/// -79.5, z 4.5 to 5.5. The rail of the round r4 = 15 meets z = 5 past W but off the side
/// (in the hole), so the turned-back end is not taken: refused, as the pin refuses it (its
/// rail leaving its face), not built.
#[test]
fn a_corner_round_whose_rail_ends_past_w_off_the_side_is_refused() {
    let b = arm_boss_foot_less([-37.0, -80.5, 4.5]);
    let e = edge_at(&b, [-36.0, -65.0, 2.5]);
    assert!(try_round(&b, e, 15.0).is_err());
}

/// The pin's certificate miss: a slot 1 x 1 through the side, y -78.5 to -77.5, z 4.5 to 5.5,
/// between W (y -75.68) and R = (-36, -80, 5) of the round r4 = 15. R stays inside the side,
/// but the slot's edges on the side cross the cap edge's place from W to R: not taken, and
/// refused naming the size at which the rail on the side meets the slot's lower edge
/// (y = -77.5 at z 4.5: 12.5, less the fit margin; the pin, without its corpus fixes, names
/// 10.68). Below that the cap edge is clear of the slot, and r4 = 12 builds.
#[test]
fn a_corner_round_whose_cap_edge_would_cross_a_slot_in_the_side_is_refused() {
    let b = arm_boss_foot_less([-37.0, -78.5, 4.5]);
    let e = edge_at(&b, [-36.0, -65.0, 2.5]);
    match try_round(&b, e, 15.0) {
        Err(scx_blend::InsertError::TooLarge { fits, .. }) => {
            assert!(fits < 12.5 && fits > 12.4, "fits {fits}");
        }
        other => panic!("{:?}", other.map(|_| ())),
    }
    let before = vol(&b);
    let got = round("slot r4 12", &b, e, 12.0);
    assert_eq!(class(&got), Class::Solid);
    let want = before + 5.0 * 144.0 * (1.0 - PI / 4.0);
    let after = vol(&got);
    assert!(
        (after - want).abs() < 1e-6,
        "the volume {after}, not {want}"
    );
    assert!(on_line_edge(&got, [-36.0, -76.0, 5.0], 1e-7));
}

/// The area the round of radius `r` at C adds to the arm's section where its ball rolls onto
/// the boss (the pin's `boss_round_area`): the region bounded by C's two sides, the ball's arc
/// from its contact on y = -65 to its contact on the boss, and the boss's circle back to
/// (-36, -90).
fn boss_round_area(r: f64) -> f64 {
    let (bx, by, rb) = (-54.0, -90.0, 18.0);
    let cy = -65.0 - r;
    let cx = bx + ((rb + r) * (rb + r) - (cy - by) * (cy - by)).sqrt();
    let line = |a: (f64, f64), b: (f64, f64)| 0.5 * (a.0 * b.1 - b.0 * a.1);
    let arc = |ox: f64, oy: f64, rad: f64, from: f64, to: f64| {
        0.5 * (rad * rad * (to - from) + ox * rad * (fmath::sin(to) - fmath::sin(from))
            - oy * rad * (fmath::cos(to) - fmath::cos(from)))
    };
    let toward_b = fmath::atan2(by - cy, bx - cx);
    let total = line((-36.0, -65.0), (cx, -65.0))
        + arc(cx, cy, r, PI / 2.0, toward_b)
        + arc(bx, by, rb, toward_b - PI, 0.0)
        + line((-36.0, -90.0), (-36.0, -65.0));
    total.abs()
}

/// #15767 case 1 (the pin's `a_round_rolled_onto_a_taller_boss_ends_inside_the_boss_face`):
/// the round at C, 25.5 to 30, rolls over the side's tangent edge onto the boss and ends
/// where the arm's top plane z = 5 meets the boss, inside the boss's face. The volume is
/// `5 (section + the round's area) + pi 18^2 15` (the boss above the arm). PF1118 (fixed):
/// the boss's whole cylinder was read as folding under the ball. The rail's end on the top's
/// plane, inside the boss face (the pin's `rolled_rail_turns_back`): the boss's foot `N`
/// turns back at the side's far vertex, and the roll re-ends it at the rail's end, its circle
/// run on back past that vertex. Before, the plan traced the rolled rail up the boss to its
/// top rim and refused it there.
#[test]
fn a_round_rolled_onto_a_taller_boss_ends_inside_the_boss_face() {
    let profile = 72.0 * 25.0 + 36.0 * 25.0 + PI * 18.0 * 18.0 / 2.0;
    // the boss's seam at the tangent edge's line (`make::cylinder`'s), a quarter turn on, at
    // the foot edge's far end (-72, -90), and inside the strip the round removes (the pin's
    // 359 and 357 degrees: theta2 < seam < 0 for r >= 26 and r >= 28)
    for seam in [None, Some(90.0), Some(180.0), Some(359.0), Some(357.0)] {
        for r in [25.5, 26.0, 27.0, 28.0, 30.0] {
            let b = arm_boss_seam_at(seam.unwrap_or(0.0));
            let case = format!("seam {seam:?} r {r}");
            // the boss's seam edge where it was put, through the boolean
            let deg = seam.unwrap_or(0.0);
            let seam_at = b.edges().any(|e| {
                let mut fs = e.fins().map(|f| f.face);
                let one = fs.next().is_some_and(|f| fs.all(|g| g == f));
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let p = curve.point(interval.mid());
                let at = fmath::atan2(p.y + 90.0, p.x + 54.0).to_degrees();
                one && (at - deg + 180.0).rem_euclid(360.0) - 180.0 < 1e-9
                    && (at - deg + 180.0).rem_euclid(360.0) - 180.0 > -1e-9
            });
            assert!(seam_at, "{case}: no seam edge at {deg} degrees");
            let got = round(&case, &b, edge_at(&b, [-36.0, -65.0, 2.5]), r);
            assert_eq!(class(&got), Class::Solid, "{case}");
            let want = 5.0 * (profile + boss_round_area(r)) + PI * 18.0 * 18.0 * 15.0;
            let after = vol(&got);
            assert!(
                (after - want).abs() < 1e-6,
                "{case}: the volume {after}, not {want}"
            );
            // the ball's contact on the boss at theta2: a rail through it, and the boss face
            // loses the strip from theta2 to 0 below z = 5
            let cy = -65.0 - r;
            let cx = -54.0 + ((18.0 + r) * (18.0 + r) - (cy + 90.0) * (cy + 90.0)).sqrt();
            let theta2 = fmath::atan2(cy + 90.0, cx + 54.0);
            assert!(theta2 < 0.0, "{case}: theta2 {theta2}");
            let t2 = [
                -54.0 + 18.0 * fmath::cos(theta2),
                -90.0 + 18.0 * fmath::sin(theta2),
            ];
            for z in [0.5, 2.5, 4.5] {
                assert!(
                    on_edge(&got, [t2[0], t2[1], z], 1e-7),
                    "{case}: no rail through {t2:?} at z {z}"
                );
            }
            let boss = boss_area(&got);
            let want = 2.0 * PI * 18.0 * 15.0 + PI * 18.0 * 5.0 - 18.0 * theta2.abs() * 5.0;
            assert!(
                (boss - want).abs() < 1e-6,
                "{case}: the boss area {boss}, not {want}"
            );
        }
    }
}

/// Whether an edge of `b` passes within `within` of `p`.
fn on_edge(b: &Brep, p: [f64; 3], within: f64) -> bool {
    let q = Point3::new(p[0], p[1], p[2]);
    b.edges().any(|e| match e.shape() {
        EdgeShape::Curve { curve, interval } => curve
            .invert_within(q, Some(interval), &mut Budget::unlimited(), &Stop::new())
            .is_ok_and(|inv| inv.foot().distance < within),
        EdgeShape::Collapsed => false,
    })
}

/// The area of `b`'s faces on the boss's cylinder (radius 18 about (-54, -90)).
fn boss_area(b: &Brep) -> f64 {
    b.faces()
        .filter(|f| match f.surface() {
            scx_surface::Surface::Cylinder(c) => {
                let o = c.frame().origin();
                (c.radius().mm() - 18.0).abs() < 1e-9
                    && (o.x + 54.0).abs() < 1e-9
                    && (o.y + 90.0).abs() < 1e-9
            }
            _ => false,
        })
        .map(|f| {
            scx_mass::face_area(
                f,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

/// The arm, boss, foot round and the corner round `r4` (the pin's `arm_boss_and_foot_round`).
fn arm_boss_foot_corner(r4: f64) -> Brep {
    let b = arm_boss_foot();
    let corner = edge_at(&b, [-36.0, -65.0, 2.5]);
    round("the corner", &b, corner, r4)
}

/// The edge of `b` passing nearest `p` (its curve sampled along its interval), within 1e-4.
fn edge_near(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let n = 2000;
            for i in 0..=n {
                let t = interval.min()
                    + (interval.max() - interval.min()) * f64::from(i) / f64::from(n);
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    assert!(best.0 < 1e-2, "no edge near {q:?}: {}", best.0);
    best.1.unwrap()
}

/// The rim of the arm's top (the pin's `top_rim`): on y = -65, on the corner's round, on
/// x = -36 to W, and on from W between x = -36 and the foot round.
fn top_rim(b: &Brep, r4: f64) -> Vec<EdgeId> {
    use core::f64::consts::FRAC_1_SQRT_2;
    let rho = 23.0 - 5.0 * FRAC_1_SQRT_2;
    [
        [-15.5, -65.0, 5.0],
        [
            -36.0 + r4 - r4 * FRAC_1_SQRT_2,
            -65.0 - r4 + r4 * FRAC_1_SQRT_2,
            5.0,
        ],
        [-36.0, (-65.0 - r4 + top_end_on_side()) / 2.0, 5.0],
        [
            -36.0,
            -90.0 + (rho * rho - 18.0 * 18.0).sqrt(),
            10.0 - 5.0 * FRAC_1_SQRT_2,
        ],
    ]
    .iter()
    .map(|&p| edge_near(b, p))
    .collect()
}

/// The rim of the arm's top rounded `d` along [`top_rim`] on [`arm_boss_foot_corner`]: the
/// built body and the volume it takes off.
fn rim_round(r4: f64, d: f64) -> Result<(Brep, f64), scx_blend::InsertError> {
    let b = arm_boss_foot_corner(r4);
    let ask = BlendAsk {
        edges: top_rim(&b, r4),
        size: Size::Radius(mm(d)),
        section: Section::Circle,
    };
    let got = with_cx(|cx| blend(&b, &[ask], cx))?.done.body;
    let off = vol(&b) - vol(&got);
    Ok((got, off))
}

/// The boss's seam stands on x = -36 where the body has a vertex anyway, (-36, -90, 10),
/// and splits nothing (row `PF6562`): the edges that end there are the seam up to the boss's
/// top, the boss's corner with the side x = -36 down to the bottom, the foot round's circle
/// on the boss, the last link's two rails and its collapsed rib, each between the faces named;
/// and the boss's bottom arc runs whole from (-72, -90, 0) to (-36, -90, 0), no vertex at
/// (-54, -108, 0), where the seam stood when it was turned.
fn boss_seam_stays_at_the_side(b: &Brep, case: &str) {
    use scx_surface::Surface;
    let near = |p: Point3, q: [f64; 3]| (p - Point3::from_array(q)).length() < 1e-6;
    let on_boss = |o: Point3| (o.x + 54.0).abs() < 1e-9 && (o.y + 90.0).abs() < 1e-9;
    let name = |f: scx_brep::FaceId| match b.face(f).unwrap().surface() {
        Surface::Cylinder(c)
            if (c.radius().mm() - 18.0).abs() < 1e-9 && on_boss(c.frame().origin()) =>
        {
            "boss"
        }
        Surface::Torus(t)
            if (t.major().mm() - 23.0).abs() < 1e-9 && on_boss(t.frame().origin()) =>
        {
            "foot"
        }
        Surface::Procedural(_) => "link",
        Surface::Plane(p) => {
            let (o, z) = (p.frame().origin(), *p.frame().z());
            let holds = |q: [f64; 3]| (Point3::from_array(q) - o).dot(z).abs() < 1e-9;
            if z.x.abs() > 0.999 && holds([-36.0, -90.0, 0.0]) {
                "side"
            } else if z.z.abs() > 0.999 && holds([0.0, 0.0, 0.0]) {
                "bottom"
            } else {
                "plane"
            }
        }
        _ => "other",
    };
    let corner = [-36.0, -90.0, 10.0];
    let (mut at, mut arcs) = (Vec::new(), Vec::new());
    for e in b.edges() {
        let ends = e.ends().map(|v| b.vertex(v).unwrap().point());
        let mut on: Vec<&str> = e.fins().map(|f| name(f.face)).collect();
        on.sort_unstable();
        let far = match e.shape() {
            EdgeShape::Collapsed => "collapsed",
            _ if ends.iter().any(|&p| near(p, [-36.0, -90.0, 20.0])) => "up",
            _ if ends.iter().any(|&p| near(p, [-36.0, -90.0, 0.0])) => "down",
            _ if ends.iter().any(|&p| near(p, [-72.0, -90.0, 10.0])) => "round",
            EdgeShape::Curve { .. } => "on",
        };
        if ends.iter().any(|&p| near(p, corner)) {
            at.push((on.clone(), far));
        }
        if on == ["boss", "bottom"] {
            arcs.push(ends);
        }
    }
    at.sort_unstable();
    let want = [
        (vec!["boss", "boss"], "up"),
        (vec!["boss", "foot"], "round"),
        (vec!["boss", "side"], "down"),
        (vec!["foot", "link"], "on"),
        (vec!["link"], "collapsed"),
        (vec!["link", "side"], "on"),
    ];
    assert_eq!(at, want, "{case}: the edges at (-36, -90, 10)");
    let [ends] = arcs[..] else {
        panic!("{case}: the boss's bottom arc is one edge: {arcs:?}");
    };
    for q in [[-72.0, -90.0, 0.0], [-36.0, -90.0, 0.0]] {
        assert!(ends.iter().any(|&p| near(p, q)), "{case}: {ends:?}");
    }
    assert!(
        b.vertices().all(|v| !near(v.point(), [-54.0, -108.0, 0.0])
            && !near(v.point(), [-54.0, -108.0, 5.0])
            && !near(v.point(), [-54.0, -108.0, 10.0])
            && !near(v.point(), [-54.0, -108.0, 20.0])),
        "{case}: a vertex where the seam was turned to"
    );
}

/// The pin's #15767 case 2 (`a_rim_round_whose_rail_lies_wholly_on_the_foot_round_rolls_onto_it`,
/// row `PF1495`): where the top's contact of the ball rounding the rim at V = (-36, -65 - r4)
/// lies inside the foot round's contact circle, `(18 - d)^2 + (25 - r4)^2 < 23^2`, the round's
/// rail along x = -36 lies off the top the whole length from V to W and is rolled over onto
/// the foot round (the pin's `sides_wholly_off`); the corner round's rail on the top rolls on
/// onto the foot round where it meets the contact circle, joining it at V. The top keeps all
/// but the sliver between the edge, the contact circle and that rail. Built, a solid with the
/// pin's 16 faces, taking off the pin's volume (its blend, measured
/// on the pin's own model of the same part, `vol(before) - vol(after)`) within 1e-4: both
/// trace the rails on the foot round, which the pin's test checks at 1e-4 of the closed form.
/// One edge more than the pin's 16 faces, 37 edges and 23 vertices: the W-down link's face ends
/// at its width's zero at (-36, -90, 10) on a collapsed rib (scx's end of a rib of no length; the
/// pin closes the triangle at the vertex). The boss's seam is on the line x = -36, at vertices
/// the body has anyway, as in the pin's model: the foot round's end there is cut by the boss's
/// two sectors with the seam in place, so it is not turned (row `PF6562`; it was, to
/// (-54, -108), where it split the base circle). At (9, 2.5) the W-down link's exit search comes within 2e-7 of that
/// zero width, where the station is not decided: the leg closes from its last knot, as a step
/// refused toward a vanishing end does (blend-cases10, from the pin's closing at the tangent point).
#[test]
fn a_rim_round_whose_rail_lies_wholly_on_the_foot_round_rolls_onto_it() {
    for (r4, d, pin) in [
        (9.0, 1.6, 31657.574177308 - 31632.262407679),
        (9.0, 2.0, 31657.574177308 - 31618.069177098),
        (10.0, 1.4, 31677.961351785 - 31658.749214567),
        (10.0, 2.0, 31677.961351785 - 31638.816646247),
        (9.0, 2.5, 31657.574177308 - 31595.915759355),
    ] {
        let case = format!("r4 {r4} d {d}");
        assert!(
            (18.0 - d) * (18.0 - d) + (25.0 - r4) * (25.0 - r4) < 23.0 * 23.0,
            "{case}"
        );
        let (got, off) = rim_round(r4, d).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        assert_eq!(class(&got), Class::Solid, "{case}");
        assert_eq!(
            [
                got.faces().count(),
                got.edges().count(),
                got.vertices().count()
            ],
            [16, 38, 23],
            "{case}"
        );
        boss_seam_stays_at_the_side(&got, &case);
        assert!(
            (off - pin).abs() < 1e-4,
            "{case}: took off {off}, the pin {pin}"
        );
    }
}

/// The pin's #15767 controls (`a_rim_round_partly_on_the_top_rolls_onto_the_foot_round_partway`,
/// row `PF1495`): where the top's contact of the ball at V lies outside the foot round's
/// contact circle, the rail along x = -36 starts on the top at V and leaves it partway to W,
/// where it rolls onto the foot round. The link's middle is off the top, so its trace starts
/// from its end section at V (a joined end: the pin traces each edge from its end sections,
/// `c3_trace_start`), and the roll-on piece carries the rail on the foot round. Built, a solid,
/// taking off the pin's volume (measured on the pin's own model, `vol(before) - vol(after)`)
/// within 1e-4, with the pin's face count (15); one edge more than the pin's 34 and
/// 21, the collapsed rib at (-36, -90, 10), as in
/// [`a_rim_round_whose_rail_lies_wholly_on_the_foot_round_rolls_onto_it`]. (8, 2.5), just outside
/// the circle, closes its W-down leg from the last knot as (9, 2.5) there.
#[test]
fn a_rim_round_partly_on_the_top_rolls_onto_the_foot_round_partway() {
    for (r4, d, pin) in [
        (8.0, 2.0, 31639.333021197 - 31599.459944855),
        (9.0, 1.4, 31657.574177308 - 31638.182516963),
        (8.0, 2.5, 31639.333021197 - 31577.102472905),
    ] {
        let case = format!("r4 {r4} d {d}");
        assert!(
            (18.0 - d) * (18.0 - d) + (25.0 - r4) * (25.0 - r4) >= 23.0 * 23.0,
            "{case}"
        );
        let (got, off) = rim_round(r4, d).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        assert_eq!(class(&got), Class::Solid, "{case}");
        assert_eq!(
            [
                got.faces().count(),
                got.edges().count(),
                got.vertices().count()
            ],
            [15, 35, 21],
            "{case}"
        );
        boss_seam_stays_at_the_side(&got, &case);
        assert!(
            (off - pin).abs() < 1e-4,
            "{case}: took off {off}, the pin {pin}"
        );
    }
}

/// The pin's #15767 case 1 parts with the boss's seam at 359 and 357 degrees, as the pin
/// builds them (captured from its test, `fillets_pin_tests`): the seam runs the boss's whole
/// height, its foot vertex splitting the arm's bottom arc, where scx's own union
/// ([`arm_boss_seam_at`]) merges the arc and starts the seam at the arm's top.
fn pin_boss_seam_at(deg: u32) -> Brep {
    let text = match deg {
        359 => include_str!("data/boss_seam_359.txt"),
        _ => include_str!("data/boss_seam_357.txt"),
    };
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// #15767 case 1 on the pin's parts with the seam inside the strip the roll takes (the pin's
/// `a_round_rolled_onto_a_taller_boss_ends_inside_the_boss_face`, seams 359 and 357, theta2
/// below the seam for r >= 26 and r >= 28): the roll's foot arc on the bottom runs on past
/// the seam's vertex to the rail, and the turned-back cap on the arm's top crosses the seam,
/// which re-ends there, the cap split at it (as the pin's runs through the circle's closure).
/// The volume and the boss area are the closed forms of the test above.
#[test]
fn a_round_rolled_onto_a_taller_boss_crosses_the_boss_seam() {
    let profile = 72.0 * 25.0 + 36.0 * 25.0 + PI * 18.0 * 18.0 / 2.0;
    for (seam, radii) in [
        (359, &[26.0, 27.0, 28.0, 30.0][..]),
        (357, &[28.0, 30.0][..]),
    ] {
        for &r in radii {
            let b = pin_boss_seam_at(seam);
            let case = format!("pin seam {seam} r {r}");
            let got = round(&case, &b, edge_at(&b, [-36.0, -65.0, 2.5]), r);
            assert_eq!(class(&got), Class::Solid, "{case}");
            let want = 5.0 * (profile + boss_round_area(r)) + PI * 18.0 * 18.0 * 15.0;
            let after = vol(&got);
            assert!(
                (after - want).abs() < 1e-6,
                "{case}: the volume {after}, not {want}"
            );
            let cy = -65.0 - r;
            let cx = -54.0 + ((18.0 + r) * (18.0 + r) - (cy + 90.0) * (cy + 90.0)).sqrt();
            let theta2 = fmath::atan2(cy + 90.0, cx + 54.0);
            let t2 = [
                -54.0 + 18.0 * fmath::cos(theta2),
                -90.0 + 18.0 * fmath::sin(theta2),
            ];
            for z in [0.5, 2.5, 4.5] {
                assert!(
                    on_edge(&got, [t2[0], t2[1], z], 1e-7),
                    "{case}: no rail through {t2:?} at z {z}"
                );
            }
            // the seam re-ended on the cap: a vertex where the seam meets the arm's top
            let (s, c) = fmath::sin_cos(f64::from(seam).to_radians());
            let foot = Point3::new(-54.0 + 18.0 * c, -90.0 + 18.0 * s, 5.0);
            assert!(
                got.vertices().any(|v| v.point().distance(foot) < 1e-9),
                "{case}: no vertex where the seam meets the cap"
            );
            let boss = boss_area(&got);
            let want = 2.0 * PI * 18.0 * 15.0 + PI * 18.0 * 5.0 - 18.0 * theta2.abs() * 5.0;
            assert!(
                (boss - want).abs() < 1e-6,
                "{case}: the boss area {boss}, not {want}"
            );
        }
    }
}
