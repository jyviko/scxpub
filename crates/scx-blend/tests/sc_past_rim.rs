// Written for solidcorex. Apache-2.0.
//! SolidCraft's tests of concave chamfers whose leg up a wall would pass the wall's rim (row
//! `PF3018`, batch B3; SolidCraft `crates/kernel-solidcore/src/blend.rs` at 3ca17ff6e4),
//! restated on scx's blend: the plain chamfer is refused, as the pin refuses it, and scx's
//! planner names the floor and walls it would fill past their rims
//! ([`scx_blend::fill_past_rim`]). scx has no operation that builds past the refusal (row
//! `PF1520`): the caller does the plan's steps. So these tests do them too
//! ([`filled_past_rim`]: the four steps of [`scx_blend::FillPastRim`]'s docs, SolidCraft's
//! `chamfer_carrying_face`), and hold the body they give to its closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b3::{
    blend, block, chamfer, chamfer_ask, cut, cylinder, edges_at, extrude_on, face_of, fillet,
    full_clean, has_vertex, mm, op, p2, p3, plane_xy, polygon, shells, sides_ask, union, vol,
    with_cx,
};
use core::f64::consts::{FRAC_PI_4, TAU};
use scx_blend::{BlendAsk, FillPastRim, RimBound, fill_past_rim};
use scx_boolean::BooleanOp;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_planar::Segment;
use scx_surface::Surface;

/// The plan past the rims of `walls` walls for the chamfer of `edges` reaching `reach`.
fn planned(body: &Brep, edges: &[EdgeId], reach: f64, walls: usize, what: &str) -> FillPastRim {
    let plan = fill_past_rim(
        body,
        edges,
        mm(reach),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{what}: not planned: {e}"));
    assert_eq!(plan.walls.len(), walls, "{what}: {:?}", plan.walls);
    plan
}

/// The solid a bound of the plan describes.
fn bound(b: &RimBound) -> Brep {
    match *b {
        RimBound::Prism {
            ref frame,
            half: h,
            from,
            to,
        } => extrude_on(
            frame,
            polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]]),
            vec![],
            from,
            to,
        ),
        RimBound::Cylinder {
            base,
            axis,
            radius,
            height,
        } => cylinder(
            [base.x, base.y, base.z],
            [axis.x, axis.y, axis.z],
            radius,
            height,
        ),
        ref other => panic!("a bound of another kind: {other:?}"),
    }
}

/// The caller's steps on `plan` (the four of [`FillPastRim`]'s docs, in SolidCraft's order):
/// the walls carried on past their rims, `chamfered` on that body, and of what it adds, what
/// lies inside the outside surface joined to `body`.
fn filled_past_rim(body: &Brep, plan: &FillPastRim, chamfered: impl Fn(&Brep) -> Brep) -> Brep {
    let both = |a: &Brep, b: &Brep| op(a, b, BooleanOp::Intersect);
    let (lo, hi) = (plan.bounds.min(), plan.bounds.max());
    let mut around = block([lo.x, lo.y, lo.z], [hi.x, hi.y, hi.z]);
    for end in &plan.ends {
        around = both(&around, &bound(end));
    }
    let inside = both(&bound(&plan.inside), &around);
    let outside = cut(&around, &inside);
    let [from, to] = plan.levels;
    let column = with_cx(|cx| extrude(&plan.profile, &plan.frame, Span::new(mm(from), mm(to)), cx))
        .unwrap()
        .body;
    let groove = cut(&column, &bound(&plan.below));
    let filled = union(body, &both(&column, &inside));
    let carried = cut(&union(&filled, &outside), &groove);
    let added = cut(&chamfered(&carried), &carried);
    union(body, &both(&added, &inside))
}

/// The plain chamfer `d` of the picked floor edges is refused, the planner fills past the rims
/// of `walls` walls, and its steps with the chamfer `d` give a body.
fn refused_and_filled(body: &Brep, picks: &[Point3], d: f64, walls: usize, what: &str) -> Brep {
    assert!(
        chamfer(body, picks, d).is_err(),
        "{what}: the plain chamfer built"
    );
    let plan = planned(body, &edges_at(body, picks), d, walls, what);
    filled_past_rim(body, &plan, |b| {
        blend(b, &[chamfer_ask(edges_at(b, picks), d)])
            .unwrap_or_else(|e| panic!("{what}: refused on the walls carried on: {e}"))
    })
}

/// `out` is one Full-clean solid, `body` with `want` mm³ more to a billionth of it.
fn adds(out: &Brep, body: &Brep, want: f64, what: &str) {
    full_clean(out, what);
    assert_eq!(shells(out), 1, "{what}");
    let added = vol(out) - vol(body);
    assert!(
        (added - want).abs() < 1e-9 * want,
        "{what}: added {added}, want {want}"
    );
}

/// The greatest x, y and z found at a point of `b`: the inner side of its tight box, so `b`
/// reaches this far, to a rounding, and may reach past it by what the search left open (its
/// outer side bounds that, with an allowance). A check on it is what SolidCraft's on its body's
/// box is: it catches a body that reaches past, and does not prove that none does.
fn top_reached(b: &Brep) -> Point3 {
    with_cx(|cx| scx_bodyq::tight_body_boxes(b, cx))
        .unwrap()
        .inner
        .max()
}

/// The area of the section a chamfer fills between a floor `h` out from the axis of a rod of
/// radius `big` and a wall on the plane `w` beside the axis, clipped at the rod: its foot
/// `floor` back along the floor and its line aimed at `wall` up the wall, past the wall's rim.
/// The floor is the plane `h` out, or with `turned` the circle round the axis through the edge,
/// `floor` then its arc. Between its corners (the edge, the foot, where the line meets the rod,
/// the rim), plus the rod's segment on the chord it cuts, less the floor's on its own.
fn clipped_section(big: f64, h: f64, w: f64, floor: f64, wall: f64, turned: bool) -> f64 {
    let segment = |r: f64, turn: f64| 0.5 * r * r * (turn - fmath::sin(turn));
    let r = fmath::hypot(h, w);
    let (foot, under) = if turned {
        let (at, turn) = (fmath::atan2(w, h), floor / r);
        let foot = (r * fmath::cos(at - turn), r * fmath::sin(at - turn));
        (foot, segment(r, turn))
    } else {
        ((h, w - floor), 0.0)
    };
    // The line from the foot to `wall` up the wall meets the rod at `t` of the way.
    let run = (h + wall - foot.0, w - foot.1);
    let (a, b, c) = (
        run.0 * run.0 + run.1 * run.1,
        foot.0 * run.0 + foot.1 * run.1,
        foot.0 * foot.0 + foot.1 * foot.1 - big * big,
    );
    let t = ((b * b - a * c).sqrt() - b) / a;
    assert!(
        (0.0..1.0).contains(&t),
        "the line stays inside the rod: {t}"
    );
    let out = (foot.0 + t * run.0, foot.1 + t * run.1);
    let rim = ((big * big - w * w).sqrt(), w);
    let corners = [(h, w), foot, out, rim];
    let twice: f64 = (0..4)
        .map(|i| {
            let (p, q) = (corners[i], corners[(i + 1) % 4]);
            p.0 * q.1 - q.0 * p.1
        })
        .sum();
    let turn = fmath::atan2(rim.1, rim.0) - fmath::atan2(out.1, out.0);
    0.5 * twice.abs() + segment(big, turn) - under
}

/// SolidCraft `blend.rs::a_concave_chamfer_of_a_pockets_floor_past_its_rim_is_clipped_at_the_top`:
/// a racetrack pocket 0.5 deep in the top of a 60 x 30 x 10 plate (straights 20, ends r 6),
/// its floor's four edges chamfered 1, would pass the rim and is refused; the planner fills
/// past the four walls, and its steps, done here as a caller does them, clip the chamfer at
/// the top. It adds the section `d h - h²/2` over the straights' 2 x 20 and round the two half
/// turns by Pappus, `2 pi (6 (d h - h²/2) - (d³ - (d - h)³)/6)`. The same by two distances, 0.8
/// along the floor and 1 up the walls: the section `a (h - h²/2d)` and the turns `2 pi (6 s -
/// a²/2 d/3 (1 - (1 - h/d)³))`.
#[test]
fn a_concave_chamfer_of_a_pockets_floor_past_its_rim_is_clipped_at_the_top() {
    let (d, h, r, run) = (1.0_f64, 0.5_f64, 6.0, 20.0);
    let plate = block([0.0, 0.0, 0.0], [60.0, 30.0, 10.0]);
    let track = vec![
        Segment::line(p2(20.0, 9.0), p2(40.0, 9.0)),
        Segment::arc(
            p2(40.0, 15.0),
            p2(40.0, 9.0),
            p2(40.0, 21.0),
            Sense::Forward,
        ),
        Segment::line(p2(40.0, 21.0), p2(20.0, 21.0)),
        Segment::arc(
            p2(20.0, 15.0),
            p2(20.0, 21.0),
            p2(20.0, 9.0),
            Sense::Forward,
        ),
    ];
    let pocket = extrude_on(&plane_xy(), track, vec![], 10.0 - h, 11.0);
    let body = cut(&plate, &pocket);
    let floor = 10.0 - h;
    let picks = [
        p3(30.0, 9.0, floor),
        p3(46.0, 15.0, floor),
        p3(30.0, 21.0, floor),
        p3(14.0, 15.0, floor),
    ];
    let cube = |x: f64| x * x * x;
    let out = refused_and_filled(&body, &picks, d, 4, "racetrack");
    let section = d * h - h * h / 2.0;
    let turn = TAU * (r * section - (cube(d) - cube(d - h)) / 6.0);
    adds(&out, &body, 2.0 * run * section + turn, "racetrack");
    assert!(
        top_reached(&out).z <= 10.0 + 1e-9,
        "{:?}",
        top_reached(&out)
    );

    let a = 0.8;
    let sides = |b: &Brep| {
        let edges = edges_at(b, &picks);
        let up = |s: &Surface| matches!(s, Surface::Plane(p) if p.frame().z().z.abs() > 0.5);
        let along = face_of(b, edges[0], up);
        blend(b, &[sides_ask(edges, a, d, along)])
    };
    assert!(sides(&body).is_err(), "the plain chamfer by sides built");
    let plan = planned(&body, &edges_at(&body, &picks), d, 4, "racetrack by sides");
    let out = filled_past_rim(&body, &plan, |b| {
        sides(b).unwrap_or_else(|e| panic!("by sides: {e}"))
    });
    let section = a * (h - h * h / (2.0 * d));
    let turn = TAU * (r * section - a * a / 2.0 * d / 3.0 * (1.0 - cube(1.0 - h / d)));
    adds(
        &out,
        &body,
        2.0 * run * section + turn,
        "racetrack by sides",
    );
    assert!(
        top_reached(&out).z <= 10.0 + 1e-9,
        "{:?}",
        top_reached(&out)
    );
}

/// SolidCraft `blend.rs::a_concave_chamfer_of_a_round_pockets_floor_past_its_rim_fills_the_whole_circle`:
/// a round pocket r 20, 0.5 deep in a 60 x 60 x 10 plate, its floor's edge chamfered 1, is
/// refused; the planner fills past its one wall, and its steps, done here as a caller does
/// them, add the racetrack's section all the way round, `2 pi (20 (d h - h²/2) - (d³ - (d -
/// h)³)/6)`. The pocket's circle starts at 45 degrees, so the edge's quarter points lie on the
/// diagonals, 14.14 from the axis along x and y, where the edge itself reaches 20: the plan's
/// box must hold the whole edge, not only those points.
#[test]
fn a_concave_chamfer_of_a_round_pockets_floor_past_its_rim_fills_the_whole_circle() {
    let (d, h, r) = (1.0_f64, 0.5_f64, 20.0);
    let plate = block([0.0, 0.0, 0.0], [60.0, 60.0, 10.0]);
    let diagonal = scx_num::vector3d::Vec3::new(1.0, 1.0, 0.0);
    let at = crate::sc::b3::frame(
        p3(30.0, 30.0, 10.0 - h),
        scx_num::vector3d::Vec3::Z,
        diagonal * (1.0 / diagonal.length()),
    );
    let pocket = with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(1.0 + h), cx))
        .unwrap()
        .body;
    let body = cut(&plate, &pocket);
    let pick = [p3(30.0 + r, 30.0, 10.0 - h)];
    let start = body
        .edge(edges_at(&body, &pick)[0])
        .unwrap()
        .start()
        .point();
    let turned = r * fmath::cos(FRAC_PI_4);
    assert!(
        (start - p3(30.0 + turned, 30.0 + turned, 10.0 - h)).length() < 1e-9,
        "the edge starts at {start:?}"
    );
    let out = refused_and_filled(&body, &pick, d, 1, "round pocket");
    let cube = |x: f64| x * x * x;
    let section = d * h - h * h / 2.0;
    let want = TAU * (r * section - (cube(d) - cube(d - h)) / 6.0);
    adds(&out, &body, want, "round pocket");
    assert!(
        top_reached(&out).z <= 10.0 + 1e-9,
        "{:?}",
        top_reached(&out)
    );
}

/// SolidCraft `blend.rs::a_concave_chamfer_of_a_slots_floor_past_its_rim_is_clipped_at_the_cylinder`:
/// a slot 4 wide cut along a rod r 10, 20 long, its flat floor at x 9.5, so its walls rise only
/// to x `√96`; both floor edges chamfered 0.5 are refused, and the planner fills past both
/// walls; its steps, done here as a caller does them, add the chamfer's triangle less what lies
/// outside the circle ([`clipped_section`]) over both edges' 20. No x found on it is past the
/// rod's 10, as SolidCraft asks of its box; beside the x axis the circle is nearer, which that
/// does not check: there only the volume says that the chamfer is clipped at the circle.
#[test]
fn a_concave_chamfer_of_a_slots_floor_past_its_rim_is_clipped_at_the_cylinder() {
    let (big, w, h, d, length) = (10.0_f64, 2.0_f64, 9.5_f64, 0.5_f64, 20.0);
    let rod = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], big, length);
    let slot = block([h, -w, -1.0], [big + 1.0, w, length + 1.0]);
    let body = cut(&rod, &slot);
    let picks = [p3(h, -w, length / 2.0), p3(h, w, length / 2.0)];
    let out = refused_and_filled(&body, &picks, d, 2, "slot");
    let want = 2.0 * length * clipped_section(big, h, w, d, d, false);
    adds(&out, &body, want, "slot");
    assert!(top_reached(&out).x <= big + 1e-9, "{:?}", top_reached(&out));
}

/// SolidCraft `blend.rs::a_concave_chamfer_of_a_grooves_curved_floor_past_its_rim_builds`:
/// the slot with its floor on a cylinder r 9.8 about the rod's axis, its walls rising 0.2 or
/// more; both floor edges chamfered 0.3 are refused, and the planner's steps, done here as a
/// caller does them, build one solid, no x found on it past the rod's 10. SolidCraft asks that
/// it adds something and less than the triangles' 0.045 over both edges' 20; here it adds the
/// section by its closed form ([`clipped_section`]), the 0.3 along the floor its arc (ruling
/// D59).
#[test]
fn a_concave_chamfer_of_a_grooves_curved_floor_past_its_rim_builds() {
    let (big, w, d, length) = (10.0_f64, 2.0_f64, 0.3_f64, 20.0);
    let rod = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], big, length);
    let reach = block([0.0, -w, -1.0], [big + 1.0, w, length + 1.0]);
    let core = cylinder([0.0, 0.0, -2.0], [0.0, 0.0, 1.0], 9.8, length + 4.0);
    let groove = cut(&reach, &core);
    let body = cut(&rod, &groove);
    let on_floor = (9.8_f64 * 9.8 - w * w).sqrt();
    let picks = [
        p3(on_floor, -w, length / 2.0),
        p3(on_floor, w, length / 2.0),
    ];
    let out = refused_and_filled(&body, &picks, d, 2, "groove");
    let want = 2.0 * length * clipped_section(big, on_floor, w, d, d, true);
    assert!(0.0 < want && want < 2.0 * length * d * d / 2.0, "{want}");
    adds(&out, &body, want, "groove");
    assert!(top_reached(&out).x <= big + 1e-9, "{:?}", top_reached(&out));
}

/// SolidCraft `blend.rs::a_two_distance_chamfer_of_a_slots_floor_keeps_its_tied_face_past_the_rim_and_flip_swaps_it`,
/// its chamfers past the rims (the ones that fit are in `sc_sides.rs`, under its own name): the
/// slot, on either side of the rod, each floor edge alone and both together, chamfered 0.3 and
/// 0.5. SolidCraft's `flip` picks the face of the first distance; scx names it. Past the rims
/// too the first distance stays along the face named: the chamfer's foot is that far back on
/// the floor, and it adds its own clipped section. The edge given twice is the edge once.
#[test]
fn a_two_distance_chamfer_of_a_slots_floor_past_the_rim_keeps_its_named_face() {
    let (big, w, h, length) = (10.0_f64, 2.0_f64, 9.5_f64, 20.0);
    let rod = cylinder([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], big, length);
    for sx in [1.0, -1.0] {
        let (x0, x1) = if sx > 0.0 {
            (h, big + 1.0)
        } else {
            (-big - 1.0, -h)
        };
        let body = cut(&rod, &block([x0, -w, -1.0], [x1, w, length + 1.0]));
        let pick = |sy: f64| p3(sx * h, sy * w, length / 2.0);
        for (sides, times) in [
            (&[-1.0][..], 1),
            (&[1.0][..], 1),
            (&[-1.0, 1.0][..], 1),
            (&[-1.0][..], 2),
        ] {
            for (on_floor, on_wall) in [(0.3, 0.5), (0.5, 0.3)] {
                for floor_first in [true, false] {
                    let what = format!(
                        "slot facing {sx}, {on_floor} on the floor and {on_wall} on the wall, \
                         floor first {floor_first}, {sides:?} x {times}"
                    );
                    let edges = |b: &Brep| -> Vec<EdgeId> {
                        let picks: Vec<_> = sides.iter().map(|&sy| pick(sy)).collect();
                        edges_at(b, &picks).repeat(times)
                    };
                    let asks = |b: &Brep| -> Vec<BlendAsk> {
                        let face = |e: EdgeId, floor: bool| -> FaceId {
                            face_of(
                                b,
                                e,
                                |s| matches!(s, Surface::Plane(p) if (p.frame().z().x.abs() > 0.5) == floor),
                            )
                        };
                        edges(b)
                            .chunks(times)
                            .map(|es| {
                                let along = face(es[0], floor_first);
                                let (d1, d2) = if floor_first {
                                    (on_floor, on_wall)
                                } else {
                                    (on_wall, on_floor)
                                };
                                sides_ask(es.to_vec(), d1, d2, along)
                            })
                            .collect()
                    };
                    assert!(blend(&body, &asks(&body)).is_err(), "{what}: built plainly");
                    let plan = planned(&body, &edges(&body), 0.5, sides.len(), &what);
                    let out = filled_past_rim(&body, &plan, |b| {
                        blend(b, &asks(b)).unwrap_or_else(|e| panic!("{what}: {e}"))
                    });
                    let section = clipped_section(big, h, w, on_floor, on_wall, false);
                    adds(&out, &body, sides.len() as f64 * length * section, &what);
                    for &sy in sides {
                        for z in [0.0, length] {
                            let foot = p3(sx * h, sy * (w - on_floor), z);
                            assert!(
                                has_vertex(&out, foot, 1e-6),
                                "{what}: no vertex at {foot:?}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// SolidCraft's `boss_on_rounded_plate`: a plate 48.5 x 10.5 x 100 with its corner edge at
/// (48.5, 0) rounded 16, a boss r 12.9 standing on its front face, and the plate cut back to
/// x 26.8 below the boss: the boss's base edge is concave.
fn boss_on_rounded_plate() -> Brep {
    let plate = block([0.0, -10.5, -100.0], [48.5, 0.0, 0.0]);
    let plate = fillet(&plate, &[p3(48.5, -5.25, 0.0)], 16.0).unwrap();
    let boss = cylinder(
        [14.388_009_991_673_611, -14.038_301_415_494_109, -24.0],
        [0.0, 0.0, 1.0],
        12.903_487_900_563_94,
        24.0,
    );
    let body = union(&plate, &boss);
    let cutter = block([-1.0, -11.0, -64.0], [26.796_894_836_538_296, 1.0, -24.0]);
    cut(&body, &cutter)
}

/// SolidCraft's `boss_chamfer_section`: the chamfer `d` of the boss's base edge, `d` along
/// the plate's front face (y = -10.5) and `d` round the boss's circle, a turn of `d / big`
/// (ruling D59, row `PF5783`; SolidCraft's and the pin's take the chord `d`, a turn of
/// `2 asin(d / 2 big)`: docs/12 `chamfer-section-chord-setback`). Its foot on
/// the plane and on the circle (in xy), and the area of its section between the plane, the
/// chamfer's line and the circle.
fn boss_chamfer_section(d: f64) -> ((f64, f64), (f64, f64), f64) {
    let (cx, cy, big, yp): (f64, f64, f64, f64) = (
        14.388_009_991_673_611,
        -14.038_301_415_494_109,
        12.903_487_900_563_94,
        -10.5,
    );
    let turn = d / big;
    let ex = cx + (big * big - (yp - cy) * (yp - cy)).sqrt();
    let from = fmath::atan2(yp - cy, ex - cx);
    let p = (ex + d, yp);
    let q = (
        cx + big * fmath::cos(from - turn),
        cy + big * fmath::sin(from - turn),
    );
    let triangle = 0.5 * ((p.0 - ex) * (q.1 - yp) - (q.0 - ex) * (p.1 - yp)).abs();
    (p, q, triangle - 0.5 * big * big * (turn - fmath::sin(turn)))
}

/// SolidCraft `blend.rs::a_concave_chamfer_runs_on_past_where_its_face_turns_into_a_round`:
/// the boss's base edge chamfered 5.75 reaches x 32.547 on the plate's front face, past x
/// 32.5 where the face's top edge turns into the r 16 corner. The pin's plain chamfer is
/// refused as too large and SolidCraft carries the face on; scx builds it plainly, one
/// solid, Full-clean, adding the chamfer's section over the boss's 24 less a sliver past the
/// corner's arc under 0.01 mm³ (SolidCraft's bound for the carried-on build).
#[test]
fn a_concave_chamfer_runs_on_past_where_its_face_turns_into_a_round() {
    let body = boss_on_rounded_plate();
    let pick = p3(26.796_894_836_538_296, -10.5, -12.0);
    let out = chamfer(&body, &[pick], 5.75).unwrap_or_else(|e| panic!("refused: {e}"));
    full_clean(&out, "5.75");
    assert_eq!(shells(&out), 1);
    let (_, _, area) = boss_chamfer_section(5.75);
    let short = 24.0 * area - (vol(&out) - vol(&body));
    assert!(
        (-1e-6..0.01).contains(&short),
        "short of the full section by {short}"
    );
}

/// SolidCraft's `boss_chamfer_sides_section`: the chamfer `plate` along the plate's front face
/// and `boss` round the boss's circle (a turn of `boss / big`, ruling D59; SolidCraft's takes
/// the chord), its section the triangle between the edge and
/// the two feet less the boss's segment cut off by the chord from the edge to the boss's foot.
/// Where the chamfer's line meets the circle before the foot, the sliver of the boss past the
/// chamfer's face is taken off (as the pin builds 5.5 and 12), so the section stays this.
fn boss_chamfer_sides_section(plate: f64, boss: f64) -> f64 {
    let (cx, cy, big, yp): (f64, f64, f64, f64) = (
        14.388_009_991_673_611,
        -14.038_301_415_494_109,
        12.903_487_900_563_94,
        -10.5,
    );
    let turn = boss / big;
    let ex = cx + (big * big - (yp - cy) * (yp - cy)).sqrt();
    let from = fmath::atan2(yp - cy, ex - cx);
    let q = (
        cx + big * fmath::cos(from - turn),
        cy + big * fmath::sin(from - turn),
    );
    let triangle = 0.5 * (plate * (q.1 - yp)).abs();
    triangle - 0.5 * big * big * (turn - fmath::sin(turn))
}

/// SolidCraft `eval.rs::a_two_distance_chamfer_failed_inside_the_blend_is_refused_with_the_scale_that_fits`
/// (SolidCraft gate 911 G1, row `PF4599`): the boss's base edge chamfered 5 along the plate and
/// 16 round the boss. The pin fails it inside the blend (1001); its line meets the boss before
/// its foot there. scx builds it, one solid, Full-clean, adding the chamfer's section over the
/// boss's 24 (its plate foot at x 31.8 stays short of the corner's round), the sliver of the
/// boss past its face taken off as SolidCraft's own re-truthed 6 and 12 takes it. SolidCraft's
/// expectation of a refusal is the test's, not scx's.
#[test]
fn a_two_distance_chamfer_whose_line_meets_the_boss_before_its_foot_builds() {
    use crate::sc::b3::{blend, edge_at, face_of, sides_ask};
    let body = boss_on_rounded_plate();
    let e = edge_at(&body, p3(26.796_894_836_538_296, -10.5, -12.0));
    let plate = face_of(&body, e, |s| matches!(s, Surface::Plane(_)));
    let out = blend(&body, &[sides_ask(vec![e], 5.0, 16.0, plate)])
        .unwrap_or_else(|e| panic!("refused: {e}"));
    full_clean(&out, "5 and 16");
    assert_eq!(shells(&out), 1);
    let want = 24.0 * boss_chamfer_sides_section(5.0, 16.0);
    let added = vol(&out) - vol(&body);
    assert!((added - want).abs() < 1e-6, "added {added} vs {want}");
}
