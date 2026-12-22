// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_plug_tests.rs`: a hole's walls taken off the plate and sewn to a cap at each
//! end, the fill then cut down to its depth, domed, or dished by a domed tool. Finding the hole
//! and its floor, and refusing the picks, are the app's.

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_local::{DomeRefusal, DomeShape, LocalError, LocalRefusal, Profile, dome, remove_faces};
use scx_planar::{Segment, Sense};
use scx_stitch::{Want, stitch};

use super::{cap, line, turn};
use crate::sc_b12::{
    all_faces, block, circle, cut, extrude_in, extrude_xy, face_at, faces_at, frame, mm, near, p2,
    patch_in, polygon, reach_box, sound, vol, with_cx,
};

/// The plate's thickness, its bottom on z = 0.
const T: f64 = 8.0;
const UP: [f64; 3] = [0.0, 0.0, 1.0];
const ROUND: f64 = 36.0 * PI;
const SLOT: f64 = 28.0 * 12.0 + ROUND;

fn plate(tools: &[Brep]) -> Brep {
    let whole = block([-30.0, -30.0, 0.0], [60.0, 60.0, T]);
    tools.iter().fold(whole, |b, t| cut(&b, t))
}

/// Turned about z through the points `(r, z)`.
fn profile(points: &[[f64; 2]]) -> Brep {
    turn([0.0; 3], UP, polygon(points))
}

/// Radius `r0` at `z0` to `r1` at `z1`.
fn cone([r0, z0]: [f64; 2], [r1, z1]: [f64; 2]) -> Brep {
    profile(&[[0.0, z0], [r0, z0], [r1, z1], [0.0, z1]])
}

fn frustum(h: f64, a: f64, b: f64) -> f64 {
    PI * h / 3.0 * (a * a + a * b + b * b)
}

/// A slot 40 long and 12 wide, its ends round.
fn stadium() -> Vec<Segment> {
    let end = |x: f64, y: f64| Segment::arc(p2(x, 0.0), p2(x, y), p2(x, -y), Sense::Forward);
    vec![
        line([-14.0, -6.0], [14.0, -6.0]),
        end(14.0, -6.0),
        line([14.0, 6.0], [-14.0, 6.0]),
        end(-14.0, 6.0),
    ]
}

/// The hole of `top` whose faces hold the points `walls`, filled: those faces alone, sewn to its
/// outlines on the bottom and on the top.
fn filled(top: &Brep, walls: &[[f64; 3]], low: Vec<Segment>, high: Vec<Segment>) -> Brep {
    let hole = faces_at(top, walls);
    let others: Vec<_> = all_faces(top)
        .into_iter()
        .filter(|f| !hole.contains(f))
        .collect();
    let walls = with_cx(|cx| remove_faces(top, &others, cx))
        .unwrap()
        .done
        .body;
    // SolidCraft caps the hole on its own edges: a circle about z starts where a turned wall's
    // seam meets it, on +y, so the sewn rim is one edge
    let start = if low.len() == 1 {
        [0.0, 1.0, 0.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let caps = [
        patch_in(&frame([0.0; 3], UP, start), low, Vec::new()),
        patch_in(&frame([0.0, 0.0, T], UP, start), high, Vec::new()),
    ];
    let sheets = [&walls, &caps[0], &caps[1]];
    with_cx(|cx| stitch(&sheets, Want::Solid, cx))
        .unwrap_or_else(|e| panic!("sew: {e:?}"))
        .done
        .body
}

/// `fill` below `depth`.
fn partly(fill: &Brep, depth: f64) -> Brep {
    cut(fill, &block([-50.0, -50.0, depth], [100.0, 100.0, 50.0]))
}

/// The dome of height `h` out of the flat face of `body` at `p`.
fn domed(body: &Brep, p: [f64; 3], h: f64, shape: Profile) -> Result<Brep, LocalError> {
    let face = face_at(body, p);
    with_cx(|cx| dome(body, face, mm(h), DomeShape::Outward(shape), cx)).map(|d| d.body)
}

/// `body` is one sound solid of volume `want`, from z = 0 to `top`.
fn is(case: &str, body: &Brep, want: f64, top: f64) {
    sound(case, body);
    near(case, vol(body), want, 1e-9);
    let (lo, hi) = reach_box(body);
    assert!(
        lo[2].abs() < 1e-9 && (hi[2] - top).abs() < 1e-9,
        "{case}: {lo:?} to {hi:?}"
    );
}

fn round_fill() -> Brep {
    let top = plate(&[cone([6.0, -1.0], [6.0, T + 1.0])]);
    filled(
        &top,
        &[[6.0, 0.0, 4.0]],
        circle([0.0; 2], 6.0),
        circle([0.0; 2], 6.0),
    )
}

fn slot_fill() -> Brep {
    let top = plate(&[extrude_xy(stadium(), -1.0, T + 1.0)]);
    let walls = [
        [0.0, 6.0, 4.0],
        [0.0, -6.0, 4.0],
        [20.0, 0.0, 4.0],
        [-20.0, 0.0, 4.0],
    ];
    filled(&top, &walls, stadium(), stadium())
}

/// `a_round_plug_fills_its_hole_flush...`, `a_slot_fills_flush_and_partly`, the L of
/// `an_l_shaped_slot_fills_flush_but_takes_no_dome` and
/// `a_part_with_chamfered_outer_edges_still_has_its_top`.
#[test]
fn a_hole_s_walls_sewn_to_two_caps_are_its_fill() {
    is("round", &round_fill(), ROUND * T, T);
    let slot = slot_fill();
    is("slot", &slot, SLOT * T, T);
    is("slot, half", &partly(&slot, 4.0), SLOT * 4.0, 4.0);

    let l = polygon(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 6.0],
        [6.0, 6.0],
        [6.0, 20.0],
        [0.0, 20.0],
    ]);
    let top = plate(&[extrude_xy(l.clone(), -1.0, T + 1.0)]);
    let walls = [
        [10.0, 0.0, 4.0],
        [20.0, 3.0, 4.0],
        [13.0, 6.0, 4.0],
        [6.0, 13.0, 4.0],
        [3.0, 20.0, 4.0],
        [0.0, 10.0, 4.0],
    ];
    let fill = filled(&top, &walls, l.clone(), l);
    is("L", &fill, 204.0 * T, T);
    // its middle lies outside it, so no dome stands on it
    let refused = domed(&fill, [3.0, 3.0, T], 1.0, Profile::Elliptical);
    assert!(
        matches!(
            refused,
            Err(LocalError::Refused(LocalRefusal::Dome(
                DomeRefusal::NotStar
            )))
        ),
        "{refused:?}"
    );

    let disc = profile(&[[0.0, 0.0], [30.0, 0.0], [30.0, 6.0], [28.0, T], [0.0, T]]);
    let top = cut(&disc, &cone([6.0, -1.0], [6.0, T + 1.0]));
    let rim = || circle([0.0; 2], 6.0);
    let fill = filled(&top, &[[6.0, 0.0, 4.0]], rim(), rim());
    is("chamfered plate", &fill, ROUND * T, T);
}

/// `a_countersunk_and_a_counterbored_hole...`, `a_counterbore_from_below...` and
/// `a_partial_fill_is_cut_where_the_hole_widens_past_the_part_s_bottom`.
#[test]
fn a_hole_that_widens_is_filled_by_its_own_walls() {
    let rim = |r: f64| circle([0.0; 2], r);
    let sunk = plate(&[cone([5.0, -1.0], [10.0, T + 1.0])]);
    let fill = filled(&sunk, &[[7.5, 0.0, 4.0]], rim(5.5), rim(9.5));
    is("countersunk", &fill, frustum(T, 5.5, 9.5), T);
    is(
        "countersunk, half",
        &partly(&fill, 4.0),
        frustum(4.0, 5.5, 7.5),
        4.0,
    );

    let through = cone([6.0, -1.0], [6.0, T + 1.0]);
    let bored = plate(&[through.clone(), cone([10.0, 5.0], [10.0, T + 1.0])]);
    let walls = [[6.0, 0.0, 2.0], [8.0, 0.0, 5.0], [10.0, 0.0, 6.5]];
    let fill = filled(&bored, &walls, rim(6.0), rim(10.0));
    is("counterbored", &fill, PI * (36.0 * 5.0 + 100.0 * 3.0), T);

    let under = plate(&[through, cone([10.0, -1.0], [10.0, 3.0])]);
    let walls = [[10.0, 0.0, 1.5], [8.0, 0.0, 3.0], [6.0, 0.0, 6.0]];
    let fill = filled(&under, &walls, rim(10.0), rim(6.0));
    let full = PI * (100.0 * 3.0 + 36.0 * 5.0);
    is("bored from below", &fill, full, T);
    is("in the bore", &partly(&fill, 2.0), PI * 200.0, 2.0);
    is("past the bore", &partly(&fill, 5.0), PI * 372.0, 5.0);
    let high = domed(&fill, [0.0, 0.0, T], 1.5, Profile::Spherical).unwrap();
    is("bored, domed", &high, full + cap(6.0, 1.5), T + 1.5);

    let part = profile(&[[0.0, 0.0], [10.0, 0.0], [30.0, T], [0.0, T]]);
    let wide = cut(&part, &cone([1.0, -0.5], [19.0, T + 0.5]));
    let fill = filled(&wide, &[[10.0, 0.0, 4.0]], rim(2.0), rim(18.0));
    is("wide", &fill, frustum(T, 2.0, 18.0), T);
    is(
        "wide, low",
        &partly(&fill, 2.0),
        frustum(2.0, 2.0, 6.0),
        2.0,
    );
}

/// `convex_and_concave_faces_add_and_take_the_dome`: on a circle the ball's cap or the half
/// ellipsoid, on the slot two thirds of its area times the height.
#[test]
fn a_fill_is_domed_out_and_dished_in() {
    let h = 1.5;
    let round = round_fill();
    let slot = slot_fill();
    let top = [0.0, 0.0, T];
    let out = |fill: &Brep, shape| domed(fill, top, h, shape).unwrap();
    // the tool stands on the fill's outline, its lower face domed down into the fill
    // of the same edges: its seam on the fill's, on +y
    let dished = |fill: &Brep, shape| {
        let on = frame(top, UP, [0.0, 1.0, 0.0]);
        let tool = extrude_in(&on, circle([0.0; 2], 6.0), Vec::new(), 0.0, T);
        cut(fill, &domed(&tool, top, h, shape).unwrap())
    };
    let (ball, bowl) = (cap(6.0, h), 2.0 / 3.0 * ROUND * h);
    let high = T + h;
    is(
        "ball out",
        &out(&round, Profile::Spherical),
        ROUND * T + ball,
        high,
    );
    is(
        "ball in",
        &dished(&round, Profile::Spherical),
        ROUND * T - ball,
        T,
    );
    is(
        "ellipsoid in",
        &dished(&round, Profile::Elliptical),
        ROUND * T - bowl,
        T,
    );
    is(
        "slot out",
        &out(&slot, Profile::Elliptical),
        SLOT * T + 2.0 / 3.0 * SLOT * h,
        high,
    );
}

/// The dish of `a_fill_is_domed_out_and_dished_in`, the tool's seam a quarter turn from the
/// fill's: the ball's builds, the half ellipsoid's does not.
#[test]
#[ignore = "PF6612: refused NonManifold, an ellipsoid whose rim is the fill's, their seams apart"]
fn a_dish_s_seam_may_stand_apart_from_the_fill_s() {
    let (h, top) = (1.5, [0.0, 0.0, T]);
    let tool = extrude_xy(circle([0.0; 2], 6.0), T, 2.0 * T);
    for (shape, bowl) in [
        (Profile::Spherical, cap(6.0, h)),
        (Profile::Elliptical, 2.0 / 3.0 * ROUND * h),
    ] {
        let dish = cut(&round_fill(), &domed(&tool, top, h, shape).unwrap());
        is("seams apart", &dish, ROUND * T - bowl, T);
    }
}
