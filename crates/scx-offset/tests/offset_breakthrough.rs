// Written for solidcorex. Apache-2.0.
//! A pocket or cavity grown by Offset Face until it breaks out through a wall it does not
//! share an edge with (the pin's #32905, `offset_executive/breakthrough.rs`, its test
//! `issue_32412_offset_face_ball_pocket_and_cavity_breakthrough` in `solidcore-ops`
//! `offset_surface.rs`): the wall opens cleanly, as the Boolean cut of the block by the ball at
//! the final radius does, never closed with the ball standing out of the solid.
//!
//! Each case is the pin test's own: a 45 x 28 x 22 block less a ball about (9, 10, 20) whose
//! top is already open (the top plane is 2 from the centre) and whose side wall y = 14 lies 4
//! from it; a 30 x 30 x 10 block with a closed ball cavity about (0, 0, 5), its top and bottom 5
//! from the centre; the pocket on the other sides, a cavity breaking through the top only, an
//! untouched second cavity, and a pocket through a cylinder's curved wall. The volume is the
//! closed form where the caps do not overlap (`R^2 <= 20` for the pocket), else the Boolean at
//! the final radius, as the pin's test takes it.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_offset::{Join, offset_faces};

use crate::sc_b11::{block, cut, cylinder, face_at, mm, sound, sphere, vol, with_cx};

/// The volume of the cap of height `h` of a ball of radius `r` (0 for no cap).
fn cap(r: f64, h: f64) -> f64 {
    if h <= 0.0 {
        0.0
    } else {
        PI * h * h * (3.0 * r - h) / 3.0
    }
}

/// The 45 x 28 x 22 block of the pocket cases.
fn tall() -> Brep {
    block([-22.5, -14.0, 0.0], [45.0, 28.0, 22.0])
}

/// The 30 x 30 x 10 block of the cavity cases.
fn flat() -> Brep {
    block([-15.0, -15.0, 0.0], [30.0, 30.0, 10.0])
}

/// The tall block less the ball of radius `r` about `c`, whose caps past the top (2 from the
/// centre) and one side (4 from it) are cut off: the closed form, where those caps do not
/// overlap.
fn pocket_closed_form(r: f64) -> f64 {
    45.0 * 28.0 * 22.0 - (4.0 / 3.0 * PI * (r * r * r) - cap(r, r - 2.0) - cap(r, r - 4.0))
}

/// `body` with the ball face through `pick` moved by `d` (negative grows the hole), Full clean
/// as a solid, and its volume.
fn grown(case: &str, body: &Brep, pick: [f64; 3], d: f64) -> (Brep, f64) {
    let face = face_at(body, pick);
    let moved = with_cx(|cx| offset_faces(body, &[(face, mm(d))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .body;
    sound(case, &moved);
    let v = vol(&moved);
    (moved, v)
}

fn assert_vol(case: &str, got: f64, want: f64) {
    assert!(
        got.is_finite() && (got - want).abs() <= 1e-4,
        "{case}: volume {got} vs {want}"
    );
}

/// Part 1: the pocket about (9, 10, 20) of radius `r0` moved by `d`.
fn pocket(case: &str, r0: f64, d: f64) -> (Brep, f64) {
    let c = [9.0, 10.0, 20.0];
    let body = cut(&tall(), &sphere(c, r0));
    let (moved, got) = grown(case, &body, [c[0], c[1], c[2] - r0], d);
    let r = r0 - d;
    let want = if r * r <= 20.0 {
        pocket_closed_form(r)
    } else {
        vol(&cut(&tall(), &sphere(c, r)))
    };
    assert_vol(case, got, want);
    (moved, got)
}

/// Grown to 4.0 the pocket is tangent to the side wall: it touches the wall at one point.
#[test]
fn a_pocket_grown_to_touch_the_side_wall() {
    pocket("pocket R3.8 d=-0.2", 3.8, -0.2);
}

#[test]
fn a_pocket_grown_just_past_the_side_wall_opens_it() {
    pocket("pocket R3.8 d=-0.25", 3.8, -0.25);
}

/// The pocket grown through the side wall, then a slot 0.2 wide cut along that wall: the
/// slot takes the exact slice the Boolean takes from the block 27.9 deep less the ball.
#[test]
fn a_pocket_grown_through_the_side_wall_then_slotted() {
    let case = "pocket R3.8 d=-0.4";
    let (moved, before) = pocket(case, 3.8, -0.4);
    let want = vol(&cut(
        &block([-22.5, -14.0, 0.0], [45.0, 27.9, 22.0]),
        &sphere([9.0, 10.0, 20.0], 4.2),
    ));
    let slotted = cut(&moved, &block([-25.0, 13.9, -1.0], [50.0, 0.2, 24.0]));
    sound("slot", &slotted);
    let got = vol(&slotted);
    assert_vol("slot", got, want);
    assert!(got < before - 50.0, "slot took {}", before - got);
}

#[test]
fn a_larger_pocket_grown_through_the_side_wall() {
    pocket("pocket R3.9 d=-0.2", 3.9, -0.2);
}

/// Grown to 4.6 and 4.9 the caps over the top and the side overlap: the Boolean's volume.
#[test]
fn a_pocket_grown_until_its_openings_meet() {
    pocket("pocket R3.8 d=-0.8", 3.8, -0.8);
    pocket("pocket R3.8 d=-1.1", 3.8, -1.1);
}

/// Part 2: the closed cavity of radius 4.8 about (0, 0, 5) moved by `d`; past 5 it opens
/// through the top and the bottom.
fn cavity(case: &str, d: f64) {
    let (c, r0) = ([0.0, 0.0, 5.0], 4.8);
    let body = cut(&flat(), &sphere(c, r0));
    let (_, got) = grown(case, &body, [c[0], c[1], c[2] - r0], d);
    let r = r0 - d;
    let want = 30.0 * 30.0 * 10.0 - (4.0 / 3.0 * PI * (r * r * r) - 2.0 * cap(r, r - 5.0));
    assert_vol(case, got, want);
}

#[test]
fn a_cavity_grown_short_of_its_walls_stays_closed() {
    cavity("cavity R4.8 d=-0.1", -0.1);
}

#[test]
fn a_cavity_grown_through_top_and_bottom_opens_both() {
    cavity("cavity R4.8 d=-0.3", -0.3);
    cavity("cavity R4.8 d=-1.0", -1.0);
}

/// Part 3: the pocket of radius 3.8 about `c`, 4 from one side wall and 2 from the top,
/// moved by -0.4.
fn pocket_at(case: &str, c: [f64; 3]) {
    let body = cut(&tall(), &sphere(c, 3.8));
    let (_, got) = grown(case, &body, [c[0], c[1], c[2] - 3.8], -0.4);
    assert_vol(case, got, pocket_closed_form(4.2));
}

#[test]
fn a_pocket_grown_through_the_other_side_walls() {
    pocket_at("pocket -Y side", [9.0, -10.0, 20.0]);
    pocket_at("pocket +X side", [18.5, 0.0, 20.0]);
    pocket_at("pocket -X side", [-18.5, 0.0, 20.0]);
}

/// A closed cavity of radius 3.8 about (0, 0, 6) grown by 0.5 breaks through the top only.
#[test]
fn a_cavity_grown_through_the_top_only() {
    let (c, r0, d) = ([0.0, 0.0, 6.0], 3.8, -0.5);
    let case = "cavity single-side top";
    let body = cut(&flat(), &sphere(c, r0));
    let (_, got) = grown(case, &body, [c[0], c[1], c[2] - r0], d);
    let r = r0 - d;
    assert_vol(
        case,
        got,
        30.0 * 30.0 * 10.0 - (4.0 / 3.0 * PI * (r * r * r) - cap(r, r - 4.0)),
    );
}

/// The pocket grown through the side wall leaves a second, untouched cavity as it was.
#[test]
fn a_pocket_grown_through_beside_an_untouched_cavity() {
    let case = "untouched cavity + breakthrough pocket";
    let c = [9.0, 10.0, 20.0];
    let body = cut(
        &cut(&tall(), &sphere(c, 3.8)),
        &sphere([-10.0, -4.0, 10.0], 3.0),
    );
    let (_, got) = grown(case, &body, [c[0], c[1], c[2] - 3.8], -0.4);
    assert_vol(case, got, pocket_closed_form(4.2) - 4.0 / 3.0 * PI * 27.0);
}

/// A pocket of radius 3.8 about (11, 0, 18) in a cylinder of radius 15 and height 20, grown
/// by 0.4 through the curved wall (4 from the centre) and the top (2 from it).
#[test]
fn a_pocket_grown_through_a_curved_wall() {
    let case = "pocket through curved cylinder wall";
    let c = [11.0, 0.0, 18.0];
    let rod = || cylinder([0.0; 3], [0.0, 0.0, 1.0], 15.0, 20.0);
    let body = cut(&rod(), &sphere(c, 3.8));
    let (_, got) = grown(case, &body, [c[0], c[1], c[2] - 3.8], -0.4);
    assert_vol(case, got, vol(&cut(&rod(), &sphere(c, 4.2))));
}

/// The grown ball's face in the result is named as the offset of the face asked (its
/// lineage runs through the filled body and the hole's own offset).
#[test]
fn the_opened_pocket_names_its_ball_as_the_offset_of_the_face_asked() {
    let c = [9.0, 10.0, 20.0];
    let body = cut(&tall(), &sphere(c, 3.8));
    let face = face_at(&body, [c[0], c[1], c[2] - 3.8]);
    let done = with_cx(|cx| offset_faces(&body, &[(face, mm(-0.4))], Join::Extend, cx)).unwrap();
    let named = done.body.faces().any(|f| {
        matches!(f.surface(), scx_surface::Surface::Sphere(_))
            && done.changes.faces.origins(f.id()).is_some_and(|os| {
                os.iter()
                    .any(|&o| o == scx_brep::Origin::Offset(scx_brep::Entity::Face(face)))
            })
    });
    assert!(named, "{:?}", done.changes.faces);
}

/// A direct edit of the pocket's ball opens the wall as the offset does, and keeps the ball
/// followed as the face asked.
#[test]
fn a_direct_edit_of_the_pocket_opens_the_side_wall() {
    let c = [9.0, 10.0, 20.0];
    let body = cut(&tall(), &sphere(c, 3.8));
    let face = face_at(&body, [c[0], c[1], c[2] - 3.8]);
    let by = scx_local::Motion::Offset(mm(-0.4));
    let done = with_cx(|cx| scx_offset::direct::move_faces(&body, &[face], by, cx)).unwrap();
    sound("direct pocket", &done.body);
    assert_vol("direct pocket", vol(&done.body), pocket_closed_form(4.2));
    assert_eq!(done.changes.faces.kept(face).len(), 1);
}

/// Two through holes widen through the same side of a plate in one offset. The
/// gate sees the holes cross the top and bottom outlines before it asks pairs
/// of walls. The third hole, away from the edge, stays at its original radius.
#[test]
fn through_holes_open_together_at_the_edge() {
    use crate::sc_b11::{at, circle, extrude_in, polygon};
    use scx_num::fmath::acos;

    let rim = polygon(&[[0., 0.], [8., 0.], [8., 4.], [0., 4.]]);
    let holes = [[0.4, 1.], [0.4, 3.], [5., 2.]]
        .map(|c| circle(c, 0.3))
        .to_vec();
    let plate = extrude_in(&at([0.; 3]), rim, holes, 0., 2.);
    let walls = [1., 3.].map(|y| face_at(&plate, [0.4, y + 0.3, 1.]));
    let grow = |d: f64| {
        let asks = walls.map(|f| (f, mm(-d)));
        with_cx(|cx| offset_faces(&plate, &asks, Join::Extend, cx))
    };
    assert!(matches!(
        grow(0.1),
        Err(scx_offset::OffsetError::WallsTouch { .. })
    ));
    let done = grow(0.2).unwrap();
    let opened = done.body;
    // Each wall's offset is a cylinder of the result: the wall kept in place (the walls cut
    // where they pass through the side, the pin's `cut_passing_walls`, PF5721) or a face
    // made from it.
    for wall in walls {
        let origin = scx_brep::Origin::Offset(scx_brep::Entity::Face(wall));
        assert!(opened.faces().any(|f| {
            matches!(f.surface(), scx_surface::Surface::Cylinder(_))
                && (f.id() == wall
                    || done
                        .changes
                        .faces
                        .origins(f.id())
                        .is_some_and(|os| os.contains(origin)))
        }));
    }
    sound("two holes through the side", &opened);
    let (r, x) = (0.5_f64, 0.4_f64);
    let inside = r * r * acos(-x / r) + x * (r * r - x * x).sqrt();
    let expected = 2. * (32. - 2. * inside - PI * 0.3 * 0.3);
    assert!((vol(&opened) - expected).abs() < 1e-9);
}
