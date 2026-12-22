// Written for solidcorex. Apache-2.0.
//! `delete_faces` where every neighbour of the gap loses its whole outer loop, and the reach that
//! closures of three or more neighbours, or of one run on to its pole, are held to, from plain
//! values.
//!
//! - The cube of 40 less what lies past a ball of 25 about its middle: the ball's one face holds
//!   the six flats apart, each a disc of radius `sqrt(25^2 - 20^2) = 15`. Deleted, the flats run
//!   on to the cube again, `20 sqrt(2) - 15 = 13.28` past the disc at a corner.
//! - The cube of 40 with every edge cut back by 8 at 45 degrees. Deleted, the cube again; a
//!   post that ends in the corner the cuts took off, away from every new edge, is met. Each
//!   flat's corner runs on `8 sqrt(2)`.
//! - The cube of 40 halved across its diagonal, `x + y + z = 60`: the one cut meets all six
//!   flats. Deleted, three flats run on from a corner cut off along `u + v = 60` to that corner,
//!   `10 sqrt(2)`, and three from the triangle `u + v <= 20` to the far corner, `30 sqrt(2)`.
//! - The cube of 40 with a pocket of 30 whose floor's edges are cut back by 3: each wall runs on
//!   3, the floor `3 sqrt(2)` at its corners.
//! - The ball of 25 cut flat at `z = 20`, a rim of radius 15: the ball runs on to its pole,
//!   `sqrt(15^2 + 5^2)` from the rim.
//! - Gains farthest from the old face away from every new edge (t2 1221zzUZ): the cube of 40 with
//!   edges cut back by 2 and a pocket 20 wide open to one cut through a channel 2 wide, whose
//!   middle is 10 from the rim; a keyhole of radius 8 through a plate, 8; the ball of 25 cut flat
//!   at 15 from its middle on a slant, `sqrt(20^2 + 10^2)` to the point over the flat.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};
use std::collections::BTreeMap;

use common::{mm, rel, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, FaceId};
use scx_check::{Class, Scope};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, delete_faces, delete_faces_within};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn full_clean(b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.is_clean(), "{report:?}");
}

/// The block from `lo` to `hi`.
fn between(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    with_cx(|cx| scx_make::block(&at, size, cx)).unwrap().body
}

fn of(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

fn faces_where(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn within(b: &Brep, faces: &[FaceId], given: &[(FaceId, f64)]) -> Result<Brep, LocalError> {
    let reach: BTreeMap<_, _> = given.iter().map(|&(f, l)| (f, mm(l))).collect();
    with_cx(|cx| delete_faces_within(b, faces, &reach, cx)).map(|d| d.body)
}

fn ball_and_flats() -> (Brep, Vec<FaceId>, Vec<FaceId>) {
    let ball = with_cx(|cx| scx_make::sphere(&Frame::WORLD, mm(25.0), cx))
        .unwrap()
        .body;
    let b = of(&between([-20.0; 3], [20.0; 3]), &ball, BooleanOp::Intersect);
    let round = faces_where(&b, |s| matches!(s, Surface::Sphere(_)));
    let flats = faces_where(&b, |s| matches!(s, Surface::Plane(_)));
    assert_eq!((round.len(), flats.len()), (1, 6));
    (b, round, flats)
}

#[test]
fn a_ball_off_a_cube_gives_the_cube() {
    let (b, round, _) = ball_and_flats();
    let out = with_cx(|cx| delete_faces(&b, &round, cx)).unwrap().body;
    full_clean(&out);
    assert_eq!(out.faces().count(), 6);
    assert!(rel(vol(&out), 64_000.0) <= 1e-9);
    // No limit given is no limit.
    assert!(rel(vol(&within(&b, &round, &[]).unwrap()), 64_000.0) <= 1e-9);
}

/// `faces` delete to a clean solid of volume `want` with each face of `need` (with how far it
/// must grow) held to a little more than that, all at once and alone; held to a little less,
/// each alone is refused, naming what it needs, which builds when asked for as it is named.
fn held(b: &Brep, faces: &[FaceId], need: &[(FaceId, f64)], want: f64) {
    let slack = 1e-3;
    let builds = |given: &[(FaceId, f64)]| {
        let out = within(b, faces, given).unwrap();
        full_clean(&out);
        assert!(rel(vol(&out), want) <= 1e-9, "{given:?}: {}", vol(&out));
    };
    let supports = |given: &[(FaceId, f64)]| match within(b, faces, given) {
        Err(LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
            supports,
            ..
        }))) => supports,
        other => panic!("{given:?}: {other:?}"),
    };
    let enough: Vec<_> = need.iter().map(|&(f, l)| (f, l + slack)).collect();
    builds(&[]);
    builds(&enough);
    for &(f, l) in need {
        builds(&[(f, l + slack)]);
        let said = supports(&[(f, l - slack)]);
        assert_eq!(said.len(), 1);
        assert_eq!((said[0].face, said[0].available), (f, Some(mm(l - slack))));
        let named = said[0].sufficient.mm();
        assert!((l - 1e-9..=l + 1e-4).contains(&named), "{named} for {l}");
        // What it names is enough.
        builds(&[(f, named)]);
        // One short among enough is refused all the same.
        let mixed: Vec<_> = enough
            .iter()
            .map(|&(g, e)| (g, if g == f { l - slack } else { e }))
            .collect();
        assert_eq!(supports(&mixed).len(), need.len());
    }
    let all: Vec<_> = need.iter().map(|&(f, _)| (f, 0.1)).collect();
    let said = supports(&all);
    assert_eq!(said.len(), need.len());
    let named: Vec<_> = said.iter().map(|s| (s.face, s.sufficient.mm())).collect();
    builds(&named);
}

/// What of `b` lies on the side of the plane through `p` that `n` points away from.
fn cut_off(b: &Brep, p: [f64; 3], n: Vec3) -> Brep {
    let n = n * (1.0 / n.length());
    let across = if n.z.abs() < 0.9 { Vec3::Z } else { Vec3::X };
    let x = n.cross(across);
    let x = x * (1.0 / x.length());
    let corner = Point3::new(p[0], p[1], p[2]) - x * 100.0 - n.cross(x) * 100.0;
    let at = Frame::new(corner, n, x).unwrap();
    let slab = with_cx(|cx| scx_make::block(&at, [200.0, 200.0, 100.0].map(mm), cx))
        .unwrap()
        .body;
    of(b, &slab, BooleanOp::Subtract)
}

/// The faces of `b` on a plane square to no axis.
fn slanted(b: &Brep) -> Vec<FaceId> {
    faces_where(b, |s| match s {
        Surface::Plane(p) => {
            let n = p.frame().z();
            [n.x, n.y, n.z].iter().all(|c| c.abs() < 0.9)
        }
        _ => false,
    })
}

/// The plane faces of `b` square to an axis, each with its axis and its height along it.
fn square(b: &Brep) -> Vec<(FaceId, usize, f64)> {
    b.faces()
        .filter_map(|f| {
            let Surface::Plane(p) = f.surface() else {
                return None;
            };
            let (n, o) = (p.frame().z(), p.frame().origin());
            let axis = [n.x, n.y, n.z].iter().position(|c| c.abs() > 0.99)?;
            Some((f.id(), axis, [o.x, o.y, o.z][axis]))
        })
        .collect()
}

#[test]
fn a_ball_off_a_cube_keeps_to_the_reach_given() {
    let (b, round, flats) = ball_and_flats();
    let need: Vec<_> = flats.iter().map(|&f| (f, 20.0 * SQRT_2 - 15.0)).collect();
    held(&b, &round, &need, 64_000.0);
}

#[test]
fn a_cube_past_its_cut_edges_keeps_to_the_reach_given() {
    let b = cut_cube();
    let need: Vec<_> = square(&b)
        .into_iter()
        .map(|(f, ..)| (f, 8.0 * SQRT_2))
        .collect();
    assert_eq!(need.len(), 6);
    held(&b, &slanted(&b), &need, 64_000.0);
}

#[test]
fn half_a_cube_keeps_to_the_reach_given() {
    let b = cut_off(
        &between([0.0; 3], [40.0; 3]),
        [20.0; 3],
        Vec3::X + Vec3::Y + Vec3::Z,
    );
    assert!(rel(vol(&b), 32_000.0) <= 1e-9);
    let need: Vec<_> = square(&b)
        .into_iter()
        .map(|(f, _, at)| (f, if at < 1.0 { 10.0 } else { 30.0 } * SQRT_2))
        .collect();
    assert_eq!(need.len(), 6);
    let cut = slanted(&b);
    assert_eq!(cut.len(), 1);
    held(&b, &cut, &need, 64_000.0);
}

#[test]
fn a_pocket_s_walls_and_floor_keep_to_the_reach_given() {
    let mut pocket = between([5.0, 5.0, 10.0], [35.0, 35.0, 50.0]);
    for (x, y, n) in [
        (8.0, 20.0, -Vec3::X),
        (32.0, 20.0, Vec3::X),
        (20.0, 8.0, -Vec3::Y),
        (20.0, 32.0, Vec3::Y),
    ] {
        pocket = cut_off(&pocket, [x, y, 10.0], n - Vec3::Z);
    }
    let b = of(&between([0.0; 3], [40.0; 3]), &pocket, BooleanOp::Subtract);
    let need: Vec<_> = square(&b)
        .into_iter()
        .filter_map(|(f, axis, at)| match axis {
            2 if (at - 10.0).abs() < 1e-9 => Some((f, 3.0 * SQRT_2)),
            0 | 1 if (4.0..36.0).contains(&at) => Some((f, 3.0)),
            _ => None,
        })
        .collect();
    assert_eq!(need.len(), 5);
    let cuts = slanted(&b);
    assert_eq!(cuts.len(), 4);
    held(&b, &cuts, &need, 64_000.0 - 27_000.0);
}

#[test]
fn a_ball_past_its_flat_keeps_to_the_reach_given() {
    let ball = with_cx(|cx| scx_make::sphere(&Frame::WORLD, mm(25.0), cx))
        .unwrap()
        .body;
    let b = cut_off(&ball, [0.0, 0.0, 20.0], Vec3::Z);
    let flat = faces_where(&b, |s| matches!(s, Surface::Plane(_)));
    let round = faces_where(&b, |s| matches!(s, Surface::Sphere(_)));
    assert_eq!((flat.len(), round.len()), (1, 1));
    held(
        &b,
        &flat,
        &[(round[0], 250.0_f64.sqrt())],
        4.0 / 3.0 * PI * 15_625.0,
    );
}

/// The cube of 40 from the origin with its twelve edges cut back by 8.
fn cut_cube() -> Brep {
    cut_cube_to(32.0)
}

/// The cube of 40 from the origin with its twelve edges cut back to `|x| + |y| <= across` about
/// the middle, by `40 - across`.
fn cut_cube_to(across: f64) -> Brep {
    let mut b = between([0.0; 3], [40.0; 3]);
    let half = across * FRAC_1_SQRT_2;
    for (z, x, y) in [
        (Vec3::Z, Vec3::X, Vec3::Y),
        (Vec3::X, Vec3::Y, Vec3::Z),
        (Vec3::Y, Vec3::Z, Vec3::X),
    ] {
        // |x| + |y| <= across about the middle: a square prism turned by 45 degrees.
        let (p, q) = ((x + y) * FRAC_1_SQRT_2, (y - x) * FRAC_1_SQRT_2);
        let corner = Point3::new(20.0, 20.0, 20.0) - p * half - q * half - z * 30.0;
        let at = Frame::new(corner, z, p).unwrap();
        let size = [across * SQRT_2, across * SQRT_2, 60.0].map(mm);
        let prism = with_cx(|cx| scx_make::block(&at, size, cx)).unwrap().body;
        b = of(&b, &prism, BooleanOp::Intersect);
    }
    b
}

/// [`cut_cube`] and a gallows on its far side whose post comes down to height `z` over the cut at
/// `x = 0`, `z = 40`: `x` 1.5 to 3.5, where the cut face is at most 35.5 high. Its parts differ in width, so no face spans two.
fn cut_cube_under_a_post(z: f64) -> (Brep, Vec<FaceId>) {
    let mut b = cut_cube();
    for (lo, hi) in [
        ([35.0, 18.0, 18.0], [60.0, 22.0, 22.0]),
        ([56.0, 17.0, 18.0], [60.0, 23.0, 60.0]),
        ([1.5, 18.0, 56.0], [60.0, 22.0, 60.0]),
        ([1.5, 19.0, z], [3.5, 21.0, 60.0]),
    ] {
        b = of(&b, &between(lo, hi), BooleanOp::Union);
    }
    let cuts = slanted(&b);
    assert_eq!(cuts.len(), 12);
    (b, cuts)
}

#[test]
fn a_post_in_the_corner_a_cut_took_off_is_met() {
    // Clear of the cube by 1: the cube, and the gallows past it.
    let (b, cuts) = cut_cube_under_a_post(41.0);
    let out = with_cx(|cx| delete_faces(&b, &cuts, cx)).unwrap().body;
    full_clean(&out);
    let gallows = 20.0 * 16.0 + (4.0 * 6.0 * 42.0 - 64.0) + 54.5 * 16.0 + 2.0 * 2.0 * 15.0;
    assert!(rel(vol(&out), 64_000.0 + gallows) <= 1e-9, "{}", vol(&out));
    // Three into the cube's corner, over the cut and 1.5 from the new edge.
    let (b, cuts) = cut_cube_under_a_post(37.0);
    let e = with_cx(|cx| delete_faces(&b, &cuts, cx)).unwrap_err();
    let said = format!("{e:?}");
    assert!(
        said.contains("PatchIntersectsFace") || said.contains("MeetsOtherFaces"),
        "{said}"
    );
}

#[test]
fn a_pocket_with_a_narrow_mouth_needs_the_reach_to_its_middle() {
    let mut b = cut_cube_to(38.0);
    for (lo, hi) in [
        ([10.0, 10.0, 37.0], [30.0, 30.0, 45.0]),
        ([19.0, 0.5, 39.5], [21.0, 15.0, 44.0]),
    ] {
        b = of(&b, &between(lo, hi), BooleanOp::Subtract);
    }
    let outer: Vec<_> = square(&b)
        .into_iter()
        .filter(|&(f, axis, at)| {
            // The cube's own six: the pocket's walls and floors lie inside it.
            let own = b.face(f).unwrap().bounding_box().unwrap();
            let size = own.size();
            (at.abs() < 1e-9 || (at - 40.0).abs() < 1e-9)
                && [size.x, size.y, size.z]
                    .iter()
                    .enumerate()
                    .all(|(i, s)| i == axis || *s > 30.0)
        })
        .collect();
    assert_eq!(outer.len(), 6);
    let top = outer.iter().find(|o| o.1 == 2 && o.2 > 1.0).unwrap().0;
    let gone: Vec<_> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| outer.iter().all(|o| o.0 != *f))
        .collect();
    // Its new edges alone need 2 sqrt(2), at the cube's corners.
    for short in [1.0, 2.828_427_124_746_195, 3.0] {
        assert!(within(&b, &gone, &[(top, short)]).is_err(), "{short}");
    }
    held(&b, &gone, &[(top, 10.0)], 64_000.0);
}

#[test]
fn a_keyhole_needs_the_reach_to_its_middle() {
    let at = Frame::new(Point3::new(20.0, 15.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let hole = with_cx(|cx| scx_make::cylinder(&at, mm(8.0), mm(20.0), cx))
        .unwrap()
        .body;
    let mut b = between([0.0; 3], [40.0, 40.0, 10.0]);
    b = of(&b, &hole, BooleanOp::Subtract);
    let slot = between([19.0, -5.0, -5.0], [21.0, 15.0, 15.0]);
    b = of(&b, &slot, BooleanOp::Subtract);
    let walls: Vec<_> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let (n, x) = (p.frame().z(), p.frame().origin().x);
                n.x.abs() > 0.9 && (10.0..30.0).contains(&x)
            }
            _ => true,
        })
        .map(scx_brep::Face::id)
        .collect();
    let top = square(&b)
        .into_iter()
        .find(|o| o.1 == 2 && (o.2 - 10.0).abs() < 1e-9)
        .unwrap()
        .0;
    held(&b, &walls, &[(top, 8.0)], 16_000.0);
}

#[test]
fn a_ball_past_a_slanted_flat_needs_the_reach_to_the_point_over_it() {
    let ball = with_cx(|cx| scx_make::sphere(&Frame::WORLD, mm(25.0), cx))
        .unwrap()
        .body;
    // The flat's middle on either side of the ball's seam: the seam ends near the pole on one, far
    // from it on the other, and the cap is the same.
    for x in [-0.6, 0.6] {
        let b = cut_off(&ball, [0.0, 0.0, 18.75], Vec3::new(x, 0.0, 0.8));
        let flat = faces_where(&b, |s| matches!(s, Surface::Plane(_)));
        let round = faces_where(&b, |s| matches!(s, Surface::Sphere(_)));
        assert_eq!((flat.len(), round.len()), (1, 1));
        held(
            &b,
            &flat,
            &[(round[0], 500.0_f64.sqrt())],
            4.0 / 3.0 * PI * 15_625.0,
        );
    }
}

/// Two corners cut off the cube of 40 at the middles of its edges: the cuts touch at one vertex, so
/// they come off in turn, and the two faces both grow are held to their reach over the two together.
#[test]
fn faces_grown_by_two_cuts_that_touch_keep_to_the_reach_given() {
    let mut b = between([0.0; 3], [40.0; 3]);
    b = cut_off(&b, [20.0, 0.0, 40.0], -Vec3::X - Vec3::Y + Vec3::Z);
    b = cut_off(&b, [20.0, 0.0, 40.0], Vec3::X - Vec3::Y + Vec3::Z);
    let cuts = slanted(&b);
    assert_eq!(cuts.len(), 2);
    let need: Vec<_> = square(&b)
        .into_iter()
        .filter(|&(_, axis, at)| (axis == 2 && at > 39.0) || (axis == 1 && at.abs() < 1e-9))
        .map(|(f, ..)| (f, 10.0 * SQRT_2))
        .collect();
    assert_eq!(need.len(), 2);
    held(&b, &cuts, &need, 64_000.0);
}

/// The check of what the two cuts grow together draws on what taking them off left of the budget,
/// and counts: any limit short of the whole runs out.
#[test]
fn the_check_over_two_cuts_that_touch_draws_on_the_same_budget() {
    let mut b = between([0.0; 3], [40.0; 3]);
    b = cut_off(&b, [20.0, 0.0, 40.0], -Vec3::X - Vec3::Y + Vec3::Z);
    b = cut_off(&b, [20.0, 0.0, 40.0], Vec3::X - Vec3::Y + Vec3::Z);
    let cuts = slanted(&b);
    let reach: BTreeMap<_, _> = square(&b)
        .into_iter()
        .filter(|&(_, axis, at)| (axis == 2 && at > 39.0) || (axis == 1 && at.abs() < 1e-9))
        .map(|(f, ..)| (f, mm(10.0 * SQRT_2 + 1e-3)))
        .collect();
    assert_eq!(reach.len(), 2);
    let run = |reach: &BTreeMap<_, _>, limit| {
        let mut budget = Budget::new(limit);
        let out =
            with_cx(|cx| cx.metered(&mut budget, |cx| delete_faces_within(&b, &cuts, reach, cx)));
        (out.map(|d| d.body), budget.used())
    };
    let (plain, groups) = run(&BTreeMap::new(), u64::MAX);
    let (whole, full) = run(&reach, u64::MAX);
    assert!(plain.unwrap().same_content(&whole.unwrap()));
    assert!(groups < full, "{groups} {full}");
    let (exact, used) = run(&reach, full);
    assert!(exact.is_ok(), "{exact:?}");
    assert_eq!(used, full);
    for limit in [groups, groups.midpoint(full), full - 1] {
        let (out, used) = run(&reach, limit);
        let e = out.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {full}: {e}");
        assert!(used > limit, "{used} {limit}");
    }
}

/// A groove round a shaft of 10 whose sides lean apart, `z = +-(5 + 0.3 x)`: 4 wide on one side, 16
/// on the other, where the wall's middle is 8 from either rim. The rims' vertices, on the shaft's
/// seam, stand where it is narrow or wide; what the wall needs is the same.
#[test]
fn a_groove_of_uneven_width_needs_the_reach_across_its_widest() {
    for x in [-Vec3::X, Vec3::X] {
        let at = Frame::new(Point3::new(0.0, 0.0, -30.0), Vec3::Z, x).unwrap();
        let shaft = |r| {
            with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(60.0), cx))
                .unwrap()
                .body
        };
        let mut groove = between([-20.0; 3], [20.0; 3]);
        groove = cut_off(&groove, [0.0, 0.0, 5.0], Vec3::new(-0.3, 0.0, 1.0));
        groove = cut_off(&groove, [0.0, 0.0, -5.0], Vec3::new(-0.3, 0.0, -1.0));
        let ring = of(&groove, &shaft(6.0), BooleanOp::Subtract);
        let b = of(&shaft(10.0), &ring, BooleanOp::Subtract);
        let walls: Vec<_> = faces_where(
            &b,
            |s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - 10.0).abs() < 1e-9),
        );
        assert_eq!(walls.len(), 2);
        let gone = faces_where(&b, |s| match s {
            Surface::Cylinder(c) => c.radius().mm() < 9.0,
            Surface::Plane(p) => p.frame().z().x.abs() > 0.1,
            _ => false,
        });
        assert_eq!(gone.len(), 3);
        let whole = PI * 100.0 * 60.0;
        let built = |given: &[(FaceId, f64)]| {
            let out = within(&b, &gone, given).unwrap();
            full_clean(&out);
            assert!(rel(vol(&out), whole) <= 1e-9, "{given:?}: {}", vol(&out));
        };
        let both = |l: f64| walls.iter().map(|&f| (f, l)).collect::<Vec<_>>();
        // Enough at the narrow side (2) and half across the wide one (8) less a little.
        for short in [2.5, 5.0, 8.0 - 1e-3] {
            let e = within(&b, &gone, &both(short)).unwrap_err();
            let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
                supports,
                ..
            })) = e
            else {
                panic!("{short}: {e:?}");
            };
            assert_eq!(supports.len(), 2);
            let named: Vec<_> = supports
                .iter()
                .map(|s| (s.face, s.sufficient.mm()))
                .collect();
            for (_, l) in &named {
                assert!((8.0 - 1e-9..=8.0 + 1e-4).contains(l), "{l}");
            }
            built(&named);
        }
        built(&both(8.0 + 1e-3));
        // A side with no reach grows across alone.
        built(&[(walls[0], 0.1)]);
    }
}
