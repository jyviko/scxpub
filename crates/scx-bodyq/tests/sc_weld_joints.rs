// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_joints_tests.rs` (row PF6461) on [`contacts`], where its joint finder gets
//! every place two parts could be welded: the contacts moving and turning with the parts, those
//! round a tab through a slot, sticking out of it or flush, a plate leaning into its base, and two
//! flanges bent round one corner. Its other joints are in `edge_contacts.rs`: a T, a gap, an
//! overlap, a lap, a butt, plates edge to edge, a run cut by a third part and one across a hole.
//! Dropping a corner with no room for a weld, joining runs and choosing welds are the app's.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::FRAC_PI_2;

use scx_bodyq::{ContactKind, EdgeContact, contacts};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The region of `outer` less `holes`, in the world's XY plane, from `low` to `high`.
fn prism(outer: Vec<Segment>, holes: Vec<Vec<Segment>>, [low, high]: [f64; 2]) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let world = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    extrude(&region, &world, Span::new(mm(low), mm(high)), &doc)
        .unwrap()
        .body
}

/// The rectangle from `a` to `b`, clockwise for a hole.
fn rectangle(a: [f64; 2], b: [f64; 2], hole: bool) -> Vec<Segment> {
    let mut corners = [a, [b[0], a[1]], b, [a[0], b[1]]].map(|[x, y]| Point2::new(x, y));
    if hole {
        corners.reverse();
    }
    (0..4)
        .map(|k| Segment::line(corners[k], corners[(k + 1) % 4]))
        .collect()
}

/// The box from `a` to `b`.
fn cuboid(a: [f64; 3], b: [f64; 3]) -> Brep {
    let base = rectangle([a[0], a[1]], [b[0], b[1]], false);
    prism(base, Vec::new(), [a[2], b[2]])
}

/// SolidCraft's base, its top at z = 0.
fn base() -> Brep {
    cuboid([-30.0, -30.0, -5.0], [30.0, 30.0, 0.0])
}

fn moved(body: &Brep, map: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    draft.transform(map, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The contacts of two parts within SolidCraft's reach.
fn between(a: &Brep, b: &Brep) -> Vec<EdgeContact> {
    let doc = Document::default();
    contacts([a, b], mm(5.0), mm(1e-6), &mut PlainCx::new().cx(&doc)).unwrap()
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-9, "{got} against {want}");
}

fn length(c: &EdgeContact) -> f64 {
    (c.run[1] - c.run[0]).length()
}

/// The contacts of `found` whose run lies level at the height `z`.
fn level(found: &[EdgeContact], z: f64) -> Vec<EdgeContact> {
    let on = |c: &&EdgeContact| c.run.iter().all(|p| (p.z - z).abs() < 1e-9);
    found.iter().filter(on).copied().collect()
}

/// Their lengths, shortest first, are `want`, and the gap across each is `gap`.
fn measure(case: &str, found: &[EdgeContact], want: &[f64], gap: f64) {
    let mut lengths: Vec<f64> = found.iter().map(length).collect();
    lengths.sort_by(f64::total_cmp);
    assert_eq!(lengths.len(), want.len(), "{case}: {found:?}");
    lengths.iter().zip(want).for_each(|(&l, &w)| close(l, w));
    found.iter().flat_map(|c| c.gap).for_each(|g| close(g, gap));
}

/// `the_joints_move_and_turn_with_the_parts`: a plate standing 0.5 over the base, both turned 37
/// degrees about (1, 2, 3) through (7, -3, 11).
#[test]
fn contacts_move_and_turn_with_the_parts() {
    let parts = [base(), cuboid([-4.0, -20.0, 0.5], [4.0, 20.0, 40.5])];
    let map = Affine::rotation(
        Point3::new(7.0, -3.0, 11.0),
        Vec3::new(1.0, 2.0, 3.0),
        37.0_f64.to_radians(),
    )
    .unwrap();
    let before = between(&parts[0], &parts[1]);
    measure("in place", &before, &[8.0, 8.0, 40.0, 40.0], 0.5);
    let after = between(&moved(&parts[0], &map), &moved(&parts[1], &map));
    assert_eq!(after.len(), before.len(), "{after:?}");
    for c in &before {
        let same = |k: &&EdgeContact| k.edge == c.edge && k.faces == c.faces;
        let turned = after.iter().find(same).unwrap();
        assert_eq!(turned.kind, c.kind);
        for k in 0..2 {
            close(turned.gap[k], c.gap[k]);
            close((map.apply(c.run[k]) - turned.run[k]).length(), 0.0);
        }
    }
}

/// The 6 thick plate, its top at z = 0, with a slot `c` wider all round than the 20 by 6 tab
/// through it, and the tab, its top at `top`.
fn tab_in_slot(c: f64, top: f64) -> [Brep; 2] {
    let slot = rectangle([-10.0 - c, -3.0 - c], [10.0 + c, 3.0 + c], true);
    let plate = rectangle([-30.0, -30.0], [30.0, 30.0], false);
    let tab = cuboid([-10.0, -3.0, -40.0], [10.0, 3.0, top]);
    [prism(plate, vec![slot], [-6.0, 0.0]), tab]
}

/// `a_tab_through_a_slot_has_its_sides_on_both_faces_and_no_corner_in_the_clearance`: a tab 3 out
/// of the plate has its four sides on the plate's top and on its bottom, each across the
/// clearance. What else meets is upright, in the clearance, where the app finds no room.
#[test]
fn a_tab_through_a_slot_meets_the_plate_along_its_sides_on_both_faces() {
    for c in [0.0, 0.3, 1.0] {
        let [plate, tab] = tab_in_slot(c, 3.0);
        let found = between(&plate, &tab);
        let inside = |c: &EdgeContact| c.kind == ContactKind::InsideCorner;
        assert!(found.iter().all(inside), "clearance {c}: {found:?}");
        for z in [0.0, -6.0] {
            let case = format!("clearance {c}, face at {z}");
            measure(&case, &level(&found, z), &[6.0, 6.0, 20.0, 20.0], c);
        }
        for c in &found {
            let [a, b] = c.run;
            let upright = (a.x - b.x).abs() < 1e-9 && (a.y - b.y).abs() < 1e-9;
            assert!((a.z - b.z).abs() < 1e-9 || upright, "{c:?}");
        }
    }
}

/// The joints `welding_all_found_joints_round_a_flush_tab_gives_its_slot_one_weld` finds: the
/// tab's top is flush with the plate's along its four sides.
#[test]
fn a_tab_flush_with_the_plate_meets_it_flush_along_its_four_sides() {
    let [plate, tab] = tab_in_slot(0.3, 0.0);
    let found = between(&plate, &tab);
    let flush: Vec<EdgeContact> = found
        .iter()
        .filter(|c| c.kind == ContactKind::Flush)
        .copied()
        .collect();
    measure("flush", &flush, &[6.0, 6.0, 20.0, 20.0], 0.3);
    assert_eq!(level(&flush, 0.0).len(), 4, "{flush:?}");
    for c in &flush {
        close(c.air.z, 1.0);
    }
    let under = level(&found, -6.0);
    measure("underneath", &under, &[6.0, 6.0, 20.0, 20.0], 0.3);
}

/// `a_leaning_plate_sunk_into_the_base_keeps_its_sharp_and_its_open_corner`: a plate 4 thick
/// leaning 30 degrees, its foot 4 into the base. Its low edge is 4 deep in a corner of 60
/// degrees, its other one 2 deep in one of 120: the open space halfway up each is 30 and 60
/// degrees off the base.
#[test]
fn a_leaning_plate_sunk_into_the_base_has_a_sharp_and_an_open_corner() {
    let upright = cuboid([-20.0, 0.0, -4.0], [20.0, 4.0, 36.0]);
    let foot = Point3::new(0.0, 0.0, -4.0);
    let lean = Affine::rotation(foot, Vec3::X, 30.0_f64.to_radians()).unwrap();
    let found = between(&base(), &moved(&upright, &lean));
    let (half, most) = (0.5, 0.75_f64.sqrt());
    for (deep, [y, z]) in [(-4.0, [-most, half]), (-2.0, [half, most])] {
        let at = |c: &&EdgeContact| {
            c.faces[0].0 == 0 && c.gap.iter().all(|g| (g - deep).abs() < 1e-9) && c.air.z > 0.0
        };
        let along: Vec<&EdgeContact> = found.iter().filter(at).collect();
        assert_eq!(along.len(), 1, "{deep} deep: {found:?}");
        assert_eq!(along[0].kind, ContactKind::InsideCorner);
        close(length(along[0]), 40.0);
        close(along[0].air.y, y);
        close(along[0].air.z, z);
    }
}

/// A flange 20 high from `inner` to `outer` round the z axis, bent a quarter turn between an arm
/// 40 long down -y and one 40 long along -x.
fn flange(inner: f64, outer: f64) -> Brep {
    let p = Point2::new;
    let o = p(0.0, 0.0);
    let outline = vec![
        Segment::line(p(inner, -40.0), p(outer, -40.0)),
        Segment::line(p(outer, -40.0), p(outer, 0.0)),
        Segment::arc(o, p(outer, 0.0), p(0.0, outer), Sense::Forward),
        Segment::line(p(0.0, outer), p(-40.0, outer)),
        Segment::line(p(-40.0, outer), p(-40.0, inner)),
        Segment::line(p(-40.0, inner), p(0.0, inner)),
        Segment::arc(o, p(0.0, inner), p(inner, 0.0), Sense::Reversed),
        Segment::line(p(inner, 0.0), p(inner, -40.0)),
    ];
    prism(outline, Vec::new(), [0.0, 20.0])
}

/// `flanges_side_by_side_round_a_corner_are_one_run_straight_and_round_the_bend`: two flanges 1
/// apart are flush along both arms and round the bend, on top and underneath, and up both arms'
/// ends; end to end the eight runs go once round.
#[test]
fn flanges_round_one_corner_are_flush_all_the_way_round() {
    let found = between(&flange(10.0, 13.0), &flange(14.0, 17.0));
    let flush = |c: &EdgeContact| c.kind == ContactKind::Flush;
    assert!(found.iter().all(flush), "{found:?}");
    let (bends, straight): (Vec<EdgeContact>, Vec<EdgeContact>) =
        found.iter().copied().partition(|c| c.arc.is_some());
    let arms = [20.0, 20.0, 40.0, 40.0, 40.0, 40.0];
    measure("straight", &straight, &arms, 1.0);
    let chord = 13.0 * core::f64::consts::SQRT_2;
    measure("bends", &bends, &[chord, chord], 1.0);
    for c in &bends {
        let arc = c.arc.unwrap();
        close(arc.radius, 13.0);
        close(arc.sweep, FRAC_PI_2);
    }
    // from one run's end on along the other run that ends there, back to the start
    let meet = |a: Point3, b: Point3| (a - b).length() < 1e-9;
    let (mut run, mut end, start) = (0, found[0].run[1], found[0].run[0]);
    let mut seen = vec![run];
    while !meet(end, start) {
        let on: Vec<usize> = (0..found.len())
            .filter(|&k| k != run && found[k].run.iter().any(|&p| meet(p, end)))
            .collect();
        assert_eq!(on.len(), 1, "at {end:?}: {found:?}");
        run = on[0];
        assert!(!seen.contains(&run), "{seen:?}, then {run}");
        seen.push(run);
        let [a, b] = found[run].run;
        end = if meet(a, end) { b } else { a };
    }
    assert_eq!(seen.len(), 8, "{seen:?}");
}
