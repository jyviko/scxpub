// Written for solidcorex. Apache-2.0.
//! `faces_contact` asked for a width near floating point's own, between bodies whose nearest
//! points form a line or a face, where cells close on the gap only by covering it (row PF8118):
//! each search ends, on its aim or saying that it cannot be met, and its bracket holds the
//! closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{BoundaryGap, ContactError, faces_contact, nurbs_twin};
use scx_brep::{Brep, Document, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Short, Surface};
use scx_testkit::bodies::made::{block, cone, cylinder};

/// A rod of radius `r` and height `h` from `base` along `axis`, its seam towards `side`.
fn rod(base: Point3, axis: Vec3, side: Vec3, r: f64, h: f64) -> Brep {
    let f = Frame::new(base, axis, side).unwrap();
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    cylinder(&f, r, h, &Document::default()).unwrap().body
}

/// A post of radius `r` and height `h` on `base`.
fn post(base: [f64; 3], r: f64, h: f64) -> Brep {
    rod(Point3::from(base), Vec3::Z, Vec3::X, r, h)
}

fn all(b: &Brep) -> Vec<FaceId> {
    b.faces().map(Face::id).collect()
}

fn walls(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(Face::id)
        .collect()
}

/// The gap between `a`'s faces and `b`'s asked at `width`: the bracket, and whether it met the
/// width; its search must have ended by itself within `most` units and holds `want` to `off`.
fn gap(
    (a, fa): (&Brep, &[FaceId]),
    (b, fb): (&Brep, &[FaceId]),
    width: f64,
    (want, off): (f64, f64),
    most: u64,
    what: &str,
) -> (BoundaryGap, bool) {
    let mut budget = Budget::new(most);
    let aim = Aim::Width(width);
    let (g, met) = match faces_contact(a, fa, b, fb, aim, &mut budget, &Stop::new()) {
        Ok(g) => (g, true),
        Err(ContactError::Short {
            reached,
            why: Short::Precision,
        }) => (reached, false),
        Err(e) => panic!("{what}: {e} after {} units", budget.used()),
    };
    let (lo, hi) = (g.gap.lower(), g.gap.upper());
    assert!(
        lo <= want + off && want - off <= hi,
        "{what}: {want} not in [{lo}, {hi}]"
    );
    assert_eq!(met, hi - lo <= width, "{what}");
    (g, met)
}

/// Two posts of radius 5 and height 10 side by side, the nearest points a line up both: as
/// SolidCraft asks it, at 1e-13 of a body's size, either way round, of all faces and of the
/// walls.
#[test]
fn two_posts_side_by_side_meet_a_width_of_a_few_roundings() {
    let a = post([100.0, 0.0, 0.0], 5.0, 10.0);
    let want = |x: f64, y: f64| (x * x + y * y).sqrt() - 10.0;
    for (x, y) in [
        (9.0, 9.0),
        (7.1, 7.1),
        (7.0711, 7.0711),
        (50.0, 50.0),
        (13.0, 0.0),
    ] {
        let b = post([100.0 + x, y, 0.0], 5.0, 10.0);
        for (fa, fb) in [(all(&a), all(&b)), (walls(&a), walls(&b))] {
            for (p, q) in [((&a, &fa[..]), (&b, &fb[..])), ((&b, &fb), (&a, &fa))] {
                let (g, met) = gap(p, q, 1.7e-12, (want(x, y), 1e-14), 5_000, "posts");
                assert!(met, "{x} {y}: {g:?}");
            }
        }
    }
}

/// Rods of three sizes at the origin and far from it, the second a radius up the first and a gap
/// off its side: 1e-13 of the size is met where the coordinates' own rounding lets it be, and
/// told out of reach where not.
#[test]
fn rods_of_three_sizes_near_and_far_end_on_their_width_or_say_why() {
    let tilted = [Vec3::new(2.0, 3.0, 6.0), Vec3::new(3.0, -6.0, 2.0)].map(|v| v * (1.0 / 7.0));
    for [axis, side] in [[Vec3::Z, Vec3::X], tilted] {
        let up = axis.cross(side);
        for r in [0.05, 5.0, 5000.0] {
            for out in [0.0, 1.0, 20.0] {
                let far = Vec3::new(100.0, -200.0, 50.0) * (out * r);
                let base = Point3::ORIGIN + far;
                let a = rod(base, axis, side, r, 4.0 * r);
                for (g, (c, s)) in [
                    (1e-5, (0.6, 0.8)),
                    (1e-4, (-0.8, 0.6)),
                    (1e-2, (0.28, -0.96)),
                    (0.5, (0.0, 1.0)),
                ] {
                    let to = (side * c + up * s) * (2.0 * r + g);
                    let b = rod(base + to + axis * r, axis, side, r, 4.0 * r);
                    let width = 1e-13 * (4.0 * r).max(1.0);
                    // the bodies stand as far apart as their stored origins do
                    let off = 4.0 * f64::EPSILON * (base.to_vec().length() + 10.0 * r);
                    let what = format!("r {r} gap {g} out {out}");
                    let (fa, fb) = (all(&a), all(&b));
                    let (at, met) = gap((&a, &fa), (&b, &fb), width, (g, off), 20_000, &what);
                    assert!(met || out > 0.0, "{what}: {at:?}");
                }
            }
        }
    }
}

/// Other pairs whose nearest points are a point, a line or a whole wall: rods that cross, a rod
/// leaning off a post, a post beside a slab, a post in a bore, each as built, turned as a whole
/// and one of them a NURBS twin where its walls are flat to the other's nearest.
#[test]
fn round_walls_beside_other_walls_end_near_rounding() {
    let a = post([100.0, 0.0, 0.0], 5.0, 10.0);
    let crossing = rod(Point3::new(95.0, 13.0, 5.0), Vec3::X, Vec3::Y, 5.0, 30.0);
    let corner = Frame::new(Point3::new(108.0, -20.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let slab = block(&corner, [Length::from_mm(40.0); 3], &Document::default())
        .unwrap()
        .body;
    let around = post([100.0, 0.0, 0.0], 9.0, 10.0);
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.3, 0.4, 1.2), 0.7).unwrap();
    let turned = |b: &Brep| {
        let doc = Document::default();
        let mut d = b.edit();
        d.transform(&turn, &doc).unwrap();
        d.finish(&doc).unwrap().0
    };
    for (what, b, fa, fb, want) in [
        ("crossing", &crossing, all(&a), all(&crossing), 3.0),
        ("slab", &slab, all(&a), all(&slab), 3.0),
        ("bore", &around, walls(&a), walls(&around), 4.0),
    ] {
        let (g, met) = gap((&a, &fa), (b, &fb), 1e-12, (want, 1e-13), 2_000, what);
        assert!(met, "{what}: {g:?}");
        let (ta, tb) = (turned(&a), turned(b));
        let what = format!("{what}, turned");
        gap((&ta, &fa), (&tb, &fb), 1e-12, (want, 1e-13), 2_000, &what);
    }
    let twin = nurbs_twin(&a, &[]).unwrap().body;
    let (fa, fb) = (all(&twin), all(&slab));
    gap(
        (&twin, &fa),
        (&slab, &fb),
        1e-12,
        (3.0, 1e-13),
        5_000,
        "twin",
    );
}

/// Two cones about one axis, one inside the other, their walls a constant distance apart: no
/// bound here is finer than its allowance for rounding, some hundred roundings of the
/// coordinates, so a finer width is told out of reach instead of being sought in cells all
/// over the walls.
#[test]
fn a_width_under_every_bounds_rounding_is_told_out_of_reach() {
    let at = Frame::new(Point3::new(100.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let frustum = |r0: f64, r1: f64| {
        let radii = [r0, r1].map(Length::from_mm);
        cone(&at, radii, Length::from_mm(10.0), &Document::default())
            .unwrap()
            .body
    };
    let (inner, outer) = (frustum(5.0, 8.0), frustum(8.0, 11.0));
    let wall = |b: &Brep| -> Vec<FaceId> {
        let round = |f: &Face<'_>| matches!(f.surface(), Surface::Cone(_));
        b.faces().filter(round).map(Face::id).collect()
    };
    let want = 30.0 / 109.0_f64.sqrt();
    let (fa, fb) = (wall(&inner), wall(&outer));
    let (a, b) = ((&inner, &fa[..]), (&outer, &fb[..]));
    let (g, met) = gap(a, b, 1e-12, (want, 1e-13), 100_000, "cones");
    assert!(!met && g.gap.width() < 1e-10, "{g:?}");
}
