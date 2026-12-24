// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel-geometry tests of repin-c30 on bent sheet metal and trimmed bars (row
//! PF7810), restated as the Booleans, splits and region Booleans they call. The sheet rules
//! themselves (which bend a cut belongs to, reliefs, unfolding) are SolidCraft's own code.
//! Every expected value is a closed form or a polygon's area worked out here.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Tool, split};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, RegionId};
use scx_make::{Span, extrude_sheet};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{hypot, sqrt};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_planar::{Polycurve, Region, RegionOp, Segment, boolean};
use scx_testkit::bodies::made;

use crate::sc::{clean, cuboid, frame, mm, near, p, polygon, prism, run, volume};

/// The plane of y (its x) and z (its y), its normal along x.
fn across() -> Frame {
    frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])
}

/// A sheet `t` thick over y in `y0..y1`, its top at z = 0, bent down a quarter turn at `y0` on
/// an inner radius `r` with a leg `leg` long past the bend, over x in `x0..x1`.
fn bent([y0, y1]: [f64; 2], t: f64, r: f64, leg: f64, [x0, x1]: [f64; 2]) -> Brep {
    let (out, foot) = (r + t, -(r + t) - leg);
    let c = p(y0, -out);
    let line = made::Segment::line;
    let side = vec![
        line(p(y1, -t), p(y1, 0.0)),
        line(p(y1, 0.0), p(y0, 0.0)),
        made::Segment::arc(c, p(y0, 0.0), p(y0 - out, -out), Sense::Forward),
        line(p(y0 - out, -out), p(y0 - out, foot)),
        line(p(y0 - out, foot), p(y0 - r, foot)),
        line(p(y0 - r, foot), p(y0 - r, -out)),
        made::Segment::arc(c, p(y0 - r, -out), p(y0, -t), Sense::Reversed),
        line(p(y0, -t), p(y1, -t)),
    ];
    prism(side, vec![], &across(), x0, x1)
}

/// The area of the polygon `c`.
fn area_of(c: &[[f64; 2]]) -> f64 {
    let twice: f64 = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
        .sum();
    twice.abs() / 2.0
}

/// `c` clipped to the side of the line through `at` that `n` points away from.
fn clipped(c: &[[f64; 2]], at: [f64; 2], n: [f64; 2]) -> Vec<[f64; 2]> {
    let h = |q: [f64; 2]| (q[0] - at[0]) * n[0] + (q[1] - at[1]) * n[1];
    let mut out = Vec::new();
    for (&a, &b) in c.iter().zip(c.iter().cycle().skip(1)) {
        let (ha, hb) = (h(a), h(b));
        if ha <= 0.0 {
            out.push(a);
        }
        if (ha < 0.0 && hb > 0.0) || (ha > 0.0 && hb < 0.0) {
            let s = ha / (ha - hb);
            out.push([a[0] + s * (b[0] - a[0]), a[1] + s * (b[1] - a[1])]);
        }
    }
    out
}

/// SolidCraft's `an_edge_flange_is_as_long_as_the_edge_a_cut_across_a_bend_beside_it_left`
/// (`crates/engine/src/cmd/sheet_surface_cut_tests.rs`, #37871), the kernel's half: an 80 x 50
/// sheet 2 thick with a leg bent on radius 2, cut off past x = 70, then before x = 10, through
/// the base, the bend and the leg at once. What is left is the section's area by its length.
#[test]
fn a_cut_across_a_bend_leaves_the_section_by_its_length() {
    let whole = bent([4.0, 50.0], 2.0, 2.0, 11.0, [0.0, 80.0]);
    let section = 2.0 * (46.0 + 11.0) + PI / 4.0 * (16.0 - 4.0);
    clean(&whole, 1, "bent sheet");
    near(volume(&whole), section * 80.0, 1e-9, "bent sheet");
    let far = cuboid([70.0, -10.0, -30.0], [90.0, 70.0, 10.0]);
    let one = run(&whole, &far, BooleanOp::Subtract);
    clean(&one, 1, "one end cut");
    near(volume(&one), section * 70.0, 1e-9, "one end cut");
    let near_end = cuboid([-10.0, -10.0, -30.0], [10.0, 70.0, 10.0]);
    let both = run(&one, &near_end, BooleanOp::Subtract);
    clean(&both, 1, "both ends cut");
    near(volume(&both), section * 60.0, 1e-9, "both ends cut");
    assert_eq!(both.faces().count(), whole.faces().count());
}

/// SolidCraft's `intersect_keeps_the_sliver_beside_a_tear_relief`
/// (`crates/engine/src/cmd/sheet_tests.rs`, #37353): a 500 x 78 x 2 plate, its top at z = 0, with
/// a leg bent off the middle 400 of its edge y = -39. The parts common to it and three thin
/// prisms by the bend's ends, each prism's outline clipped to the plate by how deep it reaches.
#[test]
fn a_sliver_beside_the_end_of_a_bend_is_kept() {
    let plate = cuboid([-250.0, -39.0, -2.0], [250.0, 39.0, 0.0]);
    let leg = bent([-39.0, 0.0], 2.0, 1.0, 9.0, [-200.0, 200.0]);
    let part = run(&plate, &leg, BooleanOp::Union);
    clean(&part, 1, "flanged plate");
    let want = 500.0 * 78.0 * 2.0 + 400.0 * (18.0 + PI / 4.0 * (9.0 - 1.0));
    near(volume(&part), want, 1e-9, "flanged plate");
    let sides = [
        ([250.0, 0.0], [1.0, 0.0]),
        ([0.0, -39.0], [0.0, -1.0]),
    ];
    let slivers: [(&str, &[[f64; 2]], f64, f64); 3] = [
        ("within the edge", &[[200.0, -39.0], [200.0, -38.0], [235.296, -38.0]], -1.0, 1.0),
        (
            "past the plate's side",
            &[[200.0, -39.0], [200.0, -38.0], [213.867, -38.0], [252.6, -38.5]],
            -3.0,
            1.0,
        ),
        (
            "past the plate's edge",
            &[[-200.0, -45.0], [-200.0, -38.0], [-238.024, -38.0]],
            -2.0,
            2.0,
        ),
    ];
    for (what, outline, from, deep) in slivers {
        let mut given = outline.to_vec();
        if given.iter().zip(given.iter().cycle().skip(1)).map(|(a, b)| a[0] * b[1] - b[0] * a[1]).sum::<f64>() < 0.0 {
            given.reverse();
        }
        let tool = prism(polygon(&given), vec![], &Frame::WORLD, from, from + 2.0);
        let kept = run(&part, &tool, BooleanOp::Intersect);
        clean(&kept, 1, what);
        let shape = sides.iter().fold(given, |c, &(at, n)| clipped(&c, at, n));
        // the third reaches past the edge beside the bend, where there is no plate
        near(volume(&kept), deep * area_of(&shape), 1e-9, what);
    }
}

/// The unbounded bend of [`a_corner_a_hair_off_a_tangent_line_keeps_the_bend`]'s flat pattern.
struct Band {
    /// Along the bend and out of the base.
    along: [f64; 2],
    out: [f64; 2],
    length: f64,
}

impl Band {
    /// The rectangle from `lo` to `hi` out of the base, over the bend's length.
    fn rect(&self, lo: f64, hi: f64) -> Vec<[f64; 2]> {
        let at = |s: f64, d: f64| [0, 1].map(|i| s * self.along[i] + d * self.out[i]);
        vec![at(0.0, lo), at(0.0, hi), at(self.length, hi), at(self.length, lo)]
    }
}

fn wound(mut c: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
    let twice: f64 = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
        .sum();
    if twice < 0.0 {
        c.reverse();
    }
    c
}

/// SolidCraft's `a_flat_cut_across_curved_bend_end_keeps_bend_on_refold`
/// (`crates/doc/src/sheet_surface_features.rs`, #35492): a flat pattern whose bend zone ends on a
/// slanted line, cut by an outline with a corner on that line or up to 1.5e-5 off it. The zone and
/// the leg past it less the cut have their polygons' areas, the zone keeps its side along the
/// line, and the flat body, 5 thick, less the cut's prism has 5 times their sum.
#[test]
fn a_corner_a_hair_off_a_tangent_line_keeps_the_bend() {
    let res = Document::default().resolution();
    let length = hypot(420.0, 1290.3076);
    let band = Band {
        along: [-420.0 / length, 1290.3076 / length],
        out: [1290.3076 / length, 420.0 / length],
        length,
    };
    let corner = [14.114_408_441_831_184, 4.594_302_747_849_434];
    let far = corner[0] * band.out[0] + corner[1] * band.out[1];
    let start = far - 89.3_f64.to_radians() * 22.2;
    let (zone, leg) = (wound(band.rect(start, far)), wound(band.rect(far, far + 170.0)));
    let region = |c: &[[f64; 2]]| {
        let n = c.len();
        let at = |i: usize| Point2::new(c[i % n][0], c[i % n][1]);
        Region::new((0..n).map(|i| Segment::line(at(i), at(i + 1))).collect(), vec![], res).unwrap()
    };
    for shift in [-1.5e-5, -9e-6, -5e-6, -1e-6, 0.0, 1e-6, 5e-6, 9e-6, 1.5e-5] {
        let cut = wound(vec![
            [-25.0, -2.0],
            [corner[0] - band.out[0] * shift, corner[1] - band.out[1] * shift],
            [40.4511, 13.167],
            [155.4013, 54.9992],
            [600.0, 200.0],
            [600.0, -200.0],
            [-25.0, -200.0],
        ]);
        let taken = |c: &[[f64; 2]]| {
            // `c` is convex and wound: the cut clipped to its inside
            let sides = c.iter().zip(c.iter().cycle().skip(1));
            area_of(&sides.fold(cut.clone(), |left, (a, b)| {
                clipped(&left, *a, [b[1] - a[1], a[0] - b[0]])
            }))
        };
        let mut left = 0.0;
        for (what, piece) in [("zone", &zone), ("leg", &leg)] {
            let kept = boolean(
                &[&region(piece)],
                &[&region(&cut)],
                RegionOp::Subtract,
                res,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let what = format!("{what}, {shift:e} off");
            let got: f64 = kept.iter().map(|k| k.region.area()).sum();
            let want = area_of(piece) - taken(piece);
            // a corner moved by the resolution's zone moves a side at most 1400 long
            assert!((got - want).abs() < 2e-2, "{what}: {got} for {want}");
            assert_eq!(kept.len(), 1, "{what}");
            let off = |q: Point2| (q.x * band.out[0] + q.y * band.out[1] - far).abs();
            let along: f64 = kept[0]
                .region
                .outer()
                .iter()
                .filter(|s| off(s.start()) < 2e-5 && off(s.end()) < 2e-5)
                .map(|s| (s.end() - s.start()).length())
                .sum();
            assert!(along > 1300.0, "{what}: {along} along the line");
            left += want;
        }
        let what = format!("flat body, {shift:e} off");
        let flat = prism(polygon(&wound(band.rect(start, far + 170.0))), vec![], &Frame::WORLD, 0.0, 5.0);
        let tool = prism(polygon(&cut), vec![], &Frame::WORLD, -25.0, 25.0);
        let kept = run(&flat, &tool, BooleanOp::Subtract);
        clean(&kept, 1, &what);
        near(volume(&kept), 5.0 * left, 1e-9, &what);
    }
}

fn regions_volume(b: &Brep, rs: &[RegionId]) -> f64 {
    let mut v = 0.0;
    for &r in rs {
        for s in b.region(r).unwrap().shells() {
            let e = scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            v += 0.5 * (e.lo + e.hi);
        }
    }
    v
}

/// SolidCraft's `a_gap_to_a_sheet_with_a_sharp_corner_trims_short_of_it` and
/// `a_gap_to_a_slanted_sheet_with_a_sharp_corner_is_off_the_face`
/// (`crates/engine/src/cmd/frame_tests.rs`, #35172): a 45 x 45 bar along x split by an L of two
/// flat faces, moved back along the bar until the face it meets is the gap short of where it
/// was. The near piece is the section by the length to the face on the bar's axis: 200 - 2, and
/// on the face at 45 degrees 200 - 10 sqrt 2.
#[test]
fn a_bar_is_split_by_a_sheet_with_a_sharp_corner() {
    let doc = Document::default();
    let bar = cuboid([0.0, -22.5, -22.5], [400.0, 22.5, 22.5]);
    for (what, path, back) in [
        ("square", [[200.0, -100.0], [200.0, 100.0], [300.0, 100.0]], 2.0),
        ("slanted", [[100.0, -100.0], [300.0, 100.0], [400.0, 100.0]], 10.0 * sqrt(2.0)),
    ] {
        let at = path.map(|q| Point2::new(q[0] - back, q[1]));
        let chain = vec![Segment::line(at[0], at[1]), Segment::line(at[1], at[2])];
        let sheet = extrude_sheet(
            &Polycurve::new(chain, doc.resolution()).unwrap(),
            &Frame::WORLD,
            Span::new(mm(-50.0), mm(50.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        assert_eq!(sheet.faces().count(), 2, "{what}");
        let tool = Tool::Sheet {
            sheet: &sheet,
            facing: sheet.faces().next().unwrap().id(),
        };
        let sides = split(&bar, &tool, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let mut v = [&sides.front, &sides.back].map(|r| regions_volume(&sides.done.body, r));
        v.sort_by(f64::total_cmp);
        let near_piece = 2025.0 * (200.0 - back);
        near(v[0], near_piece, 1e-6, what);
        near(v[1], 2025.0 * 400.0 - near_piece, 1e-6, what);
    }
}
