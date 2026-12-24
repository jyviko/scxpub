// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel-geometry tests of repin-c30 on a shell of a shelled part and on faces
//! moved onto each other (row PF7810). Every expected value is a closed form worked out here.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::op::{NotHonoured, WarningKind};
use scx_brep::{Brep, Document, FaceId, RegionId};
use scx_make::{Span, extrude_sheet};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_offset::{Join, OffsetError, offset_sheets, shell};
use scx_planar::{Polycurve, Segment};

use crate::sc_b11::{block, face_at, mm, rel, sound, vol, with_cx};

fn united(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// `b` shelled open at `open`, its wall `t` outward, inward where negative.
fn walled(b: &Brep, open: FaceId, t: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| shell(b, &[open], mm(t), Join::Extend, cx)).map(|d| d.body)
}

/// The 100 x 100 x 30 box shelled 3 with its top open, a 25.5 x 25.5 pillar on its floor from
/// z = 3 to 28.
fn part() -> Brep {
    let b = block([-50.0, -50.0, 0.0], [100.0, 100.0, 30.0]);
    let tray = walled(&b, face_at(&b, [0.0, 0.0, 30.0]), -3.0).unwrap();
    united(&tray, &block([-12.75, -12.75, 3.0], [25.5, 25.5, 25.0]))
}

/// The solids' volumes, ascending.
fn volumes(b: &Brep) -> Vec<f64> {
    use scx_num::budget::{Budget, Stop};
    let mut v: Vec<f64> = b
        .regions()
        .filter(|r| r.is_solid())
        .map(|r| {
            r.shells()
                .map(|s| {
                    let e = scx_mass::enclose_shell(
                        b,
                        s.id(),
                        1e-4,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap();
                    0.5 * (e.lo + e.hi)
                })
                .sum()
        })
        .collect();
    v.sort_by(f64::total_cmp);
    v
}

/// SolidCraft's `a_second_shell_both_ways_builds_or_names_the_wall_that_fits`
/// (`crates/engine/tests/shell_regressions.rs`, #36742, #14741). The pillar shelled 2 with its top
/// open is hollow 21.5 x 21.5 from z = 2. Opened at the ring left of its top, a wall 0.5 out and
/// one 0.5 in: the body grown is `101^2 31 - 93^2 27 + 26.5^2 24.5 - 20.5^2 25.5` and drawn in
/// `99^2 29 - 95^2 27 + 24.5^2 25.5 - 22.5^2 26.5`, and between them the open ring parts the
/// pillar's lining, `22.5^2 26.5 - 20.5^2 25.5`, from the rest. 1 in, half the pillar's wall,
/// or more, the pillar's walls close up: the body is built with its cavity sealed, and says so
/// (solidcore refuses the wall of exactly half). The pillar unshelled takes 1 each way.
#[test]
fn a_shelled_part_shells_again_both_ways() {
    let sq = |x: f64| x * x;
    let whole = part();
    let solid = 300_000.0 - sq(94.0) * 27.0 + sq(25.5) * 25.0;
    assert!(rel(vol(&whole), solid) < 1e-9, "{}", vol(&whole));
    let top = face_at(&whole, [0.0, 0.0, 28.0]);
    let hollow = walled(&whole, top, -2.0).unwrap();
    sound("shelled pillar", &hollow);
    let left = solid - sq(21.5) * 26.0;
    assert!(rel(vol(&hollow), left) < 1e-9, "{}", vol(&hollow));

    let ring = face_at(&hollow, [11.75, 0.0, 28.0]);
    let grown = sq(101.0) * 31.0 - sq(93.0) * 27.0 + sq(26.5) * 24.5 - sq(20.5) * 25.5;
    let drawn = sq(99.0) * 29.0 - sq(95.0) * 27.0 + sq(24.5) * 25.5 - sq(22.5) * 26.5;
    let lining = sq(22.5) * 26.5 - sq(20.5) * 25.5;
    let grown_1 = sq(102.0) * 32.0 - sq(92.0) * 27.0 + sq(27.5) * 24.0;
    let drawn_1 = sq(98.0) * 28.0 - sq(96.0) * 27.0 + sq(23.5) * 26.0;
    for (what, b, open, t, v, grown, drawn, want) in [
        (
            "ring",
            &hollow,
            ring,
            0.5,
            left,
            grown,
            drawn,
            vec![lining, grown - drawn - lining],
        ),
        (
            "pillar",
            &whole,
            top,
            1.0,
            solid,
            grown_1,
            drawn_1,
            vec![grown_1 - drawn_1],
        ),
    ] {
        let out = walled(b, open, t).unwrap_or_else(|e| panic!("{what} out: {e:?}"));
        sound(&format!("{what} out"), &out);
        assert!(
            rel(vol(&out), grown - v) < 1e-9,
            "{what} out: {}",
            vol(&out)
        );
        let inside = walled(b, open, -t).unwrap_or_else(|e| panic!("{what} in: {e:?}"));
        sound(&format!("{what} in"), &inside);
        assert!(
            rel(vol(&inside), v - drawn) < 1e-9,
            "{what} in: {}",
            vol(&inside)
        );
        let both = united(&out, &inside);
        sound(&format!("{what} both"), &both);
        let got = volumes(&both);
        assert!(
            got.len() == want.len() && got.iter().zip(&want).all(|(g, w)| rel(*g, *w) < 1e-6),
            "{what} both: {got:?} for {want:?}"
        );
    }
    // the ring's wall no longer has room under it: sealed, the lining and the pillar are one, and
    // the cavity has the hole of the pillar's own floor, `(21.5 + 2 t)^2` wide
    for t in [1.0, 1.1] {
        let d = with_cx(|cx| shell(&hollow, &[ring], mm(-t), Join::Extend, cx)).unwrap();
        sound(&format!("sealed {t}"), &d.body);
        let cavity = sq(100.0 - 2.0 * t) * (30.0 - 2.0 * t)
            - sq(94.0 + 2.0 * t) * 27.0
            - sq(21.5 + 2.0 * t) * (3.0 - 2.0 * t);
        let got = vol(&d.body);
        assert!(rel(got, left - cavity) < 1e-9, "sealed {t}: {got}");
        let sealed = WarningKind::PickNotHonoured {
            why: NotHonoured::ShellSealed,
        };
        assert!(
            d.report.warnings.iter().any(|w| w.kind == sealed),
            "sealed {t}: {:?}",
            d.report.warnings
        );
    }
}

/// SolidCraft's `faces_moved_onto_each_other_come_out_side_by_side`
/// (`crates/kernel-solidcore/src/surface_offset.rs`, #36272, #34218): a 100 x 60 x 20 block's top
/// and bottom moved in by 10 lie on each other at z = 10, its ends moved in by 50 at x = 50. The
/// two share no edge, so they come out side by side, each the image of its own: two sheets.
#[test]
fn two_faces_moved_onto_each_other_come_out_side_by_side() {
    let b = block([0.0; 3], [100.0, 60.0, 20.0]);
    for (what, at, d, axis, stands, want) in [
        (
            "top and bottom",
            [[50.0, 30.0, 20.0], [50.0, 30.0, 0.0]],
            -10.0,
            2,
            10.0,
            12000.0,
        ),
        (
            "ends",
            [[0.0, 30.0, 10.0], [100.0, 30.0, 10.0]],
            -50.0,
            0,
            50.0,
            2400.0,
        ),
    ] {
        let asks = at.map(|q| (face_at(&b, q), mm(d)));
        let made = with_cx(|cx| offset_sheets(&b, &asks, 1e-2, cx)).unwrap();
        assert!(!made.closed, "{what}");
        let out = &made.done.body;
        let shells = out.shells().filter(|s| s.faces().next().is_some()).count();
        assert_eq!(
            (out.faces().count(), shells, out.edges().count()),
            (2, 2, 8),
            "{what}"
        );
        let area = scx_mass::area(
            out,
            scx_mass::RelAccuracy::new(1e-10).unwrap(),
            &mut scx_brep::op::Scratch::new(),
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap()
        .value;
        assert!(rel(area, want) < 1e-9, "{what}: {area}");
        for v in out.vertices() {
            let q = v.point();
            assert!(
                ([q.x, q.y, q.z][axis] - stands).abs() < 1e-9,
                "{what}: {q:?}"
            );
        }
    }
}

/// The volume of `b`'s regions `rs`.
fn regions_volume(b: &Brep, rs: &[RegionId]) -> f64 {
    use scx_num::budget::{Budget, Stop};
    let mut v = 0.0;
    for &r in rs {
        for s in b.region(r).unwrap().shells() {
            let e =
                scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            v += 0.5 * (e.lo + e.hi);
        }
    }
    v
}

/// SolidCraft's `a_gap_to_a_sheet_with_a_sharp_corner_trims_short_of_it` and
/// `a_gap_to_a_slanted_sheet_with_a_sharp_corner_is_off_the_face`
/// (`crates/engine/src/cmd/frame_tests.rs`, #35172): a 45 x 45 bar along x and an L of two flat
/// faces, the bar to end the gap short of the face it meets. The near piece is the section by
/// the length to that face on the bar's axis: 200 - 2, and at 45 degrees 200 - 10 sqrt 2. Split by
/// the L moved back along the bar, and by its faces moved off themselves by the gap, which come
/// apart at the corner into two sheets (solidcore refuses that split, so SolidCraft moves the L).
#[test]
fn a_bar_ends_the_gap_short_of_a_sheet_with_a_sharp_corner() {
    let bar = block([0.0, -22.5, -22.5], [500.0, 45.0, 45.0]);
    for (what, path, gap, back) in [
        (
            "square",
            [[200.0, -100.0], [200.0, 100.0], [300.0, 100.0]],
            2.0,
            2.0,
        ),
        (
            "slanted",
            [[100.0, -100.0], [300.0, 100.0], [400.0, 100.0]],
            10.0,
            10.0 * 2.0_f64.sqrt(),
        ),
    ] {
        let ell = |back: f64| {
            let at = path.map(|q| Point2::new(q[0] - back, q[1]));
            let chain = vec![Segment::line(at[0], at[1]), Segment::line(at[1], at[2])];
            let chain = Polycurve::new(chain, Document::default().resolution()).unwrap();
            with_cx(|cx| extrude_sheet(&chain, &Frame::WORLD, Span::new(mm(-50.0), mm(50.0)), cx))
                .unwrap()
                .body
        };
        let sheet = ell(0.0);
        let off = |d: f64| {
            let asks: Vec<_> = sheet.faces().map(|f| (f.id(), mm(d))).collect();
            with_cx(|cx| offset_sheets(&sheet, &asks, 1e-2, cx))
                .unwrap()
                .done
                .body
        };
        // the length of the bar from its start to `tool`, the shorter piece
        let start = |how: &str, tool: &Brep| {
            let facing = tool.faces().next().unwrap().id();
            let by = Tool::Sheet {
                sheet: tool,
                facing,
            };
            let sides = with_cx(|cx| split(&bar, &by, cx))
                .unwrap_or_else(|e| panic!("{what}, {how}: {e:?}"));
            let [a, b] = [&sides.front, &sides.back].map(|r| regions_volume(&sides.done.body, r));
            assert!(
                (a + b - 2025.0 * 500.0).abs() < 1e-2,
                "{what}, {how}: {a} and {b}"
            );
            a.min(b) / 2025.0
        };
        let moved = start("moved back", &ell(back));
        assert!((moved - (200.0 - back)).abs() < 1e-6, "{what}: {moved}");
        // off the faces one way is toward the bar's start, the other way past where they were
        let mut ends = [gap, -gap].map(|d| start("off its faces", &off(d)));
        ends.sort_by(f64::total_cmp);
        assert!(
            (ends[0] - (200.0 - back)).abs() < 1e-6 && (ends[1] - (200.0 + back)).abs() < 1e-6,
            "{what}: {ends:?}"
        );
    }
}
