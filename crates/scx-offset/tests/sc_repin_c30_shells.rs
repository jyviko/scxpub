// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel-geometry tests of repin-c30 on a shell of a shelled part and on faces
//! moved onto each other (row PF7810). Every expected value is a closed form worked out here.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, FaceId};
use scx_num::error::ErrorKind;
use scx_offset::{Join, OffsetError, offset_sheets, shell};

use crate::sc_b11::{block, face_at, mm, rel, sound, vol, with_cx};

fn united(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx)).unwrap().body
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
                    let e = scx_mass::enclose_shell(b, s.id(), 1e-4, &mut Budget::unlimited(), &Stop::new())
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
/// nothing is left between: refused. The pillar unshelled takes 1 each way.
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
        ("ring", &hollow, ring, 0.5, left, grown, drawn, vec![lining, grown - drawn - lining]),
        ("pillar", &whole, top, 1.0, solid, grown_1, drawn_1, vec![grown_1 - drawn_1]),
    ] {
        let out = walled(b, open, t).unwrap_or_else(|e| panic!("{what} out: {e:?}"));
        sound(&format!("{what} out"), &out);
        assert!(rel(vol(&out), grown - v) < 1e-9, "{what} out: {}", vol(&out));
        let inside = walled(b, open, -t).unwrap_or_else(|e| panic!("{what} in: {e:?}"));
        sound(&format!("{what} in"), &inside);
        assert!(rel(vol(&inside), v - drawn) < 1e-9, "{what} in: {}", vol(&inside));
        let both = united(&out, &inside);
        sound(&format!("{what} both"), &both);
        let got = volumes(&both);
        assert!(
            got.len() == want.len() && got.iter().zip(&want).all(|(g, w)| rel(*g, *w) < 1e-6),
            "{what} both: {got:?} for {want:?}"
        );
    }
    match walled(&hollow, ring, -1.0) {
        Ok(b) => panic!("half the wall in: built, volume {}", vol(&b)),
        Err(e) => assert!(
            !matches!(e.kind(), ErrorKind::Defect | ErrorKind::Exhausted),
            "half the wall in: {e:?}"
        ),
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
        ("top and bottom", [[50.0, 30.0, 20.0], [50.0, 30.0, 0.0]], -10.0, 2, 10.0, 12000.0),
        ("ends", [[0.0, 30.0, 10.0], [100.0, 30.0, 10.0]], -50.0, 0, 50.0, 2400.0),
    ] {
        let asks = at.map(|q| (face_at(&b, q), mm(d)));
        let made = with_cx(|cx| offset_sheets(&b, &asks, 1e-2, cx)).unwrap();
        assert!(!made.closed, "{what}");
        let out = &made.done.body;
        let shells = out.shells().filter(|s| s.faces().next().is_some()).count();
        assert_eq!((out.faces().count(), shells, out.edges().count()), (2, 2, 8), "{what}");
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
            assert!(([q.x, q.y, q.z][axis] - stands).abs() < 1e-9, "{what}: {q:?}");
        }
    }
}
