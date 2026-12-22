// Written for solidcorex. Apache-2.0.
//! Pin #28905 (fillet: a G2 round at a boss's foot that runs onto a rounded corner builds at the
//! radii it was refused at, issue #15417), the pin's blend case. The pin's two boolean tests of
//! the PR read `.smb` files only the pin reads (see the notes file).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use scx_brep::Brep;

use crate::probe3_a2_support::with_cx;
use crate::sc::b3::{
    blend, block, cut, cylinder, edge_at, fillet, full_clean, g2_ask, p3, shells, union, vol,
};

/// SolidCraft's `boss_on_rounded_plate`: the 48.5 x 10.5 x 100 plate with its corner edge
/// rounded 16, the boss r 12.9 on its front face, the plate cut back below the boss.
fn boss_on_rounded_plate() -> Brep {
    let plate = block([0.0, -10.5, -100.0], [48.5, 0.0, 0.0]);
    let plate = fillet(&plate, &[p3(48.5, -5.25, 0.0)], 16.0).unwrap();
    let boss = cylinder([BOSS.0[0], BOSS.0[1], -24.0], [0.0, 0.0, 1.0], BOSS.1, 24.0);
    let body = union(&plate, &boss);
    cut(
        &body,
        &block([-1.0, -11.0, -64.0], [26.796_894_836_538_296, 1.0, -24.0]),
    )
}

/// The boss's axis (x, y) and radius.
const BOSS: ([f64; 2], f64) = (
    [14.388_009_991_673_611, -14.038_301_415_494_109],
    12.903_487_900_563_94,
);

/// How far a side of [`body_box`] may lie from the true box: the search's own tolerance, a
/// thousandth of the zone (`scx_bodyq::tight_boxes`).
const BOX_TOL: f64 = 1e-8;

/// The least and the greatest coordinates of the body's points, its faces' and edges' own
/// extremes among them (the boss's side lies nearest -y between its vertices).
fn body_box(b: &Brep) -> ([f64; 3], [f64; 3]) {
    let found = with_cx(|cx| scx_bodyq::tight_body_boxes(b, cx)).unwrap();
    (found.inner.min().to_array(), found.inner.max().to_array())
}

/// #28905, the pin's `a_g2_round_at_the_boss_foot_builds_at_each_half_millimetre_from_5_to_9`
/// (crates/kernel-solidcore/src/blend.rs): the G2 round of the boss's base edge (the edge through
/// (26.796894836538296, -10.5, -12), whose contact line on the plate's front face runs past
/// x 32.5 where the face's top edge turns into the r16 corner's arc) at each half millimetre
/// from 5 to 9. The pin builds each: one shell, the body's faces and one more, its bounding box
/// the body's (the plate's in x and z and at y 0, and the boss's side at its axis less its
/// radius: the round adds only between the two), a valid solid (the pin: with its face history), the volume
/// `BUILT` to 1e-6 relative, growing with the radius. (Before, G2 6, 7.5 and 9 were refused.)
#[test]
fn probe3_g2_round_at_the_boss_foot_builds_from_5_to_9() {
    // (the radius, the pin's body volume with the round)
    const BUILT: [(f64, f64); 9] = [
        (5.0, 47_684.964_368),
        (5.5, 47_710.021_241),
        (6.0, 47_736.097_267),
        (6.5, 47_763.074_630),
        (7.0, 47_790.849_515),
        (7.5, 47_819.329_982),
        (8.0, 47_848.434_240),
        (8.5, 47_878.089_258),
        (9.0, 47_908.229_616),
    ];
    let body = boss_on_rounded_plate();
    let faces = body.faces().count();
    let (lo, hi) = ([0.0, BOSS.0[1] - BOSS.1, -100.0], [48.5, 0.0, 0.0]);
    let same = |b: &Brep, what: &str| {
        let (blo, bhi) = body_box(b);
        for k in 0..3 {
            assert!(
                (blo[k] - lo[k]).abs() <= BOX_TOL && (bhi[k] - hi[k]).abs() <= BOX_TOL,
                "{what}: {blo:?} {bhi:?}, not {lo:?} {hi:?}"
            );
        }
    };
    same(&body, "the body");
    let mut volumes = Vec::new();
    for (r, want) in BUILT {
        let e = edge_at(&body, p3(26.796_894_836_538_296, -10.5, -12.0));
        let round = blend(&body, &[g2_ask(vec![e], r)]).unwrap_or_else(|e| panic!("G2 {r}: {e}"));
        assert_eq!(
            (shells(&round), round.faces().count()),
            (1, faces + 1),
            "G2 {r}"
        );
        same(&round, &format!("G2 {r}"));
        full_clean(&round, &format!("G2 {r}"));
        let v = vol(&round);
        assert!(
            (v - want).abs() <= 1e-6 * want,
            "G2 {r}: {v}, the pin {want}"
        );
        volumes.push(v);
    }
    assert!(volumes.windows(2).all(|w| w[1] > w[0]), "{volumes:?}");
}
