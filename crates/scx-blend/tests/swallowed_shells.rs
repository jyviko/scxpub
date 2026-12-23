// Written for solidcorex. Apache-2.0.
//! A cavity or a loose solid that a round takes, or fills over, whole (row `PF7378`): it meets no
//! wall of it, and its shell was left standing on the wrong side of the round. Refused by its
//! place, with the size at which the round first reaches it. An empty cavity is refused only where
//! it is asked to be kept (row `PF7217`; opened: `past_voids.rs`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, Voids, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_surface::blend::Section;

use crate::sc::{block, chamfer, cut, edge_at, mm, round, sound, union, vol};

fn rounded(b: &Brep, e: EdgeId, r: f64, voids: Voids, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        voids,
        ..BlendOptions::default()
    };
    blend_with(b, &[ask], &opts, &mut cx).map(|d| d.done.body)
}

/// The solid regions and the closed cavities.
fn regions(b: &Brep) -> [usize; 2] {
    let solid = b.regions().filter(|r| r.is_solid()).count();
    [solid, b.regions().len() - solid - 1]
}

/// The refusal's fit, `opens` less the pin's margin (a thousand zones of 1e-5).
fn refused_at(what: &str, done: Result<Brep, InsertError>, opens: f64) {
    match done {
        Err(InsertError::BreaksThrough(why)) => {
            let fit = why.fit().expect("a closed form").mm();
            assert!((fit - (opens - 1e-2)).abs() < 1e-9, "{what}: {fit}");
        }
        Err(e) => panic!("{what}: {e}"),
        Ok(o) => panic!("{what}: built {}, {:?}", vol(&o), regions(&o)),
    }
}

/// The 10 cube with the cavity 9.2..9.6, 4..6, 9.2..9.6 (0.32) behind its edge x = z = 10, and in
/// it, if `loose`, a block 0.2 x 1 x 0.2 (0.04) that touches nothing; with that edge.
fn nicked(loose: bool) -> (Brep, EdgeId) {
    let mut b = cut(
        &block([0.0; 3], [10.0; 3]),
        &block([9.2, 4.0, 9.2], [0.4, 2.0, 0.4]),
    );
    if loose {
        b = union(&b, &block([9.3, 4.5, 9.3], [0.2, 1.0, 0.2]));
    }
    let e = edge_at(&b, [10.0, 5.0, 10.0]);
    (b, e)
}

/// The round of 7 takes the cavity whole: its farthest corner, 0.8 in from both faces, is
/// `6.2 sqrt 2` from the axis. The arc first reaches the corner 0.4 in, `0.4 sqrt 2` from the
/// edge, where `r (sqrt 2 - 1)` is that: at `0.4 (2 + sqrt 2)`. (Built before with the cavity's
/// shell in the air: 894.525100065, and 894.565100065 with the block, for 894.845100065.)
#[test]
fn a_round_that_takes_a_cavity_whole_is_refused() {
    let opens = 0.4 * (2.0 + 2.0_f64.sqrt());
    for (loose, voids) in [
        (false, Voids::Keep),
        (true, Voids::Keep),
        (true, Voids::Open),
    ] {
        let (b, e) = nicked(loose);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("loose {loose} {voids:?} {proofs:?}");
            refused_at(&what, rounded(&b, e, 7.0, voids, proofs), opens);
        }
    }
}

/// The round of 1 passes `sqrt 2 - 1` from the edge and clears that cavity: it stays, with the
/// block in it.
#[test]
fn a_round_that_misses_the_cavity_leaves_it_with_what_it_holds() {
    let plain = 1000.0 - (1.0 - FRAC_PI_4) * 10.0;
    for (loose, held, want) in [(false, 0.32, [1, 1]), (true, 0.28, [2, 1])] {
        let (b, e) = nicked(loose);
        for voids in [Voids::Keep, Voids::Open] {
            let o = rounded(&b, e, 1.0, voids, Proofs::Prove).unwrap();
            sound("round 1", &o);
            assert!((vol(&o) - (plain - held)).abs() < 1e-9, "{}", vol(&o));
            assert_eq!(regions(&o), want, "{voids:?}");
        }
    }
}

/// The foot of a 10 step, and a loose block 0.2 from both its walls, 0.6 at its far side: a round
/// of 4 fills over it whole and is refused; one of 0.3 stays `0.3 (sqrt 2 - 1)` from the foot and
/// builds.
#[test]
fn a_fill_that_takes_in_a_loose_block_is_refused() {
    let step = union(
        &block([0.0; 3], [30.0, 10.0, 10.0]),
        &block([0.0, 0.0, 10.0], [10.0; 3]),
    );
    let b = union(&step, &block([10.2, 4.0, 10.2], [0.4, 2.0, 0.4]));
    assert_eq!(regions(&b), [2, 0]);
    let foot = edge_at(&b, [10.0, 5.0, 10.0]);
    let over = round(&b, &[foot], 4.0);
    assert!(
        matches!(over, Err(InsertError::BreaksThrough(_))),
        "{:?}",
        over.map(|o| (vol(&o), regions(&o)))
    );
    let o = round(&b, &[foot], 0.3).unwrap();
    sound("round 0.3", &o);
    let want = vol(&b) + (1.0 - FRAC_PI_4) * 0.09 * 10.0;
    assert!((vol(&o) - want).abs() < 1e-9, "{}", vol(&o));
    assert_eq!(regions(&o), [2, 0]);
}

/// A cavity below the blended edge, and off all the round changes, keeps its place beside one it
/// takes: kept, the refusal is still the near one's; opened, the near one goes and it stays.
#[test]
fn a_cavity_out_of_reach_does_not_hide_the_one_taken() {
    let (b, _) = nicked(false);
    let b = cut(&b, &block([2.0; 3], [1.0; 3]));
    let e = edge_at(&b, [10.0, 5.0, 10.0]);
    let opens = 0.4 * (2.0 + 2.0_f64.sqrt());
    let run = |voids| rounded(&b, e, 7.0, voids, Proofs::Prove);
    refused_at("two", run(Voids::Keep), opens);
    let o = run(Voids::Open).unwrap();
    sound("two, round 7", &o);
    assert_eq!(regions(&o), [1, 1]);
    let o = round(&b, &[e], 1.0).unwrap();
    sound("two, round 1", &o);
    assert_eq!(regions(&o), [1, 2]);
}

/// The corner of an L of legs 3 in a 10 cube chamfered 7: the fill, `x, z >= 3`, `x + z <= 13`, ends
/// on the L's own far edges. A loose cube in it is refused, by its place; one past the diagonal
/// stays, and the L gains the triangle of `7^2 / 2` along 10.
#[test]
fn a_fill_that_ends_on_old_edges_takes_in_no_loose_cube() {
    let l = cut(
        &block([0.0; 3], [10.0; 3]),
        &block([3.0, -1.0, 3.0], [8.0, 12.0, 8.0]),
    );
    for (at, inside) in [([5.0, 4.0, 5.0], true), ([8.0, 4.0, 8.0], false)] {
        let b = union(&l, &block(at, [0.5; 3]));
        assert_eq!(regions(&b), [2, 0]);
        let done = chamfer(&b, &[edge_at(&b, [3.0, 5.0, 3.0])], 7.0);
        if inside {
            let Err(InsertError::BreaksThrough(why)) = done else {
                panic!("{:?}", done.map(|o| (vol(&o), regions(&o))))
            };
            let p = why.at().to_array();
            for (p, a) in p.iter().zip(at) {
                assert!(*p > a - 1e-9 && *p < a + 0.5 + 1e-9, "{:?}", why.at());
            }
        } else {
            let o = done.unwrap();
            sound("past the diagonal", &o);
            assert!((vol(&o) - vol(&b) - 245.0).abs() < 1e-9, "{}", vol(&o));
            assert_eq!(regions(&o), [2, 0]);
        }
    }
}
