// Written for solidcorex. Apache-2.0.
//! An opening parts one edge into pieces, and a blend wider than the opening is asked of one
//! piece: the others stay sharp (row PF8589, Brett D133). The route that fills the opening,
//! blends and cuts it again ([`scx_blend`]'s `past_opening`, row PF6211) saw the pieces as one
//! edge on the filled part and blended them all.
//!
//! And a round of a low step that ends exactly on the face of a post standing on the step (row
//! PF8588), which a tester's build made 0.0956 mm3 too small.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, EdgeOverflow, GeomError, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, common, cut, edge_at, frame, mm, sound, union, vol, with_cx};

type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn blended(
    b: &Brep,
    at: &[[f64; 3]],
    ask: Ask,
    size: f64,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    blended_past(b, at, ask, size, proofs, EdgeOverflow::default())
}

/// [`blended`] with what a blend wider than the side beside its edge does there.
fn blended_past(
    b: &Brep,
    at: &[[f64; 3]],
    ask: Ask,
    size: f64,
    proofs: Proofs,
    edge_overflow: EdgeOverflow,
) -> Result<Blended, InsertError> {
    let opts = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let edges = at.iter().map(|p| edge_at(b, *p)).collect();
    scx_blend::blend_with(
        b,
        &[ask(edges, size)],
        &opts,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// The bore's radius; it opens on the edge from x = 30 - `BORE` to 30 + `BORE`.
const BORE: f64 = 0.602;

/// The bore, its wall's seam `seam` round from x, leaning 20 degrees off the top or, the mirror
/// image with top and front swapped, off the front.
fn bore_off(top: bool, seam: f64) -> Brep {
    let (s, c) = (
        fmath::sin(20.0_f64.to_radians()),
        fmath::cos(20.0_f64.to_radians()),
    );
    let (y, z) = if top { (c, s) } else { (s, c) };
    let (sin, cos) = (fmath::sin(seam), fmath::cos(seam));
    let f = frame(
        [30.0, -20.0 * y, 20.0 + 20.0 * z],
        [0.0, y, -z],
        [cos, sin * z, sin * y],
    );
    with_cx(|cx| scx_make::cylinder(&f, mm(BORE), mm(80.0), cx).unwrap().body)
}

fn bore(seam: f64) -> Brep {
    bore_off(true, seam)
}

/// What a blend of `size` takes off a square corner, by the length.
fn section(round: bool, size: f64) -> f64 {
    size * size * if round { 1.0 - PI / 4.0 } else { 0.5 }
}

/// A block 60 x 30 x 20 with a bore through the middle of its top front edge, leaning 20
/// degrees: two pieces, each 30 - 0.602 long. A blend wide enough to swallow the bore's mouth
/// (from `BORE / sin 20` = 1.760 on) takes the picked piece's prism, ending square at its end,
/// where the bore only touches it. Either piece, rounds and chamfers.
#[test]
fn a_blend_wider_than_the_bore_takes_only_the_picked_piece() {
    let mut wrong = Vec::new();
    for (top, seam, size) in [
        (true, 0.0, 1.8),
        (true, 0.0, 2.5),
        (true, -0.6131, 1.8),
        (false, 0.0, 1.8),
    ] {
        let body = cut(&block([0.0; 3], [60.0, 30.0, 20.0]), &bore_off(top, seam));
        let whole = vol(&body);
        for (proofs, x) in MODES.into_iter().flat_map(|p| [(p, 14.7), (p, 45.3)]) {
            for (round, ask) in [(true, round_ask as Ask), (false, chamfer_ask as Ask)] {
                let case = format!(
                    "{proofs:?} round {round} {size} at {x}, off the top {top}, seam {seam}"
                );
                let done = blended(&body, &[[x, 0.0, 20.0]], ask, size, proofs)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &done.done.body);
                let took = whole - vol(&done.done.body);
                let expected = section(round, size) * (30.0 - BORE);
                if (took - expected).abs() > 1e-6 {
                    wrong.push(format!("{case}: took {took}, not {expected}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Both pieces picked: the blend runs over the bore, the blended block less the bore.
#[test]
fn both_pieces_picked_are_blended_over_the_bore() {
    let plain = block([0.0; 3], [60.0, 30.0, 20.0]);
    let body = cut(&plain, &bore(0.0));
    for proofs in MODES {
        let whole = blended(&plain, &[[14.7, 0.0, 20.0]], round_ask, 1.8, proofs).unwrap();
        let truth = vol(&cut(&whole.done.body, &bore(0.0)));
        let picks = [[14.7, 0.0, 20.0], [45.3, 0.0, 20.0]];
        let done = blended(&body, &picks, round_ask, 1.8, proofs).unwrap();
        sound(&format!("{proofs:?}"), &done.done.body);
        let v = vol(&done.done.body);
        assert!((v - truth).abs() < 1e-6, "{proofs:?}: {v}, not {truth}");
    }
}

/// A bore right through from each long edge of the top, clear of each other, both pieces picked at the front and one at the
/// back: the front's blend runs over its bore, the back's ends square at the pick, in either
/// order of the picks. Expected: the front's two rounded alone, less the back piece's prism.
#[test]
fn only_the_picked_piece_is_blended_beside_an_edge_picked_whole() {
    let back = |b: &Brep| {
        let (s, c) = (
            fmath::sin(20.0_f64.to_radians()),
            fmath::cos(20.0_f64.to_radians()),
        );
        let f = frame(
            [20.0, 30.0 + 20.0 * c, 20.0 + 20.0 * s],
            [0.0, -c, -s],
            [1.0, 0.0, 0.0],
        );
        cut(
            b,
            &with_cx(|cx| scx_make::cylinder(&f, mm(BORE), mm(80.0), cx).unwrap().body),
        )
    };
    let body = back(&cut(&block([0.0; 3], [60.0, 30.0, 20.0]), &bore(0.0)));
    let front = [[14.7, 0.0, 20.0], [45.3, 0.0, 20.0]];
    let one = [9.7, 30.0, 20.0];
    for proofs in MODES {
        let alone = blended(&body, &front, round_ask, 1.8, proofs).unwrap();
        let expected = vol(&alone.done.body) - section(true, 1.8) * (20.0 - BORE);
        for picks in [[front[0], front[1], one], [one, front[1], front[0]]] {
            let done = blended(&body, &picks, round_ask, 1.8, proofs)
                .unwrap_or_else(|e| panic!("{proofs:?} {picks:?}: {e:?}"));
            sound(&format!("{proofs:?} {picks:?}"), &done.done.body);
            let v = vol(&done.done.body);
            assert!(
                (v - expected).abs() < 1e-6,
                "{proofs:?}: {v}, not {expected}"
            );
        }
    }
}

/// The same bore through the edge of a half rod, between its flat top and its round side: no
/// square end is built beside a curved face, so the round that would run into the other piece is
/// refused, naming both pieces.
#[test]
fn a_round_that_would_run_into_an_unpicked_piece_is_refused_by_name() {
    // the bar's seam at its bottom, away from the edge
    let f = frame([0.0, 30.0, 20.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let round_bar = with_cx(|cx| scx_make::cylinder(&f, mm(30.0), mm(60.0), cx).unwrap().body);
    let rod = common(&round_bar, &block([-1.0, -1.0, -20.0], [62.0, 62.0, 40.0]));
    let body = cut(&rod, &bore(0.0));
    let [picked, other] = [14.7, 45.3].map(|x| edge_at(&body, [x, 0.0, 20.0]));
    for proofs in MODES {
        match blended(&body, &[[14.7, 0.0, 20.0]], round_ask, 1.8, proofs) {
            Err(InsertError::RunsIntoUnpicked { edge, unpicked, .. }) => {
                assert_eq!((edge, unpicked), (picked, other), "{proofs:?}");
            }
            Err(e) => panic!("{proofs:?}: {e:?}"),
            Ok(done) => panic!("{proofs:?}: built {}", vol(&done.done.body)),
        }
    }
}

/// A step's concave edge parted by a pocket narrower than the round, its end walls slanted, so
/// the pieces end on different walls (t2's review 1275L). One piece picked: no end is built where
/// the round is wider than the pocket, and it is refused, never run over the other piece. Both
/// picked: the round of the step before the pocket was cut, less the pocket.
#[test]
fn a_concave_round_is_not_run_over_a_pocket_into_an_unpicked_piece() {
    let step = union(
        &block([0.0; 3], [60.0, 20.0, 10.0]),
        &block([0.0, 10.0, 0.0], [60.0, 10.0, 20.0]),
    );
    let corners = [[24.0, 9.0], [36.0, 9.0], [34.0, 11.0], [26.0, 11.0]]
        .map(|[x, y]: [f64; 2]| Point2::new(x, y));
    let pocket = with_cx(|cx| {
        let sides = (0..4)
            .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
            .collect();
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(6.0), mm(26.0)), cx)
            .unwrap()
            .body
    });
    let body = cut(&step, &pocket);
    let picks = [[12.0, 10.0, 10.0], [48.0, 10.0, 10.0]];
    for proofs in MODES {
        for pick in picks {
            match blended(&body, &[pick], round_ask, 2.0, proofs) {
                Err(InsertError::Geom {
                    cause: GeomError::OverflowsSideEdge { .. },
                    ..
                }) => {}
                Err(e) => panic!("{proofs:?} {pick:?}: {e:?}"),
                Ok(done) => panic!("{proofs:?} {pick:?}: built {}", vol(&done.done.body)),
            }
        }
        let whole = blended(&step, &[picks[0]], round_ask, 2.0, proofs).unwrap();
        let truth = vol(&cut(&whole.done.body, &pocket));
        let done = blended(&body, &picks, round_ask, 2.0, proofs).unwrap();
        sound(&format!("{proofs:?}"), &done.done.body);
        let v = vol(&done.done.body);
        assert!((v - truth).abs() < 1e-6, "{proofs:?}: {v}, not {truth}");
    }
}

/// A step 0.2 high, its edge at x = 10, a post 0.4 square standing on it with its near face at
/// x = 9.5. The post stands whole beside a round wider than the step is high, whose contact line
/// `c` in from the edge lies on the post's face at 0.5. Rolled past the step's foot, the round is
/// cut by the floor there and `c` is its radius: it takes `h r` less the arc's area over the
/// floor (at 0.501 it passes under the post by 0.001, less than 1e-9 mm3). By default it ends at
/// the foot (row PF7858, Brett D134): its ball touches the foot and `c^2 = r^2 - (r - h)^2`,
/// 0.5 at 0.725.
#[test]
fn a_round_that_ends_on_a_post_s_face_is_the_round_beside_it() {
    let h = 0.2;
    let mut body = union(
        &block([0.0; 3], [20.0, 10.0, 20.0]),
        &block([0.0, 0.0, 20.0], [10.0, 10.0, h]),
    );
    body = union(&body, &block([9.1, 5.0, 20.0 + h], [0.4, 0.4, 3.0]));
    let whole = 4000.0 + 20.0 + 0.48;
    let (past, kept) = (EdgeOverflow::RollPast, EdgeOverflow::KeepEdges);
    let mut wrong = Vec::new();
    for proofs in MODES {
        for (law, r) in [
            (past, 0.3),
            (past, 0.49),
            (past, 0.5),
            (past, 0.501),
            (kept, 0.3),
            (kept, 0.5),
            (kept, 0.725),
        ] {
            let done = blended_past(&body, &[[10.0, 2.0, 20.0 + h]], round_ask, r, proofs, law)
                .unwrap_or_else(|e| panic!("{proofs:?} {law:?} {r}: {e:?}"));
            sound(&format!("{proofs:?} {law:?} {r}"), &done.done.body);
            // half the chord at the foot's height, and the disc's cap above that height
            let u = r - h;
            let c = (r * r - u * u).sqrt();
            let cap = r * r * fmath::acos(u / r) - u * c;
            // what the arc leaves over the floor: its quarter's, half the cap; `past`, the ball's
            // axis is `r` in from the edge, `kept`, `c`
            let reach = if law == past { r } else { c };
            let truth = whole - 10.0 * (h * reach - 0.5 * cap);
            let v = vol(&done.done.body);
            if (v - truth).abs() > 1e-6 {
                wrong.push(format!("{proofs:?} {law:?} {r}: {v}, not {truth}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
