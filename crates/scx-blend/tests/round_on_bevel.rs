// Written for solidcorex. Apache-2.0.
//! probe
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::print_stderr
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_taper::Taper;

use crate::sc::{edges_at, frame, mm, polygon, vol, with_cx};

type V = [f64; 3];

fn leaning_box(draft: f64) -> Brep {
    let t = fmath::tan(draft.to_radians());
    let (hx, hy) = (25.0 + 18.0 * t, 15.0 + 18.0 * t);
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        let p = polygon(&[[-hx, -hy], [hx, -hy], [hx, hy], [-hx, hy]]);
        let region = Region::new(p, vec![], cx.doc.resolution()).unwrap();
        let span = scx_taper::Span::new(mm(0.0), mm(14.0));
        scx_taper::extrude(
            &region,
            &f,
            span,
            Taper::new(draft.to_radians(), Corner::Extend),
            cx,
        )
        .unwrap()
        .body
    })
}

fn picks(draft: f64) -> ([V; 4], [V; 4]) {
    let t = fmath::tan(draft.to_radians());
    let (x, y, z) = (25.0 + 4.0 * t, 15.0 + 4.0 * t, 14.0);
    let (cx, cy, cz) = (25.0 + 16.5 * t, 15.0 + 16.5 * t, 1.5);
    (
        [[0.0, -y, z], [x, 0.0, z], [0.0, y, z], [-x, 0.0, z]],
        [[cx, -cy, cz], [cx, cy, cz], [-cx, cy, cz], [-cx, -cy, cz]],
    )
}

fn run(b: &Brep, asks: &[(&[V], f64, bool)], proofs: Proofs) -> Result<Brep, String> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|(p, s, round)| BlendAsk {
            edges: edges_at(b, p),
            size: if *round {
                Size::Radius(mm(*s))
            } else {
                Size::Chamfer(Chamfer::Equal(mm(*s)))
            },
            section: if *round {
                Section::Circle
            } else {
                Section::Chord
            },
        })
        .collect();
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}").chars().take(150).collect())
}

#[test]
fn look() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (draft, d, r) in [
            (25.0, 8.0, 1.0),
            (5.0, 6.0, 1.0),
            (25.0, 2.0, 1.0),
            (0.0, 4.0, 1.0),
            (5.0, 1.0, 4.0),
            (15.0, 5.0, 5.0),
        ] {
            let b = leaning_box(draft);
            let (rim, posts) = picks(draft);
            for (name, cham, round) in [
                (
                    "all",
                    vec![(&rim[..], d, false)],
                    vec![(&posts[..], r, true)],
                ),
                (
                    "one corner",
                    vec![(&rim[..2], d, false)],
                    vec![(&posts[..1], r, true)],
                ),
                (
                    "unlike",
                    vec![(&rim[..1], d, false), (&rim[1..2], d * 0.7, false)],
                    vec![(&posts[..1], r, true)],
                ),
                (
                    "one chamfer",
                    vec![(&rim[..1], d, false)],
                    vec![(&posts[..1], r, true)],
                ),
                (
                    "two rounds",
                    vec![(&rim[..1], d, false)],
                    vec![(&posts[..1], r, true), (&rim[1..2], r, true)],
                ),
            ] {
                let Ok(c) = run(&b, &cham, proofs) else {
                    eprintln!("LOOK {proofs:?} {draft} {d} {r} {name}: chamfers refuse");
                    continue;
                };
                let vc = vol(&c);
                let say = |x: Result<Brep, String>| x.map(|x| (vc - vol(&x), x.faces().len()));
                let one = say(run(&b, &[cham.clone(), round.clone()].concat(), proofs));
                let turn = say(run(&c, &round, proofs));
                eprintln!("LOOK {proofs:?} {draft} {d} {r} {name}: one {one:?} turn {turn:?}");
            }
        }
    }
}
