// Written for solidcorex. Apache-2.0.
//! The stapler's rim (a recorded body): a 50 x 30 block with R 5 standing
//! corners, cut to a side view with a sloping top and a leaning front, its three top edges
//! rounded R 1.2.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Document, EdgeId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::units::Length;
use scx_surface::blend::Section;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The stapler's rim as the app asks it (its three top edges and the two corner arcs, turning mitre first), rounded R 1.2: Full-clean and one topology under Prove and Sample.
#[test]
fn the_stapler_rim_rounds_closed() {
    let body = scx_record::read_text(
        include_str!("data/stapler_rim_app.scx.txt"),
        &Document::default(),
        scx_record::Limits::DEFAULT,
    )
    .unwrap();
    // the three picked edges and the two corner arcs their tangent chain adds, turning mitre
    // first
    let edges = [43, 44, 31, 46, 48].map(EdgeId::from_raw).to_vec();
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(1.2)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        ..BlendOptions::default()
    };
    let mut shapes = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let out = with_cx(proofs, |cx| blend_with(&body, &asks, &opts, cx))
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
            .done
            .body;
        let found = with_cx(Proofs::Prove, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(found.is_clean(), "{proofs:?}: {:?}", found.list);
        assert_eq!(found.class, Class::Solid, "{proofs:?}");
        shapes.push((
            out.faces().count(),
            out.edges().count(),
            out.vertices().count(),
        ));
    }
    // both proofs take the same events: one topology
    assert_eq!(shapes.first(), shapes.last(), "{shapes:?}");
}
