// Written for solidcorex. Apache-2.0.
//! A block 100 x 60 x 20 with a bore 16 wide, 5 deep, at the origin and a bore 6 wide, 12 deep,
//! at (5, 0), tangent to the wider one's wall from inside; the narrow bore filled again by its
//! own cylinder, joined (the recorded operands, `data/bore_tangent_inside_*.json`). The plug
//! fills the narrow bore and stands 5 up into the wide one, touching its wall along a line:
//! `120000 - 320 pi - 63 pi + 108 pi = 120000 - 275 pi`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_cadir::{Gaps, read};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn part(text: &str) -> Brep {
    let model = scx_cadir_model::json::read(text).unwrap();
    let r = with_cx(|cx| read(&model, Gaps::AsWritten, cx)).unwrap();
    let body = r.bodies.into_iter().next().unwrap().outcome.unwrap();
    let region = body.regions.into_iter().next().unwrap();
    region.outcome.unwrap().body
}

#[test]
fn filled_from_inside_joins() {
    let a = part(include_str!("data/bore_tangent_inside_part.json"));
    let b = part(include_str!("data/bore_tangent_inside_plug.json"));
    let out = boolean(
        &a,
        &b,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_or_else(|e| panic!("{e}"))
    .body;
    with_cx(|cx| scx_check::contract(&out, cx, scx_check::Contacts::Radial)).unwrap();
    let v = volume(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let want = 120_000.0 - 275.0 * PI;
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}
