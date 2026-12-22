// Written for solidcorex. Apache-2.0.
//! `angled_corner_block`'s bore rim chamfered (PF6697), what its points file cannot hold: the
//! points' relative allowance is 7 mm3 on this body and the whole chamfer removes less than 9.

use scx_lab::case::Value;
use scx_lab::run::{Mode, run_mode_body};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/angled_corner_block.rhai");

/// The body before the rim's chamfer, by the corner's size (both kernels, to 1e-9).
const BEFORE: [(f64, f64); 2] = [(15.0, 71_393.278_961), (10.0, 71_458.787_131)];

/// What the rim's chamfer of `size` removes under Sample, the block's corner rounded `corner`,
/// and nothing where it is refused.
fn removed(corner: f64, size: f64) -> Option<f64> {
    let p: Point = [
        ("corner_size", Value::Num(corner)),
        ("hole", Value::Text("chamfer".to_string())),
        ("hole_size", Value::Num(size)),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect();
    let (m, _) = run_mode_body(&load(CASE, &p).unwrap_or_default(), Mode::Sample);
    let before = BEFORE.iter().find(|(c, _)| (c - corner).abs() < 1e-9)?.1;
    m.volume.map(|(v, _)| before - v)
}

/// The truth: each foot the size along its own face at every station of the rim (ruling D59).
/// Integrated without a kernel in two ways, the wedge swept along the rim and the chamfer's face
/// seen from above, which agree within 6e-7; on a level top the first and second both give the
/// closed form `(pi / 2) (s^2 / 2) (9 + s / 3)` a quarter to 1e-9 (docs/12
/// `chamfer-open-chain-one-offset`).
#[test]
#[ignore = "PF6697: an open chain keeps one pair of offsets until PF1992 lands"]
fn the_bore_rims_chamfer_holds_its_size_at_every_station() {
    for (corner, size, truth) in [
        (15.0, 0.25, 0.371_003),
        (15.0, 0.5, 1.521_704),
        (15.0, 1.0, 6.388_563),
        (10.0, 1.0, 8.785_122),
    ] {
        let got = removed(corner, size);
        assert!(
            got.is_some_and(|r| (r - truth).abs() < 1e-4),
            "corner {corner}, size {size}: {got:?}, not {truth}"
        );
    }
}

/// Today's removals, which are no truth. When this fails because the rim's law changed, delete
/// it, un-ignore the test above and take the points' new answers.
#[test]
fn the_bore_rims_chamfer_keeps_todays_volume_until_pf1992() {
    for (corner, size, today) in [
        (15.0, 0.25, 1.436_135),
        (15.0, 0.5, 6.253_822),
        (10.0, 1.0, 4.558_606),
    ] {
        let got = removed(corner, size);
        assert!(
            got.is_some_and(|r| (r - today).abs() < 1e-3),
            "corner {corner}, size {size}: {got:?}, not {today}"
        );
    }
}
