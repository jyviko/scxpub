// Written for solidcorex. Apache-2.0.
//! A rounded top moved down into a bore (the pin's #38016, solidcraft#37597; row `PF7862`): the
//! bore opens into a groove that cuts the top in two, and the round goes back on both sides of
//! it. One side came back with its edge sharp, and nothing said so.
//!
//! The volume by hand: the box less the round and the bores, and what these share, which is the
//! round's depth times the bore's width at each height the round spans.

#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_bodyq::nurbs_twin_of;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces};
use scx_surface::Surface;

use crate::sc_b12::{block, cut, face_at, fillet, frame, mm, offset_at, rel, vol, with_cx};

/// A 60 x 30 x 20 box, its top front edge rounded `r`, with a bore of radius 3 from front to
/// back about each `x` at height 9, its seam `seam` degrees round from +x towards +z.
fn bored(r: f64, seam: f64, xs: &[f64]) -> Brep {
    let b = fillet(
        &block([0.0; 3], [60.0, 30.0, 20.0]),
        &[[30.0, 0.0, 20.0]],
        r,
    );
    let (s, c) = seam.to_radians().sin_cos();
    xs.iter().fold(b, |b, &x| {
        let f = frame([x, -10.0, 9.0], [0.0, 1.0, 0.0], [c, 0.0, s]);
        let bore = with_cx(|cx| scx_make::cylinder(&f, mm(3.0), mm(50.0), cx)).unwrap();
        cut(&b, &bore.body)
    })
}

/// What is left of [`bored`] with its top at `h`, inside the height of its `n` bores.
fn left(h: f64, r: f64, n: f64) -> f64 {
    let up = h - 9.0;
    let half = (9.0 - up * up).sqrt();
    let bore = 4.5 * PI + up * half + 9.0 * up.atan2(half);
    // by the angle round the fillet, which is smooth: `t = r sin a` up it, `r (1 - cos a)` deep
    let steps = 2000_u32;
    let da = 0.5 * PI / f64::from(2 * steps);
    let sum: f64 = (0..=2 * steps)
        .map(|i| {
            let a = da * f64::from(i);
            let z = up - r + r * a.sin();
            let weight = match i {
                0 => 1.0,
                i if i == 2 * steps => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * r * (1.0 - a.cos()) * 2.0 * (9.0 - z * z).sqrt() * r * a.cos()
        })
        .sum();
    1800.0 * h - 60.0 * r * r * (1.0 - 0.25 * PI) - n * (30.0 * bore - sum * da / 3.0)
}

/// What is wrong with `b` as a sound solid of the volume `want`.
fn wrong(b: &Brep, want: f64) -> Option<String> {
    let c = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    let got = vol(b);
    (!(c.is_clean() && c.class == Class::Solid) || rel(got, want) > 1e-9)
        .then(|| format!("{got} for {want}, {c:?}"))
}

/// The seam at each side of the groove's lips and of the rounds' rails, both radii at both
/// heights, and two bores, which cut the top in three.
#[test]
fn a_rounded_top_moved_down_into_bores_keeps_its_round_on_every_piece() {
    let mut bad = Vec::new();
    for (xs, seam, h, r) in [
        (&[22.0][..], 0.0, 11.0, 1.0),
        (&[22.0], 30.0, 11.0, 1.5),
        (&[22.0], 90.0, 11.44, 1.0),
        (&[22.0], 150.0, 11.44, 3.0),
        (&[22.0], 270.0, 11.44, 3.0),
        (&[22.0, 40.0], 30.0, 11.44, 3.0),
        (&[22.0, 40.0], 150.0, 11.0, 1.0),
    ] {
        let what = format!("{} bores, seam {seam}, top {h}, r {r}", xs.len());
        let b = bored(r, seam, xs);
        let want = left(h, r, if xs.len() == 1 { 1.0 } else { 2.0 });
        let found = match offset_at(&b, &[([50.0, 16.0, 20.0], h - 20.0)]) {
            Err(e) => Some(format!("{e:?}")),
            Ok(b) => wrong(&b, want),
        };
        bad.extend(found.map(|w| format!("{what}: {w}")));
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The same with the bore's wall, or every face, on its net: right, or refused by name before
/// any round goes back, never a round missing.
#[test]
fn a_rounded_top_moved_down_on_nets_is_right_or_refused() {
    let (h, r) = (11.44, 3.0);
    let b = bored(r, 30.0, &[22.0]);
    let bore: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius() == mm(3.0) && c.frame().z().y.abs() > 0.5))
        .map(scx_brep::Face::id)
        .collect();
    assert!(!bore.is_empty());
    let every: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    for nets in [&bore, &every] {
        let twin = nurbs_twin_of(&b, nets).unwrap().body;
        let top = face_at(&twin, [50.0, 16.0, 20.0]);
        for (proofs, off) in [(Proofs::Prove, false), (Proofs::Sample, true)] {
            let doc = Document::default();
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(off);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            match offset_faces(&twin, &[(top, mm(h - 20.0))], Join::Extend, &mut cx) {
                Ok(made) => assert_eq!(wrong(&made.body, left(h, r, 1.0)), None, "{proofs:?}"),
                Err(e) => assert!(
                    matches!(
                        e,
                        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
                    ),
                    "{proofs:?}: {e:?}"
                ),
            }
        }
    }
}

/// Two unlike rounds along one edge, parted by a slot, and the bore under one of them: three
/// pieces for two rounds, one of them ending on the slot and the groove, which are neither
/// round's own ends. Refused, not built with an edge left sharp.
#[test]
fn unlike_rounds_with_one_of_them_cut_are_refused() {
    let b = cut(
        &block([0.0; 3], [60.0, 30.0, 20.0]),
        &block([20.0, -1.0, 5.0], [4.0, 6.0, 16.0]),
    );
    let b = fillet(&b, &[[10.0, 0.0, 20.0]], 1.0);
    let b = fillet(&b, &[[50.0, 0.0, 20.0]], 2.0);
    let f = frame([42.0, -10.0, 9.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let bore = with_cx(|cx| scx_make::cylinder(&f, mm(3.0), mm(50.0), cx)).unwrap();
    let made = offset_at(&cut(&b, &bore.body), &[([50.0, 16.0, 20.0], -8.56)]);
    let why = made.map(|b| vol(&b)).unwrap_err();
    assert!(format!("{why:?}").contains("NoEdge"), "{why:?}");
}
