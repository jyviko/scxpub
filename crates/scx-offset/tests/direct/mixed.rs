// Written for solidcorex. Apache-2.0.
//! Moved corners between two rounds of opposite convexity, against solidcore's volumes.
use super::{Affine, mm};
use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::{
    Brep, Document, EdgeId, FaceId,
    op::{Cx, NoTrace, Scratch, Settings},
};
use scx_local::Motion;
use scx_num::{
    budget::{Budget, Stop},
    cert::Proofs,
    vector3d::{Point3, Vec3},
};
use scx_offset::direct;
use scx_surface::blend::Section;

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A face, how far it moves and the volume then.
type Move = (u32, f64, f64);
/// The sharp solid, its rounded edges, their radius, how near the volumes lie and the moves.
type Case = (&'static str, [u32; 2], f64, f64, &'static [Move]);

/// solidcore refuses each of these moves on the rounded solid. The volumes are its own: the
/// sharp solid's face moved, then its two edges rounded. On the landing the two kernels agree
/// to 1e-8. On the post solidcore's rolling round is a fit, and the solid before any move
/// already differs by 2.8e-4, so the moves are held to that.
#[test]
fn moved_mixed_corners_enclose_the_volume_of_a_fresh_blend() {
    let landing = include_str!("../../../scx-blend/tests/data/mixed_landing.txt");
    let post = include_str!("../data/round_on_post.scx.txt");
    let cases: [Case; 2] = [
        (
            landing,
            [25, 12],
            0.25,
            1e-6,
            &[
                (0, 0.7, 11_825.566_205_268_4),
                (6, -0.1, 11_525.371_289_973_0),
                (11, 0.2, 11_547.367_464_814_0),
            ],
        ),
        (
            post,
            [18, 22],
            0.35,
            4e-4,
            &[
                (2, 0.2, 9_893.584_697_694_1),
                (8, -0.1, 9_812.004_122_438_6),
            ],
        ),
    ];
    let turned = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
    for (text, edges, radius, within, moves) in cases {
        for (proofs, place) in [
            (Proofs::Prove, Affine::translation(Vec3::ZERO)),
            (Proofs::Sample, turned),
        ] {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let read = scx_record::read_text(text, &doc, scx_record::Limits::default()).unwrap();
            let mut draft = read.edit();
            draft.transform(&place, &doc).unwrap();
            let sharp = draft.finish(&doc).unwrap().0;
            let ask = BlendAsk {
                edges: edges.map(EdgeId::from_raw).to_vec(),
                size: Size::Radius(mm(radius)),
                section: Section::Circle,
            };
            let options = BlendOptions {
                turn: TurnChoice::Mitre,
                ..BlendOptions::default()
            };
            let body = blend_with(&sharp, &[ask], &options, cx).unwrap().done.body;
            for &(face, by, truth) in moves {
                let pick = [FaceId::from_raw(face)];
                let by = Motion::Offset(mm(by));
                let once = direct::move_faces(&body, &pick, by, cx).unwrap().body;
                let drag = direct::prepare(&body, &pick, cx).unwrap();
                let dragged = drag.apply(by, cx).unwrap().body;
                for b in [&once, &dragged] {
                    let v = volume(b);
                    assert!((v - truth).abs() < within, "{proofs:?} {face}: {v} {truth}");
                    let full = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
                    assert!(full.is_clean(), "{proofs:?} {face}: {full:?}");
                }
            }
        }
    }
}
