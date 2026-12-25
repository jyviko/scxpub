// Written for solidcorex. Apache-2.0.
//! A round that runs into chamfers at a corner, all asked in one blend (row `PF8759`): it ends
//! on the chamfers, as when they are there already. The corner was filled past them, adding 32
//! mm3 to a body the round was to cut.
//!
//! Truth: a convex corner's body is the planes' own (the walls, the wide face, the narrow face
//! and the chamfers) less what lies outside the ball's cylinder on the corner edge, so what the
//! round takes off is the length of each line along the edge from the wide face to the nearest
//! of the others, over the section between the cylinder and the walls ([`off_a_corner`]). No
//! kernel call.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, Chamfer, InsertError, Size, blend_with};
use scx_bodyq::nurbs_twin_of;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_taper::Taper;

use crate::sc::{block, cut, edges_at, frame, mm, polygon, sound, vol, with_cx};

type V = [f64; 3];

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// The box of the report: 50 x 30 where its walls' lines meet the plane z = 18, 14 tall, its
/// walls leaning in by `draft` degrees; or the same as a pocket in a block's top, upside down.
fn leaning_box(draft: f64, pocket: bool) -> Brep {
    let t = fmath::tan(draft.to_radians());
    let (hx, hy) = (25.0 + 18.0 * t, 15.0 + 18.0 * t);
    let up = if pocket { -1.0 } else { 1.0 };
    let f = frame([0.0; 3], [0.0, 0.0, up], [1.0, 0.0, 0.0]);
    let inside = with_cx(|cx| {
        let outline = polygon(&[[-hx, -hy], [hx, -hy], [hx, hy], [-hx, hy]]);
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let span = scx_taper::Span::new(mm(0.0), mm(14.0));
        let lean = Taper::new(draft.to_radians(), Corner::Extend);
        scx_taper::extrude(&region, &f, span, lean, cx)
            .unwrap()
            .body
    });
    if pocket {
        cut(&block([-70.0, -60.0, -20.0], [140.0, 120.0, 20.0]), &inside)
    } else {
        inside
    }
}

/// Points on the four edges of the narrow face, and on the four corner edges: `posts[i]` runs up
/// to where `rim[i]` and `rim[i + 1]` meet.
fn picks(draft: f64, pocket: bool) -> ([V; 4], [V; 4]) {
    let t = fmath::tan(draft.to_radians());
    let up = if pocket { -1.0 } else { 1.0 };
    let (x, y, z) = (25.0 + 4.0 * t, 15.0 + 4.0 * t, 14.0 * up);
    let (cx, cy, cz) = (25.0 + 16.5 * t, 15.0 + 16.5 * t, 1.5 * up);
    (
        [[0.0, -y, z], [x, 0.0, z], [0.0, y, z], [-x, 0.0, z]],
        [[cx, -cy, cz], [cx, cy, cz], [-cx, cy, cz], [-cx, -cy, cz]],
    )
}

/// What a round of `r` takes off one corner edge of [`leaning_box`] whose rim edges are
/// chamfered `sizes` back (module docs): the 8-point Gauss rule on `n` by `n` panels, the
/// nearest plane changing along a line across them.
fn off_with(draft: f64, sizes: [f64; 2], r: f64, n: u32) -> f64 {
    const RULE: [(f64, f64); 4] = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_361_98),
        (0.525_532_409_916_329, 0.313_706_645_877_887_27),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
        (0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
    ];
    let a = draft.to_radians();
    let (s, c, t) = (fmath::sin(a), fmath::cos(a), fmath::tan(a));
    let (hx, hy) = (25.0 + 18.0 * t, 15.0 + 18.0 * t);
    // the walls square to x and y, and their edges with the narrow face at z = 14
    let walls = [Vec3::new(c, 0.0, s), Vec3::new(0.0, c, s)];
    let tops = [
        Vec3::new(hx - 14.0 * t, 0.0, 14.0),
        Vec3::new(0.0, hy - 14.0 * t, 14.0),
    ];
    // each chamfer's plane, through the foot `size` back on the narrow face
    let mut over = vec![(Vec3::Z, 14.0)];
    for i in 0..2 {
        let out = [Vec3::X, Vec3::Y][i];
        let normal = (out * c + Vec3::Z * (1.0 + s)).normalized().unwrap();
        over.push((*normal, normal.dot(tops[i] - out * sizes[i])));
    }
    let along = *walls[0].cross(walls[1]).normalized().unwrap();
    let foot = Vec3::new(hx, hy, 0.0);
    let wide = fmath::acos(walls[0].dot(walls[1]));
    let mid = (walls[0] + walls[1]).normalized().unwrap();
    let axis = foot - mid * (r / fmath::cos(wide / 2.0));
    let side = (walls[1] - walls[0] * walls[0].dot(walls[1]))
        .normalized()
        .unwrap();
    let nodes: Vec<(f64, f64)> = (0..n)
        .flat_map(|k| {
            RULE.iter().flat_map(move |&(x, w)| {
                let h = 1.0 / f64::from(n);
                [-x, x].map(|x| (h * (f64::from(k) + (x + 1.0) / 2.0), w * h / 2.0))
            })
        })
        .collect();
    let mut sum = 0.0;
    for half in 0..2 {
        for &(x, w) in &nodes {
            let f = wide / 2.0 * (f64::from(half) + x);
            let from_wall = if half == 0 { f } else { wide - f };
            let out = r / fmath::cos(from_wall);
            for &(y, g) in &nodes {
                let q = r + (out - r) * y;
                let p = axis + (walls[0] * fmath::cos(f) + side * fmath::sin(f)) * q;
                let low = -p.z / along.z;
                let high = over
                    .iter()
                    .map(|&(n, d)| (d - n.dot(p)) / n.dot(along))
                    .fold(f64::INFINITY, f64::min);
                sum += w * wide / 2.0 * g * (out - r) * q * (high - low).max(0.0);
            }
        }
    }
    sum
}

/// [`off_with`] 24 panels, and how far that is from 12's.
fn off_a_corner(draft: f64, sizes: [f64; 2], r: f64) -> (f64, f64) {
    let fine = off_with(draft, sizes, r, 24);
    (fine, (fine - off_with(draft, sizes, r, 12)).abs())
}

/// One ask: the edges at these points, chamfered or rounded.
#[derive(Clone)]
enum Ask {
    Chamfer(Vec<V>, f64),
    Round(Vec<V>, f64),
}

fn asks_of(b: &Brep, asks: &[Ask]) -> Vec<BlendAsk> {
    asks.iter()
        .map(|a| match a {
            Ask::Chamfer(p, d) => BlendAsk {
                edges: edges_at(b, p),
                size: Size::Chamfer(Chamfer::Equal(mm(*d))),
                section: Section::Chord,
            },
            Ask::Round(p, r) => BlendAsk {
                edges: edges_at(b, p),
                size: Size::Radius(mm(*r)),
                section: Section::Circle,
            },
        })
        .collect()
}

fn blended(b: &Brep, asks: &[Ask], proofs: Proofs, promote: bool) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks_of(b, asks), &BlendOptions::default(), &mut cx)
}

/// The rim's edges chamfered `sizes` (each pair of opposite edges alike) and `corners` of the
/// corner edges rounded `r`, in one blend: what the rounds take off (or, in a pocket, fill) is
/// the truth, in both orders of the asks and both proofs.
#[track_caller]
fn ends_on(draft: f64, sizes: [f64; 2], r: f64, corners: usize, pocket: bool) {
    let b = leaning_box(draft, pocket);
    let (rim, posts) = picks(draft, pocket);
    let chamfers = [
        Ask::Chamfer(vec![rim[1], rim[3]], sizes[0]),
        Ask::Chamfer(vec![rim[0], rim[2]], sizes[1]),
    ];
    let rounds = Ask::Round(posts[..corners].to_vec(), r);
    let [x, y] = chamfers.clone();
    let (corner, error) = off_a_corner(draft, sizes, r);
    let want = f64::from(u32::try_from(corners).unwrap()) * corner;
    for proofs in BOTH {
        let plain = blended(&b, &chamfers, proofs, true).unwrap().done.body;
        for asks in [
            [x.clone(), y.clone(), rounds.clone()],
            [rounds.clone(), x.clone(), y.clone()],
        ] {
            let what = format!("{draft} {sizes:?} {r} {corners} {pocket} {proofs:?}");
            let got = blended(&b, &asks, proofs, true).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let body = &got.done.body;
            sound(&what, body);
            let off = (vol(&plain) - vol(body)) * if pocket { -1.0 } else { 1.0 };
            assert!(
                (off - want).abs() < 1e-6 + 8.0 * error,
                "{what}: {off}, want {want}"
            );
            // a face for each round, and none between it and the chamfers
            assert_eq!(body.faces().len(), plain.faces().len() + corners, "{what}");
            assert!(got.fills.is_empty(), "{what}");
            // every face is named by the caller's own ask
            for m in &got.made {
                let edges = asks_of(&b, &asks)[m.ask()].edges.clone();
                assert!(edges.contains(&m.edge()), "{what}: {m:?}");
            }
        }
    }
}

/// The volumes worked out apart from this file, by another program.
#[test]
fn the_truth_is_the_reports() {
    for (draft, d, r, known) in [
        (25.0, 8.0, 1.0, 4.549_298),
        (5.0, 6.0, 1.0, 6.893_344),
        (25.0, 2.0, 1.0, 8.176_291),
    ] {
        let (corner, error) = off_a_corner(draft, [d, d], r);
        assert!(
            (4.0 * corner - known).abs() < 1e-6 + 4.0 * error,
            "{draft} {d}"
        );
    }
}

#[test]
fn a_round_ends_on_the_chamfers_it_runs_into() {
    ends_on(25.0, [8.0, 8.0], 1.0, 4, false);
    ends_on(5.0, [6.0, 6.0], 1.0, 4, false);
    ends_on(25.0, [2.0, 2.0], 1.0, 4, false);
    ends_on(0.0, [4.0, 4.0], 1.0, 1, false);
}

#[test]
fn a_round_ends_on_chamfers_of_unlike_sizes() {
    ends_on(5.0, [6.0, 4.0], 1.0, 4, false);
    ends_on(25.0, [3.0, 8.0], 2.0, 1, false);
}

/// Wider than the chamfers the round reaches the narrow face between them too.
#[test]
fn a_round_wider_than_the_chamfers_ends_on_them_and_the_face_between() {
    ends_on(5.0, [1.0, 1.0], 4.0, 1, false);
    ends_on(15.0, [2.0, 2.0], 5.0, 4, false);
}

#[test]
fn a_pocket_s_round_ends_on_its_floor_s_chamfers() {
    ends_on(25.0, [4.0, 4.0], 1.0, 4, true);
    ends_on(5.0, [6.0, 4.0], 1.0, 1, true);
}

/// What the four rounds took off `plain` to leave `got`, against the truth.
#[track_caller]
fn took(what: &str, plain: &Brep, got: &Brep, (corner, error): (f64, f64)) {
    sound(what, got);
    let off = vol(plain) - vol(got);
    let want = 4.0 * corner;
    assert!(
        (off - want).abs() < 1e-6 + 8.0 * error,
        "{what}: {off}, want {want}"
    );
}

#[test]
fn a_turned_and_moved_part_gives_the_same() {
    let (draft, d, r) = (25.0, 8.0, 1.0);
    let (rim, posts) = picks(draft, false);
    let turn =
        Affine::rotation(Point3::new(3.0, -7.0, 2.0), Vec3::new(1.0, 2.0, -0.5), 0.7).unwrap();
    let doc = Document::default();
    let mut edit = leaning_box(draft, false).edit();
    edit.transform(&turn, &doc).unwrap();
    let moved = edit.finish(&doc).map(|(b, _)| b).unwrap();
    let at = |p: &[V]| -> Vec<V> {
        p.iter()
            .map(|p| {
                let q = turn.apply(Point3::new(p[0], p[1], p[2]));
                [q.x, q.y, q.z]
            })
            .collect()
    };
    let asks = [Ask::Chamfer(at(&rim), d), Ask::Round(at(&posts), r)];
    for proofs in BOTH {
        let plain = blended(&moved, &asks[..1], proofs, true).unwrap().done.body;
        let got = blended(&moved, &asks, proofs, true).unwrap().done.body;
        took("moved", &plain, &got, off_a_corner(draft, [d, d], r));
    }
}

/// The faces written as NURBS surfaces, promoted or not: right between square walls; between
/// leaning ones a round on nets does not find where the chamfers' mitre crosses it, and the
/// one blend is refused by that name, as the round alone is on the chamfered body.
#[test]
fn on_nets_the_one_blend_answers_as_the_two_in_turn() {
    for (draft, d, r) in [(0.0, 4.0, 1.0), (25.0, 8.0, 1.0)] {
        let b = leaning_box(draft, false);
        let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let nets = nurbs_twin_of(&b, &faces).unwrap().body;
        let (rim, posts) = picks(draft, false);
        let asks = [Ask::Chamfer(rim.to_vec(), d), Ask::Round(posts.to_vec(), r)];
        for (proofs, promote) in BOTH.into_iter().flat_map(|p| [(p, true), (p, false)]) {
            let plain = blended(&nets, &asks[..1], proofs, promote)
                .unwrap()
                .done
                .body;
            let turn = blended(&plain, &asks[1..], proofs, promote);
            let got = blended(&nets, &asks, proofs, promote);
            if draft > 0.0 {
                for x in [turn, got] {
                    assert!(matches!(x, Err(InsertError::EndFaces { .. })), "{x:?}");
                }
            } else {
                let truth = off_a_corner(draft, [d, d], r);
                took("in turn", &plain, &turn.unwrap().done.body, truth);
                took("on nets", &plain, &got.unwrap().done.body, truth);
            }
        }
    }
}

/// Two rounds and a chamfer keep the pin's three-sided patch (row `PF2442`): the number of
/// rounds decides, at every size.
#[test]
fn two_rounds_and_a_chamfer_keep_their_patch_at_every_size() {
    let b = leaning_box(0.0, false);
    let (rim, posts) = picks(0.0, false);
    for (d, r) in [(0.3, 0.5), (0.5, 0.5), (1.0, 0.5), (2.0, 2.0)] {
        let asks = [
            Ask::Chamfer(vec![rim[0]], d),
            Ask::Round(vec![rim[1], posts[0]], r),
        ];
        let got = blended(&b, &asks, Proofs::Sample, true).unwrap();
        // the box's six, the three blends and the patch
        assert_eq!(got.done.body.faces().len(), 10, "{d} {r}");
    }
}

/// A round that leaves nothing of its walls is refused by name, never built wrong.
#[test]
fn a_round_too_large_beside_the_chamfers_is_refused() {
    let b = leaning_box(5.0, false);
    let (rim, posts) = picks(5.0, false);
    for proofs in BOTH {
        let asks = [
            Ask::Chamfer(rim.to_vec(), 4.0),
            Ask::Round(posts.to_vec(), 40.0),
        ];
        let got = blended(&b, &asks, proofs, true);
        assert!(got.is_err());
    }
}
