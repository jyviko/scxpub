// Written for solidcorex. Apache-2.0.
//! A step's concave edge `K` ending on a wall that bends both ways (row `PF7279`), every other
//! edge rounded 0.5 beside it: the solid a ball of 0.5 rolled round the body with its concave
//! edges filled leaves. The volumes are that ball's, from outside the kernel: the Steiner sum
//! over the set of the ball's centres (its volume, area and mean curvature by Gauss-Legendre,
//! the same to 1e-9 at 16 and 28 points), with the crease of the two larger rounds beside `K`
//! where `K` is under 0.5, held by a sliced integral of that corner that uses no such sum.
//! The one-pass patch `K` had at the wall is up to 0.03 mm3 out with a clean check, solidcore's too
//! (bug:pin-step-edge-on-a-curved-wall-not-rolled).

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::vol;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with(Proofs::Prove, f)
}

fn at(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn bx(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = at(lo, Vec3::Z, Vec3::X);
    made(|cx| scx_make::block(&f, size.map(mm), cx).unwrap().body)
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    made(|cx| boolean(a, b, op, cx).unwrap().body)
}

/// The block `[-5, 5]^3` with its `+x` side `wall`.
fn walled(wall: &str) -> Brep {
    let block = || bx([-5.0; 3], [10.0; 3]);
    let f = |o: [f64; 3]| at(o, Vec3::Z, Vec3::X);
    let (b, side) = match wall {
        "torusz" => (
            block(),
            made(|cx| {
                scx_make::torus(&f([-15.0, 0.0, -1.0]), mm(12.0), mm(8.0), cx)
                    .unwrap()
                    .body
            }),
        ),
        "torusy" => (
            block(),
            made(|cx| {
                scx_make::torus(
                    &at([-15.0, 0.0, 0.0], Vec3::Y, Vec3::X),
                    mm(12.0),
                    mm(8.0),
                    cx,
                )
                .unwrap()
                .body
            }),
        ),
        _ => {
            let r: f64 = wall.trim_start_matches("sph").parse().unwrap();
            (
                block(),
                made(|cx| {
                    scx_make::sphere(&f([5.0 - r, 0.0, 0.0]), mm(r), cx)
                        .unwrap()
                        .body
                }),
            )
        }
    };
    joined(&b, &side, BooleanOp::Intersect)
}

/// [`walled`] less the L-step `x >= 0, y >= 1, z >= 0`.
fn step(wall: &str) -> Brep {
    let tool = bx([0.0, 1.0, 0.0], [30.0, 6.0, 6.0]);
    joined(&walled(wall), &tool, BooleanOp::Subtract)
}

/// `K` (the edge along `x` through `y = 1, z = 0`) and every other edge but seams.
fn picks(b: &Brep) -> (EdgeId, Vec<EdgeId>) {
    let on = |p: Point3| (p.y - 1.0).abs() < 1e-7 && p.z.abs() < 1e-7;
    let k: Vec<EdgeId> = b
        .edges()
        .filter(|e| e.ends().iter().all(|v| on(b.vertex(*v).unwrap().point())))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(k.len(), 1);
    let rest = b
        .edges()
        .filter(|e| {
            let fs: Vec<_> = e.fins().map(|f| f.face).collect();
            e.id() != k[0] && fs.first() != fs.last()
        })
        .map(scx_brep::Edge::id)
        .collect();
    (k[0], rest)
}

/// How far a body may stand off its truth, mm3. A traced round's fit moves a body by its
/// tolerance over the round's strip; under `Sample` the torus's rounds are held to less. Both are
/// far under what the one-pass patch is out by, 4.6e-3 and more.
fn within(proofs: Proofs) -> f64 {
    if matches!(proofs, Proofs::Prove) {
        1e-7
    } else {
        3e-5
    }
}

/// [`step`]'s body on `wall`, `K` rounded each size and every other edge 0.5 in one call, under
/// `Sample` and `Prove`: a solid with nothing for the Full check to say, at its truth.
fn rolls(wall: &str, truths: [(f64, f64); 5]) {
    let b = step(wall);
    let (kk, rest) = picks(&b);
    let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    for (k, truth) in truths {
        let asks = [ask(rest.clone(), 0.5), ask(vec![kk], k)];
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let at = format!("{wall} K {k} {proofs:?}");
            with(proofs, |cx| {
                let done = blend_with(&b, &asks, &BlendOptions::default(), cx)
                    .unwrap_or_else(|e| panic!("{at}: {e:?}"))
                    .done
                    .body;
                let v = vol(&done);
                assert!((v - truth).abs() <= within(proofs), "{at}: {v} for {truth}");
                let found = scx_check::check(&done, cx, scx_check::Scope::Full).unwrap();
                assert!(found.is_clean(), "{at}: {found:?}");
            });
        }
    }
}

#[test]
fn a_step_s_edge_rolls_off_a_sphere_of_20() {
    rolls(
        "sph20",
        [
            (0.3, 861.737_598_538),
            (0.5, 861.907_882_283),
            (0.7, 862.164_363_023),
            (1.0, 862.708_377_970),
            (1.5, 864.037_523_163),
        ],
    );
}

#[test]
fn a_step_s_edge_rolls_off_a_sphere_of_12() {
    rolls(
        "sph12",
        [
            (0.3, 838.790_038_470),
            (0.5, 838.960_070_368),
            (0.7, 839.215_880_543),
            (1.0, 839.757_767_235),
            (1.5, 841.078_785_951),
        ],
    );
}

#[test]
fn a_step_s_edge_rolls_off_a_sphere_of_8() {
    rolls(
        "sph8",
        [
            (0.3, 805.259_304_480),
            (0.5, 805.429_061_870),
            (0.7, 805.684_067_629),
            (1.0, 806.223_322_771),
            (1.5, 807.534_118_864),
        ],
    );
}

#[test]
fn a_step_s_edge_rolls_off_a_torus_about_the_step_s_upright() {
    rolls(
        "torusz",
        [
            (0.3, 834.927_144_740),
            (0.5, 835.095_071_510),
            (0.7, 835.347_427_434),
            (1.0, 835.881_109_503),
            (1.5, 837.178_448_340),
        ],
    );
}

#[test]
fn a_step_s_edge_rolls_off_a_torus_about_the_step_s_width() {
    rolls(
        "torusy",
        [
            (0.3, 835.910_864_443),
            (0.5, 836.080_035_687),
            (0.7, 836.334_378_162),
            (1.0, 836.872_686_041),
            (1.5, 838.183_098_114),
        ],
    );
}
