// Written for solidcorex. Apache-2.0.
//! A round or chamfer of the one picked edge of a flat top, wider than the top is deep (row
//! `PF8550`, Brett's case-lab report on `disc_rim_overflow`: two bites whose circles cross just
//! inside the rim leave a sliver of the disc between them). The top goes whole, its walls stay
//! and meet the blend and each other.
//!
//! The parts are 20 high, their picked edge at 50 from the axis (an arc) or on the plane `x = 50`
//! (a line). Their walls are two bites of radius 10 about `(45, +-9.5)`, which cross at
//! `x = 45 + sqrt(9.75) = 48.1225`, or two planes from `(48, 0)` out at one in two.
//!
//! Expected, by hand: the blend takes the integral over the depth of the top's width there times
//! the height the section loses there, `r - sqrt(r^2 - (r - d)^2)` at depth `d` under a round and
//! `r - d` under a chamfer; the width is an arc's, `2 rho theta(rho)`, or a chord's. By tanh-sinh
//! quadrature, to 1e-12.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
use scx_blend::{BlendAsk, BlendOptions};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, common, cut, cylinder, edge_at, sound, union, vol};

/// `f` under a fresh operation context running `proofs`.
fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}
/// The upright through cylinder of radius `r` about `(x, y)`.
fn up(x: f64, y: f64, r: f64) -> Brep {
    cylinder([x, y, -1.0], [0.0, 0.0, 1.0], r, 22.0)
}
/// The walls cut by the two bites, and the piece between them alone.
fn bitten(of: &Brep) -> Brep {
    cut(&cut(of, &up(45.0, 9.5, 10.0)), &up(45.0, -9.5, 10.0))
}

fn alone(of: &Brep) -> Brep {
    common(&bitten(of), &block([45.0, -4.0, -1.0], [10.0, 8.0, 22.0]))
}

fn disc() -> Brep {
    common(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 50.0, 40.0),
        &block([-100.0, -100.0, -1.0], [200.0, 200.0, 21.0]),
    )
}

fn slab() -> Brep {
    block([0.0, -30.0, 0.0], [50.0, 60.0, 20.0])
}

/// How an ask is made of edges and a size.
type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

/// `body` with the edges at `at` blended by `ask` at `r`: sound in both modes, `lost` smaller,
/// with `faces` faces and `made` of them the blend's.
fn takes(
    name: &str,
    body: &Brep,
    at: &[[f64; 3]],
    (ask, r): (Ask, f64),
    lost: f64,
    faces: [usize; 2],
) {
    let picks: Vec<EdgeId> = at.iter().map(|p| edge_at(body, *p)).collect();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = with_proofs(proofs, |cx| {
            let asks = [ask(picks.clone(), r)];
            scx_blend::blend_with(body, &asks, &BlendOptions::default(), cx)
        })
        .unwrap_or_else(|e| panic!("{name} {r} {proofs:?}: {e:?}"));
        let out = &done.done.body;
        sound(&format!("{name} {r} {proofs:?}"), out);
        let gone = vol(body) - vol(out);
        assert!((gone - lost).abs() < 1e-6, "{name} {r} {proofs:?}: {gone}");
        assert_eq!(
            [out.faces().len(), done.made.len()],
            faces,
            "{name} {r} {proofs:?}"
        );
        assert!(
            done.made.iter().all(|m| picks.contains(&m.edge())),
            "{name} {r}"
        );
    }
}

const RIM: [[f64; 3]; 1] = [[50.0, 0.0, 20.0]];

/// Shallower than the top is deep, its corner stays; past it the top goes: six faces, then five.
#[test]
fn a_sliver_between_two_bites_loses_its_top_to_a_wide_blend() {
    let body = alone(&disc());
    for (ask, r, lost, faces) in [
        (round_ask as Ask, 0.5, 0.082_999_935, 6),
        (round_ask, 3.0, 1.965_868_771, 5),
        (round_ask, 10.0, 9.826_768_624, 5),
        (chamfer_ask, 3.0, 3.431_870_976, 5),
        (chamfer_ask, 10.0, 13.422_517_135, 5),
    ] {
        takes("bites in a disc", &body, &RIM, (ask, r), lost, [faces, 1]);
    }
}

/// The same on a straight edge between the bites, and on an arc between two flat walls.
#[test]
fn a_top_of_other_walls_goes_the_same_way() {
    let body = alone(&slab());
    takes(
        "bites in a slab",
        &body,
        &RIM,
        (round_ask, 10.0),
        9.856_035_813,
        [5, 1],
    );
    takes(
        "bites in a slab",
        &body,
        &RIM,
        (chamfer_ask, 3.0),
        3.442_059_183,
        [5, 1],
    );
    let body = common(&disc(), &wedge());
    takes(
        "flats in a disc",
        &body,
        &RIM,
        (round_ask, 10.0),
        13.353_175_258,
        [5, 1],
    );
    takes(
        "flats in a disc",
        &body,
        &RIM,
        (chamfer_ask, 10.0),
        18.603_831_546,
        [5, 1],
    );
}

/// Standing on a plate, the sliver's top goes and the plate under it is left alone.
#[test]
fn a_sliver_on_a_plate_loses_only_its_top() {
    let plate = cylinder([0.0; 3], [0.0, 0.0, 1.0], 50.0, 5.0);
    let body = union(&alone(&disc()), &plate);
    let faces = body.faces().len();
    takes(
        "on a plate",
        &body,
        &RIM,
        (round_ask, 10.0),
        9.826_768_624,
        [faces, 1],
    );
}

/// Brett's body: bites about rim points 23 degrees apart, whose circles cross 0.21 inside the
/// rim. Both pieces' rims are blended, each by itself: the sliver loses its top, and the rest is
/// blended up to the bites, its neck behind them kept sharp as at 22.9 degrees, where there is no
/// sliver. Volumes: the disc less the bites by the lens at each radius, less what the blend takes.
#[test]
fn the_sliver_beside_its_disc_is_blended_with_it() {
    let on_rim = |at: f64| {
        let a = at.to_radians();
        up(50.0 * fmath::cos(a), 50.0 * fmath::sin(a), 10.0)
    };
    let body = cut(&cut(&disc(), &on_rim(11.5)), &on_rim(-11.5));
    assert_eq!(body.lumps().count(), 2);
    let sharp = 151_064.720_953_42;
    assert!((vol(&body) - sharp).abs() < 1e-6);
    let both = [[50.0, 0.0, 20.0], [-50.0, 0.0, 20.0]];
    for (ask, r, whole) in [
        (round_ask as Ask, 10.0, 145_436.638_334_45),
        (round_ask, 0.5, 151_050.050_709_11),
        (chamfer_ask, 0.5, 151_030.580_350_12),
    ] {
        takes(
            "bites 23 apart",
            &body,
            &both,
            (ask, r),
            sharp - whole,
            [11, 2],
        );
    }
}

/// The upright prism between the two planes from `(48, 0)`.
fn wedge() -> Brep {
    use scx_num::{
        frame::Frame,
        units::Length,
        vector2d::Point2,
        vector3d::{Point3, Vec3},
    };
    let [a, b, c] = [[48.0, 0.0], [60.0, -6.0], [60.0, 6.0]].map(|[x, y]| Point2::new(x, y));
    let segs = [(a, b), (b, c), (c, a)]
        .map(|(p, q)| scx_planar::Segment::line(p, q))
        .to_vec();
    with_proofs(Proofs::Sample, |cx| {
        let reg = scx_planar::Region::new(segs, Vec::new(), cx.doc.resolution()).unwrap();
        let f = Frame::new(
            Point3::new(0.0, 0.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        scx_make::extrude(
            &reg,
            &f,
            scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(22.0)),
            cx,
        )
        .unwrap()
        .body
    })
}

/// Rounded 12, wider than the bites' radius, the disc's round passes right over both bites and is
/// one with the sliver's (row PF8693): the rounded disc less both, 142997.729258 by the quadrature
/// of `round_over_opening`, never one piece alone.
#[test]
fn a_round_over_both_bites_does_not_take_the_sliver_alone() {
    let on_rim = |at: f64| {
        let a = at.to_radians();
        up(50.0 * fmath::cos(a), 50.0 * fmath::sin(a), 10.0)
    };
    let body = cut(&cut(&disc(), &on_rim(11.5)), &on_rim(-11.5));
    let picks = vec![
        edge_at(&body, [50.0, 0.0, 20.0]),
        edge_at(&body, [-50.0, 0.0, 20.0]),
    ];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = with_proofs(proofs, |cx| {
            let asks = [round_ask(picks.clone(), 12.0)];
            scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body;
        sound(&format!("both bites {proofs:?}"), &done);
        let v = vol(&done);
        assert!((v - 142_997.729_258).abs() < 1e-5, "{proofs:?}: {v}");
        assert_eq!(done.faces().len(), 11, "{proofs:?}");
    }
}

/// A tab on one of the flat walls within the round's depth joins the column to what is beside it:
/// the round is refused, or the tab is left whole and in one piece with the part. Below that
/// depth it is no concern of the round's, which takes what it takes without the tab.
#[test]
fn a_tab_on_a_wall_is_never_cut_off() {
    let plain = common(&disc(), &wedge());
    let tab = |z: f64| block([48.9, 0.35, z], [0.2, 1.65, 1.0]);
    let body = union(&plain, &tab(17.0));
    assert_eq!(body.lumps().count(), 1);
    let picks = vec![edge_at(&body, RIM[0])];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let done = with_proofs(proofs, |cx| {
            let asks = [round_ask(picks.clone(), 10.0)];
            scx_blend::blend_with(&body, &asks, &BlendOptions::default(), cx)
        });
        match done {
            Err(e) => assert!(
                e.input_entities()
                    .contains(&scx_brep::Entity::Edge(picks[0])),
                "{proofs:?}: {e:?}"
            ),
            Ok(done) => {
                let out = &done.done.body;
                sound(&format!("tab {proofs:?}"), out);
                assert_eq!(out.lumps().count(), 1, "{proofs:?}");
                // the part of the tab clear of the wall
                let clear = block([48.8, 0.6, 16.9], [0.4, 1.5, 1.2]);
                let left = vol(&common(out, &clear));
                assert!((left - 0.2 * 1.4).abs() < 1e-9, "{proofs:?}: {left}");
            }
        }
    }
    let low = union(&plain, &tab(2.0));
    let faces = low.faces().len();
    takes(
        "a tab below the round",
        &low,
        &RIM,
        (round_ask, 10.0),
        13.353_175_258,
        [faces, 1],
    );
}

/// The other picks' warnings come with the body as they do without the sliver: a ball's eight
/// arcs whose rounds its chamfers take whole are each named, by the edges of the body given.
#[test]
fn the_other_picks_warnings_are_kept() {
    use crate::arcs_used_up::{arcs, capped, chamfer, round};
    let ball = capped(14.2, [0.0; 3]);
    let body = union(&common(&disc(), &wedge()), &ball);
    let (z, xy): (Vec<_>, Vec<_>) = arcs(&body)
        .into_iter()
        .filter(|a| a.2.x < 20.0)
        .partition(|a| a.1[2] != 0);
    let [z, xy] = [z, xy].map(|v| v.into_iter().map(|a| a.0).collect::<Vec<_>>());
    assert_eq!((z.len(), xy.len()), (8, 16));
    let others = [chamfer(xy, 4.0), round(z.clone(), 0.5)];
    let rim = edge_at(&body, RIM[0]);
    let run = |asks: &[BlendAsk]| {
        with_proofs(Proofs::Sample, |cx| {
            scx_blend::blend_with(&body, asks, &BlendOptions::default(), cx)
        })
        .unwrap_or_else(|e| panic!("{e:?}"))
    };
    let not_honoured = |b: &scx_blend::Blended| -> Vec<scx_brep::op::Warning> {
        b.done
            .report
            .warnings
            .iter()
            .filter(|w| matches!(w.kind, scx_brep::op::WarningKind::PickNotHonoured { .. }))
            .copied()
            .collect()
    };
    let alone = run(&others);
    let both = run(&[others[0].clone(), round(vec![rim], 10.0), others[1].clone()]);
    let named = not_honoured(&alone);
    assert_eq!(named.len(), z.len(), "{named:?}");
    assert_eq!(not_honoured(&both), named);
    let lost = vol(&alone.done.body) - vol(&both.done.body);
    assert!((lost - 13.353_175_258).abs() < 1e-6, "{lost}");
}

/// The block `[0, 10] x [0, 10]`, 20 high, carried on past `(0, 10)` by a side that is an arc of 30,
/// hollow, and leaves the block's own side outward by `leave` degrees.
fn turned_out(leave: f64) -> Brep {
    let (a, turn) = (leave.to_radians(), 0.2);
    let c = [-30.0 * fmath::cos(a), 10.0 - 30.0 * fmath::sin(a)];
    let far = [
        c[0] + 30.0 * fmath::cos(a + turn),
        c[1] + 30.0 * fmath::sin(a + turn),
    ];
    crate::sc::extrude_xy(
        vec![
            crate::sc::line([0.0, 0.0], [10.0, 0.0]),
            crate::sc::line([10.0, 0.0], [10.0, far[1]]),
            crate::sc::line([10.0, far[1]], far),
            crate::sc::arc(c, 30.0, a + turn, -turn),
            crate::sc::line([0.0, 10.0], [0.0, 0.0]),
        ],
        Vec::new(),
        0.0,
        20.0,
    )
}

/// Where the end's hollow side turns out past the edge, some of the top lies beyond the edge's end
/// (row PF9226), and a blend wider than the top does not take it whole. A chamfer of 11 took
/// 953.12 and 891.75 there, for 600 on the edge's own length, with nothing said: it is refused. A round
/// of 11 beside the 5 degree side takes its section on the edge's length alone, clipped at the far
/// side 10 in.
#[test]
fn a_top_that_runs_on_past_the_edges_end_is_not_taken_whole() {
    let blend = |body: &Brep, (ask, r): (Ask, f64), proofs| {
        let e = edge_at(body, [0.0, 5.0, 20.0]);
        with_proofs(proofs, |cx| {
            scx_blend::blend_with(body, &[ask(vec![e], r)], &BlendOptions::default(), cx)
        })
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for leave in [5.0, 30.0] {
            let body = turned_out(leave);
            for size in [10.1, 11.0] {
                let said = blend(&body, (chamfer_ask, size), proofs);
                assert!(
                    matches!(
                        said,
                        Err(scx_blend::InsertError::Corner { .. }
                            | scx_blend::InsertError::TooLarge { .. })
                    ),
                    "{leave} {size} {proofs:?}: {:?}",
                    said.map(|m| vol(&body) - vol(&m.done.body))
                );
            }
        }
        // 10 times the integral of 11 - sqrt(121 - (11 - x)^2) over x from 0 to 10
        let r = 11.0_f64;
        let under =
            0.5 * r * r * (fmath::asin(1.0) - fmath::asin(1.0 / r)) - 0.5 * 120.0_f64.sqrt();
        let want = 10.0 * (10.0 * r - under);
        let body = turned_out(5.0);
        let out = blend(&body, (round_ask, r), proofs).unwrap().done.body;
        sound(&format!("a round of 11 {proofs:?}"), &out);
        let gone = vol(&body) - vol(&out);
        assert!((gone - want).abs() < 1e-6, "{proofs:?}: {gone} for {want}");
    }
}
