// Written for solidcorex. Apache-2.0.
//! Law rounds made in turn, each ending on the earlier rounds (rows `PF6355`, `PF6408`): on
//! planes and on their exact NURBS forms, geometry promotion off for the latter.
//!
//! Truth: a ball of radius `r(s) = rho`, changing at the rate `k` along the straight edge of
//! two square planes, leaves the wedge of points `(a, h)` off the planes with
//! `(a - rho)^2 + (h - rho)^2 - rho^2 - K (a + h - rho)^2 > 0`, `K = k^2 / (1 + k^2)`, on the
//! edge's side: the cone its balls envelop. A law runs over what the earlier rounds left of
//! its edge and goes on in a straight line past both ends, so the rounds in turn leave the
//! union of their wedges, a height field over one plane. The volumes here are that field's
//! integral (midpoint rule, 1500 to 12000 nodes a side, steps in the ratio 4, extrapolated),
//! which reads neither kernel.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, EdgeLaw, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};

/// Ten times the integrals' own error (their last two extrapolations agree to 1e-7).
const WITHIN: f64 = 1e-6;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<R>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

fn made(at: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        p(at[0], at[1], at[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(&Settings::new(), |cx| {
        block(&frame, size.map(Length::from_mm), cx).unwrap().body
    })
}

fn less(a: &Brep, b: &Brep) -> Brep {
    with_cx(&Settings::new(), |cx| {
        boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
    })
}

/// What is left of the edge along axis `axis` through `on`, and its end nearer `from`.
fn left_of(b: &Brep, on: Point3, axis: usize, from: Point3) -> (EdgeId, VertexId) {
    let off = |q: Point3| {
        let mut d = q - on;
        match axis {
            0 => d.x = 0.0,
            1 => d.y = 0.0,
            _ => d.z = 0.0,
        }
        d.length()
    };
    let mut found = b.edges().filter(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        [interval.min(), interval.mid(), interval.max()]
            .iter()
            .all(|&t| off(curve.point(t)) < 1e-6)
    });
    let e = found.next().expect("the edge is there");
    assert!(found.next().is_none(), "one edge at {on:?}");
    let far = |v: VertexId| b.vertex(v).unwrap().point().distance(from);
    let [v, w] = e.ends();
    (e.id(), if far(v) < far(w) { v } else { w })
}

/// On planes and on NURBS faces, each sampled and proved.
const RUNS: [(bool, Proofs); 4] = [
    (false, Proofs::Sample),
    (true, Proofs::Sample),
    (false, Proofs::Prove),
    (true, Proofs::Prove),
];

/// One edge: a point of it, its axis, the point its law starts by, and the law's two radii.
type Turn = (Point3, usize, Point3, [f64; 2]);

/// `turns` rounded one after the other as `proofs` asks, the last on the body's NURBS form
/// where `twin`.
fn in_turn(body: Brep, turns: &[Turn], twin: bool, proofs: Proofs) -> Result<Brep, InsertError> {
    let mut b = body;
    for (i, &(on, axis, from, radii)) in turns.iter().enumerate() {
        let last = twin && i + 1 == turns.len();
        if last {
            b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        }
        let (edge, start) = left_of(&b, on, axis, from);
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &radii.map(Length::from_mm),
            start,
        )
        .unwrap();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::law(law),
            section: Section::Circle,
        };
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(last);
        b = with_cx(&settings, |cx| blend(&b, &[ask], cx))?.done.body;
    }
    Ok(b)
}

fn holds(what: &str, b: &Brep, faces: usize, want: f64) {
    with_cx(&Settings::new(), |cx| {
        let report = scx_check::check(b, cx, Scope::Full).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        scx_check::contract(b, cx, Contacts::Refused).unwrap();
    });
    let got = volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() < WITHIN, "{what}: {got} vs {want}");
    assert_eq!(b.faces().count(), faces, "{what}");
}

/// The three edges at the corner `at` of a cube, each `far` away at its other end, 2 there and
/// 3 at the corner.
fn corner(at: f64, far: f64) -> Vec<Turn> {
    (0..3)
        .map(|axis| {
            let mut from = [at; 3];
            from[axis] = far;
            (
                p(at, at, at),
                axis,
                p(from[0], from[1], from[2]),
                [2.0, 3.0],
            )
        })
        .collect()
}

/// A 40 cube's corner: the third round's rails cross onto the first two rounds past the end of
/// what is left of its edge.
#[test]
fn a_third_law_round_at_a_cubes_corner_ends_on_the_first_two() {
    for (twin, proofs) in RUNS {
        let b = in_turn(made([0.0; 3], [40.0; 3]), &corner(40.0, 0.0), twin, proofs).unwrap();
        holds(&format!("twin {twin}, {proofs:?}"), &b, 9, 63_839.529_959_6);
    }
}

/// The same at the inside corner where an octant 20 on a side is cut from the cube.
#[test]
fn a_third_law_round_in_an_inside_corner_ends_on_the_first_two() {
    for (twin, proofs) in RUNS {
        let cut = less(
            &made([0.0; 3], [40.0; 3]),
            &made([20.0; 3], [21.0, 21.0, 21.0]),
        );
        let b = in_turn(cut, &corner(20.0, 40.0), twin, proofs).unwrap();
        holds(
            &format!("twin {twin}, {proofs:?}"),
            &b,
            12,
            56_079.090_152_0,
        );
    }
}

/// A square pocket in a block and its floor's four edges, each in turn 4 to 6.
fn pocket() -> (Brep, [Turn; 4]) {
    let body = less(
        &made([-40.0, -40.0, -8.0], [80.0, 80.0, 16.0]),
        &made([-25.0, -25.0, -2.0], [50.0, 50.0, 11.0]),
    );
    let turns = [
        (p(0.0, 25.0, -2.0), 0, p(25.0, 25.0, -2.0), [4.0, 6.0]),
        (p(-25.0, 0.0, -2.0), 1, p(-25.0, 25.0, -2.0), [4.0, 6.0]),
        (p(0.0, -25.0, -2.0), 0, p(25.0, -25.0, -2.0), [4.0, 6.0]),
        (p(25.0, 0.0, -2.0), 1, p(25.0, 25.0, -2.0), [4.0, 6.0]),
    ];
    (body, turns)
}

/// The floor of a square pocket, each edge in turn from 4 to 6, so the last round starts at 6
/// on the end, at 4, of the one before: that one's face curves tighter than the ball, whose
/// rail reaches it short of the edge's end.
#[test]
fn a_law_round_starting_larger_than_the_round_it_starts_on_is_cut_by_it() {
    for (twin, proofs) in RUNS {
        let (body, turns) = pocket();
        let b = in_turn(body, &turns, twin, proofs).unwrap();
        holds(
            &format!("twin {twin}, {proofs:?}"),
            &b,
            15,
            78_441.573_794_7,
        );
    }
}

/// [`pocket`] with three edges rounded, all proved, and what is left of the fourth: on planes,
/// or on their NURBS form where `twin`.
fn three_of_four(twin: bool) -> (Brep, EdgeId, VertexId) {
    let (body, turns) = pocket();
    let [first @ .., (on, axis, from, _)] = turns;
    let mut b = in_turn(body, &first, false, Proofs::Prove).unwrap();
    if twin {
        b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    }
    let (edge, start) = left_of(&b, on, axis, from);
    (b, edge, start)
}

/// A chamfer on the pocket's fourth edge meets the same end faces, of radius 4 and up. No ball
/// rolls in it, so its setback is not held against their curvature: past 4 it is refused as it
/// was before balls' rounds were cut there.
#[test]
fn a_chamfer_is_not_judged_by_a_ball() {
    for (twin, proofs) in RUNS {
        let (b, edge, _) = three_of_four(twin);
        for (setback, builds) in [(3.0, true), (4.5, false), (6.0, false)] {
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(Chamfer::Equal(Length::from_mm(setback))),
                section: Section::Chord,
            };
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(twin);
            let got = with_cx(&settings, |cx| blend(&b, &[ask], cx));
            assert_eq!(
                got.is_ok(),
                builds,
                "twin {twin}, {proofs:?}, setback {setback}: {:?}",
                got.err()
            );
        }
    }
}

/// The fourth round's larger end is cut by the third round, tighter there than its ball. In
/// Sample both its rails' crossings there are the sampled arm's, and the vertices they make
/// say so; in Prove no vertex owes anything.
#[test]
fn a_rail_cut_where_it_was_sampled_says_so() {
    let owed = Basis::Decided {
        owed: Owed::LeaveCross,
    };
    for (twin, proofs) in RUNS {
        let (b, edge, start) = three_of_four(twin);
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &[4.0, 6.0].map(Length::from_mm),
            start,
        )
        .unwrap();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::law(law),
            section: Section::Circle,
        };
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(twin);
        let made = with_cx(&settings, |cx| blend(&b, &[ask], cx)).unwrap();
        let marked: Vec<Point3> = made
            .done
            .body
            .vertices()
            .filter(|v| v.accuracy().is_some_and(|r| r.basis == owed))
            .map(scx_brep::Vertex::point)
            .collect();
        let what = format!("twin {twin}, {proofs:?}: {marked:?}");
        if proofs == Proofs::Prove {
            assert!(marked.is_empty(), "{what}");
            continue;
        }
        let at_end = |q: &&Point3| q.x > 0.0 && q.y < -18.0;
        let wall = marked
            .iter()
            .filter(at_end)
            .any(|q| (q.x - 25.0).abs() < 1e-6);
        let floor = marked
            .iter()
            .filter(at_end)
            .any(|q| (q.z + 2.0).abs() < 1e-6);
        assert!(wall && floor, "{what}");
    }
}
