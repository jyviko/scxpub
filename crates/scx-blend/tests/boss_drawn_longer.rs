// Written for solidcorex. Apache-2.0.
//! A round boss or hole on a plate, its foot or rim rounded, and the same boss or hole again,
//! longer (row PF8516). The tool's wall is the very cone or cylinder the round leaves: the two are
//! tangent along the round's whole contact line and meet nowhere else, so every result is the
//! rounded body and whole frusta, in closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use crate::sc::b3::{
    block, cut, edges_at, frame, full_clean, g2_ask, mm, p3, round_ask, union, vol, with_cx,
};
use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_surface::blend::{LawRound, Measure, Section};

/// A boss narrowing upward by a draft (degrees; a hole where below 0: it widens), of this radius at
/// the plate's top.
#[derive(Clone, Copy, Debug)]
struct Wall {
    r: f64,
    draft: f64,
}

/// The plate's top.
const TOP: f64 = 10.0;

impl Wall {
    fn radius(self, z: f64) -> f64 {
        self.r - (z - TOP) * fmath::tan(self.draft.to_radians())
    }

    /// The solid inside the wall between two heights, its seam `turn` degrees from +x.
    fn solid(self, [lo, hi]: [f64; 2], turn: f64) -> Brep {
        let (s, c) = (fmath::sin(turn.to_radians()), fmath::cos(turn.to_radians()));
        let f = frame(p3(0.0, 0.0, lo), Vec3::Z, Vec3::new(c, s, 0.0));
        let (a, b, h) = (mm(self.radius(lo)), mm(self.radius(hi)), mm(hi - lo));
        with_cx(|cx| {
            if self.draft == 0.0 {
                scx_make::cylinder(&f, a, h, cx).unwrap().body
            } else {
                scx_make::cone(&f, [a, b], h, cx).unwrap().body
            }
        })
    }

    /// Its volume.
    fn volume(self, [lo, hi]: [f64; 2]) -> f64 {
        let (a, b) = (self.radius(lo), self.radius(hi));
        core::f64::consts::PI * (hi - lo) * (a * a + a * b + b * b) / 3.0
    }
}

#[derive(Clone, Copy, Debug)]
enum Round {
    /// Curvature-continuous.
    Smooth(f64),
    Circular(f64),
    /// A radius law, linear from the edge's end on +x to its other end.
    Law(f64, f64),
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `body`'s edge through `at` on the wall's circle in the plate's top, rounded, as SolidCraft
/// builds it.
fn rounded(body: &Brep, wall: Wall, round: Round) -> Brep {
    let edges = edges_at(body, &[p3(0.0, wall.r, TOP)]);
    let ask = match round {
        Round::Smooth(r) => g2_ask(edges, r),
        Round::Circular(r) => round_ask(edges, r),
        Round::Law(a, b) => {
            let ends = body.edge(edges[0]).unwrap().ends();
            let from = ends
                .into_iter()
                .find(|&v| body.vertex(v).unwrap().point().x > 0.0)
                .unwrap();
            let law = EdgeLaw::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[mm(a), mm(b)],
                from,
            )
            .unwrap();
            BlendAsk {
                edges,
                size: Size::law(law),
                section: Section::Circle,
            }
        }
    };
    under(Proofs::Sample, |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap()
    .done
    .body
}

/// `a op b` in both proof modes, of volume `truth`. The Full check finds nothing; where the round
/// ends the solid in a `cusp` (it runs out tangent to the wall that is now the body's own), the
/// check may leave that contact undecided.
fn holds(a: &Brep, b: &Brep, op: BooleanOp, truth: f64, cusp: bool, what: &str) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let what = format!("{what} {op:?} {proofs:?}");
        let made = under(proofs, |cx| boolean(a, b, op, cx))
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .body;
        // the contact line is held to a few 1e-6 mm, and is under 90 mm long beside a round
        // under 10 across
        let v = vol(&made);
        assert!((v - truth).abs() < 2e-3, "{what}: {v} against {truth}");
        if proofs == Proofs::Sample {
            if cusp {
                let found =
                    with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Full)).unwrap();
                assert!(found.list.is_empty(), "{what}: {found:?}");
            } else {
                full_clean(&made, &what);
            }
        }
    }
}

fn plate() -> Brep {
    block([-30.0, -30.0, 0.0], [30.0, 30.0, TOP])
}

/// The boss drawn 10 longer over its rounded foot: joined, cut and in common.
fn boss(wall: Wall, round: Round, turn: f64) {
    let (short, long) = ([6.0, 26.0], [6.0, 36.0]);
    let b = rounded(&union(&plate(), &wall.solid(short, 0.0)), wall, round);
    let (v, what) = (vol(&b), format!("boss {wall:?} {round:?} turned {turn}"));
    let tool = wall.solid(long, turn);
    let (inside, past) = (wall.volume(short), wall.volume([26.0, 36.0]));
    holds(&b, &tool, BooleanOp::Union, v + past, false, &what);
    holds(&b, &tool, BooleanOp::Subtract, v - inside, true, &what);
    holds(&b, &tool, BooleanOp::Intersect, inside, false, &what);
}

/// The form a user meets: a tapered boss with a curvature-continuous foot.
#[test]
fn a_tapered_boss_drawn_longer_over_its_smooth_foot() {
    for draft in [2.0, 5.0, 20.0] {
        boss(Wall { r: 11.5, draft }, Round::Smooth(6.0), 0.0);
    }
}

/// Controls: a straight boss, and a circular foot with the tool's seam away from the boss's.
#[test]
fn a_boss_drawn_longer_over_a_foot_that_always_built() {
    boss(
        Wall {
            r: 11.5,
            draft: 0.0,
        },
        Round::Smooth(6.0),
        0.0,
    );
    boss(
        Wall {
            r: 11.5,
            draft: 5.0,
        },
        Round::Circular(6.0),
        40.0,
    );
}

/// Half a boss flush with the plate's side, its foot rounded by a radius law: the round's contact
/// line runs up the wall as the radius grows.
#[test]
fn half_a_boss_drawn_longer_over_a_foot_of_changing_radius() {
    for draft in [0.0, 5.0] {
        let wall = Wall { r: 11.5, draft };
        let half = |b: &Brep| cut(b, &block([-40.0, -40.0, -5.0], [40.0, 0.0, 60.0]));
        let (short, long) = ([6.0, 26.0], [6.0, 36.0]);
        let whole = union(&plate(), &wall.solid(short, 0.0));
        let b = rounded(&half(&whole), wall, Round::Law(3.0, 6.0));
        let (v, what) = (vol(&b), format!("half a boss, draft {draft}"));
        let tool = half(&wall.solid(long, 0.0));
        let (inside, past) = (wall.volume(short) / 2.0, wall.volume([26.0, 36.0]) / 2.0);
        holds(&b, &tool, BooleanOp::Union, v + past, false, &what);
        holds(&b, &tool, BooleanOp::Subtract, v - inside, true, &what);
        holds(&b, &tool, BooleanOp::Intersect, inside, false, &what);
    }
}

/// A tapered hole with a smooth rim, its wall cut again and plugged.
#[test]
fn a_tapered_hole_cut_again_and_plugged_under_its_smooth_rim() {
    let wall = Wall {
        r: 9.0,
        draft: -5.0,
    };
    let run = [-5.0, 15.0];
    let b = rounded(
        &cut(&plate(), &wall.solid(run, 0.0)),
        wall,
        Round::Smooth(4.0),
    );
    let (v, tool) = (vol(&b), wall.solid(run, 0.0));
    holds(&b, &tool, BooleanOp::Subtract, v, false, "hole");
    holds(
        &b,
        &tool,
        BooleanOp::Union,
        v + wall.volume(run),
        true,
        "plug",
    );
}
