// Written for solidcorex. Apache-2.0.
//! A round along a chain of walls that turns by a fraction of a degree just where the flat top
//! runs on into a round (row `PF7802`, solidcore #37495). The two rounds are tangent to the top
//! there, and so to each other, and their rib was refused.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_brep::Brep;
use scx_check::{Class, Scope, Undecided};
use scx_num::budget::{Budget, Stop};

use crate::sc::{block, common, edge_at, extrude_xy, polygon, round, vol, with_cx};

/// A slab 8 high whose front wall turns at `x = -2` to stand `rise` further in at `x = 0`, its
/// top edge there rounded 2: the round starts at the turn.
fn slab(rise: f64) -> Brep {
    let outline = polygon(&[
        [-20.0, 0.0],
        [-2.0, 0.0],
        [0.0, rise],
        [0.0, 15.0],
        [-20.0, 15.0],
    ]);
    let b = extrude_xy(outline, vec![], 0.0, 8.0);
    round(&b, &[edge_at(&b, [0.0, 10.0, 8.0])], 2.0).unwrap()
}

/// The front's whole top edge rounded `r`. The straight part takes `(1 - pi/4) r^2` a mm in
/// closed form; at the corner the walls lean by `rise / 2` and the top by at most 0.13, which
/// changes a section by less than 3 %.
fn holds(b: &Brep, rise: f64, r: f64, twin: bool) -> Result<(), String> {
    let edges = tangent_edge_chain(
        b,
        &[edge_at(b, [-10.0, 0.0, 8.0])],
        &[],
        ChainAngles::one(0.17),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .edges;
    assert_eq!(edges.len(), 3, "rise {rise}: the chain");
    let case = format!("rise {rise} r {r} twin {twin}");
    let got = round(b, &edges, r).map_err(|e| format!("{case}: {e:?}"))?;
    let taken = |x: f64, length: f64| {
        let within = |b: &Brep| vol(&common(b, &block([x, -2.0, 4.0], [length, 8.0, 5.0])));
        within(b) - within(&got)
    };
    let by_mm = (1.0 - PI / 4.0) * r * r;
    let (along, corner) = (taken(-15.0, 10.0), taken(-2.25, 0.5));
    if !((along - 10.0 * by_mm).abs() < 1e-7 && (corner - 0.5 * by_mm).abs() < 0.03 * by_mm) {
        return Err(format!(
            "{case}: {along} along, {corner} at the corner, {by_mm} by mm"
        ));
    }
    let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
    let clean = if UNDECIDED.contains(&(rise, r)) && twin {
        report.list.is_empty()
            && report
                .undecided
                .iter()
                .all(|u| matches!(u, Undecided::SsiRefused { .. }))
    } else {
        report.is_clean()
    };
    if clean && report.class == Class::Solid {
        Ok(())
    } else {
        Err(format!("{case}: {report:?}").chars().take(420).collect())
    }
}

const ALL: [f64; 4] = [0.02, 0.1, 0.3, 1.0];

/// The slopes and radii the pin builds.
const CASES: [(f64, &[f64]); 7] = [
    (-0.035, &[0.02, 0.1]),
    (-0.0105, &ALL),
    (0.0, &ALL),
    (0.0035, &ALL),
    (0.0105, &ALL),
    (0.035, &[0.02, 0.1]),
    (0.105, &[0.02]),
];

/// The cases whose NURBS twin the full check does not decide: it finds nothing wrong, and the
/// intersector refuses two faces almost tangent to each other beside the vertex they share.
const UNDECIDED: [(f64, f64); 6] = [
    (0.0035, 0.02),
    (0.0105, 0.02),
    (0.0105, 1.0),
    (0.035, 0.02),
    (0.035, 0.1),
    (0.105, 0.02),
];

fn every_case(twin: bool) {
    let mut wrong = Vec::new();
    for (rise, radii) in CASES {
        let mut b = slab(rise);
        if twin {
            b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        }
        for &r in radii {
            wrong.extend(holds(&b, rise, r, twin).err());
        }
    }
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

#[test]
fn rounds_meet_at_a_slight_turn_where_the_top_bends() {
    every_case(false);
}

#[test]
fn rounds_meet_at_a_slight_turn_where_the_top_bends_nurbs() {
    every_case(true);
}
