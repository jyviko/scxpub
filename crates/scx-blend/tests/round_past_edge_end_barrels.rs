// Written for solidcorex. Apache-2.0.
//! A round between a wall and a floor that stand between two barrels, so large that its rail on
//! the floor meets the barrels past the end of the rounded edge (row `PF7802`, solidcore #36708).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_blend::InsertError;
use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{
    block, cut, edge_at, extrude_xy, frame, mm, polygon, round, sound, union, vol, with_cx,
};

/// What a concave round `r` between `x = 0` and `z = 40` adds between the cylinders 20 and 25,
/// by Simpson's rule over the angle of the section.
fn between_barrels(r: f64) -> f64 {
    let n = 4000_u32;
    let h = 0.5 * PI / f64::from(n);
    let f = |a: f64| {
        let x = r * (1.0 - fmath::cos(a));
        let w = r * (1.0 - fmath::sin(a));
        let hy = (625.0 - x * x).max(0.0).sqrt() - (400.0 - x * x).max(0.0).sqrt();
        w * hy * r * fmath::sin(a)
    };
    let inner: f64 = (1..n)
        .map(|i| f(f64::from(i) * h) * if i % 2 == 0 { 2.0 } else { 4.0 })
        .sum();
    (f(0.0) + inner + f(0.5 * PI)) * h / 3.0
}

/// A barrel of 25 bored 20 with a web tangent to it, the half `x > 0` cut down to `z = 40`: the
/// cut's wall stands on its floor between the two cylinders at `y` 20 to 25 and -25 to -20.
fn part(seam: f64) -> Brep {
    let axis = [fmath::cos(seam), fmath::sin(seam), 0.0];
    let tube = |r: f64, z: f64, h: f64| {
        let f = frame([0.0, 0.0, z], [0.0, 0.0, 1.0], axis);
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
    };
    let web = block([-20.0, -25.0, 0.0], [20.0, 50.0, 100.0]);
    let b = cut(
        &union(&tube(25.0, 0.0, 100.0), &web),
        &tube(20.0, -5.0, 110.0),
    );
    cut(&b, &block([0.0, -35.0, 40.0], [35.0, 70.0, 20.0]))
}

/// The parts, sizes and picks (whether the wall's other foot, at `y` -25 to -20, is rounded too).
const CASES: [(f64, f64, bool); 9] = [
    (0.0, 10.0, false),
    (0.0, 14.0, false),
    (0.0, 15.0, false),
    (0.0, 16.0, false),
    (0.0, 18.0, false),
    (0.0, 20.0, false),
    (0.45, 18.0, false),
    (0.45, 20.0, false),
    (0.0, 18.0, true),
];

/// `b`'s wall foot rounded `r`: the added volume is the integral's and the body is sound.
/// `Err` the refusal.
fn holds(b: &Brep, r: f64, both: bool, case: &str) -> Result<(), InsertError> {
    let mut edges = vec![edge_at(b, [0.0, 22.5, 40.0])];
    if both {
        edges.push(edge_at(b, [0.0, -22.5, 40.0]));
    }
    let got = round(b, &edges, r)?;
    let want = edges.len() as f64 * between_barrels(r);
    let added = vol(&got) - vol(b);
    assert!((added - want).abs() < 1e-5, "{case}: {added}, want {want}");
    sound(case, &got);
    Ok(())
}

#[test]
fn a_round_past_its_edge_s_end_stops_on_the_barrels() {
    for (seam, r, both) in CASES {
        let case = format!("seam {seam} r {r} both {both}");
        holds(&part(seam), r, both, &case).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    }
}

/// The same parts written as nets are refused at every size, 10 included, where the rail still
/// runs beside the edge. One that builds must be the right size.
#[test]
fn a_round_past_its_edge_s_end_on_nets_is_refused_or_right() {
    for (seam, r, both) in CASES {
        let twin = scx_bodyq::nurbs_twin(&part(seam), &[]).unwrap().body;
        let case = format!("twin seam {seam} r {r} both {both}");
        if let Err(e) = holds(&twin, r, both, &case) {
            assert!(
                matches!(e, InsertError::Unrolled { .. } | InsertError::Geom { .. }),
                "{case}: {e:?}"
            );
        }
    }
}

/// A wall on a floor, both cut off by the planes `y = x` and `y = x + 10`: the foot runs from
/// `y` 0 to 10, a round's rail on the floor from `r` to `r + 10`.
fn slanted() -> Brep {
    let part = |x0: f64, x1: f64, z0: f64, z1: f64| {
        let outline = polygon(&[[x0, x0], [x1, x1], [x1, x1 + 10.0], [x0, x0 + 10.0]]);
        extrude_xy(outline, vec![], z0, z1)
    };
    union(&part(-5.0, 30.0, 0.0, 5.0), &part(-5.0, 0.0, 0.0, 40.0))
}

/// Every section of the slanted part's round is `(1 - pi / 4) r^2` and 10 long, wherever its
/// rail lies.
#[test]
fn a_round_past_its_edge_s_end_between_slanted_ends_has_the_closed_volume() {
    let b = slanted();
    for r in [4.0, 9.0, 10.0, 14.0, 25.0] {
        let got = round(&b, &[edge_at(&b, [0.0, 5.0, 5.0])], r)
            .unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        let (added, want) = (vol(&got) - vol(&b), 10.0 * (1.0 - 0.25 * PI) * r * r);
        assert!(
            (added - want).abs() < 1e-7 * want,
            "r {r}: {added}, want {want}"
        );
        sound(&format!("slanted r {r}"), &got);
    }
}

/// A floor 6 wide beside the wall that widens past `y = 12`: a round's rail at `x = 10` runs
/// beside the floor all along the edge and crosses only the wide part, which no side edge of
/// the foot reaches. That part does not hold the round: it is cut off along the floor's near
/// edge, 6 of its 10 wide, over the foot's own 10.
#[test]
fn a_far_part_of_the_floor_does_not_hold_the_round() {
    let floor = polygon(&[
        [-5.0, 0.0],
        [6.0, 0.0],
        [6.0, 12.0],
        [20.0, 12.0],
        [20.0, 20.0],
        [-5.0, 20.0],
    ]);
    let b = union(
        &extrude_xy(floor, vec![], 0.0, 5.0),
        &block([-5.0, 0.0, 0.0], [5.0, 10.0, 40.0]),
    );
    let got = round(&b, &[edge_at(&b, [0.0, 5.0, 5.0])], 10.0).unwrap();
    // the area over the round's quarter circle, from 4 to 10 of its centre
    let under = |u: f64| 0.5 * (u * (100.0 - u * u).sqrt() + 100.0 * fmath::asin(0.1 * u));
    let want = 10.0 * (60.0 - (under(10.0) - under(4.0)));
    let added = vol(&got) - vol(&b);
    assert!((added - want).abs() < 1e-7 * want, "{added}, want {want}");
    sound("far part", &got);
}
