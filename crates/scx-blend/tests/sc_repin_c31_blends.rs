// Written for solidcorex. Apache-2.0.
//! The pin's round changes of repin c31 (row PF8062) on plain values: SolidCraft #38410 (both
//! edges of a low step), #38212 (a law round that ends at a corner with a curved side) and #37900
//! (curvature-continuous rounds on a notched rim). Each expected value is a closed form or an
//! integral worked out from the part.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{EdgeLaw, Size};
use scx_brep::Brep;
use scx_check::{Class, Scope};
use scx_num::fmath::{acos, atan};
use scx_num::units::Length;
use scx_surface::blend::{Fullness, LawRound, Measure, Section, SmoothOrder};

use crate::sc::{
    arc, blended, block, common, cut, cylinder, edge_at, edges_at, extrude_in, extrude_xy, frame,
    line, mm, polygon, round, union, vertex_at, vol, with_cx,
};

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// What is wrong with `b`: a finding of the full check, or a volume more than `tol` from `want`.
fn wrong(b: &Brep, want: f64, tol: f64) -> Option<String> {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("{report:?}"));
    }
    ((vol(b) - want).abs() > tol).then(|| format!("{} against {want}", vol(b)))
}

fn sqrt(x: f64) -> f64 {
    x.sqrt()
}

#[track_caller]
fn none(wrong: &[String]) {
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

fn square(x: f64) -> f64 {
    x * x
}

/// The step's wall is `h` high and stands `w` back from the block's front, and both its long
/// edges are rounded by `r` at once, 2 `r` being more than `h`: the top edge's round takes the
/// wall's upper part away, and the round at its foot rolls onto that round, behind the wall's
/// plane. The two circles touch halfway up, their centres 2 `r` apart, and the front cuts the
/// foot's round off.
#[test]
fn both_edges_of_a_low_step_are_rounded_where_the_rounds_meet() {
    let mut bad = Vec::new();
    for (w, h, r) in [(1.742_f64, 7.558, 4.355), (2.409, 6.598, 4.818)] {
        let step = union(
            &block([0.0; 3], [30.0, 20.0, 10.0]),
            &block([0.0, w, 10.0], [30.0, 20.0 - w, h]),
        );
        let edges = edges_at(&step, &[[5.0, w, 10.0], [5.0, w, 10.0 + h]]);
        // the section over the floor in strips up the wall: where its front is
        let top = w + r;
        let foot = top - sqrt(square(2.0 * r) - square(h - 2.0 * r));
        let strips = 200_000_u32;
        let section: f64 = (0..strips)
            .map(|i| {
                let z = h * (f64::from(i) + 0.5) / f64::from(strips);
                let front: f64 = if z < h / 2.0 {
                    foot + sqrt(square(r) - square(z - r))
                } else {
                    top - sqrt(square(r) - square(z - (h - r)))
                };
                (20.0 - front.max(0.0)) * h / f64::from(strips)
            })
            .sum();
        match round(&step, &edges, r) {
            Err(e) => bad.push(format!("{w} {h} {r}: {e:?}")),
            Ok(b) => {
                let e = wrong(&b, 30.0 * (200.0 + section), 1e-3);
                bad.extend(e.map(|e| format!("{w} {h} {r}: {e}")));
            }
        }
    }
    none(&bad);
}

/// A wall leaning 4.8 out for each 12 up, its top edge rounded by 3, and a tube with two bores
/// standing at its foot. The round of 3.672 along the foot runs over the tube and fills neither
/// bore: its section all along less what stands over the tube.
#[test]
fn a_round_on_the_wall_s_top_does_not_let_the_bores_be_filled() {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let outline = [
        [-30.0, 0.0],
        [0.0, 0.0],
        [0.0, 22.0],
        [-5.2, 22.0],
        [-10.0, 10.0],
        [-30.0, 10.0],
    ];
    let wall = extrude_in(&f, polygon(&outline), Vec::new(), 0.0, 40.0);
    let rounded = round(&wall, &[edge_at(&wall, [3.0, -5.2, 22.0])], 3.0).unwrap();
    let (tube, bore, tip) = (0.628, 0.1884, 0.0544);
    let mut part = union(
        &rounded,
        &cylinder([8.7405, -11.8487, 9.0], UP, tube, 1.0 + tip),
    );
    for x in [8.4265, 9.0545] {
        part = cut(&part, &cylinder([x, -11.8487, -5.0], UP, bore, 65.0));
    }
    // the round at the top and the one at the foot turn through the same angle, `turn`, and touch
    // the two faces `half` times their radius from the edge
    let slope = sqrt(4.8 * 4.8 + 12.0 * 12.0);
    let turn = acos(4.8 / slope);
    let half = (12.0 / slope) / (1.0 + 4.8 / slope);
    let bores = 2.0 * PI * bore * bore;
    let before =
        (391.2 - 9.0 * (half - turn / 2.0)) * 40.0 + PI * tube * tube * tip - bores * (10.0 + tip);
    assert_eq!(wrong(&part, before, 1e-5), None);

    let r = 3.672;
    let made = round(&part, &[edge_at(&part, [3.0, -10.0, 10.0])], r).unwrap();
    let reach = r * half;
    // the fill over the tube, in strips along the wall, each `y` from the foot
    let strips = 20_000_u32;
    let over_tube: f64 = (0..strips)
        .map(|i| {
            let across = tube * (2.0 * (f64::from(i) + 0.5) / f64::from(strips) - 1.0);
            let y = 1.8487 + across;
            let height = r - sqrt(r * r - (reach - y) * (reach - y));
            height * 2.0 * sqrt(tube * tube - across * across) * 2.0 * tube / f64::from(strips)
        })
        .sum();
    let want = before + 40.0 * r * r * (half - turn / 2.0) - over_tube;
    assert_eq!(wrong(&made, want, 1e-5), None);
    // a column of 0.6 about the tube's axis holds the tube less its bores, and nothing else
    let column = common(&made, &cylinder([8.7405, -11.8487, -1.0], UP, 0.6, 13.0));
    let want = (PI * 0.36 - bores) * (10.0 + tip);
    assert!((vol(&column) - want).abs() < 1e-6, "{}", vol(&column));
}

const KNOTS: [f64; 9] = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
const RADII: [f64; 5] = [1.2, 2.8, 3.6, 1.5, 0.9];

/// The law at `x` along the edge from its middle, by de Boor's recurrence, each end's cubic
/// continued past it.
fn law(x: f64) -> f64 {
    let t = (x + 24.0) / 48.0;
    let span = if t < 0.5 { 3 } else { 4 };
    let mut d = [0.0; 4];
    d.copy_from_slice(&RADII[span - 3..=span]);
    for r in 1..=3 {
        for j in (r..=3).rev() {
            let (lo, hi) = (KNOTS[j + span - 3], KNOTS[j + 1 + span - r]);
            let a = (t - lo) / (hi - lo);
            d[j] = (1.0 - a) * d[j - 1] + a * d[j];
        }
    }
    d[3]
}

/// How high the round of the law stands at `x` along the edge and `v` from it: its section there
/// is the circle of the law's radius ([`LawRound::CrossSection`]). The pin's test asks for the
/// envelope of the balls, another round.
fn fill_height(x: f64, v: f64) -> f64 {
    let r = law(x);
    if v < r {
        r - sqrt(r * r - square(r - v))
    } else {
        0.0
    }
}

/// The round's volume between ends that stand at `24 - 60 + sqrt(61^2 - (11 + side v)^2)`, by
/// midpoint sums with `v = 3.6 s^2`.
fn fill(side: f64, n: u32) -> f64 {
    let step = 1.0 / f64::from(n);
    let mut total = 0.0;
    for i in 0..n {
        let s = (f64::from(i) + 0.5) * step;
        let v = 3.6 * s * s;
        let end = 24.0 - 60.0 + sqrt(square(61.0) - square(11.0 + side * v));
        let row: f64 = (0..n)
            .map(|j| fill_height(end * (2.0 * (f64::from(j) + 0.5) * step - 1.0), v))
            .sum();
        total += row * 2.0 * end * step * 7.2 * s * step;
    }
    total
}

/// #38212: a round of a spline law along a straight edge 48 long whose ends are corners with
/// arcs of radius 61, of a boss on a plate and of a pocket in it.
#[test]
fn a_law_round_ending_at_a_corner_with_a_curved_side_builds() {
    let half = atan(11.0 / 60.0);
    let shape = |z: f64| {
        let outline = vec![
            line([-24.0, -11.0], [24.0, -11.0]),
            arc([-36.0, 0.0], 61.0, -half, 2.0 * half),
            line([24.0, 11.0], [-24.0, 11.0]),
            arc([36.0, 0.0], 61.0, PI - half, 2.0 * half),
        ];
        extrude_xy(outline, Vec::new(), z, z + 8.0)
    };
    let plate = block([-60.0, -60.0, 0.0], [120.0, 120.0, 20.0]);
    let mut bad = Vec::new();
    for (name, body, z, side) in [
        ("boss", union(&plate, &shape(20.0)), 20.0, 1.0),
        ("pocket", cut(&plate, &shape(12.0)), 12.0, -1.0),
    ] {
        let radii: Vec<Length> = RADII.iter().map(|&x| mm(x)).collect();
        let from = vertex_at(&body, [-24.0, -11.0, z]);
        let ask = EdgeLaw::bspline(
            Measure::Radius,
            LawRound::CrossSection,
            3,
            &KNOTS,
            &radii,
            from,
        )
        .unwrap();
        let e = edge_at(&body, [0.0, -11.0, z]);
        // the sums' error falls by 4 as their steps halve
        let (coarse, fine) = (fill(side, 100), fill(side, 200));
        let want = fine + (fine - coarse) / 3.0;
        match blended(&body, &[e], Size::law(ask), Section::Circle) {
            Err(e) => bad.push(format!("{name}: {e:?}")),
            Ok(b) => bad
                .extend(wrong(&b, vol(&body) + want, 1e-4 * want).map(|e| format!("{name}: {e}"))),
        }
    }
    none(&bad);
}

/// A cylinder or a bore: its radius, its height, its notches' radius and floor, their middles,
/// the picks, the round and the volume it leaves.
type Rim = (
    bool,
    f64,
    f64,
    f64,
    f64,
    &'static [[f64; 2]],
    &'static [[f64; 3]],
    f64,
    f64,
);

/// #37891: a curvature-continuous round along the rim of a cylinder (or of a bore) and round the
/// edge of one of its round notches. Both edges are circles between the flat top and an upright
/// wall, so each round has one section all along, whose area is the circle's, `(1 - pi / 4) r^2`.
/// What is taken off under a point of the top is the larger of the two rounds' depths at its
/// distances from the two walls: that depth integrated over the top, off the notched body.
#[test]
fn a_curvature_round_along_a_notched_rim_and_round_a_notch_takes_its_section_off() {
    let rims: [Rim; 4] = [
        (
            false,
            26.038,
            14.766,
            8.863,
            -2.953000000000001,
            &[
                [-15.752022619902958, -20.73285381663763],
                [1.4771836046573308, -25.996064559816194],
            ],
            &[
                [7.607108784523349, 24.901994698024247, 14.766],
                [-10.390236903634431, -13.675657281694113, 14.766],
            ],
            3.424,
            27_703.486_3,
        ),
        (
            false,
            15.275,
            18.028,
            6.241,
            9.014,
            &[
                [-7.605852926091698, -13.246759085401319],
                [5.522385210533002, -14.241800679214915],
            ],
            &[
                [1.154442018378839, 15.231312767657338, 18.028],
                [-4.4982831642757715, -7.834449857775157, 18.028],
            ],
            3.76,
            11_960.800_8,
        ),
        (
            false,
            23.403,
            27.205,
            8.4,
            6.412999999999997,
            &[
                [-16.976761301668265, -16.108692830462033],
                [0.43657467733077254, -23.39892757267122],
                [17.565844955866552, -15.464200593191276],
            ],
            &[
                [-0.4365746773307697, 23.39892757267122, 27.205],
                [-10.883320506299576, -10.32682641265743, 27.205],
            ],
            3.644,
            40_107.518_7,
        ),
        (
            true,
            29.301,
            14.897,
            11.452,
            -2.979000000000001,
            &[
                [26.065974469081404, -13.383332020733718],
                [26.09061276713509, 13.33523627220033],
                [4.420926699233032, 28.965565903672733],
                [-20.92475650477638, 20.51104985649975],
                [-28.871520835363466, -4.998388305561423],
                [-12.811637888972788, -26.351670451829744],
            ],
            &[
                [9.27166705401797, -27.795409531781278, 14.897],
                [36.253597404132094, -18.614072210537568, 14.897],
            ],
            6.225,
            143_950.319_5,
        ),
    ];
    let mut bad = Vec::new();
    for (bore, radius, height, notch, foot, notches, picks, r, want) in rims {
        let own = |tall: f64, z: f64| cylinder([0.0, 0.0, z], UP, radius, tall);
        let mut part = if bore {
            let side = 4.0 * radius;
            cut(
                &block([-0.5 * side, -0.5 * side, 0.0], [side, side, height]),
                &own(height + 2.0, -1.0),
            )
        } else {
            own(height, 0.0)
        };
        for &[x, y] in notches {
            let tool = cylinder([x, y, foot], UP, notch, height - foot + 1.0);
            part = cut(&part, &tool);
        }
        let section = Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        };
        let edges = edges_at(&part, picks);
        match blended(&part, &edges, Size::Radius(mm(r)), section) {
            Err(e) => bad.push(format!("radius {radius}: {e:?}")),
            Ok(b) => bad.extend(wrong(&b, want, 1e-3).map(|e| format!("radius {radius}: {e}"))),
        }
    }
    none(&bad);
}
