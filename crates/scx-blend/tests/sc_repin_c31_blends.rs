// Written for solidcorex. Apache-2.0.
//! The pin's round changes of repin c31 (row PF8062) on plain values: SolidCraft #38410 (both
//! edges of a low step), #38212 (a law round that ends at a corner with a curved side) and #37900
//! (curvature-continuous rounds on a notched rim). Each expected value is a closed form or an
//! integral worked out from the part.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BehindOther, EdgeLaw, InsertError, Size, behind_other, carried_faces};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, EdgeId};
use scx_check::{Class, Scope};
use scx_num::fmath::{atan, cos, sin, tan};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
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
/// edges are rounded by `r`, 2 `r` being more than `h`: the top edge's round takes the wall's
/// upper part away, and the round at its foot rolls onto that round, behind the wall's plane. The
/// two circles touch halfway up, their centres 2 `r` apart, and the front cuts the foot's round
/// off.
///
/// The floor in front of the wall is narrower than the foot's round, so an application builds
/// that round on the body with the floor carried on ([`scx_blend::carried_faces`]) and keeps what
/// it adds over the floor. It asks whether that reaches behind the wall
/// ([`scx_blend::CarriedFace::behind_other`]): here some of it does stand behind the wall's plane,
/// in the corner the top edge's round took off, and the space leaves that corner out.
#[test]
fn both_edges_of_a_low_step_are_rounded_where_the_rounds_meet() {
    let run = |a: &Brep, b: &Brep, op| with_cx(|cx| boolean(a, b, op, cx).unwrap().body);
    for (w, h, r) in [(1.742_f64, 7.558, 4.355), (2.409, 6.598, 4.818)] {
        let step = union(
            &block([0.0; 3], [30.0, 20.0, 10.0]),
            &block([0.0, w, 10.0], [30.0, 20.0 - w, h]),
        );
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
        let want = 30.0 * (200.0 + section);

        let part = round(&step, &[edge_at(&step, [5.0, w, 10.0 + h])], r).unwrap();
        let edge = edge_at(&part, [5.0, w, 10.0]);
        let found = with_cx(|cx| {
            let mut budget = cx.budget();
            carried_faces(&part, edge, r, &mut budget, cx.stop).unwrap()
        });
        let c = found
            .iter()
            .find(|c| c.along.cross(c.across).z > 0.5)
            .unwrap();
        let [from, back] = c.other_turns.unwrap();
        assert!((from - (h - r)).abs() < 1e-9 && (back - r).abs() < 1e-9);
        let xyz = |v: Vec3| [v.x, v.y, v.z];
        let origin = [c.origin.x, c.origin.y, c.origin.z];
        let f = frame(origin, UP, xyz(c.along));
        let slab = extrude_in(&f, polygon(&c.outline), Vec::new(), c.depth[0], c.depth[1]);
        let carried = union(&part, &slab);
        let rounded = round(&carried, &[edge_at(&carried, [5.0, w, 10.0])], r).unwrap();
        let fill = cut(&rounded, &carried);
        let room = 40.0;
        let over = |at: &[[f64; 2]]| extrude_in(&f, polygon(at), Vec::new(), -room, room);
        let floor = block([0.0, 0.0, 10.0 - room], [30.0, w, 2.0 * room]);
        let keep = union(&floor, &over(&c.past_edge(room).unwrap()));
        let added = common(&fill, &keep);

        // the space behind the wall holds none of it; were the wall's round not told of, it would
        let space = |b: &BehindOther| {
            let f = frame(origin, xyz(c.along), xyz(b.x));
            let body = extrude_in(&f, polygon(&b.outline), Vec::new(), b.along[0], b.along[1]);
            run(&added, &body, BooleanOp::Intersect).faces().count()
        };
        let behind = c.behind_other(room).unwrap().unwrap();
        assert_eq!(space(&behind), 0, "{w} {h} {r}");
        let frame_of = [c.along, c.across];
        let flat = behind_other(frame_of, c.length, c.other.unwrap(), None, room).unwrap();
        assert!(space(&flat) > 0, "{w} {h} {r}");

        assert_eq!(
            wrong(&union(&part, &added), want, 1e-3),
            None,
            "{w} {h} {r}"
        );
    }
}

/// #36206: a radius just past half a bar's width is refused, and the refusal names a radius that
/// builds and is half the width, on widths whose half has many decimals. Both rims of a face
/// are rounded at once: the four long edges, whose rounds take `(4 - pi) r^2` along the bar. So
/// does the radius named for the top of a pentagon's prism.
#[test]
fn a_radius_a_refusal_names_is_half_the_width_and_builds() {
    let named = |b: &Brep, edges: &[EdgeId], r: f64| match round(b, edges, r) {
        Err(InsertError::TooLarge { fits, .. }) => fits,
        other => panic!("{r}: {other:?}"),
    };
    for w in [20.0, 20.0 / 3.0, 7.123_456_789, 13.333_333_4, 333.33] {
        for long in [w, 2.5 * w] {
            let bar = block([0.0; 3], [w, long, w]);
            let m = 0.5 * long;
            let edges = edges_at(&bar, &[[0.0, m, 0.0], [w, m, 0.0], [0.0, m, w], [w, m, w]]);
            for over in [1.001, 1.2] {
                let r = named(&bar, &edges, 0.5 * w * over);
                assert!((r - 0.5 * w).abs() < 2e-6, "{w} x {long}: {r}");
                let b = round(&bar, &edges, r).unwrap();
                let want = long * (w * w - (4.0 - PI) * r * r);
                assert_eq!(wrong(&b, want, 1e-9 * want), None, "{w} x {long} at {r}");
            }
        }
    }
    let at: Vec<[f64; 2]> = (0..5)
        .map(|i| 0.3 + f64::from(i) * PI * 0.4)
        .map(|a| [7.7 * cos(a), 7.7 * sin(a)])
        .collect();
    let prism = extrude_xy(polygon(&at), Vec::new(), 0.0, 31.0);
    let rim: Vec<[f64; 3]> = at
        .iter()
        .zip(at.iter().cycle().skip(1))
        .map(|(a, b)| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 31.0])
        .collect();
    let edges = edges_at(&prism, &rim);
    let r = named(&prism, &edges, 7.0);
    // the round takes the corner's section off along each side, whose offset inwards closes
    // at the apothem: 5 tan 36 (r - x)^2-shaped slices from the top down
    let apothem = 7.7 * cos(PI / 5.0);
    let slices = 100_000_u32;
    let gone: f64 = (0..slices)
        .map(|i| {
            let down = r * (f64::from(i) + 0.5) / f64::from(slices);
            let inset = r - sqrt(r * r - square(r - down));
            let full = 5.0 * tan(PI / 5.0);
            full * (square(apothem) - square(apothem - inset)) * r / f64::from(slices)
        })
        .sum();
    let b = round(&prism, &edges, r).unwrap();
    assert_eq!(wrong(&b, vol(&prism) - gone, 1e-3), None, "{r}");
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
