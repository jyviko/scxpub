// Written for solidcorex. Apache-2.0.
//! Blends from solidcore's tests of the pin's repin-c16 range (row `PF6456`), as geometry
//! checks on closed forms: a lens-shaped boss (#34094), a tab flush with its plate's side
//! (#33974), a chamfer larger than its cube (#34792), a round reaching a void ball between its stations (#34696) and a varying round's
//! end arc and rim (#34931).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, PI, SQRT_2};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeLaw, FillError, HoleError, InsertError, SetbackError,
    Size, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made;

/// The share of a square a quarter circle leaves out.
const CORNER: f64 = 1.0 - FRAC_PI_4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(q: [f64; 3]) -> Point3 {
    Point3::new(q[0], q[1], q[2])
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` is one solid that checks clean.
fn sound(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got}, not {want}"
    );
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(p(o), Vec3::Z, Vec3::X).unwrap()
}

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(&up(o), size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    made::cylinder(&up(o), mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn ball(o: [f64; 3], r: f64) -> Brep {
    made::sphere(&up(o), mm(r), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx)).unwrap().body
}

/// How far `q` lies from the curve of `e`: the nearest of its samples, refined.
fn off_edge(body: &Brep, e: EdgeId, q: Point3) -> f64 {
    let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
        return f64::INFINITY;
    };
    let d = |t: f64| (curve.point(t) - q).length();
    let h = interval.length() / 64.0;
    let best = (0..=64)
        .map(|i| interval.min() + h * f64::from(i))
        .min_by(|a, b| d(*a).total_cmp(&d(*b)))
        .unwrap();
    let (mut lo, mut hi) = (
        (best - h).max(interval.min()),
        (best + h).min(interval.max()),
    );
    for _ in 0..80 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if d(a) < d(b) { hi = b } else { lo = a }
    }
    d(0.5 * (lo + hi))
}

/// The one edge of `body` through `q`.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let hits: Vec<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| off_edge(body, e, p(q)) < 1e-3)
        .collect();
    assert_eq!(hits.len(), 1, "edges through {q:?}: {hits:?}");
    hits[0]
}

/// The edges of `body` that lie whole in the plane z = `z`.
fn level_edges(body: &Brep, z: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 4.0;
                (curve.point(t).z - z).abs() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vertex_at(body: &Brep, q: [f64; 3]) -> bool {
    body.vertices().any(|v| (v.point() - p(q)).length() < 1e-4)
}

fn round_ask(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn chamfer_ask(edges: &[EdgeId], d: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn run(b: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Brep, InsertError> {
    with_cx(|cx| blend_with(b, asks, opts, cx)).map(|d| d.done.body)
}

fn blend(b: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    run(b, asks, &BlendOptions::default())
}

/// The pin's `a_lens_boss_keeps_its_setback_corners_and_its_refusal` (#34094): two cylinders
/// of radius 10 about (0, -6) and (0, 6), 15 high, crossed. The top's two arcs rounded 2 and
/// the two uprights at (+-8, 0) rounded 1 or 0.5 meet in setback corners, so nothing reaches
/// the point where the rails cross on the top, `x = sqrt((10 - 2)^2 - 36)`; at 4 and 2 the
/// corner has no room.
#[test]
fn a_lens_boss_keeps_its_setback_corners_and_its_refusal() {
    let lens = op(
        &cylinder([0.0, -6.0, 0.0], 10.0, 15.0),
        &cylinder([0.0, 6.0, 0.0], 10.0, 15.0),
        BooleanOp::Intersect,
    );
    let rim = level_edges(&lens, 15.0);
    let walls = [[8.0, 0.0, 7.5], [-8.0, 0.0, 7.5]].map(|q| edge_at(&lens, q));
    let round =
        |outer: f64, inner: f64| blend(&lens, &[round_ask(&rim, outer), round_ask(&walls, inner)]);
    let before = vol(&lens);
    // the lens's section: two circular segments of half angle acos(6 / 10)
    let half = fmath::acos(0.6);
    near(
        before,
        15.0 * 2.0 * (100.0 * half - 6.0 * 8.0),
        1e-9,
        "the lens",
    );
    for (outer, inner) in [(2.0, 1.0), (2.0, 0.5)] {
        let what = format!("{outer} / {inner}");
        let out = round(outer, inner).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&out, &what);
        assert!(vol(&out) < before, "{what}");
        let x = ((10.0 - outer) * (10.0 - outer) - 36.0_f64).sqrt();
        for x in [x, -x] {
            assert!(!vertex_at(&out, [x, 0.0, 15.0]), "{what} at {x}");
        }
    }
    // the pin says `NoRoom`; here the refusal names the edge the setback runs past the room of
    let refused = round(4.0, 2.0).expect_err("4 / 2 has no room");
    let InsertError::Fill {
        cause: FillError::Hole(HoleError::Setback(SetbackError::TooLong { edge, largest })),
        ..
    } = &refused
    else {
        panic!("4 / 2: {refused:?}")
    };
    assert!(rim.contains(edge) || walls.contains(edge), "{refused:?}");
    assert!(largest.mm() > 0.0 && largest.mm() < 15.0, "{refused:?}");
}

/// The pin's `a_blend_at_a_flush_tab_s_foot_builds_beside_a_rounded_boss_with_chamfered_feet`
/// (#33974, solidcore#3741): a plate 60 x 40 x 3, a tab x 20..30, y 32..40, 10 high, its back
/// flush with the plate's side, and a 10 mm boss whose uprights are rounded 4 and whose foot's
/// four flat runs are chamfered 1. Before: 7200 + 800, the boss 1000 less four corners of
/// `10 (16 - 4 pi)`, plus four feet of `2 / 2`: `8364 + 160 pi`. Along the tab's side, 8 long,
/// a chamfer `d` adds `4 d^2` and a round `8 r^2 (1 - pi / 4)`: one face, three edges and two
/// vertices more.
#[test]
fn a_blend_at_a_flush_tabs_foot_builds_beside_a_boss_with_chamfered_feet() {
    let plate = block([0.0, 0.0, -3.0], [60.0, 40.0, 3.0]);
    let tab = block([20.0, 32.0, 0.0], [10.0, 8.0, 10.0]);
    let boss = block([5.0, 5.0, 0.0], [10.0, 10.0, 10.0]);
    let b = op(&plate, &tab, BooleanOp::Union);
    let b = op(&b, &boss, BooleanOp::Union);
    let upright =
        [[5.0, 5.0], [15.0, 5.0], [5.0, 15.0], [15.0, 15.0]].map(|[x, y]| edge_at(&b, [x, y, 5.0]));
    let b = blend(&b, &[round_ask(&upright, 4.0)]).unwrap();
    let feet = [[10.0, 5.0], [10.0, 15.0], [5.0, 10.0], [15.0, 10.0]]
        .map(|[x, y]| edge_at(&b, [x, y, 0.0]));
    let b = blend(&b, &[chamfer_ask(&feet, 1.0)]).unwrap();
    let base = 8364.0 + 160.0 * PI;
    near(vol(&b), base, 1e-10, "before");
    let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
    let before = counts(&b);
    for (x, side, chamfer, d) in [
        (30.0, 1.0, true, 1.0),
        (30.0, 1.0, true, 4.0),
        (30.0, 1.0, false, 4.0),
        (20.0, -1.0, true, 4.0),
    ] {
        let what = format!("chamfer {chamfer} {d} at x = {x}");
        let e = [edge_at(&b, [x, 36.0, 0.0])];
        let (ask, added) = if chamfer {
            (chamfer_ask(&e, d), 4.0 * d * d)
        } else {
            (round_ask(&e, d), 8.0 * d * d * CORNER)
        };
        let out = blend(&b, &[ask]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&out, &what);
        near(vol(&out), base + added, 1e-10, &what);
        let after = counts(&out);
        assert_eq!(
            after,
            [before[0] + 1, before[1] + 3, before[2] + 2],
            "{what}"
        );
        for y in [32.0, 40.0] {
            assert!(vertex_at(&out, [x + side * d, y, 0.0]), "{what} at y = {y}");
            assert!(vertex_at(&out, [x, y, d]), "{what} at y = {y}");
        }
    }
}

/// The pin's `a_round_into_an_internal_void_sphere_is_refused_as_breaking_through` (#34696): a
/// 40 x 30 x 20 block, its uprights rounded 5, with a void ball of radius 1.9 whose centre is
/// 1.91 in from the front and the top. The top rim's round reaches the ball at the radius `r`
/// where the round's middle does: `(r - 1.91) sqrt 2 + 1.9 = r`, 1.934142. Asked to keep
/// cavities, 2 breaks in over 0.64 mm of a 30 mm edge and is refused (asked to open them, as
/// the pin does since #34856, it builds: `past_voids.rs`); at 1.92 it builds and takes
/// `100 r^2 (1 - pi / 4) + 2 pi r^2 (5 (1 - pi / 4) - (5 / 6 - pi / 4) r)`. Open: the pin's
/// second void, behind a curved corner, is not tested here.
#[test]
fn a_round_reaching_a_void_ball_is_refused_and_one_short_of_it_builds() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let uprights = [[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]]
        .map(|[x, y]| edge_at(&b, [x, y, 10.0]));
    let b = blend(&b, &[round_ask(&uprights, 5.0)]).unwrap();
    let b = op(&b, &ball([20.0, 1.91, 18.09], 1.9), BooleanOp::Subtract);
    let rim = level_edges(&b, 20.0);
    assert_eq!(rim.len(), 8);
    let limit = (1.91 * SQRT_2 - 1.9) / (SQRT_2 - 1.0);
    let e = {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let opts = BlendOptions {
            voids: scx_blend::Voids::Keep,
            ..BlendOptions::default()
        };
        blend_with(&b, &[round_ask(&rim, 2.0)], &opts, &mut cx)
            .map(|_| ())
            .expect_err("2 opens the void")
    };
    let InsertError::BreaksThrough(t) = &e else {
        panic!("{e:?}")
    };
    if let Some(fit) = t.fit() {
        let fit = fit.mm();
        assert!(fit < limit && fit > limit - 0.05, "{fit} against {limit}");
    }
    let r = 1.92;
    let out = blend(&b, &[round_ask(&rim, r)]).unwrap();
    sound(&out, "1.92");
    let takes = r * r * (100.0 * CORNER + 2.0 * PI * (5.0 * CORNER - (5.0 / 6.0 - FRAC_PI_4) * r));
    let got = vol(&b) - vol(&out);
    assert!((got - takes).abs() < 1e-6, "{got}, not {takes}");
}

/// The pin's `a_chamfer_larger_than_a_plain_cube_is_still_refused` (#34792): a chamfer of 20 on a
/// 10 mm cube takes the whole of it (the pin's `TooLarge`, for `OverflowKeepsNothing`), and is
/// refused naming the largest whose rails stay on the two faces, their width of 10.
#[test]
fn a_chamfer_larger_than_a_plain_cube_is_refused() {
    let b = block([0.0; 3], [10.0; 3]);
    let e = [edge_at(&b, [5.0, 0.0, 0.0])];
    let refused = blend(&b, &[chamfer_ask(&e, 20.0)]).expect_err("20 takes the whole cube");
    let InsertError::TooLarge { edge, fits, .. } = refused else {
        panic!("{refused:?}")
    };
    assert_eq!(edge, e[0]);
    near(fits, 10.0, 1e-12, "the largest that fits");
}

/// The pin's `a_round_square_to_its_edge_meets_its_end_face_in_its_radius` (#34931): a cube's
/// upright edge at (10, 10) rounded from `r` at the bottom to `s` at the top, each section
/// square to the edge a circle: the middle of the end arc on the bottom is `r` from
/// `(10 - r, 10 - r, 0)`. The volume taken is `(1 - pi / 4) 10 (r^2 + r s + s^2) / 3`. Open: the
/// pin's other angles between the faces, and its concave edge, are not tested here.
#[test]
fn a_varying_round_meets_its_end_faces_in_circles_of_its_radius() {
    for (r, s) in [(1.0, 2.0), (2.0, 1.0)] {
        let what = format!("{r} to {s}");
        let b = block([0.0; 3], [10.0; 3]);
        let e = edge_at(&b, [10.0, 10.0, 5.0]);
        let from = b
            .edge(e)
            .unwrap()
            .ends()
            .into_iter()
            .find(|&v| b.vertex(v).unwrap().point().z.abs() < 1e-9)
            .unwrap();
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[mm(r), mm(s)],
            from,
        )
        .unwrap();
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::law(law),
            section: Section::Circle,
        };
        let out = blend(&b, &[ask]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&out, &what);
        let takes = CORNER * 10.0 * (r * r + r * s + s * s) / 3.0;
        near(vol(&out), 1000.0 - takes, 1e-9, &what);
        for (r, z) in [(r, 0.0), (s, 10.0)] {
            let m = 10.0 - r + r * FRAC_1_SQRT_2;
            let off = out
                .edges()
                .map(|e| off_edge(&out, e.id(), p([m, m, z])))
                .fold(f64::INFINITY, f64::min);
            assert!(off < 1e-6, "{what} at z = {z}: {off}");
        }
    }
}

/// The pin's `a_variable_round_of_a_cylinder_rim_builds_either_way` (#34931): the top rim of a
/// cylinder of radius 20 rounded by a cubic law of 2 at its seam and 3 halfway round. The
/// section at each angle is a circle of the law's radius in the plane of the axis, so a round
/// takes `2 pi (20 (1 - pi / 4) <r^2> - (5 / 6 - pi / 4) <r^3>)`, the means over the angle; a
/// constant one is the same with its own `r^2` and `r^3`. The law's knots run over the edge by
/// its parameter, a circle's angle. Its control 4 is not reached: cut at the middle knot
/// (Boehm), the first half's controls are 2, 2, 3, 3, so there `r = 2 + 3 x^2 - 2 x^3` for `x`
/// in 0..1, and the second half is its mirror. So `<r^2> = 223 / 35` and `<r^3> = 463 / 28`.
#[test]
fn a_varying_round_of_a_cylinders_rim_takes_its_laws_means() {
    let b = cylinder([0.0; 3], 20.0, 60.0);
    let rim = level_edges(&b, 60.0);
    assert_eq!(rim.len(), 1);
    let from = b.edge(rim[0]).unwrap().ends()[0];
    let whole = 24000.0 * PI;
    let of_means =
        |r2: f64, r3: f64| 2.0 * PI * (20.0 * CORNER * r2 - (5.0 / 6.0 - FRAC_PI_4) * r3);
    let takes = |r: f64| of_means(r * r, r * r * r);
    for r in [2.0, 3.0, 4.0] {
        let out = blend(&b, &[round_ask(&rim, r)]).unwrap();
        near(vol(&out), whole - takes(r), 1e-9, "a constant round");
    }
    let law = EdgeLaw::bspline(
        Measure::Radius,
        LawRound::CrossSection,
        3,
        &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0],
        &[2.0, 2.0, 4.0, 2.0, 2.0].map(mm),
        from,
    )
    .unwrap();
    let ask = BlendAsk {
        edges: rim,
        size: Size::law(law),
        section: Section::Circle,
    };
    let out = blend(&b, &[ask]).unwrap_or_else(|e| panic!("{e:?}"));
    sound(&out, "the varying round");
    let took = whole - vol(&out);
    assert!(
        takes(2.0) < took && took < takes(3.0),
        "{took} not between {} and {}",
        takes(2.0),
        takes(3.0)
    );
    let want = of_means(223.0 / 35.0, 463.0 / 28.0);
    assert!((took - want).abs() < 1e-6, "{took}, not {want}");
}
