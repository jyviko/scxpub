// Written for solidcorex. Apache-2.0.
//! Two-distance rounds of a ball's circular rims (row `PF6515`, the pin's #33476): a bored
//! ball, the rod its bore takes out, and ball segments cut flat, on closed forms. Each distance
//! runs along its face from the rim (ruling D59: along the ball it is the arc's length, where
//! the pin's is the straight distance).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendOptions, SizeError, TraceError, TurnChoice, blend_with, two_distance_conic};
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
use scx_testkit::bodies::made;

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

/// What a tangent conic takes off a ball of radius 5 at a rim, turned about z, by
/// `V = |closed integral of pi rho^2 dz|`: along the ball's meridian from the rim at the angle
/// `rim` to the foot at the angle `at`, along the conic to `foot` on the other face, whose unit
/// normal is `n2`, and `back` along that face to the rim. The conic is the rational quadratic
/// through the tangents' corner with middle weight `sqrt((1 + n1 . n2) / 2)`.
fn rim_conic_takes(rim: f64, at: f64, foot: [f64; 2], n2: [f64; 2], back: f64) -> f64 {
    let along = |a: f64| fmath::sin(a) - fmath::sin(a) * fmath::sin(a) * fmath::sin(a) / 3.0;
    let meridian = 125.0 * PI * (along(at) - along(rim));
    let f1 = [5.0 * fmath::cos(at), 5.0 * fmath::sin(at)];
    let dot = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
    let towards = |n: [f64; 2], d: [f64; 2]| if dot(n, d) < 0.0 { [-n[0], -n[1]] } else { n };
    let chord = [foot[0] - f1[0], foot[1] - f1[1]];
    let n1 = towards([-fmath::cos(at), -fmath::sin(at)], chord);
    let n2 = towards(n2, [-chord[0], -chord[1]]);
    let t1 = [-n1[1], n1[0]];
    let s = dot(chord, n2) / dot(t1, n2);
    let corner = [f1[0] + s * t1[0], f1[1] + s * t1[1]];
    let w = (0.5 * (1.0 + dot(n1, n2))).sqrt();
    let slice = |t: f64| {
        let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
        let (d0, d1, d2) = (-2.0 * (1.0 - t), 2.0 * w * (1.0 - 2.0 * t), 2.0 * t);
        let (den, dden) = (b0 + b1 + b2, d0 + d1 + d2);
        let rho = (b0 * f1[0] + b1 * corner[0] + b2 * foot[0]) / den;
        let z = b0 * f1[1] + b1 * corner[1] + b2 * foot[1];
        let dz = d0 * f1[1] + d1 * corner[1] + d2 * foot[1];
        PI * rho * rho * (dz * den - z * dden) / (den * den)
    };
    // Simpson on 4000 pieces: under 1e-13 on this smooth integrand
    let h = 1.0 / 4000.0;
    let inner: f64 = (1..4000)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * slice(h * f64::from(i)))
        .sum();
    let conic = h / 3.0 * (slice(0.0) + inner + slice(1.0));
    (meridian + conic + back).abs()
}

/// The two-distance round of `edges` with `d`, its turn `turn`.
fn two_distances(
    b: &Brep,
    edges: &[EdgeId],
    d: [f64; 2],
    turn: TurnChoice,
) -> Result<Brep, TraceError> {
    let stop = Stop::new();
    let asks = two_distance_conic(b, edges, d.map(mm), false, &mut Budget::unlimited(), &stop)?;
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    Ok(with_cx(|cx| blend_with(b, &asks, &opts, cx))
        .unwrap_or_else(|e| panic!("{d:?}: {e:?}"))
        .done
        .body)
}

/// Both turns build it (there is no corner), one face more, clean, `takes` less than `before`.
fn rounded(body: &Brep, edges: &[EdgeId], d: [f64; 2], before: f64, takes: f64, what: &str) {
    for turn in [TurnChoice::Mitre, TurnChoice::Auto] {
        let out = two_distances(body, edges, d, turn).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        near(vol(&out), before - takes, 1e-8, what);
        sound(&out, what);
        assert_eq!(out.faces().count(), body.faces().count() + 1, "{what}");
    }
}

/// The ball of radius 5 with a bore of radius 2 through it (`28 sqrt 21 pi`), its upper rim
/// rounded between a foot on the ball and one down the bore.
#[test]
fn a_bored_balls_rim_takes_a_two_distance_round_to_its_closed_form() {
    let root21 = 21.0_f64.sqrt();
    let rod = cylinder([0.0, 0.0, -6.0], 2.0, 12.0);
    let bored = op(&ball([0.0; 3], 5.0), &rod, BooleanOp::Subtract);
    let whole = 28.0 * root21 * PI;
    near(vol(&bored), whole, 1e-10, "the bored ball");
    let rim = [edge_at(&bored, [0.0, 2.0, root21])];
    let angle = fmath::atan2(root21, 2.0);
    for d in [[0.5, 0.5], [1.0, 1.0], [2.0, 1.0], [1.0, 2.0], [1.0, 3.0]] {
        let takes = rim_conic_takes(
            angle,
            angle - d[0] / 5.0,
            [2.0, root21 - d[1]],
            [1.0, 0.0],
            4.0 * PI * d[1],
        );
        rounded(&bored, &rim, d, whole, takes, &format!("{d:?}"));
    }
}

/// 3 along the ball and 0.1 down the bore: the ball's tangent at its foot leaves the bore's line
/// on the wrong side, so no conic tangent to both joins the feet. The straight section's would
/// be another round (3% off, out of the ball); refused, as the pin does.
#[test]
fn setbacks_that_fold_along_the_ball_are_refused() {
    let rod = cylinder([0.0, 0.0, -6.0], 2.0, 12.0);
    let bored = op(&ball([0.0; 3], 5.0), &rod, BooleanOp::Subtract);
    let rim = [edge_at(&bored, [0.0, 2.0, 21.0_f64.sqrt()])];
    let got = two_distances(&bored, &rim, [3.0, 0.1], TurnChoice::Mitre);
    assert!(
        matches!(
            got,
            Err(TraceError::Size {
                cause: SizeError::ConicFolds { .. },
                ..
            })
        ),
        "{got:?}"
    );
}

/// The rod the bore takes out, capped by the ball at both ends: the round's foot on the cap runs
/// up towards the pole. Its volume is the ball's less the bored ball's.
#[test]
fn a_ball_capped_rods_rim_takes_a_two_distance_round_to_its_closed_form() {
    let root21 = 21.0_f64.sqrt();
    let rod = cylinder([0.0, 0.0, -6.0], 2.0, 12.0);
    let capped = op(&rod, &ball([0.0; 3], 5.0), BooleanOp::Intersect);
    let whole = 500.0 * PI / 3.0 - 28.0 * root21 * PI;
    near(vol(&capped), whole, 1e-10, "the capped rod");
    let rim = [edge_at(&capped, [0.0, 2.0, root21])];
    let angle = fmath::atan2(root21, 2.0);
    for d in [[0.5, 0.5], [0.5, 1.0]] {
        let takes = rim_conic_takes(
            angle,
            angle + d[0] / 5.0,
            [2.0, root21 - d[1]],
            [1.0, 0.0],
            4.0 * PI * d[1],
        );
        rounded(&capped, &rim, d, whole, takes, &format!("{d:?}"));
    }
}

/// The ball of radius 5 cut level at `top`, its flat rim rounded between a foot in along the
/// flat face and one down the ball.
#[test]
fn a_ball_segments_flat_rim_takes_a_two_distance_round_to_its_closed_form() {
    for (top, d) in [
        (3.0, [0.5, 0.5]),
        (3.0, [1.0, 1.0]),
        (3.0, [0.5, 1.5]),
        (0.0, [0.5, 0.5]),
        (-2.0, [0.5, 0.5]),
    ] {
        let what = format!("cut at {top}, {d:?}");
        let above = block([-10.0, -10.0, top], [20.0, 20.0, 10.0]);
        let body = op(&ball([0.0; 3], 5.0), &above, BooleanOp::Subtract);
        let before = PI * (250.0 / 3.0 + 25.0 * top - top * top * top / 3.0);
        near(vol(&body), before, 1e-10, &what);
        let a = (25.0 - top * top).sqrt();
        let angle = fmath::atan2(top, a);
        let takes = rim_conic_takes(angle, angle - d[1] / 5.0, [a - d[0], top], [0.0, 1.0], 0.0);
        rounded(&body, &level_edges(&body, top), d, before, takes, &what);
    }
}
