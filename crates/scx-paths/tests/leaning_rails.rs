// Written for solidcorex. Apache-2.0.
//! Leaning profiles sized fast by a guide rail along a free-form path, judged as along a line
//! (`scx-make` `tests/sweep_skin.rs`): the path here is a straight cubic span, or two, the free-form
//! twin of the line there.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{PathFrame, Rail, RailFit, Rails};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{
    PathPiece, PathSeg, PathSweepCause, PointPath, SpaceBezier, sweep_point_path,
    sweep_point_path_open,
};
use scx_planar::{Polycurve, Region, Segment};

const L: f64 = 10.0;

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn leaning(deg: f64) -> Frame {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    Frame::new(p3(0.0, 0.0, 0.0), Vec3::new(0.0, -s, c), Vec3::X).unwrap()
}

fn spans(of: &[[Point3; 4]]) -> PointPath {
    PointPath {
        pieces: vec![PathPiece::Segs(
            of.iter()
                .map(|c| PathSeg::Bezier(SpaceBezier::cubic(*c).unwrap()))
                .collect(),
        )],
    }
}

fn straight() -> PointPath {
    spans(&[[
        p3(0., 0., 0.),
        p3(0., 0., 3.),
        p3(0., 0., 6.),
        p3(0., 0., L),
    ]])
}

/// [`straight`] in two spans.
fn in_two() -> PointPath {
    spans(&[
        [
            p3(0., 0., 0.),
            p3(0., 0., 1.),
            p3(0., 0., 3.),
            p3(0., 0., 4.),
        ],
        [
            p3(0., 0., 4.),
            p3(0., 0., 6.),
            p3(0., 0., 8.),
            p3(0., 0., L),
        ],
    ])
}

enum Drawn<'a> {
    Chain(&'a [Point2]),
    Region(Vec<Segment>),
}

/// `d` leaning 30 degrees, swept along `path` by a rail from `(1, 0, 0)` that sizes it both ways from
/// 1 to `k`.
fn sized(d: &Drawn<'_>, path: &PointPath, k: f64) -> Result<Brep, PathSweepCause> {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let frame = PathFrame::Railed {
        rails: Rails::One(Rail::Line {
            from: p3(1.0, 0.0, 0.0),
            to: p3(k, 0.0, L),
        }),
        fit: RailFit::Scale,
    };
    let b = &mut Budget::unlimited();
    match d {
        Drawn::Chain(at) => {
            let lines = at.windows(2).map(|w| Segment::line(w[0], w[1])).collect();
            let c = Polycurve::new(lines, doc.resolution()).unwrap();
            sweep_point_path_open(&c, &leaning(30.0), path, &frame, &mut cx, b).map(|m| m.body)
        }
        Drawn::Region(s) => {
            let r = Region::new(s.clone(), Vec::new(), doc.resolution()).unwrap();
            sweep_point_path(&r, &leaning(30.0), path, &frame, &mut cx, b).map(|m| m.body)
        }
    }
}

fn pts(at: &[(f64, f64)]) -> Vec<Point2> {
    at.iter().map(|&(x, y)| Point2::new(x, y)).collect()
}

fn full(b: &Brep, what: &str) {
    let report =
        scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{what}: {:?} {:?}",
        report.list,
        report.undecided
    );
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

/// A sheet of a wall for each line of `at`, no finding on it, of the law's own area: the point `f`
/// along a line at a height `z` of the path goes to `(m x, m y cos 30, z + y / 2)`, `m = 1 + (k - 1)
/// z / L`, and the area is the integral of the cross of its two partials (Simpson's rule).
fn assert_walls_of(b: &Brep, at: &[Point2], k: f64) {
    let (s, c) = fmath::sin_cos(PI / 6.0);
    let g = (k - 1.0) / L;
    let n = 200;
    let rule = |i: i32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut want = 0.0;
    for w in at.windows(2) {
        let d = w[1] - w[0];
        for i in 0..=n {
            for j in 0..=n {
                let (f, z) = (f64::from(i) / f64::from(n), L * f64::from(j) / f64::from(n));
                let (q, m) = (w[0] + d * f, 1.0 + g * z);
                let along = Vec3::new(m * d.x, m * c * d.y, s * d.y);
                let up = Vec3::new(g * q.x, g * c * q.y, 1.0);
                want += rule(i) * rule(j) * along.cross(up).length();
            }
        }
    }
    want *= L / (9.0 * f64::from(n) * f64::from(n));
    let got = area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    near(got.value, want, 1e-8, "walls");
    assert_eq!(b.faces().count(), at.len() - 1);
    full(b, "walls");
}

/// A square, a disc and an open chain round the path are sized as fast as asked. At 1 to 41 over 10
/// mm a side of each runs back through its own section (`1 - 4 w < 0`, `w` up to `sin 30` times its
/// reach ahead), and still only flares outside the start's cap: seen along the path no wall comes over
/// another. The solids are the closed form `A cos 30 L (1 + k + k^2) / 3`, the sheet the law's area.
#[test]
fn a_leaning_profile_round_the_path_is_sized_as_fast_as_asked() {
    let corners = pts(&[(1., -1.), (1., 1.), (-1., 1.), (-1., -1.)]);
    let square: Vec<Segment> = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let disc = |r: f64| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
    for (n, path) in [("one span", straight()), ("two spans", in_two())] {
        for k in [2.0, 41.0] {
            for (what, drawn, area, faces) in [
                ("square", square.clone(), 4.0, 6),
                ("disc 0.5", disc(0.5), 0.25 * PI, 3),
                ("disc 1", disc(1.0), PI, 3),
            ] {
                let what = format!("{what}, {n}, 1 to {k}");
                let b = sized(&Drawn::Region(drawn), &path, k).unwrap();
                assert_eq!(b.faces().count(), faces, "{what}");
                full(&b, &what);
                let got = volume(
                    &b,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                let want = area * fmath::cos(PI / 6.0) * L * (1.0 + k + k * k) / 3.0;
                near(got.value, want, 1e-8, &what);
            }
            let chain = sized(&Drawn::Chain(&corners), &path, k).unwrap();
            assert_walls_of(&chain, &corners, k);
        }
    }
}
