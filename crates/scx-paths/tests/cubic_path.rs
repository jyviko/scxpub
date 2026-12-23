// Written for solidcorex. Apache-2.0.
//! `sweep_point_path` along one cubic Bezier span, judged against brep-bench's closed forms
//! (row `BB3`: spline/pipe-on-planar-cubic, pipe-on-twisted-cubic, square-on-planar-cubic).
//! Each path is a Pythagorean-hodograph cubic, so its length is a polynomial integral and the
//! swept solid's volume and area follow from Pappus and Weyl: a section that stays square to
//! the path, below its least radius of curvature, holds its area per unit length, and a disk's
//! rim its perimeter. The skin is the pin's sampled curve sweep (`Owed::PathSkin`); these hold
//! it to the truths at 1e-7, well inside the bench's 1e-6 grade.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PointPath, SpaceBezier, sweep_point_path};
use scx_planar::{Region, Segment};

/// The swept body's volume and area, measured on its exact geometry.
fn measures(b: &Brep) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.area)
}

/// The body passes the full check as one solid, with no finding (PF1532: the walls' nets
/// turn back where their rational corner rows reach past the path's radius of curvature,
/// and the check proves the walls themselves do not).
fn clean(b: &Brep) {
    let d = Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// `region` drawn square to the span at its start (its x axis up, world z), swept plainly
/// along the cubic of `ctrl`.
fn along_cubic(region: &Region, ctrl: [[f64; 3]; 4]) -> Brep {
    along_cubics(region, &[ctrl])
}

/// The same along cubics joined end to end, each leaving as the one before it arrives.
fn along_cubics(region: &Region, ctrls: &[[[f64; 3]; 4]]) -> Brep {
    let (body, basis) = swept(region, ctrls);
    assert_eq!(
        basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
    body
}

/// The sweep along the cubics and what it stands on.
fn swept(region: &Region, ctrls: &[[[f64; 3]; 4]]) -> (Brep, Option<Basis>) {
    let spans = ctrls
        .iter()
        .map(|c| PathSeg::Bezier(SpaceBezier::cubic(c.map(p3)).unwrap()))
        .collect();
    let t = p3(ctrls[0][1]) - p3(ctrls[0][0]);
    along_spans(region, spans, t, Vec3::Z)
}

/// The sweep along `spans`, leaving along `t`, the region's x along `up`.
fn along_spans(region: &Region, spans: Vec<PathSeg>, t: Vec3, up: Vec3) -> (Brep, Option<Basis>) {
    let plane = Frame::new(spans[0].start(), t, up).unwrap();
    let path = PointPath {
        pieces: vec![PathPiece::Segs(spans)],
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = sweep_point_path(
        region,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut cx,
        &mut Budget::unlimited(),
    )
    .unwrap();
    (made.body, made.faces.basis)
}

fn disk(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap()
}

#[test]
fn a_fat_pipe_round_a_planar_cubic_holds_its_area_per_length() {
    // r = 20 against a least radius of curvature 24; |c'(t)| = 12 (4 + (2t - 1)^2), L = 52.
    let b = along_cubic(
        &disk(20.0),
        [
            [0.0, 0.0, 0.0],
            [12.0, -16.0, 0.0],
            [32.0, -16.0, 0.0],
            [44.0, 0.0, 0.0],
        ],
    );
    let (v, a) = measures(&b);
    near(v, PI * 400.0 * 52.0, "volume");
    near(a, 2880.0 * PI, "area");
    clean(&b);
}

#[test]
fn a_pipe_along_a_twisted_cubic_holds_its_area_per_length() {
    // r = 8 against a least radius of curvature 10.28; |c'(t)| = 6 (10 (1-t)^2 + 2t (1-t) +
    // 9t^2), L = 40; torsion only slides the disk round in its own plane.
    let b = along_cubic(
        &disk(8.0),
        [
            [0.0, 0.0, 0.0],
            [12.0, 16.0, 0.0],
            [26.0, 8.0, 0.0],
            [24.0, 0.0, 16.0],
        ],
    );
    let (v, a) = measures(&b);
    near(v, 2560.0 * PI, "volume");
    near(a, 768.0 * PI, "area");
    clean(&b);
}

#[test]
fn a_square_bar_along_a_planar_cubic_keeps_its_sides_upright() {
    // A 20 x 20 square, two sides horizontal; |c'(t)| = 6 ((3 - 2t)^2 + (1 + t)^2), L = 40.
    // The upright sides are the path's offsets at +-10, of lengths L -+ 10 pi / 2.
    let h = 10.0;
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)];
    let square = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(square, Vec::new(), Document::default().resolution()).unwrap();
    let b = along_cubic(
        &region,
        [
            [0.0, 0.0, 0.0],
            [16.0, 12.0, 0.0],
            [18.0, 26.0, 0.0],
            [12.0, 34.0, 0.0],
        ],
    );
    let (v, a) = measures(&b);
    near(v, 400.0 * 40.0, "volume");
    near(a, 4000.0, "area");
    clean(&b);
}

/// The fillet of legs 6 left of the path and up: the frame's x is up, its y to the path's right.
fn fillet() -> Region {
    let corners = [(0.0, 0.0), (0.0, -6.0), (6.0, 0.0)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..3)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 3]))
        .collect();
    Region::new(sides, vec![], Document::default().resolution()).unwrap()
}

/// The cubics' length, each by Simpson's rule on its own derivative.
fn length_of(ctrls: &[[[f64; 3]; 4]]) -> f64 {
    let n = 200;
    let mut length = 0.0;
    for c in ctrls {
        let speed = |t: f64| {
            let d = |j: usize| {
                let (u, e) = (1.0 - t, |i: usize| c[i + 1][j] - c[i][j]);
                3.0 * (u * u * e(0) + 2.0 * u * t * e(1) + t * t * e(2))
            };
            (d(0) * d(0) + d(1) * d(1) + d(2) * d(2)).sqrt()
        };
        for i in 0..n {
            let (a, h) = (f64::from(i) / f64::from(n), 1.0 / f64::from(n));
            length += h / 6.0 * (speed(a) + 4.0 * speed(a + h / 2.0) + speed(a + h));
        }
    }
    length
}

/// `got` is the fillet's `want` for walls within the resolution, 1e-5, all round its outline.
fn held(got: f64, want: f64, length: f64) {
    let slack = 1e-5 * 6.0 * (2.0 + 2f64.sqrt()) * length;
    assert!((got - want).abs() <= slack, "got {got}, want {want}");
}

/// SolidCraft's `along_a_sketch_spline_the_weld_follows_its_proved_arcs` (#35311, PF6460): a fillet
/// of legs 6 to the left of an S-shaped cubic. A section whose centroid stands `m` left of a plane
/// path sweeps `A (L - m turn)`; this cubic leaves as it arrives, at 45 degrees, so the turn is
/// nothing and the volume is `18 L` however far off the path the section stands.
#[test]
fn a_section_beside_an_s_shaped_cubic_is_its_area_times_the_length() {
    let ctrl = [
        [0.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [20.0, -10.0, 0.0],
        [30.0, 0.0, 0.0],
    ];
    let region = fillet();
    let b = along_cubic(&region, ctrl);
    clean(&b);
    let length = length_of(&[ctrl]);
    held(measures(&b).0, 18.0 * length, length);
}

/// SolidCraft's `along_a_long_wiggly_spline_the_weld_is_one_body` (#35311, PF6460): the fillet beside
/// `y = 10 sin(2 pi x / 80)` over 400, drawn as 20 cubics. Five whole waves arrive as they
/// leave, so the turns add to nothing and the volume is `18 L`.
#[test]
fn a_section_beside_five_waves_of_a_spline_is_its_area_times_the_length() {
    let k = 2.0 * PI / 80.0;
    let at = |x: f64| [x, 10.0 * fmath::sin(k * x), 0.0];
    let third = |x: f64| (20.0 / 3.0, 20.0 / 3.0 * 10.0 * k * fmath::cos(k * x));
    let ctrls: Vec<[[f64; 3]; 4]> = (0..20)
        .map(|i| {
            let (a, b) = (20.0 * f64::from(i), 20.0 * f64::from(i + 1));
            let ((p, q), (da, db)) = ((at(a), at(b)), (third(a), third(b)));
            [
                p,
                [p[0] + da.0, p[1] + da.1, 0.0],
                [q[0] - db.0, q[1] - db.1, 0.0],
                q,
            ]
        })
        .collect();
    let region = fillet();
    let b = along_cubics(&region, &ctrls);
    clean(&b);
    let length = length_of(&ctrls);
    held(measures(&b).0, 18.0 * length, length);
}

/// `along_a_nearly_straight_spline_the_weld_is_the_straight_one` (PF6460): a cubic dragged 1e-5 off
/// a line of 100 carries the fillet as the line does.
#[test]
fn a_section_beside_a_cubic_a_hair_off_straight_is_the_prism() {
    let ctrl = [
        [0.0, 0.0, 0.0],
        [33.0, 1e-5, 0.0],
        [66.0, -1e-5, 0.0],
        [100.0, 0.0, 0.0],
    ];
    let region = fillet();
    let (b, _) = swept(&region, &[ctrl]);
    clean(&b);
    held(measures(&b).0, 1800.0, 100.0);
}

/// `along_a_flat_3d_spline_the_weld_is_the_sketch_spline_s` (PF6460): the S-shaped cubic on a
/// plane off the world's axes sweeps what it does on the sketch's.
#[test]
fn a_section_beside_a_cubic_on_a_tilted_plane_is_the_flat_one() {
    let plane = Frame::new(
        Point3::new(3.0, -4.0, 5.0),
        Vec3::new(1.0, 2.0, 5.0),
        Vec3::X,
    )
    .unwrap();
    let ctrl = [(0.0, 0.0), (10.0, 10.0), (20.0, -10.0), (30.0, 0.0)].map(|(x, y)| {
        let p = plane.origin() + *plane.x() * x + *plane.y() * y;
        [p.x, p.y, p.z]
    });
    let span = PathSeg::Bezier(SpaceBezier::cubic(ctrl.map(p3)).unwrap());
    let t = p3(ctrl[1]) - p3(ctrl[0]);
    let (b, _) = along_spans(&fillet(), vec![span], t, *plane.z());
    clean(&b);
    let length = length_of(&[ctrl]);
    held(measures(&b).0, 18.0 * length, length);
}

/// `along_a_long_drawn_3d_spline_the_weld_has_a_face_a_side`'s closed contour (PF6460): the fillet
/// inside a wavy ring of eight cubics. One turn to the left, so `18 (L - 2 2 pi)`.
#[test]
fn a_section_inside_a_wavy_ring_closes_on_itself() {
    let step = PI / 4.0;
    let (sin, cos) = (fmath::sin, fmath::cos);
    let radius = |a: f64| 60.0 + 6.0 * cos(4.0 * a);
    let on = |k: i32| {
        let a = f64::from(k % 8) * step;
        [radius(a) * cos(a), radius(a) * sin(a), 0.0]
    };
    let third = |k: i32| {
        let a = f64::from(k % 8) * step;
        let (r, dr) = (radius(a), -24.0 * sin(4.0 * a));
        let d = [dr * cos(a) - r * sin(a), dr * sin(a) + r * cos(a)];
        d.map(|x| x * step / 3.0)
    };
    let ctrls: Vec<[[f64; 3]; 4]> = (0..8)
        .map(|k| {
            let (p, q, d, e) = (on(k), on(k + 1), third(k), third(k + 1));
            let (c1, c2) = (
                [p[0] + d[0], p[1] + d[1], 0.0],
                [q[0] - e[0], q[1] - e[1], 0.0],
            );
            [p, c1, c2, q]
        })
        .collect();
    let (b, _) = swept(&fillet(), &ctrls);
    clean(&b);
    let length = length_of(&ctrls);
    held(measures(&b).0, 18.0 * (length - 4.0 * PI), length);
}

/// `along_a_sketch_conic_that_is_a_circle_the_weld_is_the_arc_s` (PF6460): a quarter circle of
/// radius 50 drawn as a conic sweeps `18 48 pi / 2`, as the arc does.
#[test]
fn a_section_beside_a_conic_quarter_circle_is_the_arc_s() {
    let conic = SpaceBezier::weighted(&[
        (Point3::new(50.0, 0.0, 0.0), 1.0),
        (
            Point3::new(50.0, 50.0, 0.0),
            core::f64::consts::FRAC_1_SQRT_2,
        ),
        (Point3::new(0.0, 50.0, 0.0), 1.0),
    ])
    .unwrap();
    let (b, _) = along_spans(&fillet(), vec![PathSeg::Bezier(conic)], Vec3::Y, Vec3::Z);
    clean(&b);
    held(measures(&b).0, 18.0 * 48.0 * PI / 2.0, 50.0 * PI / 2.0);
}

/// A profile holding a segment as two pieces, a thin ellipse arc whose end is a hair off its
/// joint (PF6690), sweeps to the faces of the profile whose arc ends on it: one wall a segment.
#[test]
fn an_arc_the_region_splits_sweeps_to_one_wall() {
    let (a, b, from, sweep) = (1.0, 0.02, 0.8, 4.0);
    let at = |t: f64, off: f64| {
        let (sin, cos) = fmath::sin_cos(t);
        let normal = Vec2::new(b * cos, a * sin).normalized().unwrap();
        Point2::new(a * cos, b * sin) + *normal * off
    };
    let ends = [at(from, 0.0), at(from + sweep, 0.0)];
    let made = [0.0, 2.5e-7].map(|off| {
        let (o, major) = (Point2::new(0.0, 0.0), Vec2::new(a, 0.0));
        let mut outer = vec![Segment::ellipse(o, major, b / a, ends, Sense::Forward)];
        let corners = [
            at(from + sweep, off),
            Point2::new(0.5, -1.0),
            Point2::new(2.0, -1.0),
            Point2::new(2.0, 1.0),
            ends[0],
        ];
        outer.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
        let region = Region::new(outer, Vec::new(), Document::default().resolution()).unwrap();
        assert_eq!(region.outer().sources().is_split(), off > 0.0);
        let body = along_cubic(
            &region,
            [
                [0.0, 0.0, 0.0],
                [0.0, 20.0, 0.0],
                [15.0, 35.0, 0.0],
                [40.0, 40.0, 0.0],
            ],
        );
        clean(&body);
        (body.faces().count(), measures(&body).0)
    });
    let [(faces, volume), (split_faces, split_volume)] = made;
    assert_eq!(split_faces, faces);
    // Pappus: the areas differ by the move over the line and the arc's piece it moves, under 2.4
    // long; the path is shorter than its control polygon, 66.7, and the profile's far side, 2 off
    // it, runs longer by 2 of its quarter turn: under 70.
    let most = 2.5e-7 * 2.4 * 70.0;
    assert!(
        (split_volume - volume).abs() <= most,
        "{split_volume} {volume}"
    );
}
