// Written for solidcorex. Apache-2.0.
//! Row `PF5177` (Brett D61 12-17, option (a), fully smooth): the setback corner where three
//! concave rounds meet at the saddle vertex of three boxes (the user case `three_square`), the
//! three convex edges between them left sharp.
//!
//! The pin refuses it (`CornerUnsupported`: its setback corner takes only vertices whose
//! every edge is blended; docs/12 `setback-corner-sharp-edges`). scx walks round the vertex:
//! each round stops at its setback `max(1.5 r, least + r/4)` = 1.5 r (least 0 here), each
//! sharp edge at its own `C*`, 1.5 r from the vertex, and between two rounds the spring across
//! their sharp edge is two quadratic halves, each on its own face and tangent to the edge at
//! `C*` (a cusp), so the sharp edge fades out to a point and the fill is G1 to every face
//! round it. At each `C*` the fill is tangent to both of the edge's faces, so its surface has
//! no normal there: a flat corner, which the check accepts there and only there
//! (`scx-check` `health::fades_out`).
//!
//! Volume: the three boxes are 50000; each round takes `(1 - pi/4) r^2` off its straight run,
//! 20, 25 and 25 less its setback 1.5 r, so `(1 - pi/4) r^2 (70 - 4.5 r)` in all; the corner
//! adds `c r^3`, as every point of the construction (setbacks, rails, the edges' meeting
//! points, `C*`, the sides and so the patch built from them) is the vertex plus `r` times a
//! fixed vector. `c` is a record, no truth: read off r = 1 of the patch whose two derivatives
//! across each inner side are each the mean of both sides' cubics (row `PF6893`), and it holds at
//! r = 2 and 3, which is the scaling's check. The mirrored body's corner, its patch's loop
//! reversed, adds the same.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::flat_corners;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let doc = Document::default();
    let c = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ]
    .map(|[x, y]| Point2::new(x, y));
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(lo[2]), mm(hi[2])),
        &doc,
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The three boxes' union, 50000 mm^3.
fn three_square() -> Brep {
    let a = block([0.0, 0.0, 0.0], [25.0, 25.0, 20.0]);
    let b = block([25.0, 0.0, 0.0], [50.0, 25.0, 40.0]);
    let c = block([25.0, 25.0, 0.0], [50.0, 50.0, 20.0]);
    union(&union(&a, &b), &c)
}

/// The edge from `a` to `b` (either way).
fn edge(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    let near = |x: Point3, y: Point3| (x - y).length() < 1e-9;
    body.edges()
        .find(|e| {
            let [s, t] = [e.start().point(), e.end().point()];
            (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
        })
        .map_or_else(|| panic!("no edge {a:?} {b:?}"), scx_brep::Edge::id)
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

/// Faces, edges with a curve, vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [
        b.faces().count(),
        b.edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
            .count(),
        b.vertices().count(),
    ]
}

/// The body passes scx's own Full check with no finding.
fn assert_clean(b: &Brep, name: &str) {
    with_cx(|cx| {
        let r = scx_check::check(b, cx, Scope::Full).unwrap();
        assert_eq!(r.class, Class::Solid, "{name}");
        assert!(r.list.is_empty(), "{name}: {:?}", r.list);
    });
}

/// The three concave edges at the saddle vertex, each with its length.
fn concave(body: &Brep) -> [(&'static str, EdgeId, f64); 3] {
    let at = p(25.0, 25.0, 20.0);
    [
        ("V", edge(body, p(25.0, 25.0, 0.0), at), 20.0),
        ("Y", edge(body, p(25.0, 0.0, 20.0), at), 25.0),
        ("X", edge(body, p(50.0, 25.0, 20.0), at), 25.0),
    ]
}

/// The corner's volume over r^3, a record of the two-sided mean patch (module doc).
const CORNER: f64 = 0.741_732_402;

/// The three boxes with the three concave edges rounded at `r`.
fn rounded(body: &Brep, r: f64) -> Brep {
    rounded_edges(body, concave(body).map(|(_, e, _)| e), r)
}

fn rounded_edges(body: &Brep, edges: [EdgeId; 3], r: f64) -> Brep {
    let asks: Vec<BlendAsk> = edges
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    with_cx(|cx| blend(body, &asks, cx)).unwrap().done.body
}

/// The mirrored body, whose patch's loop runs the other way round, and the edges asked in
/// reverse: the same volume to the rounding of its integral (row `PF6893`).
#[test]
fn a_mirrored_saddle_keeps_the_volume() {
    let body = three_square();
    let mirrored = {
        let mut d = body.edit();
        d.transform(
            &Affine::reflection(Point3::ORIGIN, Vec3::X).unwrap(),
            &Document::default(),
        )
        .unwrap();
        d.finish(&Document::default()).unwrap().0
    };
    let at = p(-25.0, 25.0, 20.0);
    let across = [
        edge(&mirrored, p(-25.0, 25.0, 0.0), at),
        edge(&mirrored, p(-25.0, 0.0, 20.0), at),
        edge(&mirrored, p(-50.0, 25.0, 20.0), at),
    ];
    let back = |mut e: [EdgeId; 3]| {
        e.reverse();
        e
    };
    for r in [1.0, 2.0, 3.0] {
        let v = vol(&rounded(&body, r));
        for (what, got) in [
            ("mirrored", vol(&rounded_edges(&mirrored, across, r))),
            (
                "reversed",
                vol(&rounded_edges(
                    &body,
                    back(concave(&body).map(|(_, e, _)| e)),
                    r,
                )),
            ),
        ] {
            // the volume's own relative accuracy, 1e-12, at each body
            assert!(
                (got - v).abs() <= 2e-12 * v,
                "{what} r {r}: {got} against {v}"
            );
        }
    }
}

#[test]
fn three_concave_rounds_meet_in_a_smooth_setback_corner() {
    let body = three_square();
    for r in [1.0, 2.0, 3.0] {
        let b = rounded(&body, r);
        let name = format!("r = {r}");
        // 12 planes, 3 rounds and the fill's 9 pieces, one per side: 3 sections and the
        // three sharp edges' 6 halves (the pin refuses)
        assert_eq!(counts(&b), [24, 60, 38], "{name}");
        let want = 50_000.0 + (1.0 - PI / 4.0) * r * r * (70.0 - 4.5 * r) + CORNER * r * r * r;
        let v = vol(&b);
        assert!((v - want).abs() < 1e-6, "{name}: {v} against {want}");
        assert_clean(&b, &name);
        // G1 across every edge of the fill: sampled, 0.000 degrees measured at each r
        let (worst, read) = seams(&b);
        assert!(read >= 27, "{name}: {read} edges read");
        assert!(worst < 1e-2, "{name}: {worst} degrees");
        // each sharp edge fades out at its C*, 1.5 r from the vertex, where a fill face has
        // its flat corner; no surface has one anywhere else
        let d = 1.5 * r;
        let mut stars = vec![
            p(25.0 - d, 25.0, 20.0),
            p(25.0, 25.0 + d, 20.0),
            p(25.0, 25.0, 20.0 + d),
        ];
        let mut flats: Vec<Point3> = b.faces().flat_map(|f| flat_corners(f.surface())).collect();
        let key = |q: &Point3| (q.x + 2.0 * q.y + 4.0 * q.z).to_bits();
        stars.sort_by_key(key);
        flats.sort_by_key(key);
        assert_eq!(flats.len(), 3, "{name}: {flats:?}");
        for (f, s) in flats.iter().zip(&stars) {
            assert!((*f - *s).length() < 1e-9, "{name}: {flats:?}");
            assert!(
                b.vertices().any(|x| (x.point() - *s).length() < 1e-9),
                "{name}: no vertex at {s:?}"
            );
        }
    }
}

fn kind(s: &scx_surface::Surface) -> &'static str {
    match s {
        scx_surface::Surface::Nurbs(_) => "N",
        scx_surface::Surface::Plane(_) => "P",
        scx_surface::Surface::Cylinder(_) => "C",
        _ => "?",
    }
}

/// The largest angle (degrees) between the two faces' normals at 15 stations inside each edge
/// beside a NURBS face (the fill's), with the edges so read.
fn seams(body: &Brep) -> (f64, usize) {
    use scx_nurbs::Approach;
    let (mut worst, mut read) = (0.0f64, 0);
    for e in body.edges() {
        let faces: Vec<_> = body
            .faces()
            .filter(|f| f.uses().any(|u| u.record().edge == e.id()))
            .map(|f| f.surface().clone())
            .collect();
        let [s0, s1] = faces.as_slice() else { continue };
        if kind(s0) != "N" && kind(s1) != "N" {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let mut angles = Vec::new();
        for k in 1..16 {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 16.0;
            let p = curve.point(t);
            let normal = |s: &scx_surface::Surface| {
                let foot = s
                    .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
                let uv = foot.foot().at;
                s.normal(uv, [Approach::Above; 2]).unwrap().as_vec()
            };
            let (n0, n1) = (normal(s0), normal(s1));
            angles
                .push(scx_num::fmath::atan2(n0.cross(n1).length(), n0.dot(n1).abs()).to_degrees());
        }
        read += 1;
        worst = angles.iter().fold(worst, |m, x| m.max(*x));
    }
    (worst, read)
}
