// Written for solidcorex. Apache-2.0.
//! What the `probe3_*` tests of this crate share: the pin's #30477 to #31627 tests build their
//! bodies with the pin's makers, here the scx ones, and pick edges by a point they pass
//! through, as the pin's `edge_at` does.
#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, TurnChoice, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A context under `proofs`.
pub fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

pub fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_proofs(Proofs::Prove, f)
}

/// The volume to 1e-12 relative.
pub fn vol(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The volume to `rel` relative.
pub fn vol_to(body: &Brep, rel: f64) -> f64 {
    volume(
        body,
        RelAccuracy::new(rel).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The Full check finds nothing and the class is a solid (the pin's `check(CheckLevel::All)`
/// is valid).
pub fn full_valid(what: &str, body: &Brep) {
    let report = with_cx(|cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.list.is_empty(), "{what}: {report:?}");
}

/// Vertices, edges, faces and shells, the pin's `[vertices, edges, faces, shells]`. The pin's
/// shells are its solids' boundaries; scx also keeps the shell of the space outside (a plain
/// block has two), so the solid regions' shells are counted.
pub fn counts(body: &Brep) -> [usize; 4] {
    [
        body.vertices().count(),
        body.edges().count(),
        body.faces().count(),
        body.shells().filter(|s| s.region().is_solid()).count(),
    ]
}

pub fn frame_z(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::new(0.0, 0.0, 1.0), Vec3::X).unwrap()
}

/// The region extruded from z = 0 up by `height`.
pub fn extruded(region: &Region, height: f64) -> Brep {
    with_cx(|cx| extrude(region, &frame_z(0.0), Span::new(mm(0.0), mm(height)), cx))
        .unwrap()
        .body
}

/// The box with its low corner at `origin`.
pub fn block_at(origin: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    scx_testkit::bodies::made::block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

/// The sphere of radius `r` about `centre`.
pub fn sphere_at(centre: [f64; 3], r: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(centre[0], centre[1], centre[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    with_cx(|cx| scx_make::sphere(&frame, mm(r), cx))
        .unwrap()
        .body
}

/// The cylinder of radius `r` and height `h` standing on `(x, y, z)`, its axis along z.
pub fn cylinder_at(base: [f64; 3], r: f64, h: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(base[0], base[1], base[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    with_cx(|cx| scx_make::cylinder(&frame, mm(r), mm(h), cx))
        .unwrap()
        .body
}

pub fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The rectangle `[x0, x1] x [y0, y1]` as a region.
pub fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    let outer = vec![
        Segment::line(p2(x0, y0), p2(x1, y0)),
        Segment::line(p2(x1, y0), p2(x1, y1)),
        Segment::line(p2(x1, y1), p2(x0, y1)),
        Segment::line(p2(x0, y1), p2(x0, y0)),
    ];
    Region::new(outer, Vec::new(), Document::default().resolution()).unwrap()
}

/// The ring between the circles of radius `inner` and `outer` about the origin.
pub fn ring(inner: f64, outer: f64) -> Region {
    let o = vec![Segment::circle(p2(0.0, 0.0), outer, Sense::Forward)];
    let h = vec![Segment::circle(p2(0.0, 0.0), inner, Sense::Forward)];
    Region::new(o, vec![h], Document::default().resolution()).unwrap()
}

pub fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

pub fn subtract(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

pub fn intersect(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Intersect, cx))
        .unwrap()
        .body
}

/// The edge that passes through `q` to 1e-7: each edge sampled, its nearest sample refined by
/// ternary search on the distance (the pin's `edge_at`).
pub fn edge_through(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let n = 256;
            let h = interval.length() / f64::from(n);
            let d = |t: f64| (curve.point(t) - q).length();
            let best = (0..=n)
                .map(|i| interval.min() + h * f64::from(i))
                .min_by(|a, b| d(*a).total_cmp(&d(*b)))
                .unwrap();
            let (mut lo, mut hi) = (
                (best - h).max(interval.min()),
                (best + h).min(interval.max()),
            );
            for _ in 0..100 {
                let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if d(m1) < d(m2) {
                    hi = m2;
                } else {
                    lo = m1;
                }
            }
            d(0.5 * (lo + hi)) < 1e-7
        })
        .unwrap_or_else(|| panic!("no edge through {q:?}"))
        .id()
}

/// The faces of `e` in `b`, in its fins' order.
pub fn faces_of(b: &Brep, e: EdgeId) -> Vec<FaceId> {
    b.edge(e).unwrap().fins().map(|f| f.face).collect()
}

/// A round of radius `r` on `edges` as one request, circle sections, turns mitred first, under
/// `proofs`: SolidCraft's call with "Certify geometry" off is `Proofs::Defer`.
pub fn round_with(
    body: &Brep,
    edges: &[EdgeId],
    r: f64,
    proofs: Proofs,
    turn: TurnChoice,
) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    with_proofs(proofs, |cx| blend_with(body, &[ask], &opts, cx)).map(|d| d.done.body)
}

/// SolidCraft's round: `Proofs::Defer`, turns mitred first.
pub fn round(body: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    round_with(body, edges, r, Proofs::Defer, TurnChoice::MitreFirst)
}

/// Whether the surface is a cylinder of radius `r`.
pub fn is_cylinder_of(s: &Surface, r: f64) -> bool {
    matches!(s, Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9)
}
