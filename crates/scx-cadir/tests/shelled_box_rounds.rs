// Written for solidcorex. Apache-2.0.
//! A shelled box with its rounds (`data/shelled_box_rounds.json`: 60 x 40 x 30, walls
//! and floor 3, uprights R 6 out and R 3 in, the floor round R 1), its rounds deleted set by set.
//! Each heal is gated in pieces (each run's or spoke's growth with its deleted faces), so the
//! outer rounds beside a corner are not met by the one box over the whole ring.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_cadir::{Gaps, read};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn part(text: &str) -> Brep {
    let model = scx_cadir_model::json::read(text).unwrap();
    let r = with_cx(|cx| read(&model, Gaps::AsWritten, cx)).unwrap();
    let body = r.bodies.into_iter().next().unwrap().outcome.unwrap();
    let region = body.regions.into_iter().next().unwrap();
    region.outcome.unwrap().body
}

/// The volume and its stated error.
fn vol(b: &Brep) -> (f64, f64) {
    let e = volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (e.value, e.error)
}

/// Whether `a - b` is `want` within the two volumes' stated errors.
fn differs_by(a: (f64, f64), b: (f64, f64), want: f64) -> bool {
    (a.0 - b.0 - want).abs() <= a.1 + b.1
}

fn faces_where(b: &Brep, keep: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|f| keep(f.surface()))
        .map(|f| f.id())
        .collect()
}

/// Deletes `faces`: a clean solid, returned.
fn deleted(b: &Brep, faces: &[FaceId]) -> Brep {
    let done = with_cx(|cx| scx_local::delete_faces(b, faces, cx))
        .unwrap_or_else(|e| panic!("{faces:?}: {e} {e:?}"));
    let out = done.body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.is_clean(), "{report:?}");
    out
}

/// `1 - pi/4`: a unit round's section.
const A: f64 = 1.0 - core::f64::consts::FRAC_PI_4;
const PI: f64 = core::f64::consts::PI;

fn of_radius(s: &Surface, r: f64) -> bool {
    let near = |x: f64| (x - r).abs() < 1e-9;
    match s {
        Surface::Cylinder(c) => near(c.radius().mm()),
        Surface::Torus(t) => near(t.minor().mm()),
        _ => false,
    }
}

/// The floor round off, then the four inner uprights, then the four outer ones, each set's
/// closed-form volume gone or come back (the floor round's section `A` runs 152 straight and
/// round four R 3 corners about their axes at `3 - k`, `k` its centroid's distance from the
/// corner); then the same rounds made again give each body back.
#[test]
fn floor_inner_then_outer_rounds_off() {
    let b = part(include_str!("data/shelled_box_rounds.json"));
    let v0 = vol(&b);
    let floor = faces_where(&b, |s| of_radius(s, 1.0));
    assert_eq!(floor.len(), 8);
    let one = deleted(&b, &floor);
    let k = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let floor_v = 152.0 * A + 2.0 * PI * A * (3.0 - k);
    let v1 = vol(&one);
    assert!(
        differs_by(v0, v1, floor_v),
        "floor round {v0:?} {v1:?} vs {floor_v}"
    );
    let inner = faces_where(&one, |s| of_radius(s, 3.0));
    assert_eq!(inner.len(), 4);
    let two = deleted(&one, &inner);
    let v2 = vol(&two);
    assert!(differs_by(v1, v2, 972.0 * A), "inner rounds {v1:?} {v2:?}");
    assert_eq!(two.faces().count(), 15);
    let outer = faces_where(&two, |s| of_radius(s, 6.0));
    assert_eq!(outer.len(), 4);
    let three = deleted(&two, &outer);
    let v3 = vol(&three);
    assert!(differs_by(v3, v2, 4320.0 * A), "outer rounds {v3:?} {v2:?}");
    assert_eq!(three.faces().count(), 11);
    // The same rounds back, in the order they were made: each set's body again, by volume.
    let up = |q: [f64; 2]| move |m: Point3| (m.x - q[0]).abs() < 1e-9 && (m.y - q[1]).abs() < 1e-9;
    let corners = |a: f64, b: f64, c: f64, d: f64| [[a, c], [b, c], [b, d], [a, d]];
    let again = rounded(&three, 6.0, |m| {
        corners(0.0, 60.0, 0.0, 40.0).iter().any(|&q| up(q)(m))
    });
    assert!(differs_by(vol(&again), v2, 0.0), "outer back");
    let again = rounded(&again, 3.0, |m| {
        corners(3.0, 57.0, 3.0, 37.0).iter().any(|&q| up(q)(m))
    });
    assert!(differs_by(vol(&again), v1, 0.0), "inner back");
    let again = rounded(&again, 1.0, |m| (m.z - 3.0).abs() < 1e-9);
    assert!(differs_by(vol(&again), v0, 0.0), "floor back");
}

/// `b` with every edge whose curve's middle `pick` takes rounded at `r`: a clean solid.
fn rounded(b: &Brep, r: f64, pick: impl Fn(Point3) -> bool) -> Brep {
    let edges: Vec<_> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => pick(curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect();
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let done = with_cx(|cx| blend_with(b, &asks, &BlendOptions::default(), cx))
        .unwrap_or_else(|e| panic!("r {r}: {e}"));
    let out = done.done.body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.is_clean(), "{report:?}");
    out
}
