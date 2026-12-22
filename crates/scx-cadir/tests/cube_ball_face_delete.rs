// Written for solidcorex. Apache-2.0.
//! A face deleted from a recorded body (`data/cube_ball_intersect.json`): the cube of 40 less
//! what lies past a ball of 25 about its middle, its sphere face deleted.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_cadir::{Gaps, read};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_surface::Surface;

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

/// The sphere face off the cube's corners and edges: the six flats close the cube again.
#[test]
fn ball_face_off_the_cube() {
    let b = part(include_str!("data/cube_ball_intersect.json"));
    let ball = faces_where(&b, |s| matches!(s, Surface::Sphere(_)));
    assert_eq!(ball.len(), 1);
    let out = deleted(&b, &ball);
    assert_eq!(out.faces().count(), 6);
    let v = vol(&out);
    assert!((v - 64_000.0).abs() <= 1e-9 * 64_000.0, "{v}");
}
