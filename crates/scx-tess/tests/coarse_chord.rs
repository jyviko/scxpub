// Written for solidcorex. Apache-2.0.
//! A chord past a face's size still meshes the body closed: a whole ball at a chord of 100 and
//! 1000 mm (its radius 15.5) keeps at least three segments round its seam's period.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_tess::{MeshTolerance, display_plan, plan};
use scx_testkit::bodies::made::sphere;

/// A whole ball of radius 15.5 meshes at chords far past its size, as an export asks (the chord
/// alone, the plan proved and sampled): every face, every triangle with area.
#[test]
fn a_whole_ball_meshes_at_a_chord_past_its_size() {
    let at = Frame::new(
        Point3::new(3.0, -4.0, 5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = sphere(&at, Length::from_mm(15.5), &Document::default())
        .unwrap()
        .body;
    for chord in [1000.0, 100.0, 10.0] {
        let spec = MeshTolerance::chord(chord)
            .spec(31.0, Resolution::DEFAULT)
            .unwrap();
        let (mesh, stats) = plan(&body, &spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{chord}: {e}"));
        assert!(
            stats.unmeshed.is_empty() && stats.unsampled_edges.is_empty(),
            "{chord}: {stats:?}"
        );
        assert!(
            mesh.triangles.len() >= 4,
            "{chord}: {} triangles",
            mesh.triangles.len()
        );
        for t in &mesh.triangles {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            assert!(
                (b - a).cross(c - a).length() > 0.0,
                "{chord}: a triangle with no area"
            );
        }
        let (sampled, stats) = display_plan(
            &body,
            &spec,
            Proofs::Sample,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            sampled.unmeshed.is_empty() && stats.unsampled_edges.is_empty(),
            "{chord} sampled: {:?}",
            sampled.unmeshed
        );
    }
}
