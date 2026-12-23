// Written for solidcorex. Apache-2.0.
//! What SolidCraft's fill tests (`crates/kernel-solidcore/src/fill.rs`) ask of the patch itself
//! rather than of the closed body: its `own_edges`, `edges_off_surface` and `mesh_is_clean`.

use scx_bodyq::face_surface;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Use};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Vec3;
use scx_surfacing::fill::Patch;
use scx_tess::{TessSpec, tessellate_faces};

/// The patch `p` of `open`'s hole, and the solid it closes:
///
/// - the solid passes the Full check with nothing found and nothing left undecided;
/// - every edge of the patch but those inside it is one of the hole's, by its id and with the
///   curve, interval and ends it has in `open`, and every edge of the hole is on the patch
///   (SolidCraft compares curves and intervals, as its edges have no ids across bodies);
/// - at 201 places along each such edge the patch's face is no farther than SolidCraft's
///   `face_tolerance`, a millionth of the body's size and at least 1e-5 mm;
/// - the patch's own mesh, at a chord of 0.01 mm, has a finite normal of length over a half at
///   every corner, and no triangle turned against the patch's whole area vector.
pub fn patch_is_sound(open: &Brep, p: &Patch, what: &str) {
    let body = p.body.solid().unwrap().body.body();
    let doc = Document::default();
    let found = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid, "{what}: {found:?}");
    assert!(found.is_clean(), "{what}: {found:?}");

    let size = open.bounding_box().unwrap().size().length();
    let within = (1e-6 * size).max(1e-5);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let inside: Vec<EdgeId> = p.hole.inner.iter().map(|j| j.edge).collect();
    let mut rim = Vec::new();
    for &f in &p.hole.faces {
        let face = body.face(f).unwrap();
        let surface = face_surface(body, f).unwrap();
        for used in face.uses().map(Use::edge) {
            if inside.contains(&used.id()) {
                continue;
            }
            rim.push(used.id());
            let own = open
                .edge(used.id())
                .unwrap_or_else(|| panic!("{what}: {:?} is not the body's", used.id()));
            assert_eq!(used.shape(), own.shape(), "{what}: {:?}", used.id());
            assert_eq!(used.ends(), own.ends(), "{what}: {:?}", used.id());
            let EdgeShape::Curve { curve, interval } = used.shape() else {
                panic!("{what}: a collapsed edge")
            };
            for k in 0..=200 {
                let t = f64::from(k) / 200.0;
                let q = curve.point(interval.min() + t * (interval.max() - interval.min()));
                let off = surface
                    .closest_point(q, None, &mut budget, &stop)
                    .unwrap()
                    .distance
                    .mm();
                assert!(
                    off <= within,
                    "{what}: {:?} is {off} off the patch at {q:?}, allowed {within}",
                    used.id()
                );
            }
        }
    }
    rim.sort_unstable();
    let mut hole = p.hole.edges.clone();
    hole.sort_unstable();
    assert_eq!(rim, hole, "{what}: the patch's rim is the hole's edges");

    let spec = TessSpec::new(Length::from_mm(0.01), Resolution::DEFAULT).unwrap();
    let mesh = tessellate_faces(body, &spec, &p.hole.faces, &mut budget, &stop).unwrap();
    assert!(!mesh.triangles.is_empty(), "{what}: no mesh");
    let long = |n: &Vec3| n.is_finite() && n.length() > 0.5;
    assert!(
        mesh.normals.iter().flatten().all(long),
        "{what}: a mesh normal is not finite"
    );
    let turned: Vec<Vec3> = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            (b - a).cross(c - a)
        })
        .collect();
    let whole = turned.iter().fold(Vec3::ZERO, |sum, &v| sum + v);
    assert!(
        turned
            .iter()
            .all(|v| v.length() <= 1e-12 || v.dot(whole) > 0.0),
        "{what}: a folded triangle"
    );
}
