// Written for solidcorex. Apache-2.0.
//! PF7887, the pin's #36984: a hole a hair inside a round edge leaves a ring on the face there,
//! 2e-5 to 1e-4 wide at a radius of 12200. A point inside the ring is found on its curves, not
//! on chords of them (4096 chords of that circle stand up to 3.6e-3 inside it), and the full
//! check parts the two rims by their radii. Volumes in closed form.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cone, cylinder};

/// A frustum 24000 high, 20000 at its foot and 12200 at its top, less a rod through it whose end
/// lies in its top, `ring` smaller than the top.
#[test]
fn a_hole_a_hair_inside_a_faces_round_edge_leaves_its_ring() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let (high, foot, top) = (24_000.0, 20_000.0, 12_200.0);
    for o in [[0.0; 3], [100_000.0, -200_000.0, 50_000.0]] {
        let at = |z: f64| Frame::new(Point3::new(o[0], o[1], o[2] + z), Vec3::Z, Vec3::X).unwrap();
        let body = cone(&at(0.0), [mm(foot), mm(top)], mm(high), &doc)
            .unwrap()
            .body;
        for ring in [2e-5, 3e-5, 1e-4] {
            let r = top - ring;
            let rod = cylinder(&at(-1000.0), mm(r), mm(high + 1000.0), &doc)
                .unwrap()
                .body;
            let want = PI * high * ((foot * foot + foot * top + top * top) / 3.0 - r * r);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("ring {ring:e} at {o:?}, {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = boolean(&body, &rod, BooleanOp::Subtract, &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .body;
                let v = volume(
                    &got,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap()
                .value;
                assert!((v - want).abs() <= 1e-10 * want, "{what}: {v}, want {want}");
                assert_eq!(got.faces().count(), 4, "{what}");
                let report = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
                assert!(
                    report.is_clean() && report.class == Class::Solid,
                    "{what}: {report:?}"
                );
            }
        }
    }
}
