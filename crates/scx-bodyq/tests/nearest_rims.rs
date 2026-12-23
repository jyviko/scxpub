// Written for solidcorex. Apache-2.0.
//! The sampled least distance's walk along a rim (row PF7091): its witness on an edge is a point
//! of the edge, not of the surface the edge's face lies on.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{NearSeed, Seeds, faces_nearest};
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::vector3d::Point3;
use scx_surface::Aim;

use crate::along_common::net_that_turns_back_beside_a_flat;

/// Two flat sheets a quarter apart, the first on a net whose unused end turns back onto the
/// second: they are a quarter apart, from any seed and in both orders, and the witness points are
/// points of the two sheets. A foot on the unused strand read as a point of the rim made them touch.
#[test]
fn a_rim_point_is_the_edges_own_where_its_surface_turns_back() {
    let (turned, flat) = net_that_turns_back_beside_a_flat();
    let face = |b: &Brep| -> FaceId { b.faces().next().unwrap().id() };
    let run = |a: (&Brep, Point3), b: (&Brep, Point3)| {
        let (fa, fb) = (face(a.0), face(b.0));
        let seeds = [NearSeed {
            a: (fa, a.1),
            b: (fb, b.1),
        }];
        let seeds = Seeds {
            pairs: &seeds,
            chord: [0.1, 0.1],
        };
        let found = faces_nearest(
            a.0,
            &[fa],
            b.0,
            &[fb],
            &seeds,
            Aim::Width(1e-7),
            Proofs::Sample,
            &mut Budget::new(1 << 20),
            &Stop::new(),
        );
        found.unwrap().settle_with(|_| {})
    };
    for x in [1.0, 0.0, 1.5] {
        let on_turned = (&turned, Point3::new(x, 0.0, 0.0));
        let on_flat = (&flat, Point3::new(1.0, -0.25, 0.0));
        let there = run(on_turned, on_flat);
        let back = run(on_flat, on_turned);
        let (w, v) = (there.witness.unwrap(), back.witness.unwrap());
        for (gap, p, q) in [(there, w.a.point, w.b.point), (back, v.b.point, v.a.point)] {
            assert!((gap.gap.upper() - 0.25).abs() < 1e-12, "{x}: {gap:?}");
            assert!((p.distance(q) - 0.25).abs() < 1e-12, "{x}: {gap:?}");
            assert!(
                p.y.abs() < 1e-14 && (0.0..=8.0).contains(&p.x),
                "{x}: {p:?}"
            );
            assert!((0.0..=1.0).contains(&p.z), "{x}: {p:?}");
            assert!((q.y + 0.25).abs() < 1e-14, "{x}: {q:?}");
            assert!((0.5..=1.5).contains(&q.x) && q.z.abs() <= 0.5, "{x}: {q:?}");
        }
    }
}
