// Written for solidcorex. Apache-2.0.
//! Row PF7402: a wall lying on a plane along its rim, `(10 u, 4 v, 20 (1 + u / 2) v^3)`, in a turned
//! frame, over a floor that runs on past it on every side. The two touch along the rim, and to the
//! third order: some tolerances in from it the wall is still within rounding of the plane, and its
//! numbers do not tell on which side. The check reads the tangent curve as a touch and says that
//! it has not proved more.

#![allow(missing_docs, clippy::unwrap_used)]

use scx_brep::Brep;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Document, Entity};
use scx_check::{Findings, faces_cross};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::faces_cross_flat_net::{Leaf, Sewing, along};

/// A sheet over the unit square: its corners at `u, v` = 00, 10, 01, 11 with straight sides but the two
/// along `v`, whose control points are `sides`.
fn sheet(s: &mut Sewing<'_>, sides: &[Vec<[f64; 3]>; 2]) -> Leaf {
    let [left, right] = sides;
    let ends = sides
        .each_ref()
        .map(|q| [*q.first().unwrap(), *q.last().unwrap()]);
    let [[a, c], [b, d]] = ends.map(|e| e.map(|p| s.vertex(p)));
    let (ab, cd) = (s.line([a, b]), s.line([c, d]));
    let (ac, bd) = (s.bezier(left, [a, c]), s.bezier(right, [b, d]));
    let uses = vec![
        (ab, Sense::Forward, along([0.0, 0.0], [1.0, 0.0])),
        (bd, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
        (cd, Sense::Reversed, along([0.0, 1.0], [1.0, 0.0])),
        (ac, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
    ];
    ([1, left.len() - 1], sides.concat(), None, uses)
}

/// The floor and the wall, `lift` over the floor at its far side over `u = 0`.
fn lying(lift: f64, turned_round: bool) -> Brep {
    let m = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let mut s = Sewing::new(&m);
    let floor = [-1.0, 11.0].map(|x| vec![[x, -1.0, 0.0], [x, 5.0, 0.0]]);
    let floor = sheet(&mut s, &floor);
    let wall = [0.0, 1.0].map(|u| {
        let top = lift * (1.0 + 0.5 * u);
        [[0.0, 0.0], [4.0 / 3.0, 0.0], [8.0 / 3.0, 0.0], [4.0, top]]
            .map(|[y, z]| [10.0 * u, y, z])
            .to_vec()
    });
    let wall = sheet(&mut s, &wall);
    s.loose(vec![floor, wall], turned_round)
}

fn check(b: &Brep, proofs: Proofs) -> Findings {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    faces_cross(
        b,
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
    .unwrap()
}

#[test]
fn a_wall_on_a_plane_along_its_rim_leaves_both_faces_unchecked() {
    for turned_round in [false, true] {
        let body = lying(20.0, turned_round);
        let both: Vec<_> = body
            .faces()
            .map(|f| (Entity::Face(f.id()), Owed::BesideTangent))
            .collect();
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let f = check(&body, proofs);
            let mut told = f.unchecked.clone();
            told.retain(|(_, o)| *o == Owed::BesideTangent);
            assert_eq!(told, both, "{proofs:?} {turned_round}: {f:?}");
            assert!(!f.is_proved(), "{proofs:?} {turned_round}: {f:?}");
        }
    }
}
