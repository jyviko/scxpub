// Written for solidcorex. Apache-2.0.
//! `convex_along` (research 74 §87) against the closed forms of made bodies: an L prism's
//! reflex edge is concave and every other edge convex; a stadium's walls meet tangent along
//! their lines and its rims are convex circles; a cylinder's rims are convex, its seam
//! tangent; a sheet has no material. Every answer agrees with `convex_at` at both ends where
//! the faces are not tangent there, and a straight edge between planes costs one piece. The
//! crease tangent at its ends (the rounded L's) is in scx-offset's `offset_round`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;
use crate::common::{nurbs_twin, polyhedron};

use std::f64::consts::{FRAC_PI_2, PI};

use along_common::{between, doc, extrude_polygon, nurbs_crease, seams, stadium};
use scx_bodyq::{
    BodyqError, BodyqRefusal, ConvexAlong, Convexity, Descent, convex_along, convex_at, convex_mid,
    descent_along,
};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

/// The offset's smooth angle.
const SMOOTH: f64 = 1e-4;

/// The verdict and the pieces it took.
fn along(body: &Brep, e: EdgeId) -> (ConvexAlong, u64) {
    let mut budget = Budget::unlimited();
    let c = convex_along(body, e, SMOOTH, &mut budget, &Stop::new()).unwrap();
    (c, budget.used())
}

/// `convex_at` at each end agrees with `c`, where the end reads a side.
fn agrees_at_ends(body: &Brep, e: EdgeId, c: ConvexAlong) {
    for v in body.edge(e).unwrap().ends() {
        let at = convex_at(body, e, v, SMOOTH).unwrap();
        let want = match c {
            ConvexAlong::Convex => Convexity::Convex,
            ConvexAlong::Concave => Convexity::Concave,
            ConvexAlong::Tangent => Convexity::Tangent,
            other => panic!("{other:?}"),
        };
        assert_eq!(at, want, "edge {e:?} at {v:?}");
    }
}

#[test]
fn an_l_prism_is_concave_at_its_reflex_edge_and_convex_elsewhere() {
    let (body, f) = extrude_polygon(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [4.0, 4.0],
            [4.0, 10.0],
            [0.0, 10.0],
        ],
        5.0,
    );
    let reflex = between(&body, f.walls[0][2], f.walls[0][3])[0];
    let mut counts = (0, 0);
    for e in body.edges() {
        let (c, used) = along(&body, e.id());
        // planes meet on a line: the normals are constants, one piece decides
        assert_eq!(used, 1, "{:?}", e.id());
        agrees_at_ends(&body, e.id(), c);
        match c {
            ConvexAlong::Concave => {
                assert_eq!(e.id(), reflex);
                counts.1 += 1;
            }
            ConvexAlong::Convex => counts.0 += 1,
            other => panic!("{other:?}"),
        }
    }
    assert_eq!(counts, (17, 1));
}

#[test]
fn a_stadium_meets_tangent_along_its_walls_and_convex_round_its_rims() {
    let (body, f) = stadium();
    let walls = &f.walls[0];
    for k in 0..4 {
        for e in between(&body, walls[k], walls[(k + 1) % 4]) {
            let (c, _) = along(&body, e);
            assert_eq!(c, ConvexAlong::Tangent, "walls {k}");
            agrees_at_ends(&body, e, c);
        }
    }
    for cap in [f.start, f.end] {
        for &w in walls {
            for e in between(&body, cap, w) {
                let (c, used) = along(&body, e);
                assert_eq!(c, ConvexAlong::Convex);
                assert!(used <= 8, "{used}");
                agrees_at_ends(&body, e, c);
            }
        }
    }
}

#[test]
fn a_cylinder_is_convex_round_its_rims_and_tangent_at_its_seam() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(5.0),
        &doc(),
    )
    .unwrap();
    let seam = seams(&m.body);
    for e in m.body.edges() {
        let (c, _) = along(&m.body, e.id());
        let want = if seam.contains(&e.id()) {
            ConvexAlong::Tangent
        } else {
            ConvexAlong::Convex
        };
        assert_eq!(c, want, "{:?}", e.id());
    }
}

#[test]
fn a_sheet_has_no_material_and_a_bad_angle_is_refused() {
    let (sheet, crease) = nurbs_crease();
    let mut budget = Budget::unlimited();
    assert!(matches!(
        convex_along(&sheet, crease, SMOOTH, &mut budget, &Stop::new()).unwrap(),
        ConvexAlong::NoMaterial { .. }
    ));
    let (body, _) = stadium();
    let e = body.edges().next().unwrap().id();
    for bad in [0.0, -1.0, FRAC_PI_2, PI, f64::NAN] {
        assert_eq!(
            convex_along(&body, e, bad, &mut budget, &Stop::new()),
            Err(BodyqError::Refused(BodyqRefusal::Tolerance))
        );
    }
}

/// Each edge of `body`'s NURBS twin (every face written as its NURBS image in the same uv,
/// read through its use's pcurve) reads as the analytic body's edge does, along the whole
/// edge and at its ends; returns the most pieces one twin edge took.
fn twin_agrees(body: &Brep) -> u64 {
    let twin = nurbs_twin(body);
    let mut most = 0;
    for e in body.edges() {
        let (want, _) = along(body, e.id());
        let (got, used) = along(&twin, e.id());
        assert_eq!(got, want, "edge {:?}", e.id());
        // at each end and at the middle too (a closed rim's ends read `NoEnd` on both)
        for v in e.ends() {
            assert_eq!(
                convex_at(&twin, e.id(), v, SMOOTH).unwrap(),
                convex_at(body, e.id(), v, SMOOTH).unwrap(),
                "edge {:?} at {v:?}",
                e.id()
            );
        }
        assert_eq!(
            convex_mid(&twin, e.id(), SMOOTH).unwrap(),
            convex_mid(body, e.id(), SMOOTH).unwrap(),
            "edge {:?} mid",
            e.id()
        );
        most = most.max(used);
    }
    most
}

/// The pin's `query::edge_turn::convex_at` reads a face's normal through its use
/// (`face_use_normal`), so a NURBS face has a side as an analytic one does. An L prism's
/// walls and caps written as flat NURBS patches: concave at the reflex edge, convex at the
/// other seventeen.
#[test]
fn an_l_prism_s_nurbs_twin_is_concave_at_its_reflex_edge_and_convex_elsewhere() {
    let (body, _) = extrude_polygon(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [4.0, 4.0],
            [4.0, 10.0],
            [0.0, 10.0],
        ],
        5.0,
    );
    let most = twin_agrees(&body);
    assert!(most <= 4, "{most}");
}

/// A stadium's NURBS twin: tangent where its plane walls run into its half-cylinder walls
/// (decided by the angle along the whole line), convex round the rims, where a flat NURBS cap
/// meets a NURBS half cylinder on an arc (the 011 window's rim shape: a plane next to a NURBS
/// extrusion along the plane's normal).
#[test]
fn a_stadium_s_nurbs_twin_meets_tangent_along_its_walls_and_convex_round_its_rims() {
    let (body, _) = stadium();
    let most = twin_agrees(&body);
    assert!(most <= 64, "{most}");
}

/// A cylinder's NURBS twin: convex round both rims, tangent at the seam (one NURBS surface
/// on both sides, read through each use).
#[test]
fn a_cylinder_s_nurbs_twin_is_convex_round_its_rims_and_tangent_at_its_seam() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(5.0),
        &doc(),
    )
    .unwrap();
    let most = twin_agrees(&m.body);
    assert!(most <= 64, "{most}");
}

/// How a face goes from an edge, against `up`, over the part of the edge in `within`.
fn descent(
    body: &Brep,
    edge: EdgeId,
    face: FaceId,
    up: Vec3,
    within: Option<&Extent3d>,
) -> Descent {
    let mut budget = Budget::unlimited();
    let tilt = (up, SMOOTH);
    descent_along(body, edge, face, tilt, within, &mut budget, &Stop::new()).unwrap()
}

/// Two planes over a triangle and a quadrangle that meet in a sloping line: z = -x on one side of
/// x = 1 + y, z = x - 2 - 2 y on the other. Each goes up from the line, though the second lies wholly
/// under the line's upper end; seen from below each goes down. The same with every face a net.
#[test]
fn a_face_that_rises_from_a_sloping_edge_is_not_taken_to_go_down() {
    let top = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, -1.0],
        [5.0, 3.5, -4.0],
        [3.0, 2.0, -3.0],
        [0.0, 2.0, 0.0],
    ];
    let at = |c: [f64; 3]| Point3::new(c[0], c[1], c[2]);
    let mut points = top.to_vec();
    points.extend(top.map(|c| [c[0], c[1], -10.0]));
    let corners: Vec<Point3> = points.iter().map(|&c| at(c)).collect();
    let mut rings: Vec<Vec<usize>> = vec![vec![0, 1, 3, 4], vec![1, 2, 3], vec![9, 8, 7, 6, 5]];
    rings.extend((0..5).map(|i| vec![i, i + 5, (i + 1) % 5 + 5, (i + 1) % 5]));
    let rings: Vec<&[usize]> = rings.iter().map(Vec::as_slice).collect();
    let made = polyhedron(&points, &rings);
    for body in [made.clone(), nurbs_twin(&made)] {
        // the line's edge, and the top's first, from (0, 0) to (0, 2)
        let edge = |a: Point3, b: Point3| {
            body.edges()
                .find(|e| {
                    let [s, t] = [e.start().point(), e.end().point()];
                    let same = |p: Point3, q: Point3| (p - q).length() < 1e-9;
                    (same(s, a) && same(t, b)) || (same(s, b) && same(t, a))
                })
                .unwrap()
        };
        let line = edge(corners[1], corners[3]);
        assert_eq!(line.fins().count(), 2);
        for fin in line.fins() {
            assert_eq!(
                descent(&body, line.id(), fin.face, Vec3::Z, None),
                Descent::Up
            );
            let down = descent(&body, line.id(), fin.face, -Vec3::Z, None);
            assert_eq!(down, Descent::Down);
        }
        let first = edge(corners[0], corners[4]);
        for fin in first.fins() {
            // the slope, and the block's end, which goes straight down
            assert_eq!(
                descent(&body, first.id(), fin.face, Vec3::Z, None),
                Descent::Down
            );
            // and against the slope's own way along the edge it is level
            let along = descent(&body, first.id(), fin.face, Vec3::Y, None);
            assert_eq!(along, Descent::Level);
        }
        let far = Extent3d::from_corners(at([8.0, 0.0, -1.0]), at([9.0, 1.0, 0.0])).unwrap();
        let clear = descent(
            &body,
            line.id(),
            line.fins().next().unwrap().face,
            Vec3::Z,
            Some(&far),
        );
        assert_eq!(clear, Descent::Clear);
    }
}

/// A cylinder's end from its rim, against a direction across it: down on one half of the rim and up on
/// the other, and one of the two alone over a box round that half.
#[test]
fn a_descent_that_changes_along_an_edge_is_mixed_and_is_read_over_the_part_asked() {
    let made = cylinder(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(10.0),
        &doc(),
    )
    .unwrap();
    let (body, end) = (made.body, made.faces.top);
    let rim = body.face(end).unwrap().uses().next().unwrap().edge().id();
    let over = |x0: f64, x1: f64| {
        let within =
            Extent3d::from_corners(Point3::new(x0, -1.0, 9.0), Point3::new(x1, 1.0, 11.0)).unwrap();
        descent(&body, rim, end, Vec3::X, Some(&within))
    };
    let whole = descent(&body, rim, end, Vec3::X, None);
    assert!(matches!(whole, Descent::Mixed { .. }), "{whole:?}");
    // from the rim at x = 5 into the end is towards -x
    assert_eq!(over(4.0, 6.0), Descent::Down);
    assert_eq!(over(-6.0, -4.0), Descent::Up);
}
