// Written for solidcorex. Apache-2.0.
//! A tongue whose top edge meets a spline wall's planar-to-spline seam within tolerance (pin PR
//! #30066: a straight-to-arc NURBS wall whose vertical seam at `(10, -5)` meets the tongue's
//! face edge along `y = -5 + dy`; two vertex images fell inside the seam's proto vertex's
//! absorbed ball and the join failed in `make_faceuse`).
//!
//! Pin tests:
//! - `solidcore-ops/tests/boolean.rs::nurbs_arc_seam_self_loop_inside_absorbed_ball_booleans_validly`:
//!   the wall is the profile line `(-5, -5)` to `(10, -5)`, the rational quadratic arc
//!   `(10, -5)`, `(10 + r, -5)` weight `1 / sqrt 2`, `(10 + r, -5 + r)` with `r = 4.75`, then the lines
//!   to `(10 + r, 5)`, `(-5, 5)`, `(-5, -5)`, extruded 6 along z; the tongue the trapezoid
//!   `(6, 0.5)`, `(12.4, 0.5)`, `(10, 2.4)`, `(6, 2.4)` in the plane `y = -5 + dy`, extruded 3 along +y.
//!   For `dy` in {-1.5e-9, -5e-10, 0, 5e-10, 1.5e-9, 5e-9} the pin builds the union in both
//!   orders, the subtraction in both orders and the intersection: each Full-clean (`CheckLevel::All`)
//!   and one solid, `V(A+B) = V(B+A)`, `V(A+B) + V(A*B) = V(A) + V(B)`, `V(A-B) = V(A) - V(A*B)`,
//!   `V(B-A) = V(B) - V(A*B)`, each to `1e-7 * max(1, |V|)`.
//! - `crates/engine/tests/unit/boolean_regression_tests.rs::spline_arc_seam_join_tongue_builds_one_solid`
//!   (the replay `spline_arc_seam_join_tongue.json`): the wall's arc is the cubic through
//!   `(10, -5)`, `(12.62335256, -5)`, `(14.75, -2.87335256)`, `(14.75, -0.25)` and the
//!   tongue's plane is `y = -4.9999999995`; the tongue's volume is the trapezoid prism
//!   `(6.4 + 4.0) / 2 * 1.9 * 3 = 29.64` to 1e-4; the join is one solid, valid, one shell,
//!   its volume above the wall's and under wall + tongue, and `V(join) + V(intersect) = V(wall) + V(tongue)` to 1e-4.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::BooleanOp;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{Span, extrude};
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use crate::probe3_b2_support::{frame, full_clean, mm, run, volume};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn lines(points: &[Point2]) -> Vec<Segment> {
    (0..points.len())
        .map(|i| Segment::line(points[i], points[(i + 1) % points.len()]))
        .collect()
}

/// `segs` extruded from `0` to `to` along the frame's z axis.
fn extruded(segs: Vec<Segment>, origin: [f64; 3], z: [f64; 3], to: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &frame(origin, z, [1.0, 0.0, 0.0]),
        Span::new(mm(0.0), mm(to)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The tongue in the plane `y = ys`: local `y` is the global `-z`, so the trapezoid is given at
/// negated heights, and the extrusion along the frame's `z`, the global `+y`, is 3.
fn tongue(ys: f64) -> Brep {
    let pts = [p(6.0, -0.5), p(12.4, -0.5), p(10.0, -2.4), p(6.0, -2.4)];
    extruded(lines(&pts), [0.0, ys, 0.0], [0.0, 1.0, 0.0], 3.0)
}

#[test]
fn probe3_nurbs_arc_seam_self_loop_inside_absorbed_ball_booleans_validly() {
    let r = 4.75_f64;
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let cy = -5.0 + r;
    let wall = || {
        let segs = vec![
            Segment::line(p(-5.0, -5.0), p(10.0, -5.0)),
            Segment::rational(p(10.0, -5.0), p(10.0 + r, -5.0), p(10.0 + r, cy), w).unwrap(),
            Segment::line(p(10.0 + r, cy), p(10.0 + r, 5.0)),
            Segment::line(p(10.0 + r, 5.0), p(-5.0, 5.0)),
            Segment::line(p(-5.0, 5.0), p(-5.0, -5.0)),
        ];
        extruded(segs, [0.0; 3], [0.0, 0.0, 1.0], 6.0)
    };
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-7 * b.abs().max(1.0);
    for dy in [-1.5e-9, -5e-10, 0.0, 5e-10, 1.5e-9, 5e-9] {
        let ys = -5.0 + dy;
        let (a, b) = (wall(), tongue(ys));
        let (va, vb) = (volume(&a), volume(&b));
        let valid = |label: &str, x: &Brep, y: &Brep, op| -> f64 {
            let tag = format!("dy={dy:e} {label}");
            let res = run(x, y, op, &tag);
            full_clean(&res, &tag);
            assert_eq!(res.lumps().count(), 1, "{tag}");
            volume(&res)
        };
        let vu_ab = valid("Union(A,B)", &a, &b, BooleanOp::Union);
        let vu_ba = valid("Union(B,A)", &b, &a, BooleanOp::Union);
        let vs_ab = valid("Subtract(A,B)", &a, &b, BooleanOp::Subtract);
        let vs_ba = valid("Subtract(B,A)", &b, &a, BooleanOp::Subtract);
        let vi = valid("Intersect(A,B)", &a, &b, BooleanOp::Intersect);
        assert!(near(vu_ab, vu_ba), "dy={dy:e}: {vu_ab} vs {vu_ba}");
        assert!(near(vu_ab + vi, va + vb), "dy={dy:e}: union conservation");
        assert!(near(vs_ab, va - vi), "dy={dy:e}: sub A-B conservation");
        assert!(near(vs_ba, vb - vi), "dy={dy:e}: sub B-A conservation");
    }
}

#[test]
fn probe3_a_spline_arc_wall_joins_a_bevelled_tongue_across_its_seam_as_one_solid() {
    let wall = {
        let segs = vec![
            Segment::line(p(-5.0, -5.0), p(10.0, -5.0)),
            Segment::cubic(
                p(10.0, -5.0),
                p(12.623_352_56, -5.0),
                p(14.75, -2.873_352_56),
                p(14.75, -0.25),
            ),
            Segment::line(p(14.75, -0.25), p(14.75, 5.0)),
            Segment::line(p(14.75, 5.0), p(-5.0, 5.0)),
            Segment::line(p(-5.0, 5.0), p(-5.0, -5.0)),
        ];
        extruded(segs, [0.0; 3], [0.0, 0.0, 1.0], 6.0)
    };
    let tongue = tongue(-4.999_999_999_5);
    let (v_wall, v_tongue) = (volume(&wall), volume(&tongue));
    // The trapezoidal prism: area (6.4 + 4.0) / 2 * 1.9 = 9.88, volume 29.64.
    assert!(
        (v_tongue - 29.64).abs() < 1e-4,
        "unexpected tongue={v_tongue}"
    );
    let joined = run(&wall, &tongue, BooleanOp::Union, "join");
    full_clean(&joined, "join");
    assert_eq!(joined.lumps().count(), 1, "one body, one shell");
    let v_joined = volume(&joined);
    let common = run(&wall, &tongue, BooleanOp::Intersect, "intersect");
    full_clean(&common, "intersect");
    let v_int = volume(&common);
    assert!(
        v_joined > v_wall && v_joined < v_wall + v_tongue,
        "join={v_joined} should exceed wall={v_wall} and be less than wall+tongue={}",
        v_wall + v_tongue
    );
    assert!(
        (v_joined + v_int - (v_wall + v_tongue)).abs() < 1e-4,
        "volume conservation failed: join={v_joined} intersect={v_int} wall={v_wall} tongue={v_tongue}"
    );
}
