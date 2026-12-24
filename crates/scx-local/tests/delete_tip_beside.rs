// Written for solidcorex. Apache-2.0.
//! `delete_faces` of a truncated spike's top beside a part that is clear of the tip its walls
//! close to (row `PF8309`): whether it closes turns on the tip itself, not on a box round it,
//! so not on how the spike stands either. Every volume is the parts' own, in closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::cast_precision_loss)]

use crate::common;

use common::{class, with_cx};
use core::f64::consts::{PI, TAU};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Scratch;
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{LocalError, delete_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Point3;

fn polyhedron(points: &[Point3], faces: &[Vec<usize>]) -> Brep {
    with_cx(|cx| scx_make::polyhedron(points, faces, cx))
        .unwrap()
        .body
}

/// The ring `low` at height `z[0]` and `high` at `z[1]`, joined by flat walls.
fn drum(low: &[[f64; 2]], high: &[[f64; 2]], z: [f64; 2]) -> Brep {
    let n = low.len();
    let at = |ring: &[[f64; 2]], z: f64| -> Vec<Point3> {
        ring.iter().map(|&[x, y]| Point3::new(x, y, z)).collect()
    };
    let points = [at(low, z[0]), at(high, z[1])].concat();
    let mut faces = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    faces.extend((0..n).map(|k| vec![k, (k + 1) % n, (k + 1) % n + n, k + n]));
    polyhedron(&points, &faces)
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let ring = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ];
    drum(&ring, &ring, [lo[2], hi[2]])
}

/// The spike of `n` walls on a plate, 5 from the axis at the foot and meeting 10 up, cut off
/// at 6, its first corner `turn` round from x; and beside it a post with the arm `lo` to `hi`.
/// The body, the spike's top and the volume with the spike whole.
fn beside(n: usize, turn: f64, lo: [f64; 3], hi: [f64; 3]) -> (Brep, FaceId, f64) {
    let ring = |part: f64| -> Vec<[f64; 2]> {
        let r = 5.0 * part / fmath::cos(PI / n as f64);
        (0..n)
            .map(|k| {
                let (s, c) = fmath::sin_cos(turn + TAU * k as f64 / n as f64);
                [r * c, r * s]
            })
            .collect()
    };
    let union = |a: &Brep, b: &Brep| {
        with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
            .unwrap()
            .body
    };
    let spike = drum(&ring(1.0), &ring(0.4), [0.0, 6.0]);
    let b = union(&cuboid([-30.0, -20.0, -12.0], [30.0, 20.0, 0.0]), &spike);
    let b = union(&b, &cuboid([12.0, -5.0, 0.0], [22.0, 5.0, 20.0]));
    let b = union(&b, &cuboid(lo, hi));
    let top = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z - 6.0).abs() < 1e-9))
        .unwrap()
        .id();
    let whole = n as f64 * fmath::tan(PI / n as f64) * 250.0 / 3.0;
    let arm: f64 = lo.iter().zip(hi).map(|(l, h)| h - l).product();
    (b, top, whole + 28_800.0 + 2_000.0 + arm)
}

fn closes(what: &str, (b, top, want): (Brep, FaceId, f64)) {
    let done = match with_cx(|cx| delete_faces(&b, &[top], cx)) {
        Ok(d) => d.body,
        Err(e) => panic!("{what}: {e:?}"),
    };
    let got = volume(
        &done,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} != {want}");
    assert_eq!(class(&done), Class::Solid, "{what}");
    assert_eq!(done.faces().len() + 1, b.faces().len(), "{what}");
}

/// An arm over the point, its side 5 from the axis. The top reaches 4 from the axis, but the
/// box round the tip, held square to a wall, has corners 5.3 out.
#[test]
fn a_top_under_an_arm_clear_of_the_point_closes_to_it() {
    for n in [3, 4, 5] {
        for degrees in [0.0_f64, 10.0, 30.0, 45.0, 75.0] {
            for under in [10.001, 11.0, 15.0] {
                let arm = ([-5.0, -5.0, under], [12.0, 5.0, under + 4.0]);
                closes(
                    &format!("{n} {degrees} {under}"),
                    beside(n, degrees.to_radians(), arm.0, arm.1),
                );
            }
        }
    }
}

/// An arm beside the tip, from under the point to over it: 0.01 off the top's corner it is
/// clear, and where it stands in the tip, though not in the top, nothing closes.
#[test]
fn an_arm_beside_the_tip_stops_it_only_where_it_stands_in_it() {
    // the top's corner farthest along y
    let corner = 4.0 * fmath::sin(PI / 3.0);
    let arm = |from: f64, under: f64| ([-5.0, from, under], [12.0, from + 5.0, 12.0]);
    let (lo, hi) = arm(corner + 0.01, 7.0);
    closes("beside", beside(3, 0.0, lo, hi));
    for (from, under) in [(2.0, 7.0), (0.0, 9.0), (-5.0, 8.0), (-5.0, 9.99)] {
        let (lo, hi) = arm(from, under);
        let (b, top, _) = beside(3, 0.0, lo, hi);
        let refused = with_cx(|cx| delete_faces(&b, &[top], cx)).err();
        assert!(
            matches!(
                refused,
                Some(LocalError::Refused(_) | LocalError::Unsupported(_))
            ),
            "{from} {under}: {refused:?}"
        );
    }
}
