// Written for solidcorex. Apache-2.0.
//! PF5079: a renderer's questions of its triangles, on shapes whose answer is plain. The tests of
//! SolidCraft's `cad_geom::{mesh_qualification, retained_triangle}`, and the input it gets wrong
//! (docs/12 `triangle-gap-ignores-a-corner-not-a-number`).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::disallowed_methods,
    clippy::indexing_slicing
)]

use scx_mesh::{
    CapTolerance, FlatCap, NoCap, NotABox, box_front, rectangle_clears_box, stable_winding,
    triangles_apart, view_stays_down,
};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::vector3d::{Axis, Point3, Vec3};

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The unit cube's corners: bit 0 of the number is x, 1 y, 2 z.
fn corners() -> Vec<Point3> {
    let at = |m: u8, bit: u8| f64::from((m >> bit) & 1);
    (0..8).map(|m| p3(at(m, 0), at(m, 1), at(m, 2))).collect()
}

const OUTWARD: [[u32; 3]; 12] = [
    [0, 4, 6],
    [0, 6, 2],
    [1, 3, 7],
    [1, 7, 5],
    [0, 1, 5],
    [0, 5, 4],
    [2, 6, 7],
    [2, 7, 3],
    [0, 2, 3],
    [0, 3, 1],
    [4, 5, 7],
    [4, 7, 6],
];

fn unit() -> Extent3d {
    Extent3d::from_corners(Point3::ORIGIN, p3(1.0, 1.0, 1.0)).unwrap()
}

#[test]
fn a_box_s_front_is_found_in_any_order_and_with_corners_repeated() {
    let of = |points: &[Point3], t: &[[u32; 3]], axis| box_front(points, t, &unit(), 2e-6, axis);
    for (axis, front) in [(Axis::X, [0, 1]), (Axis::Y, [4, 5]), (Axis::Z, [8, 9])] {
        assert_eq!(of(&corners(), &OUTWARD, axis), Ok(front));
    }
    let twice = [corners(), corners()].concat();
    let mut reversed = OUTWARD.map(|t| t.map(|v| v + 8));
    reversed.reverse();
    assert_eq!(of(&twice, &reversed, Axis::Y), Ok([6, 7]));
    // Corners off by less than the tolerance are corners still.
    let shaken: Vec<_> = corners()
        .iter()
        .map(|p| p3(p.x + 1e-6, p.y - 1e-6, p.z))
        .collect();
    assert_eq!(of(&shaken, &OUTWARD, Axis::Y), Ok([4, 5]));
}

#[test]
fn what_is_not_a_box_says_why() {
    let of = |points: &[Point3], t: &[[u32; 3]]| box_front(points, t, &unit(), 2e-6, Axis::X);
    let with = |i: usize, t: [u32; 3]| {
        let mut all = OUTWARD;
        all[i] = t;
        of(&corners(), &all)
    };
    let low_x = NotABox::Face {
        axis: Axis::X,
        upper: false,
    };
    assert_eq!(with(0, [0, 6, 4]), Err(NotABox::Inward(0)));
    assert_eq!(with(2, [1, 7, 3]), Err(NotABox::Inward(2)));
    assert_eq!(with(0, [0, 6, 2]), Err(low_x), "one half twice");
    assert_eq!(with(0, [4, 6, 2]), Err(low_x), "halves that share a side");
    assert_eq!(of(&corners(), &OUTWARD[1..]), Err(low_x), "one half");
    assert_eq!(with(3, [1, 7, 7]), Err(NotABox::Degenerate(3)));
    assert_eq!(with(3, [1, 7, 6]), Err(NotABox::NotOnAFace(3)));
    assert_eq!(with(3, [1, 7, 8]), Err(NotABox::Index(3)));
    for bad in [f64::NAN, f64::INFINITY, 0.5, 1.000_01] {
        let mut points = corners();
        points[5].x = bad;
        assert_eq!(of(&points, &OUTWARD), Err(NotABox::Point(5)), "{bad}");
    }
    for tolerance in [-1.0, f64::NAN, f64::INFINITY, 0.5] {
        let got = box_front(&corners(), &OUTWARD, &unit(), tolerance, Axis::X);
        assert_eq!(got, Err(NotABox::Bounds), "{tolerance}");
    }
}

/// The unit cube with a top of its own four corners, held to 0.49: a corner may lie so far from
/// its place that a triangle wound as the box's turns over.
#[test]
fn a_box_s_triangles_face_out_where_they_really_lie() {
    let front = |top: [(f64, f64); 4]| {
        let mut points = corners();
        points.extend(top.map(|(x, y)| p3(x, y, 1.0)));
        let mut triangles = OUTWARD;
        triangles[10] = [8, 9, 10];
        triangles[11] = [8, 10, 11];
        box_front(&points, &triangles, &unit(), 0.49, Axis::Z)
    };
    // Twice the first one's area is 0.02 * 0.51 - 0.49 * 0.51 = -0.2397.
    let turned = [(0.49, 0.0), (0.51, 0.49), (1.0, 0.51), (0.0, 1.0)];
    assert_eq!(front(turned), Err(NotABox::Inward(10)));
    // Three corners along y = 2/3 x have no area, and a little lower they have.
    let along = [(0.0, 0.0), (0.5625, 0.375), (0.9375, 0.625), (0.0, 1.0)];
    assert_eq!(front(along), Err(NotABox::Inward(10)));
    let mut under = along;
    under[1].1 = 0.37;
    assert_eq!(front(under), Ok([8, 9]));
    // On every face, a corner moved by less than half the box along a side turns nothing over.
    for (corner, axis) in (0..8).flat_map(|c| [Axis::X, Axis::Y, Axis::Z].map(|a| (c, a))) {
        let mut points = corners();
        let to = |x: f64| x + (0.5 - x) * 0.9;
        match axis {
            Axis::X => points[corner].x = to(points[corner].x),
            Axis::Y => points[corner].y = to(points[corner].y),
            Axis::Z => points[corner].z = to(points[corner].z),
        }
        let got = box_front(&points, &OUTWARD, &unit(), 0.49, Axis::Z);
        assert_eq!(got, Ok([8, 9]), "{corner} {axis:?}");
    }
}

#[test]
fn a_flat_cap_is_one_face_over_its_centre() {
    let points = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 1.0, 1.0],
    ];
    let at = |i: u32| points.get(i as usize).copied().ok_or(i);
    let cap = FlatCap {
        centre: [0.5, 0.5, 0.0],
        normal: [0.0, 0.0, 1.0],
        tolerance: CapTolerance {
            double_area: 1e-10,
            alignment: 0.999_99,
            distance: 2e-5,
            side: 1e-5,
        },
    };
    let square = [[0, 1, 2], [0, 2, 3]];
    assert_eq!(cap.face(&square, &[7, 7], at), Ok(7));
    assert_eq!(cap.face(&square, &[7, 8], at), Err(NoCap::TwoFaces([7, 8])));
    // Facing in, and to one side of the centre.
    assert_eq!(cap.face(&[[0, 2, 1]], &[7], at), Err(NoCap::CentreOutside));
    let aside = FlatCap {
        centre: [0.25, 0.75, 0.0],
        ..cap
    };
    assert_eq!(
        aside.face(&[[0, 1, 2]], &[7], at),
        Err(NoCap::CentreOutside)
    );
    let bent = [[0, 1, 2], [0, 2, 4]];
    assert_eq!(cap.face(&bent, &[7, 7], at), Err(NoCap::OffTheCap(1)));
    assert_eq!(cap.face(&bent, &[7, 8], at), Ok(7));
    assert_eq!(cap.face(&[[0, 1, 9]], &[7], at), Err(NoCap::Corner(9)));
    assert_eq!(cap.face(&square, &[7], at), Err(NoCap::Labels));
}

#[test]
fn triangles_are_apart_by_their_gap() {
    let a = [p3(0.0, 0.0, 0.0), p3(1.0, 0.0, 0.0), p3(0.0, 1.0, 0.0)];
    let up = |t: [Point3; 3], by: Vec3| t.map(|p| p + by);
    let b = up(a, Vec3::Z);
    assert!(triangles_apart(a, b, 0.9));
    assert!(!triangles_apart(a, b, 1.0));
    // Side against side across, tilted: only the axis square to both sides parts them.
    let tilt = Frame::new(p3(5.0, 6.0, 7.0), Vec3::new(0.3, 0.4, 0.8), Vec3::X).unwrap();
    let over = [p3(0.4, -1.0, 0.5), p3(0.4, 1.0, 0.5), p3(0.4, 0.0, 3.0)];
    let under = [p3(-1.0, 0.0, 0.0), p3(2.0, 0.0, 0.0), p3(0.4, 0.0, -3.0)];
    let [over, under] = [over, under].map(|t| t.map(|p| tilt.to_world(p)));
    assert!(triangles_apart(over, under, 0.49) && triangles_apart(under, over, 0.49));
    assert!(!triangles_apart(over, under, 0.5));
    // Crossing, touching at a corner, and in one plane with a gap of 1 / sqrt 2.
    let through = [p3(0.2, 0.2, -1.0), p3(0.2, 0.2, 1.0), p3(5.0, 5.0, 1.0)];
    assert!(!triangles_apart(a, through, 0.0));
    assert!(!triangles_apart(a, up(a, Vec3::X), 0.0));
    let beside = [p3(1.0, 1.0, 0.0), p3(2.0, 1.0, 0.0), p3(1.0, 2.0, 0.0)];
    assert!(triangles_apart(a, beside, 0.707));
    assert!(!triangles_apart(a, beside, 0.708));
    // The same a kilometre and more away.
    let far = Vec3::new(3e6, -5e6, 7e6);
    assert!(triangles_apart(up(a, far), up(beside, far), 0.707));
}

/// SolidCraft's leaves such a corner out, and calls the rest apart.
#[test]
fn a_triangle_with_a_corner_that_is_no_number_is_not_apart() {
    let a = [p3(0.0, 0.0, 0.0), p3(1.0, 0.0, 0.0), p3(0.0, 1.0, 0.0)];
    let b = a.map(|p| p + Vec3::Z);
    for bad in [f64::NAN, f64::INFINITY] {
        for i in 0..3 {
            let mut broken = b;
            broken[i].z = bad;
            assert!(!triangles_apart(a, broken, 0.5), "{bad} at {i}");
            assert!(!triangles_apart(broken, a, 0.5), "{bad} at {i}");
        }
    }
    assert!(!triangles_apart(a, b, f64::NAN));
}

/// A clearance under 0 would have a triangle apart from itself, on its normal.
#[test]
fn a_clearance_below_zero_or_a_product_past_a_number_is_no_answer() {
    let a = [p3(0.0, 0.0, 0.0), p3(1.0, 0.0, 0.0), p3(0.0, 1.0, 0.0)];
    let b = a.map(|p| p + Vec3::Z);
    assert!(triangles_apart(a, b, 0.0));
    for bad in [-1.0, -1e-300, f64::NEG_INFINITY, f64::INFINITY] {
        assert!(!triangles_apart(a, a, bad), "{bad}");
        assert!(!triangles_apart(a, b, bad), "{bad}");
    }
    // Farther apart than a number holds; and at sizes whose products do not fit, a yes only on an
    // axis where they do: a coordinate's.
    let scaled = |t: [Point3; 3], k: f64| t.map(|p| p3(p.x * k, p.y * k, p.z * k));
    let low = a.map(|p| p3(p.x, p.y, -1.7e308));
    let high = a.map(|p| p3(p.x, p.y, 1.7e308));
    assert!(!triangles_apart(low, high, 1.0));
    for k in [1e-200, 1e-100, 1e100, 1e200] {
        assert!(triangles_apart(scaled(a, k), scaled(b, k), 0.5 * k), "{k}");
        assert!(!triangles_apart(scaled(a, k), scaled(a, k), 0.0), "{k}");
        assert!(!triangles_apart(scaled(a, k), scaled(b, k), 1.5 * k), "{k}");
    }
    assert!(!triangles_apart(scaled(a, 1e-300), scaled(b, 1e-300), 0.0));
}

#[test]
fn a_rectangle_s_plane_parts_boxes_that_overlap() {
    let upright = [[5.0, 5.0, 0.0], [0.0, 0.0, 4.0]];
    let clears = |lo, hi| rectangle_clears_box([0.0; 3], upright, [lo, hi]);
    assert!(clears([3.0, -4.0, -1.0], [4.0, -3.0, 1.0]));
    assert!(clears([-4.0, 3.0, -1.0], [-3.0, 4.0, 1.0]));
    assert!(!clears([0.0, 0.0, -1.0], [1.0, 1.0, 1.0]));
    // Within a thousandth of the plane.
    assert!(!clears([0.0, -0.01, -1.0], [1.0, 0.000_01, 1.0]));
    assert!(!clears([0.0, -0.001, -1.0], [1.0, -0.000_1, 1.0]));
    assert!(!clears([3.0, f32::NAN, -1.0], [4.0, -3.0, 1.0]));
    let line = [[1.0; 3], [2.0; 3]];
    assert!(!rectangle_clears_box([0.0; 3], line, [[3.0; 3], [4.0; 3]]));
}

/// A camera pitched down by `t` with a half angle of 0.3 up and down: its top ray points down
/// while `t` is over 0.3.
#[test]
fn a_view_stays_down_while_its_top_ray_does() {
    let view = |pitch: f64| {
        let (sin, cos) = pitch.sin_cos();
        let (up, back) = (Vec3::new(0.0, sin, cos), Vec3::new(0.0, -cos, sin));
        view_stays_down(Vec3::X, up, back, 0.5, 0.3_f64.tan())
    };
    assert!(view(0.301) && view(1.5));
    assert!(!view(0.299) && !view(0.0) && !view(-0.5));
    assert!(!view(f64::NAN));
}

#[test]
fn a_winding_that_keeps_the_area_is_found_or_refused() {
    let wide = |t: [[f32; 3]; 3]| t.map(|[x, y, z]| p3(x.into(), y.into(), z.into()));
    // From the far corner both sides round to one.
    let points = [
        [100.0, 100.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0 + f32::EPSILON, 1.0, 0.0],
    ];
    let (order, normal) = stable_winding(points, wide(points)).unwrap();
    assert_eq!(order, [1, 2, 0]);
    assert_eq!(normal, [0.0, 0.0, 99.0 * f32::EPSILON]);
    // Two corners stored as one have no area in any order.
    let collapsed = [points[0], points[1], points[1]];
    assert_eq!(stable_winding(collapsed, wide(points)), None);
    assert_eq!(stable_winding(points, wide(collapsed)), None);
    // Wound the other way, it is another triangle.
    let turned = [points[0], points[2], points[1]];
    assert_eq!(stable_winding(turned, wide(points)), None);
}
