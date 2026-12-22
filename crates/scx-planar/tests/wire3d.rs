// Written for solidcorex. Apache-2.0.
//! 3-D sketch wires (`scx_planar::wire3d`, research 88 PT40), judged against closed forms:
//! the faces of a pyramid, a hole nested in a tilted plane, flat loops, the round of a corner
//! (setback `r / tan(θ/2)`, centre on the bisector `r / sin(θ/2)` away, tangent to both
//! lines) and the pin's refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::wire3d::{
    Arc3, CornerRefusal, Plane3, PlaneLine, Wire3, arc_from_3_points, fillet_corner,
    find_planar_3d_profiles, round_corner,
};

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn sketch_plane() -> Plane3 {
    Plane3::new(
        p3(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap()
}

/// A plane's saved axes at the level rule's threshold: a unit normal whose z is 0.9 to the bit has
/// x level along Z x n, its reverse the other way, one just past it x along world X; a normal under
/// scx's zero has no plane.
#[test]
fn a_plane_from_a_normal_at_the_level_threshold_keeps_its_axes() {
    let s = 0.435_889_894_354_067_2;
    let at = Vec3::new(s, 0.0, 0.9);
    let past = Vec3::new(s, 0.0, 0.9_f64.next_up());
    let level = Vec3::new(0.9, 0.0, -s);
    for (n, x) in [
        (at, Vec3::Y),
        (-at, -Vec3::Y),
        (past, level),
        (-past, level),
    ] {
        let plane = Plane3::from_normal(p3(1.0, 2.0, 3.0), n).unwrap();
        assert!((plane.x - x).length() < 1e-15, "{n:?}: {:?}", plane.x);
        assert!((plane.normal() - n).length() < 1e-15, "{n:?}");
    }
    assert!(Plane3::from_normal(p3(0.0, 0.0, 0.0), at * 1e-13).is_none());
    assert!(Plane3::from_normal(p3(0.0, 0.0, 0.0), at * 1e-11).is_some());
}

fn wire(id: &str, pts: &[Point3]) -> Wire3 {
    Wire3 {
        id: id.to_string(),
        points: pts.to_vec(),
    }
}

fn find(lines: &[PlaneLine], wires: &[Wire3]) -> Vec<scx_planar::wire3d::Profile3D> {
    let mut budget = Budget::unlimited();
    find_planar_3d_profiles(
        lines,
        wires,
        sketch_plane(),
        Resolution::DEFAULT,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
}

fn near(x: f64, y: f64, tol: f64) {
    assert!((x - y).abs() <= tol, "{x} vs {y}");
}

fn near3(a: Point3, b: Point3, tol: f64) {
    assert!(a.distance(b) <= tol, "{a:?} vs {b:?}");
}

#[test]
fn a_vertical_square_wire_is_a_profile_in_its_own_plane() {
    let w = wire(
        "w1",
        &[
            p3(0.0, 0.0, 0.0),
            p3(0.0, 10.0, 0.0),
            p3(0.0, 10.0, 10.0),
            p3(0.0, 0.0, 10.0),
            p3(0.0, 0.0, 0.0),
        ],
    );
    let found = find(&[], &[w]);
    assert_eq!(found.len(), 1);
    let f = &found[0];
    near(f.area, 100.0, 1e-9);
    near3(f.centroid, p3(0.0, 5.0, 5.0), 1e-9);
    assert_eq!(f.outer_curves, vec!["w1".to_string()]);
    assert!(f.hole_curves.is_empty());
    // the plane is the x = 0 plane
    near(f.plane.normal().x.abs(), 1.0, 1e-12);
}

#[test]
fn the_sides_of_a_pyramid_are_four_tilted_profiles() {
    let base = [
        (p3(0.0, 0.0, 0.0), p3(10.0, 0.0, 0.0)),
        (p3(10.0, 0.0, 0.0), p3(10.0, 10.0, 0.0)),
        (p3(10.0, 10.0, 0.0), p3(0.0, 10.0, 0.0)),
        (p3(0.0, 10.0, 0.0), p3(0.0, 0.0, 0.0)),
    ];
    let lines: Vec<PlaneLine> = base
        .iter()
        .enumerate()
        .map(|(i, (a, b))| PlaneLine {
            id: format!("l{i}"),
            a: Point2::new(a.x, a.y),
            b: Point2::new(b.x, b.y),
        })
        .collect();
    let apex = p3(5.0, 5.0, 5.0);
    let wires: Vec<Wire3> = base
        .iter()
        .enumerate()
        .map(|(i, (a, _))| wire(&format!("e{i}"), &[*a, apex]))
        .collect();
    let found = find(&lines, &wires);
    assert_eq!(found.len(), 4, "{found:?}");
    for f in &found {
        // base 10, slant height sqrt(5^2 + 5^2): area 25 sqrt 2; centroid a third of the way up
        near(f.area, 25.0 * 2.0_f64.sqrt(), 1e-9);
        near(f.centroid.z, 5.0 / 3.0, 1e-9);
        assert_eq!(f.outer_curves.len(), 3);
    }
}

#[test]
fn a_loop_bounded_only_by_in_plane_lines_is_not_listed() {
    let lines: Vec<PlaneLine> = [
        ((0.0, 0.0), (10.0, 0.0)),
        ((10.0, 0.0), (10.0, 10.0)),
        ((10.0, 10.0), (0.0, 0.0)),
    ]
    .iter()
    .enumerate()
    .map(|(i, (a, b))| PlaneLine {
        id: format!("l{i}"),
        a: Point2::new(a.0, a.1),
        b: Point2::new(b.0, b.1),
    })
    .collect();
    // a wire that hangs off the triangle bounds nothing
    let hanging = wire("h", &[p3(10.0, 10.0, 0.0), p3(10.0, 10.0, 7.0)]);
    assert!(find(&lines, &[hanging]).is_empty());
    assert!(find(&lines, &[]).is_empty());
}

#[test]
fn a_flat_wire_loop_in_the_sketch_plane_is_a_profile() {
    let w = wire(
        "f",
        &[
            p3(0.0, 0.0, 0.0),
            p3(6.0, 0.0, 0.0),
            p3(6.0, 4.0, 0.0),
            p3(0.0, 4.0, 0.0),
            p3(0.0, 0.0, 0.0),
        ],
    );
    let found = find(&[], &[w]);
    assert_eq!(found.len(), 1);
    near(found[0].area, 24.0, 1e-9);
    near3(found[0].centroid, p3(3.0, 2.0, 0.0), 1e-9);
}

#[test]
fn an_inner_loop_in_a_tilted_plane_is_a_hole() {
    // the plane y = z, squares of side 10 and 4 about its middle
    let sq = |id: &str, h: f64| {
        let corner = |u: f64, v: f64| p3(u, v, v);
        wire(
            id,
            &[
                corner(-h, -h),
                corner(h, -h),
                corner(h, h),
                corner(-h, h),
                corner(-h, -h),
            ],
        )
    };
    let found = find(&[], &[sq("outer", 5.0), sq("inner", 2.0)]);
    // the inner square alone is a profile too; the outer one has it as a hole
    let big = found
        .iter()
        .find(|f| f.outer_curves == vec!["outer".to_string()])
        .unwrap();
    assert_eq!(big.hole_curves, vec![vec!["inner".to_string()]]);
    // the plane y = z stretches the v side by sqrt 2
    let k = 2.0_f64.sqrt();
    near(big.area, (100.0 - 16.0) * k, 1e-8);
    assert!(
        found.iter().any(
            |f| f.outer_curves == vec!["inner".to_string()] && (f.area - 16.0 * k).abs() < 1e-8
        )
    );
}

#[test]
fn an_open_wire_bounds_nothing() {
    let w = wire(
        "o",
        &[
            p3(0.0, 0.0, 0.0),
            p3(0.0, 10.0, 0.0),
            p3(0.0, 10.0, 10.0),
            p3(0.0, 0.0, 10.0),
        ],
    );
    assert!(find(&[], &[w]).is_empty());
}

#[test]
fn a_square_corner_is_rounded_by_a_quarter_circle() {
    // the pin's own worked case: lines (0,0,0)-(100,0,0)-(100,0,80), radius 20
    let (round, arc) = fillet_corner(
        p3(100.0, 0.0, 0.0),
        p3(0.0, 0.0, 0.0),
        p3(100.0, 0.0, 80.0),
        20.0,
    )
    .unwrap();
    near(round.setback, 20.0, 1e-9);
    near3(round.on_a, p3(80.0, 0.0, 0.0), 1e-9);
    near3(round.on_b, p3(100.0, 0.0, 20.0), 1e-9);
    near3(arc.centre, p3(80.0, 0.0, 20.0), 1e-9);
    near(arc.radius, 20.0, 1e-9);
    near(arc.sweep(), FRAC_PI_2, 1e-9);
}

#[test]
fn the_round_is_tangent_to_both_lines_at_any_angle() {
    for deg in [20.0_f64, 60.0, 90.0, 135.0, 170.0] {
        let t = deg.to_radians();
        let corner = p3(1.0, 2.0, 3.0);
        let (a, b) = (
            p3(61.0, 2.0, 3.0),
            p3(1.0 + 50.0 * t.cos(), 2.0 + 50.0 * t.sin(), 3.0),
        );
        let r = 3.0;
        let (round, arc) = fillet_corner(corner, a, b, r).unwrap();
        near(round.setback, r / (0.5 * t).tan(), 1e-9);
        // the centre stands r / sin(theta / 2) from the corner and r from each line
        near(corner.distance(arc.centre), r / (0.5 * t).sin(), 1e-9);
        near(arc.radius, r, 1e-9);
        let from_line = |far: Point3| {
            let d = (far - corner).normalized().unwrap();
            let v = arc.centre - corner;
            (v - Vec3::from(d) * v.dot(Vec3::from(d))).length()
        };
        near(from_line(a), r, 1e-9);
        near(from_line(b), r, 1e-9);
        // the arc is the one that turns the way the lines do: its sweep is pi - theta
        near(arc.sweep(), PI - t, 1e-8);
        // the middle point is the arc's nearest to the corner
        near(corner.distance(round.middle), r / (0.5 * t).sin() - r, 1e-9);
    }
}

#[test]
fn what_cannot_be_rounded_is_refused_by_cause() {
    let c = p3(0.0, 0.0, 0.0);
    let (a, b) = (p3(100.0, 0.0, 0.0), p3(0.0, 0.0, 80.0));
    let Err(CornerRefusal::TooLarge {
        needs,
        which,
        length,
    }) = fillet_corner(c, a, b, 80.0)
    else {
        panic!()
    };
    near(needs, 80.0, 1e-9);
    assert_eq!((which, length), (1, 80.0));
    assert!(matches!(
        fillet_corner(c, a, b, 1e12),
        Err(CornerRefusal::TooLarge { .. })
    ));
    for r in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            fillet_corner(c, a, b, r).unwrap_err(),
            CornerRefusal::BadRadius
        );
    }
    assert_eq!(
        round_corner(c, c, b, 5.0).unwrap_err(),
        CornerRefusal::NoLength
    );
    // one straight line, and back along each other
    assert_eq!(
        round_corner(
            p3(10.0, 0.0, 5.0),
            p3(0.0, 0.0, 0.0),
            p3(20.0, 0.0, 10.0),
            2.0
        )
        .unwrap_err(),
        CornerRefusal::Straight
    );
    assert_eq!(
        round_corner(
            p3(10.0, 0.0, 5.0),
            p3(0.0, 0.0, 0.0),
            p3(4.0, 0.0, 2.0),
            2.0
        )
        .unwrap_err(),
        CornerRefusal::OnEachOther
    );
    // lines that barely turn: within a millionth of a radian they are one straight line, and
    // at a hundred-thousandth the arc would be 0.0002 mm long, too slight to say its circle
    for (turn, want) in [
        (1e-8_f64, CornerRefusal::Straight),
        (1e-5, CornerRefusal::TooSlight),
    ] {
        let far = p3(100.0 + 100.0 * turn.cos(), 100.0 * turn.sin(), 0.0);
        let e = fillet_corner(p3(100.0, 0.0, 0.0), p3(0.0, 0.0, 0.0), far, 20.0).unwrap_err();
        assert_eq!(e, want);
    }
}

#[test]
fn three_points_give_their_circle_or_none() {
    let arc = arc_from_3_points(p3(1.0, 0.0, 0.0), p3(0.0, 1.0, 0.0), p3(-1.0, 0.0, 0.0)).unwrap();
    near3(arc.centre, p3(0.0, 0.0, 0.0), 1e-12);
    near(arc.radius, 1.0, 1e-12);
    near(arc.sweep(), PI, 1e-12);
    near3(arc.normal.to_point(), p3(0.0, 0.0, 1.0), 1e-12);
    near3(arc.at(PI / 2.0), p3(0.0, 1.0, 0.0), 1e-12);
    assert!(arc_from_3_points(p3(0.0, 0.0, 0.0), p3(1.0, 0.0, 0.0), p3(2.0, 0.0, 0.0)).is_none());
    assert!(arc_from_3_points(p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 0.0), p3(2.0, 0.0, 0.0)).is_none());
}

/// The box of an arc against its closed form: three quarters of a circle reach its radius on the
/// sides they pass, a short arc only its ends, and a tilted circle `r sqrt(1 - n_i^2)` on axis `i`.
#[test]
fn an_arc_s_box_is_its_extent_not_its_three_points() {
    let at = |deg: f64| {
        let (s, c) = deg.to_radians().sin_cos();
        p3(10.0 * c, 10.0 * s, 5.0)
    };
    let of = |a, m, b| arc_from_3_points(a, m, b).unwrap().extent().unwrap();
    // From 0 to 270 degrees: the three points alone reach x = -7.07 only.
    let e = of(at(0.0), at(135.0), at(270.0));
    near3(e.min(), p3(-10.0, -10.0, 5.0), 1e-9);
    near3(e.max(), p3(10.0, 10.0, 5.0), 1e-9);
    // The same three points the other way round are the same arc.
    let back = of(at(270.0), at(135.0), at(0.0));
    near3(back.min(), e.min(), 1e-9);
    near3(back.max(), e.max(), 1e-9);
    // From 10 to 80 degrees no side is passed: the box is that of the ends.
    let e = of(at(10.0), at(45.0), at(80.0));
    near3(e.min(), p3(at(80.0).x, at(10.0).y, 5.0), 1e-9);
    near3(e.max(), p3(at(10.0).x, at(80.0).y, 5.0), 1e-9);
    // Across angle 0, where the start is behind the farthest point and the end past it.
    let e = of(at(-30.0), at(5.0), at(20.0));
    near(e.max().x, 10.0, 1e-9);
    near(e.min().x, at(-30.0).x, 1e-9);

    // Two halves of a circle of radius 7 about the unit normal (2, 3, 6) / 7.
    let (c, n) = (p3(3.0, -4.0, 11.0), Vec3::new(2.0, 3.0, 6.0) / 7.0);
    let u = Vec3::new(3.0, -2.0, 0.0) * (7.0 / 13.0_f64.sqrt());
    let v = n.cross(u);
    let (a, b) = (of(c + u, c + v, c - u), of(c - u, c - v, c + u));
    let whole = a.union(b);
    let half = Vec3::new(45.0_f64.sqrt(), 40.0_f64.sqrt(), 13.0_f64.sqrt());
    near3(whole.min(), c - half, 1e-9);
    near3(whole.max(), c + half, 1e-9);
}

/// Every arc's box holds its points and is reached on all six sides, to the sampling's sagitta.
#[test]
fn an_arc_s_box_is_the_hull_of_its_points() {
    let c = p3(-20.0, 5.0, 40.0);
    for (k, n) in [
        (1.0, 2.0, 3.0),
        (0.0, 1.0, 0.0),
        (-3.0, 0.5, 0.1),
        (0.0, 0.0, -1.0),
    ]
    .into_iter()
    .enumerate()
    {
        let plane = Plane3::from_normal(c, Vec3::new(n.0, n.1, n.2)).unwrap();
        let at = |t: f64| plane.to_world(Point2::new(6.0 * t.cos(), 6.0 * t.sin()));
        for step in 0..24 {
            let from = f64::from(step) * 0.37 + k as f64;
            for sweep in [0.2, 1.5, PI, 4.0, 6.2] {
                let arc = arc_from_3_points(at(from), at(from + sweep / 2.0), at(from + sweep));
                let e = arc.unwrap().extent().unwrap();
                let points = (0..=4000).map(|i| at(from + sweep * f64::from(i) / 4000.0));
                let hull = Extent3d::hull(points).unwrap();
                // r (1 - cos(h / 2)) an axis for the step h: under 6 (6.2 / 4000)^2 / 8 = 1.9e-6.
                near3(e.min(), hull.min(), 4e-6);
                near3(e.max(), hull.max(), 4e-6);
            }
        }
    }
}

#[test]
fn an_arc_that_is_none_has_no_box() {
    let arc = arc_from_3_points(p3(1.0, 0.0, 0.0), p3(0.0, 1.0, 0.0), p3(-1.0, 0.0, 0.0)).unwrap();
    assert!(arc.extent().is_some());
    let mut far = arc;
    far.start.x = 1e200;
    let mut endless = arc;
    endless.end.z = f64::NAN;
    let mut still = arc;
    still.start = still.centre;
    let mut blind = arc;
    blind.normal.y = f64::INFINITY;
    for bad in [far, endless, still, blind] {
        assert_eq!(bad.extent(), None, "{bad:?}");
    }
}

#[test]
fn from_normal_picks_the_pins_axes() {
    // horizontal planes keep world X; others use Z x n
    let h = Plane3::from_normal(p3(0.0, 0.0, 3.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    near3(h.x.to_point(), p3(1.0, 0.0, 0.0), 1e-12);
    near3(h.y.to_point(), p3(0.0, 1.0, 0.0), 1e-12);
    let v = Plane3::from_normal(p3(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    near3(v.x.to_point(), p3(0.0, 1.0, 0.0), 1e-12);
    near3(v.y.to_point(), p3(0.0, 0.0, 1.0), 1e-12);
    assert!(Plane3::from_normal(p3(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)).is_none());
}

// The pin's `profiles3d_tests` not covered above, each re-expressed on plain inputs
// (in-plane lines and wire polylines) and judged against its closed form.

/// The in-plane outline of a square of side `2 h` about the origin, as four lines.
fn square_lines(h: f64) -> Vec<PlaneLine> {
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)];
    (0..4)
        .map(|k| PlaneLine {
            id: format!("l{k}"),
            a: Point2::new(c[k].0, c[k].1),
            b: Point2::new(c[(k + 1) % 4].0, c[(k + 1) % 4].1),
        })
        .collect()
}

/// The issue's pyramid: a 20 x 20 square on the sketch plane, 3-D lines from its corners
/// to the apex (0, 0, 15).
fn pyramid_wires() -> Vec<Wire3> {
    let apex = p3(0.0, 0.0, 15.0);
    [(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)]
        .iter()
        .enumerate()
        .map(|(k, &(x, y))| wire(&format!("w{k}"), &[p3(x, y, 0.0), apex]))
        .collect()
}

/// A side of the pyramid: base 20, slant height `sqrt(15² + 10²)`.
fn pyramid_side() -> f64 {
    10.0 * 325.0_f64.sqrt()
}

/// The area of a regular `n`-gon inscribed in a circle of radius `r`.
fn inscribed(n: usize, r: f64) -> f64 {
    0.5 * n as f64 * r * r * (2.0 * PI / n as f64).sin()
}

#[test]
fn the_issue_repro_lists_the_one_triangle_two_wires_close() {
    let wires = pyramid_wires();
    let found = find(&square_lines(10.0), &wires[..2]);
    assert_eq!(found.len(), 1, "{found:?}");
    near(found[0].area, pyramid_side(), 1e-9);
    assert_eq!(found[0].outer_curves.len(), 3);
}

#[test]
fn a_skew_quadrilateral_is_not_a_profile_but_a_flat_one_is() {
    for (lift, want) in [(1.0, 0), (0.0, 1)] {
        let c = [
            p3(0.0, 0.0, 0.0),
            p3(10.0, 0.0, 0.0),
            p3(10.0, 10.0, 0.0),
            p3(0.0, 10.0, lift),
        ];
        let wires: Vec<Wire3> = (0..4)
            .map(|k| wire(&format!("w{k}"), &[c[k], c[(k + 1) % 4]]))
            .collect();
        let found = find(&[], &wires);
        assert_eq!(found.len(), want, "lift {lift}: {found:?}");
        if want == 1 {
            near(found[0].area, 100.0, 1e-9);
        }
    }
}

#[test]
fn a_bent_leg_breaks_the_two_sides_that_use_it() {
    // The leg from (10, 10, 0) bent through a point on neither of its sides' planes: those
    // two sides lose their loop, the two far sides stay.
    let mut wires = pyramid_wires();
    wires.retain(|w| w.id != "w2");
    wires.push(wire(
        "w2b",
        &[p3(10.0, 10.0, 0.0), p3(10.0, 8.0, 7.0), p3(0.0, 0.0, 15.0)],
    ));
    let found = find(&square_lines(10.0), &wires);
    assert_eq!(found.len(), 2, "{found:?}");
    for f in &found {
        near(f.area, pyramid_side(), 1e-9);
        assert!(!f.outer_curves.contains(&"w2b".to_string()));
    }
}

#[test]
fn a_tilted_ring_of_line_wires_nests_its_inner_ring() {
    // Two rectangles of single-segment wires on the plane z = x; sides 2h sqrt 2 and 2h.
    let ring = |id: &str, h: f64| -> Vec<Wire3> {
        let c = [p3(-h, -h, -h), p3(h, -h, h), p3(h, h, h), p3(-h, h, -h)];
        (0..4)
            .map(|k| wire(&format!("{id}{k}"), &[c[k], c[(k + 1) % 4]]))
            .collect()
    };
    let mut wires = ring("o", 10.0);
    wires.extend(ring("i", 4.0));
    let found = find(&[], &wires);
    assert_eq!(found.len(), 2, "{found:?}");
    let k = 2.0_f64.sqrt();
    let outer = found.iter().find(|f| !f.hole_curves.is_empty()).unwrap();
    near(outer.area, 336.0 * k, 1e-8);
    assert_eq!(outer.hole_curves.len(), 1);
    assert!(
        found
            .iter()
            .any(|f| f.hole_curves.is_empty() && (f.area - 64.0 * k).abs() < 1e-8)
    );
}

#[test]
fn a_flat_square_of_line_wires_is_listed_once() {
    let c = [(-5.0, -5.0), (5.0, -5.0), (5.0, 5.0), (-5.0, 5.0)];
    let wires: Vec<Wire3> = (0..4)
        .map(|k| {
            let (a, b) = (c[k], c[(k + 1) % 4]);
            wire(&format!("w{k}"), &[p3(a.0, a.1, 0.0), p3(b.0, b.1, 0.0)])
        })
        .collect();
    let found = find(&[], &wires);
    assert_eq!(found.len(), 1);
    near(found[0].area, 100.0, 1e-9);
}

#[test]
fn a_loop_closed_by_a_finely_sampled_curve_is_a_profile() {
    // The pin's #17296: a curve through (±40, -4), (±20, -1), (0, 0) in y = 0, closed by three
    // lines down to z = -30. The parabola z = -x²/400 passes through all five, so the region
    // is the 80 x 26 rectangle plus the integral of 4 - x²/400 over [-40, 40] (640/3), less
    // the chords' shortfall (80 h² / 2400 for steps of h).
    let v = |x: f64, z: f64| p3(x, 0.0, z);
    let n = 100;
    let curve: Vec<Point3> = (0..=n)
        .map(|i| {
            let x = -40.0 + 80.0 * i as f64 / n as f64;
            v(x, -x * x / 400.0)
        })
        .collect();
    assert!(curve.len() > 64);
    let wires = [
        wire("s", &curve),
        wire("a", &[v(40.0, -4.0), v(40.0, -30.0)]),
        wire("b", &[v(40.0, -30.0), v(-40.0, -30.0)]),
        wire("c", &[v(-40.0, -30.0), v(-40.0, -4.0)]),
    ];
    let found = find(&[], &wires);
    assert_eq!(found.len(), 1, "{found:?}");
    let h = 80.0 / n as f64;
    near(
        found[0].area,
        2080.0 + 640.0 / 3.0 - 80.0 * h * h / 2400.0,
        1e-9,
    );
    assert_eq!(found[0].outer_curves.len(), 4);
    near(found[0].plane.normal().y.abs(), 1.0, 1e-12);
}

#[test]
fn a_half_disc_closed_by_a_sampled_arc_is_a_profile() {
    // An arc of radius 10 in y = 5 sampled at 32 chords, closed by a line: half of the
    // inscribed 64-gon.
    let v = |x: f64, z: f64| p3(x, 5.0, z);
    let arc: Vec<Point3> = (0..=32)
        .map(|i| {
            let t = PI - PI * i as f64 / 32.0;
            v(10.0 * t.cos(), 10.0 * t.sin())
        })
        .collect();
    let found = find(
        &[],
        &[wire("arc", &arc), wire("l", &[v(10.0, 0.0), v(-10.0, 0.0)])],
    );
    assert_eq!(found.len(), 1, "{found:?}");
    near(found[0].area, 0.5 * inscribed(64, 10.0), 1e-9);
    near(found[0].plane.normal().y.abs(), 1.0, 1e-12);
}

#[test]
fn a_closed_wire_whose_quarter_points_line_up_is_a_profile() {
    // A triangle with a zigzag bottom in y = 0: its start, quarter, half and three-quarter
    // points lie on z = 0 and its ends meet. The 30 x 20 triangle (300) and three notches of
    // 10 x 3 / 2.
    let v = |x: f64, z: f64| p3(x, 0.0, z);
    let pts = [
        v(0.0, 0.0),
        v(5.0, -3.0),
        v(10.0, 0.0),
        v(15.0, -3.0),
        v(20.0, 0.0),
        v(25.0, -3.0),
        v(30.0, 0.0),
        v(15.0, 20.0),
        v(0.0, 0.0),
    ];
    let found = find(&[], &[wire("w", &pts)]);
    assert_eq!(found.len(), 1, "{found:?}");
    near(found[0].area, 345.0, 1e-9);
}

#[test]
fn every_tooth_of_a_zigzag_wire_is_a_profile() {
    // One polyline from base points on the x axis to apexes leaning out to both sides; in-plane
    // lines join the base points. Each tooth is a triangle of base 10, its apex
    // sqrt(lean² + 10²) from the base line.
    let lean = [5.0, -5.0, 8.0, -8.0];
    let mut pts = Vec::new();
    let mut lines = Vec::new();
    for k in 0..=4 {
        let x = 10.0 * k as f64;
        pts.push(p3(x, 0.0, 0.0));
        if let Some(&y) = lean.get(k) {
            pts.push(p3(x + 5.0, y, 10.0));
            lines.push(PlaneLine {
                id: format!("l{k}"),
                a: Point2::new(x, 0.0),
                b: Point2::new(x + 10.0, 0.0),
            });
        }
    }
    let found = find(&lines, &[wire("w", &pts)]);
    assert_eq!(found.len(), 4, "{found:?}");
    let mut want: Vec<f64> = lean
        .iter()
        .map(|y| 5.0 * (y * y + 100.0_f64).sqrt())
        .collect();
    let mut got: Vec<f64> = found.iter().map(|f| f.area).collect();
    want.sort_by(f64::total_cmp);
    got.sort_by(f64::total_cmp);
    for (g, w) in got.iter().zip(&want) {
        near(*g, *w, 1e-9);
    }
}

#[test]
fn a_circle_of_many_three_point_wires_is_one_profile() {
    for n in [20, 40] {
        let r = 50.0;
        let at = |k: usize| {
            let t = 2.0 * PI * k as f64 / (2 * n) as f64;
            p3(r * t.cos(), 0.0, r * t.sin())
        };
        let wires: Vec<Wire3> = (0..n)
            .map(|i| wire(&format!("w{i}"), &[at(2 * i), at(2 * i + 1), at(2 * i + 2)]))
            .collect();
        let found = find(&[], &wires);
        assert_eq!(found.len(), 1, "{n} curves: {found:?}");
        near(found[0].area, inscribed(2 * n, r), 1e-8);
    }
}

#[test]
fn a_tilted_three_lobed_loop_of_many_wires_is_a_profile() {
    // The pin's #19093: r = 60 (1 + 0.3 cos 3t) in the plane of x (0, 1, 0) and y along
    // (0.287, 0, 0.958), five points a wire. Area of the smooth loop 1800 π (2 + 0.09); the
    // polygon is within 1% (the pin's bound).
    for n in [16, 20] {
        let y_raw = Vec3::new(0.287, 0.0, 0.958);
        let y_dir = y_raw * (1.0 / y_raw.length());
        let x_dir = Vec3::new(0.0, 1.0, 0.0);
        let wires: Vec<Wire3> = (0..n)
            .map(|i| {
                let (t0, t1) = (
                    2.0 * PI * i as f64 / n as f64,
                    2.0 * PI * (i + 1) as f64 / n as f64,
                );
                let pts: Vec<Point3> = (0..5)
                    .map(|s| {
                        let t = t0 + (t1 - t0) * s as f64 / 4.0;
                        let r = 60.0 * (1.0 + 0.3 * (3.0 * t).cos());
                        p3(0.0, 0.0, 0.0) + x_dir * (r * t.cos()) + y_dir * (r * t.sin())
                    })
                    .collect();
                wire(&format!("w{i}"), &pts)
            })
            .collect();
        let found = find(&[], &wires);
        assert_eq!(found.len(), 1, "{n} curves");
        let smooth = 1800.0 * PI * 2.09;
        assert!(
            (found[0].area - smooth).abs() < 0.01 * smooth,
            "{}",
            found[0].area
        );
    }
}

#[test]
fn a_loop_of_over_two_thousand_segments_is_a_profile() {
    // The pin's #19464: 11 wires round a circle of radius 50 in y = 0, 192 segments each.
    let (curves, per) = (11usize, 192usize);
    let steps = curves * per;
    let at = |k: usize| {
        let t = 2.0 * PI * (k % steps) as f64 / steps as f64;
        p3(50.0 * t.cos(), 0.0, 50.0 * t.sin())
    };
    let wires: Vec<Wire3> = (0..curves)
        .map(|c| {
            wire(
                &format!("w{c}"),
                &(0..=per).map(|s| at(c * per + s)).collect::<Vec<_>>(),
            )
        })
        .collect();
    assert!(steps > 2000);
    let found = find(&[], &wires);
    assert_eq!(found.len(), 1);
    near(found[0].area, inscribed(steps, 50.0), 1e-7);
}

#[test]
fn a_triangle_survives_many_short_wires_elsewhere() {
    let mut wires = vec![wire(
        "tri",
        &[
            p3(0.0, 0.0, 0.0),
            p3(1.0, 0.0, 0.0),
            p3(0.0, 1.0, 0.0),
            p3(0.0, 0.0, 0.0),
        ],
    )];
    for i in 0..100 {
        let x = 10.0 + 3.0 * i as f64;
        wires.push(wire(
            &format!("s{i}"),
            &[p3(x, 0.0, 100.0), p3(x + 1.0, 0.0, 100.0)],
        ));
    }
    let found = find(&[], &wires);
    assert_eq!(found.len(), 1);
    near(found[0].area, 0.5, 1e-12);
}

#[test]
fn a_triangle_survives_many_wires_joined_to_it() {
    let mut wires = vec![wire(
        "tri",
        &[
            p3(0.0, 0.0, 0.0),
            p3(1.0, 0.0, 0.0),
            p3(0.0, 1.0, 0.0),
            p3(0.0, 0.0, 0.0),
        ],
    )];
    for i in 0..100 {
        wires.push(wire(
            &format!("s{i}"),
            &[p3(0.0, 0.0, 0.0), p3(10.0 + 3.0 * i as f64, 0.0, 100.0)],
        ));
    }
    let found = find(&[], &wires);
    assert_eq!(found.len(), 1);
    near(found[0].area, 0.5, 1e-12);
}

#[test]
fn a_loop_after_a_long_open_wire_still_spans_its_plane() {
    // A helix of 40 points first spans more planes than the budget; the triangle after it
    // (base 10, height 8) is still found.
    let helix: Vec<Point3> = (0..40)
        .map(|i| {
            let t = f64::from(i) * 0.3;
            p3(10.0 * t.cos(), 10.0 * t.sin(), 2.0 * t)
        })
        .collect();
    let a = p3(50.0, 0.0, 30.0);
    let wires = [
        wire("helix", &helix),
        wire("tri", &[a, p3(60.0, 0.0, 30.0), p3(55.0, 8.0, 30.0), a]),
    ];
    let found = find(&[], &wires);
    assert!(
        found
            .iter()
            .any(|f| f.outer_curves == vec!["tri".to_string()] && (f.area - 40.0).abs() < 1e-9),
        "{found:?}"
    );
}

#[test]
fn in_plane_lines_alone_give_nothing() {
    let lines = [PlaneLine {
        id: "l".into(),
        a: Point2::new(0.0, 0.0),
        b: Point2::new(10.0, 0.0),
    }];
    assert!(find(&lines, &[]).is_empty());
}

/// The pin's #22494 cases, as closed forms: a corner that is skew to the axes is rounded in the
/// plane of its two lines, the arc tangent to both at the setback `r / tan(theta / 2)`, and a
/// radius is judged only after the corner, so a corner with no arc is named as that first.
#[test]
fn a_skew_corner_is_rounded_in_its_plane_and_the_corner_is_judged_before_the_radius() {
    let (corner, far_a, far_b, r) = (
        p3(60.0, 0.0, 0.0),
        p3(0.0, 0.0, 0.0),
        p3(90.0, 40.0, 30.0),
        10.0,
    );
    let round = round_corner(corner, far_a, far_b, r).unwrap();
    // cos(theta) = -30 / sqrt(3400) between (-1, 0, 0) and (30, 40, 30) / sqrt(3400).
    let theta = (-30.0 / 3400.0_f64.sqrt()).acos();
    near(round.setback, r / (0.5 * theta).tan(), 1e-12);
    let arc = arc_from_3_points(round.on_a, round.middle, round.on_b).unwrap();
    near(arc.radius, r, 1e-9);
    near(corner.distance(arc.centre), r / (0.5 * theta).sin(), 1e-9);
    // Each radius to an end is square to its line; every point lies in the lines' plane.
    let normal = Vec3::from((far_a - corner).normalized().unwrap())
        .cross(Vec3::from((far_b - corner).normalized().unwrap()));
    for (end, far) in [(round.on_a, far_a), (round.on_b, far_b)] {
        near((end - arc.centre).dot(far - corner), 0.0, 1e-9);
        near(corner.distance(end), round.setback, 1e-12);
    }
    for point in [round.on_a, round.middle, round.on_b, arc.centre] {
        near((point - corner).dot(normal), 0.0, 1e-9);
    }
    // No radius, however bad, hides what has no corner; a good corner refuses a bad radius.
    let c = p3(10.0, 0.0, 5.0);
    for r in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            round_corner(c, p3(0.0, 0.0, 0.0), p3(20.0, 0.0, 10.0), r).unwrap_err(),
            CornerRefusal::Straight
        );
        assert_eq!(
            round_corner(p3(0.0, 0.0, 5.0), p3(0.0, 0.0, 5.0), p3(10.0, 9.0, 5.0), r).unwrap_err(),
            CornerRefusal::NoLength
        );
        assert_eq!(
            round_corner(p3(0.0, 0.0, 5.0), p3(10.0, 0.0, 5.0), p3(10.0, 9.0, 5.0), r).unwrap_err(),
            CornerRefusal::BadRadius
        );
    }
}

/// An arc about +z through z = 2, seen from either side of its plane and in planes it is not in.
#[test]
fn an_arc_lies_in_its_own_plane_and_no_other() {
    let arc = Arc3 {
        centre: p3(3.0, 4.0, 2.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
        radius: 1.0,
        start: p3(4.0, 4.0, 2.0),
        end: p3(3.0, 5.0, 2.0),
    };
    let up = Vec3::new(0.0, 0.0, 1.0);
    let at = |arc: Arc3, z: f64, n: Vec3| arc.sense_in_plane(p3(9.0, -7.0, z), n, 1e-5, 1e-9);
    assert_eq!(at(arc, 2.0, up), Some(Sense::Forward));
    assert_eq!(at(arc, 2.0, -up), Some(Sense::Reversed));
    assert_eq!(at(arc, 2.001, up), None);
    assert_eq!(at(arc, 2.0, Vec3::new(1.0, 0.0, 0.0)), None);
    let tilted = Vec3::new(0.0, 1e-6, 1.0);
    let leaning = Arc3 {
        normal: tilted.normalized().unwrap().into(),
        ..arc
    };
    assert_eq!(at(leaning, 2.0, up), None);
    for radius in [1e-6, f64::NAN, f64::INFINITY] {
        assert_eq!(at(Arc3 { radius, ..arc }, 2.0, up), None);
    }
    let flat = Arc3 {
        normal: Vec3::new(0.0, 0.0, 0.0),
        ..arc
    };
    assert_eq!(at(flat, 2.0, up), None);
}

/// Samples span an arc when each end is within the tolerance of the arc's own, in its order.
#[test]
fn samples_span_an_arc_by_both_ends() {
    let arc = arc_from_3_points(
        p3(1.0, 0.0, 0.0),
        p3(FRAC_PI_4.cos(), FRAC_PI_4.sin(), 0.0),
        p3(0.0, 1.0, 0.0),
    )
    .unwrap();
    let (s, e) = (arc.start, arc.end);
    assert!(arc.spans(s, e, 1e-5) && arc.spans(p3(1.0, 5e-6, 0.0), e, 1e-5));
    assert!(!arc.spans(p3(1.0, 2e-5, 0.0), e, 1e-5));
    assert!(!arc.spans(s, p3(0.0, 1.0, 1e-3), 1e-5));
    assert!(!arc.spans(e, s, 1e-5));
}
