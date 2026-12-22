// Written for solidcorex. Apache-2.0.
//! The pin's `spline_circle` tests (PF1123), on the spline as the reader makes it.

#![allow(
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_p21::part42::geom::{self, CurveForm, KnotSpec, Logical};

use super::{SplineCircle, circle_edge, spline_circle};

/// The reader's spline of a `B_SPLINE_CURVE_WITH_KNOTS` (rational with `weights`).
fn spline(
    degree: usize,
    points: Vec<[f64; 3]>,
    weights: Option<Vec<f64>>,
    knots: Vec<f64>,
    multiplicities: Vec<usize>,
) -> NurbsCurve<3> {
    let b = geom::BSplineCurve {
        degree,
        points,
        weights,
        knots,
        multiplicities,
        form: CurveForm::Unspecified,
        closed: Logical::False,
        self_intersect: Logical::Unknown,
        knot_spec: KnotSpec::Unspecified,
    };
    match crate::geom::curve(&geom::Curve::BSpline(Box::new(b))).unwrap() {
        Curve::Nurbs(n) => (*n).clone(),
        c => panic!("{c:?}"),
    }
}

fn circle_of(n: &NurbsCurve<3>) -> Option<SplineCircle> {
    spline_circle(n, &mut Budget::unlimited(), &Stop::new())
}

/// `n` moved `by` along x.
fn moved(n: &NurbsCurve<3>, by: f64) -> NurbsCurve<3> {
    let points: Vec<[f64; 3]> = n.points().iter().map(|p| [p[0] + by, p[1], p[2]]).collect();
    NurbsCurve::new(
        n.knot_vector().clone(),
        points,
        n.weights().map(<[f64]>::to_vec),
    )
    .unwrap()
}

/// The pin's `a_nearly_straight_rational_spline_far_from_the_origin_is_not_a_circle`
/// (#21379): the seam of a swept tube, a rational cubic (weights 1 up to rounding) 48 mm long
/// about 700 mm from the origin, three of whose points lie on a circle of radius 8.6 km, is no
/// circle; a rational quarter circle of radius 500 at the same distance is. Both stay so moved
/// 50 m off: the bound is at the spline's own size, wherever it lies.
#[test]
fn a_nearly_straight_rational_spline_far_from_the_origin_is_not_a_circle() {
    let seam = spline(
        3,
        vec![
            [681.260037996487, 187.44692670357483, 52.85495796514432],
            [680.9158873817419, 191.38065431391036, 54.27139725475507],
            [680.2537941324069, 198.9485961621376, 56.9964316584237],
            [679.3160225935635, 209.66758248669714, 60.856078497380125],
            [678.5127273075279, 218.84917330359616, 64.16212726839862],
            [677.8622207424097, 226.28433846458321, 66.83933124789313],
            [677.4874017361843, 230.568439785698, 68.3819177764027],
            [677.3222395706246, 232.45620871116463, 69.06165148653872],
        ],
        Some(vec![
            1.0,
            1.0,
            1.0000000000000002,
            0.9999999999999993,
            1.0000000000000002,
            0.9999999999999998,
            1.0,
            1.0,
        ]),
        vec![
            3.0,
            3.262194489040001,
            3.5044250097276883,
            3.7144522474345854,
            3.8741747496344305,
            4.0,
        ],
        vec![4, 1, 1, 1, 1, 4],
    );
    let (r, o) = (500.0, [700.0, 200.0, 50.0]);
    let arc = spline(
        2,
        vec![
            [o[0] + r, o[1], o[2]],
            [o[0] + r, o[1] + r, o[2]],
            [o[0], o[1] + r, o[2]],
        ],
        Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
        vec![0.0, 1.0],
        vec![3, 3],
    );
    for by in [0.0, 5e4] {
        assert!(circle_of(&moved(&seam, by)).is_none(), "seam moved {by}");
        let k = circle_of(&moved(&arc, by)).unwrap_or_else(|| panic!("quarter moved {by}"));
        let radius = k.circle.radius().mm();
        assert!(
            (radius - r).abs() <= 1e-9 * r,
            "moved {by}: radius {radius}"
        );
        assert!(
            (k.swept - FRAC_PI_2).abs() <= 1e-9,
            "moved {by}: {}",
            k.swept
        );
        let c = k.circle.frame().origin();
        let centre = [o[0] + by, o[1], o[2]];
        let off = [c.x - centre[0], c.y - centre[1], c.z - centre[2]];
        assert!(off.iter().all(|d| d.abs() <= 1e-9 * r), "moved {by}: {c:?}");
    }
}

/// The pin's `a_straight_rational_spline_within_reach_of_a_huge_circle_is_not_a_circle`
/// (#20805): a straight rational cubic 3.2 mm long lies within 1e-9 of its size of a circle of
/// radius about 8.8e8 mm, but that arc bows out of its chord by less than a nanometre: it stays
/// a spline. A rational arc of 0.01 rad on a circle of radius 500 bows out by about 6 um, and
/// is its circle.
#[test]
fn a_straight_rational_spline_within_reach_of_a_huge_circle_is_not_a_circle() {
    let edge = spline(
        3,
        vec![
            [16.133668494811765, 9.5, 4.030554845216747],
            [16.139917155358653, 9.5, 3.998557674207527],
            [16.152412811677777, 9.5, 3.93457083163494],
            [16.17115594164661, 9.5, 3.8385932073155997],
            [16.18989959508731, 9.5, 3.742612681612636],
            [16.214890770645724, 9.5, 3.6146405817892404],
            [16.3648384186678, 9.499999999999998, 2.8468048370734045],
            [16.521034038738428, 9.5, 2.04697515073184],
            [16.677229505962494, 9.5, 1.2471462484944809],
            [16.70846881885804, 9.5, 1.0871794216147013],
            [16.733459628692405, 9.5, 0.9592089735993286],
            [16.74595542658399, 9.5, 0.8952222206177156],
            [16.75220388779743, 9.5, 0.8632255139657978],
        ],
        Some(vec![
            1.0,
            1.0,
            1.0000000000000002,
            0.9999999999999999,
            0.9999999999999998,
            1.0000000000000002,
            0.9999999999999982,
            0.9999999999999997,
            1.0,
            0.9999999999999993,
            1.0,
            1.0,
            1.0,
        ]),
        vec![
            1.0,
            1.0303031031089829,
            1.0606061639094815,
            1.0909091782520413,
            1.1212122050429691,
            1.1818182528475165,
            1.8181817601383314,
            1.8787878080049896,
            1.9393938500035603,
            1.9696969063938021,
            2.0,
        ],
        vec![4, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4],
    );
    assert!(circle_of(&edge).is_none(), "{:?}", circle_of(&edge));
    let (r, half) = (500.0, 0.005_f64);
    let (c, s) = (fmath::cos(half), fmath::sin(half));
    let arc = spline(
        2,
        vec![[r * c, -r * s, 0.0], [r / c, 0.0, 0.0], [r * c, r * s, 0.0]],
        Some(vec![1.0, c, 1.0]),
        vec![0.0, 1.0],
        vec![3, 3],
    );
    let k = circle_of(&arc).expect("a 0.01 rad arc is a circle");
    let radius = k.circle.radius().mm();
    assert!((radius - r).abs() <= 1e-6 * r, "radius {radius}");
    assert!((k.swept - 2.0 * half).abs() <= 1e-9, "swept {}", k.swept);
}

/// The pin's `a_spline_that_departs_from_its_circle_between_the_samples_is_not_a_circle`: a
/// quarter circle with knots 0.1, 0.101, 0.102 and 0.103 inserted is its circle; with the one
/// control point whose basis function lives on [0.1, 0.103] moved 1 mm out of the circle, or
/// out of its plane, it is not. That point is zero at every sample k/64, so the moved spline
/// matches the circle at all of them and departs only between two.
#[test]
fn a_spline_that_departs_from_its_circle_between_the_samples_is_not_a_circle() {
    let (r, o) = (500.0, [700.0, 200.0, 50.0]);
    let w = FRAC_1_SQRT_2;
    let quarter = spline(
        2,
        vec![
            [o[0] + r, o[1], o[2]],
            [o[0] + r, o[1] + r, o[2]],
            [o[0], o[1] + r, o[2]],
        ],
        Some(vec![1.0, w, 1.0]),
        vec![0.0, 1.0],
        vec![3, 3],
    );
    let mut circle = quarter;
    for t in [0.1, 0.101, 0.102, 0.103] {
        circle = circle.insert_knot(t, 1).unwrap();
    }
    let k = circle_of(&circle).expect("the quarter circle with knots inserted is a circle");
    assert!((k.circle.radius().mm() - r).abs() <= 1e-9 * r);
    assert_eq!(&circle.knots()[3..=6], &[0.1, 0.101, 0.102, 0.103]);
    // Point 3's basis function is the one on knots 0.1 to 0.103.
    let p = circle.points()[3];
    let out = [p[0] - o[0], p[1] - o[1]];
    let reach = fmath::hypot(out[0], out[1]);
    for (name, by) in [
        ("out of the circle", [out[0] / reach, out[1] / reach, 0.0]),
        ("out of its plane", [0.0, 0.0, 1.0]),
    ] {
        let mut points = circle.points().to_vec();
        points[3] = [p[0] + by[0], p[1] + by[1], p[2] + by[2]];
        let moved = NurbsCurve::new(
            circle.knot_vector().clone(),
            points,
            circle.weights().map(<[f64]>::to_vec),
        )
        .unwrap();
        for k in 0..=64 {
            let s = f64::from(k) / 64.0;
            let (a, b) = (
                circle.point(s, Approach::Above).unwrap(),
                moved.point(s, Approach::Above).unwrap(),
            );
            assert!(
                a.iter().zip(b).all(|(a, b)| (a - b).abs() <= 1e-12 * r),
                "{name}: sample {k}"
            );
        }
        let (a, b) = (
            circle.point(0.1015, Approach::Above).unwrap(),
            moved.point(0.1015, Approach::Above).unwrap(),
        );
        let gap: f64 = a.iter().zip(b).map(|(a, b)| (a - b) * (a - b)).sum();
        assert!(gap > 0.25, "{name}: departs between the samples");
        assert!(circle_of(&moved).is_none(), "{name}: is a circle");
    }
}

/// The pin's `a_circle_written_with_unclamped_knots_is_a_circle` (solidcore#3401): a full
/// circle written unclamped reads as its circle, a full turn; with the point at its far side
/// moved 1 mm out it is not.
#[test]
fn a_circle_written_with_unclamped_knots_is_a_circle() {
    let (r, o) = (2.0, [-3.0, -132.0, 152.7]);
    let corners = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let make = |off: f64| {
        let mut points: Vec<[f64; 3]> = corners
            .iter()
            .map(|(x, z)| [o[0] + r * x, o[1], o[2] + r * z])
            .collect();
        points[4][0] -= off;
        spline(
            2,
            points,
            Some(
                (0..9)
                    .map(|i| if i % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 })
                    .collect(),
            ),
            vec![-0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.25],
            vec![1, 2, 2, 2, 2, 2, 1],
        )
    };
    let k = circle_of(&make(0.0)).expect("the unclamped circle is a circle");
    assert!((k.circle.radius().mm() - r).abs() <= 1e-9 * r);
    assert!((k.swept.abs() - TAU).abs() <= 1e-9, "swept {}", k.swept);
    let c = k.circle.frame().origin();
    let off = [c.x - o[0], c.y - o[1], c.z - o[2]];
    assert!(off.iter().all(|d| d.abs() <= 1e-9 * r), "{c:?}");
    assert!(
        circle_of(&make(1.0)).is_none(),
        "a spline off its circle is a circle"
    );
}

/// A quarter circle run as `q = t` and as `q = t^2` (`q` the tangent of half the angle) are
/// the same arc. The first's edge is the circle's; the second stops at its start, two control
/// points there one point, and its edge stays the spline, whichever end is the stopped one.
#[test]
fn an_arc_that_stops_at_an_end_stays_its_spline() {
    let arc = |degree: usize, points: Vec<[f64; 3]>, weights: Vec<f64>| {
        let m = degree + 1;
        spline(degree, points, Some(weights), vec![0.0, 1.0], vec![m, m])
    };
    let (from, to) = ([2.0, 0.0, 0.0], [0.0, 2.0, 0.0]);
    let even = arc(2, vec![from, [2.0, 2.0, 0.0], to], vec![1.0, 1.0, 2.0]);
    let mut points = vec![from, from, [2.0, 2.0 / 3.0, 0.0], [2.0, 2.0, 0.0], to];
    let mut weights = vec![1.0, 1.0, 1.0, 1.0, 2.0];
    let stopped = arc(4, points.clone(), weights.clone());
    points.reverse();
    weights.reverse();
    let reversed = arc(4, points, weights);
    let edge = |n: &NurbsCurve<3>, ends: [[f64; 3]; 2]| {
        circle_edge(
            &Curve::Nurbs(n.clone().into()),
            ends.map(Point3::from_array),
            true,
            false,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!(matches!(edge(&even, [from, to]), Some(Curve::Circle(_))));
    for (n, ends) in [(&stopped, [from, to]), (&reversed, [to, from])] {
        let c = circle_of(n).unwrap();
        assert!((c.swept - FRAC_PI_2).abs() < 1e-12, "{}", c.swept);
        assert!(edge(n, ends).is_none());
    }
}
