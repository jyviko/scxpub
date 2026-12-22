// Written for solidcorex. Apache-2.0.
//! A curve that leaves the tolerance between two places it is near the surface.

use core::f64::consts::{FRAC_PI_4, SQRT_2, TAU};

use super::super::{
    Contact, CurveSurfaceHit, OnSurface, Shape, Target, curve_on_surface, intersect_curve,
};
use crate::common::Axes;
use crate::{Cone, Surface};
use scx_curve::{Circle, Curve, Line, Parabola};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

const ZONE: f64 = 1e-6;

/// The cone of radius 0.01 at 45 degrees about z.
fn cone() -> Surface {
    let r = Length::from_mm(0.01);
    Surface::Cone(Cone::new(Frame::WORLD, r, FRAC_PI_4, Sense::Forward).unwrap())
}

/// A parabola in the plane of a generator of [`cone`]: `side rise (1 - s^2)` out from the wall
/// at `t = s a`, where it stands `(s + 1) / sqrt(2)` along the wall from the plane z = 0. It
/// meets the wall at `s = -1` and `1` alone.
fn grazing(rise: f64, side: f64) -> (Curve, f64) {
    let vertex = Point3::new(0.51 + side * rise / SQRT_2, 0.0, 0.5 - side * rise / SQRT_2);
    let bend = Vec3::new(-side, 0.0, side) / SQRT_2;
    let frame = Frame::from_axes(vertex, bend, Vec3::new(0.0, side, 0.0)).unwrap();
    let focal = Length::from_mm(1.0 / (8.0 * rise));
    let curve = Curve::Parabola(Parabola::new(frame, focal, Sense::Forward).unwrap());
    (curve, 2.0 * SQRT_2 * rise)
}

/// The same parabola from `lo` to `hi` as a quadratic NURBS curve: its ends and the meeting of
/// their tangents.
fn as_nurbs(c: &Curve, lo: f64, hi: f64) -> Curve {
    let (p, q) = (c.point(lo), c.point(hi));
    // B-spline middle point: 2 c(mid) - (p + q) / 2.
    let m = c.point(0.5 * (lo + hi));
    let mid = m + (m - p) * 0.5 + (m - q) * 0.5;
    let knots = KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).unwrap();
    let points = [p, mid, q].map(|p| [p.x, p.y, p.z]).to_vec();
    Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(knots, points, None).unwrap(),
    ))
}

fn whole() -> Extent2d {
    Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0).unwrap(),
        Extent1d::new(-0.01, 100.0).unwrap(),
    )
}

/// Where `c` over `[lo, hi]` meets [`cone`], as `(t / a, contact)`.
fn meets(c: &Curve, lo: f64, hi: f64, a: f64) -> Vec<(f64, Contact)> {
    let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
    let over = Extent1d::new(lo, hi).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    intersect_curve(c, &over, &cone(), &whole(), res, budget, stop)
        .unwrap()
        .iter()
        .map(|h| match h {
            CurveSurfaceHit::Point { t, contact, .. } => (t / a, *contact),
            CurveSurfaceHit::Overlap { .. } => panic!("{h:?}"),
        })
        .collect()
}

/// The parabola that rises `1.05` of the tolerance off the wall between two crossings of it
/// (t2 1222sF) meets it twice; at `0.95` it is within the tolerance throughout and touches it
/// once. Out from the wall and in, as a parabola and as its NURBS twin.
#[test]
fn a_rise_past_the_tolerance_between_two_near_places_parts_the_run() {
    for side in [1.0, -1.0] {
        for (rise, parted) in [(1.05 * ZONE, true), (0.95 * ZONE, false)] {
            let (curve, a) = grazing(rise, side);
            let (lo, hi) = (-a, 7.0 * a);
            for c in [curve.clone(), as_nurbs(&curve, lo, hi)] {
                // The middle of the rise, by hand.
                let top = c.point(0.0);
                let off = (top.x - top.z - 0.01) / SQRT_2;
                assert!((off - side * rise).abs() < 1e-3 * ZONE, "{off}");
                let hits = meets(&c, lo, hi, a);
                if parted {
                    let [(s0, _), (s1, second)] = hits.as_slice() else {
                        panic!("{side} {rise}: {hits:?}");
                    };
                    assert!((s0 + 1.0).abs() < 1e-3 && (s1 - 1.0).abs() < 1e-3);
                    assert_eq!(*second, Contact::Crossing);
                } else {
                    assert_eq!(hits.len(), 1, "{side} {rise}: {hits:?}");
                    assert_eq!(hits.first().map(|h| h.1), Some(Contact::Tangent));
                }
            }
        }
    }
}

/// From one crossing to the other the parabola has every root, turn and end within the
/// tolerance, and lies on the cone only where its rise is.
#[test]
fn a_curve_near_at_every_event_lies_on_the_cone_only_within_the_tolerance() {
    let res = Resolution::new(Length::from_mm(ZONE)).unwrap();
    for (rise, lies) in [(1.05 * ZONE, false), (0.95 * ZONE, true)] {
        let (curve, a) = grazing(rise, 1.0);
        for c in [curve.clone(), as_nurbs(&curve, -a, a)] {
            let over = Extent1d::new(-a, a).unwrap();
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let on = curve_on_surface(&c, &over, &cone(), &whole(), res, budget, stop).unwrap();
            let is = !matches!(on, OnSurface::Leaves(_));
            assert_eq!(is, lies, "{rise}: {on:?}");
        }
    }
}

/// A spent budget and a stop end the search.
#[test]
fn the_search_is_charged_and_polled() {
    let (c, a) = grazing(1.05 * ZONE, 1.0);
    let target = Target::of(&cone()).unwrap();
    let ends = [-a, a / 3.0];
    let read = |budget: &mut Budget, stop: &Stop| {
        super::stray(&c, &target, ends, ZONE, budget, stop).map(|t| t.is_some())
    };
    assert_eq!(read(&mut Budget::unlimited(), &Stop::new()), Ok(true));
    assert!(read(&mut Budget::new(0), &Stop::new()).is_err());
    let stop = Stop::new();
    stop.set();
    assert!(read(&mut Budget::unlimited(), &stop).is_err());
}

/// The bound holds the distance at every place of a piece, on every shape whose equation is no
/// function of the distance: lines and circles through each, with `|F|`'s size read from the
/// same places.
#[test]
fn the_bound_holds_the_distance_on_every_shape() {
    let shapes = [
        Shape::Cone {
            r: 0.01,
            k: 1.0,
            dz: 1.0,
        },
        Shape::Cone {
            r: 2.0,
            k: -0.3,
            dz: 1.0,
        },
        Shape::Torus {
            big: 3.0,
            small: 1.0,
        },
        Shape::Torus {
            big: 1.0,
            small: 1.5,
        },
        Shape::Hyperboloid {
            r: 0.5,
            c: 0.8,
            dy: 0.8,
            dz: 1.0,
            v0: 0.0,
        },
        Shape::Oblique {
            r: 1.0,
            a: 0.7,
            b: -0.4,
            dz: 1.0,
        },
    ];
    let mut curves = Vec::new();
    for i in 0..12 {
        let x = f64::from(i);
        let from = Point3::new(
            fmath::sin(1.7 * x) * 3.0,
            fmath::cos(2.3 * x) * 2.0,
            fmath::sin(0.9 * x),
        );
        let along = Vec3::new(
            fmath::cos(3.1 * x),
            fmath::sin(1.3 * x),
            0.4 + fmath::cos(0.7 * x),
        );
        curves.push(Curve::Line(Line::new(from, along).unwrap()));
        let frame = Frame::new(from, along, Vec3::new(0.2, 1.0, 0.3)).unwrap();
        let r = Length::from_mm(0.5 + 0.2 * x);
        curves.push(Curve::Circle(
            Circle::new(frame, r, Sense::Forward).unwrap(),
        ));
    }
    let mut bounded = 0;
    for shape in shapes {
        let target = Target {
            axes: Axes::new(&Frame::WORLD, Sense::Forward),
            shape,
        };
        for c in &curves {
            for (parts, i) in [4, 64].iter().flat_map(|n| (0..*n).map(move |i| (*n, i))) {
                let (a, w) = (
                    TAU * f64::from(i) / f64::from(parts),
                    TAU / f64::from(parts),
                );
                let places: Vec<f64> = (0..=16).map(|k| a + w * f64::from(k) / 16.0).collect();
                let size = places
                    .iter()
                    .map(|&t| target.size_at(c, t))
                    .fold(0.0, f64::max);
                let far = places
                    .iter()
                    .map(|&t| target.distance(target.axes.local(c.point(t))))
                    .fold(0.0, f64::max);
                let most = target.within_over(c, [a, a + w], size * (1.0 + 1e-12));
                assert!(far <= most * (1.0 + 1e-9) + 1e-12, "{shape:?} {far} {most}");
                bounded += i32::from(most.is_finite());
            }
        }
    }
    assert!(bounded > 6000, "{bounded}");
}
