// Written for solidcorex. Apache-2.0.
//! The points within a radius of a line or an arc (`scx_planar::buffer`): each region is a
//! checked one, and a point lies in one of them exactly where its distance to the curve, by
//! closed form, is less than the radius.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{BufferError, Place, Region, buffer};
use scx_profile::Seg2;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn regions(seg: &Seg2, radius: f64) -> Vec<Region> {
    let loose = buffer(seg, radius).unwrap();
    let checked = loose
        .iter()
        .map(|r| Region::from_loose(r, Resolution::DEFAULT).unwrap());
    checked.collect()
}

/// Every point of a grid over the buffer and round it is inside a region exactly where
/// `distance` is under `radius`; the few within 1e-4 of the edge are left out.
fn agrees(seg: &Seg2, radius: f64, distance: impl Fn(Point2) -> f64) {
    let regions = regions(seg, radius);
    for i in -40..=40 {
        for j in -40..=40 {
            let q = p(f64::from(i) * 0.251, f64::from(j) * 0.249);
            let d = distance(q);
            if (d - radius).abs() < 1e-4 {
                continue;
            }
            let mut places = regions.iter().map(|r| r.classify(q).unwrap());
            let inside = places.any(|at| at != Place::Outside);
            assert_eq!(inside, d < radius, "{q:?} is {d} from {seg:?}");
        }
    }
}

fn arc(start: f64, sweep: f64) -> Seg2 {
    Seg2::Arc {
        centre: p(1.0, -0.5),
        radius: 4.0,
        start,
        sweep,
    }
}

fn arc_distance(seg: &Seg2, q: Point2) -> f64 {
    let Seg2::Arc {
        centre,
        radius,
        start,
        sweep,
    } = *seg
    else {
        panic!("an arc")
    };
    let from = if sweep < 0.0 { start + sweep } else { start };
    let turned = ((q - centre).angle() - from).rem_euclid(TAU);
    if turned <= sweep.abs() {
        return (q.distance(centre) - radius).abs();
    }
    let ends = [seg.start().unwrap(), seg.end().unwrap()];
    ends[0].distance(q).min(ends[1].distance(q))
}

#[test]
fn a_lines_buffer_is_a_stadium() {
    let (a, b) = (p(-3.0, 1.0), p(5.0, -2.0));
    let along = b - a;
    let distance = |q: Point2| {
        let t = (q - a).dot(along) / along.length_squared();
        q.distance(a.lerp(b, t.clamp(0.0, 1.0)))
    };
    let seg = Seg2::Line { a, b };
    agrees(&seg, 1.5, distance);
    let [stadium] = regions(&seg, 1.5).try_into().unwrap();
    let area = 3.0 * along.length() + PI * 2.25;
    assert!((stadium.area() - area).abs() < 1e-12 * area);
}

/// Arcs either way round, short and long, a radius under the arc's, equal to it and over it.
#[test]
fn an_arcs_buffer_is_its_band_and_its_round_ends() {
    for radius in [1.0, 4.0, 5.0] {
        for (start, sweep) in [(0.3, 1.1), (2.0, -FRAC_PI_2), (-1.0, 4.5), (3.0, -5.5)] {
            let seg = arc(start, sweep);
            agrees(&seg, radius, |q| arc_distance(&seg, q));
        }
    }
}

/// A whole turn gives the ring between two circles, or a disc once the inner one is gone.
#[test]
fn a_circles_buffer_is_a_ring_or_a_disc() {
    for turn in [TAU, -TAU] {
        let [ring] = regions(&arc(0.7, turn), 1.0).try_into().unwrap();
        assert!((ring.area() - PI * 16.0).abs() < 1e-12);
        let [disc] = regions(&arc(0.7, turn), 4.5).try_into().unwrap();
        assert!((disc.area() - PI * 72.25).abs() < 1e-12);
    }
}

#[test]
fn a_segment_of_no_length_gives_a_disc() {
    let a = p(2.0, 3.0);
    for seg in [Seg2::Line { a, b: a }, arc(1.0, 0.0)] {
        let [disc] = regions(&seg, 2.0).try_into().unwrap();
        assert!((disc.area() - PI * 4.0).abs() < 1e-12);
    }
}

#[test]
fn what_has_no_exact_buffer_is_refused() {
    let line = |x| Seg2::Line {
        a: p(0.0, 0.0),
        b: p(x, 0.0),
    };
    for radius in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(buffer(&line(1.0), radius).err(), Some(BufferError::Radius));
    }
    for seg in [line(f64::NAN), arc(0.0, 6.3), arc(f64::NAN, 1.0)] {
        assert_eq!(buffer(&seg, 1.0).err(), Some(BufferError::Malformed));
    }
    let at = |k: f64| p(0.0, 0.0) + Vec2::new(k, k * k);
    let cubic = Seg2::Cubic {
        p0: at(0.0),
        p1: at(1.0),
        p2: at(2.0),
        p3: at(3.0),
    };
    assert_eq!(buffer(&cubic, 1.0).err(), Some(BufferError::NotLineOrArc));
}
