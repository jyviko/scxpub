// Written for solidcorex. Apache-2.0.
//! What an end plate asks of the wall behind it (PF5076): SolidCraft's test of
//! `cad_geom::plate_samples`, and every place checked against the plate and its holes.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_frames::end_plate::{EndPlate, EndPlateError, PlateHole, WallSamples};
use scx_frames::gusset::MAX_SIZE;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn plate(x: f64, y: f64, chamfer: f64) -> EndPlate {
    EndPlate::new(Extent2d::hull([p(0.0, 0.0), p(x, y)]).unwrap(), chamfer).unwrap()
}

const ROUND: PlateHole = PlateHole {
    ends: [p2(20.0, 20.0), p2(20.0, 20.0)],
};
const SLOT: PlateHole = PlateHole {
    ends: [p2(50.0, 40.0), p2(50.0, 60.0)],
};

const fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn near(a: Point2, b: Point2) -> bool {
    a.distance(b) < 1e-12
}

#[test]
fn a_plate_asks_its_holes_then_its_grid() {
    let s = plate(100.0, 100.0, 10.0)
        .samples(&[ROUND, SLOT], 5.0, 4096)
        .unwrap();
    // 20 of slot at 5: three points between its ends, on each side.
    assert_eq!(s.holes, vec![0..17, 17..40]);
    assert_eq!(s.points[0], p(20.0, 20.0));
    assert!(near(s.points[1], p(24.95, 20.0)));
    let sides = &s.points[34..40];
    for y in [45.0, 50.0, 55.0] {
        for x in [45.05, 54.95] {
            assert!(sides.iter().any(|&q| near(q, p(x, y))), "{sides:?}");
        }
    }
    // The 6 by 6 grid less its cut corners.
    assert_eq!(s.grid, 40..40 + 36 - 4);
    assert_eq!(s.outline.len(), 8);
    assert_eq!(s.lines.len(), 8);
    assert_eq!(s.lines[0], [p(0.0, 12.5), p(100.0, 12.5)]);
    assert_eq!(
        plate(100.0, 100.0, 0.0)
            .samples(&[], 5.0, 0)
            .unwrap()
            .outline
            .len(),
        4
    );
}

/// How far `q` is from the segment between a hole's two ends.
fn from_slot(h: &PlateHole, q: Point2) -> f64 {
    let [a, b] = h.ends;
    let d = b - a;
    let t = if d.length() > 0.0 {
        ((q - a).dot(d) / d.dot(d)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    q.distance(a.lerp(b, t))
}

#[test]
fn every_place_is_in_its_hole_or_on_the_plate() {
    let slant = PlateHole {
        ends: [p(200.0, 100.0), p(260.0, 180.0)],
    };
    let holes = [ROUND, SLOT, slant];
    for (x, y, chamfer) in [(100.0, 100.0, 0.0), (900.0, 330.0, 25.0), (7.0, 500.0, 3.5)] {
        for radius in [0.02, 5.0, 11.0] {
            let WallSamples {
                points,
                holes: ranges,
                grid,
                outline,
                lines,
            } = plate(x, y, chamfer).samples(&holes, radius, 4096).unwrap();
            let inset = 0.05f64.min(radius / 2.0);
            for (h, r) in holes.iter().zip(&ranges) {
                // all but the centre lie the inset inside the edge
                for &q in &points[r.clone()][1..] {
                    assert!((from_slot(h, q) - (radius - inset)).abs() < 1e-9, "{q:?}");
                }
            }
            let on = |q: Point2| {
                let (dx, dy) = (q.x.min(x - q.x), q.y.min(y - q.y));
                dx >= 0.0 && dy >= 0.0 && dx + dy >= chamfer - 1e-9
            };
            let grid = &points[grid];
            assert!(grid.iter().chain(&outline).copied().all(on));
            assert!(lines.iter().flatten().copied().all(on));
            // Every place of the plate is within a grid cell's diagonal of a point asked about.
            let cell = fmath::hypot(
                x / (x / 20.0).ceil().clamp(1.0, 15.0),
                y / (y / 20.0).ceil().clamp(1.0, 15.0),
            );
            for q in &outline {
                assert!(grid.iter().any(|g| g.distance(*q) <= cell + chamfer));
            }
        }
    }
    // Chamfers that meet leave a diamond.
    let s = plate(80.0, 80.0, 40.0).samples(&[], 1.0, 0).unwrap();
    assert_eq!(
        s.outline,
        [p(40.0, 0.0), p(80.0, 40.0), p(40.0, 80.0), p(0.0, 40.0)]
    );
}

#[test]
fn chamfers_of_half_a_side_leave_no_sliver() {
    // The sums `x + c` and `x + side - c` round apart for most of these, by an ulp or two.
    let mut apart = 0;
    for i in 0..400 {
        let x = -700.0 + 3.7 * f64::from(i);
        let side = 30.1 + 0.7 * f64::from(i % 23);
        let c = 0.5 * side;
        apart += i32::from(x + c != x + side - c);
        for (w, h, n) in [(side, side, 4), (side, 900.3, 6), (900.3, side, 6)] {
            let bounds = Extent2d::hull([p(x, 0.3 * x), p(x + w, 0.3 * x + h)]).unwrap();
            let s = EndPlate::new(bounds, c)
                .unwrap()
                .samples(&[], 1.0, 0)
                .unwrap();
            assert_eq!(s.outline.len(), n, "{bounds:?} {c}");
            let next = s.outline.iter().cycle().skip(1);
            for (a, &b) in s.outline.iter().zip(next) {
                // the cut corners' edges are the shortest
                assert!(a.distance(b) > 1.4 * c, "{a:?} {b:?}");
            }
        }
    }
    assert!(apart > 50, "{apart}");
}

#[test]
fn the_cap_bounds_the_slots_sides() {
    let long = PlateHole {
        ends: [p(0.0, 0.0), p(9e5, 0.0)],
    };
    let one = plate(500.0, 500.0, 0.0);
    for n in [1, 3, 40, 300] {
        let holes = vec![long; n];
        let fixed = 17 * n + 256;
        for cap in [0, 300, 1000, 4096] {
            let s = one.samples(&holes, 5.0, cap).unwrap();
            assert!(s.points.len() <= cap.max(fixed), "{n} {cap}");
            assert!(s.holes.iter().all(|r| r.len() == s.holes[0].len()));
        }
    }
    // With room, no two places along a side are more than 5 apart.
    let s = one.samples(&[SLOT], 5.0, usize::MAX).unwrap();
    assert_eq!(s.holes[0].len(), 17 + 6);
}

#[test]
fn numbers_out_of_range_are_refused() {
    let square = Extent2d::hull([p(0.0, 0.0), p(100.0, 60.0)]).unwrap();
    for bad in [-1.0, 30.1, f64::NAN, f64::INFINITY] {
        let got = EndPlate::new(square, bad);
        assert!(matches!(got, Err(EndPlateError::Chamfer(_))), "{bad}");
    }
    let line = Extent2d::hull([p(0.0, 0.0), p(100.0, 0.0)]).unwrap();
    let far = Extent2d::hull([p(0.0, 0.0), p(2.0 * MAX_SIZE, 60.0)]).unwrap();
    for bounds in [line, far] {
        assert_eq!(EndPlate::new(bounds, 0.0), Err(EndPlateError::Size));
    }
    let plate = plate(100.0, 60.0, 0.0);
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        // with no hole to use it, too
        assert!(plate.samples(&[], bad, 4096).is_err(), "{bad}");
    }
    for bad in [f64::NAN, f64::INFINITY, 2.0 * MAX_SIZE] {
        for ends in [[p(bad, 0.0), p(0.0, 0.0)], [p(0.0, 0.0), p(0.0, bad)]] {
            let got = plate.samples(&[ROUND, PlateHole { ends }], 5.0, 4096);
            assert_eq!(got, Err(EndPlateError::Hole { hole: 1 }), "{bad}");
        }
    }
}
