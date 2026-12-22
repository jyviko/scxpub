// Written for solidcorex. Apache-2.0.
//! A loose segment as chords ([`Segment::polyline`]).

use core::f64::consts::TAU;

use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_profile::Seg2;

/// How near a whole turn (radians) an arc's sweep is one: its two ends are then one point.
const WHOLE_TURN: f64 = 1e-9;

/// Points along `seg`, both ends included, whose chords keep within `tol` of it: a line's two
/// ends, or [`Segment::polyline`]'s. `None` for a curve that is not one (a number not finite, a
/// conic's weight not above
/// [`MIN_CONIC_WEIGHT`](scx_planar::MIN_CONIC_WEIGHT)) or a `tol` not above 0.
pub(crate) fn chords(seg: &Seg2, tol: f64) -> Option<Vec<Point2>> {
    let held = match *seg {
        Seg2::Line { a, b } => return Some(vec![a, b]),
        Seg2::Arc {
            centre,
            radius,
            sweep,
            ..
        } => {
            let (from, to) = (seg.start()?, seg.end()?);
            let sense = if sweep >= 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            if sweep.abs() >= TAU - WHOLE_TURN {
                Segment::circle_seamed_at(centre, radius, from, sense)?
            } else {
                Segment::arc(centre, from, to, sense)
            }
        }
        Seg2::Cubic { p0, p1, p2, p3 } => bezier(&[p0, p1, p2, p3])?,
        // Its rational form: `Segment::conic` can take one whose three points are in line for an
        // ellipse that runs past its ends.
        Seg2::Conic { a, apex, b, .. } if a == apex && a == b => return Some(vec![a, b]),
        Seg2::Conic { a, apex, b, w: 1.0 } => bezier(&[a, apex, b])?,
        Seg2::Conic { a, apex, b, w } => Segment::rational(a, apex, b, w)?,
        Seg2::Bezier(ref b) => bezier(b.controls())?,
    };
    held.polyline(tol)
}

/// The Bezier curve of `controls` as the one [`Segment`] kind that holds its degree: up to 3 a
/// cubic, a lower degree raised to it.
fn bezier(controls: &[Point2]) -> Option<Segment> {
    if !controls.iter().all(|p| p.is_finite()) {
        return None;
    }
    let cubic = |start, c1, c2, end| Some(Segment::Cubic { start, c1, c2, end });
    match *controls {
        [a, b] => cubic(a, a.lerp(b, 1.0 / 3.0), a.lerp(b, 2.0 / 3.0), b),
        [a, q, b] => cubic(a, a.lerp(q, 2.0 / 3.0), b.lerp(q, 2.0 / 3.0), b),
        [a, p, q, b] => cubic(a, p, q, b),
        _ => Segment::bezier(controls),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_profile::Bezier;

    /// `t^2` from 0 to 2 as a Bezier of each degree, and the arcs either way round: every chord's
    /// ends are on the curve, and its middle within the tolerance.
    #[test]
    fn a_curve_of_every_kind_is_followed() {
        let p = Point2::new;
        let quadratic = [p(0.0, 0.0), p(1.0, 0.0), p(2.0, 4.0)];
        let raised = |q: &[Point2]| -> Vec<Point2> {
            let n = q.len();
            let at = |i: usize| q.get(i).copied();
            #[allow(clippy::cast_precision_loss, reason = "a degree")]
            let mix = |i: usize| match (i.checked_sub(1).and_then(at), at(i)) {
                (Some(a), Some(b)) => b.lerp(a, i as f64 / n as f64),
                (a, b) => a.or(b).unwrap(),
            };
            (0..=n).map(mix).collect()
        };
        let cubic = raised(&quadratic);
        let quartic = raised(&cubic);
        let of = |q: &[Point2]| Seg2::Bezier(Bezier::new(q).unwrap());
        let loose = Seg2::Cubic {
            p0: cubic[0],
            p1: cubic[1],
            p2: cubic[2],
            p3: cubic[3],
        };
        let conic = Seg2::Conic {
            a: quadratic[0],
            apex: quadratic[1],
            b: quadratic[2],
            w: 1.0,
        };
        for curve in [of(&quadratic), of(&cubic), of(&quartic), loose, conic] {
            let points = chords(&curve, 1e-3).unwrap();
            assert!(points.len() > 10);
            assert_eq!(
                (points[0], points[points.len() - 1]),
                (p(0.0, 0.0), p(2.0, 4.0))
            );
            for w in points.windows(2) {
                assert!((w[1].y - w[1].x * w[1].x).abs() < 1e-12);
                let middle = w[0].midpoint(w[1]);
                assert!((middle.y - middle.x * middle.x).abs() < 5e-3);
            }
        }
        let straight = chords(&of(&[p(0.0, 0.0), p(3.0, 6.0)]), 1e-3).unwrap();
        assert!(straight.iter().all(|q| (q.y - 2.0 * q.x).abs() < 1e-12));
        assert_eq!(straight.last(), Some(&p(3.0, 6.0)));
        // A conic whose control point is on its end runs straight there, and no further.
        let (a, b) = (
            p(279.605_342_235_579_2, 38.307_462_419_780_99),
            p(100.0, 50.0),
        );
        for w in [0.5, 1.0, 2.0] {
            let flat = Seg2::Conic { a, apex: b, b, w };
            let points = chords(&flat, 1e-2).unwrap();
            assert!(points.iter().all(|q| (100.0..=a.x).contains(&q.x)), "{w}");
            assert!(points.windows(2).all(|q| q[1].x <= q[0].x), "{w}");
        }
        let lost = Seg2::Cubic {
            p0: p(0.0, 0.0),
            p1: p(f64::NAN, 0.0),
            p2: p(1.0, 0.0),
            p3: p(1.0, 1.0),
        };
        assert_eq!(chords(&lost, 1e-3), None);
    }
}
