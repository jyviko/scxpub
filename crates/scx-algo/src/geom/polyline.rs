// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/polyline.rs` (pin
// 08ddd4cd09, #23588), which has no upstream. Changes: points are `Point3`; the segment
// distance is [`segment_point_distance`]. Results unchanged.
//! A sampled 3-D polyline: its simplification within a tolerance (a freehand stroke; a 2-D
//! chain of segments is thinned by `scx_planar::join::simplify` instead), and places along it by
//! length ([`point_at`], [`nearest_part`], [`stop_between`]: SolidCraft's `cad_geom::polyline`,
//! PF5078).

use scx_num::vector3d::{Point3, Vec3};

use super::line::segment_point_distance;

/// The polyline thinned by Douglas and Peucker within `tol`, then retained neighbours closer
/// than `min_step` merged where the segment that replaces them stays within `tol` of every
/// original point it spans. Each pass keeps both ends, the farthest point of a closed loop
/// (one whose last point is its first), and points whose distance cannot be determined.
/// Fewer than three points, or a `tol` not positive, come back as they are (less the merges).
#[must_use]
pub fn simplify(points: &[Point3], tol: f64, min_step: f64) -> Vec<Point3> {
    if points.len() <= 2 {
        return points.to_vec();
    }
    let turn = loop_turn(points);
    let mut vertices = simplify_indices(points, tol, turn)
        .into_iter()
        .filter_map(|i| points.get(i).map(|&point| (i, point)))
        .peekable();
    let Some((mut previous_index, mut previous)) = vertices.next() else {
        return Vec::new();
    };
    let mut simplified = vec![previous];
    while let Some((index, point)) = vertices.next() {
        let can_merge = Some(index) != turn
            && min_step > 0.0
            && point.distance(previous) < min_step
            && vertices.peek().is_some_and(|&(next_index, next)| {
                points
                    .iter()
                    .take(next_index)
                    .skip(previous_index + 1)
                    .all(|&point| segment_point_distance(previous, next, point).0 <= tol)
            });
        if !can_merge {
            simplified.push(point);
            (previous_index, previous) = (index, point);
        }
    }
    simplified
}

/// The index of a closed loop's point farthest from its start, `None` for an open polyline.
fn loop_turn(points: &[Point3]) -> Option<usize> {
    let start = points
        .first()
        .filter(|start| Some(*start) == points.last())?;
    points
        .iter()
        .enumerate()
        .take(points.len() - 1)
        .skip(1)
        .max_by(|(_, a), (_, b)| a.distance(*start).total_cmp(&b.distance(*start)))
        .map(|(index, _)| index)
}

/// The indices Douglas and Peucker keep within `tol`, splitting a closed loop at `turn` first.
fn simplify_indices(points: &[Point3], tol: f64, turn: Option<usize>) -> Vec<usize> {
    let n = points.len();
    if n <= 2 || tol <= 0.0 || tol.is_nan() {
        return (0..n).collect();
    }
    let mut keep = vec![false; n];
    // A closed loop's ends coincide. Start with the two spans to its farthest point.
    let mut stack = vec![(0, n - 1)];
    if let Some((index, flag)) =
        turn.and_then(|index| keep.get_mut(index).map(|flag| (index, flag)))
    {
        *flag = true;
        stack = vec![(0, index), (index, n - 1)];
    }
    while let Some((a, b)) = stack.pop() {
        if b <= a + 1 {
            continue;
        }
        let Some((&pa, &pb)) = points.get(a).zip(points.get(b)) else {
            continue;
        };
        let mut far = (a + 1, -1.0);
        for (i, p) in points.iter().enumerate().take(b).skip(a + 1) {
            let (d, _) = segment_point_distance(pa, pb, *p);
            // A distance that is not a number keeps its point.
            let d = if d.is_nan() { f64::INFINITY } else { d };
            if d > far.1 {
                far = (i, d);
            }
        }
        if let Some(flag) = keep.get_mut(far.0).filter(|_| far.1 > tol) {
            *flag = true;
            stack.push((a, far.0));
            stack.push((far.0, b));
        }
    }
    keep.into_iter()
        .enumerate()
        .filter_map(|(index, keep)| (keep || index == 0 || index == n - 1).then_some(index))
        .collect()
}

/// The polyline's pieces from one point to the next, each with its length.
fn pieces(line: &[Point3]) -> impl Iterator<Item = (Point3, Point3, f64)> + '_ {
    line.iter()
        .zip(line.iter().skip(1))
        .map(|(a, b)| (*a, *b, a.distance(*b)))
}

/// The polyline's length, where it has one: above 0 and finite.
fn length(line: &[Point3]) -> Option<f64> {
    let total: f64 = pieces(line).map(|(_, _, l)| l).sum();
    (total > 0.0 && total.is_finite()).then_some(total)
}

/// The point the part `t` of the way along the polyline by length: its first point at 0 or less,
/// its last at 1 or more. `None` for a line of no length, or a number that is not finite.
#[must_use]
pub fn point_at(line: &[Point3], t: f64) -> Option<Point3> {
    let total = length(line)?;
    if !t.is_finite() {
        return None;
    }
    if t <= 0.0 {
        return line.first().copied();
    }
    if t >= 1.0 {
        return line.last().copied();
    }
    let goal = total * t;
    let mut before = 0.0;
    for (a, b, l) in pieces(line) {
        if l > 0.0 && before + l >= goal {
            return Some(a.lerp(b, (goal - before) / l));
        }
        before += l;
    }
    line.last().copied()
}

/// How far along the polyline its point nearest `at` lies, as a part of its length from 0 to 1:
/// the first of several as near. [`point_at`] gives that point back. `None` for a line of no
/// length, or a number that is not finite.
#[must_use]
pub fn nearest_part(line: &[Point3], at: Point3) -> Option<f64> {
    let total = length(line)?;
    let (mut before, mut best) = (0.0, None::<(f64, f64)>);
    for (a, b, l) in pieces(line) {
        if l > 0.0 {
            let (gap, part) = segment_point_distance(a, b, at);
            if !gap.is_finite() {
                return None;
            }
            if best.is_none_or(|(least, _)| gap < least) {
                best = Some((gap, before + part * l));
            }
        }
        before += l;
    }
    best.map(|(_, along)| (along / total).min(1.0))
}

/// Where a point stands beside a sampled path, in lengths along it ([`stop_between`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PathStop {
    /// The path's length.
    pub total: f64,
    /// How far along the path the sample before lies.
    pub reached: f64,
    /// Where the point stands, when it is between the two samples' planes.
    pub stop: Option<f64>,
}

/// Where the point `end` stands between samples `i - 1` and `i` of a path, `line` with its
/// direction at each sample (any length): on or past the plane square to the path at the one and
/// short of the plane at the other, read linearly between them. A guide rail that ends there says how far
/// short of the path's end it stops. At `i = 0` nothing is before: `reached` is 0.
///
/// `None` when the path is of no length, `i` is past its samples, there is not one tangent a
/// sample, or a number is not finite. A tangent of no direction has no plane, so no stop.
#[must_use]
pub fn stop_between(line: &[Point3], tangents: &[Vec3], i: usize, end: Point3) -> Option<PathStop> {
    let total = length(line)?;
    let finite = end.is_finite() && tangents.iter().all(|t| t.is_finite());
    if !finite || i >= line.len() || tangents.len() != line.len() {
        return None;
    }
    let Some(h) = i.checked_sub(1) else {
        return Some(PathStop {
            total,
            reached: 0.0,
            stop: None,
        });
    };
    let reached: f64 = pieces(line).take(h).map(|(_, _, l)| l).sum();
    let (from, to) = (*line.get(h)?, *line.get(i)?);
    let past =
        |p: Point3, k: usize| Some(end.distance_along(p, *tangents.get(k)?.length_and_unit()?.1));
    let stop = past(from, h).zip(past(to, i)).and_then(|(a, b)| {
        let between = a >= 0.0 && b < 0.0;
        between.then(|| reached + from.distance(to) * (a / (a - b)))
    });
    Some(PathStop {
        total,
        reached,
        stop,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath;

    fn v(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    /// A circle of `r` in `n` segments (closed: the last point is the first).
    fn circle(r: f64, n: u32) -> Vec<Point3> {
        (0..=n)
            .map(|i| core::f64::consts::TAU * f64::from(i % n) / f64::from(n))
            .map(|a| {
                let (sin, cos) = fmath::sin_cos(a);
                v(r * cos, r * sin, 0.0)
            })
            .collect()
    }

    #[test]
    fn a_fine_circle_keeps_only_the_points_its_tolerance_needs_and_no_point_moves_further() {
        let fine = circle(10.0, 720);
        let tol = 0.05;
        let coarse = simplify(&fine, tol, 0.0);
        assert_eq!(
            (coarse.first(), coarse.last()),
            (fine.first(), fine.last()),
            "the ends stay"
        );
        // A chord of sagitta 0.05 on r 10 spans 2 acos(1 - 0.005), about 11.5 degrees: about
        // 32 segments.
        assert!(
            (20..=64).contains(&(coarse.len() - 1)),
            "{} segments",
            coarse.len() - 1
        );
        let worst = fine
            .iter()
            .map(|p| {
                coarse
                    .windows(2)
                    .map(|w| segment_point_distance(w[0], w[1], *p).0)
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max);
        assert!(
            worst <= tol,
            "every dropped point lies within the tolerance: {worst}"
        );
    }

    #[test]
    fn straight_runs_and_short_edges_are_left_as_they_are_where_nothing_can_go() {
        let line: Vec<Point3> = (0..10).map(|i| v(f64::from(i), 0.0, 0.0)).collect();
        assert_eq!(
            simplify(&line, 0.01, 0.0),
            vec![line[0], line[9]],
            "a straight run is its two ends"
        );
        let corner = vec![v(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(1.0, 1.0, 0.0)];
        assert_eq!(
            simplify(&corner, 0.1, 0.0),
            corner,
            "a corner larger than the tolerance stays"
        );
        assert_eq!(
            simplify(&corner[..2], 5.0, 0.0),
            corner[..2],
            "a single segment stays"
        );
        assert_eq!(
            simplify(&corner, 0.0, 0.0),
            corner,
            "no tolerance, no change"
        );
        assert_eq!(
            simplify(&corner, f64::NAN, 0.0),
            corner,
            "a tolerance that is not a number changes nothing"
        );
    }

    #[test]
    fn a_closed_loop_stays_a_loop_and_points_that_are_not_numbers_are_kept() {
        let tiny = simplify(&circle(1.0, 64), 10.0, 0.0);
        assert!(
            tiny.len() >= 3 && tiny.first() == tiny.last(),
            "a loop smaller than the tolerance keeps its far point: {tiny:?}"
        );
        let odd = vec![v(0.0, 0.0, 0.0), v(f64::NAN, 0.0, 0.0), v(2.0, 0.0, 0.0)];
        assert_eq!(
            simplify(&odd, 1.0, 0.0).len(),
            3,
            "a point at no known distance is kept"
        );
    }

    #[test]
    fn consecutive_coincident_points_are_merged_at_the_requested_distance() {
        let points = [v(0.0, 0.0, 0.0), v(1e-10, 0.0, 0.0), v(1.0, 0.0, 0.0)];
        assert_eq!(simplify(&points, 0.0, 1e-9), [points[0], points[2]]);
        assert_eq!(simplify(&points, 0.0, 0.0), points);
    }

    #[test]
    fn close_corners_that_define_a_step_stay_within_the_requested_tolerance() {
        let step = [
            v(0.0, 0.0, 0.0),
            v(10.0, 0.0, 0.0),
            v(10.0, 0.09, 0.0),
            v(20.0, 0.09, 0.0),
        ];
        assert_eq!(simplify(&step, 0.001, 0.1), step);
    }

    #[test]
    fn merging_keeps_both_endpoints_and_a_closed_loops_turn() {
        let ends = [v(0.0, 0.0, 0.0), v(0.01, 0.0, 0.0)];
        assert_eq!(simplify(&ends, 1.0, 0.1), ends);
        let short_end = [ends[0], v(10.0, 0.0, 0.0), v(10.0, 0.01, 0.0)];
        assert_eq!(simplify(&short_end, 0.001, 0.1), short_end);
        let points = [ends[0], ends[1], ends[0]];
        assert_eq!(simplify(&points, 1.0, 0.1), points);
    }

    #[test]
    fn merging_checks_points_already_omitted_in_the_original_span() {
        let points = [
            v(0.0, 0.7, 0.0),
            v(1.0, -0.4, 0.0),
            v(2.0, -0.4, 0.0),
            v(3.0, -0.2, 0.0),
            v(4.0, 0.9, 0.0),
        ];
        // Points 1 and 2 are both retained. Merging them would put point 2 only 0.398 from
        // the new segment, but the already omitted point 3 is 0.612 away.
        let expected = [points[0], points[1], points[2], points[4]];
        assert_eq!(simplify(&points, 0.4, 0.0), expected);
        assert_eq!(simplify(&points, 0.4, 1.05), expected);
    }

    fn near(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-12, "{a} against {b}");
    }

    /// 40 long: 10 along x, then 30 along y.
    fn bent() -> [Point3; 3] {
        [v(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0), v(10.0, 30.0, 0.0)]
    }

    /// A drawing leader on an edge's polyline: the part of its length nearest a picked point, and
    /// the point that part of the way along it, are each other's inverse and measure by length.
    #[test]
    fn a_part_and_a_point_of_a_polyline_measure_by_length() {
        let line = bent();
        let part = nearest_part(&line, v(12.0, 10.0, 5.0)).unwrap();
        near(part, 0.5);
        near(
            point_at(&line, part).unwrap().distance(v(10.0, 10.0, 0.0)),
            0.0,
        );
        assert_eq!(nearest_part(&line, v(-5.0, 1.0, 0.0)), Some(0.0));
        assert_eq!(nearest_part(&line, v(10.0, 31.0, 0.0)), Some(1.0));
        for (t, want) in [(0.0, 0), (-3.0, 0), (0.25, 1), (1.0, 2), (2.0, 2)] {
            assert_eq!(point_at(&line, t), Some(line[want]), "{t}");
        }
        // As near the first piece as the last: the first.
        let u = [
            v(0.0, 0.0, 0.0),
            v(4.0, 0.0, 0.0),
            v(4.0, 4.0, 0.0),
            v(0.0, 4.0, 0.0),
        ];
        near(nearest_part(&u, v(1.0, 2.0, 0.0)).unwrap(), 1.0 / 12.0);
        // Points that repeat add nothing.
        let twice = [line[0], line[0], line[1], line[1], line[2], line[2]];
        assert_eq!(nearest_part(&twice, v(12.0, 10.0, 5.0)), Some(part));
        assert_eq!(point_at(&twice, 0.5), point_at(&line, 0.5));
        assert_eq!(point_at(&twice, 0.0), Some(line[0]));
    }

    /// The ends come back to the bit, and every part between comes back from its point.
    #[test]
    fn a_polyline_s_parts_come_back_from_their_points() {
        let line: Vec<Point3> = (0..=7)
            .map(|i| f64::from(i) * 0.7)
            .map(|a| {
                let (sin, cos) = fmath::sin_cos(a);
                v(30.0 * cos, 30.0 * sin, 7.0 * a)
            })
            .collect();
        assert_eq!(point_at(&line, 1.0).as_ref(), line.last());
        for k in 0..=50 {
            let t = f64::from(k) / 50.0;
            near(nearest_part(&line, point_at(&line, t).unwrap()).unwrap(), t);
        }
    }

    #[test]
    fn a_polyline_of_no_length_or_a_bad_number_has_no_place() {
        let line = bent();
        let p = v(1.0, 2.0, 3.0);
        for none in [&[][..], &[p], &[p, p]] {
            assert_eq!(point_at(none, 0.5), None);
            assert_eq!(nearest_part(none, line[0]), None);
            assert_eq!(stop_between(none, &vec![Vec3::X; none.len()], 1, p), None);
        }
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let off = v(0.0, bad, 0.0);
            assert_eq!(point_at(&line, bad), None);
            assert_eq!(nearest_part(&line, off), None);
            assert_eq!(stop_between(&line, &[Vec3::X; 3], 1, off), None);
            // A bad point anywhere in the line, past the part asked for too.
            for k in 0..3 {
                let mut broken = line;
                broken[k] = off;
                assert_eq!(point_at(&broken, 0.0), None);
                assert_eq!(nearest_part(&broken, line[0]), None);
                assert_eq!(stop_between(&broken, &[Vec3::X; 3], 1, p), None);
                let mut turned = [Vec3::X; 3];
                turned[k] = Vec3::new(0.0, bad, 0.0);
                assert_eq!(stop_between(&line, &turned, 1, p), None);
            }
        }
    }

    /// A rail that ends between two stations' planes stops between them, read linearly; before
    /// the first plane, or past the last, it has no stop.
    #[test]
    fn a_point_between_two_stations_stops_between_them() {
        let line: Vec<Point3> = (0..=10).map(|k| v(f64::from(k) * 10.0, 0.0, 0.0)).collect();
        // Directions of any length.
        let tangents = vec![Vec3::new(0.25, 0.0, 0.0); line.len()];
        let at = |i, x, y| stop_between(&line, &tangents, i, v(x, y, 0.0)).unwrap();
        let s = at(10, 99.9, 5.0);
        near(s.total, 100.0);
        near(s.reached, 90.0);
        near(s.stop.unwrap(), 99.9);
        assert_eq!(at(10, 90.0, 5.0).stop, Some(90.0), "on the first plane");
        for (i, x) in [(10, 85.0), (10, 100.0), (10, 101.0), (0, 5.0)] {
            assert_eq!(at(i, x, 0.0).stop, None, "{i} {x}");
        }
        assert_eq!(
            (at(0, 5.0, 0.0).total, at(0, 5.0, 0.0).reached),
            (100.0, 0.0)
        );
        // No such station, and a tangent short.
        assert_eq!(stop_between(&line, &tangents, 11, line[0]), None);
        assert_eq!(stop_between(&line, &tangents[1..], 5, line[0]), None);
        // A tangent of no direction has no plane.
        let mut still = tangents.clone();
        still[10] = Vec3::ZERO;
        let s = stop_between(&line, &still, 10, v(95.0, 0.0, 0.0)).unwrap();
        assert_eq!(s.stop, None);

        // Round a corner: planes across x at (10, 0) and across y at (10, 30). (13, 24) is 3 past
        // the one and 6 short of the other, a third of the 30 between them.
        let s = stop_between(&bent(), &[Vec3::X, Vec3::X, Vec3::Y], 2, v(13.0, 24.0, 0.0));
        near(s.unwrap().stop.unwrap(), 20.0);
    }
}
