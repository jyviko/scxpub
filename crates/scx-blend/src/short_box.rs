// Written for solidcorex. Apache-2.0.
//! Whether the box that takes a wall away for a blend ([`crate::round_into_wall`]) is clear of the
//! foot of another wall, and the box cut short of that foot where it is not (row PF6714).
//!
//! Both are read on the whole foot. It is covered by [`Stretch`]es, each the chord of a piece of it
//! grown by a bound on how far the piece leaves the chord, so a foot that dips into the box
//! between two of its points is not passed over. What the cover leaves unclear is not clear.
//!
//! Where things lie along a direction is enclosed ([`along`]), measured from a point nearby, and
//! the cut is checked on the corners it returns: far from the origin a corner rounds to a step
//! of its own coordinates, which can be the foot's own place.

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_planar::Segment;

/// The least number of stretches a foot is covered by. Any number holds the foot; a stretch's
/// growth falls with the square of its length.
const STRETCHES: usize = 16;

/// The hull of `points` grown by `radius`.
#[derive(Debug, Clone)]
pub(crate) struct Stretch {
    points: Vec<Point2>,
    radius: f64,
}

/// How far `p` lies along `n` from `from`, enclosed.
fn along(p: Point2, n: Vec2, from: Point2) -> Ivl {
    let part = |p: f64, from: f64, n: f64| (Ivl::from(p) - Ivl::from(from)) * Ivl::from(n);
    part(p.x, from.x, n.x) + part(p.y, from.y, n.y)
}

impl Stretch {
    /// What holds `piece`; `None` for a kind [`spread`] does not know.
    fn of(piece: &Segment) -> Option<Self> {
        let (mut points, mut radius) = (Vec::new(), 0.0_f64);
        spread(piece, &mut |p, r| {
            points.push(p);
            radius = radius.max(r);
        })
        .then_some(Self { points, radius })
    }

    /// Bounds on the least and greatest of it along `n`, from `from`.
    fn along(&self, n: Vec2, from: Point2) -> [f64; 2] {
        self.points
            .iter()
            .map(|&p| {
                let at = along(p, n, from);
                let grown = |by: f64| at + Ivl::from(by);
                [grown(-self.radius).lo, grown(self.radius).hi]
            })
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], [a, b]| {
                [lo.min(a), hi.max(b)]
            })
    }

    /// How far apart the two are, or less: below zero where they may meet. The hulls' distance is
    /// along a normal of a side of one of them or from a corner to a corner, so the greatest gap
    /// along those is that distance.
    fn apart(&self, other: &Self) -> f64 {
        let sides = |s: &Self| {
            let mut out = Vec::new();
            for (i, a) in s.points.iter().enumerate() {
                for b in s.points.iter().skip(i + 1) {
                    out.push(Vec2::new(b.y - a.y, a.x - b.x));
                }
            }
            out
        };
        let mut ways = sides(self);
        ways.extend(sides(other));
        for a in &self.points {
            ways.extend(other.points.iter().map(|b| *b - *a));
        }
        let Some(&from) = self.points.first() else {
            return f64::NEG_INFINITY;
        };
        ways.into_iter()
            .filter_map(|n| n.normalized().map(Vec2::from))
            .map(|n| {
                let ([a0, a1], [b0, b1]) = (self.along(n, from), other.along(n, from));
                (a0 - b1).max(b0 - a1)
            })
            .fold(f64::NEG_INFINITY, f64::max)
    }
}

/// `v` seen in `frame`, along its x and its y, enclosed.
fn seen_over(frame: &Frame, v: Vec3<Ivl>) -> [Ivl; 2] {
    [frame.x(), frame.y()].map(|n| {
        let n = Vec3::from(n);
        v.x * Ivl::from(n.x) + v.y * Ivl::from(n.y) + v.z * Ivl::from(n.z)
    })
}

/// A point of the box `at` and how far from it the box reaches, or more.
fn middle([x, y]: [Ivl; 2]) -> (Point2, f64) {
    let p = Point2::new(x.mid(), y.mid());
    let reach = |i: Ivl, m: f64| (i - Ivl::from(m)).mag();
    (p, norm3_upper([reach(x, p.x), reach(y, p.y), 0.0]))
}

/// The foot of a wall, `curve` over `interval`, seen in `frame`, whole. Over a piece `h` long in
/// the parameter, the curve's derivative within `r` of one value, the curve is within `r h / 2`
/// of its chord. Each end is enclosed from the frame's origin, so a line's or a circle's carries
/// the roundings of its distance from there; what its box leaves open is in the stretch's
/// radius, with the bend's. `None` where either is not bounded.
pub(crate) fn stretches(curve: &Curve, interval: Extent1d, frame: &Frame) -> Option<Vec<Stretch>> {
    let (lo, hi) = (interval.min(), interval.max());
    let mut cuts = vec![lo];
    if let Curve::Nurbs(c) = curve {
        // a corner of the curve lies at a knot
        cuts.extend(c.knots().iter().copied().filter(|&k| k > lo && k < hi));
    }
    cuts.push(hi);
    cuts.dedup();
    let each = STRETCHES.div_ceil(cuts.len().saturating_sub(1).max(1));
    let mut out = Vec::new();
    for w in cuts.windows(2) {
        let &[from, to] = w else {
            continue;
        };
        let at = |i: usize| {
            if i == each {
                to
            } else {
                from + (to - from) * (i as f64 / each as f64)
            }
        };
        for i in 0..each {
            let (a, b) = (at(i), at(i + 1));
            if a >= b {
                continue;
            }
            let [d] = curve.enclose_jet_over(a, b).d;
            let (_, spread) = middle(seen_over(frame, d));
            let bend = Ivl::from(0.5) * (Ivl::from(b) - Ivl::from(a)) * Ivl::from(spread);
            let ends = [a, b].map(|t| {
                middle(seen_over(
                    frame,
                    curve.point_about(Ivl::from(t), frame.origin()),
                ))
            });
            let off = ends.iter().map(|&(_, off)| off).fold(0.0, f64::max);
            let radius = (bend + Ivl::from(off)).hi;
            if !radius.is_finite() {
                return None;
            }
            out.push(Stretch {
                points: ends.map(|(p, _)| p).to_vec(),
                radius,
            });
        }
    }
    (!out.is_empty()).then_some(out)
}

/// Whether `foot` is outside the outline `region` by more than `tolerance`, all of it: no
/// stretch comes that near the outline, and a point of it is outside. `false` where unclear.
pub(crate) fn clear_of(region: &[Segment], foot: &[Stretch], tolerance: f64) -> bool {
    let Some(sides) = region
        .iter()
        .map(Stretch::of)
        .collect::<Option<Vec<Stretch>>>()
    else {
        return false;
    };
    foot.iter()
        .all(|f| sides.iter().all(|s| f.apart(s) > tolerance))
        && foot
            .first()
            .and_then(|f| f.points.first())
            .is_some_and(|&p| scx_planar::loop_winding(region, p) == Some(0))
}

/// The outline `region`, of lines, cut off half way between the run `pieces` and the foot `foot` of
/// another wall, square to that foot's chord or to `way`, whichever leaves more room. `None`
/// where neither tells the two apart by more than `tolerance`, the cut leaves no one outline, or
/// its corners as they are written are not proved short of the foot and past the run.
pub(crate) fn short_of(
    region: &[Segment],
    pieces: &[Segment],
    foot: &[Stretch],
    way: Vec2,
    tolerance: f64,
) -> Option<Vec<Segment>> {
    if !region.iter().all(|s| matches!(s, Segment::Line { .. })) {
        return None;
    }
    let run = pieces
        .iter()
        .map(Stretch::of)
        .collect::<Option<Vec<Stretch>>>()?;
    let chord = *foot.last()?.points.last()? - *foot.first()?.points.first()?;
    let from = pieces.first()?.start();
    // the room, its direction, and how far the run and the foot reach along it
    let mut best: Option<(f64, Vec2, [f64; 2])> = None;
    for n in [Vec2::new(chord.y, -chord.x), way] {
        let Some(n) = n.normalized().map(Vec2::from) else {
            continue;
        };
        for n in [n, -n] {
            let run = run
                .iter()
                .map(|s| s.along(n, from)[1])
                .fold(f64::NEG_INFINITY, f64::max);
            let foot = foot
                .iter()
                .map(|s| s.along(n, from)[0])
                .fold(f64::INFINITY, f64::min);
            if best.is_none_or(|(room, ..)| foot - run > room) {
                best = Some((foot - run, n, [run, foot]));
            }
        }
    }
    let (_, n, [run, foot]) = best.filter(|&(room, ..)| room > tolerance)?;
    let at = 0.5 * (run + foot);
    let past = |p: Point2| (p - from).dot(n) - at;
    let mut kept: Vec<Point2> = Vec::new();
    let mut crossed = 0;
    for side in region {
        let (p, q) = (side.start(), side.end());
        let (a, b) = (past(p), past(q));
        if a <= 0.0 {
            kept.push(p);
        }
        if (a <= 0.0) != (b <= 0.0) {
            crossed += 1;
        }
        if (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0) {
            let cut = p + (q - p) * (a / (a - b));
            if along(cut, n, from).lo <= run {
                return None;
            }
            kept.push(cut);
        }
    }
    // the outline is within its corners' hull, so short of the foot where they are
    if kept.iter().any(|&p| along(p, n, from).hi >= foot) {
        return None;
    }
    (kept.len() > 2 && crossed <= 2).then(|| {
        let next = kept.iter().cycle().skip(1);
        kept.iter()
            .zip(next)
            .map(|(&p, &q)| Segment::line(p, q))
            .collect()
    })
}

/// Points of `piece`'s plane with radii, each to `take`, that together hold it: an arc's circle, a
/// spline's control points. `false` for a kind it does not know.
pub(crate) fn spread(piece: &Segment, take: &mut impl FnMut(Point2, f64)) -> bool {
    match *piece {
        Segment::Line { start, end } => {
            take(start, 0.0);
            take(end, 0.0);
        }
        Segment::Arc { centre, start, .. } => take(centre, start.distance(centre)),
        Segment::Circle { centre, radius, .. } => take(centre, radius),
        // within its control points' box
        Segment::Cubic { start, c1, c2, end } => {
            for p in [start, c1, c2, end] {
                take(p, 0.0);
            }
        }
        Segment::Conic {
            start, apex, end, ..
        } => {
            for p in [start, apex, end] {
                take(p, 0.0);
            }
        }
        Segment::Bezier(ref b) => {
            for &p in b.controls() {
                take(p, 0.0);
            }
        }
        // within its larger axis's circle
        Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } => take(centre, major.length() * ratio.max(1.0)),
        _ => return false,
    }
    true
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::{Stretch, clear_of, short_of, stretches};
    use scx_curve::{Circle, Curve, Line};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_planar::Segment;

    const TOL: f64 = 1e-5;

    fn flat() -> Frame {
        Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    fn line(a: [f64; 2], b: [f64; 2]) -> Vec<Stretch> {
        let [a, b] = [a, b].map(|[x, y]| Point3::new(x, y, 0.0));
        let l = Line::through(a, b).unwrap();
        stretches(&Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap(), &flat()).unwrap()
    }

    fn rect(x: [f64; 2], y: [f64; 2]) -> Vec<Segment> {
        let [a, b, c, d] = [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]]
            .map(|[x, y]| Point2::new(x, y));
        [[a, b], [b, c], [c, d], [d, a]]
            .map(|[p, q]| Segment::line(p, q))
            .to_vec()
    }

    /// t2's 1222fP: the foot from (-1, 0) to (31, 0) runs through a box 0.6 wide between two of its
    /// 17 points; and one that leaves the box and comes back into it further on.
    #[test]
    fn a_foot_through_a_box_between_its_points_is_not_clear_of_it() {
        let foot = line([-1.0, 0.0], [31.0, 0.0]);
        assert!(!clear_of(&rect([0.2, 0.8], [-1.0, 1.0]), &foot, TOL));
        assert!(!clear_of(&rect([-2.0, 32.0], [-1.0, 1.0]), &foot, TOL));
        assert!(!clear_of(&rect([0.2, 0.8], [-1.0, 0.0]), &foot, TOL));
        assert!(clear_of(&rect([0.2, 0.8], [0.001, 1.0]), &foot, TOL));
        assert!(clear_of(&rect([31.001, 32.0], [-1.0, 1.0]), &foot, TOL));
        // past a corner of the box, off every side of it by less than the two are apart
        let past = line([2.0, 0.0], [0.0, 2.0]);
        assert!(clear_of(&rect([0.0, 0.999], [0.0, 0.999]), &past, TOL));
        assert!(!clear_of(&rect([0.0, 1.001], [0.0, 1.001]), &past, TOL));
    }

    /// t2's 1222fP: a foot at x 20 at each of its 17 points and at 16 half way between the first
    /// two. The box of a run that ends at x 15 is cut short of 16, not at 17.5.
    #[test]
    fn a_box_is_cut_short_of_a_foot_s_nearest_point() {
        // straight between its points at 0, 1/32, 1/16 and on by sixteenths
        let mut at = vec![0.0, 1.0 / 32.0];
        at.extend((1..=16).map(|i| f64::from(i) / 16.0));
        let points = at
            .iter()
            .map(|&t| [if t == 1.0 / 32.0 { 16.0 } else { 20.0 }, 10.0 * t, 0.0])
            .collect();
        let mut knots = vec![0.0];
        knots.extend(&at);
        knots.push(1.0);
        let c = NurbsCurve::<3>::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let foot = stretches(
            &Curve::Nurbs(std::sync::Arc::new(c)),
            Extent1d::new(0.0, 1.0).unwrap(),
            &flat(),
        )
        .unwrap();
        let run = rect([5.0, 15.0], [1.0, 9.0]);
        let region = rect([-4.0, 24.0], [-8.0, 18.0]);
        assert!(!clear_of(&region, &foot, TOL));
        let cut = short_of(&region, &run, &foot, Vec2::new(20.0, 0.0), TOL).unwrap();
        let reach = cut.iter().map(|s| s.start().x).fold(0.0, f64::max);
        assert!((reach - 15.5).abs() < 1e-9, "{reach}");
        assert!(clear_of(&cut, &foot, TOL));
        // a run that reaches past the nearest point is not told apart from it
        let run = rect([5.0, 16.5], [-4.0, 14.0]);
        assert!(short_of(&region, &run, &foot, Vec2::new(20.0, 0.0), TOL).is_none());
    }

    /// t2's 1222gK: at 2^37, where a coordinate's step is 2^-15, a run and a foot one step apart
    /// leave no place between them for a corner, though the step is more than the tolerance.
    /// With 1 between them there, the cut is half way, as it is near the origin.
    #[test]
    fn a_cut_that_rounds_onto_the_foot_is_not_made() {
        let (far, step) = (
            scx_num::fmath::powi(2.0, 37),
            scx_num::fmath::powi(2.0, -15),
        );
        assert!(step > TOL && far + step > far && far + 0.5 * step == far);
        let way = Vec2::new(1.0, 0.0);
        let cut = |base: f64, run: f64, foot: f64| {
            let foot = [Stretch {
                points: [-4.0, 4.0].map(|y| Point2::new(foot, y)).to_vec(),
                radius: 0.0,
            }];
            let run = [Segment::line(Point2::new(run, -1.0), Point2::new(run, 1.0))];
            let region = rect([base - 4.0, base + 4.0], [-2.0, 2.0]);
            assert!(!clear_of(&region, &foot, TOL));
            let cut = short_of(&region, &run, &foot, way, TOL)?;
            assert!(clear_of(&cut, &foot, TOL));
            Some(cut.iter().map(|s| s.start().x).fold(base - 4.0, f64::max))
        };
        assert_eq!(cut(far, far + step, far + 2.0 * step), None);
        // two steps leave one place between
        assert_eq!(cut(far, far, far + 2.0 * step), Some(far + step));
        for base in [0.0, far, -far] {
            assert_eq!(cut(base, base + 1.0, base + 2.0), Some(base + 1.5));
        }
    }

    /// Where a curve is at a parameter.
    type At = fn(f64) -> [f64; 2];

    /// [`flat`] with its origin at `o`.
    fn flat_at(o: Point3) -> Frame {
        Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
    }

    /// t2's 1222hG: a line from the frame's origin, its foot from 0.000017 along it, crosses a run
    /// that ends at 0.000018. At 2^37, where a coordinate's step is 2^-15, the foot's start written
    /// in the part's coordinates is 0.0000305 from the origin, and the run passed for clear of it.
    #[test]
    fn a_foot_far_out_is_covered_where_it_is() {
        let far = scx_num::fmath::powi(2.0, 37);
        for base in [0.0, far, -far] {
            let o = Point3::new(base, 0.0, 0.0);
            let l = Curve::Line(Line::new(o, Vec3::new(1.0, 0.0, 0.0)).unwrap());
            let on = Extent1d::new(0.000_017, 2.0).unwrap();
            let foot = stretches(&l, on, &flat_at(o)).unwrap();
            let run = rect([-4.0, 0.000_018], [-2.0, 2.0]);
            assert!(!clear_of(&run, &foot, TOL), "at {base}");
            let region = rect([-4.0, 4.0], [-2.0, 2.0]);
            let end = [Segment::line(
                Point2::new(0.000_018, -1.0),
                Point2::new(0.000_018, 1.0),
            )];
            let cut = short_of(&region, &end, &foot, Vec2::new(1.0, 0.0), TOL);
            assert!(cut.is_none(), "at {base}: {cut:?}");
            // and a run that ends well short of it is clear, or cut half way
            let clear = rect([-4.0, -1.0], [-2.0, 2.0]);
            assert!(clear_of(&clear, &foot, TOL), "at {base}");
            let end = [Segment::line(
                Point2::new(-1.0, -1.0),
                Point2::new(-1.0, 1.0),
            )];
            let cut = short_of(&region, &end, &foot, Vec2::new(1.0, 0.0), TOL).unwrap();
            let reach = cut.iter().map(|s| s.start().x).fold(-4.0, f64::max);
            assert!((reach + 0.499_991_5).abs() < 1e-9, "at {base}: {reach}");
        }
    }

    /// Each end of each stretch holds the curve's own point there: a circle's about its centre
    /// (known without the centre's coordinates), and a net's far out, whose points are exact in
    /// the part's coordinates and its places between them are not.
    #[test]
    fn a_curved_foot_far_out_is_covered_where_it_is() {
        let far = scx_num::fmath::powi(2.0, 37);
        for base in [0.0, far, -far] {
            let o = Point3::new(base, base, 0.0);
            let circle = Circle::new(flat_at(o), Length::from_mm(1.0), Sense::Forward).unwrap();
            let net = NurbsCurve::<3>::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                vec![[base, base, 0.0], [base + 1.0, base + 3.0, 0.0]],
                None,
            )
            .unwrap();
            // over so short a range that the bend adds nothing to speak of
            let end = 1e-3;
            let feet: [(Curve, At); 2] = [
                (Curve::Circle(circle), |t| {
                    [scx_num::fmath::cos(t), scx_num::fmath::sin(t)]
                }),
                (Curve::Nurbs(std::sync::Arc::new(net)), |t| [t, 3.0 * t]),
            ];
            for (curve, at) in feet {
                let on = Extent1d::new(0.0, end).unwrap();
                let foot = stretches(&curve, on, &flat_at(o)).unwrap();
                for (i, s) in foot.iter().enumerate() {
                    for (k, p) in s.points.iter().enumerate() {
                        let [x, y] = at(end * (i + k) as f64 / foot.len() as f64);
                        let off = p.distance(Point2::new(x, y));
                        assert!(
                            off <= s.radius + 1e-14,
                            "at {base}: {off} past {}",
                            s.radius
                        );
                    }
                }
            }
        }
    }
}
