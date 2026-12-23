// Written for solidcorex. Apache-2.0.
//! Whether two curves are proved apart by their heights along an axis (row `PF7062`).

use scx_curve::Curve;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::Vec3;

/// Whether `curves`, each whole, are proved more than `within` apart by their heights along
/// `axis`, every step rounded outward. `false` where the heights overlap or come that near, and
/// where a curve's are not read.
pub(super) fn apart(curves: [&Curve; 2], axis: Vec3, within: f64) -> bool {
    let k = axis.to_array();
    let [Some(a), Some(b)] = curves.map(|c| heights(c, k)) else {
        return false;
    };
    // a height changes by at most the axis's length over a unit of distance
    let least = Ivl::from(within).mul_ulp(Ivl::from(norm3_upper(k)));
    let clear = |low: Ivl, high: Ivl| Ivl::from(high.lo).sub_ulp(Ivl::from(low.hi)).lo > least.hi;
    least.is_finite() && within >= 0.0 && (clear(a, b) || clear(b, a))
}

/// The heights along `axis` a curve is held between: a NURBS curve by the quotients it is
/// evaluated from, its stored homogeneous points over its weights (its control points are those
/// only up to a rounding, a large one where a weight is subnormal), the weights being above 0;
/// a circle by its frame's own two vectors. `None` for another curve, or heights not finite.
fn heights(curve: &Curve, axis: [f64; 3]) -> Option<Ivl> {
    let dot = |p: [Ivl; 3]| {
        p.into_iter()
            .zip(axis)
            .fold(Ivl::from(0.0), |s, (x, a)| s.add_ulp(x.mul_ulp(a.into())))
    };
    let all = match curve {
        Curve::Nurbs(n) => {
            let mut all: Option<Ivl> = None;
            let mut take = |p: [Ivl; 3]| {
                let h = dot(p);
                all = Some(all.map_or(h, |a| a.hull(h)));
                h.is_finite()
            };
            let read = match (n.weighted_points(), n.weights()) {
                (Some(points), Some(weights)) => points
                    .iter()
                    .zip(weights)
                    .all(|(p, &w)| w > 0.0 && take(p.map(|x| Ivl::from(x).div_ulp(w.into())))),
                _ => n.points().iter().all(|p| take(p.map(Ivl::from))),
            };
            all.filter(|_| read)?
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let along = |v: Vec3| dot(v.to_array().map(Ivl::from));
            let [x, y] = [f.x(), f.y()].map(|v| along(Vec3::from(v)));
            let lean = x.mul_ulp(x).add_ulp(y.mul_ulp(y)).sqrt_ulp();
            let r = lean.mul_ulp(c.radius().mm().into()).hi;
            let o = f.origin();
            dot([o.x, o.y, o.z].map(Ivl::from)).add_ulp(Ivl::new(-r, r))
        }
        _ => return None,
    };
    all.is_finite().then_some(all)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::Circle;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    const TOL: f64 = 1e-5;

    fn segment(ends: [[f64; 3]; 2], weights: Option<[f64; 2]>) -> Curve {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let weights = weights.map(|w| w.to_vec());
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, ends.to_vec(), weights).unwrap(),
        ))
    }

    fn both_ways(a: &Curve, b: &Curve, within: f64) -> bool {
        let one = apart([a, b], Vec3::Z, within);
        assert_eq!(one, apart([b, a], Vec3::Z, within));
        one
    }

    /// At the weight 2^-1060 (2^14 of the least subnormal) the stored product 1.00003 w rounds to w: the curve runs at height
    /// 1, where it crosses the rail, and not at its control points' 1.00003.
    #[test]
    fn a_crossing_the_control_points_hide_is_not_cleared() {
        let w = f64::from_bits(1 << 14);
        let line = segment([[-1.0, 0.0, 1.00003], [1.0, 0.0, 1.00003]], Some([w; 2]));
        let rail = segment([[0.0, -1.0, 1.0], [0.0, 1.0, 1.0]], None);
        assert_eq!(line.point(0.5), Point3::new(0.0, 0.0, 1.0));
        assert_eq!(rail.point(0.5), Point3::new(0.0, 0.0, 1.0));
        assert!(!both_ways(&line, &rail, TOL));
        assert!(!both_ways(&line, &rail, 0.0));
    }

    #[test]
    fn a_pair_further_apart_than_the_allowance_is_cleared() {
        let rail = segment([[0.0, -1.0, 1.0], [0.0, 1.0, 1.0]], None);
        for weights in [None, Some([1.0, 0.7])] {
            let line = segment([[-1.0, 0.0, 1.00003], [1.0, 0.0, 1.00003]], weights);
            assert!(both_ways(&line, &rail, TOL));
            assert!(
                !both_ways(&line, &rail, 3.1e-5),
                "nearer than the allowance"
            );
            assert!(!both_ways(&line, &rail, f64::INFINITY));
            assert!(!both_ways(&line, &rail, f64::NAN));
        }
        assert!(!both_ways(&rail, &rail, 0.0), "touching");
    }

    /// A circle of radius 2 leaning by 0.3 reaches 2 sin 0.3 either side of its centre.
    #[test]
    fn a_leaning_circle_is_held_by_its_own_frame() {
        let (sin, cos) = scx_num::fmath::sin_cos(0.3);
        let frame = Frame::new(Point3::ORIGIN, Vec3::new(sin, 0.0, cos), Vec3::X).unwrap();
        let circle: Curve = Circle::new(frame, Length::from_mm(2.0), Sense::Forward)
            .unwrap()
            .into();
        let top = 2.0 * sin;
        let at = |z: f64| segment([[0.0, -1.0, z], [0.0, 1.0, z]], None);
        assert!(both_ways(&circle, &at(top + 2.0 * TOL), TOL));
        assert!(!both_ways(&circle, &at(top + 0.5 * TOL), TOL));
        assert!(!both_ways(&circle, &at(top - TOL), TOL));
    }
}
