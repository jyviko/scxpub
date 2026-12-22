// Written for solidcorex (88 "PF655 as built", the joints of a continued base). Apache-2.0.
//! Whether a partial steps across a knot line ([`scx_nurbs::step`]).

use scx_nurbs::step::Held;

use crate::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

impl<const D: usize> NurbsSurface<D> {
    /// Whether a partial of order 1 to `N` along `axis` steps anywhere on the line `axis = t`:
    /// `false` where `t` is no inner knot, or one the surface is smooth across to rounding, as
    /// the knot [`Self::extended`] leaves at an old end. Decided on every line of the net
    /// ([`scx_nurbs::step`]). For choosing where to cut, never a premise of a bound.
    ///
    /// A surface run on ruled ([`Self::extended_over`]) is read on the surface it runs on from
    /// (row PF6438). Outside its old end the partials past the first of the homogeneous points
    /// (`w P` and `w`) are zero by construction, so they step where that surface's own are not
    /// zero there; those of the points themselves need not be zero where the weights run. A
    /// run-on past `0.9` of the domain, or one run on again, is made of several strips, each
    /// linear in the homogeneous points: where one is set on at another slope of the weights
    /// than the strip before, the second partials step, and nowhere else outside, but for what
    /// a knot's removal moved the net by ([`crate::EXTEND_REMOVAL`]).
    /// Read across a narrow run-on instead, the limit of rounding grows as the inverse of the
    /// width to the order, times the spans' ratio to the degree, and hides any step.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Basis`], as [`Self::point`].
    pub fn steps<const N: usize>(&self, axis: ParamAxis, t: f64) -> Result<bool> {
        if let Some(from) = self.ruled_from() {
            let own = &*from.own;
            let [u, v] = &from.kinks;
            let kinks = match axis {
                ParamAxis::U => u,
                ParamAxis::V => v,
            };
            let inside = |(a, b): (f64, f64)| a < t && t < b;
            let ends = own.knot_vector(axis).ends();
            return if kinks.contains(&t) {
                Ok(true)
            } else if inside(ends) {
                own.steps::<N>(axis, t)
            } else if inside(self.knot_vector(axis).ends()) && (t == ends.0 || t == ends.1) {
                own.bends_at_end::<N>(axis, t == ends.1)
            } else {
                Ok(false)
            };
        }
        let basis = |cause| NurbsSurfaceError::Basis { axis, cause };
        let Some(across) = self.knot_vector(axis).across::<N>(t).map_err(basis)? else {
            return Ok(false);
        };
        let steps = |_, value: &dyn Fn(usize) -> Option<f64>, size, line| {
            across.steps(value, size, Some(line))
        };
        Ok(self.any_line(axis, steps))
    }

    /// Whether a ruled run-on past the domain's `last` (else first) end along `axis` steps
    /// there in a partial of order up to `N`: whether the surface has one past the first there.
    /// The run-on keeps the end row's weights' ratio, so weights that vary across the end are
    /// taken to step.
    fn bends_at_end<const N: usize>(&self, axis: ParamAxis, last: bool) -> Result<bool> {
        let basis = |cause| NurbsSurfaceError::Basis { axis, cause };
        let Some(end) = self.knot_vector(axis).at_end::<N>(last).map_err(basis)? else {
            return Ok(false);
        };
        let bends = |from, value: &dyn Fn(usize) -> Option<f64>, size, line| {
            end.bends(from, value, size, Some(line))
        };
        Ok(self.any_line(axis, bends))
    }

    /// Whether `test` holds on a line of the net along `axis`, coordinate by coordinate of its
    /// (homogeneous) points and then of its weights: of the order the test starts from (2 for
    /// the points, 1 for the weights), the line, the largest size of its values and how the
    /// line is held ([`scx_nurbs::KnotVector::held`]).
    fn any_line(
        &self,
        axis: ParamAxis,
        test: impl Fn(usize, &dyn Fn(usize) -> Option<f64>, f64, Held) -> bool,
    ) -> bool {
        let along = self.knot_vector(match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        });
        let any = |from, value: &dyn Fn(usize, usize) -> Option<f64>, size: f64| {
            (0..along.point_count()).any(|j| {
                let at = |i| match axis {
                    ParamAxis::U => value(i, j),
                    ParamAxis::V => value(j, i),
                };
                test(from, &at, size, along.held(j))
            })
        };
        let points: &Net<[f64; D]> = self.weighted_points().unwrap_or_else(|| self.points());
        let size = largest(points.points().iter().flatten());
        (0..D).any(|k| any(2, &|i, j| points.get(i, j)?.get(k).copied(), size))
            || self
                .weights()
                .is_some_and(|w| any(1, &|i, j| w.get(i, j).copied(), largest(w.points())))
    }
}

fn largest<'a>(values: impl IntoIterator<Item = &'a f64>) -> f64 {
    values.into_iter().fold(0.0, |m, x| m.max(x.abs()))
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_num::extent2d::Extent2d;
    use scx_nurbs::KnotVector;

    use super::*;
    use crate::SideContinuity;

    /// A net cubic in u with an inner knot at 0.5, `v` quadratic along: heights a thousand
    /// across, so the last bits are a part's.
    fn wave(bend: f64) -> NurbsSurface<3> {
        let ends = |p: usize, inner: &[f64]| {
            let k = [vec![0.0; p + 1], inner.to_vec(), vec![1.0; p + 1]].concat();
            KnotVector::new(p, k).unwrap()
        };
        let mut points = Vec::new();
        for i in 0..5 {
            for j in 0..3 {
                let (x, y) = (f64::from(i) * 250.0, f64::from(j) * 500.0);
                let z = bend * (f64::from(i * i * (i - 3)) * 20.0 + f64::from(j * (2 - j)) * 90.0);
                points.push([x, y, z]);
            }
        }
        let net = Net::new(5, 3, points).unwrap();
        NurbsSurface::new(ends(3, &[0.5]), ends(2, &[]), net, None).unwrap()
    }

    /// Run on ruled past each side by 1e-5 of the domain, a bent sheet's second partials step
    /// at its old ends and its third at its inner knot, both far under the limit of rounding
    /// read across the strip; a sheet straight across an end does not step there.
    #[test]
    fn a_narrow_ruled_run_on_steps_where_the_surface_bends_at_its_end() {
        for past in [1e-5, 1e-2, 0.5] {
            let to = Extent2d::from_bounds(-past, -past, 1.0 + past, 1.0 + past).unwrap();
            let run_on = |bend| wave(bend).extended_over(to, SideContinuity::Ruled).unwrap();
            let bent = run_on(1.0);
            for axis in [ParamAxis::U, ParamAxis::V] {
                for t in [0.0, 1.0] {
                    assert!(
                        bent.steps::<2>(axis, t).unwrap(),
                        "{axis:?} {t} past {past}"
                    );
                }
                for t in [-past, 1.0 + past, -past / 2.0] {
                    assert!(
                        !bent.steps::<3>(axis, t).unwrap(),
                        "{axis:?} {t} past {past}"
                    );
                }
            }
            assert!(!bent.steps::<2>(ParamAxis::U, 0.5).unwrap(), "past {past}");
            assert!(bent.steps::<3>(ParamAxis::U, 0.5).unwrap(), "past {past}");
            // straight along v, the run-on is the same polynomial
            let flat = run_on(0.0);
            for t in [0.0, 1.0] {
                assert!(
                    !flat.steps::<3>(ParamAxis::V, t).unwrap(),
                    "{t} past {past}"
                );
            }
        }
    }

    /// The unit square as one span of degree `p` along `axis`, straight and even there, its
    /// weights going from `w[0]` to `w[1]` on the line at 0 across and from `w[2]` to `w[3]`
    /// on the one at 1.
    fn patch(axis: ParamAxis, p: usize, w: Option<[f64; 4]>) -> NurbsSurface<3> {
        let ends =
            |p: usize| KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap();
        let mut rows: Vec<([f64; 3], f64)> = Vec::new();
        let (m, n) = match axis {
            ParamAxis::U => (p, 1),
            ParamAxis::V => (1, p),
        };
        for i in 0..=m {
            for j in 0..=n {
                let (x, y) = (i as f64 / m as f64, j as f64 / n as f64);
                let (t, line) = match axis {
                    ParamAxis::U => (x, j),
                    ParamAxis::V => (y, i),
                };
                let w = w.map_or(1.0, |w| w[2 * line] * (1.0 - t) + w[2 * line + 1] * t);
                rows.push(([x, y, 0.0], w));
            }
        }
        let net = |v: Vec<[f64; 3]>| Net::new(m + 1, n + 1, v).unwrap();
        let weights = rows.iter().map(|r| r.1).collect();
        let weights = w.map(|_| Net::new(m + 1, n + 1, weights).unwrap());
        let points = net(rows.iter().map(|r| r.0).collect());
        NurbsSurface::new(ends(m), ends(n), points, weights).unwrap()
    }

    /// Row PF6438: past 0.9 of the domain a ruled run-on is made of two strips, and where the
    /// weights run across the end the second is set on at another slope of them: the first
    /// partial is one there, the second goes from -5/9 to 5/9 (degree 1, weights 1 and 2), and
    /// the joint steps, as it does on the same net made from its knots, points and weights. By
    /// either way of running on, at either end, along either direction and however narrow the
    /// second strip. Weights that carry on (none, even, or the largest ratio of the lines 1)
    /// leave one homogeneous tangent, and no step.
    #[test]
    fn a_long_ruled_run_on_steps_between_its_strips_where_its_weights_kink() {
        // the lines' weights from the end run on; whether the strips kink
        let cases = [
            (Some([1.0, 2.0, 1.0, 2.0]), true),
            (Some([2.0, 1.0, 2.0, 1.0]), true),
            (Some([1.0, 2.0, 1.0, 1.0]), true),
            (Some([1.0, 0.5, 1.0, 1.0]), false),
            (Some([0.7, 0.7, 0.7, 0.7]), false),
            (Some([0.7, 0.7, 1.3, 1.3]), false),
            (None, false),
        ];
        for ((w, kinks), axis, p) in cases.into_iter().flat_map(|c| {
            [ParamAxis::U, ParamAxis::V]
                .into_iter()
                .flat_map(move |a| [1, 2, 3].map(|p| (c, a, p)))
        }) {
            for (last, past) in [(false, 1.8), (true, 1.8), (false, 0.90001), (true, 0.90001)] {
                let own = if last {
                    patch(axis, p, w.map(|[a, b, c, d]| [b, a, d, c]))
                } else {
                    patch(axis, p, w)
                };
                let (lo, hi) = if last {
                    (0.0, 1.0 + past)
                } else {
                    (-past, 1.0)
                };
                let to = match axis {
                    ParamAxis::U => Extent2d::from_bounds(lo, 0.0, hi, 1.0),
                    ParamAxis::V => Extent2d::from_bounds(0.0, lo, 1.0, hi),
                }
                .unwrap();
                let joint = if last { 1.0 + 0.9 } else { 0.0 - 0.9 };
                let removed = own.extended_over(to, SideContinuity::Ruled).unwrap();
                let kept = own.ruled_around(to).unwrap();
                for (how, on) in [("removed", removed), ("kept", kept)] {
                    let why = format!("{w:?} {axis:?} degree {p} last {last} {past} {how}");
                    assert_eq!(on.steps::<2>(axis, joint).unwrap(), kinks, "{why}");
                    if past > 1.0 {
                        let (u, v) = (on.knot_vector(ParamAxis::U), on.knot_vector(ParamAxis::V));
                        let points = on.points().clone();
                        let made = on.weights().cloned();
                        let net = NurbsSurface::new(u.clone(), v.clone(), points, made).unwrap();
                        assert_eq!(net.steps::<2>(axis, joint).unwrap(), kinks, "{why}: net");
                    }
                }
            }
        }
    }

    /// A box the domain holds gives the surface as it is, however often it is asked for: a
    /// surface that is no run-on keeps nothing, and a run-on what it kept (review 1222hF: each
    /// call kept the surface before it).
    #[test]
    fn a_run_on_that_adds_nothing_keeps_nothing() {
        let own = wave(1.0);
        let inside = Extent2d::from_bounds(0.0, 0.25, 1.0, 1.0).unwrap();
        let past = Extent2d::from_bounds(-0.1, 0.0, 1.0, 1.1).unwrap();
        let on = own.ruled_around(past).unwrap();
        for (start, to) in [(&own, inside), (&on, inside), (&on, past)] {
            let mut s = start.clone();
            for _ in 0..1000 {
                s = s.ruled_around(to).unwrap();
                s = s.extended_over(to, SideContinuity::Ruled).unwrap();
            }
            assert_eq!(s, *start);
            match (s.ruled_from(), start.ruled_from()) {
                (None, None) => {}
                (Some(now), Some(first)) => assert!(std::ptr::eq(now, first)),
                _ => panic!("the surface run on from came or went"),
            }
        }
    }

    /// Run on many times, each a little further, a surface keeps the one it first ran on from and a
    /// knot for each strip that kinks, not the surfaces between.
    #[test]
    fn a_surface_run_on_many_times_keeps_one_surface() {
        // each strip leaves the end at another slope of the weights
        let own = patch(ParamAxis::U, 2, Some([1.0, 2.0, 1.0, 2.0]));
        let to = |k: u32| {
            Extent2d::from_bounds(-0.01 * f64::from(k), 0.0, 1.0, 1.0 + 0.01 * f64::from(k))
        };
        let mut s = own.ruled_around(to(1).unwrap()).unwrap();
        let first = Arc::downgrade(&s.ruled_from().unwrap().own);
        for k in 2..=20 {
            s = s.ruled_around(to(k).unwrap()).unwrap();
            let from = s.ruled_from().unwrap();
            assert!(from.own.ruled_from().is_none(), "{k}");
            assert!(std::ptr::eq(Arc::as_ptr(&from.own), first.as_ptr()), "{k}");
            let strips = s.knots(ParamAxis::U).len() - own.knots(ParamAxis::U).len();
            assert!(from.kinks[0].len() <= strips, "{k}");
        }
        assert_eq!(s.ruled_from().unwrap().kinks[0].len(), 20);
        assert_eq!(first.strong_count(), 1);
        drop(s);
        assert_eq!(first.strong_count(), 0);
    }

    /// Run on a second and a third time, a bent sheet still steps at the end it first ran on
    /// from and at its inner knot, and not at the ends between, where one tangent is carried
    /// on: as the one call to the last box.
    #[test]
    fn a_surface_run_on_again_steps_where_it_first_ran_on() {
        let to = |p: f64| Extent2d::from_bounds(-p, -p, 1.0 + p, 1.0 + p).unwrap();
        let (a, b, c) = (1e-5, 1e-2, 0.5);
        for kept in [false, true] {
            let run = |s: &NurbsSurface<3>, p| {
                if kept {
                    s.ruled_around(to(p)).unwrap()
                } else {
                    s.extended_over(to(p), SideContinuity::Ruled).unwrap()
                }
            };
            let own = wave(1.0);
            let thrice = run(&run(&run(&own, a), b), c);
            for (how, on) in [("once", run(&own, c)), ("thrice", thrice)] {
                for axis in [ParamAxis::U, ParamAxis::V] {
                    for t in [0.0, 1.0] {
                        assert!(on.steps::<2>(axis, t).unwrap(), "{how} {kept} {axis:?} {t}");
                    }
                    for t in [-a, -b, 1.0 + a, 1.0 + b] {
                        assert!(
                            !on.steps::<3>(axis, t).unwrap(),
                            "{how} {kept} {axis:?} {t}"
                        );
                    }
                }
                assert!(on.steps::<3>(ParamAxis::U, 0.5).unwrap(), "{how} {kept}");
            }
        }
    }

    /// The joints of a first run-on whose weights kink are still known after a second, along
    /// the same direction or the other, and the second's are its own, as on the same net made from
    /// its knots, points and weights; weights that carry on leave none.
    #[test]
    fn a_surface_run_on_again_knows_its_first_strips() {
        for (w, kinks) in [
            ([1.0, 2.0, 1.0, 2.0], true),
            ([1.0, 2.0, 1.0, 1.0], true),
            ([1.0, 0.5, 1.0, 1.0], false),
        ] {
            for p in [1, 2, 3] {
                let own = patch(ParamAxis::U, p, Some(w));
                let to = |u: f64, v: f64| Extent2d::from_bounds(-u, -v, 1.0, 1.0).unwrap();
                // two strips, joined at -0.9; then on along the other direction; then the same
                let first = own.ruled_around(to(1.8, 0.0)).unwrap();
                let across = first.ruled_around(to(1.8, 0.5)).unwrap();
                let again = across.ruled_around(to(3.0, 0.5)).unwrap();
                let u = ParamAxis::U;
                for (how, s, joints) in [
                    ("first", &first, vec![-0.9]),
                    ("across", &across, vec![-0.9]),
                    ("again", &again, vec![-0.9, -1.8]),
                ] {
                    let net = NurbsSurface::new(
                        s.knot_vector(u).clone(),
                        s.knot_vector(ParamAxis::V).clone(),
                        s.points().clone(),
                        s.weights().cloned(),
                    )
                    .unwrap();
                    for t in joints {
                        let why = format!("{w:?} degree {p} {how} {t}");
                        assert_eq!(s.steps::<2>(u, t).unwrap(), kinks, "{why}");
                        assert_eq!(net.steps::<2>(u, t).unwrap(), kinks, "{why}: net");
                    }
                }
            }
        }
    }

    /// The surface's own polynomial carried on ([`NurbsSurface::extended`]) steps at no old
    /// end, though it bends there.
    #[test]
    fn a_polynomial_run_on_has_no_step_at_its_old_end() {
        let to = Extent2d::from_bounds(-0.01, -0.01, 1.01, 1.01).unwrap();
        let on = wave(1.0).extended(to).unwrap();
        for axis in [ParamAxis::U, ParamAxis::V] {
            for t in [0.0, 1.0] {
                assert!(!on.steps::<3>(axis, t).unwrap(), "{axis:?} {t}");
            }
        }
    }
}
