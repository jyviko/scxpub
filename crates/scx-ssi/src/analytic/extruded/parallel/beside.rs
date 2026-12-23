// Written for solidcorex. Apache-2.0.
//! Whether a net of degree one may meet a plane beside the curves it was found to touch it along
//! (row PF7402), read from its own rows.
//!
//! A tangent curve is near both surfaces; it does not say that they cross nowhere beside it. Over a
//! piece `[a, b]` of the generators' parameter, between two rows `C` and `D` next to each other,
//! each point of the wall is `(1 - l) C(t) + l D(t)`, `l` in `[0, 1]` (the weights are positive), so
//! its height over the plane lies between the two rows' own, and those are read to twice the
//! precision from the stored numbers ([`Fine`]). No net has to be an extrusion for that: a cone's
//! rows, or a wall's that is off one by a tolerance or two, are read as they are, and no limit parts
//! one kind of wall from another.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Plane;

use super::clip_line;
use super::fine::Fine;
use crate::analytic::extruded::REL_SLACK;

/// How often [`beside`] halves the generators, and the most pieces it keeps open.
const HALVINGS: usize = 40;
const PIECES: usize = 64;

/// A tangent curve found: itself, and its image on the net.
pub(crate) type Found<'a> = (&'a NurbsCurve<3>, &'a [[f64; 2]]);

/// A row of the net: its curve, and its heights over the plane.
struct Row<'a> {
    curve: Curve,
    fine: Fine<'a>,
}

impl Row<'_> {
    /// The farthest the row over `[a, b]` may be from its point at the middle.
    fn reach(&self, [a, b]: [f64; 2]) -> f64 {
        let (q, m) = (
            self.curve.point_over(Ivl::new(a, b)),
            self.curve.point_over(Ivl::from(0.5 * (a + b))),
        );
        let d = (q.x - m.x).square() + (q.y - m.y).square() + (q.z - m.z).square();
        d.sqrt().hi
    }
}

/// The distance of `q` from the line through `o` along the unit vector `e`.
fn off(q: Point3, o: Point3, e: Vec3) -> f64 {
    (q - o).cross(e).length()
}

const fn at([x, y, z]: [f64; 3]) -> Point3 {
    Point3::new(x, y, z)
}

/// A place where the net `n` over `se`, of degree one along one parameter, may be on `plane` over
/// `pe` farther than `tol` from each of the `curves` it was found to touch it along; `None` where
/// there is none, or a weight is not positive. Asked of a wall whose first ruling runs along the plane, and of any whose curves
/// each run along one of its rulings within `tol`: elsewhere a curve crosses the rulings, each of
/// them is on the plane somewhere, and their heights tell nothing.
///
/// A piece whose rows are proved on one side of the plane, or on no place the extents keep, holds no
/// meeting; and what of it lies within `tol` of a curve's line is that curve's.
// perf: asked only of tangent curves the general method found; two hundred heights or so for two rows.
pub(crate) fn beside(
    n: &NurbsSurface<3>,
    se: &Extent2d,
    plane: &Plane,
    pe: &Extent2d,
    tol: f64,
    curves: &[Found<'_>],
) -> Option<Point3> {
    let (across, sweep) = if n.degree(ParamAxis::V) == 1 {
        (ParamAxis::U, ParamAxis::V)
    } else if n.degree(ParamAxis::U) == 1 {
        (ParamAxis::V, ParamAxis::U)
    } else {
        return None;
    };
    let swapped = sweep == ParamAxis::U;
    let (us, vs) = ([se.min().x, se.max().x], [se.min().y, se.max().y]);
    let (u, v) = if swapped { (vs, us) } else { (us, vs) };
    let sk = n.knots(sweep);
    let places = sk.get(1..sk.len().checked_sub(1)?)?;
    let rows = rows(n, swapped, places.len(), across)?;
    let f = plane.frame();
    let read: Vec<Row<'_>> = rows
        .iter()
        .map(|c| {
            Some(Row {
                curve: Curve::Nurbs(Arc::new(c.clone())),
                fine: Fine::new(c, f.origin(), *f.z())?,
            })
        })
        .collect::<Option<_>>()?;
    let (first, last) = (read.first()?, read.last()?);
    let ruling = last.curve.point(u[0]) - first.curve.point(u[0]);
    let along = f.z().dot(ruling).abs() <= EFF_ZERO_SQRT * ruling.length();
    let ruled = |&(_, image): &Found<'_>| {
        let t = image.iter().map(|&[x, y]| if swapped { y } else { x });
        let over = [
            t.clone().fold(f64::INFINITY, f64::min).max(u[0]),
            t.fold(f64::NEG_INFINITY, f64::max).min(u[1]),
        ];
        over[0] <= over[1] && read.iter().all(|r| r.reach(over) <= tol)
    };
    if !(along || curves.iter().all(ruled)) {
        return None;
    }
    let lines: Vec<Line> = curves.iter().map(|(c, _)| Line::of(c)).collect();
    read.windows(2)
        .zip(rows.windows(2))
        .zip(places.windows(2))
        .find_map(|((r, c), g)| {
            let ([a, b], [ca, cb], &[g0, g1]) = (r, c, g) else {
                return None;
            };
            let kept = kept([ca, cb], [g0, g1], v)?;
            Strip {
                rows: [a, b],
                kept,
                plane,
                pe,
                tol,
                lines: &lines,
            }
            .open(u)
        })
}

/// The net's rows, each from the numerators it is evaluated from.
fn rows(
    n: &NurbsSurface<3>,
    swapped: bool,
    count: usize,
    across: ParamAxis,
) -> Option<Vec<NurbsCurve<3>>> {
    let (nr, nc) = (n.points().nrows(), n.points().ncols());
    let (long, wide) = if swapped { (nc, nr) } else { (nr, nc) };
    if wide != count {
        return None;
    }
    let cell = |i: usize, j: usize| if swapped { (j, i) } else { (i, j) };
    (0..wide)
        .map(|j| {
            let knots = n.knot_vector(across).clone();
            let points = |net: &scx_nurbs_surface::Net<[f64; 3]>| {
                (0..long)
                    .map(|i| {
                        let (r, c) = cell(i, j);
                        net.get(r, c).copied()
                    })
                    .collect::<Option<Vec<_>>>()
            };
            match (n.weights(), n.weighted_points()) {
                (Some(w), Some(net)) => {
                    let ws = (0..long)
                        .map(|i| {
                            let (r, c) = cell(i, j);
                            w.get(r, c).copied()
                        })
                        .collect::<Option<Vec<_>>>()?;
                    NurbsCurve::from_homogeneous(knots, points(net)?, ws).ok()
                }
                _ => NurbsCurve::new(knots, points(n.points())?, None).ok(),
            }
        })
        .collect()
}

/// How far from the first row to the second, 0 to 1, the extent `[v0, v1]` keeps of the strip between
/// the places `[g0, g1]`, at least; `None` where it keeps nothing. The share at `v` is
/// `s q / (1 - s + s q)`, `s` the parameter's own share and `q` the weights' ratio there, which is
/// between the control points' least and greatest.
fn kept([a, b]: [&NurbsCurve<3>; 2], [g0, g1]: [f64; 2], [v0, v1]: [f64; 2]) -> Option<[f64; 2]> {
    if g0.max(v0) > g1.min(v1) || g0 >= g1 {
        return None;
    }
    let (mut least, mut most) = (1.0_f64, 1.0_f64);
    if let (Some(x), Some(y)) = (a.weights(), b.weights()) {
        (least, most) = (f64::INFINITY, 0.0);
        for (x, y) in x.iter().zip(y) {
            (least, most) = (least.min(y / x), most.max(y / x));
        }
    }
    let share = |v: f64, q: f64| {
        let s = (Ivl::from(v) - Ivl::from(g0)) / (Ivl::from(g1) - Ivl::from(g0));
        let up = s * Ivl::from(q) * Ivl::new(1.0 - REL_SLACK, 1.0 + REL_SLACK);
        up / (Ivl::from(1.0) - s + up)
    };
    let from = if v0 <= g0 {
        0.0
    } else {
        share(v0, least).lo.max(0.0)
    };
    let to = if v1 >= g1 {
        1.0
    } else {
        share(v1, most).hi.min(1.0)
    };
    (from <= to).then_some([from, to])
}

/// A curve found, as the line through its ends, and how far it strays from it.
struct Line {
    points: Vec<Point3>,
    from: Point3,
    along: Option<Vec3>,
    stray: f64,
}

impl Line {
    fn of(c: &NurbsCurve<3>) -> Self {
        let points: Vec<Point3> = c.points().iter().map(|&p| at(p)).collect();
        let from = points.first().copied().unwrap_or(Point3::ORIGIN);
        let along = points
            .last()
            .and_then(|&q| (q - from).normalized())
            .map(|e| *e);
        let stray = along.map_or(f64::INFINITY, |e| {
            points.iter().map(|&p| off(p, from, e)).fold(0.0, f64::max)
        });
        Self {
            points,
            from,
            along,
            stray,
        }
    }
}

/// The wall between two rows next to each other, and what is asked of it.
struct Strip<'a> {
    rows: [&'a Row<'a>; 2],
    /// How much of it the extent keeps ([`kept`]).
    kept: [f64; 2],
    plane: &'a Plane,
    pe: &'a Extent2d,
    tol: f64,
    lines: &'a [Line],
}

impl Strip<'_> {
    /// A place of a piece that stays open, the generators halved.
    fn open(&self, u: [f64; 2]) -> Option<Point3> {
        let place = |[a, b]: [f64; 2]| {
            let m = 0.5 * (a + b);
            let [p, q] = self.rows.map(|r| r.curve.point(m));
            p + (q - p) * (0.5 * (self.kept[0] + self.kept[1]))
        };
        let mut open = vec![u];
        for _ in 0..HALVINGS {
            open.retain(|&x| self.may_meet(x));
            let first = *open.first()?;
            if open.len() > PIECES {
                return Some(place(first));
            }
            open = open
                .into_iter()
                .flat_map(|[a, b]| {
                    let m = 0.5 * (a + b);
                    [[a, m], [m, b]]
                })
                .collect();
        }
        open.first().map(|&x| place(x))
    }

    /// Whether the strip over `x` may be on the plane where the extents keep it, beside the curves.
    fn may_meet(&self, x: [f64; 2]) -> bool {
        let m = 0.5 * (x[0] + x[1]);
        let [p, q] = self.rows.map(|r| r.curve.point(m));
        let [rp, rq] = self.rows.map(|r| r.reach(x));
        let size = p.to_vec().length().max(q.to_vec().length());
        let reach = rp.max(rq) + REL_SLACK * size;
        if !self.cut(p, q, reach) {
            return false;
        }
        let Some([from, to]) = self.beside([p, q], reach) else {
            return false;
        };
        let [Some(h), Some(k)] = self.rows.map(|r| r.fine.over(x)) else {
            return true;
        };
        let height = |l: f64| {
            if l == 0.0 {
                h
            } else if l == 1.0 {
                k
            } else {
                let l = Ivl::from(l);
                h * (Ivl::from(1.0) - l) + k * l
            }
        };
        let all = height(from).hull(height(to));
        !(all.lo > 0.0 || all.hi < 0.0)
    }

    /// Whether the plane's extent may keep a point of the strip within `reach` of the ruling from `p`
    /// to `q`.
    fn cut(&self, p: Point3, q: Point3, reach: f64) -> bool {
        let f = self.plane.frame();
        let uv = |p: Point3| {
            let d = p - f.origin();
            Point2::new(d.dot(*f.x()), d.dot(*f.y()))
        };
        let (lo, hi) = (self.pe.min(), self.pe.max());
        let grown = Extent2d::from_corners(
            Point2::new(lo.x - reach, lo.y - reach),
            Point2::new(hi.x + reach, hi.y + reach),
        );
        let (a, b) = (uv(p), uv(q));
        grown.is_none_or(|e| clip_line(a, b - a, self.kept, &e, self.tol).is_some())
    }

    /// How much of the strip within `reach` of the ruling from `p` to `q` is not proved within the
    /// tolerance of a curve; `None` where all of it is. A distance from a line is convex, so between
    /// the rows it is at most their own two, mixed.
    fn beside(&self, [p, q]: [Point3; 2], reach: f64) -> Option<[f64; 2]> {
        let [mut from, mut to] = self.kept;
        let e = (q - p).normalized();
        for l in self.lines {
            if let Some(e) = e
                && l.points.iter().all(|&c| off(c, p, *e) + reach <= self.tol)
            {
                return None;
            }
            let Some(e) = l.along else { continue };
            let room = (self.tol - l.stray - reach) * (1.0 - REL_SLACK);
            let (dp, dq) = (off(p, l.from, e), off(q, l.from, e));
            match (dp <= room, dq <= room) {
                (true, true) => return None,
                (true, false) => from = from.max((room - dp) / (dq - dp) * (1.0 - REL_SLACK)),
                (false, true) => {
                    to = to.min(1.0 - (room - dq) / (dp - dq) * (1.0 - REL_SLACK));
                }
                (false, false) => {}
            }
        }
        (from <= to).then_some([from, to])
    }
}
