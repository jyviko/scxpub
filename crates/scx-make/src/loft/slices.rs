// Written for solidcorex. Apache-2.0.
//! What the closed slices of a loft's skin across its sections do between them (row PF6872):
//! the rows `S(., v)`, each through as many control points as a section, `P_j(v)`.
//!
//! - **Pinched.** A slice within the zone of a line, between the ends, is a place where the
//!   loft has no thickness ([`pinched`]). Between level sections the slice is a point where it is
//!   scaled through 0: it comes out turned half round, runs the way it did, and the wall faces
//!   out on both sides of a neck that is one point ([`Pinch::turned_over`] is `false`). Where it is
//!   scaled through 0 one way alone it is a line, which the closed curve runs over there and back,
//!   so the wall passes through itself along it. The slice comes out as its mirror image and the
//!   wall faces in on one side: beyond, or, where a turned section brings the slices past upright
//!   first, just before.
//! - **Sinks into itself.** Between level sections every slice is level. Where the height turns
//!   back, a slice before the turn and one after it are two closed curves at one height; where
//!   one of them is both inside and outside the other, the wall crosses itself ([`sinks`]).
//! - **Apart.** Slices whose heights only rise share no point with one another, and one whose
//!   points turn one way, once, about a point inside it does not cross itself ([`apart`]). Then
//!   the wall is embedded. With `c` the mean of the control points and `G_j = P_j - c`, a piece
//!   of the slice turns as `C x C' = sum over i < k of (N_i N_k' - N_k N_i') G_i x G_k`, whose
//!   first factor is not negative for the basis functions, rational of positive weights or not:
//!   so `G_i x G_k > 0` for every two control points of a piece is enough. On a loft to a
//!   point each `G_j` holds the factor `1 - v`, which is divided out.
//!
//! Each answer is a proof, up to rounding a margin allows for; `None` or `false` is no answer.
//! Samples only say where to look.

use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::{bezier_spans, split};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::crossing::{cross, dot, length, less, line, parts};
use super::grid::mean;
use super::lies_back::CapPlane;
use super::slab::around;
use super::touches::{Meets, meets, turns};

/// How many parts of each span across the sections the slices are looked at in.
const PARTS: u32 = 16;
/// How many places of each span along the sections a slice is looked at in.
const ROUND: u32 = 8;
/// How often a stretch is halved toward the place looked for.
const NEARER: usize = 12;
/// How often a span across the sections is halved to prove its slices apart.
const HALVED: usize = 6;
/// The rounding of a control point's reading, over the net's reach, with room to spare.
const ROUNDING: f64 = 1.0e-12;
/// How far the weights of one line may differ by rounding, over the least: a part of
/// [`ROUNDING`] that moves a slice by less than its margin.
const WEIGHTS: f64 = 1.0e-14;

/// The control lines of `skin` across the sections, where its weights are positive.
fn lines(skin: &NurbsSurface<3>) -> Option<Vec<NurbsCurve<3>>> {
    let positive = skin
        .weights()
        .is_none_or(|w| w.points().iter().all(|&w| w > 0.0));
    let across = skin.knot_vector(ParamAxis::V);
    let count = positive.then(|| skin.points().nrows())?;
    (0..count).map(|c| line(skin, across, c)).collect()
}

/// A slice with no width ([`pinched`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Pinch {
    /// Where across the sections it is, in the skin's parameter.
    pub(super) at: f64,
    /// Whether the slices either side of it are proved to run round opposite ways, so that the
    /// loft is inside out on one side of it.
    pub(super) turned_over: bool,
}

/// Where between the ends of `skin` across its sections a whole slice is proved within `zone` of
/// a line, farther than that from the points of both ends.
// perf: the control lines read at `PARTS` places a span; the halving only where the slices
// turn over (PF6872).
pub(super) fn pinched(skin: &NurbsSurface<3>, zone: f64) -> Option<Pinch> {
    let lines = lines(skin)?;
    let dom = skin.domain();
    let ring = |v: f64| -> Option<Vec<Point3>> {
        let at = |c: &NurbsCurve<3>| c.point(v, Approach::Above).ok().map(Point3::from_array);
        lines.iter().map(at).collect()
    };
    let area = |ring: &[Point3]| {
        let from = ring.first().copied().unwrap_or(Point3::ORIGIN);
        ring.windows(2)
            .fold(Vec3::new(0.0, 0.0, 0.0), |s, w| match w {
                &[p, q] => s + (p - from).cross(q - from),
                _ => s,
            })
    };
    // The slice has turned over, about a point or a line, from the one to the other.
    let turned = |a: &[Point3], b: &[Point3]| {
        let edges = a.windows(2).zip(b.windows(2));
        let along: f64 = edges
            .map(|(a, b)| match (a, b) {
                (&[p, q], &[r, s]) => (q - p).dot(s - r),
                _ => 0.0,
            })
            .sum();
        along < 0.0 || area(a).dot(area(b)) < 0.0
    };
    let ends: Vec<f64> = skin
        .knot_vector(ParamAxis::V)
        .breakpoints()
        .map(|(t, _)| t)
        .collect();
    let mut places = ends.windows(2).flat_map(|w| parts(w, PARTS));
    let at = |v: f64| -> Vec<[Ivl; 3]> {
        let v = Ivl::from(v);
        let one = |c: &NurbsCurve<3>| c.point_over(v, Approach::Above);
        lines.iter().map(one).collect()
    };
    let mut from = places.next()?;
    let mut before = ring(from)?;
    for v in places {
        let here = ring(v)?;
        if turned(&before, &here) {
            let (start, mut to) = (from, v);
            loop {
                let mid = f64::midpoint(from, to);
                if mid <= from || mid >= to {
                    break;
                }
                if turned(&before, &ring(mid)?) {
                    to = mid;
                } else {
                    from = mid;
                }
            }
            let slice = at(from);
            let clear = [dom.y_min(), dom.y_max()].into_iter().all(|end| {
                let (Some(&p), end) = (slice.first(), at(end)) else {
                    return false;
                };
                end.iter().all(|&q| length(less(p, q)).lo > zone)
            });
            if clear && thin(&slice, zone) {
                let turned_over = dot(area_over(&at(start)), area_over(&at(v))).hi < 0.0;
                return Some(Pinch {
                    at: from,
                    turned_over,
                });
            }
        }
        (from, before) = (v, here);
    }
    None
}

/// Twice the area vector of the closed polygon `ring`.
fn area_over(ring: &[[Ivl; 3]]) -> [Ivl; 3] {
    let zero = [Ivl::from(0.0); 3];
    let from = ring.first().copied().unwrap_or(zero);
    ring.windows(2).fold(zero, |[x, y, z], w| match w {
        &[p, q] => {
            let [a, b, c] = cross(less(p, from), less(q, from));
            [x + a, y + b, z + c]
        }
        _ => [x, y, z],
    })
}

/// Whether all of `points` are proved within `zone` of one line.
fn thin(points: &[[Ivl; 3]], zone: f64) -> bool {
    let Some(&first) = points.first() else {
        return false;
    };
    let mid = |p: [Ivl; 3]| Vec3::from(p.map(Ivl::mid));
    let way = points
        .iter()
        .map(|&p| mid(p) - mid(first))
        .max_by(|p, q| p.length_squared().total_cmp(&q.length_squared()))
        .and_then(Vec3::normalized)
        .map(|w| Vec3::from(w).to_array().map(Ivl::from));
    points.iter().all(|&p| {
        let by = less(p, first);
        length(by).hi <= zone || way.is_some_and(|w| (length(cross(by, w)) / length(w)).hi <= zone)
    })
}

/// Whether the level slices of `s`, over the plane through `on`'s point of its unit normal, are
/// proved to cross one another where the height turns back between the ends: one is inside the
/// other at one place and outside it at another, by more than `zone`.
// perf: one root search, and at a turn the winding about up to `ROUND` places a span, for each
// halving until the slices are clear of each other; only for a loft to a point whose skin
// leaves the slab and is not placed closer (PF6872).
pub(super) fn sinks(s: &NurbsSurface<3>, on: (Point3, Vec3), zone: f64) -> bool {
    let (dom, n) = (s.domain(), on.1);
    let Ok(line) = s.iso(ParamAxis::U, dom.x_min()) else {
        return false;
    };
    let row = Meets::new(&line);
    let point = |v: f64| line.point(v, Approach::Above).ok().map(Point3::from_array);
    let mut ends = s.knots(ParamAxis::U).to_vec();
    ends.dedup();
    let us: Vec<f64> = ends.windows(2).flat_map(|w| parts(w, ROUND)).collect();
    turns(&row, on)
        .into_iter()
        .filter(|&v| dom.y_min() < v && v < dom.y_max())
        .any(|turn| {
            let before = core::iter::successors(Some(0.5), |&part| Some(part * 0.5))
                .take(NEARER)
                .map(|part| turn - (turn - dom.y_min()) * part);
            before.into_iter().any(|v| {
                let Some(p) = point(v) else { return false };
                let level = |t: &f64| point(*t).is_some_and(|q| (q - p).dot(n).abs() <= zone);
                meets(&row, (p, n), zone)
                    .into_iter()
                    .filter(|&t| t > turn)
                    .filter(level)
                    .min_by(f64::total_cmp)
                    .is_some_and(|after| cross_at(s, [v, after], n, &us, zone))
            })
        })
}

/// Whether the second of the slices of `s` at `v` is proved inside the first at one of the places
/// `us` and outside it at another, both within `zone` of the first's plane of normal `n` and
/// farther than that from it.
fn cross_at(s: &NurbsSurface<3>, v: [f64; 2], n: Vec3, us: &[f64], zone: f64) -> bool {
    let [first, second] = v;
    let Ok(slice) = s.iso(ParamAxis::V, first) else {
        return false;
    };
    let Some(plane) = CapPlane::new(&slice, n) else {
        return false;
    };
    let mut seen = [false; 2];
    for &u in us {
        let p = s.point_over([u, second].map(Ivl::from), [Approach::Above; 2]);
        if let Some((p, off)) = plane.holds(p, zone)
            && let Some(within) = around(&slice, p, n, zone + off)
        {
            seen = [seen[0] || within, seen[1] || !within];
            if seen == [true, true] {
                return true;
            }
        }
    }
    false
}

/// Whether the slices of `s` between level sections of unit normal `n` are proved apart from one
/// another and each clear of itself (the [module](self)'s rule), the last a point or not.
// perf: every two control points of a piece along the sections, times the coefficients across
// squared, on up to 2^`HALVED` parts of a span; asked as `sinks` is (PF6872).
pub(super) fn apart(s: &NurbsSurface<3>, n: Vec3) -> bool {
    embedded(s, n).unwrap_or(false)
}

/// A polynomial across the sections, by its Bernstein coefficients.
type Across = Vec<[f64; 3]>;

fn embedded(s: &NurbsSurface<3>, n: Vec3) -> Option<bool> {
    let lines = lines(s)?;
    // Weights that vary only along the sections are no weights across them. A round section's come
    // out of the skin's solve equal but for its rounding, which the margin allows for.
    let plain = |c: &NurbsCurve<3>| {
        c.weights().is_none_or(|w| {
            let [lo, hi] = w
                .iter()
                .fold([f64::INFINITY, 0.0], |[lo, hi], &w| [w.min(lo), w.max(hi)]);
            hi - lo <= WEIGHTS * lo
        })
    };
    if !lines.iter().all(plain) {
        return Some(false);
    }
    // Each line's spans across the sections.
    let nets: Vec<Vec<Across>> = lines
        .iter()
        .map(|c| {
            let of = |span: Vec<([f64; 3], f64)>| -> Across {
                span.into_iter().map(|(p, w)| p.map(|x| x / w)).collect()
            };
            Some(bezier_spans(c)?.into_iter().map(of).collect())
        })
        .collect::<Option<_>>()?;
    let reach = nets
        .iter()
        .flatten()
        .flatten()
        .flatten()
        .fold(0.0_f64, |r, x| r.max(x.abs()));
    let slack = ROUNDING * reach;
    // The control points that make each piece along the sections together.
    let (knots, degree) = (s.knots(ParamAxis::U), s.degree(ParamAxis::U));
    let pieces: Vec<_> = knots
        .windows(2)
        .enumerate()
        .filter(|(_, w)| w.first() < w.last())
        .filter_map(|(i, _)| Some(i.checked_sub(degree)?..=i))
        .collect();
    let spans = nets.first()?.len();
    let mut way = 0.0;
    for k in 0..spans {
        let net: Vec<Across> = nets
            .iter()
            .map(|c| c.get(k).cloned())
            .collect::<Option<_>>()?;
        let about = about_mean(&net)?;
        if k == 0 {
            // Once round, by the first slice: none after it can go round another way without a
            // place where two neighbours do not turn.
            let first: Vec<Vec3> = about
                .iter()
                .map(|c| c.first().map(|&g| Vec3::from(g)))
                .collect::<Option<_>>()?;
            let turned: f64 = first
                .windows(2)
                .map(|w| match w {
                    &[a, b] => fmath::atan2(a.cross(b).dot(n), a.dot(b)),
                    _ => 0.0,
                })
                .sum();
            if (turned.abs() - core::f64::consts::TAU).abs() > 1.0e-6 {
                return Some(false);
            }
            way = turned.signum();
        }
        let part = Part {
            heights: net,
            about: point_factored(about, k + 1 == spans, slack),
        };
        if !part.apart(&pieces, [n, n * way], slack, HALVED) {
            return Some(false);
        }
    }
    Some(way != 0.0)
}

/// `net` less the mean of its lines.
fn about_mean(net: &[Across]) -> Option<Vec<Across>> {
    let across = net.first()?.len();
    let middle: Vec<Point3> = (0..across)
        .map(|i| {
            let row: Option<Vec<Point3>> = net
                .iter()
                .map(|c| c.get(i).map(|&p| Point3::from_array(p)))
                .collect();
            row.map(|r| mean(&r))
        })
        .collect::<Option<_>>()?;
    let less = |c: &Across| {
        c.iter()
            .zip(&middle)
            .map(|(&p, &m)| (Point3::from_array(p) - m).to_array())
            .collect()
    };
    Some(net.iter().map(less).collect())
}

/// `net` over `1 - v` where it is the `last` span and ends on a point: the lines' last
/// coefficients are then 0, and the rest keep the factor in Bernstein form.
fn point_factored(net: Vec<Across>, last: bool, slack: f64) -> Vec<Across> {
    let ends = |c: &Across| c.last().is_some_and(|&p| Vec3::from(p).length() <= slack);
    if !last || !net.iter().all(ends) {
        return net;
    }
    net.into_iter()
        .map(|c| {
            let degree = c.len().saturating_sub(1);
            c.iter()
                .take(degree)
                .enumerate()
                .map(|(i, p)| p.map(|x| x * degree as f64 / (degree - i) as f64))
                .collect()
        })
        .collect()
}

/// A stretch across the sections: the control lines there, whose heights are read, and the same
/// about the slices' middles.
struct Part {
    heights: Vec<Across>,
    about: Vec<Across>,
}

impl Part {
    /// Whether the slices are proved apart and clear of themselves over the stretch, about the
    /// middle turning the way of the second of `n`.
    fn apart(
        &self,
        pieces: &[core::ops::RangeInclusive<usize>],
        n: [Vec3; 2],
        slack: f64,
        halvings: usize,
    ) -> bool {
        if self.rises(n[0], slack) && self.turns(pieces, n[1], slack) {
            return true;
        }
        let Some(left) = halvings.checked_sub(1) else {
            return false;
        };
        let halves = |net: &[Across]| -> Option<(Vec<Across>, Vec<Across>)> {
            let of = |c: &Across| split(c, 0.5).ok();
            net.iter()
                .map(of)
                .collect::<Option<Vec<_>>>()
                .map(|h| h.into_iter().unzip())
        };
        let (Some((h0, h1)), Some((g0, g1))) = (halves(&self.heights), halves(&self.about)) else {
            return false;
        };
        [(h0, g0), (h1, g1)]
            .into_iter()
            .all(|(heights, about)| Self { heights, about }.apart(pieces, n, slack, left))
    }

    /// Whether every line only rises along `n`, or every line only falls.
    fn rises(&self, n: Vec3, slack: f64) -> bool {
        [1.0, -1.0].into_iter().any(|side| {
            self.heights.iter().all(|c| {
                c.windows(2).all(|w| match w {
                    &[a, b] => side * (Vec3::from(b) - Vec3::from(a)).dot(n) > slack,
                    _ => true,
                })
            })
        })
    }

    /// Whether every two control points of a piece, in order, turn one way about the middle.
    fn turns(&self, pieces: &[core::ops::RangeInclusive<usize>], n: Vec3, slack: f64) -> bool {
        let over = |a: &Across, b: &Across| {
            a.iter().all(|&p| {
                b.iter().all(|&q| {
                    let (p, q) = (Vec3::from(p), Vec3::from(q));
                    p.cross(q).dot(n) > slack * (p.length() + q.length())
                })
            })
        };
        pieces.iter().all(|piece| {
            let Some(held) = self.about.get(piece.clone()) else {
                return false;
            };
            held.iter()
                .enumerate()
                .all(|(i, a)| held.iter().skip(i + 1).all(|b| over(a, b)))
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);
    const ZONE: f64 = 1.0e-5;

    /// The skin of one span across that is `[sx, sy, x, z]` at `v` by the Bernstein coefficients
    /// of each: the polygon `ring` that many times as large each way, moved by `x`, at height `z`.
    fn skin<const N: usize>(ring: &[[f64; 2]], rows: [[f64; 4]; N]) -> NurbsSurface<3> {
        let closed: Vec<_> = ring.iter().chain(ring.first()).collect();
        let points = closed
            .iter()
            .flat_map(|&&[a, b]| rows.map(|[sx, sy, x, z]| [a * sx + x, b * sy, z]))
            .collect();
        let count = closed.len();
        let mut along = vec![0.0];
        along.extend((0..count).map(|i| i as f64));
        along.push((count - 1) as f64);
        let across = [[0.0; N], [1.0; N]].concat();
        NurbsSurface::new(
            KnotVector::new(1, along).unwrap(),
            KnotVector::new(N - 1, across).unwrap(),
            Net::new(count, N, points).unwrap(),
            None,
        )
        .unwrap()
    }

    const SQUARE: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    /// Seen whole from no point near its middle.
    const HOOK: [[f64; 2]; 6] = [
        [0.0, 0.0],
        [9.0, 0.0],
        [9.0, 9.0],
        [8.0, 9.0],
        [8.0, 1.0],
        [0.0, 1.0],
    ];

    #[test]
    fn slices_are_apart_where_they_shrink_to_the_point_alone() {
        let to_point = [
            [1.0, 1.0, 0.0, 0.0],
            [0.6, 0.7, 9.0, 1.0],
            [0.0, 0.0, 3.0, 2.0],
        ];
        let s = skin(&SQUARE, to_point);
        assert!(apart(&s, UP));
        assert_eq!(pinched(&s, ZONE), None);
        // the shape is not proved, and nothing is wrong with it
        let s = skin(&HOOK, to_point);
        assert!(!apart(&s, UP));
        assert_eq!(pinched(&s, ZONE), None);
        // back down on the way
        let s = skin(
            &SQUARE,
            [
                [1.0, 1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0, 3.0],
                [0.0, 0.0, 0.0, 2.0],
            ],
        );
        assert!(!apart(&s, UP));
    }

    /// The scale `(1 - v)(1 - 141 v / 125)`, of coefficients `1, -8 / 125, 0`, is 0 at 125 / 141 too,
    /// both ways across or one way alone.
    #[test]
    fn a_slice_that_is_a_point_or_a_line_before_the_end_is_a_pinch() {
        for (rows, turned_over) in [
            (
                [
                    [1.0, 1.0, 0.0, 0.0],
                    [-0.064, -0.064, 9.0, 1.0],
                    [0.0, 0.0, 3.0, 2.0],
                ],
                false,
            ),
            (
                [
                    [1.0, 1.0, 0.0, 0.0],
                    [0.5, -0.064, 9.0, 1.0],
                    [0.0, 0.0, 3.0, 2.0],
                ],
                true,
            ),
        ] {
            for ring in [&SQUARE[..], &HOOK] {
                let s = skin(ring, rows);
                assert!(!apart(&s, UP));
                let pinch = pinched(&s, ZONE).unwrap();
                assert!((pinch.at - 125.0 / 141.0).abs() < 1.0e-9, "{pinch:?}");
                assert_eq!(pinch.turned_over, turned_over, "{pinch:?}");
            }
        }
    }

    /// Level slices of a square, up to 2.25 at `v = 3 / 4` and back to 2. Moved sideways the slice
    /// after the turn crosses the one before it at its height; about one middle, the later is
    /// inside the earlier.
    #[test]
    fn slices_cross_where_they_come_back_down_beside_themselves() {
        let rows = |x: f64| {
            [
                [1.0, 1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0, 3.0],
                [0.0, 0.0, x, 2.0],
            ]
        };
        for (x, want) in [(4.0, true), (0.0, false)] {
            assert_eq!(
                sinks(&skin(&SQUARE, rows(x)), (Point3::ORIGIN, UP), ZONE),
                want,
                "{x}"
            );
        }
    }
}
