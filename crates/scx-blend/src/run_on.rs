// Written for solidcorex. Apache-2.0.
//! An end face's net run on past its own domain for a blend's end rib (row `PF6102`): how far
//! it is run on for the cut ([`run_on`]), and the proof, on the net the face takes, that what
//! the ribs use of it is one sheet with the old face ([`one_sheet`]).

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Surface, SurfaceError};

use crate::geom::GeomError;

/// Pieces one question of [`one_sheet`] or [`regular_past`] is cut into at most; one not
/// settled by then is answered no, and the rib is refused.
const PIECES: usize = 512;

/// A net continued past its own domain ([`run_on`]).
#[derive(Debug, Clone)]
pub(crate) struct Continued {
    /// The continued net.
    pub(crate) surface: Surface,
    /// The box it was asked over ([`scx_surface::extend`]).
    pub(crate) to: Extent2d,
}

/// `open` along the directions `s` has ends in, `round` along those it repeats along.
pub(crate) fn along(s: &Surface, open: Extent2d, round: Extent2d) -> Extent2d {
    let d = s.domain();
    let pick = |period: Option<f64>, open: Extent1d, round: Extent1d| {
        if period.is_some() { round } else { open }
    };
    Extent2d::from_intervals(
        pick(d.u.period(), open.x_interval(), round.x_interval()),
        pick(d.v.period(), open.y_interval(), round.y_interval()),
    )
}

/// The net `n` run on past each side of its domain the blend, in the box `blend`, is not
/// certified clear of, over a domain holding `with` too (the box a rail end already took it
/// to); `None` where it is clear of every side, or no step past them is proved regular.
///
/// The net is continued by its end pieces' own polynomials
/// ([`scx_surface::extend`], as the face takes it), within `tol` of them; a direction it
/// repeats along has no side and is not continued. How far is a search only:
/// the blend's distance from the rail ends `p` over the net's speed at their feet, no more
/// than the domain's own length, every side halved together until the continuation is regular
/// all over ([`regular_past`]). Which sheet a rib then runs on is [`one_sheet`]'s to prove.
pub(crate) fn run_on(
    n: &NurbsSurface<3>,
    with: Option<Extent2d>,
    blend: Extent3d,
    (p, tol): ([Point3; 2], f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Continued>, GeomError> {
    const STEPS: usize = 6;
    let d = n.domain();
    let own = Surface::Nurbs(Arc::new(n.clone()));
    let at = sides(d);
    let mut open = [false; 4];
    for (k, (open, &x)) in open.iter_mut().zip(&at).enumerate() {
        budget.charge(1)?;
        let axis = if k % 2 == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        let mut row = at;
        if let Some(far) = row.get_mut((k + 2) % 4) {
            *far = x;
        }
        *open = n.period(axis).is_none()
            && boxed(row)
                .and_then(|r| own.box_over(r))
                .is_none_or(|b| b.intersect(blend).is_some());
    }
    if !open.contains(&true) {
        return Ok(None);
    }
    let mut by = [0.0_f64; 2];
    for q in p {
        let foot = match own.invert(q, None, None, budget, stop) {
            Ok(i) => i.into_foot(),
            Err(SurfaceError::Exhausted(x)) => return Err(GeomError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(GeomError::Stopped),
            Err(_) => return Ok(None),
        };
        let jet = own.jet::<1>(foot.at, [Approach::Above; 2]);
        let most = Extent3d::from_point(q)
            .map_or(blend, |x| blend.union(x))
            .size()
            .length()
            + foot.distance;
        for (by, s) in by.iter_mut().zip([jet.get(1, 0), jet.get(0, 1)]) {
            *by = by.max(most / s.map_or(0.0, Vec3::length));
        }
    }
    let [u, v] = by;
    let mut by = [u.min(d.x_length()), v.min(d.y_length())];
    for _ in 0..STEPS {
        let [u, v] = by;
        by = [0.5 * u, 0.5 * v];
        let mut to = at;
        for ((x, open), out) in to.iter_mut().zip(open).zip([-u, -v, u, v]) {
            if open {
                *x += out;
            }
        }
        let Some(to) = boxed(to).map(|b| with.map_or(b, |w| b.union(w))) else {
            return Ok(None);
        };
        let Ok(surface) = scx_surface::extend(&own, to).map(|x| x.surface) else {
            continue;
        };
        if regular_past(&surface, d, along(&own, to, d), budget, stop)?
            && scx_surface::extended_within(&own, to).is_some_and(|m| m <= tol)
        {
            return Ok(Some(Continued { surface, to }));
        }
    }
    Ok(None)
}

/// Whether what the ribs in the uv boxes `ribs` use of `on`, the net the face takes, is one
/// sheet with the old face, which may use the whole domain of `own`: `on` is `own` continued
/// past its ends ([`scx_surface::extend`]), read over every rib the face has, whatever nets they
/// were cut on. Along a direction the net repeats a rib may cross the seam: its box is then past
/// the domain there, and stands for the net a period on. A period is recorded where the two ends
/// meet within rounding only ([`NurbsSurface::with_period`]), and across such a cut the net
/// jumps, which no derivative tells; so a seam is crossed only where the ends of `on` are one
/// row to the bit ([`wraps`]), and any other is an end, no box here passing it.
///
/// The old face is as it was: the ends continued are clamped, so `on` is `own` bit for bit on
/// its domain. A rib's ends lie on the old face's edges, so past the old domain the face gains
/// nothing outside the boxes of its ribs. It is one sheet where
///
/// - the net is regular over all of its domain past `own`'s ([`regular_past`]);
/// - about each rib's box `r` there is a larger one the net maps one to one ([`injective`]);
/// - and what `r` holds past `own` is clear of all the face may use outside that larger box:
///   the rest of `own`, and the other ribs' boxes past it ([`outside`], [`apart`]).
///
/// Two points of the face at one place would then both lie in one such larger box, or both in
/// `own`, where the face was simple before.
pub(crate) fn one_sheet(
    own: &NurbsSurface<3>,
    on: &Surface,
    ribs: &[Extent2d],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    let Surface::Nurbs(net) = on else {
        return Ok(false);
    };
    let (d, to) = (own.domain(), net.domain());
    let kept = [
        (ParamAxis::U, d.x_interval(), to.x_interval()),
        (ParamAxis::V, d.y_interval(), to.y_interval()),
    ]
    .into_iter()
    .all(|(axis, d, to)| {
        own.period(axis) == net.period(axis) && (d == to || own.knot_vector(axis).is_clamped())
    });
    let wraps = [ParamAxis::U, ParamAxis::V].map(|axis| wraps(net, axis));
    let along = |open: Extent2d, round: Extent2d| {
        let pick = |wraps: bool, open: Extent1d, round: Extent1d| if wraps { round } else { open };
        Extent2d::from_intervals(
            pick(wraps[0], open.x_interval(), round.x_interval()),
            pick(wraps[1], open.y_interval(), round.y_interval()),
        )
    };
    let within = |r: Extent2d| {
        let to = along(to, r);
        r.union(to) == to
    };
    if !kept || !ribs.iter().all(|&r| within(r)) {
        return Ok(false);
    }
    if !regular_past(on, d, to, budget, stop)? {
        return Ok(false);
    }
    let past = |r: Extent2d| less(r, along(d, r));
    'ribs: for (i, &r) in ribs.iter().enumerate() {
        let gained = past(r);
        if gained.is_empty() {
            continue;
        }
        let jet = on.jet::<1>(r.mid(), [Approach::Above; 2]);
        let (Some(b), Some(su), Some(sv)) = (on.box_over(r), jet.get(1, 0), jet.get(0, 1)) else {
            return Ok(false);
        };
        // a search only: the larger box by the rib's own size on every side, then nearer
        let size = b.size().length();
        for share in [0.5, 0.25, 0.125] {
            let (du, dv) = (share * size / su.length(), share * size / sv.length());
            let Some(about) = boxed([
                r.x_min() - du,
                r.y_min() - dv,
                r.x_max() + du,
                r.y_max() + dv,
            ])
            .and_then(|x| x.intersect(along(to, x))) else {
                return Ok(false);
            };
            if !injective(on, about, budget, stop)? {
                continue;
            }
            let others = ribs.iter().enumerate().filter(|&(j, _)| j != i);
            let used = core::iter::once(d).chain(others.flat_map(|(_, &o)| past(o)));
            let mut rest = Vec::new();
            for q in used {
                let Some(q) = outside(on, wraps, q, about) else {
                    return Ok(false);
                };
                rest.extend(q);
            }
            if apart(on, &gained, &rest, budget, stop)? {
                continue 'ribs;
            }
        }
        return Ok(false);
    }
    Ok(true)
}

/// Whether `n` repeats along `axis` with no jump at its cut: it has a period there, exactly its
/// domain's length, and its two end rows are the same points and weights, and the same `w P`,
/// which a rational net is evaluated on: points divided from unequal ones can round to one. The
/// ends of such a net are clamped, so the end rows are its end curves.
fn wraps(n: &NurbsSurface<3>, axis: ParamAxis) -> bool {
    let d = n.domain();
    let e = match axis {
        ParamAxis::U => d.x_interval(),
        ParamAxis::V => d.y_interval(),
    };
    // the difference and what its rounding left
    let (l, left) = scx_num::eft::two_sum(e.max(), -e.min());
    n.period(axis) == Some(l)
        && left == 0.0
        && n.knot_vector(axis).is_clamped()
        && meet(n.points(), axis)
        && n.weights().is_none_or(|w| meet(w, axis))
        && n.weighted_points().is_none_or(|h| meet(h, axis))
}

/// Whether the first and last rows of `net` along `axis` are the same.
fn meet<P: PartialEq>(net: &Net<P>, axis: ParamAxis) -> bool {
    match axis {
        ParamAxis::U => net.row(0) == net.row(net.nrows().saturating_sub(1)),
        ParamAxis::V => net.rows().all(|r| r.first() == r.last()),
    }
}

/// Boxes covering `a` outside `about`, a box less than a turn wide. Along a direction `s`
/// `wraps`, `a` is taken a whole number of periods over into the turn that starts where `about`
/// does, rounded outward, so a part of it `about` holds a period on is not left in. `None` where
/// a copy has no finite box: nothing is then known of it.
fn outside(s: &Surface, wraps: [bool; 2], a: Extent2d, about: Extent2d) -> Option<Vec<Extent2d>> {
    let copies = |period: Option<f64>, a: Extent1d, about: Extent1d| -> Option<Vec<Extent1d>> {
        let Some(p) = period else {
            return Some(vec![a]);
        };
        let turn = Extent1d::new(about.min(), (Ivl::from(about.min()) + Ivl::from(p)).hi)?;
        if a.length() >= p {
            return Some(vec![turn]);
        }
        let first = ((about.min() - a.min()) / p).floor();
        let mut out = Vec::new();
        for k in [-1.0, 0.0, 1.0, 2.0] {
            let by = Ivl::from(first + k) * Ivl::from(p);
            let (lo, hi) = (Ivl::from(a.min()) + by, Ivl::from(a.max()) + by);
            out.extend(Extent1d::new(lo.lo, hi.hi)?.intersect(turn));
        }
        Some(out)
    };
    let d = s.domain();
    let us = copies(
        d.u.period().filter(|_| wraps[0]),
        a.x_interval(),
        about.x_interval(),
    )?;
    let vs = copies(
        d.v.period().filter(|_| wraps[1]),
        a.y_interval(),
        about.y_interval(),
    )?;
    Some(
        us.iter()
            .flat_map(|&u| vs.iter().map(move |&v| Extent2d::from_intervals(u, v)))
            .flat_map(|q| less(q, about))
            .collect(),
    )
}

/// Whether `s` is regular over all of `to` outside `own`: cut until each piece holds its
/// normals in one cone under a quarter turn, so its normal vanishes nowhere, the old sides
/// included.
fn regular_past(
    s: &Surface,
    own: Extent2d,
    to: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    settled(s, less(to, own), budget, stop, |r| {
        s.normal_cone_over(r).is_some()
    })
}

/// Whether `s` is proved one to one over `about`, a convex box: with `a`, `b` its partials at
/// the middle, `m0`, `m1` their dual pair and `D` the partials of `(m0 . S, m1 . S)` in the
/// parameters scaled by `|a|`, `|b|`, the symmetric part of `D` is positive definite over
/// every piece of the box. Then for two of its points `x`, `y` the integral of
/// `(y - x) . D (y - x)` along the segment between them, which stays in the box, is positive,
/// so their images under that linear map of `S` differ, and so do their places.
fn injective(
    s: &Surface,
    about: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    let jet = s.jet::<1>(about.mid(), [Approach::Above; 2]);
    let (Some(a), Some(b)) = (jet.get(1, 0), jet.get(0, 1)) else {
        return Ok(false);
    };
    let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
    let det = aa * bb - ab * ab;
    if det.is_nan() || det <= 0.0 {
        return Ok(false);
    }
    // any fixed numbers serve: a poor pair only fails the test
    let (la, lb) = (aa.sqrt(), bb.sqrt());
    let m0 = (a * bb - b * ab) * (la / det);
    let m1 = (b * aa - a * ab) * (lb / det);
    let along = |m: Vec3, d: Vec3<Ivl>, l: f64| {
        (d.x * Ivl::from(m.x) + d.y * Ivl::from(m.y) + d.z * Ivl::from(m.z)) / Ivl::from(l)
    };
    settled(s, vec![about], budget, stop, |r| {
        let Some(j) = s.jet_over(r) else {
            return false;
        };
        let (p, q) = (along(m0, j.su, la), along(m1, j.sv, lb));
        let off = (along(m0, j.sv, lb) + along(m1, j.su, la)) * Ivl::from(0.5);
        p.is_positive()
            && q.is_positive()
            && (Ivl::from(p.lo) * Ivl::from(q.lo) - off.square()).is_positive()
    })
}

/// Whether the images of `these` and `those` are proved clear of each other: each pair cut,
/// the larger in space first, until its boxes are apart. [`PIECES`] boxes are placed at most,
/// and as many pairs; more asked at once is not begun.
fn apart(
    s: &Surface,
    these: &[Extent2d],
    those: &[Extent2d],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, GeomError> {
    let mut placed = these.len().saturating_add(those.len());
    let pairs = these.len().saturating_mul(those.len());
    if placed > PIECES || pairs > PIECES {
        return Ok(false);
    }
    let mut place = |rs: &[Extent2d]| -> Result<Option<Vec<(Extent2d, Extent3d)>>, GeomError> {
        let mut out = Vec::with_capacity(rs.len());
        for &r in rs {
            read(budget, stop)?;
            let Some(b) = s.box_over(r) else {
                return Ok(None);
            };
            out.push((r, b));
        }
        Ok(Some(out))
    };
    let (Some(a), Some(b)) = (place(these)?, place(those)?) else {
        return Ok(false);
    };
    let clear = |x: &(Extent2d, Extent3d), y: &(Extent2d, Extent3d)| x.1.intersect(y.1).is_none();
    let mut left = Vec::new();
    for x in &a {
        left.extend(b.iter().filter(|y| !clear(x, y)).map(|&y| (*x, y)));
    }
    while let Some((x, y)) = left.pop() {
        let (cut, whole) = if x.1.size().length() >= y.1.size().length() {
            (x, y)
        } else {
            (y, x)
        };
        let halves = halved(s, cut.0);
        placed += halves.len();
        if halves.len() != 2 || placed > PIECES {
            return Ok(false);
        }
        let Some(halves) = place(&halves)? else {
            return Ok(false);
        };
        left.extend(
            halves
                .into_iter()
                .filter(|h| !clear(h, &whole))
                .map(|h| (h, whole)),
        );
    }
    Ok(true)
}

/// Whether `holds` is so of every piece of `boxes`, each cut in [`halved`] until it is. The pieces
/// read and those left to read are [`PIECES`] together at most.
fn settled(
    s: &Surface,
    mut boxes: Vec<Extent2d>,
    budget: &mut Budget,
    stop: &Stop,
    holds: impl Fn(Extent2d) -> bool,
) -> Result<bool, GeomError> {
    let mut asked = boxes.len();
    if asked > PIECES {
        return Ok(false);
    }
    while let Some(r) = boxes.pop() {
        read(budget, stop)?;
        if holds(r) {
            continue;
        }
        let parts = halved(s, r);
        asked += parts.len();
        if parts.len() != 2 || asked > PIECES || !(r.x_length() > 0.0 || r.y_length() > 0.0) {
            return Ok(false);
        }
        boxes.extend(parts);
    }
    Ok(true)
}

/// One box read: charged, and the stop polled.
fn read(budget: &mut Budget, stop: &Stop) -> Result<(), GeomError> {
    budget.charge(1)?;
    if stop.is_set() {
        return Err(GeomError::Stopped);
    }
    Ok(())
}

/// `r` cut across the middle of its side the longer in space, as the partials at its middle
/// read it.
fn halved(s: &Surface, r: Extent2d) -> Vec<Extent2d> {
    let m = r.mid();
    let jet = s.jet::<1>(m, [Approach::Above; 2]);
    let speed = |d: Option<Vec3>| d.map_or(0.0, Vec3::length);
    let along_u = speed(jet.get(1, 0)) * r.x_length() >= speed(jet.get(0, 1)) * r.y_length();
    let two = if along_u {
        [
            [r.x_min(), r.y_min(), m.x, r.y_max()],
            [m.x, r.y_min(), r.x_max(), r.y_max()],
        ]
    } else {
        [
            [r.x_min(), r.y_min(), r.x_max(), m.y],
            [r.x_min(), m.y, r.x_max(), r.y_max()],
        ]
    };
    two.into_iter().filter_map(boxed).collect()
}

/// Boxes covering `a` outside `b`: none where `b` holds it.
fn less(a: Extent2d, b: Extent2d) -> Vec<Extent2d> {
    let Some(i) = a.intersect(b) else {
        return vec![a];
    };
    let (x, y) = (a.x_interval(), a.y_interval());
    let mut out = Vec::new();
    let mut push = |x: Option<Extent1d>, y: Option<Extent1d>| {
        if let (Some(x), Some(y)) = (x, y) {
            out.push(Extent2d::from_intervals(x, y));
        }
    };
    let strip = |lo: f64, hi: f64| (lo < hi).then(|| Extent1d::new(lo, hi)).flatten();
    push(strip(x.min(), i.x_min()), Some(y));
    push(strip(i.x_max(), x.max()), Some(y));
    push(Some(i.x_interval()), strip(y.min(), i.y_min()));
    push(Some(i.x_interval()), strip(i.y_max(), y.max()));
    out
}

const fn sides(b: Extent2d) -> [f64; 4] {
    [b.x_min(), b.y_min(), b.x_max(), b.y_max()]
}

fn boxed(s: [f64; 4]) -> Option<Extent2d> {
    let [a, b, c, d] = s;
    Extent2d::from_bounds(a, b, c, d)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::{
        Continued, Extent2d, Extent3d, GeomError, Net, NurbsSurface, PIECES, ParamAxis, Point3,
        Surface, apart, boxed, one_sheet, run_on, settled,
    };
    use scx_num::budget::{Budget, Stop};
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    use std::sync::Arc;

    /// `net` over `[0, to]` by `[0, 1]`, of degree 1 in `v`, run on past `u = to` for a blend
    /// round `at`.
    fn past(
        net: Vec<[f64; 3]>,
        weights: Option<Vec<f64>>,
        to: f64,
        at: [f64; 3],
    ) -> Option<Continued> {
        let degree = net.len() / 2 - 1;
        let rows = net.len() / 2;
        let knots = |hi: f64, d: usize| {
            let mut k = vec![0.0; d + 1];
            k.extend(vec![hi; d + 1]);
            KnotVector::new(d, k).unwrap()
        };
        let w = weights.map(|w| Net::new(rows, 2, w).unwrap());
        let net = Net::new(rows, 2, net).unwrap();
        let n = NurbsSurface::new(knots(to, degree), knots(1.0, 1), net, w).unwrap();
        let q = Point3::new(at[0], at[1], at[2]);
        let half = scx_num::vector3d::Vec3::new(0.3, 0.3, 0.3);
        let blend = Extent3d::from_corners(q - half, q + half).unwrap();
        let feet =
            [0.25, 0.75].map(|v| Surface::Nurbs(Arc::new(n.clone())).point(Point2::new(to, v)));
        run_on(
            &n,
            None,
            blend,
            (feet, 1e-5),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// The net of `rows` by `cols` points of degree `[du, dv]` over clamped knots, whole ones
    /// inside.
    fn net(
        [rows, cols]: [usize; 2],
        [du, dv]: [usize; 2],
        points: Vec<[f64; 3]>,
    ) -> NurbsSurface<3> {
        let knots = |n: usize, d: usize| {
            let spans = u32::try_from(n - d).unwrap();
            let mut k = vec![0.0; d];
            k.extend((0..=spans).map(f64::from));
            k.extend(vec![f64::from(spans); d]);
            KnotVector::new(d, k).unwrap()
        };
        let points = Net::new(rows, cols, points).unwrap();
        NurbsSurface::new(knots(rows, du), knots(cols, dv), points, None).unwrap()
    }

    /// The polyline through `at` in (x, z), a span to each leg, carried along y over 0..1.
    fn folded(at: &[[f64; 2]]) -> NurbsSurface<3> {
        let points = at
            .iter()
            .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        net([at.len(), 2], [1, 1], points)
    }

    /// `n` as a face over `to` takes it.
    fn installed(n: &NurbsSurface<3>, to: Extent2d) -> Surface {
        let own = Surface::Nurbs(Arc::new(n.clone()));
        scx_surface::extend(&own, to).unwrap().surface
    }

    /// Whether `n` run on over `to` is one sheet for `ribs`, taken in either order.
    fn holds(n: &NurbsSurface<3>, to: [f64; 4], ribs: &[[f64; 4]]) -> bool {
        let on = installed(n, boxed(to).unwrap());
        let mut ribs: Vec<Extent2d> = ribs.iter().map(|&r| boxed(r).unwrap()).collect();
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let first = one_sheet(n, &on, &ribs, budget, stop).unwrap();
        ribs.reverse();
        let back = one_sheet(n, &on, &ribs, budget, stop).unwrap();
        assert_eq!(first, back, "the ribs' order decides");
        first
    }

    /// A smooth tube, `z = v` over 0..1, its section a U whose two arms lean together: about 1
    /// apart at `v = 1.4`, they cross at `v = 2`. It repeats along `u` every 8, its seam up the
    /// middle of the left arm's inner wall, `u` in 7.5..8.5; the right arm's is `u` in 5.5..6.5.
    fn leaning_tube() -> NurbsSurface<3> {
        let ring = [
            ([1.0, 3.0], 0.5),
            ([1.0, 5.0], 1.0),
            ([0.0, 5.0], 1.0),
            ([0.0, 0.0], 0.0),
            ([5.0, 0.0], 0.0),
            ([5.0, 5.0], -1.0),
            ([4.0, 5.0], -1.0),
            ([4.0, 1.0], 0.0),
            ([1.0, 1.0], 0.0),
            ([1.0, 3.0], 0.5),
        ];
        let points = ring
            .into_iter()
            .flat_map(|([x, y], lean)| [[x, y, 0.0], [x + lean, y, 1.0]])
            .collect();
        net([10, 2], [2, 1], points)
            .with_period(ParamAxis::U)
            .unwrap()
    }

    /// Run on past `v = 1` over a box padded past the seam, the net keeps its period, and a rib
    /// across the seam, written on either side of it, is held with the other arm's: either alone
    /// is one sheet up to `v = 2.05`, both only short of the crossing.
    #[test]
    fn ribs_past_v_are_proved_together_across_a_seam_in_u() {
        let n = leaning_tube();
        let right = |top: f64| [5.6, 0.9, 6.4, top];
        let to = [-0.4, 0.0, 8.7, 2.3];
        let on = installed(&n, boxed(to).unwrap());
        assert_eq!(on.domain().u.period(), Some(8.0));
        assert!(holds(&n, to, &[right(2.05)]));
        for turn in [0.0, -8.0, 8.0] {
            let left = |top: f64| [7.6 + turn, 0.9, 8.4 + turn, top];
            assert!(holds(&n, to, &[left(2.05)]), "{turn}");
            assert!(holds(&n, to, &[left(1.4), right(1.4)]), "{turn}");
            assert!(!holds(&n, to, &[left(2.05), right(2.05)]), "{turn}");
        }
        // nothing is wider than the turn
        assert!(!holds(&n, to, &[[0.1, 0.9, 8.3, 1.4]]));
    }

    /// t2's net (review 1222qW): a ring whose last end stands `(v - 1.25) / 2^30` off its first,
    /// within the rounding a period is recorded at. Run on to `v = 1.5` the last span has passed
    /// the first and the two lie over each other by the cut, and no derivative says so. A rib
    /// across the cut there is not one sheet; on the ring whose ends are one row it is, and a rib
    /// clear of the cut is on either.
    #[test]
    fn a_ring_closed_within_rounding_only_is_not_crossed_at_its_cut() {
        let ring = |gap: [f64; 2]| {
            let xy = [
                [0.0, 0.0],
                [0.0, 1.0],
                [0.0, 2.0],
                [-1.0, 3.0],
                [-3.0, 2.0],
                [-3.0, -2.0],
                [-1.0, -3.0],
                [0.0, -2.0],
                [0.0, -1.0],
            ];
            let mut points: Vec<[f64; 3]> = xy
                .into_iter()
                .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 1.0]])
                .collect();
            points.extend([[0.0, gap[0], 0.0], [0.0, gap[1], 1.0]]);
            net([10, 2], [2, 1], points)
                .with_period(ParamAxis::U)
                .unwrap()
        };
        let unit = 1.0 / f64::from(1_u32 << 30);
        let to = [0.0, 0.0, 8.0, 1.5];
        let (across, clear) = ([-0.3, 0.9, 0.3, 1.5], [3.7, 0.9, 4.3, 1.5]);
        let off = ring([-1.25 * unit, -0.25 * unit]);
        assert!(!holds(&off, to, &[across]));
        assert!(!holds(&off, to, &[across, clear]));
        assert!(holds(&off, to, &[clear]));
        let one = ring([0.0; 2]);
        assert!(holds(&one, to, &[across]));
        assert!(holds(&one, to, &[across, clear]));
    }

    /// t2's rational ring (review 1222sJ): weight 3 all round, `w y` 7 on its first row and the next
    /// float up on its last. Both divide to one point, so the points and the weights meet, but the
    /// end curves are `2^-50 / 3` apart. A rib across the cut is refused there, held where the last
    /// row is the first's own, and a rib clear of the cut is held on both.
    #[test]
    fn a_rational_ring_whose_end_points_only_round_to_one_is_not_crossed_at_its_cut() {
        let ring = |last: f64| {
            let xy = [
                [0.0, 7.0],
                [0.0, 10.0],
                [0.0, 13.0],
                [-3.0, 16.0],
                [-9.0, 13.0],
                [-9.0, 1.0],
                [-3.0, -2.0],
                [0.0, 1.0],
                [0.0, 4.0],
                [0.0, last],
            ];
            let points = xy
                .into_iter()
                .flat_map(|[x, y]| [[x, y, 0.0], [x, y, 3.0]])
                .collect();
            let whole = net([10, 2], [2, 1], points);
            let n = NurbsSurface::from_homogeneous(
                whole.knot_vector(ParamAxis::U).clone(),
                whole.knot_vector(ParamAxis::V).clone(),
                whole.points().clone(),
                Net::new(10, 2, vec![3.0; 20]).unwrap(),
            )
            .unwrap();
            assert_eq!(n.points().row(0), n.points().row(9));
            n.with_period(ParamAxis::U).unwrap()
        };
        let to = [0.0, 0.0, 8.0, 1.5];
        let (across, clear) = ([-0.3, 0.9, 0.3, 1.5], [3.7, 0.9, 4.3, 1.5]);
        let off = ring(7.0_f64.next_up());
        assert!(!holds(&off, to, &[across]));
        assert!(!holds(&off, to, &[across, clear]));
        assert!(holds(&off, to, &[clear]));
        let one = ring(7.0);
        assert!(holds(&one, to, &[across]));
        assert!(holds(&one, to, &[across, clear]));
    }

    /// The box a rail end took the face to is padded past the seam: the net run on for the arc
    /// is the one the face takes over that box, the direction round not continued.
    #[test]
    fn a_net_run_on_with_a_box_past_its_seam_is_the_one_the_face_takes() {
        let n = leaning_tube();
        let feet =
            [7.6, 8.4].map(|u| Surface::Nurbs(Arc::new(n.clone())).point(Point2::new(u, 1.0)));
        let blend = Extent3d::from_corners(Point3::new(1.2, 1.5, 0.5), Point3::new(2.1, 4.5, 1.3));
        let with = boxed([-0.1, -0.1, 8.6, 1.1]);
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let on = run_on(&n, with, blend.unwrap(), (feet, 1e-5), budget, stop)
            .unwrap()
            .unwrap();
        assert!(on.to.y_max() > 1.1, "{:?}", on.to);
        assert_eq!(on.surface, installed(&n, on.to));
        assert_eq!(on.surface.domain().u.period(), Some(8.0));
        // with a second rib's box, in either order, the same net
        let more = boxed([0.0, -0.3, 8.0, 1.2]).unwrap();
        assert_eq!(
            installed(&n, on.to.union(more)),
            installed(&n, more.union(on.to))
        );
    }

    /// Neither question places or reads more boxes than it says, and one asked over too many at
    /// once reads none.
    #[test]
    fn a_question_is_held_to_its_pieces() {
        let n = folded(&[[0.0, 0.0], [1.0, 0.0]]);
        let s = Surface::Nurbs(Arc::new(n.clone()));
        let (b, stop) = (n.domain(), &Stop::new());
        let most = || Budget::new(PIECES as u64);
        // a box is never clear of itself
        assert!(!apart(&s, &[b], &[b], &mut most(), stop).unwrap());
        assert!(!settled(&s, vec![b], &mut most(), stop, |_| false).unwrap());
        let mut none = Budget::new(0);
        let many = vec![b; 30];
        assert!(!apart(&s, &many, &many, &mut none, stop).unwrap());
        assert!(!settled(&s, vec![b; PIECES + 1], &mut none, stop, |_| true).unwrap());
    }

    /// A sheet folded in five points, simple itself, whose last leg run on past u = 4 passes
    /// through its first at u = 6, both sides as regular as a plane: a rib that stops short of
    /// it is on one sheet, one that reaches it is not.
    #[test]
    fn a_net_run_on_through_its_own_middle_is_not_one_sheet() {
        let n = folded(&[[0.0, 2.0], [2.0, 2.0], [2.0, -1.0], [1.0, -1.0], [1.0, 0.0]]);
        let to = [0.0, 0.0, 7.0, 1.0];
        assert!(holds(&n, to, &[[3.9, 0.3, 5.2, 0.6]]));
        assert!(!holds(&n, to, &[[3.9, 0.3, 6.2, 0.6]]));
    }

    /// Two ends leaning together, run on past opposite sides: they cross at (2, 2), a unit
    /// past each. Either alone is one sheet, and so are both short of the crossing.
    #[test]
    fn two_ribs_past_opposite_sides_are_proved_together() {
        let n = folded(&[[1.0, 1.0], [0.0, 0.0], [4.0, 0.0], [3.0, 1.0]]);
        let to = [-1.5, 0.0, 4.5, 1.0];
        let (low, high) = ([-1.3, 0.3, 0.1, 0.6], [2.9, 0.3, 4.3, 0.6]);
        assert!(holds(&n, to, &[low]));
        assert!(holds(&n, to, &[high]));
        assert!(!holds(&n, to, &[low, high]));
        let (low, high) = ([-0.6, 0.3, 0.1, 0.6], [2.9, 0.3, 3.6, 0.6]);
        assert!(holds(&n, to, &[low, high]));
    }

    /// `(u - (u + v)^2 / 5, v, 0)` over the unit square, whose normal vanishes on
    /// `u + v = 2.5`: run on to 1.4 past either high side it is regular, past both the new
    /// corner is not.
    #[test]
    fn two_ribs_past_adjacent_sides_are_held_to_the_corner_they_make() {
        let mut points = Vec::new();
        // the blossom of (u + v)^2 at the Bezier points of either direction
        for (u, uu) in [(0.0, 0.0), (0.5, 0.0), (1.0, 1.0)] {
            for (v, vv) in [(0.0, 0.0), (0.5, 0.0), (1.0, 1.0)] {
                points.push([u - (uu + 2.0 * u * v + vv) / 5.0, v, 0.0]);
            }
        }
        let n = net([3, 3], [2, 2], points);
        let (u, v) = ([0.9, 0.3, 1.35, 0.5], [0.3, 0.9, 0.5, 1.35]);
        assert!(holds(&n, [0.0, 0.0, 1.4, 1.0], &[u]));
        assert!(holds(&n, [0.0, 0.0, 1.0, 1.4], &[v]));
        assert!(!holds(&n, [0.0, 0.0, 1.4, 1.4], &[u, v]));
        let (u, v) = ([0.9, 0.3, 1.15, 0.5], [0.3, 0.9, 0.5, 1.15]);
        assert!(holds(&n, [0.0, 0.0, 1.2, 1.2], &[u, v]));
    }

    /// A stopped call answers so.
    #[test]
    fn the_proof_stops_when_told() {
        let n = folded(&[[0.0, 0.0], [1.0, 0.0]]);
        let to = boxed([0.0, 0.0, 2.0, 1.0]).unwrap();
        let on = installed(&n, to);
        let stop = Stop::new();
        stop.set();
        let got = one_sheet(&n, &on, &[to], &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(GeomError::Stopped)), "{got:?}");
    }

    /// `(u, (1 - u) v, u^2)` over `u` in 0..0.9: an open, regular side whose own polynomial
    /// shrinks to a point at `u = 1` and opens again past it. Run on, never as far as that.
    #[test]
    fn a_net_that_collapses_past_its_side_is_not_run_on_through_the_collapse() {
        let mut net = Vec::new();
        for (x, y, z) in [(0.0, 1.0, 0.0), (0.45, 0.55, 0.0), (0.9, 0.1, 0.81)] {
            net.extend([[x, 0.0, z], [x, y, z]]);
        }
        if let Some(Continued { to: over, .. }) = past(net, None, 0.9, [1.0, 0.0, 1.0]) {
            assert!(over.x_max() < 1.0, "{over:?}");
        }
    }

    /// `(u, v, u^2)` over 0..1: run on, the same parabola.
    #[test]
    fn a_regular_net_is_run_on_as_its_own_polynomial() {
        let mut net = Vec::new();
        for (x, z) in [(0.0, 0.0), (0.5, 0.0), (1.0, 1.0)] {
            net.extend([[x, 0.0, z], [x, 1.0, z]]);
        }
        let on = past(net, None, 1.0, [1.2, 0.5, 1.2]).unwrap();
        let (s, over) = (on.surface, on.to);
        assert!(over.x_max() > 1.2, "{over:?}");
        let p = s.point(Point2::new(1.2, 0.5));
        assert!(p.distance(Point3::new(1.2, 0.5, 1.44)) < 1e-12, "{p:?}");
    }

    /// `(u / w, v, 0)`, `w = 1 - u / 1.01`, over 0..1: `w` is 0.0099 at the side and gone at
    /// 1.01. Never run on as far as that.
    #[test]
    fn a_net_whose_weight_runs_out_past_its_side_is_not_run_on_so_far() {
        let w = 1.0 - 1.0 / 1.01;
        let net = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0 / w, 0.0, 0.0],
            [1.0 / w, 1.0, 0.0],
        ];
        let got = past(net, Some(vec![1.0, 1.0, w, w]), 1.0, [1.0 / w, 0.5, 0.0]);
        if let Some(Continued { to: over, .. }) = got {
            assert!(over.x_max() < 1.01, "{over:?}");
        }
    }
}
