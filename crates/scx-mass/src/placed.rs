// Written for solidcorex. Apache-2.0.
//! How far a placed copy's stored records stand from the exact image of its source's, and
//! what that can add to its mass properties (PF7112).
//!
//! [`Mass::moved`] is the mass of the source's exact image. A copy stored in `f64` is not
//! that image: its frames and control points are rounded. [`Placement::between`] reads both
//! bodies' records and bounds the difference, so it depends on nothing the transform
//! promises; [`Mass::placed`] adds the bound to the errors, or gives nothing where the bound
//! is over the accuracy asked, and the copy is integrated itself.
//!
//! **What must be the same.** Each face's id, kind, sizes, sense, knots and weights, the
//! regions on its sides, and every piece its integral runs along (`face::pieces`: the
//! pcurves, their intervals and senses, the joins, which uses are closed by a strip), to the
//! bit. So both integrals run over the same uv with the same strips and fans, and differ only
//! by `D(u, v) = S'(u, v) - M S(u, v)`, `M` the map. Anything else gives `None`: also a turn
//! whose rounded stretch the transform put into a radius or a plane's uv, so such a copy
//! measures itself (row PF7245).
//!
//! **The patches.** Let `e` bound `|D|`, `U, V` the source's derivatives, `a, b` those of
//! `D`. The area vector `S_u x S_v` differs by at most `B = U b + V a + a b`, so the area by
//! `∫B`. On the way from the image to the copy (`M S + s D`, `s` in `[0, 1]`) the patch sweeps
//! at most `e A*`, `A* = A0 + ∫ (U b + V a)/2 + a b/3`.
//!
//! - An analytic face's copy is an affine image of the source, `M'` on the frames, so `D` is
//!   the affine map `M' - M` at the face's points: with `n` the norm of its linear part `B` is
//!   within `(2 n + n^2)` of the area element itself, a pole's too.
//! - A net's `D` is the rational surface of the differenced homogeneous points
//!   `U_i = H'_i - R H_i - w_i t` on the same weights, bounded on each cell between knots from
//!   the control points that act there.
//! - A strip and a fan are ruled between points bounded so.
//!
//! **The walls.** A flux through a patch changes by its field's divergence over the volume
//! swept and by the flux through the wall its boundary sweeps, at most the field there times
//! `e` times the boundary's length. Neighbours' walls cancel only where their images of an
//! edge are the same bits, so every wall is counted: no closedness is assumed.
//!
//! With `L` the reach about the reference, a volume moment of degree `k` has a field within
//! `L^(k+1)` whose divergence is within `L^k`: it changes by at most `L^k (swept + L walls)`.

use scx_brep::{Brep, Face, FaceSide};
use scx_curve::{Curve, Curve2};
use scx_num::eft::two_prod;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::body::{counts_in_area, volume_sign};
use crate::closure::Strip;
use crate::face::{Corner, Path, Piece, pieces};
use crate::moved::{Motion, NEARLY_RIGID, off_rigid};
use crate::rounding::Sum;
use crate::spec::{Mass, MassErrors, RelAccuracy, Sym3};

/// Over every norm and rounding this module drops: a map as near rigid as
/// [`Placement::between`] takes stretches by under `1 + NEARLY_RIGID`, a frame's axes are
/// square to 8 roundings, and a bound's own arithmetic is a few hundred roundings.
const UP: f64 = 1.0 + 16.0 * NEARLY_RIGID;
/// The most the rational quarter arc's speed is over its radius: at its middle,
/// `4 (sqrt(2) - 1)` for a parameter over `[0, 1]`.
const QUARTER: f64 = 4.0 * (core::f64::consts::SQRT_2 - 1.0);
/// The parts a curved pcurve is enclosed in.
const PARTS: u32 = 4;
/// How far past a net's end, of its end span, a pcurve's enclosure may reach: the end pieces
/// run on there, and no control point's share grows by more than `(1 + 2 PAST)^degree`,
/// within [`UP`].
const PAST: f64 = 1e-9;

/// A copy's place: the rigid move from its source and bounds of how far its stored records
/// stand from the source's exact image under it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Placement {
    motion: Motion,
    /// The most a point stands off.
    drift: f64,
    /// The volume the volume faces, strips and fans sweep, and what the closure's own model
    /// (the tubes and balls it cannot count) may gain.
    swept: f64,
    /// Their walls' area.
    walls: f64,
    /// The counted area's change.
    area: f64,
    /// Each counted face's area times how far it stands off.
    shifted: f64,
}

/// What a patch adds.
#[derive(Clone, Copy, Default)]
struct Patch {
    /// The most a point stands off.
    e: f64,
    /// The area bound `A0`.
    a0: f64,
    /// `∫B`.
    b: f64,
    swept: f64,
    /// The image's largest derivatives, and the difference's.
    speed: [f64; 2],
    slip: [f64; 2],
}

/// `q - A p` for the point `p = h / w` and its stored image `q`, both times `w`; for a
/// direction `w = 0`. The sum of its error's bounds beside it. The products and the sum are
/// exact to a second rounding: a coordinate the map keeps to the bit gives 0, and a bound near 1e-32
/// of its size.
fn off(a: &Affine, h: [f64; 3], w: f64, q: [f64; 3]) -> (Vec3, f64) {
    let [x, y, z] = [a.x_axis(), a.y_axis(), a.z_axis()];
    let t = a.translation_part();
    let [hx, hy, hz] = h;
    let mut slack = 0.0;
    let mut row = |[a, b, c, t]: [f64; 4], q: f64| {
        let mut s = Sum::default();
        s.add(q);
        for (m, x) in [(t, w), (a, hx), (b, hy), (c, hz)] {
            let (p, e) = two_prod(-m, x);
            s.add(p);
            s.add(e);
        }
        slack += s.bound() + f64::MIN_POSITIVE;
        s.value()
    };
    let [qx, qy, qz] = q;
    let v = Vec3::new(
        row([x.x, y.x, z.x, t.x], qx),
        row([x.y, y.y, z.y, t.y], qy),
        row([x.z, y.z, z.z, t.z], qz),
    );
    (v, slack)
}

const fn array(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

/// The norm of [`off`] for a point.
fn off_point(a: &Affine, p: Point3, q: Point3) -> f64 {
    let (v, slack) = off(a, [p.x, p.y, p.z], 1.0, [q.x, q.y, q.z]);
    v.length() + slack
}

/// The norm of [`off`] for a direction.
fn off_dir(a: &Affine, p: Vec3, q: Vec3) -> f64 {
    let (v, slack) = off(a, array(p), 0.0, array(q));
    v.length() + slack
}

/// How far the affine map from the image of `f` to `g` stands off: its translation at the
/// frame's origin, and its linear part's norm.
fn off_frame(a: &Affine, f: &Frame, g: &Frame) -> (f64, f64) {
    let axes = [
        (f.x().as_vec(), g.x().as_vec()),
        (f.y().as_vec(), g.y().as_vec()),
        (f.z().as_vec(), g.z().as_vec()),
    ];
    let sum: f64 = axes
        .iter()
        .map(|&(p, q)| {
            let d = off_dir(a, p, q);
            d * d
        })
        .sum();
    (off_point(a, f.origin(), g.origin()), sum.sqrt())
}

/// The uv a face's pieces run over, and the lengths they run along `u` and along `v`.
struct Run {
    lo: [f64; 2],
    hi: [f64; 2],
    along: [f64; 2],
}

/// The length a piece runs along `u` and along `v`, at most, and its box.
fn run_of(p: &Piece<'_>) -> Run {
    let mut run = Run {
        lo: [f64::INFINITY; 2],
        hi: [f64::NEG_INFINITY; 2],
        along: [0.0; 2],
    };
    let mut hold = |i: usize, lo: f64, hi: f64, along: f64| {
        if let (Some(l), Some(h), Some(s)) =
            (run.lo.get_mut(i), run.hi.get_mut(i), run.along.get_mut(i))
        {
            *l = l.min(lo);
            *h = h.max(hi);
            *s += along;
        }
    };
    match p.path {
        Path::Segment { a, d } => {
            let b = a + d;
            hold(0, a.x.min(b.x), a.x.max(b.x), d.x.abs());
            hold(1, a.y.min(b.y), a.y.max(b.y), d.y.abs());
        }
        Path::Curve { curve, .. } => {
            let parts = if matches!(curve, Curve2::Line(_)) {
                1
            } else {
                PARTS
            };
            let at = |i: u32| {
                if i == parts {
                    p.hi
                } else {
                    p.lo + (p.hi - p.lo) * f64::from(i) / f64::from(parts)
                }
            };
            for i in 0..parts {
                let (t0, t1) = (at(i), at(i + 1));
                if t0 >= t1 {
                    continue;
                }
                let j = curve.enclose_jet_over(t0, t1);
                let [d] = j.d;
                hold(0, j.point.x.lo, j.point.x.hi, d.x.mag() * (t1 - t0));
                hold(1, j.point.y.lo, j.point.y.hi, d.y.mag() * (t1 - t0));
            }
        }
    }
    run
}

/// A face's whole run: the hull of its pieces'. `None` for a face no piece bounds.
fn run_over(runs: &[Run], unread: f64) -> Option<Run> {
    let mut all = Run {
        lo: [f64::INFINITY; 2],
        hi: [f64::NEG_INFINITY; 2],
        along: [0.0, unread],
    };
    for r in runs {
        for (a, b) in all.lo.iter_mut().zip(r.lo) {
            *a = a.min(b);
        }
        for (a, b) in all.hi.iter_mut().zip(r.hi) {
            *a = a.max(b);
        }
        for (a, b) in all.along.iter_mut().zip(r.along) {
            *a += b;
        }
    }
    let ok = all
        .lo
        .iter()
        .chain(&all.hi)
        .chain(&all.along)
        .all(|x| x.is_finite());
    ok.then_some(all)
}

/// Whether the two paths are one: the same uv at each parameter.
fn same_piece(p: &Piece<'_>, q: &Piece<'_>) -> bool {
    let path = match (&p.path, &q.path) {
        (Path::Curve { curve: c, sign: s }, Path::Curve { curve: d, sign: t }) => c == d && s == t,
        (Path::Segment { a, d }, Path::Segment { a: b, d: e }) => a == b && d == e,
        _ => false,
    };
    path && p.lo == q.lo && p.hi == q.hi && p.strip.is_some() == q.strip.is_some()
}

/// An analytic face's figures: its frame, its sizes and sense, bounds of its derivatives and
/// of the area over `run` (all round in a direction that closes).
struct Analytic<'a> {
    frame: &'a Frame,
    sizes: [f64; 2],
    sense: Sense,
    speed: [f64; 2],
    area: f64,
}

fn analytic<'a>(s: &'a Surface, run: &Run) -> Option<Analytic<'a>> {
    use core::f64::consts::PI;
    let ([ulo, vlo], [uhi, vhi]) = (run.lo, run.hi);
    let (du, dv) = (uhi - ulo, vhi - vlo);
    Some(match s {
        Surface::Plane(p) => Analytic {
            frame: p.frame(),
            sizes: [0.0; 2],
            sense: Sense::Forward,
            speed: [1.0; 2],
            area: du * dv,
        },
        Surface::Cylinder(c) => {
            let r = c.radius().mm();
            Analytic {
                frame: c.frame(),
                sizes: [r, 0.0],
                sense: c.sense(),
                // `u` is the arc length: a quarter arc over `pi/2`.
                speed: [2.0 * QUARTER / PI, 1.0],
                area: 2.0 * PI * r * dv,
            }
        }
        Surface::Cone(c) => {
            let (r, half) = (c.radius().mm(), c.half_angle());
            let k = scx_num::fmath::tan(half);
            let most = (r + k * vlo).abs().max((r + k * vhi).abs());
            let slant = (1.0 + k * k).sqrt();
            Analytic {
                frame: c.frame(),
                sizes: [r, half],
                sense: c.sense(),
                speed: [4.0 * QUARTER * most, slant],
                area: 2.0 * PI * most * slant * dv,
            }
        }
        Surface::Sphere(c) => {
            let r = c.radius().mm();
            Analytic {
                frame: c.frame(),
                sizes: [r, 0.0],
                sense: c.sense(),
                speed: [4.0 * QUARTER * r, 2.0 * QUARTER * r],
                area: 4.0 * PI * r * r,
            }
        }
        Surface::Torus(c) => {
            let (major, minor) = (c.major().mm(), c.minor().mm());
            Analytic {
                frame: c.frame(),
                sizes: [major, minor],
                sense: c.sense(),
                speed: [4.0 * QUARTER * (major + minor), 4.0 * QUARTER * minor],
                area: 4.0 * PI * PI * (major + minor) * minor,
            }
        }
        _ => return None,
    })
}

fn analytic_patch(a: &Affine, f: Face<'_>, g: Face<'_>, run: &Run) -> Option<Patch> {
    let (p, q) = (analytic(f.surface(), run)?, analytic(g.surface(), run)?);
    let kind = core::mem::discriminant(f.surface()) == core::mem::discriminant(g.surface());
    if !kind || p.sizes != q.sizes || p.sense != q.sense {
        return None;
    }
    let (shift, turn) = off_frame(a, p.frame, q.frame);
    let far = f.bounding_box()?.max_distance_to_point(p.frame.origin());
    let e = shift + turn * far;
    let b = (2.0 * turn + turn * turn) * p.area;
    Some(Patch {
        e,
        a0: p.area,
        b,
        swept: e * (p.area + b),
        speed: p.speed,
        slip: p.speed.map(|s| s * turn),
    })
}

/// A control point's figures, and the difference to the next one along each direction, as
/// the derivative's homogeneous control vectors.
#[derive(Clone, Copy, Default)]
struct Node {
    /// How far the point stands off, how far it is from the net's middle, and its weight.
    e: f64,
    r: f64,
    w: f64,
    along: [Step; 2],
}

/// The derivative's control vector to the next point along one direction.
#[derive(Clone, Copy, Default)]
struct Step {
    /// Of the homogeneous net about its middle, of the homogeneous difference, and of the
    /// weights.
    h: f64,
    u: f64,
    w: f64,
}

/// The knots of one direction: a span's index and the part of it the face runs over.
fn spans(net: &NurbsSurface<3>, axis: ParamAxis, run: (f64, f64)) -> Option<Vec<(usize, f64)>> {
    let (k, p) = (net.knots(axis), net.degree(axis));
    let n = k.len().checked_sub(p + 1)?;
    let whole = net.period(axis).is_some();
    let (first, last) = (*k.get(p)?, *k.get(n)?);
    let (lo, hi) = if whole { (first, last) } else { run };
    let mut out = Vec::new();
    for s in p..n {
        let (a, b) = (*k.get(s)?, *k.get(s + 1)?);
        if a >= b {
            continue;
        }
        let past = PAST * (b - a);
        if (a == first && lo < a - past) || (b == last && hi > b + past) {
            return None;
        }
        let (from, to) = (a.max(lo), b.min(hi));
        if from <= to || (a == first && hi < a) || (b == last && lo > b) {
            out.push((s, (to - from).max(0.0) + 2.0 * past));
        }
    }
    Some(out)
}

fn net_patch(
    a: &Affine,
    net: &NurbsSurface<3>,
    copy: &NurbsSurface<3>,
    run: &Run,
) -> Option<Patch> {
    let axes = [ParamAxis::U, ParamAxis::V];
    let same = net.weights() == copy.weights()
        && axes.iter().all(|&x| {
            net.knots(x) == copy.knots(x)
                && net.degree(x) == copy.degree(x)
                && net.period(x) == copy.period(x)
        });
    let (rows, cols) = (net.points().nrows(), net.points().ncols());
    if !same || copy.points().nrows() != rows || copy.points().ncols() != cols {
        return None;
    }
    let h = net.weighted_points().unwrap_or_else(|| net.points());
    let g = copy.weighted_points().unwrap_or_else(|| copy.points());
    let weights = net.weights().map(scx_nurbs_surface::Net::points);
    // The middle of the points' box: the derivative of a rational net is read about it.
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in net.points().points() {
        for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
            *l = l.min(*x);
            *h = h.max(*x);
        }
    }
    let ([x0, y0, z0], [x1, y1, z1]) = (lo, hi);
    let c = Vec3::new(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1));
    // Each point's homogeneous place about the middle, its difference and that one's slack.
    let mut at = Vec::with_capacity(rows * cols);
    for (i, (&p, &q)) in h.points().iter().zip(g.points()).enumerate() {
        let w = match weights {
            Some(w) => *w.get(i)?,
            None => 1.0,
        };
        // A negative weight leaves the surface outside its points' hull.
        if w.is_nan() || w <= 0.0 {
            return None;
        }
        let (d, slack) = off(a, p, w, q);
        let [x, y, z] = p;
        at.push((Vec3::new(x, y, z) - c * w, d, slack, w));
    }
    let size = Vec3::new(x1 - x0, y1 - y0, z1 - z0).length() + c.length();
    let gap = |axis: ParamAxis, i: usize| -> Option<f64> {
        let (k, p) = (net.knots(axis), net.degree(axis));
        Some((k.get(i + p + 1)? - k.get(i + 1)?) / p as f64)
    };
    let step = |i: usize, j: usize, gap: Option<f64>| -> Step {
        let (Some(gap), Some((p, d, s, w)), Some((q, e, t, v))) =
            (gap.filter(|&g| g > 0.0), at.get(i), at.get(j))
        else {
            return Step::default();
        };
        Step {
            // The places about the middle round at the coordinates' size.
            h: ((*q - *p).length() + 16.0 * f64::EPSILON * size * w.max(*v)) / gap,
            u: ((*e - *d).length() + s + t) / gap,
            w: (v - w).abs() / gap,
        }
    };
    let mut nodes = Vec::with_capacity(rows * cols);
    for i in 0..rows {
        let gu = gap(ParamAxis::U, i);
        for j in 0..cols {
            let k = i * cols + j;
            let (p, d, slack, w) = at.get(k)?;
            let u = if i + 1 < rows {
                step(k, k + cols, gu)
            } else {
                Step::default()
            };
            let v = if j + 1 < cols {
                step(k, k + 1, gap(ParamAxis::V, j))
            } else {
                Step::default()
            };
            nodes.push(Node {
                e: (d.length() + slack) / w,
                r: p.length() / w,
                w: *w,
                along: [u, v],
            });
        }
    }
    let ([ulo, vlo], [uhi, vhi]) = (run.lo, run.hi);
    let us = spans(net, ParamAxis::U, (ulo, uhi))?;
    let vs = spans(net, ParamAxis::V, (vlo, vhi))?;
    let (p, q) = (net.degree(ParamAxis::U), net.degree(ParamAxis::V));
    let mut out = Patch::default();
    for &(s, du) in &us {
        for &(t, dv) in &vs {
            let (mut e, mut r, mut w) = (0.0_f64, 0.0_f64, f64::INFINITY);
            let mut most = [Step::default(); 2];
            for i in s - p..=s {
                let row = nodes.get(i * cols + t - q..=i * cols + t)?;
                for (j, n) in row.iter().enumerate() {
                    e = e.max(n.e);
                    r = r.max(n.r);
                    w = w.min(n.w);
                    // The derivative along a direction has one control vector fewer.
                    let acts = [i < s, j < q];
                    for ((m, x), acts) in most.iter_mut().zip(&n.along).zip(acts) {
                        if acts {
                            m.h = m.h.max(x.h);
                            m.u = m.u.max(x.u);
                            m.w = m.w.max(x.w);
                        }
                    }
                }
            }
            // The quotient's derivative, `(H_u - X W_u) / W`, for the net and the difference.
            let [su, sv] = most.map(|m| (m.h + r * m.w) / w);
            let [ku, kv] = most.map(|m| (m.u + e * m.w) / w);
            let (cell, cross) = (du * dv, su * kv + sv * ku);
            out.e = out.e.max(e);
            out.a0 += su * sv * cell;
            out.b += (cross + ku * kv) * cell;
            out.swept += e * (su * sv + 0.5 * cross + ku * kv / 3.0) * cell;
            for (m, x) in out.speed.iter_mut().zip([su, sv]) {
                *m = m.max(x);
            }
            for (m, x) in out.slip.iter_mut().zip([ku, kv]) {
                *m = m.max(x);
            }
        }
    }
    Some(out)
}

/// An edge's curve over a strip: how far it stands off, its length and how far that
/// difference runs, each at most. `None` for a kind not read here.
fn off_curve(a: &Affine, c: &Curve, d: &Curve, (lo, hi): (f64, f64)) -> Option<[f64; 3]> {
    let conic = |f: &Frame, g: &Frame, r: f64| {
        let (shift, turn) = off_frame(a, f, g);
        let length = r * (hi - lo);
        [shift + turn * r, length, turn * length]
    };
    match (c, d) {
        (Curve::Line(c), Curve::Line(d)) => {
            let slip = off_dir(a, c.direction(), d.direction());
            let e = off_point(a, c.origin(), d.origin()) + slip * lo.abs().max(hi.abs());
            Some([e, c.direction().length() * (hi - lo), slip * (hi - lo)])
        }
        (Curve::Circle(c), Curve::Circle(d)) => (c.radius() == d.radius()
            && c.sense() == d.sense())
        .then(|| conic(c.frame(), d.frame(), c.radius().mm())),
        (Curve::Ellipse(c), Curve::Ellipse(d)) => {
            let same = c.semi_x() == d.semi_x() && c.semi_y() == d.semi_y();
            (same && c.sense() == d.sense())
                .then(|| conic(c.frame(), d.frame(), c.semi_x().mm().max(c.semi_y().mm())))
        }
        (Curve::Nurbs(c), Curve::Nurbs(d)) => {
            let same = c.knots() == d.knots()
                && c.weights() == d.weights()
                && c.points().len() == d.points().len();
            if !same {
                return None;
            }
            let h = c.weighted_points().unwrap_or_else(|| c.points());
            let g = d.weighted_points().unwrap_or_else(|| d.points());
            // A rational curve of positive weights is no longer than its polygon.
            let (mut e, mut length, mut slip) = (0.0_f64, 0.0, 0.0);
            let mut last: Option<(Vec3, Vec3, f64)> = None;
            for (i, (&p, &q)) in h.iter().zip(g).enumerate() {
                let w = match c.weights() {
                    Some(w) => *w.get(i)?,
                    None => 1.0,
                };
                if w.is_nan() || w <= 0.0 {
                    return None;
                }
                let (v, slack) = off(a, p, w, q);
                let [x, y, z] = p;
                let (at, v, slack) = (Vec3::new(x, y, z) * (1.0 / w), v * (1.0 / w), slack / w);
                e = e.max(v.length() + slack);
                if let Some((p, u, s)) = last {
                    length += (at - p).length();
                    slip += (v - u).length() + s + slack;
                }
                last = Some((at, v, slack));
            }
            Some([e, length, slip])
        }
        _ => None,
    }
}

/// Adds the strip along a piece: ruled from the face's image to the edge, no wider than
/// `size`, the body's box's diagonal. Its tube may widen by `gain`, over the edge's length.
fn add_strip(
    out: &mut Placement,
    (face, piece): (&Patch, &Run),
    (s, t): (&Strip<'_>, &Strip<'_>),
    [e, length, slip]: [f64; 3],
    size: f64,
) {
    let along = |k: [f64; 2]| {
        let ([a, b], [x, y]) = (piece.along, k);
        a * x + b * y
    };
    let (rail, rail_slip) = (along(face.speed), along(face.slip));
    let (off, both) = (e.max(face.e), e + face.e);
    let run = 0.5 * (rail + length + rail_slip + slip);
    out.drift = out.drift.max(e);
    out.swept += off * run * (size + both);
    out.walls += off * (2.0 * run + 2.0 * (size + both));
    let wide = size + s.tol;
    let gain = both.max((t.tol - s.tol).abs());
    let tube = gain * (2.0 * wide + gain) * (length + slip) + wide * wide * slip;
    out.swept += core::f64::consts::PI * tube;
}

/// Adds a corner's fan: the triangles of its five points from their middle, and its ball.
fn add_corner(
    a: &Affine,
    out: &mut Placement,
    face: (&Patch, &Surface),
    c: &Corner<'_>,
    d: &Corner<'_>,
    size: f64,
) -> Option<()> {
    let (patch, surface) = face;
    let ((_, leave), (enter, _)) = (c.from.params(), c.to.params());
    let q0 = surface.point(c.from.end());
    let q1 = surface.point(c.to.start());
    let e0 = c.from.strip.map_or(q0, |s| s.edge.point(leave));
    let e1 = c.to.strip.map_or(q1, |s| s.edge.point(enter));
    let corner = |c: &Corner<'_>| {
        let from = c.from.strip.map(|s| s.end);
        from.or_else(|| c.to.strip.map(|s| s.start))
    };
    let (v, w) = (corner(c)?, corner(d)?);
    let mut e = off_point(a, v, w).max(patch.e);
    let mut tol = 0.0_f64;
    let mut gain = 0.0_f64;
    for (s, t) in [(c.from, d.from), (c.to, d.to)] {
        if let (Some(p), Some(q)) = (s.strip, t.strip) {
            let [x, ..] = off_curve(a, p.edge, q.edge, (s.lo, s.hi))?;
            e = e.max(x);
            tol = tol.max(p.tol);
            gain = gain.max((q.tol - p.tol).abs());
        }
    }
    let points = [q0, e0, v, e1, q1];
    // The points were evaluated: each is off by a few roundings of the terms it is summed
    // from, none past the body's size and its distance out.
    let far = Vec3::new(v.x, v.y, v.z).length() + size;
    let mut wide = 0.0_f64;
    for (i, p) in points.iter().enumerate() {
        for q in points.iter().skip(i + 1) {
            wide = wide.max((*q - *p).length());
        }
    }
    let wide = wide + 256.0 * f64::EPSILON * far + 2.0 * e;
    // Five triangles, each of two spokes and a side no longer than `wide`.
    out.swept += e * 2.5 * wide * wide;
    out.walls += e * 15.0 * wide;
    let ball = tol.max(wide);
    let gain = gain.max(2.0 * e);
    out.swept += 4.0 * core::f64::consts::PI * gain * (ball + gain) * (ball + gain);
    Some(())
}

/// Whether the two faces stand between the same shells, of the same kind.
fn same_sides(f: Face<'_>, g: Face<'_>) -> bool {
    [FaceSide::Back, FaceSide::Front].into_iter().all(|side| {
        let (s, t) = (f.shell(side), g.shell(side));
        s.id() == t.id()
            && s.region().id() == t.region().id()
            && s.region().is_solid() == t.region().is_solid()
            && s.region().is_outside() == t.region().is_outside()
    })
}

impl Placement {
    /// How far `copy` stands from the exact image of `source` under the rigid map `map`,
    /// read from both bodies' records; nothing is integrated. `None` where the map is not
    /// rigid (a mirror, a scaling, a shear), where the two do not correspond record for
    /// record (the module's text), and for a face or an edge of a kind not read here (a
    /// procedural face, a net with a weight not above zero): such a copy is measured itself.
    #[must_use]
    pub fn between(source: &Brep, copy: &Brep, map: &Affine) -> Option<Self> {
        let axes = [map.x_axis(), map.y_axis(), map.z_axis()];
        let [x, y, z] = axes;
        if !(off_rigid(axes) <= NEARLY_RIGID && x.cross(y).dot(z) > 0.0) {
            return None;
        }
        let mut out = Self {
            motion: Motion::from(*map),
            drift: 0.0,
            swept: 0.0,
            walls: 0.0,
            area: 0.0,
            shifted: 0.0,
        };
        if source.faces().len() != copy.faces().len() {
            return None;
        }
        if source.faces().len() == 0 {
            return Some(out);
        }
        let sides = source.bounding_box()?;
        let size = (sides.max() - sides.min()).length();
        for (f, g) in source.faces().zip(copy.faces()) {
            if f.id() != g.id() || !same_sides(f, g) {
                return None;
            }
            out.add_face(map, f, g, size)?;
        }
        let up = |x: f64| x * UP;
        let out = Self {
            motion: out.motion,
            drift: up(out.drift),
            swept: up(out.swept),
            walls: up(out.walls),
            area: up(out.area),
            shifted: up(out.shifted),
        };
        let sum = out.drift + out.swept + out.walls + out.area + out.shifted;
        sum.is_finite().then_some(out)
    }

    fn add_face(&mut self, a: &Affine, f: Face<'_>, g: Face<'_>, size: f64) -> Option<()> {
        let (volume, area) = (volume_sign(f) != 0.0, counts_in_area(f));
        if !volume && !area {
            return Some(());
        }
        let domain = f.surface().domain();
        let periods = (domain.u.period(), domain.v.period());
        let other = g.surface().domain();
        if (other.u.period(), other.v.period()) != periods {
            return None;
        }
        // A winding the integral refuses is refused for the copy by its own.
        let (b, c) = (pieces(f, periods).ok()?, pieces(g, periods).ok()?);
        let same = b.pieces.len() == c.pieces.len()
            && b.corners.len() == c.corners.len()
            && b.pieces
                .iter()
                .zip(&c.pieces)
                .all(|(p, q)| same_piece(p, q));
        if !same {
            return None;
        }
        if b.pieces.is_empty() {
            // The integral of a face no piece bounds is zero, for both.
            return Some(());
        }
        let runs: Vec<Run> = b.pieces.iter().map(run_of).collect();
        let run = run_over(&runs, b.unread)?;
        let patch = match (f.surface(), g.surface()) {
            (Surface::Nurbs(n), Surface::Nurbs(m)) => net_patch(a, n, m, &run)?,
            _ => analytic_patch(a, f, g, &run)?,
        };
        self.drift = self.drift.max(patch.e);
        if area {
            self.area += patch.b;
            self.shifted += patch.e * patch.a0;
        }
        if !volume {
            return Some(());
        }
        self.swept += patch.swept;
        let ([du, dv], [su, sv], [ku, kv]) = (run.along, patch.speed, patch.slip);
        self.walls += patch.e * (du * (su + ku) + dv * (sv + kv));
        for ((p, q), run) in b.pieces.iter().zip(&c.pieces).zip(&runs) {
            if let (Some(s), Some(t)) = (&p.strip, &q.strip) {
                let edge = off_curve(a, s.edge, t.edge, (p.lo, p.hi))?;
                add_strip(self, (&patch, run), (s, t), edge, size);
            }
        }
        for (p, q) in b.corners.iter().zip(&c.corners) {
            add_corner(a, self, (&patch, f.surface()), p, q, size)?;
        }
        Some(())
    }

    /// The move.
    #[must_use]
    pub const fn motion(&self) -> &Motion {
        &self.motion
    }

    /// The most a point of the copy stands from the exact image, in millimetres.
    #[must_use]
    pub const fn drift(&self) -> f64 {
        self.drift
    }

    /// This placement, then `next` of the copy it made: the bounds of both, each read
    /// between a body and its own copy, over the one move.
    #[must_use]
    pub fn then(&self, next: &Self) -> Self {
        let sum = |a: f64, b: f64| (a + b) * UP;
        Self {
            motion: self.motion.then(&next.motion),
            drift: sum(self.drift, next.drift),
            swept: sum(self.swept, next.swept),
            walls: sum(self.walls, next.walls),
            area: sum(self.area, next.area),
            shifted: sum(self.shifted, next.shifted),
        }
    }
}

impl Mass {
    /// The mass properties of a copy placed by `at`: [`Mass::moved`], the errors widened by
    /// what the copy's own rounded records may add. `None` where that is over `accuracy` of
    /// the volume or the area, or could turn what the shells' guard read
    /// ([`Mass::guard`]), and where the move has no exact image to read: the copy is then
    /// measured itself.
    ///
    /// The moments' bounds follow from the volume's: `L` and `L^2` times it, `L` the reach,
    /// so within the same share of the body's size, as [`RelAccuracy`] asks.
    #[must_use]
    pub fn placed(&self, at: &Placement, accuracy: RelAccuracy) -> Option<Self> {
        let m = self.moved(&at.motion)?;
        let reach = (m.reach + at.drift) * UP;
        let volume = (at.swept + reach * at.walls) * UP;
        let first = reach * volume * UP;
        let second = reach * first * UP;
        let area = at.area * UP;
        let area_first = (at.shifted + reach * area) * UP;
        let share = accuracy.get();
        // A NaN fails each.
        let holds =
            volume <= share * m.volume.abs() && area <= share * m.area.abs() && volume <= m.guard;
        if !holds {
            return None;
        }
        let all = |x: f64| Vec3::new(x, x, x);
        let (e, s) = (m.error, m.error.second);
        Some(Self {
            error: MassErrors {
                volume: e.volume + volume,
                first: e.first + all(first),
                second: Sym3 {
                    xx: s.xx + second,
                    yy: s.yy + second,
                    zz: s.zz + second,
                    yz: s.yz + second,
                    zx: s.zx + second,
                    xy: s.xy + second,
                },
                area: e.area + area,
                area_first: e.area_first + all(area_first),
            },
            reach,
            guard: m.guard - volume,
            ..m
        })
    }

    /// [`Mass::placed`] for a reader of [`Mass::inertia`]: `None` as well where the copy's
    /// records may add over `accuracy` of the tensor's trace. A slender body's moments are far
    /// below its reach's square times its volume, so the volume's share does not settle it.
    #[must_use]
    pub fn placed_for_inertia(&self, at: &Placement, accuracy: RelAccuracy) -> Option<Self> {
        let (m, ideal) = (self.placed(at, accuracy)?, self.moved(&at.motion)?);
        let i = m.inertia()?;
        let trace = (i.xx + i.yy + i.zz) / m.density;
        let v = m.volume.abs();
        let second = m.error.second.xx - ideal.error.second.xx;
        let first = m.error.first.x - ideal.error.first.x;
        let volume = m.error.volume - ideal.error.volume;
        // `C = S - F F^T / V`: an entry of the tensor takes two of `C`'s.
        let f = m.first.length() / v;
        let d = second + 2.0 * f * first + f * f * volume;
        (2.0 * d * UP <= accuracy.get() * trace).then_some(m)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use super::*;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::Net;
    use scx_surface::{Cone, Cylinder, Sphere, Torus};

    /// The analytic kinds' derivatives stay within the speeds taken, and come near them.
    #[test]
    fn the_analytic_speeds_hold() {
        let mm = Length::from_mm;
        let f = Frame::WORLD;
        let turn = 2.0 * core::f64::consts::PI * 3.0;
        let all: [(Surface, f64); 4] = [
            (
                Surface::Cylinder(Cylinder::new(f, mm(3.0), Sense::Forward).unwrap()),
                turn,
            ),
            (
                Surface::Cone(Cone::new(f, mm(3.0), 0.4, Sense::Forward).unwrap()),
                1.0,
            ),
            (
                Surface::Sphere(Sphere::new(f, mm(3.0), Sense::Forward).unwrap()),
                1.0,
            ),
            (
                Surface::Torus(Torus::new(f, mm(3.0), mm(1.0), Sense::Forward).unwrap()),
                1.0,
            ),
        ];
        for (s, turn) in &all {
            let run = Run {
                lo: [0.0; 2],
                hi: [*turn, 1.0],
                along: [0.0; 2],
            };
            let most = analytic(s, &run).unwrap().speed;
            let mut seen = [0.0_f64; 2];
            for i in 0..=64 {
                for j in 0..=64 {
                    let uv = Point2::new(turn * f64::from(i) / 64.0, f64::from(j) / 64.0);
                    let d = s.jet::<1>(uv, [Approach::Above; 2]);
                    seen[0] = seen[0].max(d.get(1, 0).unwrap().length());
                    seen[1] = seen[1].max(d.get(0, 1).unwrap().length());
                }
            }
            for (x, m) in seen.iter().zip(most) {
                assert!(*x <= m * (1.0 + 1e-12) && *x >= 0.99 * m, "{s:?}: {x} {m}");
            }
        }
    }

    /// Weights 1 and 1000 on a linear span, the second point off by `d`: the difference's
    /// derivative is `1000 d` where the first point is, which the points' own difference
    /// misses.
    #[test]
    fn unequal_weights_are_in_the_derivative() {
        let d = 1e-6;
        let net = |off: f64| {
            let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0 + off, 0.0, 0.0],
                [1.0 + off, 1.0, 0.0],
            ];
            let weights = Net::new(2, 2, vec![1.0, 1.0, 1000.0, 1000.0]).unwrap();
            NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), Some(weights)).unwrap()
        };
        let run = Run {
            lo: [0.0; 2],
            hi: [1.0; 2],
            along: [2.0; 2],
        };
        let p = net_patch(&Affine::IDENTITY, &net(0.0), &net(d), &run).unwrap();
        assert!(p.e >= d * (1.0 - 1e-9) && p.e <= 1.001 * d, "{:e}", p.e);
        assert!(p.slip[0] >= 1000.0 * d * (1.0 - 1e-9), "{:e}", p.slip[0]);
        assert!(p.speed[0] >= 1000.0, "{}", p.speed[0]);
        assert!(p.b >= d, "{:e}", p.b);
    }
}
