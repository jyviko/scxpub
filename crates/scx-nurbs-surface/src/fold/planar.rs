// Written for solidcorex. Apache-2.0.
//! Whether a planar net folds over itself inside a trim, deeper than the zone
//! ([`NurbsSurface::planar_fold`], row `PF6936`).
//!
//! **The setting.** The net lies in a slab thinner than the zone, `n` across it, so the face is
//! the image of its parameter region under the surface projected along `n`, a map `F` of the
//! plane. `F` turns one way where `J = n . N'` is positive and the other way where it is
//! negative (`N'` the reduced normal of [`super::regular`], `S_u x S_v = N' / w^3`, `w > 0`).
//! A map that is one to one keeps one orientation on a connected region (invariance of
//! domain), so a face with both orientations is covered twice somewhere.
//!
//! **What counts.** Points closer than the zone are one point, so an orientation counts only
//! where its sheet is wider than the zone. A sheet is *deep* when it covers a disc wider than
//! the zone: an open set `U` of the region, all of the one orientation, that `F` maps onto the
//! disc. The face folds ([`PlanarFold::Folds`]) when both orientations are proved deep. It does
//! not ([`PlanarFold::Unfolded`]) when one of them is proved to be nowhere deep. Anything
//! else is [`PlanarFold::Undecided`].
//!
//! **Deep, proved.** `W` is a union of closed pieces of the parameter domain, inside the trim,
//! with `J` of the one sign on each (its Bernstein coefficients past their error bound). A
//! point `b` inside `W` whose image is farther than half a zone from the image of `W`'s
//! boundary: the degree of `F` on `W` is constant on the disc of that radius about `F(b)`, and
//! each preimage counts 1 with the one sign, so the degree is not 0 and the whole disc is
//! covered from `W`. `W`'s boundary is the sides of its pieces no other piece of it lies
//! against; a side's image lies in the hull of its control points.
//!
//! **Nowhere deep, proved.** The pieces left (neither shown free of the orientation nor outside
//! the trim) hold all of it. From any point follow the direction `(1, b)` in the parameters,
//! `b` fixed on each piece near the null direction of `F'`, forward and backward until the
//! pieces left end. `u` grows all along, so the whole path is no longer than the sum over the
//! columns of `u` of the largest `|F_u + b F_v|` of the pieces in the column. If that is below
//! the zone, one of the two halves is shorter than half a zone and leaves the orientation. A
//! disc wider than the zone about the point's image would need every path out of its `U`
//! to be half a zone or longer. The same with `v` for `u`.
//!
//! So a fold is judged by how far the sheet turns back, never by its area: a needle `1e-7`
//! wide and 1 long is shallow. A zero of `J` at a point or along a line, where `J` does not
//! change sign, is no fold.
//!
//! **First test.** With no weights `S_u` is a positive sum of the net's steps along u and
//! `S_v` of those along v, so two cones of steps whose cross products along `n` all have one
//! sign prove the net unfolded, in time linear in it. Most nets end here.
//!
//! **Rounding.** The forms carry running bounds (`scx_algo::bernstein::Bounded`), started at
//! the bound of the knot insertions ([`super`]). A piece whose `J` is past zero by no more than
//! its bound has none of the orientation, up to rounding (a pole's side has `J = 0`).

use std::collections::{BTreeMap, BinaryHeap};

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::budget::{Stop, Stopped};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::powi;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::regular::{MAX_REGULARITY_PATCHES, reduced_normal};
use crate::{BernsteinForm, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// Where a box of parameters lies against a face's trims.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrimSide {
    /// All of it is proved inside.
    Inside,
    /// All of it is proved outside.
    Outside,
    /// It meets the trims, or they cannot tell.
    Near,
}

/// The answer of [`NurbsSurface::planar_fold`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PlanarFold {
    /// The net is not planar to the zone, or has an unclamped end or a weight not positive:
    /// not asked.
    NotPlanar,
    /// One orientation is nowhere wider than the zone.
    Unfolded,
    /// Both orientations are wider than the zone: a point of each.
    Folds([Point2; 2]),
    /// Neither is proved within the search's pieces.
    Undecided,
}

/// The most pieces one orientation's search examines past the surface's own patches.
const MAX_PIECES: usize = MAX_REGULARITY_PATCHES;

/// The most halvings of a boundary segment whose hull is too wide to show its distance.
const MAX_SEGMENT_SPLITS: usize = 10;

/// The halvings of each piece into columns by which a path's bound is read, each finer reading
/// only where the one before came near the zone.
const COLUMN_HALVINGS: [i32; 4] = [0, 2, 4, 6];

/// One piece of the net and what is known of it.
#[derive(Clone)]
struct Piece {
    uv: Extent2d,
    /// The widths in u and v of the patch the forms' parameters run over.
    patch: [f64; 2],
    /// `J`, times the sign sought.
    j: Bounded,
    /// `w F_u - w_u F` and the same along v: `w^2` times the partials, in the patch's
    /// parameters.
    partials: [Bounded3; 2],
    /// The homogeneous net about the frame's origin, and the weight.
    p: Bounded3,
    w: Option<Bounded>,
    inside: bool,
}

/// The partial of a piece's image along one direction of its parameters, over the square of
/// the least weight and the patch's width: how long the image of a path in that direction is,
/// a unit of the parameter.
struct Steepness {
    /// `None` for a degree the forms do not take.
    step: Option<Bounded3>,
    over: f64,
}

impl Steepness {
    /// The most over the piece.
    fn speed(&self) -> f64 {
        self.step
            .as_ref()
            .map_or(f64::INFINITY, |d| longest(d) / self.over * (1.0 + gamma(8)))
    }

    fn halves(self, along: ParamAxis) -> [Self; 2] {
        let over = self.over;
        let [a, b] = match self.step.map(|s| halves3(&s, along)) {
            None => [None, None],
            Some(parts) => parts.map(Some),
        };
        [Self { step: a, over }, Self { step: b, over }]
    }
}

/// What one orientation's search proved.
enum Sheet {
    /// Nowhere wider than the zone.
    Shallow,
    /// Wider than the zone about this point.
    Deep(Point2),
    Open,
}

fn components(v: &Bounded3) -> [&Bounded; 3] {
    [&v.x, &v.y, &v.z]
}

/// Both halves of `f` along `axis`.
fn halves(f: &Bounded, axis: ParamAxis) -> [Bounded; 2] {
    match axis {
        ParamAxis::U => f.halves_u(),
        ParamAxis::V => f.transpose_uv().halves_u().map(|h| h.transpose_uv()),
    }
}

fn halves3(f: &Bounded3, axis: ParamAxis) -> [Bounded3; 2] {
    let ([x0, x1], [y0, y1], [z0, z1]) =
        (halves(&f.x, axis), halves(&f.y, axis), halves(&f.z, axis));
    [Poly3::new(x0, y0, z0), Poly3::new(x1, y1, z1)]
}

/// An upper bound of `|f|` over the unit square: its coefficients' hull.
fn longest(f: &Bounded3) -> f64 {
    let [x, y, z] = components(f);
    let most =
        x.f.coefficients()
            .iter()
            .zip(y.f.coefficients())
            .zip(z.f.coefficients())
            .map(|((x, y), z)| (x * x + y * y + z * z).sqrt())
            .fold(0.0_f64, f64::max);
    (most + x.err + y.err + z.err) * (1.0 + gamma(8))
}

/// How much `f`'s coefficients change from one to the next along each parameter, at most.
fn variation(f: &Bernstein2) -> [f64; 2] {
    let (du, dv) = f.degrees();
    let c = f.coefficients();
    let cols = dv + 1;
    let step = |by: usize, i: usize| match (c.get(i), c.get(i + by)) {
        (Some(a), Some(b)) => (b - a).abs(),
        _ => 0.0,
    };
    let u = (0..du * cols).map(|i| step(cols, i)).fold(0.0, f64::max);
    let v = (0..c.len())
        .filter(|i| i % cols != dv)
        .map(|i| step(1, i))
        .fold(0.0, f64::max);
    #[allow(clippy::cast_precision_loss)] // degrees
    [u * du as f64, v * dv as f64]
}

impl Piece {
    /// The piece on `uv` from the surface's form there, `n` across the net.
    fn new(uv: Extent2d, form: &BernsteinForm<3>, n: Vec3, start: f64) -> Option<Self> {
        let [x, y, z] = form.coordinates() else {
            return None;
        };
        let bounded = |f: &Bernstein2| {
            let err = start * f.max_abs_coefficient();
            err.is_finite().then(|| Bounded { f: f.clone(), err })
        };
        let p = Poly3::new(bounded(x)?, bounded(y)?, bounded(z)?);
        let w = match form.weight() {
            None => None,
            Some(w) => {
                let w = bounded(w)?;
                if !matches!(w.f.min_coefficient() - w.err, x if x > 0.0) {
                    return None;
                }
                Some(w)
            }
        };
        let normal = reduced_normal(&p, w.as_ref())?;
        let j = normal
            .x
            .scale(n.x)
            .add_scaled(&normal.y, n.y)
            .ok()?
            .add_scaled(&normal.z, n.z)
            .ok()?;
        let partial = |d: Bounded3, wd: Option<Bounded>| -> Option<Bounded3> {
            match (&w, wd) {
                (Some(w), Some(wd)) => d.mul_each(w).ok()?.sub(&p.mul_each(&wd).ok()?).ok(),
                _ => Some(d),
            }
        };
        let partials = [
            partial(p.deriv_u(), w.as_ref().map(Bounded::deriv_u))?,
            partial(p.deriv_v(), w.as_ref().map(Bounded::deriv_v))?,
        ];
        j.is_finite().then(|| Self {
            uv,
            patch: [uv.x_max() - uv.x_min(), uv.y_max() - uv.y_min()],
            j,
            partials,
            p,
            w,
            inside: false,
        })
    }

    /// Whether the orientation sought may lie in the piece, past rounding.
    fn may_hold(&self) -> bool {
        self.j.f.max_coefficient() > self.j.err
    }

    /// Whether all of the piece has the orientation sought.
    fn all(&self) -> bool {
        self.j.f.min_coefficient() > self.j.err
    }

    fn halves(&self, axis: ParamAxis) -> Option<[Self; 2]> {
        let (u0, u1, v0, v1) = (
            self.uv.x_min(),
            self.uv.x_max(),
            self.uv.y_min(),
            self.uv.y_max(),
        );
        let (lo, hi, m) = match axis {
            ParamAxis::U => (u0, u1, 0.5 * u0 + 0.5 * u1),
            ParamAxis::V => (v0, v1, 0.5 * v0 + 0.5 * v1),
        };
        if !(lo < m && m < hi) {
            return None;
        }
        let boxes = match axis {
            ParamAxis::U => [
                Extent2d::from_bounds(u0, v0, m, v1)?,
                Extent2d::from_bounds(m, v0, u1, v1)?,
            ],
            ParamAxis::V => [
                Extent2d::from_bounds(u0, v0, u1, m)?,
                Extent2d::from_bounds(u0, m, u1, v1)?,
            ],
        };
        let [j0, j1] = halves(&self.j, axis);
        let [au, av] = &self.partials;
        let ([a0, a1], [b0, b1]) = (halves3(au, axis), halves3(av, axis));
        let [p0, p1] = halves3(&self.p, axis);
        let [w0, w1] = match &self.w {
            None => [None, None],
            Some(w) => halves(w, axis).map(Some),
        };
        let [e0, e1] = boxes;
        let part = |uv, j, partials, p, w| Self {
            uv,
            patch: self.patch,
            j,
            partials,
            p,
            w,
            inside: self.inside,
        };
        Some([
            part(e0, j0, [a0, b0], p0, w0),
            part(e1, j1, [a1, b1], p1, w1),
        ])
    }

    /// The least weight over the piece, a lower bound.
    fn least_weight(&self) -> f64 {
        self.w
            .as_ref()
            .map_or(1.0, |w| w.f.min_coefficient() - w.err)
    }

    /// The partial of the image along `(1, b)`, `along` first, in the patch's parameters.
    fn steepness(&self, along: ParamAxis) -> Steepness {
        let [au, av] = &self.partials;
        let (a, o, width) = match along {
            ParamAxis::U => (au, av, self.patch[0]),
            ParamAxis::V => (av, au, self.patch[1]),
        };
        let at = |f: &Bounded3| {
            let [x, y, z] = components(f).map(|c| c.f.eval(0.5, 0.5));
            Vec3::new(x, y, z)
        };
        let (am, om) = (at(a), at(o));
        let b = -am.dot(om) / om.length_squared();
        let b = if b.is_finite() { b } else { 0.0 };
        let w = self.least_weight();
        Steepness {
            step: a.add(&o.scale(b)).ok(),
            over: w * w * width,
        }
    }

    /// The point of the image at `uv` (computed).
    fn image(&self, at: Point2) -> Point3 {
        let share = |x: f64, lo: f64, hi: f64| ((x - lo) / (hi - lo)).clamp(0.0, 1.0);
        let (s, t) = (
            share(at.x, self.uv.x_min(), self.uv.x_max()),
            share(at.y, self.uv.y_min(), self.uv.y_max()),
        );
        let w = self.w.as_ref().map_or(1.0, |w| w.f.eval(s, t));
        let [x, y, z] = components(&self.p).map(|c| c.f.eval(s, t) / w);
        Point3::new(x, y, z)
    }

    /// The bound of a computed point of the piece's image, or of a control point of a line of
    /// it, from the exact one: the forms' bounds over the weight, and `extra` more roundings.
    fn image_error(&self, extra: usize) -> f64 {
        let w = self.least_weight();
        let we = self.w.as_ref().map_or(0.0, |w| w.err);
        let (du, dv) = self.p.x.f.degrees();
        let largest = |f: fn(&Bounded) -> f64| {
            components(&self.p)
                .into_iter()
                .map(f)
                .fold(0.0_f64, f64::max)
        };
        let err = largest(|c| c.err);
        let size = largest(|c| c.f.max_abs_coefficient()) / w;
        let most = self.w.as_ref().map_or(1.0, |w| w.f.max_coefficient()) / w;
        2.0 * ((err + we * size) / w + gamma(6 * (du + dv) + extra) * size * (1.0 + most))
    }

    /// The control points of the piece's side `axis = low or high end`, between `lo` and `hi`
    /// of the other parameter.
    fn side(&self, axis: ParamAxis, high: bool, lo: f64, hi: f64) -> Option<Vec<Point3>> {
        let (a, b) = match axis {
            ParamAxis::U => (self.uv.y_min(), self.uv.y_max()),
            ParamAxis::V => (self.uv.x_min(), self.uv.x_max()),
        };
        let share = |x: f64| ((x - a) / (b - a)).clamp(0.0, 1.0);
        let (s, t) = (share(lo), share(hi));
        let line = |f: &Bernstein2| -> Option<Vec<f64>> {
            let (du, dv) = f.degrees();
            let c = f.coefficients();
            let (degree, row): (usize, Option<Vec<f64>>) = match axis {
                ParamAxis::U => {
                    let i = if high { du } else { 0 };
                    (
                        dv,
                        c.get(i * (dv + 1)..(i + 1) * (dv + 1)).map(<[f64]>::to_vec),
                    )
                }
                ParamAxis::V => {
                    let k = if high { dv } else { 0 };
                    (
                        du,
                        (0..=du).map(|i| c.get(i * (dv + 1) + k).copied()).collect(),
                    )
                }
            };
            let f = Bernstein2::new(0, degree, row?).ok()?;
            Some(if s == 0.0 && t == 1.0 {
                f.coefficients().to_vec()
            } else {
                f.restrict(0.0, 1.0, s, t).coefficients().to_vec()
            })
        };
        let w = match &self.w {
            None => None,
            Some(w) => Some(line(&w.f)?),
        };
        let (x, y, z) = (line(&self.p.x.f)?, line(&self.p.y.f)?, line(&self.p.z.f)?);
        Some(
            x.iter()
                .zip(&y)
                .zip(&z)
                .enumerate()
                .map(|(i, ((x, y), z))| {
                    let w = w
                        .as_ref()
                        .map_or(1.0, |w| w.get(i).copied().unwrap_or(f64::NAN));
                    Point3::new(x / w, y / w, z / w)
                })
                .collect(),
        )
    }
}

/// `v` without its part along the unit vector `n`.
fn flattened(v: Vec3, n: Vec3) -> Vec3 {
    v - n * v.dot(n)
}

/// The step across the slab from `b` to the nearest point of the segment from `p` to `q`.
fn toward(b: Point3, p: Point3, q: Point3, n: Vec3) -> Vec3 {
    let (d, e) = (flattened(q - p, n), flattened(p - b, n));
    let t = (-e.dot(d) / d.length_squared()).clamp(0.0, 1.0);
    e + d * if t.is_finite() { t } else { 0.0 }
}

/// A piece of the boundary of `W` (module docs): the control points of its image, a line with
/// positive weights, and their error bound.
struct Segment {
    points: Vec<Point3>,
    err: f64,
}

impl Segment {
    /// About how far the image is from `b`, by its chord.
    fn near(&self, b: Point3, n: Vec3) -> f64 {
        match (self.points.first(), self.points.last()) {
            (Some(&p), Some(&q)) => toward(b, p, q, n).length(),
            _ => 0.0,
        }
    }

    /// Whether the image is proved farther than `r` from `b`, seen along `n`: past a line
    /// across the direction to the chord's nearest point.
    fn clear(&self, b: Point3, n: Vec3, r: f64) -> bool {
        let (Some(&p), Some(&q)) = (self.points.first(), self.points.last()) else {
            return false;
        };
        let d = toward(b, p, q, n);
        let Some(d) = flattened(d, n)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
        else {
            return false;
        };
        let size = self
            .points
            .iter()
            .map(|&p| (p - b).length())
            .fold(0.0_f64, f64::max);
        let slack = self.err + gamma(16) * size;
        self.points.iter().all(|&p| (p - b).dot(d) > r + slack)
    }
}

/// The part of `[lo, hi]` not covered by `cover`.
fn uncovered(lo: f64, hi: f64, cover: Option<&Vec<(f64, f64)>>) -> Vec<(f64, f64)> {
    let mut on: Vec<(f64, f64)> = cover
        .into_iter()
        .flatten()
        .copied()
        .filter(|&(a, b)| a < hi && b > lo)
        .collect();
    on.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut out = Vec::new();
    let mut from = lo;
    for (a, b) in on {
        if a > from {
            out.push((from, a));
        }
        from = from.max(b);
    }
    if from < hi {
        out.push((from, hi));
    }
    out
}

/// A coordinate as a key; pieces side by side share their side's coordinate bit for bit.
fn key(x: f64) -> u64 {
    (x + 0.0).to_bits()
}

/// A stretch of one side of a piece of a union: the piece, the side's axis, whether it is the
/// high one, and its ends along the other parameter.
type Stretch = (usize, ParamAxis, bool, f64, f64);

/// The stretches on each line of one parameter, by the line's [`key`].
type Lines = BTreeMap<u64, Vec<(f64, f64)>>;

/// The boundary of the union `w` of pieces: every side, less what another piece lies against.
fn boundary(w: &[Piece]) -> Option<Vec<Stretch>> {
    // for each axis and end, the sides on each line
    let mut sides: [[Lines; 2]; 2] = Default::default();
    let ends = |e: &Extent2d, axis: ParamAxis| match axis {
        ParamAxis::U => ([e.x_min(), e.x_max()], (e.y_min(), e.y_max())),
        ParamAxis::V => ([e.y_min(), e.y_max()], (e.x_min(), e.x_max())),
    };
    for piece in w {
        for (axis, lines) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&mut sides) {
            let (at, along) = ends(&piece.uv, axis);
            for (x, line) in at.into_iter().zip(lines) {
                line.entry(key(x)).or_default().push(along);
            }
        }
    }
    let mut out = Vec::new();
    for (i, piece) in w.iter().enumerate() {
        for (axis, lines) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&sides) {
            let ([low, high], (a, b)) = ends(&piece.uv, axis);
            let [lows, highs] = lines;
            for (x, is_high, against) in [(low, false, highs), (high, true, lows)] {
                for (a, b) in uncovered(a, b, against.get(&key(x))) {
                    out.push((i, axis, is_high, a, b));
                }
            }
        }
    }
    (!out.is_empty()).then_some(out)
}

/// A point of the union `w` whose image is proved farther than `r` from the image of the
/// union's boundary (module docs).
fn deep(w: &[Piece], n: Vec3, r: f64) -> Option<Point2> {
    let sides = boundary(w)?;
    let segment = |&(i, axis, high, a, b): &Stretch| {
        let piece = w.get(i)?;
        Some(Segment {
            points: piece.side(axis, high, a, b)?,
            err: piece.image_error(8),
        })
    };
    let segments = sides.iter().map(segment).collect::<Option<Vec<_>>>()?;
    // about how far `b` is from the boundary, or less than `floor`
    let room = |b: Point3, floor: f64| {
        let mut least = f64::INFINITY;
        for s in &segments {
            least = least.min(s.near(b, n));
            if least <= floor {
                break;
            }
        }
        least
    };
    let mut best: Option<(f64, &Piece, Point2)> = None;
    let at = |e: &Extent2d, s: f64, t: f64| {
        Point2::new(
            e.x_min() + s * (e.x_max() - e.x_min()),
            e.y_min() + t * (e.y_max() - e.y_min()),
        )
    };
    for piece in w {
        for s in [0.25, 0.5, 0.75] {
            for t in [0.25, 0.5, 0.75] {
                let b = at(&piece.uv, s, t);
                let floor = best.map_or(0.0, |b| b.0);
                let d = room(piece.image(b), floor);
                if d > floor {
                    best = Some((d, piece, b));
                }
            }
        }
    }
    let (mut far, piece, mut b) = best?;
    // the piece's best point, by halving steps inside it
    let e = &piece.uv;
    let mut step = 0.125;
    while far <= 2.0 * r && step > 1e-4 {
        let (su, sv) = (
            step * (e.x_max() - e.x_min()),
            step * (e.y_max() - e.y_min()),
        );
        let mut moved = false;
        for (du, dv) in [(su, 0.0), (-su, 0.0), (0.0, sv), (0.0, -sv)] {
            let c = Point2::new(b.x + du, b.y + dv);
            let within = e.x_min() < c.x && c.x < e.x_max() && e.y_min() < c.y && c.y < e.y_max();
            if within {
                let d = room(piece.image(c), far);
                if d > far {
                    (far, b, moved) = (d, c, true);
                }
            }
        }
        if !moved {
            step *= 0.5;
        }
    }
    if far <= r {
        return None;
    }
    let image = piece.image(b);
    let r = r + piece.image_error(8);
    let mut open: Vec<(usize, _)> = sides.iter().map(|&s| (0, s)).collect();
    while let Some((splits, side)) = open.pop() {
        if segment(&side)?.clear(image, n, r) {
            continue;
        }
        let (i, axis, high, lo, hi) = side;
        let m = 0.5 * lo + 0.5 * hi;
        if splits >= MAX_SEGMENT_SPLITS || !(lo < m && m < hi) {
            return None;
        }
        open.push((splits + 1, (i, axis, high, lo, m)));
        open.push((splits + 1, (i, axis, high, m, hi)));
    }
    Some(b)
}

/// Whether every path of `along` through `pieces` is proved shorter than `zone` (module docs):
/// each piece one column, then parted into finer ones ([`COLUMN_HALVINGS`]).
fn shallow(pieces: &[&Piece], along: ParamAxis, zone: f64) -> bool {
    let columns = |halvings: i32| {
        let mut spans = Vec::new();
        for p in pieces {
            let (lo, hi) = match along {
                ParamAxis::U => (p.uv.x_min(), p.uv.x_max()),
                ParamAxis::V => (p.uv.y_min(), p.uv.y_max()),
            };
            let mut parts = vec![(lo, hi, p.steepness(along))];
            for _ in 0..halvings {
                parts = parts
                    .into_iter()
                    .flat_map(|(lo, hi, s)| {
                        let m = 0.5 * lo + 0.5 * hi;
                        let [a, b] = s.halves(along);
                        [(lo, m, a), (m, hi, b)]
                    })
                    .collect();
            }
            spans.extend(parts.into_iter().map(|(lo, hi, s)| (lo, hi, s.speed())));
        }
        spans
    };
    for halvings in COLUMN_HALVINGS {
        let path = longest_path(columns(halvings));
        if path < zone {
            return true;
        }
        // where the speed falls evenly to 0 across a piece, `n` columns read its path long by
        // one part in `n`; four times that is left before the finer reading is given up
        if path > zone * (1.0 + 4.0 / powi(2.0, halvings)) {
            return false;
        }
    }
    false
}

/// The sum over the columns of `spans` (from, to, speed) of the largest speed times the width,
/// a bound of a path through them.
fn longest_path(mut spans: Vec<(f64, f64, f64)>) -> f64 {
    if !spans.iter().all(|s| s.2.is_finite()) {
        return f64::INFINITY;
    }
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut ends: Vec<f64> = spans.iter().flat_map(|s| [s.0, s.1]).collect();
    ends.sort_by(f64::total_cmp);
    ends.dedup();
    // the spans over the current column, the fastest first (a speed is not negative, so its
    // bits are in its order)
    let mut over: BinaryHeap<(u64, u64)> = BinaryHeap::new();
    let mut next = spans.iter().peekable();
    let mut total = 0.0_f64;
    for (&a, &b) in ends.iter().zip(ends.iter().skip(1)) {
        while let Some(&&(_, hi, speed)) = next.peek().filter(|s| s.0 <= a) {
            over.push((key(speed), hi.to_bits()));
            next.next();
        }
        while over.peek().is_some_and(|&(_, hi)| f64::from_bits(hi) <= a) {
            over.pop();
        }
        if let Some(&(speed, _)) = over.peek() {
            total += (b - a) * f64::from_bits(speed);
        }
    }
    total * (1.0 + gamma(4 + 2 * ends.len()))
}

/// The search for the orientation `sign` (module docs), over `patches`.
fn search(
    patches: &[Piece],
    sign: f64,
    n: Vec3,
    zone: f64,
    side: &mut dyn FnMut(Extent2d) -> TrimSide,
    stop: &Stop,
    examined: &mut usize,
) -> Result<Sheet> {
    let mut open: Vec<Piece> = patches
        .iter()
        .map(|p| Piece {
            j: p.j.scale(sign),
            ..p.clone()
        })
        .collect();
    let limit = *examined + patches.len() + MAX_PIECES;
    let mut all: Vec<Piece> = Vec::new();
    let mut tried = 0;
    loop {
        let mut left = Vec::with_capacity(open.len());
        for mut piece in open {
            if stop.is_set() {
                return Err(NurbsSurfaceError::Stopped(Stopped));
            }
            *examined += 1;
            if !piece.may_hold() {
                continue;
            }
            if !piece.inside {
                match side(piece.uv) {
                    TrimSide::Outside => continue,
                    TrimSide::Inside => piece.inside = true,
                    TrimSide::Near => {}
                }
            }
            if piece.inside && piece.all() {
                all.push(piece);
            } else {
                left.push(piece);
            }
        }
        let held: Vec<&Piece> = left.iter().chain(&all).collect();
        if [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .any(|axis| shallow(&held, axis, zone))
        {
            return Ok(Sheet::Shallow);
        }
        let last = left.is_empty() || *examined >= limit;
        // asked again only once the union has grown by half
        if !all.is_empty() && (last || 2 * all.len() >= 3 * tried) {
            tried = all.len();
            if let Some(b) = deep(&all, n, 0.5 * zone) {
                return Ok(Sheet::Deep(b));
            }
        }
        if last {
            return Ok(Sheet::Open);
        }
        open = Vec::with_capacity(2 * left.len());
        for piece in left {
            let [first, second] = axes(&piece, side);
            match piece.halves(first).or_else(|| piece.halves(second)) {
                Some(parts) => open.extend(parts),
                None => return Ok(Sheet::Open),
            }
        }
    }
}

/// The parameters to halve `piece` along, the better first: where `J` is not of one sign, the
/// one it varies along most; else the piece only meets the trims, and the one that parts it
/// from them, or the longer.
fn axes(piece: &Piece, side: &mut dyn FnMut(Extent2d) -> TrimSide) -> [ParamAxis; 2] {
    let (uv, vu) = ([ParamAxis::U, ParamAxis::V], [ParamAxis::V, ParamAxis::U]);
    if !piece.all() {
        let [u, v] = variation(&piece.j.f);
        return if u >= v { uv } else { vu };
    }
    let e = &piece.uv;
    let m = e.mid();
    let parts = |a: Option<Extent2d>, side: &mut dyn FnMut(Extent2d) -> TrimSide| {
        a.is_some_and(|a| side(a) != TrimSide::Near)
    };
    let (u0, u1, v0, v1) = (e.x_min(), e.x_max(), e.y_min(), e.y_max());
    if parts(Extent2d::from_bounds(u0, v0, m.x, v1), side)
        || parts(Extent2d::from_bounds(m.x, v0, u1, v1), side)
    {
        return uv;
    }
    if parts(Extent2d::from_bounds(u0, v0, u1, m.y), side)
        || parts(Extent2d::from_bounds(u0, m.y, u1, v1), side)
    {
        return vu;
    }
    let [au, av] = &piece.partials;
    let [pu, pv] = piece.patch;
    if longest(au) * (u1 - u0) / pu >= longest(av) * (v1 - v0) / pv {
        uv
    } else {
        vu
    }
}

/// The unit normal of the plane of the net's widest triangle on its first point, or `None`
/// for a net on a line.
fn across(points: &[[f64; 3]]) -> Option<Vec3> {
    let mut points = points.iter().map(|p| Point3::from_array(*p));
    let base = points.next()?;
    let rest = points;
    let widest = |of: &dyn Fn(Vec3) -> Vec3| {
        rest.clone()
            .map(|p| of(p - base))
            .fold((0.0_f64, Vec3::new(0.0, 0.0, 0.0)), |best, v| {
                let l = v.length_squared();
                if l > best.0 { (l, v) } else { best }
            })
    };
    let (_, far) = widest(&|d| d);
    let (_, n) = widest(&|d| far.cross(d));
    Some(n.normalized()?.as_vec())
}

/// The slab along `n` that holds the points: its thickness, rounding counted.
fn thickness(points: &[[f64; 3]], n: Vec3) -> f64 {
    let Some(base) = points.first().map(|p| Point3::from_array(*p)) else {
        return 0.0;
    };
    let (mut lo, mut hi, mut size) = (0.0_f64, 0.0_f64, 0.0_f64);
    for p in points {
        let d = Point3::from_array(*p) - base;
        let s = d.dot(n);
        lo = lo.min(s);
        hi = hi.max(s);
        size = size.max(d.length());
    }
    (hi - lo + 2.0 * gamma(8) * size) * (1.0 + gamma(8))
}

/// The two ends, about `n`, of the cone of `steps`, all within a right angle of the first;
/// `None` where they are not. A zero step has no direction and none is needed of it.
fn cone(steps: impl Iterator<Item = Vec3>, n: Vec3) -> Option<[Vec3; 2]> {
    let mut found: Option<(Vec3, [Vec3; 2])> = None;
    for s in steps {
        let l = s.length();
        if l == 0.0 {
            continue;
        }
        let s = flattened(s / l, n);
        let Some((first, [lo, hi])) = &mut found else {
            found = Some((s, [s, s]));
            continue;
        };
        if !matches!(first.dot(s), x if x > gamma(32)) {
            return None;
        }
        if n.dot(lo.cross(s)) < 0.0 {
            *lo = s;
        }
        if n.dot(hi.cross(s)) > 0.0 {
            *hi = s;
        }
    }
    found.map(|f| f.1)
}

impl NurbsSurface<3> {
    /// Whether the net's steps alone prove one orientation (module docs).
    fn steps_unfolded(&self, n: Vec3) -> bool {
        if self.weights().is_some() {
            return false;
        }
        let net = self.points();
        let (rows, cols) = (net.nrows(), net.ncols());
        let points = net.points();
        let step = |i: usize, by: usize| match (points.get(i), points.get(i + by)) {
            (Some(a), Some(b)) => Point3::from_array(*b) - Point3::from_array(*a),
            _ => Vec3::new(f64::NAN, 0.0, 0.0),
        };
        let along_u = (0..rows.saturating_sub(1) * cols).map(|i| step(i, cols));
        let along_v = (0..rows * cols)
            .filter(|i| i % cols + 1 != cols)
            .map(|i| step(i, 1));
        let (Some(us), Some(vs)) = (cone(along_u, n), cone(along_v, n)) else {
            return false;
        };
        // each step is within a few roundings of its direction
        let mut sines = us
            .iter()
            .flat_map(|u| vs.iter().map(move |v| n.dot(u.cross(*v))));
        let margin = gamma(64);
        sines.clone().all(|s| s > margin) || sines.all(|s| s < -margin)
    }

    /// Whether the surface, planar to `zone`, folds over itself inside a trim by more than
    /// `zone` (module docs), with the number of pieces examined. `side` answers where a box
    /// of the domain lies against the trim; for the whole surface, `Inside` for each.
    ///
    /// # Errors
    ///
    /// Those of [`Self::bernstein_patches`]; [`NurbsSurfaceError::Stopped`] once `stop` is
    /// set.
    pub fn planar_fold(
        &self,
        zone: f64,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        stop: &Stop,
    ) -> Result<(PlanarFold, usize)> {
        let points = self.points().points();
        let clamped = [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .all(|a| self.knot_vector(a).is_clamped());
        let weighted = self
            .weights()
            .is_none_or(|w| w.points().iter().all(|&w| w > 0.0));
        if !clamped || !weighted {
            return Ok((PlanarFold::NotPlanar, 0));
        }
        let Some(n) = across(points) else {
            return Ok((PlanarFold::NotPlanar, 0));
        };
        if !matches!(thickness(points, n), t if t < zone) {
            return Ok((PlanarFold::NotPlanar, 0));
        }
        if self.steps_unfolded(n) {
            return Ok((PlanarFold::Unfolded, 0));
        }
        let mut examined = 0;
        let fold = self.planar_search(n, zone, side, stop, &mut examined)?;
        Ok((fold, examined))
    }

    /// The search of [`Self::planar_fold`].
    fn planar_search(
        &self,
        n: Vec3,
        zone: f64,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        stop: &Stop,
        examined: &mut usize,
    ) -> Result<PlanarFold> {
        let net = self.points();
        // about a point of the net, so the forms' rounding follows its size
        let Some(&base) = net.points().get(net.points().len() / 2) else {
            return Ok(PlanarFold::NotPlanar);
        };
        let moved = net
            .points()
            .iter()
            .map(|p| {
                let d = Point3::from_array(*p) - Point3::from_array(base);
                [d.x, d.y, d.z]
            })
            .collect();
        let (u, v) = (
            self.knot_vector(ParamAxis::U),
            self.knot_vector(ParamAxis::V),
        );
        let about = Self::new(
            u.clone(),
            v.clone(),
            Net::new(net.nrows(), net.ncols(), moved)?,
            self.weights().cloned(),
        )?;
        let (p, q) = (self.degree(ParamAxis::U), self.degree(ParamAxis::V));
        // the move and the weights, and the knot insertions of a net of more than one patch
        let one = net.nrows() == p + 1 && net.ncols() == q + 1;
        let start = gamma(3 + if one { 0 } else { 16 * (p + q) });
        let mut patches = Vec::new();
        for (uv, form) in about.bernstein_patches()? {
            let Some(piece) = Piece::new(uv, &form, n, start) else {
                return Ok(PlanarFold::Undecided);
            };
            patches.push(piece);
        }
        // the orientation of the smaller signed area first: most often there is none of it
        #[allow(clippy::cast_precision_loss)] // coefficients
        let area: f64 = patches
            .iter()
            .map(|p| p.j.f.coefficients().iter().sum::<f64>() / p.j.f.coefficients().len() as f64)
            .sum();
        let less = if area > 0.0 { -1.0 } else { 1.0 };
        let mut seek =
            |sign: f64| search(&patches, sign, n, zone, &mut *side, stop, &mut *examined);
        let first = seek(less)?;
        if matches!(first, Sheet::Shallow) {
            return Ok(PlanarFold::Unfolded);
        }
        Ok(match (first, seek(-less)?) {
            (_, Sheet::Shallow) => PlanarFold::Unfolded,
            (Sheet::Deep(a), Sheet::Deep(b)) => PlanarFold::Folds([b, a]),
            _ => PlanarFold::Undecided,
        })
    }
}

#[cfg(test)]
mod tests {
    use scx_nurbs::KnotVector;

    use super::*;

    fn bezier(p: usize) -> KnotVector {
        KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap()
    }

    fn whole(s: &NurbsSurface<3>) -> PlanarFold {
        s.planar_fold(1e-5, &mut |_| TrimSide::Inside, &Stop::new())
            .unwrap()
            .0
    }

    /// `x = (u - 1/2)^3 + a u`, `y = 3 v` by its control points: `J = 3 (3 (u - 1/2)^2 + a)`.
    fn stalled(a: f64) -> NurbsSurface<3> {
        let points = [0.0, 0.25, 0.0, 0.25]
            .into_iter()
            .zip([0.0, a / 3.0, 2.0 * a / 3.0, a])
            .flat_map(|(x, l)| [[x + l, 0.0, 1.0], [x + l, 3.0, 1.0]])
            .collect();
        NurbsSurface::new(bezier(3), bezier(1), Net::new(4, 2, points).unwrap(), None).unwrap()
    }

    /// At `a = 0` the Jacobian is zero on the whole line `u = 1/2` and changes no sign: no fold.
    /// Below 0 the sheet turns back between `u = 1/2 -+ sqrt(-a/3)`, by `4 (-a/3)^(3/2)`:
    /// 9.0e-6 at `a = -5.15e-4`, 1.1e-5 at `-5.9e-4`.
    #[test]
    fn a_line_where_the_sheet_stalls_is_no_fold() {
        for a in [1.0, 0.0, -1e-6, -5.15e-4] {
            assert_eq!(whole(&stalled(a)), PlanarFold::Unfolded, "a {a}");
        }
        for a in [-5.9e-4, -1e-2, -0.5] {
            let PlanarFold::Folds(at) = whole(&stalled(a)) else {
                panic!("a {a}: {:?}", whole(&stalled(a)));
            };
            let [p, q] = at.map(|p| 3.0 * (p.x - 0.5) * (p.x - 0.5) + a);
            assert!(p * q < 0.0, "a {a}: {at:?}");
        }
    }

    /// A net with a side drawn to a point, and one that is no plane.
    #[test]
    fn a_pole_does_not_fold_and_a_curved_net_is_not_asked() {
        let net = |points: Vec<[f64; 3]>| {
            NurbsSurface::new(bezier(1), bezier(1), Net::new(2, 2, points).unwrap(), None).unwrap()
        };
        let pole = net(vec![[0.0; 3], [0.0; 3], [2.0, 0.0, 0.0], [1.0, 3.0, 0.0]]);
        assert_eq!(whole(&pole), PlanarFold::Unfolded);
        let twisted = net(vec![
            [0.0; 3],
            [0.0, 3.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 3.0, 1.0],
        ]);
        assert_eq!(whole(&twisted), PlanarFold::NotPlanar);
    }
}
