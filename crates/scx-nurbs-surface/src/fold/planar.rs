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
//! the zone by a single branch: an open set `U` of the region, all of the one orientation, that
//! `F` maps one to one onto the disc. The face folds ([`PlanarFold::Folds`]) when both orientations are proved deep. It does
//! not ([`PlanarFold::Unfolded`]) when one of them is proved to be nowhere deep. Anything
//! else is [`PlanarFold::Undecided`].
//!
//! **Deep, proved.** `W` is a union of closed pieces of the parameter domain, inside the trim,
//! with `J` of the one sign on each (its Bernstein coefficients past their error bound). A
//! point `b` inside `W` whose image is farther than half a zone from the image of `W`'s
//! boundary: the degree of `F` on `W` is constant on the disc of that radius about `F(b)`, and
//! each preimage counts 1 with the one sign, so the degree is not 0 and the whole disc is
//! covered from `W`. No boundary comes near, so over the disc `F` on `W` is a proper local
//! homeomorphism (on a `C0` knot line too: the pieces round a point have one sign, so their
//! images go round once), that is a covering, and a disc is simply connected: the part of `W`
//! over it that holds `b` is a branch. `W`'s boundary is the sides of its pieces no other piece of it lies
//! against; a side's image lies in the hull of its control points.
//!
//! **Nowhere deep, proved.** The pieces left (neither shown free of the orientation nor outside
//! the trim) hold all of it. Suppose a branch over a disc of radius `r > zone / 2`, onto the open
//! set `U`. From the point over the centre follow the direction `(1, b)` in the parameters, `b`
//! fixed on each piece near the null direction of `F'` (along a line between two pieces whose
//! directions both lead into it, the mean of the two that follows the line, no faster than the
//! faster). `u` grows all along, so the path leaves `U`; and as `F` is one to one from `U` onto
//! the open disc, a path that leaves `U` has an image that comes as near the circle as one
//! likes: it is `r` long or longer. So is the path backward, and the two together, inside the
//! pieces left, are longer than the zone. But they are no longer than the sum over the columns
//! of `u` of the largest `|F_u + b F_v|` of the pieces in the column. If that is below the zone
//! there is no such branch. The same with `v` for `u`.
//!
//! So a fold is judged by how far the sheet turns back, never by its area: a needle `1e-7`
//! wide and 1 long is shallow. A zero of `J` at a point or along a line, where `J` does not
//! change sign, is no fold.
//!
//! **First test.** With no weights `S_u` is a positive sum of the net's steps along u and
//! `S_v` of those along v, so two cones of steps whose cross products along `n` all have one
//! sign prove the net unfolded, in time linear in it. Most nets end here.
//!
//! **Rounding.** A form's rounding is a bound of its values and never a sign. Each patch is taken
//! about a point of its own with the rounding of its extraction counted ([`super::local`]), and
//! the forms carry running bounds from there (`scx_algo::bernstein::Bounded`). A piece is free
//! of an orientation only where `J` **plus** its bound is not past zero, and has it only where
//! `J` less its bound is. A piece in between is left for the test of paths, which is a bound in
//! space: a pole's side, where `J = 0`, is a point there, and its pieces are short. Where that
//! does not settle it the answer is [`PlanarFold::Undecided`].
//!
//! A piece's place in its patch is a whole number of `2^-52` of the span ([`Part`]), so its
//! halves are those of its forms and a column is as wide as it is said to be, however narrow
//! the span stands beside its knots' own size. The box shown to the trims holds the piece: its
//! ends are rounded outward where they are not exact.

use std::collections::{BTreeMap, BinaryHeap};

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::certified::gamma;
use scx_num::eft::{two_prod, two_sum};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::powi;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::local::LocalPatch;
use super::regular::{MAX_REGULARITY_PATCHES, reduced_normal};
use crate::{NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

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

/// The parts a span is counted in.
const ONE: u64 = 1 << 52;

/// The parts of the narrowest piece: each reading of [`COLUMN_HALVINGS`] halves it exactly.
const LEAST: u64 = 1 << 6;

/// A stretch of one parameter: the parts `lo` to `hi` of [`ONE`] of the span numbered `span`.
#[derive(Debug, Clone, Copy)]
struct Part {
    span: usize,
    lo: u64,
    hi: u64,
}

/// `parts` of a span, exact: at most 53 bits.
#[allow(clippy::cast_precision_loss)]
fn share(parts: u64) -> f64 {
    parts as f64 / ONE as f64
}

impl Part {
    /// The halves, `None` for a piece at [`LEAST`].
    fn halves(self) -> Option<[Self; 2]> {
        let Self { span, lo, hi } = self;
        let m = lo + (hi - lo) / 2;
        (hi - lo > LEAST).then_some([Self { span, lo, hi: m }, Self { span, lo: m, hi }])
    }

    /// The ends counted from the first span's start: pieces side by side share them, across a
    /// knot too.
    fn ends(self) -> (u128, u128) {
        let from = self.span as u128 * u128::from(ONE);
        (from + u128::from(self.lo), from + u128::from(self.hi))
    }

    /// An interval that holds the stretch, of the span from `a` to `b`.
    fn outward(self, a: f64, b: f64) -> (f64, f64) {
        let at = |parts: u64| {
            if parts == 0 {
                return (a, a);
            }
            if parts == ONE {
                return (b, b);
            }
            let (t, e1) = two_sum(b, -a);
            let (m, e2) = two_prod(t, share(parts));
            let (x, e3) = two_sum(a, m);
            let slack = (e1.abs() + e2.abs() + e3.abs()) * (1.0 + gamma(4));
            if slack == 0.0 {
                (x, x)
            } else {
                ((x - slack).next_down().max(a), (x + slack).next_up().min(b))
            }
        };
        (at(self.lo).0, at(self.hi).1)
    }
}

/// One piece of the net and what is known of it.
#[derive(Clone)]
struct Piece {
    /// Its place in the patch along u and v, and the patch's box.
    at: [Part; 2],
    patch: Extent2d,
    /// `J`, times the sign sought.
    j: Bounded,
    /// `w F_u - w_u F` and the same along v: `w^2` times the partials, in the patch's
    /// parameters, each from 0 to 1.
    partials: [Bounded3; 2],
    /// The homogeneous net about `base`, and the weight.
    p: Bounded3,
    base: Point3,
    w: Option<Bounded>,
    inside: bool,
}

/// The partial of a piece's image along one direction of its parameters, over the square of
/// the least weight: how long the image of a path in that direction is, a span of the
/// parameter.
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
    /// The piece on all of `patch`, `n` across the net.
    fn new(patch: LocalPatch, n: Vec3) -> Option<Self> {
        let LocalPatch {
            uv,
            span: [iu, iv],
            base,
            p,
            w,
        } = patch;
        if let Some(w) = &w
            && !matches!(w.f.min_coefficient() - w.err, x if x > 0.0)
        {
            return None;
        }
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
        let whole = |span| Part {
            span,
            lo: 0,
            hi: ONE,
        };
        j.is_finite().then(|| Self {
            at: [whole(iu), whole(iv)],
            patch: uv,
            j,
            partials,
            p,
            base,
            w,
            inside: false,
        })
    }

    /// A box of parameters that holds the piece at `at` of this one's patch.
    fn around(&self, at: [Part; 2]) -> Option<Extent2d> {
        let e = &self.patch;
        let [u, v] = at;
        let (u0, u1) = u.outward(e.x_min(), e.x_max());
        let (v0, v1) = v.outward(e.y_min(), e.y_max());
        Extent2d::from_bounds(u0, v0, u1, v1)
    }

    fn part(&self, axis: ParamAxis) -> Part {
        let [u, v] = self.at;
        match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        }
    }

    /// The places of the halves along `axis`.
    fn half_places(&self, axis: ParamAxis) -> Option<[[Part; 2]; 2]> {
        let [u, v] = self.at;
        Some(match axis {
            ParamAxis::U => u.halves()?.map(|u| [u, v]),
            ParamAxis::V => v.halves()?.map(|v| [u, v]),
        })
    }

    /// The parameters about at the shares `s` and `t` of the piece.
    fn parameters(&self, s: f64, t: f64) -> Point2 {
        let at = |p: Part, lo: f64, hi: f64, s: f64| {
            let x = share(p.lo) + s * share(p.hi - p.lo);
            (lo + x * (hi - lo)).clamp(lo, hi)
        };
        let [u, v] = self.at;
        let e = &self.patch;
        Point2::new(
            at(u, e.x_min(), e.x_max(), s),
            at(v, e.y_min(), e.y_max(), t),
        )
    }

    /// Whether the orientation sought may lie in the piece: `J` plus its bound is past zero
    /// somewhere, or is not shown not to be.
    fn may_hold(&self) -> bool {
        !matches!(self.j.f.max_coefficient() + self.j.err, x if x <= 0.0)
    }

    /// Whether all of the piece has the orientation sought.
    fn all(&self) -> bool {
        self.j.f.min_coefficient() > self.j.err
    }

    fn halves(&self, axis: ParamAxis) -> Option<[Self; 2]> {
        let [e0, e1] = self.half_places(axis)?;
        let [j0, j1] = halves(&self.j, axis);
        let [au, av] = &self.partials;
        let ([a0, a1], [b0, b1]) = (halves3(au, axis), halves3(av, axis));
        let [p0, p1] = halves3(&self.p, axis);
        let [w0, w1] = match &self.w {
            None => [None, None],
            Some(w) => halves(w, axis).map(Some),
        };
        let part = |at, j, partials, p, w| Self {
            at,
            patch: self.patch,
            j,
            partials,
            p,
            base: self.base,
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
        let (a, o) = match along {
            ParamAxis::U => (au, av),
            ParamAxis::V => (av, au),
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
            over: w * w,
        }
    }

    /// The image at the shares `s` and `t` of the piece, from `from` (computed).
    fn image(&self, s: f64, t: f64, from: Point3) -> Vec3 {
        let w = self.w.as_ref().map_or(1.0, |w| w.f.eval(s, t));
        let [x, y, z] = components(&self.p).map(|c| c.f.eval(s, t) / w);
        Vec3::new(x, y, z) + (self.base - from)
    }

    /// The bound of a computed point of the piece's image, or of a control point of a line of
    /// it, from `from`, from the exact one: the forms' bounds over the weight, `extra` more
    /// roundings, and those of the step from `from` to the piece's own point.
    fn image_error(&self, extra: usize, from: Point3) -> f64 {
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
        let own = (err + we * size) / w + gamma(6 * (du + dv) + extra) * size * (1.0 + most);
        2.0 * (own + gamma(3) * ((self.base - from).length() + size))
    }

    /// The control points, from `from`, of the piece's side `axis = low or high end`, between
    /// `lo` and `hi` of the other parameter ([`Part::ends`]).
    fn side(
        &self,
        axis: ParamAxis,
        high: bool,
        lo: u128,
        hi: u128,
        from: Point3,
    ) -> Option<Vec<Vec3>> {
        let (a, b) = self.part(other(axis)).ends();
        // exact: the widths are at most 53 bits, the piece's a power of 2
        #[allow(clippy::cast_precision_loss)]
        let share = |x: u128| (x.clamp(a, b) - a) as f64 / (b - a) as f64;
        let (s, t) = (share(lo), share(hi));
        let shift = self.base - from;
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
                    Vec3::new(x / w, y / w, z / w) + shift
                })
                .collect(),
        )
    }
}

/// The other parameter.
const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

/// `v` without its part along the unit vector `n`.
fn flattened(v: Vec3, n: Vec3) -> Vec3 {
    v - n * v.dot(n)
}

/// The step across the slab from `b` to the nearest point of the segment from `p` to `q`.
fn toward(b: Vec3, p: Vec3, q: Vec3, n: Vec3) -> Vec3 {
    let (d, e) = (flattened(q - p, n), flattened(p - b, n));
    let t = (-e.dot(d) / d.length_squared()).clamp(0.0, 1.0);
    e + d * if t.is_finite() { t } else { 0.0 }
}

/// A piece of the boundary of `W` (module docs): the control points of its image, a line with
/// positive weights, and their error bound.
struct Segment {
    points: Vec<Vec3>,
    err: f64,
}

impl Segment {
    /// About how far the image is from `b`, by its chord.
    fn near(&self, b: Vec3, n: Vec3) -> f64 {
        match (self.points.first(), self.points.last()) {
            (Some(&p), Some(&q)) => toward(b, p, q, n).length(),
            _ => 0.0,
        }
    }

    /// Whether the image is proved farther than `r` from `b`, seen along `n`: past a line
    /// across the direction to the chord's nearest point.
    fn clear(&self, b: Vec3, n: Vec3, r: f64) -> bool {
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
fn uncovered(lo: u128, hi: u128, cover: Option<&Vec<(u128, u128)>>) -> Vec<(u128, u128)> {
    let mut on: Vec<(u128, u128)> = cover
        .into_iter()
        .flatten()
        .copied()
        .filter(|&(a, b)| a < hi && b > lo)
        .collect();
    on.sort_unstable();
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

/// A stretch of one side of a piece of a union: the piece, the side's axis, whether it is the
/// high one, and its ends along the other parameter ([`Part::ends`]).
type Stretch = (usize, ParamAxis, bool, u128, u128);

/// The stretches on each line of one parameter, by the line's place.
type Lines = BTreeMap<u128, Vec<(u128, u128)>>;

/// The boundary of the union `w` of pieces: every side, less what another piece lies against.
fn boundary(w: &[Piece]) -> Option<Vec<Stretch>> {
    // for each axis and end, the sides on each line
    let mut sides: [[Lines; 2]; 2] = Default::default();
    let ends = |p: &Piece, axis: ParamAxis| {
        let (low, high) = p.part(axis).ends();
        ([low, high], p.part(other(axis)).ends())
    };
    for piece in w {
        for (axis, lines) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&mut sides) {
            let (at, along) = ends(piece, axis);
            for (x, line) in at.into_iter().zip(lines) {
                line.entry(x).or_default().push(along);
            }
        }
    }
    let mut out = Vec::new();
    for (i, piece) in w.iter().enumerate() {
        for (axis, lines) in [ParamAxis::U, ParamAxis::V].into_iter().zip(&sides) {
            let ([low, high], (a, b)) = ends(piece, axis);
            let [lows, highs] = lines;
            for (x, is_high, against) in [(low, false, highs), (high, true, lows)] {
                for (a, b) in uncovered(a, b, against.get(&x)) {
                    out.push((i, axis, is_high, a, b));
                }
            }
        }
    }
    (!out.is_empty()).then_some(out)
}

/// A point of the union `w` whose image is proved farther than `r` from the image of the
/// union's boundary (module docs).
fn deep(w: &[Piece], n: Vec3, r: f64, budget: &mut Budget) -> Result<Option<Point2>> {
    let (Some(sides), Some(origin)) = (boundary(w), w.first().map(|p| p.base)) else {
        return Ok(None);
    };
    let segment = |&(i, axis, high, a, b): &Stretch, from: Point3| {
        let piece = w.get(i)?;
        Some(Segment {
            points: piece.side(axis, high, a, b, from)?,
            err: piece.image_error(8, from),
        })
    };
    charge(budget, w.len() + sides.len())?;
    let segments = sides.iter().map(|s| segment(s, origin));
    let Some(segments) = segments.collect::<Option<Vec<_>>>() else {
        return Ok(None);
    };
    // about how far the image at the shares `at` of `piece` is from the boundary, or less than
    // `floor`
    let room = |piece: &Piece, at: [f64; 2], floor: f64| {
        let b = piece.image(at[0], at[1], origin);
        let mut least = f64::INFINITY;
        for s in &segments {
            least = least.min(s.near(b, n));
            if least <= floor {
                break;
            }
        }
        least
    };
    let mut best: Option<(f64, &Piece, [f64; 2])> = None;
    for piece in w {
        // the points of one piece are one unit for every 16 segments they are held against
        charge(budget, segments.len() / 16)?;
        for s in [0.25, 0.5, 0.75] {
            for t in [0.25, 0.5, 0.75] {
                let floor = best.map_or(0.0, |b| b.0);
                let d = room(piece, [s, t], floor);
                if d > floor {
                    best = Some((d, piece, [s, t]));
                }
            }
        }
    }
    let Some((mut far, piece, mut b)) = best else {
        return Ok(None);
    };
    // the piece's best point, by halving steps inside it
    let mut step = 0.125;
    while far <= 2.0 * r && step > 1e-4 {
        charge(budget, segments.len() / 16)?;
        let mut moved = false;
        for (ds, dt) in [(step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)] {
            let c = [b[0] + ds, b[1] + dt];
            if c.iter().all(|&x| 0.0 < x && x < 1.0) {
                let d = room(piece, c, far);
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
        return Ok(None);
    }
    // the proof, from the piece's own point: what lies near is read as closely as it stands
    let from = piece.base;
    let image = piece.image(b[0], b[1], from);
    let r = r + piece.image_error(8, from);
    let mut open: Vec<(usize, _)> = sides.iter().map(|&s| (0, s)).collect();
    while let Some((splits, side)) = open.pop() {
        charge(budget, 1)?;
        let Some(s) = segment(&side, from) else {
            return Ok(None);
        };
        if s.clear(image, n, r) {
            continue;
        }
        let (i, axis, high, lo, hi) = side;
        // a stretch may end between a piece's parts; its middle is a whole number of them
        let m = lo + (hi - lo) / 2;
        if splits >= MAX_SEGMENT_SPLITS || m == lo {
            return Ok(None);
        }
        open.push((splits + 1, (i, axis, high, lo, m)));
        open.push((splits + 1, (i, axis, high, m, hi)));
    }
    Ok(Some(piece.parameters(b[0], b[1])))
}

/// Charges `work` to the search's budget, before the work is done.
fn charge(budget: &mut Budget, work: usize) -> Result<()> {
    budget
        .charge(work as u64)
        .map_err(|e: Exhausted| NurbsSurfaceError::Exhausted(e))
}

/// Whether every path of `along` through `pieces` is proved shorter than `zone` (module docs):
/// each piece one column, then parted into finer ones ([`COLUMN_HALVINGS`]).
fn shallow(pieces: &[&Piece], along: ParamAxis, zone: f64, budget: &mut Budget) -> Result<bool> {
    let columns = |halvings: i32| {
        let mut spans = Vec::new();
        for p in pieces {
            let (lo, hi) = p.part(along).ends();
            let mut parts = vec![(lo, hi, p.steepness(along))];
            for _ in 0..halvings {
                parts = parts
                    .into_iter()
                    .flat_map(|(lo, hi, s)| {
                        let m = lo + (hi - lo) / 2;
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
        charge(budget, pieces.len() << halvings)?;
        let path = longest_path(columns(halvings));
        if path < zone {
            return Ok(true);
        }
        // where the speed falls evenly to 0 across a piece, `n` columns read its path long by
        // one part in `n`; four times that is left before the finer reading is given up
        if path > zone * (1.0 + 4.0 / powi(2.0, halvings)) {
            return Ok(false);
        }
    }
    Ok(false)
}

/// The sum over the columns of `spans` (from, to, speed) of the largest speed times the width,
/// a bound of a path through them.
fn longest_path(mut spans: Vec<(u128, u128, f64)>) -> f64 {
    if !spans.iter().all(|s| s.2.is_finite()) {
        return f64::INFINITY;
    }
    spans.sort_by_key(|s| s.0);
    let mut ends: Vec<u128> = spans.iter().flat_map(|s| [s.0, s.1]).collect();
    ends.sort_unstable();
    ends.dedup();
    // the spans over the current column, the fastest first (a speed is not negative, so its
    // bits are in its order)
    let mut over: BinaryHeap<(u64, u128)> = BinaryHeap::new();
    let mut next = spans.iter().peekable();
    let mut total = 0.0_f64;
    for (&a, &b) in ends.iter().zip(ends.iter().skip(1)) {
        while let Some(&&(_, hi, speed)) = next.peek().filter(|s| s.0 <= a) {
            over.push(((speed + 0.0).to_bits(), hi));
            next.next();
        }
        while over.peek().is_some_and(|&(_, hi)| hi <= a) {
            over.pop();
        }
        if let Some(&(speed, _)) = over.peek() {
            // within a span, so at most 53 bits
            #[allow(clippy::cast_precision_loss)]
            let width = (b - a) as f64 / ONE as f64;
            total += width * f64::from_bits(speed);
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
    budget: &mut Budget,
) -> Result<Sheet> {
    let mut open: Vec<Piece> = patches
        .iter()
        .map(|p| Piece {
            j: p.j.scale(sign),
            ..p.clone()
        })
        .collect();
    let limit = patches.len() + MAX_PIECES;
    let mut examined = 0;
    let mut all: Vec<Piece> = Vec::new();
    let mut tried = 0;
    loop {
        let mut left = Vec::with_capacity(open.len());
        for mut piece in open {
            if stop.is_set() {
                return Err(NurbsSurfaceError::Stopped(Stopped));
            }
            examined += 1;
            charge(budget, 1)?;
            if !piece.may_hold() {
                continue;
            }
            if !piece.inside {
                match piece.around(piece.at).map(&mut *side) {
                    Some(TrimSide::Outside) => continue,
                    Some(TrimSide::Inside) => piece.inside = true,
                    Some(TrimSide::Near) | None => {}
                }
            }
            if piece.inside && piece.all() {
                all.push(piece);
            } else {
                left.push(piece);
            }
        }
        let held: Vec<&Piece> = left.iter().chain(&all).collect();
        for axis in [ParamAxis::U, ParamAxis::V] {
            if shallow(&held, axis, zone, budget)? {
                return Ok(Sheet::Shallow);
            }
        }
        let last = left.is_empty() || examined >= limit;
        // asked again only once the union has grown by half
        if !all.is_empty() && (last || 2 * all.len() >= 3 * tried) {
            tried = all.len();
            if let Some(b) = deep(&all, n, 0.5 * zone, budget)? {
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
    let mut parts = |axis: ParamAxis| {
        piece.half_places(axis).is_some_and(|halves| {
            halves
                .into_iter()
                .any(|at| piece.around(at).is_some_and(|b| side(b) != TrimSide::Near))
        })
    };
    if parts(ParamAxis::U) {
        return uv;
    }
    if parts(ParamAxis::V) {
        return vu;
    }
    let [au, av] = &piece.partials;
    let [pu, pv] = piece.at.map(|p| share(p.hi - p.lo));
    if longest(au) * pu >= longest(av) * pv {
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
    /// `zone` (module docs). `side` answers where a box of the domain lies against the trim; for
    /// the whole surface, `Inside` for each. `budget` is charged as the search goes, and before
    /// what it is charged for: each piece examined, each column read, each piece and side of a
    /// union.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Exhausted`] once `budget` runs out; [`NurbsSurfaceError::Stopped`]
    /// once `stop` is set.
    pub fn planar_fold(
        &self,
        zone: f64,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        stop: &Stop,
        budget: &mut Budget,
    ) -> Result<PlanarFold> {
        let points = self.points().points();
        let clamped = [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .all(|a| self.knot_vector(a).is_clamped());
        let weighted = self
            .weights()
            .is_none_or(|w| w.points().iter().all(|&w| w > 0.0));
        if !clamped || !weighted {
            return Ok(PlanarFold::NotPlanar);
        }
        let Some(n) = across(points) else {
            return Ok(PlanarFold::NotPlanar);
        };
        if !matches!(thickness(points, n), t if t < zone) {
            return Ok(PlanarFold::NotPlanar);
        }
        if self.steps_unfolded(n) {
            return Ok(PlanarFold::Unfolded);
        }
        self.planar_search(n, zone, side, stop, budget)
    }

    /// The search of [`Self::planar_fold`].
    fn planar_search(
        &self,
        n: Vec3,
        zone: f64,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        stop: &Stop,
        budget: &mut Budget,
    ) -> Result<PlanarFold> {
        let mut patches = Vec::new();
        for patch in self.local_patches()? {
            let Some(piece) = Piece::new(patch, n) else {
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
        let mut seek = |sign: f64| search(&patches, sign, n, zone, &mut *side, stop, &mut *budget);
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
    use crate::Net;

    fn bezier(p: usize) -> KnotVector {
        KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap()
    }

    fn whole(s: &NurbsSurface<3>) -> PlanarFold {
        let mut budget = Budget::unlimited();
        s.planar_fold(1e-5, &mut |_| TrimSide::Inside, &Stop::new(), &mut budget)
            .unwrap()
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

    /// A strip `y` from 0 to 1 through the given `x`, degree 1, over `knots`.
    fn strip(knots: Vec<f64>, xs: &[f64]) -> NurbsSurface<3> {
        let points = xs.iter().flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        let net = Net::new(xs.len(), 2, points.collect()).unwrap();
        NurbsSurface::new(KnotVector::new(1, knots).unwrap(), bezier(1), net, None).unwrap()
    }

    /// The last panel turns back 1.5e-5 over the one before it, which is `M` long: past the zone,
    /// however far the net reaches. Where the net's own rounding, `M / 2^52`, was read as `J = 0`
    /// the fold was called none at `M` = 2e9.
    #[test]
    fn a_fold_at_the_end_of_a_long_panel_is_found() {
        for m in [10.0, 1e6, 1e9, 2e9, 3e9] {
            let back = m - (m - 1.5e-5);
            assert!(back > 1.4e-5);
            let s = strip(
                vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0],
                &[0.0, 1.0, 2.0, 3.0, m, m - 1.5e-5],
            );
            let PlanarFold::Folds([a, b]) = whole(&s) else {
                panic!("M {m}: {:?}", whole(&s));
            };
            assert!(
                a.x.max(b.x) > 4.0 && a.x.min(b.x) < 4.0,
                "M {m}: {a:?} {b:?}"
            );
        }
        // and none where it turns back by less than the zone
        for m in [10.0, 1e6] {
            let s = strip(
                vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0],
                &[0.0, 1.0, 2.0, 3.0, m, m - 0.9e-5],
            );
            assert_eq!(whole(&s), PlanarFold::Unfolded, "M {m}");
        }
    }

    /// The same net over knots a few steps of the last place apart, far from 0: a span has two or
    /// four values of the parameter in it, and the answer is that of the net.
    #[test]
    fn a_narrow_interval_far_from_zero_is_read_exactly() {
        let at = powi(2.0, 30);
        // the spacing of doubles there is 2^-22
        for steps in [2.0, 4.0, 1024.0] {
            let h = steps * powi(2.0, -22);
            let knots = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0].map(|k| at + k * h).to_vec();
            for (back, folds) in [(1.5e-5, true), (0.5, true), (0.9e-5, false), (-1.0, false)] {
                let s = strip(knots.clone(), &[0.0, 1.0, 2.0, 2.0 - back]);
                let got = whole(&s);
                assert_eq!(
                    matches!(got, PlanarFold::Folds(_)),
                    folds,
                    "{steps} {back}: {got:?}"
                );
                assert!(
                    folds || got == PlanarFold::Unfolded,
                    "{steps} {back}: {got:?}"
                );
            }
        }
    }

    /// Pieces of a span whose middles are no doubles: each box shown to the trims holds its
    /// piece, and side by side they leave no gap.
    #[test]
    fn a_part_of_a_span_lies_in_its_box() {
        let (a, b) = (0.1, 0.1 + 6.0 * f64::EPSILON);
        let mut open = vec![Part {
            span: 0,
            lo: 0,
            hi: ONE,
        }];
        for _ in 0..6 {
            let mut end = a;
            for p in &open {
                let (lo, hi) = p.outward(a, b);
                assert!(a <= lo && lo <= end && end <= hi && hi <= b);
                end = hi;
            }
            assert_eq!(end.to_bits(), b.to_bits());
            open = open.into_iter().flat_map(|p| p.halves().unwrap()).collect();
        }
    }

    /// The budget is spent inside the search: a fold just at the zone, which takes many pieces and
    /// fine columns, stops within what was left.
    #[test]
    fn the_budget_ends_the_search() {
        let s = stalled(-5.5e-4);
        let run = |budget: &mut Budget| {
            s.planar_fold(1e-5, &mut |_| TrimSide::Inside, &Stop::new(), budget)
        };
        let mut all = Budget::unlimited();
        run(&mut all).unwrap();
        assert!(all.used() > 40, "{}", all.used());
        let mut some = Budget::new(all.used() / 2);
        assert!(matches!(
            run(&mut some),
            Err(NurbsSurfaceError::Exhausted(_))
        ));
        let mut enough = Budget::new(all.used());
        run(&mut enough).unwrap();
    }
}
