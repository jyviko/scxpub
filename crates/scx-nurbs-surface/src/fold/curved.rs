// Written for solidcorex. Apache-2.0.
//! Whether a curved net folds over itself inside a trim ([`NurbsSurface::curved_fold`], row
//! `PF7027`).
//!
//! **What counts.** A sheet folds where a connected part of it lies in a slab thinner than the
//! zone and lies over itself there: one disc wider than the zone covered by two branches of
//! opposite orientation, inside the trims ([`super::overlap`]). A tight bend with more than the
//! zone of room under it is no fold, however small its radius.
//!
//! **Where it cannot be.** Three tests, each of the cells round one another.
//!
//! - *The normals.* Let `f` and `g` be the heights of the two sheets over a disc of radius
//!   `r > zone / 2`, both in a slab thinner than the zone, that do not cross. By the divergence
//!   theorem the mean gradient of a function over a disc is at most `2 / (pi r)` of its span, so
//!   those of `f` and `g` differ by less than `4 / pi`. The normal of a mean gradient lies in
//!   every convex cone that holds the sheet's normals, and one sheet's are turned over: a cone
//!   that holds both holds two directions `180 - 2 atan(2 / pi) = 115` degrees apart or more. A
//!   part whose normals lie in one cone of half that ([`NARROW`]) holds no fold.
//! - *The room.* Let `A` be the least stretch of the mean of the partials over any set of points
//!   of the part, and `B` bound the second derivatives. The two points over the disc's centre are
//!   less than the zone apart, so less than `zone / A` in the parameters, and the partials there
//!   differ by less than `B zone / A`. If that is below `A` one tangent plane is brought to the
//!   other with no singular one between, by less than a right angle: no fold. So a sheet that
//!   leans as it turns is settled at cells of `A / B`, far above the zone. Not across a `C0` line.
//! - *The width.* A part whose image is thinner than the zone across some line covers no such disc
//!   seen from anywhere.
//!
//! Sheets that cross each other are not looked for here.
//!
//! **The search.** Cells of the parameters, from the spans down by halves. Each is judged with the
//! cells of its size round it, across knots and halving lines, less those proved outside the
//! trims. It is left where the test above says so; where all of them lie in a slab thinner than
//! the zone they are asked [`super::overlap`]; else it is halved, along the parameter that
//! carries it farther across the slab. A fold in a part no larger than a cell is in the
//! cells round the one it touches, so it is not lost between two that are each narrow.
//!
//! A sheet that leans leaves the slab beside its fold, and cells are of fixed sizes: where both
//! orientations are there and one is shallow, the slab is laid once more about the turn and the
//! larger cells round it are cut to it ([`Search::about_the_turn`]).
//!
//! **What an answer says.** [`CurvedFold::Folds`] is a proof. [`CurvedFold::NotFound`] says that
//! the search ended and that nothing was left open: it is a search of the cells it made, not a
//! proof that no slab holds a fold. [`CurvedFold::Undecided`] is a cell the search could not
//! settle: the overlap neither proved nor excluded, a normal or a weight lost in rounding, or
//! more cells than [`MAX_CELLS`] or work than [`MOST_WORK`]. A fold across the two ends of a closed surface is not looked for.

use std::collections::{BTreeMap, VecDeque};
use std::rc::Rc;

use scx_algo::bernstein::{Bounded, Bounded3};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{acos, asin, cos, sin};
use scx_num::matrix::Matrix;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::cell::{Cell, components};
use super::local::Place;
use super::overlap::{Ask, Overlap, overlap};
use super::planar::{Piece, TrimSide, Turn, charge, form_work};
use super::regular::{MAX_REGULARITY_PATCHES, reduced_normal};
use crate::{NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// The answer of [`NurbsSurface::curved_fold`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CurvedFold {
    /// An unclamped end, or a weight not positive: not asked.
    NotAsked,
    /// The search ended and found none (module docs).
    NotFound,
    /// The surface lies over itself within the zone: a point of each of two sheets of opposite
    /// orientation that cover one disc wider than the zone, about the images of the two.
    Folds([Point2; 2]),
    /// The search left a part unsettled.
    Undecided,
}

/// The most cells judged past the spans.
const MAX_CELLS: usize = MAX_REGULARITY_PATCHES;

/// The most work of one surface's search: past it the answer is [`CurvedFold::Undecided`]. The
/// folds of the tests take up to 164,000, and sound sheets not close to one under 40,000.
const MOST_WORK: u64 = 250_000;

/// The most pieces one slab's search examines past those it is given, and at the last asking: an
/// open slab is asked again on halves of its cells.
const SLAB_PIECES: [usize; 2] = [250, 1_500];

/// How often an open slab's cells are halved, and how much longer than the zone the image of one
/// stays: a smallest fold is then still whole in the cells round the one it touches.
const ASKED_AGAIN: usize = 6;
const LONGER: f64 = 16.0;

/// The cosine of the half angle of a cone of normals that holds no fold: 57.5 degrees, below
/// `90 - atan(2 / pi)` (module docs).
const NARROW: f64 = 0.537_3;

/// How often larger than its rounding a normal must be to have a direction.
const CLEAR: f64 = 1e3;

/// How often the slab is laid again about a turn, and the halvings that cut cells to it.
const LAID: usize = 4;
const CUTS: usize = 5;

/// The most pieces cut for one slab.
const MAX_CUT: usize = 2_000;

/// The place of a cell: how often the spans are halved along each parameter, and its number
/// among all the cells so made.
type Key = ([u32; 2], [usize; 2]);

/// The places of the halves of the cell `key`.
fn halved(([lu, lv], [iu, iv]): Key, axis: ParamAxis) -> [Key; 2] {
    match axis {
        ParamAxis::U => [0, 1].map(|h| ([lu + 1, lv], [2 * iu + h, iv])),
        ParamAxis::V => [0, 1].map(|h| ([lu, lv + 1], [iu, 2 * iv + h])),
    }
}

/// Directions within an angle of an axis.
#[derive(Clone, Copy)]
struct Cone {
    axis: Vec3,
    half: f64,
}

/// The cone of the values of a form with the coefficients `c`, each within `err` of its own,
/// `None` where one may point away from the others or have no direction.
fn cone(c: impl Iterator<Item = Vec3> + Clone, err: f64) -> Option<Cone> {
    let sum = c
        .clone()
        .filter_map(Vec3::normalized)
        .fold(Vec3::ZERO, |s, v| s + v.as_vec());
    let axis = sum.normalized()?.as_vec();
    let (mut least, mut cosine) = (f64::INFINITY, 1.0_f64);
    for v in c {
        let along = v.dot(axis);
        least = least.min(along);
        cosine = cosine.min(along / v.length());
    }
    // a value is a mean of the coefficients, so at least `least` along the axis, and the error
    // turns it by its share of that
    if !(least > CLEAR * err && least > 0.0 && cosine > 0.0) {
        return None;
    }
    let half = acos(cosine.min(1.0)) + 2.0 * err / least + 1e-7;
    Some(Cone { axis, half })
}

/// The cone that holds each of `cones`, by the mean of their axes.
fn joined(cones: &[Cone]) -> Option<Cone> {
    let sum = cones.iter().fold(Vec3::ZERO, |s, c| s + c.axis);
    let axis = sum.normalized()?.as_vec();
    let half = cones
        .iter()
        .map(|c| acos(c.axis.dot(axis).clamp(-1.0, 1.0)) + c.half + 1e-7)
        .fold(0.0, f64::max);
    Some(Cone { axis, half })
}

/// The cone of the cross products of two cones' directions.
fn crossed(a: Cone, b: Cone) -> Option<Cone> {
    let c = a.axis.cross(b.axis);
    // each unit vector is within its chord of its axis, so the product is within their sum
    let off = 2.0 * (sin(0.5 * a.half) + sin(0.5 * b.half));
    let sine = off / c.length();
    let axis = c.normalized()?.as_vec();
    (sine < 1.0).then(|| Cone {
        axis,
        half: asin(sine) + 1e-7,
    })
}

fn narrow(cones: &[Option<Cone>]) -> bool {
    let all: Option<Vec<Cone>> = cones.iter().copied().collect();
    all.as_deref()
        .and_then(joined)
        .is_some_and(|c| c.half < core::f64::consts::FRAC_PI_2 && cos(c.half) > NARROW)
}

/// The steps of a net of `rows` by `cols` points along each parameter.
fn steps(points: &[Vec3], cols: usize) -> [impl Iterator<Item = Vec3> + Clone + '_; 2] {
    let step = move |i: usize, by: usize| Some(*points.get(i + by)? - *points.get(i)?);
    let along = move |by: usize| {
        (0..points.len())
            .filter(move |i| by == cols || i % cols + 1 != cols)
            .filter_map(move |i| step(i, by))
    };
    [along(cols), along(1)]
}

/// The coefficients of a form of vectors, and their error.
fn coefficients(f: &Bounded3) -> (Vec<Vec3>, f64) {
    let [x, y, z] = components(f);
    let c = x.f.coefficients().iter().zip(y.f.coefficients());
    let c = c.zip(z.f.coefficients());
    let c = c.map(|((x, y), z)| Vec3::new(*x, *y, *z)).collect();
    (c, (x.err + y.err + z.err) * (1.0 + gamma(4)))
}

/// The cone of a cell's normals: by the steps of its net where it has no weights, a product of
/// two sums with positive factors, and by the reduced normal's own coefficients.
fn normals(cell: &Cell) -> Option<Cone> {
    if cell.w.is_none() {
        let (points, err) = coefficients(&cell.p);
        let (_, dv) = cell.p.x.f.degrees();
        let [u, v] = steps(&points, dv + 1);
        let by_steps = cone(u, 2.0 * err).zip(cone(v, 2.0 * err));
        if let Some(c) = by_steps.and_then(|(u, v)| crossed(u, v))
            && c.half < 0.35
        {
            return Some(c);
        }
    }
    let (c, err) = coefficients(&reduced_normal(&cell.p, cell.w.as_ref())?);
    cone(c.iter().copied(), err)
}

fn each(a: Vec3, b: Vec3, f: fn(f64, f64) -> f64) -> Vec3 {
    Vec3::new(f(a.x, b.x), f(a.y, b.y), f(a.z, b.z))
}

/// The values a partial takes: a box, by its middle and half its diagonal.
#[derive(Clone, Copy)]
struct Values {
    lo: Vec3,
    hi: Vec3,
}

impl Values {
    fn of(points: impl Iterator<Item = Vec3>, err: f64) -> Self {
        let (mut lo, mut hi) = (Vec3::splat(f64::INFINITY), Vec3::splat(f64::NEG_INFINITY));
        for p in points {
            (lo, hi) = (each(lo, p, f64::min), each(hi, p, f64::max));
        }
        let e = Vec3::splat(err);
        Self {
            lo: lo - e,
            hi: hi + e,
        }
    }

    fn with(self, other: Self) -> Self {
        Self {
            lo: each(self.lo, other.lo, f64::min),
            hi: each(self.hi, other.hi, f64::max),
        }
    }

    fn middle(self) -> Vec3 {
        self.lo * 0.5 + self.hi * 0.5
    }

    fn radius(self) -> f64 {
        0.5 * (self.hi - self.lo).length()
    }

    fn most(self) -> f64 {
        self.middle().length() + self.radius()
    }
}

/// The partials over a cell, in the surface's own parameters, and bounds of the second ones:
/// along u twice, along both, along v twice.
#[derive(Clone, Copy)]
struct Bends {
    partials: [Values; 2],
    second: [f64; 3],
}

impl Bends {
    fn of(cell: &Cell) -> Option<Self> {
        let [du, dv] = cell.extent();
        let (pu, pv) = (cell.p.deriv_u(), cell.p.deriv_v());
        let longest = |f: &Bounded3| {
            let (c, err) = coefficients(f);
            c.iter().map(|c| c.length()).fold(0.0, f64::max) + err
        };
        let [puu, puv, pvv] = [pu.deriv_u(), pu.deriv_v(), pv.deriv_v()].map(|f| longest(&f));
        let Some(w) = &cell.w else {
            let partials = [(pu, du), (pv, dv)].map(|(f, d)| {
                let (c, err) = coefficients(&f);
                Values::of(c.into_iter().map(|c| c / d), err / d)
            });
            let second = [puu / (du * du), puv / (du * dv), pvv / (dv * dv)];
            return Some(Self { partials, second });
        };
        let least = cell.least_weight();
        let (wu, wv) = (w.deriv_u(), w.deriv_v());
        let square = w.mul(w).ok()?;
        let partial = |f: &Bounded3, wd: &Bounded, d: f64| -> Option<Values> {
            let of = f.mul_each(w).ok()?.sub(&cell.p.mul_each(wd).ok()?).ok()?;
            let (c, err) = coefficients(&of);
            let over = square.f.coefficients();
            let most = c.iter().map(|c| c.length()).fold(0.0, f64::max);
            let low = square.f.min_coefficient() - square.err;
            if !(low > 0.0) {
                return None;
            }
            // of forms of one degree, the quotient is a mean of the coefficients' own
            let err = (err + most * square.err / low) / low;
            Some(Values::of(
                c.iter().zip(over).map(|(&c, w)| c / (*w * d)),
                err / d,
            ))
        };
        let partials = [partial(&pu, &wu, du)?, partial(&pv, &wv, dv)?];
        let most = |f: &Bounded| f.f.max_abs_coefficient() + f.err;
        let (wuu, wuv, wvv) = (
            most(&wu.deriv_u()),
            most(&wu.deriv_v()),
            most(&wv.deriv_v()),
        );
        let (wu, wv) = (most(&wu), most(&wv));
        let size = longest(&cell.p) / least;
        let [su, sv] = [partials[0].most() * du, partials[1].most() * dv];
        // of `P = w S`
        let second = [
            (puu + 2.0 * wu * su + wuu * size) / (least * du * du),
            (puv + wu * sv + wv * su + wuv * size) / (least * du * dv),
            (pvv + 2.0 * wv * sv + wvv * size) / (least * dv * dv),
        ];
        Some(Self { partials, second })
    }
}

/// What the partials say of a part (module docs, the room).
enum Room {
    /// Two of its points less than the zone apart have tangent planes less than a right angle
    /// apart.
    There,
    /// It may be shown on smaller cells, halved along this parameter.
    Closer(ParamAxis),
    /// The tangent plane is too near a singular one in the middle.
    Not,
}

fn room(bends: &[Option<Bends>], size: [f64; 2], zone: f64) -> Room {
    let all = bends.iter().copied().reduce(|a, b| {
        let (a, b) = (a?, b?);
        let [(u, x), (v, y)] = [
            (a.partials[0], b.partials[0]),
            (a.partials[1], b.partials[1]),
        ];
        let [p, q, r] = a.second;
        let [l, m, n] = b.second;
        Some(Bends {
            partials: [u.with(x), v.with(y)],
            second: [p.max(l), q.max(m), r.max(n)],
        })
    });
    let Some(Some(Bends {
        partials: [u, v],
        second: [uu, uv, vv],
    })) = all
    else {
        return Room::Not;
    };
    // the parameters are measured by how fast the image goes along them
    let (ku, kv) = (u.most(), v.most());
    let (a, b) = (u.middle() / ku, v.middle() / kv);
    let off = (u.radius() / ku).hypot(v.radius() / kv);
    // the lesser singular value of the two columns
    let (aa, bb, cross) = (a.length_squared(), b.length_squared(), a.cross(b).length());
    let greater =
        (0.5 * (aa + bb + ((aa - bb) * (aa - bb) + 4.0 * a.dot(b) * a.dot(b)).sqrt())).sqrt();
    let middle = cross / greater;
    let least = middle - off - 1e-12;
    let (uu, uv, vv) = (uu / (ku * ku), uv / (ku * kv), vv / (kv * kv));
    let bent = (uu * uu + 2.0 * uv * uv + vv * vv).sqrt() * zone * (1.0 + 1e-9);
    if least > 0.0 && bent < least * least {
        return Room::There;
    }
    if !matches!(middle, m if bent < 0.25 * m * m) {
        return Room::Not;
    }
    // the parameter along which a cell's partials change the more
    let [du, dv] = [size[0] * ku, size[1] * kv];
    let along = (uu * du).hypot(uv * du) >= (uv * dv).hypot(vv * dv);
    Room::Closer(if along { ParamAxis::U } else { ParamAxis::V })
}

/// A cell the search has made.
struct Made {
    cell: Cell,
    normals: Option<Cone>,
    bends: Option<Bends>,
}

/// The images of some cells' control points from one point, with the error of each.
struct Cloud {
    points: Vec<Vec3>,
    err: f64,
}

impl Cloud {
    fn of<'a>(cells: impl Iterator<Item = &'a Cell>, from: Point3) -> Self {
        let (mut points, mut err) = (Vec::new(), 0.0_f64);
        for cell in cells {
            let (c, _) = coefficients(&cell.p);
            let w = cell.w.as_ref().map(|w| w.f.coefficients());
            for (i, &p) in c.iter().enumerate() {
                let w = w.and_then(|w| w.get(i)).copied().unwrap_or(1.0);
                points.push(cell.base - from + p / w);
            }
            let (_, e) = cell.placed(Vec3::ZERO, 8, from);
            let far = (cell.base - from).length();
            err = err.max(e + gamma(4) * far);
        }
        Self { points, err }
    }

    /// The directions the points spread along, the least first (computed).
    fn axes(&self) -> Option<[Vec3; 3]> {
        #[allow(clippy::cast_precision_loss)] // points
        let mean = self.points.iter().fold(Vec3::ZERO, |s, &p| s + p) / self.points.len() as f64;
        let mut m = Matrix::try_new(3, 3).ok()?;
        for (i, a) in [Vec3::X, Vec3::Y, Vec3::Z].into_iter().enumerate() {
            for (j, b) in [Vec3::X, Vec3::Y, Vec3::Z].into_iter().enumerate() {
                let sum = self
                    .points
                    .iter()
                    .map(|&p| (p - mean).dot(a) * (p - mean).dot(b))
                    .sum();
                m.set_at(i, j, sum).ok()?;
            }
        }
        let (_, axes) = m.compute_3x3_eigen_vectors().ok()?;
        let [x, y, z] = axes.map(|a| a.normalized().map(|a| a.as_vec()));
        Some([x?, y?, z?])
    }

    /// The least and the greatest along `n`, unit, rounding counted.
    fn along(&self, n: Vec3) -> (f64, f64) {
        let of = self.points.iter().map(|p| p.dot(n));
        let (lo, hi) = of.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            (lo.min(x), hi.max(x))
        });
        let size = self.points.iter().map(|p| p.length()).fold(0.0, f64::max);
        let slack = self.err + gamma(8) * size;
        (lo - slack, hi + slack)
    }

    /// Whether the points lie within half `zone` of a line along `t`: seen from anywhere the
    /// image is narrower than the zone across it.
    fn thin(&self, t: Vec3, zone: f64) -> bool {
        let Some(&first) = self.points.first() else {
            return true;
        };
        let across = |p: Vec3| p - t * p.dot(t);
        let (mut lo, mut hi) = (across(first), across(first));
        for &p in &self.points {
            let p = across(p);
            lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        let middle = lo * 0.5 + hi * 0.5;
        let size = self.points.iter().map(|p| p.length()).fold(0.0, f64::max);
        let far = self
            .points
            .iter()
            .map(|&p| (across(p) - middle).length())
            .fold(0.0, f64::max);
        2.0 * (far + self.err + gamma(16) * size) < zone
    }
}

/// How far a cell's image goes along `n` with each parameter, about: the longest line of its
/// control points.
fn climbs(cell: &Cell, n: Vec3) -> [f64; 2] {
    let (c, _) = coefficients(&cell.p);
    let w = cell.w.as_ref().map(|w| w.f.coefficients());
    let (du, dv) = cell.p.x.f.degrees();
    let at = |i: usize, j: usize| {
        let k = i * (dv + 1) + j;
        let w = w.and_then(|w| w.get(k)).copied().unwrap_or(1.0);
        c.get(k).map_or(0.0, |p| p.dot(n) / w)
    };
    let span = |of: &dyn Fn(usize) -> f64, degree: usize| {
        let (lo, hi) = (0..=degree)
            .map(of)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            });
        hi - lo
    };
    [
        (0..=dv)
            .map(|j| span(&|i| at(i, j), du))
            .fold(0.0, f64::max),
        (0..=du)
            .map(|i| span(&|j| at(i, j), dv))
            .fold(0.0, f64::max),
    ]
}

/// What a cell's slab says.
enum Said {
    Folds([Point2; 2]),
    /// One orientation is shallow in the slab, and both are there or not.
    Shallow {
        both: bool,
    },
    Open,
}

struct Search<'a> {
    surface: &'a NurbsSurface<3>,
    places: Vec<Place>,
    /// The spans along each parameter.
    spans: [usize; 2],
    zone: f64,
    stop: &'a Stop,
    /// The spans that start on a crease, along each parameter.
    creases: [Vec<usize>; 2],
    made: BTreeMap<Key, Option<Rc<Made>>>,
    sides: BTreeMap<Key, TrimSide>,
}

impl Search<'_> {
    /// The cell `key`, made from the one it is half of; `None` where rounding leaves none.
    fn cell(&mut self, key: Key, budget: &mut Budget) -> Result<Option<Rc<Made>>> {
        if let Some(c) = self.made.get(&key) {
            return Ok(c.clone());
        }
        charge(budget, form_work(self.surface))?;
        let ([lu, lv], [iu, iv]) = key;
        let made = if lu == 0 && lv == 0 {
            let [_, nv] = self.spans;
            match self.places.get(iu * nv + iv) {
                Some(&place) => Some(Cell::new(self.surface.local_patch_at(place)?)),
                None => None,
            }
        } else {
            let along_u = (lu > 0).then(|| ([lu - 1, lv], [iu / 2, iv]));
            let along_v = (lv > 0).then(|| ([lu, lv - 1], [iu, iv / 2]));
            let known = |k: &Option<Key>| k.is_some_and(|k| self.made.contains_key(&k));
            let by_u = known(&along_u) || (!known(&along_v) && lu >= lv);
            let (whole, axis, i) = match (along_u, along_v) {
                (Some(u), v) if by_u || v.is_none() => (u, ParamAxis::U, iu),
                (_, Some(v)) => (v, ParamAxis::V, iv),
                (_, None) => return Ok(None),
            };
            self.cell(whole, budget)?.and_then(|c| {
                let [low, high] = c.cell.halves(axis)?;
                Some(if i % 2 == 0 { low } else { high })
            })
        };
        let made = made.map(|cell| {
            let normals = normals(&cell);
            let bends = Bends::of(&cell);
            Rc::new(Made {
                cell,
                normals,
                bends,
            })
        });
        self.made.insert(key, made.clone());
        Ok(made)
    }

    /// The cells of the size of `key` round it, itself first.
    fn round(&self, key: Key) -> Vec<Key> {
        let (level @ [lu, lv], [iu, iv]) = key;
        let [nu, nv] = self.spans;
        let near = |i: usize, n: usize| {
            [Some(i), i.checked_sub(1), Some(i + 1).filter(|&k| k < n)]
                .into_iter()
                .flatten()
        };
        near(iu, nu << lu)
            .flat_map(|u| near(iv, nv << lv).map(move |v| (level, [u, v])))
            .collect()
    }

    /// Whether the surface may have a crease on a knot line in the cells round `key`: at the end of
    /// a span whose partials are not continuous there.
    fn creased(&self, key: Key) -> bool {
        let ([lu, lv], [iu, iv]) = key;
        [(lu, iu, &self.creases[0]), (lv, iv, &self.creases[1])]
            .into_iter()
            .any(|(l, i, creases)| {
                // the lines from the start of the cell before to the end of the one after, less these
                (i..=i + 1).any(|line| line % (1 << l) == 0 && creases.contains(&(line >> l)))
            })
    }

    /// Whether the cell is proved outside the trims, or inside.
    fn side(
        &mut self,
        key: Key,
        cell: &Cell,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
    ) -> TrimSide {
        *self
            .sides
            .entry(key)
            .or_insert_with(|| cell.around(cell.at).map_or(TrimSide::Near, side))
    }

    /// The cells whose images lie in the slab, asked whether they lie over themselves.
    fn asked(
        &self,
        cells: Vec<Cell>,
        n: Vec3,
        pieces: usize,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        budget: &mut Budget,
    ) -> Result<Said> {
        charge(budget, cells.len() * form_work(self.surface))?;
        let given: Option<Vec<Piece>> = cells.into_iter().map(|c| Piece::new(c, n)).collect();
        let Some(given) = given else {
            return Ok(Said::Open);
        };
        let both = [Turn::Along, Turn::Against]
            .iter()
            .all(|&t| given.iter().any(|p| p.may_hold(t)));
        if !both {
            return Ok(Said::Shallow { both });
        }
        let ask = Ask {
            n,
            zone: self.zone,
            stop: self.stop,
            pieces,
        };
        Ok(match overlap(given, &ask, side, budget)? {
            Overlap::Shallow | Overlap::Beside => Said::Shallow { both },
            Overlap::Folds(at) => Said::Folds(at),
            Overlap::Open => Said::Open,
        })
    }

    /// The parts of `cells` in the slab `half` each way from `middle` along `n` (from `from`): cut
    /// by halves where one is partly in it, and what is still so at the end left out.
    fn cut(
        &self,
        cells: &[Rc<Made>],
        n: Vec3,
        from: Point3,
        middle: f64,
        half: f64,
        budget: &mut Budget,
    ) -> Result<Vec<Cell>> {
        let mut open: Vec<(usize, Cell)> = cells.iter().map(|c| (0, c.cell.clone())).collect();
        let mut out = Vec::new();
        while let Some((depth, cell)) = open.pop() {
            charge(budget, form_work(self.surface))?;
            let (lo, hi) = Cloud::of([&cell].into_iter(), from).along(n);
            if lo > middle - half && hi < middle + half {
                out.push(cell);
                continue;
            }
            if hi < middle - half || lo > middle + half || depth == 2 * CUTS {
                continue;
            }
            if open.len() + out.len() > MAX_CUT {
                break;
            }
            let [u, v] = climbs(&cell, n);
            let axis = if u >= v { ParamAxis::U } else { ParamAxis::V };
            open.extend(
                cell.halves(axis)
                    .into_iter()
                    .flatten()
                    .map(|c| (depth + 1, c)),
            );
        }
        Ok(out)
    }

    /// The slab laid about the turn in `key`'s cells and the larger cells round it cut to it
    /// (module docs): the first that folds, or that is open.
    fn about_the_turn(
        &mut self,
        key: Key,
        n: Vec3,
        pieces: usize,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        budget: &mut Budget,
    ) -> Result<Said> {
        let ([lu, lv], [iu, iv]) = key;
        let (a, b) = (lu.min(1), lv.min(1));
        let mut round = Vec::new();
        for k in self.round(([lu - a, lv - b], [iu >> a, iv >> b])) {
            if let Some(c) = self.cell(k, budget)?
                && self.side(k, &c.cell, side) != TrimSide::Outside
            {
                round.push(c);
            }
        }
        let Some(from) = self.cell(key, budget)?.map(|c| c.cell.base) else {
            return Ok(Said::Open);
        };
        let mut n = n;
        let half = 0.5 * self.zone * (1.0 - 1e-3);
        for _ in 0..LAID {
            // the turn is where the cells of both orientations are
            let mut turn = Vec::new();
            for k in self.round(key) {
                if let Some(c) = self.cell(k, budget)?
                    && let Some(p) = Piece::new(c.cell.clone(), n)
                {
                    let mut parts = vec![p];
                    for _ in 0..2 * CUTS {
                        charge(budget, parts.len())?;
                        parts = parts
                            .into_iter()
                            .filter(|p| p.may_hold(Turn::Along) && p.may_hold(Turn::Against))
                            .flat_map(|p| {
                                let [u, v] = p.varies();
                                let axis = if u >= v { ParamAxis::U } else { ParamAxis::V };
                                p.halves(axis).into_iter().flatten()
                            })
                            .take(256)
                            .collect();
                    }
                    turn.extend(parts.into_iter().map(|p| p.cell));
                }
            }
            if turn.is_empty() {
                break;
            }
            let (lo, hi) = Cloud::of(turn.iter(), from).along(n);
            let cells = self.cut(&round, n, from, 0.5 * (lo + hi), half, budget)?;
            let next = Cloud::of(cells.iter(), from).axes().map(|[n, _, _]| n);
            match self.asked(cells, n, pieces, side, budget)? {
                Said::Shallow { .. } => {}
                said => return Ok(said),
            }
            match next {
                Some(m) if m.cross(n).length() > 1e-6 => n = m,
                _ => break,
            }
        }
        Ok(Said::Shallow { both: true })
    }

    fn run(
        &mut self,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        budget: &mut Budget,
    ) -> Result<CurvedFold> {
        let [nu, nv] = self.spans;
        // the largest cells first: a wide fold is found in few
        let mut open: VecDeque<(Key, usize)> = (0..nu)
            .flat_map(|u| (0..nv).map(move |v| (([0, 0], [u, v]), 0)))
            .collect();
        let limit = open.len() + MAX_CELLS;
        let (mut judged, mut unsettled) = (0, false);
        while let Some((key, again)) = open.pop_front() {
            self.stop.check().map_err(NurbsSurfaceError::Stopped)?;
            judged += 1;
            if judged > limit {
                return Ok(CurvedFold::Undecided);
            }
            let mut round = Vec::new();
            let mut lost = false;
            for k in self.round(key) {
                match self.cell(k, budget)? {
                    Some(c) => round.push((k, c)),
                    None => lost = true,
                }
            }
            if lost {
                unsettled = true;
                continue;
            }
            let cones = |round: &[(Key, Rc<Made>)]| -> Vec<Option<Cone>> {
                round.iter().map(|c| c.1.normals).collect()
            };
            if narrow(&cones(&round)) {
                continue;
            }
            charge(budget, round.len())?;
            let bends: Vec<Option<Bends>> = round.iter().map(|c| c.1.bends).collect();
            let own = &round.first().map(|c| c.1.cell.extent());
            let closer = match own {
                Some(size) if !self.creased(key) => match room(&bends, *size, self.zone) {
                    Room::There => {
                        continue;
                    }
                    Room::Closer(axis) => Some(axis),
                    Room::Not => None,
                },
                _ => None,
            };
            let before = round.len();
            let mut here = true;
            round.retain(|(k, c)| {
                let out = here && self.side(*k, &c.cell, side) == TrimSide::Outside;
                // the cell itself is the first: with it out, nothing of it is asked
                here &= !(out && *k == key);
                !out
            });
            if !here || (round.len() < before && narrow(&cones(&round))) {
                continue;
            }
            let Some(from) = round.first().map(|c| c.1.cell.base) else {
                continue;
            };
            let cloud = Cloud::of(round.iter().map(|c| &c.1.cell), from);
            let Some([n, _, t]) = cloud.axes() else {
                unsettled = true;
                continue;
            };
            if cloud.thin(t, self.zone) {
                continue;
            }
            let (lo, hi) = cloud.along(n);
            if (hi - lo) * (1.0 + gamma(8)) < self.zone {
                let cells = round.iter().map(|c| c.1.cell.clone()).collect();
                let long = round.first().map_or([0.0; 2], |c| c.1.cell.lengths());
                let axis = if long[0] >= long[1] {
                    ParamAxis::U
                } else {
                    ParamAxis::V
                };
                let last = again == ASKED_AGAIN || long[0].max(long[1]) < LONGER * self.zone;
                let pieces = SLAB_PIECES[usize::from(last)];
                let said = match self.asked(cells, n, pieces, side, budget)? {
                    Said::Shallow { both: true } => {
                        self.about_the_turn(key, n, pieces, side, budget)?
                    }
                    said => said,
                };
                match said {
                    Said::Folds(at) => return Ok(CurvedFold::Folds(at)),
                    Said::Shallow { .. } => {}
                    Said::Open if last => {
                        unsettled = true;
                    }
                    Said::Open => open.extend(halved(key, axis).map(|k| (k, again + 1))),
                }
                continue;
            }
            let climb = round.iter().map(|c| climbs(&c.1.cell, n));
            let [u, v] = climb.fold([0.0_f64; 2], |a, b| [a[0].max(b[0]), a[1].max(b[1])]);
            let axis = closer.unwrap_or(if u >= v { ParamAxis::U } else { ParamAxis::V });
            let [lu, lv] = key.0;
            if lu + lv > 2 * DEEPEST {
                unsettled = true;
                continue;
            }
            open.extend(halved(key, axis).map(|k| (k, again)));
        }
        Ok(if unsettled {
            CurvedFold::Undecided
        } else {
            CurvedFold::NotFound
        })
    }
}

/// The most halvings along the two parameters together, half of them.
const DEEPEST: u32 = 40;

impl NurbsSurface<3> {
    /// Whether the net's own steps show every normal in one narrow cone.
    fn steps_narrow(&self) -> bool {
        if self.weights().is_some() {
            return false;
        }
        let net = self.points();
        let points: Vec<Vec3> = net
            .points()
            .iter()
            .map(|p| Vec3::new(p[0], p[1], p[2]))
            .collect();
        let size = points.iter().map(|p| p.length()).fold(0.0, f64::max);
        let [u, v] = steps(&points, net.ncols());
        let some = |v: &Vec3| v.length() > 0.0;
        let err = f64::EPSILON * size;
        let c = cone(u.filter(some), err).zip(cone(v.filter(some), err));
        narrow(&[c.and_then(|(u, v)| crossed(u, v))])
    }

    /// Whether the surface folds over itself inside a trim, two sheets of it within `zone` over a
    /// disc wider than it (module docs). `side` answers where a box of the domain lies against the
    /// trim; for the whole surface, `Inside` for each. `budget` is charged as the search goes,
    /// before what it is charged for.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Exhausted`] once `budget` runs out; [`NurbsSurfaceError::Stopped`]
    /// once `stop` is set.
    pub fn curved_fold(
        &self,
        zone: f64,
        side: &mut dyn FnMut(Extent2d) -> TrimSide,
        stop: &Stop,
        budget: &mut Budget,
    ) -> Result<CurvedFold> {
        let clamped = [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .all(|a| self.knot_vector(a).is_clamped());
        let weighted = self
            .weights()
            .is_none_or(|w| w.points().iter().all(|&w| w > 0.0));
        if !clamped || !weighted {
            return Ok(CurvedFold::NotAsked);
        }
        charge(budget, self.points().points().len())?;
        if self.steps_narrow() {
            return Ok(CurvedFold::NotFound);
        }
        let places: Vec<Place> = self.places().collect();
        let creases = [ParamAxis::U, ParamAxis::V].map(|axis| {
            let (p, knots) = (self.degree(axis), self.knots(axis));
            let starts: std::collections::BTreeSet<(usize, usize)> = places
                .iter()
                .map(|&[u, v]| {
                    if axis == ParamAxis::U {
                        (u.0, u.1.0)
                    } else {
                        (v.0, v.1.0)
                    }
                })
                .collect();
            let crease = |&(i, at): &(usize, usize)| {
                let same = at
                    .checked_sub(p)
                    .and_then(|k| k.checked_add(1))
                    .and_then(|k| knots.get(k));
                i > 0 && same == knots.get(at)
            };
            starts.iter().filter(|s| crease(s)).map(|s| s.0).collect()
        });
        let Some(&[(u, _), (v, _)]) = places.last() else {
            return Ok(CurvedFold::NotAsked);
        };
        let mut search = Search {
            surface: self,
            places,
            spans: [u + 1, v + 1],
            zone,
            stop,
            creases,
            made: BTreeMap::new(),
            sides: BTreeMap::new(),
        };
        let mut own = Budget::new(MOST_WORK.min(budget.remaining()));
        let got = search.run(side, &mut own);
        let spent = budget.charge(own.used());
        match got {
            // its own limit, unless the caller's is spent too
            Err(NurbsSurfaceError::Exhausted(_)) => match spent {
                Ok(()) if budget.remaining() > 0 => Ok(CurvedFold::Undecided),
                Ok(()) => got,
                Err(e) => Err(NurbsSurfaceError::Exhausted(e)),
            },
            got => got,
        }
    }
}

#[cfg(test)]
mod tests {
    use scx_nurbs::KnotVector;

    use super::*;
    use crate::Net;

    const ZONE: f64 = 1e-5;

    fn asked(s: &NurbsSurface<3>) -> CurvedFold {
        let mut budget = Budget::unlimited();
        s.curved_fold(ZONE, &mut |_| TrimSide::Inside, &Stop::new(), &mut budget)
            .unwrap()
    }

    /// A net on the unit square, one bicubic span, from its control points.
    fn bicubic(at: impl Fn(f64, f64, f64) -> [f64; 3]) -> NurbsSurface<3> {
        let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let points = (0..4)
            .flat_map(|i| (0..4).map(move |j| (i, j)))
            .map(|(i, j)| {
                at(
                    f64::from(i),
                    f64::from(j),
                    if (i, j) == (1, 1) { 1.0 } else { 0.0 },
                )
            })
            .collect();
        NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap()
    }

    /// `(2u - s B, 3v + B/2, 1 + h B)`, `B = B1(u) B1(v)`: it turns back over itself past
    /// `s = 1.5` and the sheet under it stands `h` times as far below as `B` says.
    fn lean(s: f64, h: f64) -> NurbsSurface<3> {
        bicubic(|i, j, b| [2.0 * i / 3.0 - s * b, j + 0.5 * b, 1.0 + h * b])
    }

    /// The same over the arch `z = 3 c v (1 - v)`, moved along the arch where it turns.
    fn bent(s: f64, c: f64) -> NurbsSurface<3> {
        bicubic(|i, j, b| {
            let z = if j == 1.0 || j == 2.0 { c } else { 0.0 };
            [2.0 * i / 3.0 - s * b, j + 0.5 * b, z + c / 6.0 * b]
        })
    }

    fn placed(s: &NurbsSurface<3>, place: impl Fn([f64; 3]) -> [f64; 3]) -> NurbsSurface<3> {
        let net = s.points();
        let points = net.points().iter().map(|p| place(*p)).collect();
        let net = Net::new(net.nrows(), net.ncols(), points).unwrap();
        NurbsSurface::new(
            s.knot_vector(ParamAxis::U).clone(),
            s.knot_vector(ParamAxis::V).clone(),
            net,
            None,
        )
        .unwrap()
    }

    /// A turn about a skew axis and a shift.
    fn turned(p: [f64; 3], by: f64) -> [f64; 3] {
        let (x, y, z) = (p[0], 0.6 * p[1] - 0.8 * p[2], 0.8 * p[1] + 0.6 * p[2]);
        [0.28 * x - 0.96 * y + by, 0.96 * x + 0.28 * y - 3.7, z + 0.3]
    }

    /// The row's table: how far beside its turn each sheet stays within the zone of itself, by the
    /// closed form at `v = 1/3`, is 4 to 13,000 zones for the folds and under half a zone for the
    /// others. Close to the limit the search may end undecided, never clear.
    #[test]
    fn a_curved_sheet_folds_where_it_lies_over_itself_within_the_zone() {
        let folds = |got| matches!(got, CurvedFold::Folds(_));
        for (name, sheet) in [
            ("lean 1e-4 1.6", lean(1.6, 1e-4)),
            ("lean 1e-4 2", lean(2.0, 1e-4)),
            ("lean 1e-4 3", lean(3.0, 1e-4)),
            ("lean 1e-3 1.6", lean(1.6, 1e-3)),
            ("lean 1e-3 2", lean(2.0, 1e-3)),
            ("lean 1e-3 3", lean(3.0, 1e-3)),
            ("lean 5e-3 3", lean(3.0, 5e-3)),
            ("bent 0.1 1.6", bent(1.6, 0.1)),
        ] {
            assert!(folds(asked(&sheet)), "{name}");
            let far = placed(&sheet, |p| turned(p, 2010.1));
            assert!(folds(asked(&far)), "{name}, turned and far");
        }
        for (name, sheet) in [
            ("lean 0.02 1.6", lean(1.6, 0.02)),
            ("lean 1.1 2", lean(2.0, 1.1)),
            ("lean 1.1 3", lean(3.0, 1.1)),
            ("lean 1e-3 1.4", lean(1.4, 1e-3)),
        ] {
            assert_eq!(asked(&sheet), CurvedFold::NotFound, "{name}");
        }
        // two folds not found yet, and sound sheets near the limit
        for (name, sheet, fold) in [
            ("bent 0.5 1.6", bent(1.6, 0.5), true),
            ("bent 0.5 2", bent(2.0, 0.5), true),
            ("lean 5e-3 1.6", lean(1.6, 5e-3), false),
            ("lean 5e-3 2", lean(2.0, 5e-3), false),
            ("lean 0.02 3", lean(3.0, 0.02), false),
        ] {
            let got = asked(&sheet);
            let wrong = if fold {
                got == CurvedFold::NotFound
            } else {
                folds(got)
            };
            assert!(!wrong, "{name}: {got:?}");
        }
    }

    /// A fold cut away by the trims does not count, and a budget that runs out is an error and no
    /// answer.
    #[test]
    fn the_trims_and_the_budget_hold() {
        let sheet = lean(2.0, 1e-3);
        let mut side = |b: Extent2d| {
            if b.x_min() >= 0.2 {
                TrimSide::Inside
            } else if b.x_max() <= 0.2 {
                TrimSide::Outside
            } else {
                TrimSide::Near
            }
        };
        let mut most = Budget::unlimited();
        let got = sheet.curved_fold(ZONE, &mut side, &Stop::new(), &mut most);
        assert_eq!(got.unwrap(), CurvedFold::NotFound);
        let mut few = Budget::new(1_000);
        let got = sheet.curved_fold(ZONE, &mut |_| TrimSide::Inside, &Stop::new(), &mut few);
        assert!(
            matches!(got, Err(NurbsSurfaceError::Exhausted(_))),
            "{got:?}"
        );
    }
}
