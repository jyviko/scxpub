// Written for solidcorex. Apache-2.0.
//! The supporting planes two circles share, in closed form (module docs of [`super`]): the
//! frame on the planes' common line, how that line meets the discs, and the contact each plane
//! makes with each circle.

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::ring::Ring;
use scx_num::taylor_model::TmN;
use scx_num::trig::{Ranged, Trig};
use scx_num::vector3d::{Point3, Vec3};

use super::error::{CircleHullRefusal, CircleHullShape};
use crate::error::{MakeError, Refusal, Unsupported};

/// A quantity of the sweep, enclosed over a piece of it: as a jet at a point, or as a Taylor
/// model over a span. The contact formula is written once over either.
pub(super) trait Enclosed: Ring {
    fn constant(x: Ivl) -> Self;
    fn root(self) -> Self;
}

impl Enclosed for Jet2 {
    fn constant(x: Ivl) -> Self {
        Self::lift_ivl(x)
    }
    fn root(self) -> Self {
        Trig::sqrt(self)
    }
}

impl<const N: usize> Enclosed for TmN<N> {
    fn constant(x: Ivl) -> Self {
        Self::constant(x)
    }
    fn root(self) -> Self {
        self.sqrt_tm()
    }
}

fn ivl(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

fn times(v: Vec3<Ivl>, k: Ivl) -> Vec3<Ivl> {
    v.map(|x| x * k)
}

fn mid(v: Vec3<Ivl>) -> Vec3 {
    v.map(Ivl::mid)
}

/// The length of `v`, enclosed.
fn length(v: Vec3<Ivl>) -> Ivl {
    (v.x.sqr() + v.y.sqr() + v.z.sqr()).sqrt()
}

/// How far a unit direction's middle may be from it.
fn spread(v: Vec3<Ivl>) -> f64 {
    length(v.map(|x| x - Ivl::from(x.mid()))).hi
}

/// One circle on the frame of the planes' common line: its centre at `a` along the line and
/// `b` off it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Disc {
    /// Which input circle.
    pub(super) source: usize,
    pub(super) centre: Point3,
    pub(super) r: f64,
    a: Ivl,
    b: Ivl,
    /// `r^2 - b^2`, and its root: the half chord.
    k: Ivl,
    root: Ivl,
    /// The direction in the circle's plane square to the line.
    pub(super) f: Vec3,
    /// How far a point of the circle as written from `f` and the line's direction may be from
    /// the circle (mm).
    pub(super) skew: f64,
}

impl Disc {
    fn end(&self, side: f64) -> Ivl {
        self.a + self.root * Ivl::from(side)
    }

    /// The point where the circle crosses the line, on its `side` (-1 or 1).
    fn crossing(&self, e: Vec3, side: f64) -> Point3 {
        self.centre + e * (side * self.root.mid()) - self.f * self.b.mid()
    }
}

/// Which end of the sweep a circle's own tip is at.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Tip {
    /// At its start: the circle holds the hull's lowest point along the line.
    Start,
    /// At its end.
    End,
}

/// Two circles whose hull has four walls: the line common to the planes cuts both discs, and
/// neither chord holds the other.
#[derive(Debug)]
pub(super) struct Crossed {
    /// The line's direction.
    pub(super) e: Vec3,
    /// The circle that holds the hull's lowest point along the line, and the one that holds its
    /// highest. `e`, the first's `f` and the second's are right-handed.
    pub(super) discs: [Disc; 2],
    /// Half the hull's length along the line. The discs' `a` are from its middle.
    m: Ivl,
}

fn refused<T>(why: CircleHullRefusal) -> Result<T, MakeError> {
    Err(MakeError::Refused(Refusal::CircleHull(why)))
}

fn shape<T>(what: CircleHullShape) -> Result<T, MakeError> {
    Err(MakeError::Unsupported(Unsupported::CircleHull(what)))
}

/// Where the two circles stand, or why their hull is not made.
pub(super) fn crossed(circles: [(&Frame, f64); 2], zone: f64) -> Result<Crossed, MakeError> {
    let centres = circles.map(|(f, _)| f.origin());
    for (circle, (c, (_, radius))) in centres.iter().zip(circles).enumerate() {
        if !c.is_finite() {
            return refused(CircleHullRefusal::NotFinite { circle });
        }
        if radius.is_nan() || radius <= zone {
            return refused(CircleHullRefusal::Radius {
                circle,
                radius,
                floor: zone,
                at: *c,
            });
        }
    }
    let [(fa, ra), (fb, rb)] = circles;
    let [ca, cb] = centres;
    let (na, nb) = (ivl(*fa.z()), ivl(*fb.z()));
    let across = na.cross(nb);
    let sine = length(across);
    let step = Vec3::new(
        Ivl::from(cb.x) - Ivl::from(ca.x),
        Ivl::from(cb.y) - Ivl::from(ca.y),
        Ivl::from(cb.z) - Ivl::from(ca.z),
    );
    // The planes part by less than the resolution over the circles' own reach: parallel, as
    // `loft_hull` reads them.
    if sine.mid() * ra.max(rb) <= zone || !sine.is_positive() {
        let rise = na.dot(step).mid().abs();
        return if rise <= zone {
            refused(CircleHullRefusal::Coplanar { at: centres })
        } else {
            shape(CircleHullShape::Parallel { rise, at: centres })
        };
    }
    let one = Ivl::from(1.0);
    let e = times(across, one / sine);
    // `e x n` lies in the plane of `n`, square to the line.
    let (ea, eb) = (e.cross(na), e.cross(nb));
    let disc = |source: usize, centre: Point3, r: f64, f: Vec3<Ivl>, a: Ivl, b: Ivl| {
        let k = Ivl::from(r).sqr() - b.sqr();
        Disc {
            source,
            centre,
            r,
            a,
            b,
            k,
            root: k.sqrt(),
            f: mid(f),
            skew: r * (spread(e) + spread(f)),
        }
    };
    // The line's foot from each centre: along `f` to the other's plane.
    let zero = Ivl::from(0.0);
    let off_a = zero - nb.dot(step) / nb.dot(ea);
    let off_b = na.dot(step) / na.dot(eb);
    let a = disc(0, ca, ra, ea, zero, off_a);
    let b = disc(1, cb, rb, eb, e.dot(step), off_b);
    let e_mid = mid(e);
    let mut cuts = [false; 2];
    for (cut, d) in cuts.iter_mut().zip([a, b]) {
        let off = Ivl::new(d.b.mig(), d.b.mag());
        let inside = Ivl::from(d.r) - off;
        if inside.lo > zone {
            *cut = true;
        } else if inside.hi >= -zone || !off.is_finite() {
            return shape(CircleHullShape::Touching {
                circle: d.source,
                at: d.centre - d.f * d.b.mid(),
            });
        }
    }
    let flat = |circle: usize, at: Point3| CircleHullShape::OneFlat { circle, at };
    match cuts {
        // where the line misses a disc, that disc is all on one side of the other's plane, so
        // the other disc is a flat face
        [false, false] => return shape(CircleHullShape::BothFlat { at: centres }),
        [true, false] => return shape(flat(0, ca)),
        [false, true] => return shape(flat(1, cb)),
        [true, true] => {}
    }
    // Which chord reaches further, at each end.
    let further = |side: f64| -> Result<bool, MakeError> {
        let gap = (b.end(side) - a.end(side)) * Ivl::from(side);
        if gap.mig() <= zone {
            return shape(CircleHullShape::SharedEnd {
                at: a.crossing(e_mid, side),
            });
        }
        Ok(gap.is_positive())
    };
    let (mut first, mut second) = match (further(-1.0)?, further(1.0)?) {
        (false, true) => (a, b),
        (true, false) => (b, a),
        (outer_b, _) => {
            let inner = if outer_b { a } else { b };
            return shape(CircleHullShape::Nested {
                inner: inner.source,
                at: [-1.0, 1.0].map(|s| inner.crossing(e_mid, s)),
            });
        }
    };
    let (low, high) = (first.end(-1.0), second.end(1.0));
    let half = Ivl::from(0.5);
    let middle = (low + high) * half;
    first.a = first.a - middle;
    second.a = second.a - middle;
    if e_mid.cross(first.f).dot(second.f) < 0.0 {
        second.f = -second.f;
        second.b = zero - second.b;
    }
    Ok(Crossed {
        e: e_mid,
        discs: [first, second],
        m: (high - low) * half,
    })
}

impl Crossed {
    /// The hull's lowest and highest points along the line: the first circle's own tip and the
    /// second's.
    pub(super) fn tips(&self) -> [Point3; 2] {
        let [first, second] = &self.discs;
        [first.crossing(self.e, -1.0), second.crossing(self.e, 1.0)]
    }

    /// The arc of a circle on the side `side` (-1 or 1) of the line that the sweep runs over.
    pub(super) fn arc(&self, disc: usize, side: f64) -> Arc {
        let [first, second] = self.discs;
        let (d, tip) = if disc == 0 {
            (first, Tip::Start)
        } else {
            (second, Tip::End)
        };
        // Mirrored to the side, the arc is always on the positive side.
        let b = d.b * Ivl::from(side);
        let (r, k, bm) = (d.r, d.k.mid(), b.mid());
        // The angle past the positive side's own direction of a contact `(c, s)`; the arc
        // holds the angle 0 and turns by less than a half turn either way from it.
        let angle = |c: f64, s: f64| fmath::atan2(-c, s);
        let own = match tip {
            Tip::Start => angle(-d.root.mid(), -bm),
            Tip::End => angle(d.root.mid(), -bm),
        };
        let w = match tip {
            Tip::Start => 1.0 / self.m.mid(),
            Tip::End => -1.0 / self.m.mid(),
        };
        let p = 1.0 - d.a.mid() * w;
        let g = scx_num::vector3d::sqrt(
            (1.0 - d.end(1.0).mid() * w).max(0.0) * (1.0 - d.end(-1.0).mid() * w).max(0.0),
        );
        let touch = angle(w * k, r * g - bm * p);
        let (from, to) = match tip {
            Tip::Start => (own, touch),
            Tip::End => (touch, own),
        };
        let (sn, cs) = fmath::sin_cos(f64::midpoint(from, to));
        let f = d.f * side;
        Arc {
            a: d.a,
            b,
            r: Ivl::from(r),
            k: d.k,
            root: d.root,
            m: self.m,
            tip,
            base: [-sn, cs],
            x: self.e * -sn + f * cs,
            y: self.e * -cs - f * sn,
            reach: fmath::tan((to - from) / 4.0),
            skew: d.skew,
            centre: d.centre,
            radius: r,
        }
    }
}

/// The part of a circle on one side of the common line that the sweep runs over once, written
/// on the tangent `q` of half the angle from the arc's middle: `q` runs from `-reach` to
/// `reach`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Arc {
    a: Ivl,
    b: Ivl,
    r: Ivl,
    k: Ivl,
    root: Ivl,
    m: Ivl,
    pub(super) tip: Tip,
    /// The middle's direction on the line's frame.
    base: [f64; 2],
    /// The middle's direction, and the direction the angle grows in there.
    pub(super) x: Vec3,
    pub(super) y: Vec3,
    pub(super) reach: f64,
    pub(super) skew: f64,
    pub(super) centre: Point3,
    pub(super) radius: f64,
}

impl Arc {
    /// The point at `q`.
    pub(super) fn point(&self, q: f64) -> Point3 {
        let w = 1.0 + q * q;
        self.centre + (self.x * (1.0 - q * q) + self.y * (2.0 * q)) * (self.radius / w)
    }

    /// The contact `q` at the sweep's `z` in `[0, 1]`.
    ///
    /// With `s = 2 z / (1 + z^2)` and `c = (1 - z^2) / (1 + z^2)` the supporting plane's slope
    /// along the line is `w = (s^2 - c^2) / m`. The circle's support is 1 at the heights
    /// `y = (r g - b p) / k`, `p = 1 - a w`, `g^2 = p^2 - k w^2 = (1 - (a + h) w)(1 - (a - h) w)`
    /// with `h` the half chord. The factor that vanishes at the circle's own tip is `2 s^2`
    /// or `2 c^2` there, so `g` is taken as `s` (or `c`) times the root of the other: smooth,
    /// with nothing cancelled.
    pub(super) fn contact<T: Enclosed>(&self, z: T) -> T {
        let c = T::constant;
        let one = T::lift(1.0);
        let two = T::lift(2.0);
        let zz = z * z;
        let d = one + zz;
        let (s, co) = (two * z / d, (one - zz) / d);
        let w = (s * s - co * co) * c(Ivl::from(1.0) / self.m);
        let p = one - c(self.a) * w;
        let g = match self.tip {
            Tip::Start => s * (two * (one - c(self.a + self.root) * w)).root(),
            Tip::End => co * (two * (one - c(self.a - self.root) * w)).root(),
        };
        let (r, b) = (c(self.r), c(self.b));
        let (along, off) = (c(self.k) * w, r * g - b * p);
        let [bc, bs] = self.base.map(T::lift);
        (off * bc - along * bs) / (r * p - b * g + along * bc + off * bs)
    }
}
