// Written for solidcorex. Apache-2.0.
//! [`Curve::heights_over`]: the heights of a curve along an axis, enclosed.
//!
//! [`AxialRange`](crate::AxialRange) reads how far curves reach as points they pass through, to
//! within a tolerance and rounding: a size to show. This is for a caller that decides on it: the
//! lowest and the highest height are each enclosed ([`HeightReach`]), the rounding of the curve
//! and of the projection included. A curve and its pieces reach the same heights, but the hulls
//! they are read by do not, so a decision is taken on the enclosures: where one straddles it,
//! read again with a finer tolerance.
//!
//! - **A line, a circle and an ellipse** reach their extremes at their ends and at the
//!   stationary angles in range (`angles`), each point enclosed in [`Ivl`]. An angle off by its
//!   own rounding moves the height by the square of that, as in [`Curve::enclose_tight_over`].
//! - **Every other kind** is cut at its breaks into pieces that each lie in the hull of
//!   enclosed control points (`proximity::piece_points`), whose heights therefore hold the
//!   piece's: the outer bounds. The ends of the pieces are points of the curve: the inner
//!   bounds. A piece that may reach further than the tolerance past the heights met is halved.

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::curve::Curve;
use crate::error::CurveError;
use crate::extent::angles;
use crate::property::enclosure_units;
use crate::proximity::{charged_breaks, piece_points};

/// The most halvings over one curve, as [`AxialRange`](crate::AxialRange)'s `MAX_PIECES`. Past
/// them the hulls as they are make the answer: wider, and still an enclosure.
const MAX_HALVINGS: usize = 1 << 14;

/// How far a curve, or several, reach along an axis: their lowest and their highest height, each
/// enclosed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeightReach {
    /// Holds the lowest height.
    pub least: Ivl,
    /// Holds the highest height.
    pub most: Ivl,
}

impl HeightReach {
    /// The reach of both.
    #[must_use]
    pub fn hull(self, o: Self) -> Self {
        let (a, b, c, d) = (self.least, o.least, self.most, o.most);
        Self {
            least: Ivl::new(a.lo.min(b.lo), a.hi.min(b.hi)),
            most: Ivl::new(c.lo.max(d.lo), c.hi.max(d.hi)),
        }
    }

    /// What two readings of the same curves both allow.
    #[must_use]
    pub fn also(self, o: Self) -> Self {
        let both = |a: Ivl, b: Ivl| Ivl::new(a.lo.max(b.lo), a.hi.min(b.hi));
        Self {
            least: both(self.least, o.least),
            most: both(self.most, o.most),
        }
    }

    /// The highest height less the lowest, enclosed.
    #[must_use]
    pub fn span(self) -> Ivl {
        self.most - self.least
    }

    /// The height half way between the lowest and the highest, enclosed.
    #[must_use]
    pub fn middle(self) -> Ivl {
        (self.least + self.most) * Ivl::from(0.5)
    }
}

/// The height along `axis` from `from`.
struct Heights {
    from: Point3,
    axis: UnitVec3,
}

impl Heights {
    fn of(&self, p: Point3<Ivl>) -> Ivl {
        let (o, k) = (self.from, self.axis.as_vec());
        Vec3::new(Ivl::from(k.x), Ivl::from(k.y), Ivl::from(k.z)).dot(Vec3::new(
            p.x - Ivl::from(o.x),
            p.y - Ivl::from(o.y),
            p.z - Ivl::from(o.z),
        ))
    }
}

/// A piece of a curve: its parameters, the heights that hold it and those of its two ends.
struct Piece {
    over: [f64; 2],
    held: Ivl,
    ends: [Ivl; 2],
}

impl Piece {
    /// `None` where the piece has no finite hull (a weight not above zero).
    fn new(curve: &Curve, h: &Heights, x: f64, y: f64) -> Option<Self> {
        let (points, rounding) = piece_points(curve, x, y)?;
        let r = Ivl::new(-rounding, rounding);
        let at = |p: &Point3| {
            h.of(Point3::new(
                Ivl::from(p.x) + r,
                Ivl::from(p.y) + r,
                Ivl::from(p.z) + r,
            ))
        };
        let ends = [at(points.first()?), at(points.last()?)];
        let held = points.iter().fold(ends[0], |a, p| a.hull(at(p)));
        held.is_finite().then_some(Self {
            over: [x, y],
            held,
            ends,
        })
    }

    /// Whether halving cannot narrow it: what is left is the rounding of its ends.
    fn is_read(&self) -> bool {
        let wide = |i: Ivl| i.hi - i.lo;
        wide(self.held) <= 2.0 * wide(self.ends[0]).max(wide(self.ends[1]))
    }
}

/// The heights a curve is proved to reach: at or below `lo`, and at or above `hi`.
struct Met {
    lo: f64,
    hi: f64,
}

impl Met {
    fn meet(&mut self, p: &Piece) {
        for e in p.ends {
            self.lo = self.lo.min(e.hi);
            self.hi = self.hi.max(e.lo);
        }
    }

    /// Whether `p` may reach further than `tol` past the heights met.
    fn is_past(&self, p: &Piece, tol: f64) -> bool {
        p.held.lo < self.lo - tol || p.held.hi > self.hi + tol
    }
}

impl Curve {
    /// The lowest and the highest height `(p - from) . axis` of the points `p` of the curve over
    /// `over`, each enclosed to within `tol` and rounding. Where the halvings run out first the
    /// enclosures are wider and still hold them.
    ///
    /// The rounding grows with the distance of `from` from the curve, so take a `from` near it.
    ///
    /// `None` for a `tol` not finite and above zero, a range or a height that is not finite, or
    /// a weight not above zero.
    ///
    /// Every piece read is charged what an enclosure costs at the curve's degree, and every knot
    /// in range one unit before the knots are listed; each piece polls the stop, and so does the
    /// start of the list. A closed form charges nothing.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] and [`CurveError::Stopped`].
    pub fn heights_over(
        &self,
        over: Extent1d,
        from: Point3,
        axis: UnitVec3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<HeightReach>, CurveError> {
        let (lo, hi) = (over.min(), over.max());
        if !(tol.is_finite() && tol > 0.0 && lo.is_finite() && hi.is_finite()) {
            return Ok(None);
        }
        let h = Heights { from, axis };
        let along = |a: f64, x: UnitVec3, b: f64, y: UnitVec3| {
            let k = axis.as_vec();
            angles(a * x.as_vec().dot(k), b * y.as_vec().dot(k), lo, hi)
        };
        let stationary = match self {
            Self::Line(_) => Vec::new(),
            Self::Circle(c) => {
                let (f, r) = (c.frame(), c.radius().mm());
                along(r, f.x(), r * c.sense().sign(), f.y())
            }
            Self::Ellipse(e) => {
                let f = e.frame();
                let b = e.semi_y().mm() * e.sense().sign();
                along(e.semi_x().mm(), f.x(), b, f.y())
            }
            _ => return self.piece_heights(lo, hi, &h, tol, budget, stop),
        };
        let at = |t: f64| h.of(self.point_over(Ivl::from(t)));
        let one = |t: f64| {
            let h = at(t);
            HeightReach { least: h, most: h }
        };
        let held = stationary
            .into_iter()
            .fold(one(lo).hull(one(hi)), |a, t| a.hull(one(t)));
        Ok((held.least.is_finite() && held.most.is_finite()).then_some(held))
    }

    /// [`Curve::heights_over`] of a curve read by the hulls of its pieces.
    fn piece_heights(
        &self,
        lo: f64,
        hi: f64,
        h: &Heights,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<HeightReach>, CurveError> {
        let Some(cuts) = charged_breaks(self, lo, hi, budget, stop)? else {
            return Ok(None);
        };
        let units = enclosure_units(self);
        let mut read = |x: f64, y: f64| -> Result<Option<Piece>, CurveError> {
            budget.charge(units)?;
            stop.check()?;
            Ok(Piece::new(self, h, x, y))
        };
        // Every piece is read before any is halved, so that one inside the heights of the whole
        // curve never is.
        let mut met = Met {
            lo: f64::INFINITY,
            hi: f64::NEG_INFINITY,
        };
        let mut todo = Vec::with_capacity(cuts.len());
        let nexts = cuts.iter().skip(1).chain((cuts.len() == 1).then_some(&lo));
        for (&x, &y) in cuts.iter().zip(nexts) {
            let Some(p) = read(x, y)? else {
                return Ok(None);
            };
            met.meet(&p);
            todo.push(p);
        }
        let mut held: Option<Ivl> = None;
        let mut halved = 0usize;
        while let Some(p) = todo.pop() {
            let [x, y] = p.over;
            let m = 0.5 * x + 0.5 * y;
            if met.is_past(&p, tol) && !p.is_read() && x < m && m < y && halved < MAX_HALVINGS {
                halved += 1;
                let (Some(a), Some(b)) = (read(x, m)?, read(m, y)?) else {
                    return Ok(None);
                };
                met.meet(&a);
                met.meet(&b);
                todo.push(a);
                todo.push(b);
                continue;
            }
            held = Some(held.map_or(p.held, |a| a.hull(p.held)));
        }
        Ok(held.map(|h| HeightReach {
            least: Ivl::new(h.lo, met.lo),
            most: Ivl::new(met.hi, h.hi),
        }))
    }
}

#[cfg(test)]
#[path = "heights_tests.rs"]
mod tests;
