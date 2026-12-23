// Written for solidcorex. Apache-2.0.
//! What of an edge's whole curve lies somewhere, by enclosures of its pieces, halved where they
//! are not yet told apart: never by points along it, which miss a crossing between two of them
//! (row `PF6516`). [`crate::round_into_wall`] gives a wall's material back whole only where no
//! picked edge stands in it, so "none does" is read here.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_curve::circle_gap::distance_range;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Segment, loop_winding};

use crate::insert::InsertError;

/// The most pieces one search reads before it takes what is left as reaching in. A search
/// halves only the pieces across a boundary, some twenty times each; an edge running along a
/// boundary its whole length would be halved down to the tolerance everywhere.
pub(crate) const PIECES: u32 = 4096;

/// An edge's curve in the coordinates of a frame.
#[derive(Debug, Clone)]
pub(crate) struct Framed {
    curve: Curve,
    over: [f64; 2],
}

/// The box of a piece of a [`Framed`] edge, and its middle point.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Piece {
    /// The spans along the frame's axes.
    pub(crate) spans: [[f64; 2]; 3],
    /// The point at the middle parameter.
    pub(crate) mid: Point3,
}

/// What [`Framed::least`] is told of a piece.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Found {
    /// No point of it counts.
    Clear,
    /// Some may: none below this value. Halved.
    Above(f64),
    /// A point counts, at this value; none of the piece lies below it by more than the
    /// tolerance.
    At(f64),
}

/// A piece [`Framed::least`] has not cleared; the greatest is the next to read: of the lowest
/// value, of equal ones the last made (the smallest).
#[derive(Debug, Clone, Copy)]
struct Left {
    /// No counted point of the piece lies below it.
    least: f64,
    /// How many pieces were made before it.
    made: u32,
    at: [f64; 2],
    /// Whether `least` is told as it stands, the piece not halved.
    told: bool,
}

impl Ord for Left {
    fn cmp(&self, other: &Self) -> Ordering {
        let by_least = self.least.total_cmp(&other.least).reverse();
        by_least.then(self.made.cmp(&other.made))
    }
}

impl PartialOrd for Left {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Left {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for Left {}

impl Framed {
    /// Edge `e` seen in `frame`; `None` for an edge with no curve, or not finite there.
    pub(crate) fn new(body: &Brep, e: EdgeId, frame: &Frame) -> Option<Self> {
        let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
            return None;
        };
        Self::of(curve, *interval, frame)
    }

    /// `curve` over `interval` seen in `frame`; `None` where it is not finite there.
    pub(crate) fn of(curve: &Curve, interval: Extent1d, frame: &Frame) -> Option<Self> {
        // a rigid map: every kind keeps its parameter
        let (curve, _) = curve.transformed(&frame.to_affine().inverse()?).ok()?;
        Some(Self {
            curve,
            over: [interval.min(), interval.max()],
        })
    }

    /// The span of the piece `[a, b]` along the unit `n`: a line's and a conic's own, another
    /// kind's box's.
    pub(crate) fn along(&self, [a, b]: [f64; 2], n: Vec3) -> [f64; 2] {
        if let Some((lo, hi)) =
            Extent1d::new(a, b).and_then(|t| distance_range(&self.curve, t, Point3::ORIGIN, n))
        {
            return [lo, hi];
        }
        let p = self.curve.enclose_over(a, b);
        [(p.x, n.x), (p.y, n.y), (p.z, n.z)]
            .iter()
            .fold([0.0, 0.0], |[lo, hi], (i, c)| {
                let (s, t) = (i.lo * c, i.hi * c);
                [lo + s.min(t), hi + s.max(t)]
            })
    }

    /// The least value of the points of the edge that `read` counts, within `tol`; `None` where
    /// enclosures prove that none counts. Where the pieces across a boundary are smaller than
    /// `tol`, or [`PIECES`] are read, the least of what is left is told: a value too low or a
    /// point too many, never one missed.
    ///
    /// # Errors
    ///
    /// A spent budget, or a stop: polled at every halving.
    pub(crate) fn least(
        &self,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
        read: impl Fn(&Self, [f64; 2], &Piece) -> Found,
    ) -> Result<Option<f64>, InsertError> {
        let look = |at: [f64; 2], made: u32| {
            let m = 0.5 * (at[0] + at[1]);
            let piece = Piece {
                spans: [Vec3::X, Vec3::Y, Vec3::Z].map(|n| self.along(at, n)),
                mid: self.curve.point(m),
            };
            let wide = piece.spans.iter().fold(0.0, |w: f64, s| w.max(s[1] - s[0]));
            let last = wide <= tol || !(at[0] < m && m < at[1]);
            let (least, told) = match read(self, at, &piece) {
                Found::Clear => return None,
                Found::Above(v) => (v, last),
                Found::At(v) => (v, true),
            };
            Some(Left {
                least,
                made,
                at,
                told,
            })
        };
        budget.charge(1)?;
        let mut left: BinaryHeap<Left> = look(self.over, 0).into_iter().collect();
        let mut made = 1;
        while let Some(lowest) = left.pop() {
            if lowest.told || made >= PIECES {
                return Ok(Some(lowest.least));
            }
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(2)?;
            let [a, b] = lowest.at;
            let m = 0.5 * (a + b);
            left.extend(look([a, m], made));
            left.extend(look([m, b], made + 1));
            made += 2;
        }
        Ok(None)
    }
}

/// A region of a frame's plane an edge may stand over.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Over<'a> {
    /// The rectangle between two corners, the lower first.
    Box([Point2; 2]),
    /// The region within a closed outline.
    Outline(&'a [Segment]),
}

impl Over<'_> {
    /// Whether every point of the rectangle `[x, y]` lies outside the region by more than `tol`.
    fn clear_of(&self, [x, y]: [[f64; 2]; 2], tol: f64) -> bool {
        match self {
            Over::Box([lo, hi]) => {
                x[1] < lo.x - tol || x[0] > hi.x + tol || y[1] < lo.y - tol || y[0] > hi.y + tol
            }
            Over::Outline(ring) => {
                let centre = Point2::new(0.5 * (x[0] + x[1]), 0.5 * (y[0] + y[1]));
                let reach = centre.distance(Point2::new(x[1], y[1])) + tol;
                loop_winding(ring, centre) == Some(0)
                    && ring
                        .iter()
                        .all(|s| s.distance_to(centre).is_some_and(|d| d > reach))
            }
        }
    }

    /// Whether `p` lies in the region or on its outline.
    fn holds(&self, p: Point2) -> bool {
        match self {
            Over::Box([lo, hi]) => lo.x <= p.x && p.x <= hi.x && lo.y <= p.y && p.y <= hi.y,
            Over::Outline(ring) => loop_winding(ring, p) != Some(0),
        }
    }
}

/// How low over the region `over` of `frame`'s plane the edge `q` stands, more than `tol` above
/// the plane, within `tol`; `None` where it is proved not to stand over it. An edge that cannot
/// be read stands at the plane.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn lowest_over(
    body: &Brep,
    q: EdgeId,
    frame: &Frame,
    over: Over<'_>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let Some(edge) = Framed::new(body, q, frame) else {
        return Ok(Some(0.0));
    };
    edge.least(tol, budget, stop, |_, _, p| {
        let [x, y, z] = p.spans;
        if z[1] <= tol || over.clear_of([x, y], tol) {
            Found::Clear
        } else if z[1] - z[0] <= tol && p.mid.z > tol && over.holds(Point2::new(p.mid.x, p.mid.y)) {
            Found::At(z[0])
        } else {
            Found::Above(z[0].max(0.0))
        }
    })
}
