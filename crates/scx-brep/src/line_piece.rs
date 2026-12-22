// Written for solidcorex. Apache-2.0.
//! A bounded piece of a straight line in space ([`LinePiece`]): the contact a feature left out
//! was collapsed into (row PF6251).

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};

/// A piece of a straight line in space, from one end to the other: where two walls touch, as
/// the operation that read the contact bounded it. It stays that contact through any later edit
/// of the edges lying on it: an edge merged with its neighbour runs past the piece, one split
/// covers a part of it, and neither moves the piece's ends.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinePiece {
    ends: [Point3; 2],
}

impl LinePiece {
    /// The piece between two finite points apart; `None` for any other pair.
    #[must_use]
    pub fn new(ends: [Point3; 2]) -> Option<Self> {
        let length = (ends[1] - ends[0]).length();
        (length.is_finite() && length > 0.0).then_some(Self { ends })
    }

    /// The piece `t` of `curve`, where it is a line.
    #[must_use]
    pub fn of(curve: &Curve, t: Extent1d) -> Option<Self> {
        let Curve::Line(_) = curve else {
            return None;
        };
        Self::new([curve.point(t.min()), curve.point(t.max())])
    }

    /// Its ends.
    #[must_use]
    pub const fn ends(&self) -> [Point3; 2] {
        self.ends
    }

    /// Its length, in mm.
    #[must_use]
    pub fn length(&self) -> f64 {
        (self.ends[1] - self.ends[0]).length()
    }

    /// The unit direction from its first end to its second.
    #[must_use]
    pub fn dir(&self) -> Vec3 {
        (self.ends[1] - self.ends[0]) / self.length()
    }

    /// The point `s` mm from its first end.
    #[must_use]
    pub fn at(&self, s: f64) -> Point3 {
        self.ends[0] + self.dir() * s
    }

    /// The part of this piece the piece `t` of `curve` runs along, as distances from the first
    /// end: `None` unless `curve` is a line, the part is longer than `reach`, and the two lie
    /// within `reach` of each other all along it (both straight, so where they do at its ends).
    /// Pieces that only meet end to end share no part.
    #[must_use]
    pub fn shared(&self, curve: &Curve, t: Extent1d, reach: f64) -> Option<[f64; 2]> {
        self.shared_with(&Self::of(curve, t)?, reach)
    }

    /// [`LinePiece::shared`] with another piece.
    #[must_use]
    pub fn shared_with(&self, other: &Self, reach: f64) -> Option<[f64; 2]> {
        let (dir, length) = (self.dir(), self.length());
        let [p, q] = other.ends.map(|x| x - self.ends[0]);
        let (s, t) = (p.dot(dir), q.dot(dir));
        let (low, high) = (s.min(t).max(0.0), s.max(t).min(length));
        // A piece across this one has no more than `reach` of it, whatever its slant.
        if high - low <= reach {
            return None;
        }
        let off = |x: f64| {
            let v = p + (q - p) * ((x - s) / (t - s));
            (v - dir * v.dot(dir)).length()
        };
        (off(low) <= reach && off(high) <= reach).then_some([low, high])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn piece(a: [f64; 3], b: [f64; 3]) -> LinePiece {
        LinePiece::new([a, b].map(|p| Point3::new(p[0], p[1], p[2]))).unwrap()
    }

    /// Two pieces share what both hold: a longer one only the shorter's length, whichever way
    /// either runs; pieces end to end, apart along the line, beside it or across it nothing.
    #[test]
    fn a_piece_shares_only_what_both_hold() {
        let own = piece([1.0, 2.0, 0.0], [1.0, 2.0, 10.0]);
        let with = |a, b| own.shared_with(&piece(a, b), 1e-5);
        assert_eq!(with([1.0, 2.0, -5.0], [1.0, 2.0, 30.0]), Some([0.0, 10.0]));
        assert_eq!(with([1.0, 2.0, 30.0], [1.0, 2.0, 4.0]), Some([4.0, 10.0]));
        assert_eq!(with([1.0, 2.0, 10.0], [1.0, 2.0, 20.0]), None);
        assert_eq!(with([1.0, 2.0, 20.0], [1.0, 2.0, 30.0]), None);
        assert_eq!(with([1.0, 2.0 + 2e-5, 0.0], [1.0, 2.0 + 2e-5, 9.0]), None);
        assert_eq!(with([0.0, 2.0, 5.0], [2.0, 2.0, 5.0]), None);
        assert!(LinePiece::new([Point3::new(1.0, 1.0, 1.0); 2]).is_none());
        assert!(
            LinePiece::new([[0.0; 3], [f64::NAN; 3]].map(|p| Point3::new(p[0], p[1], p[2])))
                .is_none()
        );
    }
}
