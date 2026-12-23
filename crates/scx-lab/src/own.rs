// Written for solidcorex. Apache-2.0.
//! How far each of two edges found apart stands off its **own** faces' surfaces (PF7153).
//!
//! An edge lies where its two faces meet. The pin comparison ([`crate::pin::compare`]) only
//! says that two edges are apart; for each edge it reports, this says how far that edge and its
//! nearest one stand off their own faces ([`Own`]), and so which stands past its resolution
//! ([`Off`]).
//!
//! **The measure** is the kernel's bracket on the largest distance of the edge's whole curve
//! from the surface ([`scx_surface::curve_surface_gap`]: the exact surface where it is
//! analytic, never samples). An edge is **on** its faces' surfaces when the bracket's upper end
//! is within the resolution its body was built at, **off** when its lower end is past it, else
//! undecided. An accuracy the body states for the edge is reported beside it ([`Own::stated`]):
//! an edge past the resolution and within that is as good as its body says.
//!
//! **What it does not say**: why the two are apart. The surfaces are untrimmed, so an edge on
//! both of them may still end elsewhere; one edge may stand off its faces and the two be
//! shifted along each other besides; and the nearest edge is found by samples. So nothing is
//! excused by it: the comparison's verdict, its reach and its lists are as they were. That one
//! edge's miss is the whole difference would need the two proved to match, limits included,
//! once the miss is corrected.

use scx_brep::{Edge, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_surface::{Aim, GapError, curve_surface_gap};

use crate::json::Json;

/// The width a bracket is closed to, as a share of the body's resolution.
const WIDTH: f64 = 1.0 / 128.0;

/// The work one edge against one surface may charge.
const PAIR_WORK: u64 = 1 << 16;

/// The work all the measures of one comparison may charge: past it the rest are undecided.
pub const OWN_WORK: u64 = 1 << 23;

/// How far an edge's curve stands off the surfaces of its own faces.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Own {
    /// The largest distance is at least this (mm), proved.
    pub lower: f64,
    /// And at most this (mm); infinite where a surface was not decided.
    pub upper: f64,
    /// The face (by id) whose surface it stands farthest off, by the lower ends.
    pub face: u32,
    /// The accuracy its body states for the edge (mm), where it states one.
    pub stated: Option<f64>,
    /// The resolution its body was built at (mm).
    pub resolution: f64,
}

impl Own {
    /// Whether it is proved on its faces, within its body's resolution.
    #[must_use]
    pub fn on(&self) -> bool {
        self.upper <= self.resolution
    }

    /// Whether it is proved off one of its faces, past its body's resolution.
    #[must_use]
    pub fn off(&self) -> bool {
        self.lower > self.resolution
    }

    /// The JSON object: `at_least`, `at_most` (null: not bounded), `face`, `stated`,
    /// `resolution`.
    #[must_use]
    pub fn json(&self) -> Json {
        Json::obj()
            .with("at_least", self.lower)
            .with("at_most", self.upper.is_finite().then_some(self.upper))
            .with("face", u64::from(self.face))
            .with("stated", self.stated)
            .with("resolution", self.resolution)
    }
}

/// Which of an edge and its nearest one of the other body is off its own faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Off {
    /// The edge alone: its nearest is on its faces.
    Edge,
    /// Its nearest alone: the edge is on its faces.
    Nearest,
    /// Both.
    Both,
    /// Neither: both are on their faces' surfaces (they may still end at different places, or
    /// the faces be others).
    Neither,
    /// Not decided for one of them (or it has no nearest, or is collapsed).
    Undecided,
}

impl Off {
    /// Of the edge's measure and its nearest's.
    #[must_use]
    pub fn of(edge: Option<Own>, nearest: Option<Own>) -> Self {
        let (Some(e), Some(n)) = (edge, nearest) else {
            return Self::Undecided;
        };
        match (e.off(), n.off(), e.on(), n.on()) {
            (true, true, ..) => Self::Both,
            (true, _, _, true) => Self::Edge,
            (_, true, true, _) => Self::Nearest,
            (_, _, true, true) => Self::Neither,
            _ => Self::Undecided,
        }
    }

    /// Its name in reports.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Edge => "edge",
            Self::Nearest => "nearest",
            Self::Both => "both",
            Self::Neither => "neither",
            Self::Undecided => "undecided",
        }
    }
}

/// The bracket on the largest distance of `edge`'s curve from its own faces' surfaces, closed to a share of `resolution`, with the face it is farthest off; `None` for a
/// collapsed edge, an edge of no face or no work left. What it spends is taken off `left`.
fn off_faces(
    edge: Edge<'_>,
    resolution: f64,
    left: &mut u64,
    stop: &Stop,
) -> Option<(f64, f64, u32)> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let mut faces: Vec<_> = edge.uses().map(scx_brep::Use::face).collect();
    faces.sort_by_key(|f| f.id().raw());
    faces.dedup_by_key(|f| f.id().raw());
    let mut worst: Option<(f64, f64, u32)> = None;
    for f in faces {
        if *left == 0 {
            return None;
        }
        let mut budget = Budget::new(PAIR_WORK.min(*left));
        let aim = Aim::Width(WIDTH * resolution);
        let got = curve_surface_gap(curve, interval, f.surface(), aim, &mut budget, stop);
        *left = left.saturating_sub(budget.used().max(1));
        let (lo, hi) = match got {
            Ok(b) | Err(GapError::Undecided { reached: b, .. }) => (b.lower(), b.upper()),
            Err(_) => (0.0, f64::INFINITY),
        };
        let id = f.id().raw();
        worst = Some(match worst {
            None => (lo, hi, id),
            Some((l, h, _)) if lo > l => (lo, h.max(hi), id),
            Some((l, h, i)) => (l, h.max(hi), i),
        });
    }
    worst
}

/// `edge` against its own faces, its body built at `resolution` (mm); [`off_faces`].
pub(crate) fn own(edge: Edge<'_>, resolution: f64, left: &mut u64, stop: &Stop) -> Option<Own> {
    let (lower, upper, face) = off_faces(edge, resolution, left, stop)?;
    Some(Own {
        lower,
        upper,
        face,
        stated: edge.accuracy().map(|r| r.acc.length().mm()),
        resolution,
    })
}

#[cfg(test)]
mod tests {
    use super::{Off, Own};

    fn at(lower: f64, upper: f64) -> Own {
        Own {
            lower,
            upper,
            face: 0,
            stated: None,
            resolution: 1e-5,
        }
    }

    #[test]
    fn an_edge_is_called_off_only_where_its_bracket_is_past_its_resolution() {
        let [on, off, open] = [at(0.0, 1e-5), at(2e-5, 3e-5), at(0.9e-5, 1.1e-5)].map(Some);
        assert_eq!(Off::of(on, off), Off::Nearest);
        assert_eq!(Off::of(off, on), Off::Edge);
        assert_eq!(Off::of(off, off), Off::Both);
        assert_eq!(Off::of(on, on), Off::Neither);
        // one straddling its resolution blames nobody
        for (a, b) in [(on, open), (open, off), (off, open), (open, open)] {
            assert_eq!(Off::of(a, b), Off::Undecided);
        }
        assert_eq!(Off::of(None, off), Off::Undecided);
        assert_eq!(Off::of(on, None), Off::Undecided);
    }
}
