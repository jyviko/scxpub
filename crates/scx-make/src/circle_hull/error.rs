// Written for solidcorex. Apache-2.0.
//! Why [`hull_of_circles`](super::hull_of_circles) made no body: input it refuses
//! ([`CircleHullRefusal`]) and hulls it does not make yet ([`CircleHullShape`]), each with the
//! place on the circles that decides it.

use core::fmt;

use scx_brep::{Located, Locus};
use scx_num::vector3d::Point3;

/// Why two circles are refused: the caller can change it. `circle` is 0 or 1, in input order.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CircleHullRefusal {
    /// A circle's centre is not finite.
    NotFinite {
        /// Which circle.
        circle: usize,
    },
    /// A circle's radius is not more than `floor`, the document's resolution.
    Radius {
        /// Which circle.
        circle: usize,
        /// Its radius (mm).
        radius: f64,
        /// What it must exceed (mm).
        floor: f64,
        /// Its centre.
        at: Point3,
    },
    /// The circles lie in one plane, to within the resolution: their hull has no volume.
    Coplanar {
        /// Their centres.
        at: [Point3; 2],
    },
    /// The walls are not proved within the tolerance asked: it is not finite and positive, or
    /// is below what the arithmetic resolves on circles of this size and place.
    Tolerance {
        /// What was asked (mm).
        asked: f64,
        /// The least deviation proved where the fit stopped (mm); not finite where none is.
        proved: f64,
        /// A point of a circle where it stopped.
        at: Point3,
    },
}

impl fmt::Display for CircleHullRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::NotFinite { circle } => write!(f, "circle {circle} is not finite"),
            Self::Radius {
                circle,
                radius,
                floor,
                ..
            } => write!(
                f,
                "circle {circle}'s radius {radius} mm is not above {floor} mm"
            ),
            Self::Coplanar { .. } => write!(f, "the circles lie in one plane"),
            Self::Tolerance { asked, proved, .. } => write!(
                f,
                "the walls are proved within {proved} mm, not the {asked} mm asked"
            ),
        }
    }
}

impl core::error::Error for CircleHullRefusal {}

impl Located for CircleHullRefusal {
    fn loci(&self) -> Vec<Locus> {
        match *self {
            Self::NotFinite { .. } => Vec::new(),
            Self::Radius { at, .. } | Self::Tolerance { at, .. } => at.loci(),
            Self::Coplanar { at } => at.map(Locus::Point).to_vec(),
        }
    }
}

/// A hull of two circles that is a solid but is not made yet, by how the line common to the
/// two planes meets the two discs (the [module](super)'s table). `circle` is 0 or 1, in input
/// order.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CircleHullShape {
    /// The planes are parallel and apart: both discs are flat faces.
    /// [`loft_hull`](crate::loft::loft_hull) makes this one, exactly.
    Parallel {
        /// The distance between the planes (mm).
        rise: f64,
        /// The circles' centres.
        at: [Point3; 2],
    },
    /// The line misses both discs: both are flat faces, with one band between them.
    BothFlat {
        /// The circles' centres.
        at: [Point3; 2],
    },
    /// The line cuts one disc, which is a flat face, and misses the other.
    OneFlat {
        /// The circle whose disc is the flat face.
        circle: usize,
        /// Its centre.
        at: Point3,
    },
    /// The line cuts both discs and one chord holds the other: two bands, both on the outer
    /// circle's whole rim.
    Nested {
        /// The circle with the inner chord.
        inner: usize,
        /// The ends of the inner chord.
        at: [Point3; 2],
    },
    /// The line touches a circle, to within the resolution: whether its disc's plane cuts the
    /// other disc is not decided.
    Touching {
        /// The circle touched.
        circle: usize,
        /// The point of the line nearest its centre.
        at: Point3,
    },
    /// The two chords end at one point, to within the resolution, at an end of the hull:
    /// which circle holds the hull's tip there is not decided.
    SharedEnd {
        /// The point.
        at: Point3,
    },
}

impl fmt::Display for CircleHullShape {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Parallel { rise, .. } => {
                write!(f, "the planes are parallel, {rise} mm apart: loft_hull")
            }
            Self::BothFlat { .. } => write!(f, "both discs are flat faces of the hull"),
            Self::OneFlat { circle, .. } => {
                write!(f, "circle {circle}'s disc is a flat face of the hull")
            }
            Self::Nested { inner, .. } => write!(
                f,
                "circle {inner} crosses the other's plane inside the other's disc"
            ),
            Self::Touching { circle, .. } => {
                write!(f, "circle {circle} touches the other circle's plane")
            }
            Self::SharedEnd { .. } => {
                write!(f, "the circles cross the planes' common line at one point")
            }
        }
    }
}

impl core::error::Error for CircleHullShape {}

impl Located for CircleHullShape {
    fn loci(&self) -> Vec<Locus> {
        match *self {
            Self::Parallel { at, .. } | Self::BothFlat { at } | Self::Nested { at, .. } => {
                at.map(Locus::Point).to_vec()
            }
            Self::OneFlat { at, .. } | Self::Touching { at, .. } | Self::SharedEnd { at } => {
                at.loci()
            }
        }
    }
}
