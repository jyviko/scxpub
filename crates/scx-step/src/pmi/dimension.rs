// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! Dimensions: sizes, distances and angles, with their limits.

/// The size a `DIMENSIONAL_SIZE` gives: its name, one of RP 4.1 Table 4's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(missing_docs)]
pub enum Size {
    CurveLength,
    Diameter,
    SphericalDiameter,
    Radius,
    SphericalRadius,
    ToroidalMinorDiameter,
    ToroidalMajorDiameter,
    ToroidalMinorRadius,
    ToroidalMajorRadius,
    ToroidalHighMajorDiameter,
    ToroidalLowMajorDiameter,
    ToroidalHighMajorRadius,
    ToroidalLowMajorRadius,
    Thickness,
}

/// Each size and its `dimensional_size.name` (RP 4.1 Table 4).
const SIZES: [(Size, &str); 14] = [
    (Size::CurveLength, "curve length"),
    (Size::Diameter, "diameter"),
    (Size::SphericalDiameter, "spherical diameter"),
    (Size::Radius, "radius"),
    (Size::SphericalRadius, "spherical radius"),
    (Size::ToroidalMinorDiameter, "toroidal minor diameter"),
    (Size::ToroidalMajorDiameter, "toroidal major diameter"),
    (Size::ToroidalMinorRadius, "toroidal minor radius"),
    (Size::ToroidalMajorRadius, "toroidal major radius"),
    (
        Size::ToroidalHighMajorDiameter,
        "toroidal high major diameter",
    ),
    (
        Size::ToroidalLowMajorDiameter,
        "toroidal low major diameter",
    ),
    (Size::ToroidalHighMajorRadius, "toroidal high major radius"),
    (Size::ToroidalLowMajorRadius, "toroidal low major radius"),
    (Size::Thickness, "thickness"),
];

impl Size {
    /// Its `dimensional_size.name`.
    #[must_use]
    pub fn name(self) -> &'static str {
        SIZES
            .iter()
            .find(|(k, _)| *k == self)
            .map_or("", |(_, n)| n)
    }

    pub(super) fn of(name: &str) -> Option<Self> {
        SIZES.iter().find(|(_, n)| *n == name).map(|(k, _)| *k)
    }
}

/// How a `DIMENSIONAL_LOCATION` measures between its two features: its name, one of RP 4.1
/// Table 1 or Table 2. For features of circular cross section the end each distance runs
/// from or to (the centre, the inner or the outer side) is part of the name.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[allow(missing_docs)]
pub enum Location {
    /// `linear distance`: straight; between circular features, from centre to centre.
    #[default]
    Linear,
    /// `curved distance`: along the feature's curve.
    Curved,
    CentreOuter,
    CentreInner,
    OuterCentre,
    OuterOuter,
    OuterInner,
    InnerCentre,
    InnerOuter,
    InnerInner,
    /// `linear distance centre`: one end a circular feature's centre, the other not circular.
    Centre,
    /// `linear distance inner`: one end a circular feature's inner side, the other not circular.
    Inner,
    /// `linear distance outer`: one end a circular feature's outer side, the other not circular.
    Outer,
}

/// Each location and its `dimensional_location.name` (RP 4.1 Tables 1 and 2).
const LOCATIONS: [(Location, &str); 13] = [
    (Location::Linear, "linear distance"),
    (Location::Curved, "curved distance"),
    (Location::CentreOuter, "linear distance centre outer"),
    (Location::CentreInner, "linear distance centre inner"),
    (Location::OuterCentre, "linear distance outer centre"),
    (Location::OuterOuter, "linear distance outer outer"),
    (Location::OuterInner, "linear distance outer inner"),
    (Location::InnerCentre, "linear distance inner centre"),
    (Location::InnerOuter, "linear distance inner outer"),
    (Location::InnerInner, "linear distance inner inner"),
    (Location::Centre, "linear distance centre"),
    (Location::Inner, "linear distance inner"),
    (Location::Outer, "linear distance outer"),
];

impl Location {
    /// Its `dimensional_location.name`.
    #[must_use]
    pub fn name(self) -> &'static str {
        LOCATIONS
            .iter()
            .find(|(k, _)| *k == self)
            .map_or("", |(_, n)| n)
    }

    pub(super) fn of(name: &str) -> Option<Self> {
        LOCATIONS.iter().find(|(_, n)| *n == name).map(|(k, _)| *k)
    }
}

/// What a dimension measures.
#[derive(Clone, Debug, PartialEq)]
pub enum Measured<I> {
    /// A size of one feature.
    Size {
        /// Which size.
        size: Size,
        /// The feature's items.
        items: Vec<I>,
    },
    /// One size of two or more like features (`4X Ø6`): the count is the number of features.
    Pattern {
        /// Which size.
        size: Size,
        /// Each feature's items.
        features: Vec<Vec<I>>,
    },
    /// A distance between two features.
    Distance {
        /// How it measures: [`Location::Linear`] unless it says otherwise.
        location: Location,
        /// One end's items.
        from: Vec<I>,
        /// The other end's items.
        to: Vec<I>,
    },
    /// An angle between two features: value and limits are radians.
    Angle {
        /// One side's items.
        from: Vec<I>,
        /// The other side's items.
        to: Vec<I>,
    },
}

/// A basic or a reference dimension.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Qualifier {
    /// Basic (ASME) or theoretically exact (ISO): no tolerance of its own.
    Theoretical,
    /// Reference (ASME) or auxiliary (ISO): for information.
    Auxiliary,
}

impl Qualifier {
    pub(crate) const fn word(self) -> &'static str {
        match self {
            Self::Theoretical => "theoretical",
            Self::Auxiliary => "auxiliary",
        }
    }

    pub(super) fn of(word: &str) -> Option<Self> {
        match word {
            "theoretical" => Some(Self::Theoretical),
            "auxiliary" => Some(Self::Auxiliary),
            _ => None,
        }
    }
}

/// How a dimension's value is toleranced.
#[derive(Clone, Debug, PartialEq)]
pub enum Limits {
    /// Deviations from the nominal in its unit: `+0.1 / -0.05` is upper 0.1, lower -0.05.
    Deviations {
        /// The upper deviation.
        upper: f64,
        /// The lower deviation, at most the upper.
        lower: f64,
    },
    /// An ISO 286 class: `H7` is deviation `H`, grade `7`.
    Fit {
        /// The fundamental deviation's letters: upper case for a hole, lower for a shaft.
        deviation: String,
        /// The grade: `01`, `0`, `1` to `18`.
        grade: String,
    },
}

/// A dimension.
#[derive(Clone, Debug, PartialEq)]
pub struct Dimension<I> {
    /// What it measures.
    pub measured: Measured<I>,
    /// Its nominal value: mm, or radians for an angle (more than π for a reflex one).
    pub value: f64,
    /// Its tolerance; none where the general tolerance covers it.
    pub limits: Option<Limits>,
    /// Basic or reference; none for a plain dimension.
    pub qualifier: Option<Qualifier>,
    /// The letters of the datum a size's feature establishes: the size is then one
    /// `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE` and frames may name the letters.
    pub datum: Option<String>,
}
