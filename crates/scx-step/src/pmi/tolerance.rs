// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! Geometric tolerances: their kinds, their zones and the frames of a composite one.

use super::datum::{Compartment, Material};

/// The kind of a geometric tolerance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(missing_docs)]
pub enum ToleranceKind {
    Straightness,
    Flatness,
    Roundness,
    Cylindricity,
    LineProfile,
    SurfaceProfile,
    Parallelism,
    Perpendicularity,
    Angularity,
    Position,
    Coaxiality,
    Concentricity,
    Symmetry,
    CircularRunout,
    TotalRunout,
}

const KINDS: [(ToleranceKind, &str); 15] = [
    (ToleranceKind::Straightness, "STRAIGHTNESS_TOLERANCE"),
    (ToleranceKind::Flatness, "FLATNESS_TOLERANCE"),
    (ToleranceKind::Roundness, "ROUNDNESS_TOLERANCE"),
    (ToleranceKind::Cylindricity, "CYLINDRICITY_TOLERANCE"),
    (ToleranceKind::LineProfile, "LINE_PROFILE_TOLERANCE"),
    (ToleranceKind::SurfaceProfile, "SURFACE_PROFILE_TOLERANCE"),
    (ToleranceKind::Parallelism, "PARALLELISM_TOLERANCE"),
    (
        ToleranceKind::Perpendicularity,
        "PERPENDICULARITY_TOLERANCE",
    ),
    (ToleranceKind::Angularity, "ANGULARITY_TOLERANCE"),
    (ToleranceKind::Position, "POSITION_TOLERANCE"),
    (ToleranceKind::Coaxiality, "COAXIALITY_TOLERANCE"),
    (ToleranceKind::Concentricity, "CONCENTRICITY_TOLERANCE"),
    (ToleranceKind::Symmetry, "SYMMETRY_TOLERANCE"),
    (ToleranceKind::CircularRunout, "CIRCULAR_RUNOUT_TOLERANCE"),
    (ToleranceKind::TotalRunout, "TOTAL_RUNOUT_TOLERANCE"),
];

impl ToleranceKind {
    /// Its entity.
    #[must_use]
    pub fn entity(self) -> &'static str {
        KINDS
            .iter()
            .find(|k| k.0 == self)
            .map_or("GEOMETRIC_TOLERANCE", |k| k.1)
    }

    pub(super) fn of(entity: &str) -> Option<Self> {
        KINDS.iter().find(|k| k.1 == entity).map(|k| k.0)
    }

    /// Whether its entity is a `GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE`: one to three datums.
    #[must_use]
    pub const fn needs_datums(self) -> bool {
        matches!(
            self,
            Self::Parallelism
                | Self::Perpendicularity
                | Self::Angularity
                | Self::Coaxiality
                | Self::Concentricity
                | Self::Symmetry
                | Self::CircularRunout
                | Self::TotalRunout
        )
    }

    /// Whether it is a form tolerance, which has no datum (RP 4.1 Table 12).
    #[must_use]
    pub const fn takes_no_datums(self) -> bool {
        matches!(
            self,
            Self::Straightness | Self::Flatness | Self::Roundness | Self::Cylindricity
        )
    }
}

/// The shape of a tolerance zone.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Zone {
    /// Between two parallel lines or planes: no zone form is written.
    Width,
    /// Ø: a cylindrical or circular zone.
    Diameter,
    /// SØ: a spherical zone.
    SphericalDiameter,
    /// The file names a zone form that is none of these, or says that it is not known: how the
    /// tolerance's value bounds the zone is not known either. Written as the form `unknown`.
    Unknown,
}

/// A geometric tolerance.
#[derive(Clone, Debug, PartialEq)]
pub struct Tolerance<I> {
    /// Its kind.
    pub kind: ToleranceKind,
    /// Its name in the file (a frame's id, say); may be empty.
    pub name: String,
    /// The zone's size, mm, positive.
    pub value_mm: f64,
    /// The zone's shape.
    pub zone: Zone,
    /// Its material modifier.
    pub material: Option<Material>,
    /// Primary, secondary and tertiary, as many as it has.
    pub datums: Vec<Compartment>,
    /// The toleranced items, at least one.
    pub items: Vec<I>,
    /// The frames below this one in a composite tolerance (RP 4.1 §6.9.9, ASME Y14.5 composite
    /// position and profile): each is related to this frame as its lower frame, with its own
    /// items, datums and value. A chain of three frames is nested: the middle frame's `lower`
    /// holds the bottom one. Each frame is a geometric tolerance of its own and counts as one.
    pub lower: Vec<Tolerance<I>>,
}

impl<I> Tolerance<I> {
    /// This frame and every frame below it, each frame before the frames below it.
    #[must_use]
    pub fn frames(&self) -> Vec<&Self> {
        let mut out = vec![self];
        let mut k = 0;
        // A flat sweep, so a deep chain costs no recursion here.
        while let Some(at) = out.get(k).copied() {
            out.extend(at.lower.iter());
            k += 1;
        }
        out
    }
}

impl<I> Tolerance<I> {
    /// This frame and the frames below it with each item replaced by what `all` makes of it;
    /// refused with the first item `all` refuses.
    pub(super) fn map<J, X>(
        &self,
        all: &mut impl FnMut(&[I]) -> Result<Vec<J>, X>,
    ) -> Result<Tolerance<J>, X> {
        Ok(Tolerance {
            kind: self.kind,
            name: self.name.clone(),
            value_mm: self.value_mm,
            zone: self.zone,
            material: self.material,
            datums: self.datums.clone(),
            items: all(&self.items)?,
            lower: self
                .lower
                .iter()
                .map(|l| l.map(&mut *all))
                .collect::<Result<_, _>>()?,
        })
    }
}
