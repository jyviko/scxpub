// Written for solidcorex. Apache-2.0.
//! Why a document cannot be written. Every cause has a kind and a stable name.

use core::fmt;

use scx_brep::{Entity, FaceId};
use scx_mass::MassError;
use scx_num::error::{ErrorKind, chain};
use scx_p21::P21Error;
use scx_p21::protocol::Ap242Edition;

use super::attributes::AttributePlace;
use crate::pmi::{Item, On, Record};

/// A curve or surface kind that has no form in the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unwritable {
    /// A curve kind the writer has no ISO 10303-42 form for.
    Curve,
    /// A surface kind the writer has no ISO 10303-42 form for: a procedural surface (a
    /// revolution or an extrusion) is written only when its exact net is asked for, which is
    /// not built yet.
    Surface,
}

/// What is wrong with one body.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum BodyCause {
    /// A face's surface or an edge's curve has no form in the file.
    Unwritable {
        /// The face or edge.
        at: Entity,
        /// What is missing.
        what: Unwritable,
    },
    /// A shell holds wire edges or lone vertices; STEP's solids and surface models have none.
    WireOrVertex {
        /// The shell.
        at: Entity,
    },
    /// A region has no shell that bounds it from outside, or has two; or the closed surface a
    /// face lies in has no side there known to be its outside.
    NoOuterShell {
        /// The region, or the face.
        at: Entity,
    },
    /// A face that no solid, sheet or closed surface holds, so the file would be without it:
    /// the region outside the body is stated solid.
    FaceLeftOut {
        /// The face.
        at: Entity,
    },
    /// A number that is not finite (a coordinate, a weight, a knot) has no form in a file.
    NotFinite,
    /// The shells of a solid region could not be told apart (the certified volume sign).
    Sign(MassError),
    /// A face colour names a face the body does not have (the pin's `ExportError::Face`).
    NotItsFace {
        /// The face named.
        at: Entity,
    },
    /// The body's material has a density that is not a finite number above 0 (the pin's
    /// `ExportError::Material`).
    Density,
}

/// Why a part's semantic PMI does not write ([`crate::pmi`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum PmiCause {
    /// An item the write did not write: a body the part does not have, or an entity of the
    /// body no shell uses.
    NotWritten {
        /// The item.
        item: On,
    },
    /// A centre of a face that is not a cylinder, so it has no axis.
    NotACylinder {
        /// The face.
        item: On,
    },
    /// A centre among other items: only a lone centre is a distance's end.
    CentreNotAlone,
    /// A feature with no item.
    NoItems,
    /// Datum letters that are empty or a datum's already.
    Letters {
        /// The letters.
        letters: String,
    },
    /// A datum reference to letters no datum of the part has.
    UnknownDatum {
        /// The letters.
        letters: String,
    },
    /// More than three datum references.
    TooManyDatums,
    /// A kind with datum references given none.
    NeedsDatum,
    /// A form tolerance given datum references.
    TakesNoDatum,
    /// A length (a value or a zone) that is not positive and finite, mm.
    NotALength {
        /// The value.
        value: f64,
    },
    /// An angle not between 0 and a full turn, radians.
    NotAnAngle {
        /// The value.
        value: f64,
    },
    /// Deviations that are not finite or whose upper is below their lower.
    Deviations {
        /// The upper deviation.
        upper: f64,
        /// The lower deviation.
        lower: f64,
    },
    /// A basic (theoretical) dimension given a tolerance.
    TheoreticalToleranced,
    /// An ISO 286 class on an angle.
    FitOnAngle,
    /// Letters and grade that are not an ISO 286 class.
    NotAFit {
        /// The class as given.
        class: String,
    },
    /// A pattern of fewer than two features.
    PatternTooSmall,
    /// A datum on a dimension that is not a size of one feature.
    DatumNotOnASize,
    /// A datum system compartment with no datum, or one datum twice.
    Compartment,
    /// A datum target with no number, or a number the datum already has.
    TargetId {
        /// The datum's letters.
        datum: String,
        /// The number as given.
        id: String,
    },
    /// A movable direction of a datum target that is not finite or has no length.
    TargetMovable,
    /// An `area` or `curve` datum target: its geometry is supplemental, which is not written
    /// (RP 4.1 §6.6.2).
    TargetGeometry,
    /// A datum target whose area or length is past the largest number, so that its validation
    /// property (RP 4.1 §10.1.2) has no form. Not where no such properties are written.
    TargetExtent,
    /// The edition of AP242 asked for does not hold the record
    /// ([`EditionChoice::Named`](crate::write::EditionChoice::Named)).
    Edition {
        /// The first edition that does.
        first: Ap242Edition,
    },
    /// The edition of AP242 asked for does not take the validation properties of the record (RP
    /// 4.1 §10.1.2), though it holds the record.
    CheckEdition {
        /// The first edition that does.
        first: Ap242Edition,
    },
    /// A reference to a datum whose own record was left out: to no datum, or to another, it
    /// would be a different requirement.
    DatumLeftOut {
        /// The letters.
        letters: String,
    },
    /// A frame's reference to a datum one of whose datum targets was left out: the targets
    /// left establish another datum.
    DatumTargetLeftOut {
        /// The datum's letters.
        letters: String,
    },
    /// A datum, or a size that establishes one, all of whose datum targets were left out:
    /// without them the file would say that the whole feature is the datum.
    NoTargetLeft {
        /// The datum's letters.
        letters: String,
    },
}

impl PmiCause {
    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotWritten { .. } => "step_pmi_not_written",
            Self::NotACylinder { .. } => "step_pmi_not_a_cylinder",
            Self::CentreNotAlone => "step_pmi_centre_not_alone",
            Self::NoItems => "step_pmi_no_items",
            Self::Letters { .. } => "step_pmi_letters",
            Self::UnknownDatum { .. } => "step_pmi_unknown_datum",
            Self::TooManyDatums => "step_pmi_too_many_datums",
            Self::NeedsDatum => "step_pmi_needs_datum",
            Self::TakesNoDatum => "step_pmi_takes_no_datum",
            Self::NotALength { .. } => "step_pmi_not_a_length",
            Self::NotAnAngle { .. } => "step_pmi_not_an_angle",
            Self::Deviations { .. } => "step_pmi_deviations",
            Self::TheoreticalToleranced => "step_pmi_theoretical_toleranced",
            Self::FitOnAngle => "step_pmi_fit_on_angle",
            Self::NotAFit { .. } => "step_pmi_not_a_fit",
            Self::PatternTooSmall => "step_pmi_pattern_too_small",
            Self::DatumNotOnASize => "step_pmi_datum_not_on_a_size",
            Self::Compartment => "step_pmi_compartment",
            Self::TargetId { .. } => "step_pmi_target_id",
            Self::TargetMovable => "step_pmi_target_movable",
            Self::TargetGeometry => "step_pmi_target_geometry",
            Self::TargetExtent => "step_pmi_target_extent",
            Self::Edition { .. } => "step_pmi_edition",
            Self::CheckEdition { .. } => "step_pmi_check_edition",
            Self::DatumLeftOut { .. } => "step_pmi_datum_left_out",
            Self::DatumTargetLeftOut { .. } => "step_pmi_datum_target_left_out",
            Self::NoTargetLeft { .. } => "step_pmi_no_target_left",
        }
    }
}

/// A PMI item's kind as words, with its article.
const fn item_word(item: Item) -> &'static str {
    match item {
        Item::Face(_) => "a face",
        Item::Edge(_) => "an edge",
        Item::Vertex(_) => "a vertex",
        Item::Centre(_) => "the centre of a face",
    }
}

impl fmt::Display for PmiCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotWritten { item } => {
                write!(
                    f,
                    "{} of body {} was not written",
                    item_word(item.item),
                    item.body
                )
            }
            Self::NotACylinder { item } => write!(
                f,
                "{} of body {} is not a cylinder, so it has no centre",
                item_word(item.item),
                item.body
            ),
            Self::CentreNotAlone => f.write_str("a centre is only a lone end of a distance"),
            Self::NoItems => f.write_str("a feature names no face, edge or vertex"),
            Self::Letters { letters } => write!(f, "datum `{letters}` is empty or repeated"),
            Self::UnknownDatum { letters } => write!(f, "no datum `{letters}` is written"),
            Self::TooManyDatums => f.write_str("more than three datums"),
            Self::NeedsDatum => f.write_str("its kind needs a datum"),
            Self::TakesNoDatum => f.write_str("its kind takes no datum"),
            Self::NotALength { value } => write!(f, "{value} is not a positive length"),
            Self::NotAnAngle { value } => {
                write!(f, "{value} rad is not an angle between 0 and a full turn")
            }
            Self::Deviations { upper, lower } => {
                write!(
                    f,
                    "+{upper} / {lower} are not an upper and a lower deviation"
                )
            }
            Self::TheoreticalToleranced => f.write_str("a basic dimension has no tolerance"),
            Self::FitOnAngle => f.write_str("an ISO 286 class is for a length"),
            Self::NotAFit { class } => write!(f, "`{class}` is not an ISO 286 class"),
            Self::PatternTooSmall => f.write_str("a pattern needs two features or more"),
            Self::DatumNotOnASize => f.write_str("only a size's feature establishes a datum"),
            Self::Compartment => f.write_str("a compartment needs its datums, each once"),
            Self::TargetId { datum, id } => write!(
                f,
                "datum target `{id}` of datum `{datum}` is empty or already written"
            ),
            Self::TargetMovable => {
                f.write_str("a movable direction needs finite ratios, not all 0")
            }
            Self::TargetGeometry => {
                f.write_str("an area or curve datum target names geometry that is not written")
            }
            Self::TargetExtent => {
                f.write_str("the area or length of a datum target is not a finite number")
            }
            Self::Edition { first } => {
                write!(f, "it needs edition {} of AP242", first.number())
            }
            Self::CheckEdition { first } => {
                write!(
                    f,
                    "its validation properties need edition {} of AP242",
                    first.number()
                )
            }
            Self::DatumLeftOut { letters } => write!(f, "its datum `{letters}` was left out"),
            Self::DatumTargetLeftOut { letters } => {
                write!(f, "a datum target of its datum `{letters}` was left out")
            }
            Self::NoTargetLeft { letters } => {
                write!(
                    f,
                    "every datum target of the datum `{letters}` was left out"
                )
            }
        }
    }
}

impl std::error::Error for PmiCause {}

/// Why a user attribute is not written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum AttributeCause {
    /// Its name is one that readers take for a PMI note, a validation property or a material.
    Reserved,
    /// Its value is not a finite number.
    NotFinite,
    /// Its unit is not one of its quantity (a length in grams, a force in `metre`).
    Unit,
    /// Its quantity is of a type the schema does not have.
    Quantity,
    /// It is on a face the body does not have.
    NotItsFace {
        /// The face.
        face: FaceId,
    },
}

impl AttributeCause {
    /// The stable name of the cause.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Reserved => "step_write_attribute_reserved",
            Self::NotFinite => "step_write_attribute_not_finite",
            Self::Unit => "step_write_attribute_unit",
            Self::Quantity => "step_write_attribute_quantity",
            Self::NotItsFace { .. } => "step_write_attribute_not_its_face",
        }
    }
}

impl fmt::Display for AttributeCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Reserved => "its name is one of a PMI note, a validation property or a material",
            Self::NotFinite => "its value is not a finite number",
            Self::Unit => "its unit does not measure its quantity",
            Self::Quantity => "its quantity is of no type the file has",
            Self::NotItsFace { .. } => "it is on a face the body does not have",
        })
    }
}

impl std::error::Error for AttributeCause {}

/// Why a document is not written.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum WriteError {
    /// No part, a root that is not one, or no body with a face in the parts the root reaches.
    Nothing,
    /// A child that is not one of the parts.
    BadReference {
        /// The part with the bad child.
        part: usize,
    },
    /// The material of one occurrence has a density that is not a finite number above 0.
    ChildDensity {
        /// The part the occurrence is in.
        part: usize,
        /// Its place among the part's children.
        child: usize,
    },
    /// A part that contains itself, or a tree deeper than [`MAX_LEVELS`](crate::write::MAX_LEVELS).
    Recursive,
    /// A body that does not write.
    Body {
        /// The part.
        part: usize,
        /// The body in it.
        body: usize,
        /// Why.
        cause: BodyCause,
    },
    /// The exchange structure refused an instance.
    Exchange(Box<P21Error>),
    /// The name of a file of [`write_files`](crate::write::write_files) is missing, is another
    /// file's too, or is no plain path below the structure file's folder
    /// ([`Location::Marked`](crate::external::Location::Marked)).
    FileName {
        /// The part whose file it is; `None` for the structure file.
        part: Option<usize>,
    },
    /// A user attribute of a part, of one of its occurrences or of a face does not write, and the
    /// options leave nothing out ([`OnUnwritable::Refuse`](crate::write::OnUnwritable::Refuse)):
    /// there is no file.
    Attribute {
        /// The part, or the one the occurrence is in.
        part: usize,
        /// Where the part has it.
        at: AttributePlace,
        /// Its name.
        name: String,
        /// Why.
        cause: AttributeCause,
    },
    /// A part's semantic PMI does not write, and the options leave nothing out
    /// ([`OnUnwritable::Refuse`](crate::write::OnUnwritable::Refuse)): there is no file.
    Pmi {
        /// The part.
        part: usize,
        /// The record.
        record: Record,
        /// Why.
        cause: PmiCause,
    },
}

impl BodyCause {
    /// The class of the cause (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Unwritable { .. } | Self::WireOrVertex { .. } => ErrorKind::Unsupported,
            Self::NoOuterShell { .. }
            | Self::FaceLeftOut { .. }
            | Self::NotFinite
            | Self::NotItsFace { .. }
            | Self::Density => ErrorKind::Refused,
            Self::Sign(e) => e.kind(),
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Unwritable { .. } => "step_write_unwritable",
            Self::WireOrVertex { .. } => "step_write_wire_or_vertex",
            Self::NoOuterShell { .. } => "step_write_no_outer_shell",
            Self::FaceLeftOut { .. } => "step_write_face_left_out",
            Self::NotFinite => "step_write_not_finite",
            Self::Sign(_) => "step_write_sign",
            Self::NotItsFace { .. } => "step_write_not_its_face",
            Self::Density => "step_write_density",
        }
    }
}

impl WriteError {
    /// The class of the error (01 §5).
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Nothing
            | Self::BadReference { .. }
            | Self::ChildDensity { .. }
            | Self::Recursive
            | Self::FileName { .. }
            | Self::Attribute { .. }
            | Self::Pmi { .. } => ErrorKind::Refused,
            Self::Body { cause, .. } => cause.kind(),
            Self::Exchange(e) => e.kind(),
        }
    }

    /// The stable name of the cause, unique in the crate.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Nothing => "step_write_nothing",
            Self::BadReference { .. } => "step_write_bad_reference",
            Self::ChildDensity { .. } => "step_write_child_density",
            Self::Recursive => "step_write_recursive",
            Self::FileName { .. } => "step_write_file_name",
            Self::Body { cause, .. } => cause.name(),
            Self::Exchange(e) => e.name(),
            Self::Attribute { cause, .. } => cause.name(),
            Self::Pmi { cause, .. } => cause.name(),
        }
    }

    /// The error with its causes on one line.
    pub fn one_line(&self) -> impl fmt::Display + '_ {
        chain(self)
    }
}

/// The entity's kind as words, with its article.
const fn word(at: Entity) -> &'static str {
    match at {
        Entity::Region(_) => "the region",
        Entity::Shell(_) => "the shell",
        Entity::Face(_) => "the face",
        Entity::Edge(_) => "the edge",
        Entity::Vertex(_) => "the vertex",
    }
}

impl fmt::Display for BodyCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unwritable { at, what } => {
                let kind = match what {
                    Unwritable::Curve => "curve",
                    Unwritable::Surface => "surface",
                };
                write!(
                    f,
                    "{} has a {kind} of a kind the file has no form for",
                    word(*at)
                )
            }
            Self::WireOrVertex { at } => {
                write!(f, "{} holds wire edges or lone vertices", word(*at))
            }
            Self::FaceLeftOut { at } => {
                write!(f, "{} belongs to no solid and no surface", word(*at))
            }
            Self::NoOuterShell { at } => {
                write!(
                    f,
                    "{} has no single shell bounding it from outside",
                    word(*at)
                )
            }
            Self::NotFinite => f.write_str("a number is not finite"),
            Self::Sign(_) => f.write_str("the volume sign of a shell is not decided"),
            Self::NotItsFace { .. } => {
                f.write_str("a face colour names a face the body does not have")
            }
            Self::Density => f.write_str("its material's density is not a number above 0"),
        }
    }
}

impl fmt::Display for WriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Nothing => f.write_str("nothing to write"),
            Self::BadReference { part } => write!(f, "part {part} has a child that is not a part"),
            Self::ChildDensity { part, child } => write!(
                f,
                "the material of child {child} of part {part}: its density is not a number above 0"
            ),
            Self::Recursive => f.write_str("the part tree contains a part inside itself"),
            Self::FileName { part } => {
                match part {
                    Some(part) => write!(f, "the file name of part {part}")?,
                    None => f.write_str("the structure file's name")?,
                }
                f.write_str(" is missing, not the only one, or leads out of the folder")
            }
            Self::Body { part, body, cause } => {
                write!(f, "body {body} of part {part}: {cause}")
            }
            Self::Exchange(_) => f.write_str("the exchange structure refused an instance"),
            Self::Attribute { part, name, .. } => {
                write!(f, "attribute `{name}` of part {part} does not write")
            }
            Self::Pmi { part, record, .. } => {
                let (what, k) = match record {
                    Record::Datum(k) => ("datum", k),
                    Record::Dimension(k) => ("dimension", k),
                    Record::Tolerance(k) => ("tolerance", k),
                    Record::Target(k) => ("datum target", k),
                };
                write!(f, "PMI {what} {k} of part {part} does not write")
            }
        }
    }
}

impl std::error::Error for BodyCause {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Sign(e) => Some(e),
            _ => None,
        }
    }
}

impl std::error::Error for WriteError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Exchange(e) => Some(e.as_ref()),
            Self::Body { cause, .. } => Some(cause),
            Self::Attribute { cause, .. } => Some(cause),
            Self::Pmi { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

impl From<P21Error> for WriteError {
    fn from(e: P21Error) -> Self {
        Self::Exchange(Box::new(e))
    }
}

impl scx_brep::Located for BodyCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Unwritable { at, .. }
            | Self::WireOrVertex { at }
            | Self::NoOuterShell { at }
            | Self::FaceLeftOut { at }
            | Self::NotItsFace { at } => at.loci(),
            Self::Sign(c0) => c0.loci(),
            Self::NotFinite | Self::Density => Vec::new(),
        }
    }
}

impl scx_brep::Located for AttributeCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotItsFace { face } => face.loci(),
            Self::Reserved | Self::NotFinite | Self::Unit | Self::Quantity => Vec::new(),
        }
    }
}

impl scx_brep::Located for PmiCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotWritten { item } | Self::NotACylinder { item } => item.loci(),
            Self::CentreNotAlone
            | Self::NoItems
            | Self::Letters { .. }
            | Self::UnknownDatum { .. }
            | Self::TooManyDatums
            | Self::NeedsDatum
            | Self::TakesNoDatum
            | Self::NotALength { .. }
            | Self::NotAnAngle { .. }
            | Self::Deviations { .. }
            | Self::TheoreticalToleranced
            | Self::FitOnAngle
            | Self::NotAFit { .. }
            | Self::PatternTooSmall
            | Self::DatumNotOnASize
            | Self::Compartment
            | Self::TargetId { .. }
            | Self::TargetMovable
            | Self::TargetGeometry
            | Self::TargetExtent
            | Self::Edition { .. }
            | Self::CheckEdition { .. }
            | Self::DatumLeftOut { .. }
            | Self::DatumTargetLeftOut { .. }
            | Self::NoTargetLeft { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for WriteError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Body { cause, .. } => cause.loci(),
            Self::Attribute { cause, .. } => cause.loci(),
            Self::Pmi { cause, .. } => cause.loci(),
            Self::Nothing
            | Self::BadReference { .. }
            | Self::ChildDensity { .. }
            | Self::Recursive
            | Self::FileName { .. }
            | Self::Exchange(..) => Vec::new(),
        }
    }
}
