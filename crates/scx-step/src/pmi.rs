// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! AP242 semantic PMI: datum features and datums, geometric tolerances with their datum
//! systems, and dimensions (sizes, distances, angles, a size of a pattern of like features),
//! each on the faces, edges and vertices it names.
//!
//! The records are plain data in a module per group (`datum`, `tolerance`, `dimension`, `target`,
//! `standard`, and `part` for [`Pmi`]), generic over the item they name; those modules
//! read no file and know no body. What names either ([`On`], [`Item`], [`FileItem`]) is here, with
//! the reader.
//!
//! [`Pmi`] is the value both ways. The writer takes `Pmi<On>` per part
//! ([`Part::pmi`](crate::write::Part::pmi)) and writes each record whole. One that does not write
//! is left out, with what would mean something else without it, and listed
//! ([`Written::omitted`](crate::write::Written::omitted)), or refuses the whole file where the
//! caller asks for that ([`OnUnwritable`](crate::write::OnUnwritable)): a file never carries half
//! an annotation. [`read`] gives each part's `Pmi<FileItem>` on the file's own
//! `ADVANCED_FACE`, `EDGE_CURVE` and `VERTEX_POINT` ids, lists what it did not read with why
//! ([`Read::skipped`]), and names what a record it did read does not hold of the file
//! ([`Read::partial`]); [`on_bodies`] carries it onto the imported bodies, both lists with it.
//!
//! The entities follow the CAx-IF recommended practice for semantic PMI (RP 4.1) and the
//! AP242 ed4 long form's rules:
//! - a feature's items are one `GEOMETRIC_ITEM_SPECIFIC_USAGE` per representation, or an
//!   `ITEM_IDENTIFIED_REPRESENTATION_USAGE` with the set where it has several there (UR2: one
//!   usage per representation and aspect), the set a typed `SET_REPRESENTATION_ITEM`; the
//!   reader takes several usages too, and the items of a composite aspect's components
//!   (RP 4.1 §6.4, §6.5.1-2);
//! - a datum feature is a `DATUM_FEATURE` related to its `DATUM` (name `''`, WR4; the letters
//!   are its identification) by a `SHAPE_ASPECT_RELATIONSHIP`;
//! - a datum system is a `DATUM_SYSTEM` of `DATUM_REFERENCE_COMPARTMENT`s, primary first,
//!   named by its references (UR1 is name and shape); equal systems are one; a common datum
//!   (`A-B`) is a compartment whose base is a `COMMON_DATUM_LIST` of datum reference elements
//!   (RP 4.1 §6.9.8);
//! - a diameter or spherical zone is a `TOLERANCE_ZONE` with its `TOLERANCE_ZONE_FORM`; Ⓜ and
//!   Ⓛ are `GEOMETRIC_TOLERANCE_WITH_MODIFIERS` and simple datum reference modifiers;
//! - a size is a `DIMENSIONAL_SIZE`, a distance a `DIMENSIONAL_LOCATION`, an angle an
//!   `ANGULAR_LOCATION`; the nominal value is a `SHAPE_DIMENSION_REPRESENTATION`, deviations a
//!   `PLUS_MINUS_TOLERANCE` of a `TOLERANCE_VALUE` and an ISO 286 class one of a
//!   `LIMITS_AND_FITS`; a basic or reference dimension has a `dimensional note`;
//! - a size of like features (`4X Ø6`) is on a `COMPOSITE_GROUP_SHAPE_ASPECT` described as
//!   `pattern of features`, related to one shape aspect per feature (RP 4.1 §6.4.1);
//! - a distance from a hole's centre ends on a `CENTRE_OF_SYMMETRY` derived from its cylinder
//!   face, not product definitional, and identified with the cylinder's axis, an
//!   `AXIS1_PLACEMENT` in a `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` related to the face's
//!   representation (RP 4.1 §5.1.4). It reads back as the centre of that face;
//! - a size whose feature is a datum feature is one `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE`
//!   whose `applies_to` is itself (WR1).

use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_p21::Exchange;
use scx_p21::exchange::{InIdOrder, Instance, Param};
use scx_p21::units::UnitKind;

use crate::import::Built;

mod body_contexts;
pub mod counts;
mod datum;
mod dimension;
pub mod elements;
mod losses;

use body_contexts::body_contexts;
mod part;
mod standard;
mod target;
mod tolerance;

pub use datum::{Compartment, Datum, DatumRef, Material};
pub use dimension::{Dimension, Limits, Location, Measured, Qualifier, Size};
pub use losses::{Loss, Partial};
pub use part::{Pmi, Record};
pub use standard::Standard;
pub use target::{Target, TargetKind, TargetShape};
pub use tolerance::{Tolerance, ToleranceKind, Zone};

/// A face, an edge or a vertex of a written body, or the centre of a cylinder face.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Item {
    /// A face.
    Face(FaceId),
    /// An edge.
    Edge(EdgeId),
    /// A vertex.
    Vertex(VertexId),
    /// The axis of a cylinder face (a hole or boss seen end on); only a distance's end, alone.
    Centre(FaceId),
}

/// An item of one body of a part: the body's index in the part (or in the imported bodies).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct On {
    /// The body's index.
    pub body: usize,
    /// The item.
    pub item: Item,
}

/// An item as the file names it: the entity id of an `ADVANCED_FACE`, `EDGE_CURVE` or
/// `VERTEX_POINT`, or the `ADVANCED_FACE` a centre of symmetry derives from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FileItem {
    /// An `ADVANCED_FACE`.
    Face(u64),
    /// An `EDGE_CURVE`.
    Edge(u64),
    /// A `VERTEX_POINT`.
    Vertex(u64),
    /// The centre of symmetry of an `ADVANCED_FACE`.
    Centre(u64),
    /// Supplemental geometry the file names instead of a face, an edge or a vertex (RP 4.1
    /// §6.8: a point, a curve or a curve set, a surface, an axis, or a whole solid), by its
    /// entity id. No imported body has it, so [`on_bodies`] leaves a record with it out.
    Geometry(u64),
}

/// Why the reader left an entity out.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Skip {
    /// A shape aspect no usage names an item of.
    NoItems,
    /// A usage names something that is not a face, an edge, a vertex or supplemental geometry.
    NotAnItem {
        /// The entity named.
        entity: u64,
    },
    /// A centre of symmetry not derived from one face.
    CentreNotOfOneFace,
    /// A datum feature with no datum letters, or a datum target related to no datum.
    NoLetters,
    /// A datum target whose description is none of the placed shapes (RP 4.1 Table 10) or the
    /// explicit `area` and `curve`.
    TargetKind(String),
    /// A placed datum target whose own context gives its place in a length unit with an SI prefix
    /// STEP does not define, where the part's bodies are not read in that context, or it is not
    /// certain that they are: how far away it is is not known. In the bodies' own context it is placed at the size they are read at,
    /// which the import's `UnknownPrefix` names.
    TargetUnit {
        /// The length unit (entity id).
        unit: u64,
    },
    /// A size name not in RP 4.1 Table 4.
    SizeName(String),
    /// A location name not in RP 4.1 Table 1 or Table 2.
    LocationName(String),
    /// A pattern of features with fewer than two features.
    PatternTooSmall,
    /// A `GEOMETRIC_TOLERANCE_RELATIONSHIP` that is not `composite` (`precedence` and
    /// `simultaneity` are not recommended, RP 4.1 §6.9.9), or a composite one whose frames
    /// cannot be read as a chain below a frame (a cycle, a frame below two, or one too deep),
    /// or whose frame below was itself skipped (that frame is listed with its cause).
    ToleranceRelationship,
    /// A dimension with no nominal value, or one in the wrong unit.
    NoValue,
    /// A tolerance range that is neither a value nor an ISO 286 class.
    RangeKind,
    /// A tolerance with no length magnitude.
    NoMagnitude,
    /// A datum reference this reader does not read: one not on a `DATUM`, a nested common
    /// datum, or a common datum with a modifier of its own.
    DatumReference,
    /// An entity missing or of the wrong kind where a reference points.
    Broken,
    /// A dimension or a tolerance of a kind this reader has no record for, by its entity's name:
    /// a size as an angle (`ANGULAR_SIZE`), a size or a location along a path
    /// (`DIMENSIONAL_SIZE_WITH_PATH`), or a `GEOMETRIC_TOLERANCE` of no [`ToleranceKind`].
    Kind(String),
    /// The file's notes (RP 4.1 §7.4: a property named `semantic text`), all in one entry with
    /// the first one's `PROPERTY_DEFINITION`.
    Notes(usize),
    /// The file's drawn PMI (`DRAUGHTING_CALLOUT` and its kinds), all in one entry with the
    /// first one: how the annotations are drawn, not what they say.
    Callouts(usize),
}

/// An entity the reader left out, and why.
#[derive(Clone, Debug, PartialEq)]
pub struct Skipped {
    /// The datum feature, dimension, tolerance or datum target; of notes and callouts the first.
    pub entity: u64,
    /// Why.
    pub why: Skip,
    /// What the file says of it that a record of it would not hold either (a projected zone on
    /// a tolerance with no items, say).
    pub lost: Vec<Loss>,
}

/// The PMI of one part of a file.
#[derive(Clone, Debug, PartialEq)]
pub struct PartPmi {
    /// The part's `PRODUCT_DEFINITION_SHAPE`.
    pub shape: u64,
    /// Its PMI on the file's entities.
    pub pmi: Pmi<FileItem>,
    /// The file's entities its records are read from, and the `DATUM`s they name.
    pub ids: RecordIds,
}

/// The file's entities of one part's PMI, beside its records: a record that is made and not read
/// has none. The `DATUM`s tell two datums of a part with the same letters apart, where a record
/// has the letters alone. Each list is in the order of the part's records of that kind.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RecordIds {
    /// Each datum's `DATUM`.
    pub datums: Vec<u64>,
    /// Each datum's `DATUM_FEATURE`, the entity its record is read from.
    pub features: Vec<u64>,
    /// Each tolerance's.
    pub tolerances: Vec<FrameIds>,
    /// The `DATUM` a dimension's feature establishes, where it does.
    pub dimensions: Vec<Option<u64>>,
    /// Each dimension's own entity.
    pub dimension_entities: Vec<u64>,
    /// The `DATUM` each datum target helps establish.
    pub targets: Vec<u64>,
    /// Each datum target's own entity.
    pub target_entities: Vec<u64>,
}

/// The entities of one frame of a [`Tolerance`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FrameIds {
    /// The frame's own.
    pub entity: u64,
    /// The `DATUM` of each [`DatumRef`], compartment by compartment.
    pub datums: Vec<u64>,
    /// Those of the frames below it, as in [`Tolerance::lower`].
    pub lower: Vec<Self>,
}

impl RecordIds {
    /// The place among the part's datums of the one that is the `DATUM` `id`, as a frame, a
    /// size or a target names it; none where that datum is not there (its feature was skipped,
    /// or did not come in on the bodies). Its letters would then find another with the same.
    #[must_use]
    pub fn datum(&self, id: u64) -> Option<usize> {
        self.datums.iter().position(|d| *d == id)
    }

    /// The record each entity is: a datum by its `DATUM_FEATURE` or its `DATUM`, a size that
    /// establishes a datum by itself or that `DATUM`, a tolerance by itself or a frame below it.
    /// A `DATUM` that only datum targets or datum references name is no record: they name the
    /// datum and are not it.
    #[must_use]
    pub fn records(&self) -> BTreeMap<u64, Record> {
        fn put(
            out: &mut BTreeMap<u64, Record>,
            ids: impl IntoIterator<Item = Option<u64>>,
            record: fn(usize) -> Record,
        ) {
            for (k, id) in ids.into_iter().enumerate() {
                if let Some(id) = id {
                    out.entry(id).or_insert_with(|| record(k));
                }
            }
        }
        // An entity's own record comes first, then the one of the datum it is.
        let own = |ids: &[u64]| ids.iter().copied().map(Some).collect::<Vec<_>>();
        let mut out = BTreeMap::new();
        put(&mut out, own(&self.features), Record::Datum);
        put(&mut out, own(&self.dimension_entities), Record::Dimension);
        put(&mut out, own(&self.target_entities), Record::Target);
        for (k, top) in self.tolerances.iter().enumerate() {
            let mut frames = vec![top];
            while let Some(frame) = frames.pop() {
                out.entry(frame.entity).or_insert(Record::Tolerance(k));
                frames.extend(&frame.lower);
            }
        }
        put(&mut out, own(&self.datums), Record::Datum);
        put(&mut out, self.dimensions.iter().copied(), Record::Dimension);
        out
    }

    /// Those of the records that are not in `left`.
    fn without(&self, left: &[(Record, FileItem)]) -> Self {
        fn kept<T: Clone>(all: &[T], gone: impl Fn(usize) -> bool) -> Vec<T> {
            let kept = all.iter().enumerate().filter(|(k, _)| !gone(*k));
            kept.map(|(_, x)| x.clone()).collect()
        }
        let left: BTreeSet<Record> = left.iter().map(|(r, _)| *r).collect();
        Self {
            datums: kept(&self.datums, |k| left.contains(&Record::Datum(k))),
            features: kept(&self.features, |k| left.contains(&Record::Datum(k))),
            tolerances: kept(&self.tolerances, |k| left.contains(&Record::Tolerance(k))),
            dimensions: kept(&self.dimensions, |k| left.contains(&Record::Dimension(k))),
            dimension_entities: kept(&self.dimension_entities, |k| {
                left.contains(&Record::Dimension(k))
            }),
            targets: kept(&self.targets, |k| left.contains(&Record::Target(k))),
            target_entities: kept(&self.target_entities, |k| left.contains(&Record::Target(k))),
        }
    }
}

/// What [`read`] finds.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Read {
    /// Each part with PMI, in the order of its shape's id.
    pub parts: Vec<PartPmi>,
    /// What was not read.
    pub skipped: Vec<Skipped>,
    /// What the records that were read do not hold of the file, one entry for each thing. Two
    /// `DATUM`s of the same letters ([`Loss::DuplicateDatumLetters`]) are here also where neither
    /// is a record's, so not every entry joins one.
    pub partial: Vec<Partial>,
}

/// The semantic PMI of `ex`, each part's on its own entities. A file with none reads as none;
/// what this reader does not understand is listed in [`Read::skipped`] and the rest is read,
/// with what a record does not hold in [`Read::partial`].
#[must_use]
pub fn read(ex: &Exchange) -> Read {
    let r = Reader::new(ex);
    let mut parts: BTreeMap<u64, (Pmi<FileItem>, RecordIds)> = BTreeMap::new();
    let mut skipped = Vec::new();
    let mut done = Done {
        room: losses::Room::new(ex.instances().count()),
        ..Done::default()
    };
    let shape_of = |aspect: u64| r.shape(aspect).unwrap_or(0);
    // Of an id two DATA sections define the first, as a reference to it finds it.
    for (id, e) in r.all.iter() {
        let is = |n: &str| e.has(n);
        if is("DATUM_FEATURE") && !is("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            match r.datum(id) {
                Ok((d, datum)) => {
                    let (pmi, ids) = parts.entry(shape_of(id)).or_default();
                    pmi.datums.push(d);
                    ids.datums.push(datum);
                    ids.features.push(id);
                }
                Err(why) => r.skip(id, why, &mut done, &mut skipped),
            }
        } else if (is("DIMENSIONAL_SIZE") && !is("ANGULAR_SIZE"))
            || is("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE")
            || is("DIMENSIONAL_LOCATION")
            || is("DIRECTED_DIMENSIONAL_LOCATION")
            || is("ANGULAR_LOCATION")
        {
            match r.dimension(id, e) {
                Ok((shape, d, datum)) => {
                    r.keep(id, &mut done);
                    let (pmi, ids) = parts.entry(shape).or_default();
                    pmi.dimensions.push(d);
                    ids.dimensions.push(datum);
                    ids.dimension_entities.push(id);
                }
                Err(why) => r.skip(id, why, &mut done, &mut skipped),
            }
        } else if is("PLACED_DATUM_TARGET_FEATURE") || is("DATUM_TARGET") {
            match r.target(id, e) {
                Ok((shape, t, datum)) => {
                    let (pmi, ids) = parts.entry(shape).or_default();
                    pmi.targets.push(t);
                    ids.targets.push(datum);
                    ids.target_entities.push(id);
                }
                Err(why) => r.skip(id, why, &mut done, &mut skipped),
            }
        } else if r.lowers.contains(&id) {
            // A frame below another is read with it.
        } else if let Some(kind) = e.records().iter().find_map(|x| ToleranceKind::of(&x.name)) {
            match r.tolerance(id, e, kind) {
                Ok((shape, mut t)) => {
                    done.frames.insert(id);
                    r.keep(id, &mut done);
                    r.lower_frames(id, &mut t, 0, &mut done, &mut skipped);
                    let (pmi, ids) = parts.entry(shape).or_default();
                    pmi.tolerances.push(t.0);
                    ids.tolerances.push(t.1);
                }
                Err(why) => {
                    r.skip_frames(id, &why, &mut done, &mut skipped);
                }
            }
        } else if let Some(kind) = losses::unread(e) {
            let why = Skip::Kind(kind.to_owned());
            if losses::is_tolerance(e) {
                r.skip_frames(id, &why, &mut done, &mut skipped);
            } else {
                r.skip(id, why, &mut done, &mut skipped);
            }
        }
    }
    // What no chain led to: a cycle of frames below one another, or a relationship of one.
    for &id in &r.lowers {
        if done.frames.insert(id) {
            r.skip(id, Skip::ToleranceRelationship, &mut done, &mut skipped);
        }
    }
    let composites = r.composites.iter().map(|c| c.0);
    for rel in composites.filter(|rel| done.relationships.insert(*rel)) {
        skipped.push(Skipped {
            entity: rel,
            why: Skip::ToleranceRelationship,
            lost: Vec::new(),
        });
    }
    skipped.extend(r.other_relationships.iter().map(|&rel| Skipped {
        entity: rel,
        why: Skip::ToleranceRelationship,
        lost: Vec::new(),
    }));
    skipped.extend(losses::notes_and_callouts(&r.all));
    done.partial.extend(r.duplicate_letters(&mut done.room));
    if !parts.is_empty() {
        let standards = Reader::standards(&r.all);
        for (&shape, (pmi, _)) in &mut parts {
            let pd = r
                .find(shape)
                .and_then(|e| e.params().get(2))
                .and_then(Param::as_ref_id);
            pmi.standard = pd.and_then(|pd| standards.get(&pd).map(|(_, s)| *s));
        }
    }
    Read {
        parts: parts
            .into_iter()
            .map(|(shape, (pmi, ids))| PartPmi { shape, pmi, ids })
            .collect(),
        skipped,
        partial: done.partial,
    }
}

/// Whether `e` is an entity of a PMI record, read by [`read`] or not: a datum or its feature, a
/// dimension, a tolerance or a datum target.
pub(crate) fn is_record(e: &Instance) -> bool {
    const OTHERS: [&str; 10] = [
        "COMMON_DATUM",
        "DATUM",
        "DATUM_FEATURE",
        "DATUM_TARGET",
        "PLACED_DATUM_TARGET_FEATURE",
        "ANGULAR_LOCATION",
        "DIMENSIONAL_LOCATION",
        "DIMENSIONAL_SIZE",
        "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE",
        "DIRECTED_DIMENSIONAL_LOCATION",
    ];
    e.records()
        .iter()
        .any(|r| OTHERS.contains(&r.name.as_str()) || ToleranceKind::of(&r.name).is_some())
        || losses::unread(e).is_some()
}

/// The PMI of one part on the imported bodies.
#[derive(Clone, Debug, PartialEq)]
pub struct PartOnBodies {
    /// The part's `PRODUCT_DEFINITION_SHAPE`.
    pub shape: u64,
    /// Its PMI on the bodies.
    pub pmi: Pmi<On>,
    /// The file's entities of these records, those of the ones left out with them.
    pub ids: RecordIds,
    /// Each record of the [`PartPmi`] left out, by its place there, with the item that came in
    /// as nothing.
    pub left: Vec<(Record, FileItem)>,
}

/// What [`on_bodies`] makes of a [`Read`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OnBodies {
    /// Each part of the [`Read`], in its order.
    pub parts: Vec<PartOnBodies>,
    /// [`Read::skipped`].
    pub skipped: Vec<Skipped>,
    /// [`Read::partial`].
    pub partial: Vec<Partial>,
}

/// `read` on the imported bodies `built` (an [`Import`](crate::Import)'s `built`): each file
/// item becomes every item of every body that stands for it, a centre the one face it derives
/// from. A record with an item that came in as nothing is left out and listed with that item.
/// What the reader itself left out comes along in the same two lists.
#[must_use]
pub fn on_bodies(read: &Read, built: &[Built]) -> OnBodies {
    let mut faces: BTreeMap<u64, Vec<On>> = BTreeMap::new();
    let mut edges: BTreeMap<u64, Vec<On>> = BTreeMap::new();
    let mut vertices: BTreeMap<u64, Vec<On>> = BTreeMap::new();
    for (body, b) in built.iter().enumerate() {
        for &(id, f) in &b.faces {
            faces.entry(id).or_default().push(On {
                body,
                item: Item::Face(f),
            });
        }
        let mut seen = BTreeSet::new();
        for &(id, e) in &b.edges {
            if seen.insert((id, e)) {
                edges.entry(id).or_default().push(On {
                    body,
                    item: Item::Edge(e),
                });
            }
        }
        let mut seen = BTreeSet::new();
        for &(id, v) in &b.vertices {
            if seen.insert((id, v)) {
                vertices.entry(id).or_default().push(On {
                    body,
                    item: Item::Vertex(v),
                });
            }
        }
    }
    let on = |item: &FileItem| {
        let found = match *item {
            FileItem::Face(id) => faces.get(&id).cloned(),
            FileItem::Edge(id) => edges.get(&id).cloned(),
            FileItem::Vertex(id) => vertices.get(&id).cloned(),
            FileItem::Geometry(_) => None,
            FileItem::Centre(id) => match faces.get(&id).map(Vec::as_slice) {
                Some(
                    [
                        On {
                            body,
                            item: Item::Face(f),
                        },
                    ],
                ) => Some(vec![On {
                    body: *body,
                    item: Item::Centre(*f),
                }]),
                _ => None,
            },
        };
        found.filter(|v| !v.is_empty()).ok_or(*item)
    };
    OnBodies {
        parts: read
            .parts
            .iter()
            .map(|part| {
                let (pmi, left) = part.pmi.map(on);
                PartOnBodies {
                    shape: part.shape,
                    pmi,
                    ids: part.ids.without(&left),
                    left,
                }
            })
            .collect(),
        skipped: read.skipped.clone(),
        partial: read.partial.clone(),
    }
}

/// The shape aspects whose items are their components' (ed4: `composite_shape_aspect` and its
/// subtypes, and `datum_feature`, a composite unit by RP 4.1 §6.5.2).
const COMPOSITES: [&str; 7] = [
    "COMPOSITE_SHAPE_ASPECT",
    "COMPOSITE_GROUP_SHAPE_ASPECT",
    "COMPOSITE_UNIT_SHAPE_ASPECT",
    "CONTINUOUS_SHAPE_ASPECT",
    "ALL_AROUND_SHAPE_ASPECT",
    "BETWEEN_SHAPE_ASPECT",
    "DATUM_FEATURE",
];

/// The geometric representation items a usage may name as supplemental geometry (RP 4.1 §6.8)
/// or, for a feature of a whole body, as its solid.
pub(crate) const SUPPLEMENTAL: [&str; 19] = [
    "CARTESIAN_POINT",
    "LINE",
    "CIRCLE",
    "ELLIPSE",
    "PARABOLA",
    "HYPERBOLA",
    "B_SPLINE_CURVE",
    "TRIMMED_CURVE",
    "COMPOSITE_CURVE",
    "POLYLINE",
    "GEOMETRIC_SET",
    "GEOMETRIC_CURVE_SET",
    "PLANE",
    "CYLINDRICAL_SURFACE",
    "B_SPLINE_SURFACE",
    "AXIS1_PLACEMENT",
    "AXIS2_PLACEMENT_3D",
    "MANIFOLD_SOLID_BREP",
    "BREP_WITH_VOIDS",
];

/// Push `item` unless `out` has it.
fn push_new(out: &mut Vec<FileItem>, item: FileItem) {
    if !out.contains(&item) {
        out.push(item);
    }
}

/// The documents the dimensioning standards of the file's parts are read from
/// ([`Pmi::standard`]), also of a part without other PMI.
pub(crate) fn standard_documents(ex: &Exchange) -> BTreeSet<u64> {
    let standards = Reader::standards(&ex.in_id_order());
    standards
        .into_values()
        .map(|(document, _)| document)
        .collect()
}

/// [`Limits`] with the class of a fit in the file's own text, which may be long and which many
/// dimensions may share.
enum FileLimits<'a> {
    /// Each deviation, and whether it is a plane angle.
    Deviations {
        upper: (f64, bool),
        lower: (f64, bool),
    },
    Fit {
        deviation: &'a str,
        grade: &'a str,
    },
}

impl From<FileLimits<'_>> for Limits {
    fn from(limits: FileLimits<'_>) -> Self {
        match limits {
            FileLimits::Deviations { upper, lower } => Self::Deviations {
                upper: upper.0,
                lower: lower.0,
            },
            FileLimits::Fit { deviation, grade } => Self::Fit {
                deviation: deviation.to_owned(),
                grade: grade.to_owned(),
            },
        }
    }
}

/// The file's relations the records need, gathered once.
struct Reader<'a> {
    ex: &'a Exchange,
    /// The file's instances in one id space.
    all: InIdOrder<'a>,
    /// Each shape aspect's items, in file order.
    usages: BTreeMap<u64, Vec<u64>>,
    /// Shape aspect relationships, relating to related, in file order.
    related: BTreeMap<u64, Vec<u64>>,
    /// Derived shape aspect to the aspect it derives from.
    derived_from: BTreeMap<u64, u64>,
    /// Dimension to its value's `SHAPE_DIMENSION_REPRESENTATION`.
    values: BTreeMap<u64, u64>,
    /// Dimension to its `PLUS_MINUS_TOLERANCE` ranges.
    ranges: BTreeMap<u64, Vec<u64>>,
    /// Tolerance to its `TOLERANCE_ZONE`s, in file order.
    zones: BTreeMap<u64, Vec<u64>>,
    /// Tolerance zone to its definitions (`PROJECTED_ZONE_DEFINITION`), in file order.
    definitions: BTreeMap<u64, Vec<u64>>,
    /// Tolerance zone or toleranced feature to the shape aspects of its affected planes.
    planes: BTreeMap<u64, Vec<u64>>,
    /// Each zone form's and dimension value's name, without the blanks around it.
    names: BTreeMap<u64, &'a str>,
    /// Each `composite` `GEOMETRIC_TOLERANCE_RELATIONSHIP` (RP 4.1 §6.9.9): the relationship,
    /// then its relating (upper) and related (lower) frames; in id order of the relationships.
    composites: Vec<(u64, u64, u64)>,
    /// Upper frame to the relationships from it and the frames below it, in id order.
    below: BTreeMap<u64, Vec<(u64, u64)>>,
    /// The frames below another, by their entity ids.
    lowers: BTreeSet<u64>,
    /// The relationships that are not `composite`.
    other_relationships: Vec<u64>,
    /// Each property definition of a definition (a shape aspect), by the definition.
    properties: BTreeMap<u64, Vec<u64>>,
    /// Property definition to its `SHAPE_DEFINITION_REPRESENTATION`'s representation.
    shapes: BTreeMap<u64, u64>,
    /// Datum target to the feature aspect it lies on (`FEATURE_FOR_DATUM_TARGET_RELATIONSHIP`).
    target_features: BTreeMap<u64, u64>,
    /// [`body_contexts`]' answers, found when one is first asked for.
    body_contexts: OnceCell<BTreeMap<u64, u64>>,
}

type Why<T> = Result<T, Skip>;

impl<'a> Reader<'a> {
    fn new(ex: &'a Exchange) -> Self {
        let mut r = Self {
            ex,
            all: InIdOrder::One(&[]),
            usages: BTreeMap::new(),
            related: BTreeMap::new(),
            derived_from: BTreeMap::new(),
            values: BTreeMap::new(),
            ranges: BTreeMap::new(),
            zones: BTreeMap::new(),
            definitions: BTreeMap::new(),
            planes: BTreeMap::new(),
            names: BTreeMap::new(),
            composites: Vec::new(),
            below: BTreeMap::new(),
            lowers: BTreeSet::new(),
            other_relationships: Vec::new(),
            properties: BTreeMap::new(),
            shapes: BTreeMap::new(),
            target_features: BTreeMap::new(),
            body_contexts: OnceCell::new(),
        };
        let all = ex.in_id_order();
        let mut planes = Vec::new();
        for (id, e) in all.iter() {
            // A kind of one of these has its attributes in that record where it is written as
            // a complex instance.
            let p = [
                "SHAPE_ASPECT_RELATIONSHIP",
                "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
                "PROPERTY_DEFINITION_REPRESENTATION",
            ]
            .iter()
            .find_map(|n| e.record(n))
            .unwrap_or_else(|| e.params());
            let at = |k: usize| p.get(k).and_then(Param::as_ref_id);
            match e.name() {
                "PROPERTY_DEFINITION" => {
                    if let Some(definition) = at(2) {
                        r.properties.entry(definition).or_default().push(id);
                    }
                }
                _ if e.has("SHAPE_DEFINITION_REPRESENTATION") => {
                    if let (Some(property), Some(rep)) = (at(0), at(1)) {
                        r.shapes.insert(property, rep);
                    }
                }
                "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP" => {
                    if let (Some(feature), Some(target)) = (at(2), at(3)) {
                        r.target_features.entry(target).or_insert(feature);
                    }
                }
                "GEOMETRIC_TOLERANCE_RELATIONSHIP" => {
                    match (p.first().and_then(Param::as_str), at(2), at(3)) {
                        (Some("composite"), Some(upper), Some(lower)) => {
                            r.composites.push((id, upper, lower));
                            r.below.entry(upper).or_default().push((id, lower));
                            r.lowers.insert(lower);
                        }
                        _ => r.other_relationships.push(id),
                    }
                }
                "GEOMETRIC_ITEM_SPECIFIC_USAGE" | "ITEM_IDENTIFIED_REPRESENTATION_USAGE" => {
                    // A usage of one item written as a complex instance has its attributes in
                    // the record of the usage of a set.
                    let usage = e
                        .record("ITEM_IDENTIFIED_REPRESENTATION_USAGE")
                        .unwrap_or(p);
                    if let Some(aspect) = usage.get(2).and_then(Param::as_ref_id) {
                        let items = r.usages.entry(aspect).or_default();
                        // A set of items is a `SET_REPRESENTATION_ITEM` (a defined type in a
                        // select, so typed: ISO 10303-21 §12.1.8); a bare list is read too.
                        let item = match usage.get(4) {
                            Some(Param::Typed { name, value })
                                if name == "SET_REPRESENTATION_ITEM"
                                    || name == "LIST_REPRESENTATION_ITEM" =>
                            {
                                Some(&**value)
                            }
                            x => x,
                        };
                        match item {
                            Some(Param::List(l)) => {
                                items.extend(l.iter().filter_map(Param::as_ref_id));
                            }
                            Some(x) => items.extend(x.as_ref_id()),
                            None => {}
                        }
                    }
                }
                "SHAPE_ASPECT_RELATIONSHIP" => {
                    if let (Some(a), Some(b)) = (at(2), at(3)) {
                        if losses::affected_plane(p) {
                            planes.push((a, b));
                        } else {
                            r.related.entry(a).or_default().push(b);
                        }
                    }
                }
                "SHAPE_ASPECT_DERIVING_RELATIONSHIP" => {
                    if let (Some(a), Some(b)) = (at(2), at(3)) {
                        r.derived_from.insert(a, b);
                    }
                }
                "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION" => {
                    if let (Some(a), Some(b)) = (at(0), at(1)) {
                        r.values.insert(a, b);
                    }
                }
                "PLUS_MINUS_TOLERANCE" => {
                    if let (Some(a), Some(b)) = (at(0), at(1)) {
                        r.ranges.entry(b).or_default().push(a);
                    }
                }
                _ => {
                    if let Some(zone) = losses::zone_params(e) {
                        for t in losses::members(zone.first()) {
                            if let Some(t) = t.as_ref_id() {
                                r.zones.entry(t).or_default().push(id);
                            }
                        }
                    } else if let Some(zone) = losses::defined_zone(e) {
                        r.definitions.entry(zone).or_default().push(id);
                    }
                }
            }
        }
        r.names = losses::names(&all, &r.values);
        r.all = all;
        for (a, b) in planes {
            // A zone is no plane: written the other way round, it is the second.
            let zone = |id| r.find(id).is_some_and(|e| losses::zone_params(e).is_some());
            let (of, plane) = if zone(b) && !zone(a) { (b, a) } else { (a, b) };
            r.planes.entry(of).or_default().push(plane);
        }
        r
    }

    /// The entity `id`.
    fn find(&self, id: u64) -> Option<&'a Instance> {
        self.all.get(id)
    }

    fn get(&self, id: u64) -> Why<&'a Instance> {
        self.find(id).ok_or(Skip::Broken)
    }

    /// The dimensioning standard of each product definition that has one (RP 4.1 §4), with its
    /// document: one applied to a context the product definition is associated with, equivalent
    /// to a standard's product (ISO) or edition (ASME). Another document is no standard. One
    /// pass over the file, and one over each kind of link found.
    fn standards(all: &InIdOrder<'_>) -> BTreeMap<u64, (u64, Standard)> {
        let refs = |p: Option<&Param>| -> Vec<u64> {
            let refs = losses::members(p).iter();
            refs.filter_map(Param::as_ref_id).collect()
        };
        let (mut contexts, mut applied, mut equivalent) = (Vec::new(), Vec::new(), Vec::new());
        for (_, e) in all.iter() {
            if e.has("PRODUCT_DEFINITION_CONTEXT_ASSOCIATION") {
                let p = e.params();
                contexts.push((refs(p.first()), refs(p.get(1))));
            } else if e.has("APPLIED_DOCUMENT_REFERENCE") {
                let document = losses::attributes(e, "DOCUMENT_REFERENCE", 0);
                let items = losses::attributes(e, "APPLIED_DOCUMENT_REFERENCE", 2);
                applied.push((refs(document.first()), refs(items.first())));
            } else if e.has("DOCUMENT_PRODUCT_EQUIVALENCE") {
                let p = losses::attributes(e, "DOCUMENT_PRODUCT_ASSOCIATION", 0);
                equivalent.push((refs(p.get(2)), refs(p.get(3))));
            }
        }
        let str_at = |id: u64, k: usize| {
            all.get(id)
                .and_then(|e| e.params().get(k))
                .and_then(Param::as_str)
        };
        let standard_of = |related: u64| {
            let e = all.get(related)?;
            match e.name() {
                "PRODUCT" => Standard::of(str_at(related, 0)?, None),
                "PRODUCT_DEFINITION_FORMATION" => {
                    let product = e.params().get(2)?.as_ref_id()?;
                    Standard::of(str_at(product, 0)?, Some(str_at(related, 0)?))
                }
                _ => None,
            }
        };
        // Each document's standard, then each context's, then each product definition's: the
        // first in id order of several.
        let mut of_document: BTreeMap<u64, Standard> = BTreeMap::new();
        for (documents, related) in &equivalent {
            if let Some(standard) = related.iter().find_map(|&r| standard_of(r)) {
                for &d in documents {
                    of_document.entry(d).or_insert(standard);
                }
            }
        }
        let mut of_context: BTreeMap<u64, (u64, Standard)> = BTreeMap::new();
        for (documents, items) in &applied {
            let found = documents.iter().find_map(|d| of_document.get_key_value(d));
            if let Some((&document, &standard)) = found {
                for &i in items {
                    of_context.entry(i).or_insert((document, standard));
                }
            }
        }
        let mut out = BTreeMap::new();
        for (pd, context) in &contexts {
            let found = context.iter().find_map(|c| of_context.get(c));
            if let (Some(&pd), Some(&found)) = (pd.first(), found) {
                out.entry(pd).or_insert(found);
            }
        }
        out
    }

    /// The letters and the entity of the datum a datum reference compartment or element `r` is
    /// on; none where it is on no `DATUM`, or on a common one.
    fn referred(&self, r: &Instance) -> Option<(&'a str, u64)> {
        let datum = losses::reference(r).first()?.as_ref_id()?;
        let e = self.find(datum)?;
        // A `COMMON_DATUM` is a datum of two others and none of its own letters.
        if e.has("COMMON_DATUM") {
            return None;
        }
        Some((losses::identification(e)?, datum))
    }

    /// The datum a datum reference compartment or element `r` names, with its material
    /// modifier; its `DATUM` goes into `ids`.
    fn datum_ref(&self, r: &Instance, ids: &mut FrameIds) -> Why<DatumRef> {
        let (letters, datum) = self.referred(r).ok_or(Skip::DatumReference)?;
        ids.datums.push(datum);
        Ok(DatumRef {
            letters: letters.to_owned(),
            material: losses::material(losses::members(losses::reference(r).get(1))),
        })
    }

    /// The shape aspect attributes of `id`: a simple instance's own, a complex one's
    /// `SHAPE_ASPECT` record.
    fn aspect(&self, id: u64) -> Option<&'a [Param]> {
        let e = self.find(id)?;
        if e.is_complex() {
            e.record("SHAPE_ASPECT")
        } else {
            Some(e.params())
        }
    }

    /// The `of_shape` of the shape aspect `id`.
    fn shape(&self, id: u64) -> Option<u64> {
        self.aspect(id)?.get(2)?.as_ref_id()
    }

    /// The items of the shape aspect `aspect`, in file order, each once: those its usages
    /// name or, for a composite aspect with none (RP 4.1 §6.4, §6.5.2: a feature of several
    /// geometric elements, a group, all around, between), those of its component aspects.
    fn items(&self, aspect: u64) -> Why<Vec<FileItem>> {
        let mut out = Vec::new();
        self.gather(aspect, &mut out, &mut BTreeSet::new())?;
        if out.is_empty() {
            return Err(Skip::NoItems);
        }
        Ok(out)
    }

    fn gather(&self, aspect: u64, out: &mut Vec<FileItem>, seen: &mut BTreeSet<u64>) -> Why<()> {
        if !seen.insert(aspect) {
            return Ok(());
        }
        let e = self.get(aspect)?;
        if e.has("CENTRE_OF_SYMMETRY") {
            let source = self
                .derived_from
                .get(&aspect)
                .ok_or(Skip::CentreNotOfOneFace)?;
            return match self.usages.get(source).map(Vec::as_slice) {
                Some([face]) if self.get(*face)?.name() == "ADVANCED_FACE" => {
                    push_new(out, FileItem::Centre(*face));
                    Ok(())
                }
                _ => Err(Skip::CentreNotOfOneFace),
            };
        }
        if let Some(list) = self.usages.get(&aspect) {
            for &id in list {
                push_new(out, self.item(id)?);
            }
            return Ok(());
        }
        let parts = self.components(aspect);
        if !parts.is_empty() && COMPOSITES.iter().any(|n| e.has(n)) {
            for m in parts {
                self.gather(m, out, seen)?;
            }
            return Ok(());
        }
        // A datum feature with neither: some writers name its items on the `DATUM` it
        // establishes (NIST ctc_02, ftc_06, stc_08).
        if e.has("DATUM_FEATURE") {
            for d in self.related.get(&aspect).into_iter().flatten() {
                if self.get(*d)?.has("DATUM")
                    && let Some(list) = self.usages.get(d)
                {
                    for &id in list {
                        push_new(out, self.item(id)?);
                    }
                }
            }
            if !out.is_empty() {
                return Ok(());
            }
        }
        Err(Skip::NoItems)
    }

    /// The component aspects of `aspect`: what it relates to, but the `DATUM` a datum feature
    /// establishes.
    fn components(&self, aspect: u64) -> Vec<u64> {
        self.related
            .get(&aspect)
            .into_iter()
            .flatten()
            .copied()
            .filter(|m| self.find(*m).is_some_and(|e| !e.has("DATUM")))
            .collect()
    }

    /// The face, edge or vertex `id`.
    fn item(&self, id: u64) -> Why<FileItem> {
        let e = self.get(id)?;
        if e.has("ADVANCED_FACE") {
            Ok(FileItem::Face(id))
        } else if e.has("EDGE_CURVE") {
            Ok(FileItem::Edge(id))
        } else if e.has("VERTEX_POINT") {
            Ok(FileItem::Vertex(id))
        } else if SUPPLEMENTAL.iter().any(|n| e.has(n)) {
            Ok(FileItem::Geometry(id))
        } else {
            Err(Skip::NotAnItem { entity: id })
        }
    }

    /// The letters of the datum the datum feature `feature` establishes, and its `DATUM`.
    fn letters(&self, feature: u64) -> Option<(String, u64)> {
        self.related
            .get(&feature)?
            .iter()
            .find_map(|&d| Some((self.datum_letters(d)?.to_owned(), d)))
    }

    /// The letters of the `DATUM` `datum`, where it has some.
    fn datum_letters(&self, datum: u64) -> Option<&'a str> {
        self.identification(datum).filter(|s| !s.is_empty())
    }

    /// The identification of the `DATUM` `datum`: its letters, or an empty text.
    fn identification(&self, datum: u64) -> Option<&'a str> {
        losses::identification(self.find(datum)?)
    }

    /// The datum target `id` (a `PLACED_DATUM_TARGET_FEATURE` or a `DATUM_TARGET`) and its
    /// part's shape: its datum's letters, its number, and a placed shape's placement and sizes
    /// (the `SHAPE_REPRESENTATION_WITH_PARAMETERS` of its property definition) or an explicit
    /// target's geometry (its usages).
    fn target(&self, id: u64, e: &Instance) -> Why<(u64, Target<FileItem>, u64)> {
        let shape = self.shape(id).ok_or(Skip::Broken)?;
        let word = self.aspect(id).and_then(|p| p.get(1)?.as_str());
        let word = word.unwrap_or("");
        let number = losses::attributes(e, "DATUM_TARGET", 4).first();
        let number = number.and_then(Param::as_str).unwrap_or("").to_owned();
        let (datum, of) = self.letters(id).ok_or(Skip::NoLetters)?;
        let kind = match (!e.has("PLACED_DATUM_TARGET_FEATURE"), word) {
            (true, "area") => TargetKind::Area(self.items(id)?),
            (true, "curve") => TargetKind::Curve(self.items(id)?),
            (true, _) => return Err(Skip::TargetKind(word.to_owned())),
            (false, _) => self.placed(id, shape, word)?,
        };
        Ok((
            shape,
            Target {
                datum,
                id: number,
                kind,
            },
            of,
        ))
    }

    /// A placed datum target of description `word`: where it is and how big, from the
    /// representation of its property definition (RP 4.1 §6.6.1, Table 10), and the feature it
    /// lies on. `part` is the shape of the part it is of.
    fn placed(&self, id: u64, part: u64, word: &str) -> Why<TargetKind<FileItem>> {
        let rep = self
            .properties
            .get(&id)
            .into_iter()
            .flatten()
            .find_map(|property| self.shapes.get(property))
            .ok_or(Skip::Broken)?;
        let rep = self.get(*rep)?;
        let context = rep.params().get(2).and_then(Param::as_ref_id);
        let resolved = crate::units::resolve(self.ex, context, None).map_err(|_| Skip::NoValue)?;
        if resolved.guessed.length
            && let Some(own) = context
            && (self.body_contexts.get_or_init(|| body_contexts(self))).get(&part) != Some(&own)
        {
            let read = scx_p21::units::context(self.ex, own).undefined_prefixes;
            let length = read.iter().find(|u| u.kind == UnitKind::Length);
            return Err(length.map_or(Skip::NoValue, |u| Skip::TargetUnit { unit: u.unit }));
        }
        let units = resolved.units;
        let (mut at, mut movable) = (None, None);
        let (mut length, mut width, mut diameter) = (None, None, None);
        for item in rep
            .params()
            .get(1)
            .and_then(Param::as_list)
            .unwrap_or(&[])
            .iter()
            .filter_map(Param::as_ref_id)
        {
            let x = self.get(item)?;
            if x.name() == "AXIS2_PLACEMENT_3D" {
                if at.is_none() && x.params().first().and_then(Param::as_str) == Some("orientation")
                {
                    let placement = scx_p21::part42::read::Reader::new(self.ex, units)
                        .placement(item)
                        .map_err(|_| Skip::Broken)?;
                    at = Some(crate::geom::frame(&placement).ok_or(Skip::Broken)?);
                }
            } else if x.has("DIRECTION") {
                let label = losses::attributes(x, "REPRESENTATION_ITEM", 0).first();
                if label.and_then(Param::as_str) != Some("movable direction") {
                    continue;
                }
                let ratios = losses::attributes(x, "DIRECTION", 1).first();
                let Some([a, b, c]) = ratios.and_then(Param::as_list) else {
                    return Err(Skip::Broken);
                };
                movable = Some([
                    a.as_f64().ok_or(Skip::Broken)?,
                    b.as_f64().ok_or(Skip::Broken)?,
                    c.as_f64().ok_or(Skip::Broken)?,
                ]);
            } else if let Ok((v, label, false)) = self.measure(item) {
                match label {
                    "target length" => length = Some(v),
                    "target width" => width = Some(v),
                    "target diameter" => diameter = Some(v),
                    _ => {}
                }
            }
        }
        let size = |v: Option<f64>| v.ok_or(Skip::NoValue);
        let shape = match word {
            "point" => TargetShape::Point,
            "line" => TargetShape::Line {
                length: size(length)?,
            },
            "circle" => TargetShape::Circle {
                diameter: size(diameter)?,
            },
            "circular curve" => TargetShape::CircularCurve {
                diameter: size(diameter)?,
            },
            "rectangle" => TargetShape::Rectangle {
                length: size(length)?,
                width: size(width)?,
            },
            other => return Err(Skip::TargetKind(other.to_owned())),
        };
        let on = match self.target_features.get(&id) {
            Some(feature) => self.items(*feature)?,
            None => Vec::new(),
        };
        Ok(TargetKind::Placed {
            shape,
            at: at.ok_or(Skip::Broken)?,
            on,
            movable,
        })
    }

    fn datum(&self, id: u64) -> Why<(Datum<FileItem>, u64)> {
        let (letters, of) = self.letters(id).ok_or(Skip::NoLetters)?;
        let items = self.items(id)?;
        Ok((Datum { letters, items }, of))
    }

    /// A measure's value in mm or radians, its representation item's name and whether it is a
    /// plane angle.
    fn measure(&self, id: u64) -> Why<(f64, &'a str, bool)> {
        let e = self.get(id)?;
        let params = e
            .record("MEASURE_WITH_UNIT")
            .or_else(|| {
                e.records()
                    .iter()
                    .find(|r| r.name.ends_with("_MEASURE_WITH_UNIT") && !r.params.is_empty())
                    .map(|r| r.params.as_slice())
            })
            .ok_or(Skip::Broken)?;
        let (Some(Param::Typed { name, value }), Some(unit)) =
            (params.first(), params.get(1).and_then(Param::as_ref_id))
        else {
            return Err(Skip::Broken);
        };
        let v = value.as_f64().ok_or(Skip::Broken)?;
        let scale = self.unit_scale(unit, 0).ok_or(Skip::NoValue)?;
        let label = e
            .record("REPRESENTATION_ITEM")
            .and_then(|p| p.first())
            .and_then(Param::as_str)
            .unwrap_or("");
        Ok((v * scale, label, name == "PLANE_ANGLE_MEASURE"))
    }

    fn dimension(&self, id: u64, e: &Instance) -> Why<(u64, Dimension<FileItem>, Option<u64>)> {
        let size_of = |name: Option<&str>| {
            let name = name.unwrap_or("");
            Size::of(name).ok_or_else(|| Skip::SizeName(name.to_owned()))
        };
        let (mut datum, mut datum_id) = (None, None);
        let (shape, measured) = if e.has("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            // Simple: the shape aspect's four, then `applies_to` and the size's name.
            let (name, shape) = match e.record("DIMENSIONAL_SIZE").filter(|_| e.is_complex()) {
                Some(p) => (
                    p.get(1).and_then(Param::as_str),
                    e.record("SHAPE_ASPECT")
                        .and_then(|p| p.get(2))
                        .and_then(Param::as_ref_id),
                ),
                None => (
                    e.params().get(5).and_then(Param::as_str),
                    e.params().get(2).and_then(Param::as_ref_id),
                ),
            };
            let (letters, of) = self.letters(id).ok_or(Skip::NoLetters)?;
            (datum, datum_id) = (Some(letters), Some(of));
            (
                shape.ok_or(Skip::Broken)?,
                Measured::Size {
                    size: size_of(name)?,
                    items: self.items(id)?,
                },
            )
        } else if e.has("DIMENSIONAL_SIZE") {
            let p = e.record("DIMENSIONAL_SIZE").unwrap_or_else(|| e.params());
            let size = size_of(p.get(1).and_then(Param::as_str))?;
            let aspect = p.first().and_then(Param::as_ref_id).ok_or(Skip::Broken)?;
            let shape = self.shape(aspect).ok_or(Skip::Broken)?;
            let a = self.get(aspect)?;
            let pattern = a.has("COMPOSITE_GROUP_SHAPE_ASPECT")
                || (a.has("COMPOSITE_SHAPE_ASPECT")
                    && self
                        .aspect(aspect)
                        .and_then(|p| p.get(1))
                        .and_then(Param::as_str)
                        == Some("pattern of features"));
            if pattern {
                let members = self.components(aspect);
                if members.len() < 2 {
                    return Err(Skip::PatternTooSmall);
                }
                let features = members
                    .iter()
                    .map(|m| self.items(*m))
                    .collect::<Why<Vec<_>>>()?;
                (shape, Measured::Pattern { size, features })
            } else {
                (
                    shape,
                    Measured::Size {
                        size,
                        items: self.items(aspect)?,
                    },
                )
            }
        } else {
            let p = losses::attributes(e, "SHAPE_ASPECT_RELATIONSHIP", 0);
            let (Some(from), Some(to)) = (
                p.get(2).and_then(Param::as_ref_id),
                p.get(3).and_then(Param::as_ref_id),
            ) else {
                return Err(Skip::Broken);
            };
            let shape = self.shape(from).ok_or(Skip::Broken)?;
            let (from, to) = (self.items(from)?, self.items(to)?);
            if e.has("ANGULAR_LOCATION") {
                (shape, Measured::Angle { from, to })
            } else {
                let name = p.first().and_then(Param::as_str).unwrap_or("");
                let location =
                    Location::of(name).ok_or_else(|| Skip::LocationName(name.to_owned()))?;
                (shape, Measured::Distance { location, from, to })
            }
        };
        let angle = matches!(measured, Measured::Angle { .. });
        let rep = self.values.get(&id).ok_or(Skip::NoValue)?;
        let mut value = None;
        let items = losses::members(losses::representation(self.get(*rep)?).get(1));
        for item in items.iter().filter_map(Param::as_ref_id) {
            self.get(item)?;
            if let Ok((v, name, is_angle)) = self.measure(item)
                && name == "nominal value"
            {
                if is_angle != angle {
                    return Err(Skip::NoValue);
                }
                value = Some(v);
            }
        }
        let value = value.ok_or(Skip::NoValue)?;
        let limits = self.limits(id)?.map(Limits::from);
        Ok((
            shape,
            Dimension {
                measured,
                value,
                limits,
                qualifier: self.qualifier(items),
                datum,
            },
            datum_id,
        ))
    }

    /// How the dimension `id` is toleranced: a `TOLERANCE_VALUE` holds deviations from the
    /// nominal value, not limits (RP 4.1 §5.2.3).
    fn limits(&self, id: u64) -> Why<Option<FileLimits<'a>>> {
        let mut limits = None;
        for range in self.ranges.get(&id).map_or(&[][..], Vec::as_slice) {
            let x = self.get(*range)?;
            let p = x.params();
            limits = Some(match x.name() {
                "TOLERANCE_VALUE" => {
                    let limit = |k: usize| {
                        p.get(k)
                            .and_then(Param::as_ref_id)
                            .ok_or(Skip::Broken)
                            .and_then(|l| self.measure(l))
                            .map(|(v, _, angle)| (v, angle))
                    };
                    FileLimits::Deviations {
                        lower: limit(0)?,
                        upper: limit(1)?,
                    }
                }
                "LIMITS_AND_FITS" => {
                    let word = |k: usize| p.get(k).and_then(Param::as_str).unwrap_or("");
                    FileLimits::Fit {
                        deviation: word(0),
                        grade: word(2),
                    }
                }
                _ => return Err(Skip::RangeKind),
            });
        }
        Ok(limits)
    }

    fn tolerance(&self, id: u64, e: &Instance, kind: ToleranceKind) -> Why<(u64, FrameRead)> {
        let gt = e
            .record("GEOMETRIC_TOLERANCE")
            .unwrap_or_else(|| e.params());
        let name = gt.first().and_then(Param::as_str).unwrap_or("").to_owned();
        let magnitude = gt
            .get(2)
            .and_then(Param::as_ref_id)
            .ok_or(Skip::NoMagnitude)?;
        let (value_mm, _, is_angle) = self.measure(magnitude)?;
        if is_angle {
            return Err(Skip::NoMagnitude);
        }
        let aspect = gt.get(3).and_then(Param::as_ref_id).ok_or(Skip::Broken)?;
        let shape = self.shape(aspect).ok_or(Skip::Broken)?;
        let items = self.items(aspect)?;
        let (mut datums, mut ids) = (Vec::new(), FrameIds::default());
        ids.entity = id;
        let systems = losses::members(Self::systems(e)).iter();
        for system in systems.filter_map(Param::as_ref_id) {
            let s = self.get(system)?;
            let compartments = losses::compartments(s).ok_or(Skip::DatumReference)?;
            for c in compartments.iter().filter_map(Param::as_ref_id) {
                let c = self.get(c)?;
                let reference = losses::reference(c);
                // One datum, or a common datum: a `COMMON_DATUM_LIST` of datum reference
                // elements, each on one datum, with no modifier of the compartment's own.
                let compartment = match reference.first() {
                    Some(Param::Typed { name, value }) if name == "COMMON_DATUM_LIST" => {
                        if !losses::members(reference.get(1)).is_empty() {
                            return Err(Skip::DatumReference);
                        }
                        let elements = value.as_list().ok_or(Skip::DatumReference)?;
                        let datums = elements
                            .iter()
                            .map(|e| {
                                let e = e.as_ref_id().ok_or(Skip::DatumReference)?;
                                self.datum_ref(self.get(e)?, &mut ids)
                            })
                            .collect::<Why<Vec<_>>>()?;
                        Compartment(datums)
                    }
                    _ => self.datum_ref(c, &mut ids)?.into(),
                };
                datums.push(compartment);
            }
        }
        let tolerance = Tolerance {
            kind,
            name,
            value_mm,
            zone: self.zone(id),
            material: losses::material(losses::modifiers(e)),
            datums,
            items,
            lower: Vec::new(),
        };
        Ok((shape, (tolerance, ids)))
    }

    /// The datum systems of the tolerance `e`: a simple instance of a kind with datums, or of
    /// the datum reference entity itself, carries them after the inherited four, a complex one
    /// in its datum reference record.
    fn systems(e: &Instance) -> Option<&Param> {
        match e.record("GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE") {
            Some(p) => p.get(if e.is_complex() { 0 } else { 4 }),
            None if ToleranceKind::of(e.name()).is_some() && !e.is_complex() => e.params().get(4),
            None => None,
        }
    }

    /// Lists what the record read of `id` does not hold.
    fn keep(&self, id: u64, done: &mut Done) {
        let lost = self.losses_within(id, &mut done.room);
        let partial = lost.into_iter().map(|lost| Partial { entity: id, lost });
        done.partial.extend(partial);
    }

    /// Lists the entity `id` as skipped for `why`, with what else hung on it.
    fn skip(&self, id: u64, why: Skip, done: &mut Done, skipped: &mut Vec<Skipped>) {
        skipped.push(Skipped {
            entity: id,
            why,
            lost: self.losses_within(id, &mut done.room),
        });
    }

    /// The composite relationships from the frame `id`, each with the frame below it.
    fn below(&self, id: u64) -> &[(u64, u64)] {
        self.below.get(&id).map_or(&[], Vec::as_slice)
    }

    /// The frames below the frame `id` (RP 4.1 §6.9.9) read onto `t`, each with the frames
    /// below it. A frame that cannot be read, or that is already below another, is listed in
    /// `skipped` with its relationship, and the frames below it with it.
    fn lower_frames(
        &self,
        id: u64,
        t: &mut FrameRead,
        depth: usize,
        done: &mut Done,
        skipped: &mut Vec<Skipped>,
    ) {
        for &(rel, lower) in self.below(id) {
            done.relationships.insert(rel);
            let read = if depth >= MAX_COMPOSITE_DEPTH || done.frames.contains(&lower) {
                Err(Skip::ToleranceRelationship)
            } else {
                self.frame(lower, depth + 1, done, skipped)
            };
            match read {
                Ok((frame, ids)) => {
                    t.0.lower.push(frame);
                    t.1.lower.push(ids);
                }
                Err(why) => {
                    skipped.push(Skipped {
                        entity: rel,
                        why: why.clone(),
                        lost: Vec::new(),
                    });
                    self.skip_frames(lower, &why, done, skipped);
                }
            }
        }
    }

    /// The frame `id` with the frames below it; `Err` with its own cause where it is not read.
    fn frame(
        &self,
        id: u64,
        depth: usize,
        done: &mut Done,
        skipped: &mut Vec<Skipped>,
    ) -> Why<FrameRead> {
        let e = self.get(id)?;
        let kind = e
            .records()
            .iter()
            .find_map(|x| ToleranceKind::of(&x.name))
            .ok_or_else(|| losses::unread(e).map_or(Skip::Broken, |k| Skip::Kind(k.to_owned())))?;
        let (_, mut t) = self.tolerance(id, e, kind)?;
        done.frames.insert(id);
        self.keep(id, done);
        self.lower_frames(id, &mut t, depth, done, skipped);
        Ok(t)
    }

    /// Lists the frame `id` as skipped for `why`, and the frames below it, each once with its
    /// relationship. The frame `id` itself is listed unless it is already done.
    fn skip_frames(&self, id: u64, why: &Skip, done: &mut Done, skipped: &mut Vec<Skipped>) {
        let mut stack = vec![id];
        while let Some(f) = stack.pop() {
            if done.frames.insert(f) {
                self.skip(f, why.clone(), done, skipped);
            }
            for &(rel, lower) in self.below(f) {
                if done.relationships.insert(rel) {
                    skipped.push(Skipped {
                        entity: rel,
                        why: why.clone(),
                        lost: Vec::new(),
                    });
                    stack.push(lower);
                }
            }
        }
    }

    /// How many mm (or radians, for a plane angle unit) one of `unit` is: an SI unit with its
    /// prefix, or a conversion-based unit (an inch, a degree) through its measure.
    fn unit_scale(&self, unit: u64, depth: u8) -> Option<f64> {
        let e = self.find(unit)?;
        if let Some(si) = e.record("SI_UNIT") {
            // A simple instance has the dimensions of every named unit before its prefix, and no
            // record that says it is a length.
            let si = if e.is_complex() { si } else { si.get(1..)? };
            let metre = si.get(1).and_then(Param::as_enum) == Some("METRE");
            let prefix = match si.first() {
                None | Some(Param::Unset) => 1.0,
                Some(p) => match p.as_enum()? {
                    "MILLI" => 1e-3,
                    "CENTI" => 1e-2,
                    "DECI" => 1e-1,
                    "KILO" => 1e3,
                    "MICRO" => 1e-6,
                    _ => return None,
                },
            };
            return Some(if metre || e.has("LENGTH_UNIT") {
                prefix * 1e3
            } else {
                prefix
            });
        }
        let conversion = e.record("CONVERSION_BASED_UNIT")?;
        if depth > 4 {
            return None;
        }
        let measure = self.find(conversion.get(1)?.as_ref_id()?)?;
        let params = measure
            .record("MEASURE_WITH_UNIT")
            .unwrap_or_else(|| measure.params());
        Some(params.first()?.as_f64()? * self.unit_scale(params.get(1)?.as_ref_id()?, depth + 1)?)
    }
}

/// A frame as it is read: the tolerance and the `DATUM`s it names.
type FrameRead = (Tolerance<FileItem>, FrameIds);

/// What a read has taken so far, and what its records do not hold.
#[derive(Default)]
struct Done {
    /// The losses of the records read.
    partial: Vec<Partial>,
    /// How many losses more are listed, and looked for.
    room: losses::Room,
    /// The frames read or skipped.
    frames: BTreeSet<u64>,
    /// The relationships read or skipped.
    relationships: BTreeSet<u64>,
}

/// The most frames below one another that are read: a chain longer than any drawing's.
const MAX_COMPOSITE_DEPTH: usize = 16;

impl scx_brep::Located for Item {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Face(c0) | Self::Centre(c0) => c0.loci(),
            Self::Edge(c0) => c0.loci(),
            Self::Vertex(c0) => c0.loci(),
        }
    }
}

impl scx_brep::Located for On {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.item.loci()
    }
}

#[cfg(test)]
mod tests {
    use super::Reader;

    /// A prefix STEP does not define, or one that is not even a name, states no size, nor does a
    /// conversion of such a unit or one that leads back to itself; `$` is no prefix.
    #[test]
    fn a_unit_with_an_undefined_prefix_has_no_scale() {
        let ex = scx_p21::parse(
            "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n\
             #1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\
             #2=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.BOGUS.,.METRE.));\
             #3=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT('MILLI',.METRE.));\
             #4=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#2);\
             #5=(CONVERSION_BASED_UNIT('INCH',#4)LENGTH_UNIT()NAMED_UNIT(*));\
             #6=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#7);\
             #7=(CONVERSION_BASED_UNIT('LOOP',#6)LENGTH_UNIT()NAMED_UNIT(*));\n\
             ENDSEC;\nEND-ISO-10303-21;\n",
        )
        .expect("a file")
        .exchange;
        let scales = [1, 2, 3, 5, 7].map(|id| Reader::new(&ex).unit_scale(id, 0));
        assert_eq!(scales, [Some(1000.0), None, None, None, None]);
    }

    /// A simple `SI_UNIT` has its dimensions before the prefix, and has the size of the complex one.
    #[test]
    fn a_simple_unit_has_the_scale_of_the_complex_one() {
        let ex = scx_p21::parse(
            "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n\
             #1=SI_UNIT(*,.MILLI.,.METRE.);#2=SI_UNIT(*,.CENTI.,.METRE.);\
             #3=SI_UNIT(*,$,.METRE.);#4=SI_UNIT(*,$,.RADIAN.);\
             #5=SI_UNIT(*,.BOGUS.,.METRE.);\n\
             ENDSEC;\nEND-ISO-10303-21;\n",
        )
        .expect("a file")
        .exchange;
        let scales = [1, 2, 3, 4, 5].map(|id| Reader::new(&ex).unit_scale(id, 0));
        let mm = |prefix: f64| Some(prefix * 1e3);
        assert_eq!(scales, [mm(1e-3), mm(1e-2), mm(1.0), Some(1.0), None]);
    }
}
