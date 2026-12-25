// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! What a file's PMI says that the records do not hold. [`read`](super::read) keeps a tolerance
//! without its projected zone and a dimension without its statistical modifier, as each is still
//! worth having, and names what is missing here: one [`Loss`] for each thing, in
//! [`Read::partial`] for a record that was read and in [`Skipped::lost`] for one that was not.
//!
//! The names and enumerations are those of the CAx-IF recommended practice for semantic PMI 4.1
//! (RP 4.1): dimension modifiers §5.3, zones §6.9.2, tolerance modifiers §6.9.3, datum reference
//! modifiers §6.9.7.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{InIdOrder, Instance, Param};

use super::{
    COMPOSITES, FileLimits, Material, Qualifier, Read, Reader, Skip, Skipped, ToleranceKind, Zone,
};

/// Something the file says of a record that the record does not hold. Lengths are millimetres,
/// angles radians; a number is `None` where the file's cannot be read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Loss {
    /// A modifier of a tolerance beside the material one its record holds, by its word in RP 4.1
    /// Table 14 (`FREE_STATE`).
    Modifier(String),
    /// A modifier of a datum reference beside the material one its record holds.
    DatumModifier {
        /// The letters of the datum referenced; empty for a common datum's own modifier.
        letters: String,
        /// Its word in RP 4.1 Table 15 (`TRANSLATION`), or the kind of a modifier with a value.
        word: String,
        /// The value of a `DATUM_REFERENCE_MODIFIER_WITH_VALUE`.
        value_mm: Option<f64>,
    },
    /// A zone form whose name is not one of RP 4.1 Table 13's with a [`Zone`]: the zone is
    /// [`Zone::Unknown`]. Empty where the zone leads to no form or its form gives no name (`$`);
    /// a form that says its name is empty or `unknown` is no loss.
    ZoneForm(String),
    /// A projected tolerance zone (Ⓟ, RP 4.1 §6.9.2.2).
    ProjectedZone {
        /// The `PROJECTED_ZONE_DEFINITION`; a zone may have several, one for each hole.
        definition: u64,
        /// How far it projects.
        length_mm: Option<f64>,
    },
    /// A zone that is not of one width all along (RP 4.1 §6.9.2.3), by its definition or by its
    /// form's name.
    NonUniformZone,
    /// An intersection or orientation plane the zone lies by (RP 4.1 §6.9.2.1). Found where the
    /// relationship leads from the zone or the toleranced feature to the plane, as the practice has
    /// it, or from the plane to the zone. One from the plane to a toleranced feature is not told from
    /// that feature's own and is not named.
    AffectedPlane {
        /// The plane's shape aspect.
        aspect: u64,
    },
    /// The value holds for each unit of length or area, not for the whole feature (RP 4.1
    /// §6.9.6).
    UnitBasis {
        /// The unit's size: a length, a circle's diameter, a square's side or a rectangle's
        /// first side.
        size_mm: Option<f64>,
        /// The unit area's kind (`CIRCULAR`, `RECTANGULAR`, `SQUARE`); none for a length.
        area: Option<String>,
        /// A rectangle's second side.
        second_mm: Option<f64>,
    },
    /// An unequally disposed zone (Ⓤ, RP 4.1 §6.9.4).
    Disposition {
        /// The part of the zone that lies outside the material.
        displacement_mm: Option<f64>,
    },
    /// The most a tolerance with a material condition may grow to (RP 4.1 §6.9.5).
    MaximumTolerance {
        /// That value.
        value_mm: Option<f64>,
    },
    /// A dimension modifier (RP 4.1 Table 8: `controlled radius`, `statistical`), or a second
    /// one of Table 7.
    DimensionNote(String),
    /// A qualifier of a dimension's nominal value (RP 4.1 Table 6: `maximum`, `minimum`,
    /// `average`).
    ValueQualifier(String),
    /// A dimension's limits, stated as a range of values beside the nominal one (RP 4.1 §5.2.4),
    /// where the record's [`Limits`](super::Limits) do not give the same: it has none, or a
    /// class of fit, or deviations to other values. Where a limit is stated more than once, each
    /// value that is not the record's is an entry of its own, without the other limit.
    ValueRange {
        /// The lower limit, a value and no deviation.
        lower: Option<f64>,
        /// The upper limit, a value and no deviation.
        upper: Option<f64>,
    },
    /// The tolerance principle a dimension names for itself, by the name of its value (RP 4.1
    /// Table 5): `independency` or `envelope requirement`. Any other name is a label, as
    /// exporters give their records (`Linear Size.17`), and no loss.
    TolerancePrinciple(String),
    /// Another datum of the part has the same letters: a reference names one of them by
    /// [`FrameIds::datums`](super::FrameIds::datums).
    DuplicateDatumLetters {
        /// The letters both have.
        letters: String,
        /// The first `DATUM` of the part with them.
        first: u64,
    },
    /// Something else on the record that the reader has no reading for, by its entity's name
    /// (`RUNOUT_ZONE_DEFINITION`, `DIRECTED_TOLERANCE_ZONE`).
    Entity(String),
    /// The record has, or may have, more losses than are listed. The reader lists 64 of one
    /// record, and of a file as many as it has entities and 1024 more. It looks at 16 times as
    /// many list members of what records share (zones, datum systems, values); a record past
    /// that has this entry for what was not looked at.
    More,
}

/// A loss of a record that was read.
#[derive(Clone, Debug, PartialEq)]
pub struct Partial {
    /// The record's entity: the tolerance, the dimension or the `DATUM`, which may be no
    /// record's.
    pub entity: u64,
    /// What it does not hold.
    pub lost: Loss,
}

impl Read {
    /// Every loss with its entity: those of the records read, then those of the entities skipped.
    /// A file's projected zones, say, are all here, whether their tolerances were read or not. One
    /// that two tolerances share is here for each, and [`Loss::More`] stands for what is past the
    /// reader's bounds, so this is no count of the file's entities.
    pub fn losses(&self) -> impl Iterator<Item = (u64, &Loss)> {
        let partial = self.partial.iter().map(|p| (p.entity, &p.lost));
        let skipped = self
            .skipped
            .iter()
            .flat_map(|s| s.lost.iter().map(|l| (s.entity, l)));
        partial.chain(skipped)
    }
}

/// The most losses listed of one record. Records share zones, datum systems and values, so
/// without a bound a file could ask for the product of two of its counts.
const MAX_LOSSES: usize = 64;

/// How many losses a read lists beside one for each entity of the file.
const ROOM: usize = 1024;

/// How many members of the lists that records share a read looks at, for each loss it may list.
/// A drawing's tolerance has about ten: its datum system, zone and what they are made of.
const VISITS: usize = 16;

/// The most characters kept of a word or a text of the file: more than any name of RP 4.1 has.
/// Records share those too.
const MAX_TEXT: usize = 200;

/// How far a limit may be from the nominal value and its deviation, in mm or radians, to be the
/// same one written with other digits.
const ROUNDING: f64 = 1e-6;

/// What a read may still list, and still look at to find it.
#[derive(Default)]
pub(super) struct Room {
    losses: usize,
    visits: usize,
}

impl Room {
    /// The room for a file of `entities`.
    pub(super) fn new(entities: usize) -> Self {
        let losses = entities.saturating_add(ROOM);
        Self {
            losses,
            visits: losses.saturating_mul(VISITS),
        }
    }

    /// The losses `lost` of one record, or [`Loss::More`] where there is no room for them.
    fn list(&mut self, lost: Vec<Loss>) -> Vec<Loss> {
        match self.losses.checked_sub(lost.len()) {
            Some(left) => {
                self.losses = left;
                lost
            }
            None => vec![Loss::More],
        }
    }
}

/// The losses of one record, each once.
struct Lost<'a> {
    list: Vec<Loss>,
    /// How many members of shared lists the read still looks at.
    visits: &'a mut usize,
}

impl Lost<'_> {
    fn push(&mut self, loss: Loss) {
        if self.full() || self.list.contains(&loss) {
            return;
        }
        self.list.push(if self.list.len() == MAX_LOSSES {
            Loss::More
        } else {
            loss
        });
    }

    /// Whether nothing more is listed.
    fn full(&self) -> bool {
        self.list.last() == Some(&Loss::More)
    }

    /// Whether the `count` members of a list other records may share are looked at. Where they
    /// are too many for what is left of the read, [`Loss::More`] stands for them.
    fn visit(&mut self, count: usize) -> bool {
        if self.full() {
            return false;
        }
        let left = self.visits.checked_sub(count);
        match left {
            Some(left) => *self.visits = left,
            None => self.list.push(Loss::More),
        }
        left.is_some()
    }
}

fn clip(text: &str) -> String {
    text.chars().take(MAX_TEXT).collect()
}

/// The entities of RP 4.1 that are records of their own and that the reader has no reading for,
/// the most telling name of a complex instance first: a size as an angle, a size or a location
/// along a path, a location that is a datum feature or between faces turned a stated way, a size
/// another document defines, and a geometric tolerance of no [`ToleranceKind`]. The three after the
/// paths are here for their simple instances: a complex one names the dimension or the datum
/// feature it also is, and is read as that.
const UNREAD: [&str; 15] = [
    "ANGULAR_SIZE",
    "DIMENSIONAL_SIZE_WITH_PATH",
    "DIMENSIONAL_LOCATION_WITH_PATH",
    "DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE",
    "DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT",
    "EXTERNALLY_DEFINED_DIMENSION_DEFINITION",
    GROUP,
    "GEOMETRIC_TOLERANCE",
    "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE",
    "GEOMETRIC_TOLERANCE_WITH_MODIFIERS",
    "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT",
    "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT",
    "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE",
    "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE",
    MODIFIED,
];

/// A tolerance with its material condition as older protocols have it: a record without a
/// reading.
const MODIFIED: &str = "MODIFIED_GEOMETRIC_TOLERANCE";

/// One tolerance of a group of features with a datum system for each: a record without a reading.
const GROUP: &str = "GROUP_GEOMETRIC_TOLERANCE_WITH_DATUM_SYSTEM_REFERENCE";

/// The kind of `e`, where it is a record of a kind the reader has no reading for. Asked of what
/// is no dimension and no tolerance the reader reads.
pub(super) fn unread(e: &Instance) -> Option<&'static str> {
    UNREAD.into_iter().find(|n| e.has(n))
}

/// The records of a complex tolerance the reader reads or names a loss of its own for.
const TOLERANCE_RECORDS: [&str; 7] = [
    "GEOMETRIC_TOLERANCE",
    "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE",
    "GEOMETRIC_TOLERANCE_WITH_MODIFIERS",
    "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT",
    "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT",
    "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE",
    "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE",
];

/// The dimensions the reader reads or, a size as an angle, skips by its name.
const DIMENSIONS: [&str; 6] = [
    "ANGULAR_SIZE",
    "DIMENSIONAL_SIZE",
    "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE",
    "DIMENSIONAL_LOCATION",
    "DIRECTED_DIMENSIONAL_LOCATION",
    "ANGULAR_LOCATION",
];

/// The dimensions the reader has no reading for by these names ([`UNREAD`]).
const UNREAD_DIMENSIONS: [&str; 5] = [
    "DIMENSIONAL_SIZE_WITH_PATH",
    "DIMENSIONAL_LOCATION_WITH_PATH",
    "DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE",
    "DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT",
    "EXTERNALLY_DEFINED_DIMENSION_DEFINITION",
];

/// Whether `e` is a dimension, of a kind the reader reads or not.
fn is_dimension(e: &Instance) -> bool {
    let named = |n: &&str| e.has(n);
    DIMENSIONS.iter().any(named) || UNREAD_DIMENSIONS.iter().any(named)
}

/// The tolerance principles a dimension's value names (RP 4.1 Table 5).
const PRINCIPLES: [&str; 2] = ["independency", "envelope requirement"];

/// A zone projected out of the part (RP 4.1 §6.9.2.2), and its kind that starts off the part.
const PROJECTED: &str = "PROJECTED_ZONE_DEFINITION";
const PROJECTED_WITH_OFFSET: &str = "PROJECTED_ZONE_DEFINITION_WITH_OFFSET";

/// The attributes the entity `name` gives `e`: those of its record in a complex instance; in a
/// simple one, of that entity or a kind of it, all but the `inherited` ones before them.
pub(super) fn attributes<'e>(e: &'e Instance, name: &str, inherited: usize) -> &'e [Param] {
    let own = if e.is_complex() {
        e.record(name)
    } else {
        e.params().get(inherited..)
    };
    own.unwrap_or(&[])
}

/// The compartments of the datum system `e`; none for any other entity.
pub(super) fn compartments(e: &Instance) -> Option<&[Param]> {
    let system = "DATUM_SYSTEM";
    e.has(system)
        .then(|| members(attributes(e, system, 4).first()))
}

/// What the datum reference compartment or element `e` refers to, then its modifiers.
pub(super) fn reference(e: &Instance) -> &[Param] {
    attributes(e, "GENERAL_DATUM_REFERENCE", 4)
}

/// The name of a dimension's value `e`, a representation, then its items.
pub(super) fn representation(e: &Instance) -> &[Param] {
    attributes(e, "REPRESENTATION", 0)
}

/// Whether `e` is a geometric tolerance, of a kind the reader reads or not.
pub(super) fn is_tolerance(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        let n = r.name.as_str();
        TOLERANCE_RECORDS.contains(&n)
            || [MODIFIED, GROUP].contains(&n)
            || ToleranceKind::of(n).is_some()
    })
}

/// The members of a set attribute: a list's, or the one value some files write without the list
/// (RP 4.1's own examples do).
pub(super) fn members(p: Option<&Param>) -> &[Param] {
    match p {
        None | Some(Param::Unset | Param::Derived) => &[],
        Some(p) => p.as_list().unwrap_or_else(|| core::slice::from_ref(p)),
    }
}

/// The modifiers of the tolerance `e`: the first attribute of their record in a complex
/// instance, in a simple one of a kind that has them after the four every tolerance has.
pub(super) fn modifiers(e: &Instance) -> &[Param] {
    const WITH_MODIFIERS: &str = "GEOMETRIC_TOLERANCE_WITH_MODIFIERS";
    members(if e.is_complex() {
        e.record(WITH_MODIFIERS).and_then(|p| p.first())
    } else if [WITH_MODIFIERS, "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE"].contains(&e.name()) {
        e.params().get(4)
    } else {
        None
    })
}

/// The word of a tolerance's or a datum reference's modifier; none for one that is not a word.
fn word(modifier: &Param) -> Option<&str> {
    match modifier {
        Param::Typed { value, .. } => value.as_enum(),
        p => p.as_enum(),
    }
}

/// The material modifier the record holds: the first of `modifiers`.
pub(super) fn material(modifiers: &[Param]) -> Option<Material> {
    modifiers
        .iter()
        .find_map(|m| word(m).and_then(Material::of))
}

/// The name of each zone form of `ex` and of each of the dimensions' `values`, without the blanks
/// around it. Many records share one, so each is gone through once, here, and not for each.
pub(super) fn names<'a>(
    all: &InIdOrder<'a>,
    values: &BTreeMap<u64, u64>,
) -> BTreeMap<u64, &'a str> {
    let values: BTreeSet<u64> = values.values().copied().collect();
    let named = |(id, e): (u64, &'a Instance)| {
        let p = match e.record("TOLERANCE_ZONE_FORM") {
            Some(form) => form,
            None if values.contains(&id) => representation(e),
            None => return None,
        };
        Some((id, p.first()?.as_str()?.trim()))
    };
    all.iter().filter_map(named).collect()
}

/// The identification of the `DATUM` `e`, its letters or an empty text; none for any other
/// entity.
pub(super) fn identification(e: &Instance) -> Option<&str> {
    let datum = "DATUM";
    e.has(datum)
        .then(|| attributes(e, datum, 4).first()?.as_str())?
}

/// A zone form's name (RP 4.1 Table 13), without blanks around it, as the record's zone, and
/// what that leaves out. A zone between lines or surfaces is a width. A form whose
/// name is empty or `unknown` says that the zone is not known; nothing is lost by saying the
/// same. One that gives no name at all does not come here ([`Reader::form`]).
fn form(name: &str) -> (Zone, Option<Loss>) {
    const DIAMETER: [&str; 3] = [
        "cylindrical or circular",
        "within a circle",
        "within a cylinder",
    ];
    const SPHERICAL: [&str; 2] = ["spherical", "within a sphere"];
    const WIDTH: [&str; 8] = [
        "between two concentric circles",
        "between two equidistant curves",
        "between two coaxial cylinders",
        "between two equidistant surfaces",
        "between two parallel circles on a conical surface",
        "between two parallel circles of the same diameter",
        "between two equidistant complex lines or two parallel straight lines",
        "between two equidistant complex surfaces or two parallel planes",
    ];
    const TAPERED: [&str; 2] = [
        "between two non-equidistant complex lines or two non-parallel straight lines",
        "between two non-equidistant complex surfaces or two non-parallel planes",
    ];
    let is = |names: &[&str]| names.iter().any(|n| n.eq_ignore_ascii_case(name));
    if is(&DIAMETER) {
        (Zone::Diameter, None)
    } else if is(&SPHERICAL) {
        (Zone::SphericalDiameter, None)
    } else if is(&WIDTH) {
        (Zone::Width, None)
    } else if is(&TAPERED) {
        (Zone::Width, Some(Loss::NonUniformZone))
    } else if is(&["non uniform"]) {
        (Zone::Unknown, Some(Loss::NonUniformZone))
    } else if is(&["", "unknown"]) {
        (Zone::Unknown, None)
    } else {
        (Zone::Unknown, Some(Loss::ZoneForm(clip(name))))
    }
}

impl Reader<'_> {
    /// The zone of the tolerance `id`: that of its (last) `TOLERANCE_ZONE`, a width without one.
    pub(super) fn zone(&self, id: u64) -> Zone {
        self.zones
            .get(&id)
            .and_then(|z| z.last())
            .map_or(Zone::Width, |z| self.form(*z).0)
    }

    /// The form of the `TOLERANCE_ZONE` `zone`.
    fn form(&self, zone: u64) -> (Zone, Option<Loss>) {
        let name = self.form_name(zone);
        name.map_or_else(
            || (Zone::Unknown, Some(Loss::ZoneForm(String::new()))),
            form,
        )
    }

    fn form_name(&self, zone: u64) -> Option<&str> {
        let zone = zone_params(self.find(zone)?)?;
        let form = zone.get(1)?.as_ref_id()?;
        self.find(form)?.record("TOLERANCE_ZONE_FORM")?;
        self.names.get(&form).copied()
    }

    /// A length in mm; none for what is not one.
    fn length(&self, p: Option<&Param>) -> Option<f64> {
        let (v, _, is_angle) = self.measure(p?.as_ref_id()?).ok()?;
        (v.is_finite() && !is_angle).then_some(v)
    }

    /// What the file says of the entity `id`, a tolerance or a dimension, that its record does
    /// not hold; nothing for any other entity. At most `visits` members of shared lists are
    /// looked at for it.
    fn losses(&self, id: u64, visits: &mut usize) -> Vec<Loss> {
        let mut lost = Lost {
            list: Vec::new(),
            visits,
        };
        if let Some(e) = self.find(id) {
            if is_tolerance(e) {
                self.tolerance_losses(id, e, &mut lost);
            } else if is_dimension(e) {
                self.dimension_losses(id, e, &mut lost);
            }
        }
        lost.list
    }

    /// [`Reader::losses`], as long as `room` for them is left in the read.
    pub(super) fn losses_within(&self, id: u64, room: &mut Room) -> Vec<Loss> {
        let lost = self.losses(id, &mut room.visits);
        room.list(lost)
    }

    /// The datums of a part with the letters of one before them, as long as `room` for them is
    /// left in the read.
    pub(super) fn duplicate_letters(&self, room: &mut Room) -> Vec<Partial> {
        let mut first: BTreeMap<(Option<u64>, &str), u64> = BTreeMap::new();
        let mut out = Vec::new();
        for (id, e) in self.all.iter() {
            let Some(letters) = identification(e).filter(|s| !s.is_empty()) else {
                continue;
            };
            let first = *first.entry((self.shape(id), letters)).or_insert(id);
            if first != id {
                let lost = room.list(vec![Loss::DuplicateDatumLetters {
                    letters: clip(letters),
                    first,
                }]);
                out.extend(lost.into_iter().map(|lost| Partial { entity: id, lost }));
            }
        }
        out
    }

    fn tolerance_losses(&self, id: u64, e: &Instance, lost: &mut Lost) {
        let held = material(modifiers(e));
        for m in modifiers(e) {
            let word = word(m).unwrap_or("");
            if held.is_none() || Material::of(word) != held {
                lost.push(Loss::Modifier(clip(word)));
            }
            if lost.full() {
                return;
            }
        }
        for r in e.records() {
            // A record's own attributes: all it has in a complex instance, in a simple one what
            // comes after the `inherited`.
            let own = |inherited: usize| {
                let first = if e.is_complex() { 0 } else { inherited };
                r.params.get(first..).unwrap_or(&[])
            };
            match r.name.as_str() {
                "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT" => {
                    let area = e.record("GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT");
                    lost.push(self.unit_basis(own(4).first(), area));
                }
                "GEOMETRIC_TOLERANCE_WITH_DEFINED_AREA_UNIT" => {
                    // A complex instance's size is in the record above, which names both.
                    if !e.has("GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT") {
                        let size = own(4).first().filter(|_| !e.is_complex());
                        lost.push(self.unit_basis(size, Some(own(5))));
                    }
                }
                "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE" => lost.push(Loss::Disposition {
                    displacement_mm: self.length(own(4).first()),
                }),
                "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE" => {
                    lost.push(Loss::MaximumTolerance {
                        value_mm: self.length(own(5).first()),
                    });
                }
                n if TOLERANCE_RECORDS.contains(&n) || ToleranceKind::of(n).is_some() => {}
                // A simple instance is skipped by this name.
                MODIFIED | GROUP if !e.is_complex() => {}
                n => lost.push(Loss::Entity(clip(n))),
            }
        }
        self.datum_losses(e, lost);
        self.zone_losses(id, lost);
        let toleranced = e
            .record("GEOMETRIC_TOLERANCE")
            .unwrap_or_else(|| e.params())
            .get(3)
            .and_then(Param::as_ref_id);
        if let Some(aspect) = toleranced {
            self.plane_losses(aspect, lost);
        }
    }

    fn unit_basis(&self, size: Option<&Param>, area: Option<&[Param]>) -> Loss {
        Loss::UnitBasis {
            size_mm: self.length(size),
            area: area.map(|a| clip(a.first().and_then(Param::as_enum).unwrap_or(""))),
            second_mm: self.length(area.and_then(|a| a.get(1))),
        }
    }

    /// The modifiers of the datum references of the tolerance `e`.
    fn datum_losses(&self, e: &Instance, lost: &mut Lost) {
        let entity = |r: &Param| self.find(r.as_ref_id()?);
        for system in members(Self::systems(e)).iter().filter_map(entity) {
            let Some(compartments) = compartments(system) else {
                continue;
            };
            if !lost.visit(compartments.len()) {
                return;
            }
            for c in compartments.iter().filter_map(entity) {
                self.reference_losses(c, lost);
                if let Some(Param::Typed { name, value }) = reference(c).first()
                    && name == "COMMON_DATUM_LIST"
                {
                    let elements = members(Some(&**value));
                    if !lost.visit(elements.len()) {
                        return;
                    }
                    for element in elements.iter().filter_map(entity) {
                        self.reference_losses(element, lost);
                    }
                }
                if lost.full() {
                    return;
                }
            }
        }
    }

    /// The modifiers of one datum reference compartment or element.
    fn reference_losses(&self, e: &Instance, lost: &mut Lost) {
        let reference = reference(e);
        let modifiers = members(reference.get(1));
        if modifiers.is_empty() || !lost.visit(modifiers.len()) {
            return;
        }
        // A reference that is not read holds none of them.
        let held = self.referred(e).and_then(|_| material(modifiers));
        let letters = reference
            .first()
            .and_then(Param::as_ref_id)
            .and_then(|d| self.datum_letters(d))
            .map_or_else(String::new, clip);
        for m in modifiers {
            let valued = m.as_ref_id().and_then(|m| self.find(m));
            let (word, value_mm) = match valued {
                Some(v) => (
                    v.params().first().and_then(Param::as_enum),
                    self.length(v.params().get(1)),
                ),
                None => (word(m), None),
            };
            let word = word.unwrap_or("");
            if valued.is_some() || held.is_none() || Material::of(word) != held {
                lost.push(Loss::DatumModifier {
                    letters: letters.clone(),
                    word: clip(word),
                    value_mm,
                });
            }
            if lost.full() {
                return;
            }
        }
    }

    /// What the zones of the tolerance `id` say beyond [`Reader::zone`].
    fn zone_losses(&self, id: u64, lost: &mut Lost) {
        let held = self.zone(id);
        for &zone in self.zones.get(&id).map_or(&[][..], Vec::as_slice) {
            let (shape, loss) = self.form(zone);
            match loss {
                Some(loss) => lost.push(loss),
                None if shape != held => {
                    lost.push(Loss::ZoneForm(clip(self.form_name(zone).unwrap_or(""))));
                }
                None => {}
            }
            let records = self.find(zone).map_or(&[][..], Instance::records);
            let definitions = self.definitions.get(&zone).map_or(&[][..], Vec::as_slice);
            if !lost.visit(records.len() + definitions.len()) {
                return;
            }
            for r in records {
                if !matches!(r.name.as_str(), "TOLERANCE_ZONE" | "SHAPE_ASPECT") {
                    lost.push(Loss::Entity(clip(&r.name)));
                }
            }
            for &definition in definitions {
                let Some(d) = self.find(definition) else {
                    continue;
                };
                if !lost.visit(d.records().len()) {
                    return;
                }
                for r in d.records() {
                    match r.name.as_str() {
                        PROJECTED | PROJECTED_WITH_OFFSET => {
                            // A complex instance has the length in the first of the two.
                            if r.name == PROJECTED || !d.has(PROJECTED) {
                                let length = if d.is_complex() { 1 } else { 3 };
                                lost.push(Loss::ProjectedZone {
                                    definition,
                                    length_mm: self.length(r.params.get(length)),
                                });
                            }
                            if r.name == PROJECTED_WITH_OFFSET {
                                lost.push(Loss::Entity(r.name.clone()));
                            }
                        }
                        "NON_UNIFORM_ZONE_DEFINITION" => lost.push(Loss::NonUniformZone),
                        // The kind of definition is in another record.
                        "TOLERANCE_ZONE_DEFINITION" if d.is_complex() => {}
                        name => lost.push(Loss::Entity(clip(name))),
                    }
                }
                if lost.full() {
                    return;
                }
            }
            self.plane_losses(zone, lost);
            if lost.full() {
                return;
            }
        }
    }

    /// The affected planes related to `aspect`, a zone or a toleranced feature.
    fn plane_losses(&self, aspect: u64, lost: &mut Lost) {
        let planes = self.planes.get(&aspect).map_or(&[][..], Vec::as_slice);
        if !lost.visit(planes.len()) {
            return;
        }
        for &plane in planes {
            lost.push(Loss::AffectedPlane { aspect: plane });
            if lost.full() {
                return;
            }
        }
    }

    /// What the dimension `id`'s value says beyond the nominal value and the qualifier.
    fn dimension_losses(&self, id: u64, e: &Instance, lost: &mut Lost) {
        for r in e.records() {
            let n = r.name.as_str();
            let read = DIMENSIONS.contains(&n)
                || COMPOSITES.contains(&n)
                || ["SHAPE_ASPECT", "SHAPE_ASPECT_RELATIONSHIP"].contains(&n);
            // A simple instance's one record is its kind, which is read or skipped by name.
            if e.is_complex() && !read {
                lost.push(Loss::Entity(clip(n)));
            }
        }
        let Some((value, rep)) = self.values.get(&id).and_then(|v| Some((v, self.find(*v)?)))
        else {
            return;
        };
        if let Some(name) = self.names.get(value)
            && let Some(principle) = PRINCIPLES.iter().find(|p| p.eq_ignore_ascii_case(name))
        {
            lost.push(Loss::TolerancePrinciple((*principle).to_owned()));
        }
        let items = members(representation(rep).get(1));
        if !lost.visit(items.len()) {
            return;
        }
        let held = self.qualifier(items);
        let (mut nominal, mut lower, mut upper) = (None, Vec::new(), Vec::new());
        for item in items.iter().filter_map(Param::as_ref_id) {
            let Some(x) = self.find(item) else {
                continue;
            };
            if let Some(note) = note(x) {
                if held.is_none() || Qualifier::of(note) != held {
                    lost.push(Loss::DimensionNote(clip(note)));
                }
            } else if x.has("COMPOUND_REPRESENTATION_ITEM") {
                self.compound_losses(x, lost);
            } else {
                match self.measure(item) {
                    Ok((v, "nominal value", angle)) => {
                        nominal = Some((v, angle));
                        self.qualifier_losses(x, lost);
                    }
                    Ok((v, "lower limit", angle)) => lower.push((v, angle)),
                    Ok((v, "upper limit", angle)) => upper.push((v, angle)),
                    _ => lost.push(Loss::Entity(clip(x.name()))),
                }
            }
            if lost.full() {
                return;
            }
        }
        self.range_losses(id, nominal, &lower, &upper, lost);
    }

    /// The limits the dimension `id` states as values, each with whether it is a plane angle, that
    /// its deviations from `nominal` do not give: the range whole where it states one of each at
    /// most, else each such value, whatever their order.
    fn range_losses(
        &self,
        id: u64,
        nominal: Option<(f64, bool)>,
        lower: &[(f64, bool)],
        upper: &[(f64, bool)],
        lost: &mut Lost,
    ) {
        if lower.is_empty() && upper.is_empty() {
            return;
        }
        let (low, high) = match self.limits(id) {
            Ok(Some(FileLimits::Deviations { upper, lower })) => (Some(lower), Some(upper)),
            _ => (None, None),
        };
        let given = |(v, angle): (f64, bool), deviation: Option<(f64, bool)>| {
            nominal.zip(deviation).is_some_and(|(n, d)| {
                n.1 == angle && d.1 == angle && (v - (n.0 + d.0)).abs() <= ROUNDING
            })
        };
        let finite = |v: &(f64, bool)| Some(v.0).filter(|v| v.is_finite());
        if lower.len() <= 1 && upper.len() <= 1 {
            if !lower.iter().all(|&v| given(v, low)) || !upper.iter().all(|&v| given(v, high)) {
                lost.push(Loss::ValueRange {
                    lower: lower.first().and_then(finite),
                    upper: upper.first().and_then(finite),
                });
            }
            return;
        }
        for v in lower.iter().filter(|&&v| !given(v, low)) {
            lost.push(Loss::ValueRange {
                lower: finite(v),
                upper: None,
            });
        }
        for v in upper.iter().filter(|&&v| !given(v, high)) {
            lost.push(Loss::ValueRange {
                lower: None,
                upper: finite(v),
            });
        }
    }

    /// The notes a `COMPOUND_REPRESENTATION_ITEM` groups (RP 4.1 §5.3, type 2 modifiers).
    fn compound_losses(&self, compound: &Instance, lost: &mut Lost) {
        let element = match attributes(compound, "COMPOUND_REPRESENTATION_ITEM", 1).first() {
            Some(Param::Typed { value, .. }) => Some(&**value),
            p => p,
        };
        let grouped = members(element);
        if !lost.visit(grouped.len()) {
            return;
        }
        for x in grouped.iter().filter_map(|m| self.find(m.as_ref_id()?)) {
            lost.push(match note(x) {
                Some(note) => Loss::DimensionNote(clip(note)),
                None => Loss::Entity(clip(x.name())),
            });
            if lost.full() {
                return;
            }
        }
    }

    /// The qualifiers of a nominal value (RP 4.1 §5.2.2). How many digits it is shown with is no
    /// loss of the value.
    fn qualifier_losses(&self, value: &Instance, lost: &mut Lost) {
        let qualifiers = members(
            value
                .record("QUALIFIED_REPRESENTATION_ITEM")
                .and_then(|p| p.first()),
        );
        if !lost.visit(qualifiers.len()) {
            return;
        }
        for q in qualifiers.iter().filter_map(|q| self.find(q.as_ref_id()?)) {
            lost.push(match q.name() {
                "TYPE_QUALIFIER" => {
                    let name = q.params().first().and_then(Param::as_str);
                    Loss::ValueQualifier(clip(name.unwrap_or("")))
                }
                "PRECISION_QUALIFIER" | "VALUE_FORMAT_TYPE_QUALIFIER" => continue,
                other => Loss::Entity(clip(other)),
            });
            if lost.full() {
                return;
            }
        }
    }

    /// The qualifier the record holds of a dimension's value items: the last.
    pub(super) fn qualifier(&self, items: &[Param]) -> Option<Qualifier> {
        items
            .iter()
            .rev()
            .filter_map(|i| self.find(i.as_ref_id()?))
            .find_map(|x| Qualifier::of(note(x)?))
    }
}

/// The text of a `DESCRIPTIVE_REPRESENTATION_ITEM`; none for any other item.
fn note(item: &Instance) -> Option<&str> {
    let kind = "DESCRIPTIVE_REPRESENTATION_ITEM";
    let text = || attributes(item, kind, 1).first()?.as_str();
    item.has(kind).then(|| text().unwrap_or(""))
}

/// A `TOLERANCE_ZONE`'s own attributes, its tolerances and its form, whether the zone is that or
/// a kind of it (`DIRECTED_TOLERANCE_ZONE`), simple or complex; none for any other entity.
pub(super) fn zone_params(e: &Instance) -> Option<&[Param]> {
    /// The tolerance zone and its kinds.
    const ZONES: [&str; 4] = [
        "TOLERANCE_ZONE",
        "TOLERANCE_ZONE_WITH_DATUM",
        "DIRECTED_TOLERANCE_ZONE",
        "ORIENTED_TOLERANCE_ZONE",
    ];
    if e.is_complex() {
        e.record("TOLERANCE_ZONE")
    } else if ZONES.contains(&e.name()) {
        // After the shape aspect's four.
        e.params().get(4..)
    } else {
        None
    }
}

/// The tolerance zone `e` defines something of (`PROJECTED_ZONE_DEFINITION`); none for any other
/// entity.
pub(super) fn defined_zone(e: &Instance) -> Option<u64> {
    let defines = |n: &str| {
        n.strip_suffix("_WITH_OFFSET")
            .unwrap_or(n)
            .ends_with("_ZONE_DEFINITION")
    };
    if !e.records().iter().any(|r| defines(&r.name)) {
        return None;
    }
    e.record("TOLERANCE_ZONE_DEFINITION")
        .unwrap_or_else(|| e.params())
        .first()?
        .as_ref_id()
}

/// Whether a `SHAPE_ASPECT_RELATIONSHIP` of the attributes `p` relates a tolerance zone or a
/// toleranced feature to a plane it lies by (RP 4.1 §6.9.2.1): its description says so, or its
/// name.
pub(super) fn affected_plane(p: &[Param]) -> bool {
    p.iter().take(2).any(|x| {
        x.as_str()
            .is_some_and(|s| s.trim().eq_ignore_ascii_case("affected plane association"))
    })
}

/// The notes and the drawn callouts of the file, one entry for each of the two that it has.
pub(super) fn notes_and_callouts(all: &InIdOrder<'_>) -> Vec<Skipped> {
    let (mut notes, mut callouts) = ((0, 0), (0, 0));
    let count = |(first, n): &mut (u64, usize), id| {
        if *n == 0 {
            *first = id;
        }
        *n += 1;
    };
    for (id, e) in all.iter() {
        let note = e
            .record("PROPERTY_DEFINITION")
            .and_then(|p| p.first())
            .and_then(Param::as_str)
            .is_some_and(|n| n.trim().eq_ignore_ascii_case("semantic text"));
        if note {
            count(&mut notes, id);
        } else if e.records().iter().any(|r| r.name.ends_with("_CALLOUT")) {
            count(&mut callouts, id);
        }
    }
    let entry = |entity, why| Skipped {
        entity,
        why,
        lost: Vec::new(),
    };
    [
        (notes.1 > 0).then(|| entry(notes.0, Skip::Notes(notes.1))),
        (callouts.1 > 0).then(|| entry(callouts.0, Skip::Callouts(callouts.1))),
    ]
    .into_iter()
    .flatten()
    .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Many records share a value whose label may be long: reading the value takes the label
    /// from the file and no copy of it.
    #[test]
    fn the_label_of_a_value_is_the_files_own_text() {
        let file = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#2=(LENGTH_MEASURE_WITH_UNIT()MEASURE_WITH_UNIT(LENGTH_MEASURE(25.),#1)\
REPRESENTATION_ITEM('projected length'));
ENDSEC;
END-ISO-10303-21;
";
        let ex = scx_p21::parse(file).unwrap().exchange;
        let text = ex.get(2).unwrap().record("REPRESENTATION_ITEM").unwrap()[0]
            .as_str()
            .unwrap();
        let (value, label, is_angle) = Reader::new(&ex).measure(2).unwrap();
        assert_eq!((value, label.len(), is_angle), (25.0, text.len(), false));
        assert_eq!(label.as_ptr(), text.as_ptr());
    }

    /// Many dimensions share a fit whose class may be long: comparing their limits takes the
    /// class from the file and no copy of it.
    #[test]
    fn the_class_of_a_fit_is_the_files_own_text() {
        let file = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=LIMITS_AND_FITS('H','hole','7','');
#2=PLUS_MINUS_TOLERANCE(#1,#3);
#3=DIMENSIONAL_SIZE(#4,'diameter');
#4=SHAPE_ASPECT('',$,$,.T.);
ENDSEC;
END-ISO-10303-21;
";
        let ex = scx_p21::parse(file).unwrap().exchange;
        let text = |k: usize| ex.get(1).unwrap().params()[k].as_str().unwrap();
        let Ok(Some(FileLimits::Fit { deviation, grade })) = Reader::new(&ex).limits(3) else {
            panic!("the fit is not read");
        };
        assert_eq!((deviation, grade), ("H", "7"));
        assert_eq!(deviation.as_ptr(), text(0).as_ptr());
        assert_eq!(grade.as_ptr(), text(2).as_ptr());
    }

    /// The reader finds what [`Exchange::get`](scx_p21::Exchange::get) finds, in one DATA section
    /// and in several: the first definition of an id, and none of one that is not there.
    #[test]
    fn an_entity_is_found_as_the_exchange_finds_it() {
        let point = |id: u64, x: usize| format!("#{id}=CARTESIAN_POINT('',({x}.,0.,0.));");
        let sections: [&[&[u64]]; 3] = [&[], &[&[2, 5, 9]], &[&[5, 9], &[], &[2, 5], &[12, 9]]];
        for ids in sections {
            let section = |(k, ids): (usize, &&[u64])| {
                let points: Vec<_> = ids.iter().map(|&id| point(id, k)).collect();
                format!("DATA;\n{}\nENDSEC;\n", points.join("\n"))
            };
            let data: Vec<_> = ids.iter().enumerate().map(section).collect();
            let file = format!(
                "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
{}END-ISO-10303-21;
",
                data.concat()
            );
            let ex = scx_p21::parse(&file).unwrap().exchange;
            assert_eq!(ex.sections.len(), ids.len());
            let reader = Reader::new(&ex);
            for id in 0..14 {
                let (found, want) = (reader.find(id), ex.get(id));
                assert_eq!(found, want, "#{id} of {ids:?}");
                assert_eq!(want.is_some(), ids.iter().any(|s| s.contains(&id)));
            }
        }
    }
}
