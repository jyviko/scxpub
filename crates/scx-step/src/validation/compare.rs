// Written for solidcorex. Apache-2.0.
//! The comparison of what a file's validation properties state with what was built from it
//! ([`compare`]), with an answer for every value, the ones that could not be checked too.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::Exchange;
use scx_p21::exchange::Param;

use super::assembly::{self, Placed};
use super::outcome::{Answer, Kind, On, Outcome, Report, Value, Why};
use super::{
    Judged, Measured, NAME, PartBodies, Property, Quantity, Scales, Totals, Unread, Walk,
    is_definition, judged, judged_of_part, properties, quantity, shape_of, solid, totals,
};
use crate::products::ProductTree;

/// What the caller built from a file, for [`compare`].
#[derive(Clone, Copy, Debug)]
pub struct Found<'a> {
    /// The parts, as for [`check`](super::check).
    parts: &'a [PartBodies],
    /// The bodies measured in their part's coordinates, as for [`check`](super::check).
    measured: &'a BTreeMap<usize, Measured>,
    /// Where the parts are.
    tree: Option<&'a ProductTree>,
}

impl<'a> Found<'a> {
    /// The parts the caller read, and what it measured of the bodies it built of them
    /// ([`needed`] says which bodies that needs).
    #[must_use]
    pub const fn new(parts: &'a [PartBodies], measured: &'a BTreeMap<usize, Measured>) -> Self {
        Self {
            parts,
            measured,
            tree: None,
        }
    }

    /// And where they are: the file's product tree as it was read
    /// ([`Imported::products`](crate::Imported::products)). Without it no value of an assembly or
    /// of a placed part is checked.
    #[must_use]
    pub const fn placed_by(mut self, tree: &'a ProductTree) -> Self {
        self.tree = Some(tree);
        self
    }
}

impl Quantity {
    /// Which value it is, and the value.
    const fn value(self) -> (Kind, Value) {
        match self {
            Self::Volume(v) => (Kind::Volume, Value::Number(v)),
            Self::Area(a) => (Kind::Area, Value::Number(a)),
            Self::WettedArea(a) => (Kind::WettedArea, Value::Number(a)),
            Self::SheetArea(a) => (Kind::SheetArea, Value::Number(a)),
            Self::Centre(c) => (Kind::Centre, Value::Point(c)),
            Self::SheetCentre(c) => (Kind::SheetCentre, Value::Point(c)),
        }
    }
}

/// An item as something has it: of what, in which representation, whose context has the units
/// of its points, and the item. What several properties have in common is answered for once.
type Shared = (On, Option<u64>, u64);

/// The answers so far, and what they were made from.
struct Comparison<'a> {
    ex: &'a Exchange,
    /// The first of the caller's parts for each definition.
    parts: BTreeMap<u64, &'a PartBodies>,
    measured: &'a BTreeMap<usize, Measured>,
    placed: Option<Placed<'a>>,
    /// The names of the parts and occurrences answered for.
    names: BTreeMap<u64, Arc<str>>,
    /// The totals of each definition's own solids (`false`) and sheets.
    own: BTreeMap<(u64, bool), Totals>,
    /// Those of all in and below each instance.
    below: BTreeMap<bool, Vec<Totals>>,
    scales: Scales,
    answers: Vec<Answer>,
}

impl<'a> Comparison<'a> {
    /// Adds the answer for a value the item of `by` states, or its property as a whole.
    fn answer(
        &mut self,
        on: On,
        kind: Kind,
        by: Option<(&Property<'_>, Option<u64>)>,
        outcome: Outcome,
    ) {
        let name = match on {
            On::Part(id) | On::Occurrence(id) => {
                Arc::clone(self.names.entry(id).or_insert_with(|| {
                    let part = self.parts.get(&id).map(|p| p.name.as_str());
                    let name = part.or_else(|| self.placed.as_ref()?.name(id));
                    Arc::from(name.unwrap_or_default().trim())
                }))
            }
            On::Other(_) => Arc::default(),
        };
        self.answers.push(Answer {
            on,
            name,
            kind,
            property: by.map(|b| b.0.id),
            representation: by.and_then(|b| b.0.representation),
            item: by.and_then(|b| b.1),
            outcome,
        });
    }

    /// The totals of definition `#definition`'s own solids, or sheets.
    fn own(&mut self, definition: u64, sheets: bool) -> Totals {
        let Some(&part) = self.parts.get(&definition) else {
            return Totals::Unknown(Why::NotRead);
        };
        let (ex, measured) = (self.ex, self.measured);
        *self
            .own
            .entry((definition, sheets))
            .or_insert_with(|| totals(ex, part, sheets, measured))
    }

    /// The totals of the solids, or sheets, that occurrence `#occurrence` places.
    fn placed(&mut self, occurrence: u64, sheets: bool) -> Totals {
        let Some(placed) = self.placed.take() else {
            return Totals::Unknown(Why::NotRead);
        };
        if !self.below.contains_key(&sheets) {
            let sums = placed.sums(|definition| self.own(definition, sheets));
            self.below.insert(sheets, sums);
        }
        let sums = self.below.get(&sheets).map_or(&[][..], Vec::as_slice);
        let total = placed.of_occurrence(occurrence, sums);
        self.placed = Some(placed);
        total
    }

    /// The outcome for a figure of a geometric property that reads.
    fn figure(&mut self, on: On, quantity: Quantity) -> Judged {
        match on {
            On::Part(definition) => {
                if self.parts.get(&definition).is_some_and(|p| p.assembly) {
                    return Judged::Skipped(Why::Assembly);
                }
                judged_of_part(quantity, |sheets| self.own(definition, sheets))
            }
            On::Occurrence(occurrence) => {
                judged(quantity, &self.placed(occurrence, quantity.of_sheets()))
            }
            On::Other(_) => Judged::Skipped(Why::NotOfAPart),
        }
    }

    /// What item `#item` of a geometric property says of `on`.
    fn geometric(
        &mut self,
        on: On,
        property: &Property<'a>,
        item: u64,
    ) -> Result<(Kind, Judged), Unread<'a>> {
        let q = quantity(self.ex, item, property.length, &mut self.scales)?;
        Ok((q.value().0, self.figure(on, q)))
    }

    /// What item `#item` of an assembly's property says of `on`.
    fn structural(
        &self,
        on: On,
        property: &Property<'a>,
        item: u64,
    ) -> Result<(Kind, Judged), Unread<'a>> {
        let stated = assembly::stated(self.ex, item, property)?;
        let judged = match (on, &self.placed) {
            (On::Part(definition), Some(placed)) => placed.judged(definition, stated),
            (On::Part(_), None) => Judged::Skipped(Why::NotRead),
            _ => Judged::Skipped(Why::NotOfAPart),
        };
        Ok((stated.kind(), judged))
    }

    /// The answers for what `property` states, of an assembly (`structure`) or of geometry.
    fn property(
        &mut self,
        property: &Property<'a>,
        structure: bool,
        seen: &mut BTreeSet<Shared>,
        walk: &mut Walk,
    ) {
        // An assembly's number of children is a property of its definition, not of its shape.
        let of = |of| {
            let itself = structure && is_definition(self.ex, of);
            itself
                .then_some(On::Part(of))
                .or_else(|| shape_of(self.ex, of))
        };
        let on = property.of.and_then(of).unwrap_or(On::Other(property.of));
        let unreadable = Outcome::NotChecked {
            why: Why::Unreadable {
                entity: property.representation.unwrap_or(property.id),
            },
        };
        let Some(items) = property.items else {
            self.answer(on, Kind::Other, Some((property, None)), unreadable);
            return;
        };
        // The values of names this crate does not compare are said once for each name, and a
        // cloud of sampling points, which has a point per item, once.
        let unsupported = Outcome::NotChecked {
            why: Why::Unsupported,
        };
        if property.is_cloud() {
            self.answer(on, Kind::Other, Some((property, None)), unsupported);
            return;
        }
        let mut names: BTreeSet<&str> = BTreeSet::new();
        let mut all_refer = true;
        for item in items {
            if !walk.step() {
                return;
            }
            let Some(item) = item.as_ref_id() else {
                // The representation lists something that is no item: said once for it.
                if all_refer {
                    self.answer(on, Kind::Other, Some((property, None)), unreadable);
                }
                all_refer = false;
                continue;
            };
            if !seen.insert((on, property.representation, item)) {
                continue;
            }
            let read = if structure {
                self.structural(on, property, item)
            } else {
                self.geometric(on, property, item)
            };
            let (kind, outcome) = match read {
                Ok((kind, Judged::Matches)) => (kind, Outcome::Matches),
                Ok((kind, Judged::Off { stated, found })) => {
                    (kind, Outcome::Differs { stated, found })
                }
                Ok((kind, Judged::Skipped(why))) => (kind, Outcome::NotChecked { why }),
                Err(Unread::Name(name)) => {
                    if !names.insert(name) {
                        continue;
                    }
                    (Kind::Other, unsupported)
                }
                Err(Unread::Value(kind)) => {
                    let why = Why::Unreadable { entity: item };
                    (kind, Outcome::NotChecked { why })
                }
                Err(Unread::Unit(kind, unit)) => {
                    let unit = if kind.is_point() {
                        property.context
                    } else {
                        unit
                    };
                    let why = Why::Unit { unit };
                    (kind, Outcome::NotChecked { why })
                }
            };
            self.answer(on, kind, Some((property, Some(item))), outcome);
        }
    }

    /// An answer for each value the practice has every file state and this file does not: of a
    /// part (section 4.5's "important agreement") its solids' volume, area and centre and its
    /// surface models' area and centre; of an assembly (section 7) its number of children and
    /// its notional solids centroid.
    fn not_stated(&mut self) {
        let mut stated: BTreeSet<(On, Kind)> = BTreeSet::new();
        for a in &self.answers {
            // A wetted area stands for the surface area (the practice's figure 21).
            let kind = match a.kind {
                Kind::WettedArea => Kind::Area,
                kind => kind,
            };
            stated.insert((a.on, kind));
        }
        let mut wanted: Vec<(u64, &[Kind])> = Vec::new();
        for (&definition, part) in &self.parts {
            if part.assembly {
                continue;
            }
            if part.items.iter().any(|i| solid(self.ex, i.item)) {
                wanted.push((definition, &[Kind::Volume, Kind::Area, Kind::Centre]));
            }
            if part.items.iter().any(|i| !solid(self.ex, i.item)) {
                wanted.push((definition, &[Kind::SheetArea, Kind::SheetCentre]));
            }
        }
        for definition in self.placed.iter().flat_map(Placed::assemblies) {
            wanted.push((definition, &[Kind::Children, Kind::NotionalCentre]));
        }
        for (definition, kinds) in wanted {
            let on = On::Part(definition);
            for &kind in kinds {
                if !stated.contains(&(on, kind)) {
                    self.answer(on, kind, None, Outcome::NotStated);
                }
            }
        }
    }
}

/// The name the file gives unit `#id`, or else the first unit it is derived from that has one: a
/// `CONVERSION_BASED_UNIT`'s or a `CONTEXT_DEPENDENT_UNIT`'s (for a message about
/// [`Why::Unit`]). `None` when there is none. It goes through the unit's elements, of which a
/// file can have many: ask once for each unit, not for each value.
#[must_use]
pub fn unit_name(ex: &Exchange, id: u64) -> Option<&str> {
    let own = |id: u64| {
        let e = ex.get(id)?;
        ["CONVERSION_BASED_UNIT", "CONTEXT_DEPENDENT_UNIT"]
            .into_iter()
            .find_map(|n| e.record(n)?.iter().find_map(Param::as_str))
    };
    own(id).or_else(|| {
        super::elements(ex, id)?
            .iter()
            .filter_map(|x| {
                let element = ex.get(x.as_ref_id()?)?;
                element.record("DERIVED_UNIT_ELEMENT")?.first()?.as_ref_id()
            })
            .find_map(own)
    })
}

/// The bodies [`compare`] needs measured, in index order: those of the parts `ex` has a geometric
/// validation property of, whatever is in it, and with `tree` those of the parts in and below
/// each occurrence it has one of. `parts` and `tree` are what [`Found`] is given.
/// ([`covered`](super::covered) says which [`check`](super::check) needs, by the figures
/// [`read`](super::read) gives.)
#[must_use]
pub fn needed(ex: &Exchange, parts: &[PartBodies], tree: Option<&ProductTree>) -> Vec<usize> {
    let (mut definitions, mut occurrences) = (BTreeSet::new(), Vec::new());
    for property in properties(ex, NAME) {
        match property.of.and_then(|of| shape_of(ex, of)) {
            Some(On::Part(definition)) => {
                definitions.insert(definition);
            }
            Some(On::Occurrence(occurrence)) => occurrences.push(occurrence),
            _ => {}
        }
    }
    let parts = first_of_each(parts);
    // An assembly's own bodies are only looked at where an occurrence places it.
    definitions.retain(|d| parts.get(d).is_some_and(|p| !p.assembly));
    if let Some(tree) = tree.filter(|_| !occurrences.is_empty()) {
        definitions.extend(Placed::new(ex, tree).below(&occurrences));
    }
    let bodies: BTreeSet<usize> = definitions
        .iter()
        .filter_map(|d| parts.get(d))
        .flat_map(|p| p.items.iter().filter_map(|i| i.body))
        .collect();
    bodies.into_iter().collect()
}

/// The first of `parts` that is each definition.
fn first_of_each(parts: &[PartBodies]) -> BTreeMap<u64, &PartBodies> {
    let mut out = BTreeMap::new();
    for part in parts {
        out.entry(part.definition).or_insert(part);
    }
    out
}

/// What `ex`'s validation properties, geometric and of assemblies, state against what was built
/// from it: an [`Answer`] for each value, so that a value that was not checked (in a unit this
/// reader cannot size, of a body that did not come in, of a name this crate does not compare) is
/// told from one that is right. Two kinds of value have one answer together: a cloud of sampling
/// points, and the values of one representation that share a name this crate does not compare.
///
/// The parts, the totals and the limits of the geometric ones are [`check`](super::check)'s, and
/// what `check` passes over in silence is an answer here. A measure in a unit whose size the file
/// does not state (a `CONTEXT_DEPENDENT_UNIT`), or a centre in a context of such a length, is
/// [`Outcome::NotChecked`]. The two can differ on an item that several representations of a part
/// list: it has an answer here for each, in that one's units, and `check` takes it once, from the
/// first that gives it a size.
///
/// With the caller's placements ([`Found::placed_by`]) these are compared too:
/// - an assembly's number of children, which must be the same;
/// - its notional solids centroid, to 0.0001 mm (the practice's section 4.13.3) and one part in
///   a million of its distance from the assembly's origin, for the digits a file writes;
/// - the figures of a placed part: those of all it places, in the assembly's coordinates, to a
///   part's limits.
///
/// A file whose properties list more than four times as many items as it has entities is compared
/// to there: the last answer is then a [`Why::TooMany`] of the file, and no value is said not to
/// be stated.
#[must_use]
pub fn compare(ex: &Exchange, found: &Found<'_>) -> Report {
    let mut c = Comparison {
        ex,
        parts: first_of_each(found.parts),
        measured: found.measured,
        placed: found.tree.map(|tree| Placed::new(ex, tree)),
        names: BTreeMap::new(),
        own: BTreeMap::new(),
        below: BTreeMap::new(),
        scales: Scales::new(),
        answers: Vec::new(),
    };
    let mut walk = Walk::new(ex);
    for (name, structure) in [(NAME, false), (assembly::NAME, true)] {
        let mut seen = BTreeSet::new();
        for property in properties(ex, name) {
            c.property(&property, structure, &mut seen, &mut walk);
            if walk.over() {
                break;
            }
        }
    }
    if walk.over() {
        let why = Why::TooMany;
        let outcome = Outcome::NotChecked { why };
        c.answer(On::Other(None), Kind::Other, None, outcome);
    } else {
        // Cut off, the walk may not have come to where a value is stated.
        c.not_stated();
    }
    Report { answers: c.answers }
}
