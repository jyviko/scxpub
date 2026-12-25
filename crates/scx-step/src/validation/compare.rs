// Written for solidcorex. Apache-2.0.
//! The comparison of what a file's validation properties state with what was built from it
//! ([`compare`]), with an answer for every value, the ones that could not be checked too.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::Exchange;

use super::outcome::{Answer, Kind, On, Outcome, Report, Value, Why};
use super::{
    Judged, Measured, NAME, PartBodies, Property, Quantity, Scales, Totals, Unread, Walk, judged,
    part, properties, quantity, solid, totals,
};

/// What the caller built from a file, for [`compare`].
#[derive(Clone, Copy, Debug)]
pub struct Found<'a> {
    /// The parts, as for [`check`](super::check).
    parts: &'a [PartBodies],
    /// The bodies measured in their part's coordinates, as for [`check`](super::check).
    measured: &'a BTreeMap<usize, Measured>,
}

impl<'a> Found<'a> {
    /// The parts the caller read, and what it measured of the bodies it built of them
    /// ([`needed`] says which bodies that needs).
    #[must_use]
    pub const fn new(parts: &'a [PartBodies], measured: &'a BTreeMap<usize, Measured>) -> Self {
        Self { parts, measured }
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
    /// The first of the caller's parts for each definition, and its name.
    parts: BTreeMap<u64, (&'a PartBodies, Arc<str>)>,
    measured: &'a BTreeMap<usize, Measured>,
    /// The totals of each definition's solids (`false`) and sheets.
    sums: BTreeMap<(u64, bool), Totals>,
    scales: Scales,
    answers: Vec<Answer>,
}

impl Comparison<'_> {
    /// Adds the answer for a value the item of `by` states, or its property as a whole.
    fn answer(
        &mut self,
        on: On,
        kind: Kind,
        by: Option<(&Property<'_>, Option<u64>)>,
        outcome: Outcome,
    ) {
        let name = match on {
            On::Part(definition) => self.parts.get(&definition).map(|p| Arc::clone(&p.1)),
            On::Other(_) => None,
        };
        self.answers.push(Answer {
            on,
            name: name.unwrap_or_default(),
            kind,
            property: by.map(|b| b.0.id),
            representation: by.and_then(|b| b.0.representation),
            item: by.and_then(|b| b.1),
            outcome,
        });
    }

    /// The outcome for a figure that reads.
    fn figure(&mut self, on: On, quantity: Quantity) -> Outcome {
        let not = |why| Outcome::NotChecked { why };
        let On::Part(definition) = on else {
            return not(Why::NotOfAPart);
        };
        let Some(&(part, _)) = self.parts.get(&definition) else {
            return not(Why::NotRead);
        };
        if part.assembly {
            return not(Why::Assembly);
        }
        let sheets = quantity.of_sheets();
        let (ex, measured) = (self.ex, self.measured);
        let sum = self
            .sums
            .entry((definition, sheets))
            .or_insert_with(|| totals(ex, part, sheets, measured));
        match judged(quantity, sum) {
            Judged::Matches => Outcome::Matches,
            Judged::Skipped(why) => not(why),
            Judged::Off { stated, found } => Outcome::Differs { stated, found },
        }
    }

    /// The answers for what `property` states.
    fn property(&mut self, property: &Property<'_>, seen: &mut BTreeSet<Shared>, walk: &mut Walk) {
        let on = property
            .of
            .and_then(|of| part(self.ex, of))
            .map_or(On::Other(property.of), On::Part);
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
            let (kind, outcome) = match quantity(self.ex, item, property.length, &mut self.scales) {
                Ok(q) => (q.value().0, self.figure(on, q)),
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

    /// An answer for each value the practice has every file state of a part
    /// (section 4.5's "important agreement") that this file does not: of its solids the volume,
    /// the area and the centre, of its surface models the area and the centre.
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
        let parts: Vec<(u64, &PartBodies)> = self.parts.iter().map(|(&d, p)| (d, p.0)).collect();
        for (definition, part) in parts {
            if part.assembly {
                continue;
            }
            let on = On::Part(definition);
            let solids = part.items.iter().any(|i| solid(self.ex, i.item));
            let sheets = part.items.iter().any(|i| !solid(self.ex, i.item));
            for (kind, wanted) in [
                (Kind::Volume, solids),
                (Kind::Area, solids),
                (Kind::Centre, solids),
                (Kind::SheetArea, sheets),
                (Kind::SheetCentre, sheets),
            ] {
                if wanted && !stated.contains(&(on, kind)) {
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
            .find_map(|n| e.record(n)?.first()?.as_str())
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
/// validation property of, whatever is in it. ([`covered`](super::covered) says which
/// [`check`](super::check) needs, by the figures [`read`](super::read) gives.)
#[must_use]
pub fn needed(ex: &Exchange, parts: &[PartBodies]) -> Vec<usize> {
    let mut first = first_of_each(parts);
    let mut bodies: BTreeSet<usize> = BTreeSet::new();
    for property in properties(ex, NAME) {
        // A part once: `first` has no more of it.
        let Some(part) = property
            .of
            .and_then(|of| first.remove(&part(ex, of)?))
            .filter(|p| !p.assembly)
        else {
            continue;
        };
        bodies.extend(part.items.iter().filter_map(|i| i.body));
    }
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

/// What `ex`'s geometric validation properties state against what was built from it: an
/// [`Answer`] for each value, so that a value that was not checked (in a unit this reader cannot
/// size, of a body that did not come in, of a name this crate does not compare) is told from one
/// that is right. Two kinds of value have one answer together: a cloud of sampling points, and
/// the values of one representation that share a name this crate does not compare.
///
/// The parts, the totals and the limits are [`check`](super::check)'s, and what `check` passes
/// over in silence is a [`Outcome::NotChecked`] here. A measure in a unit whose size the file
/// does not state (a `CONTEXT_DEPENDENT_UNIT`), or a centre in a context of such a length, is one
/// of those. The two can differ on an item that several representations of a part list: it has an
/// answer here for each, in that one's units, and `check` takes it once, from the first that
/// gives it a size.
///
/// A file whose properties list more than four times as many items as it has entities is compared
/// to there: the last answer is then a [`Why::TooMany`] of the file, and no value is said not to
/// be stated.
#[must_use]
pub fn compare(ex: &Exchange, found: &Found<'_>) -> Report {
    let parts = first_of_each(found.parts)
        .into_iter()
        .map(|(definition, part)| (definition, (part, Arc::from(part.name.trim()))))
        .collect();
    let mut c = Comparison {
        ex,
        parts,
        measured: found.measured,
        sums: BTreeMap::new(),
        scales: Scales::new(),
        answers: Vec::new(),
    };
    let mut walk = Walk::new(ex);
    let mut seen = BTreeSet::new();
    for property in properties(ex, NAME) {
        c.property(&property, &mut seen, &mut walk);
        if walk.over() {
            let why = Why::TooMany;
            c.answer(
                On::Other(None),
                Kind::Other,
                None,
                Outcome::NotChecked { why },
            );
            break;
        }
    }
    // What the walk did not come to may be stated there.
    if !walk.over() {
        c.not_stated();
    }
    Report { answers: c.answers }
}
