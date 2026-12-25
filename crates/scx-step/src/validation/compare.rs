// Written for solidcorex. Apache-2.0.
//! The comparison of what a file's validation properties state with what was built from it
//! ([`compare`]), with an answer for every value, the ones that could not be checked too.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_num::extent3d::Extent3d;
use scx_num::fmath::cbrt;
use scx_p21::Exchange;
use scx_p21::exchange::Param;

use super::assembly::{self, Placed};
use super::items::{self, Aspects, Group};
use super::outcome::{Answer, Compared, Kind, On, Outcome, Report, Value, Why};
use super::{
    Figure, Judged, Limits, Measured, NAME, PartBodies, PartItem, Property, Scales, Sum, Totals,
    Unchecked, Unread, Walk, apart, figure, is_definition, judged, judged_of_part, near,
    properties, scalar, shape_of, solid, totals,
};
use crate::presentation::presentation;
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
    /// The bodies' boxes in their part's coordinates.
    boxes: Option<&'a BTreeMap<usize, Extent3d>>,
    /// The areas of faces and lengths of edges.
    sizes: Option<&'a BTreeMap<u64, f64>>,
    limits: Limits,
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
            boxes: None,
            sizes: None,
            limits: Limits::PRACTICE,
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

    /// And the box about each body in its part's coordinates, by the index `measured` has it
    /// under: the tight one (`scx_bodyq::tight_body_box`), since a looser one is not what a file
    /// states. Without them no bounding box is checked, and the size a centre's limit goes by is
    /// taken from the volume or the area ([`compare`]).
    #[must_use]
    pub const fn boxed(mut self, boxes: &'a BTreeMap<usize, Extent3d>) -> Self {
        self.boxes = Some(boxes);
        self
    }

    /// And the area (mm²) of faces and the length (mm) of edges, by entity id
    /// ([`measure_items`](super::measure_items)). Without them no value of a face or an edge is
    /// checked.
    #[must_use]
    pub const fn sizes(mut self, sizes: &'a BTreeMap<u64, f64>) -> Self {
        self.sizes = Some(sizes);
        self
    }

    /// With these limits in place of the default ones.
    #[must_use]
    pub const fn within(mut self, limits: Limits) -> Self {
        self.limits = limits;
        self
    }
}

/// A part the caller read, its body items by entity id.
struct PartRead<'a> {
    bodies: &'a PartBodies,
    items: BTreeMap<u64, Vec<&'a PartItem>>,
}

/// What the items an aspect names add up to.
#[derive(Clone, Copy)]
enum Named {
    /// Bodies of a part: their solids, their sheets, and the box about them.
    Bodies([Totals; 2], Result<Extent3d, Why>),
    /// The area of faces, the first of which is `item`.
    Faces { item: u64, area: Result<f64, Why> },
    /// The length of edges, the first of which is `item`.
    Edges { item: u64, length: Result<f64, Why> },
    /// Nothing any value is compared for.
    Not(Why),
}

/// An item as something has it: of what, in which representation, whose context has the units
/// of its points, and the item. What several properties have in common is answered for once.
type Shared = (On, Option<u64>, u64);

/// The answers so far, and what they were made from.
struct Comparison<'a> {
    ex: &'a Exchange,
    found: Found<'a>,
    /// The first of the caller's parts for each definition.
    parts: BTreeMap<u64, PartRead<'a>>,
    placed: Option<Placed<'a>>,
    /// What the file's aspects name, once one is asked for.
    aspects: Option<Aspects<'a>>,
    /// What each aspect answered for names.
    named: BTreeMap<u64, Named>,
    /// The box about each definition's own bodies.
    boxed: BTreeMap<u64, Result<Extent3d, Why>>,
    /// The items the file hides, once a part's box is asked for.
    hidden: Option<BTreeSet<u64>>,
    /// The names of the parts, occurrences and aspects answered for.
    names: BTreeMap<u64, Arc<str>>,
    /// The totals of each definition's own solids (`false`) and sheets.
    own: BTreeMap<(u64, bool), Totals>,
    /// Those of all in and below each instance.
    below: BTreeMap<bool, Vec<Totals>>,
    scales: Scales,
    answers: Vec<Answer>,
}

impl<'a> Comparison<'a> {
    fn new(ex: &'a Exchange, found: Found<'a>) -> Self {
        let mut parts = BTreeMap::new();
        for part in found.parts {
            parts.entry(part.definition).or_insert_with(|| {
                let mut items: BTreeMap<u64, Vec<&PartItem>> = BTreeMap::new();
                for i in &part.items {
                    items.entry(i.item).or_default().push(i);
                }
                PartRead {
                    bodies: part,
                    items,
                }
            });
        }
        Self {
            ex,
            found,
            parts,
            placed: found.tree.map(|tree| Placed::new(ex, tree)),
            aspects: None,
            named: BTreeMap::new(),
            boxed: BTreeMap::new(),
            hidden: None,
            names: BTreeMap::new(),
            own: BTreeMap::new(),
            below: BTreeMap::new(),
            scales: Scales::new(),
            answers: Vec::new(),
        }
    }

    /// Adds the answer for a value the item of `by` states, or its property as a whole.
    fn answer(
        &mut self,
        on: On,
        kind: Kind,
        by: Option<(&Property<'_>, Option<u64>)>,
        said: impl Into<Said>,
    ) {
        let Said(outcome, compared) = said.into();
        let name = match on {
            On::Part(id) | On::Occurrence(id) | On::Aspect(id) => {
                Arc::clone(self.names.entry(id).or_insert_with(|| {
                    let part = self.parts.get(&id).map(|p| p.bodies.name.as_str());
                    let name = part
                        .or_else(|| items::name(self.ex, id))
                        .or_else(|| self.placed.as_ref()?.name(id));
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
            compared,
        });
    }

    /// The totals of definition `#definition`'s own solids, or sheets.
    fn own(&mut self, definition: u64, sheets: bool) -> Totals {
        let Some(part) = self.parts.get(&definition) else {
            return Totals::Unknown(Why::NotRead);
        };
        let (ex, items, measured) = (self.ex, &part.bodies.items, self.found.measured);
        *self
            .own
            .entry((definition, sheets))
            .or_insert_with(|| totals(ex, items, sheets, measured))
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

    /// What aspect `#aspect` names.
    fn group(&mut self, aspect: u64, walk: &mut Walk) -> Result<Group, Why> {
        let ex = self.ex;
        let aspects = self.aspects.get_or_insert_with(|| Aspects::new(ex));
        aspects.group(ex, aspect, walk)
    }

    /// What the items aspect `#aspect` names add up to.
    fn named(&mut self, aspect: u64, walk: &mut Walk) -> Named {
        if let Some(named) = self.named.get(&aspect) {
            return *named;
        }
        let first = |ids: &BTreeSet<u64>| ids.first().copied().unwrap_or(aspect);
        let named = match self.group(aspect, walk) {
            Ok(Group::Faces(ids)) => Named::Faces {
                item: first(&ids),
                area: self.size(&ids),
            },
            Ok(Group::Edges(ids)) => Named::Edges {
                item: first(&ids),
                length: self.size(&ids),
            },
            Ok(Group::Bodies(ids)) => match self.bodies(aspect, &ids, walk) {
                Ok(items) => {
                    let of = || items.iter().copied();
                    let sum = |sheets| totals(self.ex, of(), sheets, self.found.measured);
                    Named::Bodies([sum(false), sum(true)], self.boxed(of()))
                }
                Err(why) => Named::Not(why),
            },
            Err(why) => Named::Not(why),
        };
        self.named.insert(aspect, named);
        named
    }

    /// The total size of the faces, or edges, `ids`.
    fn size(&self, ids: &BTreeSet<u64>) -> Result<f64, Why> {
        let mut total = 0.0;
        for &item in ids {
            let size = self.found.sizes.and_then(|sizes| sizes.get(&item));
            let size = size.filter(|x| x.is_finite());
            total += size.ok_or(Why::ItemUnmeasured { item })?;
        }
        Ok(total)
    }

    /// The body items `ids` of the part whose aspect `#aspect` is: a surface model is its shells
    /// where the caller read those.
    fn bodies(
        &self,
        aspect: u64,
        ids: &BTreeSet<u64>,
        walk: &mut Walk,
    ) -> Result<Vec<&'a PartItem>, Why> {
        let shape = items::shape(self.ex, aspect).and_then(|shape| shape_of(self.ex, shape));
        let part = match shape {
            Some(On::Part(definition)) => self.parts.get(&definition),
            _ => return Err(Why::NotOfAPart),
        };
        let part = part.ok_or(Why::NotRead)?;
        let mut out = Vec::new();
        // Many aspects can name one item that became many bodies: each time they are gone through
        // counts.
        let take = |out: &mut Vec<&'a PartItem>, read: &[&'a PartItem], walk: &mut Walk| {
            for &item in read {
                if !walk.step() {
                    return Err(Why::TooMany);
                }
                out.push(item);
            }
            Ok(())
        };
        for &id in ids {
            let own = part.items.get(&id).map_or(&[][..], Vec::as_slice);
            let before = out.len();
            take(&mut out, own, walk)?;
            if out.len() == before {
                for shell in items::shells(self.ex, id)? {
                    if !walk.step() {
                        return Err(Why::TooMany);
                    }
                    let shell = shell.as_ref_id().ok_or(Why::Unreadable { entity: id })?;
                    // One the caller has nothing of is missing from the total of the others.
                    let read = part.items.get(&shell).ok_or(Why::Item { item: shell })?;
                    take(&mut out, read, walk)?;
                }
            }
            if out.len() == before {
                return Err(Why::Item { item: id });
            }
        }
        Ok(out)
    }

    /// The box about definition `#definition`'s own `items`: those the file does not hide, as
    /// the practice has it (section 4.11).
    fn extent(&mut self, definition: u64, items: &'a [PartItem]) -> Result<Extent3d, Why> {
        if let Some(extent) = self.boxed.get(&definition) {
            return *extent;
        }
        let extent = if self.found.boxes.is_some() {
            let ex = self.ex;
            let hidden = self
                .hidden
                .get_or_insert_with(|| presentation(ex).invisible);
            let shown: Vec<&PartItem> =
                items.iter().filter(|i| !hidden.contains(&i.item)).collect();
            self.boxed(shown)
        } else {
            Err(Why::NoBoxes)
        };
        self.boxed.insert(definition, extent);
        extent
    }

    /// The box about `items` of a part.
    fn boxed(&self, items: impl IntoIterator<Item = &'a PartItem>) -> Result<Extent3d, Why> {
        let boxes = self.found.boxes.ok_or(Why::NoBoxes)?;
        let mut all: Option<Extent3d> = None;
        for i in items {
            let bodies = |why| Why::Bodies { why, item: i.item };
            let k = i.body.ok_or_else(|| bodies(Unchecked::NotImported))?;
            let one = *boxes.get(&k).ok_or_else(|| bodies(Unchecked::Unmeasured))?;
            all = Some(all.map_or(one, |all| all.union(one)));
        }
        all.ok_or(Why::NoBodies)
    }

    /// The outcome for a figure that reads.
    fn figure(&mut self, on: On, stated: Figure, walk: &mut Walk) -> Judged {
        let (kind, value) = stated;
        let sheets = matches!(kind, Kind::SheetArea | Kind::SheetCentre);
        let limits = self.found.limits;
        let (sum, extent) = match on {
            On::Part(definition) => {
                let Some(part) = self.parts.get(&definition) else {
                    return Judged::Skipped(Why::NotRead);
                };
                if part.bodies.assembly {
                    return Judged::Skipped(Why::Assembly);
                }
                let items = &part.bodies.items;
                let extent = self.extent(definition, items);
                (self.own(definition, sheets), extent)
            }
            On::Occurrence(occurrence) => (self.placed(occurrence, sheets), Err(Why::Unsupported)),
            On::Aspect(aspect) => match self.named(aspect, walk) {
                Named::Bodies([solids, open], extent) => {
                    (if sheets { open } else { solids }, extent)
                }
                Named::Faces { item, area } => {
                    let compared = matches!(kind, Kind::Area | Kind::SheetArea);
                    return sized(item, value, compared, area, limits.area);
                }
                Named::Edges { item, length } => {
                    return sized(item, value, kind == Kind::Length, length, limits.length);
                }
                Named::Not(why) => return Judged::Skipped(why),
            },
            On::Other(_) => return Judged::Skipped(Why::NotOfAPart),
        };
        match (kind, value) {
            (Kind::Length, _) => Judged::Skipped(Why::Unsupported),
            (Kind::BoundingBox, Value::Box(stated)) => match extent {
                Ok(found) => judged_box(stated, found, &limits),
                Err(why) => Judged::Skipped(why),
            },
            _ => {
                let size = |sum: &Sum| match extent {
                    Ok(extent) => diagonal(extent),
                    Err(_) if sheets => sum.area.sqrt(),
                    Err(_) => 3.0_f64.sqrt() * cbrt(sum.volume),
                };
                match on {
                    On::Part(definition) => {
                        let sums = |sheets| self.own(definition, sheets);
                        judged_of_part(stated, sums, &limits, size)
                    }
                    _ => judged(stated, &sum, &limits, size),
                }
            }
        }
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
            (On::Part(definition), Some(placed)) => {
                placed.judged(definition, stated, &self.found.limits)
            }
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
        // The corners of a box, which are compared together.
        let mut corners: Vec<Result<[f64; 3], Why>> = Vec::new();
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
                match figure(self.ex, item, property.length, &mut self.scales) {
                    Ok((Kind::BoundingBox, Value::Point(corner))) => {
                        corners.push(Ok(corner));
                        continue;
                    }
                    Ok(stated) => Ok((stated.0, self.figure(on, stated, walk))),
                    Err(unread) => Err(unread),
                }
            };
            let (kind, outcome) = match read {
                Ok((kind, judged)) => (kind, judged.into()),
                Err(Unread::Name(name)) => {
                    if !names.insert(name) {
                        continue;
                    }
                    (Kind::Other, unsupported.into())
                }
                Err(Unread::Value(kind)) => {
                    let why = Why::Unreadable { entity: item };
                    (kind, Outcome::NotChecked { why }.into())
                }
                Err(Unread::Unit(kind, unit)) => {
                    let unit = if kind.is_point() {
                        property.context
                    } else {
                        unit
                    };
                    let why = Why::Unit { unit };
                    (kind, Outcome::NotChecked { why }.into())
                }
            };
            if let (Kind::BoundingBox, Said(Outcome::NotChecked { why }, _)) = (kind, &outcome) {
                corners.push(Err(*why));
                continue;
            }
            self.answer(on, kind, Some((property, Some(item))), outcome);
        }
        if corners.is_empty() {
            return;
        }
        let why = |why| Said::from(Outcome::NotChecked { why });
        let corners: Result<Vec<[f64; 3]>, Why> = corners.into_iter().collect();
        let outcome = match corners.as_deref() {
            Ok(&[a, b]) => {
                let stated = (Kind::BoundingBox, Value::Box(box_of(a, b)));
                self.figure(on, stated, walk).into()
            }
            Ok(_) => why(Why::Unreadable {
                entity: property.representation.unwrap_or(property.id),
            }),
            Err(cause) => why(*cause),
        };
        self.answer(on, Kind::BoundingBox, Some((property, None)), outcome);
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
            let part = part.bodies;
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

/// An outcome, and how near it was where two values were compared.
struct Said(Outcome, Option<Compared>);

impl From<Outcome> for Said {
    fn from(outcome: Outcome) -> Self {
        Self(outcome, None)
    }
}

impl From<Judged> for Said {
    fn from(judged: Judged) -> Self {
        match judged {
            Judged::Matches(compared) => Self(Outcome::Matches, compared),
            Judged::Off {
                stated,
                found,
                compared,
            } => Self(Outcome::Differs { stated, found }, compared),
            Judged::Skipped(why) => Outcome::NotChecked { why }.into(),
        }
    }
}

/// The file's `stated` against the total size of faces or edges, the first of which is `item`;
/// `compared`: it is the value of them this crate compares.
fn sized(item: u64, stated: Value, compared: bool, found: Result<f64, Why>, limit: f64) -> Judged {
    match (stated, found) {
        (Value::Number(stated), Ok(found)) if compared => scalar(stated, found, limit),
        (Value::Number(_), Err(why)) if compared => Judged::Skipped(why),
        _ => Judged::Skipped(Why::Item { item }),
    }
}

/// The box two opposite corners give, by its least and its greatest.
fn box_of(a: [f64; 3], b: [f64; 3]) -> [[f64; 3]; 2] {
    let ([ax, ay, az], [bx, by, bz]) = (a, b);
    [
        [ax.min(bx), ay.min(by), az.min(bz)],
        [ax.max(bx), ay.max(by), az.max(bz)],
    ]
}

/// The space diagonal of a box.
fn diagonal(b: Extent3d) -> f64 {
    let [low, high] = corners(b);
    apart(low, high)
}

/// The least and the greatest corner of a box.
fn corners(b: Extent3d) -> [[f64; 3]; 2] {
    [
        [b.x_min(), b.y_min(), b.z_min()],
        [b.x_max(), b.y_max(), b.z_max()],
    ]
}

/// A box against the bodies': the farther of its two corners counts (the practice's section
/// 4.13.2).
fn judged_box(stated: [[f64; 3]; 2], found: Extent3d, limits: &Limits) -> Judged {
    let ends = Value::Box(corners(found));
    let stated = Value::Box(stated);
    near(stated, ends, limits.corner.of(diagonal(found)))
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
/// validation property of, whatever is in it, those it has one of by themselves, and with `tree`
/// those of the parts in and below each occurrence it has one of. `parts` and `tree` are what
/// [`Found`] is given. ([`covered`](super::covered) says which [`check`](super::check) needs, by
/// the figures [`read`](super::read) gives.)
#[must_use]
pub fn needed(ex: &Exchange, parts: &[PartBodies], tree: Option<&ProductTree>) -> Vec<usize> {
    let none = BTreeMap::new();
    let mut found = Found::new(parts, &none);
    found.tree = tree;
    let mut c = Comparison::new(ex, found);
    let mut walk = Walk::new(ex);
    let (mut definitions, mut occurrences) = (BTreeSet::new(), Vec::new());
    let mut bodies: BTreeSet<usize> = BTreeSet::new();
    let mut aspects: BTreeSet<u64> = BTreeSet::new();
    for property in properties(ex, NAME) {
        match property.of.and_then(|of| shape_of(ex, of)) {
            // An assembly's own bodies are only looked at where an occurrence places it, or a
            // value names them.
            Some(On::Part(definition)) => {
                if c.parts.get(&definition).is_some_and(|p| !p.bodies.assembly) {
                    definitions.insert(definition);
                }
            }
            Some(On::Occurrence(occurrence)) => occurrences.push(occurrence),
            Some(On::Aspect(aspect)) => {
                if !aspects.insert(aspect) {
                    continue;
                }
                if let Ok(Group::Bodies(ids)) = c.group(aspect, &mut walk) {
                    let items = c.bodies(aspect, &ids, &mut walk).unwrap_or_default();
                    bodies.extend(items.iter().filter_map(|i| i.body));
                }
            }
            _ => {}
        }
    }
    if let Some(placed) = c.placed.as_ref().filter(|_| !occurrences.is_empty()) {
        definitions.extend(placed.below(&occurrences));
    }
    for part in definitions.iter().filter_map(|d| c.parts.get(d)) {
        bodies.extend(part.bodies.items.iter().filter_map(|i| i.body));
    }
    bodies.into_iter().collect()
}

/// What `ex`'s validation properties, geometric and of assemblies, state against what was built
/// from it: an [`Answer`] for each value, so that a value that was not checked (in a unit this
/// reader cannot size, of a body that did not come in, of a name this crate does not compare) is
/// told from one that is right. Two kinds of value have one answer together: a cloud of sampling
/// points, and the values of one representation that share a name this crate does not compare.
///
/// The parts and the totals of the geometric ones are [`check`](super::check)'s, and
/// what `check` passes over in silence is an answer here. A measure in a unit whose size the file
/// does not state (a `CONTEXT_DEPENDENT_UNIT`), or a point in a context of such a length, is
/// [`Outcome::NotChecked`]. The two can differ on an item that several representations of a part
/// list: it has an answer here for each, in that one's units, and `check` takes it once, from the
/// first that gives it a size.
///
/// Each kind of value has a limit of its own ([`Limits`], [`Found::within`]). They are wider by
/// default than `check`'s one, so a value can match here that `check` has a mismatch for. A
/// centre's limit goes by the size of what it is the centre of: the space diagonal of its box
/// where the caller gave the boxes ([`Found::boxed`]). Without them, and for a placed part, it is
/// the least diagonal the volume allows, a cube's (√3 times the cube root), or for sheets the
/// side of a square of their area.
///
/// Compared too, with what the caller gives for it:
/// - an assembly's number of children, which must be the same, and its notional solids centroid
///   ([`Found::placed_by`]);
/// - the figures of a placed part: those of all it places, in the assembly's coordinates
///   ([`Found::placed_by`]);
/// - a part's bounding box ([`Found::boxed`]): about the bodies the file does not hide, which are
///   the ones the practice asks for (section 4.11);
/// - the figures of some of a part's bodies, the area of faces and the length of edges
///   ([`Found::sizes`]): the values of [`On::Aspect`]. A centre of faces or edges is not checked.
///
/// A file whose properties list more than four times as many items as it has entities is compared
/// to there: the last answer is then a [`Why::TooMany`] of the file, and no value is said not to
/// be stated.
#[must_use]
pub fn compare(ex: &Exchange, found: &Found<'_>) -> Report {
    let mut c = Comparison::new(ex, *found);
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
