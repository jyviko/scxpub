// Written for solidcorex (row PF4945). Ports the pin's `solidcore_step::material` (#25702).
//! The physical materials a STEP file states for its parts (the CAx-IF recommended practices for
//! material identification and density, "material as property", their section 4): a material's
//! name and its density, which the writing system adds so that a reader can weigh what it built.
//! [`read`] takes them from the parsed [`Exchange`], the density in grams per cubic centimetre;
//! [`crate::write`] writes them ([`crate::write::Material`]).
//!
//! A material is stated by `PROPERTY_DEFINITION`s named `material property`, each with a
//! `PROPERTY_DEFINITION_REPRESENTATION` that gives a representation of its values:
//! - a `DESCRIPTIVE_REPRESENTATION_ITEM`, whose description is the material's name and whose name
//!   is its id (the name is the id when the description is empty);
//! - a `MEASURE_REPRESENTATION_ITEM` whose unit is a `DERIVED_UNIT` of a mass unit to the power 1
//!   and length units to the powers -3 in all: the density, in that unit.
//!
//! The name and the density usually come in two properties of the same definition. A property is
//! of a part: its `PRODUCT_DEFINITION` or that definition's `PRODUCT_DEFINITION_SHAPE`; or of some
//! of its solids: a `SHAPE_ASPECT` whose own shape (a `PROPERTY_DEFINITION` of the aspect) a
//! `SHAPE_DEFINITION_REPRESENTATION` gives as a representation of those solids. Anything else is
//! not read: the "material as product" form (a material product the part is made from), a
//! property of an occurrence, a density in a unit whose size is not stated. Nothing here fails:
//! what is not a material the reader can read is not one.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::fmath;
use scx_p21::exchange::{Exchange, InIdOrder, Instance, Param};
use scx_p21::product::representation_params;
use scx_p21::units;

use crate::attributes::filled;

/// The name every material property carries.
pub(crate) const NAME: &str = "material property";

/// The items of aspects read in all, for each entity of the file: a file whose aspects each list
/// solids of their own needs one, and many aspects may share one long list.
const ITEMS_PER_ENTITY: usize = 4;

/// What a material property is about.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Target {
    /// A part: its `PRODUCT_DEFINITION` (entity id), every body of it.
    Definition(u64),
    /// Some of a part's solids: the `PRODUCT_DEFINITION` whose shape the `SHAPE_ASPECT` is of
    /// (`None` when it is not of a part's shape), and the items (entity ids) the aspect's
    /// representations list. The material is theirs where that part holds them, not where
    /// another part shares them.
    Items {
        /// The part whose shape the aspect is of.
        definition: Option<u64>,
        /// The items the aspect's shape lists.
        items: Vec<u64>,
    },
}

/// A material a file states, by what it is about.
#[derive(Clone, Debug, PartialEq)]
pub struct Stated {
    /// What it is about.
    pub target: Target,
    /// The material's name; `None` when the file gives only a density.
    pub name: Option<String>,
    /// Its density in grams per cubic centimetre; `None` when the file gives only a name.
    pub density: Option<f64>,
}

/// Every material the file states, one per target, in the order of the first
/// `PROPERTY_DEFINITION_REPRESENTATION` of each; a target's name and density come from its first
/// property that gives each. First means lowest id, over all DATA sections as one
/// ([`Exchange::in_id_order`], the pin's one map): where the file is split, a section's place
/// does not change which statement wins.
///
/// Many aspects may share one long list of solids. So the lists of all aspects together are read
/// up to four items for each entity of the file; the material of an aspect whose list goes past
/// that is not given.
#[must_use]
pub fn read(ex: &Exchange) -> Vec<Stated> {
    let found = Gather::new(ex);
    let mut stated: Vec<(usize, Stated)> = found
        .targets
        .into_iter()
        .filter_map(|(target, place)| {
            let kept = found.kept.get(place)?;
            let name = kept.name.and_then(|item| material_name(ex, item));
            let stated = Stated {
                target,
                name: name.map(str::to_owned),
                density: kept.density,
            };
            Some((kept.first?, stated))
        })
        .collect();
    stated.sort_unstable_by_key(|(first, _)| *first);
    stated.into_iter().map(|(_, s)| s).collect()
}

/// The `PROPERTY_DEFINITION`s (entity ids) of which [`read`] gives every value: each is its
/// target's name or density, or says the same again. One with another name than the target's, a
/// value that is neither, or a target that is none, or whose solids [`read`] does not come to, is
/// not among them.
pub(crate) fn given(ex: &Exchange) -> BTreeSet<u64> {
    let given = Gather::new(ex).given;
    given
        .into_iter()
        .filter_map(|(property, all)| all.then_some(property))
        .collect()
}

/// What a target keeps of the values stated of it.
#[derive(Default)]
struct Kept {
    /// The first item with its name.
    name: Option<u64>,
    /// Its density.
    density: Option<f64>,
    /// The place in id order of what gave the first of these; `None` when nothing did.
    first: Option<usize>,
}

/// What the items of a representation say of a material.
#[derive(Clone, Copy, Default)]
struct Said {
    /// The first name among them, as [`Gather::value`] gives it.
    name: Option<u64>,
    /// The first density.
    density: Option<f64>,
    /// Whether there are items, and each says that name or that density.
    whole: bool,
}

/// The materials of a file, gathered from its properties in id order.
struct Gather<'a> {
    ex: &'a Exchange,
    /// Each aspect to the representations of its shape ([`aspect_shapes`]).
    shapes: BTreeMap<u64, Vec<u64>>,
    /// The items of aspects that may still be read.
    looks: usize,
    /// Each target to its place in `kept`.
    targets: BTreeMap<Target, usize>,
    kept: Vec<Kept>,
    /// Each property of a material to whether every value of it is kept.
    given: BTreeMap<u64, bool>,
    /// What each property asked about is of, where it is a material's.
    properties: BTreeMap<u64, Option<u64>>,
    /// Each entity a property is of to the place of its target.
    places: BTreeMap<u64, Option<usize>>,
    /// Each name to the first item that gives it.
    names: BTreeMap<&'a str, u64>,
    /// Each item to the item in `names` and to its density.
    values: BTreeMap<u64, (Option<u64>, Option<f64>)>,
    /// Each representation to what its items say; `None` when it is not one.
    said: BTreeMap<u64, Option<Said>>,
    /// Each unit of a density to its size ([`grams_per_cm3`]).
    units: BTreeMap<u64, Option<(f64, f64)>>,
}

impl<'a> Gather<'a> {
    /// Gathers the materials of `ex`.
    fn new(ex: &'a Exchange) -> Self {
        let all = ex.in_id_order();
        let mut out = Self {
            ex,
            shapes: aspect_shapes(ex, &all),
            looks: ex.len().saturating_mul(ITEMS_PER_ENTITY),
            targets: BTreeMap::new(),
            kept: Vec::new(),
            given: BTreeMap::new(),
            properties: BTreeMap::new(),
            places: BTreeMap::new(),
            names: BTreeMap::new(),
            values: BTreeMap::new(),
            said: BTreeMap::new(),
            units: BTreeMap::new(),
        };
        for (at, (_, e)) in all.iter().enumerate() {
            if let Some(link) = e.record("PROPERTY_DEFINITION_REPRESENTATION")
                && let Some(property) = link.first().and_then(Param::as_ref_id)
                && let Some(rep) = link.get(1).and_then(Param::as_ref_id)
                && let Some(of) = out.definition(property)
            {
                let all = out.link(at, of, rep);
                *out.given.entry(property).or_insert(true) &= all;
            }
        }
        out
    }

    /// What property `#id` is of, where it is a material's.
    fn definition(&mut self, id: u64) -> Option<u64> {
        let ex = self.ex;
        *self.properties.entry(id).or_insert_with(|| {
            let p = ex.get(id)?.record("PROPERTY_DEFINITION")?;
            let name = p.first().and_then(Param::as_str)?;
            let of = p.get(2).and_then(Param::as_ref_id)?;
            name.trim().eq_ignore_ascii_case(NAME).then_some(of)
        })
    }

    /// Takes the values representation `#rep` gives of `#of`, the property's link being the one at
    /// `at` in id order; whether the target keeps every one.
    fn link(&mut self, at: usize, of: u64, rep: u64) -> bool {
        let Some(place) = self.place(of) else {
            return false;
        };
        let Some(said) = self.said(rep) else {
            return false;
        };
        let Some(kept) = self
            .kept
            .get_mut(place)
            .filter(|_| said.name.is_some() || said.density.is_some())
        else {
            return false;
        };
        kept.first.get_or_insert(at);
        keep(&mut kept.name, said.name) & keep(&mut kept.density, said.density) & said.whole
    }

    /// What the items of representation `#rep` say, looked through once: many properties may share
    /// it.
    fn said(&mut self, rep: u64) -> Option<Said> {
        if let Some(said) = self.said.get(&rep) {
            return *said;
        }
        let said = self.ex.get(rep).and_then(listed).map(|items| {
            let mut said = Said {
                whole: !items.is_empty(),
                ..Said::default()
            };
            for item in items {
                let (name, density) = item.as_ref_id().map_or((None, None), |id| self.value(id));
                said.whole &= (name.is_some() || density.is_some())
                    & keep(&mut said.name, name)
                    & keep(&mut said.density, density);
            }
            said
        });
        self.said.insert(rep, said);
        said
    }

    /// The place of the target `#of` stands for, if it is one.
    fn place(&mut self, of: u64) -> Option<usize> {
        if let Some(place) = self.places.get(&of) {
            return *place;
        }
        let place = self.target(of).map(|target| {
            let next = self.kept.len();
            let place = *self.targets.entry(target).or_insert(next);
            if place == next {
                self.kept.push(Kept::default());
            }
            place
        });
        self.places.insert(of, place);
        place
    }

    /// The target a property of `#of` is about.
    fn target(&mut self, of: u64) -> Option<Target> {
        let ex = self.ex;
        if let Some(definition) = part(ex, of) {
            return Some(Target::Definition(definition));
        }
        let (mut items, mut seen) = (Vec::new(), BTreeSet::new());
        for rep in self.shapes.get(&of).cloned()? {
            let Some(list) = ex.get(rep).and_then(listed) else {
                continue;
            };
            self.looks = self.looks.checked_sub(list.len())?;
            let ids = list.iter().filter_map(Param::as_ref_id);
            items.extend(ids.filter(|&id| seen.insert(id)));
        }
        let definition = ex
            .get(of)
            .and_then(|e| e.record("SHAPE_ASPECT"))
            .and_then(|a| a.get(2))
            .and_then(Param::as_ref_id);
        (!items.is_empty()).then(|| Target::Items {
            definition: definition.and_then(|d| part(ex, d)),
            items,
        })
    }

    /// The name item `#id` gives, as the first item that gives it, and the density, in grams per
    /// cubic centimetre: that of a `MEASURE_REPRESENTATION_ITEM` whose unit is a density
    /// ([`grams_per_cm3`]) and whose value is a finite number above 0.
    fn value(&mut self, id: u64) -> (Option<u64>, Option<f64>) {
        if let Some(value) = self.values.get(&id) {
            return *value;
        }
        let ex = self.ex;
        let name = material_name(ex, id).map(|name| *self.names.entry(name).or_insert(id));
        let density = measure(ex, id).and_then(|(value, unit)| {
            let size = self
                .units
                .entry(unit)
                .or_insert_with(|| grams_per_cm3(ex, unit));
            let (above, below) = (*size)?;
            let v = value.as_f64()? * above / below;
            (v.is_finite() && v > 0.0).then_some(v)
        });
        self.values.insert(id, (name, density));
        (name, density)
    }
}

/// Keeps `value` where nothing is kept yet; whether what is kept says the same.
fn keep<T: Copy + PartialEq>(kept: &mut Option<T>, value: Option<T>) -> bool {
    value.is_none_or(|value| *kept.get_or_insert(value) == value)
}

/// The list of items of representation `e`; `None` when it is not a representation.
fn listed(e: &Instance) -> Option<&[Param]> {
    representation_params(e)?.get(1)?.as_list()
}

/// The product definition `#id` is, or whose shape it is: a `PRODUCT_DEFINITION` itself, or a
/// `PRODUCT_DEFINITION_SHAPE` of one (not of an occurrence). `None` for anything else.
fn part(ex: &Exchange, id: u64) -> Option<u64> {
    let is_definition = |id: u64| {
        ex.get(id).is_some_and(|d| {
            d.has("PRODUCT_DEFINITION") || d.has("PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS")
        })
    };
    if is_definition(id) {
        return Some(id);
    }
    let shape = ex.get(id).filter(|e| e.has("PRODUCT_DEFINITION_SHAPE"))?;
    // A complex instance has what it is of in the supertype's record.
    let definition = filled(shape, ["PROPERTY_DEFINITION", "PRODUCT_DEFINITION_SHAPE"])?
        .get(2)?
        .as_ref_id()?;
    is_definition(definition).then_some(definition)
}

/// Each `SHAPE_ASPECT` with the representations of its shape: those a
/// `SHAPE_DEFINITION_REPRESENTATION` gives for a `PROPERTY_DEFINITION` of the aspect, in id
/// order (`all`, as [`read`] walks it).
fn aspect_shapes(ex: &Exchange, all: &InIdOrder<'_>) -> BTreeMap<u64, Vec<u64>> {
    let mut out: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    for (_, e) in all.iter() {
        let of_shape = Some(e).filter(|e| e.has("SHAPE_DEFINITION_REPRESENTATION"));
        let link = of_shape.and_then(|e| {
            let records = [
                "PROPERTY_DEFINITION_REPRESENTATION",
                "SHAPE_DEFINITION_REPRESENTATION",
            ];
            filled(e, records)
        });
        let Some(link) = link else {
            continue;
        };
        let (Some(shape), Some(rep)) = (
            link.first().and_then(Param::as_ref_id),
            link.get(1).and_then(Param::as_ref_id),
        ) else {
            continue;
        };
        let aspect = ex
            .get(shape)
            .and_then(|e| e.record("PROPERTY_DEFINITION"))
            .and_then(|p| p.get(2))
            .and_then(Param::as_ref_id)
            .filter(|&aspect| ex.get(aspect).is_some_and(|e| e.has("SHAPE_ASPECT")));
        if let Some(aspect) = aspect {
            out.entry(aspect).or_default().push(rep);
        }
    }
    out
}

/// The material name item `#id` gives: a `DESCRIPTIVE_REPRESENTATION_ITEM`'s description, else
/// its name (the id), trimmed; `None` for anything else or a blank name.
fn material_name(ex: &Exchange, id: u64) -> Option<&str> {
    let e = ex.get(id)?;
    let item = e.record("DESCRIPTIVE_REPRESENTATION_ITEM")?;
    // A complex instance has its name in the supertype's record, and the description alone here.
    let (name, description) = match e.record("REPRESENTATION_ITEM") {
        Some(inherited) => (inherited.first(), item.first()),
        None => (item.first(), item.get(1)),
    };
    [description, name]
        .into_iter()
        .filter_map(|p| Some(p?.as_str()?.trim()))
        .find(|t| !t.is_empty())
}

/// The value and the unit of `MEASURE_REPRESENTATION_ITEM` `#id`.
fn measure(ex: &Exchange, id: u64) -> Option<(&Param, u64)> {
    let e = ex.get(id)?;
    let item = e.record("MEASURE_REPRESENTATION_ITEM")?;
    // A simple item is (name, value, unit); a complex one keeps its value and unit in
    // MEASURE_WITH_UNIT.
    let (value, unit) = if e.is_complex() {
        let measure = e.record("MEASURE_WITH_UNIT")?;
        (measure.first(), measure.get(1))
    } else {
        (item.get(1), item.get(2))
    };
    Some((value?, unit?.as_ref_id()?))
}

/// Grams per cubic centimetre in unit `#id`, as a quotient (above, below): a `DERIVED_UNIT` of one
/// mass unit to the power 1 and length units whose whole-number powers add up to -3. `None` for
/// any other unit, or one with a length whose size is not stated ([`units::length_mm`]).
///
/// The caller multiplies by `above` and then divides by `below`, so that a unit of whole
/// multiples (kilograms per cubic metre: 1000 g over 100³ cm³) scales a density without the
/// rounding of a power of a tenth: 7850 kg/m³ reads as the number 7.85 is.
fn grams_per_cm3(ex: &Exchange, id: u64) -> Option<(f64, f64)> {
    let elements = ex.get(id)?.record("DERIVED_UNIT")?.first()?.as_list()?;
    let (mut above, mut below, mut length, mut masses) = (1.0, 1.0, 0, 0);
    for element in elements {
        let p = ex
            .get(element.as_ref_id()?)?
            .record("DERIVED_UNIT_ELEMENT")?;
        let unit = p.first()?.as_ref_id()?;
        let exponent = p.get(1)?.as_i64().filter(|x| (-3..=3).contains(x))?;
        if let Some(grams) = units::grams(ex, unit) {
            if exponent != 1 {
                return None;
            }
            masses += 1;
            above *= grams;
        } else {
            let mm = units::length_mm(ex, unit)?;
            length += exponent;
            // The unit in centimetres (10 mm), to the power's size.
            let power = fmath::powi(mm / 10.0, i32::try_from(exponent.abs()).ok()?);
            if exponent < 0 {
                below *= power;
            } else {
                above *= power;
            }
        }
    }
    let fine = |x: f64| x.is_finite() && x > 0.0;
    (masses == 1 && length == -3 && fine(above) && fine(below)).then_some((above, below))
}

#[cfg(test)]
#[path = "material_tests.rs"]
mod tests;
