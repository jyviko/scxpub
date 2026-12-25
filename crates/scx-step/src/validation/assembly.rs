// Written for solidcorex. Apache-2.0.
//! What a file states of its assemblies and of the parts placed in them, against the placements
//! the reader made of it (the CAx-IF practice for geometric and assembly validation properties
//! 4.6, sections 5 and 7).
//!
//! - **Number of children.** An `assembly validation property` on the assembly's
//!   `PRODUCT_DEFINITION` with an `INTEGER_REPRESENTATION_ITEM` (written as a real number, `4.`)
//!   or a `VALUE_REPRESENTATION_ITEM` of a `COUNT_MEASURE`: the `NEXT_ASSEMBLY_USAGE_OCCURRENCE`s
//!   that place something in it.
//! - **Notional solids centroid.** An `assembly validation property` on the assembly's
//!   `PRODUCT_DEFINITION_SHAPE` with a `CARTESIAN_POINT`: the mean, over the same occurrences, of
//!   the point (10, 10, 10) of what each places, in the assembly's frame. It needs no geometry,
//!   and a part placed wrong or turned wrong moves it.
//! - **Centroid of an instance.** A `geometric validation property` on the shape of an
//!   occurrence: the centre of all it places, in the frame of the assembly it is placed in.

use std::collections::BTreeMap;

use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param};

use super::outcome::{Kind, Value, Why};
use super::{Judged, Property, Sum, Totals, Unread, apart, is_occurrence, item_name, point};
use crate::products::ProductTree;

/// The name every assembly validation property carries.
pub(crate) const NAME: &str = "assembly validation property";

/// How far a notional solids centroid may be from the file's, mm (the practice's section
/// 4.13.3).
const NOTIONAL: f64 = 1e-4;

/// How much further, for each millimetre the centroid is from the origin: a file may write six
/// digits of a coordinate, which is less than [`NOTIONAL`] a few metres out.
const DIGITS: f64 = 1e-6;

/// The coordinate, on each axis of what is placed, of its notional solid's centre.
const CENTRE: f64 = 10.0;

/// How far from square, or from one length, the images of a placement's axes may be, relatively,
/// for it to scale every area alike.
const SIMILAR: f64 = 1e-9;

/// What a file states of an assembly.
#[derive(Clone, Copy, Debug)]
pub(super) enum Stated {
    /// Its number of children.
    Children(u64),
    /// Its notional solids centroid (mm), and the millimetres in the file's length unit there.
    Notional([f64; 3], f64),
}

/// The value item `#id` of `property`, an assembly validation property, states. An item with no
/// name of its own is what the representation is named.
pub(super) fn stated<'e>(
    ex: &'e Exchange,
    id: u64,
    property: &Property<'e>,
) -> Result<Stated, Unread<'e>> {
    let e = ex.get(id).ok_or(Unread::Value(Kind::Other))?;
    let name = match item_name(e) {
        name if name.trim().is_empty() => property.name,
        name => name,
    };
    let is = |wanted: Kind| name.trim().eq_ignore_ascii_case(wanted.item());
    if is(Kind::Children) {
        count(e)
            .and_then(Param::as_i64)
            .and_then(|n| u64::try_from(n).ok())
            .map(Stated::Children)
            .ok_or(Unread::Value(Kind::Children))
    } else if is(Kind::NotionalCentre) || name.trim().eq_ignore_ascii_case(NOTIONAL_NAME) {
        // The representation's name, for a point with none of its own.
        let kind = Kind::NotionalCentre;
        let at = point(e, kind, property.length)?;
        let unit = property.length.ok_or(Unread::Unit(kind, None))?;
        Ok(Stated::Notional(at, unit))
    } else {
        Err(Unread::Name(name))
    }
}

/// The number item `e` gives. A simple item has its name before it; a complex one has the name in
/// its `REPRESENTATION_ITEM`, and an integer item's number in the `LITERAL_NUMBER` it is (some
/// files have it in the `INTEGER_REPRESENTATION_ITEM`).
fn count(e: &Instance) -> Option<&Param> {
    let at = usize::from(!e.is_complex());
    if let Some(item) = e.record("INTEGER_REPRESENTATION_ITEM") {
        let own = item.get(at);
        return own.or_else(|| e.record("LITERAL_NUMBER")?.first());
    }
    match e.record("VALUE_REPRESENTATION_ITEM")?.get(at)? {
        Param::Typed { name, value } if name == "COUNT_MEASURE" => Some(value),
        _ => None,
    }
}

/// The name of the representation of a notional solids centroid.
pub(crate) const NOTIONAL_NAME: &str = "notional solids centroid";

impl Stated {
    /// Which value it is.
    pub(super) const fn kind(self) -> Kind {
        match self {
            Self::Children(_) => Kind::Children,
            Self::Notional(..) => Kind::NotionalCentre,
        }
    }
}

/// The product tree a caller read, by what a file states values of.
pub(super) struct Placed<'a> {
    tree: &'a ProductTree,
    /// The instance each definition is looked at in: one that has a place before one that has
    /// none, then the one with the most below it, then the first. The reader cuts an assembly
    /// nested too deep, and the same one may stand whole elsewhere.
    parts: BTreeMap<u64, usize>,
    /// The same for each occurrence.
    occurrences: BTreeMap<u64, usize>,
    /// The instances placed in each instance, in order.
    children: Vec<Vec<usize>>,
    /// What is placed in each definition that is an assembly.
    assemblies: BTreeMap<u64, Assembly>,
}

/// What occurrences of the kind the practice counts place in an assembly.
struct Assembly {
    /// How many there are.
    children: u64,
    /// Their notional solids; `Err`: one has no place.
    notional: Result<Notional, Why>,
}

impl<'a> Placed<'a> {
    pub(super) fn new(ex: &Exchange, tree: &'a ProductTree) -> Self {
        let n = tree.instances.len();
        let mut out = Self {
            tree,
            parts: BTreeMap::new(),
            occurrences: BTreeMap::new(),
            children: vec![Vec::new(); n],
            assemblies: BTreeMap::new(),
        };
        for (i, instance) in tree.instances.iter().enumerate() {
            // An instance stands after the one it is placed in; a tree made by hand that has it
            // otherwise could go round in circles.
            if let Some(list) = instance
                .parent
                .filter(|&p| p < i)
                .and_then(|p| out.children.get_mut(p))
            {
                list.push(i);
            }
        }
        // How many instances stand at and below each: they come after it.
        let mut below = vec![1_usize; n];
        for i in (0..n).rev() {
            let children = out.children.get(i).map_or(&[][..], Vec::as_slice);
            let sum: usize = children.iter().filter_map(|&c| below.get(c)).sum();
            if let Some(b) = below.get_mut(i) {
                *b += sum;
            }
        }
        let better = |i: usize, than: usize| {
            let rank = |i: usize| {
                let placed = (tree.instances.get(i)).is_some_and(|x| x.world.placed().is_some());
                (placed, below.get(i))
            };
            rank(i) > rank(than)
        };
        let keep = |kept: &mut BTreeMap<u64, usize>, id: u64, i: usize| {
            let at = kept.entry(id).or_insert(i);
            if better(i, *at) {
                *at = i;
            }
        };
        for (i, instance) in tree.instances.iter().enumerate() {
            if let Some(part) = tree.parts.get(instance.part) {
                keep(&mut out.parts, part.definition, i);
            }
            if let Some(by) = &instance.by {
                keep(&mut out.occurrences, by.entity, i);
            }
        }
        out.assemblies = out
            .parts
            .iter()
            .filter_map(|(&definition, &i)| Some((definition, out.assembly(ex, i)?)))
            .collect();
        out
    }

    /// The name of definition or occurrence `#id`.
    pub(super) fn name(&self, id: u64) -> Option<&'a str> {
        if let Some(i) = self.occurrences.get(&id) {
            let by = self.tree.instances.get(*i)?.by.as_ref()?;
            return Some(if by.name.trim().is_empty() {
                &by.id
            } else {
                &by.name
            });
        }
        let i = self.parts.get(&id)?;
        let part = self.tree.instances.get(*i)?.part;
        Some(&self.tree.parts.get(part)?.name)
    }

    /// The definitions that are assemblies, in entity order.
    pub(super) fn assemblies(&self) -> impl Iterator<Item = u64> {
        self.assemblies.keys().copied()
    }

    /// Instance `i` as an assembly; `None` when nothing the practice counts is placed in it.
    fn assembly(&self, ex: &Exchange, i: usize) -> Option<Assembly> {
        let (mut children, mut n) = (0_u64, 0.0);
        let (mut origins, mut diagonals, mut fault) = (Vec3::ZERO, Vec3::ZERO, None);
        for &c in self.children.get(i)? {
            let by = self.tree.instances.get(c).and_then(|i| i.by.as_ref());
            if !by.is_some_and(|by| is_occurrence(ex, by.entity)) {
                continue;
            }
            children += 1;
            n += 1.0;
            match self.local(c) {
                Ok(local) => {
                    origins += local.translation_part();
                    diagonals += local.apply_vec(Vec3::new(1.0, 1.0, 1.0));
                }
                Err(why) => fault = fault.or(Some(why)),
            }
        }
        let notional = Notional {
            origins: origins * (1.0 / n),
            diagonals: diagonals * (1.0 / n),
        };
        (children > 0).then_some(Assembly {
            children,
            notional: fault.map_or(Ok(notional), Err),
        })
    }

    /// The map from the frame of what instance `i` places to that of the instance it is placed
    /// in; `Err`: its occurrence (or that of an assembly above it) gives no place.
    fn local(&self, i: usize) -> Result<Affine, Why> {
        let instance = self.tree.instances.get(i).ok_or(Why::NotRead)?;
        let by = instance.by.as_ref().ok_or(Why::NotRead)?.entity;
        let world = instance.world.placed();
        let parent = instance
            .parent
            .and_then(|p| self.tree.instances.get(p)?.world.placed()?.inverse());
        match (parent, world) {
            (Some(parent), Some(world)) => Ok(parent * *world),
            _ => Err(Why::Unplaced {
                occurrence: self.unplaced(i).unwrap_or(by),
            }),
        }
    }

    /// The occurrence that keeps instance `i` from having a place: the outermost at or above it
    /// that has none, as all below that one has none for its sake.
    fn unplaced(&self, mut i: usize) -> Option<u64> {
        let mut at_fault = None;
        loop {
            let instance = self.tree.instances.get(i)?;
            if instance.world.placed().is_none() {
                at_fault = instance.by.as_ref().map(|by| by.entity);
            }
            match instance.parent {
                Some(parent) if parent < i => i = parent,
                _ => return at_fault,
            }
        }
    }

    /// What the file states of definition `#definition` against what the reader placed in it.
    pub(super) fn judged(&self, definition: u64, stated: Stated) -> Judged {
        if !self.parts.contains_key(&definition) {
            return Judged::Skipped(Why::NotRead);
        }
        let assembly = self.assemblies.get(&definition);
        match stated {
            Stated::Children(stated) => {
                let found = assembly.map_or(0, |a| a.children);
                if stated == found {
                    Judged::Matches
                } else {
                    Judged::Off {
                        stated: Value::Count(stated),
                        found: Value::Count(found),
                    }
                }
            }
            Stated::Notional(stated, unit) => match assembly.map(|a| &a.notional) {
                Some(Ok(found)) => judged_notional(stated, unit, found),
                Some(Err(why)) => Judged::Skipped(*why),
                None => Judged::Skipped(Why::NoChildren),
            },
        }
    }

    /// What the bodies in and below each instance add up to, in its frame, when `own` has those
    /// of a definition's own bodies in its frame.
    pub(super) fn sums(&self, mut own: impl FnMut(u64) -> Totals) -> Vec<Totals> {
        let instances = &self.tree.instances;
        let mut out = vec![Totals::Known(Sum::NONE); instances.len()];
        // What an instance places stands after it, so it has its sum when the instance needs it.
        for (i, instance) in instances.iter().enumerate().rev() {
            let part = self.tree.parts.get(instance.part);
            let mut total = part.map_or(Totals::Unknown(Why::NotRead), |p| own(p.definition));
            for &c in self.children.get(i).map_or(&[][..], Vec::as_slice) {
                let Totals::Known(sum) = total else { break };
                total = match self.moved(c, &out) {
                    Totals::Known(more) => Totals::Known(sum.and(&more)),
                    unknown @ Totals::Unknown(_) => unknown,
                };
            }
            if let Some(slot) = out.get_mut(i) {
                *slot = total;
            }
        }
        out
    }

    /// What occurrence `#occurrence` places adds up to in the frame of the assembly it is in
    /// (`sums`: [`Self::sums`]).
    pub(super) fn of_occurrence(&self, occurrence: u64, sums: &[Totals]) -> Totals {
        match self.occurrences.get(&occurrence) {
            Some(&i) => self.moved(i, sums),
            None => Totals::Unknown(Why::NotRead),
        }
    }

    /// The sum of instance `i` in the frame it is placed in.
    fn moved(&self, i: usize, sums: &[Totals]) -> Totals {
        let Some(&Totals::Known(sum)) = sums.get(i) else {
            return sums
                .get(i)
                .copied()
                .unwrap_or(Totals::Unknown(Why::NotRead));
        };
        // Nothing there: where it is does not matter.
        if !sum.any {
            return Totals::Known(sum);
        }
        let local = match self.local(i) {
            Ok(local) => local,
            Err(why) => return Totals::Unknown(why),
        };
        let by = self.tree.instances.get(i).and_then(|i| i.by.as_ref());
        match (sum.moved(&local), by) {
            (Some(sum), _) => Totals::Known(sum),
            (None, Some(by)) => Totals::Unknown(Why::Stretched {
                occurrence: by.entity,
            }),
            (None, None) => Totals::Unknown(Why::NotRead),
        }
    }

    /// The definitions with an instance at or below one that an occurrence in `occurrences`
    /// places.
    pub(super) fn below(&self, occurrences: &[u64]) -> Vec<u64> {
        let mut wanted = vec![false; self.tree.instances.len()];
        for o in occurrences {
            if let Some(w) = self.occurrences.get(o).and_then(|&i| wanted.get_mut(i)) {
                *w = true;
            }
        }
        let mut out = Vec::new();
        for i in 0..wanted.len() {
            if wanted.get(i) != Some(&true) {
                continue;
            }
            let part = self.tree.instances.get(i).map(|i| i.part);
            if let Some(part) = part.and_then(|p| self.tree.parts.get(p)) {
                out.push(part.definition);
            }
            for &c in self.children.get(i).map_or(&[][..], Vec::as_slice) {
                if let Some(w) = wanted.get_mut(c) {
                    *w = true;
                }
            }
        }
        out
    }
}

impl Sum {
    /// These bodies moved by `map`; `None` for a map that does not scale every direction alike,
    /// which gives no area from the area alone.
    fn moved(&self, map: &Affine) -> Option<Self> {
        let [x, y, z] = map.axis_lengths();
        let scale = (x + y + z) / 3.0;
        let even = |l: f64| (l - scale).abs() <= SIMILAR * scale;
        let square = |a: Vec3, b: Vec3| a.dot(b).abs() <= SIMILAR * scale * scale;
        let (ax, ay, az) = (map.x_axis(), map.y_axis(), map.z_axis());
        if !(map.is_finite() && scale > 0.0 && even(x) && even(y) && even(z))
            || !(square(ax, ay) && square(ay, az) && square(az, ax))
        {
            return None;
        }
        let (by_area, by_volume) = (scale * scale, scale * scale * scale);
        let centre = |sum: [f64; 3], w: f64, by: f64| {
            let [x, y, z] = sum;
            let moved = map.apply_vec(Vec3::new(x, y, z)) + map.translation_part() * w;
            [moved.x * by, moved.y * by, moved.z * by]
        };
        Some(Self {
            volume: self.volume * by_volume,
            area: self.area * by_area,
            by_volume: centre(self.by_volume, self.volume, by_volume),
            by_area: centre(self.by_area, self.area, by_area),
            ..*self
        })
    }
}

/// The means over an assembly's children, in its frame (mm), of the origin of what each places
/// and of the vector (1, 1, 1) of its axes: a notional solid's centre is some way along it.
struct Notional {
    origins: Vec3,
    diagonals: Vec3,
}

/// A notional solids centroid against the children's. The practice gives the notional solid no
/// unit: a file in inches may mean ten of them, or 10 mm, and the centroid is right when it is
/// so for either.
fn judged_notional(stated: [f64; 3], unit: f64, notional: &Notional) -> Judged {
    let at = |centre: f64| {
        let c = notional.origins + notional.diagonals * centre;
        let c = [c.x, c.y, c.z];
        (apart(stated, c), c)
    };
    let (mm, own) = (at(CENTRE), at(CENTRE * unit));
    let (distance, found_at) = if own.0 < mm.0 { own } else { mm };
    let limit = NOTIONAL + DIGITS * apart(found_at, [0.0; 3]);
    // A distance that is not a number is past the limit.
    if distance <= limit {
        Judged::Matches
    } else {
        Judged::Off {
            stated: Value::Point(stated),
            found: Value::Point(found_at),
        }
    }
}
