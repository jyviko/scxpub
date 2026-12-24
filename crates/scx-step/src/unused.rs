// Written for solidcorex.
//! What a file holds and no reader of this crate takes, so that an import says what it left
//! behind: one [`ImportWarning::Unused`] a kind of content, with the number of its records and
//! the first one's entity id.
//!
//! The readers take entities by kind, so a record is told by its kind (`kinds.rs`):
//!
//! - a kind no reader takes stands in a named group ([`GROUPS`]): the drawn annotations, the
//!   saved views, the free curves;
//! - a kind a reader takes, or that only serves other records (a point, a unit, a style, a
//!   link), is not reported ([`KNOWN`], [`LINKS`]);
//! - any other kind is reported by its own entity name.
//!
//! Four things the kind does not say are looked up. A body is unused where the read neither
//! took nor skipped it (its representation belongs to no product). What a constructive
//! geometry representation lists is construction geometry, and a curve or surface a shape
//! representation lists by itself is a free one, also where PMI names it: the PMI read gives
//! its entity id, nothing gives its shape. One that a body of the read is made of is used. A
//! document that stands for a product is read as that product.
//!
//! **A record is counted once, as the outermost thing it belongs to**, of whatever group. A
//! callout holds its annotations and they their curves: that is one callout, not a callout,
//! three annotations and three curve sets ([`Kinds::held`]).
//!
//! What is not told: a property without a `GENERAL_PROPERTY` (its values may be read as
//! validation or material, by name), a point a shape representation lists (a centroid for
//! validation is given so), a placement among construction geometry (every such list has its
//! origin's), and the links themselves.

mod kinds;

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use scx_num::hash::FixedState;
use scx_p21::product::{body_kind, representation_params};
use scx_p21::{Exchange, Instance, Param, Record};

use crate::report::ImportWarning;
use crate::tessellated;
use kinds::{GROUPS, KNOWN, LINKS};

/// The most groups an import names; past it, [`ImportWarning::UnusedInAll`] gives the totals.
pub const MAX_UNUSED: usize = 100;

/// The curves of [`KNOWN`] (ISO 10303-42 `curve` and its subtypes) and the edges they are the
/// shape of, which a shape representation may list by themselves.
const CURVES: [&str; 38] = [
    "BEZIER_CURVE",
    "BOUNDARY_CURVE",
    "BOUNDED_CURVE",
    "BOUNDED_PCURVE",
    "BOUNDED_SURFACE_CURVE",
    "B_SPLINE_CURVE",
    "B_SPLINE_CURVE_WITH_KNOTS",
    "CIRCLE",
    "COMPOSITE_CURVE",
    "COMPOSITE_CURVE_ON_SURFACE",
    "CONIC",
    "CURVE",
    "CURVE_REPLICA",
    "EDGE",
    "EDGE_CURVE",
    "EDGE_LOOP",
    "ELLIPSE",
    "HYPERBOLA",
    "INTERSECTION_CURVE",
    "LINE",
    "OFFSET_CURVE_2D",
    "OFFSET_CURVE_3D",
    "OPEN_PATH",
    "ORIENTED_EDGE",
    "ORIENTED_PATH",
    "OUTER_BOUNDARY_CURVE",
    "PARABOLA",
    "PATH",
    "PCURVE",
    "POLYLINE",
    "QUASI_UNIFORM_CURVE",
    "RATIONAL_B_SPLINE_CURVE",
    "SEAM_CURVE",
    "SEAM_EDGE",
    "SUBEDGE",
    "SURFACE_CURVE",
    "TRIMMED_CURVE",
    "UNIFORM_CURVE",
];

/// The surfaces of [`KNOWN`] (ISO 10303-42 `surface` and its subtypes) and the faces and shells
/// they are the shape of, which a shape representation may list by themselves.
const SURFACES: [&str; 31] = [
    "ADVANCED_FACE",
    "BEZIER_SURFACE",
    "BOUNDED_SURFACE",
    "B_SPLINE_SURFACE",
    "B_SPLINE_SURFACE_WITH_KNOTS",
    "CLOSED_SHELL",
    "CONICAL_SURFACE",
    "CURVE_BOUNDED_SURFACE",
    "CYLINDRICAL_SURFACE",
    "DEGENERATE_TOROIDAL_SURFACE",
    "ELEMENTARY_SURFACE",
    "FACE",
    "FACE_SURFACE",
    "OFFSET_SURFACE",
    "OPEN_SHELL",
    "ORIENTED_CLOSED_SHELL",
    "ORIENTED_FACE",
    "ORIENTED_OPEN_SHELL",
    "PLANE",
    "QUASI_UNIFORM_SURFACE",
    "RATIONAL_B_SPLINE_SURFACE",
    "RECTANGULAR_COMPOSITE_SURFACE",
    "RECTANGULAR_TRIMMED_SURFACE",
    "SPHERICAL_SURFACE",
    "SURFACE",
    "SURFACE_OF_LINEAR_EXTRUSION",
    "SURFACE_OF_REVOLUTION",
    "SURFACE_REPLICA",
    "SWEPT_SURFACE",
    "TOROIDAL_SURFACE",
    "UNIFORM_SURFACE",
];

/// The one shape representation of [`KNOWN`] that lists curves and does not end as the others.
const WIREFRAME_2D: &str = "GEOMETRICALLY_BOUNDED_2D_WIREFRAME_REPRESENTATION";

/// The records that only place others or join them to one curve, edge set, face or surface:
/// what holds one holds what stands in it, as with [`CURVES`] and [`SURFACES`].
const THROUGH: [&str; 11] = [
    "COMPOSITE_CURVE_SEGMENT",
    "CONNECTED_EDGE_SET",
    "CONNECTED_FACE_SET",
    "FACE_BOUND",
    "FACE_OUTER_BOUND",
    "LOOP",
    "MAPPED_ITEM",
    "REPARAMETRISED_COMPOSITE_CURVE_SEGMENT",
    "REPRESENTATION_MAP",
    "SURFACE_PATCH",
    "SYMBOL_REPRESENTATION_MAP",
];

/// The group of an unused record: a named one, or its kind's own name.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Group<'a> {
    /// Bodies no product's representation lists.
    Bodies,
    /// What a constructive geometry representation lists.
    Construction,
    /// Surfaces a shape representation lists by themselves.
    Surfaces,
    /// [`GROUPS`]' entry of this index.
    Table(usize),
    /// A kind neither table names.
    Kind(&'a str),
}

impl<'a> Group<'a> {
    fn name(self) -> &'a str {
        match self {
            Self::Bodies => "bodies",
            Self::Construction => "construction geometry",
            Self::Surfaces => "surfaces",
            Self::Table(i) => GROUPS.get(i).map_or("", |(name, _)| name),
            Self::Kind(name) => name,
        }
    }
}

/// The warnings of what `ex` holds unused, `taken` being the bodies the read took or skipped:
/// the named groups in the tables' order, then the other kinds by their first record; at most
/// [`MAX_UNUSED`], and the totals where there are more.
pub(crate) fn warnings(ex: &Exchange, taken: &BTreeSet<u64>) -> Vec<ImportWarning> {
    let kinds = Kinds::new(ex);
    let mut unused: Vec<(u64, Group<'_>)> = Vec::new();
    for (id, e) in ex.in_id_order().iter() {
        if let Some(group) = kinds.group(id, e, taken) {
            unused.push((id, group));
        }
    }
    let held = kinds.held(&unused);
    let used = kinds.used(taken);
    // Each group's number of records and the first of them.
    let mut groups: BTreeMap<Group<'_>, (usize, u64)> = BTreeMap::new();
    for (id, group) in unused {
        // Construction geometry a body is made of too is not read as construction geometry.
        if !held.contains(&id) && (group == Group::Construction || !used.contains(&id)) {
            groups.entry(group).or_insert((0, id)).0 += 1;
        }
    }
    let records = groups.values().map(|(count, _)| count).sum();
    let mut groups: Vec<_> = groups.into_iter().collect();
    // The named groups stand first, in order; the other kinds follow by their first record.
    groups.sort_by_key(|(group, (_, first))| match group {
        Group::Kind(_) => (1, *first),
        _ => (0, 0),
    });
    let all = groups.len();
    let mut out: Vec<ImportWarning> = groups
        .into_iter()
        .take(MAX_UNUSED)
        .map(|(group, (count, first))| ImportWarning::Unused {
            what: group.name().to_owned(),
            count,
            first,
        })
        .collect();
    if all > MAX_UNUSED {
        out.push(ImportWarning::UnusedInAll {
            groups: all,
            records,
        });
    }
    out
}

/// What tells whether a record of a file is used.
struct Kinds<'a> {
    ex: &'a Exchange,
    /// Every kind the tables name: `None` a known one.
    table: HashMap<&'static str, Option<usize>, FixedState>,
    /// The records whose place says what they are.
    placed: BTreeMap<u64, Group<'a>>,
    /// The documents that stand for a product.
    products: BTreeSet<u64>,
}

impl<'a> Kinds<'a> {
    fn new(ex: &'a Exchange) -> Self {
        let mut table = HashMap::with_hasher(FixedState);
        table.extend(KNOWN.iter().map(|k| (*k, None)));
        for (i, (_, kinds)) in GROUPS.iter().enumerate() {
            table.extend(kinds.iter().map(|k| (*k, Some(i))));
        }
        let mut kinds = Self {
            ex,
            table,
            placed: BTreeMap::new(),
            products: BTreeSet::new(),
        };
        kinds.place();
        kinds
    }

    /// Fills [`Self::placed`] and [`Self::products`], in one pass over the file.
    fn place(&mut self) {
        let curves = GROUPS.iter().position(|(name, _)| *name == "curves");
        for (_, e) in self.ex.instances() {
            if e.name() == "DOCUMENT_PRODUCT_EQUIVALENCE" {
                let document = e.params().get(2).and_then(Param::as_ref_id);
                let is = |d: &u64| self.ex.get(*d).is_some_and(|e| e.has("DOCUMENT"));
                self.products.extend(document.filter(is));
                continue;
            }
            let construction = e.has("CONSTRUCTIVE_GEOMETRY_REPRESENTATION");
            let shape =
                |r: &Record| r.name.ends_with("SHAPE_REPRESENTATION") || r.name == WIREFRAME_2D;
            if !construction && !e.records().iter().any(shape) {
                continue;
            }
            let items = representation_params(e)
                .and_then(|p| p.get(1))
                .and_then(Param::as_list)
                .unwrap_or(&[]);
            for id in items.iter().filter_map(Param::as_ref_id) {
                let Some(item) = self.ex.get(id) else {
                    continue;
                };
                let is = |kinds: &[&str]| kinds.iter().any(|k| item.has(k));
                if construction {
                    if is_construction(item) {
                        self.placed.insert(id, Group::Construction);
                    }
                } else if let Some(curves) = curves
                    && is(&CURVES)
                {
                    self.placed.entry(id).or_insert(Group::Table(curves));
                } else if is(&SURFACES) {
                    self.placed.entry(id).or_insert(Group::Surfaces);
                }
            }
        }
    }

    /// The group `#id` is unused in, by itself: `None` where a reader takes it, or it only
    /// serves others.
    fn group(&self, id: u64, e: &'a Instance, taken: &BTreeSet<u64>) -> Option<Group<'a>> {
        if e.records().iter().any(|r| body_kind(&r.name).is_some()) {
            return (!taken.contains(&id)).then_some(Group::Bodies);
        }
        if let Some(placed) = self.placed.get(&id) {
            return Some(*placed);
        }
        let mut other = None;
        for r in e.records() {
            match self.table.get(r.name.as_str()) {
                Some(Some(_)) if self.products.contains(&id) => return None,
                Some(Some(i)) => return Some(Group::Table(*i)),
                Some(None) => {}
                None if LINKS.iter().any(|l| r.name.ends_with(l)) => {}
                None => other = other.or(Some(Group::Kind(&r.name))),
            }
        }
        other
    }

    /// Whether what holds `e` holds what `e` refers to: a kind no reader takes, geometry, or a
    /// record that only places or joins others. The walk ends at every other known kind: past a
    /// shape aspect or a product stands the rest of the file.
    fn holds(&self, e: &Instance) -> bool {
        e.records().iter().any(|r| {
            let name = r.name.as_str();
            THROUGH.contains(&name)
                || CURVES.contains(&name)
                || SURFACES.contains(&name)
                || match self.table.get(name) {
                    Some(group) => group.is_some(),
                    None => !LINKS.iter().any(|l| name.ends_with(l)),
                }
        })
    }

    /// The records that belong to a record of `unused`, by the references from it down.
    ///
    /// An unknown kind holds nothing by itself: what it refers to may be what it only points
    /// at. Nor does an attribute (`ID_ATTRIBUTE`), which names the record it refers to. Of
    /// records that refer to one another in a ring, the first stays outside, unless something
    /// outside the ring holds it. A body belongs to nothing: it is reported wherever it stands.
    fn held(&self, unused: &[(u64, Group<'a>)]) -> HashSet<u64, FixedState> {
        let names = |e: &Instance| e.name().ends_with("_ATTRIBUTE");
        let holders = unused.iter().filter(|(id, group)| {
            !matches!(group, Group::Kind(_)) && !self.ex.get(*id).is_none_or(names)
        });
        // In file order, the holders no earlier one reaches: the first of a ring, and any that
        // only a later one holds. Then those from the last to the first: no earlier one reaches
        // a later, so what is still outside is what no other holds.
        let (_, outside) = self.walk(holders.map(|(id, _)| *id));
        self.walk(outside.into_iter().rev()).0
    }

    /// What the bodies `taken` are made of, where the file lists curves or surfaces by
    /// themselves that may be among it.
    fn used(&self, taken: &BTreeSet<u64>) -> HashSet<u64, FixedState> {
        if self.placed.values().all(|g| *g == Group::Construction) {
            return HashSet::with_hasher(FixedState);
        }
        self.walk(taken.iter().copied()).0
    }

    /// From each of `starts` in turn, down what it holds: the records held, and the starts that
    /// no earlier one holds.
    fn walk(&self, starts: impl Iterator<Item = u64>) -> (HashSet<u64, FixedState>, Vec<u64>) {
        let mut held = HashSet::with_hasher(FixedState);
        let mut outside = HashSet::with_hasher(FixedState);
        let mut order = Vec::new();
        let mut open = Vec::new();
        for start in starts {
            if held.contains(&start) || !outside.insert(start) {
                continue;
            }
            order.push(start);
            open.push(start);
            while let Some(id) = open.pop() {
                let records = self.ex.get(id).map_or(&[][..], Instance::records);
                for r in records.iter().flat_map(|r| &r.params).flat_map(refs) {
                    let holds = |e: &Instance| self.placed.contains_key(&r) || self.holds(e);
                    if !outside.contains(&r)
                        && !held.contains(&r)
                        && self.ex.get(r).is_some_and(holds)
                    {
                        held.insert(r);
                        open.push(r);
                    }
                }
            }
        }
        (held, order)
    }
}

/// Whether an item of a constructive geometry representation is construction geometry: not a
/// body, a tessellated item or a placement, which have groups and readers of their own.
fn is_construction(item: &Instance) -> bool {
    !item.records().iter().any(|r| {
        body_kind(&r.name).is_some()
            || tessellated::is_name(&r.name)
            || r.name.contains("PLACEMENT")
    })
}

/// The entity ids a parameter refers to, at any depth.
fn refs(p: &Param) -> impl Iterator<Item = u64> {
    let mut open = vec![p];
    core::iter::from_fn(move || {
        while let Some(p) = open.pop() {
            match p {
                Param::Ref(id) => return Some(*id),
                Param::List(l) => open.extend(l.iter().rev()),
                Param::Typed { value, .. } => open.push(value),
                _ => {}
            }
        }
        None
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every known kind whose name ends as a curve's or a surface's is one of [`CURVES`] or
    /// [`SURFACES`], but for the points, the style and the curve on a surface that end so too.
    #[test]
    fn the_curves_and_surfaces_are_all_there() {
        for kinds in [&CURVES[..], &SURFACES, &THROUGH] {
            assert!(kinds.is_sorted());
            assert!(kinds.iter().all(|k| KNOWN.contains(k)));
        }
        let named = |end: &str, kinds: &[&str]| -> Vec<&str> {
            let of = KNOWN.iter().filter(|k| k.ends_with(end));
            of.filter(|k| !kinds.contains(k)).copied().collect()
        };
        assert_eq!(
            named("CURVE", &CURVES),
            [
                "DEGENERATE_PCURVE",
                "EVALUATED_DEGENERATE_PCURVE",
                "POINT_ON_CURVE",
                "SURFACE_STYLE_SEGMENTATION_CURVE",
            ]
        );
        assert_eq!(
            named("SURFACE", &SURFACES),
            ["COMPOSITE_CURVE_ON_SURFACE", "POINT_ON_SURFACE"]
        );
    }
}
