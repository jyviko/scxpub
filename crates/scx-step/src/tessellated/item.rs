// Written for solidcorex. Apache-2.0.
//! The tessellated items a file's representations list, found before any geometry is read
//! ([`ListedMesh`]), and each read with its name, look and layers ([`ImportedMesh`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::Document;
use scx_num::budget::Stop;
use scx_p21::product::representation_params;
use scx_p21::units::UnitsFault;
use scx_p21::{Exchange, Instance, Param};

use super::facets::Reader;
use super::held::Holders;
use super::pieces::Form;
use super::soup::TessellatedMesh;
use super::{Contexts, MAX_ITEMS, MAX_LOOK_UPS, TessellatedError, is_item, kind_name};
use crate::presentation::{Presentation, Style, presentation};

/// What kind of tessellated item a mesh is read from.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeshKind {
    /// `TESSELLATED_SOLID`.
    Solid,
    /// `TESSELLATED_SHELL`.
    Shell,
    /// `TRIANGULATED_FACE` or `COMPLEX_TRIANGULATED_FACE`, listed on its own.
    Face,
    /// `TRIANGULATED_SURFACE_SET` or `COMPLEX_TRIANGULATED_SURFACE_SET`.
    SurfaceSet,
    /// `TESSELLATED_CURVE_SET`.
    CurveSet,
    /// `TESSELLATED_POINT_SET`.
    PointSet,
    /// `TESSELLATED_WIRE`.
    Wire,
    /// `TESSELLATED_GEOMETRIC_SET`: any of these together, each where a
    /// `REPOSITIONED_TESSELLATED_ITEM` puts it.
    Set,
    /// A tessellated item this crate does not read: its entity type.
    Other(String),
}

impl MeshKind {
    /// The kind of instance `e`, a tessellated item.
    pub(super) fn of(e: &Instance) -> Self {
        match Form::of(e) {
            Form::Solid => Self::Solid,
            Form::Shell => Self::Shell,
            Form::Facets { face: true, .. } => Self::Face,
            Form::Facets { face: false, .. } => Self::SurfaceSet,
            Form::Curves => Self::CurveSet,
            Form::Points => Self::PointSet,
            Form::Wire => Self::Wire,
            Form::Set => Self::Set,
            Form::Edge | Form::Vertex | Form::CubicEdge | Form::Other => Self::Other(kind_name(e)),
        }
    }
}

/// A tessellated item a representation lists, not read yet
/// ([`Imported::meshes`](crate::Imported::meshes)).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ListedMesh {
    /// The item.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// What it is.
    pub kind: MeshKind,
    /// The first representation (entity id, in id order) that lists it.
    pub representation: u64,
    /// That representation's context (entity id), if it gives one.
    pub context: Option<u64>,
    /// Millimetres per length unit of that context, as
    /// [`ReadOptions::assume_units`](crate::ReadOptions::assume_units) where it names none. A
    /// mesh has no angles, so the angle unit is not asked for.
    pub mm: Result<f64, UnitsFault>,
}

/// A mesh of the file, read ([`Import::meshes`](crate::Import::meshes)).
///
/// A mesh is not a [`Brep`](scx_brep::Brep) and is not among the bodies: where the file gives
/// a part's shape both exactly and as a mesh, the one is in
/// [`Import::built`](crate::Import::built) and the other here, and
/// [`ImportedMesh::link`] ties them. The product tree places it
/// ([`ProductTree::meshes`](crate::ProductTree::meshes)).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ImportedMesh {
    /// The tessellated item.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// What it is.
    pub kind: MeshKind,
    /// The representation it is read in ([`ListedMesh::representation`]).
    pub representation: u64,
    /// The exact body, shell, wire, face or surface it stands for (a solid's or face's
    /// `geometric_link`, a shell's `topological_link`, a wire's `geometric_model_link`), where
    /// the file gives one.
    pub link: Option<u64>,
    /// Its look, or that of what it stands for. A face with a look of its own
    /// ([`TessellatedFace::style`](super::TessellatedFace::style)) goes before it.
    pub style: Option<Arc<Style>>,
    /// The names of the layers it is assigned to, in the order of the layers' entity ids.
    pub layers: Vec<Arc<str>>,
    /// Whether the file marks it invisible.
    pub invisible: bool,
    /// Its triangles, polylines and points, or why it has none.
    pub mesh: Result<TessellatedMesh, TessellatedError>,
}

/// The name of an instance that is a representation item.
pub(super) fn name_of(e: &Instance) -> &str {
    let params = if e.is_complex() {
        e.record("REPRESENTATION_ITEM").unwrap_or_default()
    } else {
        e.params()
    };
    params.first().and_then(Param::as_str).unwrap_or_default()
}

/// The items and context of an instance that is a representation of a shape: any but a
/// `DRAUGHTING_MODEL`, whose items are drawn annotations.
fn shape_representation(e: &Instance) -> Option<(&[Param], Option<u64>)> {
    let p = representation_params(e)?;
    if e.record("DRAUGHTING_MODEL").is_some() {
        return None;
    }
    Some((p.get(1)?.as_list()?, p.get(2).and_then(Param::as_ref_id)))
}

/// The items of `e`, a solid, shell, wire or set; nothing of any other item.
pub(super) fn items_of(e: &Instance) -> &[Param] {
    match Form::of(e).children(e) {
        Some(Ok(items)) => items,
        _ => &[],
    }
}

/// A representation of a shape.
struct Representation<'a> {
    id: u64,
    context: Option<u64>,
    /// The tessellated items it lists.
    items: Vec<(u64, &'a Instance)>,
}

/// The file's representations of shapes, in id order.
fn representations(ex: &Exchange) -> Vec<Representation<'_>> {
    let all = ex.in_id_order();
    let read = |(id, e)| {
        let (listed, context) = shape_representation(e)?;
        let ids = listed.iter().filter_map(Param::as_ref_id);
        let items = ids.filter_map(|item| Some((item, ex.get(item).filter(|e| is_item(e))?)));
        Some(Representation {
            id,
            context,
            items: items.collect(),
        })
    };
    all.iter().filter_map(read).collect()
}

/// What a read of `meshes` answers for: each of a kind that is read, and the tessellated items a
/// solid, shell, wire or set of them has, itself or in a set.
pub(crate) fn parts(ex: &Exchange, meshes: &[ListedMesh]) -> BTreeSet<u64> {
    let read = meshes
        .iter()
        .filter(|m| !matches!(m.kind, MeshKind::Other(_)));
    let mut todo: Vec<u64> = read.map(|m| m.entity).collect();
    let mut parts = BTreeSet::new();
    while let Some(id) = todo.pop() {
        if let Some(e) = ex.get(id).filter(|e| is_item(e))
            && parts.insert(id)
        {
            todo.extend(items_of(e).iter().filter_map(Param::as_ref_id));
        }
    }
    parts
}

/// Whether `e` is a drawn annotation.
fn is_drawn(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        matches!(
            r.name.as_str(),
            "TESSELLATED_ANNOTATION_OCCURRENCE" | "STYLED_TESSELLATED_ITEM_WITH_COLOURS"
        )
    })
}

/// The meshes of the file, by entity id: every tessellated item a representation lists but
/// the drawn annotations, and those that a solid, shell, wire or set beside them has already.
/// One that another representation lists alone is a mesh of its own, and so is one beside a
/// solid, shell, wire or set that does not read. With them, the solids, shells, wires and sets
/// that have a listed item.
pub(crate) fn listed(ex: &Exchange, contexts: &mut Contexts<'_>) -> (Vec<ListedMesh>, Holders) {
    let representations = representations(ex);
    let items: BTreeMap<u64, &Instance> = representations
        .iter()
        .flat_map(|r| r.items.iter().copied())
        // One that is no mesh takes the place of none.
        .filter(|(_, e)| !is_drawn(e))
        .collect();
    let mut holders = Holders::new(ex, &items);
    let mut all = BTreeMap::new();
    let ids = |r: &Representation<'_>| r.items.iter().map(|(item, _)| *item).collect();
    let of: Vec<BTreeSet<u64>> = representations.iter().map(ids).collect();
    // Where the units do not read no item does, and one that has others says so for them.
    let mut nowhere = BTreeMap::new();
    for (at, (r, items)) in representations.iter().zip(&of).enumerate() {
        if contexts.length(r.context).is_err() {
            nowhere.insert(at, holders.had(items));
        }
    }
    let mut reader = Reader::new(ex);
    let mut left = MAX_LOOK_UPS;
    holders.keep_read(&of, &nowhere, |holder, at| {
        let context = representations.get(at).and_then(|r| r.context);
        let Ok(mm) = contexts.length(context) else {
            return false;
        };
        // All are looked through for as many items together; the rest is taken to read.
        let read = reader.reads(holder, mm, left);
        left -= left.min(MAX_ITEMS) - reader.items;
        read != Some(false)
    });
    for (at, (r, items)) in representations.iter().zip(&of).enumerate() {
        let had = nowhere.remove(&at).unwrap_or_else(|| holders.had(items));
        for &item in items.difference(&had) {
            all.entry(item).or_insert((r.id, r.context));
        }
    }
    // The tree asks again where it places those that are meshes.
    let holders = holders.only(|item| all.contains_key(item));
    let meshes = all
        .into_iter()
        .filter_map(|(entity, (representation, context))| {
            let e = ex.get(entity)?;
            (!is_drawn(e)).then(|| ListedMesh {
                entity,
                name: name_of(e).to_owned(),
                kind: MeshKind::of(e),
                representation,
                context,
                mm: contexts.length(context),
            })
        })
        .collect();
    (meshes, holders)
}

/// Reads each of `listed` ([`Imported::meshes`](crate::Imported::meshes)) in millimetres
/// within `doc`, with its look and layers, in the same order. The limits of a read ([`Reader`])
/// are for all of them together. One that does not read says why and the rest are read, until
/// `stop` is set: every one after that is [`TessellatedError::Cancelled`].
#[must_use]
pub fn read(
    ex: &Exchange,
    listed: &[ListedMesh],
    doc: &Document,
    stop: &Stop,
) -> Vec<ImportedMesh> {
    if listed.is_empty() {
        return Vec::new();
    }
    let Presentation {
        styles,
        layers,
        invisible,
    } = presentation(ex);
    let mut on: BTreeMap<u64, Vec<Arc<str>>> =
        listed.iter().map(|m| (m.entity, Vec::new())).collect();
    for layer in layers {
        let name: Arc<str> = layer.name.into();
        for item in layer.items {
            if let Some(names) = on.get_mut(&item)
                && names.last().is_none_or(|last| !Arc::ptr_eq(last, &name))
            {
                names.push(Arc::clone(&name));
            }
        }
    }
    let styles = styles.into_iter().map(|(id, s)| (id, Arc::new(s)));
    let mut reader = Reader::styled(ex, styles.collect());
    listed
        .iter()
        .map(|m| {
            let link = ex.get(m.entity).and_then(|e| Form::of(e).link(e));
            let mesh = if stop.is_set() {
                Err(TessellatedError::Cancelled { entity: m.entity })
            } else {
                m.mm.map_err(|fault| TessellatedError::Units {
                    representation: m.representation,
                    fault,
                })
                .and_then(|mm| reader.read(m.entity, mm, doc))
            };
            ImportedMesh {
                entity: m.entity,
                name: m.name.clone(),
                kind: m.kind.clone(),
                representation: m.representation,
                link,
                style: reader.style(&[Some(m.entity), link]),
                layers: on.remove(&m.entity).unwrap_or_default(),
                invisible: invisible.contains(&m.entity),
                mesh,
            }
        })
        .collect()
}
