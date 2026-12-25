// Written for solidcorex (docs/research/74-step6-idiom-prep.md §6.3, §27). Ports the walk of
// the pin's `step_assembly.rs` (`placed_bodies`), with its guesses made typed.
//! The product structure as a tree of placed instances: the parts a file defines, every use of
//! a part in an assembly, and every body with the placement that puts it in the file's world
//! frame.
//!
//! [`scx_p21::product`] keeps placements exactly as the file writes them. This module forms
//! their maps and composes them down the tree; it computes no body geometry. Placements are
//! [`Affine`] maps from a part's own frame to the world, in millimetres (p21 has scaled every
//! length), column-vector convention: a child's world map is its parent's after its own,
//! `parent * local`.
//!
//! Nothing is guessed. Where the file does not say how a part sits (an occurrence with no
//! placement, a relationship that is not about the child, two different placements, a frame
//! with no direction), the instance's [`World`] is [`World::Unplaced`] with the cause, the
//! bodies below it are still listed (with the same cause), and the file is still read. A root
//! part is the world frame by definition.
//!
//! What cannot be walked is left out and said, never the whole tree (row PF5012, the pin's
//! kernel walk `node` and `rep_bodies`, `step_in/mod.rs`): an assembly use that cycles or nests
//! too deep, instances past [`MAX_VISITS`], a chain of mapped items past
//! [`MAX_ASSEMBLY_DEPTH`], a mapped item that cannot be read or whose placement is not finite,
//! bodies placed past [`MAX_PLACED`], and meshes placed past
//! [`MAX_PLACED_MESHES`](tessellated::MAX_PLACED_MESHES). Each is an [`ImportWarning`]; the
//! bodies and meshes the file lists are still read, placed or not.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::P21Error;
use scx_p21::error::{EntityCause, Limit};
use scx_p21::part42::geom::Placement;
use scx_p21::product::{
    BodyKind, Definition, Frame, Item, ItemKind, MAX_ASSEMBLY_DEPTH, MAX_VISITS, Occurrence,
    Operator, ProductStructure, Transformation,
};
use scx_p21::units::UnitsFault;

use crate::error::StepError;
use crate::external::ExternalFile;
use crate::report::{ImportWarning, MappedFault};
use crate::shapes::{self, Alternatives, Given, PartShape, Shapes};
use crate::tessellated::{self, Holders, PlacedMesh};

/// The most bodies the tree places: the pin's `MAX_BODIES` (10 000, `import_records`, which
/// its kernel walk stops at, "more than 10000 bodies: the rest are left out"). Past it the
/// rest are left out ([`ImportWarning::BodiesLeftOut`]).
pub const MAX_PLACED: usize = 10_000;

/// The most bodies, meshes and mapped items the walk looks at, over all the uses of all
/// representations: a hundred for each of [`MAX_VISITS`]. Those past a limit are looked at too.
const MAX_LOOKED_AT: usize = 100 * MAX_VISITS;

/// A product (`PRODUCT_DEFINITION` with its `PRODUCT`): a part or an assembly, defined once.
#[derive(Clone, Debug, PartialEq)]
pub struct Part {
    /// The `PRODUCT_DEFINITION` (entity id).
    pub definition: u64,
    /// Its `id` attribute.
    pub id: String,
    /// The `PRODUCT`'s name.
    pub name: String,
    /// The `PRODUCT_DEFINITION`'s description (empty: none). A file may describe a part on any
    /// of its three entities, so each is given as the file has it and the caller chooses.
    pub description: String,
    /// The `PRODUCT_DEFINITION_FORMATION`'s description (empty: none).
    pub formation_description: String,
    /// The `PRODUCT`'s description (empty: none).
    pub product_description: String,
    /// The `PRODUCT`'s id, its part number as the file gives it (empty: none).
    pub part_number: String,
    /// The `PRODUCT_DEFINITION_FORMATION`'s id, its revision as the file gives it (empty: none).
    pub revision: String,
    /// The files outside this one the file names for it, in entity order of the records that
    /// give them to it; those of a managed document stand where the document is given to the
    /// part, in the order in which it is given them ([`crate::external`]).
    pub external_files: Vec<ExternalFile>,
}

/// The assembly occurrence that places an [`Instance`] in its parent.
#[derive(Clone, Debug, PartialEq)]
pub struct Use {
    /// The occurrence (entity id).
    pub entity: u64,
    /// Its `id`.
    pub id: String,
    /// Its `name`.
    pub name: String,
    /// Its reference designator, when it has one.
    pub reference_designator: Option<String>,
}

/// One use of a part: a node of the expanded assembly tree.
#[derive(Clone, Debug, PartialEq)]
pub struct Instance {
    /// The part used (index into [`ProductTree::parts`]).
    pub part: usize,
    /// The occurrence that places it; `None` for a root.
    pub by: Option<Use>,
    /// The instance it is used in (index into [`ProductTree::instances`]); `None` for a root.
    pub parent: Option<usize>,
    /// Where it is in the file's world frame.
    pub world: World,
}

/// Where something sits in the file's world frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum World {
    /// A map from its own frame to the world, in millimetres. Not necessarily rigid: the file's
    /// transformation operators may scale, and a body listed in a representation whose length
    /// unit differs from the one it was read in carries the ratio of the two.
    Placed(Affine),
    /// The file does not give a placement, or gives one that cannot be formed.
    Unplaced(Unplaced),
}

impl World {
    /// The placement, when there is one.
    #[must_use]
    pub const fn placed(&self) -> Option<&Affine> {
        match self {
            Self::Placed(a) => Some(a),
            Self::Unplaced(_) => None,
        }
    }
}

/// Why a placement is not known.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Unplaced {
    /// The occurrence has no `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`, or none that can be read
    /// ([`ImportWarning::RecordLeftOut`] names that one).
    NoRelationship {
        /// The occurrence (entity id).
        occurrence: u64,
    },
    /// None of the occurrence's relationships carries a transformation.
    NoTransformation {
        /// The first relationship (entity id).
        link: u64,
    },
    /// A relationship's two representations are not exactly one of the child's and something
    /// else, so which side the child is on is not decided.
    NotAboutChild {
        /// The relationship (entity id).
        link: u64,
    },
    /// The occurrence's relationships place the child differently.
    Several {
        /// The occurrence (entity id).
        occurrence: u64,
    },
    /// A placement or operator whose directions or scales do not make a regular map (a zero or
    /// parallel axis, a zero scale), or one whose inverse is not proved to exist.
    Degenerate {
        /// The entity (a relationship, its transformation, a representation map or a mapped
        /// item).
        entity: u64,
    },
    /// The length unit of the representation that lists the body is missing or contradictory,
    /// so the size of its numbers against the body's own is not known.
    Units {
        /// The representation (entity id).
        representation: u64,
        /// What its context lacks.
        fault: UnitsFault,
    },
}

/// A body listed by the product structure, and where it is.
#[derive(Clone, Debug, PartialEq)]
pub struct PlacedBody {
    /// The body (entity id): a `MANIFOLD_SOLID_BREP`, `SHELL_BASED_SURFACE_MODEL`, ...
    pub body: u64,
    /// What kind of body the representation lists it as.
    pub kind: BodyKind,
    /// The representation that lists it here (entity id).
    pub representation: u64,
    /// The instance whose shape it is part of (index into [`ProductTree::instances`]).
    pub instance: usize,
    /// Which representation of its part's shape it is from (index into
    /// [`ProductTree::shapes`]).
    pub shape: usize,
    /// The mapped items it is reached through, outermost first (entity ids): empty for a body
    /// the instance's own representation lists. Two placements of one body in one instance
    /// differ here.
    pub mapped_by: Vec<u64>,
    /// Where it is.
    pub world: World,
    /// Its place in [`ProductTree::placed`] as that list once was: with the bodies of
    /// [`ProductTree::alternatives`] and [`ProductTree::placed_layers`] among the others, by
    /// instance, then by representation of all its shapes. A place saved from that list is found
    /// by looking for this number in the three.
    ///
    /// A body that the main shape and an alternative list, or two alternatives, had one place:
    /// the first of them here has its number, the main shape's before the others, where the two
    /// list it in one length unit; else the one of the unit it was placed in. A body that had no
    /// place has a number past them ([`ProductTree::old_places`]), so no two of a file have the same.
    pub number: usize,
}

/// How long the list was that [`PlacedBody::number`] gives the places of
/// ([`ProductTree::old_places`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OldPlaces {
    /// It had this many places: the numbers below it are places of that list, those from it on
    /// are not.
    Counted(usize),
    /// The walk that counts them ended at its limit of items looked at, which the old one did not
    /// have. A body here with a number below [`MAX_PLACED`] has that place, and one that the count
    /// did not come to has a number from there on. Which other places there were is not known: a
    /// saved one that no body here has can be that of a body left out, and what a program counted
    /// on after the list is not to be found by its place.
    Unknown,
}

impl Default for OldPlaces {
    fn default() -> Self {
        Self::Counted(0)
    }
}

/// The product structure of a file: its parts, the assembly expanded into instances, and every
/// body placed.
///
/// The order is the file's, and deterministic: roots in definition order, each instance
/// followed by its occurrences' instances in occurrence order, bodies by instance, then by
/// representation id, then by item order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ProductTree {
    /// Every definition, in definition entity order.
    pub parts: Vec<Part>,
    /// The expanded tree: a part used `n` times is `n` instances.
    pub instances: Vec<Instance>,
    /// Every body of every instance's main shape, with its placement. A body used `n` times is
    /// `n` entries.
    pub placed: Vec<PlacedBody>,
    /// The bodies of the shapes the file marks alternatives ([`PartShape::alternative`]), placed
    /// likewise: the parts of [`ProductTree::placed`] once more, with the same body where an
    /// alternative and the main shape both list it.
    pub alternatives: Vec<PlacedBody>,
    /// Every mesh of every instance, with its placement, in the order of
    /// [`ProductTree::placed`], the alternatives of an instance after its main shape. A shape
    /// the file gives both exactly and as a mesh is in both. An item is not placed where a
    /// solid, shell, wire or set of the same shape that has it is.
    pub meshes: Vec<PlacedMesh>,
    /// The shapes these are from, in the order met, then those only
    /// [`ProductTree::placed_layers`] are from.
    pub shapes: Vec<PartShape>,
    /// The placements an instance once had and has no more, in the order of their numbers
    /// ([`PlacedBody::number`]): of the layers of composite parts that a plain relationship says
    /// are of its shape, and of what a mapped item copied of an alternative beside the shape it
    /// maps. They are no bodies of the part; a place saved then is found by them.
    pub placed_layers: Vec<PlacedBody>,
    /// How many places [`ProductTree::placed`] had when it held all of these
    /// ([`PlacedBody::number`]). A place none of the lists has is that of an instance the file no
    /// longer gives: a layer's, or that of a part whose main shape is only there to be copied by
    /// others.
    ///
    /// That list ended at [`MAX_PLACED`] too, for all shapes together and with a body that two
    /// representations of one shape list counted twice, so this can be less than the length of
    /// `placed` in a file with one list too.
    pub old_places: OldPlaces,
}

impl ProductTree {
    /// The placed bodies of the instance `instance`, in order.
    pub fn bodies_of(&self, instance: usize) -> impl Iterator<Item = &PlacedBody> {
        self.placed.iter().filter(move |p| p.instance == instance)
    }

    /// The placements of the body `body` (entity id), one per use, in order.
    pub fn placements_of(&self, body: u64) -> impl Iterator<Item = &PlacedBody> {
        self.placed.iter().filter(move |p| p.body == body)
    }
}

type Result<T> = core::result::Result<T, StepError>;

/// The most steps the search for mapped template products takes ([`Walk::templates`]): the
/// pin's `MAX_CLOSURE_WORK` (`1 << 16`, kernel `step_in/mod.rs`), the bound on its extra
/// representation walks; past it every root is read.
const TEMPLATE_WORK: usize = 1 << 16;

/// Length factors (millimetres per file unit) of representations, or the fault of the context
/// that has none.
pub(crate) type LengthOf = BTreeMap<u64, core::result::Result<f64, UnitsFault>>;

/// The length factors of the representations that list a body, and of those that list a mesh or a
/// mapped item. A context whose angle unit is missing or wrong has none for a body, which has
/// angles, and one for a mesh or a placement, which have none.
#[derive(Debug, Default)]
pub(crate) struct Lengths {
    pub(crate) bodies: LengthOf,
    pub(crate) meshes: LengthOf,
}

/// Expand `ps`. `lengths` has the length factor of each representation that lists a body, and
/// of each that lists one of `meshes`: a body is read in the units of the first representation
/// (in id order) that lists it, a mesh in those of the representation `meshes` gives it, so an
/// instance placed through another representation with a different length unit is scaled by the
/// ratio. `holders` tells which of the meshes are items that a solid or set placed with them
/// has. `read_in` has the representation of each body that is read in another than the first.
/// The shapes in `alternatives` ([`shapes::kept_apart`]) are kept apart from the parts' main
/// ones; with none, every shape is a main one. `plain` has the
/// [`plain_links`] of `ps`.
pub(crate) fn tree(
    ps: &ProductStructure,
    plain: &[Vec<usize>],
    lengths: &Lengths,
    read_in: BTreeMap<u64, u64>,
    meshes: &BTreeMap<u64, u64>,
    holders: &mut Holders,
    alternatives: &Alternatives,
) -> Result<(ProductTree, Vec<ImportWarning>)> {
    let (look_at, once) = (MAX_LOOKED_AT, false);
    tree_within(
        ps,
        plain,
        lengths,
        read_in,
        meshes,
        holders,
        alternatives,
        look_at,
        once,
    )
}

/// The tree in which a file's bodies have their old places ([`number_as`]): `whole` with all its
/// shapes main ones, no meshes, and an item that a representation lists twice walked twice, as it
/// once was.
pub(crate) fn old_tree(
    whole: &ProductStructure,
    lengths: &Lengths,
    read_in: BTreeMap<u64, u64>,
) -> Result<ProductTree> {
    let (tree, _) = tree_within(
        whole,
        &plain_links(whole),
        lengths,
        read_in,
        &BTreeMap::new(),
        &mut Holders::default(),
        &Alternatives::new(),
        MAX_LOOKED_AT,
        true,
    )?;
    Ok(tree)
}

/// [`tree`], with `look_at` for [`MAX_LOOKED_AT`]; or [`old_tree`], where `once`.
#[allow(clippy::too_many_arguments)]
fn tree_within<'a>(
    ps: &'a ProductStructure,
    plain: &[Vec<usize>],
    lengths: &Lengths,
    mut read_in: BTreeMap<u64, u64>,
    meshes: &BTreeMap<u64, u64>,
    holders: &mut Holders,
    alternatives: &Alternatives,
    look_at: usize,
    once: bool,
) -> Result<(ProductTree, Vec<ImportWarning>)> {
    let expanded = ps.instances();
    let nodes = expanded.nodes;
    let mut reach = Reach {
        warnings: ps
            .left_out
            .iter()
            .map(|e| ImportWarning::RecordLeftOut(Box::new(e.clone())))
            .chain(not_reached(ps))
            .chain(
                expanded
                    .left_out
                    .into_iter()
                    .map(|e| ImportWarning::AssemblyLeftOut(Box::new(e))),
            )
            .collect(),
        visits: 0,
        looked_at: 0,
        look_at,
        uncounted: false,
        full: false,
        again: 0,
        ended: None,
        no_bodies: [false; 2],
        no_meshes: meshes.is_empty(),
        left_out: BTreeMap::new(),
        meshes: Vec::new(),
        seen: BTreeMap::new(),
        path: Vec::new(),
        of: Default::default(),
        shapes: Shapes::default(),
        lengths: &lengths.meshes,
        holders,
        had: None,
        known: BTreeMap::new(),
    };
    for rep in &ps.representations {
        for item in &rep.items {
            if matches!(item.kind, ItemKind::Body(_)) {
                read_in.entry(item.entity).or_insert(rep.entity);
            }
        }
    }
    reach.no_bodies = [false, alternatives.is_empty()].map(|none| none || read_in.is_empty());
    let walked = |item: &&Item| match item.kind {
        ItemKind::Body(_) | ItemKind::Mapped { .. } | ItemKind::Unread(_) => true,
        _ => meshes.contains_key(&item.entity),
    };
    let mut items = |items: &'a [Item]| {
        let mut seen = BTreeSet::new();
        let walked = items.iter().filter(walked);
        let first = walked.filter(|item| {
            let first = once || seen.insert(item.entity);
            // The old list counted these again for its limits.
            reach.uncounted |= !first && !meshes.contains_key(&item.entity);
            first
        });
        first.collect()
    };
    let items = ps.representations.iter().map(|r| items(&r.items)).collect();
    let walk = Walk {
        ps,
        apart: shapes::apart(ps, plain, alternatives),
        plain,
        lengths,
        read_in,
        meshes,
        items,
    };
    // A template product is the shape the others' mapped items copy, not a part of its own.
    // perf: a file of two or more roots and no assembly usage pays a walk of each root's
    // mapped items (bounded by TEMPLATE_WORK); +0.74M instructions (+7.9% of the test) on a
    // solid mapped three times in a part (PF3209).
    let templates = walk.templates(alternatives);
    // Relies on every node's `parent` being `None` for a root: a placed child is never a template.
    let nodes: Vec<_> = nodes
        .into_iter()
        .filter(|n| n.parent.is_some() || !templates.contains(&n.definition))
        .collect();
    let parts = ps
        .definitions
        .iter()
        .map(|d| part(ps, d))
        .collect::<Vec<_>>();
    let mut instances: Vec<Instance> = Vec::with_capacity(nodes.len());
    let (mut placed, mut others) = (Vec::new(), Vec::new());
    for node in &nodes {
        let definition = ps
            .definitions
            .get(node.definition)
            .ok_or_else(|| missing(0))?;
        let used = node
            .occurrence
            .map(|o| {
                ps.occurrences
                    .get(o)
                    .ok_or_else(|| missing(definition.entity))
            })
            .transpose()?;
        let world = match (used, node.parent.map(|p| instances.get(p))) {
            (Some(o), Some(Some(parent))) => match parent.world {
                World::Placed(parent) => match walk.occurrence(o, definition) {
                    Ok(local) => composed(&parent, &local, o.entity),
                    Err(why) => World::Unplaced(why),
                },
                unplaced @ World::Unplaced(_) => unplaced,
            },
            (Some(o), _) => return Err(missing(o.entity)),
            _ => World::Placed(Affine::IDENTITY),
        };
        let instance = instances.len();
        reach.again = 0;
        let all = shapes::given(ps, definition, plain, alternatives);
        for same in all.chunk_by(|a, b| a.shape() == b.shape()) {
            // One shape written in several representations lists its body in each: one
            // placement. An alternative has its own, whatever the main shape has.
            reach.seen.clear();
            let reps: Vec<usize> = same.iter().map(|g| g.rep).collect();
            let of = same.first().and_then(|g| g.shape());
            reach.had = reach.had_among(ps, Shape::Part(node.definition, of), &reps);
            for &given in same {
                reach.of = (node.definition, given);
                let out = if given.alternative {
                    &mut others
                } else {
                    &mut placed
                };
                walk.rep(
                    given.rep,
                    &world,
                    &mut Vec::new(),
                    0,
                    instance,
                    out,
                    &mut reach,
                );
            }
        }
        instances.push(Instance {
            part: node.definition,
            by: used.map(|o| Use {
                entity: o.entity,
                id: o.id.clone(),
                name: o.name.clone(),
                reference_designator: o.reference_designator.clone(),
            }),
            parent: node.parent,
            world,
        });
    }
    for (number, p) in placed.iter_mut().chain(&mut others).enumerate() {
        p.number = number;
    }
    if !others.is_empty() {
        reach.say(ImportWarning::AlternativeBodies {
            placed: others.len(),
        });
    }
    Ok((
        ProductTree {
            parts,
            instances,
            old_places: if reach.uncounted {
                OldPlaces::Unknown
            } else {
                OldPlaces::Counted(reach.ended.unwrap_or(placed.len()))
            },
            placed,
            placed_layers: Vec::new(),
            alternatives: others,
            meshes: reach.meshes,
            shapes: reach.shapes.met,
        },
        reach.warnings,
    ))
}

/// The length factor of a representation that lists meshes or mapped items, as the bits of the
/// `f64`: the factors are all above zero, where the bits are in the order of the numbers. `None`
/// where it has none that reads.
type Unit = Option<u64>;
/// Meshes of a shape that others of it have, each with the unit it is listed in: beside one of
/// another unit it is a mesh of another size.
type Had = Option<Rc<BTreeSet<(Unit, u64)>>>;

/// Representations whose items are in one place together.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Shape {
    /// That of a definition: its main one, or its alternative of a representation.
    Part(usize, Option<usize>),
    /// What a mapped item copies: this representation and those that are one shape with it.
    Mapped(usize),
}

/// The greatest ratio of two length factors that are the same unit: 1 part in 10^12 over one,
/// which on its own moves the farthest point a mesh can have in its file by 0.001 mm, and 4
/// roundings of an `f64` for the conversions that gave the two (a foot of 304.8 mm and one of 12
/// inches differ in the last bit).
const SAME_UNIT: f64 = 1.0 + (1e-12 + 4.0 * f64::EPSILON);

/// Whether two length factors are one unit. Only the two decide it, no other unit of the file,
/// and one that is the same unit as each of two others does not make those one. The ratio is
/// compared, not a product, which rounds up by more than this where the factors are so small that
/// they have fewer digits; the ratio is one or more, and rounds by 1 part in 2^53 at most.
///
/// A mesh left out for another ([`Reach::place_mesh`]) is so within this ratio of the one that is
/// placed, for each of their length factors. A face left out for its solid ([`Reach::had_among`])
/// is within it of a listing of the solid, and as that can be left out for another, within its
/// square of the one that is placed. Of the transforms they are mapped by it says nothing.
fn same_unit(a: Unit, b: Unit) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => {
            let (least, greatest) = (f64::from_bits(a.min(b)), f64::from_bits(a.max(b)));
            greatest / least <= SAME_UNIT
        }
        _ => a == b,
    }
}

/// Representations related to each by a relationship without a transformation: the same shape
/// written in another representation.
pub(crate) fn plain_links(ps: &ProductStructure) -> Vec<Vec<usize>> {
    let mut plain: Vec<Vec<usize>> = vec![Vec::new(); ps.representations.len()];
    // A relationship a CONTEXT_DEPENDENT_SHAPE_REPRESENTATION gives an occurrence places a
    // component; it does not say two representations are one shape, even without a
    // transformation, or where the occurrence itself was left out.
    for (i, link) in ps.links.iter().enumerate() {
        if link.transformation.is_some() || ps.placing.binary_search(&i).is_ok() {
            continue;
        }
        if link.rep_1 < plain.len() && link.rep_2 < plain.len() {
            if let Some(l) = plain.get_mut(link.rep_1) {
                l.push(link.rep_2);
            }
            if let Some(l) = plain.get_mut(link.rep_2) {
                l.push(link.rep_1);
            }
        }
    }
    plain
}

/// Numbers the bodies `tree` places by their places in `whole` ([`PlacedBody::number`]), and adds
/// those only `whole` places in one of its instances. `whole` is what [`old_tree`] gives of the
/// file with the layers of its composite parts for parts. `lengths` is what both were made with;
/// `alternative` says whether a representation is of an alternative of a definition (entity ids).
pub(crate) fn number_as(
    tree: &mut ProductTree,
    whole: ProductTree,
    lengths: &Lengths,
    alternative: impl Fn(u64, u64) -> bool,
) {
    let definition = |t: &ProductTree, part: usize| t.parts.get(part).map(|p| p.definition);
    // Each instance of `whole` by its part, the occurrence that places it and its parent.
    let mut of: BTreeMap<_, usize> = BTreeMap::new();
    for (at, i) in whole.instances.iter().enumerate() {
        let by = i.by.as_ref().map(|u| u.entity);
        of.insert((i.parent, by, definition(&whole, i.part)), at);
    }
    let mut then: Vec<Option<usize>> = Vec::with_capacity(tree.instances.len());
    let mut now: BTreeMap<usize, usize> = BTreeMap::new();
    for (at, i) in tree.instances.iter().enumerate() {
        let parent = i.parent.map(|p| then.get(p).copied().flatten());
        let by = i.by.as_ref().map(|u| u.entity);
        let same = match parent {
            Some(None) => None,
            Some(parent) => of.get(&(parent, by, definition(tree, i.part))),
            None => of.get(&(None, by, definition(tree, i.part))),
        }
        .copied();
        if let Some(same) = same {
            now.insert(same, at);
        }
        then.push(same);
    }
    tree.old_places = whole.old_places;
    // What was placed before a limit has its old place all the same.
    let mut past = match whole.old_places {
        OldPlaces::Counted(places) => places,
        OldPlaces::Unknown => MAX_PLACED,
    };
    let mut before: BTreeMap<(usize, u64, Vec<u64>), PlacedBody> = BTreeMap::new();
    for mut p in whole.placed.into_iter().take(past) {
        if let Some(&instance) = now.get(&p.instance) {
            p.instance = instance;
            before.insert((instance, p.body, p.mapped_by.clone()), p);
        }
    }
    // By one instance and the same mapped items a body is in one place, and as large in each of
    // the representations of one unit.
    let unit = |rep: u64| -> Unit {
        let mm = lengths.bodies.get(&rep)?.as_ref().ok()?;
        Some(mm.to_bits())
    };
    for p in tree.placed.iter_mut().chain(&mut tree.alternatives) {
        p.number = match before.entry((p.instance, p.body, p.mapped_by.clone())) {
            Entry::Occupied(was)
                if same_unit(unit(was.get().representation), unit(p.representation)) =>
            {
                was.remove().number
            }
            _ => {
                past += 1;
                past - 1
            }
        };
    }
    let mut left: Vec<PlacedBody> = before.into_values().collect();
    left.sort_by_key(|p| p.number);
    // Their shapes are places in the list of `whole` still.
    let met = tree.shapes.iter().enumerate();
    let mut at: BTreeMap<(usize, u64), usize> = met
        .map(|(at, s)| ((s.part, s.representation), at))
        .collect();
    for p in &mut left {
        let part = tree.instances.get(p.instance).map(|i| i.part);
        let (Some(shape), Some(part)) = (whole.shapes.get(p.shape), part) else {
            continue;
        };
        p.shape = *at.entry((part, shape.representation)).or_insert_with(|| {
            let of = definition(tree, part);
            tree.shapes.push(PartShape {
                part,
                alternative: of.is_some_and(|d| alternative(d, shape.representation)),
                ..shape.clone()
            });
            tree.shapes.len() - 1
        });
    }
    tree.placed_layers = left;
}

/// What the walk of bodies has spent and said ([`Walk::rep`]).
struct Reach<'a> {
    /// Representations walked, across the whole tree (the pin's `visits`). Once they are past
    /// [`MAX_VISITS`] no other is walked, and those being walked are looked at to their ends for
    /// what they list themselves, as the old list's were ([`PlacedBody::number`]).
    visits: usize,
    /// Their bodies, meshes and mapped items looked at.
    looked_at: usize,
    /// The most of these: [`MAX_LOOKED_AT`].
    look_at: usize,
    /// Whether that has been met before the old list ended, or an item a representation lists
    /// twice was left out: how long the old list was is not known then.
    uncounted: bool,
    /// Whether that has been met, or no body and no mesh can be placed any more:
    /// nothing more is walked.
    full: bool,
    /// The bodies of the instance being walked that were met once more by the same mapped items.
    again: usize,
    /// How many bodies there were where the old list ended: it counted those met once more for
    /// [`MAX_PLACED`], in the instance it was at, and stopped there. `None`: it did not end so.
    ended: Option<usize>,
    /// Whether no more bodies of the main shapes and of the alternatives can be placed: the
    /// file has none, or [`MAX_PLACED`] are.
    no_bodies: [bool; 2],
    /// The same of its meshes ([`tessellated::MAX_PLACED_MESHES`]).
    no_meshes: bool,
    /// What was left out, in the order met, each said once.
    warnings: Vec<ImportWarning>,
    /// The mapped items left out: by which representations, and the faults said of each.
    left_out: BTreeMap<u64, (BTreeSet<usize>, Vec<MappedFault>)>,
    /// The meshes placed.
    meshes: Vec<PlacedMesh>,
    /// The mapped items of each body or mesh placed in the shape of the instance being walked, and
    /// itself after them, with the units each mesh is placed in by them: for each of the items that
    /// of the representation that lists it, as the file writes the target of a mapped item in it as
    /// it does a mesh. The instance, these items and these units are all that its placement is
    /// made of, as an item names one map, and that has its origin and one representation.
    seen: BTreeMap<Vec<u64>, Vec<Vec<Unit>>>,
    /// The mapped items being walked, with their units.
    path: Vec<(u64, Unit)>,
    /// The part being walked and the representation of its shape.
    of: (usize, Given),
    shapes: Shapes,
    /// The length factor of each representation that lists a mesh or a mapped item.
    lengths: &'a LengthOf,
    holders: &'a mut Holders,
    /// The items listed by the representations being walked that a solid or set of theirs has.
    had: Had,
    /// The same of the shapes walked.
    known: BTreeMap<Shape, Had>,
}

impl Reach<'_> {
    /// The place among the shapes of the one being walked.
    fn shape(&mut self, ps: &ProductStructure) -> usize {
        self.shapes.place(ps, self.of.0, self.of.1)
    }

    /// The items that a solid or set listed with them has in `reps`, the representations of
    /// `shape`: one listed in the same unit as the item, by the units of the two alone.
    fn had_among(&mut self, ps: &ProductStructure, shape: Shape, reps: &[usize]) -> Had {
        if self.holders.is_empty() {
            return None;
        }
        if let Some(known) = self.known.get(&shape) {
            return known.clone();
        }
        let reps = || reps.iter().filter_map(|&r| ps.representations.get(r));
        if !self.holders.take(reps().map(|r| r.items.len()).sum()) {
            return None;
        }
        let mut listed: BTreeMap<Unit, BTreeSet<u64>> = BTreeMap::new();
        for r in reps() {
            let of = listed.entry(self.unit(r.entity)).or_default();
            of.extend(r.items.iter().map(|i| i.entity));
        }
        let mut had = BTreeSet::new();
        // In the order of the units, so those that are one with each stand around it.
        let listed: Vec<_> = listed.into_iter().collect();
        for (at, (unit, items)) in listed.iter().enumerate() {
            let one = |(other, _): &&(Unit, BTreeSet<u64>)| same_unit(*unit, *other);
            let (before, after) = listed.split_at(at);
            let after = after.iter().skip(1).take_while(one);
            let mut near = before.iter().rev().take_while(one).chain(after).peekable();
            let found = if near.peek().is_none() {
                self.holders.had(items)
            } else {
                let mut beside = items.clone();
                // Where the look-ups do not suffice for all, the faces of the rest are kept.
                for (_, others) in near {
                    if !self.holders.take(others.len()) {
                        break;
                    }
                    beside.extend(others);
                }
                self.holders.had(&beside)
            };
            let own = found.into_iter().filter(|i| items.contains(i));
            had.extend(own.map(|i| (*unit, i)));
        }
        let had = (!had.is_empty()).then(|| Rc::new(had));
        self.known.insert(shape, had.clone());
        had
    }

    /// The length factor of representation `rep` (entity id).
    fn unit(&self, rep: u64) -> Unit {
        let mm = self.lengths.get(&rep)?.as_ref().ok()?;
        Some(mm.to_bits())
    }

    /// Places `mesh`, once in an instance by the same items in the same units: a shape written in
    /// several representations can list it in each. It is compared with those placed, so that
    /// each one left out is as large as one that is there.
    fn place_mesh(&mut self, mesh: PlacedMesh) {
        let limit = tessellated::MAX_PLACED_MESHES;
        let last = (mesh.mesh, self.unit(mesh.representation));
        let (key, units): (Vec<u64>, Vec<Unit>) = self.path.iter().copied().chain([last]).unzip();
        let placed = self.seen.get(&key).map_or(&[][..], Vec::as_slice);
        let is = |of: &Vec<Unit>| of.iter().zip(&units).all(|(a, b)| same_unit(*a, *b));
        let found = placed.iter().position(is);
        // A mesh placed in many units is looked at once for each, so the walk stays bounded.
        self.looked_at += found.unwrap_or(placed.len());
        if found.is_some() {
            return;
        }
        if self.meshes.len() < limit {
            self.seen.entry(key).or_default().push(units);
            self.meshes.push(mesh);
        } else {
            self.say(ImportWarning::MeshesLeftOut { limit });
            self.no_meshes = true;
            self.full |= self.no_bodies == [true; 2];
        }
    }

    /// Whether no more bodies of the shape being walked can be placed.
    const fn no_more_bodies(&self) -> bool {
        let [main, others] = self.no_bodies;
        if self.of.1.alternative { others } else { main }
    }

    /// Says that mapped item `item` of representation `rep` is left out: once, wherever it is
    /// met again, but where another representation's units give it another fault.
    fn leave_out(&mut self, rep: usize, item: u64, why: impl FnOnce() -> MappedFault) {
        let (reps, said) = self.left_out.entry(item).or_default();
        if !reps.insert(rep) {
            return;
        }
        let why = why();
        if !said.contains(&why) {
            said.push(why.clone());
            self.warnings
                .push(ImportWarning::MappedItemLeftOut { item, why });
        }
    }

    fn say(&mut self, w: ImportWarning) {
        if !self.warnings.contains(&w) {
            self.warnings.push(w);
        }
    }
}

/// A reference the structure holds that points at nothing (a structure built by hand; `read`
/// never makes one).
fn missing(entity: u64) -> StepError {
    P21Error::entity(entity, EntityCause::Missing).into()
}

/// The definitions no root reaches through the occurrences, said once (the pin's
/// `products_no_root_reaches`, kernel `step_in/mod.rs`): their parent is not in the file, or
/// they are components of one another. The walk places nothing of theirs; their bodies are
/// read all the same.
fn not_reached(ps: &ProductStructure) -> Option<ImportWarning> {
    let mut children: Vec<Vec<usize>> = vec![Vec::new(); ps.definitions.len()];
    for o in &ps.occurrences {
        if let Some(c) = children.get_mut(o.parent) {
            c.push(o.child);
        }
    }
    let below = |d: usize| children.get(d).map_or(&[][..], Vec::as_slice);
    let mut reached = vec![false; ps.definitions.len()];
    let mut todo = ps.roots.clone();
    while let Some(d) = todo.pop() {
        if let Some(r) = reached.get_mut(d)
            && !core::mem::replace(r, true)
        {
            todo.extend(below(d));
        }
    }
    let left: Vec<usize> = (0..reached.len())
        .filter(|&d| reached.get(d) == Some(&false))
        .collect();
    let first = ps.definitions.get(*left.first()?)?;
    // Take away the definitions with no component left among them: what stays is in a loop or
    // above one. A component already reached is in neither.
    let mut open = vec![0_usize; reached.len()];
    let mut parents: Vec<Vec<usize>> = vec![Vec::new(); reached.len()];
    for &d in &left {
        for &c in below(d) {
            if reached.get(c) == Some(&false)
                && let (Some(n), Some(p)) = (open.get_mut(d), parents.get_mut(c))
            {
                *n += 1;
                p.push(d);
            }
        }
    }
    let mut ready: Vec<usize> = left
        .iter()
        .copied()
        .filter(|&d| open.get(d) == Some(&0))
        .collect();
    let mut taken = 0;
    while let Some(d) = ready.pop() {
        taken += 1;
        for &p in parents.get(d).map_or(&[][..], Vec::as_slice) {
            if let Some(n) = open.get_mut(p) {
                *n -= 1;
                if *n == 0 {
                    ready.push(p);
                }
            }
        }
    }
    Some(ImportWarning::ProductsNotReached {
        name: part(ps, first).name,
        looping: taken < left.len(),
        definitions: left
            .iter()
            .filter_map(|&d| ps.definitions.get(d))
            .map(|d| d.entity)
            .collect(),
    })
}

/// The part of definition `d`. Its name is the `PRODUCT`'s, except that a bare number (the `'0'`
/// Onshape gives every product) gives way to the name of the definition's first shape
/// representation that has a usable one (row PF4945, the pin's `given_product_name` and
/// `shape_name`, kernel `step_in/mod.rs`, #31491): Onshape writes each part's and
/// sub-assembly's own name there. Any other name, a placeholder such as `(unnamed)` included,
/// is the product's as the file gives it, and so is a number when no representation is named.
fn part(ps: &ProductStructure, d: &Definition) -> Part {
    let product = d.product.and_then(|p| ps.products.get(p));
    let name = product.map_or_else(String::new, |p| p.name.clone());
    let name = if bare_number(&name) {
        d.shapes
            .iter()
            .filter_map(|&r| ps.representations.get(r))
            .map(|r| r.name.trim())
            .find(|n| !placeholder_identifier(n))
            .map_or(name, str::to_string)
    } else {
        name
    };
    Part {
        definition: d.entity,
        id: d.id.clone(),
        name,
        description: d.description.clone(),
        formation_description: d.formation_description.clone(),
        product_description: product.map_or_else(String::new, |p| p.description.clone()),
        part_number: product.map_or_else(String::new, |p| p.id.clone()),
        revision: d.revision.clone(),
        external_files: Vec::new(),
    }
}

/// A number and nothing else: digits, with only `.`, `-`, `_` and spaces between them (`0`,
/// `12-34`; the pin's `bare_number`).
fn bare_number(n: &str) -> bool {
    let n = n.trim();
    n.chars().any(|c| c.is_ascii_digit())
        && n.chars()
            .all(|c| c.is_ascii_digit() || matches!(c, '.' | '-' | '_' | ' '))
}

/// A name that says nothing as an identifier: empty, an explicit placeholder an exporter gives
/// (`(…)`, `import`, `unnamed`, `body`/`solid`/`shell` with a number, a STEP translator or
/// processor, `none`). A bare number is an identifier here (the pin's `placeholder_identifier`
/// and `generic_name`, kernel `step_in/mod.rs`).
fn placeholder_identifier(n: &str) -> bool {
    let n = n.trim();
    let lower = n.to_ascii_lowercase();
    let numbered = ["body", "solid", "shell"].iter().any(|prefix| {
        n.get(..prefix.len())
            .is_some_and(|s| s.eq_ignore_ascii_case(prefix))
            && n.get(prefix.len()..).is_some_and(|s| {
                s.chars().all(|c| {
                    c.is_ascii_digit()
                        || c.is_ascii_whitespace()
                        || matches!(c, '_' | '-' | '(' | ')')
                })
            })
    });
    n.is_empty()
        || n.starts_with('(')
        || n.eq_ignore_ascii_case("import")
        || n.eq_ignore_ascii_case("unnamed")
        || numbered
        || lower.contains("step translator")
        || lower.contains("step processor")
        || n.eq_ignore_ascii_case("none")
}

struct Walk<'a> {
    ps: &'a ProductStructure,
    /// Representations related to each by a relationship without a transformation: the same
    /// shape written in another representation.
    plain: &'a [Vec<usize>],
    /// What tells a part's alternatives from its main shape ([`shapes::apart`]).
    apart: Vec<usize>,
    lengths: &'a Lengths,
    /// The representation each body is read in (the first, in id order, that lists it).
    read_in: BTreeMap<u64, u64>,
    /// The representation each mesh of the file is read in.
    meshes: &'a BTreeMap<u64, u64>,
    /// The bodies, meshes and mapped items of each representation, each once.
    items: Vec<Vec<&'a Item>>,
}

impl Walk<'_> {
    /// The root definitions that are mapped templates (row PF3209, the pin's
    /// `mapped_template_products`, kernel `step_in/mod.rs`): a flat file (two roots or more and no
    /// assembly occurrence) can define a part's shape once and copy it with `MAPPED_ITEM`s, and
    /// write a `PRODUCT` for that shape too. Such a product is a template, not a part placed at
    /// the world's origin, where every representation of its main shape is reached by a regular
    /// mapping from those of the roots that are kept (whose shapes are not all mapped). A root
    /// mapped only by other templates (a cycle) is kept. Where the walk would pass
    /// [`TEMPLATE_WORK`] steps (or the body or visit limit) nothing is a template, and every
    /// root is read as before.
    fn templates(&self, alternatives: &Alternatives) -> BTreeSet<usize> {
        let roots = &self.ps.roots;
        if roots.len() < 2 || roots.len() > TEMPLATE_WORK || !self.ps.occurrences.is_empty() {
            return BTreeSet::new();
        }
        let mut work = roots.len();
        let mut products: Vec<(usize, Vec<usize>)> = Vec::new();
        for &d in roots {
            let Some(def) = self.ps.definitions.get(d).filter(|d| !d.shapes.is_empty()) else {
                continue;
            };
            let all = shapes::given(self.ps, def, self.plain, alternatives);
            let main = all.iter().filter(|g| !g.alternative);
            let shapes: Vec<usize> = main.map(|g| g.rep).collect();
            work += shapes.len();
            if work > TEMPLATE_WORK {
                return BTreeSet::new();
            }
            products.push((d, shapes));
        }
        let Some(sources) =
            self.mapped_shapes(products.iter().flat_map(|p| p.1.iter().copied()), &mut work)
        else {
            return BTreeSet::new();
        };
        let (templates, kept): (Vec<_>, Vec<_>) = products
            .into_iter()
            .partition(|(_, shapes)| shapes.iter().all(|r| sources.contains(r)));
        if templates.is_empty() || kept.is_empty() {
            return BTreeSet::new();
        }
        let Some(placed) =
            self.mapped_shapes(kept.iter().flat_map(|p| p.1.iter().copied()), &mut work)
        else {
            return BTreeSet::new();
        };
        templates
            .into_iter()
            .filter(|(_, shapes)| shapes.iter().all(|r| placed.contains(r)))
            .map(|(d, _)| d)
            .collect()
    }

    /// The representations a regular mapping reaches from `starts`, following mapped items
    /// down to [`MAX_ASSEMBLY_DEPTH`] (the pin's `mapped_shapes`). Every visit is charged to
    /// `work`, as the tree's walk makes it; `None` where `work` passes [`TEMPLATE_WORK`] or the
    /// bodies listed pass [`MAX_VISITS`] (the walk would refuse). A mapping whose placement is
    /// not finite reaches nothing; one that is finite but singular reaches no shape itself, but
    /// its mapped items are still followed (a nested operator may undo its scale).
    fn mapped_shapes(
        &self,
        starts: impl Iterator<Item = usize>,
        work: &mut usize,
    ) -> Option<BTreeSet<usize>> {
        let mut frontier: Vec<(usize, Affine)> = starts.map(|r| (r, Affine::IDENTITY)).collect();
        let mut mapped = BTreeSet::new();
        let mut bodies = 0usize;
        for depth in 0..=MAX_ASSEMBLY_DEPTH {
            let mut next = Vec::new();
            for (rep, world) in frontier {
                let Some(r) = self.ps.representations.get(rep) else {
                    continue;
                };
                *work += r.items.len();
                if *work > TEMPLATE_WORK {
                    return None;
                }
                for item in &r.items {
                    match &item.kind {
                        ItemKind::Body(_) => {
                            bodies += 1;
                            if bodies > MAX_VISITS {
                                return None;
                            }
                        }
                        ItemKind::Mapped { map, target } if depth < MAX_ASSEMBLY_DEPTH => {
                            let Some(m) = self.ps.maps.get(*map) else {
                                continue;
                            };
                            let Some(local) = frame(target)
                                .zip(frame(&m.origin))
                                .and_then(|(target, origin)| Some(target * origin.inverse()?))
                            else {
                                continue;
                            };
                            let placement = world * local;
                            if !placement.is_finite() {
                                continue;
                            }
                            let regular = placement.inverse().is_some();
                            let shapes = self.copied(m.representation);
                            *work += shapes.len();
                            if *work > TEMPLATE_WORK {
                                return None;
                            }
                            for shape in shapes {
                                if regular {
                                    mapped.insert(shape);
                                }
                                next.push((shape, placement));
                            }
                        }
                        _ => {}
                    }
                }
            }
            if next.is_empty() {
                break;
            }
            frontier = next;
        }
        Some(mapped)
    }

    /// `rep` and every representation reachable from it through plain relationships.
    fn closure(&self, rep: usize) -> Vec<usize> {
        let mut seen = vec![rep];
        let mut at = 0;
        while let Some(&r) = seen.get(at) {
            at += 1;
            for &next in self.plain.get(r).map_or(&[][..], Vec::as_slice) {
                if !seen.contains(&next) {
                    seen.push(next);
                }
            }
        }
        seen
    }

    /// What a mapped item of `rep` copies: it and those related to it as the same shape. An
    /// alternative of a part is another shape than its main one, related to it or not.
    fn copied(&self, rep: usize) -> Vec<usize> {
        let mut shape = self.closure(rep);
        let own = self.apart.get(rep);
        shape.retain(|&r| self.apart.get(r) == own);
        shape
    }

    /// The map that places the child of `occurrence` in its parent.
    fn occurrence(
        &self,
        occurrence: &Occurrence,
        child: &Definition,
    ) -> core::result::Result<Affine, Unplaced> {
        if occurrence.placements.is_empty() {
            return Err(Unplaced::NoRelationship {
                occurrence: occurrence.entity,
            });
        }
        let child_reps: Vec<usize> = child.shapes.iter().flat_map(|&s| self.closure(s)).collect();
        let links: Vec<_> = occurrence
            .placements
            .iter()
            .filter_map(|&l| self.ps.links.get(l))
            .filter(|l| l.transformation.is_some())
            .collect();
        if links.is_empty() {
            return Err(Unplaced::NoTransformation {
                link: occurrence
                    .placements
                    .first()
                    .and_then(|&l| self.ps.links.get(l))
                    .map_or(occurrence.entity, |l| l.entity),
            });
        }
        let mut maps = Vec::with_capacity(links.len());
        for link in &links {
            let (first_is_child, second_is_child) = (
                child_reps.contains(&link.rep_1),
                child_reps.contains(&link.rep_2),
            );
            if first_is_child == second_is_child {
                return Err(Unplaced::NotAboutChild { link: link.entity });
            }
            let degenerate = || Unplaced::Degenerate {
                entity: link.entity,
            };
            let map = match &link.transformation {
                Some(Transformation::Frame(f)) => frame(f).ok_or_else(degenerate)?,
                Some(Transformation::Items {
                    item_1,
                    item_2,
                    entity,
                }) => {
                    let (from, to) = if first_is_child {
                        (item_1, item_2)
                    } else {
                        (item_2, item_1)
                    };
                    let bad = || Unplaced::Degenerate { entity: *entity };
                    let from = frame(from).ok_or_else(bad)?;
                    let to = frame(to).ok_or_else(bad)?;
                    to * from.inverse().ok_or_else(bad)?
                }
                None => continue,
            };
            maps.push(map);
        }
        let (Some(&one), true) = (maps.first(), maps.iter().all(|m| Some(m) == maps.first()))
        else {
            return Err(Unplaced::Several {
                occurrence: occurrence.entity,
            });
        };
        Ok(one)
    }

    /// Lists the bodies of representation `rep`, placed by `world`, and those of the
    /// representations its mapped items place. What cannot be walked is left out and said in
    /// `reach` (the pin's `rep_bodies`): a chain of mapped items past [`MAX_ASSEMBLY_DEPTH`],
    /// walks past [`MAX_VISITS`], items past [`MAX_LOOKED_AT`], bodies past [`MAX_PLACED`],
    /// meshes past [`tessellated::MAX_PLACED_MESHES`], a mapped item that cannot be read or
    /// whose placement is not finite.
    #[allow(clippy::too_many_arguments)]
    fn rep(
        &self,
        rep: usize,
        world: &World,
        via: &mut Vec<u64>,
        depth: usize,
        instance: usize,
        out: &mut Vec<PlacedBody>,
        reach: &mut Reach<'_>,
    ) {
        let Some(r) = self.ps.representations.get(rep) else {
            return;
        };
        if reach.full || reach.visits > MAX_VISITS {
            return;
        }
        if depth > MAX_ASSEMBLY_DEPTH {
            reach.say(ImportWarning::AssemblyLeftOut(Box::new(P21Error::from(
                Limit::TooDeep {
                    id: r.entity,
                    limit: MAX_ASSEMBLY_DEPTH,
                },
            ))));
            return;
        }
        reach.visits += 1;
        if reach.visits > MAX_VISITS {
            reach.say(ImportWarning::AssemblyLeftOut(Box::new(P21Error::from(
                Limit::TooManyInstances {
                    id: r.entity,
                    limit: MAX_VISITS,
                },
            ))));
            return;
        }
        let unit = reach.unit(r.entity);
        for item in self.items.get(rep).map_or(&[][..], Vec::as_slice) {
            reach.looked_at += 1;
            if reach.looked_at > reach.look_at {
                reach.uncounted |= reach.ended.is_none();
                reach.full = true;
                reach.say(ImportWarning::AssemblyLeftOut(Box::new(P21Error::from(
                    Limit::TooManyInstances {
                        id: r.entity,
                        limit: reach.look_at,
                    },
                ))));
            }
            if reach.full {
                return;
            }
            match &item.kind {
                ItemKind::Body(_) if reach.no_more_bodies() => {}
                ItemKind::Body(kind) => {
                    if reach.ended.is_none() && out.len() + reach.again >= MAX_PLACED {
                        reach.ended = Some(out.len());
                    }
                    let key: Vec<u64> = via.iter().copied().chain([item.entity]).collect();
                    if reach.seen.contains_key(&key) {
                        reach.again += 1;
                        continue;
                    }
                    if out.len() >= MAX_PLACED {
                        reach.say(ImportWarning::BodiesLeftOut { limit: MAX_PLACED });
                        // The main shapes, the alternatives and the meshes have a limit each.
                        let [main, others] = &mut reach.no_bodies;
                        *(if reach.of.1.alternative { others } else { main }) = true;
                        reach.full |= reach.no_meshes && reach.no_bodies == [true; 2];
                        continue;
                    }
                    reach.seen.insert(key, Vec::new());
                    out.push(PlacedBody {
                        body: item.entity,
                        kind: *kind,
                        representation: r.entity,
                        instance,
                        shape: reach.shape(self.ps),
                        mapped_by: via.clone(),
                        world: sized(
                            &self.lengths.bodies,
                            self.read_in.get(&item.entity),
                            r.entity,
                            world,
                        ),
                        number: 0,
                    });
                }
                ItemKind::Mapped { map, target } => {
                    let Some(m) = self.ps.maps.get(*map) else {
                        continue;
                    };
                    let placed = match world {
                        World::Placed(w) => {
                            // The pin's `mapped_placement`: a mapping with no frame, or one whose
                            // placement composed with those above it is not finite, places
                            // nothing; the item is left out, the walk goes on.
                            let local = frame(target)
                                .zip(frame(&m.origin))
                                .and_then(|(target, origin)| Some(target * origin.inverse()?))
                                .filter(|local| (*w * *local).is_finite());
                            let Some(local) = local else {
                                reach.leave_out(rep, item.entity, || MappedFault::NotFinite);
                                continue;
                            };
                            composed(w, &local, item.entity)
                        }
                        unplaced @ World::Unplaced(_) => *unplaced,
                    };
                    via.push(item.entity);
                    reach.path.push((item.entity, unit));
                    let shape = self.copied(m.representation);
                    let had = reach.had_among(self.ps, Shape::Mapped(m.representation), &shape);
                    let above = core::mem::replace(&mut reach.had, had);
                    for next in shape {
                        self.rep(next, &placed, via, depth + 1, instance, out, reach);
                    }
                    reach.had = above;
                    reach.path.pop();
                    via.pop();
                }
                ItemKind::Unread(why) => {
                    reach.leave_out(rep, item.entity, || MappedFault::Unread(why.clone()));
                }
                // A mesh: `items` has no other item that holds no body.
                _ => {
                    let had = reach.had.as_ref();
                    if !reach.no_meshes
                        && !had.is_some_and(|had| had.contains(&(unit, item.entity)))
                    {
                        let shape = reach.shape(self.ps);
                        reach.place_mesh(PlacedMesh {
                            mesh: item.entity,
                            representation: r.entity,
                            instance,
                            shape,
                            mapped_by: via.clone(),
                            world: sized(
                                &self.lengths.meshes,
                                self.meshes.get(&item.entity),
                                r.entity,
                                world,
                            ),
                        });
                    }
                }
            }
        }
    }
}

/// `world` for a body or mesh listed by `rep`, scaled when it was read in a
/// representation (`read_in`) with another length unit by `lengths`.
fn sized(lengths: &LengthOf, read_in: Option<&u64>, rep: u64, world: &World) -> World {
    let World::Placed(w) = world else {
        return *world;
    };
    let Some(&first) = read_in else {
        return *world;
    };
    if first == rep {
        return *world;
    }
    match (lengths.get(&rep), lengths.get(&first)) {
        (Some(Err(fault)), _) => World::Unplaced(Unplaced::Units {
            representation: rep,
            fault: *fault,
        }),
        (Some(Ok(here)), Some(Ok(there))) if here != there => {
            match Affine::uniform_scaling(Point3::ORIGIN, here / there) {
                Ok(s) => composed(w, &s, rep),
                Err(_) => World::Unplaced(Unplaced::Degenerate { entity: rep }),
            }
        }
        _ => *world,
    }
}

/// `outer` after `inner`, placed by `entity` (an occurrence, a mapped item or a
/// representation): [`Unplaced::Degenerate`] naming it where the product leaves the finite
/// range or loses an axis (scales whose product overflows, or underflows to nothing), so
/// that one placement is not placed and the rest of the file still is (PF3203). Each map
/// alone is regular; only their product is not.
pub(crate) fn composed(outer: &Affine, inner: &Affine, entity: u64) -> World {
    let map = *outer * *inner;
    let regular = map.is_finite()
        && [map.x_axis(), map.y_axis(), map.z_axis()]
            .iter()
            .all(|a| a.length() > 0.0);
    if regular {
        World::Placed(map)
    } else {
        World::Unplaced(Unplaced::Degenerate { entity })
    }
}

/// The map from a file's frame to its parent: a placement's, or an operator's.
fn frame(f: &Frame) -> Option<Affine> {
    match f {
        Frame::Placement(p) => placement(p),
        Frame::Operator(o) => operator(o),
    }
}

fn vec(v: [f64; 3]) -> Vec3 {
    Vec3::new(v[0], v[1], v[2])
}

/// `AXIS2_PLACEMENT_3D`: Z from `axis` (+Z when absent), X the reference direction made square
/// to it (ISO 10303-42's default when absent). `None` for a direction with no length or a
/// reference along the axis.
pub(crate) fn placement(p: &Placement) -> Option<Affine> {
    let origin = Point3::new(p.origin[0], p.origin[1], p.origin[2]);
    let z = p
        .axis
        .map_or(Some(Vec3::Z), |a| Some(*vec(a).normalized()?))?;
    let hint = p
        .ref_direction
        .map_or_else(|| crate::geom::default_ref(z), vec);
    Some(scx_num::frame::Frame::new(origin, z, hint)?.to_affine())
}

/// `CARTESIAN_TRANSFORMATION_OPERATOR_3D` (and `_NON_UNIFORM`): ISO 10303-42's `base_axis`
/// (Z from `axis3`; X from `axis1` made square to Z; Y from `axis2` made square to both, so a
/// mirrored operator stays one; `Z` x `X` where no `Y` is left), each scaled: `scale` (1 when absent), `scale2` and `scale3`
/// (`scale` when absent). `None` for a direction with no length, a scale of zero or not
/// finite.
pub(crate) fn operator(o: &Operator) -> Option<Affine> {
    let z = o
        .axis3
        .map_or(Some(Vec3::Z), |a| Some(*vec(a).normalized()?))?;
    let square = |v: Vec3, to: &[Vec3]| {
        let v = to.iter().fold(v, |v, &t| v - t * v.dot(t));
        v.normalized().map(|u| *u)
    };
    let x = square(
        o.axis1.map_or_else(|| crate::geom::default_ref(z), vec),
        &[z],
    )?;
    // Where nothing is left of `axis2` (or of +Y) the standard derives no Y; the pin's reader
    // (solidcore-step read.rs `operator_axes`) takes `Z` x `X`, so the item is placed.
    let y = square(o.axis2.map_or(Vec3::new(0.0, 1.0, 0.0), vec), &[z, x])
        .unwrap_or_else(|| z.cross(x));
    let s = o.scale.unwrap_or(1.0);
    let (sx, sy, sz) = (s, o.scale2.unwrap_or(s), o.scale3.unwrap_or(s));
    if ![sx, sy, sz].iter().all(|v| v.is_finite() && *v != 0.0) {
        return None;
    }
    let origin = Point3::new(o.origin[0], o.origin[1], o.origin[2]);
    Some(Affine::from_axes(x * sx, y * sy, z * sz, origin))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Where the count of the old places ends at the limit of items looked at, it is not known,
    /// and the bodies the count did not come to have none of its numbers.
    #[test]
    fn a_count_that_a_limit_ends_is_unknown() {
        let text = "ISO-10303-21;HEADER;FILE_DESCRIPTION((''),'2;1');\
            FILE_NAME('','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;\
            #1=PRODUCT('','p','',(#2));#2=PRODUCT_CONTEXT('',#3,'');#3=APPLICATION_CONTEXT('');\
            #4=PRODUCT_DEFINITION_FORMATION('','',#1);#5=PRODUCT_DEFINITION('','',#4,#6);\
            #6=PRODUCT_DEFINITION_CONTEXT('',#3,'');#7=PRODUCT_DEFINITION_SHAPE('','',#5);\
            #8=GEOMETRIC_REPRESENTATION_CONTEXT('','',3);\
            #10=MANIFOLD_SOLID_BREP('',$);#11=MANIFOLD_SOLID_BREP('',$);\
            #12=MANIFOLD_SOLID_BREP('',$);\
            #20=SHAPE_REPRESENTATION('',(#10,#11,#12),#8);\
            #21=SHAPE_DEFINITION_REPRESENTATION(#7,#20);ENDSEC;END-ISO-10303-21;";
        let ex = scx_p21::parse(text).unwrap().exchange;
        let ps = scx_p21::product::read_assuming(&ex, None).unwrap();
        let (plain, lengths) = (plain_links(&ps), Lengths::default());
        let within = |look_at| {
            let (holders, none) = (&mut Holders::default(), &Alternatives::new());
            let (read_in, meshes) = (BTreeMap::new(), &BTreeMap::new());
            tree_within(
                &ps, &plain, &lengths, read_in, meshes, holders, none, look_at, false,
            )
            .unwrap()
            .0
        };
        let numbers =
            |t: &ProductTree| -> Vec<_> { t.placed.iter().map(|p| (p.body, p.number)).collect() };
        let all = within(3);
        assert_eq!(all.old_places, OldPlaces::Counted(3));
        assert_eq!(numbers(&all), [(10, 0), (11, 1), (12, 2)]);
        let cut = within(1);
        assert_eq!(cut.old_places, OldPlaces::Unknown);
        assert_eq!(numbers(&cut), [(10, 0)]);
        // The count cut short, for a tree that is not.
        let mut tree = all.clone();
        number_as(&mut tree, cut.clone(), &lengths, |_, _| false);
        assert_eq!(tree.old_places, OldPlaces::Unknown);
        let past = [(10, 0), (11, MAX_PLACED), (12, MAX_PLACED + 1)];
        assert_eq!(numbers(&tree), past);
        // And the other way round: what the tree left out has its place beside it.
        let mut tree = cut;
        number_as(&mut tree, all, &lengths, |_, _| false);
        assert_eq!(tree.old_places, OldPlaces::Counted(3));
        let left: Vec<_> = tree
            .placed_layers
            .iter()
            .map(|p| (p.body, p.number))
            .collect();
        assert_eq!(
            (numbers(&tree), left),
            (vec![(10, 0)], vec![(11, 1), (12, 2)])
        );
    }

    #[test]
    fn one_unit_is_a_ratio_whatever_the_size_of_the_factors() {
        let unit = |mm: f64| Some(mm.to_bits());
        let one = |a, b| {
            let one = same_unit(a, b);
            assert_eq!(one, same_unit(b, a), "{a:?} and {b:?}");
            one
        };
        for mm in [1.0, 25.4, 1e40, 1e-46, f64::MIN_POSITIVE, f64::MAX] {
            assert!(one(unit(mm), unit(mm)), "{mm:e}");
            assert!(one(unit(mm), unit(mm.next_down())), "{mm:e}");
        }
        assert!(one(unit(1.0), unit(1.000_000_000_001)));
        assert!(!one(unit(1.0), unit(1.000_000_000_001_01)));
        // Three neighbours where a number has so few digits that they are 1.8 parts in 10^12
        // apart: times the ratio allowed, each rounds to the next.
        let a = f64::from_bits(1 << 39);
        let (b, c) = (a.next_up(), a.next_up().next_up());
        assert!(a * SAME_UNIT >= b && b * SAME_UNIT >= c);
        assert!(!one(unit(a), unit(b)) && !one(unit(b), unit(c)) && !one(unit(a), unit(c)));
        let least = f64::from_bits(1);
        assert!(!one(unit(least), unit(least.next_up())));
        assert!(!one(unit(least), unit(f64::MAX)));
        // A unit that is not known is that of no other.
        assert!(one(None, None));
        assert!(!one(None, unit(1.0)));
    }
}
