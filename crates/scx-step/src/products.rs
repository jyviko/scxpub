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
//! and bodies placed past [`MAX_PLACED`]. Each is an [`ImportWarning`]; the bodies the file
//! lists are still read, placed or not.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::P21Error;
use scx_p21::error::{EntityCause, Limit};
use scx_p21::part42::geom::Placement;
use scx_p21::product::{
    BodyKind, Definition, Frame, ItemKind, MAX_ASSEMBLY_DEPTH, MAX_VISITS, Occurrence, Operator,
    ProductStructure, Transformation,
};
use scx_p21::units::UnitsFault;

use crate::error::StepError;
use crate::external::ExternalFile;
use crate::report::{ImportWarning, MappedFault};

/// The most bodies the tree places: the pin's `MAX_BODIES` (10 000, `import_records`, which
/// its kernel walk stops at, "more than 10000 bodies: the rest are left out"). Past it the
/// rest are left out ([`ImportWarning::BodiesLeftOut`]).
pub const MAX_PLACED: usize = 10_000;

/// A product (`PRODUCT_DEFINITION` with its `PRODUCT`): a part or an assembly, defined once.
#[derive(Clone, Debug, PartialEq)]
pub struct Part {
    /// The `PRODUCT_DEFINITION` (entity id).
    pub definition: u64,
    /// Its `id` attribute.
    pub id: String,
    /// The `PRODUCT`'s name.
    pub name: String,
    /// The definition's description.
    pub description: String,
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
    /// The mapped items it is reached through, outermost first (entity ids): empty for a body
    /// the instance's own representation lists. Two placements of one body in one instance
    /// differ here.
    pub mapped_by: Vec<u64>,
    /// Where it is.
    pub world: World,
    /// Its place in [`ProductTree::placed`] as it would be with the bodies of
    /// [`ProductTree::placed_layers`] among the others, as they once were; past all of those
    /// for one that was not placed then.
    pub number: usize,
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
    /// Every body of every instance, with its placement. A body used `n` times is `n` entries.
    pub placed: Vec<PlacedBody>,
    /// The bodies of the layers of composite parts that a plain relationship says are of an
    /// instance's shape, by which they were bodies of it once: their placements, in the same
    /// order.
    pub placed_layers: Vec<PlacedBody>,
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

/// Length factors (millimetres per file unit) of the representations that list a body, or the
/// fault of the context that has none.
pub(crate) type Lengths = BTreeMap<u64, core::result::Result<f64, UnitsFault>>;

/// Expand `ps`. `lengths` has the length factor of each representation that lists a body: a
/// body is read in the units of the first representation (in id order) that lists it, so an
/// instance placed through another representation with a different length unit is scaled by
/// the ratio. `read_in` has the representation of each body that is read in another than that.
pub(crate) fn tree(
    ps: &ProductStructure,
    lengths: &Lengths,
    mut read_in: BTreeMap<u64, u64>,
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
        ..Reach::default()
    };
    let plain = plain_links(ps);
    for rep in &ps.representations {
        for item in &rep.items {
            if matches!(item.kind, ItemKind::Body(_)) {
                read_in.entry(item.entity).or_insert(rep.entity);
            }
        }
    }
    let walk = Walk {
        ps,
        plain,
        lengths,
        read_in,
    };
    // A template product is the shape the others' mapped items copy, not a part of its own.
    // perf: a file of two or more roots and no assembly usage pays a walk of each root's
    // mapped items (bounded by TEMPLATE_WORK); +0.74M instructions (+7.9% of the test) on a
    // solid mapped three times in a part (PF3209).
    let templates = walk.templates();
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
    let mut placed = Vec::new();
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
        let mut reps: Vec<usize> = definition
            .shapes
            .iter()
            .flat_map(|&s| walk.closure(s))
            .collect();
        reps.sort_unstable();
        reps.dedup();
        let from = placed.len();
        for rep in reps {
            walk.rep(
                rep,
                &world,
                &mut Vec::new(),
                0,
                instance,
                &mut placed,
                &mut reach,
            );
        }
        // One shape written in several representations lists its body in each: one placement.
        let mut seen = BTreeSet::new();
        let mut at = 0;
        placed.retain(|p| {
            let keep = at < from || seen.insert((p.body, p.mapped_by.clone()));
            at += 1;
            keep
        });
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
    for (number, p) in placed.iter_mut().enumerate() {
        p.number = number;
    }
    Ok((
        ProductTree {
            parts,
            instances,
            placed,
            placed_layers: Vec::new(),
        },
        reach.warnings,
    ))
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

/// Numbers the bodies `tree` places as `whole` does, the tree of the same file with the layers of
/// its composite parts for parts, and adds those only `whole` places in one of its instances.
pub(crate) fn number_as(tree: &mut ProductTree, whole: ProductTree) {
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
    let mut past = whole.placed.len();
    let mut before: BTreeMap<(usize, u64, Vec<u64>), PlacedBody> = BTreeMap::new();
    for mut p in whole.placed {
        if let Some(&instance) = now.get(&p.instance) {
            p.instance = instance;
            before.insert((instance, p.body, p.mapped_by.clone()), p);
        }
    }
    for p in &mut tree.placed {
        let was = before.remove(&(p.instance, p.body, p.mapped_by.clone()));
        p.number = was.map_or(past, |w| w.number);
        past += usize::from(p.number == past);
    }
    tree.placed_layers = before.into_values().collect();
    tree.placed_layers.sort_by_key(|p| p.number);
}

/// What the walk of bodies has spent and said ([`Walk::rep`]).
#[derive(Default)]
struct Reach {
    /// Representations walked, across the whole tree (the pin's `visits`).
    visits: usize,
    /// Whether [`MAX_VISITS`] or [`MAX_PLACED`] has been met: nothing more is walked.
    full: bool,
    /// What was left out, in the order met, each said once.
    warnings: Vec<ImportWarning>,
}

impl Reach {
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
    plain: Vec<Vec<usize>>,
    lengths: &'a Lengths,
    /// The representation each body is read in (the first, in id order, that lists it).
    read_in: BTreeMap<u64, u64>,
}

impl Walk<'_> {
    /// The root definitions that are mapped templates (row PF3209, the pin's
    /// `mapped_template_products`, kernel `step_in/mod.rs`): a flat file (two roots or more and no
    /// assembly occurrence) can define a part's shape once and copy it with `MAPPED_ITEM`s, and
    /// write a `PRODUCT` for that shape too. Such a product is a template, not a part placed at
    /// the world's origin, where every representation of its shape is reached by a regular
    /// mapping from the roots that are kept (those whose shapes are not all mapped). A root
    /// mapped only by other templates (a cycle) is kept. Where the walk would pass
    /// [`TEMPLATE_WORK`] steps (or the body or visit limit) nothing is a template, and every
    /// root is read as before.
    fn templates(&self) -> BTreeSet<usize> {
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
            let mut shapes: Vec<usize> = def.shapes.iter().flat_map(|&s| self.closure(s)).collect();
            shapes.sort_unstable();
            shapes.dedup();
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
                            let shapes = self.closure(m.representation);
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
    /// walks past [`MAX_VISITS`], bodies past [`MAX_PLACED`], a mapped item that cannot be read
    /// or whose placement is not finite.
    #[allow(clippy::too_many_arguments)]
    fn rep(
        &self,
        rep: usize,
        world: &World,
        via: &mut Vec<u64>,
        depth: usize,
        instance: usize,
        out: &mut Vec<PlacedBody>,
        reach: &mut Reach,
    ) {
        let Some(r) = self.ps.representations.get(rep) else {
            return;
        };
        if reach.full {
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
            reach.full = true;
            reach.say(ImportWarning::AssemblyLeftOut(Box::new(P21Error::from(
                Limit::TooManyInstances {
                    id: r.entity,
                    limit: MAX_VISITS,
                },
            ))));
            return;
        }
        for item in &r.items {
            match &item.kind {
                ItemKind::Body(kind) => {
                    if out.len() >= MAX_PLACED {
                        reach.full = true;
                        reach.say(ImportWarning::BodiesLeftOut { limit: MAX_PLACED });
                        return;
                    }
                    out.push(PlacedBody {
                        body: item.entity,
                        kind: *kind,
                        representation: r.entity,
                        instance,
                        mapped_by: via.clone(),
                        world: self.sized(item.entity, r.entity, world),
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
                                reach.say(ImportWarning::MappedItemLeftOut {
                                    item: item.entity,
                                    why: MappedFault::NotFinite,
                                });
                                continue;
                            };
                            composed(w, &local, item.entity)
                        }
                        unplaced @ World::Unplaced(_) => *unplaced,
                    };
                    via.push(item.entity);
                    for next in self.closure(m.representation) {
                        self.rep(next, &placed, via, depth + 1, instance, out, reach);
                    }
                    via.pop();
                }
                ItemKind::Unread(why) => reach.say(ImportWarning::MappedItemLeftOut {
                    item: item.entity,
                    why: MappedFault::Unread(why.clone()),
                }),
                // Other items (placements, curve sets, ...) hold no body.
                _ => {}
            }
        }
    }

    /// `world` for a body listed by `rep`, scaled when the body was read in a representation
    /// with another length unit.
    fn sized(&self, body: u64, rep: u64, world: &World) -> World {
        let World::Placed(w) = world else {
            return *world;
        };
        let Some(&first) = self.read_in.get(&body) else {
            return *world;
        };
        if first == rep {
            return *world;
        }
        match (self.lengths.get(&rep), self.lengths.get(&first)) {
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
fn placement(p: &Placement) -> Option<Affine> {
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
