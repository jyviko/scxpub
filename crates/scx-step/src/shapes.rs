// Written for solidcorex. Apache-2.0.
//! The representations a file gives one part's shape in, and which of them are alternatives.
//!
//! A part's shape is the representation its `SHAPE_DEFINITION_REPRESENTATION` names, with
//! those a relationship without a transformation says are the same shape (an exact body and its
//! tessellation often stand so side by side). A part can also be given in further shapes, one
//! `SHAPE_DEFINITION_REPRESENTATION` each, marked by a `NAME_ATTRIBUTE` of the value
//! `alternative shape representation` (CAx-IF Recommended Practices for Alternative Shapes 1.0,
//! section 5): the same part once more, coarser or simplified, under its representation's name.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::product::{Definition, ItemKind, ProductStructure};
use scx_p21::{Exchange, Param};

use crate::products::ProductTree;

/// What the `NAME_ATTRIBUTE` of an alternative says.
const ALTERNATIVE: &str = "alternative shape representation";

/// One representation of a part's shape that lists a body or a mesh, itself or through mapped
/// items ([`ProductTree::shapes`]).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct PartShape {
    /// The part (index into [`ProductTree::parts`]).
    pub part: usize,
    /// The representation (entity id).
    pub representation: u64,
    /// Its name, or that of the representation it is related to as the same shape where it
    /// has none: what a system calls the shape, such as `LOD_1`.
    pub name: Arc<str>,
    /// Whether it is kept apart from the part's main shape, as an alternative to it. A part is its
    /// main shape or one of its alternatives, never both at once.
    ///
    /// This says how the shape is used, not only how the file marks it. An alternative always has
    /// the mark. A shape that has it can be the main one all the same, and is `false` here: of a
    /// part without components whose other shapes have no body, the first marked one that has a
    /// body, or the first where none has one and all are marked.
    pub alternative: bool,
}

/// Shapes that are alternatives: the `PRODUCT_DEFINITION` and the representation of each.
pub(crate) type Alternatives = BTreeSet<(u64, u64)>;

/// The shapes `ex` marks as alternatives, and the `NAME_ATTRIBUTE`s that mark them.
pub(crate) fn alternatives(ex: &Exchange, ps: &ProductStructure) -> (Alternatives, BTreeSet<u64>) {
    let given: Alternatives = ps
        .definitions
        .iter()
        .flat_map(|d| d.shapes.iter().map(move |&s| (d.entity, s)))
        .filter_map(|(d, s)| Some((d, ps.representations.get(s)?.entity)))
        .collect();
    if given.is_empty() {
        return Default::default();
    }
    let marked = |p: &[Param]| {
        let value = p.first()?.as_str()?.trim();
        if !value.eq_ignore_ascii_case(ALTERNATIVE) {
            return None;
        }
        let p = ex.get(p.get(1)?.as_ref_id()?)?;
        let p = p.record("SHAPE_DEFINITION_REPRESENTATION")?;
        let shape = ex.get(p.first()?.as_ref_id()?)?;
        let definition = shape.record("PRODUCT_DEFINITION_SHAPE")?.get(2)?;
        Some((definition.as_ref_id()?, p.get(1)?.as_ref_id()?)).filter(|of| given.contains(of))
    };
    ex.instances()
        .filter_map(|(id, e)| Some((marked(e.record("NAME_ATTRIBUTE")?)?, id)))
        .unzip()
}

/// `marked`, the shapes the file marks as alternatives, without those that are main shapes all the
/// same. This alone decides it.
///
/// A part without components is placed with a body where the file gives it one: where none of its
/// other shapes lists one, itself or through mapped items, the first marked one that does is a
/// main shape. Where none does and all are marked, the first is. A part with components has its
/// shape from them, and a marked shape of it is another picture of the whole: it stays an
/// alternative, also where the file gives no shape without the mark.
pub(crate) fn kept_apart(
    ps: &ProductStructure,
    plain: &[Vec<usize>],
    marked: Alternatives,
) -> Alternatives {
    let mut alternatives = marked;
    if alternatives.is_empty() {
        return alternatives;
    }
    let apart = apart(ps, plain, &alternatives);
    // The representations that map each, and those that list a body.
    let mut mapped_by: Vec<Vec<usize>> = vec![Vec::new(); ps.representations.len()];
    let mut has = vec![false; ps.representations.len()];
    let mut todo = Vec::new();
    for (rep, r) in ps.representations.iter().enumerate() {
        for item in &r.items {
            match item.kind {
                ItemKind::Body(_) => todo.push(rep),
                ItemKind::Mapped { map, .. } => {
                    let of = ps.maps.get(map).map(|m| m.representation);
                    if let Some(by) = of.and_then(|of| mapped_by.get_mut(of)) {
                        by.push(rep);
                    }
                }
                _ => {}
            }
        }
    }
    while let Some(rep) = todo.pop() {
        match has.get_mut(rep) {
            Some(has) if !*has => *has = true,
            _ => continue,
        }
        todo.extend(mapped_by.get(rep).into_iter().flatten());
        let related = plain.get(rep).into_iter().flatten();
        todo.extend(related.filter(|&&r| apart.get(r) == apart.get(rep)));
    }
    let marked: BTreeSet<u64> = alternatives.iter().map(|&(d, _)| d).collect();
    let assemblies: BTreeSet<usize> = ps.occurrences.iter().map(|o| o.parent).collect();
    for (at, d) in ps.definitions.iter().enumerate() {
        if !marked.contains(&d.entity) || assemblies.contains(&at) {
            continue;
        }
        let all = given(ps, d, plain, &alternatives);
        let mut with = all.iter().filter(|g| has.get(g.rep) == Some(&true));
        let first = match with.next() {
            // Those of the main shape are before the others.
            Some(first) => first.alternative.then_some(first.root),
            None if all.iter().all(|g| g.alternative) => d.shapes.first().copied(),
            None => None,
        };
        if let Some(r) = first.and_then(|root| ps.representations.get(root)) {
            alternatives.remove(&(d.entity, r.entity));
        }
    }
    alternatives
}

/// A representation of a part's shape (indices into [`ProductStructure::representations`]).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Given {
    pub(crate) rep: usize,
    /// The one a `SHAPE_DEFINITION_REPRESENTATION` names that it is related to, or is.
    root: usize,
    pub(crate) alternative: bool,
}

impl Given {
    /// The alternative that it is of, by its representation; `None` for the main shape.
    pub(crate) fn shape(self) -> Option<usize> {
        self.alternative.then_some(self.root)
    }
}

/// The representations of `d`'s shape, each once: those of the main shape by id, then each
/// alternative with those related to it and to no shape before it. `plain` has the
/// representations each is related to as the same shape.
pub(crate) fn given(
    ps: &ProductStructure,
    d: &Definition,
    plain: &[Vec<usize>],
    alternatives: &Alternatives,
) -> Vec<Given> {
    let alternative = |rep: usize| {
        let r = ps.representations.get(rep);
        r.is_some_and(|r| alternatives.contains(&(d.entity, r.entity)))
    };
    let (others, main): (Vec<usize>, Vec<usize>) = d.shapes.iter().partition(|&&s| alternative(s));
    // A shape of its own is not reached from another, whatever relates the two.
    let mut met: BTreeSet<usize> = d.shapes.iter().copied().collect();
    let mut roots = met.clone();
    let mut all = Vec::new();
    let mut reach = |root: usize, alternative: bool, all: &mut Vec<Given>| {
        let mut todo: Vec<usize> = roots.take(&root).into_iter().collect();
        while let Some(rep) = todo.pop() {
            all.push(Given {
                rep,
                root,
                alternative,
            });
            let related = plain.get(rep).into_iter().flatten();
            todo.extend(related.filter(|&&next| met.insert(next)));
        }
    };
    for root in main {
        reach(root, false, &mut all);
    }
    all.sort_unstable_by_key(|g| g.rep);
    for root in others {
        let from = all.len();
        reach(root, true, &mut all);
        if let Some(own) = all.get_mut(from..) {
            own.sort_unstable_by_key(|g| g.rep);
        }
    }
    all
}

/// Whether the representation `rep` is of an alternative of the definition `d` (entity ids).
pub(crate) fn is_alternative(
    ps: &ProductStructure,
    plain: &[Vec<usize>],
    alternatives: &Alternatives,
    d: u64,
    rep: u64,
) -> bool {
    let Some(d) = ps.definitions.iter().find(|x| x.entity == d) else {
        return false;
    };
    let is = |g: &Given| ps.representations.get(g.rep).map(|r| r.entity) == Some(rep);
    let mut given = given(ps, d, plain, alternatives).into_iter();
    given.any(|g| g.alternative && is(&g))
}

/// A number for each representation, by its place, that is another for two of one part where
/// one is of the part's main shape and one of an alternative, or both of two alternatives. Two
/// that are related as the same shape and have one number are one shape of every part.
pub(crate) fn apart(
    ps: &ProductStructure,
    plain: &[Vec<usize>],
    alternatives: &Alternatives,
) -> Vec<usize> {
    let mut numbers = vec![0; ps.representations.len()];
    let mut last = 0;
    let marked: BTreeSet<u64> = alternatives.iter().map(|&(d, _)| d).collect();
    for d in ps.definitions.iter().filter(|d| marked.contains(&d.entity)) {
        // Those of one number so far that this part keeps apart have two after it.
        let mut new = BTreeMap::new();
        for g in given(ps, d, plain, alternatives) {
            if let Some(number) = numbers.get_mut(g.rep) {
                *number = *new.entry((*number, g.shape())).or_insert_with(|| {
                    last += 1;
                    last
                });
            }
        }
    }
    numbers
}

/// The shapes the walk of the tree met.
#[derive(Debug, Default)]
pub(crate) struct Shapes {
    pub(crate) met: Vec<PartShape>,
    /// The place in `met` of a part's representation.
    at: BTreeMap<(usize, usize), usize>,
    /// The names, by representation, so that a name many parts share is kept once.
    names: BTreeMap<usize, Arc<str>>,
}

impl Shapes {
    /// The place of `given`, a representation of part `part`'s shape.
    pub(crate) fn place(&mut self, ps: &ProductStructure, part: usize, given: Given) -> usize {
        let place = self.met.len();
        let at = *self.at.entry((part, given.rep)).or_insert(place);
        if at == place {
            let name = |rep: usize| ps.representations.get(rep).map_or("", |r| r.name.as_str());
            let named = if name(given.rep).trim().is_empty() {
                given.root
            } else {
                given.rep
            };
            let name = self
                .names
                .entry(named)
                .or_insert_with(|| name(named).into());
            self.met.push(PartShape {
                part,
                representation: ps.representations.get(given.rep).map_or(0, |r| r.entity),
                name: name.clone(),
                alternative: given.alternative,
            });
        }
        at
    }
}

impl ProductTree {
    /// The shapes of the part `part` (index into [`ProductTree::parts`]) that list a body or a
    /// mesh, the main one's first.
    pub fn shapes_of(&self, part: usize) -> impl Iterator<Item = &PartShape> {
        self.shapes.iter().filter(move |s| s.part == part)
    }
}
