// Written for solidcorex.
//! Which of a relationship's two sides lists an item, where a side is more than the one
//! representation the relationship names.
//!
//! A relationship without a transformation says that its two representations are one shape: many
//! files give a product an empty `SHAPE_REPRESENTATION` and list its body and placements in the
//! one plainly linked to it. So a side is every representation such links join to the named one.
//! The groups are found once per file (a ring of links is one group like any other), and an
//! item is looked up among them, not searched for in the lists.

use super::Representation;

/// Who lists what: (item's entity id, who lists it), sorted.
struct Listed(Vec<(u64, usize)>);

impl Listed {
    /// The items of `reps`, each listed by `who` of its representation's index.
    fn new(reps: &[Representation], who: impl Fn(usize) -> usize) -> Self {
        let mut all: Vec<(u64, usize)> = Vec::new();
        for (r, rep) in reps.iter().enumerate() {
            let who = who(r);
            all.extend(rep.items.iter().map(|i| (i.entity, who)));
        }
        all.sort_unstable();
        all.dedup();
        Self(all)
    }

    /// Whether `one` lists `item` and `other` does not.
    fn only_by(&self, one: usize, other: usize, item: u64) -> bool {
        let by = |who| self.0.binary_search(&(item, who)).is_ok();
        by(one) && !by(other)
    }
}

/// The groups of a file's representations and the items each lists.
pub(super) struct Sides {
    /// Each representation's group: the least index of a representation in it.
    group: Vec<usize>,
    by_group: Listed,
    by_one: Listed,
}

impl Sides {
    /// The groups `plain` joins `reps` into: the two representations (indices into `reps`) of
    /// each relationship that says they are one shape.
    pub(super) fn new(
        reps: &[Representation],
        plain: impl IntoIterator<Item = (usize, usize)>,
    ) -> Self {
        let mut group: Vec<usize> = (0..reps.len()).collect();
        for (a, b) in plain {
            let (a, b) = (first(&mut group, a), first(&mut group, b));
            if let Some(g) = group.get_mut(a.max(b)) {
                *g = a.min(b);
            }
        }
        for r in 0..group.len() {
            first(&mut group, r);
        }
        let of = |r: usize| group.get(r).copied().unwrap_or(r);
        Self {
            by_group: Listed::new(reps, of),
            by_one: Listed::new(reps, |r| r),
            group,
        }
    }

    /// Whether `item` is listed on the side of representation `one` and not on that of
    /// `other`. Where plain links join the two sides themselves, their one group tells nothing
    /// apart, and only the two representations are asked.
    pub(super) fn only_in(&self, one: usize, other: usize, item: u64) -> bool {
        match (self.group.get(one), self.group.get(other)) {
            (Some(g), Some(o)) if g != o => self.by_group.only_by(*g, *o, item),
            _ => self.by_one.only_by(one, other, item),
        }
    }
}

/// The first representation of the group `r` is in. Every step leads to a lower index, so a ring
/// of links ends too; the way there is shortened to one step, so the next asking is short.
fn first(group: &mut [usize], r: usize) -> usize {
    let next = |group: &[usize], r: usize| group.get(r).copied().unwrap_or(r);
    let mut top = r;
    while next(group, top) != top {
        top = next(group, top);
    }
    let mut at = r;
    while at != top {
        let up = next(group, at);
        if let Some(g) = group.get_mut(at) {
            *g = top;
        }
        at = up;
    }
    top
}
