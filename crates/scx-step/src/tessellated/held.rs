// Written for solidcorex. Apache-2.0.
//! Which faces the file lists beside a solid or shell that has them already.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::{Instance, Param};

use super::MAX_LOOK_UPS;
use super::item::faces_of;

/// The solids and shells that have a face the file lists too.
#[derive(Debug, Default)]
pub(crate) struct Holders {
    /// Those of each such face, in id order.
    of: BTreeMap<u64, Vec<u64>>,
    /// All of them.
    all: BTreeSet<u64>,
    /// The look-ups there are left.
    left: usize,
    /// Whether they did not suffice.
    short: bool,
}

impl Holders {
    /// Those among `items`, all the file's representations list, by entity id.
    pub(super) fn new(items: &BTreeMap<u64, &Instance>) -> Self {
        let mut made = Self {
            left: MAX_LOOK_UPS,
            ..Self::default()
        };
        for (&holder, e) in items {
            for face in faces_of(e).iter().filter_map(Param::as_ref_id) {
                if face == holder || !items.contains_key(&face) {
                    continue;
                }
                let of = made.of.entry(face).or_default();
                if of.last() != Some(&holder) {
                    of.push(holder);
                }
                made.all.insert(holder);
            }
        }
        made
    }

    /// The faces among `listed`, items listed together, that another of them has. A face is not
    /// among them where the look-ups did not suffice to find that out ([`Holders::short`]).
    pub(crate) fn had(&mut self, listed: &BTreeSet<u64>) -> BTreeSet<u64> {
        let mut had = BTreeSet::new();
        if self.of.is_empty() {
            return had;
        }
        let beside: Vec<u64> = listed.intersection(&self.all).copied().collect();
        if beside.is_empty() {
            return had;
        }
        for item in listed {
            let Some(of) = self.of.get(item) else {
                continue;
            };
            // Each of the fewer is looked up among the more.
            let (few, many) = if of.len() < beside.len() {
                (of, &beside)
            } else {
                (&beside, of)
            };
            for holder in few {
                if self.left == 0 {
                    self.short = true;
                    break;
                }
                self.left -= 1;
                if many.binary_search(holder).is_ok() {
                    had.insert(*item);
                    break;
                }
            }
        }
        had
    }

    /// These with no face but those `kept`, and all the look-ups again.
    pub(super) fn only(mut self, kept: impl Fn(&u64) -> bool) -> Self {
        self.of.retain(|face, _| kept(face));
        self.all = self.of.values().flatten().copied().collect();
        self.left = MAX_LOOK_UPS;
        self
    }

    /// Takes `n` of the look-ups there are left, and says whether they suffice.
    pub(crate) fn take(&mut self, n: usize) -> bool {
        let enough = n <= self.left;
        self.short |= !enough;
        self.left = self.left.saturating_sub(n);
        enough
    }

    /// Whether no solid or shell has a face the file lists too.
    pub(crate) fn is_empty(&self) -> bool {
        self.of.is_empty()
    }

    /// Whether a face may be beside a solid that has it without [`Holders::had`] saying so.
    pub(crate) const fn short(&self) -> bool {
        self.short
    }
}
