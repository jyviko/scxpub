// Written for solidcorex. Apache-2.0.
//! A piece's own formula and certified enclosures of its point and partials to order 2 over
//! any uv box (research 73 §4.4, row SM5): [`scx_surface::patch`], where the blend's station
//! (research 80 row BL1) reads it too, and the interval helpers the systems here share.

use std::collections::BTreeMap;
use std::sync::Mutex;

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

pub(crate) use scx_surface::patch::{Jet, Jet1, Near, Patch};

/// `a . b` over intervals.
pub(crate) fn dot(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Ivl {
    a.dot(b)
}

/// The vector of intervals holding `v` exactly.
pub(crate) fn lift(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// The middle of each component.
pub(crate) fn mid(v: Vec3<Ivl>) -> Vec3 {
    Vec3::new(v.x.mid(), v.y.mid(), v.z.mid())
}

/// Values of a surface's pieces kept by the surface (0 or 1) and the piece's uv box, for a
/// value that is a function of those alone: one kept is the one made again, bit for bit, so
/// what is decided with it is unchanged (row PF2824: a piece is in many pairs, and each asked
/// its jet and its halves again). The map sits behind an uncontended lock so its holder
/// stays `Sync`; a held lock makes the value afresh.
///
/// It holds at most [`KEPT_BOXES`] values and starts over when full: a survey halves pieces for as
/// long as its budget lasts, and a map kept for all of them grew to 16 GB on a plane tangent to a
/// net all along a curve (row PF6774).
/// perf: a survey past that many pieces makes some of them again.
#[derive(Debug)]
pub(crate) struct ByBox<T> {
    kept: Mutex<BTreeMap<BoxKey, Option<T>>>,
}

/// The most values a [`ByBox`] holds, tens of megabytes of the largest it keeps (a piece with its
/// range form).
const KEPT_BOXES: usize = 1 << 15;

/// A piece's surface (0 or 1) and the bits of its uv box's corners ([`ByBox`]).
type BoxKey = (usize, [u64; 4]);

impl<T> Default for ByBox<T> {
    fn default() -> Self {
        Self {
            kept: Mutex::new(BTreeMap::new()),
        }
    }
}

impl<T: Copy> ByBox<T> {
    /// The value kept for `side` over `uv`, or `make`'s, then kept.
    pub(crate) fn get_or(
        &self,
        side: usize,
        uv: &Extent2d,
        make: impl FnOnce() -> Option<T>,
    ) -> Option<T> {
        let key = (
            side,
            [uv.min().x, uv.min().y, uv.max().x, uv.max().y].map(f64::to_bits),
        );
        if let Ok(kept) = self.kept.try_lock()
            && let Some(v) = kept.get(&key)
        {
            return *v;
        }
        let v = make();
        if let Ok(mut kept) = self.kept.try_lock() {
            if kept.len() >= KEPT_BOXES {
                kept.clear();
            }
            kept.insert(key, v);
        }
        v
    }
}

/// How many expansions an [`Expansions`] keeps.
const KEPT: usize = 8;

/// A patch's expansions ([`Patch::near`]) kept by the box they were taken over, the last
/// [`KEPT`] of them: a solve halving one side of a box leaves the other surface's box as it
/// was, and its two halves (taken depth first) ask that surface's expansion over the same
/// box again. An expansion is a function of the patch and the box alone, so one kept is the
/// one [`Patch::near`] would take again, bit for bit: what a solve decides is unchanged.
/// The ring sits behind an uncontended lock so a system stays `Sync`; a held lock takes the
/// expansion afresh.
pub(crate) struct Expansions<'s, const N: usize> {
    patch: Patch<'s>,
    kept: Mutex<Kept<'s, N>>,
}

/// The kept expansions, the oldest replaced first.
struct Kept<'s, const N: usize> {
    at: Vec<([u64; 4], Option<Near<'s, N>>)>,
    next: usize,
}

impl<'s, const N: usize> Expansions<'s, N> {
    /// None kept yet.
    pub(crate) const fn new(patch: Patch<'s>) -> Self {
        Self {
            patch,
            kept: Mutex::new(Kept {
                at: Vec::new(),
                next: 0,
            }),
        }
    }

    /// [`Patch::near`] over `u x v`, taken once per box among the last [`KEPT`].
    pub(crate) fn near(&self, u: Ivl, v: Ivl) -> Option<Near<'s, N>> {
        let key = [u.lo, u.hi, v.lo, v.hi].map(f64::to_bits);
        let Ok(mut kept) = self.kept.try_lock() else {
            return self.patch.near(u, v);
        };
        if let Some((_, near)) = kept.at.iter().find(|(k, _)| *k == key) {
            return near.clone();
        }
        let near = self.patch.near(u, v);
        let slot = kept.next;
        if let Some(e) = kept.at.get_mut(slot) {
            *e = (key, near.clone());
        } else {
            kept.at.push((key, near.clone()));
        }
        kept.next = (slot + 1) % KEPT;
        near
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Row PF6774: a survey's memo of its pieces is bounded however many it makes, and answers
    /// each as made.
    #[test]
    fn a_memo_of_pieces_never_holds_more_than_its_bound() {
        let kept = ByBox::<usize>::default();
        let whole = |k: usize| {
            #[allow(clippy::cast_precision_loss)] // small whole numbers
            let x = k as f64;
            Extent2d::from_bounds(x, 0.0, x + 1.0, 1.0).unwrap()
        };
        for k in 0..=2 * KEPT_BOXES {
            assert_eq!(kept.get_or(k % 2, &whole(k), || Some(k)), Some(k));
            assert!(kept.kept.lock().unwrap().len() <= KEPT_BOXES);
        }
        // one made since the last start is not made again; one before it is made as it was
        let last = 2 * KEPT_BOXES;
        assert_eq!(kept.get_or(last % 2, &whole(last), || None), Some(last));
        assert_eq!(kept.get_or(0, &whole(0), || Some(0)), Some(0));
    }
}
