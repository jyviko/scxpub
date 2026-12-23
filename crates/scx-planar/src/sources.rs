// Written for solidcorex. Apache-2.0.
//! Which segment given each segment of a loop came from, and which way round (PF6690).
//!
//! [`Region::new`](crate::Region::new) and [`Polycurve::new`](crate::Polycurve::new) hold a loop
//! as given but for two things: a region may run it the other way, and an ellipse arc that would
//! miss its joint and has no single rational form is split into pieces
//! ([`Segment::moved_to`](crate::Segment::moved_to)). A caller numbers segments as it gave them,
//! so what an operation says of a stored segment is put in those numbers here, and what a caller
//! says of a given one is read for all its pieces.
//!
//! A given segment's pieces are neighbours and never run over the loop's start, so stored numbers
//! follow given ones, up or (turned) down.

use core::ops::Range;

/// The segments of a loop against the ones given ([`Loop::sources`](crate::Loop::sources),
/// [`Polycurve::sources`](crate::Polycurve::sources)).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SourceMap {
    /// How many segments the loop holds.
    len: usize,
    /// Whether it runs the other way from the one given.
    turned: bool,
    /// Each stored segment's given one; `None` where each given segment is one stored.
    from: Option<Box<[usize]>>,
    /// Whether every piece counts as a segment given: a drawn loop, numbered as it was built,
    /// where `from` only says which segments are pieces of one ([`SourceMap::goes_on`]).
    each: bool,
}

/// What a stored segment is of the ones given ([`SourceMap::given`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GivenPiece {
    /// The index of the segment given.
    pub segment: usize,
    /// Whether it runs against the way it was given.
    pub reversed: bool,
    /// Which of the segment's pieces it is, counted the way the segment was given.
    pub piece: usize,
    /// How many pieces the segment has: one, but where it was split.
    pub pieces: usize,
}

impl SourceMap {
    /// A loop of `len` segments held as given.
    pub(crate) const fn as_given(len: usize) -> Self {
        Self {
            len,
            turned: false,
            from: None,
            each: false,
        }
    }

    /// A loop whose stored segment `k` came from given segment `from[k]`, in the order given.
    pub(crate) fn split(from: Vec<usize>) -> Self {
        Self {
            len: from.len(),
            turned: false,
            from: Some(from.into_boxed_slice()),
            each: false,
        }
    }

    /// The map with each segment still numbered as its own, those of one entry of `same` (in the
    /// order given) marked as pieces of one segment.
    pub(crate) fn marked(self, mut same: Vec<usize>) -> Self {
        if self.turned {
            same.reverse();
        }
        Self {
            from: Some(same.into_boxed_slice()),
            each: true,
            ..self
        }
    }

    /// The segments given, where they are numbered apart from the pieces.
    fn numbered(&self) -> Option<&[usize]> {
        self.from.as_deref().filter(|_| !self.each)
    }

    /// The map once the loop is run the other way.
    pub(crate) fn reversed(mut self) -> Self {
        self.turned = !self.turned;
        if let Some(from) = &mut self.from {
            from.reverse();
        }
        self
    }

    /// Whether the loop runs the other way from the one given.
    #[must_use]
    pub const fn turned(&self) -> bool {
        self.turned
    }

    /// Whether a given segment was split, so that the loop holds more segments than were given.
    #[must_use]
    pub fn is_split(&self) -> bool {
        self.numbered().is_some()
    }

    /// How many segments were given.
    #[must_use]
    pub fn given_len(&self) -> usize {
        self.numbered().map_or(self.len, |from| {
            let last = from.first().max(from.last());
            last.map_or(0, |g| g + 1)
        })
    }

    /// The index of the segment given that stored segment `k` came from; `None` past the last.
    #[must_use]
    pub fn given_index(&self, k: usize) -> Option<usize> {
        if k >= self.len {
            return None;
        }
        match self.numbered() {
            Some(from) => from.get(k).copied(),
            None if self.turned => Some(self.len - 1 - k),
            None => Some(k),
        }
    }

    /// What stored segment `k` is of the segments given; `None` past the last.
    #[must_use]
    pub fn given(&self, k: usize) -> Option<GivenPiece> {
        let segment = self.given_index(k)?;
        let all = self.pieces(segment);
        Some(GivenPiece {
            segment,
            reversed: self.turned,
            piece: if self.turned {
                all.end - 1 - k
            } else {
                k - all.start
            },
            pieces: all.len(),
        })
    }

    /// The stored segments that given segment `segment` is held as, in the order the loop runs
    /// (the last piece first where it is turned); empty past the last given.
    #[must_use]
    pub fn pieces(&self, segment: usize) -> Range<usize> {
        let Some(from) = self.numbered() else {
            return match (segment < self.len, self.turned) {
                (false, _) => 0..0,
                (true, false) => segment..segment + 1,
                (true, true) => self.len - 1 - segment..self.len - segment,
            };
        };
        let before = |g: usize| {
            if self.turned {
                g > segment
            } else {
                g < segment
            }
        };
        let start = from.partition_point(|&g| before(g));
        let end = from.partition_point(|&g| before(g) || g == segment);
        start..end
    }

    /// Whether stored segment `k` goes on from the one before it as a later piece of one given
    /// segment, so an operation makes of the two what it would of that segment.
    #[must_use]
    pub fn goes_on(&self, k: usize) -> bool {
        self.from
            .as_deref()
            .zip(k.checked_sub(1))
            .is_some_and(|(from, before)| from.get(k).is_some_and(|g| from.get(before) == Some(g)))
    }

    /// The index of the segment given that the `b`th segment is of, counted the way the loop was
    /// given: an operation's own number for it, which is the given one where nothing was split.
    #[must_use]
    pub fn given_of_built(&self, b: usize) -> Option<usize> {
        self.given_index(self.stored(b)?)
    }

    /// The stored index of the `b`th segment counted the way the loop was given.
    fn stored(&self, b: usize) -> Option<usize> {
        if self.turned {
            self.len.checked_sub(b + 1)
        } else {
            Some(b)
        }
    }

    /// `built`, an entry for each segment counted the way the loop was given, as the entries of
    /// each segment given: its pieces', first to last as it was given.
    #[must_use]
    pub fn by_given<T>(&self, built: Vec<T>) -> Vec<Vec<T>> {
        let mut out: Vec<Vec<T>> = (0..self.given_len()).map(|_| Vec::new()).collect();
        for (b, entry) in built.into_iter().enumerate() {
            if let Some(slot) = self.given_of_built(b).and_then(|g| out.get_mut(g)) {
                slot.push(entry);
            }
        }
        out
    }

    /// `joins` (whether each segment given goes on the curve of the one before it; a missing
    /// entry `false`) for every segment counted the way the loop was given: a segment's first
    /// piece as the segment, a later one as `cut` says of the joint before stored segment `k`.
    #[must_use]
    pub fn built_joins(&self, joins: &[bool], cut: impl Fn(usize) -> bool) -> Vec<bool> {
        let at = |b: usize| self.given_of_built(b);
        (0..self.len)
            .map(|b| match (at(b), b.checked_sub(1).and_then(at)) {
                // turned, the joint is the one before the piece given first of the two
                (here, before) if here == before => {
                    self.stored(b - usize::from(self.turned)).is_some_and(&cut)
                }
                (Some(g), _) => joins.get(g).copied().unwrap_or(false),
                (None, _) => false,
            })
            .collect()
    }

    /// `given`, an entry for each segment given, as an entry for each stored one. A segment past
    /// the entries has none, so a full list is as long as the loop.
    #[must_use]
    pub fn spread<T: Clone>(&self, given: &[T]) -> Vec<T> {
        (0..self.len)
            .filter_map(|k| given.get(self.given_index(k)?).cloned())
            .collect()
    }

    /// The map of a loop rebuilt from the stored segments of one mapped by `parent`: from its own
    /// segments to the ones given to the parent, turned where one of the two is.
    #[must_use]
    pub fn through(&self, parent: &Self) -> Self {
        let turned = self.turned != parent.turned;
        if !self.is_split() && !parent.is_split() {
            return Self {
                turned,
                ..Self::as_given(self.len)
            };
        }
        let from = (0..self.len)
            .filter_map(|k| parent.given_index(self.given_index(k)?))
            .collect();
        Self {
            len: self.len,
            turned,
            from: Some(from),
            each: false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Four given, the second in three pieces.
    fn split() -> SourceMap {
        SourceMap::split(vec![0, 1, 1, 1, 2, 3])
    }

    #[test]
    fn a_split_segment_maps_both_ways_round() {
        let m = split();
        assert_eq!(m.given_len(), 4);
        assert_eq!([0, 1, 2, 3].map(|g| m.pieces(g)), [0..1, 1..4, 4..5, 5..6]);
        assert_eq!(m.pieces(4), 6..6);
        let of = |m: &SourceMap, k| {
            m.given(k)
                .map(|g| (g.segment, g.reversed, g.piece, g.pieces))
        };
        assert_eq!(of(&m, 3), Some((1, false, 2, 3)));
        assert_eq!(of(&m, 4), Some((2, false, 0, 1)));
        assert_eq!(of(&m, 6), None);
        assert_eq!(
            m.spread(&['a', 'b', 'c', 'd']),
            ['a', 'b', 'b', 'b', 'c', 'd']
        );
        let on: Vec<bool> = (0..6).map(|k| m.goes_on(k)).collect();
        assert_eq!(on, [false, false, true, true, false, false]);

        let r = m.clone().reversed();
        assert_eq!(r.given_len(), 4);
        assert_eq!([0, 1, 2, 3].map(|g| r.pieces(g)), [5..6, 2..5, 1..2, 0..1]);
        // the piece first in the loop is the last of the segment as given
        assert_eq!(of(&r, 2), Some((1, true, 2, 3)));
        assert_eq!(of(&r, 4), Some((1, true, 0, 3)));
        assert_eq!(
            r.spread(&['a', 'b', 'c', 'd']),
            ['d', 'c', 'b', 'b', 'b', 'a']
        );
        assert_eq!(r.reversed(), m);
    }

    #[test]
    fn an_operation_s_numbers_are_read_by_given_segment() {
        for m in [split(), split().reversed()] {
            // built numbers count the way the loop was given, turned or not
            assert_eq!(
                m.by_given(vec![10, 11, 12, 13, 14, 15]),
                [vec![10], vec![11, 12, 13], vec![14], vec![15]]
            );
            let joins = [false, true, false, true];
            let built = m.built_joins(&joins, |_| true);
            assert_eq!(built, [false, true, true, true, false, true]);
            let built = m.built_joins(&joins, |_| false);
            assert_eq!(built, [false, true, false, false, false, true]);
            // the cut asked of is the one between the two, whichever way the loop runs
            let first = if m.turned() { 4 } else { 2 };
            let built = m.built_joins(&[], |k| k == first);
            assert_eq!(built, [false, false, true, false, false, false]);
            let built = m.built_joins(&[], |k| k == 3);
            assert_eq!(built, [false, false, false, true, false, false]);
        }
    }

    #[test]
    fn a_drawn_loop_is_numbered_as_built_and_still_knows_its_cuts() {
        let m = SourceMap::as_given(4).reversed().marked(vec![0, 1, 1, 2]);
        assert!(!m.is_split());
        assert_eq!(m.given_len(), 4);
        assert_eq!(m.given_index(0), Some(3));
        let on: Vec<bool> = (0..4).map(|k| m.goes_on(k)).collect();
        assert_eq!(on, [false, false, true, false]);
    }

    #[test]
    fn a_loop_held_as_given_keeps_no_list() {
        let m = SourceMap::as_given(3);
        let r = m.clone().reversed();
        for (map, given) in [(&m, [0, 1, 2]), (&r, [2, 1, 0])] {
            assert!(!map.is_split());
            assert_eq!(map.given_len(), 3);
            for (k, g) in given.into_iter().enumerate() {
                assert_eq!(map.given_index(k), Some(g));
                assert_eq!(map.pieces(g), k..k + 1);
                assert!(!map.goes_on(k));
            }
            assert!(map.pieces(3).is_empty());
        }
        assert_eq!(r.through(&r), m);
    }

    #[test]
    fn maps_compose_through_a_turn_and_a_later_split() {
        // rebuilt from the split loop's stored segments, turned, its stored 2 split again
        let parent = split();
        let child = SourceMap::split(vec![0, 1, 2, 2, 3, 4, 5]).reversed();
        let all = child.through(&parent);
        assert!(all.turned());
        assert_eq!(all.given_len(), 4);
        assert_eq!(all.pieces(1), 2..6);
        assert_eq!(all.given(1).map(|g| g.segment), Some(2));
        // a loop with no split of its own names the parent's
        let plain = SourceMap::as_given(6).through(&parent.clone().reversed());
        assert_eq!(plain, parent.reversed());
    }
}
