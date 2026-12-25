// Written for solidcorex. Apache-2.0.
//! The records of a part's PMI that go into the file, decided before the file is begun: of those
//! that write at all ([`super::check`]) the ones the edition it is written in holds
//! ([`super::super::edition`]). In this order, so that a record that does not write asks for no
//! edition.
//!
//! **What hangs on a record left out goes with it.** A tolerance to `A` without its datum `A` is
//! a different requirement, and so is one to an `A` that rests on fewer datum targets than it
//! was given (ISO 5459, ASME Y14.5: the targets are what establishes the datum). Neither is
//! written; each is listed with the cause [`PmiCause::DatumLeftOut`] or
//! [`PmiCause::DatumTargetLeftOut`]. Where letters are given twice, the datum a frame means is
//! not known, so the frames that name them go too, though one of the two is written.
//!
//! A datum itself stays with the targets it has left, and that they are fewer is listed
//! ([`Omitted::TargetSet`]). With none left it goes, and so does a size that establishes it: the
//! file would say that the whole feature is the datum ([`PmiCause::NoTargetLeft`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::protocol::Ap242Edition;

use super::super::Omitted;
use super::super::edition::{Element, Needs, Taken};
use super::super::error::PmiCause;
use crate::pmi::counts::{self, Count};
use crate::pmi::{Datum, Dimension, On, Pmi, Record, Standard, Target, Tolerance};

/// The first edition of AP242 that holds a record of a part's PMI.
pub(crate) type First<'a> = &'a dyn Fn(&Pmi<On>, Record) -> Ap242Edition;

/// Edition 1 holds every record there is: a kind or a value a later one brought is told apart
/// here. A composite tolerance is one record, so it needs what the latest of its frames does.
pub(crate) const fn first(_: &Pmi<On>, _: Record) -> Ap242Edition {
    Ap242Edition::First
}

/// Reports each of `records`, of the PMI `pmi` of the part `part`, with the edition it needs.
pub(crate) fn needs(
    part: usize,
    pmi: &Pmi<On>,
    records: &Records<'_>,
    first: First<'_>,
    needs: &mut Needs,
) {
    for record in records.all() {
        needs.add(Element::Pmi { part, record }, first(pmi, record));
    }
}

/// Records of a part's PMI, each with its index in its list there.
#[derive(Default)]
pub(crate) struct Records<'p> {
    pub standard: Option<Standard>,
    pub datums: Vec<(usize, &'p Datum<On>)>,
    pub dimensions: Vec<(usize, &'p Dimension<On>)>,
    pub targets: Vec<(usize, &'p Target<On>)>,
    pub tolerances: Vec<(usize, &'p Tolerance<On>)>,
}

impl Records<'_> {
    /// Each of them, in the order they are written.
    pub fn all(&self) -> impl Iterator<Item = Record> + '_ {
        let datums = self.datums.iter().map(|r| Record::Datum(r.0));
        let dimensions = self.dimensions.iter().map(|r| Record::Dimension(r.0));
        let targets = self.targets.iter().map(|r| Record::Target(r.0));
        let tolerances = self.tolerances.iter().map(|r| Record::Tolerance(r.0));
        datums.chain(dimensions).chain(targets).chain(tolerances)
    }

    /// Whether there is none.
    pub fn is_empty(&self) -> bool {
        self.datums.is_empty()
            && self.dimensions.is_empty()
            && self.targets.is_empty()
            && self.tolerances.is_empty()
    }

    /// Their counts ([`Pmi::counts`]), read off them where they are: a copy of a composite
    /// tolerance recurses into its frames.
    pub fn counts(&self) -> [(Count, u64); 7] {
        let dimensions: Vec<_> = self.dimensions.iter().map(|r| r.1).collect();
        let tolerances: Vec<_> = self.tolerances.iter().map(|r| r.1).collect();
        counts::of_records(
            self.datums.len(),
            &dimensions,
            &tolerances,
            self.targets.len(),
        )
    }
}

/// One record of a part's PMI, to be looked at.
#[derive(Clone, Copy)]
pub(super) enum One<'p> {
    Datum(&'p Datum<On>),
    Dimension(&'p Dimension<On>),
    Target(&'p Target<On>),
    Tolerance(&'p Tolerance<On>),
}

pub(super) type Check = Result<(), PmiCause>;

/// The records of a part that go into its file, and those that do not.
pub(crate) struct Held<'p> {
    pub records: Records<'p>,
    /// Why each of the others is left out, in the order found: the first is one that goes on its
    /// own account, not because of another.
    pub left: Vec<(Record, PmiCause)>,
}

/// The datums the records left out take with them.
#[derive(Default)]
struct Lost<'p> {
    /// The letters a record left out was to establish.
    datums: BTreeSet<&'p str>,
    /// The letters of the datums a target of which is left out.
    reduced: BTreeSet<&'p str>,
}

impl Lost<'_> {
    /// That the datum `letters` was not left out, for a target of it.
    fn datum(&self, letters: &str) -> Check {
        if self.datums.contains(letters) {
            return Err(PmiCause::DatumLeftOut {
                letters: letters.to_owned(),
            });
        }
        Ok(())
    }

    /// That the datum `letters` is as it was given, for a tolerance to it.
    fn whole(&self, letters: &str) -> Check {
        self.datum(letters)?;
        if self.reduced.contains(letters) {
            return Err(PmiCause::DatumTargetLeftOut {
                letters: letters.to_owned(),
            });
        }
        Ok(())
    }
}

/// Keeps the records of `list` that `own` passes; the others go into `left`, as `record` names
/// them.
fn pass<'p, T>(
    list: &mut Vec<(usize, &'p T)>,
    left: &mut Vec<(Record, PmiCause)>,
    record: fn(usize) -> Record,
    mut own: impl FnMut(Record, &'p T) -> Check,
) {
    list.retain(|&(k, one)| match own(record(k), one) {
        Ok(()) => true,
        Err(cause) => {
            left.push((record(k), cause));
            false
        }
    });
}

impl<'p> Held<'p> {
    /// Every record of `pmi`.
    pub fn all(pmi: &'p Pmi<On>) -> Self {
        Self {
            records: Records {
                standard: pmi.standard,
                datums: pmi.datums.iter().enumerate().collect(),
                dimensions: pmi.dimensions.iter().enumerate().collect(),
                targets: pmi.targets.iter().enumerate().collect(),
                tolerances: pmi.tolerances.iter().enumerate().collect(),
            },
            left: Vec::new(),
        }
    }

    /// Leaves out the records that a file in the edition `taken` does not hold, `first` saying
    /// which each of `pmi` needs.
    pub fn within(&mut self, pmi: &Pmi<On>, first: First<'_>, taken: &Taken) {
        self.sift(|record, _| match first(pmi, record) {
            first if taken.holds(first) => Ok(()),
            first => Err(PmiCause::Edition { first }),
        });
    }

    /// Leaves out the records `own` gives a cause for, in the order they are written, and those
    /// that rest on one of them: datums, then dimensions (a size may establish a datum), targets
    /// and tolerances.
    pub(super) fn sift(&mut self, mut own: impl FnMut(Record, One<'p>) -> Check) {
        let Self { records, left } = self;
        let mut lost = Lost::default();
        pass(&mut records.datums, left, Record::Datum, |record, d| {
            own(record, One::Datum(d)).inspect_err(|_| {
                lost.datums.insert(&d.letters);
            })
        });
        pass(
            &mut records.dimensions,
            left,
            Record::Dimension,
            |record, d| {
                own(record, One::Dimension(d))
                    .inspect_err(|_| lost.datums.extend(d.datum.as_deref()))
            },
        );
        let mut based = BTreeSet::new();
        pass(&mut records.targets, left, Record::Target, |record, t| {
            let at = t.datum.as_str();
            let kept = own(record, One::Target(t)).and_then(|()| lost.datum(at));
            let of = if kept.is_ok() {
                &mut based
            } else {
                &mut lost.reduced
            };
            of.insert(at);
            kept
        });
        // A datum with no target left is not the one its targets were to establish.
        let bare: BTreeSet<&str> = lost.reduced.difference(&based).copied().collect();
        let on_targets = |letters: Option<&str>| match letters {
            Some(l) if bare.contains(l) => Err(PmiCause::NoTargetLeft {
                letters: l.to_owned(),
            }),
            _ => Ok(()),
        };
        pass(&mut records.datums, left, Record::Datum, |_, d| {
            on_targets(Some(&d.letters))
        });
        pass(&mut records.dimensions, left, Record::Dimension, |_, d| {
            on_targets(d.datum.as_deref())
        });
        lost.datums.extend(bare);
        pass(
            &mut records.tolerances,
            left,
            Record::Tolerance,
            |record, t| {
                own(record, One::Tolerance(t))?;
                let frames = t.frames().into_iter();
                let mut datums = frames.flat_map(|t| t.datums.iter().flat_map(|c| &c.0));
                datums.try_for_each(|d| lost.whole(&d.letters))
            },
        );
    }

    /// What the file's list says of the PMI `pmi` these are the records of
    /// ([`Written::omitted`](super::super::Written::omitted)).
    pub fn omitted(&self, pmi: &Pmi<On>) -> Vec<Omitted> {
        let mut out = Vec::new();
        if self.records.is_empty() && !self.left.is_empty() {
            out.push(Omitted::WholePmi {
                records: self.left.len(),
            });
        }
        let mut left: Vec<_> = self.left.iter().collect();
        left.sort_by_key(|(record, _)| match *record {
            Record::Datum(k) => (0, k),
            Record::Dimension(k) => (1, k),
            Record::Target(k) => (2, k),
            Record::Tolerance(k) => (3, k),
        });
        out.extend(
            left.into_iter()
                .cloned()
                .map(|(record, cause)| Omitted::Pmi { record, cause }),
        );
        // The targets given and written, by datum.
        let mut sets: BTreeMap<&str, (usize, usize)> = BTreeMap::new();
        for t in &pmi.targets {
            sets.entry(&t.datum).or_default().0 += 1;
        }
        for (_, t) in &self.records.targets {
            sets.entry(&t.datum).or_default().1 += 1;
        }
        sets.retain(|_, (given, written)| written < given);
        out.extend(
            sets.into_iter()
                .map(|(datum, (given, written))| Omitted::TargetSet {
                    datum: datum.to_owned(),
                    given,
                    written,
                }),
        );
        out
    }
}
