// Written for solidcorex. Apache-2.0.
//! The records of a part's PMI that go into the file, decided before the file is begun: those
//! the edition it is written in holds ([`super::super::edition`]).
//!
//! **What hangs on a record left out goes with it.** A tolerance to `A` without its datum `A` is
//! a different requirement, and so is one to an `A` that rests on fewer datum targets than it
//! was given (ISO 5459, ASME Y14.5: the targets are what establishes the datum). Neither is
//! written; each is listed with the cause [`PmiCause::DatumLeftOut`] or
//! [`PmiCause::DatumTargetLeftOut`]. Where letters are given twice, the datum a frame means is
//! not known, so the frames that name them go too, though one of the two is written.

use std::collections::BTreeSet;

use scx_p21::protocol::Ap242Edition;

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

/// Reports each record of the PMI `pmi` of the part `part` with the edition it needs.
pub(crate) fn needs(part: usize, pmi: &Pmi<On>, first: First<'_>, needs: &mut Needs) {
    let datums = (0..pmi.datums.len()).map(Record::Datum);
    let dimensions = (0..pmi.dimensions.len()).map(Record::Dimension);
    let targets = (0..pmi.targets.len()).map(Record::Target);
    let tolerances = (0..pmi.tolerances.len()).map(Record::Tolerance);
    for record in datums.chain(dimensions).chain(targets).chain(tolerances) {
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

/// The records of a part that its file holds, and those it does not.
#[derive(Default)]
pub(crate) struct Held<'p> {
    pub records: Records<'p>,
    /// Why each of the others is left out, in the order the writer comes to them.
    pub left: Vec<(Record, PmiCause)>,
}

pub(super) type Check = Result<(), PmiCause>;

/// The datums the records left out take with them.
#[derive(Default)]
pub(super) struct Lost<'p> {
    /// The letters a record left out was to establish.
    pub datums: BTreeSet<&'p str>,
    /// The letters of the datums a target of which is left out.
    pub reduced: BTreeSet<&'p str>,
}

impl Lost<'_> {
    /// That the datum `letters` was not left out, for a target of it.
    pub fn datum(&self, letters: &str) -> Check {
        if self.datums.contains(letters) {
            return Err(PmiCause::DatumLeftOut {
                letters: letters.to_owned(),
            });
        }
        Ok(())
    }

    /// That the datum `letters` is as it was given, for a tolerance to it.
    pub fn whole(&self, letters: &str) -> Check {
        self.datum(letters)?;
        if self.reduced.contains(letters) {
            return Err(PmiCause::DatumTargetLeftOut {
                letters: letters.to_owned(),
            });
        }
        Ok(())
    }
}

/// The records of `pmi` that a file in the edition `taken` holds, `first` saying which each
/// needs, without those that rest on one it does not hold.
pub(crate) fn held<'p>(pmi: &'p Pmi<On>, first: First<'_>, taken: &Taken) -> Held<'p> {
    let own = |record| match first(pmi, record) {
        first if taken.holds(first) => Ok(()),
        first => Err(PmiCause::Edition { first }),
    };
    let mut out = Held::default();
    out.records.standard = pmi.standard;
    let mut lost = Lost::default();
    for (k, d) in pmi.datums.iter().enumerate() {
        match own(Record::Datum(k)) {
            Ok(()) => out.records.datums.push((k, d)),
            Err(cause) => {
                lost.datums.insert(&d.letters);
                out.left.push((Record::Datum(k), cause));
            }
        }
    }
    for (k, d) in pmi.dimensions.iter().enumerate() {
        match own(Record::Dimension(k)) {
            Ok(()) => out.records.dimensions.push((k, d)),
            Err(cause) => {
                lost.datums.extend(d.datum.as_deref());
                out.left.push((Record::Dimension(k), cause));
            }
        }
    }
    for (k, t) in pmi.targets.iter().enumerate() {
        match own(Record::Target(k)).and_then(|()| lost.datum(&t.datum)) {
            Ok(()) => out.records.targets.push((k, t)),
            Err(cause) => {
                lost.reduced.insert(&t.datum);
                out.left.push((Record::Target(k), cause));
            }
        }
    }
    for (k, t) in pmi.tolerances.iter().enumerate() {
        let rests = || {
            let frames = t.frames().into_iter();
            let mut datums = frames.flat_map(|t| t.datums.iter().flat_map(|c| &c.0));
            datums.try_for_each(|d| lost.whole(&d.letters))
        };
        match own(Record::Tolerance(k)).and_then(|()| rests()) {
            Ok(()) => out.records.tolerances.push((k, t)),
            Err(cause) => out.left.push((Record::Tolerance(k), cause)),
        }
    }
    out
}
