// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! One part's PMI: its records together, and the step from one kind of item to another.

use super::datum::Datum;
use super::dimension::{Dimension, Measured};
use super::standard::Standard;
use super::target::{Target, TargetKind};
use super::tolerance::Tolerance;

/// The semantic PMI of one part.
#[derive(Clone, Debug, PartialEq)]
pub struct Pmi<I> {
    /// The dimensioning standard, written and read with the part's records.
    pub standard: Option<Standard>,
    /// Its datums.
    pub datums: Vec<Datum<I>>,
    /// Its dimensions.
    pub dimensions: Vec<Dimension<I>>,
    /// Its geometric tolerances.
    pub tolerances: Vec<Tolerance<I>>,
    /// Its datum targets.
    pub targets: Vec<Target<I>>,
}

impl<I> Default for Pmi<I> {
    fn default() -> Self {
        Self {
            standard: None,
            datums: Vec::new(),
            dimensions: Vec::new(),
            tolerances: Vec::new(),
            targets: Vec::new(),
        }
    }
}

/// One record of a [`Pmi`], by its index in its list.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Record {
    /// A datum.
    Datum(usize),
    /// A dimension.
    Dimension(usize),
    /// A tolerance.
    Tolerance(usize),
    /// A datum target.
    Target(usize),
}

impl<I> Pmi<I> {
    /// Whether it has no record (a standard alone is not written).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.datums.is_empty()
            && self.dimensions.is_empty()
            && self.tolerances.is_empty()
            && self.targets.is_empty()
    }

    /// Each record with each item replaced by what `f` makes of it (none, one or several);
    /// a record with an item `f` refuses is left out, listed with the first refusal. The
    /// standard is kept.
    pub fn map<J, X>(
        &self,
        mut f: impl FnMut(&I) -> Result<Vec<J>, X>,
    ) -> (Pmi<J>, Vec<(Record, X)>) {
        let mut out = Pmi {
            standard: self.standard,
            ..Pmi::default()
        };
        let mut left = Vec::new();
        let mut all = |items: &[I]| -> Result<Vec<J>, X> {
            let mut v = Vec::new();
            for i in items {
                v.extend(f(i)?);
            }
            Ok(v)
        };
        for (k, d) in self.datums.iter().enumerate() {
            match all(&d.items) {
                Ok(items) => out.datums.push(Datum {
                    letters: d.letters.clone(),
                    items,
                }),
                Err(x) => left.push((Record::Datum(k), x)),
            }
        }
        for (k, d) in self.dimensions.iter().enumerate() {
            let measured = match &d.measured {
                Measured::Size { size, items } => {
                    all(items).map(|items| Measured::Size { size: *size, items })
                }
                Measured::Pattern { size, features } => features
                    .iter()
                    .map(|f| all(f))
                    .collect::<Result<Vec<_>, _>>()
                    .map(|features| Measured::Pattern {
                        size: *size,
                        features,
                    }),
                Measured::Distance { location, from, to } => all(from).and_then(|from| {
                    Ok(Measured::Distance {
                        location: *location,
                        from,
                        to: all(to)?,
                    })
                }),
                Measured::Angle { from, to } => {
                    all(from).and_then(|from| Ok(Measured::Angle { from, to: all(to)? }))
                }
            };
            match measured {
                Ok(measured) => out.dimensions.push(Dimension {
                    measured,
                    value: d.value,
                    limits: d.limits.clone(),
                    qualifier: d.qualifier,
                    datum: d.datum.clone(),
                }),
                Err(x) => left.push((Record::Dimension(k), x)),
            }
        }
        for (k, t) in self.tolerances.iter().enumerate() {
            match t.map(&mut all) {
                Ok(t) => out.tolerances.push(t),
                Err(x) => left.push((Record::Tolerance(k), x)),
            }
        }
        for (k, t) in self.targets.iter().enumerate() {
            let kind = match &t.kind {
                TargetKind::Placed {
                    shape,
                    at,
                    on,
                    movable,
                } => all(on).map(|on| TargetKind::Placed {
                    shape: *shape,
                    at: *at,
                    on,
                    movable: *movable,
                }),
                TargetKind::Area(items) => all(items).map(TargetKind::Area),
                TargetKind::Curve(items) => all(items).map(TargetKind::Curve),
            };
            match kind {
                Ok(kind) => out.targets.push(Target {
                    datum: t.datum.clone(),
                    id: t.id.clone(),
                    kind,
                }),
                Err(x) => left.push((Record::Target(k), x)),
            }
        }
        (out, left)
    }
}
