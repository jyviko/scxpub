// Written for solidcorex. Apache-2.0.
//! Which records of a part's PMI write in any edition, decided for every one of them before the
//! first is written: a record left out leaves no entity behind, and every one that does not write
//! is named, not only the first. What hangs on one left out goes with it ([`super::records`]).

use std::collections::BTreeSet;

use scx_brep::{Brep, FaceId};
use scx_surface::Surface;

use super::super::Body;
use super::super::error::PmiCause;
use super::super::topology::{Named, writable};
use super::records::{Check, Held, One};
use crate::pmi::{
    Datum, Dimension, Item, Limits, Measured, On, Pmi, Qualifier, Target, TargetKind, TargetShape,
    Tolerance,
};

/// The records of `pmi`, on the part's `bodies`, that write, and why the others do not. With
/// `figures` a target must have an area or length its validation property can state.
pub(crate) fn check<'p>(bodies: &[Body<'_>], pmi: &'p Pmi<On>, figures: bool) -> Held<'p> {
    let mut out = Held::all(pmi);
    if pmi.is_empty() {
        return out;
    }
    let of_sizes = pmi.dimensions.iter().filter_map(|d| d.datum.as_deref());
    let mut seen = Seen {
        bodies: bodies.iter().map(|b| (b.body, writable(b.body))).collect(),
        figures,
        given: pmi
            .datums
            .iter()
            .map(|d| d.letters.as_str())
            .chain(of_sizes)
            .collect(),
        datums: BTreeSet::new(),
        targets: BTreeSet::new(),
    };
    out.sift(|_, one| match one {
        One::Datum(d) => seen.datum(d),
        One::Dimension(d) => seen.dimension(d),
        One::Target(t) => seen.target(t),
        One::Tolerance(t) => seen.tolerance(t),
    });
    out
}

/// What the records are checked against, and what those checked so far establish.
struct Seen<'a, 'p> {
    /// The part's bodies, with their edges and vertices that can have an entity.
    bodies: Vec<(&'a Brep, Named)>,
    /// Whether a target's area or length is stated.
    figures: bool,
    /// The letters of every datum given, one that does not write too.
    given: BTreeSet<&'p str>,
    /// The letters of the datums that write.
    datums: BTreeSet<&'p str>,
    /// The (datum letters, number) of each datum target that writes.
    targets: BTreeSet<(&'p str, &'p str)>,
}

impl<'p> Seen<'_, 'p> {
    /// That `on` has an entity in the file: every face has, and the edges and vertices its
    /// faces' loops run on.
    fn item(&self, on: On) -> Check {
        let not = || PmiCause::NotWritten { item: on };
        let (b, named) = self.bodies.get(on.body).ok_or_else(not)?;
        let written = match on.item {
            Item::Face(f) => b.face(f).is_some(),
            Item::Edge(e) => named.edges.contains(&e),
            Item::Vertex(v) => named.vertices.contains(&v),
            Item::Centre(_) => return Err(PmiCause::CentreNotAlone),
        };
        if written { Ok(()) } else { Err(not()) }
    }

    /// The items of a feature: at least one, each written.
    fn items(&self, items: &[On]) -> Check {
        if items.is_empty() {
            return Err(PmiCause::NoItems);
        }
        items.iter().try_for_each(|on| self.item(*on))
    }

    /// The items of a feature, or the lone centre of a cylinder face.
    fn feature(&self, items: &[On]) -> Check {
        match items {
            [
                On {
                    body,
                    item: Item::Centre(face),
                },
            ] => self.cylinder(*body, *face),
            _ => self.items(items),
        }
    }

    fn cylinder(&self, body: usize, face: FaceId) -> Check {
        let on = On {
            body,
            item: Item::Face(face),
        };
        let (b, _) = self
            .bodies
            .get(body)
            .ok_or(PmiCause::NotWritten { item: on })?;
        match b.face(face).map(scx_brep::Face::surface) {
            Some(Surface::Cylinder(_)) => Ok(()),
            _ => Err(PmiCause::NotACylinder { item: on }),
        }
    }

    /// `letters` for a datum of their own.
    fn letters(&self, letters: &str) -> Check {
        if letters.is_empty() || self.datums.contains(letters) {
            return Err(PmiCause::Letters {
                letters: letters.to_owned(),
            });
        }
        Ok(())
    }

    /// That some record gives the datum `letters`, for another to name it.
    fn known(&self, letters: &str) -> Check {
        if !self.given.contains(letters) {
            return Err(PmiCause::UnknownDatum {
                letters: letters.to_owned(),
            });
        }
        Ok(())
    }

    fn datum(&mut self, d: &'p Datum<On>) -> Check {
        self.letters(&d.letters)?;
        self.items(&d.items)?;
        self.datums.insert(&d.letters);
        Ok(())
    }

    fn dimension(&mut self, d: &'p Dimension<On>) -> Check {
        let angle = matches!(d.measured, Measured::Angle { .. });
        if angle {
            if !(d.value.is_finite() && d.value > 0.0 && d.value < core::f64::consts::TAU) {
                return Err(PmiCause::NotAnAngle { value: d.value });
            }
        } else if !(d.value.is_finite() && d.value > 0.0) {
            return Err(PmiCause::NotALength { value: d.value });
        }
        match (&d.limits, d.qualifier) {
            (Some(_), Some(Qualifier::Theoretical)) => {
                return Err(PmiCause::TheoreticalToleranced);
            }
            (Some(Limits::Deviations { upper, lower }), _)
                if !(upper.is_finite() && lower.is_finite() && upper > lower) =>
            {
                return Err(PmiCause::Deviations {
                    upper: *upper,
                    lower: *lower,
                });
            }
            (Some(Limits::Fit { .. }), _) if angle => return Err(PmiCause::FitOnAngle),
            (Some(Limits::Fit { deviation, grade }), _) if !fit_class(deviation, grade) => {
                return Err(PmiCause::NotAFit {
                    class: format!("{deviation}{grade}"),
                });
            }
            _ => {}
        }
        if d.datum.is_some() && !matches!(d.measured, Measured::Size { .. }) {
            return Err(PmiCause::DatumNotOnASize);
        }
        match &d.measured {
            Measured::Size { items, .. } => match &d.datum {
                None => self.feature(items),
                Some(letters) => {
                    self.items(items)?;
                    self.letters(letters)?;
                    self.datums.insert(letters);
                    Ok(())
                }
            },
            Measured::Pattern { features, .. } => {
                if features.len() < 2 {
                    return Err(PmiCause::PatternTooSmall);
                }
                features.iter().try_for_each(|items| self.feature(items))
            }
            Measured::Distance { from, to, .. } | Measured::Angle { from, to } => {
                self.feature(from)?;
                self.feature(to)
            }
        }
    }

    fn target(&mut self, t: &'p Target<On>) -> Check {
        let TargetKind::Placed {
            shape, on, movable, ..
        } = &t.kind
        else {
            return Err(PmiCause::TargetGeometry);
        };
        self.known(&t.datum)?;
        let number = (t.datum.as_str(), t.id.as_str());
        if t.id.is_empty() || self.targets.contains(&number) {
            return Err(PmiCause::TargetId {
                datum: t.datum.clone(),
                id: t.id.clone(),
            });
        }
        let sizes = match *shape {
            TargetShape::Point => [None, None],
            TargetShape::Line { length } => [Some(length), None],
            TargetShape::Circle { diameter } | TargetShape::CircularCurve { diameter } => {
                [Some(diameter), None]
            }
            TargetShape::Rectangle { length, width } => [Some(length), Some(width)],
        };
        if let Some(value) = sizes
            .into_iter()
            .flatten()
            .find(|v| !(v.is_finite() && *v > 0.0))
        {
            return Err(PmiCause::NotALength { value });
        }
        if let Some(d) = movable
            && !(d.iter().all(|v| v.is_finite()) && d.iter().any(|v| *v != 0.0))
        {
            return Err(PmiCause::TargetMovable);
        }
        if !on.is_empty() {
            self.feature(on)?;
        }
        let mut stated = [shape.area(), shape.length()].into_iter().flatten();
        if self.figures && !stated.all(f64::is_finite) {
            return Err(PmiCause::TargetExtent);
        }
        self.targets.insert(number);
        Ok(())
    }

    /// A tolerance and the frames below it, each before those below it as they are written: a
    /// composite tolerance writes whole or not at all.
    fn tolerance(&self, t: &Tolerance<On>) -> Check {
        self.frame(t)?;
        let mut stack = vec![t];
        while let Some(above) = stack.pop() {
            for lower in &above.lower {
                self.frame(lower)?;
                stack.push(lower);
            }
        }
        Ok(())
    }

    fn frame(&self, t: &Tolerance<On>) -> Check {
        if t.datums.len() > 3 {
            return Err(PmiCause::TooManyDatums);
        }
        if t.kind.needs_datums() && t.datums.is_empty() {
            return Err(PmiCause::NeedsDatum);
        }
        if t.kind.takes_no_datums() && !t.datums.is_empty() {
            return Err(PmiCause::TakesNoDatum);
        }
        if !(t.value_mm.is_finite() && t.value_mm >= 0.0) {
            return Err(PmiCause::NotALength { value: t.value_mm });
        }
        self.feature(&t.items)?;
        for c in &t.datums {
            let mut letters = BTreeSet::new();
            if c.0.is_empty() || !c.0.iter().all(|d| letters.insert(&d.letters)) {
                return Err(PmiCause::Compartment);
            }
        }
        let mut datums = t.datums.iter().flat_map(|c| &c.0);
        datums.try_for_each(|d| self.known(&d.letters))
    }
}

/// Whether `deviation` and `grade` are an ISO 286-1 class: one or two letters of one case,
/// grade `01`, `0` or `1` to `18`.
fn fit_class(deviation: &str, grade: &str) -> bool {
    let letters = (1..=2).contains(&deviation.len())
        && deviation.chars().all(|c| c.is_ascii_alphabetic())
        && (deviation.chars().all(|c| c.is_ascii_uppercase())
            || deviation.chars().all(|c| c.is_ascii_lowercase()));
    let grade_ok = grade == "01"
        || grade
            .parse::<u8>()
            .is_ok_and(|g| g <= 18 && grade == g.to_string());
    letters && grade_ok
}
