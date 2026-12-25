// Written for solidcorex. Apache-2.0.
//! Geometric validation properties (CAx-IF recommended practice): the volume, surface area and
//! centroid of a part, written beside its shape so a reader can check what it built, and read
//! back by [`crate::validation::read`]. What an assembly states of its structure and of the
//! parts it places is in [`assembly`].
//!
//! A property is a `PROPERTY_DEFINITION` named `geometric validation property` on the part's
//! `PRODUCT_DEFINITION_SHAPE`, with a `PROPERTY_DEFINITION_REPRESENTATION` to a
//! `REPRESENTATION` of one `MEASURE_REPRESENTATION_ITEM` (`volume measure`, `surface area
//! measure`) or one `CARTESIAN_POINT` (`centre point`) for its solids, and of `independent surface
//! area measure` and `surface centre point` for its sheets. The measures are in cubic and square
//! millimetres, each a `DERIVED_UNIT` of the context's millimetre (a `VOLUME_UNIT` or
//! `AREA_UNIT`), as the recommended practice spells them; the centroid is in the context's
//! millimetres, like every coordinate. [`crate::validation::read`] reads them back.
//!
//! The values come from [`scx_mass::mass`] at the accuracy the caller asks for, and are written
//! only where the integrator's own estimate is within it and is a bound: a reader of the file gets
//! the figure alone, and no word that its error is a guess. Otherwise the part is listed in
//! [`Written::omitted`](super::Written::omitted) with the cause. The areas are those of the faces
//! as the file has them: one between two solids, or between two closed surfaces, is written for
//! each and counts for each.

use std::collections::BTreeMap;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Face, FaceId, FaceSide};
use scx_mass::{MassError, MassSpec, RelAccuracy, face_area_moment, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Instance, Param, Record};
use scx_p21::{P21Error, Writer};

use super::topology::in_surface_model;

pub(crate) mod assembly;

/// The name every geometric validation property carries.
const GEOMETRIC: &str = "geometric validation property";

/// The validation properties a part's bodies have, in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Validation {
    /// The part (its index in the list written).
    pub part: usize,
    /// The volume of its solids, mm^3; `None` when it has none.
    pub volume: Option<f64>,
    /// The area of its faces, sheets included, mm^2: a face the file has twice, between two
    /// solids or between two closed surfaces, counts twice.
    pub area: f64,
    /// The centroid of its solids' volume; `None` when it has none.
    pub centroid: Option<[f64; 3]>,
    /// The area of its solids alone, mm^2; `None` when it has none.
    pub solid_area: Option<f64>,
    /// The area of its sheets alone, the faces the file has in surface models, mm^2: those with no
    /// material on either side, and a sheet inside a solid. `None` when it has none.
    pub sheet_area: Option<f64>,
    /// The centroid of its sheets' area; `None` when it has none.
    pub sheet_centroid: Option<[f64; 3]>,
    /// The integrator's error estimate of the volume.
    pub volume_error: f64,
    /// The integrator's error estimate of the area.
    pub area_error: f64,
    /// That of the solids' area.
    pub solid_area_error: f64,
    /// That of the sheets' area.
    pub sheet_area_error: f64,
    /// How far the centroid may be off, mm: the integrator's estimate and the rounding of the sums.
    /// Zero when there is none.
    pub centroid_error: f64,
    /// That of the sheets' centroid.
    pub sheet_centroid_error: f64,
    /// The diagonal of the box about the bodies, mm: what a centroid's error is held against, as
    /// where a point lies says nothing of its accuracy.
    pub size: f64,
    /// As [`scx_mass::Mass::owed`]: [`Owed::ScxRetry`] where a face was integrated by scx's own
    /// retry (PF1222). The writer has no result body to note it on, so it is reported here.
    pub owed: Option<Owed>,
    /// As [`scx_mass::Mass::area_owed`]: [`Owed::StripArea`] where the error of an area, the solids'
    /// or the sheets', is no bound.
    pub area_owed: Option<Owed>,
    /// As [`scx_mass::Mass::gaps_proved`]: whether the errors rest on proved gaps alone.
    pub gaps_proved: bool,
}

/// Whether [`mass`] has `f` in a body's area: not where it has material on both sides, between two
/// solids or as a sheet inside one.
fn in_mass(f: Face<'_>) -> bool {
    FaceSide::BOTH
        .iter()
        .any(|&side| !f.shell(side).region().is_solid())
}

/// A sum of estimates, and how far it may be off: by the error of each and by its own rounding.
#[derive(Clone, Copy, Default)]
struct Total {
    value: f64,
    error: f64,
}

impl Total {
    /// Adds `times` times the estimate `x`.
    fn add(&mut self, times: f64, x: f64, error: f64) {
        let x = times * x;
        self.value += x;
        // Each of the two is half of this off at most; the rest is for the error's own rounding.
        self.error += times * error + f64::EPSILON * (x.abs() + self.value.abs());
    }
}

/// The volume or the area of some bodies or faces, and its first moment about a reference.
#[derive(Clone, Copy, Default)]
struct Moment {
    amount: Total,
    first: [Total; 3],
    /// Whether there is any body or face.
    any: bool,
}

impl Moment {
    /// Adds `times` times an amount and its moment, each with its error estimate.
    fn add(&mut self, times: f64, amount: [f64; 2], first: [Vec3; 2]) {
        self.amount.add(times, amount[0], amount[1]);
        let [x, error] = first.map(|v| [v.x, v.y, v.z]);
        for (sum, (x, error)) in self.first.iter_mut().zip(x.into_iter().zip(error)) {
            sum.add(times, x, error);
        }
        self.any = true;
    }

    /// The amount; `None` for no face.
    fn value(&self) -> Option<f64> {
        self.any.then_some(self.amount.value)
    }

    /// The centroid, `about` being the reference, and how far it may be off; `None` for no amount.
    fn centroid(&self, about: Point3) -> Option<([f64; 3], f64)> {
        let Total { value, error } = self.amount;
        if value.is_nan() || value <= 0.0 {
            return None;
        }
        let axis = |sum: Total, about: f64| {
            let from = sum.value / value;
            let at = about + from;
            let off = (sum.error + from.abs() * error) / (value - error);
            (at, off + f64::EPSILON * (from.abs() + at.abs()))
        };
        let [x, y, z] = self.first;
        let [x, y, z] = [axis(x, about.x), axis(y, about.y), axis(z, about.z)];
        let off = if error < value {
            Vec3::new(x.1, y.1, z.1).length()
        } else {
            f64::INFINITY
        };
        Some(([x.0, y.0, z.0], off))
    }
}

/// The sums of a part's bodies, each with its faces as they were written (one written twice is
/// there twice).
pub(crate) fn totals<'b>(
    part: usize,
    bodies: impl IntoIterator<Item = (&'b Brep, &'b [(FaceId, u64)])> + Clone,
    accuracy: RelAccuracy,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Validation, MassError> {
    // The moments are about the bodies' middle: about the origin that of a part far from it would
    // be known no better than its area times the distance.
    let boxes = bodies.clone().into_iter();
    let about_all = (boxes.filter_map(|(b, _)| b.bounding_box())).reduce(Extent3d::union);
    let about = about_all.map_or(Point3::ORIGIN, |b| b.mid());
    let size = about_all.map_or(0.0, |b| (b.max() - b.min()).length());
    let spec = MassSpec::new(accuracy).with_about(about);
    let (mut owed, mut area_owed, mut gaps_proved) = (None, None, true);
    let mut volume = Moment::default();
    // Added up apart: the smaller of the two is lost in the digits of their sum.
    let (mut solids, mut sheets) = (Moment::default(), Moment::default());
    for (b, written) in bodies.into_iter().filter(|(b, _)| b.faces().len() > 0) {
        let m = mass(b, &spec, scratch, budget, stop)?;
        volume.add(1.0, [m.volume, m.error.volume], [m.first, m.error.first]);
        owed = owed.or(m.owed);
        area_owed = area_owed.or(m.area_owed);
        gaps_proved &= m.gaps_proved;
        let mut skin = |f: Face<'_>, times: f64, area: [f64; 2], first: [Vec3; 2]| {
            let skin = if in_surface_model(f) {
                &mut sheets
            } else {
                &mut solids
            };
            skin.add(times, area, first);
        };
        // The body's own area is that of some of its faces, once each: taken as it is where they
        // are all of one kind.
        let own = b.faces().find(|&f| in_mass(f)).filter(|&one| {
            let kind = in_surface_model(one);
            let mut own = b.faces().filter(|&f| in_mass(f));
            own.all(|f| in_surface_model(f) == kind)
        });
        if let Some(one) = own {
            let first = [m.area_first, m.error.area_first];
            skin(one, 1.0, [m.area, m.error.area], first);
        }
        let mut times: BTreeMap<FaceId, u32> = BTreeMap::new();
        for (id, _) in written {
            *times.entry(*id).or_default() += 1;
        }
        for (id, times) in times {
            let Some(face) = b.face(id) else { continue };
            let counted = u32::from(own.is_some() && in_mass(face));
            let more = f64::from(times.saturating_sub(counted));
            if more > 0.0 {
                let m = face_area_moment(face, about, accuracy, scratch, budget, stop)?;
                let area = m.area;
                skin(
                    face,
                    more,
                    [area.value, area.error],
                    [m.first, m.first_error],
                );
                owed = owed.or(area.owed);
                // Not known from the body where it leaves the face out.
                area_owed = area_owed.or(area.area_owed);
                gaps_proved &= area.gaps_proved;
            }
        }
    }
    let (centroid, sheet_centroid) = (volume.centroid(about), sheets.centroid(about));
    Ok(Validation {
        part,
        volume: centroid.map(|_| volume.amount.value),
        area: solids.amount.value + sheets.amount.value,
        centroid: centroid.map(|c| c.0),
        solid_area: solids.value(),
        sheet_area: sheets.value(),
        sheet_centroid: sheet_centroid.map(|c| c.0),
        volume_error: volume.amount.error,
        area_error: solids.amount.error + sheets.amount.error,
        solid_area_error: solids.amount.error,
        sheet_area_error: sheets.amount.error,
        centroid_error: centroid.map_or(0.0, |c| c.1),
        sheet_centroid_error: sheet_centroid.map_or(0.0, |c| c.1),
        size,
        owed,
        area_owed,
        gaps_proved,
    })
}

/// Whether the estimate of each value is within `accuracy` of it, and stands for one: what "proved"
/// means for a number the integrator estimates. Not where the error of an area is no bound, or where
/// a gap one rests on is not proved (row PF7143), of the solids or of the sheets. A centroid is held
/// against the size of the bodies, as the practice's own limit for it is (section 4.13.3).
pub(crate) fn within(v: &Validation, accuracy: RelAccuracy) -> bool {
    let values = [
        (v.volume, v.volume_error),
        (v.solid_area, v.solid_area_error),
        (v.sheet_area, v.sheet_area_error),
    ];
    let centroids = [
        (v.centroid, v.centroid_error),
        (v.sheet_centroid, v.sheet_centroid_error),
    ];
    let near = |x: f64, error: f64| error <= accuracy.get() * x.abs();
    v.area_owed.is_none()
        && v.gaps_proved
        && (values.into_iter()).all(|(value, error)| value.is_none_or(|x| near(x, error)))
        && (centroids.into_iter()).all(|(c, error)| c.is_none() || near(v.size, error))
}

fn s(text: &str) -> Param {
    Param::Str(text.to_owned())
}

fn r(id: u64) -> Param {
    Param::Ref(id)
}

/// The millimetre to the power `exponent`, as the `kind` (`VOLUME_UNIT`, `AREA_UNIT`) it is,
/// shared.
pub(crate) fn derived(w: &mut Writer, kind: &str, exponent: f64) -> Result<u64, P21Error> {
    let mm = super::millimetre(w)?;
    let element = w.add(Instance::simple(
        "DERIVED_UNIT_ELEMENT",
        vec![r(mm), Param::Real(exponent)],
    ))?;
    let mut records = vec![
        Record::new("DERIVED_UNIT", vec![Param::List(vec![r(element)])]),
        Record::new(kind, vec![]),
    ];
    records.sort_by(|a, b| a.name.cmp(&b.name));
    w.add(Instance::complex(records))
}

/// A property to write.
struct Property<'a> {
    /// The name of the property's family ([`GEOMETRIC`]).
    family: &'a str,
    /// What it is of: a shape, or an assembly's definition (entity id).
    of: u64,
    /// The property's description.
    description: &'a str,
    /// Its representation's name.
    name: &'a str,
    /// The item that states it (entity id).
    item: u64,
    /// The context of its units (entity id).
    ctx: u64,
}

/// Writes `p` and its representation.
fn property(w: &mut Writer, p: &Property<'_>) -> Result<(), P21Error> {
    let rep = w.add_distinct(Instance::simple(
        "REPRESENTATION",
        vec![s(p.name), Param::List(vec![r(p.item)]), r(p.ctx)],
    ))?;
    let pd = w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION",
        vec![s(p.family), s(p.description), r(p.of)],
    ))?;
    w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION_REPRESENTATION",
        vec![r(pd), r(rep)],
    ))
    .map(|_| ())
}

/// The point named `name` at `c`.
fn point(w: &mut Writer, name: &str, c: [f64; 3]) -> Result<u64, P21Error> {
    w.add_distinct(Instance::simple(
        "CARTESIAN_POINT",
        vec![
            s(name),
            Param::List(c.iter().map(|x| Param::Real(*x)).collect()),
        ],
    ))
}

/// Writes `v` on the part's `PRODUCT_DEFINITION_SHAPE` `pds`, in the context `ctx`.
pub(crate) fn write(
    w: &mut Writer,
    v: &Validation,
    name: &str,
    pds: u64,
    ctx: u64,
) -> Result<(), P21Error> {
    let state = |w: &mut Writer, what: &str, rep_name: &str, item: u64| {
        let p = Property {
            family: GEOMETRIC,
            of: pds,
            description: &format!("{what} of {name}"),
            name: rep_name,
            item,
            ctx,
        };
        property(w, &p)
    };
    let area = |w: &mut Writer, name: &str, area: f64| {
        let unit = derived(w, "AREA_UNIT", 2.0)?;
        w.add_distinct(Instance::simple(
            "MEASURE_REPRESENTATION_ITEM",
            vec![
                s(name),
                Param::typed("AREA_MEASURE", Param::Real(area)),
                r(unit),
            ],
        ))
    };
    if let Some(volume) = v.volume {
        let unit = derived(w, "VOLUME_UNIT", 3.0)?;
        let item = w.add_distinct(Instance::simple(
            "MEASURE_REPRESENTATION_ITEM",
            vec![
                s("volume measure"),
                Param::typed("VOLUME_MEASURE", Param::Real(volume)),
                r(unit),
            ],
        ))?;
        state(w, "volume", "volume", item)?;
    }
    // A part of no face at all has an area too: none.
    let none = v.sheet_area.is_none().then_some(0.0);
    if let Some(solids) = v.solid_area.or(none) {
        let item = area(w, "surface area measure", solids)?;
        state(w, "area", "surface area", item)?;
    }
    if let Some(c) = v.centroid {
        let item = point(w, "centre point", c)?;
        state(w, "centroid", "centroid", item)?;
    }
    if let Some(sheets) = v.sheet_area {
        let item = area(w, "independent surface area measure", sheets)?;
        state(w, "sheet area", "independent surface area", item)?;
    }
    if let Some(c) = v.sheet_centroid {
        let item = point(w, "surface centre point", c)?;
        state(w, "sheet centroid", SHEET_CENTROID, item)?;
    }
    Ok(())
}

/// The name of the representation of a sheet's centroid.
const SHEET_CENTROID: &str = "independent surface centroid";

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// What rounding alone takes is in the errors, those of the integrals being zero: 1 of the sum
    /// of 1e16, 1 and -1e16, and a third of a centroid at 1e16 and a third.
    #[test]
    fn what_rounding_takes_is_in_the_errors() {
        let mut sum = Total::default();
        for x in [1e16, 1.0, -1e16] {
            sum.add(1.0, x, 0.0);
        }
        let off = (sum.value - 1.0).abs();
        assert!(off > 0.5 && off <= sum.error, "{off} {}", sum.error);

        let mut third = Moment::default();
        third.add(1.0, [3.0, 0.0], [Vec3::new(1.0, 0.0, 0.0), Vec3::ZERO]);
        let (at, error) = third.centroid(Point3::new(1e16, 0.0, 0.0)).unwrap();
        let off = (at[0] - 1e16 - 1.0 / 3.0).abs();
        assert!(off > 0.1 && off <= error, "{off} {error}");
    }
}
