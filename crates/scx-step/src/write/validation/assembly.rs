// Written for solidcorex. Apache-2.0.
//! What a file states of its assemblies and of the parts placed in them, written for
//! [`crate::validation::compare`] (its `assembly` module has the practice's definitions): an
//! assembly's number of children and its notional solids centroid, and of each placed part the
//! centroids of the solids and of the sheets it places, in the assembly's frame.
//!
//! The centroids follow from the parts' own ([`Validation`]). One that depends on a part whose
//! own are not written ([`Written::omitted`](crate::write::Written::omitted) has the cause) is
//! left out with them; the assembly's structure is stated all the same.

use std::collections::BTreeMap;

use scx_mass::RelAccuracy;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Instance, Param};
use scx_p21::{P21Error, Writer};

use super::{GEOMETRIC, Property, SHEET_CENTROID, Validation, point, property, s};
use crate::validation::{ASSEMBLY, NOTIONAL_NAME};
use crate::write::Part;

/// A child as it was written.
pub(crate) struct Placed {
    /// The assembly it is in (its index in the list written).
    pub parent: usize,
    /// The part it places (its index).
    pub child: usize,
    /// Its place in the assembly's list of children.
    pub index: usize,
    /// Where.
    pub placement: Frame,
    /// The occurrence's name.
    pub name: String,
    /// The occurrence's `PRODUCT_DEFINITION_SHAPE` (entity id).
    pub shape: u64,
}

/// The entities the parts were written as, by their index.
pub(crate) struct Ids<'a> {
    /// Their `PRODUCT_DEFINITION`s.
    pub definitions: &'a [u64],
    /// Their `PRODUCT_DEFINITION_SHAPE`s.
    pub shapes: &'a [u64],
    /// The context of the file's units.
    pub ctx: u64,
}

/// How far placing a point may take it by rounding, for each millimetre it and the place stand
/// from their origins: fewer than sixteen roundings of a coordinate.
const ROUNDING: f64 = 16.0 * f64::EPSILON;

/// The centroid of some bodies, and what is known of it.
#[derive(Clone, Copy)]
struct Centre {
    /// Their volume, or their area; zero for no bodies.
    weight: f64,
    /// How far that may be off, relatively.
    weight_error: f64,
    /// The centroid.
    at: Vec3,
    /// How far it may be off, mm.
    error: f64,
    /// A length no larger than their extent, mm: what the error is held against, as a part's
    /// ([`Validation::size`]).
    size: f64,
}

/// The solids' centre and the sheets', each `None` where it is not known.
type Centres = [Option<Centre>; 2];

impl Centre {
    const NONE: Self = Self {
        weight: 0.0,
        weight_error: 0.0,
        at: Vec3::ZERO,
        error: 0.0,
        size: 0.0,
    };

    /// That of a part's own bodies: `weight` and `at`, each with its error.
    fn of(weight: [f64; 2], at: [f64; 3], error: f64, size: f64) -> Self {
        let [x, y, z] = at;
        Self {
            weight: weight[0],
            weight_error: weight[1] / weight[0].abs(),
            at: Vec3::new(x, y, z),
            error,
            size,
        }
    }

    /// The same bodies placed.
    fn placed(self, placement: &Frame) -> Self {
        let origin = placement.origin() - Point3::ORIGIN;
        Self {
            at: origin + placement.dir_to_world(self.at),
            error: self.error + ROUNDING * (origin.length() + self.at.length()),
            ..self
        }
    }

    /// All of `bodies` together. No weight is negative, so the centroid is no further off than
    /// the worst of theirs, but for what the weights' errors and the sums' rounding take it.
    fn together(bodies: &[Self]) -> Self {
        let bodies = || bodies.iter().filter(|b| b.weight > 0.0);
        let (mut weight, mut first, mut n) = (0.0, Vec3::ZERO, 2.0);
        for b in bodies() {
            weight += b.weight;
            first += b.at * b.weight;
            n += 1.0;
        }
        if weight <= 0.0 {
            return Self::NONE;
        }
        let most = |of: &dyn Fn(&Self) -> f64| bodies().map(of).fold(0.0, f64::max);
        let at = first * (1.0 / weight);
        let spread = most(&|b| (b.at - at).length());
        let weight_error = most(&|b| b.weight_error);
        let rounding = 2.0 * n * f64::EPSILON * most(&|b| b.at.length());
        Self {
            weight,
            weight_error: weight_error + n * f64::EPSILON,
            at,
            error: most(&|b| b.error) + 2.0 * weight_error * spread + rounding,
            size: most(&|b| b.size).max(spread),
        }
    }

    /// Whether the centroid is known to `accuracy` of the bodies' size.
    fn within(&self, accuracy: RelAccuracy) -> bool {
        // An error that is no number is not.
        self.error <= accuracy.get() * self.size
    }
}

/// The centres of the parts written, everything below them included.
struct Below<'a> {
    parts: &'a [Part<'a>],
    own: BTreeMap<usize, &'a Validation>,
    done: BTreeMap<usize, Centres>,
}

impl Below<'_> {
    /// Those of part `part`, in its frame. No part holds itself, the writer has walked them. But
    /// where assemblies share parts, one may be nested deeper than the writer went to come to it:
    /// the way down is kept here and not on the call stack.
    fn of(&mut self, part: usize) -> Centres {
        let mut way = vec![(part, false)];
        while let Some((part, below_done)) = way.pop() {
            if self.done.contains_key(&part) {
                continue;
            }
            let children = self.parts.get(part).map_or(&[][..], |p| &p.children);
            if below_done || children.is_empty() {
                let sum = self.sum(part);
                self.done.insert(part, sum);
            } else {
                way.push((part, true));
                way.extend(children.iter().map(|c| (c.part, false)));
            }
        }
        self.done.get(&part).copied().unwrap_or([None; 2])
    }

    /// Those of part `part`, when what it places has its own.
    fn sum(&self, part: usize) -> Centres {
        let Some(p) = self.parts.get(part) else {
            return [None; 2];
        };
        let own: Centres = match self.own.get(&part) {
            Some(v) => [
                match (v.volume, v.centroid) {
                    (Some(volume), Some(c)) => {
                        let volume = [volume, v.volume_error];
                        Some(Centre::of(volume, c, v.centroid_error, v.size))
                    }
                    _ => Some(Centre::NONE),
                },
                match (v.sheet_area, v.sheet_centroid) {
                    (Some(area), Some(c)) => {
                        let area = [area, v.sheet_area_error];
                        Some(Centre::of(area, c, v.sheet_centroid_error, v.size))
                    }
                    (Some(_), None) => None,
                    (None, _) => Some(Centre::NONE),
                },
            ],
            None if p.bodies.is_empty() => [Some(Centre::NONE); 2],
            None => [None; 2],
        };
        let mut kinds = [0, 1].into_iter();
        own.map(|own| {
            let kind = kinds.next()?;
            let mut all = vec![own?];
            for c in &p.children {
                let below = self.done.get(&c.part)?.get(kind).copied()??;
                all.push(below.placed(&c.placement));
            }
            Some(Centre::together(&all))
        })
    }
}

/// Writes what the assemblies of `placed` (in the order written) state: `parts` and `own` are
/// the parts and the validation properties written of them. The children one of whose centroids is
/// left out, because what is known of it is not within `accuracy`, are given back, each by its
/// assembly and its place in that one's list ([`Omitted::Placed`](crate::write::Omitted::Placed)).
pub(crate) fn write(
    w: &mut Writer,
    placed: &[Placed],
    parts: &[Part<'_>],
    own: &[Validation],
    ids: &Ids<'_>,
    accuracy: RelAccuracy,
) -> Result<Vec<(usize, usize)>, P21Error> {
    let mut left_out = Vec::new();
    let mut below = Below {
        parts,
        own: own.iter().map(|v| (v.part, v)).collect(),
        done: BTreeMap::new(),
    };
    for children in placed.chunk_by(|a, b| a.parent == b.parent) {
        let Some(parent) = children.first().map(|c| c.parent) else {
            continue;
        };
        let (Some(&definition), Some(&shape)) =
            (ids.definitions.get(parent), ids.shapes.get(parent))
        else {
            continue;
        };
        structure(w, children, definition, shape, ids.ctx)?;
        for c in children {
            let [solids, sheets] = below.of(c.child).map(|centre| {
                centre
                    .map(|centre| centre.placed(&c.placement))
                    .filter(|centre| centre.weight > 0.0)
            });
            let known = [solids, sheets].into_iter().flatten();
            if !known.into_iter().all(|centre| centre.within(accuracy)) {
                left_out.push((c.parent, c.index));
            }
            for (centroid, item, name) in [
                (solids, "centre point", "centroid"),
                (sheets, "surface centre point", SHEET_CENTROID),
            ] {
                let Some(centroid) = centroid.filter(|c| c.within(accuracy)) else {
                    continue;
                };
                let Vec3 { x, y, z } = centroid.at;
                let item = point(w, item, [x, y, z])?;
                let p = Property {
                    family: GEOMETRIC,
                    of: c.shape,
                    description: &format!("centroid of instance {}", c.name),
                    name,
                    item,
                    ctx: ids.ctx,
                };
                property(w, &p)?;
            }
        }
    }
    Ok(left_out)
}

/// Writes the number of `children` of the assembly `definition`, and the centroid of their
/// notional solids on its `shape`.
fn structure(
    w: &mut Writer,
    children: &[Placed],
    definition: u64,
    shape: u64,
    ctx: u64,
) -> Result<(), P21Error> {
    // An integer item's value is a real number in the file: the schema's type of it is NUMBER
    // (the practice's section 4.10.1).
    let (mut n, mut sum) = (0.0, Vec3::ZERO);
    for c in children {
        n += 1.0;
        sum += c.placement.to_world(Point3::new(10.0, 10.0, 10.0)) - Point3::ORIGIN;
    }
    let count = "number of children";
    let item = w.add_distinct(Instance::simple(
        "INTEGER_REPRESENTATION_ITEM",
        vec![s(count), Param::Real(n)],
    ))?;
    let p = Property {
        family: ASSEMBLY,
        of: definition,
        description: count,
        name: count,
        item,
        ctx,
    };
    property(w, &p)?;
    let mean = sum * (1.0 / n);
    let item = point(w, "centre point", [mean.x, mean.y, mean.z])?;
    let p = Property {
        family: ASSEMBLY,
        of: shape,
        description: NOTIONAL_NAME,
        name: NOTIONAL_NAME,
        item,
        ctx,
    };
    property(w, &p)
}
