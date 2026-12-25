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

/// A weight (a volume or an area) and its moment about the frame's origin.
#[derive(Clone, Copy)]
struct Moment {
    weight: f64,
    first: Vec3,
}

/// The solids' moment and the sheets', each `None` where it is not known.
type Moments = [Option<Moment>; 2];

impl Moment {
    const NONE: Self = Self {
        weight: 0.0,
        first: Vec3::ZERO,
    };

    /// That of a body of this weight and centroid.
    fn of(weight: f64, [x, y, z]: [f64; 3]) -> Self {
        Self {
            weight,
            first: Vec3::new(x, y, z) * weight,
        }
    }

    /// These and `more`, which stands at `placement`.
    fn and(self, more: Self, placement: &Frame) -> Self {
        let origin = placement.origin() - Point3::ORIGIN;
        Self {
            weight: self.weight + more.weight,
            first: self.first + placement.dir_to_world(more.first) + origin * more.weight,
        }
    }

    /// The centroid; `None` for no weight.
    fn centroid(self) -> Option<[f64; 3]> {
        (self.weight > 0.0).then(|| {
            let c = self.first * (1.0 / self.weight);
            [c.x, c.y, c.z]
        })
    }
}

/// The moments of the parts written, everything below them included.
struct Below<'a> {
    parts: &'a [Part<'a>],
    own: BTreeMap<usize, &'a Validation>,
    done: BTreeMap<usize, Moments>,
}

impl Below<'_> {
    /// Those of part `part`, in its frame. No part holds itself, the writer has walked them. But
    /// where assemblies share parts, one may be nested deeper than the writer went to come to it:
    /// the way down is kept here and not on the call stack.
    fn of(&mut self, part: usize) -> Moments {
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
    fn sum(&self, part: usize) -> Moments {
        let Some(p) = self.parts.get(part) else {
            return [None; 2];
        };
        let mut sum: Moments = match self.own.get(&part) {
            Some(v) => [
                match (v.volume, v.centroid) {
                    (Some(volume), Some(c)) => Some(Moment::of(volume, c)),
                    _ => Some(Moment::NONE),
                },
                match (v.sheet_area, v.sheet_centroid) {
                    (Some(area), Some(c)) => Some(Moment::of(area, c)),
                    (Some(_), None) => None,
                    (None, _) => Some(Moment::NONE),
                },
            ],
            None if p.bodies.is_empty() => [Some(Moment::NONE); 2],
            None => [None; 2],
        };
        for c in &p.children {
            let more = self.done.get(&c.part).copied().unwrap_or([None; 2]);
            for (sum, more) in sum.iter_mut().zip(more) {
                *sum = sum.zip(more).map(|(a, b)| a.and(b, &c.placement));
            }
        }
        sum
    }
}

/// Writes what the assemblies of `placed` (in the order written) state: `parts` and `own` are
/// the parts and the validation properties written of them.
pub(crate) fn write(
    w: &mut Writer,
    placed: &[Placed],
    parts: &[Part<'_>],
    own: &[Validation],
    ids: &Ids<'_>,
) -> Result<(), P21Error> {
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
            let [solids, sheets] = below.of(c.child).map(|m| {
                m.map(|m| Moment::NONE.and(m, &c.placement))
                    .and_then(Moment::centroid)
            });
            for (centroid, item, name) in [
                (solids, "centre point", "centroid"),
                (sheets, "surface centre point", SHEET_CENTROID),
            ] {
                let Some(centroid) = centroid else { continue };
                let item = point(w, item, centroid)?;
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
    Ok(())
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
