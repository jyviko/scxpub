// Written for solidcorex. Apache-2.0.
//! The triangles of tessellated faces, surface sets, shells and solids, read within one budget
//! for the whole file.
//!
//! A face's triangles index couples of a point and a normal (`1..=pnmax`); `pnindex` gives
//! each couple's point, and with an empty one couple `i` is point `i`. Triangles are written
//! one by one (`TRIANGULATED_FACE`, `TRIANGULATED_SURFACE_SET`) or as strips and fans
//! (`COMPLEX_TRIANGULATED_FACE`). Of a strip `p1, p2, p3, ...` triangle `j` is `pj, pj+1, pj+2`
//! for an odd `j` and `pj, pj+2, pj+1` for an even one, of a fan `p1, pj+1, pj+2`, so all of
//! one strip or fan face one way.
//!
//! An item is read in two steps. The first checks every list and index of each of its faces
//! and counts its triangles, and takes no memory for them; a face many items list is checked
//! once. The second runs only where the count is within what the file's budget still has.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;

use scx_num::hash::FixedState;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::{Exchange, Instance, Param};

use super::item::{MeshKind, name_of};
use super::soup::{GivenNormals, TessellatedFace, TessellatedMesh};
use super::{
    Counted, MAX_COORDINATE, MAX_TRIANGLES, MAX_VERTICES, Malformed, TessellatedError, count,
    index, unsupported,
};
use crate::presentation::Style;

type Result<T> = core::result::Result<T, TessellatedError>;

/// Reads the tessellated items of one file, within one budget of points and triangles.
pub(super) struct Reader<'a> {
    ex: &'a Exchange,
    /// The points the budget still has: each `COORDINATES_LIST` is read, and charged, once in
    /// each unit it is used in.
    points: usize,
    /// The triangles the budget still has: each item is charged its own.
    triangles: usize,
    /// The lists read, by entity and the bits of the millimetres per file unit.
    lists: BTreeMap<(u64, u64), Vec<Point3>>,
    /// The greatest coordinate of each list looked through, by size and in file units; `None`
    /// where one of its points is not three numbers. A list is looked through once, however many
    /// units it is used in, so that one which does not read costs no more than its length.
    greatest: BTreeMap<u64, Option<f64>>,
    /// The faces checked.
    faces: BTreeMap<u64, Result<Checked>>,
    /// The look of each styled entity.
    styles: BTreeMap<u64, Arc<Style>>,
}

/// A face (or surface set) whose lists and indices are checked.
#[derive(Clone)]
struct Checked {
    name: Arc<str>,
    /// Its `COORDINATES_LIST`.
    list: u64,
    triangles: usize,
}

/// A face (or surface set) as the file writes it: its counts agree, its lists are not read.
struct Written<'a> {
    /// The `COORDINATES_LIST` and how many points it has.
    list: u64,
    listed: usize,
    /// How many couples of a point and a normal the triangles index (`pnmax`).
    couples: usize,
    normals: &'a [Param],
    link: Option<u64>,
    /// `pnindex`.
    points: &'a [Param],
    facets: Facets<'a>,
}

/// How a face's triangles are written.
enum Facets<'a> {
    Triangles(&'a [Param]),
    Strips {
        strips: &'a [Param],
        fans: &'a [Param],
    },
}

impl Facets<'_> {
    /// Calls `f` with the couples (0-based, below `couples`) of each triangle, in order.
    fn each(
        &self,
        couples: usize,
        mut f: impl FnMut([usize; 3]),
    ) -> core::result::Result<(), Malformed> {
        let at = |q: &Param| index(q, couples).ok_or(Malformed::Index);
        let run = |q| {
            Param::as_list(q)
                .filter(|run| run.len() >= 3)
                .ok_or(Malformed::Strip)
        };
        match self {
            Self::Triangles(list) => {
                for triangle in *list {
                    let Some([a, b, c]) = triangle.as_list() else {
                        return Err(Malformed::Triangle);
                    };
                    f([at(a)?, at(b)?, at(c)?]);
                }
            }
            Self::Strips { strips, fans } => {
                for strip in *strips {
                    for (j, corners) in run(strip)?.windows(3).enumerate() {
                        let [a, b, c] = corners else { continue };
                        let [a, b, c] = [at(a)?, at(b)?, at(c)?];
                        f(if j % 2 == 0 { [a, b, c] } else { [a, c, b] });
                    }
                }
                for fan in *fans {
                    let [hub, rim @ ..] = run(fan)? else {
                        continue;
                    };
                    let hub = at(hub)?;
                    for corners in rim.windows(2) {
                        let [b, c] = corners else { continue };
                        f([hub, at(b)?, at(c)?]);
                    }
                }
            }
        }
        Ok(())
    }
}

/// The points of `COORDINATES_LIST` `id`, as many as it says.
fn coordinates(ex: &Exchange, id: u64) -> Option<Result<&[Param]>> {
    let e = ex
        .get(id)
        .filter(|c| !c.is_complex() && c.name() == "COORDINATES_LIST")?;
    let bad = |what| TessellatedError::Malformed { entity: id, what };
    let p = e.params();
    let stated = count(p.get(1), MAX_VERTICES).ok_or_else(|| bad(Malformed::Count));
    Some(stated.and_then(|stated| {
        let points = p
            .get(2)
            .and_then(Param::as_list)
            .ok_or_else(|| bad(Malformed::List))?;
        if points.len() == stated {
            Ok(points)
        } else {
            Err(bad(Malformed::PointCount))
        }
    }))
}

impl<'a> Written<'a> {
    /// Face or surface set `id`, its counts checked against each other.
    fn of(ex: &'a Exchange, id: u64, e: &'a Instance) -> Result<Self> {
        let bad = |what| TessellatedError::Malformed { entity: id, what };
        // Where the attributes after the normals start: a face has its geometric link there.
        let (linked, in_strips) = match e.name() {
            _ if e.is_complex() => return Err(unsupported(id, e)),
            "TRIANGULATED_SURFACE_SET" => (false, false),
            "TRIANGULATED_FACE" => (true, false),
            "COMPLEX_TRIANGULATED_FACE" => (true, true),
            _ => return Err(unsupported(id, e)),
        };
        let p = e.params();
        let list = p
            .get(1)
            .and_then(Param::as_ref_id)
            .ok_or_else(|| bad(Malformed::Coordinates))?;
        let listed = coordinates(ex, list)
            .ok_or_else(|| bad(Malformed::Coordinates))??
            .len();
        let couples = count(p.get(2), MAX_VERTICES).ok_or_else(|| bad(Malformed::Count))?;
        let list_at = |i: usize| {
            p.get(i)
                .and_then(Param::as_list)
                .ok_or_else(|| bad(Malformed::List))
        };
        let normals = list_at(3)?;
        if !normals.is_empty() && normals.len() != 1 && normals.len() != couples {
            return Err(bad(Malformed::NormalCount));
        }
        let rest = if linked { 5 } else { 4 };
        let points = list_at(rest)?;
        if (points.is_empty() && couples != listed)
            || (!points.is_empty() && points.len() != couples)
        {
            return Err(bad(Malformed::IndexCount));
        }
        let facets = if in_strips {
            Facets::Strips {
                strips: list_at(rest + 1)?,
                fans: list_at(rest + 2)?,
            }
        } else {
            Facets::Triangles(list_at(rest + 1)?)
        };
        Ok(Self {
            list,
            listed,
            couples,
            normals,
            link: linked.then(|| p.get(4)?.as_ref_id()).flatten(),
            points,
            facets,
        })
    }

    /// The point of couple `i`, 0-based in the coordinates list.
    fn point(&self, i: usize) -> Option<usize> {
        if self.points.is_empty() {
            (i < self.listed).then_some(i)
        } else {
            index(self.points.get(i)?, self.listed)
        }
    }

    /// The unit normal the file gives couple `i`; `None` where it gives none, or one with no
    /// direction.
    fn normal(&self, i: usize) -> Option<Vec3> {
        let given = match self.normals {
            [one] => one,
            each => each.get(i)?,
        };
        let [x, y, z] = given.as_list()? else {
            return None;
        };
        Some(*Vec3::new(x.as_f64()?, y.as_f64()?, z.as_f64()?).normalized()?)
    }

    /// Checks every index, and counts the triangles.
    fn check(&self, id: u64, e: &Instance) -> Result<Checked> {
        let bad = |what| TessellatedError::Malformed { entity: id, what };
        if !(0..self.points.len()).all(|i| self.point(i).is_some()) {
            return Err(bad(Malformed::Index));
        }
        let mut triangles = 0_usize;
        self.facets
            .each(self.couples, |_| triangles += 1)
            .map_err(bad)?;
        if triangles == 0 {
            return Err(bad(Malformed::TriangleCount));
        }
        Ok(Checked {
            name: name_of(e).into(),
            list: self.list,
            triangles,
        })
    }
}

impl<'a> Reader<'a> {
    /// A reader of `ex` with the whole budget ([`MAX_VERTICES`], [`MAX_TRIANGLES`]), giving
    /// each face its look from `styles`.
    pub(super) fn new(ex: &'a Exchange, styles: BTreeMap<u64, Arc<Style>>) -> Self {
        Self {
            ex,
            points: MAX_VERTICES,
            triangles: MAX_TRIANGLES,
            lists: BTreeMap::new(),
            greatest: BTreeMap::new(),
            faces: BTreeMap::new(),
            styles,
        }
    }

    /// The look of the first of `entities` that has one.
    pub(super) fn style(&self, entities: &[Option<u64>]) -> Option<Arc<Style>> {
        entities
            .iter()
            .flatten()
            .find_map(|e| self.styles.get(e))
            .cloned()
    }

    /// Item `id`'s triangles, its coordinates scaled by `mm` (millimetres per file unit), not
    /// welded yet ([`TessellatedMesh::closed`] says empty).
    pub(super) fn read(&mut self, id: u64, mm: f64) -> Result<TessellatedMesh> {
        let faces = self.faces_of(id)?;
        let mut checked = Vec::with_capacity(faces.len());
        let mut total = 0_usize;
        for face in faces {
            let c = self.checked(face)?;
            total = total.saturating_add(c.triangles);
            checked.push((face, c));
        }
        if total == 0 {
            return Err(TessellatedError::Malformed {
                entity: id,
                what: Malformed::TriangleCount,
            });
        }
        if total > self.triangles {
            return Err(TessellatedError::TooMany {
                entity: id,
                what: Counted::Triangles,
                count: total,
                left: self.triangles,
            });
        }
        self.afford(id, checked.iter().map(|(_, c)| c.list), mm)?;
        for (_, c) in &checked {
            self.load(c.list, mm)?;
        }
        self.triangles -= total;
        let mut mesh = TessellatedMesh::with_capacity(total, checked.len());
        let mut used = HashMap::default();
        for (face, c) in checked {
            self.fill(face, c, mm, &mut used, &mut mesh)?;
        }
        Ok(mesh)
    }

    /// The faces of item `id`: those a solid or shell lists, each once (its items are a set),
    /// or the item itself. A solid's edges and vertices have no triangles.
    fn faces_of(&self, id: u64) -> Result<Vec<u64>> {
        let bad = |what| TessellatedError::Malformed { entity: id, what };
        let e = self.ex.get(id).ok_or_else(|| bad(Malformed::Item))?;
        if !matches!(MeshKind::of(e), MeshKind::Solid | MeshKind::Shell) {
            return Ok(vec![id]);
        }
        if e.is_complex() {
            return Err(unsupported(id, e));
        }
        let items = e
            .params()
            .get(1)
            .and_then(Param::as_list)
            .ok_or_else(|| bad(Malformed::List))?;
        let mut seen = BTreeSet::new();
        let mut faces = Vec::new();
        for item in items {
            let item = item.as_ref_id().ok_or_else(|| bad(Malformed::Item))?;
            let e = self.ex.get(item).ok_or_else(|| bad(Malformed::Item))?;
            let edge_or_vertex = !e.is_complex()
                && matches!(
                    e.name(),
                    "TESSELLATED_EDGE"
                        | "TESSELLATED_CONNECTING_EDGE"
                        | "CUBIC_BEZIER_TESSELLATED_EDGE"
                        | "CUBIC_TESSELLATED_CONNECTING_EDGE"
                        | "TESSELLATED_VERTEX"
                );
            if !edge_or_vertex && seen.insert(item) {
                faces.push(item);
            }
        }
        Ok(faces)
    }

    /// Face `id`, checked once.
    fn checked(&mut self, id: u64) -> Result<Checked> {
        if let Some(known) = self.faces.get(&id) {
            return known.clone();
        }
        let made = self
            .ex
            .get(id)
            .ok_or(TessellatedError::Malformed {
                entity: id,
                what: Malformed::Item,
            })
            .and_then(|e| Written::of(self.ex, id, e)?.check(id, e));
        self.faces.insert(id, made.clone());
        made
    }

    /// Refuses item `id` where those of `lists` that are not read yet have more points together
    /// than the budget has left, so that none is read for an item that is refused.
    fn afford(&self, id: u64, lists: impl Iterator<Item = u64>, mm: f64) -> Result<()> {
        let new: BTreeSet<u64> = lists
            .filter(|&list| !self.lists.contains_key(&(list, mm.to_bits())))
            .collect();
        let mut count = 0_usize;
        for &list in &new {
            // One that is wrong is refused where it is read, in its turn.
            if let Some(Ok(points)) = coordinates(self.ex, list) {
                count = count.saturating_add(points.len());
            }
        }
        if count <= self.points {
            return Ok(());
        }
        let one = new.first().filter(|_| new.len() == 1);
        Err(TessellatedError::TooMany {
            entity: one.copied().unwrap_or(id),
            what: Counted::Points,
            count,
            left: self.points,
        })
    }

    /// Reads `COORDINATES_LIST` `id` at `mm` millimetres per unit into [`Reader::lists`],
    /// once, where the budget has as many points left; those of a list that is wrong stay in it.
    fn load(&mut self, id: u64, mm: f64) -> Result<()> {
        let key = (id, mm.to_bits());
        if self.lists.contains_key(&key) {
            return Ok(());
        }
        let bad = |what| TessellatedError::Malformed { entity: id, what };
        let points = coordinates(self.ex, id).ok_or_else(|| bad(Malformed::Coordinates))??;
        if points.len() > self.points {
            return Err(TessellatedError::TooMany {
                entity: id,
                what: Counted::Points,
                count: points.len(),
                left: self.points,
            });
        }
        let greatest = self.greatest.entry(id).or_insert_with(|| greatest(points));
        // The greatest is the first to leave the range, as a scale keeps the order.
        if !greatest.is_some_and(|c| c * mm.abs() < MAX_COORDINATE) {
            return Err(bad(Malformed::Coordinate));
        }
        let scaled = |[x, y, z]: [f64; 3]| Point3::new(x * mm, y * mm, z * mm);
        let read: Vec<Point3> = points.iter().filter_map(numbers).map(scaled).collect();
        self.points -= read.len();
        self.lists.insert(key, read);
        Ok(())
    }

    /// Adds the triangles of face `id` to `mesh`; `used` has the points it has already, by
    /// list and place in it.
    fn fill(
        &self,
        id: u64,
        checked: Checked,
        mm: f64,
        used: &mut HashMap<(u64, usize), u32, FixedState>,
        mesh: &mut TessellatedMesh,
    ) -> Result<()> {
        let bad = |what| TessellatedError::Malformed { entity: id, what };
        let e = self.ex.get(id).ok_or_else(|| bad(Malformed::Item))?;
        let written = Written::of(self.ex, id, e)?;
        let Some(points) = self.lists.get(&(checked.list, mm.to_bits())) else {
            return Err(bad(Malformed::Coordinates));
        };
        // Within `u32`: at most `MAX_VERTICES` points and `MAX_TRIANGLES` faces.
        let face = mesh.faces.len() as u32;
        let first = mesh.triangles.len();
        let mut lost = false;
        written
            .facets
            .each(written.couples, |couples| {
                let at = couples.map(|i| {
                    let place = written.point(i)?;
                    Some((place, *points.get(place)?))
                });
                let [Some(a), Some(b), Some(c)] = at else {
                    lost = true;
                    return;
                };
                let own = (b.1 - a.1)
                    .cross(c.1 - a.1)
                    .normalized()
                    .map_or(Vec3::ZERO, |n| *n);
                mesh.triangles.push([a, b, c].map(|(place, p)| {
                    *used.entry((checked.list, place)).or_insert_with(|| {
                        mesh.positions.push(p);
                        (mesh.positions.len() - 1) as u32
                    })
                }));
                mesh.normals
                    .push(couples.map(|i| written.normal(i).unwrap_or(own)));
                mesh.face_of.push(face);
            })
            .map_err(bad)?;
        if lost {
            return Err(bad(Malformed::Index));
        }
        mesh.faces.push(TessellatedFace {
            entity: id,
            name: checked.name,
            link: written.link,
            style: self.style(&[Some(id), written.link]),
            given: match written.normals.len() {
                0 => GivenNormals::None,
                1 => GivenNormals::One,
                _ => GivenNormals::Each,
            },
            triangles: first..mesh.triangles.len(),
        });
        Ok(())
    }
}

/// The coordinates of a point of a coordinates list, in file units.
fn numbers(p: &Param) -> Option<[f64; 3]> {
    let [x, y, z] = p.as_list()? else {
        return None;
    };
    Some([x.as_f64()?, y.as_f64()?, z.as_f64()?])
}

/// The greatest coordinate of `points` by size; `None` where one is not three numbers.
fn greatest(points: &[Param]) -> Option<f64> {
    points.iter().try_fold(0.0, |greatest: f64, p| {
        let sizes = numbers(p)?.map(f64::abs);
        Some(sizes.into_iter().fold(greatest, f64::max))
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    fn file(last: &str) -> Exchange {
        let text = format!(
            "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AP242'));ENDSEC;\nDATA;\n\
             #30=COORDINATES_LIST('',3,((0.,0.,0.),(1.,0.,0.),{last}));\n\
             ENDSEC;\nEND-ISO-10303-21;\n"
        );
        scx_p21::parse(&text).unwrap().exchange
    }

    #[test]
    fn a_list_that_does_not_read_is_looked_through_once_whatever_its_units_are() {
        let bad = Err(TessellatedError::Malformed {
            entity: 30,
            what: Malformed::Coordinate,
        });
        let (wrong, right) = (file("(0.,1.)"), file("(0.,1.,0.)"));
        let mut reader = Reader::new(&wrong, BTreeMap::new());
        assert_eq!(reader.load(30, 1.0), bad);
        // A second look, for another scale, would find the list right.
        reader.ex = &right;
        assert_eq!(reader.load(30, 25.4), bad);
        assert_eq!(reader.points, MAX_VERTICES);
    }
}
