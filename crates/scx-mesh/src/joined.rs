// Written for solidcorex. Apache-2.0.
//! A mesh taken apart into solids and cavities, and the bodies of those put together by Booleans
//! (row `PF8001`).
//!
//! A file can hold a pocket as a shell of its own, facing in, whose mouth lies on the outside of
//! its solid. Kept as two shells, the body would have two faces on each other at the mouth, and no
//! opening. So a cavity that touches another shell is made as a solid of its own and taken out of
//! the solid that holds it: what they have in common goes, and the two rims become one. (The
//! facets of the solidcore pin keep the two shells.)
//!
//! [`apart`] decides this from the mesh alone, before any body is made:
//! - **Touching** is a triangle of each within the resolution of the other.
//! - **Whose is a cavity.** The smallest solid that holds it whole. One that crosses a solid and
//!   lies whole in no other is refused ([`MeshRefusal::ShellsCross`]); where it crosses one and
//!   lies whole in another, it is the other's, and the solid it crosses is joined to that one.
//! - **Which side** a shell is on is read beside the lines where it meets the other
//!   ([`met_shells`]), or where it meets it in none from one point clear of it, a vertex or the
//!   middle of a triangle. Where it passes through the other no deeper than coordinates can say
//!   ([`Slack::deep`]), every such point is asked, and has to agree: else it crosses. Where no
//!   point is clear it lies on the other. Then each of its triangles has to lie along one of the
//!   other's, and all on the same side; else, as for a box thinner than the slack across a wall,
//!   it is refused ([`MeshRefusal::ShellsMeet`]).
//!
//! A cavity that touches neither its solid nor another cavity of it stays with it.
//!
//! Units of work charged: the shells' (one per triangle), those of [`crate::nesting`] for the
//! cavities, and one per triangle a point is held against; then the Booleans' own.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_brep::op::{Cx, Warning};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{MeshError, MeshRefusal};
use crate::faceted::{
    Components, box_holds, charge, components, corners, neighbours, point, poll, triangle, winding,
};
use crate::mesh::{TriMesh, TriangleId, VertexId};
use crate::nesting::{Beside, Slack, contacts, met_shells, nearest};
use crate::parts::combined;

/// Triangles of the mesh as a closed mesh of their own.
pub(crate) struct Piece {
    mesh: TriMesh,
    /// Its triangles turned for a needle, in the order given.
    turned: Vec<u32>,
}

/// One solid of the mesh.
pub(crate) struct Solid {
    /// Its outside and the cavities that stay with it.
    whole: Piece,
    /// The cavities to take out of it, each facing out.
    cavities: Vec<Piece>,
}

/// The solids put together, with what the maker said of each part.
pub(crate) struct Joined<T> {
    pub(crate) body: Brep,
    /// Of the solids, in their order.
    pub(crate) solids: Vec<T>,
    /// Of the cavities taken out, by their solid.
    pub(crate) cavities: Vec<T>,
    /// What the Booleans said.
    pub(crate) warnings: Vec<Warning>,
}

/// The solids of `apart`, each made by `make` and rid of its cavities, joined by the union.
pub(crate) fn put_together<T>(
    solids: &[Solid],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    mut make: impl FnMut(&TriMesh, &[u32], &mut Cx<'_>, &mut Budget) -> Result<(Brep, T), MeshError>,
) -> Result<Joined<T>, MeshError> {
    let (mut of_solids, mut of_cavities) = (Vec::new(), Vec::new());
    let mut warnings = Vec::new();
    let mut bodies = Vec::with_capacity(solids.len());
    for solid in solids {
        let (body, said) = make(&solid.whole.mesh, &solid.whole.turned, cx, budget)?;
        of_solids.push(said);
        let mut all = vec![body];
        for cavity in &solid.cavities {
            let (body, said) = make(&cavity.mesh, &cavity.turned, cx, budget)?;
            of_cavities.push(said);
            all.push(body);
        }
        let all: Vec<&Brep> = all.iter().collect();
        let (body, said) = combined(&all, BooleanOp::Subtract, cx, budget)?;
        warnings.extend(said);
        bodies.push(body);
    }
    let bodies: Vec<&Brep> = bodies.iter().collect();
    let (body, said) = combined(&bodies, BooleanOp::Union, cx, budget)?;
    warnings.extend(said);
    Ok(Joined {
        body,
        solids: of_solids,
        cavities: of_cavities,
        warnings,
    })
}

/// The solids of the closed `mesh`, by their least triangle, where one of its cavities touches
/// another shell (see the module); `None` where none does. `turned` are the triangles a needle
/// was turned for, `zone` the resolution.
pub(crate) fn apart(
    mesh: &TriMesh,
    turned: &[u32],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Solid>>, MeshError> {
    // perf: PF8001, the shells are found here for every mesh and once more for a faceted one: a
    // sort of the sides and one pass over the triangles.
    let near = neighbours(mesh);
    let found = components(mesh, &near, budget, stop)?;
    let facing = |out: bool| -> Vec<usize> {
        let all = found.facing.iter().enumerate();
        all.filter(|(_, f)| if out { f.is_gt() } else { f.is_lt() })
            .map(|(s, _)| s)
            .collect()
    };
    let (solids, cavities) = (facing(true), facing(false));
    if cavities.is_empty() {
        return Ok(None);
    }
    let every: Vec<usize> = (0..found.members.len()).collect();
    let slack = Slack::of(mesh, zone);
    let met = met_shells(
        mesh,
        &near,
        &found.members,
        [&cavities, &every],
        slack,
        budget,
        stop,
    )?;
    if met.iter().flat_map(BTreeMap::values).all(|b| !b.touches) {
        return Ok(None);
    }
    let shells = Shells {
        mesh,
        found: &found,
        met: cavities.iter().copied().zip(met).collect(),
        slack: slack.deep,
    };
    shells
        .apart(&solids, &cavities, turned, budget, stop)
        .map(Some)
}

/// The shells, with what is known of the pairs that meet.
struct Shells<'a> {
    mesh: &'a TriMesh,
    found: &'a Components,
    /// Of each cavity, the shells it meets.
    met: BTreeMap<usize, BTreeMap<usize, Beside>>,
    slack: f64,
}

/// How one shell lies to another.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Lies {
    Crosses,
    Inside,
    Outside,
}

impl Shells<'_> {
    fn members(&self, s: usize) -> &[u32] {
        self.found.members.get(s).map_or(&[], Vec::as_slice)
    }

    fn least(&self, s: usize) -> TriangleId {
        TriangleId(self.members(s).first().copied().unwrap_or(0))
    }

    /// What was read beside the lines where `a` meets `b`.
    fn beside(&self, a: usize, b: usize) -> Beside {
        let met = self.met.get(&a).and_then(|m| m.get(&b));
        met.copied().unwrap_or_default()
    }

    /// How the shell `inner` lies to `outer` (see the module).
    // perf: PF8001, one pass over `outer` for each of its points up to the first clear one; for
    // every one of them where it passes through `outer` shallowly.
    fn lies(
        &self,
        inner: usize,
        outer: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Lies, MeshError> {
        let beside = self.beside(inner, outer);
        if beside.crosses() {
            return Ok(Lies::Crosses);
        }
        let mut side = if beside.inside {
            Some(Lies::Inside)
        } else {
            beside.outside.then_some(Lies::Outside)
        };
        if let Some(side) = side.filter(|_| !beside.shallow) {
            return Ok(side);
        }
        let boxes = [outer, inner].map(|s| self.found.boxes.get(s));
        let held = matches!(boxes, [Some(o), Some(i)] if box_holds(o, i, self.slack));
        if !held && !beside.shallow {
            return Ok(Lies::Outside);
        }
        let mesh = self.mesh;
        let (own, other) = (self.members(inner), self.members(outer));
        let middle = |t: u32| {
            let [a, b, c] = corners(mesh, t);
            a + ((b - a) + (c - a)) / 3.0
        };
        let ends: BTreeSet<VertexId> = own.iter().flat_map(|&t| triangle(mesh, t)).collect();
        let points = ends.iter().map(|&v| point(mesh, v));
        for p in points.chain(own.iter().map(|&t| middle(t))) {
            poll(stop)?;
            charge(budget, other.len())?;
            if nearest(mesh, p, other, self.slack).is_some() {
                continue;
            }
            let here = match winding(mesh, other, p) {
                Some(w) if w != 0 => Lies::Inside,
                _ => Lies::Outside,
            };
            match side {
                Some(side) if side != here => return Ok(Lies::Crosses),
                _ if !beside.shallow => return Ok(here),
                _ => side = Some(here),
            }
        }
        if let Some(side) = side {
            return Ok(side);
        }
        match self.lies_on(inner, outer, budget, stop)? {
            Some(side) => Ok(side),
            None => Err(MeshError::Refused(MeshRefusal::ShellsMeet {
                vertex: ends.first().copied().unwrap_or(VertexId(0)),
            })),
        }
    }

    /// The side of `outer` that `inner`, no point of which is clear of it, lies on: in it when
    /// the two have their material, or a cavity its hollow, on one side where they lie on each
    /// other. `None` unless every triangle of `inner` tells a side and all tell the same, so the
    /// order of the triangles chooses nothing. A needle's normal tells nothing and is not asked.
    // perf: PF8001, one pass over `outer` for each triangle of `inner`.
    fn lies_on(
        &self,
        inner: usize,
        outer: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Lies>, MeshError> {
        let (own, other) = (self.members(inner), self.members(outer));
        // A cavity's triangles face the other way than a solid's.
        let alike = self.found.facing.get(inner) == self.found.facing.get(outer);
        let normal = |t: u32| {
            let [a, b, c] = corners(self.mesh, t);
            let n = (b - a).cross(c - a);
            let longest = [b - a, c - b, a - c].map(Vec3::length);
            let longest = longest.into_iter().fold(0.0, f64::max);
            (n.length() > self.slack * longest).then_some(n)
        };
        let mut side = None;
        for &t in own {
            poll(stop)?;
            charge(budget, other.len())?;
            let Some(n) = normal(t) else {
                continue;
            };
            let [a, b, c] = corners(self.mesh, t);
            let middle = a + ((b - a) + (c - a)) / 3.0;
            let mut told = false;
            for (_, u) in contacts(self.mesh, middle, other, self.slack) {
                let Some(m) = normal(u) else {
                    continue;
                };
                let along = n.dot(m);
                if along.abs() <= 0.5 * n.length() * m.length() {
                    continue;
                }
                told = true;
                let here = if (along > 0.0) == alike {
                    Lies::Inside
                } else {
                    Lies::Outside
                };
                if side.is_some_and(|side| side != here) {
                    return Ok(None);
                }
                side = Some(here);
            }
            if !told {
                return Ok(None);
            }
        }
        Ok(side)
    }

    /// The mesh as its solids, each with its cavities (see the module).
    fn apart(
        &self,
        solids: &[usize],
        cavities: &[usize],
        turned: &[u32],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Solid>, MeshError> {
        if let Some(flat) = self.found.facing.iter().position(|o| o.is_eq()) {
            return Err(MeshError::Refused(MeshRefusal::NoVolume {
                triangle: self.least(flat),
            }));
        }
        // The smallest first, so the first that holds a cavity has it.
        let mut sizes: Vec<(f64, usize)> = solids.iter().map(|&s| (self.size(s), s)).collect();
        sizes.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut held: BTreeMap<usize, Vec<usize>> =
            solids.iter().map(|&s| (s, Vec::new())).collect();
        for &c in cavities {
            let (mut holder, mut crossed) = (None, None);
            for &(_, s) in &sizes {
                poll(stop)?;
                match self.lies(c, s, budget, stop)? {
                    Lies::Inside => {
                        holder = Some(s);
                        break;
                    }
                    Lies::Crosses => crossed = crossed.or(Some(s)),
                    Lies::Outside => {}
                }
            }
            let cavity = self.least(c);
            match (holder.and_then(|s| held.get_mut(&s)), crossed) {
                (Some(list), _) => list.push(c),
                (None, Some(s)) => {
                    let solid = self.least(s);
                    let depth = Length::from_mm(self.beside(c, s).depth);
                    let why = MeshRefusal::ShellsCross {
                        cavity,
                        solid,
                        depth,
                    };
                    return Err(MeshError::Refused(why));
                }
                (None, None) => {
                    let why = MeshRefusal::InsideOut { triangle: cavity };
                    return Err(MeshError::Refused(why));
                }
            }
        }
        held.into_iter()
            .map(|(solid, list)| {
                let (loose, own): (Vec<usize>, Vec<usize>) = list.iter().partition(|&&c| {
                    let others = list.iter().filter(|&&d| d != c).chain([&solid]);
                    others.into_iter().any(|&s| self.beside(c, s).touches)
                });
                let mut whole = self.members(solid).to_vec();
                whole.extend(own.iter().flat_map(|&c| self.members(c)));
                whole.sort_unstable();
                Ok(Solid {
                    whole: self.piece(&whole, turned, false)?,
                    cavities: loose
                        .iter()
                        .map(|&c| self.piece(self.members(c), turned, true))
                        .collect::<Result<_, _>>()?,
                })
            })
            .collect()
    }

    /// The volume the shell bounds (mm³), rounded.
    fn size(&self, s: usize) -> f64 {
        let from = self.found.boxes.get(s).map_or(Point3::ORIGIN, |b| {
            let [x, y, z, ..] = *b;
            Point3 { x, y, z }
        });
        let six: f64 = self
            .members(s)
            .iter()
            .map(|&t| {
                let [a, b, c] = corners(self.mesh, t).map(|p| p - from);
                a.dot(b.cross(c))
            })
            .sum();
        six / 6.0
    }

    /// The triangles `list` (ascending) as a mesh of their own, turned over or not.
    fn piece(&self, list: &[u32], turned: &[u32], over: bool) -> Result<Piece, MeshError> {
        let mut place = BTreeMap::new();
        let mut positions = Vec::new();
        let mut triangles = Vec::with_capacity(list.len());
        for &t in list {
            let [a, b, c] = triangle(self.mesh, t).map(|v| {
                *place.entry(v).or_insert_with(|| {
                    positions.push(point(self.mesh, v));
                    VertexId(u32::try_from(positions.len() - 1).unwrap_or(u32::MAX))
                })
            });
            triangles.push(if over { [a, c, b] } else { [a, b, c] });
        }
        let mesh = TriMesh::checked(positions, triangles, self.mesh.accuracy())?;
        let turned = turned
            .iter()
            .filter_map(|t| u32::try_from(list.binary_search(t).ok()?).ok())
            .collect();
        Ok(Piece { mesh, turned })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests;
