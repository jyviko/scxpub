// Written for solidcorex. Apache-2.0.
//! Closed shells filled ([`Brep::fill_closed_shells`]; SolidCraft's `fill_closed_shells`,
//! solidcore #37086).

use std::collections::BTreeMap;

use crate::brep::Brep;
use crate::document::Document;
use crate::finish::Unfinished;
use crate::id::{EdgeId, FaceId, RegionId, VertexId};
use crate::record::FaceSide;

impl Brep {
    /// The body with the space inside each closed shell material, or empty where it lies in a
    /// shell round material (a cavity), and material again inside that: a surface body's
    /// solid. Faces, edges, vertices, shells and regions keep their ids; only the regions'
    /// kinds are written. An open sheet bounds the outside alone and stays a sheet, and a wall
    /// inside a closed shell parts two regions of one kind.
    ///
    /// How deep a region lies is read from the topology: the connected sets of faces crossed
    /// from the outside to it, odd for material. A region nothing joins to the outside (only a
    /// draft holds one) keeps its kind.
    ///
    /// # Errors
    ///
    /// [`Unfinished`] where the body does not finish under `doc`.
    pub fn fill_closed_shells(&self, doc: &Document) -> Result<Self, Box<Unfinished>> {
        let set_of = self.connected_faces();
        // The regions each connected set of faces bounds, and the sets that bound each region.
        let mut bounds: BTreeMap<FaceId, Vec<RegionId>> = BTreeMap::new();
        let mut around: BTreeMap<RegionId, Vec<FaceId>> = BTreeMap::new();
        for f in self.faces() {
            let Some(&set) = set_of.get(&f.id()) else {
                continue;
            };
            for side in [FaceSide::Front, FaceSide::Back] {
                let region = f.shell(side).region().id();
                bounds.entry(set).or_default().push(region);
                around.entry(region).or_default().push(set);
            }
        }
        // The outside is no material; every step crosses one set of faces.
        let mut solid: BTreeMap<RegionId, bool> = BTreeMap::from([(RegionId::OUTSIDE, false)]);
        let mut front = vec![RegionId::OUTSIDE];
        while let Some(from) = front.pop() {
            let inside = !solid.get(&from).copied().unwrap_or(false);
            for set in around.remove(&from).unwrap_or_default() {
                for region in bounds.remove(&set).unwrap_or_default() {
                    if let std::collections::btree_map::Entry::Vacant(e) = solid.entry(region) {
                        e.insert(inside);
                        front.push(region);
                    }
                }
            }
        }
        let mut draft = self.edit();
        for (region, solid) in solid {
            if let Some(rec) = draft.region_mut(region)
                && region != RegionId::OUTSIDE
            {
                rec.solid = solid;
            }
        }
        draft.finish(doc).map(|(b, _)| b)
    }

    /// Each face with the least face of its connected set: the faces joined through common
    /// edges and vertices.
    fn connected_faces(&self) -> BTreeMap<FaceId, FaceId> {
        let mut by_edge: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
        let mut by_vertex: BTreeMap<VertexId, Vec<FaceId>> = BTreeMap::new();
        let mut parts: BTreeMap<FaceId, Vec<(EdgeId, [VertexId; 2])>> = BTreeMap::new();
        for f in self.faces() {
            let own = parts.entry(f.id()).or_default();
            for u in f.uses() {
                let e = u.edge();
                own.push((e.id(), e.ends()));
                by_edge.entry(e.id()).or_default().push(f.id());
                for v in e.ends() {
                    by_vertex.entry(v).or_default().push(f.id());
                }
            }
        }
        let mut set_of: BTreeMap<FaceId, FaceId> = BTreeMap::new();
        for f in self.faces().map(crate::view::Face::id) {
            let mut stack = vec![f];
            while let Some(g) = stack.pop() {
                if set_of.contains_key(&g) {
                    continue;
                }
                set_of.insert(g, f);
                for (e, ends) in parts.remove(&g).unwrap_or_default() {
                    stack.extend(by_edge.remove(&e).unwrap_or_default());
                    for v in ends {
                        stack.extend(by_vertex.remove(&v).unwrap_or_default());
                    }
                }
            }
        }
        set_of
    }
}
