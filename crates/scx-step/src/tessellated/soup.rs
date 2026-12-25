// Written for solidcorex. Apache-2.0.
//! [`TessellatedMesh`]: the triangles of a tessellated item as the file gives them, each with
//! its face.

use core::ops::Range;
use std::sync::Arc;

use scx_brep::Document;
use scx_mesh::{MeshError, MeshRefusal, TriMesh, Weld, weld};
use scx_num::vector3d::{Point3, Vec3};

use crate::presentation::Style;

/// The triangles of a tessellated item in millimetres, each with its face.
///
/// It is not a body and need not be watertight: the points and triangles are the file's, a
/// triangle with two corners at one point (as an exporter writes between two strips it runs
/// together) included. [`TessellatedMesh::closed`] says whether they bound a volume, and
/// [`TessellatedMesh::weld`] gives the manifold mesh where they make one.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct TessellatedMesh {
    /// The points the triangles use. Faces that share a coordinates list share its points.
    pub positions: Vec<Point3>,
    /// The triangles, face by face, each its corners' places in
    /// [`TessellatedMesh::positions`], counter-clockwise about its normal.
    pub triangles: Vec<[u32; 3]>,
    /// Each triangle's unit corner normals: the file's, or the triangle's own where the file
    /// gives none ([`TessellatedFace::given`]) or one with no direction (zero for a triangle
    /// with no area).
    pub normals: Vec<[Vec3; 3]>,
    /// Each triangle's face, its place in [`TessellatedMesh::faces`].
    pub face_of: Vec<u32>,
    /// The faces, in the order the item lists them. A surface set is one face, itself.
    pub faces: Vec<TessellatedFace>,
    /// Whether the triangles weld into a closed manifold ([`TessellatedMesh::weld`], then
    /// [`TriMesh::check_closed`]): `Err` says why not, its vertices and triangles those of
    /// the weld. Points are one only where they are exactly equal, so faces that miss each
    /// other by any distance leave the mesh open.
    pub closed: Result<(), MeshError>,
}

/// A face of a [`TessellatedMesh`].
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct TessellatedFace {
    /// The tessellated face (or surface set).
    pub entity: u64,
    /// Its name.
    pub name: Arc<str>,
    /// The exact face or surface it stands for (its `geometric_link`: an `ADVANCED_FACE`, a
    /// `PLANE`, ...), where the file gives one.
    pub link: Option<u64>,
    /// Its look, or that of the exact face it stands for.
    pub style: Option<Arc<Style>>,
    /// What normals the file gives it.
    pub given: GivenNormals,
    /// Its triangles, in [`TessellatedMesh::triangles`].
    pub triangles: Range<usize>,
}

/// What normals a file gives a face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GivenNormals {
    /// None.
    None,
    /// One for the whole face, which is planar.
    One,
    /// One for each of its points.
    Each,
}

impl TessellatedMesh {
    /// No triangles yet, with room for `triangles` of them in `faces` faces.
    pub(super) fn with_capacity(triangles: usize, faces: usize) -> Self {
        Self {
            positions: Vec::new(),
            triangles: Vec::with_capacity(triangles),
            normals: Vec::with_capacity(triangles),
            face_of: Vec::with_capacity(triangles),
            faces: Vec::with_capacity(faces),
            closed: Err(MeshError::Refused(MeshRefusal::Empty)),
        }
    }

    /// The corners of each triangle, in order.
    pub(super) fn corners(&self) -> impl Iterator<Item = [Point3; 3]> {
        self.triangles.iter().filter_map(|t| {
            let [a, b, c] = t.map(|i| self.positions.get(i as usize).copied());
            Some([a?, b?, c?])
        })
    }

    /// The manifold mesh of the triangles, corners at exactly one point joined and triangles
    /// with two such corners left out.
    ///
    /// # Errors
    ///
    /// [`MeshRefusal::Empty`] where that leaves no triangle; else as [`weld`].
    pub fn weld(&self, doc: &Document) -> Result<TriMesh, MeshError> {
        let soup: Vec<[Point3; 3]> = self
            .corners()
            .filter(|[a, b, c]| a != b && b != c && c != a)
            .collect();
        if soup.is_empty() {
            return Err(MeshError::Refused(MeshRefusal::Empty));
        }
        weld(&soup, Weld::Exact, doc)
    }

    /// This mesh with [`TessellatedMesh::closed`] found.
    pub(super) fn found_closed(mut self, doc: Document) -> Self {
        self.closed = self.weld(&doc).and_then(|m| m.check_closed());
        self
    }
}
