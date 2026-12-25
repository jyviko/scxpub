// Written for solidcorex. Apache-2.0.
//! A part's meshes as tessellated geometry (ISO 10303-42; CAx-IF Recommended Practices for 3D
//! Tessellated Geometry 1.1).
//!
//! A mesh is one `TESSELLATED_SOLID`, where its triangles close, else a `TESSELLATED_SHELL`, of
//! one `TRIANGULATED_FACE` for each of its faces, all on one `COORDINATES_LIST` (section 6 of
//! the practice: a solid's faces then share their points). It is in a
//! `TESSELLATED_SHAPE_REPRESENTATION` related to the part's shape as the exact bodies'
//! representations are. That lists tessellated items and nothing else, which AP242 edition 1
//! demands (section 4.1).
//!
//! A mesh of a [`Body`](super::Body) names what the body is written as (section 5.4.5): its solid
//! the body's, its shell the body's, and each face the `ADVANCED_FACE` it was given for. A
//! reader finds the exact surfaces and colours there. A mesh that is not tied to what has the
//! body's colour is written with it.

use core::fmt;
use std::collections::{BTreeMap, HashMap};

use scx_brep::{Document, Entity, FaceId};
use scx_num::error::ErrorKind;
use scx_num::hash::FixedState;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Instance, Param};
use scx_p21::{P21Error, Writer};

use super::style::{Colour, style};
use super::{Body, Part, WriteError, r, refs, s};
use crate::presentation::Style;
use crate::tessellated::{
    Counted, GivenNormals, ImportedMesh, MAX_COORDINATE, MAX_ITEMS, MAX_TRIANGLES, MAX_VERTICES,
    found_closed,
};

/// A mesh for a part, written as tessellated geometry ([`WriteOptions::meshes`]).
///
/// It stands alone, or beside the exact body it is a mesh of ([`Mesh::body`]).
///
/// [`WriteOptions::meshes`]: super::WriteOptions::meshes
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Mesh {
    /// The name of its solid or shell.
    pub name: String,
    /// The index of the part it is a shape of in the list of parts.
    pub part: usize,
    /// The index of the body it is a mesh of in the part's bodies, if it is of one.
    pub body: Option<usize>,
    /// The points, in millimetres in the part's frame.
    pub positions: Vec<Point3>,
    /// The faces, each with a triangle or more.
    pub faces: Vec<MeshFace>,
    /// Its colour, if it has one. One beside its body has the body's without it.
    pub colour: Option<Colour>,
    /// The presentation layer it is on, blank for none ([`Body::layer`](super::Body::layer)).
    pub layer: String,
}

/// A face of a [`Mesh`].
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct MeshFace {
    /// Its name.
    pub name: String,
    /// Its triangles, their corners' places in [`Mesh::positions`], each counter-clockwise from
    /// outside.
    pub triangles: Vec<[u32; 3]>,
    /// The normal at each corner of each triangle, or empty for none in the file. One that has
    /// no direction is written as the first of the face that has one.
    pub normals: Vec<[Vec3; 3]>,
    /// The face of the body it is a mesh of, if the mesh is of a body.
    pub face: Option<FaceId>,
    /// Its colour, if it has one of its own.
    pub colour: Option<Colour>,
}

impl MeshFace {
    /// The face of `triangles`, with nothing else said of it.
    #[must_use]
    pub fn new(triangles: Vec<[u32; 3]>) -> Self {
        Self {
            triangles,
            ..Self::default()
        }
    }
}

impl Mesh {
    /// The mesh of `faces` on `positions`, named `name`, for the first part.
    #[must_use]
    pub fn new(name: impl Into<String>, positions: Vec<Point3>, faces: Vec<MeshFace>) -> Self {
        Self {
            name: name.into(),
            positions,
            faces,
            ..Self::default()
        }
    }

    /// The mesh of body `body` of part `part`, as a tessellation of the body gives it: each
    /// triangle with its face and the normals at its corners. The triangles of one face are
    /// together in the file, the faces in the order first met.
    #[must_use]
    pub fn of_body(
        name: impl Into<String>,
        part: usize,
        body: usize,
        positions: Vec<Point3>,
        triangles: impl IntoIterator<Item = (FaceId, [u32; 3], [Vec3; 3])>,
    ) -> Self {
        let mut faces: Vec<MeshFace> = Vec::new();
        let mut at: BTreeMap<FaceId, usize> = BTreeMap::new();
        for (face, corners, normals) in triangles {
            let k = *at.entry(face).or_insert_with(|| {
                faces.push(MeshFace {
                    face: Some(face),
                    ..MeshFace::default()
                });
                faces.len() - 1
            });
            if let Some(f) = faces.get_mut(k) {
                f.triangles.push(corners);
                f.normals.push(normals);
            }
        }
        let mut mesh = Self::new(name, positions, faces);
        (mesh.part, mesh.body) = (part, Some(body));
        mesh
    }

    /// A mesh a file gave, for part `part`, with its names, colours, normals and first layer;
    /// `None` where it did not read or has no triangles. Its polylines and points are not
    /// written, nor the exact entities it stood for in that file.
    #[must_use]
    pub fn of_import(imported: &ImportedMesh, part: usize) -> Option<Self> {
        let from = imported.mesh.as_ref().ok()?;
        if from.triangles.is_empty() {
            return None;
        }
        let colour = |style: &Style| {
            let name = style.name.clone().unwrap_or_default();
            Colour::new(style.colour, style.opacity.unwrap_or(1.0), name).ok()
        };
        let faces = from.faces.iter().map(|f| {
            let given = f.given != GivenNormals::None;
            let normals = from.normals.get(f.triangles.clone()).filter(|_| given);
            MeshFace {
                name: f.name.to_string(),
                triangles: from
                    .triangles
                    .get(f.triangles.clone())
                    .unwrap_or_default()
                    .to_vec(),
                normals: normals.unwrap_or_default().to_vec(),
                face: None,
                colour: f.style.as_deref().and_then(colour),
            }
        });
        Some(Self {
            name: imported.name.clone(),
            part,
            body: None,
            positions: from.positions.clone(),
            faces: faces.collect(),
            colour: imported.style.as_deref().and_then(colour),
            layer: imported.layers.first().map_or("", |l| l).to_owned(),
        })
    }
}

/// Why a [`Mesh`] is not written.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeshCause {
    /// Its part is not one of the parts.
    NotAPart,
    /// Its body is not one of the part's.
    NotItsBody,
    /// A face of it is given for a face its body does not have or does not write, or for one
    /// where it is of no body.
    NotItsFace {
        /// The face named.
        at: Entity,
    },
    /// It has no face, or a face has no triangle.
    Empty,
    /// A triangle names a point it does not have.
    Index,
    /// A point's coordinate is not a number smaller than 1e9 in size.
    Coordinate,
    /// A face has normals, but not three for each triangle.
    NormalCount,
    /// The meshes of the file have more points, triangles or faces together than a file may
    /// have to be read back ([`MAX_VERTICES`], [`MAX_TRIANGLES`], [`MAX_ITEMS`]), or a face more
    /// points with a normal each than that: a point counts for each normal the face has there.
    TooMany(Counted),
}

impl MeshCause {
    /// The class of the cause (01 §5).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooMany(_) => ErrorKind::Exhausted,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotAPart => "step_write_mesh_not_a_part",
            Self::NotItsBody => "step_write_mesh_not_its_body",
            Self::NotItsFace { .. } => "step_write_mesh_not_its_face",
            Self::Empty => "step_write_mesh_empty",
            Self::Index => "step_write_mesh_index",
            Self::Coordinate => "step_write_mesh_coordinate",
            Self::NormalCount => "step_write_mesh_normal_count",
            Self::TooMany(_) => "step_write_mesh_too_many",
        }
    }
}

impl fmt::Display for MeshCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotAPart => "its part is not one of the parts",
            Self::NotItsBody => "its body is not one of the part's",
            Self::NotItsFace { .. } => "it names a face its body does not have",
            Self::Empty => "it has no triangle, or a face of it has none",
            Self::Index => "a triangle names a point it does not have",
            Self::Coordinate => "a coordinate is not a number smaller than 1e9 in size",
            Self::NormalCount => "a face has normals for other than its triangles",
            Self::TooMany(_) => "the meshes of the file are too large together",
        })
    }
}

impl std::error::Error for MeshCause {}

impl scx_brep::Located for MeshCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotItsFace { at } => vec![scx_brep::Locus::Entity(*at)],
            _ => Vec::new(),
        }
    }
}

/// Whether `meshes` has one for a part of `reach`.
pub(super) fn any(meshes: &[Mesh], reach: &[bool]) -> bool {
    meshes.iter().any(|m| reach.get(m.part) == Some(&true))
}

/// Checks those of `meshes` that are for a part of `reach` against `parts` and the limits, before
/// anything is written. One for no part at all is refused too.
pub(super) fn check(meshes: &[Mesh], parts: &[Part<'_>], reach: &[bool]) -> Result<(), WriteError> {
    let (mut points, mut triangles, mut faces) = (0_usize, 0_usize, 0_usize);
    for (k, m) in meshes.iter().enumerate() {
        let mut look = || {
            let part = parts.get(m.part).ok_or(MeshCause::NotAPart)?;
            if reach.get(m.part) != Some(&true) {
                return Ok(());
            }
            if m.body.is_some_and(|b| b >= part.bodies.len()) {
                return Err(MeshCause::NotItsBody);
            }
            if m.faces.is_empty() || m.faces.iter().any(|f| f.triangles.is_empty()) {
                return Err(MeshCause::Empty);
            }
            let fits = |p: &Point3| [p.x, p.y, p.z].iter().all(|c| c.abs() < MAX_COORDINATE);
            if !m.positions.iter().all(fits) {
                return Err(MeshCause::Coordinate);
            }
            for f in &m.faces {
                let mut corners = f.triangles.iter().flatten();
                if corners.any(|&i| i as usize >= m.positions.len()) {
                    return Err(MeshCause::Index);
                }
                if !f.normals.is_empty() && f.normals.len() != f.triangles.len() {
                    return Err(MeshCause::NormalCount);
                }
                triangles = triangles.saturating_add(f.triangles.len());
            }
            faces = faces.saturating_add(m.faces.len());
            points = points.saturating_add(m.positions.len());
            for (what, count, limit) in [
                (Counted::Points, points, MAX_VERTICES),
                (Counted::Triangles, triangles, MAX_TRIANGLES),
                (Counted::Items, faces, MAX_ITEMS),
            ] {
                if count > limit {
                    return Err(MeshCause::TooMany(what));
                }
            }
            Ok(())
        };
        look().map_err(|cause| WriteError::Mesh { mesh: k, cause })?;
    }
    Ok(())
}

/// The part whose meshes are written, and what of it is in the file.
pub(super) struct Anchors<'a> {
    pub part: usize,
    pub name: &'a str,
    /// Its `SHAPE_REPRESENTATION`.
    pub shape: u64,
    pub ctx: u64,
    pub bodies: &'a [Body<'a>],
    /// The solids and surface models of each of its bodies.
    pub items: &'a [Vec<u64>],
    /// The `ADVANCED_FACE`s of each.
    pub faces: &'a [Vec<(FaceId, u64)>],
    pub doc: Document,
}

/// What the meshes of a part wrote.
#[derive(Default)]
pub(super) struct Out<'a> {
    /// The solid or shell of each, by its index among the meshes.
    pub items: Vec<(usize, u64)>,
    /// The `STYLED_ITEM`s.
    pub styled: Vec<u64>,
    /// The layer of each that is on one.
    pub layers: Vec<(&'a str, u64)>,
}

/// Writes those of `meshes`, all checked ([`check`]), that are of the part of `anchors`.
pub(super) fn write<'a>(
    w: &mut Writer,
    meshes: &'a [Mesh],
    anchors: &Anchors<'_>,
) -> Result<Out<'a>, WriteError> {
    let mut out = Out::default();
    for (k, m) in meshes.iter().enumerate() {
        if m.part != anchors.part {
            continue;
        }
        let item = one(w, k, m, anchors, &mut out.styled)?;
        out.items.push((k, item));
        let layer = m.layer.trim();
        if !layer.is_empty() {
            out.layers.push((layer, item));
        }
    }
    if out.items.is_empty() {
        return Ok(out);
    }
    let items: Vec<u64> = out.items.iter().map(|i| i.1).collect();
    let rep = w.add_distinct(Instance::simple(
        "TESSELLATED_SHAPE_REPRESENTATION",
        vec![s(anchors.name), refs(&items), r(anchors.ctx)],
    ))?;
    w.add_distinct(Instance::simple(
        "SHAPE_REPRESENTATION_RELATIONSHIP",
        vec![s(""), s(""), r(anchors.shape), r(rep)],
    ))?;
    Ok(out)
}

/// Writes mesh `k`, `m`: its solid or shell.
fn one(
    w: &mut Writer,
    k: usize,
    m: &Mesh,
    anchors: &Anchors<'_>,
    styled: &mut Vec<u64>,
) -> Result<u64, WriteError> {
    // A face of two regions is written for each; the first has the face's colour.
    let mut exact: BTreeMap<FaceId, u64> = BTreeMap::new();
    for &(f, id) in m
        .body
        .and_then(|b| anchors.faces.get(b))
        .into_iter()
        .flatten()
    {
        exact.entry(f).or_insert(id);
    }
    let list = coordinates(w, m)?;
    let mut faces = Vec::with_capacity(m.faces.len());
    for f in &m.faces {
        let link = match f.face {
            None => Param::Unset,
            Some(id) => r(*exact.get(&id).ok_or(WriteError::Mesh {
                mesh: k,
                cause: MeshCause::NotItsFace {
                    at: Entity::Face(id),
                },
            })?),
        };
        let id = face(w, k, list, f, link)?;
        if let Some(c) = &f.colour {
            styled.push(style(w, id, c)?);
        }
        faces.push(id);
    }
    let triangles = m.faces.iter().flat_map(|f| &f.triangles);
    let closed = found_closed(&m.positions, triangles, anchors.doc).is_ok();
    let items = m.body.and_then(|b| anchors.items.get(b));
    let (solids, shells) = items.map_or_else(Default::default, |items| written_as(w, items));
    // The mesh of a surface is a shell though it closes: the body has no material.
    let solid = closed && (m.body.is_none() || !solids.is_empty());
    // A body's colour is on its solids and surface models. So a mesh tied to its solid has it
    // from there, and one tied to the shell of a surface model, or to nothing, does not.
    let body = m.body.and_then(|b| anchors.bodies.get(b));
    let colour = body.and_then(|b| b.colour);
    let (link, colour) = match (solid, solids.as_slice(), shells.as_slice()) {
        (true, &[one], []) => (r(one), None),
        (false, [], &[one]) => (r(one), colour),
        _ => (Param::Unset, colour),
    };
    let kind = if solid {
        "TESSELLATED_SOLID"
    } else {
        "TESSELLATED_SHELL"
    };
    let item = w.add_distinct(Instance::simple(kind, vec![s(&m.name), refs(&faces), link]))?;
    if let Some(c) = m.colour.as_ref().or(colour) {
        styled.push(style(w, item, c)?);
    }
    Ok(item)
}

/// The solids among `items`, a body's, and the shells of its surface models.
fn written_as(w: &Writer, items: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let (mut solids, mut shells) = (Vec::new(), Vec::new());
    for &item in items {
        let Some(e) = w.get(item) else { continue };
        if e.name() == "SHELL_BASED_SURFACE_MODEL" {
            let of = e.params().get(1).and_then(Param::as_list);
            shells.extend(of.into_iter().flatten().filter_map(Param::as_ref_id));
        } else {
            solids.push(item);
        }
    }
    (solids, shells)
}

/// Writes the `COORDINATES_LIST` of `m`.
fn coordinates(w: &mut Writer, m: &Mesh) -> Result<u64, P21Error> {
    let real = |c: f64| Param::Real(c);
    let points = m
        .positions
        .iter()
        .map(|p| Param::List(vec![real(p.x), real(p.y), real(p.z)]));
    w.add_distinct(Instance::simple(
        "COORDINATES_LIST",
        vec![
            s(""),
            Param::Int(m.positions.len() as i64),
            Param::List(points.collect()),
        ],
    ))
}

/// Writes `f`, a face of mesh `k` whose points are in the `COORDINATES_LIST` `list`, tied to
/// `link`.
///
/// Its triangles index couples of a point and a normal. A face with no normals or one for all
/// of it has a couple for each point it uses, any other one for each point and normal.
fn face(w: &mut Writer, k: usize, list: u64, f: &MeshFace, link: Param) -> Result<u64, WriteError> {
    let normals = unit_normals(&f.normals);
    let bits = |n: &Vec3| n.to_array().map(f64::to_bits);
    let one = normals
        .iter()
        .flatten()
        .all(|n| normals.first().is_some_and(|[a, ..]| bits(a) == bits(n)));
    let mut couples: HashMap<(u32, [u64; 3]), i64, FixedState> = HashMap::default();
    let (mut points, mut given) = (Vec::new(), Vec::new());
    let mut triangles = Vec::with_capacity(f.triangles.len());
    let vector = |n: &Vec3| Param::List(n.to_array().map(Param::Real).to_vec());
    for (t, corners) in f.triangles.iter().enumerate() {
        let of = normals.get(t).filter(|_| !one);
        let mut at = |i: u32, n: Option<&Vec3>| {
            *couples
                .entry((i, n.map_or([0; 3], bits)))
                .or_insert_with(|| {
                    points.push(Param::Int(i64::from(i) + 1));
                    given.extend(n.map(vector));
                    points.len() as i64
                })
        };
        let [a, b, c] = *corners;
        let [na, nb, nc] = of.map_or([None; 3], |[a, b, c]| [Some(a), Some(b), Some(c)]);
        let corners = [at(a, na), at(b, nb), at(c, nc)];
        triangles.push(Param::List(corners.map(Param::Int).to_vec()));
    }
    if points.len() > MAX_VERTICES {
        return Err(WriteError::Mesh {
            mesh: k,
            cause: MeshCause::TooMany(Counted::Points),
        });
    }
    if let Some([n, ..]) = normals.first().filter(|_| one) {
        given.push(vector(n));
    }
    Ok(w.add_distinct(Instance::simple(
        "TRIANGULATED_FACE",
        vec![
            s(&f.name),
            r(list),
            Param::Int(points.len() as i64),
            Param::List(given),
            link,
            Param::List(points),
            Param::List(triangles),
        ],
    ))?)
}

/// `normals` made unit, one with no direction replaced by the first that has one; none where
/// none has.
fn unit_normals(normals: &[[Vec3; 3]]) -> Vec<[Vec3; 3]> {
    // One that is unit already is kept to the bit: made unit again it can lose the last one.
    let unit = |n: &Vec3| {
        let of = n.length();
        if (of - 1.0).abs() < 1e-15 {
            return Some(*n);
        }
        n.normalized().map(|n| *n)
    };
    let Some(first) = normals.iter().flatten().find_map(unit) else {
        return Vec::new();
    };
    let each = |n: Vec3| unit(&n).unwrap_or(first);
    normals.iter().map(|t| t.map(each)).collect()
}
