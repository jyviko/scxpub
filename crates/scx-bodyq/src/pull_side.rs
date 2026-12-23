// Written for solidcorex. Apache-2.0. Ported in idea from solidcore's `query/pull_side.rs`; the
// overhang search and the ruling test are new.
//! Facts about each face of a body against a pull and the plane square to it that the pull
//! starts from (a parting plane): [`pull_side_facts`] and [`faces_on_pull_plane`]; and whether a
//! face's normals turn past an angle from it anywhere ([`normals_past`]). What to do
//! with a face, its name and every draft threshold are the caller's; its surface is
//! [`face_surface`](crate::face_surface)'s.
//!
//! - **Normals.** The proved range of the outward normals' angles to the pull
//!   ([`face_normal_angle`]).
//! - **One plane.** Faces whose planes lie within a tolerance of each other everywhere in the
//!   body's box share the first face of their group, and each lies on that face's plane: never
//!   a chain of near matches (the pin's `plane_groups`).
//! - **Tangent faces.** A cylinder and a plane along its side, a torus and the coaxial cylinder
//!   or the square plane its tube touches, in closed form at the pin's tolerances
//!   ([`SQUARE`], [`TOUCH`]), on the surfaces: such faces need not meet.
//! - **Catches** ([`Catch`]). A bore is told by the side its material lies on. A boss across
//!   the pull faces straight back where the ruling whose normal is against the pull runs on
//!   the trimmed face; the pin tests one station of it.
//! - **Overhang.** A plane that faces back at the parting plane, with material between the two.
//!   The space right under it is air, so any material lower down shows a *floor*: a face
//!   looking up along the pull, above the parting plane and under a piece of the plane. The
//!   pin sends one ray and misses a face only partly over material. Here cells of the face are
//!   paired with cells of the possible floors, widest first. A pair is dropped when proved
//!   apart across the pull, off either trim, or not between the two planes; the middle of a
//!   floor's cell that lies on the floor and under the face is the witness. Every pair dropped
//!   is the proof that nothing is under the face, to the body's coincidence. A search that ends
//!   at neither within [`PAIRS`] is [`Catch::Undecided`].

use core::f64::consts::{FRAC_PI_2, PI};
use std::collections::{BTreeSet, VecDeque};

use scx_brep::{Brep, EdgeId, Entity, Face, FaceId, FaceSide, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, NormalPast, Plane, Surface, SurfaceError, Trim};

use crate::comb::Running;
use crate::error::{BodyqError, BodyqRefusal};
use crate::geom::{ABOVE, coincidence};
use crate::iso_line::iso_pieces;
use crate::range_along::box_along;
use crate::reach::{finite, finite_point, unit3};
use crate::reads::face_normal_angle;

/// The sine of the angle within which a surface is square to the pull or along it (the pin's
/// `SQUARE`), and the least part along the pull of a floor's normal.
const SQUARE: f64 = 1e-6;

/// How near two lengths are for surfaces to touch, relative to the length past 1 mm (the
/// pin's `near`), and one plane's tolerance relative to the body's size past 1 mm.
const TOUCH: f64 = 1e-7;

/// The most pairs of cells one face's overhang search reads for one possible floor.
const PAIRS: usize = 4096;

/// A pull, and the plane square to it that it starts from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pull {
    /// A point on the plane.
    pub origin: Point3,
    /// The pull's direction, the plane's normal; of any length above zero.
    pub direction: Vec3,
    /// How far (mm) from the plane still counts as on it.
    pub on_plane: f64,
}

/// What keeps a face from pulling free.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Catch {
    /// None of the catches below, proved.
    Free,
    /// A plane square to the pull that faces back at the parting plane with material between
    /// the two.
    Overhang {
        /// A point of the face with the floor straight under it.
        at: Point3,
        /// A face under it that looks up along the pull.
        floor: FaceId,
        /// The point of that face under `at`.
        under: Point3,
    },
    /// A cylinder not along the pull with the material outside it: a hole or an inside round.
    Hole,
    /// A cylinder across the pull with the material inside it, whose face runs through the
    /// ruling that faces straight back at the plane.
    FacesBack {
        /// A point of that ruling on the face.
        at: Point3,
    },
    /// An overhang neither found nor ruled out.
    Undecided,
    /// A face this does not look for a catch on: a plane or an outside cylinder at a slant to
    /// the pull, any other surface, or a face with no outward side. Its normals' range is what
    /// is known.
    NotRead,
}

/// A face that another is tangent to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TangentFace {
    /// The face.
    pub face: FaceId,
    /// Whether the two share an edge; else only their surfaces are known to touch.
    pub shares_edge: bool,
}

/// The facts about one face against a pull.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct PullFacts {
    /// The face.
    pub face: FaceId,
    /// The proved range `[lo, hi]` (radians, within `0..=PI`) of the angle between its outward
    /// normals and the pull; `None` where none is proved, or the face has no outward side.
    pub normals: Option<[f64; 2]>,
    /// What keeps it from pulling free.
    pub catch: Catch,
    /// The faces it is tangent to, in the body's order (module docs).
    pub tangent: Vec<TangentFace>,
    /// For a plane, the first face on the same plane, itself when none comes before it.
    pub plane: Option<FaceId>,
    /// A cylinder tangent to two parallel planes on opposite sides of it that it meets along
    /// edges, itself or with the pieces of its surface it meets (a round split at its seam).
    pub full_round: bool,
}

/// A face in the plane a pull starts from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OnPullPlane {
    /// The face.
    pub face: FaceId,
    /// Whether its outward normal looks along the pull (`Some(true)`) or against it; `None`
    /// for a face with material on both sides or neither.
    pub along: Option<bool>,
}

/// Whether a face's outward normals turn more than an angle from a pull.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NormalsPast {
    /// They do about `point`, a point strictly inside the face, and all over a piece of it there.
    Somewhere {
        /// The surface parameters.
        uv: Point2,
        /// The point.
        point: Point3,
    },
    /// Nowhere on the face.
    Nowhere,
    /// Neither is proved ([`NormalPast::Unknown`]), or the face has no outward side.
    Unknown,
}

/// The face's trim, as [`Surface::normal_past_over`] asks it.
struct Sides<'a>(scx_brep::CellSides<'a>);

impl Trim for Sides<'_> {
    fn is_off(&mut self, cell: Extent2d) -> bool {
        self.0.side_of(cell) == Some(UvSide::Outside)
    }
    fn is_inside(&mut self, uv: Point2) -> bool {
        self.0.side_of_point(uv) == Some(UvSide::Inside)
    }
}

/// Whether the outward normals of each of `faces` turn more than `angle` (radians, within
/// `0..=PI`) from `direction` (of any length) anywhere on the trimmed face, in order: the pin's
/// `normals_past` (#36095).
///
/// # Errors
///
/// Refused for a face the body does not have, a direction not finite or of no length, or an
/// `angle` outside a half turn; Exhausted or Cancelled.
pub fn normals_past(
    body: &Brep,
    faces: &[FaceId],
    direction: Vec3,
    angle: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<NormalsPast>, BodyqError> {
    let d = unit3(direction)?;
    if !(0.0..=PI).contains(&finite(angle)?) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
    }
    let of = |id: &FaceId| {
        body.face(*id)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(*id),
            }))
    };
    let faces = faces.iter().map(of).collect::<Result<Vec<_>, _>>()?;
    let mut out = Vec::with_capacity(faces.len());
    for f in faces {
        let (Some(o), Some(uv)) = (outward(f), f.uv_box()) else {
            out.push(NormalsPast::Unknown);
            continue;
        };
        let s = f.surface();
        let found = s
            .normal_past_over(uv, d * o, angle, &mut Sides(f.cell_sides()), budget, stop)
            .map_err(|e| BodyqError::of_surface(e, f.id()))?;
        out.push(match found {
            NormalPast::Somewhere(uv) => NormalsPast::Somewhere {
                uv,
                point: s.point(uv),
            },
            NormalPast::Nowhere => NormalsPast::Nowhere,
            NormalPast::Unknown => NormalsPast::Unknown,
        });
    }
    Ok(out)
}

/// A checked pull: its direction unit.
struct Given {
    origin: Point3,
    p: Vec3,
    on_plane: f64,
}

impl Given {
    fn of(pull: &Pull) -> Result<Self, BodyqError> {
        let on_plane = finite(pull.on_plane)?;
        if on_plane < 0.0 {
            return Err(BodyqError::Refused(BodyqRefusal::Tolerance));
        }
        Ok(Self {
            origin: finite_point(pull.origin)?,
            p: unit3(pull.direction)?,
            on_plane,
        })
    }

    fn height(&self, q: Point3) -> f64 {
        (q - self.origin).dot(self.p)
    }
}

fn along(a: Vec3, p: Vec3) -> bool {
    a.cross(p).length() < SQUARE
}

fn across(a: Vec3, p: Vec3) -> bool {
    a.dot(p).abs() < SQUARE
}

/// `1` where the surface's own normal points out of the face's material, `-1` where into it;
/// `None` with material on both sides or neither.
fn outward(f: Face<'_>) -> Option<f64> {
    let front = f.shell(FaceSide::Front).region().is_solid();
    let back = f.shell(FaceSide::Back).region().is_solid();
    (front != back).then_some(if front { -1.0 } else { 1.0 })
}

/// The facts about each face of `body` against `pull`, in the body's face order (module docs).
///
/// Work: what [`face_normal_angle`] charges for each face, a unit for each pair of cells an
/// overhang search reads, and the pieces of one ruling for each boss across the pull.
///
/// # Errors
///
/// Refused for a pull with no direction, a number not finite or an `on_plane` below zero;
/// Exhausted or Cancelled; those of [`face_normal_angle`] and [`iso_pieces`].
pub fn pull_side_facts(
    body: &Brep,
    pull: &Pull,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<PullFacts>, BodyqError> {
    let pull = Given::of(pull)?;
    let faces: Vec<Face<'_>> = body.faces().collect();
    let mut normals = Vec::with_capacity(faces.len());
    for f in &faces {
        stop.check()?;
        normals.push(match outward(*f) {
            Some(_) => face_normal_angle(body, f.id(), pull.p, budget, stop)?,
            None => None,
        });
    }
    let planes = plane_groups(body, &faces);
    let tangents = tangent_faces(&faces, stop)?;
    let rounds = full_rounds(body, &faces, &tangents);
    let floors = Floors::of(body, &faces, &normals, &pull);
    let mut out = Vec::with_capacity(faces.len());
    let facts = normals.into_iter().zip(planes).zip(tangents).zip(rounds);
    for (f, (((normals, plane), tangent), full_round)) in faces.iter().zip(facts) {
        stop.check()?;
        out.push(PullFacts {
            face: f.id(),
            normals,
            catch: catch(body, *f, &pull, &floors, budget, stop)?,
            tangent,
            plane,
            full_round,
        });
    }
    Ok(out)
}

/// The planar faces of `body` within `pull.on_plane` of the plane `pull` starts from everywhere
/// in the body's box, in the body's face order, with the way each looks.
///
/// # Errors
///
/// Refused as [`pull_side_facts`].
pub fn faces_on_pull_plane(body: &Brep, pull: &Pull) -> Result<Vec<OnPullPlane>, BodyqError> {
    let pull = Given::of(pull)?;
    let Some(bx) = body.bounding_box() else {
        return Ok(Vec::new());
    };
    let start = (pull.origin, pull.p);
    Ok(body
        .faces()
        .filter_map(|f| {
            let Surface::Plane(s) = f.surface() else {
                return None;
            };
            one_plane(plane_of(s), start, pull.on_plane, &bx).then(|| OnPullPlane {
                face: f.id(),
                along: outward(f).map(|o| s.frame().z().dot(pull.p) * o > 0.0),
            })
        })
        .collect())
}

fn plane_of(s: &Plane) -> (Point3, Vec3) {
    (s.frame().origin(), s.frame().z().as_vec())
}

/// Whether two planes (a point and a unit normal each, either way round) are within `tol` of
/// each other everywhere in `bx`: the difference of the heights over them is linear, so it is
/// largest at a corner of the box. The rounding of a corner's heights, which grows with the
/// distance from the plane's point, counts against it (the pin's `same_surface` on planes).
fn one_plane(a: (Point3, Vec3), b: (Point3, Vec3), tol: f64, bx: &Extent3d) -> bool {
    if a == b {
        return true;
    }
    let turn = if a.1.dot(b.1) < 0.0 { -1.0 } else { 1.0 };
    let (lo, hi) = (bx.min(), bx.max());
    [lo.x, hi.x].into_iter().all(|x| {
        [lo.y, hi.y].into_iter().all(|y| {
            [lo.z, hi.z].into_iter().all(|z| {
                let c = Point3::new(x, y, z);
                let (u, v) = (c - a.0, c - b.0);
                let rounding = gamma(8) * (u.length() + v.length());
                (u.dot(a.1) - v.dot(b.1) * turn).abs() + rounding <= tol
            })
        })
    })
}

/// For each planar face, the first face of its group (module docs).
fn plane_groups(body: &Brep, faces: &[Face<'_>]) -> Vec<Option<FaceId>> {
    let Some(bx) = body.bounding_box() else {
        return vec![None; faces.len()];
    };
    let plane = |f: &Face<'_>| match f.surface() {
        Surface::Plane(s) => Some(plane_of(s)),
        _ => None,
    };
    let planes: Vec<_> = faces.iter().map(plane).collect();
    let tol = TOUCH * bx.size().length().max(1.0);
    grouped(&planes, tol, &bx)
        .into_iter()
        .map(|g| Some(faces.get(g?)?.id()))
        .collect()
}

/// For each plane, the first of its group: the first that starts one and lies within `tol` of
/// it all over `bx`.
fn grouped(planes: &[Option<(Point3, Vec3)>], tol: f64, bx: &Extent3d) -> Vec<Option<usize>> {
    let mut firsts: Vec<(usize, (Point3, Vec3))> = Vec::new();
    planes
        .iter()
        .enumerate()
        .map(|(k, own)| {
            let own = (*own)?;
            let first = firsts.iter().find(|(_, q)| one_plane(own, *q, tol, bx));
            if let Some((g, _)) = first {
                return Some(*g);
            }
            firsts.push((k, own));
            Some(k)
        })
        .collect()
}

fn near(d: f64, r: f64) -> bool {
    (d - r).abs() < TOUCH * r.abs().max(1.0)
}

/// Whether two surfaces are tangent, of the pairs the module names.
fn tangent(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Cylinder(c), Surface::Plane(s)) | (Surface::Plane(s), Surface::Cylinder(c)) => {
            let (q, n) = plane_of(s);
            let f = c.frame();
            across(f.z().as_vec(), n) && near((f.origin() - q).dot(n).abs(), c.radius().mm())
        }
        (Surface::Torus(t), Surface::Cylinder(c)) | (Surface::Cylinder(c), Surface::Torus(t)) => {
            let axis = t.frame().z().as_vec();
            let off = c.frame().origin() - t.frame().origin();
            let major = t.major().mm();
            along(c.frame().z().as_vec(), axis)
                && (off - axis * off.dot(axis)).length() < TOUCH * major.max(1.0)
                && near((major - c.radius().mm()).abs(), t.minor().mm())
        }
        (Surface::Torus(t), Surface::Plane(s)) | (Surface::Plane(s), Surface::Torus(t)) => {
            let (q, n) = plane_of(s);
            let axis = t.frame().z().as_vec();
            along(n, axis) && near((q - t.frame().origin()).dot(axis).abs(), t.minor().mm())
        }
        _ => false,
    }
}

fn edges_of(f: Face<'_>) -> BTreeSet<EdgeId> {
    f.uses().map(|u| u.edge().id()).collect()
}

/// The faces each face is tangent to.
fn tangent_faces(faces: &[Face<'_>], stop: &Stop) -> Result<Vec<Vec<TangentFace>>, BodyqError> {
    let kind = |f: &&Face<'_>| {
        matches!(
            f.surface(),
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Torus(_)
        )
    };
    let read: Vec<&Face<'_>> = faces.iter().filter(kind).collect();
    let mut out = Vec::with_capacity(faces.len());
    for f in faces {
        stop.check()?;
        let mut found = Vec::new();
        let mut mine = None;
        for g in &read {
            if g.id() != f.id() && tangent(f.surface(), g.surface()) {
                let mine = mine.get_or_insert_with(|| edges_of(*f));
                found.push(TangentFace {
                    face: g.id(),
                    shares_edge: g.uses().any(|u| mine.contains(&u.edge().id())),
                });
            }
        }
        out.push(found);
    }
    Ok(out)
}

/// Whether each face is a full-round end ([`PullFacts::full_round`]).
fn full_rounds(body: &Brep, faces: &[Face<'_>], tangents: &[Vec<TangentFace>]) -> Vec<bool> {
    let tol = body
        .bounding_box()
        .map_or(TOUCH, |bx| TOUCH * bx.size().length().max(1.0));
    // the unit normal of each plane a face meets along an edge and is tangent to, turned away
    // from the axis of `c`
    let met = |c: &Cylinder, t: &[TangentFace]| -> Vec<Vec3> {
        t.iter()
            .filter(|t| t.shares_edge)
            .filter_map(|t| match body.face(t.face)?.surface() {
                Surface::Plane(s) => {
                    let (q, n) = plane_of(s);
                    let side = (q - c.frame().origin()).dot(n);
                    Some(n * side.signum())
                }
                _ => None,
            })
            .collect()
    };
    faces
        .iter()
        .zip(tangents)
        .map(|(f, own)| {
            let Surface::Cylinder(c) = f.surface() else {
                return false;
            };
            let mut planes = met(c, own);
            if planes.is_empty() {
                return false;
            }
            let mine = edges_of(*f);
            for (g, theirs) in faces.iter().zip(tangents) {
                if let Surface::Cylinder(d) = g.surface()
                    && g.id() != f.id()
                    && one_cylinder(c, d, tol)
                    && g.uses().any(|u| mine.contains(&u.edge().id()))
                {
                    planes.extend(met(c, theirs));
                }
            }
            // parallel planes on opposite sides look opposite ways from the axis
            planes.iter().enumerate().any(|(i, a)| {
                let rest = planes.iter().skip(i + 1);
                rest.into_iter().any(|b| along(*a, *b) && a.dot(*b) < 0.0)
            })
        })
        .collect()
}

/// Whether two cylinders that share an edge are one, within `tol`.
fn one_cylinder(a: &Cylinder, b: &Cylinder, tol: f64) -> bool {
    let (za, zb) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let off = b.frame().origin() - a.frame().origin();
    along(za, zb)
        && (a.radius().mm() - b.radius().mm()).abs() <= tol
        && off.cross(za).length() <= tol
}

/// What keeps `f` from pulling free.
fn catch(
    body: &Brep,
    f: Face<'_>,
    pull: &Given,
    floors: &Floors<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Catch, BodyqError> {
    let Some(out) = outward(f) else {
        return Ok(Catch::NotRead);
    };
    match f.surface() {
        Surface::Plane(s) => {
            let n = s.frame().z().as_vec() * out;
            if across(n, pull.p) {
                return Ok(Catch::Free);
            }
            if !along(n, pull.p) {
                return Ok(Catch::NotRead);
            }
            if n.dot(pull.p) > 0.0 {
                return Ok(Catch::Free);
            }
            floors.under(body, f, s, pull, budget, stop)
        }
        Surface::Cylinder(c) => {
            let axis = c.frame().z().as_vec();
            if along(axis, pull.p) {
                Ok(Catch::Free)
            } else if out * c.sense().sign() < 0.0 {
                Ok(Catch::Hole)
            } else if across(axis, pull.p) {
                faces_back(body, f, c, pull, budget, stop)
            } else {
                Ok(Catch::NotRead)
            }
        }
        _ => Ok(Catch::NotRead),
    }
}

/// Whether the ruling of the outside cylinder `c`, across the pull, whose normal is against the
/// pull runs on face `f`.
fn faces_back(
    body: &Brep,
    f: Face<'_>,
    c: &Cylinder,
    pull: &Given,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Catch, BodyqError> {
    let Some(uv) = f.uv_extent() else {
        return Ok(Catch::Undecided);
    };
    let (lo, hi) = (uv.min().x, uv.max().x);
    let (x, y) = (c.frame().x().dot(pull.p), c.frame().y().dot(pull.p));
    let turn = c.arcs().length();
    // `u` is a length: a ruling within coincidence of the face's end is on it
    let near = coincidence(body, f.accuracy());
    let u = c.arcs().of_direction(-x, -y);
    let u = u + ((lo - near - u) / turn).ceil() * turn;
    if u > hi + near {
        return Ok(Catch::Free);
    }
    let u = u.clamp(lo, hi);
    let pieces = iso_pieces(body, f.id(), Running::V, u, budget, stop)?;
    let widest = pieces
        .iter()
        .map(|p| p.span)
        .max_by(|a, b| a.length().total_cmp(&b.length()));
    Ok(match widest {
        Some(span) if span.length() > near => Catch::FacesBack {
            at: c.point(Point2::new(u, span.mid())),
        },
        _ => Catch::Free,
    })
}

/// Ranges across the pull (two square directions) and along it.
type Ranges = [Ivl; 3];

/// A face that may look up along the pull somewhere above the parting plane.
struct Floor<'a> {
    face: Face<'a>,
    uv: Option<Extent2d>,
    ranges: Ranges,
}

/// The possible floors of a body for a pull.
struct Floors<'a> {
    /// Two directions square to the pull and the pull.
    axes: [Vec3; 3],
    floors: Vec<Floor<'a>>,
}

/// Two boxed ranges overlap by more than `tol`.
fn meet(a: Ivl, b: Ivl, tol: f64) -> bool {
    a.hi.min(b.hi) - a.lo.max(b.lo) > tol
}

/// Whether a floor's ranges reach under a face's by more than `near` every way.
fn may_meet(face: &Ranges, floor: &Ranges, near: f64) -> bool {
    meet(face[0], floor[0], near)
        && meet(face[1], floor[1], near)
        && floor[2].lo < face[2].hi - near
}

/// What is known of a pair of cells.
enum Pair {
    /// Nothing of the floor's cell is under the face's.
    Apart,
    /// A point of the floor, and the face's point over it.
    Found(Point3, Point3),
    /// Neither yet.
    Open,
}

impl<'a> Floors<'a> {
    fn of(body: &Brep, faces: &[Face<'a>], normals: &[Option<[f64; 2]>], pull: &Given) -> Self {
        // a wall's normal, when the body has one, lines the ranges up with its sides
        let wall = faces.iter().find_map(|f| match f.surface() {
            Surface::Plane(s) => Some(s.frame().z().as_vec()).filter(|n| across(*n, pull.p)),
            _ => None,
        });
        let x = wall.unwrap_or_else(|| {
            let q = pull.p;
            let least = q.x.abs().min(q.y.abs()).min(q.z.abs());
            if q.x.abs() <= least {
                q.cross(Vec3::X)
            } else if q.y.abs() <= least {
                q.cross(Vec3::Y)
            } else {
                q.cross(Vec3::Z)
            }
        });
        let x = x * (1.0 / x.length());
        let axes = [x, pull.p.cross(x), pull.p];
        let above = pull.origin.to_vec().dot(pull.p) + pull.on_plane;
        let floors = faces
            .iter()
            .zip(normals)
            // a sheet's face bounds no material
            .filter(|(f, _)| outward(**f).is_some())
            // a face with every normal square to the pull or back from it is no floor
            .filter(|(_, n)| n.is_none_or(|[lo, _]| lo < FRAC_PI_2 - SQUARE))
            .map(|(f, _)| {
                let bx = f.bounding_box().or_else(|| body.bounding_box());
                let boxed = |d| bx.map_or_else(Ivl::whole, |bx| box_along(bx, d));
                Floor {
                    face: *f,
                    uv: f.uv_extent(),
                    ranges: axes.map(boxed),
                }
            })
            .filter(|f| f.ranges[2].hi > above)
            .collect();
        Self { axes, floors }
    }

    /// Whether plane `s` of face `f`, which faces back along the pull, is over a floor.
    fn under(
        &self,
        body: &Brep,
        f: Face<'_>,
        s: &Plane,
        pull: &Given,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Catch, BodyqError> {
        let level = pull.height(s.frame().origin());
        if level <= pull.on_plane {
            return Ok(Catch::Free);
        }
        let Some(uv) = f.uv_extent() else {
            return Ok(Catch::Undecided);
        };
        let near = coincidence(body, f.accuracy());
        let mine = self.cell(f, uv, None);
        let mut undecided = false;
        for floor in &self.floors {
            if floor.face.id() == f.id() || !may_meet(&mine, &floor.ranges, near) {
                continue;
            }
            let Some(their) = floor.uv else {
                undecided = true;
                continue;
            };
            let mut todo = VecDeque::from([(uv, their)]);
            let mut read = 0;
            while let Some((a, b)) = todo.pop_front() {
                stop.check()?;
                budget.charge(1)?;
                read += 1;
                if read > PAIRS {
                    undecided = true;
                    break;
                }
                match self.pair((f, s, a), (floor, b), pull, near, budget, stop)? {
                    Pair::Apart => {}
                    Pair::Found(under, at) => {
                        return Ok(Catch::Overhang {
                            at,
                            floor: floor.face.id(),
                            under,
                        });
                    }
                    Pair::Open => {
                        // the wider of the two cells is quartered
                        let size = |r: &Ranges| (r[0].hi - r[0].lo).max(r[1].hi - r[1].lo);
                        let wide = size(&self.cell(f, a, None));
                        let theirs = size(&self.cell(floor.face, b, Some(&floor.ranges)));
                        if wide > theirs {
                            todo.extend(quarters(a).map(|a| (a, b)));
                        } else {
                            todo.extend(quarters(b).map(|b| (a, b)));
                        }
                    }
                }
            }
        }
        Ok(if undecided {
            Catch::Undecided
        } else {
            Catch::Free
        })
    }

    /// The ranges of `f`'s surface over `uv`, met with `whole`, the face's own.
    fn cell(&self, f: Face<'_>, uv: Extent2d, whole: Option<&Ranges>) -> Ranges {
        let mut out = self
            .axes
            .map(|d| f.surface().range_along(d, uv).unwrap_or_else(Ivl::whole));
        for (r, w) in out.iter_mut().zip(whole.into_iter().flatten()) {
            if w.lo <= r.hi && r.lo <= w.hi {
                *r = Ivl::new(r.lo.max(w.lo), r.hi.min(w.hi));
            }
        }
        out
    }

    /// The cell `a` of face `f` on plane `s` against the cell `b` of `floor`.
    fn pair(
        &self,
        (f, s, a): (Face<'_>, &Plane, Extent2d),
        (floor, b): (&Floor<'_>, Extent2d),
        pull: &Given,
        near: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Pair, BodyqError> {
        let g = floor.face;
        let theirs = self.cell(g, b, Some(&floor.ranges));
        let base = pull.origin.to_vec().dot(pull.p) + pull.on_plane;
        if !may_meet(&self.cell(f, a, None), &theirs, near)
            || theirs[2].hi <= base
            || f.side_of_cell(a) == Some(UvSide::Outside)
            || g.side_of_cell(b) == Some(UvSide::Outside)
        {
            return Ok(Pair::Apart);
        }
        let Some(out) = outward(g) else {
            return Ok(Pair::Apart);
        };
        let q = b.mid();
        if g.contains_uv(q) == Some(UvSide::Inside)
            && let Some(n) = g.surface().normal(q, ABOVE)
            && n.dot(pull.p) * out > SQUARE
        {
            let p = g.surface().point(q);
            let frame = s.frame();
            let rise = (frame.origin() - p).dot(pull.p);
            let at = p + pull.p * rise;
            let off = at - frame.origin();
            let uv = Point2::new(off.dot(frame.x().as_vec()), off.dot(frame.y().as_vec()));
            if rise > near
                && pull.height(p) > pull.on_plane
                && f.contains_uv(uv) == Some(UvSide::Inside)
            {
                return Ok(Pair::Found(p, at));
            }
        }
        // a curved floor's cell may look back from the pull all over
        if !matches!(g.surface(), Surface::Plane(_)) {
            let looks = g
                .surface()
                .normal_angle_over(b, pull.p * out, &mut |_| false, budget, stop)
                .map_err(|e: SurfaceError| BodyqError::of_surface(e, g.id()))?;
            if looks.is_some_and(|[lo, _]| lo >= FRAC_PI_2 - SQUARE) {
                return Ok(Pair::Apart);
            }
        }
        Ok(Pair::Open)
    }
}

/// The four quarters of `r`.
fn quarters(r: Extent2d) -> impl Iterator<Item = Extent2d> {
    let (lo, hi, m) = (r.min(), r.max(), r.mid());
    [
        (lo.x, lo.y, m.x, m.y),
        (m.x, lo.y, hi.x, m.y),
        (lo.x, m.y, m.x, hi.y),
        (m.x, m.y, hi.x, hi.y),
    ]
    .into_iter()
    .filter_map(|(a, b, c, d)| Extent2d::from_bounds(a, b, c, d))
}

#[cfg(test)]
#[path = "pull_side_tests.rs"]
mod tests;
