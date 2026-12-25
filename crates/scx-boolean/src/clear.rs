// Written for solidcorex. Apache-2.0.
//! The faces that stand clear of a plane face whatever their rims record (PF8400).
//!
//! A record says how far an edge or a vertex may stand from where it is stored, so stage 2 asks
//! for contacts within it. That is an allowance, not a contact. The edge also lies in its faces,
//! and they are no less exact for a loose rim: a post standing 8e-5 off a plate, its corners
//! recorded to 1e-4, stands 8e-5 off it. Taken for a contact, the post's bottom rim was imprinted
//! on the plate while stage 4 read the two planes apart ([`crate::planes::parted`]), and the two
//! sheets inside the rim, 8e-5 apart, were one place to neither: which of them the build kept went
//! by the order of the operands, and one order was refused.
//!
//! So it is decided once, before any contact is made, for each pair of faces of which one has such
//! a record. A face `f` is clear of a plane face `g` where
//! - all of `f`, and all of every face that meets `f` at its rim, is proved farther from `g`'s
//!   plane than the faces' own accuracies reach, on one side of it; and
//! - one of those faces lies wholly within the reach of the records: the sheet beside `g`.
//!
//! Then nothing of the body near `f` comes to `g`: no vertex or edge of `f` meets one of `g`, and
//! stage 4 reads the pair at the faces' own accuracies. The pin comes to the same by drawing in
//! the records of both operands before the Boolean
//! (`operand_tolerances::distinct_parallel_planes`).
//!
//! Why the faces round it: a post sunk 8e-5 into the plate has its bottom as far from the plate's
//! top, but its sides pass through that top, within the record of the rim, and the two do meet
//! there. That pair is read as before, and so is one where nothing is proved. Distances are read
//! off enclosures, never samples ([`span`]).
//!
//! Why a sheet within the records' reach: a block turned against `g` that only comes near it at a
//! loose corner has none, and whether that corner is `g`'s is for the merge to say (#24029): it
//! is read as before. The sheet may be a neighbour of `f`: the sides of the post are clear of the
//! plate too, or its top would be cut along their loose lower edges.
//!
//! The rule names neither operand: a pair is clear if either face is clear of the other.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use crate::contact::{Parts, Touched, walls_at};
use crate::error::BooleanError;
use crate::geom::{Operands, Side};
use crate::reading::Readings;

/// The pairs of faces proved clear of each other (module docs), `a`'s face first.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Clear(BTreeSet<(FaceId, FaceId)>);

impl Clear {
    /// Reads the pairs of `pairs` of which a face has a vertex or an edge recorded past the face's
    /// own accuracy; at any other a contact is within that already.
    ///
    /// perf: a look at each pair's parts; for a pair with such a record and a plane face, a closed
    /// form per face round the other.
    ///
    /// # Errors
    ///
    /// [`Readings::of`]'s, and [`BooleanError::Cancelled`].
    pub(crate) fn of(
        ops: Operands<'_>,
        touched: &Touched,
        pairs: &[(FaceId, FaceId)],
        readings: &mut Readings,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let mut out = BTreeSet::new();
        let mut round: BTreeMap<(Side, FaceId), Vec<FaceId>> = BTreeMap::new();
        for &(fa, fb) in pairs {
            let (Some(pa), Some(pb)) = (touched.parts(Side::A, fa), touched.parts(Side::B, fb))
            else {
                continue;
            };
            if !pa.has_wide() && !pb.has_wide() {
                continue;
            }
            stop.check()?;
            for (side, f, parts, g) in [(Side::A, fa, pa, fb), (Side::B, fb, pb, fa)] {
                let Some(theirs) = ops.of(side.other()).face(g) else {
                    continue;
                };
                let Some((plane, off)) = plane(ops, side.other(), theirs, readings, budget, stop)?
                else {
                    continue;
                };
                let star = round
                    .entry((side, f))
                    .or_insert_with(|| star(ops, side, f, parts));
                if !beyond(ops, side, star, theirs, &plane, off) {
                    continue;
                }
                // every record of the two, as stage 2 asks for their contacts
                let widest = |parts: &Parts| parts.accuracy_by(|_, _| Ok(true));
                let reach = ops.coincidence(widest(pa)?, widest(pb)?);
                let (o, n) = (plane.frame().origin(), plane.frame().z().as_vec());
                let sheet = |&h: &FaceId| {
                    let heights = ops.of(side).face(h).and_then(|h| span(h, o, n));
                    heights.is_some_and(|h| h.iter().all(|h| h.abs() <= reach + off))
                };
                if star.iter().any(sheet) {
                    out.insert((fa, fb));
                    break;
                }
            }
        }
        Ok(Self(out))
    }

    /// Whether the faces `fa` of `a` and `fb` of `b` are clear of each other.
    pub(crate) fn faces(&self, fa: FaceId, fb: FaceId) -> bool {
        self.0.contains(&(fa, fb))
    }

    /// Whether two entities, `side`'s in the faces `mine` and the other's in `theirs`, are proved
    /// apart: each lies in all its own faces, and one of the one's is clear of one of the other's.
    pub(crate) fn part(&self, side: Side, mine: &[FaceId], theirs: &[FaceId]) -> bool {
        mine.iter().any(|&f| {
            theirs.iter().any(|&g| match side {
                Side::A => self.faces(f, g),
                Side::B => self.faces(g, f),
            })
        })
    }

    /// Whether nothing is proved, so that a caller need not look up an entity's faces.
    pub(crate) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// The plane `face` lies in and how far off it the face may be, in mm: its own, or the one its
/// net is read as.
fn plane(
    ops: Operands<'_>,
    side: Side,
    face: Face<'_>,
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Plane, f64)>, BooleanError> {
    if let Surface::Plane(p) = face.surface() {
        return Ok(Some((*p, 0.0)));
    }
    let read = readings.of(ops, side, face, budget, stop)?;
    Ok(read.and_then(|r| match r.surface() {
        Surface::Plane(p) => Some((*p, r.gap)),
        _ => None,
    }))
}

/// The face `f` of `side` and every face at a vertex of its rim.
fn star(ops: Operands<'_>, side: Side, f: FaceId, parts: &Parts) -> Vec<FaceId> {
    let mut faces = vec![f];
    let at = parts.vertices.iter();
    faces.extend(at.flat_map(|&v| walls_at(ops.of(side), v)));
    faces.sort_unstable();
    faces.dedup();
    faces
}

/// Whether each of `side`'s faces `star` is proved farther from `plane`, which `theirs` is within
/// `off` of, than its own accuracy and `theirs`' reach, all on one side of it.
fn beyond(
    ops: Operands<'_>,
    side: Side,
    star: &[FaceId],
    theirs: Face<'_>,
    plane: &Plane,
    off: f64,
) -> bool {
    let (o, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let (mut above, mut below) = (true, true);
    for &f in star {
        let Some(face) = ops.of(side).face(f) else {
            return false;
        };
        // the coincidence holds the rounding of heights read at the operation's size
        let band = ops.coincidence(face.accuracy(), theirs.accuracy()) + off;
        let Some([lo, hi]) = span(face, o, n) else {
            return false;
        };
        above &= lo > band;
        below &= hi < -band;
        if !above && !below {
            return false;
        }
    }
    above || below
}

/// The heights `face` keeps between over the plane through `o` square to the unit `n`:
/// - of a plane face, its rim's, read at its feet on the plane ([`crate::guard::plane_heights`]),
///   or its uv box's corners' where the rim is not of lines and arcs: the height is affine there;
/// - of a cylinder or a cone, its whole turn's between the ends of its uv box: on a ruling the
///   height is affine, and round a circle of radius `r` it swings by `r` times the sine between
///   the axis and `n`;
/// - of a ball or a torus, the whole surface's;
/// - of a net with positive weights, its points': the net lies in their hull.
///
/// `None` for any other face, or one with no box.
fn span(face: Face<'_>, o: Point3, n: Vec3) -> Option<[f64; 2]> {
    let height = |p: Point3| (p - o).dot(n);
    let hull = |points: &mut dyn Iterator<Item = f64>| {
        points.fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], h| {
            [lo.min(h), hi.max(h)]
        })
    };
    // a turned part: its heights along the axis, each with the radius there
    let turned = |axis: Vec3, ends: [(Point3, f64); 2]| {
        let sine = axis.cross(n).length();
        let swings = ends.map(|(c, r)| (height(c), r.abs() * sine));
        hull(&mut swings.into_iter().flat_map(|(h, s)| [h - s, h + s]))
    };
    let found = match face.surface() {
        Surface::Plane(p) => {
            let edges = crate::guard::face_edges(face);
            if let Some(h) = crate::guard::plane_heights(o, n, Some(p), edges) {
                [h.lo, h.hi]
            } else {
                let b = face.uv_box()?;
                let (l, h) = (b.min(), b.max());
                let corners = [(l.x, l.y), (h.x, l.y), (h.x, h.y), (l.x, h.y)];
                hull(
                    &mut corners
                        .into_iter()
                        .map(|(u, v)| height(p.point(Point2::new(u, v)))),
                )
            }
        }
        Surface::Cylinder(c) => {
            let (b, z) = (face.uv_box()?, c.frame().z().as_vec());
            let end = |v: f64| (c.frame().origin() + z * v, c.radius().mm());
            turned(z, [end(b.min().y), end(b.max().y)])
        }
        Surface::Cone(c) => {
            let (b, z) = (face.uv_box()?, c.frame().z().as_vec());
            let end = |v: f64| (c.frame().origin() + z * v, c.radius().mm() + c.slope() * v);
            turned(z, [end(b.min().y), end(b.max().y)])
        }
        Surface::Sphere(s) => {
            let (h, r) = (height(s.frame().origin()), s.radius().mm());
            [h - r, h + r]
        }
        Surface::Torus(t) => {
            let sine = t.frame().z().as_vec().cross(n).length();
            let h = height(t.frame().origin());
            let r = t.major().mm() * sine + t.minor().mm();
            [h - r, h + r]
        }
        Surface::Nurbs(s) => {
            if !s
                .weights()
                .is_none_or(|w| w.points().iter().all(|&w| w > 0.0))
            {
                return None;
            }
            hull(
                &mut s
                    .points()
                    .points()
                    .iter()
                    .map(|&[x, y, z]| height(Point3::new(x, y, z))),
            )
        }
        _ => return None,
    };
    found.iter().all(|h| h.is_finite()).then_some(found)
}
