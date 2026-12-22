// Written for solidcorex. Apache-2.0.
//! Films a Boolean leaves out as thinner than the resolution (PF2783; the 12-10
//! sub-resolution ruling (a), (d)): a coincident pair of stage 4 is two faces within
//! coincidence of each other over a patch, built as one place. Where their surfaces stand
//! apart there (blocks a hair apart; a tool whose top lies a hair under the plate's,
//! `PF1647`), the cell between them is a film no thicker than the resolution. Where the cells
//! either side of the film are of one kind and the film of the other, the result has no face
//! there: a wall between two voids is opened ([`Removal::Opened`]) or a gap between two
//! solids closed ([`Removal::Closed`]). Each such pair is found here, with its area, so the
//! result can name the faces left out and record the bound the film puts on its volume
//! ([`scx_brep::Brep::removed`]).
//!
//! A film whose cells beside it differ in kind is not left out: the result's face moves by
//! the film's thickness, within the resolution, and nothing is removed. One between two
//! cells of its own kind is no feature.

use scx_brep::op::Removal;
use scx_brep::{Brep, EdgeShape, Face, FaceId, LinePiece};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::SharedRegion;
use scx_surface::Surface;

use crate::cells::{Labels, Membership, Rule, pick};
use crate::classify::{Class, material_back};
use crate::error::{BooleanDefect, BooleanError};
use crate::faceface::{Coincidence, FaceFace, Section};
use crate::geom::{Operands, Side, surface_foot};
use crate::guard::{feet_rounding, slab};

/// A coincident pair whose film the selection leaves out.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Film {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// How the result leaves it out.
    pub(crate) how: Removal,
    /// An upper bound on its area, in mm²: of the pair's shared region on `a`'s surface.
    pub(crate) area: f64,
    /// Where `a`'s face is planar and the film is left out this way on one side of the
    /// surfaces' crossing only (read at the points asked, by the sign of `b`'s offset along
    /// `a`'s normal): the direction from `a`'s plane toward `b`'s on that side. The film lies
    /// there alone (PF3261, PF3262: a cap's band about its shallow crossing with a face).
    pub(crate) toward: Option<Vec3>,
}

/// A dent the selection leaves unmade where two faces cross within coincidence (PF3875): the
/// cap of a tool dipping a hair under a face's plane, its lump past the plane thinner than the
/// resolution, is not cut from the result (the build reads the pair as one place), though the
/// cells beside the lump differ in kind (a void lump between a void and a solid cell). The
/// surfaces cross under the patch (the offset reads both signs), so the lump is a wedge, no
/// face moved as a whole; where the surfaces stay on one side the film is a face that moved
/// within the resolution, which is not a feature and is not read here.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Dent {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// An upper bound on the pair's area, in mm².
    pub(crate) area: f64,
    /// For `b`'s surface at or past `a`'s along `a`'s normal (`s >= 0`), then behind it: the
    /// operand whose surface bounds the exact solid there, where a dent is read.
    pub(crate) owner: [Option<Side>; 2],
    /// Where `a`'s face is planar, its normal: the direction from `a`'s surface toward `b`'s
    /// where `s >= 0`.
    pub(crate) normal: Option<Vec3>,
}

/// A pair stage 4 did not find coincident whose faces classification still read as one
/// place: a piece of one operand's face, bounded by no section, lying on a face of the
/// other within coincidence ([`crate::classify::Classes::lying`]; a tool top tilted a hair
/// under the plate's, `PF2740`'s film). Asked at its piece's vertices, which lie on the
/// piece's surface; `area` bounds the piece's. A pair may have several pieces, on either
/// side: [`films`] reads them as one film.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Lone {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// Whether the piece is of `a`'s face (else `b`'s).
    pub(crate) of_a: bool,
    /// The piece's vertices.
    pub(crate) at: Vec<Point3>,
    /// An upper bound on the piece's area ([`area_over`] of its uv box).
    pub(crate) area: f64,
}

/// Every pair of faces read as one place whose film the selection under `rule` leaves
/// out: the coincident pairs of `ff`, in pair order, then the `lone` pairs not among them
/// (one entry per pair and way of leaving out: a film whose surfaces cross under the patch
/// can be opened on one side of the crossing and closed on the other).
///
/// The cells either side of the film and in it are read first for each way `b`'s surface
/// could stand from `a`'s, and for a lone pair each way the normals could face: a pair
/// where no way leaves a film out takes no foot. Else the surfaces' offset is read along
/// `a`'s normal at the corners and the centroid of each polygon a coincident pair shares
/// (where two planes stand furthest apart and nearest), at each point of a region given by
/// points, and at a lone piece's vertices; an offset within the feet's rounding (or a read
/// net's film) is one place there. Two faces on one surface stand apart nowhere: not asked.
///
/// Its work is nothing for a pair whose film would not be left out either way (nor a dent
/// read, PF3875); else one
/// foot on `b`'s face per point asked, and on `a`'s for a lone piece's vertex (a projection
/// for a plane).
///
/// # Errors
///
/// The feet's errors.
pub(crate) fn films(
    ops: Operands<'_>,
    ff: &FaceFace,
    lone: &[Lone],
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Film>, Vec<Dent>), BooleanError> {
    let mut out: Vec<Film> = Vec::new();
    let mut dents: Vec<Dent> = Vec::new();
    let paired: Vec<[FaceId; 2]> = ff.coincident.iter().map(|c| c.faces).collect();
    let asks = ff
        .coincident
        .iter()
        .map(|c| Ask {
            faces: c.faces,
            same: Some(c.same),
            film: c.film,
            at: asked(c).into_iter().map(|uv| (Some(uv), None)).collect(),
            area: Area::Shared(c),
        })
        .chain(lone_asks(lone, &paired));
    for ask in asks {
        stop.check()?;
        let [fa, fb] = ask.faces;
        if out.iter().any(|f| f.faces == ask.faces) {
            continue;
        }
        let defect = || BooleanError::Defect(BooleanDefect::Build);
        let (face_a, face_b) = (
            ops.a.face(fa).ok_or_else(defect)?,
            ops.b.face(fb).ok_or_else(defect)?,
        );
        if face_a.surface() == face_b.surface() {
            continue;
        }
        let cells = labels.face_cells(ops.a, fa)?;
        let b_back = material_back(ops.b, fb)?;
        let how = |s: f64, toward: bool| {
            let [below, between, above] = slab(labels, cells, b_back, s, toward);
            let solid = |m| (rule.solid)(m);
            match (solid(below), solid(between), solid(above)) {
                (false, true, false) => Some(Removal::Opened),
                (true, false, true) => Some(Removal::Closed),
                _ => None,
            }
        };
        let towards: &[bool] = match ask.same {
            Some(true) => &[true],
            Some(false) => &[false],
            None => &[true, false],
        };
        // PF3875: the cell between void, one cell beside it solid: the solid's side, as which of
        // the two surfaces bounds it (the cell below `a`'s and `b`'s lower surface, or above
        // the upper).
        let dent = |s: f64, toward: bool| {
            let [below, between, above] = slab(labels, cells, b_back, s, toward);
            let solid = |m| (rule.solid)(m);
            (!solid(between) && solid(below) != solid(above)).then(|| {
                // `a`'s surface at 0 and `b`'s at `s`: the lower is `b`'s where `s < 0`.
                if solid(below) == (s < 0.0) {
                    Side::B
                } else {
                    Side::A
                }
            })
        };
        if [1.0, -1.0].into_iter().all(|s| {
            towards
                .iter()
                .all(|&t| how(s, t).is_none() && dent(s, t).is_none())
        }) {
            continue;
        }
        // perf: one foot on `b`'s face per point asked (and on `a`'s for a lone piece), only
        // where the selection would leave a film or a dent out one way or the other (PF2783,
        // PF3875).
        let mut ways: [Option<Removal>; 2] = [None, None];
        let mut owner: [Option<Side>; 2] = [None, None];
        let mut crossing = [false; 2];
        for (uv, p) in ask.at {
            let p = match (uv, p) {
                (_, Some(p)) => p,
                (Some(uv), None) => face_a.surface().point(uv),
                (None, None) => continue,
            };
            let Some((s, toward)) = offset(face_a, face_b, uv, p, budget, stop)? else {
                continue;
            };
            if s.abs() <= ask.film + feet_rounding([face_a, face_b], p) {
                continue;
            }
            let i = usize::from(s < 0.0);
            if let Some(slot) = ways.get_mut(i) {
                *slot = slot.or(how(s, toward));
            }
            if let (Some(slot), Some(c)) = (owner.get_mut(i), crossing.get_mut(i)) {
                *c = true;
                *slot = slot.or(dent(s, toward));
            }
        }
        let area = match ask.area {
            Area::Shared(c) => area(c, face_a),
            Area::Bound(a) => a,
        };
        let normal = match face_a.surface() {
            Surface::Plane(pl) => Some(pl.frame().z().as_vec()),
            _ => None,
        };
        // PF3875: read where the surfaces cross under the patch (the offset is read on both
        // sides of `a`'s surface).
        if crossing == [true; 2] && owner.iter().any(Option::is_some) {
            dents.push(Dent {
                faces: ask.faces,
                area,
                owner,
                normal,
            });
        }
        let mut found = ways.into_iter().flatten().peekable();
        if found.peek().is_none() {
            continue;
        }
        let mut seen: Vec<Removal> = Vec::new();
        for how in found {
            if !seen.contains(&how) {
                seen.push(how);
                // `ways[0]` was read where `b` stands above `a` (`s >= 0`), `ways[1]` below.
                let toward = match ways.map(|w| w == Some(how)) {
                    [true, false] => normal,
                    [false, true] => normal.map(|n| -n),
                    _ => None,
                };
                out.push(Film {
                    faces: ask.faces,
                    how,
                    area,
                    toward,
                });
            }
        }
    }
    Ok((out, dents))
}

/// The pairs of `lone` pieces not among the coincident pairs `paired`, each asked once: at all
/// its pieces' vertices, its area bounded by the larger of its two sides' pieces' areas
/// summed (the film lies under the pieces of each side; PF2887: an opened bore's two pieces
/// either side of its seam under one piece of a hole's end).
fn lone_asks<'f>(lone: &[Lone], paired: &[[FaceId; 2]]) -> Vec<Ask<'f>> {
    let mut asks: Vec<(Ask<'f>, [f64; 2])> = Vec::new();
    for l in lone.iter().filter(|l| !paired.contains(&l.faces)) {
        let at = l.at.iter().map(|&p| (None, Some(p)));
        let i = usize::from(!l.of_a);
        if let Some((ask, sums)) = asks.iter_mut().find(|(a, _)| a.faces == l.faces) {
            ask.at.extend(at);
            if let Some(s) = sums.get_mut(i) {
                *s += l.area;
            }
            continue;
        }
        let mut sums = [0.0; 2];
        if let Some(s) = sums.get_mut(i) {
            *s = l.area;
        }
        let ask = Ask {
            faces: l.faces,
            same: None,
            film: 0.0,
            at: at.collect(),
            area: Area::Bound(0.0),
        };
        asks.push((ask, sums));
    }
    asks.into_iter()
        .map(|(mut ask, [a, b])| {
            ask.area = Area::Bound(a.max(b));
            ask
        })
        .collect()
}

/// One pair [`films`] asks: its faces, whether stage 4 found their normals with each other
/// (`None` for a lone pair: either), a read net's film, the points (in `a`'s uv, or in space)
/// and where its area comes from.
struct Ask<'f> {
    faces: [FaceId; 2],
    same: Option<bool>,
    film: f64,
    at: Vec<(Option<Point2>, Option<Point3>)>,
    area: Area<'f>,
}

/// Where an [`Ask`]'s area comes from.
enum Area<'f> {
    /// A coincident pair's shared polygons ([`area`]).
    Shared(&'f Coincidence),
    /// A bound already found.
    Bound(f64),
}

/// Where a pair is asked, in `a`'s uv: each shared polygon's corners and centroid, and each
/// point of a region given by points.
fn asked(c: &Coincidence) -> Vec<Point2> {
    let mut at = Vec::new();
    for r in &c.shared {
        match r {
            SharedRegion::Polygon(o) => {
                at.extend(scx_ssi::analytic::centroid(&o.on_a));
                at.extend(o.on_a.iter().copied());
            }
            SharedRegion::InBothFaces(points) => at.extend(points.iter().map(|[a, _]| *a)),
        }
    }
    at
}

/// `b`'s surface's offset from `a`'s near `p`, along `a`'s normal at its foot there, and
/// whether `b`'s normal at its foot is with `a`'s. `uv` is `p`'s on `a`'s surface where `p`
/// lies on it (else `a`'s foot is taken). A plane's foot is read exactly (a projection);
/// any other surface's through its foot. `None` where a normal is not defined (a cone's
/// apex).
fn offset(
    face_a: Face<'_>,
    face_b: Face<'_>,
    uv: Option<Point2>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, bool)>, BooleanError> {
    let foot = |face: Face<'_>,
                side: Side,
                budget: &mut Budget|
     -> Result<Option<(Point3, Vec3)>, BooleanError> {
        if let Surface::Plane(pl) = face.surface() {
            let n = pl.frame().z().as_vec();
            return Ok(Some((p - n * (p - pl.frame().origin()).dot(n), n)));
        }
        let (uv, at) = if let (Side::A, Some(uv)) = (side, uv) {
            (uv, p)
        } else {
            let (uv, at, _) = surface_foot(face, side, p, budget, stop)?;
            (uv, at)
        };
        Ok(face
            .surface()
            .normal(uv, [Approach::Above; 2])
            .map(|n| (at, n.as_vec())))
    };
    let (Some((at_a, na)), Some((at_b, nb))) = (
        foot(face_a, Side::A, budget)?,
        foot(face_b, Side::B, budget)?,
    ) else {
        return Ok(None);
    };
    Ok(Some(((at_b - at_a).dot(na), na.dot(nb) > 0.0)))
}

/// An upper bound on the area of what the pair shares, on `a`'s surface: each polygon's
/// area in uv (the shoelace sum, rounded up) times the largest area element `|S_u x S_v|`
/// over its uv box ([`Surface::normal_over`], certified). A region given by points, or a
/// polygon whose area element cannot be enclosed, counts the whole of `a`'s face over its uv
/// box the same way; failing that the result is infinite (no bound is claimed).
fn area(c: &Coincidence, face_a: Face<'_>) -> f64 {
    let surface = face_a.surface();
    let face_bound = || {
        face_a
            .uv_box()
            .map_or(f64::INFINITY, |b| area_over(surface, b))
    };
    let mut total = 0.0;
    for r in &c.shared {
        let piece = match r {
            SharedRegion::Polygon(o) => Extent2d::hull(o.on_a.iter().copied())
                .and_then(|b| element(surface, b))
                .map(|e| e * shoelace(&o.on_a)),
            SharedRegion::InBothFaces(_) => None,
        };
        match piece {
            Some(a) => total += a,
            None => return face_bound(),
        }
    }
    total * (1.0 + gamma(4))
}

/// An upper bound on the area of `surface` over the uv box `b`: the box's area times the
/// largest area element over it ([`Surface::normal_over`], certified); infinite where that
/// cannot be enclosed (no bound is claimed).
pub(crate) fn area_over(surface: &Surface, b: Extent2d) -> f64 {
    element(surface, b).map_or(f64::INFINITY, |e| {
        e * b.x_interval().length() * b.y_interval().length() * (1.0 + gamma(4))
    })
}

/// The cells a side of the uv box is cut into by [`area_over_cells`]: a bound on the work
/// (`CELLS^2` normal enclosures), not a tolerance; the sum is a proved upper bound for any
/// count.
const CELLS: usize = 16;

/// An upper bound on the area of `surface` over the uv box `b`, tighter than [`area_over`]:
/// the box cut into [`CELLS`] by [`CELLS`] cells, each bounded by [`area_over`], the sum
/// rounded up; never more than [`area_over`] of the whole box. One enclosure of the area
/// element over a whole face's box takes the element's largest value anywhere on it, and
/// the interval arithmetic widens it further where the surface is turned away from the axes
/// (rod-review-5 (d): a round thread's wall, `43.5` mm^2, bounded `420.9` in the plain frame
/// and `1213` turned; PF3409). Infinite where an element cannot be enclosed.
///
/// perf: `CELLS^2` normal enclosures of the surface, besides the whole box's one; a plane
/// takes the whole box's one alone (its area element is the same everywhere, so the cells
/// add nothing; PF3679, about 3.6M instructions a record on a box's faces).
pub(crate) fn area_over_cells(surface: &Surface, b: Extent2d) -> f64 {
    let whole = area_over(surface, b);
    if matches!(surface, Surface::Plane(_)) {
        return whole;
    }
    let (x, y) = (b.x_interval(), b.y_interval());
    // The cells share their computed sides, so they cover the box whatever the rounding.
    #[expect(clippy::cast_precision_loss, reason = "a small count")]
    let at = |e: Extent1d, i: usize| {
        if i == CELLS {
            e.max()
        } else {
            e.min() + e.length() * (i as f64) / (CELLS as f64)
        }
    };
    let mut total = 0.0;
    for i in 0..CELLS {
        for j in 0..CELLS {
            let Some(cell) = Extent2d::from_corners(
                Point2::new(at(x, i), at(y, j)),
                Point2::new(at(x, i + 1), at(y, j + 1)),
            ) else {
                return whole;
            };
            total += area_over(surface, cell);
        }
    }
    (total * (1.0 + gamma(CELLS * CELLS))).min(whole)
}

/// The largest area element `|S_u x S_v|` of `surface` over the uv box `b`, rounded up.
fn element(surface: &Surface, b: Extent2d) -> Option<f64> {
    surface.normal_over(b).map(|n| {
        let (x, y, z) = (n.x.mag(), n.y.mag(), n.z.mag());
        (x * x + y * y + z * z).sqrt() * (1.0 + gamma(8))
    })
}

/// The area of the polygon `poly`, its sign dropped, rounded up: the shoelace sum about its
/// first corner, with every term's rounding added.
fn shoelace(poly: &[Point2]) -> f64 {
    let (n, Some(&o)) = (poly.len(), poly.first()) else {
        return 0.0;
    };
    let (mut twice, mut size) = (0.0_f64, 0.0_f64);
    for i in 0..n {
        let (Some(p), Some(q)) = (poly.get(i), poly.get((i + 1) % n)) else {
            continue;
        };
        let t = (p.x - o.x) * (q.y - o.y) - (q.x - o.x) * (p.y - o.y);
        twice += t;
        size += t.abs();
    }
    0.5 * (twice.abs() + gamma(n + 4) * size)
}

/// Which copy of a strip ([`crate::classify::Classes::strips`]) stands for it, and what the
/// result leaves out there (PF3958).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct StripCopy {
    /// `a`'s piece, then `b`'s.
    pub(crate) pieces: [FaceId; 2],
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// Whether `b`'s piece stands for the strip (else `a`'s, as for any coincident pair).
    pub(crate) b_stands: bool,
    /// Whether `b`'s normal is with `a`'s there: `b`'s piece standing takes `a`'s piece's
    /// cells ([`Labels::sides`]) as they are, else turned.
    pub(crate) with: bool,
    /// How the lump between the two pieces goes: left out where solid ([`Removal::Opened`]),
    /// filled where void ([`Removal::Closed`]); `None` where the standing copy bounds it as
    /// it is, so nothing goes.
    pub(crate) how: Option<Removal>,
    /// An upper bound on the lump's area, in mm² (the smaller piece's over its uv box,
    /// [`area_over`]).
    pub(crate) area: f64,
}

/// The copy of each strip of `strips` that stands for it under `rule`, where the cells either
/// side of the strip differ in kind (where they do not, the strip bounds nothing and both
/// copies go, as before), and how the lump between the copies goes.
///
/// A strip is two pieces of walls crossing at a small angle, bounded by the same edges (the
/// crossing and an edge lying within coincidence of the other wall), within coincidence of
/// each other all over, so between them is a lump thinner than the resolution, on one side of
/// the crossing. Read as one place, one copy stands for both, whichever operand comes first:
/// the copy whose face goes on past the strip in the result (another of its pieces kept), so
/// no face of the result is a notch or crease under the resolution. Where the standing copy
/// is not the lump's own bound, the lump goes (the 12-12 sub-resolution rule): a solid lump
/// left out ([`Removal::Opened`]: a rod's bump over a block's top, united, the top going on),
/// a void one filled ([`Removal::Closed`]: that bump, intersected, the rod's face going on and
/// left where it stands, as a dent's is, PF3875). Where both faces go on or neither does,
/// `a`'s copy stands, as before. Before PF3958 `a`'s copy always stood: the union dropped the
/// bump unnamed where the block came first, and the intersection filled it unnamed where the
/// rod did and cut it where the block did.
///
/// Read at one point inside `a`'s piece (its draft face's inner point): the strip lies on one
/// side of the crossing that bounds it, so `b`'s surface stands on one side of `a`'s across
/// the piece. An offset there within the feet's rounding is one place: `a`'s copy stands and
/// nothing is left out.
///
/// Its work is nothing where no strip bounds a solid; else one foot on `b`'s face per strip
/// and a reading of the cells of the two faces' other pieces.
///
/// # Errors
///
/// The feet's errors.
#[expect(clippy::too_many_arguments, reason = "the build's read-only context")]
pub(crate) fn strip_copies(
    ops: Operands<'_>,
    draft: &scx_brep::Draft,
    strips: &[[FaceId; 2]],
    owner: &std::collections::BTreeMap<FaceId, (Side, FaceId)>,
    class: &std::collections::BTreeMap<FaceId, Class>,
    pieces: &std::collections::BTreeMap<(Side, FaceId), Vec<FaceId>>,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<StripCopy>, BooleanError> {
    let mut out = Vec::new();
    let in_strip: std::collections::BTreeSet<FaceId> = strips.iter().flatten().copied().collect();
    for &[pa, pb] in strips {
        stop.check()?;
        let defect = || BooleanError::Defect(BooleanDefect::Build);
        let (Some(&(Side::A, fa)), Some(&(Side::B, fb))) = (owner.get(&pa), owner.get(&pb)) else {
            return Err(defect());
        };
        let (face_a, face_b) = (
            ops.a.face(fa).ok_or_else(defect)?,
            ops.b.face(fb).ok_or_else(defect)?,
        );
        let (Some(piece_a), Some(piece_b)) = (draft.face(pa), draft.face(pb)) else {
            return Err(defect());
        };
        let Some(uv) = piece_a.inner_uv() else {
            continue;
        };
        let p = face_a.surface().point(uv);
        let Some((s, toward)) = offset(face_a, face_b, Some(uv), p, budget, stop)? else {
            continue;
        };
        if s.abs() <= feet_rounding([face_a, face_b], p) {
            continue;
        }
        let cells = labels.face_cells(ops.a, fa)?;
        let b_back = material_back(ops.b, fb)?;
        let [below, between, above] = slab(labels, cells, b_back, s, toward);
        let solid = |m| (rule.solid)(m);
        if solid(below) == solid(above) {
            continue;
        }
        // The copy whose face goes on past the strip in the result stands: the other face's
        // other pieces all go, so its copy would be a face of its own, a notch or crease
        // under the resolution. Where both or neither go on, `a`'s, as before.
        let goes_on = |side: Side, face: FaceId, piece: FaceId| -> Result<bool, BooleanError> {
            let back = material_back(ops.of(side), face)?;
            for &q in pieces.get(&(side, face)).into_iter().flatten() {
                if q == piece || in_strip.contains(&q) {
                    continue;
                }
                let Some(&c) = class.get(&q) else {
                    continue;
                };
                if matches!(c, Class::On { .. }) {
                    continue;
                }
                if labels
                    .sides(ops, side, face, c, back)?
                    .is_some_and(|sides| pick(rule, sides, back).is_some())
                {
                    return Ok(true);
                }
            }
            Ok(false)
        };
        let a_stands = !goes_on(Side::B, fb, pb)? || goes_on(Side::A, fa, pa)?;
        // `a`'s surface at 0, `b`'s at `s`: the lower is `a`'s where `s > 0`. The cell
        // beside the standing copy, away from the lump, is of the lump's kind where the
        // standing copy is not the lump's true bound: the lump goes, left out where solid,
        // filled where void.
        let beside = if a_stands == (s > 0.0) { below } else { above };
        let how = match (solid(beside) == solid(between), solid(between)) {
            (false, _) => None,
            (true, true) => Some(Removal::Opened),
            (true, false) => Some(Removal::Closed),
        };
        let area = [piece_a, piece_b]
            .into_iter()
            .map(|f| {
                f.uv_box()
                    .map_or(f64::INFINITY, |b| area_over(f.surface(), b))
            })
            .fold(f64::INFINITY, f64::min);
        out.push(StripCopy {
            pieces: [pa, pb],
            faces: [fa, fb],
            b_stands: !a_stands,
            with: toward,
            how,
            area,
        });
    }
    Ok(out)
}

/// A lens at a touch point or along a tangent line of stage 4 whose cells the selection
/// leaves out (PF2819; the 12-10 sub-resolution ruling (a), (d)).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Lens {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The contact's feet in each face's uv, `a`'s then `b`'s: where the result's pieces
    /// that bounded the lens are found.
    pub(crate) uv: [Point2; 2],
    /// How the result leaves it out.
    pub(crate) how: Removal,
    /// An upper bound on its area, in mm², on one of the faces (infinite where no bound is
    /// claimed), and the most its sides stand apart, in mm. `None` for a pair neither
    /// [`closest_cap`] nor [`strip_bound`] reads: named on its faces, but no record claims a
    /// figure for it, and the result owes one ([`scx_num::cert::Owed::LensBound`], PF6251).
    pub(crate) bound: Option<(f64, f64)>,
    /// The contact a union's neck is collapsed into ([`Removal::Collapsed`]), where it is
    /// straight: the section or lying piece it was read on, end to end, which the record keeps
    /// with the result's edges along it ([`scx_brep::Brep::removed_on`]).
    pub(crate) line: Option<LinePiece>,
}

/// Whether `a` and `b` are a plane and a torus, either way round.
fn plane_torus(a: &Surface, b: &Surface) -> bool {
    matches!(
        (a, b),
        (Surface::Plane(_), Surface::Torus(_)) | (Surface::Torus(_), Surface::Plane(_))
    )
}

/// Whether `a` and `b` are two cylinders, whatever their axes, or a cylinder and a plane: the
/// pairs that touch along a rod's line.
fn rods(a: &Surface, b: &Surface) -> bool {
    use Surface::{Cylinder, Plane};
    matches!(
        (a, b),
        (Cylinder(_), Cylinder(_) | Plane(_)) | (Plane(_), Cylinder(_))
    )
}

/// Whether `a` and `b` are cylinders whose axes are not parallel.
pub(crate) fn leaning(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Cylinder(ca), Surface::Cylinder(cb)) => {
            ca.frame()
                .z()
                .as_vec()
                .cross(cb.frame().z().as_vec())
                .length()
                > 0.0
        }
        _ => false,
    }
}

/// A lens's line: a tangent section's curve over its piece, a seam's that stands for one, or
/// a stretch of the generator beside a crescent.
struct Along<'a> {
    curve: &'a Curve,
    t: Extent1d,
    /// The crescent's widest chord, for such a stretch ([`crate::crescent`]).
    crescent: Option<f64>,
}

/// The seams lying on the other operand's face where a rod touches another or a plane along that
/// seam (PF4035 lean-lens-fix-2): the closed form's touch line runs on the seam, stage 4 reads
/// it along the edge and keeps no section, so the lens it stands for would go unnamed. Each is
/// `a`'s face then `b`'s, the seam's curve and its piece's parameters. Where a tangent section
/// of the pair is kept the lens is read from that, and where the pair crosses (acid-4's rods
/// sunk by the zone itself, PF6251) there is no touch: the seam lies within reach of the other
/// wall inside a lens the sections build.
///
/// perf: one pass over the lying pieces, reading edges only for such a pair with no
/// section.
fn seam_lines<'a>(ops: Operands<'a>, ff: &FaceFace) -> Vec<([FaceId; 2], &'a Curve, Extent1d)> {
    let mut out: Vec<([FaceId; 2], &'a Curve, Extent1d)> = Vec::new();
    for l in &ff.lying {
        let Some(ed) = ops.of(l.side).edge(l.edge) else {
            continue;
        };
        let mut fins = ed.fins().map(|f| f.face);
        let (Some(own), Some(again)) = (fins.next(), fins.next()) else {
            continue;
        };
        if own != again || fins.next().is_some() {
            continue;
        }
        let faces = match l.side {
            Side::A => [own, l.face],
            Side::B => [l.face, own],
        };
        if ff.sections.iter().any(|s| s.faces == faces) || out.iter().any(|x| x.0 == faces) {
            continue;
        }
        let (Some(fa), Some(fb)) = (ops.a.face(faces[0]), ops.b.face(faces[1])) else {
            continue;
        };
        // PF6251: parallel ones too (acid-4's rods touch on the first one's seam), except a
        // coincident pair, whose film is read whole ([`films`]).
        if !rods(fa.surface(), fb.surface()) || ff.coincident.iter().any(|c| c.faces == faces) {
            continue;
        }
        if let EdgeShape::Curve { curve, .. } = ed.shape() {
            out.push((faces, curve, l.t));
        }
    }
    out
}

/// Every touch point and tangent section of `ff` where the exact surfaces cross, leaving a
/// lens between them thinner than the resolution, and the selection under `rule` leaves
/// the lens out: a solid between two voids ([`Removal::Opened`]), or a void between two
/// solids ([`Removal::Closed`]). Stage 4 reads each contact as the surfaces touching and
/// keeps each face on its own surface, so the lens is not in the result. A union's lens
/// along a tangent section, in both operands with each solid beside it, is the neck that
/// joined them, collapsed into the line the two solids meet along ([`Removal::Collapsed`],
/// PF6251). A lens whose
/// cells beside it differ in kind is not left out: a face moves across it, within the
/// resolution, as a film's does ([`films`]). Surfaces that stand apart at the contact leave
/// no lens: the gap or wall between them is thicker away from it, and stays.
///
/// Along `a`'s normal at the contact `b`'s surface stands at `s` (the feet's offset, as
/// [`crate::guard`] reads it) and, to second order, at `s + x^T K x / 2` a tangent step
/// `x` away, `K` the relative normal curvature (`b`'s, about `a`'s normal, less `a`'s). The
/// surfaces cross around the contact where `K` bends against `s` in every direction across
/// it: at a touch both of `K`'s principal values, at a tangent section the value square to
/// the line. The lens's footprint then is the ellipse `x^T K x <= 2 |s|`, area
/// `2 pi |s| / sqrt(k1 k2)`, or along a section the band `2 sqrt(2 |s| / k)` wide over the
/// section's length (its offset read at its middle and ends, the widest taken). The
/// recorded area is a proved bound: at a touch for planes, spheres and cylinders
/// ([`closest_cap`]), along a line for a rod and a rod or a plane ([`strip_bound`]). Elsewhere
/// the second-order model says only that there is a lens: it is named, and its figure owed.
///
/// Its work is nothing for a contact whose lens would not be left out either way; else
/// two feet (six at a section), and three normal curvatures per surface where the offset
/// passes the feet's rounding and gives a kind.
///
/// # Errors
///
/// The feet's errors.
pub(crate) fn lenses(
    ops: Operands<'_>,
    ff: &FaceFace,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Lens>, BooleanError> {
    let touches = ff
        .touches
        .iter()
        .map(|t| (t.faces, t.at))
        .chain(ff.clipped.iter().copied())
        .map(|(faces, at)| (faces, at, None));
    let tangent: Vec<&Section> = ff
        .sections
        .iter()
        .filter(|s| s.contact == scx_ssi::analytic::Contact::Tangent)
        .collect();
    // PF3410, PF3990: a cone and a cylinder read as one touch along their shared generator, the
    // rest of their section past the tolerance beside it: the crescent between them is the lens
    // ([`crescent_lens`]), once for each stretch of the generator they touch along, whether
    // stage 4 kept a section there or a seam of either lies on it ([`crate::crescent::spans`]).
    let crescents = crate::crescent::spans(ops, ff);
    let beside_crescent = |s: &Section| {
        crescents.iter().any(|c| c.faces == s.faces)
            && ff.crescents.get(&s.faces).is_some_and(|(line, reach)| {
                crate::crescent::along(line, &s.curve, s.t, *reach).is_some()
            })
    };
    let mut stretches: Vec<([FaceId; 2], Curve, Extent1d, f64)> = Vec::new();
    for c in &crescents {
        let line = scx_curve::Line::new(c.line.apex, c.line.d)
            .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
        for &t in &c.runs {
            stretches.push((c.faces, Curve::Line(line), t, c.line.wide.mm()));
        }
    }
    let stretched = stretches.iter().map(|(faces, curve, t, chord)| {
        (
            *faces,
            curve.point(t.mid()),
            Some(Along {
                curve,
                t: *t,
                crescent: Some(*chord),
            }),
        )
    });
    let tangents = tangent.iter().filter(|s| !beside_crescent(s)).map(|s| {
        (
            s.faces,
            s.curve.point(s.t.mid()),
            Some(Along {
                curve: &s.curve,
                t: s.t,
                crescent: None,
            }),
        )
    });
    let lying = seam_lines(ops, ff);
    let seams = lying.iter().map(|(faces, curve, t)| {
        (
            *faces,
            curve.point(t.mid()),
            Some(Along {
                curve,
                t: *t,
                crescent: None,
            }),
        )
    });
    let mut out = Vec::new();
    for (faces, at, along) in touches.chain(tangents).chain(seams).chain(stretched) {
        stop.check()?;
        let [fa, fb] = faces;
        let defect = || BooleanError::Defect(BooleanDefect::Build);
        let (face_a, face_b) = (
            ops.a.face(fa).ok_or_else(defect)?,
            ops.b.face(fb).ok_or_else(defect)?,
        );
        if face_a.surface() == face_b.surface() {
            continue;
        }
        let cells = labels.face_cells(ops.a, fa)?;
        let b_back = material_back(ops.b, fb)?;
        // PF4035 (the 12-14 ruling on sub-resolution lenses by operation): two leaning
        // cylinders read as one touch line leave their lens a dent where the selection keeps
        // one side of it and not the other (a subtraction): the void it would make is filled,
        // named and recorded as a film's dent is (PF3875).
        // PF6251: so do two parallel ones, and a rod and a plane, one behaviour for them all
        // (the acid rods sunk under the zone, subtracted: the operand kept whole, its groove
        // unmade, named and recorded as the 12-14 PF4056 ruling has a subtraction's lens).
        // PF3553: so do a plane and a torus's outer half read as one touch by the depth rule
        // (`scx_ssi`'s torus section), at the touch or clipped off the plane face.
        let dents = if along.is_some() {
            rods(face_a.surface(), face_b.surface())
        } else {
            plane_torus(face_a.surface(), face_b.surface())
        };
        // PF6251: a union's tangent line where the walls cross under the zone stands for the
        // neck between the two solids (the lens, in both operands, with each solid beside
        // it): the result meets along the line (an edge of four fins, PF3356), the neck
        // collapsed into it, named and recorded as a tangent point's dip lens is
        // ([`crate::faceface`]'s `dips`, [`Removal::Collapsed`]). A pair whose mouth closes
        // the crevice instead ([`FaceFace::opened`], PF2957) is one solid: no neck is lost.
        let neck = along.is_some() && !ff.opened.contains(&faces);
        let how = |s: f64, toward: bool| {
            let [below, between, above] = slab(labels, cells, b_back, s, toward);
            let solid = |m| (rule.solid)(m);
            let joins = between == Membership::BOTH
                && below != Membership::BOTH
                && above != Membership::BOTH;
            match (solid(below), solid(between), solid(above)) {
                (false, true, false) => Some(Removal::Opened),
                (true, false, true) => Some(Removal::Closed),
                (true, false, false) | (false, false, true) if dents => Some(Removal::Closed),
                (true, true, true) if neck && joins => Some(Removal::Collapsed),
                _ => None,
            }
        };
        if [(1.0, true), (1.0, false), (-1.0, true), (-1.0, false)]
            .into_iter()
            .all(|(s, t)| how(s, t).is_none())
        {
            continue;
        }
        // Planes, spheres and cylinders say by closed forms at the contact, with no foot,
        // whether their surfaces could cross around it the way that leaves a lens out (a
        // union of balls standing apart cannot): the feet are taken only where they could.
        let across = along.as_ref().and_then(|l| {
            l.curve
                .tangent_dir(l.t.mid(), Approach::Above)
                .map(scx_num::math::UnitVec3::as_vec)
        });
        if along.is_some() && across.is_none() {
            continue;
        }
        if let Some(sec) = &along
            && let Some(chord) = sec.crescent
        {
            if let Some((uv, how, area)) =
                crescent_lens([face_a, face_b], sec, chord, ops, &how, budget, stop)?
            {
                out.push(Lens {
                    faces,
                    uv,
                    how,
                    // The crescent was read as one touch: within the pair's coincidence.
                    bound: Some((area, ops.coincidence(face_a.accuracy(), face_b.accuracy()))),
                    line: None,
                });
            }
            continue;
        }
        if !may_lens(face_a.surface(), face_b.surface(), at, across, &how) {
            continue;
        }
        // perf: two feet per contact (six at a tangent section) and six normal curvatures,
        // only where the selection would leave a lens out one way or the other and the
        // closed forms do not rule a lens out (PF2819).
        let Some(read) = read_at(face_a, face_b, at, budget, stop)? else {
            continue;
        };
        let s = read.s;
        let rounding = feet_rounding([face_a, face_b], at);
        if s.abs() <= rounding {
            continue;
        }
        let Some(how) = how(s, read.na.dot(read.nb) > 0.0) else {
            continue;
        };
        // A neck within what the operands' own records leave open there is not known to be there:
        // an exact contact, nothing removed (as a corner's sliver, PF3444). Only the records near
        // the contact: a rod's wall holds, along the line it already meets another rod by, that
        // neck's depth, which says nothing of its far side (three rods in a row, PF6251).
        // They must be known to lie all along it ([`own_near`]).
        if how == Removal::Collapsed
            && let Some(l) = &along
        {
            let mut near = 0.0;
            if let Some(piece) = LinePiece::of(l.curve, l.t) {
                near += own_near(ops.a, face_a, &piece, budget, stop)?;
                near += own_near(ops.b, face_b, &piece, budget, stop)?;
            }
            if s.abs() <= rounding + near {
                continue;
            }
        }
        // `b`'s normal curvature about `a`'s normal, less `a`'s, along the tangent `d`.
        let sigma = if read.na.dot(read.nb) > 0.0 {
            1.0
        } else {
            -1.0
        };
        let bend = |face: Face<'_>, uv: Point2, d: Vec3| match face.surface() {
            Surface::Plane(_) => Some(0.0),
            // A sphere bends by `1 / r` in every direction, its poles included (where the
            // jet's partials are degenerate): against a normal pointing away from the
            // centre.
            Surface::Sphere(k) => {
                let r = k.radius().mm();
                let n = k.normal(uv).as_vec();
                Some(-n.dot(k.point(uv) - k.frame().origin()) / (r * r))
            }
            surface => surface
                .normal_curvature(uv, [Approach::Above; 2], d)
                .map(|b| b.along),
        };
        let rel = |d: Vec3| -> Option<f64> {
            Some(sigma * bend(face_b, read.uv[1], d)? - bend(face_a, read.uv[0], d)?)
        };
        // Walls that part along the line leave a lens only where they bend back towards each
        // other across it: a rod leaning off a face stands clear of it at the line's middle, a
        // gap that widens, whatever its rim dips (PF3522's rods, their dip recorded at its point).
        if let Some(sec) = &along {
            let Some(tangent) = sec.curve.tangent_dir(sec.t.mid(), Approach::Above) else {
                continue;
            };
            if rel(read.na.cross(tangent.as_vec())).is_some_and(|k| s * k >= 0.0) {
                continue;
            }
        }
        let strip = along
            .as_ref()
            .and_then(|_| strip_bound([face_a, face_b], at, rounding));
        let bound = match &along {
            _ if strip.is_some() => strip,
            Some(_) => None,
            None if closed_cap(face_a.surface()) && closed_cap(face_b.surface()) => {
                let depth = s.abs() + rounding;
                let Some(cap) = closest_cap(face_a.surface(), face_b.surface(), depth) else {
                    continue;
                };
                Some(cap)
            }
            None => {
                let Some(t1) = square_to(read.na) else {
                    continue;
                };
                let t2 = read.na.cross(t1);
                let form = |face: Face<'_>, uv: Point2| -> Option<[f64; 3]> {
                    let (k11, k22) = (bend(face, uv, t1)?, bend(face, uv, t2)?);
                    let k33 = bend(face, uv, (t1 + t2) * core::f64::consts::FRAC_1_SQRT_2)?;
                    Some([k11, k33 - 0.5 * (k11 + k22), k22])
                };
                let (Some(own_a), Some(own_b)) =
                    (form(face_a, read.uv[0]), form(face_b, read.uv[1]))
                else {
                    continue;
                };
                // The gap's form, turned so that it is positive where the walls cross all round.
                let toward = -s.signum();
                let ([a11, a12, a22], [b11, b12, b22]) = (own_a, own_b);
                let gap =
                    [(a11, b11), (a12, b12), (a22, b22)].map(|(a, b)| toward * (sigma * b - a));
                if !crosses_round(gap, [own_a, own_b]) {
                    continue;
                }
                None
            }
        };
        out.push(Lens {
            faces,
            uv: read.uv,
            how,
            bound,
            line: (along.as_ref())
                .filter(|_| how == Removal::Collapsed)
                .and_then(|x| LinePiece::of(x.curve, x.t)),
        });
    }
    Ok(out)
}

/// How far the records of `body`'s `face` leave its wall open all along a straight contact, in
/// mm: the largest of those on a boundary edge, and of its pcurve there, that is a line and
/// lies within that record of the contact's two ends ([`Face::accuracy`] is the largest anywhere
/// on the boundary). The distance to a line's segment is convex along the contact, so what
/// holds at both ends holds between them. A curved edge may bow away between any points asked,
/// so none is taken; nor is an edge along a part of the contact, or one whose distance cannot
/// be read.
///
/// perf: up to two feet per straight boundary edge that records more than those before it, for
/// a neck only.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] / [`BooleanError::Cancelled`].
fn own_near(
    body: &Brep,
    face: Face<'_>,
    contact: &LinePiece,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    let mut own = 0.0_f64;
    'uses: for u in face.uses() {
        let records = [u.edge().accuracy(), u.bound()];
        let most = records.into_iter().flatten().map(|r| r.acc.length().mm());
        let most = most.fold(0.0, f64::max);
        let line = matches!(
            u.edge().shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        if most <= own || !line {
            continue;
        }
        for p in contact.ends() {
            let far = scx_bodyq::edge_distance(body, u.edge().id(), p, budget, stop);
            if crate::filled::asked(far)?.is_none_or(|d| d.mm() > most) {
                continue 'uses;
            }
        }
        own = most;
    }
    Ok(own)
}

/// Whether [`closest_cap`] reads `s`: a plane, a sphere or a cylinder.
fn closed_cap(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_)
    )
}

/// PF6251: an upper bound on the area (mm², on one of the faces) and the depth (mm) of the
/// lens two walls, each a plane, a sphere or a cylinder, share about a touch point; `read` is
/// the depth read at the contact, which the bound's is no less than. `None` where the walls do
/// not cross all round (a rod across a wall it lies in, a plane along a rod).
///
/// Proof. The lens is read at its deepest, from the centres, the axes and the plane, so
/// nothing hangs on where the contact was handed in (stage 4's, within the coincidence of
/// both walls and so up to the root of depth times radius off the deepest place). There the
/// two normals are one line, the common perpendicular's, and over the plane square to it a
/// sphere's or a cylinder's sagitta is `sum c_n u^n k^(2n - 1)`, every `c_n` positive, `u` the
/// squared distance from the contact (from its line) and `k` its curvature. So the walls part
/// by at least the half of the relative form, `x^T K x / 2`: at once where they bend away from
/// each other, and with the closer-bent wall the ball inside the other wall, as `K` is
/// positive only there. So the lens stands over a part of the ellipse `x^T K x <= 2 d`, `d` its
/// depth ([`cap_over`]).
///
/// The curvatures' difference inside a wall is `(R - r) / r R`, one rounding of the radii as
/// stored, and two rods' `K`, `a a^T / r + b b^T / R` over their unit normals across the axes,
/// has the determinant `sin^2 / r R`; `tr(B K^-1 B)` is `1 / r` on such a rod (`a` and `b` are
/// each other's dual under `K^-1`).
fn closest_cap(a: &Surface, b: &Surface, read: f64) -> Option<(f64, f64)> {
    use Surface::{Cylinder, Plane, Sphere};
    // The depth and the curvature across the contact of a pair of radii whose centres (or axes)
    // stand `far` apart, read within `off`: outside each other, or the first inside the second.
    let round = |[r, big]: [f64; 2], far: f64, off: f64| -> Option<(f64, f64)> {
        let off = off + gamma(16) * (far + r + big);
        if far > r.max(big) {
            Some((r + big - far + off, 1.0 / r + 1.0 / big))
        } else {
            (r < big).then(|| (far + r - big + off, (big - r) / (r * big)))
        }
    };
    let low = 1.0 - gamma(16);
    // The depth, `det K` from below and the lesser `tr(B K^-1 B)`.
    let (d, det, lean) = match (a, b) {
        (Sphere(p), Sphere(q)) => {
            let (p, q) = if p.radius().mm() <= q.radius().mm() {
                (p, q)
            } else {
                (q, p)
            };
            let (r, big) = (p.radius().mm(), q.radius().mm());
            let far = (q.frame().origin() - p.frame().origin()).length();
            let (d, k) = round([r, big], far, 0.0)?;
            let k = k * low;
            (d, k * k, 2.0 / (k * big * big))
        }
        (Sphere(p), Plane(q)) | (Plane(q), Sphere(p)) => {
            let r = p.radius().mm();
            let v = p.frame().origin() - q.frame().origin();
            let far = v.dot(q.frame().z().as_vec()).abs();
            let d = r - far + gamma(16) * (v.length() + r);
            // The plane's side is flat.
            (d, low / (r * r), 0.0)
        }
        (Sphere(p), Cylinder(q)) | (Cylinder(q), Sphere(p)) => {
            let (r, big) = (p.radius().mm(), q.radius().mm());
            let v = p.frame().origin() - q.frame().origin();
            let z = q.frame().z().as_vec();
            let far = (v - z * v.dot(z)).length();
            let (d, k) = round([r, big], far, gamma(16) * v.length())?;
            let (across, along) = (k * low, low / r);
            let on_ball = (1.0 / across + 1.0 / along) / (r * r);
            (d, across * along, on_ball.min(1.0 / (across * big * big)))
        }
        (Cylinder(p), Cylinder(q)) => {
            let (r, big) = (p.radius().mm(), q.radius().mm());
            let w = p.frame().z().as_vec().cross(q.frame().z().as_vec());
            let sin = w.length() - gamma(16);
            if sin <= 0.0 {
                return None;
            }
            let v = q.frame().origin() - p.frame().origin();
            let far = v.dot(w).abs() / w.length();
            // One rod across the wall it lies in leaves it along its own axis.
            if far <= r.max(big) {
                return None;
            }
            let (d, _) = round([r, big], far, gamma(16) * v.length() / sin)?;
            (d, sin * sin * low / (r * big), 1.0 / r.max(big))
        }
        _ => return None,
    };
    cap_over(d.max(read), det, lean * (1.0 + gamma(32)))
}

/// An upper bound on the area (mm²) of the flatter side of a lens no deeper than `d` standing
/// over a part of the ellipse `x^T K x <= 2 d`, with that depth: `det` is `det K`, from below,
/// `lean` the lesser of the walls' `tr(B K^-1 B)`, `B` a wall's own form.
///
/// Proof. The ellipse's area is `2 pi d / sqrt(det K)`. A wall of form `B` leans at `x` by the
/// angle of sine `|B x|`; over the ellipse `|B x|^2` is at most `2 d t` and `d t / 2` in the
/// mean, with `t = tr(B K^-1 B)`, so its side is `1 / cos`, `1 + d t / 4 (1 - 2 d t)^(-3/2)` in
/// the mean at most, times what it stands over.
fn cap_over(d: f64, det: f64, lean: f64) -> Option<(f64, f64)> {
    if !(det > 0.0 && d > 0.0) {
        return None;
    }
    let flat = 1.0 - 2.0 * d * lean;
    // A wall that turns away inside the ellipse: no figure is claimed.
    let side = if flat > 0.0 {
        1.0 + 0.25 * d * lean / (flat * flat.sqrt())
    } else {
        f64::INFINITY
    };
    let area = 2.0 * core::f64::consts::PI * d / det.sqrt() * side * (1.0 + gamma(64));
    Some((area, d))
}

/// Whether two walls whose relative curvature has the form `gap` at a touch (its 11, 12 and 22
/// parts in the tangent plane) cross all round it to second order: its lesser principal value
/// is past the rounding of the curvatures it is the difference of (`own`, each wall's form).
fn crosses_round(gap: [f64; 3], own: [[f64; 3]; 2]) -> bool {
    let [k11, k12, k22] = gap;
    let mean = 0.5 * (k11 + k22);
    let half = (0.25 * (k11 - k22) * (k11 - k22) + k12 * k12).sqrt();
    let size: f64 = own.iter().flatten().map(|x| x.abs()).sum();
    mean - half - gamma(64) * size > 0.0
}

/// PF6251: an upper bound on the area (mm², on one of the faces) and the depth (mm) of the
/// whole lens two cylinders, or a cylinder and a plane, share along the touch line through
/// `at`, not only over the line's own piece (a slanted cap carries the lens past the line's
/// end). `None` for other kinds, and where the lens is no thin strip ([`strip_section`]).
///
/// Proof. The lens is what lies between the two walls, so one side of it is on each face, and
/// the extent of either along the rod's axis `z` bounds that side's length, `h`. Square to `z`
/// the side stands over a half chord of at most `w` at a depth of at most `d`
/// ([`strip_section`], over the farthest of the extent's ends from `at`). On a plane the side
/// is `2 w` wide and `h / cos` long, `cos` the axis's against the plane; on the rod it is the
/// arc, `2 r asin(w / r)`, `h` long.
///
/// perf: closed forms over each face's uv box, per named lens along a line.
fn strip_bound(faces: [Face<'_>; 2], at: Point3, rounding: f64) -> Option<(f64, f64)> {
    let mut best: Option<(f64, f64)> = None;
    for (rod_face, other) in [(faces[0], faces[1]), (faces[1], faces[0])] {
        let Surface::Cylinder(rod) = rod_face.surface() else {
            continue;
        };
        let (z, o) = (rod.frame().z().as_vec(), rod.frame().origin());
        // Each side's extent along the rod's axis from its origin, and what its length is
        // over it: on the rod, whose `v` is the height, then on a plane, whose box's corners
        // lie at its origin's height and a part of each axis.
        let on_rod = rod_face.uv_box().map(|b| (b.min().y, b.max().y, 1.0, true));
        let on_plane = if let Surface::Plane(p) = other.surface() {
            other.uv_box().map(|b| {
                let from = p.frame().origin() - o;
                let part = |lo: f64, hi: f64, axis: Vec3| {
                    let c = axis.dot(z);
                    ((lo * c).min(hi * c), (lo * c).max(hi * c))
                };
                let (u0, u1) = part(b.min().x, b.max().x, p.frame().x().as_vec());
                let (v0, v1) = part(b.min().y, b.max().y, p.frame().y().as_vec());
                let far = b.min().x.abs().max(b.max().x.abs());
                let far = far + b.min().y.abs().max(b.max().y.abs()) + from.length();
                let (base, off) = (from.dot(z), gamma(16) * far);
                let sin = (p.frame().z().as_vec().dot(z)).abs() + gamma(8);
                let cos = (1.0 - sin * sin).max(0.0).sqrt();
                (base + u0 + v0 - off, base + u1 + v1 + off, cos, false)
            })
        } else {
            None
        };
        let (level, off) = ((at - o).dot(z), gamma(8) * (at - o).length());
        for (z0, z1, cos, arc) in [on_rod, on_plane].into_iter().flatten() {
            let h = (z1 - z0) * (1.0 + gamma(4));
            let travel = ((z1 - level).max(level - z0).max(0.0) + off) * (1.0 + gamma(4));
            let Some((w, d)) = strip_section(rod, other.surface(), at, travel, rounding) else {
                continue;
            };
            let r = rod.radius().mm();
            let half = if arc {
                r * scx_num::fmath::asin(w / r)
            } else {
                w / cos
            };
            let area = 2.0 * half * h * (1.0 + gamma(32));
            if area.is_finite() && best.is_none_or(|b| area * d < b.0 * b.1) {
                best = Some((area, d));
            }
        }
    }
    best
}

/// The half chord and the depth of the lens the cylinder `rod` and the wall `other` share, in
/// any section square to the rod's axis `z` within `travel` along it of `at`. `None` where it
/// is no thin strip: a depth or a chord as large as a radius, or no enclosing circle left
/// inside a wall that leans.
///
/// Proof. Square to `z` the rod is a circle of radius `r`. Where the other wall leans, it
/// stands no deeper than one square to the section with a slip added: a cylinder's axis turned
/// onto `z` about its point level with `at` moves by at most `tan (travel)` there, and its
/// section, an ellipse, reaches past its radius `R` by at most `R (1 / cos - 1) <= R tan`, so
/// the leaning wall lies within the straight one of radius `R + slip`, and outside that of
/// `R - slip`, `slip = tan (travel + R)`; a plane moves by at most `sin travel`, its depth read
/// along the section, over `cos`. So the depth is at most `d`: the walls' overlap level with
/// `at`, the slip and the readings' `rounding`. A circle's sagitta over a half chord `w` is at
/// least `w² / 2r`, and the rod inside a wider circle parts from it by at least
/// `w² (1/r - 1/R) / 2` (every later term of the series is positive), which needs the wall's
/// inner circle, of radius `R - slip`, to be wider than the rod. Those sagittas make up at most
/// `d`, so `w <= sqrt(2 d / k)`, `k` the sum of the curvatures, or inside their difference,
/// `(R - slip - r) / r (R - slip)`: read so, from an `R - slip` rounded down, it is a bound
/// from below however near the two radii are.
fn strip_section(
    rod: &scx_surface::Cylinder,
    other: &Surface,
    at: Point3,
    travel: f64,
    rounding: f64,
) -> Option<(f64, f64)> {
    let (up, low) = (1.0 + gamma(16), 1.0 - gamma(16));
    let (z, o, r) = (
        rod.frame().z().as_vec(),
        rod.frame().origin(),
        rod.radius().mm(),
    );
    let (d, k, least) = match other {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            let sin = n.dot(z).abs() + gamma(8);
            let cos = (1.0 - sin * sin).max(0.0).sqrt() * low;
            let level = o + z * (at - o).dot(z);
            let from = level - p.frame().origin();
            let off = gamma(16) * (from.length() + (at - o).length() + r);
            let d = r - from.dot(n).abs() + off + rounding + sin * travel * up;
            (d / cos, 1.0 / r, r)
        }
        Surface::Cylinder(c) => {
            let (z2, o2, big) = (c.frame().z().as_vec(), c.frame().origin(), c.radius().mm());
            let cos = z.dot(z2).abs() * low;
            let slip = (z.cross(z2).length() + gamma(8)) / cos * (travel + big) * up;
            let level = o2 + z2 * ((at - o2).dot(z) / z.dot(z2));
            let across = level - o;
            let apart = (across - z * across.dot(z)).length();
            let off = (at - o2).length() / cos + across.length() + r + big;
            let off = gamma(32) * off + rounding + slip;
            if apart > r.max(big) {
                let k = 1.0 / r + 1.0 / ((big + slip) * up);
                (r + big - apart + off, k, r.min(big))
            } else {
                // The rod inside the other (the other way round no circle encloses it).
                let inner = big - slip - gamma(8) * (big + slip);
                if inner <= r {
                    return None;
                }
                (apart + r - big + off, (inner - r) / (r * inner), r)
            }
        }
        _ => return None,
    };
    let (d, k) = (d * up, k * low);
    let w = (2.0 * d / k).sqrt() * up;
    (d > 0.0 && d < least && w < r).then_some((w, d))
}

/// PF3410: the crescent beside a cone and a cylinder's shared generator `sec`, read as one
/// touch, as a lens: `chord` its widest, the feet at the stretch's middle, how the
/// selection leaves it out, and an upper bound on its area. The surfaces cross along the
/// generator at a small angle `theta` and part again along the rest: across the line `b`
/// stands `theta x + k x^2 / 2` off `a` along `a`'s normal, `k` the relative normal curvature
/// across (as [`lenses`]), so the crescent, between `x = 0` and the rest at `-2 theta / k`,
/// lies on the side `-sign k` of `a`, whatever `theta`. Its footprint lies within the chord
/// of the generator, over the section's length and a chord past each end: at most the chord
/// times that, rounded up. `None` where the selection keeps the crescent's cells alike (no
/// feature is removed) or `k` gives no side.
// perf: two feet and two normal curvatures per such section, only where the selection
// would leave a lens out one way or the other.
fn crescent_lens(
    [face_a, face_b]: [Face<'_>; 2],
    sec: &Along<'_>,
    chord: f64,
    ops: Operands<'_>,
    how: &dyn Fn(f64, bool) -> Option<Removal>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([Point2; 2], Removal, f64)>, BooleanError> {
    let mid = sec.t.mid();
    let Some(read) = read_at(face_a, face_b, sec.curve.point(mid), budget, stop)? else {
        return Ok(None);
    };
    let Some(tangent) = sec.curve.tangent_dir(mid, Approach::Above) else {
        return Ok(None);
    };
    let across = read.na.cross(tangent.as_vec());
    let toward = read.na.dot(read.nb) > 0.0;
    let sigma = if toward { 1.0 } else { -1.0 };
    let bend = |face: Face<'_>, uv: Point2| {
        face.surface()
            .normal_curvature(uv, [Approach::Above; 2], across)
            .map(|b| b.along)
    };
    let (Some(kb), Some(ka)) = (bend(face_b, read.uv[1]), bend(face_a, read.uv[0])) else {
        return Ok(None);
    };
    let k = sigma * kb - ka;
    if k == 0.0 || !k.is_finite() {
        return Ok(None);
    }
    let Some(removal) = how(-k.signum(), toward) else {
        return Ok(None);
    };
    let length = sec
        .curve
        .length_bracket(sec.t, ops.a.resolution().zone().mm())
        .map_or(f64::INFINITY, |b| b.upper);
    let area = chord * (length + 2.0 * chord) * (1.0 + gamma(16));
    Ok(Some((read.uv, removal, area)))
}

/// The two faces' surfaces near a point: each foot's uv, the natural unit normals there,
/// and `b`'s offset from `a` along `a`'s normal.
struct Read {
    uv: [Point2; 2],
    na: Vec3,
    nb: Vec3,
    s: f64,
}

/// [`Read`] at `p`; `None` where a normal is not defined (a cone's apex).
fn read_at(
    face_a: Face<'_>,
    face_b: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Read>, BooleanError> {
    let (uv_a, at_a, _) = surface_foot(face_a, Side::A, p, budget, stop)?;
    let (uv_b, at_b, _) = surface_foot(face_b, Side::B, p, budget, stop)?;
    let normal = |face: Face<'_>, uv| {
        face.surface()
            .normal(uv, [Approach::Above; 2])
            .map(scx_num::math::UnitVec3::as_vec)
    };
    let (Some(na), Some(nb)) = (normal(face_a, uv_a), normal(face_b, uv_b)) else {
        return Ok(None);
    };
    Ok(Some(Read {
        uv: [uv_a, uv_b],
        na,
        nb,
        s: (at_b - at_a).dot(na),
    }))
}

/// A unit vector square to the unit `n`.
fn square_to(n: Vec3) -> Option<Vec3> {
    let pick = if n.x.abs() <= n.y.abs() && n.x.abs() <= n.z.abs() {
        Vec3::X
    } else if n.y.abs() <= n.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let t = n.cross(pick);
    let l = t.length();
    (l > 0.0).then(|| t * (1.0 / l))
}

/// Whether `a` and `b` could cross around the contact at `p` so that the selection leaves the
/// lens between them out: some offset sign `s` for which `how` gives a kind and the relative
/// curvature bends against `s` (in every direction at a point; square to `along` at a
/// section). Read by closed forms at `p` for planes, spheres, cylinders and tori, whose normals and
/// curvatures there are those at their feet to within the contact's coincidence; `true` for
/// every other pair (the feet decide).
fn may_lens(
    a: &Surface,
    b: &Surface,
    p: Point3,
    along: Option<Vec3>,
    how: &dyn Fn(f64, bool) -> Option<Removal>,
) -> bool {
    let (Some(na), Some(nb)) = (closed_normal(a, p), closed_normal(b, p)) else {
        return true;
    };
    let toward = na.dot(nb) > 0.0;
    let sigma = if toward { 1.0 } else { -1.0 };
    let rel =
        |d: Vec3| -> Option<f64> { Some(sigma * closed_bend(b, p, d)? - closed_bend(a, p, d)?) };
    let bends: Vec<f64> = if let Some(t) = along {
        let Some(k) = rel(na.cross(t)) else {
            return true;
        };
        vec![k]
    } else {
        let Some(t1) = square_to(na) else {
            return true;
        };
        let t2 = na.cross(t1);
        let (Some(k11), Some(k22), Some(k33)) = (
            rel(t1),
            rel(t2),
            rel((t1 + t2) * core::f64::consts::FRAC_1_SQRT_2),
        ) else {
            return true;
        };
        let k12 = k33 - 0.5 * (k11 + k22);
        let mean = 0.5 * (k11 + k22);
        let gap = (0.25 * (k11 - k22) * (k11 - k22) + k12 * k12).sqrt();
        vec![mean + gap, mean - gap]
    };
    [1.0, -1.0]
        .into_iter()
        .any(|s| how(s, toward).is_some() && bends.iter().all(|&k| s * k < 0.0))
}

/// The natural unit normal of a plane, sphere or cylinder at its point nearest `p`; `None`
/// for other kinds, a sphere's centre or a cylinder's axis.
fn closed_normal(surface: &Surface, p: Point3) -> Option<Vec3> {
    let unit = |v: Vec3| {
        let l = v.length();
        (l > 0.0).then(|| v * (1.0 / l))
    };
    match surface {
        Surface::Plane(k) => Some(k.frame().z().as_vec()),
        Surface::Sphere(k) => unit(p - k.frame().origin()).map(|n| n * k.sense().sign()),
        Surface::Cylinder(k) => {
            let z = k.frame().z().as_vec();
            let v = p - k.frame().origin();
            unit(v - z * v.dot(z)).map(|n| n * k.sense().sign())
        }
        Surface::Torus(k) => {
            let z = k.frame().z().as_vec();
            let v = p - k.frame().origin();
            let out = unit(v - z * v.dot(z))?;
            let tube = k.frame().origin() + out * k.major().mm();
            unit(p - tube).map(|n| n * k.sense().sign())
        }
        _ => None,
    }
}

/// The normal curvature along the tangent `d` at `p` about [`closed_normal`]'s normal, by
/// closed form: 0 on a plane, `-1 / r` on a sphere, `-(1 - (d . axis)^2) / r` on a cylinder
/// (for `d` of unit length), and on a torus Euler's `k_m (1 - c^2) + k_p c^2` with `c` the
/// part of `d` around the axis, `k_m = -1 / minor` along the tube and `k_p = -(n . out) /
/// distance from the axis` around it; negated for a reversed sense; `None` for other kinds
/// and on a torus's axis.
fn closed_bend(surface: &Surface, p: Point3, d: Vec3) -> Option<f64> {
    let l = d.length();
    if l <= 0.0 {
        return None;
    }
    match surface {
        Surface::Plane(_) => Some(0.0),
        Surface::Sphere(k) => Some(-k.sense().sign() / k.radius().mm()),
        Surface::Cylinder(k) => {
            let c = d.dot(k.frame().z().as_vec()) / l;
            Some(-k.sense().sign() * (1.0 - c * c) / k.radius().mm())
        }
        Surface::Torus(k) => {
            let z = k.frame().z().as_vec();
            let v = p - k.frame().origin();
            let radial = v - z * v.dot(z);
            let far = radial.length();
            if far <= 0.0 {
                return None;
            }
            let out = radial * (1.0 / far);
            let n = closed_normal(surface, p)? * k.sense().sign();
            let c = d.dot(z.cross(out)) / l;
            let along_tube = -1.0 / k.minor().mm();
            let around = -n.dot(out) / far;
            Some(k.sense().sign() * (along_tube * (1.0 - c * c) + around * c * c))
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::TAU;

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    use super::*;

    /// PF3409: a cylinder's wall (radius 2, `u` its arc length) over one turn and `3` of its
    /// axis, `2 pi r h` exactly, in its own frame and turned off the axes. The cells' sum
    /// bounds it from above and comes near it (1.30 and 1.47 times), where the whole box's
    /// one enclosure of the area element is 3.07 and 4.46 times it.
    #[test]
    fn a_walls_cells_bound_its_area_near_it() {
        let exact = TAU * 2.0 * 3.0;
        for (z, x) in [
            ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            ([0.3, -0.5, 0.8], [0.7, 0.6, 0.1]),
        ] {
            let frame = Frame::new(
                Point3::new(1.0, -2.0, 0.5),
                Vec3::new(z[0], z[1], z[2]),
                Vec3::new(x[0], x[1], x[2]),
            )
            .unwrap();
            let s = Surface::Cylinder(
                Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap(),
            );
            let b =
                Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(TAU * 2.0, 3.0)).unwrap();
            let (whole, cells) = (area_over(&s, b), area_over_cells(&s, b));
            assert!(
                exact <= cells && cells <= 1.6 * exact && 2.0 * exact < whole,
                "z {z:?}: exact {exact} cells {cells} whole {whole}"
            );
        }
    }

    fn on(at: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        let v = |c: [f64; 3]| Vec3::new(c[0], c[1], c[2]);
        Frame::new(Point3::new(at[0], at[1], at[2]), v(z), v(x)).unwrap()
    }

    fn rod(at: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64) -> Cylinder {
        Cylinder::new(on(at, z, x), Length::from_mm(r), Sense::Forward).unwrap()
    }

    /// PF6251: a rod of radius 1 inside a leaning one of radius 2, 1.000005 apart level with
    /// the contact, whose slip over the height is 2.1: no circle of radius `2 - 2.1` encloses
    /// the rod, so no figure is claimed (k 11 and a half chord of 0.618 before). The same pair
    /// with no lean is a strip, its half chord and depth the exact section's or more.
    #[test]
    fn a_strip_inside_a_wall_that_leans_past_the_rod_claims_no_figure() {
        let (r, big, apart) = (1.0, 2.0, 1.000005);
        let at = Point3::new(big, 0.0, 0.0);
        let inner = rod([apart, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        let wall =
            |tan: f64| Surface::Cylinder(rod([0.0; 3], [0.0, tan, 1.0], [1.0, 0.0, 0.0], big));
        // slip = tan (travel + R): 0.1 (19 + 2), and what leaves the rod no room at all.
        for travel in [19.0, 8.0] {
            assert!(strip_section(&inner, &wall(0.1), at, travel, 0.0).is_none());
        }
        let (w, d) = strip_section(&inner, &wall(0.0), at, 19.0, 0.0).unwrap();
        // The circles cross at x = (R^2 - r^2 + apart^2) / 2 apart.
        let x = (big * big - r * r + apart * apart) / (2.0 * apart);
        let chord = ((big - x) * (big + x)).sqrt();
        assert!(chord <= w && w <= 1.01 * chord, "{w} against {chord}");
        let depth = apart + r - big;
        assert!(depth <= d && d <= depth + 1e-12, "{d} against {depth}");
        // A little lean, inside the room: still a bound of the straight section.
        let (w1, d1) = strip_section(&inner, &wall(1e-8), at, 19.0, 0.0).unwrap();
        assert!(w1 > w && d1 > d && d1 < depth + 1e-6, "{w1} {d1}");
    }

    /// PF6251: a rod inside a wall hardly wider than it, whose curvatures' difference is all
    /// but cancelled: the half chord is no less than the circles' own.
    #[test]
    fn a_strip_between_nearly_equal_radii_is_bounded() {
        let r = 5.0;
        for more in [1e-3, 1e-6, 1e-9] {
            let big = r + more;
            for depth in [0.1 * more, 0.5 * more] {
                let apart = big - r + depth;
                let inner = rod([apart, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
                let wall = Surface::Cylinder(rod([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], big));
                let at = Point3::new(big, 0.0, 0.0);
                // cos of the crossing about the rod's centre, from the radii as stored.
                let more = big - r;
                let c = (more * (big + r) - apart * apart) / (2.0 * apart * r);
                let Some((w, d)) = strip_section(&inner, &wall, at, 10.0, 0.0) else {
                    // A chord of the rod's own size is no thin strip.
                    assert!(c < 0.8, "more {more:e} depth {depth:e}: none at cos {c}");
                    continue;
                };
                let chord = r * ((1.0 - c) * (1.0 + c)).max(0.0).sqrt();
                assert!(
                    chord <= w && depth <= d * (1.0 + 1e-6),
                    "{w} against {chord}"
                );
            }
        }
    }

    /// PF6251: the reviewer's control: unit balls about `(+-a, 0, 0)`, `a = 1 - h / 2`, their
    /// lens `h` deep and its side on either the cap `pi h`. Read off the deepest place, at
    /// `y^2 = 0.9 h`, the feet stand `2 (1 - L) a / L` into each other, a tenth of `h`; the
    /// bound is the deepest place's all the same. So are the bounds of a ball in a wider one
    /// and on a plane, each no less than its lesser cap, `2 pi R (depth on it)`.
    #[test]
    fn a_touch_read_off_its_deepest_place_is_bounded_at_it() {
        let ball = |x: f64, r: f64| {
            let f = on([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let s = scx_surface::Sphere::new(f, Length::from_mm(r), Sense::Forward);
            Surface::Sphere(s.unwrap())
        };
        let pi = core::f64::consts::PI;
        let h = 5e-6_f64;
        let a = 1.0 - 0.5 * h;
        let l = (a * a + 0.9 * h).sqrt();
        let read = 2.0 * (1.0 - l) * a / l;
        assert!(read < 0.11 * h);
        let (area, d) = closest_cap(&ball(a, 1.0), &ball(-a, 1.0), read).unwrap();
        assert!(pi * h <= area && area <= pi * h * (1.0 + 1e-5), "{area}");
        assert!((d - h).abs() <= 1e-13, "{d}");
        // A ball of 1 in one of `big`, past its wall by `h`.
        for big in [2.0, 1.01] {
            let c = big - 1.0 + h;
            let (area, _) = closest_cap(&ball(0.0, big), &ball(c, 1.0), 0.0).unwrap();
            // The crossing plane, `x` from the wide ball's centre; its cap is `big - x` high.
            let cap = 2.0 * pi * big * (big - (big * big - 1.0 + c * c) / (2.0 * c));
            assert!(cap * (1.0 - 1e-9) <= area, "{area} against {cap}");
            assert!(area <= 1.1 * cap, "{area} against {cap}");
        }
        // A ball on a plane through `x = 1 - h`: the plane's side, a disc.
        let f = on([1.0 - h, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let flat = Surface::Plane(scx_surface::Plane::new(f));
        let (area, _) = closest_cap(&ball(0.0, 1.0), &flat, 0.0).unwrap();
        let disc = pi * h * (2.0 - h);
        assert!(disc <= area && area <= disc * (1.0 + 1e-5), "{area}");
    }

    /// PF6251: crossed rods' bound, from the axes alone: `2 pi h sqrt(r R) / sin` to second
    /// order, and none for a rod across the wall it lies in or for parallel ones.
    #[test]
    fn crossed_rods_are_bounded_from_their_axes() {
        let (r, big, h) = (2.0, 3.0, 5e-6);
        for deg in [90.0_f64, 30.0, 1.0] {
            let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
            let one =
                Surface::Cylinder(rod([0.0, 7.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], big));
            let two = |z: f64| {
                Surface::Cylinder(rod([4.0 * s, 4.0 * c, z], [s, c, 0.0], [0.0, 0.0, 1.0], r))
            };
            let (area, _) = closest_cap(&one, &two(r + big - h), 0.0).unwrap();
            let want = 2.0 * core::f64::consts::PI * h * (r * big).sqrt() / s;
            assert!(
                want <= area && area <= 1.001 * want,
                "{deg}: {area} against {want}"
            );
            assert!(closest_cap(&one, &two(big - r + h), 0.0).is_none());
        }
        let up =
            |x: f64| Surface::Cylinder(rod([x, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0));
        assert!(closest_cap(&up(0.0), &up(2.0 - h), 0.0).is_none());
    }

    /// PF6251: what an edge records is a contact's only where the edge is known to lie all along
    /// it. A block's edge from (0, 0, 1) to (1, 0, 1) with a record of 5e-6 is taken for the
    /// contact between its ends. Bent into the spline `y = k s (s - 1/2) (s - 1)`, which still
    /// passes through both ends and the middle and stands 0.048 k, 8e-6, off between them, it is not.
    #[test]
    fn a_bowed_edge_s_record_is_not_the_contact_s() {
        use scx_num::cert::{Basis, Recorded};
        use scx_num::units::Accuracy;
        use std::sync::Arc;

        let doc = scx_brep::Document::default();
        let size = [1.0; 3].map(Length::from_mm);
        let up = on([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let made = scx_testkit::bodies::made::block(&up, size, &doc).unwrap();
        let near = |p: Point3| p.y.abs() < 1e-9 && (p.z - 1.0).abs() < 1e-9;
        let edge = (made.body.edges())
            .find(|e| {
                e.ends()
                    .iter()
                    .all(|&v| near(made.body.vertex(v).unwrap().point()))
            })
            .unwrap();
        let (edge, ends) = (edge.id(), edge.ends());
        let ends = ends.map(|v| made.body.vertex(v).unwrap().point());
        let contact = LinePiece::new(ends).unwrap();
        for k in [0.0, 1.66e-4] {
            let mut d = made.body.edit();
            let e = d.edge_mut(edge).unwrap();
            e.accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(5e-6)).unwrap(),
                basis: Basis::Measured,
            }));
            if k > 0.0 {
                let bow = Vec3::new(0.0, k / 6.0, 0.0);
                let at = |s: f64| ends[0] + (ends[1] - ends[0]) * s;
                let c = [at(0.0), at(1.0 / 3.0) + bow, at(2.0 / 3.0) - bow, at(1.0)];
                let c = c.map(|p| [p.x, p.y, p.z]).to_vec();
                let knots = scx_nurbs::KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
                let bent = scx_nurbs::NurbsCurve::new(knots, c, None).unwrap();
                let bent = Curve::Nurbs(Arc::new(bent));
                assert!((bent.point(0.5) - contact.at(0.5)).length() < 1e-12);
                e.shape = EdgeShape::Curve {
                    curve: bent,
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
            }
            let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let face = (body.faces())
                .find(|f| f.uses().any(|u| u.edge().id() == edge))
                .unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let own = own_near(&body, face, &contact, &mut budget, &stop).unwrap();
            assert_eq!(own, if k > 0.0 { 0.0 } else { 5e-6 }, "{k}");
        }
    }
}
