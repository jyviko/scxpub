// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-tess/src/mesher/guided.rs` (pin 08ddd4cd09), which has no upstream.
// Changes: scx types (FaceId, EdgeId, Point2, Point3) and typed causes (GuideFault,
// ChartFault) for the pin's strings; a TessSpec for the pin's tolerance and size. The pin
// meshes the body, then subdivides each face's finished triangulation so the paths are
// sides (`cdt::constrain_existing`) and samples each new cell at four points (`qualify`),
// refusing one past the tolerance. Here the paths are placed as constraints of each face's
// own triangulation before it is refined ([`FaceGuides::place`]): each straight uv piece cut
// into steps as short as the grid asks of an edge's pcurve, crossings split at the pin's
// intersection, so every triangle round them is held to the grid's proved chord and angle
// bound rather than a sampled check, and none is refused for needing more points. The
// guides' nodes are those steps and crossings, not the pin's crossings with a finished mesh.
//! Display guides held as triangle sides (the pin's `mesh_with_guides`): a display mesh of a
//! body of spline rectangles whose triangle sides run along given paths on its faces, for a
//! profile drawn on a Forms skin.
//!
//! A path is a list of stations: a point inside a face's chart, or a parameter on one of its
//! edges. An edge station is made a sample of the edge ([`crate::wire`]), so every face of
//! the edge shares it as a node; inside, the path's pieces are constraints of the face's
//! triangulation, a crossing of two (or of a piece and a crease line) split at their
//! intersection. Every face must be the pin's chart: a NURBS surface's whole domain, bounded
//! by one loop of four straight pcurves corner to corner. Nothing authored is changed: no
//! face, edge or vertex is added to the body.

use core::cmp::Ordering;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::Mutex;

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, UseGeom};
use scx_curve::{Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{About, NurbsSurface};
use scx_surface::Surface;

use crate::curved::{Lines, Points, split_chains};
use crate::error::{ChartFault, GuideFault, TessDefect, TessError, TessRefusal, TessUnsupported};
use crate::face::plan_with;
use crate::grid::{self, Grid};
use crate::ids::{edge_id, face_id, face_index};
use crate::mesh::Mesh;
use crate::spec::TessSpec;
use scx_tess_model::{DisplayGuide, DisplayGuidePoint, GuidedMesh};

/// The most faces a guided mesh takes (the pin's `MAX_FACES`).
const MAX_FACES: usize = 64;
/// The most guides, and the most stations in all, it takes (the pin's `MAX_STATIONS`).
const MAX_STATIONS: usize = 20_000;
/// The most mesh points it makes (the pin's `MAX_PLAN_NODES`).
const MAX_PLAN_NODES: usize = 200_000;
/// The most piece-against-constraint tests placing a face's guides makes (the pin's
/// `constrain_existing` `MAX_WORK`).
const MAX_WORK: usize = 20_000_000;
/// Two pieces whose determinant is within this many ulps of its terms' size are too near
/// parallel for their crossing to be placed (the pin's `constrain_existing` guard).
const PARALLEL_ULPS: f64 = 64.0;
/// The most steps one guide piece is cut into: as many as an edge may have segments in a
/// mesh's `u32` indices ([`crate::edge`]'s `MAX_SEGMENTS`).
const MAX_STEPS: f64 = (u32::MAX / 4) as f64;
/// How far, in units of the last place of the chart's larger end along the axis, an arc side's
/// end may be from its corner: the map's sum, product and tangent, each correct to a few.
const ARC_ULPS: f64 = 16.0;
/// How far, in the same units, two points of a chart may be and be one place of it: a rim
/// station read through a circle's angle (a tangent and its inverse) beside the chart's value.
const CHART_ULPS: f64 = 64.0;
/// The most cells a side a face's points are filed in ([`Near`]).
const MAX_CELLS: usize = 512;

/// A station resolved against the body.
#[derive(Clone, Copy, Debug)]
enum Station {
    Uv(Point2),
    Edge {
        edge: EdgeId,
        at: f64,
        /// The edge's interval, its start vertex at the first.
        ends: [f64; 2],
        /// [`crate::edge::station_slack`]: the sample within it is the station's.
        slack: f64,
    },
}

/// One face's guides, for [`crate::face::plan_with`]: placed as constraints when the face is
/// triangulated, read back off its triangles after.
pub(crate) struct FaceGuides {
    face: FaceId,
    /// Each guide on the face: its place in the list given, and its stations.
    paths: Vec<(usize, Vec<Station>)>,
    /// Each path's points, from the face's last triangulation: a face is meshed again in
    /// a later round, so set each time.
    out: Mutex<Vec<Vec<Point3>>>,
}

impl FaceGuides {
    /// The face.
    pub(crate) const fn face(&self) -> FaceId {
        self.face
    }

    /// Adds the face's guides to `s` (its boundary and crease lines gathered, under `grid`):
    /// each station a point (an edge station the wireframe's node), the straight `uv` piece
    /// between two cut evenly into steps as short as the grid asks of an edge's pcurve
    /// ([`grid::step`]: refinement adds no point on a constraint, so a longer side would never
    /// pass), and each step a constraint given twice, a slit, so it bounds nothing. A step
    /// crossing a constraint splits both at their intersection, the pin's: the nearest along
    /// the step first. A point there already but for rounding, moved by no more than the
    /// resolution's zone, is that point ([`chart_slack`]); none already there moves.
    ///
    /// One unit of `budget` per step-against-constraint test, point or cell looked at
    /// ([`Near`]), and piece or constraint read for a split, `stop` asked with each charge.
    pub(crate) fn place(
        &self,
        mesh: &Mesh,
        lines: &Lines<'_>,
        face: Face<'_>,
        s: &mut Points,
        grid: &Grid,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), TessError> {
        let id = face.id();
        let lost = || {
            TessError::Defect(TessDefect::GuideLost {
                face: face_index(id),
            })
        };
        let surface = face.surface();
        let Surface::Nurbs(net) = surface else {
            return Err(lost());
        };
        let slack = chart_slack(net, CHART_ULPS, grid.zone);
        budget.charge(s.uv.len() as u64)?;
        let mut near = Near::new(net, &s.uv);
        // The boundary's points by their mesh node, the first of each.
        let mut nodes: HashMap<u32, usize> = HashMap::new();
        for (k, node) in s.mesh.iter().enumerate() {
            if let Some(node) = node {
                nodes.entry(*node).or_insert(k);
            }
        }
        let mut chains: Vec<Vec<u32>> = Vec::with_capacity(self.paths.len());
        let mut pieces: Vec<[u32; 2]> = Vec::new();
        let mut work = 0usize;
        let mut bent = BTreeMap::new();
        let coarse = coarse(net, slack);
        for (_, stations) in &self.paths {
            chains.push(Vec::with_capacity(stations.len()));
            for station in stations {
                let from = chains.last().and_then(|c| c.last()).copied();
                let mut w = Walk {
                    s: &mut *s,
                    pieces: &mut pieces,
                    chains: &mut chains,
                    scale: grid.scale,
                    slack,
                    bent: &mut bent,
                    coarse,
                    face: id,
                    surface,
                    near: &mut near,
                    work: &mut work,
                    budget: &mut *budget,
                    stop,
                };
                let end = match *station {
                    Station::Uv(uv) => w.place(uv.into())?,
                    Station::Edge { .. } => {
                        let node = node_of(mesh, lines, station).ok_or_else(lost)?;
                        point_index(id, *nodes.get(&node).ok_or_else(lost)?)?
                    }
                };
                if let Some(from) = from {
                    let steps = steps(grid, w.s, from, end, id)?;
                    w.steps(from, end, steps)?;
                } else {
                    w.chain_push(end)?;
                }
            }
        }
        for piece in pieces {
            s.segments.push(piece);
            s.segments.push(piece);
        }
        s.guides = chains;
        Ok(())
    }

    /// Reads the guides placed in `s` off the face's triangles, `mesh.triangles[from..]`: each
    /// piece a run of triangle sides, through the points the triangulation found exactly on
    /// it.
    ///
    /// [`TessDefect::GuideLost`] here is a fault of this crate, not of the input: a placed
    /// piece is a segment given twice, so every triangulation keeps it as triangle sides
    /// ([`crate::cdt::triangulate`] cuts a segment only at a point exactly on it, which
    /// [`on_piece`] finds by the same predicate in the same `xy`); refinement adds centroids,
    /// inside triangles, and takes out no segment's end; and a point it takes out
    /// ([`Points::drop`]) or a side it cuts ([`crate::curved`]'s `split`) renumbers or cuts
    /// the chains in `s.guides` with the segments. A pole's triangles left out of the mesh
    /// leave its side to the pole's other `uv` points, one mesh node.
    pub(crate) fn collect(
        &self,
        mesh: &Mesh,
        from: usize,
        face: FaceId,
        s: &Points,
    ) -> Result<(), TessError> {
        let lost = || {
            TessError::Defect(TessDefect::GuideLost {
                face: face_index(face),
            })
        };
        let own = mesh.triangles.get(from..).ok_or_else(lost)?;
        let mut sides = HashSet::with_capacity(own.len() * 3);
        for &[a, b, c] in own {
            for [p, q] in [[a, b], [b, c], [c, a]] {
                sides.insert([p.min(q), p.max(q)]);
            }
        }
        let node = |k: u32| s.mesh.get(k as usize).copied().flatten().ok_or_else(lost);
        let mut out = Vec::with_capacity(s.guides.len());
        for chain in &s.guides {
            let mut nodes: Vec<u32> = Vec::with_capacity(chain.len());
            if let Some(&first) = chain.first() {
                nodes.push(node(first)?);
            }
            for w in chain.windows(2) {
                let [a, b] = [w.first(), w.get(1)].map(Option::<&u32>::copied);
                let (Some(a), Some(b)) = (a, b) else {
                    return Err(lost());
                };
                let mut at = node(a)?;
                let next = node(b)?;
                let between = if sides.contains(&[at.min(next), at.max(next)]) {
                    Vec::new()
                } else {
                    on_piece(s, a, b).ok_or_else(lost)?
                };
                for k in between.into_iter().chain([b]) {
                    let m = node(k)?;
                    if !sides.contains(&[at.min(m), at.max(m)]) {
                        return Err(lost());
                    }
                    nodes.push(m);
                    at = m;
                }
            }
            let points = nodes
                .into_iter()
                .map(|m| {
                    mesh.positions
                        .get(m as usize)
                        .copied()
                        .filter(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite())
                        .ok_or_else(lost)
                })
                .collect::<Result<Vec<_>, _>>()?;
            out.push(points);
        }
        *self.out.lock().map_err(|_| lost())? = out;
        Ok(())
    }
}

/// Point `k` of a face's points as a mesh index: past `u32`'s the face needs more points than
/// a mesh indexes, refused as [`crate::curved::refine`] refuses it.
fn point_index(face: FaceId, k: usize) -> Result<u32, TessError> {
    u32::try_from(k).map_err(|_| {
        TessError::Refused(TessRefusal::FaceTooFine {
            face: face_index(face),
            needed: k as f64,
        })
    })
}

/// How many even steps the straight `uv` piece from point `a` to point `b` of `s` is cut into
/// for `grid` ([`grid::step`] over the piece as a line).
fn steps(grid: &Grid, s: &Points, a: u32, b: u32, face: FaceId) -> Result<u32, TessError> {
    let at = |k: u32| s.uv.get(k as usize).copied();
    let (Some(pa), Some(pb)) = (at(a), at(b)) else {
        return Err(TessError::Defect(TessDefect::GuideLost {
            face: face_index(face),
        }));
    };
    let way = pb - pa;
    // Over `[0, hi]` at a pace near one unit, exact as `hi` is a power of two: a chart may be
    // narrower than the least velocity a line takes. Two equal points give 0, refused.
    let hi = f64::from_bits(way.x.abs().max(way.y.abs()).to_bits() & 0x7ff0_0000_0000_0000);
    let Ok(line) = Line2::new(pa, way / hi) else {
        return Err(TessError::Unsupported(TessUnsupported::GuideArrangement {
            face: face_index(face),
        }));
    };
    let step = grid::step(grid, &Curve2::Line(line), 0.0, hi);
    let needed = if step >= hi { 1.0 } else { (hi / step).ceil() };
    if !(needed.is_finite() && needed <= MAX_STEPS) {
        return Err(TessError::Refused(TessRefusal::FaceTooFine {
            face: face_index(face),
            needed,
        }));
    }
    // Checked: a whole number from 1 to `MAX_STEPS`.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    Ok(needed as u32)
}

/// The wireframe node of an edge station: the sample nearest its parameter, within its slack
/// ([`crate::edge::insert_parameters`] left one there), a vertex at an end of the interval.
fn node_of(mesh: &Mesh, lines: &Lines<'_>, station: &Station) -> Option<u32> {
    let Station::Edge {
        edge,
        at,
        ends: [lo, hi],
        slack,
    } = *station
    else {
        return None;
    };
    let li = lines.line_of.get(edge.index()).copied()?;
    let line = mesh.edges.get(li)?;
    let inner = lines.params.get(li)?;
    let k = inner.partition_point(|p| *p < at);
    // The samples either side of it: point `k` of the line is inner sample `k - 1`.
    let before = k
        .checked_sub(1)
        .and_then(|i| inner.get(i))
        .map_or(lo, |p| *p);
    let after = inner.get(k).copied().unwrap_or(hi);
    let (off, k) = if at - before < after - at {
        (at - before, k)
    } else {
        (after - at, k + 1)
    };
    line.points.get(k).copied().filter(|_| off <= slack)
}

/// The points of `s` exactly on the piece from `a` to `b` in the triangulation's last `xy`,
/// strictly between them, in order along it: where the triangulation split it.
fn on_piece(s: &Points, a: u32, b: u32) -> Option<Vec<u32>> {
    let (pa, pb) = (*s.xy.get(a as usize)?, *s.xy.get(b as usize)?);
    let (dx, dy) = (pb.x - pa.x, pb.y - pa.y);
    let length = dx * dx + dy * dy;
    let mut found: Vec<(f64, u32)> = Vec::new();
    for (k, &p) in (0_u32..).zip(&s.xy) {
        if k == a || k == b || orient2d(pa, pb, p) != Ordering::Equal {
            continue;
        }
        let along = (p.x - pa.x) * dx + (p.y - pa.y) * dy;
        if along > 0.0 && along < length {
            found.push((along, k));
        }
    }
    found.sort_by(|x, y| x.0.total_cmp(&y.0));
    Some(found.into_iter().map(|(_, k)| k).collect())
}

/// A place on a chart: `off` from the point `from`. A place worked out along a piece is kept
/// so, as the sum rounds to the chart's numbers, a real length far from its origin.
#[derive(Clone, Copy, Debug)]
struct Spot {
    from: Point2,
    off: [f64; 2],
}

impl Spot {
    /// The chart's point nearest it.
    fn point(self) -> Point2 {
        Point2::new(self.from.x + self.off[0], self.from.y + self.off[1])
    }

    /// How far at most `q` is from it along each axis: the differences are taken from `from`,
    /// and their own rounding is added.
    fn gap(self, q: Point2) -> [f64; 2] {
        let gap =
            |to: f64, off: f64| (to - off).abs() + 2.0 * f64::EPSILON * (to.abs() + off.abs());
        [
            gap(q.x - self.from.x, self.off[0]),
            gap(q.y - self.from.y, self.off[1]),
        ]
    }
}

impl From<Point2> for Spot {
    fn from(from: Point2) -> Self {
        Self {
            from,
            off: [0.0; 2],
        }
    }
}

/// One face's guide placement under way.
struct Walk<'w, 's> {
    s: &'w mut Points,
    pieces: &'w mut Vec<[u32; 2]>,
    chains: &'w mut Vec<Vec<u32>>,
    scale: (f64, f64),
    /// [`chart_slack`].
    slack: [f64; 2],
    /// The points that rounded off their places by more than the slack, and how far: only on
    /// a chart whose roundings are longer than the zone. Whether a path runs through a point
    /// so near such a one, or a piece that ends at it, cannot be told, and is refused.
    bent: &'w mut BTreeMap<u32, [f64; 2]>,
    /// [`coarse`]: the triangulation's plane, the scaled `uv`, rounds by more than the slack.
    coarse: bool,
    face: FaceId,
    surface: &'s Surface,
    near: &'w mut Near,
    work: &'w mut usize,
    budget: &'w mut Budget,
    stop: &'w Stop,
}

impl Walk<'_, '_> {
    fn arrangement(&self) -> TessError {
        TessError::Unsupported(TessUnsupported::GuideArrangement {
            face: face_index(self.face),
        })
    }

    fn lost(&self) -> TessError {
        TessError::Defect(TessDefect::GuideLost {
            face: face_index(self.face),
        })
    }

    fn uv(&self, k: u32) -> Result<Point2, TessError> {
        self.s
            .uv
            .get(k as usize)
            .copied()
            .ok_or_else(|| self.lost())
    }

    fn xy(&self, k: u32) -> Result<Point2, TessError> {
        let p = self.uv(k)?;
        Ok(Point2::new(p.x * self.scale.0, p.y * self.scale.1))
    }

    /// Charges `n` units for a scan, and asks the stop.
    fn charge(&mut self, n: usize) -> Result<(), TessError> {
        self.stop.check()?;
        Ok(self.budget.charge(n as u64)?)
    }

    /// The slack for whether one of `points` is on a piece between others of them, and
    /// whether it is wider than the chart's for a bent one ([`Walk::bent`]).
    fn reach(
        slack: [f64; 2],
        bent: &BTreeMap<u32, [f64; 2]>,
        points: [u32; 3],
    ) -> ([f64; 2], bool) {
        // perf: no chart but one far from its origin has any.
        if bent.is_empty() {
            return (slack, false);
        }
        let ([du, dv], mut most) = (slack, [0.0_f64; 2]);
        for [u, v] in points.iter().filter_map(|k| bent.get(k)) {
            most = [most[0].max(*u), most[1].max(*v)];
        }
        ([du + most[0], dv + most[1]], most != [0.0; 2])
    }

    /// The point already at `spot` but for rounding, the nearest within the slack.
    ///
    /// [`TessUnsupported::GuideArrangement`] where the chart's nearest point to `spot` is
    /// another place's, or the point found is a bent one.
    fn known(&mut self, spot: Spot) -> Result<Option<u32>, TessError> {
        let [du, dv] = self.slack;
        let scale = self.scale;
        let p = spot.point();
        // A point within the slack of the place is within this of `p`.
        let [ru, rv] = spot.gap(p);
        let (ru, rv) = (du + ru, dv + rv);
        let mut best: Option<(f64, u32)> = None;
        let mut taken = false;
        let seen = self.near.over(
            [p.x - ru, p.y - rv],
            [p.x + ru, p.y + rv],
            &self.s.uv,
            |k, q| {
                let [x, y] = spot.gap(q);
                let off = x * scale.0 + y * scale.1;
                if x <= du && y <= dv {
                    if best.is_none_or(|b| (off, k) < b) {
                        best = Some((off, k));
                    }
                } else if q == p {
                    taken = true;
                }
            },
        );
        self.charge(seen)?;
        match best {
            Some((_, k)) if !self.bent.contains_key(&k) => Ok(Some(k)),
            None if !taken => Ok(None),
            _ => Err(self.arrangement()),
        }
    }

    /// Adds the point at `spot`.
    fn add(&mut self, spot: Spot) -> Result<u32, TessError> {
        let k = point_index(self.face, self.s.uv.len())?;
        let p = spot.point();
        self.s.push(p, self.surface.point(p), None, false);
        self.near.file(k, p);
        let [x, y] = spot.gap(p);
        if x > self.slack[0] || y > self.slack[1] {
            self.bent.insert(k, [x, y]);
        }
        Ok(k)
    }

    /// The point at `spot`: the one already there but for rounding, else a new one, every
    /// path through it split at it.
    fn place(&mut self, spot: Spot) -> Result<u32, TessError> {
        if let Some(k) = self.known(spot)? {
            return Ok(k);
        }
        let k = self.add(spot)?;
        self.rest(k)?;
        Ok(k)
    }

    /// The first point inside the piece from `at` to `end` that is on it but for rounding,
    /// with its share of the way: one nearer the end than `at` is, so a walk always gains on
    /// its end.
    fn through(&mut self, at: u32, end: u32) -> Result<Option<(f64, u32)>, TessError> {
        let (a, b) = (self.uv(at)?, self.uv(end)?);
        let (slack, scale, coarse) = (self.slack, self.scale, self.coarse);
        let bent = &*self.bent;
        let mut unsure = false;
        // The widest any point's slack is.
        let [du, dv] = bent.values().fold(slack, |[du, dv], [u, v]| {
            [du.max(slack[0] + u), dv.max(slack[1] + v)]
        });
        let mut first: Option<(f64, u32)> = None;
        let seen = self.near.over(
            [a.x.min(b.x) - du, a.y.min(b.y) - dv],
            [a.x.max(b.x) + du, a.y.max(b.y) + dv],
            &self.s.uv,
            |k, p| {
                if k == at || k == end {
                    return;
                }
                let (slack, wide) = Self::reach(slack, bent, [at, end, k]);
                if let Some(f) = along(a, b, p, slack, scale)
                    && nearer(p, a, b, scale)
                {
                    unsure |= wide;
                    if first.is_none_or(|x| (f, k) < x) {
                        first = Some((f, k));
                    }
                } else if coarse && flat_on(a, b, p, scale) {
                    unsure = true;
                }
            },
        );
        self.charge(seen)?;
        if unsure {
            return Err(self.arrangement());
        }
        Ok(first)
    }

    /// Lays the piece from point `from` to point `end` of the last chain as `n` even steps
    /// in `uv`, each through [`Walk::walk`].
    fn steps(&mut self, from: u32, end: u32, n: u32) -> Result<(), TessError> {
        let (ua, ub) = (self.uv(from)?, self.uv(end)?);
        let way = ub - ua;
        let mut at = from;
        for k in 1..n {
            let f = f64::from(k) / f64::from(n);
            let next = self.place(Spot {
                from: ua,
                off: [way.x * f, way.y * f],
            })?;
            self.walk(at, next)?;
            at = next;
        }
        self.walk(at, end)
    }

    /// Lays the piece from point `at` to point `end` of the last chain, split where it
    /// crosses a constraint (the pin's `constrain_existing` walk).
    fn walk(&mut self, mut at: u32, end: u32) -> Result<(), TessError> {
        if at == end {
            return Err(self.arrangement());
        }
        loop {
            let (a, b) = (self.xy(at)?, self.xy(end)?);
            let (ua, ub) = (self.uv(at)?, self.uv(end)?);
            let count = self.s.segments.len() + self.pieces.len();
            *self.work = self.work.saturating_add(count);
            if *self.work > MAX_WORK {
                return Err(self.arrangement());
            }
            self.charge(count)?;
            let mut best: Option<(f64, [u32; 2], bool)> = None;
            let mut parallel = false;
            let (lo, hi) = (
                Point2::new(a.x.min(b.x), a.y.min(b.y)),
                Point2::new(a.x.max(b.x), a.y.max(b.y)),
            );
            for &[x, y] in self.s.segments.iter().chain(self.pieces.iter()) {
                if x == at || x == end || y == at || y == end {
                    continue;
                }
                let (p, q) = (self.xy(x)?, self.xy(y)?);
                // perf: most are wholly to one side, which needs no predicate.
                let apart = (p.x < lo.x && q.x < lo.x)
                    || (p.x > hi.x && q.x > hi.x)
                    || (p.y < lo.y && q.y < lo.y)
                    || (p.y > hi.y && q.y > hi.y);
                if apart {
                    continue;
                }
                let flat = crosses(a, b, p, q);
                // perf: only a coarse chart's two planes can differ by more than a weld.
                if !flat && !self.coarse {
                    continue;
                }
                let (up, uq) = (self.uv(x)?, self.uv(y)?);
                let sure = !self.coarse || crosses(ua, ub, up, uq) == flat;
                if !flat && sure {
                    continue;
                }
                let Some(fraction) = crossing(ua, ub, up, uq) else {
                    parallel = true;
                    continue;
                };
                if best.is_none_or(|(f, ..)| fraction < f) {
                    best = Some((fraction, [x, y], sure));
                }
            }
            // A point already on the piece but for rounding (a station of another path) is on
            // it: the piece runs through it, the nearest first.
            if let Some((f, k)) = self.through(at, end)?
                && best.is_none_or(|(g, ..)| f <= g)
            {
                self.pieces.push([at, k]);
                self.chain_push(k)?;
                at = k;
                continue;
            }
            // One laid along this piece but for rounding ends on it, and was met above; the
            // others are not placed.
            if parallel {
                return Err(self.arrangement());
            }
            let Some((fraction, [x, y], sure)) = best else {
                self.pieces.push([at, end]);
                self.chain_push(end)?;
                return Ok(());
            };
            // The chart and the triangulation's plane differ on whether they cross: the lines may
            // then meet outside either, even at a point already there, which is on neither.
            if !sure {
                return Err(self.arrangement());
            }
            let spot = Spot {
                from: ua,
                off: [fraction * (ub.x - ua.x), fraction * (ub.y - ua.y)],
            };
            let point = spot.point();
            if !(point.x.is_finite() && point.y.is_finite()) {
                return Err(self.arrangement());
            }
            // A path that starts at a rim's station read through a circle's angle runs some
            // units in the last place beside one drawn at the chart's own value: where the
            // crossing is a point already there but for that, it is that point.
            let middle = match self.known(spot)? {
                Some(k) => k,
                None => self.add(spot)?,
            };
            if middle != at && middle != end && !nearer(self.uv(middle)?, ua, ub, self.scale) {
                return Err(self.arrangement());
            }
            if middle != x && middle != y {
                self.split([x, y], middle)?;
            }
            // The constraint now ends here, so each turn leaves one fewer to cross.
            if middle == at {
                if middle == x || middle == y {
                    return Err(self.arrangement());
                }
                continue;
            }
            self.pieces.push([at, middle]);
            self.chain_push(middle)?;
            if middle == end {
                return Ok(());
            }
            at = middle;
        }
    }

    /// Splits the paths' pieces that run through the new point `m` but for rounding at it,
    /// each once however many paths share it.
    fn rest(&mut self, m: u32) -> Result<(), TessError> {
        self.charge(self.pieces.len())?;
        let p = self.uv(m)?;
        let mut through = Vec::new();
        // perf: one pass of the pieces a new point, beside the walk's own.
        let plain = self.bent.is_empty() && !self.coarse;
        for &[x, y] in self.pieces.iter() {
            let (a, b) = (self.uv(x)?, self.uv(y)?);
            if plain {
                if along(a, b, p, self.slack, self.scale).is_some() {
                    through.push([x.min(y), x.max(y)]);
                }
                continue;
            }
            let (slack, wide) = Self::reach(self.slack, self.bent, [x, y, m]);
            let on = along(a, b, p, slack, self.scale).is_some();
            if (on && wide) || (!on && x != m && y != m && flat_on(a, b, p, self.scale)) {
                return Err(self.arrangement());
            }
            if on {
                through.push([x.min(y), x.max(y)]);
            }
        }
        through.sort_unstable();
        through.dedup();
        for piece in through {
            self.split(piece, m)?;
        }
        Ok(())
    }

    fn chain_push(&mut self, k: u32) -> Result<(), TessError> {
        let lost = self.lost();
        self.chains.last_mut().ok_or(lost)?.push(k);
        Ok(())
    }

    /// Splits every constraint and every chain's piece `[x, y]` (either way round) at `m`.
    fn split(&mut self, [x, y]: [u32; 2], m: u32) -> Result<(), TessError> {
        // A chain holds one point more than it has pieces.
        self.charge(self.s.segments.len() + 2 * self.pieces.len() + self.chains.len())?;
        for list in [&mut self.s.segments, &mut *self.pieces] {
            let mut added = Vec::new();
            for seg in list.iter_mut() {
                if *seg == [x, y] || *seg == [y, x] {
                    let [p, q] = *seg;
                    *seg = [p, m];
                    added.push([m, q]);
                }
            }
            list.extend(added);
        }
        split_chains(self.chains, [x, y], m);
        Ok(())
    }
}

/// A face's points filed by cell of its chart, for the few near a place or a piece.
struct Near {
    lo: [f64; 2],
    span: [f64; 2],
    /// Cells a side.
    side: usize,
    cells: Vec<Vec<u32>>,
}

impl Near {
    /// `uv` filed in about a cell a point.
    fn new(net: &NurbsSurface<3>, uv: &[Point2]) -> Self {
        let d = net.domain();
        let side = uv.len().isqrt().clamp(1, MAX_CELLS);
        let mut out = Self {
            lo: [d.x_min(), d.y_min()],
            span: [d.x_max() - d.x_min(), d.y_max() - d.y_min()],
            side,
            cells: vec![Vec::new(); side * side],
        };
        for (k, &p) in (0_u32..).zip(uv) {
            out.file(k, p);
        }
        out
    }

    /// The cell along `axis` that holds `x`: never falling as `x` rises (each step rounds to
    /// nearest), so the cells of a range's ends and those between hold every point in it.
    fn cell(&self, axis: usize, x: f64) -> usize {
        let (Some(lo), Some(span)) = (self.lo.get(axis), self.span.get(axis)) else {
            return 0;
        };
        let at = (x - lo) / span * self.side as f64;
        // Saturates: below the first cell is the first, and `min` holds the last.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let k = at as usize;
        k.min(self.side - 1)
    }

    fn file(&mut self, k: u32, p: Point2) {
        let at = self.cell(1, p.y) * self.side + self.cell(0, p.x);
        if let Some(cell) = self.cells.get_mut(at) {
            cell.push(k);
        }
    }

    /// Hands `each` every point of `uv` in the box `lo` to `hi`, and some about it. How many
    /// points and cells that read.
    fn over(
        &self,
        [u0, v0]: [f64; 2],
        [u1, v1]: [f64; 2],
        uv: &[Point2],
        mut each: impl FnMut(u32, Point2),
    ) -> usize {
        let mut seen = 0;
        let (i0, i1) = (self.cell(0, u0), self.cell(0, u1));
        for j in self.cell(1, v0)..=self.cell(1, v1) {
            let row = self.cells.get(j * self.side + i0..=j * self.side + i1);
            for cell in row.unwrap_or_default() {
                seen += 1 + cell.len();
                for &k in cell {
                    if let Some(&p) = uv.get(k as usize) {
                        each(k, p);
                    }
                }
            }
        }
        seen
    }
}

/// How near two points of a chart are one place of it but for rounding, by axis: within `ulps`
/// units in the last place of the axis's larger end, and no more than half of `zone` apart on
/// the surface along it, by the largest first partial anywhere on the chart. So a point taken
/// for another is a rounding away in the chart and within `zone` of it in space, along the
/// whole way between them. A chart far from its origin, where a rounding is a real length,
/// takes only equal points; so does one whose partials have no bound.
fn chart_slack(net: &NurbsSurface<3>, ulps: f64, zone: f64) -> [f64; 2] {
    let d = net.domain();
    let ranges = [[d.x_min(), d.x_max()], [d.y_min(), d.y_max()]];
    let whole = ranges.map(|[lo, hi]| Ivl::new(lo, hi));
    let Ok(jet) = net.partials_over::<1>(whole, 0, About::Middle) else {
        return [0.0; 2];
    };
    let within = |[lo, hi]: [f64; 2], partial: Option<[Ivl; 3]>| {
        let speed = partial.map_or(f64::INFINITY, grid::norm);
        crate::edge::rounding(lo, hi, ulps, speed, 0.5 * zone)
    };
    let [u, v] = ranges;
    [within(u, jet.get(1, 0)), within(v, jet.get(0, 1))]
}

/// Whether a rounding of the chart is more than `slack` on either axis: so too in the scaled
/// `uv` the triangulation works in, where a point may then fall on or over a piece it is
/// beside.
fn coarse(net: &NurbsSurface<3>, [du, dv]: [f64; 2]) -> bool {
    let d = net.domain();
    let ulp = |lo: f64, hi: f64| f64::EPSILON * lo.abs().max(hi.abs());
    ulp(d.x_min(), d.x_max()) > du || ulp(d.y_min(), d.y_max()) > dv
}

/// Whether the triangulation finds `p` on the piece from `a` to `b`: exactly on it, inside its
/// ends, in the scaled `uv` as rounded.
fn flat_on(a: Point2, b: Point2, p: Point2, (su, sv): (f64, f64)) -> bool {
    let [a, b, p] = [a, b, p].map(|q| Point2::new(q.x * su, q.y * sv));
    let inside = |a: f64, b: f64, p: f64| a.min(b) <= p && p <= a.max(b);
    p != a
        && p != b
        && inside(a.x, b.x, p.x)
        && inside(a.y, b.y, p.y)
        && orient2d(a, b, p) == Ordering::Equal
}

/// Whether `p` is nearer `b` than `a` is, in the scaled `uv`: a chart's own numbers may be so
/// unlike along its two axes that a rounding on one is longer than all of the other.
fn nearer(p: Point2, a: Point2, b: Point2, (su, sv): (f64, f64)) -> bool {
    let off = |q: Point2| {
        let (x, y) = ((q.x - b.x) * su, (q.y - b.y) * sv);
        x * x + y * y
    };
    off(p) < off(a)
}

/// How far along the piece `a b` the point `p` is, as a share of it strictly inside, where `p`
/// is on it within `slack` on both axes. The share is that of the nearest point in the scaled
/// `uv`, as in [`nearer`]. How far off `p` is is measured from `a`, never from the chart's
/// origin, where both would round; within that measure's own rounding of the slack, only a
/// point exactly on the line is on the piece.
#[inline]
fn along(a: Point2, b: Point2, p: Point2, slack: [f64; 2], (su, sv): (f64, f64)) -> Option<f64> {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let (wx, wy) = (dx * su * su, dy * sv * sv);
    let (px, py) = (p.x - a.x, p.y - a.y);
    let (way, whole) = (px * wx + py * wy, dx * wx + dy * wy);
    // perf: most pieces end before `p` or start after it, which needs no division.
    if !(way > 0.0 && way < whole) {
        return None;
    }
    on_line([a, b, p], [dx, dy], [px, py], [wx, wy], whole, slack)
}

/// The rest of [`along`], for a `p` between the ends of the piece `a b`: `d` the piece, `off`
/// from `a` to `p`, `w` the piece in the scaled `uv`'s measure and `whole` its square there.
// perf: apart, so the scans take in only the first test.
#[inline(never)]
fn on_line(
    [a, b, p]: [Point2; 3],
    [dx, dy]: [f64; 2],
    [px, py]: [f64; 2],
    [wx, wy]: [f64; 2],
    whole: f64,
    slack: [f64; 2],
) -> Option<f64> {
    let t = (px * wx + py * wy) / whole;
    // The dividend and `whole` are sums of products of six roundings each, and `t` their quotient:
    // 13 half ulps of the terms' size, under 8 ulps. Then a difference, a product and `px`'s.
    let dt = 8.0 * f64::EPSILON * ((px * wx).abs() + (py * wy).abs()) / whole;
    let off = |d: f64, p: f64| {
        let q = t * d;
        let err = dt * d.abs() + 2.0 * f64::EPSILON * (q.abs() + p.abs());
        ((q - p).abs(), err)
    };
    let ((x, ex), (y, ey)) = (off(dx, px), off(dy, py));
    let on = (x + ex <= slack[0] && y + ey <= slack[1])
        || (x <= slack[0] + ex && y <= slack[1] + ey && orient2d(a, b, p) == Ordering::Equal);
    (t > 0.0 && on).then_some(t)
}

/// Whether the pieces `a b` and `p q` cross at a point inside both.
fn crosses(a: Point2, b: Point2, p: Point2, q: Point2) -> bool {
    let opposite = |s: Ordering, t: Ordering| {
        matches!(
            (s, t),
            (Ordering::Less, Ordering::Greater) | (Ordering::Greater, Ordering::Less)
        )
    };
    opposite(orient2d(a, b, p), orient2d(a, b, q)) && opposite(orient2d(p, q, a), orient2d(p, q, b))
}

/// Where along `a b` it crosses `p q`, as a fraction of it (the pin's), `None` for pieces too
/// near parallel ([`PARALLEL_ULPS`]).
fn crossing(a: Point2, b: Point2, p: Point2, q: Point2) -> Option<f64> {
    let (dx, dy, ex, ey) = (b.x - a.x, b.y - a.y, q.x - p.x, q.y - p.y);
    let determinant = dx * ey - dy * ex;
    if determinant.abs() <= PARALLEL_ULPS * f64::EPSILON * ((dx * ey).abs() + (dy * ex).abs()) {
        return None;
    }
    let fraction = ((p.x - a.x) * ey - (p.y - a.y) * ex) / determinant;
    fraction.is_finite().then_some(fraction)
}

/// `face`'s chart, `[[u0, u1], [v0, v1]]`: the whole domain of a NURBS surface, bounded by one
/// loop of four straight pcurves each from a corner of it to the next (the pin's
/// `rectangle`), so a station off the boundary is inside and one on it is an edge's.
fn rectangle(face: Face<'_>, zone: f64) -> Result<[[f64; 2]; 2], TessError> {
    let fault = |fault| {
        TessError::Unsupported(TessUnsupported::GuidedChart {
            face: face_index(face.id()),
            fault,
        })
    };
    let Surface::Nurbs(net) = face.surface() else {
        return Err(fault(ChartFault::NotSpline));
    };
    let domain = net.domain();
    let (u0, u1, v0, v1) = (
        domain.x_min(),
        domain.x_max(),
        domain.y_min(),
        domain.y_max(),
    );
    if ![u0, u1, v0, v1].iter().all(|x| x.is_finite()) || u1 <= u0 || v1 <= v0 {
        return Err(fault(ChartFault::Interval));
    }
    let mut loops = face.loops();
    let (Some(only), None) = (loops.next(), loops.next()) else {
        return Err(fault(ChartFault::Loop));
    };
    if only.uses().count() != 4 {
        return Err(fault(ChartFault::Loop));
    }
    let corners = [
        Point2::new(u0, v0),
        Point2::new(u1, v0),
        Point2::new(u1, v1),
        Point2::new(u0, v1),
    ];
    let mut arc = None;
    let mut used = Vec::with_capacity(4);
    let mut previous = None;
    let mut first = None;
    for u in only.uses() {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return Err(fault(ChartFault::NotStraight));
        };
        if !straight(curve) {
            return Err(fault(ChartFault::NotStraight));
        }
        let (lo, hi) = (interval.min(), interval.max());
        let (a, b) = match u.sense() {
            Sense::Forward => (lo, hi),
            Sense::Reversed => (hi, lo),
        };
        let (a, b) = (curve.point(a), curve.point(b));
        // The arc map reaches a corner by its tangent, some units in the last place off; the
        // other sides are the corners' own numbers.
        let [du, dv] = if matches!(curve, Curve2::AngleLine(_)) {
            *arc.get_or_insert_with(|| chart_slack(net, ARC_ULPS, zone))
        } else {
            [0.0; 2]
        };
        let corner = |p: Point2| {
            corners
                .iter()
                .position(|c| (c.x - p.x).abs() <= du && (c.y - p.y).abs() <= dv)
                .ok_or_else(|| fault(ChartFault::NotCorner))
        };
        let (ia, ib) = (corner(a)?, corner(b)?);
        let side = [ia.min(ib), ia.max(ib)];
        if ((ia + 1) % 4 != ib && (ib + 1) % 4 != ia)
            || previous.is_some_and(|p| p != ia)
            || used.contains(&side)
        {
            return Err(fault(ChartFault::NotClosed));
        }
        used.push(side);
        first.get_or_insert(ia);
        previous = Some(ib);
    }
    if first != previous {
        return Err(fault(ChartFault::NotClosed));
    }
    Ok([[u0, u1], [v0, v1]])
}

/// Whether a pcurve is a straight segment: a line, a clamped degree-1 NURBS of two points
/// (the pin's linear spline pcurve), or a circle's own angle along a net's iso line, straight
/// at the arc map's pace (a patch on a circular rim, PF6637).
fn straight(curve: &Curve2) -> bool {
    match curve {
        Curve2::Line(_) => true,
        Curve2::Nurbs(c) => {
            c.degree() == 1 && c.points().len() == 2 && c.knot_vector().is_clamped()
        }
        Curve2::AngleLine(l) => l.arcs().is_mobius() && l.rate() == 0.0,
        _ => false,
    }
}

/// The display mesh of `body` under `spec` with each of `guides` held as triangle sides
/// (the pin's `mesh_with_guides`): every face meshed as [`crate::plan`] meshes it, each guide's
/// edge stations made samples of their edges, and each face's paths constraints of its
/// triangulation, refined to the grid's proved bound as any other triangles are.
///
/// Beside [`crate::plan`]'s charges, `budget` pays a unit for each piece-against-constraint
/// test and each point, cell and piece the placement reads.
///
/// # Errors
///
/// - [`TessRefusal::Guide`]: more than 64 faces, or 20 000 guides or stations; a path of
///   fewer than two stations; a face that is not live; an edge station off its face's edges
///   or interval, or on an edge the face uses twice; a surface station not strictly inside
///   its chart; a spec that shapes to a smallest angle; more than 200 000 mesh points.
/// - [`TessUnsupported::GuidedChart`] for a face that is not a spline rectangle;
///   [`TessUnsupported::GuideArrangement`] for crossings not placed exactly, or paths too
///   near each other to tell apart on a chart whose roundings are longer than the zone.
/// - The reason of the first face or edge [`crate::plan`] leaves out: the pin refuses an
///   incomplete plan.
/// - [`TessError::Exhausted`], [`TessError::Cancelled`] and [`crate::plan`]'s defects;
///   [`TessDefect::GuideLost`] for a guide not held by the triangles.
pub fn mesh_with_guides(
    body: &Brep,
    spec: &TessSpec,
    guides: &[DisplayGuide],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<GuidedMesh, TessError> {
    let refuse =
        |guide: Option<usize>, fault| TessError::Refused(TessRefusal::Guide { guide, fault });
    if spec.min_angle().is_some() {
        return Err(refuse(None, GuideFault::Shaped));
    }
    let faces = body.faces().len();
    if faces == 0 || faces > MAX_FACES {
        return Err(refuse(None, GuideFault::TooMany { count: faces }));
    }
    if guides.len() > MAX_STATIONS {
        return Err(refuse(
            None,
            GuideFault::TooMany {
                count: guides.len(),
            },
        ));
    }
    let count = guides.iter().map(|g| g.points.len()).sum::<usize>();
    if count > MAX_STATIONS {
        return Err(refuse(None, GuideFault::TooMany { count }));
    }
    if let Some(k) = guides.iter().position(|g| g.points.len() < 2) {
        return Err(refuse(Some(k), GuideFault::Short));
    }
    let zone = spec.resolution().zone().mm();
    let mut charts = BTreeMap::new();
    for face in body.faces() {
        charts.insert(face.id(), rectangle(face, zone)?);
    }
    let mut stations: Vec<Vec<f64>> = vec![Vec::new(); body.edge_slots()];
    let mut slacks: BTreeMap<EdgeId, f64> = BTreeMap::new();
    let mut by_face: BTreeMap<FaceId, Vec<(usize, Vec<Station>)>> = BTreeMap::new();
    for (k, guide) in guides.iter().enumerate() {
        let (Some(face), Some(&[[u0, u1], [v0, v1]])) = (
            body.face(face_id(guide.face)),
            charts.get(&face_id(guide.face)),
        ) else {
            return Err(refuse(Some(k), GuideFault::NoFace));
        };
        let mut path = Vec::with_capacity(guide.points.len());
        for point in &guide.points {
            path.push(match *point {
                DisplayGuidePoint::Surface(uv) => {
                    let normal = [(uv.x - u0) / (u1 - u0), (uv.y - v0) / (v1 - v0)];
                    if normal
                        .iter()
                        .any(|x| !x.is_finite() || *x <= 0.0 || *x >= 1.0)
                    {
                        return Err(refuse(Some(k), GuideFault::Boundary));
                    }
                    Station::Uv(uv)
                }
                DisplayGuidePoint::Edge { edge, parameter } => {
                    let uses = face
                        .loops()
                        .flat_map(scx_brep::Loop::uses)
                        .filter(|u| u.edge().id() == edge_id(edge))
                        .count();
                    match uses {
                        0 => return Err(refuse(Some(k), GuideFault::Edge)),
                        1 => {}
                        _ => return Err(refuse(Some(k), GuideFault::Ambiguous)),
                    }
                    let shape = body.edge(edge_id(edge)).and_then(|e| match e.shape() {
                        EdgeShape::Curve { curve, interval } => {
                            Some((curve, [interval.min(), interval.max()]))
                        }
                        EdgeShape::Collapsed => None,
                    });
                    let Some((curve, [lo, hi])) = shape.filter(|_| parameter.is_finite()) else {
                        return Err(refuse(Some(k), GuideFault::Edge));
                    };
                    if parameter < lo || parameter > hi {
                        return Err(refuse(Some(k), GuideFault::Edge));
                    }
                    // Stations a rounding apart are made one sample as they are inserted.
                    if let Some(list) = stations.get_mut(edge.index()) {
                        list.push(parameter);
                    }
                    Station::Edge {
                        edge: edge_id(edge),
                        at: parameter,
                        ends: [lo, hi],
                        slack: *slacks
                            .entry(edge_id(edge))
                            .or_insert_with(|| crate::edge::station_slack(curve, lo, hi, zone)),
                    }
                }
            });
        }
        by_face
            .entry(face_id(guide.face))
            .or_default()
            .push((k, path));
    }
    let face_guides: Vec<FaceGuides> = by_face
        .into_iter()
        .map(|(face, paths)| FaceGuides {
            face,
            paths,
            out: Mutex::new(Vec::new()),
        })
        .collect();
    let (mesh, stats) = plan_with(body, spec, &stations, &face_guides, budget, stop)?;
    if let Some(refused) = stats.unsampled_edges.first() {
        return Err(refused.reason);
    }
    if let Some(refused) = stats.unmeshed.first() {
        return Err(refused.reason);
    }
    if mesh.positions.len() > MAX_PLAN_NODES {
        return Err(refuse(
            None,
            GuideFault::TooMany {
                count: mesh.positions.len(),
            },
        ));
    }
    let mut out = vec![Vec::new(); guides.len()];
    for fg in face_guides {
        let face = fg.face;
        let lost = || {
            TessError::Defect(TessDefect::GuideLost {
                face: face_index(face),
            })
        };
        let paths = fg.out.into_inner().map_err(|_| lost())?;
        if paths.len() != fg.paths.len() {
            return Err(lost());
        }
        for ((k, _), points) in fg.paths.iter().zip(paths) {
            *out.get_mut(*k).ok_or_else(lost)? = points;
        }
    }
    Ok(GuidedMesh { mesh, guides: out })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use std::sync::Arc;

    use scx_brep::{Document, Edge};
    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, ParamAxis};
    use scx_testkit::bodies::{Kind, generate};
    use scx_testkit::mesh as oracle;

    use super::*;

    /// The bump's control heights across the top (nurbs.rs's `u` profile, a C1 quadratic).
    const KNOTS: [f64; 7] = [0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0];
    const BUMP: [f64; 4] = [0.0, 1.0, 0.6, 0.0];
    const H: f64 = 0.4;
    /// The default resolution's zone, mm.
    const ZONE: f64 = 1e-6;
    /// 2^40: a unit in the last place there is 1/4096.
    const FAR: f64 = 1_099_511_627_776.0;

    fn greville(lo: f64, hi: f64) -> Vec<f64> {
        (0..KNOTS.len() - 3)
            .map(|i| lo + 0.5 * (KNOTS[i + 1] + KNOTS[i + 2]) * (hi - lo))
            .collect()
    }

    /// The seed-0 block with every face a NURBS chart over its plane's `uv` box: the sides
    /// bilinear, the top a C1 quadratic bump that is flat along its rim. With `nurbs` false,
    /// the block as it is, of planes. Returns the body and its top face.
    fn block(nurbs: bool) -> (Brep, FaceId) {
        let doc = Document::default();
        let found = generate(Kind::Block, 0, 1).unwrap().draft;
        let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let top = found
            .faces()
            .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
            .unwrap()
            .id();
        let ids: Vec<FaceId> = found.faces().map(Face::id).collect();
        let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
        if nurbs {
            for id in ids {
                let rec = d.face_mut(id).unwrap();
                let Surface::Plane(plane) = rec.surface.clone() else {
                    panic!("the block's faces are planes");
                };
                let flat = Surface::Plane(plane);
                let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
                // Each face's pcurves run round the unit square exactly (its `uv_box` is
                // padded by a rounding): the chart is that square.
                let (u0, u1, v0, v1) = (0.0, 1.0, 0.0, 1.0);
                let surface = if id == top {
                    let p0 = at(0.0, 0.0);
                    let n: Vec3 = (at(1.0, 0.0) - p0)
                        .cross(at(0.0, 1.0) - p0)
                        .normalized()
                        .unwrap()
                        .into();
                    let (xu, xv) = (greville(u0, u1), greville(v0, v1));
                    let mut pts = Vec::new();
                    for (i, &u) in xu.iter().enumerate() {
                        for (j, &v) in xv.iter().enumerate() {
                            let p = at(u, v) + n * (H * BUMP[i] * BUMP[j]);
                            pts.push([p.x, p.y, p.z]);
                        }
                    }
                    let scale = |lo: f64, hi: f64| {
                        KnotVector::new(2, KNOTS.iter().map(|t| lo + t * (hi - lo)).collect())
                            .unwrap()
                    };
                    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
                    NurbsSurface::new(scale(u0, u1), scale(v0, v1), net, None).unwrap()
                } else {
                    let pts = [at(u0, v0), at(u0, v1), at(u1, v0), at(u1, v1)]
                        .map(|p| [p.x, p.y, p.z])
                        .to_vec();
                    let k = |lo: f64, hi: f64| KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
                    NurbsSurface::new(k(u0, u1), k(v0, v1), Net::new(2, 2, pts).unwrap(), None)
                        .unwrap()
                };
                rec.surface = Surface::Nurbs(Arc::new(surface));
            }
        }
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, top)
    }

    fn spec() -> TessSpec {
        TessSpec::new(Length::from_mm(0.005), Resolution::default())
            .unwrap()
            .with_angle(crate::DISPLAY_ANGLE)
            .unwrap()
    }

    fn run(body: &Brep, guides: &[DisplayGuide]) -> Result<GuidedMesh, TessError> {
        mesh_with_guides(
            body,
            &spec(),
            guides,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// The top's four edges, each with its interval.
    fn rim(body: &Brep, top: FaceId) -> Vec<(Edge<'_>, [f64; 2])> {
        body.face(top)
            .unwrap()
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(|u| {
                let e = u.edge();
                let EdgeShape::Curve { interval, .. } = e.shape() else {
                    panic!("a curve");
                };
                (e, [interval.min(), interval.max()])
            })
            .collect()
    }

    /// The point `(x, y)` of the top's unit-square chart.
    fn mid_uv(_: &Brep, _: FaceId, x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn index_of(mesh: &Mesh, p: Point3) -> u32 {
        u32::try_from(mesh.positions.iter().position(|q| *q == p).unwrap()).unwrap()
    }

    #[test]
    fn guides_run_along_triangle_sides_shared_across_the_rim() {
        let (body, top) = block(true);
        let rim = rim(&body, top);
        let (e0, [lo0, hi0]) = rim[0];
        let (e2, [lo2, hi2]) = rim[2];
        let t0 = lo0 + 0.37 * (hi0 - lo0);
        let t2 = lo2 + 0.61 * (hi2 - lo2);
        // One path from edge to opposite edge through the middle, one across it.
        let across = DisplayGuide {
            face: face_index(top),
            points: vec![
                DisplayGuidePoint::Edge {
                    edge: crate::edge_index(e0.id()),
                    parameter: t0,
                },
                DisplayGuidePoint::Surface(mid_uv(&body, top, 0.45, 0.52)),
                DisplayGuidePoint::Edge {
                    edge: crate::edge_index(e2.id()),
                    parameter: t2,
                },
            ],
        };
        let cross = DisplayGuide {
            face: face_index(top),
            points: vec![
                DisplayGuidePoint::Surface(mid_uv(&body, top, 0.1, 0.3)),
                DisplayGuidePoint::Surface(mid_uv(&body, top, 0.9, 0.7)),
            ],
        };
        let g = run(&body, &[across, cross]).unwrap();
        let m = oracle::Mesh {
            vertices: g.mesh.positions.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: g.mesh.triangles.clone(),
        };
        let v = oracle::violations(&m, oracle::Limits::default());
        assert!(v.is_empty(), "{v:?}");
        for (_, bound) in &g.mesh.chord_bound {
            assert!(bound.mm() <= 0.005 * (1.0 + 1e-9), "{bound:?}");
        }
        assert_eq!(g.guides.len(), 2);
        // Every consecutive two of a guide's points are a side of one of the top's triangles.
        let mut sides = HashSet::new();
        for (t, f) in g.mesh.triangles.iter().zip(&g.mesh.face_of) {
            if *f == face_index(top) {
                for [p, q] in [[t[0], t[1]], [t[1], t[2]], [t[2], t[0]]] {
                    sides.insert([p.min(q), p.max(q)]);
                }
            }
        }
        for path in &g.guides {
            assert!(path.len() >= 2);
            for w in path.windows(2) {
                let (a, b) = (index_of(&g.mesh, w[0]), index_of(&g.mesh, w[1]));
                assert!(sides.contains(&[a.min(b), a.max(b)]), "{a} {b}");
            }
        }
        // The edge stations are the edges' curve points, and nodes of their polylines, so
        // the side faces share them.
        let station = |e: Edge<'_>, t: f64| {
            let EdgeShape::Curve { curve, .. } = e.shape() else {
                panic!("a curve");
            };
            curve.point(t)
        };
        let (first, last) = (g.guides[0][0], *g.guides[0].last().unwrap());
        assert_eq!(first, station(e0, t0));
        assert_eq!(last, station(e2, t2));
        for (e, p) in [(e0, first), (e2, last)] {
            let line = g
                .mesh
                .edges
                .iter()
                .find(|l| l.edge == crate::edge_index(e.id()))
                .unwrap();
            assert!(line.points.contains(&index_of(&g.mesh, p)));
        }
        // The two paths cross at one node of both.
        let crossing = g.guides[1]
            .iter()
            .filter(|p| g.guides[0].contains(p))
            .count();
        assert_eq!(crossing, 1);
    }

    #[test]
    fn no_guides_is_the_plain_plan() {
        let (body, _) = block(true);
        let g = run(&body, &[]).unwrap();
        let (mesh, stats) =
            crate::plan(&body, &spec(), &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(stats.unmeshed.is_empty());
        assert_eq!(g.mesh, mesh);
        assert!(g.guides.is_empty());
    }

    #[test]
    fn refusals_name_the_guide_and_fault() {
        let (body, top) = block(true);
        let rim = rim(&body, top);
        let inside = DisplayGuidePoint::Surface(mid_uv(&body, top, 0.5, 0.5));
        let fault = |r: Result<GuidedMesh, TessError>| match r {
            Err(TessError::Refused(TessRefusal::Guide { fault, .. })) => fault,
            other => panic!("{other:?}"),
        };
        // A path of one station.
        let short = DisplayGuide {
            face: face_index(top),
            points: vec![inside],
        };
        assert_eq!(fault(run(&body, &[short])), GuideFault::Short);
        // A surface station on the chart's boundary.
        let edge_uv = DisplayGuide {
            face: face_index(top),
            points: vec![
                inside,
                DisplayGuidePoint::Surface(mid_uv(&body, top, 0.0, 0.5)),
            ],
        };
        assert_eq!(fault(run(&body, &[edge_uv])), GuideFault::Boundary);
        // An edge the top does not use.
        let other = body
            .edges()
            .find(|e| rim.iter().all(|(r, _)| r.id() != e.id()))
            .unwrap();
        let off = DisplayGuide {
            face: face_index(top),
            points: vec![
                inside,
                DisplayGuidePoint::Edge {
                    edge: crate::edge_index(other.id()),
                    parameter: 0.0,
                },
            ],
        };
        assert_eq!(fault(run(&body, &[off])), GuideFault::Edge);
        // A parameter past the edge's interval, and one not finite.
        let (e, [_, hi]) = rim[1];
        for parameter in [hi + 1.0, f64::NAN] {
            let past = DisplayGuide {
                face: face_index(top),
                points: vec![
                    inside,
                    DisplayGuidePoint::Edge {
                        edge: crate::edge_index(e.id()),
                        parameter,
                    },
                ],
            };
            assert_eq!(fault(run(&body, &[past])), GuideFault::Edge);
        }
        // A shaping spec.
        let shaped = spec().with_min_angle(0.3).unwrap();
        let r = mesh_with_guides(&body, &shaped, &[], &mut Budget::unlimited(), &Stop::new());
        assert_eq!(fault(r), GuideFault::Shaped);
        // A body of planes is not a spline chart.
        let (planes, _) = block(false);
        let r = run(&planes, &[]);
        assert!(
            matches!(
                r,
                Err(TessError::Unsupported(TessUnsupported::GuidedChart {
                    fault: ChartFault::NotSpline,
                    ..
                }))
            ),
            "{r:?}"
        );
    }

    #[test]
    fn edge_stations_become_samples_of_their_edge() {
        let (body, top) = block(true);
        let (e, [lo, hi]) = rim(&body, top)[0];
        let spec = spec();
        let mut plain =
            crate::sample_edge(e, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let before = plain.params().to_vec();
        let t = lo + 0.123 * (hi - lo);
        crate::edge::insert_parameters(e, &mut plain, &[t, lo, hi, t], ZONE).unwrap();
        assert_eq!(
            plain.params().len(),
            before.len() + usize::from(!before.contains(&t))
        );
        assert!(plain.params().windows(2).all(|w| w[0] < w[1]));
        let k = plain.params().iter().position(|p| *p == t).unwrap();
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("a curve");
        };
        assert_eq!(plain.points()[k], curve.point(t));
        assert!(crate::edge::insert_parameters(e, &mut plain, &[hi + 1.0], ZONE).is_err());
    }

    /// The chart's `v` is 2^-37 wide, so a rounding of `u` is longer than all of it: a path some
    /// roundings of `u` beside another still runs through its nodes, and one across both meets
    /// them there.
    #[test]
    fn paths_a_rounding_apart_are_one_on_a_narrow_chart() {
        let (body, top) = block(true);
        let narrow = 8.0 / FAR;
        let b = recharted(&body, top, [0.0, 1.0], [0.0, narrow]);
        let on = |x: f64, y: f64| Point2::new(x, y * narrow);
        let guide = |points: &[[f64; 2]]| DisplayGuide {
            face: face_index(top),
            points: points
                .iter()
                .map(|&[x, y]| DisplayGuidePoint::Surface(on(x, y)))
                .collect(),
        };
        let p = b.face(top).unwrap().surface().point(on(0.35, 0.45));
        let e = 48.0 * f64::EPSILON;
        for off in [-e, e] {
            let guides = [
                guide(&[[0.35, 0.1], [0.35, 0.45], [0.35, 0.9]]),
                guide(&[[0.35 + off, 0.2], [0.35 - off, 0.8]]),
                guide(&[[0.1, 0.45], [0.6, 0.45]]),
            ];
            let g = run(&b, &guides).unwrap_or_else(|e| panic!("{off}: {e:?}"));
            for guide in &g.guides {
                assert!(guide.iter().any(|q| (*q - p).length() < 1e-12), "{off}");
            }
            let near = g.mesh.positions.iter();
            let near = near.filter(|q| (**q - p).length() < 1e-9);
            assert_eq!(near.count(), 1, "{off}");
        }
    }

    /// A path from a rim station some roundings beside the chart's own middle line, and paths
    /// across that line at its own points: every crossing is one node of both.
    #[test]
    fn paths_a_rounding_apart_cross_at_one_node() {
        let (body, top) = block(true);
        let at = |x: f64, y: f64| DisplayGuidePoint::Surface(mid_uv(&body, top, x, y));
        let path = |points: Vec<DisplayGuidePoint>| DisplayGuide {
            face: face_index(top),
            points,
        };
        let e = 4.0 * f64::EPSILON;
        for off in [-e, e] {
            let g = run(
                &body,
                &[
                    path(vec![at(0.35, 0.1), at(0.35, 0.45), at(0.35, 0.9)]),
                    path(vec![at(0.35 + off, 0.2), at(0.35 - off, 0.8)]),
                    path(vec![at(0.1, 0.45), at(0.6, 0.45)]),
                ],
            )
            .unwrap();
            let mesh = &g.mesh;
            let p = body
                .face(top)
                .unwrap()
                .surface()
                .point(mid_uv(&body, top, 0.35, 0.45));
            for guide in &g.guides {
                assert!(guide.iter().any(|q| (*q - p).length() < 1e-12), "{off}");
            }
            let near = mesh.positions.iter().filter(|q| (**q - p).length() < 1e-9);
            assert_eq!(near.count(), 1, "{off}");
        }
    }

    /// Two guides from one place of a rim edge, their parameters some roundings apart, meet it
    /// at one node; one as near the edge's end, or a sample already there, takes that place.
    #[test]
    fn edge_stations_a_rounding_apart_are_one_node() {
        let (body, top) = block(true);
        let (e, [lo, hi]) = rim(&body, top)[0];
        let guide = |parameter: f64, x: f64| DisplayGuide {
            face: face_index(top),
            points: vec![
                DisplayGuidePoint::Edge {
                    edge: crate::edge_index(e.id()),
                    parameter,
                },
                DisplayGuidePoint::Surface(mid_uv(&body, top, x, 0.5)),
            ],
        };
        let ulp = f64::EPSILON * lo.abs().max(hi.abs());
        let t = lo + 0.3 * (hi - lo);
        let g = run(
            &body,
            &[
                guide(t, 0.4),
                guide(t + 8.0 * ulp, 0.6),
                guide(hi - 8.0 * ulp, 0.83),
            ],
        )
        .unwrap();
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("a curve");
        };
        assert_eq!(g.guides[0][0], g.guides[1][0]);
        assert_eq!(g.guides[0][0], curve.point(t));
        let end = g.guides[2][0];
        assert!(body.vertices().any(|v| v.point() == end), "{end:?}");

        let spec = spec();
        let mut s = crate::sample_edge(e, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        crate::edge::insert_parameters(e, &mut s, &[t], ZONE).unwrap();
        let before = s.params().to_vec();
        crate::edge::insert_parameters(e, &mut s, &[t + 8.0 * ulp], ZONE).unwrap();
        // The sample already there stays as it is: the edge's counts were proved with it.
        assert_eq!(s.params(), before);
        assert!(before.contains(&t));
    }

    /// `body` with `top`'s chart over `[u0, u1] x [v0, v1]` in place of the unit square, the
    /// surface's points the same.
    fn recharted(body: &Brep, top: FaceId, [u0, u1]: [f64; 2], [v0, v1]: [f64; 2]) -> Brep {
        let to = |p: Point2| Point2::new(u0 + p.x * (u1 - u0), v0 + p.y * (v1 - v0));
        let mut d = body.edit();
        let ends: BTreeMap<EdgeId, [f64; 2]> = rim(body, top)
            .into_iter()
            .map(|(e, ends)| (e.id(), ends))
            .collect();
        d.edit_face(top, |rec| {
            let Surface::Nurbs(net) = &rec.surface else {
                panic!("a net");
            };
            let knots = |axis, lo: f64, hi: f64| {
                let k = net.knot_vector(axis);
                let moved = k.knots().iter().map(|t| lo + t * (hi - lo)).collect();
                KnotVector::new(k.degree(), moved).unwrap()
            };
            let moved = NurbsSurface::new(
                knots(ParamAxis::U, u0, u1),
                knots(ParamAxis::V, v0, v1),
                net.points().clone(),
                None,
            );
            for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                let UseGeom::Pcurve { curve, interval } = &u.geom else {
                    panic!("a pcurve");
                };
                let [lo, hi] = ends[&u.edge];
                let line = [lo, hi].map(|t| to(curve.point(t)));
                u.geom = UseGeom::Pcurve {
                    curve: straight_over([lo, hi], line),
                    interval: *interval,
                };
                u.bound = None;
            }
            rec.surface = Surface::Nurbs(Arc::new(moved.unwrap()));
        })
        .unwrap();
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// The straight pcurve from `a` to `b` over `[lo, hi]`, exact at both ends.
    fn straight_over([lo, hi]: [f64; 2], [a, b]: [Point2; 2]) -> Curve2 {
        let knots = KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
        let line = NurbsCurve::new(knots, vec![[a.x, a.y], [b.x, b.y]], None).unwrap();
        Curve2::Nurbs(Arc::new(line))
    }

    /// Far from the origin a rounding of a chart is a real length: stations 1/1024 of the chart
    /// apart stay two nodes, as on the unit square, however the other axis is scaled.
    #[test]
    fn a_translated_or_scaled_chart_keeps_its_stations_apart() {
        let (body, top) = block(true);
        // As far as this body can go: a rounding of its pcurves there is still within 1e-5.
        let far = FAR / 8.0;
        let unit = [0.0, 1.0];
        let gap = 1.0 / 1024.0;
        // Each path turns at two stations `gap` apart, in `u` and then in `v`.
        let paths = [
            [[0.25, 0.25], [0.25 + gap, 0.25], [0.75, 0.375]],
            [[0.25, 0.75], [0.25, 0.75 - gap], [0.75, 0.625]],
        ];
        for (u, v) in [
            (unit, unit),
            ([far, far + 1.0], unit),
            (unit, [far, far + 1.0]),
            ([far, far + 1.0], [0.0, far]),
            ([0.0, far], unit),
            (unit, [0.0, 1.0 / far]),
        ] {
            // The chart's inner knots round there, so its surface is read afresh.
            let b = recharted(&body, top, u, v);
            let surface = b.face(top).unwrap().surface();
            let on =
                |[x, y]: [f64; 2]| Point2::new(u[0] + x * (u[1] - u[0]), v[0] + y * (v[1] - v[0]));
            let guides: Vec<DisplayGuide> = paths
                .iter()
                .map(|path| DisplayGuide {
                    face: face_index(top),
                    points: path.map(|p| DisplayGuidePoint::Surface(on(p))).to_vec(),
                })
                .collect();
            let g = run(&b, &guides).unwrap_or_else(|e| panic!("{u:?} {v:?}: {e:?}"));
            for (guide, path) in g.guides.iter().zip(&paths) {
                let mut from = 0;
                for &[x, y] in path {
                    let want = surface.point(on([x, y]));
                    let at = guide[from..]
                        .iter()
                        .position(|p| (*p - want).length() < 1e-9)
                        .unwrap_or_else(|| panic!("{u:?} {v:?}: no node at {x}, {y}"));
                    from += at + 1;
                }
            }
            for (_, bound) in &g.mesh.chord_bound {
                assert!(bound.mm() <= 0.005 * (1.0 + 1e-9), "{u:?} {v:?}: {bound:?}");
            }
        }
    }

    /// `body` with `top` flat: the bilinear patch of its corners.
    fn flattened(body: &Brep, top: FaceId) -> Brep {
        let mut d = body.edit();
        d.edit_face(top, |rec| {
            let pts = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]]
                .map(|[u, v]| rec.surface.point(Point2::new(u, v)))
                .map(|p| [p.x, p.y, p.z])
                .to_vec();
            let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let flat = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None);
            rec.surface = Surface::Nurbs(Arc::new(flat.unwrap()));
        })
        .unwrap();
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// A guide that starts one unit in the last place beside another, over the zone from it,
    /// and leads away: they share no point, wherever the chart is and whichever comes first.
    #[test]
    fn a_guide_beside_another_far_out_on_both_axes_does_not_join_it() {
        let (body, top) = block(true);
        let body = flattened(&body, top);
        let far = FAR / 8.0;
        let (q, h) = (1.0 / 128.0, 1.0 / 32768.0);
        let ab = [[0.25, 0.375], [0.25 + 2.0 * q, 0.375 + q]];
        // The second ends at the chart's point nearest 0.365 there, so it is one everywhere.
        let low = (0.365_f64 / h).round() * h;
        let down = [[0.25 + q + h, 0.375 + q / 2.0], [0.25 + q + h, low]];
        for [u, v] in [[0.0, 0.0], [far, 0.0], [0.0, far], [far, far]] {
            let b = recharted(&body, top, [u, u + 1.0], [v, v + 1.0]);
            let surface = b.face(top).unwrap().surface();
            let on = |[x, y]: [f64; 2]| Point2::new(u + x, v + y);
            for paths in [[ab, down], [down, ab]] {
                let guides = paths.map(|path| DisplayGuide {
                    face: face_index(top),
                    points: path.map(|p| DisplayGuidePoint::Surface(on(p))).to_vec(),
                });
                let g = run(&b, &guides).unwrap_or_else(|e| panic!("{u} {v}: {e:?}"));
                for (guide, path) in g.guides.iter().zip(paths) {
                    assert_eq!(guide[..], path.map(|p| surface.point(on(p))), "{u} {v}");
                }
            }
        }
    }

    /// Two guides 5/sqrt(218) of a unit in the last place apart, whose lines meet at an end of
    /// one, outside the other. The triangulation's plane, the chart scaled by 4/3 and rounded,
    /// has them cross: refused whichever comes first, not joined at that end.
    #[test]
    fn guides_that_cross_only_in_the_rounded_plane_are_refused() {
        let (body, top) = block(true);
        let far = FAR / 8.0;
        let chart = [far, far + 0.75];
        let b = recharted(&flattened(&body, top), top, chart, chart);
        let at = |k: f64| far + 0.25 + k / 32768.0;
        let ab = [[0.0, 0.0], [7.0, 13.0]];
        let cd = [[2.0, 3.0], [6.0, 9.0]];
        for paths in [[ab, cd], [cd, ab]] {
            let guides = paths.map(|path| DisplayGuide {
                face: face_index(top),
                points: path
                    .map(|[x, y]| DisplayGuidePoint::Surface(Point2::new(at(x), at(y))))
                    .to_vec(),
            });
            for alone in &guides {
                run(&b, core::slice::from_ref(alone)).unwrap();
            }
            assert_eq!(
                run(&b, &guides),
                Err(TessError::Unsupported(TessUnsupported::GuideArrangement {
                    face: face_index(top),
                })),
                "{paths:?}"
            );
        }
    }

    /// Far out, a step or a crossing half a unit in the last place from any point of the chart
    /// is not taken for the point it rounds to, nor that point, placed after, for it.
    #[test]
    fn a_place_the_chart_cannot_hold_joins_no_other() {
        let (body, top) = block(true);
        let far = FAR / 8.0;
        let b = recharted(&body, top, [far, far + 1.0], [far, far + 1.0]);
        let surface = b.face(top).unwrap().surface();
        let Surface::Nurbs(net) = surface else {
            panic!("a net");
        };
        // In units of the last place there, from the chart's middle.
        let on = |x: f64, y: f64| {
            let at = |k: f64| far + 0.5 + k / 32768.0;
            Spot::from(Point2::new(at(x), at(y)))
        };
        let stop = Stop::new();
        let with = |go: &dyn Fn(&mut Walk<'_, '_>) -> Result<(), TessError>| {
            go(&mut Walk {
                near: &mut Near::new(net, &[]),
                s: &mut Points::default(),
                pieces: &mut Vec::new(),
                chains: &mut vec![Vec::new()],
                scale: (1.0, 1.0),
                slack: chart_slack(net, CHART_ULPS, ZONE),
                bent: &mut BTreeMap::new(),
                coarse: true,
                face: top,
                surface,
                work: &mut 0,
                budget: &mut Budget::unlimited(),
                stop: &stop,
            })
        };
        let refused = Err(TessError::Unsupported(TessUnsupported::GuideArrangement {
            face: face_index(top),
        }));
        // The piece from (0, 0) to (4, 2): its first step of four is (1, 1/2), and so is its
        // crossing with the one from (0, -4) to (2, 5).
        let stepped = |w: &mut Walk<'_, '_>| {
            let (a, b) = (w.place(on(0.0, 0.0))?, w.place(on(4.0, 2.0))?);
            w.steps(a, b, 4)
        };
        let crossed = |w: &mut Walk<'_, '_>| {
            let (a, b) = (w.place(on(0.0, 0.0))?, w.place(on(4.0, 2.0))?);
            let (c, d) = (w.place(on(0.0, -4.0))?, w.place(on(2.0, 5.0))?);
            w.walk(c, d)?;
            w.walk(a, b)
        };
        let beside = |w: &mut Walk<'_, '_>| {
            w.place(on(1.0, 0.0))?;
            w.place(on(1.0, 1.0)).map(|_| ())
        };
        assert_eq!(with(&stepped), Ok(()));
        assert_eq!(with(&crossed), Ok(()));
        assert_eq!(with(&beside), Ok(()));
        assert_eq!(with(&|w| beside(w).and_then(|()| stepped(w))), refused);
        assert_eq!(with(&|w| beside(w).and_then(|()| crossed(w))), refused);
        assert_eq!(with(&|w| stepped(w).and_then(|()| beside(w))), refused);
        assert_eq!(with(&|w| crossed(w).and_then(|()| beside(w))), refused);
    }

    /// An edge whose parameter runs over `[2^40, 2^40 + 1]`: a station 1/32 along it is there,
    /// not at the vertex, and two of them 1/128 apart are two samples.
    #[test]
    fn an_edge_far_along_its_parameter_keeps_its_stations_apart() {
        let (body, top) = block(true);
        let (e, [lo, hi]) = rim(&body, top)[0];
        let id = e.id();
        let far = FAR;
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!("a curve");
        };
        let [a, b] = [lo, hi].map(|t| curve.point(t));
        let mut d = body.edit();
        let over = Extent1d::new(far, far + 1.0).unwrap();
        let knots = KnotVector::new(1, vec![far, far, far + 1.0, far + 1.0]).unwrap();
        let line = NurbsCurve::new(knots, vec![[a.x, a.y, a.z], [b.x, b.y, b.z]], None).unwrap();
        let line = Curve::Nurbs(Arc::new(line));
        d.edge_mut(id).unwrap().shape = EdgeShape::Curve {
            curve: line.clone(),
            interval: over,
        };
        for face in e.uses().map(|u| u.face().id()) {
            d.edit_face(face, |rec| {
                for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                    let UseGeom::Pcurve { curve, .. } = &u.geom else {
                        panic!("a pcurve");
                    };
                    if u.edge == id {
                        u.geom = UseGeom::Pcurve {
                            curve: straight_over(
                                [far, far + 1.0],
                                [lo, hi].map(|t| curve.point(t)),
                            ),
                            interval: over,
                        };
                        u.bound = None;
                    }
                }
            })
            .unwrap();
        }
        let body = d
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0;
        let shares = [1.0 / 32.0, 0.5, 0.5 + 1.0 / 128.0];
        let guides = shares.map(|f| DisplayGuide {
            face: face_index(top),
            points: vec![
                DisplayGuidePoint::Edge {
                    edge: crate::edge_index(id),
                    parameter: far + f,
                },
                DisplayGuidePoint::Surface(Point2::new(0.5, 0.5)),
            ],
        });
        let g = run(&body, &guides).unwrap();
        for (guide, f) in g.guides.iter().zip(shares) {
            assert_eq!(guide[0], line.point(far + f));
            assert!((guide[0] - a.lerp(b, f)).length() < 1e-12, "{f}");
        }
    }

    /// Many guides over each other: the work is charged, so a small budget ends it, and one
    /// that suffices does not. All of them run through the same nodes.
    #[test]
    fn guides_over_each_other_are_charged_and_share_their_nodes() {
        let (body, top) = block(true);
        let guides: Vec<DisplayGuide> = (0..12)
            .map(|k| {
                let mut points = vec![
                    DisplayGuidePoint::Surface(Point2::new(0.125, 0.25)),
                    DisplayGuidePoint::Surface(Point2::new(0.875, 0.25)),
                ];
                if k % 3 == 0 {
                    // A station of its own on the line the others are already laid along.
                    let x = 0.125 + 0.75 * (f64::from(k) + 1.0) / 16.0;
                    points.insert(1, DisplayGuidePoint::Surface(Point2::new(x, 0.25)));
                }
                if k % 2 == 1 {
                    points.reverse();
                }
                DisplayGuide {
                    face: face_index(top),
                    points,
                }
            })
            .collect();
        let go = |guides: &[DisplayGuide], limit: u64| {
            let mut budget = Budget::new(limit);
            let got = mesh_with_guides(&body, &spec(), guides, &mut budget, &Stop::new());
            (got, budget.used())
        };
        let (plain, before) = go(&[], u64::MAX);
        plain.unwrap();
        let (got, all) = go(&guides, u64::MAX);
        let got = got.unwrap();
        let most = |g: &Vec<Point3>| {
            let mut g = g.clone();
            if g[0].x > g[g.len() - 1].x {
                g.reverse();
            }
            g
        };
        let first = most(&got.guides[0]);
        for g in &got.guides {
            assert_eq!(most(g), first);
        }
        assert!(all > before);
        for limit in [before + 1, before + (all - before) / 2, all - 1] {
            let (r, used) = go(&guides, limit);
            assert!(
                matches!(r, Err(TessError::Exhausted { .. })),
                "{limit}: {r:?}"
            );
            // The charge that passes the limit is counted, and none after it.
            assert!(limit < used && used <= all, "{limit}: {used} of {all}");
        }
        go(&guides, all).0.unwrap();
    }

    /// Every charge of the placement asks the stop.
    #[test]
    fn a_stop_ends_the_placement() {
        let (body, top) = block(true);
        let surface = body.face(top).unwrap().surface();
        let Surface::Nurbs(net) = surface else {
            panic!("a net");
        };
        let mut s = Points::default();
        let stop = Stop::new();
        let mut w = Walk {
            near: &mut Near::new(net, &[]),
            s: &mut s,
            pieces: &mut Vec::new(),
            chains: &mut vec![Vec::new()],
            scale: (1.0, 1.0),
            slack: chart_slack(net, CHART_ULPS, ZONE),
            bent: &mut BTreeMap::new(),
            coarse: false,
            face: top,
            surface,
            work: &mut 0,
            budget: &mut Budget::unlimited(),
            stop: &stop,
        };
        let a = w.place(Point2::new(0.25, 0.5).into()).unwrap();
        let b = w.place(Point2::new(0.75, 0.5).into()).unwrap();
        w.steps(a, b, 4).unwrap();
        stop.set();
        let ended = TessError::from(scx_num::budget::Stopped);
        assert_eq!(w.steps(b, a, 4), Err(ended));
        assert_eq!(w.walk(b, a), Err(ended));
        assert_eq!(w.rest(a), Err(ended));
        assert_eq!(w.split([a, b], a), Err(ended));
        assert_eq!(w.known(Point2::new(0.5, 0.5).into()), Err(ended));
    }
}
