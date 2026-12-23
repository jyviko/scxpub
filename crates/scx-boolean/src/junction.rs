// Written for solidcorex. Apache-2.0.
//! Which ends of the wire stretches a Boolean keeps are one vertex of its result (PF7354).
//!
//! Being within coincidence is no equivalence: of three places in a row the middle one may be
//! near both others, and those not near each other. Joined first come first served, the result
//! would hang on the order of the operands and of their edges. So all ends are settled together:
//!
//! 1. Ends that are one vertex of their operand, or one cut of its edge, are one [`Node`].
//! 2. The vertices of the result's faces are anchors and stay where they are. A node within
//!    coincidence of one is at it, the nearest of several. Two as near leave it unresolved.
//! 3. The nodes left that are within coincidence of each other, directly or by way of others, in
//!    one region, are one vertex if every two of them are within coincidence: the one with the
//!    widest record, of these the one of least coordinates. If not, no place stands for them all,
//!    and each keeps its own vertex, as given: the full check names those two by two
//!    (`VerticesWithinCoincidence`).
//!
//! A node moves to another's place only where each of its edges' own ends, not only its record,
//! is as near the vertex as the body check allows, with the record that vertex has. A
//! record is never made wider than one of the operands gave it: an anchor reached only by a
//! node's own wide record takes that record, unless another vertex of the faces would be within
//! it. The two ends of one stretch stay two unless the stretch closes there.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, Origin, RegionId, ShellId, VertexId, VertexRecord};
use scx_num::cert::Recorded;
use scx_num::vector3d::Point3;

use crate::wires::face_shell;

/// An end of a kept stretch.
#[derive(Debug)]
pub(crate) struct End {
    /// The stretch.
    pub(crate) stretch: usize,
    /// Its curve's point there.
    pub(crate) point: Point3,
    /// How far from it its edge's record lets the vertex be, in mm.
    pub(crate) reach: f64,
}

/// Ends that are one vertex as given, or a lone vertex (no ends).
#[derive(Debug)]
pub(crate) struct Node {
    pub(crate) region: RegionId,
    pub(crate) rec: VertexRecord,
    pub(crate) from: Origin,
    pub(crate) ends: Vec<End>,
}

impl Node {
    fn acc(&self) -> f64 {
        mm(self.rec.accuracy.as_ref())
    }

    /// Whether the body check lets every end be at a vertex at `p` with a record of `reach`.
    fn fits(&self, p: Point3, reach: f64) -> bool {
        // under the check's sum by the roundings of a distance
        let under = 1.0 - 8.0 * f64::EPSILON;
        self.ends
            .iter()
            .all(|e| e.point.distance(p) <= (e.reach + reach) * under)
    }
}

fn mm(r: Option<&Arc<Recorded>>) -> f64 {
    r.map_or(0.0, |r| r.acc.length().mm())
}

/// Where a node is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Place {
    /// At a vertex of the result's faces, whose shell in the node's region this is.
    Corner(VertexId, ShellId),
    /// At the place of the node of this number, maybe its own.
    With(usize),
}

/// What [`settle`] decides.
#[derive(Debug)]
pub(crate) struct Settled {
    /// Each node's place.
    pub(crate) places: Vec<Place>,
    /// The records of the anchors that take a node's.
    pub(crate) wider: BTreeMap<VertexId, Option<Arc<Recorded>>>,
}

/// Places by the cell of a grid each is in, to find those within one distance of a place.
#[derive(Debug)]
struct Cells {
    /// The distance, in mm.
    reach: f64,
    /// Each place's cell and its number, in order.
    at: Vec<([f64; 3], usize)>,
}

/// The order of two cells.
fn order(a: &[f64; 3], b: &[f64; 3]) -> Ordering {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    ax.total_cmp(bx)
        .then(ay.total_cmp(by))
        .then(az.total_cmp(bz))
}

impl Cells {
    fn of(points: impl Iterator<Item = Point3>, reach: f64) -> Self {
        let mut cells = Self {
            reach,
            at: Vec::new(),
        };
        cells.at = points
            .enumerate()
            .map(|(i, p)| ([p.x, p.y, p.z].map(|x| cells.cell(x)), i))
            .collect();
        cells
            .at
            .sort_by(|a, b| order(&a.0, &b.0).then(a.1.cmp(&b.1)));
        cells
    }

    /// The cell of a coordinate. A cell is wider than twice the reach, so what is within reach
    /// of a coordinate is in the cells of the two ends of that range.
    fn cell(&self, x: f64) -> f64 {
        // the sum makes a zero of either sign one cell
        (x / (2.5 * self.reach)).floor() + 0.0
    }

    /// The numbers of the places that may be within the reach of `p`: all that are, and others in
    /// the cells beside it.
    fn near(&self, p: Point3) -> impl Iterator<Item = usize> {
        let ends = |x: f64| {
            let lo = self.cell((x - self.reach).next_down());
            let hi = self.cell((x + self.reach).next_up());
            [Some(lo), (hi > lo).then_some(hi)].into_iter().flatten()
        };
        ends(p.x)
            .flat_map(move |x| ends(p.y).map(move |y| (x, y)))
            .flat_map(move |(x, y)| ends(p.z).map(move |z| [x, y, z]))
            .flat_map(|cell| {
                let from = self.at.partition_point(|a| order(&a.0, &cell).is_lt());
                self.at
                    .iter()
                    .skip(from)
                    .take_while(move |a| order(&a.0, &cell).is_eq())
                    .map(|a| a.1)
            })
    }
}

/// The vertices of a body that its faces use.
#[derive(Debug)]
pub(crate) struct Corners<'b> {
    body: &'b Brep,
    zone: f64,
    at: Vec<(VertexId, Point3, f64)>,
    cells: Cells,
}

/// The anchor nearest a place.
enum Nearest {
    None,
    One(usize),
    /// Two are as near.
    Tied,
}

impl<'b> Corners<'b> {
    /// Those of `body`, to be asked for nodes whose records are at most `widest` mm.
    pub(crate) fn of(body: &'b Brep, widest: f64) -> Self {
        let at: Vec<(VertexId, Point3, f64)> = body
            .vertices()
            .filter(|v| v.edges().any(|e| !e.is_wire()))
            .map(|v| (v.id(), v.point(), mm(v.record().accuracy.as_ref())))
            .collect();
        let zone = body.resolution().zone().mm();
        let reach = at.iter().fold(zone.max(widest), |w, a| w.max(a.2));
        Self {
            body,
            zone,
            cells: Cells::of(at.iter().map(|a| a.1), reach),
            at,
        }
    }

    /// Whether one is within coincidence of `p`.
    pub(crate) fn any(&self, p: Point3) -> bool {
        self.cells
            .near(p)
            .filter_map(|i| self.at.get(i))
            .any(|&(_, q, acc)| q.distance(p) <= self.zone.max(acc))
    }

    /// The nearest to `n` within coincidence that has a face in its region, with the records
    /// `wider` in place of their own where there is one.
    fn nearest(&self, n: &Node, wider: &BTreeMap<usize, f64>) -> Nearest {
        let (p, own) = (n.rec.point, self.zone.max(n.acc()));
        let mut best = Nearest::None;
        let mut least = f64::INFINITY;
        for i in self.cells.near(p) {
            let Some(&(v, q, acc)) = self.at.get(i) else {
                continue;
            };
            let d = q.distance(p);
            let acc = wider.get(&i).copied().unwrap_or(acc);
            if d <= own.max(acc) && d <= least && face_shell(self.body, v, n.region).is_some() {
                best = if d < least {
                    Nearest::One(i)
                } else {
                    Nearest::Tied
                };
                least = d;
            }
        }
        best
    }

    /// Whether `n` may be at anchor `i`, whose record is `acc` mm: `Some(true)` where that takes
    /// the node's own record.
    fn takes(&self, n: &Node, i: usize, acc: f64) -> Option<bool> {
        let &(_, q, _) = self.at.get(i)?;
        let (d, held) = (q.distance(n.rec.point), self.zone.max(acc));
        if d <= held && n.fits(q, held) {
            return Some(false);
        }
        let own = n.acc();
        let alone = || {
            self.cells
                .near(q)
                .filter(|&j| j != i)
                .filter_map(|j| self.at.get(j))
                .all(|o| o.1.distance(q) > own)
        };
        (own > held && n.fits(q, own) && alone()).then_some(true)
    }

    /// The anchor of each of `nodes` that has one, and the node whose record each anchor takes.
    fn anchored(&self, nodes: &[Node]) -> (Vec<Option<usize>>, BTreeMap<usize, usize>) {
        let mut apart: BTreeSet<usize> = BTreeSet::new();
        loop {
            let mut on: Vec<Option<usize>> = vec![None; nodes.len()];
            let mut takes: BTreeMap<usize, usize> = BTreeMap::new();
            let mut wider: BTreeMap<usize, f64> = BTreeMap::new();
            // An anchor with a wider record may reach more nodes: each round reads the records
            // of the one before, so the nodes' order is nothing to it. Records only grow.
            loop {
                let mut grown = wider.clone();
                for (k, n) in nodes.iter().enumerate() {
                    let Some(slot) = on.get_mut(k).filter(|s| s.is_none()) else {
                        continue;
                    };
                    if n.ends.is_empty() || apart.contains(&k) {
                        continue;
                    }
                    let Nearest::One(i) = self.nearest(n, &wider) else {
                        continue;
                    };
                    let acc = wider
                        .get(&i)
                        .copied()
                        .unwrap_or_else(|| self.at.get(i).map_or(0.0, |a| a.2));
                    let Some(own) = self.takes(n, i, acc) else {
                        continue;
                    };
                    *slot = Some(i);
                    if own && grown.get(&i).is_none_or(|&g| g < n.acc()) {
                        grown.insert(i, n.acc());
                        takes.insert(i, k);
                    }
                }
                if grown == wider {
                    break;
                }
                wider = grown;
            }
            // A stretch with both ends at one anchor closes there, or keeps both its own.
            let mut ends: BTreeMap<(usize, usize), Vec<(usize, Point3)>> = BTreeMap::new();
            for (k, n) in nodes.iter().enumerate() {
                if let Some(i) = on.get(k).copied().flatten() {
                    for e in &n.ends {
                        ends.entry((i, e.stretch)).or_default().push((k, e.point));
                    }
                }
            }
            let before = apart.len();
            for two in ends.values() {
                if let [(a, p), (b, q)] = two[..]
                    && a != b
                    && p.distance(q) > self.zone
                {
                    apart.extend([a, b]);
                }
            }
            if apart.len() == before {
                return (on, takes);
            }
        }
    }
}

/// Whether every two of `nodes` are within coincidence, and each fits at the place of the one that
/// stands for them, which is given.
fn one_place(nodes: &[(usize, &Node)], zone: f64) -> Option<usize> {
    let key = |n: &Node| (n.rec.point.x, n.rec.point.y, n.rec.point.z);
    let &(rep, at) = nodes.iter().min_by(|(_, a), (_, b)| {
        let ((ax, ay, az), (bx, by, bz)) = (key(a), key(b));
        b.acc()
            .total_cmp(&a.acc())
            .then(ax.total_cmp(&bx))
            .then(ay.total_cmp(&by))
            .then(az.total_cmp(&bz))
    })?;
    let reach = zone.max(at.acc());
    let mut ends: BTreeMap<usize, (usize, Point3)> = BTreeMap::new();
    for (k, &(i, n)) in nodes.iter().enumerate() {
        let near = nodes
            .iter()
            .skip(k + 1)
            .all(|(_, m)| n.rec.point.distance(m.rec.point) <= zone.max(n.acc()).max(m.acc()));
        if !near || !n.fits(at.rec.point, reach) {
            return None;
        }
        for e in &n.ends {
            if let Some((j, p)) = ends.insert(e.stretch, (i, e.point))
                && j != i
                && p.distance(e.point) > zone
            {
                return None;
            }
        }
    }
    Some(rep)
}

/// The place of each of `nodes` in a result whose faces' vertices are `corners`.
// perf: with the corners' cells, 20,000 to 46,000 instructions a wire that main, which joined no
// ends, did not cost (the union of a block and 4,000 wires: 1.7 times main's where they are clear
// of it, 1.4 times where they go through it), in proportion to the wires.
pub(crate) fn settle(nodes: &[Node], corners: &Corners<'_>) -> Settled {
    let zone = corners.zone;
    let (on, takes) = corners.anchored(nodes);
    let mut places: Vec<Place> = (0..nodes.len()).map(Place::With).collect();
    for ((place, n), i) in places.iter_mut().zip(nodes).zip(&on) {
        if let Some(&(v, ..)) = i.and_then(|i| corners.at.get(i))
            && let Some(shell) = face_shell(corners.body, v, n.region)
        {
            *place = Place::Corner(v, shell);
        }
    }
    let wider = takes
        .iter()
        .filter_map(|(&i, &k)| Some((corners.at.get(i)?.0, nodes.get(k)?.rec.accuracy.clone())))
        .collect();
    // The rest, by the links of their coincidence.
    let free: Vec<(usize, &Node)> = nodes
        .iter()
        .enumerate()
        .filter(|&(k, _)| on.get(k).is_some_and(Option::is_none))
        .collect();
    let widest = free.iter().fold(zone, |w, (_, n)| w.max(n.acc()));
    let cells = Cells::of(free.iter().map(|(_, n)| n.rec.point), widest);
    let mut seen = vec![false; free.len()];
    for start in 0..free.len() {
        let mut group: Vec<(usize, &Node)> = Vec::new();
        let mut look = vec![start];
        while let Some(i) = look.pop() {
            let (Some(seen_i), Some(&(k, n))) = (seen.get_mut(i), free.get(i)) else {
                continue;
            };
            if core::mem::replace(seen_i, true) {
                continue;
            }
            group.push((k, n));
            look.extend(cells.near(n.rec.point).filter(|&j| {
                free.get(j).is_some_and(|(_, m)| {
                    let near = zone.max(n.acc()).max(m.acc());
                    m.region == n.region
                        && n.rec.point.distance(m.rec.point) <= near
                        && !seen.get(j).is_some_and(|s| *s)
                })
            }));
        }
        if group.len() > 1
            && let Some(rep) = one_place(&group, zone)
        {
            for &(k, _) in &group {
                if let Some(p) = places.get_mut(k) {
                    *p = Place::With(rep);
                }
            }
        }
    }
    Settled { places, wider }
}
