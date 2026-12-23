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
//!    Coincidence is of the records as given: an anchor that takes a node's wider record (below)
//!    is then offered only the nodes that no anchor reached as given. So where a node goes never
//!    hangs on what another did to an anchor's record, though that may bring one nearer it.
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

/// The order of two cells, or of two places.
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

    /// The cell of a coordinate.
    fn cell(&self, x: f64) -> f64 {
        // the sum makes a zero of either sign one cell
        (x / (2.5 * self.reach)).floor() + 0.0
    }

    /// The numbers of the places that may be within the reach of `p`: all that are, and others in
    /// the cells beside it.
    ///
    /// The cells are read from the first one held in the range on, passing over what is held
    /// outside it. Mostly the range is two cells a side, but far from the origin, where the steps
    /// of a coordinate are longer than the reach, it is any number of them, nearly all empty.
    fn near(&self, p: Point3) -> Vec<usize> {
        let to = |by: f64| {
            [p.x, p.y, p.z].map(|x| {
                let end = x + by;
                self.cell(if by < 0.0 {
                    end.next_down()
                } else {
                    end.next_up()
                })
            })
        };
        let ([x0, y0, z0], [x1, y1, z1]) = (to(-self.reach), to(self.reach));
        let from = |cell: [f64; 3]| self.at.partition_point(|a| order(&a.0, &cell).is_lt());
        // Past a whole row or column by its own cells: one held may be infinite, so no cell is
        // sure to be after it.
        let past_row = |[x, y]: [f64; 2]| {
            self.at
                .partition_point(|([ax, ay, _], _)| ax.total_cmp(&x).then(ay.total_cmp(&y)).is_le())
        };
        let past_column = |x: f64| self.at.partition_point(|a| a.0[0].total_cmp(&x).is_le());
        let mut found = Vec::new();
        let mut k = from([x0, y0, z0]);
        while let Some(&([x, y, z], i)) = self.at.get(k) {
            if x > x1 {
                break;
            }
            k = if y < y0 {
                from([x, y0, z0])
            } else if y > y1 {
                past_column(x)
            } else if z < z0 {
                from([x, y, z0])
            } else if z > z1 {
                past_row([x, y])
            } else {
                found.push(i);
                k + 1
            };
        }
        found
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
            .into_iter()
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
                .into_iter()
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
            // By the records as given; a node's own reach is read here too, so no anchor is made
            // wider after this.
            let as_given = BTreeMap::new();
            let mut unreached: Vec<usize> = Vec::new();
            for (k, n) in nodes.iter().enumerate() {
                if n.ends.is_empty() || apart.contains(&k) {
                    continue;
                }
                let i = match self.nearest(n, &as_given) {
                    Nearest::One(i) => i,
                    Nearest::Tied => continue,
                    Nearest::None => {
                        unreached.push(k);
                        continue;
                    }
                };
                let acc = self.at.get(i).map_or(0.0, |a| a.2);
                let Some(own) = self.takes(n, i, acc) else {
                    continue;
                };
                if let Some(slot) = on.get_mut(k) {
                    *slot = Some(i);
                }
                let first = |had: &usize| nodes.get(*had).is_none_or(|h| stands(n, h).is_lt());
                if own && takes.get(&i).is_none_or(first) {
                    takes.insert(i, k);
                }
            }
            // The anchors made wider take what none reached.
            let wider: BTreeMap<usize, f64> = takes
                .iter()
                .filter_map(|(&i, &k)| Some((i, nodes.get(k)?.acc())))
                .collect();
            if !wider.is_empty() {
                for k in unreached {
                    if let Some(n) = nodes.get(k)
                        && let Nearest::One(i) = self.nearest(n, &wider)
                        && let Some(&acc) = wider.get(&i)
                        && self.takes(n, i, acc).is_some()
                        && let Some(slot) = on.get_mut(k)
                    {
                        *slot = Some(i);
                    }
                }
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

/// Which of two nodes stands for both, the lesser: the one of the wider record, of these the one of
/// least coordinates. Only nodes of one place and one record are equal.
fn stands(a: &Node, b: &Node) -> Ordering {
    let (p, q) = (a.rec.point, b.rec.point);
    b.acc()
        .total_cmp(&a.acc())
        .then_with(|| order(&[p.x, p.y, p.z], &[q.x, q.y, q.z]))
        .then_with(|| {
            // one width on two bases: any order that is the records' own
            if a.rec.accuracy == b.rec.accuracy {
                Ordering::Equal
            } else {
                format!("{:?}", a.rec.accuracy).cmp(&format!("{:?}", b.rec.accuracy))
            }
        })
}

/// Whether every two of `nodes` are within coincidence, and each fits at the place of the one that
/// stands for them, which is given.
fn one_place(nodes: &[(usize, &Node)], zone: f64) -> Option<usize> {
    let &(rep, at) = nodes.iter().min_by(|(_, a), (_, b)| stands(a, b))?;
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
// perf: with the corners' cells, 9,000 to 22,000 instructions a wire that main, which joined no
// ends, did not cost (the union of a block and 4,000 wires: 1.3 times main's where they are clear
// of it, 1.2 times where they go through it), in proportion to the wires.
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
            look.extend(cells.near(n.rec.point).into_iter().filter(|&j| {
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

#[cfg(test)]
mod tests {
    use super::*;

    /// Every place within the reach is found, near the origin and where a step of a coordinate is
    /// longer than the reach: from 2^36 the range of a place there is more than two cells.
    #[test]
    fn a_place_is_found_in_its_own_cell_however_far_out() {
        let reach = 1e-5;
        for far in [0.0, 1.0, scx_num::fmath::powi(2.0, 36), 1e15, 1e300] {
            for sign in [1.0, -1.0] {
                for axis in 0..3 {
                    let at = |t: f64| {
                        let mut p = [0.0; 3];
                        p[axis] = sign * far + t;
                        Point3::new(p[0], p[1], p[2])
                    };
                    let places = [at(0.0), at(0.0), at(reach), at(-reach), at(1.0), at(-1.0)];
                    let cells = Cells::of(places.into_iter(), reach);
                    let mut found = cells.near(places[0]);
                    found.sort_unstable();
                    for (i, q) in places.iter().enumerate() {
                        if q.distance(places[0]) <= reach {
                            assert!(found.contains(&i), "{far} {sign} {axis}: {i}, {found:?}");
                        }
                    }
                    // a place 1 mm off is not looked at while its steps are finer than that
                    if far < 1e10 {
                        assert!(
                            !found.contains(&4) && !found.contains(&5),
                            "{far}: {found:?}"
                        );
                    }
                }
            }
        }
    }

    /// A finite place may be in an infinite cell. One in the same column or row as the places
    /// near the origin is passed over, and the columns and rows after it are read.
    #[test]
    fn a_place_in_an_infinite_cell_is_passed_over() {
        let (reach, h) = (1e-5, 5e-6);
        let near = |places: &[[f64; 3]]| {
            let cells = Cells::of(places.iter().map(|&[x, y, z]| Point3::new(x, y, z)), reach);
            let mut found = cells.near(Point3::ORIGIN);
            found.sort_unstable();
            found
        };
        for far in [1e300, 1e304, f64::MAX] {
            for sign in [1.0, -1.0] {
                let far = sign * far;
                for off in [[far, 0.0, 0.0], [0.0, far, 0.0], [0.0, 0.0, far]] {
                    let o = [0.0; 3];
                    assert_eq!(near(&[o, o, off]), [0, 1], "{off:?}");
                }
                // The far place is in the first column (-h, .) or row (-h, -h, .); the second
                // of either, on the other side of zero, is in reach too.
                let y = [[-h, -h, 0.0], [-h, far, 0.0], [h, -h, 0.0], [h, far, 0.0]];
                assert_eq!(near(&y), [0, 2], "{far}");
                let z = [
                    [-h, -h, 0.0],
                    [-h, -h, far],
                    [-h, h, 0.0],
                    [-h, h, far],
                    [h, h, 0.0],
                ];
                assert_eq!(near(&z), [0, 2, 4], "{far}");
            }
        }
    }
}
