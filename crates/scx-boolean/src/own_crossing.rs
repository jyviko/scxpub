// Written for solidcorex. Apache-2.0.
//! The cylinder seams that stand near another cylinder's wall without touching it (PF6253).
//!
//! Two parallel cylinders sunk a hair into each other cross in two lines, and between those
//! lines each wall is as near the other as the lens is deep: two rods of radius 5 sunk 1e-5
//! cross 1.4e-2 apart with the walls nowhere past 1e-5. A chart seam of one wall there is
//! within the resolution of the other wall all along, and was read as an edge lying on it, a
//! third contact between the two crossings, though turning the cylinder about its own axis
//! moves it anywhere else and changes nothing of the solid.
//!
//! A seam, or a line that parts one cylinder into two faces, is no place of the shape: the wall
//! is smooth across it. It meets another wall only where the two walls meet, and that is their
//! section. The same goes for the walls' rims at one level: two circles cross where the walls
//! do and run along each other nowhere, however near they stand between. The seam still bounds
//! its own wall's face; what it does not do is meet the other wall.
//!
//! [`OwnCrossings`] holds the pairs of walls that cross in two lines, and the seams of each near the
//! other and farther than the merge's reach from both lines. It is decided once, before any
//! contact is made, and read by stage 2 (no contact), stage 3 (so no merged point) and stage 4
//! (no piece running along the other wall's rim), each for that seam or rim against that wall
//! alone.
//!
//! Only a pair whose answer is two lines over the whole height both walls share is decided:
//! axes parallel to rounding, each wall's faces whole rectangles of its chart, and the section
//! builder's own closed form giving two transversal lines and nothing else. A touch, a
//! band (PF670), a coincident or leaning pair, a wall that
//! ends at a chamfer or a round, a line a trim cuts short, or a pair with a seam
//! within the reach of one of its lines, is read as before.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Accuracy;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{Contact, Intersection, Rims};
use scx_surface::{Closed, Cylinder, Surface};

use crate::contact::size_of;
use crate::error::BooleanError;
use crate::geom::{Operands, Side, recorded};

/// The pairs of walls decided to cross in two lines, and the seams and their end vertices apart
/// from walls of the other operand, each with those walls' faces (module docs).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct OwnCrossings {
    /// The pairs of walls asked.
    asked: Asked,
    /// The two lines of each pair of `asked` decided to cross in two.
    crossed: BTreeMap<usize, [Line; 2]>,
    /// Each seam, and each end of one, with the pairs of `asked` whose other wall it is apart from.
    edges: BTreeMap<(Side, EdgeId), Vec<usize>>,
    vertices: BTreeMap<(Side, VertexId), Vec<usize>>,
    /// A whole end of `a`'s wall and one of `b`'s ([`whole_ends`]), of a pair in `crossed`.
    ends: BTreeSet<(FaceId, FaceId)>,
}

/// Pairs of walls, each wall by its faces: `a`'s, then `b`'s. A wall parted into many faces is
/// held once, not once for each face across it.
#[derive(Debug, Clone, Default, PartialEq)]
struct Asked {
    walls: Vec<[BTreeSet<FaceId>; 2]>,
    /// The pairs each face of `a` is of, by index into `walls`.
    of: BTreeMap<FaceId, Vec<usize>>,
}

impl Asked {
    /// Adds the pair of the walls of `faces`, and gives its index.
    fn add(&mut self, faces: &[Vec<Face<'_>>; 2]) -> usize {
        let i = self.walls.len();
        let walls = faces
            .each_ref()
            .map(|w| w.iter().map(|f| f.id()).collect::<BTreeSet<_>>());
        for &f in &walls[0] {
            self.of.entry(f).or_default().push(i);
        }
        self.walls.push(walls);
        i
    }

    /// The pair the face `fa` of `a` and the face `fb` of `b` are of.
    fn find(&self, fa: FaceId, fb: FaceId) -> Option<usize> {
        let mut pairs = self.of.get(&fa)?.iter().copied();
        pairs.find(|&i| self.wall(i, Side::B).is_some_and(|w| w.contains(&fb)))
    }

    /// The faces of `side`'s wall of the pair `i`.
    fn wall(&self, i: usize, side: Side) -> Option<&BTreeSet<FaceId>> {
        let [a, b] = self.walls.get(i)?;
        Some(match side {
            Side::A => a,
            Side::B => b,
        })
    }
}

impl OwnCrossings {
    /// Decides every pair of walls with a pair of cylinder faces in `pairs`.
    ///
    /// # Errors
    ///
    /// [`Operands::closed_form`]'s; the budget spent or a stop asked.
    // perf: one pass over the pairs; where some pair of cylinder walls is past a touch, one over
    // both operands' records; the distance of each seam from the other wall for a
    // pair of parallel cylinders; for walls with a seam within reach of the other, or a lens no
    // thicker than it, a pass over both operands' faces and one closed form per pair of the two
    // walls' faces. Charged by the pair, the face scanned and the closed form.
    pub(crate) fn of(
        ops: Operands<'_>,
        pairs: &[(FaceId, FaceId)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let mut out = Self::default();
        let mut widest: Option<f64> = None;
        for &(fa, fb) in pairs {
            stop.check()?;
            let (Some(a), Some(b)) = (ops.a.face(fa), ops.b.face(fb)) else {
                continue;
            };
            let (Surface::Cylinder(ca), Surface::Cylinder(cb)) = (a.surface(), b.surface()) else {
                continue;
            };
            if out.asked.find(fa, fb).is_some() {
                continue;
            }
            budget.charge(1)?;
            if thickness(ca, cb) <= 0.0 {
                continue;
            }
            // The widest reach any entity of the operands is read at: most pairs are past it.
            let widest = if let Some(w) = widest {
                w
            } else {
                budget.charge(scan(ops))?;
                let [p, q] = [ops.a, ops.b].map(|b| worst(b, b.faces()));
                *widest.insert(ops.coincidence(p, q))
            };
            let Some(met) = Walls::of(ops, [ca, cb], [a, b], widest, budget)? else {
                continue;
            };
            let i = out.asked.add(&met.faces);
            let Some(lines) = met.lines(ops, budget, stop)? else {
                continue;
            };
            let Some(walls) = out.asked.walls.get(i) else {
                continue;
            };
            let Some(seams) = met.seams(ops, &lines, walls) else {
                continue;
            };
            let [wa, wb] = walls;
            let [ea, eb] = [whole_ends(ops.a, wa), whole_ends(ops.b, wb)];
            for f in ea {
                out.ends.extend(eb.iter().map(|&g| (f, g)));
            }
            out.crossed.insert(i, lines);
            for (side, e, ends) in seams {
                out.edges.entry((side, e)).or_default().push(i);
                for v in ends {
                    out.vertices.entry((side, v)).or_default().push(i);
                }
            }
        }
        Ok(out)
    }

    /// The lines the walls of `f` of `side` and of `g` of the other side cross in, where they
    /// were decided to cross in two.
    pub(crate) fn lines(&self, side: Side, f: FaceId, g: FaceId) -> Option<&[Line; 2]> {
        let (fa, fb) = match side {
            Side::A => (f, g),
            Side::B => (g, f),
        };
        self.crossed.get(&self.asked.find(fa, fb)?)
    }

    /// Where the circle `c` over `ivl`, a rim of the face `f` of `side`, meets the wall of `g`
    /// of the other side: the parameters of its points on the walls' two lines
    /// ([`Self::lines`]) inside the edge.
    pub(crate) fn on_rim(
        &self,
        side: Side,
        [f, g]: [FaceId; 2],
        (c, ivl): (&Circle, Extent1d),
    ) -> Option<Vec<f64>> {
        let lines = self.lines(side, f, g)?;
        Some(lines.iter().filter_map(|l| at_line(c, ivl, l)).collect())
    }

    /// Whether the faces `f` of `a` and `g` of `b` are whole ends of two crossing walls
    /// ([`whole_ends`]). Where they lie in one plane they share the lens's end however narrow it is:
    /// the walls' crossing says so, and a width measured again (against the rims' records, or a
    /// rounding under the resolution) would leave the lens without its ends. A face trimmed by
    /// anything else may run through a corner of the lens and share none of it, so its width is
    /// measured.
    pub(crate) fn share_an_end(&self, f: FaceId, g: FaceId) -> bool {
        self.ends.contains(&(f, g))
    }

    /// Whether no seam is apart from any wall.
    pub(crate) fn is_empty(&self) -> bool {
        self.edges.is_empty()
    }

    /// Whether the seam `e` of `side` is apart from one of `faces`, faces of the other side:
    /// from a wall, so from what bounds it.
    pub(crate) fn edge(
        &self,
        side: Side,
        e: EdgeId,
        faces: impl IntoIterator<Item = FaceId>,
    ) -> bool {
        self.meets(side, self.edges.get(&(side, e)), faces)
    }

    /// Whether the vertex `v` of `side`, an end of a seam, is apart from one of `faces`
    /// ([`Self::edge`]).
    pub(crate) fn vertex(
        &self,
        side: Side,
        v: VertexId,
        faces: impl IntoIterator<Item = FaceId>,
    ) -> bool {
        self.meets(side, self.vertices.get(&(side, v)), faces)
    }

    /// Whether one of `faces` is of the wall across `side`'s in one of `pairs`.
    fn meets(
        &self,
        side: Side,
        pairs: Option<&Vec<usize>>,
        faces: impl IntoIterator<Item = FaceId>,
    ) -> bool {
        let Some(pairs) = pairs else {
            return false;
        };
        let across = || {
            pairs
                .iter()
                .filter_map(|&i| self.asked.wall(i, side.other()))
        };
        faces
            .into_iter()
            .any(|f| across().any(|wall| wall.contains(&f)))
    }
}

/// The faces of both operands, as work: one scan of them.
fn scan(ops: Operands<'_>) -> u64 {
    [ops.a, ops.b]
        .iter()
        .fold(0, |n, b| n.saturating_add(b.faces().len() as u64))
}

/// The flat faces of `body` that are the whole disk the wall `own` ends at: one loop, of nothing
/// but the wall's rim (in one arc or several), run round its inside.
fn whole_ends(body: &Brep, own: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    let on_wall = |e: Edge<'_>| {
        e.fins().any(|fin| own.contains(&fin.face))
            && matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
    };
    // each face across a rim once, however many arcs the rim is in
    let mut ends: BTreeSet<FaceId> = own
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::uses)
        .flat_map(|u| u.edge().fins())
        .map(|fin| fin.face)
        .collect();
    ends.retain(|&g| {
        body.face(g).is_some_and(|g| {
            matches!(g.surface(), Surface::Plane(_))
                && g.loops().len() == 1
                && g.uses().all(|u| on_wall(u.edge()))
                && g.record().is_bounded_region() == Some(true)
        })
    });
    ends
}

/// The parameter in `ivl` at which the circle `c`, about an axis parallel to the line `l`, runs
/// through `l`, which lies on its cylinder; `None` where that is outside `ivl`.
fn at_line(c: &Circle, ivl: Extent1d, l: &Line) -> Option<f64> {
    let frame = c.frame();
    let (o, z, d) = (frame.origin(), frame.z().as_vec(), l.direction());
    let w = l.origin() + d * ((o - l.origin()).dot(z) / d.dot(z)) - o;
    let t = fmath::atan2(
        w.dot(frame.y().as_vec()) * c.sense().sign(),
        w.dot(frame.x().as_vec()),
    );
    let t = ivl.min() + (t - ivl.min()).rem_euclid(core::f64::consts::TAU);
    (t <= ivl.max()).then_some(t)
}

/// The rounding of copies of the frames of `x` and `y` and of `at`.
fn rounding(x: &Cylinder, y: &Cylinder, at: Point3) -> f64 {
    rounding_of_copies(size_of(&[at, x.frame().origin(), y.frame().origin()])).mm()
}

/// How far apart the axes of `x` and `y` lean over the height from `x`'s origin to `at`.
fn lean(x: &Cylinder, y: &Cylinder, at: Point3) -> f64 {
    let (zx, zy) = (x.frame().z().as_vec(), y.frame().z().as_vec());
    let far = (at - x.frame().origin())
        .length()
        .max((at - y.frame().origin()).length());
    zx.cross(zy).length() * far
}

/// How far `p` stands from the line through `o` along the unit-length direction of `c`'s axis.
fn off(c: &Cylinder, o: Point3, p: Point3) -> f64 {
    let z = c.frame().z().as_vec();
    let d = p - o;
    (d - z * d.dot(z)).length()
}

/// How thick the lens or the crescent of two parallel walls is at its widest: not positive where
/// they are apart, one inside the other, touching or one wall, and cross nowhere.
fn thickness(x: &Cylinder, y: &Cylinder) -> f64 {
    let (r, q) = (x.radius().mm(), y.radius().mm());
    let d = off(x, x.frame().origin(), y.frame().origin());
    (r + q - d).min(d - (r - q).abs())
}

/// Whether `x` and `y` are one cylinder, to the rounding of copies at the coordinates of `at`.
fn one_wall(x: &Cylinder, y: &Cylinder, at: Point3) -> bool {
    let r = rounding(x, y, at);
    x == y
        || ((x.radius().mm() - y.radius().mm()).abs() <= r
            && off(x, x.frame().origin(), y.frame().origin()) <= r
            && lean(x, y, at) <= r)
}

/// Whether the rim `e` of the wall face `f` ends it at a flat face, or at more of the wall.
/// Past a rim where a chamfer or a round starts, that face runs within the resolution of the
/// other wall too, and its own contacts there are not decided here.
fn capped(body: &Brep, e: Edge<'_>, f: Face<'_>) -> bool {
    e.fins()
        .filter(|fin| fin.face != f.id())
        .filter_map(|fin| body.face(fin.face))
        .all(|g| matches!(g.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
}

/// The faces of `body` on the cylinder `wall`, where each is a whole rectangle of its chart
/// (bounded by lines along the axis and by circles about it at the ends of its height) and all
/// have one height, with that height along `wall`'s axis from its origin; `None` otherwise.
fn wall_faces<'a>(
    body: &'a Brep,
    wall: &Cylinder,
    at: Point3,
) -> Option<(Vec<Face<'a>>, [f64; 2])> {
    let (o, z) = (wall.frame().origin(), wall.frame().z().as_vec());
    let mut faces = Vec::new();
    let mut height: Option<[f64; 2]> = None;
    for f in body.faces() {
        let Surface::Cylinder(c) = f.surface() else {
            continue;
        };
        if !one_wall(wall, c, at) {
            continue;
        }
        let r = rounding(wall, c, at);
        let mut own = [f64::INFINITY, f64::NEG_INFINITY];
        let mut rims = Vec::new();
        for u in f.uses() {
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                return None;
            };
            let ends = [interval.min(), interval.max()].map(|t| (curve.point(t) - o).dot(z));
            own = [
                own[0].min(ends[0].min(ends[1])),
                own[1].max(ends[0].max(ends[1])),
            ];
            match curve {
                Curve::Line(_) => {}
                Curve::Circle(k)
                    if k.frame().z().as_vec().cross(z).length() * k.radius().mm() <= r
                        && capped(body, u.edge(), f) =>
                {
                    rims.push(ends[0]);
                }
                _ => return None,
            }
        }
        let level = |h: f64| own.iter().any(|x| (x - h).abs() <= r);
        if !rims.into_iter().all(level)
            || height.is_some_and(|h| h.iter().zip(own).any(|(x, y)| (x - y).abs() > r))
        {
            return None;
        }
        height = height.or(Some(own));
        faces.push(f);
    }
    Some((faces, height?))
}

/// The least accurate record of `faces` of `body`, their edges and those edges' ends.
fn worst<'a>(body: &Brep, faces: impl Iterator<Item = Face<'a>>) -> Option<Accuracy> {
    let mut out: Option<Accuracy> = None;
    let mut take = |a: Option<Accuracy>| {
        if a > out {
            out = a;
        }
    };
    for f in faces {
        take(f.accuracy());
        for u in f.uses() {
            let e = u.edge();
            take(recorded(e.accuracy()));
            for v in e.ends().into_iter().filter_map(|v| body.vertex(v)) {
                take(recorded(v.accuracy()));
            }
        }
    }
    out
}

/// Whether `ed` is no corner of `body`: both its sides on the faces `own` of one wall, and
/// every edge at its ends a boundary of that wall (its rims).
fn smooth(body: &Brep, ed: Edge<'_>, own: &BTreeSet<FaceId>) -> bool {
    let on_wall = |e: Edge<'_>| e.fins().filter(|fin| own.contains(&fin.face)).count();
    ed.fins().count() == 2
        && on_wall(ed) == 2
        && ed.ends().into_iter().all(|v| {
            body.vertex(v)
                .is_some_and(|v| v.edges().all(|e| on_wall(e) > 0))
        })
}

/// Two walls of the operands, `a`'s then `b`'s, near enough each other to be asked.
struct Walls<'a> {
    cylinders: [&'a Cylinder; 2],
    faces: [Vec<Face<'a>>; 2],
    /// The heights both share, along `a`'s axis from its origin.
    over: [f64; 2],
    /// The largest reach any contact of the walls' faces, edges and vertices is read at.
    reach: f64,
    /// The rounding of the comparisons.
    slack: f64,
}

impl<'a> Walls<'a> {
    /// The walls of the faces `f`, where their axes are parallel to rounding, and a seam of one
    /// stands within `widest` of the other or their lens is no thicker than it.
    fn of(
        ops: Operands<'a>,
        walls: [&'a Cylinder; 2],
        f: [Face<'a>; 2],
        widest: f64,
        budget: &mut Budget,
    ) -> Result<Option<Self>, BooleanError> {
        let [ca, cb] = walls;
        let mut at = Point3::new(0.0, 0.0, 0.0);
        let ends = f.iter().zip([ops.a, ops.b]).flat_map(|(f, b)| {
            f.uses()
                .flat_map(|u| u.edge().ends())
                .filter_map(|v| b.vertex(v))
                .map(scx_brep::Vertex::point)
        });
        for p in ends.chain(walls.iter().map(|c| c.frame().origin())) {
            if size_of(&[p]) > size_of(&[at]) {
                at = p;
            }
        }
        let slack = rounding(ca, cb, at);
        if lean(ca, cb, at) > slack {
            return Ok(None);
        }
        let thin = thickness(ca, cb);
        let near = |f: &Face<'_>, across: &Cylinder| {
            f.uses()
                .any(|u| seam_gap(u.edge(), across).is_some_and(|g| g <= widest + slack))
        };
        if thin > widest + slack && !near(&f[0], cb) && !near(&f[1], ca) {
            return Ok(None);
        }
        budget.charge(scan(ops))?;
        let (Some((fa, h)), Some((fb, k))) = (wall_faces(ops.a, ca, at), wall_faces(ops.b, cb, at))
        else {
            return Ok(None);
        };
        let (o, z) = (ca.frame().origin(), ca.frame().z().as_vec());
        let (oc, zc) = (cb.frame().origin(), cb.frame().z().as_vec());
        let k = k.map(|h| (oc + zc * h - o).dot(z));
        let over = [h[0].max(k[0].min(k[1])), h[1].min(k[0].max(k[1]))];
        let reach = ops.coincidence(
            worst(ops.a, fa.iter().copied()),
            worst(ops.b, fb.iter().copied()),
        );
        Ok((over[1] - over[0] > reach).then_some(Self {
            cylinders: walls,
            faces: [fa, fb],
            over,
            reach,
            slack,
        }))
    }

    /// The seams of either wall within reach of the other, each with its ends, every one
    /// farther than the reach (the straight distance the merge compares) from both `lines`;
    /// `None` where one is within it. `ids` are the walls' faces.
    fn seams(
        &self,
        ops: Operands<'_>,
        lines: &[Line; 2],
        ids: &[BTreeSet<FaceId>; 2],
    ) -> Option<Vec<(Side, EdgeId, [VertexId; 2])>> {
        let [fa, fb] = &self.faces;
        let [ca, cb] = self.cylinders;
        let [ia, ib] = ids;
        let mut out = Vec::new();
        for (side, own, wall, across) in [(Side::A, fa, ia, cb), (Side::B, fb, ib, ca)] {
            let mut seen = BTreeSet::new();
            for ed in own.iter().flat_map(|f| f.uses()).map(scx_brep::Use::edge) {
                let Some(gap) = seam_gap(ed, across) else {
                    continue;
                };
                if !seen.insert(ed.id()) || gap > self.reach + self.slack {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = ed.shape() else {
                    continue;
                };
                let p = curve.point(interval.min());
                if lines
                    .iter()
                    .any(|l| off(ca, l.origin(), p) <= self.reach + self.slack)
                {
                    return None;
                }
                if smooth(ops.of(side), ed, wall) {
                    out.push((side, ed.id(), ed.ends()));
                }
            }
        }
        Some(out)
    }

    /// The two lines the walls cross in, where that is their whole answer and each runs over
    /// the whole height they share; `None` for any other.
    ///
    /// # Errors
    ///
    /// [`Operands::closed_form`]'s; the budget spent or a stop asked.
    fn lines(
        &self,
        ops: Operands<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Line; 2]>, BooleanError> {
        let (o, z) = (
            self.cylinders[0].frame().origin(),
            self.cylinders[0].frame().z().as_vec(),
        );
        let (lo, hi) = (self.over[0] + self.slack, self.over[1] - self.slack);
        let mut lines = Vec::with_capacity(2);
        for f in &self.faces[0] {
            for g in &self.faces[1] {
                stop.check()?;
                budget.charge(1)?;
                let (Some(fe), Some(ge)) = (f.uv_box(), g.uv_box()) else {
                    return Ok(None);
                };
                let found = ops.closed_form(
                    [f.surface(), g.surface()],
                    [&fe, &ge],
                    f.accuracy(),
                    g.accuracy(),
                    Rims::default(),
                )?;
                let curves = match found {
                    Closed::Solved(Intersection::Pieces { curves, points })
                        if points.is_empty() =>
                    {
                        curves
                    }
                    Closed::Solved(Intersection::Empty) => continue,
                    _ => return Ok(None),
                };
                for c in curves {
                    let Curve::Line(l) = c.curve else {
                        return Ok(None);
                    };
                    let tips = [c.span.min(), c.span.max()].map(|t| (l.point(t) - o).dot(z));
                    let whole = tips[0].min(tips[1]) <= lo && tips[0].max(tips[1]) >= hi;
                    if c.contact != Contact::Transversal || !whole {
                        return Ok(None);
                    }
                    lines.push(l);
                }
            }
        }
        Ok(<[Line; 2]>::try_from(lines).ok())
    }
}

/// How far the straight edge `ed`, a line along a wall parallel to `across`, stands from the
/// wall `across`; `None` for any other edge.
fn seam_gap(ed: Edge<'_>, across: &Cylinder) -> Option<f64> {
    let EdgeShape::Curve {
        curve: curve @ Curve::Line(_),
        interval,
    } = ed.shape()
    else {
        return None;
    };
    let p = curve.point(interval.min());
    Some((off(across, across.frame().origin(), p) - across.radius().mm()).abs())
}
