// Written for solidcorex. Apache-2.0.
//! A corner face its rounds use up whole (row `PF8547`; beyond the pin, which refuses it as
//! `NoRoom` or fails).
//!
//! **The case.** The corner of a block cut off by a small face `P` (a ball's patch, a cone's, a
//! plane chamfer's triangle), all its edges and the three edges that run out of it rounded at
//! one radius `r`. While the ball of radius `r` that rests on two of the sides and on `P` stands
//! apart at `P`'s three vertices, some of `P` is left. Where the three balls become one, `P` is
//! a point and the corner is one ball; past that size no ball rests on `P` at all.
//!
//! **The rule.** Rounding every convex edge of a corner at `r` leaves what a ball of radius `r`
//! inside the part can reach. Let `H` be the part with `P` taken off, its three sides `N_i`
//! closed to their sharp vertex `K`. Every ball of `H` that also lies inside `P` is a ball of
//! the part, so where all of them do, the part and `H` have the same rounded body, exactly.
//! The balls' centres near `K` fill the cone from `c`, the centre of the ball that rests on all
//! three sides, along the three edges into the body. `P` bounds the part on a convex side
//! (a plane, or a sphere, cylinder or cone round the material), so the centres at least `r`
//! deep inside `P` are a convex set: `c` in it and the centre at each edge's middle in it put
//! the whole cone in it that far, and the other half of an edge belongs to its other end.
//! So `P` is used up where the depth of `c` under `P` is at least `r`. Nothing is read off the
//! kind of face but its depth.
//!
//! **Below that size** the three balls stand apart, and `P` keeps a patch between their feet.
//! `P`'s vertices and those on its sides are then as far apart as the balls' centres, or a little
//! more on a rounded `P`. Where no two centres are farther apart than two vertices need be to be
//! told apart (each a point within the resolution, so twice that) the patch is a point to the
//! body, which holds none of its corners; it is left out with a warning, as a feature below the
//! resolution is, with a record bounding the volume moved.
//!
//! **Built.** `P` is deleted (`scx_local::delete_faces`), the sides closing to `K`, and the blend
//! goes on with the three edges alone: the picks of `P`'s edges go with it. Decided from closed
//! forms before anything is built. A narrow flat with two picked sides is the same rule along
//! an edge ([`crate::flat_corner`]).
//!
//! **Not taken** (the blend answers as before): a face of other than three edges, a side that is
//! not a plane, a face the material lies outside of (a scoop), radii that differ, chamfers (a
//! chamfer is set back along each face, no ball's reach: `P`'s own chamfers take more than the
//! sharp corner's), a corner style, setback or turn rule, or another face standing in the space
//! between `P` and `K`.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Removal, Removed, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Surface, SurfaceError, recognize};

use crate::flat::Flats;
use crate::flat_corner::{Sliver, line, two_faces};
use crate::{BlendAsk, InsertError, Size};

/// Halvings of the way along an edge in which the ball's centre is sought: a double's digits.
const HALVINGS: usize = 60;

/// A corner face its rounds use up whole.
#[derive(Debug, Clone)]
pub(crate) struct CornerFace {
    /// The face.
    pub face: FaceId,
    /// Its three edges, whose picks go with it.
    pub edges: [EdgeId; 3],
    /// The record of its removal.
    pub removed: Removed,
    /// Its three sides.
    sides: [FaceId; 3],
}

/// The convex side of a surface, as a depth under it.
#[derive(Debug, Clone, Copy)]
enum Inside {
    /// `n . x <= h`.
    Plane { n: Vec3, h: f64 },
    /// Within `r` of `o`.
    Ball { o: Point3, r: f64 },
    /// The side of a cylinder or cone its axis lies on: within `r + slope v` of the axis at
    /// height `v`, `cos` the half-angle's cosine.
    Round {
        o: Point3,
        z: Vec3,
        r: f64,
        slope: f64,
        cos: f64,
    },
}

impl Inside {
    /// The convex side of `s`; of a plane, the side `k` does not lie on.
    fn of(s: &Surface, k: Point3) -> Option<Self> {
        Some(match s {
            Surface::Plane(p) => {
                let n = Vec3::from(p.frame().z());
                let o = p.frame().origin();
                let n = if n.dot(k - o) < 0.0 { -n } else { n };
                Self::Plane {
                    n,
                    h: n.dot(o - Point3::ORIGIN),
                }
            }
            Surface::Sphere(s) => Self::Ball {
                o: s.frame().origin(),
                r: s.radius().mm(),
            },
            Surface::Cylinder(c) => Self::Round {
                o: c.frame().origin(),
                z: Vec3::from(c.frame().z()),
                r: c.radius().mm(),
                slope: 0.0,
                cos: 1.0,
            },
            Surface::Cone(c) => Self::Round {
                o: c.frame().origin(),
                z: Vec3::from(c.frame().z()),
                r: c.radius().mm(),
                slope: c.slope(),
                cos: 1.0 / (1.0 + c.slope() * c.slope()).sqrt(),
            },
            _ => return None,
        })
    }

    /// How deep `p` lies under the surface (below zero outside), and the unit direction out of
    /// it there; `None` on a centre or an axis, where there is no one direction.
    fn depth(&self, p: Point3) -> Option<(f64, Vec3)> {
        match *self {
            Self::Plane { n, h } => Some((h - n.dot(p - Point3::ORIGIN), n)),
            Self::Ball { o, r } => {
                let d = p - o;
                let l = d.length();
                (l > 0.0).then(|| (r - l, d / l))
            }
            Self::Round {
                o,
                z,
                r,
                slope,
                cos,
            } => {
                let v = z.dot(p - o);
                let out = (p - o) - z * v;
                let l = out.length();
                (l > 0.0).then(|| ((r + slope * v - l) * cos, (out / l - z * slope) * cos))
            }
        }
    }
}

/// The corner faces of `body` that `asks` use up whole, and the nets among their sides, to be put
/// on the planes they are before anything is deleted.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: PF8547: the edge count of each face beside an asked edge; past that only for a face
// of three edges, all asked
pub(crate) fn find(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) -> Result<(Vec<CornerFace>, crate::flat::OnPlanes), InsertError> {
    let mut budget = cx.budget();
    let mut faces: BTreeSet<FaceId> = BTreeSet::new();
    for e in asks.iter().flat_map(|a| &a.edges) {
        if let Some(edge) = body.edge(*e) {
            faces.extend(edge.fins().map(|f| f.face));
        }
    }
    let mut flats = Flats::default();
    let mut found: Vec<CornerFace> = Vec::new();
    for f in faces {
        budget.charge(1)?;
        let Some(corner) = Corner::read(body, asks, f) else {
            continue;
        };
        if let Some(taken) = corner.taken(body, &mut flats, &mut budget, cx)?
            // a side that is itself used up is no side to close
            && !found
                .iter()
                .any(|x| taken.sides.contains(&x.face) || x.sides.contains(&taken.face))
        {
            found.push(taken);
        }
    }
    let net = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    if !found.iter().flat_map(|c| &c.sides).any(net) {
        return Ok((found, Vec::new()));
    }
    let all = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    let nets = flats.round_edges(body, &all, &mut budget, cx)?;
    Ok((found, nets))
}

/// A face of three edges, each asked at one radius with the edge that runs out of the corner
/// between it and the next.
struct Corner {
    face: FaceId,
    /// Its edges, `edges[i]` with side `sides[i]`.
    edges: [EdgeId; 3],
    sides: [FaceId; 3],
    /// Its vertices: `at[i]` where `edges[i]` ends and `edges[i + 1]` starts.
    at: [VertexId; 3],
    /// The edges that run out of them.
    out: [EdgeId; 3],
    radius: f64,
}

impl Corner {
    /// The corner at `face`, off the topology and the asks alone.
    fn read(body: &Brep, asks: &[BlendAsk], face: FaceId) -> Option<Self> {
        let f = body.face(face)?;
        let mut loops = f.loops();
        let (l, None) = (loops.next()?, loops.next()) else {
            return None;
        };
        let uses: Vec<(EdgeId, VertexId)> = l
            .uses()
            .take(4)
            .map(|u| (u.edge().id(), u.start().id()))
            .collect();
        let &[(a, va), (b, vb), (c, vc)] = uses.as_slice() else {
            return None;
        };
        let (edges, at) = ([a, b, c], [vb, vc, va]);
        let across = |e: EdgeId| {
            let [x, y] = two_faces(body, e)?;
            if x == face {
                Some(y)
            } else {
                (y == face).then_some(x)
            }
        };
        let sides = [across(a)?, across(b)?, across(c)?];
        let radius = radius_of(asks, a)?;
        let out_of = |v: VertexId| {
            let three: BTreeSet<EdgeId> = body.vertex(v)?.edges().map(|e| e.id()).collect();
            let mut out = three.iter().copied().filter(|e| !edges.contains(e));
            let one = out.next()?;
            (three.len() == 3 && out.next().is_none()).then_some(one)
        };
        let out = [out_of(vb)?, out_of(vc)?, out_of(va)?];
        // three edges out of three vertices, each between its two sides
        for (i, &e) in out.iter().enumerate() {
            let [x, y] = two_faces(body, e)?;
            let (s, t) = (*sides.get(i)?, *sides.get((i + 1) % 3)?);
            if s == t || !((x, y) == (s, t) || (x, y) == (t, s)) {
                return None;
            }
        }
        #[allow(clippy::float_cmp)] // one radius asked, not two that are near
        let one = edges
            .iter()
            .chain(&out)
            .all(|&e| radius_of(asks, e) == Some(radius));
        (one && out[0] != out[1] && out[1] != out[2] && out[2] != out[0]).then_some(Self {
            face,
            edges,
            sides,
            at,
            out,
            radius,
        })
    }

    /// The face as used up, where it is (module docs).
    fn taken(
        &self,
        body: &Brep,
        flats: &mut Flats,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<CornerFace>, InsertError> {
        let res = cx.doc.resolution();
        let (tol, zone, reach) = (res.approx().mm(), res.zone().mm(), res.xsect().mm());
        let r = self.radius;
        let mut n = [Vec3::ZERO; 3];
        for (n, &side) in n.iter_mut().zip(&self.sides) {
            match flats.outward(body, side, budget, cx)? {
                Some(up) => *n = up,
                None => return Ok(None),
            }
        }
        let Some(surface) = self.surface(body, tol, budget, cx)? else {
            return Ok(None);
        };
        let Some(read) = self.sharp(body, n, tol) else {
            return Ok(None);
        };
        let Some(at) = read.reached(&surface, r) else {
            return Ok(None);
        };
        if !at.exact && across(at.centres) > reach {
            return Ok(None);
        }
        for &e in self.edges.iter().chain(&self.out) {
            match crate::plan::convex(body, e, r, budget, cx.stop) {
                Ok(true) => {}
                Err(crate::PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(crate::PlanError::Stopped) => return Err(InsertError::Stopped),
                Ok(false) | Err(_) => return Ok(None),
            }
        }
        // the space between the face and `K` is clear of the rest of the body; one no larger
        // than the deletion's own tolerance holds nothing
        let k = read.k;
        if read.at.iter().any(|p| (*p - k).length() > reach) {
            let skip = [self.face, self.sides[0], self.sides[1], self.sides[2]];
            let clear = Sliver::of_corner(k, n, read.at, (tol, zone, reach))
                .and_then(|s| s.met(body, &skip));
            if clear != Some(false) {
                return Ok(None);
            }
        }
        let removed = if at.exact {
            // the face bounds a convex body inside the space it cuts off, whose three
            // triangles on the sides are then the larger
            let [a, b, c] = read.at.map(|p| p - k);
            let area = (a.cross(b).length() + b.cross(c).length() + c.cross(a).length()) / 2.0;
            Removed {
                how: Removal::Rounded,
                area,
                bound: 0.0,
            }
        } else {
            // the patch between the feet; the balls stand within `moved` of the one that takes
            // their place, whose face on the corner is less than half a sphere
            Removed {
                how: Removal::Collapsed,
                area: across(at.feet) * across(at.feet),
                bound: std::f64::consts::TAU * r * r * at.moved,
            }
        };
        Ok(Some(CornerFace {
            face: self.face,
            edges: self.edges,
            sides: self.sides,
            removed,
        }))
    }

    /// The face's surface, a net proved within `tol` of one read as that where the operation
    /// promotes nets.
    fn surface(
        &self,
        body: &Brep,
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Surface>, InsertError> {
        let Some(f) = body.face(self.face) else {
            return Ok(None);
        };
        if !matches!(f.surface(), Surface::Nurbs(_)) {
            return Ok(Some(f.surface().clone()));
        }
        let (true, Some(over), Some(acc)) = (
            cx.promotes(),
            crate::flat::patch(f),
            Accuracy::new(scx_num::units::Length::from_mm(tol)),
        ) else {
            return Ok(None);
        };
        match recognize(f.surface(), &over, acc, budget, cx.stop) {
            Ok(found) => Ok(found.filter(|r| r.owed.is_empty()).map(|r| r.surface)),
            Err(SurfaceError::Exhausted(e)) => Err(InsertError::Exhausted(e)),
            Err(SurfaceError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(None),
        }
    }

    /// The sharp corner the sides of outward normals `n` close to; `None` where they do not, or
    /// where the face does not stand between it and the body.
    fn sharp(&self, body: &Brep, n: [Vec3; 3], tol: f64) -> Option<Sharp> {
        let point = |v: VertexId| Some(body.vertex(v)?.point());
        let at = [point(self.at[0])?, point(self.at[1])?, point(self.at[2])?];
        // from the first vertex, on sides 0 and 1; the second stands on side 2
        let det = n[0].dot(n[1].cross(n[2]));
        let up = n[2].dot(at[1] - at[0]);
        let k = at[0] + n[0].cross(n[1]) * (up / det);
        // the ball on all three: `n_i . (c - k) = -1` for a unit radius
        let ball = (n[1].cross(n[2]) + n[2].cross(n[0]) + n[0].cross(n[1])) * (-1.0 / det);
        // sides so near one line that the corner is not placed within the tolerance
        let far = at.iter().map(|p| (*p - k).length()).fold(0.0, f64::max);
        let size = (k - Point3::ORIGIN).length() + far;
        let placed = size * f64::EPSILON * 8.0 / det.abs();
        if !(ball.length().is_finite() && placed <= tol) {
            return None;
        }
        let (mut along, mut middle) = ([Vec3::ZERO; 3], [0.0; 3]);
        for (i, &e) in self.out.iter().enumerate() {
            line(body, e, tol)?;
            let edge = body.edge(e)?;
            let (p, q) = (edge.start(), edge.end());
            let v = *self.at.get(i)?;
            let far = if p.id() == v { q } else { p };
            if far.id() == v || self.at.contains(&far.id()) {
                return None;
            }
            let near = *at.get(i)?;
            let d = far.point() - near;
            let l = d.length();
            if !(l > tol) {
                return None;
            }
            let d = d / l;
            let from = d.dot(near - k);
            if from < 0.0 {
                return None;
            }
            *along.get_mut(i)? = d;
            *middle.get_mut(i)? = from + l / 2.0;
        }
        Some(Sharp {
            k,
            ball,
            at,
            along,
            middle,
            rounding: size * f64::EPSILON * 8.0 + placed,
        })
    }
}

/// The radius `e` is asked at, a circular round of one radius.
fn radius_of(asks: &[BlendAsk], e: EdgeId) -> Option<f64> {
    let ask = asks.iter().find(|a| a.edges.contains(&e))?;
    match (&ask.size, ask.section) {
        (Size::Radius(r), Section::Circle) => Some(r.mm()),
        _ => None,
    }
}

/// The sharp corner a face cuts off.
struct Sharp {
    /// Where it is.
    k: Point3,
    /// The centre of the ball of unit radius on its three sides, from `k`.
    ball: Vec3,
    /// The face's vertices.
    at: [Point3; 3],
    /// The unit directions of its edges into the body.
    along: [Vec3; 3],
    /// Each edge's middle, as a distance from `k`.
    middle: [f64; 3],
    /// How far its figures are rounded.
    rounding: f64,
}

/// The farthest two of three points stand apart.
fn across([a, b, c]: [Point3; 3]) -> f64 {
    (b - a).length().max((c - b).length()).max((a - c).length())
}

/// How the balls at a face's vertices stand to the one on its sides.
struct Reached {
    /// Their centres.
    centres: [Point3; 3],
    /// Their feet on the face.
    feet: [Point3; 3],
    /// The farthest one's centre from the one ball's.
    moved: f64,
    /// Whether the one ball lies inside the face, to rounding.
    exact: bool,
}

impl Sharp {
    /// The balls of radius `r` at the vertices of a face on `surface`; `None` where the surface
    /// is not read, `k` is not on its far side, or the ball at an edge's middle is not inside.
    fn reached(&self, surface: &Surface, r: f64) -> Option<Reached> {
        let under = Inside::of(surface, self.k)?;
        if under.depth(self.k)?.0 > self.rounding {
            return None;
        }
        let c = self.k + self.ball * r;
        let lacks = r - under.depth(c)?.0;
        let exact = lacks <= self.rounding;
        let (mut centres, mut feet) = ([c; 3], [c; 3]);
        let mut moved = 0.0f64;
        for (i, (&d, &middle)) in self.along.iter().zip(&self.middle).enumerate() {
            // an edge the one ball takes to its middle is the corners' to refuse
            // (`taken_whole::corners_take`)
            let most = (middle - self.ball.dot(d) * r).max(0.0);
            if !(under.depth(c + d * most)?.0 >= r - self.rounding) {
                return None;
            }
            let (mut lo, mut hi) = (0.0, if exact { 0.0 } else { most });
            for _ in 0..HALVINGS {
                let mid = f64::midpoint(lo, hi);
                if under.depth(c + d * mid)?.0 < r {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let at = c + d * hi;
            *centres.get_mut(i)? = at;
            *feet.get_mut(i)? = at + under.depth(at)?.1 * r;
            moved = moved.max(hi);
        }
        Some(Reached {
            centres,
            feet,
            moved,
            exact,
        })
    }
}

/// `asks` without the picks of `found`'s edges, and each ask's place among them: one left with no
/// edge goes.
pub(crate) fn asks_on(asks: &[BlendAsk], found: &[CornerFace]) -> (Vec<BlendAsk>, Vec<usize>) {
    let gone: BTreeSet<EdgeId> = found.iter().flat_map(|c| c.edges).collect();
    asks.iter()
        .enumerate()
        .filter_map(|(place, a)| {
            let edges: Vec<EdgeId> = a
                .edges
                .iter()
                .copied()
                .filter(|e| !gone.contains(e))
                .collect();
            (!edges.is_empty()).then(|| {
                (
                    BlendAsk {
                        edges,
                        size: a.size.clone(),
                        section: a.section,
                    },
                    place,
                )
            })
        })
        .unzip()
}

/// The warnings of `found`: each face gone, taken by the rounds or below the resolution.
pub(crate) fn warnings(found: &[CornerFace]) -> impl Iterator<Item = Warning> + '_ {
    found.iter().map(|c| Warning {
        entity: Entity::Face(c.face),
        kind: WarningKind::FeatureRemoved { how: c.removed.how },
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::*;

    /// A ball's patches on a cube's corners are used up while the balls at their vertices, `sqrt(6) d`
    /// apart at `d` short of the size where they are one, are no farther than twice the resolution.
    #[test]
    fn a_patch_is_kept_from_where_its_corners_are_two_vertices() {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mm = Length::from_mm;
        let at = |x: f64| Frame::new(Point3::new(x, x, x), Vec3::Z, Vec3::X).unwrap();
        let one = 2.0 * doc.resolution().zone().mm() / 6f64.sqrt();
        for (d, used_up) in [(-0.1, 8), (0.0, 8), (one * 0.999, 8), (one * 1.001, 0)] {
            let r = 1.0 + 9.0 * 3f64.sqrt() - d;
            let cube = scx_make::block(&at(-10.0), [mm(20.0); 3], cx).unwrap().body;
            let ball = scx_make::sphere(&at(0.0), mm(r), cx).unwrap().body;
            let b = boolean(&cube, &ball, BooleanOp::Intersect, cx)
                .unwrap()
                .body;
            let ask = BlendAsk {
                edges: b.edges().map(scx_brep::Edge::id).collect(),
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            };
            let (found, nets) = find(&b, &[ask], cx).unwrap();
            assert_eq!((found.len(), nets.len()), (used_up, 0), "{d}");
        }
    }
}
