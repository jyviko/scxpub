// Written for solidcorex. Apache-2.0.
//! What the corners of a face with straight edges decide without a search (row PF6377): the
//! gate of a direct edit asks these first, so that an edit of a plain solid does not pay for
//! the search a curved face behind it needs.
//!
//! A face on a plane bounded by straight edges lies in the convex hull of its corners, so where
//! the corners stand against a plane, the face does. A corner within `reach` of the plane is on
//! it: the zone and the rounding of the copies ([`zone_reach_3d`]), within which every check
//! holds two places to be one. An edge or a corner recorded less accurate than the zone says
//! nothing here, and the search is asked.
//!
//! Not upstream: the pin asks its crossing search of every pair.

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::Recorded;
use scx_num::tol::zone_reach_3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::Segment;

use crate::thin::outward_plane;

/// The most corners a body or a loop is read here with.
// perf: each reading is corners times faces (or edges); past this the search's boxes are cheaper.
// It chooses only how the same answer is reached.
const CORNERS: usize = 64;

/// How far from a plane a corner of `body` is still on it, `reaching` points of the body as far
/// out as any.
fn reach_of(body: &Brep, reaching: impl Iterator<Item = Point3>) -> f64 {
    let size = reaching
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0, |m: f64, x| m.max(x.abs()));
    zone_reach_3d(body.resolution().zone(), size).mm()
}

/// How far from a plane a corner of `body` is still on it.
pub(crate) fn reach(body: &Brep) -> f64 {
    let ends = body.bounding_box().map(|b| [b.min(), b.max()]);
    reach_of(body, ends.into_iter().flatten())
}

/// The corners of `face`, if it is on a plane and every edge of it is straight and held to the
/// zone, as its corners are.
fn corners(body: &Brep, face: Face<'_>) -> Option<Vec<(VertexId, Point3)>> {
    let zone = body.resolution().zone().mm();
    let held = |r: Option<&Recorded>| r.is_none_or(|r| r.acc.length().mm() <= zone);
    outward_plane(face)?;
    face.loops()
        .flat_map(scx_brep::Loop::uses)
        .map(|u| {
            let (e, v) = (u.edge(), u.start());
            let straight = matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            );
            (straight && held(e.accuracy()) && held(v.accuracy())).then(|| (v.id(), v.point()))
        })
        .collect()
}

/// Whether `body` is one convex solid of plane faces, each of one loop of straight edges: every
/// corner off a face is behind it by more than the reach. Then no two faces meet but at the
/// edges and corners they share, and no loop meets itself: an edge of a face lies on its
/// neighbour's plane, with every other corner of the face behind that plane, so the loop's
/// edges are the sides of the corners' hull. That takes two faces to share one side, one
/// corner or nothing ([`meet_once`]); any other body is left to the search.
pub(crate) fn convex(body: &Brep) -> bool {
    if body.vertices().len() > CORNERS {
        return false;
    }
    let all: Vec<(VertexId, Point3)> = body.vertices().map(|v| (v.id(), v.point())).collect();
    // perf: a body of straight edges reaches no farther than its corners. Its box would make
    // every face's, which nothing here reads.
    let reach = reach_of(body, all.iter().map(|&(_, p)| p));
    let mut rings: Vec<Ring> = Vec::new();
    let apart = body.faces().all(|face| {
        let Some((at, n)) = outward_plane(face) else {
            return false;
        };
        let Some(own) = corners(body, face) else {
            return false;
        };
        let once = |v: VertexId| own.iter().filter(|(o, _)| *o == v).count();
        let parted = face.loops().flat_map(scx_brep::Loop::uses).all(|u| {
            let mut fins = u.edge().fins().map(|fin| fin.face);
            matches!((fins.next(), fins.next(), fins.next()), (Some(a), Some(b), None) if a != b)
        });
        face.loops().len() == 1
            && parted
            && all.iter().all(|&(v, p)| {
                let h = (p - at).dot(n);
                match once(v) {
                    0 => h < -reach,
                    1 => h.abs() <= reach,
                    _ => false,
                }
            })
            && {
                rings.push(
                    face.loops()
                        .flat_map(scx_brep::Loop::uses)
                        .map(|u| (u.edge().id(), u.start().id()))
                        .collect(),
                );
                true
            }
    });
    apart && meet_once(&rings)
}

/// A face's one loop: each side's edge and the corner it starts from, in order.
type Ring = Vec<(EdgeId, VertexId)>;

/// Whether every two of the loops `rings` share nothing, one corner, or one side and its two
/// ends: no two sides, joined or apart, and no corner off the side they share.
fn meet_once(rings: &[Ring]) -> bool {
    rings.iter().enumerate().all(|(i, a)| {
        rings.iter().skip(i + 1).all(|b| {
            let sides = a
                .iter()
                .filter(|(e, _)| b.iter().any(|(o, _)| o == e))
                .count();
            let corners = a
                .iter()
                .filter(|(_, v)| b.iter().any(|(_, o)| o == v))
                .count();
            // A side brings its two ends, so with one side two corners are its own.
            matches!((sides, corners), (0, 0 | 1) | (1, 2))
        })
    })
}

/// Whether faces `a` and `b` of `body` are proved not to pass through each other by the corners
/// of one of them: all on one side of the other's plane, but for one corner or the two ends of
/// one edge that both faces have. `reach`: [`reach`] of `body`.
pub(crate) fn beside(body: &Brep, a: FaceId, b: FaceId, reach: f64) -> bool {
    let (Some(a), Some(b)) = (body.face(a), body.face(b)) else {
        return false;
    };
    one_side(body, a, b, reach) || one_side(body, b, a, reach)
}

/// [`beside`], the corners of `face` against the plane of `of`.
fn one_side(body: &Brep, of: Face<'_>, face: Face<'_>, reach: f64) -> bool {
    let Some((at, n)) = outward_plane(of) else {
        return false;
    };
    let Some(own) = corners(body, face) else {
        return false;
    };
    let (mut front, mut behind) = (false, false);
    let mut on: Vec<VertexId> = Vec::new();
    for (v, p) in own {
        let h = (p - at).dot(n);
        // A corner that is no number is on neither side: the search is asked.
        if h > reach {
            front = true;
        } else if h < -reach {
            behind = true;
        } else if h.is_finite() {
            on.push(v);
        } else {
            return false;
        }
    }
    if front == behind {
        return false;
    }
    let mut met = of.loops().flat_map(scx_brep::Loop::uses);
    match on.as_slice() {
        [] => true,
        [v] => met.any(|u| u.start().id() == *v),
        [v, w] => met.any(|u| {
            let ends = [u.start().id(), u.end().id()];
            (ends == [*v, *w] || ends == [*w, *v])
                && u.edge().fins().any(|fin| fin.face == face.id())
        }),
        _ => false,
    }
}

/// Whether the loop of lines `ring` is a convex polygon with every corner off an edge's line by
/// more than `res`: a region, as [`scx_planar::Region`] would find it. `false` says nothing.
pub(crate) fn convex_ring(ring: &[Segment], res: f64) -> bool {
    if !(3..=CORNERS).contains(&ring.len()) {
        return false;
    }
    let Some(at) = ring
        .iter()
        .map(|s| match *s {
            Segment::Line { start, .. } => Some(start),
            _ => None,
        })
        .collect::<Option<Vec<Point2>>>()
    else {
        return false;
    };
    let n = at.len();
    let edge = |i: usize| Some((*at.get(i)?, *at.get((i + 1) % n)?));
    // The side the third corner is on; every other must be on it.
    let Some(side) = edge(0)
        .zip(at.get(2))
        .map(|((p, q), r)| (q - p).cross(*r - p).signum())
    else {
        return false;
    };
    (0..n).all(|i| {
        let Some((p, q)) = edge(i) else {
            return false;
        };
        let along = q - p;
        let far = res * along.length();
        at.iter()
            .enumerate()
            .filter(|&(j, _)| j != i && j != (i + 1) % n)
            .all(|(_, &r)| side * along.cross(r - p) > far)
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::BooleanOp;
    use scx_brep::Document;
    use scx_brep::op::{Cx, PlainCx};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    use super::*;

    fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&at, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    }

    /// The face on the plane `n . p = h`, facing `n`.
    fn facing(body: &Brep, n: Vec3, h: f64) -> FaceId {
        body.faces()
            .find(|f| {
                outward_plane(*f).is_some_and(|(at, m)| {
                    m.dot(n) > 1.0 - 1e-12
                        && ((at - Point3::new(0.0, 0.0, 0.0)).dot(n) - h).abs() < 1e-9
                })
            })
            .unwrap()
            .id()
    }

    #[test]
    fn only_a_solid_with_every_corner_behind_every_face_is_convex() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let whole = block([0.0; 3], [20.0, 20.0, 10.0], cx);
        assert!(convex(&whole));
        for (at, size) in [
            // a notch along an edge, a step down one corner, a cavity
            ([10.0, -1.0, 6.0], [11.0, 22.0, 5.0]),
            ([10.0, 10.0, 6.0], [11.0, 11.0, 5.0]),
            ([5.0, 5.0, 3.0], [4.0, 4.0, 4.0]),
        ] {
            let tool = block(at, size, cx);
            let cut = scx_boolean::boolean(&whole, &tool, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            assert!(!convex(&cut), "less a block at {at:?}");
        }
    }

    /// The loops of a cube share one side or nothing. A neighbour with two of a face's sides,
    /// apart or joined, or with a corner off the side they share, is not read by corners.
    #[test]
    fn faces_that_share_more_than_one_side_are_left_to_the_search() {
        let ring = |at: &[(u32, u32)]| -> Ring {
            at.iter()
                .map(|&(e, v)| (EdgeId::from_raw(e), VertexId::from_raw(v)))
                .collect()
        };
        let face = ring(&[(0, 0), (1, 1), (2, 2), (3, 3)]);
        let beside = |other: &[(u32, u32)]| meet_once(&[face.clone(), ring(other)]);
        // apart, at one corner, along the side 0-1
        assert!(beside(&[(10, 10), (11, 11), (12, 12)]));
        assert!(beside(&[(10, 2), (11, 11), (12, 12)]));
        assert!(beside(&[(0, 1), (10, 0), (11, 11), (12, 12)]));
        // the sides 0-1 and 2-3, and nothing between them
        assert!(!beside(&[(0, 1), (10, 0), (2, 3), (11, 2)]));
        // the sides 0-1 and 1-2, joined at 1
        assert!(!beside(&[(1, 2), (0, 1), (10, 0), (11, 11)]));
        // the side 0-1 and the corner 2 off it; two corners and no side
        assert!(!beside(&[(0, 1), (10, 0), (11, 2), (12, 12)]));
        assert!(!beside(&[(10, 0), (11, 11), (12, 1), (13, 13)]));
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cube = block([0.0; 3], [1.0; 3], &mut plain.cx(&doc));
        assert!(convex(&cube));
    }

    /// A notch in the top along y and one in the bottom along x: their walls stand across each
    /// other's planes, which the corners do not decide; a wall and its floor, or two outer
    /// faces, are decided.
    #[test]
    fn corners_decide_a_pair_only_from_one_side() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mut body = block([0.0; 3], [20.0, 20.0, 10.0], cx);
        for (at, size) in [
            ([10.0, -1.0, 6.0], [11.0, 22.0, 5.0]),
            ([-1.0, 10.0, -1.0], [22.0, 11.0, 5.0]),
        ] {
            let tool = block(at, size, cx);
            body = scx_boolean::boolean(&body, &tool, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        let reach = reach(&body);
        let (wall, floor) = (facing(&body, Vec3::X, 10.0), facing(&body, Vec3::Z, 6.0));
        let other = facing(&body, Vec3::Y, 10.0);
        assert!(!beside(&body, wall, other, reach));
        assert!(!beside(&body, other, wall, reach));
        assert!(beside(&body, wall, floor, reach));
        assert!(beside(&body, facing(&body, Vec3::Z, 10.0), floor, reach));
    }

    #[test]
    fn a_ring_is_convex_only_past_the_resolution() {
        let ring = |at: &[[f64; 2]]| -> Vec<Segment> {
            let p = |i: usize| {
                let [x, y] = at[i % at.len()];
                Point2::new(x, y)
            };
            (0..at.len())
                .map(|i| Segment::line(p(i), p(i + 1)))
                .collect()
        };
        let res = 1e-3;
        let square = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        assert!(convex_ring(&ring(&square), res));
        let mut back = square;
        back.reverse();
        assert!(convex_ring(&ring(&back), res));
        // a dent, a bowtie, a five-pointed star, a strip thinner than the resolution
        assert!(!convex_ring(
            &ring(&[[0.0, 0.0], [4.0, 0.0], [1.0, 1.0], [0.0, 4.0]]),
            res
        ));
        assert!(!convex_ring(
            &ring(&[[0.0, 0.0], [4.0, 4.0], [4.0, 0.0], [0.0, 4.0]]),
            res
        ));
        assert!(!convex_ring(
            &ring(&[
                [0.0, 3.0],
                [2.0, -3.0],
                [-3.0, 1.0],
                [3.0, 1.0],
                [-2.0, -3.0]
            ]),
            res
        ));
        assert!(!convex_ring(
            &ring(&[[0.0, 0.0], [4.0, 0.0], [4.0, 5e-4], [0.0, 5e-4]]),
            res
        ));
    }
}
