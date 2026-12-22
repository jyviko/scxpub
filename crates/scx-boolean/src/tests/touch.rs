// Written for solidcorex. Apache-2.0.
//! PF1229: a tangent hit of two edges inside the stretch along which they are within
//! coincidence of each other, where that stretch reaches an end vertex of one of them that the
//! other edge already touches, is that vertex's touch: one merged point, not two (the tangent
//! form of the pin's one proto vertex per crossing, #17595), when the angle between the edges
//! is proved smaller at the vertex than at the hit; where neither is proved nonzero it is
//! refused undecided. Stage 3 alone, on contacts set by
//! hand on blocks: `a`'s bottom front edge runs along x through `b`'s corner at x = 0.5, and
//! `b`'s bottom front edge runs on along it from there.

use scx_brep::{Brep, EdgeId, EdgeShape, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;

use super::{cuboid, pt};
use crate::contact::{Contact, Member, On, Touched};
use crate::geom::{Operands, Side};
use crate::points::merge;
use crate::{BooleanError, BooleanRefusal};

/// The edge of `body` whose two ends are `p` and `q` (to rounding), either way.
fn edge_between(body: &Brep, p: Point3, q: Point3) -> EdgeId {
    let at = |s: Point3, p: Point3| s.distance(p) <= 1e-12;
    body.edges()
        .find(|e| {
            let [s, t] = e.ends().map(|v| body.vertex(v).unwrap().point());
            (at(s, p) && at(t, q)) || (at(s, q) && at(t, p))
        })
        .unwrap()
        .id()
}

fn vertex_at(body: &Brep, p: Point3) -> VertexId {
    body.vertices().find(|v| v.point() == p).unwrap().id()
}

/// The parameter of `p` on edge `e` of `body`.
fn t_on(body: &Brep, e: EdgeId, p: Point3) -> f64 {
    let EdgeShape::Curve { curve, .. } = body.edge(e).unwrap().shape() else {
        panic!("a block's edge has a curve");
    };
    curve.invert(p, None).unwrap().foot().at
}

fn contact(a: (On, Point3), b: (On, Point3), reach: f64, tangent: bool) -> Contact {
    Contact {
        members: [
            Member {
                on: a.0,
                point: a.1,
            },
            Member {
                on: b.0,
                point: b.1,
            },
        ],
        reach,
        tangent,
        sampled: [None, None],
        banded: false,
        off_end: None,
        placed_by: None,
    }
}

/// A merged point as the tests compare it: the vertex anchoring it, if any, and where.
type Seen = (Option<(Side, VertexId)>, Point3);

/// `b`: the block 1.5 by 1 by 1 from its corner at x = 0.5, turned by `turn` radians about z
/// there.
fn b_block(turn: f64, doc: scx_brep::Document) -> Brep {
    let frame = Frame::new(
        pt([0.5, 0.0, 0.0]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cos(turn), sin(turn), 0.0),
    )
    .unwrap();
    let size = [1.5, 1.0, 1.0].map(Length::from_mm);
    block(&frame, size, &doc).unwrap().body
}

/// The points merged from `b`'s corner touching `a`'s edge and a hit of the two edges `far`
/// along `b`'s bottom front edge from the corner, `tangent` or not, with `a` `a_hi` long in x
/// and `b` turned by `turn` about z at its corner.
fn merged(far: f64, tangent: bool, a_hi: f64, turn: f64) -> Result<Vec<Seen>, BooleanError> {
    let doc = scx_brep::Document::default();
    let r = doc.resolution().zone().mm();
    let a = cuboid([0.0; 3], [a_hi, 1.0, 1.0], doc);
    let b = b_block(turn, doc);
    let corner = pt([0.5, 0.0, 0.0]);
    let hit_b = pt([0.5 + far * r * cos(turn), far * r * sin(turn), 0.0]);
    let hit = pt([hit_b.x, 0.0, 0.0]);
    let ea = edge_between(&a, pt([0.0; 3]), pt([a_hi, 0.0, 0.0]));
    let gb = edge_between(
        &b,
        corner,
        pt([0.5 + 1.5 * cos(turn), 1.5 * sin(turn), 0.0]),
    );
    let vb = vertex_at(&b, corner);
    let on_a = |p: Point3| {
        (
            On::Edge {
                edge: ea,
                t: t_on(&a, ea, p),
            },
            p,
        )
    };
    let contacts = [
        contact(on_a(corner), (On::Vertex(vb), corner), r, false),
        contact(
            on_a(hit),
            (
                On::Edge {
                    edge: gb,
                    t: t_on(&b, gb, hit_b),
                },
                hit_b,
            ),
            r,
            tangent,
        ),
    ];
    let ops = Operands { a: &a, b: &b };
    let points = merge(
        ops,
        &Touched::default(),
        &contacts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )?
    .points;
    let mut seen: Vec<_> = points.iter().map(|p| (p.anchor, p.at)).collect();
    seen.sort_by(|p, q| p.1.x.total_cmp(&q.1.x));
    Ok(seen)
}

/// The tangent hit 8.7 resolutions along the shared stretch of two edges that run along each
/// other: the angle between them is proved nonzero neither at `b`'s corner nor at the hit, so
/// both may be tangent and whether the hit is the corner's touch is not decided. Refused, not
/// joined (the cone-wall rounds join because the angle there is proved smaller at the corner,
/// `scx-blend` `cone_wall`).
#[test]
fn a_tangent_hit_along_an_edge_running_along_it_is_refused_undecided() {
    let doc = scx_brep::Document::default();
    let b = b_block(0.0, doc);
    let vb = vertex_at(&b, pt([0.5, 0.0, 0.0]));
    let Err(BooleanError::Refused(BooleanRefusal::TouchUndecided {
        operand, vertex, ..
    })) = merged(8.7, true, 1.0, 0.0)
    else {
        panic!("not refused TouchUndecided");
    };
    assert_eq!((operand, vertex), (Side::B.operand(), vb));
}

/// A hit that is not tangent is a crossing placed by its own solve: it stays its own point.
#[test]
fn a_crossing_hit_beside_a_touched_corner_stays_its_own_point() {
    assert_eq!(merged(8.7, false, 1.0, 0.0).unwrap().len(), 2);
}

/// `a`'s edge ending 4 resolutions past the corner: the stretch of `b`'s edge from the corner
/// to the hit 8.7 resolutions along leaves `a`'s edge past its end, so it is not proved within
/// the reach and the two stay apart.
#[test]
fn a_tangent_hit_past_the_shared_stretch_stays_its_own_point() {
    let r = scx_brep::Document::default().resolution().zone().mm();
    assert_eq!(merged(8.7, true, 0.5 + 4.0 * r, 0.0).unwrap().len(), 2);
}

/// `b`'s edge leaving the corner at 0.05 radians to `a`'s: the hit 8.7 resolutions along it is
/// within reach of `a`'s edge (0.43 of a resolution off), but the two edges cross at the
/// corner at the same angle as at the hit, not proved smaller there, so the hit's tangency
/// (if any) is not the corner's and the hit stays a point of its own (as PF983's 4.003 ledge
/// round: arcs 7.5e-4 radians apart at the wall's corner, parallel at the hit 1e-3 along).
#[test]
fn a_tangent_hit_on_an_edge_crossing_at_the_corner_stays_its_own_point() {
    assert_eq!(merged(8.7, true, 1.0, 0.05).unwrap().len(), 2);
}
