// Written for solidcorex. Apache-2.0.
//! A knot of an edge's curve at one of the edge's vertices, or within the resolution of it
//! (PF7205). The mesher samples a curve at its knots. Where that sample was the edge's only one
//! it was kept though it was the vertex's own place: two points of a face at one place, which no
//! triangulation takes, so the faces along the edge were not drawn.
//!
//! The solids are a block with one edge replaced by straight pieces that run along it at an
//! uneven speed (at an even one the mesher merges the knot away), and a prism whose rims are
//! closed edges slow at their start. Their volumes are the block's and the prism's.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};
use scx_tess::{TessSpec, display_mesh, display_plan};
use scx_testkit::bodies::{Kind, generate};
use scx_testkit::mesh as oracle;

/// A piece of the block's edge: its interval of the curve, and its ends along the edge, in
/// millimetres from the edge's start.
struct PieceOf {
    over: [f64; 2],
    ends: [f64; 2],
}

/// The seed-0 block with one edge replaced by `pieces` of one curve: the degree-one net through
/// `nodes`, each a parameter and a place along the edge, given from the edge's length.
fn block(nodes: impl Fn(f64) -> Vec<(f64, f64)>, pieces: impl Fn(f64) -> Vec<PieceOf>) -> Brep {
    let doc = Document::default();
    let whole = generate(Kind::Block, 0, 1).unwrap().draft;
    let whole = whole.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let old = whole.edges().next().unwrap();
    let id = old.id();
    let EdgeShape::Curve { curve, interval } = old.shape() else {
        panic!("a block's edge has a curve");
    };
    let (lo, hi) = (interval.min(), interval.max());
    let length = curve.point(lo).distance(curve.point(hi));
    let (nodes, pieces) = (nodes(length), pieces(length));
    // The old parameter at a place along the edge.
    let old_at = |x: f64| lo + (hi - lo) * x / length;
    let knots = || {
        let mut k: Vec<f64> = nodes.iter().map(|n| n.0).collect();
        k.insert(0, k[0]);
        k.push(k[k.len() - 1]);
        KnotVector::new(1, k).unwrap()
    };
    let points = nodes.iter().map(|n| {
        let p = curve.point(old_at(n.1));
        [p.x, p.y, p.z]
    });
    let line = NurbsCurve::new(knots(), points.collect(), None).unwrap();
    let line = Curve::Nurbs(Arc::new(line));

    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let (first, last) = (old.start().id(), old.end().id());
    let mut from = first;
    let mut made = Vec::new();
    for (k, piece) in pieces.iter().enumerate() {
        let to = if k + 1 == pieces.len() {
            last
        } else {
            let at = curve.point(old_at(piece.ends[1]));
            d.add_vertex(VertexRecord::new(at)).unwrap()
        };
        let over = Extent1d::new(piece.over[0], piece.over[1]).unwrap();
        let shape = EdgeShape::Curve {
            curve: line.clone(),
            interval: over,
        };
        made.push((d.add_edge(EdgeGeom::new(shape, [from, to])).unwrap(), over));
        from = to;
    }
    let faces: Vec<_> = whole.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        d.edit_face(f, |face| {
            for l in &mut face.loops {
                let Some(at) = l.uses.iter().position(|u| u.edge == id) else {
                    continue;
                };
                let sense = l.uses[at].sense;
                let UseGeom::Pcurve { curve, .. } = l.uses[at].geom.clone() else {
                    panic!("a block's edge has a pcurve");
                };
                let points = nodes.iter().map(|n| {
                    let q = curve.point(old_at(n.1));
                    [q.x, q.y]
                });
                let image = NurbsCurve::new(knots(), points.collect(), None).unwrap();
                let image = Arc::new(image);
                let mut uses: Vec<_> = made
                    .iter()
                    .map(|&(edge, interval)| {
                        let curve = Curve2::Nurbs(Arc::clone(&image));
                        EdgeUse::new(edge, sense, UseGeom::Pcurve { curve, interval })
                    })
                    .collect();
                if sense == Sense::Reversed {
                    uses.reverse();
                }
                l.uses.splice(at..=at, uses);
            }
        })
        .unwrap();
    }
    d.remove_edge(id).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The block's edge whole, its curve through `nodes` over `[0, 1]`.
fn one(nodes: impl Fn(f64) -> Vec<(f64, f64)>) -> Brep {
    block(nodes, |length| {
        vec![PieceOf {
            over: [0.0, 1.0],
            ends: [0.0, length],
        }]
    })
}

/// The prism over the triangle (0, 0), (4, 0), (0, 3), 2 high: one wall, a degree-one net whose
/// rims are closed edges with a vertex at the origin's corner, both slow there: half their
/// parameter takes them 5e-6 along.
fn prism() -> Brep {
    let doc = Document::default();
    let ring = [[0.0, 0.0], [5e-6, 0.0], [4.0, 0.0], [0.0, 3.0], [0.0, 0.0]];
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 0.5, 0.7, 0.85, 1.0, 1.0]).unwrap();
    let rim = |z: f64| {
        let points = ring.iter().map(|[x, y]| [*x, *y, z]).collect();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), points, None).unwrap()))
    };
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let solid = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(solid)).unwrap();
    let [low, high] = [0.0, 2.0].map(|z| {
        d.add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, z)))
            .unwrap()
    });
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut edge = |curve: Curve, over: Extent1d, ends| {
        let shape = EdgeShape::Curve {
            curve,
            interval: over,
        };
        d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    };
    let bottom = edge(rim(0.0), unit, [low, low]);
    let top = edge(rim(2.0), unit, [high, high]);
    let rise = Extent1d::new(0.0, 2.0).unwrap();
    let up = Line::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let seam = edge(Curve::Line(up), rise, [low, high]);
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let straight = |o: [f64; 2], dir: [f64; 2], interval: Extent1d| UseGeom::Pcurve {
        curve: Curve2::Line(
            Line2::new(Point2::new(o[0], o[1]), Vec2::new(dir[0], dir[1])).unwrap(),
        ),
        interval,
    };
    let net: Vec<[f64; 3]> = ring
        .iter()
        .flat_map(|[x, y]| [[*x, *y, 0.0], [*x, *y, 2.0]])
        .collect();
    let rise_knots = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
    let net = Net::new(ring.len(), 2, net).unwrap();
    let wall = NurbsSurface::new(knots(), rise_knots, net, None).unwrap();
    let around = LoopRecord::new(vec![
        EdgeUse::new(bottom, fw, straight([0.0, 0.0], [1.0, 0.0], unit)),
        EdgeUse::new(seam, fw, straight([1.0, 0.0], [0.0, 1.0], rise)),
        EdgeUse::new(top, rv, straight([0.0, 2.0], [1.0, 0.0], unit)),
        EdgeUse::new(seam, rv, straight([0.0, 0.0], [0.0, 1.0], rise)),
    ]);
    let sides = [outside, inside];
    let wall = Surface::Nurbs(Arc::new(wall));
    d.add_face(FaceRecord::new(wall, sides, vec![around]))
        .unwrap();
    // The floor faces down: its x runs along y.
    let floor = Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::Y).unwrap();
    let roof = Frame::new(Point3::new(0.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
    for (rim, frame, sense, swap) in [(bottom, floor, rv, true), (top, roof, fw, false)] {
        let points = ring
            .iter()
            .map(|&[x, y]| if swap { [y, x] } else { [x, y] });
        let image = NurbsCurve::new(knots(), points.collect(), None).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(image)),
            interval: unit,
        };
        let cap = Surface::Plane(Plane::new(frame));
        let lp = LoopRecord::new(vec![EdgeUse::new(rim, sense, geom)]);
        d.add_face(FaceRecord::new(cap, sides, vec![lp])).unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// `body` meshed under both modes and for display: no face left out, no edge short of
/// segments, every edge's points apart by more than the zone, the mesh closed, and its volume
/// `want`.
fn drawn_whole(body: &Brep, want: f64, what: &str) {
    let zone = body.resolution().zone().mm();
    let spec = TessSpec::new(Length::from_mm(0.01), body.resolution()).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut meshes = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (plan, stats) = display_plan(body, &spec, proofs, &mut budget, &stop).unwrap();
        let mesh = plan.mesh();
        meshes.push((
            format!("{what} {proofs:?}"),
            mesh.positions.clone(),
            mesh.triangles.clone(),
            mesh.edges.clone(),
            stats,
        ));
    }
    let (shown, stats) = display_mesh(body, &spec, &mut budget, &stop).unwrap();
    meshes.push((
        format!("{what} shown"),
        shown.positions().to_vec(),
        shown.triangles().to_vec(),
        shown.edges().to_vec(),
        stats,
    ));
    for (what, vertices, triangles, edges, stats) in meshes {
        assert!(stats.unmeshed.is_empty(), "{what}: {:?}", stats.unmeshed);
        assert!(
            stats.short_edges.is_empty(),
            "{what}: {:?}",
            stats.short_edges
        );
        for e in &edges {
            for w in e.points.windows(2) {
                let d = vertices[w[0] as usize].distance(vertices[w[1] as usize]);
                assert!(d > zone, "{what}: {:?} has a side {d:e} long", e.edge);
            }
        }
        let m = oracle::Mesh {
            vertices: vertices.iter().map(|q| [q.x, q.y, q.z]).collect(),
            triangles: triangles.clone(),
        };
        let v = oracle::violations(&m, oracle::Limits::default());
        assert!(v.is_empty(), "{what}: {v:?}");
        let volume: f64 = triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| vertices[i as usize] - Point3::ORIGIN);
                a.dot(b.cross(c)) / 6.0
            })
            .sum();
        // Planes alone: off by the zone over the faces at the most.
        assert!((volume - want).abs() < 1e-3, "{what}: {volume} of {want}");
    }
}

/// The seed-0 block's volume, by its box.
fn block_volume() -> f64 {
    let b = generate(Kind::Block, 0, 1).unwrap().draft;
    let b = b
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let points: Vec<Point3> = b.vertices().map(scx_brep::Vertex::point).collect();
    let near = |p: Point3| {
        let mut d: Vec<f64> = points.iter().map(|q| p.distance(*q)).collect();
        d.sort_by(f64::total_cmp);
        d[1] * d[2] * d[3]
    };
    near(points[0])
}

#[test]
fn a_piece_that_starts_a_hair_before_the_knot_at_its_vertex_is_drawn() {
    // The first piece ends on the knot, a quarter of the way along; the second starts before
    // it, by up to near the zone, 1e-5. The saved body's began 2.9e-8 before.
    for by in [0.0, 1e-9, 2.9e-8, 1e-6] {
        let body = block(
            |l| vec![(0.0, 0.0), (0.5, 0.25 * l), (1.0, l)],
            |l| {
                vec![
                    PieceOf {
                        over: [0.0, 0.5],
                        ends: [0.0, 0.25 * l],
                    },
                    PieceOf {
                        over: [0.5 - by, 1.0],
                        ends: [0.25 * l, l],
                    },
                ]
            },
        );
        drawn_whole(&body, block_volume(), &format!("by {by:e}"));
    }
}

#[test]
fn an_edge_slow_at_its_ends_is_drawn() {
    const S: f64 = 5e-6; // half the zone
    let volume = block_volume();
    let start = one(|l| vec![(0.0, 0.0), (0.5, S), (1.0, l)]);
    drawn_whole(&start, volume, "slow start");
    let end = one(|l| vec![(0.0, 0.0), (0.5, l - S), (1.0, l)]);
    drawn_whole(&end, volume, "slow end");
    let both = one(|l| vec![(0.0, 0.0), (0.6, S), (0.7, l - S), (1.0, l)]);
    drawn_whole(&both, volume, "slow both");
    // The curve starts off its vertex, and its middle is the vertex itself.
    let on = one(|l| vec![(0.0, -S), (0.5, 0.0), (1.0, l)]);
    drawn_whole(&on, volume, "on the vertex");
}

#[test]
fn closed_edges_slow_at_their_start_are_drawn() {
    drawn_whole(&prism(), 12.0, "prism");
}
