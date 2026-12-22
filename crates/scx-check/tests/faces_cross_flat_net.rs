// Written for solidcorex. Apache-2.0.
//! Row `PF6926`: a flat face held as a NURBS net, and a wall that leaves it along a shared edge.
//! The sheet is the trapezium `(-1, -3) (12, -3) (10, 0) (0, 0)` in `z = 0`, so its partials turn
//! within its plane. The wall stands on the sheet's side `y = 0`:
//! `(10 u, -w t, a t + b t^2)` for `t` in `0..1`, over the sheet, its chart sheared so that the
//! shared edge runs across its box and lies on no side of it. It meets `z = 0` at `t = 0`, the
//! shared edge, and at `t = -a / b`, the line `y = w a / b`, inside both faces where that lies in
//! `0..1`: a crossing as deep as the line lies from the edge.

#![allow(missing_docs, clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, Given, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_check::{Finding, Findings, faces_cross};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

/// The wall's `w`, `a` and `b`.
#[derive(Clone, Copy)]
struct Wall {
    w: f64,
    a: f64,
    b: f64,
}

/// Leaves the sheet at 45 degrees and bends on up: the shared edge is all they share.
const CLEAR: Wall = Wall {
    w: 1.0,
    a: 1.0,
    b: 1.0,
};
/// Starts down, 45 degrees under the sheet, and comes up through it half a millimetre in.
const THROUGH: Wall = Wall {
    w: 1.0,
    a: -1.0,
    b: 2.0,
};
/// Starts down at 0.2 to the sheet and comes up through it at `y = -8e-4`, 80 times the
/// resolution from the edge; between the two it lies up to `a^2 / 4 b = 4e-5` under it.
const HAIR: Wall = Wall {
    w: 0.2,
    a: -0.04,
    b: 10.0,
};

/// How far the wall's chart is sheared: the shared edge is `v = SHEAR u` there.
const SHEAR: f64 = 0.2;

/// A use of an edge: its sense in the loop and its curve in the face's chart.
type Use = (EdgeId, Sense, Curve2);
/// A face: its net's degrees, control points (`u` first) and weights, and its loop.
type Leaf = ([usize; 2], Vec<[f64; 3]>, Option<Vec<f64>>, Vec<Use>);

fn unit() -> Extent1d {
    Extent1d::new(0.0, 1.0).unwrap()
}

/// The knots of one Bezier piece, or of the four quarters of a circle where `round`.
fn knots(degree: usize, round: bool) -> KnotVector {
    let inner: &[f64] = if round {
        &[0.25, 0.25, 0.5, 0.5, 0.75, 0.75]
    } else {
        &[]
    };
    let (low, high) = (vec![0.0; degree + 1], vec![1.0; degree + 1]);
    KnotVector::new(degree, [low, inner.to_vec(), high].concat()).unwrap()
}

/// The line in a chart from `from` along `by`.
fn along([u, v]: [f64; 2], [du, dv]: [f64; 2]) -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(u, v), Vec2::new(du, dv)).unwrap())
}

/// The unit circle's control points and weights over `knots(2, true)`.
const RING: [([f64; 2], f64); 9] = {
    const C: f64 = core::f64::consts::FRAC_1_SQRT_2;
    [
        ([1.0, 0.0], 1.0),
        ([1.0, 1.0], C),
        ([0.0, 1.0], 1.0),
        ([-1.0, 1.0], C),
        ([-1.0, 0.0], 1.0),
        ([-1.0, -1.0], C),
        ([0.0, -1.0], 1.0),
        ([1.0, -1.0], C),
        ([1.0, 0.0], 1.0),
    ]
};

/// A body of nets put together from plain values, each mapped by `m`.
struct Sewing<'a> {
    d: Draft,
    m: &'a Affine,
}

impl<'a> Sewing<'a> {
    fn new(m: &'a Affine) -> Self {
        Self { d: Draft::new(), m }
    }

    fn put(&self, p: [f64; 3]) -> [f64; 3] {
        self.m.apply(Point3::from(p)).to_array()
    }

    fn vertex(&mut self, p: [f64; 3]) -> VertexId {
        let p = self.put(p).into();
        self.d.add_vertex(VertexRecord::new(p)).unwrap()
    }

    fn edge(&mut self, curve: Curve, ends: [VertexId; 2]) -> EdgeId {
        let shape = EdgeShape::Curve {
            curve,
            interval: unit(),
        };
        self.d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    }

    fn line(&mut self, ends: [VertexId; 2]) -> EdgeId {
        let [p, q] = ends.map(|v| self.d.vertex(v).unwrap().point());
        self.edge(Curve::Line(Line::new(p, q - p).unwrap()), ends)
    }

    /// The Bezier curve on `points`, the first and last of them at `ends`.
    fn bezier(&mut self, points: &[[f64; 3]], ends: [VertexId; 2]) -> EdgeId {
        let points: Vec<_> = points.iter().map(|&p| self.put(p)).collect();
        let curve = NurbsCurve::new(knots(points.len() - 1, false), points, None).unwrap();
        self.edge(Curve::Nurbs(Arc::new(curve)), ends)
    }

    /// The circle of radius `r` about the z axis at height `z`, from `at` round to it.
    fn ring(&mut self, r: f64, z: f64, at: VertexId) -> EdgeId {
        let points = RING.map(|([x, y], _)| self.put([r * x, r * y, z]));
        let weights = RING.map(|(_, w)| w);
        let curve = NurbsCurve::new(knots(2, true), points.to_vec(), Some(weights.to_vec()));
        self.edge(Curve::Nurbs(Arc::new(curve.unwrap())), [at, at])
    }

    /// The body of `leaves`, the last the lowest face id where `turned_round`.
    fn body(mut self, mut leaves: Vec<Leaf>, turned_round: bool) -> Brep {
        let doc = Document::default();
        let shell = ShellRecord::new(RegionId::OUTSIDE);
        let shell = self.d.add_shell(shell).unwrap();
        if turned_round {
            leaves.reverse();
        }
        for ([du, dv], points, weights, uses) in leaves {
            let (rows, cols) = (points.len() / (dv + 1), dv + 1);
            let points = points.into_iter().map(|p| self.put(p)).collect();
            let net = Net::new(rows, cols, points).unwrap();
            let weights = weights.map(|w| Net::new(rows, cols, w).unwrap());
            let (ku, kv) = (knots(du, rows > du + 1), knots(dv, false));
            let surface = NurbsSurface::new(ku, kv, net, weights).unwrap();
            let surface = Surface::Nurbs(Arc::new(surface));
            let round = uses.iter().map(|u| (u.0, u.1)).collect();
            let given: Vec<Given> = uses
                .into_iter()
                .map(|(edge, sense, pcurve)| Given {
                    edge,
                    sense,
                    pcurve,
                    interval: unit(),
                    bound: None,
                })
                .collect();
            let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
            let (loops, _) = self
                .d
                .fitted_loops(
                    &surface,
                    &[round],
                    &given,
                    &doc,
                    Proofs::Prove,
                    budget,
                    &stop,
                )
                .unwrap();
            let face = FaceRecord::new(surface, [shell, shell], loops);
            self.d.add_face(face).unwrap();
        }
        self.d.finish(&doc).unwrap().0
    }
}

/// The sheet's corners: on its near edge (`y = 0`), then its far one.
const NEAR: [[f64; 3]; 2] = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
const FAR: [[f64; 3]; 2] = [[-1.0, -3.0, 0.0], [12.0, -3.0, 0.0]];

/// The sheet on its near edge `ab`, its far edge `cd`, and the sides `db` and `ac`.
fn sheet([ab, cd, db, ac]: [EdgeId; 4]) -> Leaf {
    let uses = vec![
        (cd, Sense::Forward, along([0.0, 0.0], [1.0, 0.0])),
        (db, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
        (ab, Sense::Reversed, along([0.0, 1.0], [1.0, 0.0])),
        (ac, Sense::Forward, along([0.0, 1.0], [0.0, -1.0])),
    ];
    let points = vec![FAR[0], NEAR[0], FAR[1], NEAR[1]];
    ([1, 1], points, None, uses)
}

/// The sheet and the wall.
fn walled(Wall { w, a, b }: Wall, m: &Affine, turned_round: bool) -> Brep {
    let mut s = Sewing::new(m);
    let side = |x: f64| [[x, 0.0, 0.0], [x, -0.5 * w, 0.5 * a], [x, -w, a + b]];
    let [va, vb] = NEAR.map(|p| s.vertex(p));
    let [vc, vd] = FAR.map(|p| s.vertex(p));
    let [ve, vf] = [10.0, 0.0].map(|x| s.vertex(side(x)[2]));
    let ab = s.line([va, vb]);
    let flat = [ab, s.line([vc, vd]), s.line([vd, vb]), s.line([va, vc])];
    let (be, fe) = (s.bezier(&side(10.0), [vb, ve]), s.line([vf, ve]));
    let af = s.bezier(&side(0.0), [va, vf]);
    // `t = V v - SHEAR u` over the unit square, `V = 1 + SHEAR`: the control points of a
    // polynomial of degree 2 each way read `u` as `i / 2`, `u^2` as 1 at `i = 2` only and `u v`
    // as `i j / 4`.
    let high = 1.0 + SHEAR;
    let last = |i: u8| if i == 2 { 1.0 } else { 0.0 };
    let points = (0..3_u8).flat_map(|i| (0..3_u8).map(move |j| (i, j)));
    let points = points
        .map(|(i, j)| {
            let (u, v) = (f64::from(i) / 2.0, f64::from(j) / 2.0);
            let t = high * v - SHEAR * u;
            let tt = high * high * last(j) - 2.0 * high * SHEAR * u * v + SHEAR * SHEAR * last(i);
            [10.0 * u, -w * t, a * t + b * tt]
        })
        .collect();
    let (slope, up) = (SHEAR / high, 1.0 / high);
    let uses = vec![
        (ab, Sense::Forward, along([0.0, 0.0], [1.0, slope])),
        (be, Sense::Forward, along([1.0, slope], [0.0, up])),
        (fe, Sense::Reversed, along([0.0, up], [1.0, slope])),
        (af, Sense::Reversed, along([0.0, 0.0], [0.0, up])),
    ];
    s.body(
        vec![sheet(flat), ([2, 2], points, None, uses)],
        turned_round,
    )
}

/// The sheet and an arch over it on both its near and its far edge: across, the cubic with the
/// heights `up` at its two inner control points.
fn arched(up: [f64; 2], m: &Affine, turned_round: bool) -> Brep {
    let mut s = Sewing::new(m);
    let [va, vb] = NEAR.map(|p| s.vertex(p));
    let [vc, vd] = FAR.map(|p| s.vertex(p));
    let side = |k: usize| {
        let at = |t: f64, z: f64| {
            let ([x, y, _], [p, q, _]) = (NEAR[k], FAR[k]);
            [x + t * (p - x), y + t * (q - y), z]
        };
        [NEAR[k], at(1.0 / 3.0, up[0]), at(2.0 / 3.0, up[1]), FAR[k]]
    };
    let (ab, cd) = (s.line([va, vb]), s.line([vc, vd]));
    let flat = [ab, cd, s.line([vd, vb]), s.line([va, vc])];
    let (bd, ac) = (s.bezier(&side(1), [vb, vd]), s.bezier(&side(0), [va, vc]));
    let uses = vec![
        (ab, Sense::Forward, along([0.0, 0.0], [1.0, 0.0])),
        (bd, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
        (cd, Sense::Reversed, along([0.0, 1.0], [1.0, 0.0])),
        (ac, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
    ];
    let points = [side(0), side(1)].concat();
    s.body(
        vec![sheet(flat), ([1, 3], points, None, uses)],
        turned_round,
    )
}

/// The ring wall's radius where it leaves its floor and at its top.
const FOOT: f64 = 5.0;
const TOP: f64 = 4.0;

/// What stands on the ring wall.
#[derive(Clone, Copy, PartialEq, Eq)]
enum On {
    /// The flat disc inside its rim, on a square net.
    Rim,
    /// A flat face in `y = 0`, from the seam in past the axis to `x = -6`.
    Seam,
}

/// A wall all round the z axis from the circle of radius [`FOOT`] in to that of [`TOP`]: across,
/// `(FOOT - t, a t + b t^2)`, its seam one edge used twice; and the flat face `on` it.
fn ringed([a, b]: [f64; 2], on: On, m: &Affine, turned_round: bool) -> Brep {
    let mut s = Sewing::new(m);
    let h = a + b;
    let rise = [
        [FOOT, 0.0, 0.0],
        [0.5 * (FOOT + TOP), 0.0, 0.5 * a],
        [TOP, 0.0, h],
    ];
    let (foot, top) = (s.vertex(rise[0]), s.vertex(rise[2]));
    let (rim, lip) = (s.ring(FOOT, 0.0, foot), s.ring(TOP, h, top));
    let seam = s.bezier(&rise, [foot, top]);
    let ring = RING
        .iter()
        .flat_map(|&([x, y], w)| rise.map(|[r, _, z]| ([r * x, r * y, z], w)));
    let (points, weights) = ring.unzip();
    let uses = vec![
        (rim, Sense::Forward, along([0.0, 0.0], [1.0, 0.0])),
        (seam, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
        (lip, Sense::Reversed, along([0.0, 1.0], [1.0, 0.0])),
        (seam, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
    ];
    let wall = ([2, 2], points, Some(weights), uses);
    let flat = match on {
        On::Rim => {
            let corners = [[-6.0, -6.0], [-6.0, 6.0], [6.0, -6.0], [6.0, 6.0]];
            let circle = RING.map(|([x, y], _)| [x, y].map(|x| 0.5 + FOOT * x / 12.0));
            let weights = RING.map(|(_, w)| w).to_vec();
            let circle = NurbsCurve::new(knots(2, true), circle.to_vec(), Some(weights));
            let circle = Curve2::Nurbs(Arc::new(circle.unwrap()));
            let points = corners.map(|[x, y]| [x, y, 0.0]).to_vec();
            ([1, 1], points, None, vec![(rim, Sense::Forward, circle)])
        }
        On::Seam => {
            // Its net spans x from -6 to 6 and z from 0 to the wall's top.
            let corners = [[-6.0, 0.0], [-6.0, h], [6.0, 0.0], [6.0, h]];
            let [low, high] = [0.0, h].map(|z| s.vertex([-6.0, 0.0, z]));
            let (under, over) = (s.line([low, foot]), s.line([high, top]));
            let end = s.line([low, high]);
            let at = rise.map(|[x, _, z]| [(x + 6.0) / 12.0, z / h]);
            let up = NurbsCurve::new(knots(2, false), at.to_vec(), None).unwrap();
            let uses = vec![
                (under, Sense::Forward, along([0.0, 0.0], [at[0][0], 0.0])),
                (seam, Sense::Forward, Curve2::Nurbs(Arc::new(up))),
                (over, Sense::Reversed, along([0.0, 1.0], [at[2][0], 0.0])),
                (end, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
            ];
            let points = corners.map(|[x, z]| [x, 0.0, z]).to_vec();
            ([1, 1], points, None, uses)
        }
    };
    s.body(vec![flat, wall], turned_round)
}

/// The body where it lies, turned, and turned and carried out to `x = 2000`; each both ways
/// round.
fn each_place(body: impl Fn(&Affine, bool) -> Brep, read: impl Fn(&str, &Findings)) {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let far = Affine::translation(Vec3::new(2000.0, 0.0, 0.0)) * turn;
    for (place, m) in [
        ("in place", Affine::IDENTITY),
        ("turned", turn),
        ("far", far),
    ] {
        for turned_round in [false, true] {
            let b = body(&m, turned_round);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let doc = Document::with_resolution(b.resolution());
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::default(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let found = faces_cross(&b, &mut cx).unwrap();
                read(
                    &format!("{place}, turned round {turned_round}, {proofs:?}"),
                    &found,
                );
            }
        }
    }
}

fn clear(name: &str, f: &Findings) {
    assert!(f.list.is_empty() && f.undecided.is_empty(), "{name}: {f:?}");
}

fn crossed(name: &str, f: &Findings) {
    let crossed = |x: &Finding| matches!(x, Finding::FacesCross { .. });
    assert!(f.list.iter().any(crossed), "{name}: {f:?}");
}

#[test]
fn a_wall_off_a_flat_net_is_decided_beside_their_edge() {
    each_place(
        |m, round| walled(CLEAR, m, round),
        |name, f| {
            clear(name, f);
            assert!(f.spent.work < WORK, "{name}: {}", f.spent.work);
        },
    );
}

#[test]
fn a_wall_that_comes_back_through_a_flat_net_crosses_it() {
    each_place(|m, round| walled(THROUGH, m, round), crossed);
}

#[test]
fn a_wall_that_comes_back_a_hair_from_the_edge_crosses_it() {
    each_place(|m, round| walled(HAIR, m, round), crossed);
}

#[test]
fn an_arch_on_two_edges_of_a_flat_net_is_clear() {
    each_place(|m, round| arched([4.0, 4.0], m, round), clear);
}

/// Up from the one edge and down to the other from below: through the sheet between them.
#[test]
fn a_wave_on_two_edges_of_a_flat_net_crosses_it_between_them() {
    each_place(|m, round| arched([4.0, -4.0], m, round), crossed);
}

/// Over the sheet, through it 0.03 short of the far edge, and up to that edge from below.
#[test]
fn an_arch_that_comes_back_beside_its_second_edge_crosses_the_sheet_there() {
    each_place(|m, round| arched([4.0, -0.04], m, round), crossed);
}

#[test]
fn a_wall_round_a_flat_floor_s_rim_is_clear() {
    each_place(|m, round| ringed([1.0, 1.0], On::Rim, m, round), clear);
}

/// Down from the rim and up again through the floor half a millimetre in, all the way round. With
/// the floor's face first the search does not trace that circle to its end, and says so.
#[test]
fn a_wall_round_a_floor_s_rim_that_comes_back_through_the_floor_is_not_clear() {
    each_place(
        |m, round| ringed([-1.0, 2.0], On::Rim, m, round),
        |name, f| {
            if name.contains("turned round true") {
                crossed(name, f);
            }
            assert!(
                !f.list.is_empty() || !f.undecided.is_empty(),
                "{name}: {f:?}"
            );
        },
    );
}

/// The seam is one edge the wall uses twice, and the fin's too. The fin runs out through the
/// wall's other side.
#[test]
fn a_flat_fin_on_a_wall_s_seam_crosses_the_wall_s_far_side() {
    each_place(|m, round| ringed([1.0, 1.0], On::Seam, m, round), crossed);
}

/// Units of work: some times what the cells beside the edge take, and far under a sweep's.
const WORK: u64 = 4_000;
