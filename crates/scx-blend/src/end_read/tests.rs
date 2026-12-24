// Written for solidcorex. Apache-2.0.
//! The normals an edge comes in to at a pole, against planes and closed forms.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use super::{End, Leg, end, normal};
use scx_brep::op::PlainCx;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_stitch::{Want, stitch};
use scx_surface::{Cone, Surface};
use std::sync::Arc;

type P = [f64; 3];

/// The sheet of the bilinear net `[[S(0, 0), S(0, 1)], [S(1, 0), S(1, 1)]]`.
fn sheet(points: [P; 4]) -> Brep {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 2, points.to_vec()).unwrap();
    let net = NurbsSurface::new(k(), k(), net, None).unwrap();
    let doc = Document::default();
    scx_make::nurbs_sheet(net, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The floor `z = 0` over `y <= 0` and a wall that rises from the x axis by `turn`, with a pole at
/// the origin whose other stored point is `off`; and the edge between them.
fn wedge(turn: f64, off: P) -> (Brep, EdgeId) {
    let floor = sheet([
        [0.0, -10.0, 0.0],
        [0.0, 0.0, 0.0],
        [10.0, -10.0, 0.0],
        [10.0, 0.0, 0.0],
    ]);
    let up = [0.0, 10.0 * fmath::cos(turn), 10.0 * fmath::sin(turn)];
    let wall = sheet([[0.0; 3], [10.0, 0.0, 0.0], off, up]);
    let doc = Document::default();
    let body = stitch(&[&floor, &wall], Want::Sheets, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    let e = body.edges().find(|e| e.uses().len() == 2).unwrap().id();
    (body, e)
}

/// The end of the edge at the origin.
fn at_the_pole(body: &Brep, e: EdgeId, within: f64) -> End {
    let edge = body.edge(e).unwrap();
    let [t0, t1] = crate::chain::curve_of(body, e).unwrap().1;
    let first = edge.start().point().to_vec().length() < 1e-9;
    let t = if first { t0 } else { t1 };
    let tol = Document::default().resolution().approx().mm();
    end(
        body,
        e,
        t,
        (tol, within),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// A wall that stands off its floor by 2 degrees all along the edge does so at a pole too, stored
/// as one point or as two a rounding apart in any direction, those among them that give the pole
/// the floor's own normal; and one that lies on along the floor's plane is tangent there.
#[test]
fn a_rounding_at_a_pole_does_not_turn_its_faces() {
    let two = 2.0_f64.to_radians();
    let ulp = 10.0_f64.next_up() - 10.0;
    let offs = [
        [0.0; 3],
        [0.0, ulp, 0.0],
        [0.0, -ulp, 0.0],
        [0.0, 0.0, ulp],
        [ulp, 0.0, 0.0],
        [0.0, 1e-9, 0.0],
    ];
    for off in offs {
        let (body, e) = wedge(two, off);
        let got = at_the_pole(&body, e, 5e-6);
        assert_eq!((got.tangent, got.held), (false, true), "{off:?}");
        // the sine itself, from either side
        let sine = fmath::sin(two);
        for (within, tangent) in [(sine - 1e-6, false), (sine + 1e-6, true)] {
            let got = at_the_pole(&body, e, within);
            assert_eq!((got.tangent, got.held), (tangent, true), "{off:?} {within}");
        }
        let (body, e) = wedge(0.0, off);
        let got = at_the_pole(&body, e, 5e-6);
        assert_eq!((got.tangent, got.held), (true, true), "{off:?}");
    }
}

/// An edge that comes in to a cone's apex along a generator has the generator's normal there, on
/// a cone that opens up or down.
#[test]
fn an_edge_at_a_cones_apex_has_its_generators_normal() {
    for half in [0.3, -0.3] {
        let r = Length::from_mm(2.0);
        let cone = Surface::Cone(Cone::new(Frame::WORLD, r, half, Sense::Forward).unwrap());
        let pole = cone.pole_lines()[0].unwrap();
        for u in [0.0, 0.2, 0.7] {
            let on = cone.normal(Point2::new(u, 0.0), [Approach::Above; 2]);
            let want: Vec3 = on.unwrap().as_vec();
            let p: Point3 = pole.point;
            let leg = Leg {
                at: Point2::new(u, pole.v),
                into: [0.0, 1.0],
                away: [0.0, 1.0],
                face: [-1.0, 0.0],
            };
            let (n, error) = normal(&cone, &leg, (p, 5e-6, 5e-6), None).unwrap();
            assert!(
                (n - want).length() < 1e-14 + error,
                "{half} {u}: {n:?} {want:?}"
            );
            assert!(error < 1e-12, "{error}");
        }
    }
}

/// The degree and knots, one direction of a net or a curve.
fn knots(degree: usize, at: &[f64]) -> KnotVector {
    KnotVector::new(degree, at.to_vec()).unwrap()
}

/// `S = (v, v h, v^2 h + v max(h, 0))`, `h = u - 1/2`, on the unit square: the side `v = 0` is one
/// point, and there the net is creased along `u = 1/2`. The normal's limit at it is along z over
/// the lower `u` and along `(0, 1, -1)` over the upper.
fn creased() -> NurbsSurface<3> {
    let points = vec![
        [0.0; 3],
        [0.5, -0.25, 0.0],
        [1.0, -0.5, -0.5],
        [0.0; 3],
        [0.5, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0; 3],
        [0.5, 0.25, 0.25],
        [1.0, 0.5, 1.0],
    ];
    let u = knots(1, &[0.0, 0.0, 0.5, 1.0, 1.0]);
    let v = knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    NurbsSurface::new(u, v, Net::new(3, 3, points).unwrap(), None).unwrap()
}

/// How a net on the unit square is stored: either parameter reversed, the two exchanged.
#[derive(Debug, Clone, Copy)]
struct Stored {
    back: [bool; 2],
    swap: bool,
}

impl Stored {
    fn all() -> impl Iterator<Item = Self> {
        (0..8).map(|k| Self {
            back: [k & 1 != 0, k & 2 != 0],
            swap: k & 4 != 0,
        })
    }

    fn net(self, mut net: NurbsSurface<3>) -> NurbsSurface<3> {
        for (back, axis) in self.back.into_iter().zip([ParamAxis::U, ParamAxis::V]) {
            if back {
                net = net.reversed(axis);
            }
        }
        if self.swap { net.swapped() } else { net }
    }

    fn point(self, [u, v]: [f64; 2]) -> [f64; 2] {
        let u = if self.back[0] { -u } else { u };
        let v = if self.back[1] { -v } else { v };
        if self.swap { [v, u] } else { [u, v] }
    }

    /// Whether `S_u x S_v` is the other way.
    fn turned(self) -> bool {
        (self.back[0] != self.back[1]) != self.swap
    }

    /// The leg of a pcurve that runs straight from `at` to `far`, its face to the side of `face`.
    fn leg(self, at: [f64; 2], far: [f64; 2], face: [f64; 2]) -> Leg {
        let [p, q, f] = [at, far, face].map(|x| self.point(x));
        let away = [q[0] - p[0], q[1] - p[1]];
        let len = away[0].hypot(away[1]);
        let into = away.map(|x| x / len);
        let left = [-into[1], into[0]];
        let on_left = (f[0] - p[0]) * left[0] + (f[1] - p[1]) * left[1] > 0.0;
        Leg {
            at: Point2::new(p[0], p[1]),
            into,
            away,
            face: if on_left { left } else { left.map(|x| -x) },
        }
    }
}

/// The normal at a pole on a crease is the limit over the piece the edge comes in from, however
/// the net is stored; along the crease, over the piece its face lies on; and where the edge stands
/// to neither side and the two differ, there is none.
#[test]
fn a_pole_on_a_crease_has_the_normal_of_the_edges_own_side() {
    let (low, high) = ([0.25, 0.5], [0.75, 0.5]);
    let [flat, steep] = [[0.0, 0.0, -1.0], [0.0, 1.0, -1.0]]
        .map(|n| Vec3::from_array(n).normalized().unwrap().as_vec());
    for stored in Stored::all() {
        let net = Surface::Nurbs(Arc::new(stored.net(creased())));
        let read = |leg: &Leg| normal(&net, leg, (Point3::new(0.0, 0.0, 0.0), 5e-6, 5e-6), None);
        let pole = [0.5, 0.0];
        let cases = [
            (low, low, flat),
            (low, high, flat),
            (high, low, steep),
            (high, high, steep),
            ([0.5, 0.5], low, flat),
            ([0.5, 0.5], high, steep),
        ];
        for (far, face, want) in cases {
            let face = if far == face { [0.5, 0.5] } else { face };
            let want = if stored.turned() { -want } else { want };
            let (n, error) = read(&stored.leg(pole, far, face)).unwrap();
            assert!(
                (n - want).length() <= error + 1e-14,
                "{stored:?} {far:?}: {n:?}"
            );
            assert!(error < 1e-12, "{stored:?} {far:?}: {error}");
        }
        // it leaves to one side and is on the other by its middle
        let mut curled = stored.leg(pole, low, high);
        curled.away = stored.leg(pole, high, low).away;
        assert!(read(&curled).is_none(), "{stored:?}");
    }
}

/// `S = (v, v h^2, v^2 h)`: at the pole on `h = 0` the normal's first term is of the second order
/// and turns with the line the edge comes in on, so it is not read off a line straight in.
#[test]
fn a_poles_normal_that_turns_with_the_line_in_is_not_read() {
    // h = -1/2 .. 1/2 and h^2 in Bernstein form
    let (h, hh) = ([-0.5, 0.0, 0.5], [0.25, -0.25, 0.25]);
    let points = (0..3)
        .flat_map(|i| [[0.0; 3], [0.5, 0.5 * hh[i], 0.0], [1.0, hh[i], h[i]]])
        .collect();
    let bezier = || knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    let net = Net::new(3, 3, points).unwrap();
    let net = NurbsSurface::new(bezier(), bezier(), net, None).unwrap();
    for stored in Stored::all() {
        let net = Surface::Nurbs(Arc::new(stored.net(net.clone())));
        let read = |leg: &Leg| normal(&net, leg, (Point3::new(0.0, 0.0, 0.0), 5e-6, 5e-6), None);
        let aslant = stored.leg([0.5, 0.0], [0.25, 0.5], [0.0, 0.0]);
        assert!(read(&aslant).is_none(), "{stored:?}");
        let straight = stored.leg([0.5, 0.0], [0.5, 0.5], [0.0, 0.0]);
        assert!(read(&straight).is_some(), "{stored:?}");
    }
}

/// A Bezier curve through the control points.
fn bezier<const D: usize>(points: &[[f64; D]]) -> NurbsCurve<D> {
    let p = points.len() - 1;
    let mut at = vec![0.0; p + 1];
    at.resize(2 * p + 2, 1.0);
    NurbsCurve::new(knots(p, &at), points.to_vec(), None).unwrap()
}

/// A sheet of [`joined`]: its net, the shared edge's pcurve, its other edges from that edge's end
/// round to the origin (each a curve, none at a pole's side, its pcurve and its ends, run from the
/// origin's side), and whether its loop runs the other way.
type Side = (
    NurbsSurface<3>,
    Curve2,
    Vec<(Option<Curve>, Curve2, [P; 2])>,
    bool,
);

/// The body of two sheets that share an edge from the origin to `to`: the edge's curve over
/// `[0, 1]`, and the sheets.
fn joined(curve: Curve, to: P, sides: Vec<Side>) -> (Brep, EdgeId) {
    let doc = Document::default();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut placed: Vec<(P, _)> = Vec::new();
    let mut vertex = |d: &mut Draft, p: P| {
        if let Some(&(_, id)) = placed.iter().find(|(q, _)| *q == p) {
            return id;
        }
        let at = Point3::new(p[0], p[1], p[2]);
        let id = d.add_vertex(VertexRecord::new(at)).unwrap();
        placed.push((p, id));
        id
    };
    let mut edge = |d: &mut Draft, curve: Option<Curve>, ends: [P; 2]| {
        let ends = ends.map(|p| vertex(d, p));
        let shape = curve.map_or(EdgeShape::Collapsed, |curve| EdgeShape::Curve {
            curve,
            interval: unit,
        });
        d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    };
    let e = edge(&mut d, Some(curve), [[0.0; 3], to]);
    for (net, pcurve, others, turned) in sides {
        let used = |e, sense, curve| {
            let interval = unit;
            EdgeUse::new(e, sense, UseGeom::Pcurve { curve, interval })
        };
        let mut uses = vec![used(e, Sense::Forward, pcurve)];
        for (curve, pcurve, ends) in others {
            let e = edge(&mut d, curve, ends);
            uses.push(used(e, Sense::Reversed, pcurve));
        }
        if turned {
            uses.reverse();
            for u in &mut uses {
                u.sense = u.sense.reversed();
            }
        }
        let net = Surface::Nurbs(Arc::new(net));
        d.add_face(FaceRecord::new(
            net,
            [shell; 2],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    let (body, _) = d.finish(&doc).map_err(|e| e.cause).unwrap();
    (body, e)
}

/// The net of [`creased`] trimmed along `u = (1 - v) / 2`, on its lower piece, and the sheet
/// `z = -x^3 / 2` it runs on into: the two share the edge `(v, -v^2 / 2, -v^3 / 2)` and are tangent
/// at the pole, however the net is stored. Its upper piece stands 45 degrees off there.
#[test]
fn an_edge_into_a_creased_pole_is_tangent_by_its_own_piece() {
    let curve = |points: &[P]| Curve::Nurbs(Arc::new(bezier(points)));
    let plane = |points: &[[f64; 2]]| Curve2::Nurbs(Arc::new(bezier(points)));
    let third = 1.0 / 3.0;
    let to = [1.0, -0.5, -0.5];
    let corner = [1.0, 1.0, -0.5];
    for stored in Stored::all() {
        let on = |a, b| plane(&[stored.point(a), stored.point(b)]);
        let side = (
            Some(curve(&[[0.0; 3], [0.5, -0.25, 0.0], to])),
            on([0.0, 0.0], [0.0, 1.0]),
            [[0.0; 3], to],
        );
        let pole = (None, on([0.5, 0.0], [0.0, 0.0]), [[0.0; 3]; 2]);
        let net = (
            stored.net(creased()),
            on([0.5, 0.0], [0.0, 1.0]),
            vec![side, pole],
            stored.turned(),
        );
        let x = [0.0, third, 2.0 * third, 1.0];
        let points = (0..4)
            .flat_map(|i| {
                let z = if i == 3 { -0.5 } else { 0.0 };
                [[x[i], -1.0, z], [x[i], 1.0, z]]
            })
            .collect();
        let ku = knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
        let kv = knots(1, &[-1.0, -1.0, 1.0, 1.0]);
        let next = NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None).unwrap();
        let next = (
            next,
            plane(&[[0.0, 0.0], [0.5, 0.0], [1.0, -0.5]]),
            vec![
                (
                    Some(curve(&[corner, to])),
                    plane(&[[1.0, 1.0], [1.0, -0.5]]),
                    [corner, to],
                ),
                (
                    Some(curve(&[
                        [0.0; 3],
                        [third, third, 0.0],
                        [2.0 * third, 2.0 * third, 0.0],
                        corner,
                    ])),
                    plane(&[[0.0, 0.0], [1.0, 1.0]]),
                    [[0.0; 3], corner],
                ),
            ],
            false,
        );
        let shared = curve(&[
            [0.0; 3],
            [third, 0.0, 0.0],
            [2.0 * third, -third / 2.0, 0.0],
            to,
        ]);
        let (body, e) = joined(shared, to, vec![net, next]);
        let got = at_the_pole(&body, e, 5e-6);
        assert_eq!((got.tangent, got.held), (true, true), "{stored:?}");
    }
}

/// An edge ends at a knot its stored curve turns at: the edge's direction there is the one it
/// comes in with, not the one the curve goes on with.
#[test]
fn an_edges_direction_at_its_end_is_from_inside_it() {
    let two = 2.0_f64.to_radians();
    let (body, e) = wedge(two, [0.0; 3]);
    let mut d = body.edit();
    let old = body.edge(e).unwrap();
    let forward = old.start().point().to_vec().length() < 1e-9;
    let EdgeShape::Curve { interval, .. } = old.shape() else {
        panic!("not a curve");
    };
    let (a, b) = (interval.min(), interval.max());
    let w = b - a;
    let mut points = vec![
        [0.0, 0.0, -5.0],
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 5.0],
    ];
    if !forward {
        points.reverse();
    }
    let turned =
        NurbsCurve::new(knots(1, &[a - w, a - w, a, b, b + w, b + w]), points, None).unwrap();
    d.edge_mut(e).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(turned)),
        interval: *interval,
    };
    let (body, _) = d.finish(&Document::default()).map_err(|e| e.cause).unwrap();
    let [t0, t1] = crate::chain::curve_of(&body, e).unwrap().1;
    let tol = Document::default().resolution().approx().mm();
    for t in [t0, t1] {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = end(&body, e, t, (tol, 5e-6), &mut budget, &stop).unwrap();
        assert_eq!((got.tangent, got.held), (false, true), "{t}");
    }
}
