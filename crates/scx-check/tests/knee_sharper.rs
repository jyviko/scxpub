// Written for solidcorex. Apache-2.0.
//! A true knee (`scx_check::true_knee`, rows `PF2147` and `PF6383`) is read at the reading's own
//! place: an edge sharper there than the crossing of its two faces is no true knee, however
//! close to the crossing it stays and however well its turning over a longer arc agrees.
//!
//! The crossing is the parabola `y = x^2 / (2 s)` in `z = 0`, of radius `s` at the origin, where
//! the plane `z = 0` meets the surface `z = y - x^2 / (2 s)`. The edge is a curve near it with
//! its trims on the crossing, recorded as certified within an accuracy it keeps.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_check::Finding;
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

/// The control values of degree `d` over `[a, b]` of the polynomial `c[0] + c[1] x + ...`: its
/// blossom at `i` arguments `b` and the rest `a`.
fn bernstein(c: &[f64], d: usize, a: f64, b: f64) -> Vec<f64> {
    (0..=d)
        .map(|i| {
            // the elementary symmetric sums of the arguments
            let mut e = vec![0.0; d + 1];
            e[0] = 1.0;
            for n in 0..d {
                let x = if n < i { b } else { a };
                for j in (1..=n + 1).rev() {
                    e[j] += x * e[j - 1];
                }
            }
            let mut choose = 1.0;
            let mut sum = 0.0;
            for (j, &cj) in c.iter().enumerate() {
                sum += cj * e[j] / choose;
                choose *= (d - j) as f64 / (j + 1) as f64;
            }
            sum
        })
        .collect()
}

/// A graph `y = f(x)`: polynomials of degree at most 8, each over its span of `x`.
type Graph = [(Vec<f64>, [f64; 2])];

/// The graph's control points, on the parameter `x`, and knots.
fn graph(spans: &Graph) -> (KnotVector, Vec<[f64; 2]>) {
    let mut pts: Vec<[f64; 2]> = Vec::new();
    let mut knots = vec![spans[0].1[0]; 9];
    for (f, [a, b]) in spans {
        let ys = bernstein(f, 8, *a, *b);
        let xs = bernstein(&[0.0, 1.0], 8, *a, *b);
        let skip = usize::from(!pts.is_empty());
        pts.extend(xs.into_iter().zip(ys).map(|(x, y)| [x, y]).skip(skip));
        knots.extend([*b; 8]);
    }
    knots.push(spans.last().unwrap().1[1]);
    (KnotVector::new(8, knots).unwrap(), pts)
}

/// Two faces on the plane and on `z = y - x^2 / (2 s)`, sharing the edge drawn on the graph
/// `edge` over `|x| <= half`, its trims on the crossing, recorded as certified within `acc`;
/// each face closed by the curve at `y = half^2 / (2 s)` on its surface.
fn sheet(s: f64, half: f64, edge: &Graph, acc: f64) -> (Brep, EdgeId) {
    let doc = Document::default();
    let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let top = half * half / (2.0 * s);
    let record = Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(acc)).unwrap(),
        basis: Basis::Certified(Cert {
            claim: Claim::CurveToIntersection,
            bound: Length::from_mm(acc),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    });
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let ends = [-half, half].map(|x| {
        d.add_vertex(VertexRecord::new(Point3::new(x, top, 0.0)))
            .unwrap()
    });
    let (knots, pts) = graph(edge);
    let curve = NurbsCurve::new(knots, pts.iter().map(|p| [p[0], p[1], 0.0]).collect(), None);
    let mut g = EdgeGeom::new(
        EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(curve.unwrap())),
            interval: ext(-half, half),
        },
        ends,
    );
    g.accuracy = Some(record);
    let shared = d.add_edge(g).unwrap();
    let trim = |edge: EdgeId, sense: Sense, curve: Curve2| {
        let interval = ext(-half, half);
        EdgeUse::new(edge, sense, UseGeom::Pcurve { curve, interval })
    };
    let crossing = || {
        let (k, p) = graph(&[(vec![0.0, 0.0, 0.5 / s], [-half, half])]);
        Curve2::Nurbs(Arc::new(NurbsCurve::new(k, p, None).unwrap()))
    };
    let across = || Curve2::Line(Line2::new(Point2::new(0.0, top), Vec2::new(1.0, 0.0)).unwrap());

    let two = || KnotVector::new(2, vec![-half, -half, -half, half, half, half]).unwrap();
    let sag = bernstein(&[0.0, 0.0, 0.5 / s], 2, -half, half);
    let xs = [-half, 0.0, half];
    let (lo, hi) = (-top, 2.0 * top);
    let net = xs
        .iter()
        .zip(&sag)
        .flat_map(|(&x, &h)| [[x, lo, lo - h], [x, hi, hi - h]])
        .collect();
    let bent = NurbsSurface::new(
        two(),
        KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap(),
        Net::new(3, 2, net).unwrap(),
        None,
    )
    .unwrap();
    let flat = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap());
    let arch = NurbsCurve::new(
        two(),
        xs.iter()
            .zip(&sag)
            .map(|(&x, &h)| [x, top, top - h])
            .collect(),
        None,
    );
    let straight = Line::new(Point3::new(0.0, top, 0.0), Vec3::new(1.0, 0.0, 0.0));
    for (surface, closing, way) in [
        (
            Surface::Plane(flat),
            Curve::Line(straight.unwrap()),
            Sense::Forward,
        ),
        (
            Surface::Nurbs(Arc::new(bent)),
            Curve::Nurbs(Arc::new(arch.unwrap())),
            Sense::Forward,
        ),
    ] {
        let shape = EdgeShape::Curve {
            curve: closing,
            interval: ext(-half, half),
        };
        let closing = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        let uses = vec![
            trim(shared, way, crossing()),
            trim(closing, way.reversed(), across()),
        ];
        d.add_face(FaceRecord::new(
            surface,
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    (body, shared)
}

/// The radius [`scx_check::true_knee`] passes a reading of `r` at the origin for, if it does.
fn knee(b: &(Brep, EdgeId), r: f64) -> Option<f64> {
    scx_check::true_knee(b.0.edge(b.1).unwrap(), 0.0, r)
}

/// Whether the check's shape tests list the edge's own curve under their radius tolerance.
fn too_sharp(b: &(Brep, EdgeId)) -> bool {
    let doc = Document::with_resolution(b.0.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = scx_check::shapes(&b.0, &[b.1], &mut cx).unwrap();
    f.list
        .iter()
        .any(|x| matches!(x, Finding::CurveShape { edge, .. } if *edge == b.1))
}

/// Row `PF6383`, t2's short edge: over `|x| <= 0.04 s` the crossing `y = x^2 / (2 s)` and the
/// edge `y = 0.9 x^2 / s`, 1.8 times as sharp, 6.4e-4 `s` apart at most and recorded within
/// `1e-3 s`. The accuracy hides all of the bend from any bound on the whole edge's turning. The
/// crossing's own curve in the edge's place is a true knee. At `s = 0.015` mm the two are
/// 9.6e-6 mm apart, within the 1e-5 mm a body lets a trim stand off its edge.
#[test]
fn an_edge_too_short_to_show_its_sharper_turn_is_no_true_knee() {
    let s = 0.015;
    let (half, acc) = (0.04 * s, 1e-3 * s);
    let on = |c: f64| sheet(s, half, &[(vec![0.0, 0.0, c / s], [-half, half])], acc);
    let got = knee(&on(0.5), s).unwrap();
    assert!((got - s).abs() < 1e-12 * s, "{got}");
    assert_eq!(knee(&on(0.9), s / 1.8), None);
}

/// Row `PF6383`, t2's bump: `0.4 x^2 (1 - (x / d)^2)^3` on `|x| <= d` added to a long parabola
/// `y = x^2 / 2` (lengths over `s = 1e-3` mm). It meets the parabola to second order at `±d`, is
/// 1.8 times as sharp at the origin and stands 0.043 `d^2` off it at most. The check's radius
/// tolerance, a ten-thousandth of the edge's box, lies between the two radii: the parabola
/// passes the test itself and the bumped edge must not be passed as a true knee.
#[test]
fn a_short_bump_on_a_long_crossing_is_no_true_knee() {
    let (s, half, d) = (1e-3, 0.122, 0.04e-3);
    let parent = vec![0.0, 0.0, 0.5 / s];
    let own = sheet(s, half, &[(parent.clone(), [-half, half])], 1e-7);
    assert!(knee(&own, s).is_some());
    assert!(!too_sharp(&own), "the parabola's own turn");

    // 0.4 x^2 (1 - 3 u^2 + 3 u^4 - u^6) / s, u = x / d
    let (p, q) = (0.4 / s, d * d);
    let bump = vec![
        0.0,
        0.0,
        0.5 / s + p,
        0.0,
        -3.0 * p / q,
        0.0,
        3.0 * p / (q * q),
        0.0,
        -p / (q * q * q),
    ];
    let bumped = sheet(
        s,
        half,
        &[
            (parent.clone(), [-half, -d]),
            (bump, [-d, d]),
            (parent, [d, half]),
        ],
        1e-7,
    );
    assert_eq!(knee(&bumped, s / 1.8), None);
    assert!(too_sharp(&bumped), "the bump");
}
