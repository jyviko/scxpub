// Written for solidcorex. Apache-2.0.
//! The side of a slab under a steep plane jogs inwards round a convex arc and a concave one,
//! and its top edge is rounded or chamfered by a ball nearly as big as the convex arc (row
//! `PF901` group 11). There the ball's centre runs along an ellipse a thirtieth of the edge's,
//! and the planes square to the edge miss it.
//!
//! The truth is an integral along the edge. The ball at the angle `φ` round an arc of radius
//! `R` is centred `R - r` from the arc's axis (`R + r` round the concave one), `r` below the
//! plane. Its foot on the wall, its foot on the plane and the edge's point at `φ` make a
//! triangle whose sides lie on the wall's ruling, on the plane and on the chamfer. So the edge
//! loses the volume these triangles sweep: the integral of the triangle's vector area along the
//! path of its centroid. A round gives back the ball's segment between the chord and the arc,
//! swept the same way.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chain, Size, Trace, TraceError, blend, trace};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The slab's half length and left side, the plane `z = H + S x`, and the jog: the side's level
/// line `x = W`, a convex arc of radius `R` and a concave one of radius `Q`, and a
/// level line again.
const L: f64 = 8.0;
const LEFT: f64 = -6.0;
const W: f64 = 4.0;
const H: f64 = 12.0;
const S: f64 = 1.0;
const R: f64 = 1.0;
const Q: f64 = 3.0;

/// How far round each of the jog's arcs runs, and the ball that rounds it.
#[derive(Debug, Clone, Copy)]
struct Jog {
    turn: f64,
    ball: f64,
}

/// The ball leaves the convex arc's centre ellipse 0.03 wide, and the plane square to the edge at
/// its middle misses it ([`TraceError::Station`]).
const TIGHT: Jog = Jog {
    turn: PI / 3.0,
    ball: 0.97,
};
/// The centre's ellipse is 0.4 wide and the arc a third as long: the plane at the edge's middle
/// holds a ball, but that ball touches the arc's cylinder beyond the arc
/// ([`TraceError::StartsOutside`], row `PF900`).
const SHORT: Jog = Jog {
    turn: 0.4,
    ball: 0.6,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn extruded(segs: Vec<Segment>, frame: &Frame, span: [f64; 2]) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(span[0]), mm(span[1]));
    extrude(&region, frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The slab: its right side jogs inwards, its top lies on the plane.
fn slab(jog: Jog) -> Brep {
    let p = Point2::new;
    let arcs = arcs(jog);
    let on = |a: &Arc, d: [f64; 2]| p(a.at[0] + a.radius * d[0], a.at[1] + a.radius * d[1]);
    let [from, mid] = [on(&arcs[0], [1.0, 0.0]), on(&arcs[0], unit(jog.turn))];
    let to = on(&arcs[1], [-1.0, 0.0]);
    let centre = |a: &Arc| p(a.at[0], a.at[1]);
    let outline = vec![
        Segment::line(p(LEFT, -L), p(W, -L)),
        Segment::line(p(W, -L), from),
        Segment::arc(centre(&arcs[0]), from, mid, Sense::Forward),
        Segment::arc(centre(&arcs[1]), mid, to, Sense::Reversed),
        Segment::line(to, p(to.x, L)),
        Segment::line(p(to.x, L), p(LEFT, L)),
        Segment::line(p(LEFT, L), p(LEFT, -L)),
    ];
    let post = extruded(outline, &Frame::WORLD, [0.0, 3.0 * H]);
    // the wedge under the plane, its section in x and z drawn along -y
    let side = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let w = 10.0;
    let corners = [p(-w, -1.0), p(w, -1.0), p(w, H + S * w), p(-w, H - S * w)];
    let wedge = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let wedge = extruded(wedge, &side, [-w, w]);
    let doc = Document::default();
    boolean(
        &post,
        &wedge,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edges all of whose points `on` takes.
fn edges_where(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| on(curve.point(*t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// One arc of the jog: its axis, its radius, how far the ball's centre stands from the axis,
/// and the directions from the axis it runs between.
struct Arc {
    at: [f64; 2],
    radius: f64,
    ball: f64,
    from: f64,
    to: f64,
}

fn unit(a: f64) -> [f64; 2] {
    let (s, c) = fmath::sin_cos(a);
    [c, s]
}

/// The jog's arcs. The concave arc's axis lies on the line of the two axes.
fn arcs(jog: Jog) -> [Arc; 2] {
    let d = unit(jog.turn);
    let at = [W - R, 0.0];
    [
        Arc {
            at,
            radius: R,
            ball: R - jog.ball,
            from: 0.0,
            to: jog.turn,
        },
        Arc {
            at: [at[0] + (R + Q) * d[0], at[1] + (R + Q) * d[1]],
            radius: Q,
            ball: Q + jog.ball,
            from: PI + jog.turn,
            to: PI,
        },
    ]
}

/// The top edges of the jogged side: a line, the two arcs, a line.
fn jogged(body: &Brep) -> Vec<EdgeId> {
    edges_where(body, |p| {
        (p.z - H - S * p.x).abs() < 1e-9 && p.x > LEFT + 1.0 && p.y.abs() <= L
    })
    .into_iter()
    .filter(|&e| {
        let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().shape() else {
            return false;
        };
        curve.point(interval.mid()).y.abs() < L - 1e-6
    })
    .collect()
}

/// `n` midpoints of `[a, b]` and the width of their cells.
fn cells(a: f64, b: f64, n: u32) -> impl Iterator<Item = [f64; 2]> {
    let h = (b - a) / f64::from(n);
    (0..n).map(move |i| [a + h * (f64::from(i) + 0.5), h])
}

/// The slab under its plane: the integral of `H + S x` over the outline, by Green's theorem.
fn slab_volume(jog: Jog) -> f64 {
    let f = |x: f64| H * x + 0.5 * S * x * x;
    let curved: f64 = arcs(jog)
        .iter()
        .flat_map(|a| {
            let (at, r) = (a.at[0], a.radius);
            cells(a.from, a.to, 20_000).map(move |[t, h]| {
                let [c, _] = unit(t);
                (at + r * c, r * c * h)
            })
        })
        .map(|(x, dy)| f(x) * dy)
        .sum();
    let [first, last] = arcs(jog);
    let to = last.at[0] - Q;
    let lines = f(W) * (first.at[1] + L) + f(to) * (L - last.at[1]) - f(LEFT) * 2.0 * L;
    lines + curved
}

/// What the jog loses to its ball (the module docs).
fn lost(jog: Jog, section: Section) -> f64 {
    let r = jog.ball;
    let up = Vec3::new(-S, 0.0, 1.0) * (1.0 / (1.0 + S * S).sqrt());
    let drop = r * (1.0 + S * S).sqrt();
    // the triangle's vector area and centroid, and the segment's, with the edge's point and the
    // ball's centre at `e` and `b` from above
    let at = |e: [f64; 2], b: [f64; 2]| {
        let ball = Point3::new(b[0], b[1], H + S * b[0] - drop);
        let edge = Point3::new(e[0], e[1], H + S * e[0]);
        let wall = Point3::new(e[0], e[1], ball.z);
        let top = ball + up * r;
        let area = (wall - edge).cross(top - edge) * 0.5;
        let centroid = edge + ((wall - edge) + (top - edge)) * (1.0 / 3.0);
        let (f, g) = (wall - ball, top - ball);
        let half = 0.5 * fmath::acos(f.dot(g) / (r * r));
        let (sh, ch) = fmath::sin_cos(half);
        let segment = f.cross(g).normalized().unwrap().as_vec() * (r * r * (half - sh * ch));
        let out = 4.0 * r * sh * sh * sh / (3.0 * (2.0 * half - fmath::sin(2.0 * half)));
        let bow = ball + (f + g).normalized().unwrap().as_vec() * out;
        [(area, centroid), (segment, bow)]
    };
    let swept = |[m, a, b]: [[(Vec3, Point3); 2]; 3]| {
        let [whole, segment] = [0, 1].map(|k| m[k].0.dot(b[k].1 - a[k].1).abs());
        match section {
            Section::Circle => whole - segment,
            _ => whole,
        }
    };
    let arcs = arcs(jog);
    let round: f64 = arcs
        .iter()
        .flat_map(|a| cells(a.from, a.to, 20_000).map(move |c| (a, c)))
        .map(|(a, [t, h])| {
            swept([t, t - 0.5 * h, t + 0.5 * h].map(|t| {
                let [c, s] = unit(t);
                let from = |d: f64| [a.at[0] + d * c, a.at[1] + d * s];
                at(from(a.radius), from(a.ball))
            }))
        })
        .sum();
    let line =
        |x: f64, a: f64, b: f64| swept([0.5 * (a + b), a, b].map(|y| at([x, y], [x - r, y])));
    let [first, last] = &arcs;
    round + line(W, -L, first.at[1]) + line(last.at[0] - Q, last.at[1], L)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Built twice: a solid that passes the contract, the same record bytes both times.
fn built(body: &Brep, edges: &[EdgeId], r: f64, section: Section) -> Brep {
    let asks = [BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section,
    }];
    let run = || {
        let doc = Document::default();
        blend(body, &asks, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .done
            .body
    };
    let (a, b) = (run(), run());
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

fn traced(body: &Brep, edges: &[EdgeId], r: f64) -> Result<Trace, TraceError> {
    trace(
        body,
        &Chain::new(body, edges)?,
        &Size::Radius(mm(r)),
        Section::Chord,
        mm(1e-4),
        &mut Budget::new(10_000_000),
        &Stop::new(),
    )
}

/// Whether each run of an elliptic edge lies on that edge's own curve.
fn on_their_edges(body: &Brep, trace: &Trace) -> Vec<bool> {
    let runs = trace.runs().iter().filter_map(|run| {
        let EdgeShape::Curve { curve, interval } = body.edge(run.lead()).unwrap().shape() else {
            return None;
        };
        let t = interval.mid();
        if !matches!(curve, Curve::Ellipse(_)) {
            return None;
        }
        Some((run.blend().spine().point(t) - curve.point(t)).length() < 1e-9)
    });
    runs.collect()
}

#[test]
fn a_chain_round_an_arc_as_tight_as_its_ball_is_the_balls() {
    let both = [Section::Chord, Section::Circle];
    for (jog, sections) in [(TIGHT, &both[..]), (SHORT, &both[1..])] {
        let body = slab(jog);
        let edges = jogged(&body);
        assert_eq!(edges.len(), 4);
        for &section in sections {
            let want = slab_volume(jog) - lost(jog, section);
            let got = vol(&built(&body, &edges, jog.ball, section));
            assert!(
                (got - want).abs() < 1e-6 * want,
                "{jog:?} {section:?}: {got} {want}"
            );
        }
    }
}

#[test]
fn the_same_blend_turned_and_mirrored_is_the_same_body() {
    let body = slab(TIGHT);
    // the same edges, asked for the other way round
    let edges: Vec<EdgeId> = jogged(&body).into_iter().rev().collect();
    let want = slab_volume(TIGHT) - lost(TIGHT, Section::Chord);
    let turn = Affine::rotation(
        Point3::new(3.0, -2.0, 1.5),
        Vec3::new(1.0, 2.0, -0.7),
        0.937,
    );
    let mirror = Affine::reflection(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.3, 1.0, 0.2));
    for map in [turn.unwrap(), mirror.unwrap()] {
        let doc = Document::default();
        let mut d = body.edit();
        d.transform(&map, &doc).unwrap();
        let moved = d.finish(&doc).unwrap().0;
        let b = built(&moved, &edges, TIGHT.ball, Section::Chord);
        let got = vol(&b);
        assert!((got - want).abs() < 1e-6 * want, "{got} {want}");
        // At relative accuracy 1e-12 the volume answers too (PF931: it was `StepControl`),
        // within its stated error of the 1e-9 value's.
        let fine = volume(
            &b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            (fine.value - got).abs() <= fine.error + 1e-9 * got,
            "{fine:?} {got}"
        );
    }
}

#[test]
fn only_a_chain_whose_planes_miss_the_centre_leaves_its_edges() {
    for jog in [TIGHT, SHORT] {
        let body = slab(jog);
        let edges = jogged(&body);
        let tight = on_their_edges(&body, &traced(&body, &edges, jog.ball).unwrap());
        assert_eq!(tight, [false; 2], "{jog:?}");
        let loose = on_their_edges(&body, &traced(&body, &edges, 0.2).unwrap());
        assert_eq!(loose, [true; 2], "{jog:?}");
    }
}
