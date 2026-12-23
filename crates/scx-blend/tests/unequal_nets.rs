// Written for solidcorex. Apache-2.0.
//! Rows `PF7566` and `PF7351`: three rounds of one convexity at a corner, one of another size,
//! between nets (every face its exact NURBS image). The corner is the one stored planes give:
//! where the odd round is the larger, the torus the pair's ball sweeps round it, against Pappus;
//! where it is the smaller, refused by name, not filled with another solid.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, InsertError, RollRefusedWhy, SetbackWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Prove and Sample, each with geometry promotion on and off.
fn settings() -> Vec<(String, Settings)> {
    [Proofs::Prove, Proofs::Sample]
        .into_iter()
        .flat_map(|p| [false, true].map(|off| (p, off)))
        .map(|(p, off)| {
            let s = Settings::new()
                .with_proofs(p)
                .with_geometry_promotion_disabled(off);
            (format!("{p:?} promotion off {off}"), s)
        })
        .collect()
}

fn with_cx<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

fn prism(pts: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn square(lo: f64, hi: f64) -> [[f64; 2]; 4] {
    [[lo, lo], [hi, lo], [hi, hi], [lo, hi]]
}

/// `body` with every face its NURBS image.
fn twin(body: &Brep) -> Brep {
    let t = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    assert!(t.faces().all(|f| matches!(f.surface(), Surface::Nurbs(_))));
    t
}

/// The edge whose middle is nearest `q`.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let far = |e: &scx_brep::Edge| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (curve.point(interval.mid()) - q).length()
    };
    body.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
        .id()
}

/// One corner: a body, its pair's two edges and its odd edge by their middles, the pair's
/// length, the odd edge's, and the half angle between the pair.
struct Corner {
    name: String,
    body: Brep,
    at: [[f64; 3]; 3],
    pair: f64,
    odd: f64,
    half: f64,
    concave: bool,
}

/// A kite prism's sharp corner of angle `deg`, 20 high.
fn kite(deg: f64) -> Corner {
    let (l, h) = (40.0, 20.0);
    let t = (0.5 * deg).to_radians();
    let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
    let pts = [
        [0.0, 0.0],
        [l * ct, -l * st],
        [l / ct, 0.0],
        [l * ct, l * st],
    ];
    Corner {
        name: format!("kite {deg}"),
        body: prism(&pts, 0.0, h),
        at: [
            [0.5 * l * ct, -0.5 * l * st, h],
            [0.5 * l * ct, 0.5 * l * st, h],
            [0.0, 0.0, 0.5 * h],
        ],
        pair: l,
        odd: h,
        half: t,
        concave: false,
    }
}

/// A square pocket's corner, 30 x 30 x 12 in a block.
fn pocket() -> Corner {
    let (outer, cavity) = (
        prism(&square(0.0, 50.0), 0.0, 20.0),
        prism(&square(10.0, 40.0), 8.0, 20.0),
    );
    let body = with_cx(&Settings::new(), |cx| {
        boolean(&outer, &cavity, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    Corner {
        name: "pocket".into(),
        body,
        at: [[25.0, 10.0, 8.0], [10.0, 25.0, 8.0], [10.0, 10.0, 14.0]],
        pair: 30.0,
        odd: 12.0,
        half: 0.25 * PI,
        concave: true,
    }
}

impl Corner {
    /// What rounding the pair `r` and the odd edge `big` takes (or fills, concave): each
    /// round's section times its length, the pair's round the odd one's arc by Pappus.
    fn moved(&self, r: f64, big: f64) -> f64 {
        let (cot, turn) = (
            scx_num::fmath::cos(self.half) / scx_num::fmath::sin(self.half),
            PI - 2.0 * self.half,
        );
        let section = r * r * (1.0 - 0.25 * PI);
        self.odd * big * big * (cot - 0.5 * turn)
            + 2.0 * (self.pair - big * cot) * section
            + turn * (big * section - r * r * r * (5.0 / 6.0 - 0.25 * PI))
    }

    fn rounded(
        &self,
        body: &Brep,
        [r, big]: [f64; 2],
        reversed: bool,
        settings: &Settings,
    ) -> Result<Blended, InsertError> {
        let mut asks: Vec<BlendAsk> = (self.at.iter().zip([r, r, big]))
            .map(|(&q, size)| BlendAsk {
                edges: vec![edge_at(body, q)],
                size: Size::Radius(mm(size)),
                section: Section::Circle,
            })
            .collect();
        if reversed {
            asks.reverse();
        }
        with_cx(settings, |cx| blend(body, &asks, cx))
    }
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    volume(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// `body` with the net at the middle `q` of a face bowed out by `bow` in its middle, its edges
/// where they were.
fn bowed(body: Brep, q: [f64; 3], out: [f64; 3], bow: f64) -> Brep {
    let q = Point3::new(q[0], q[1], q[2]);
    let mid = |f: &scx_brep::Face<'_>| f.surface().point(f.uv_box().unwrap().mid());
    let face = body
        .faces()
        .min_by(|a, b| (mid(a) - q).length().total_cmp(&(mid(b) - q).length()))
        .unwrap();
    let (id, s, over) = (face.id(), face.surface().clone(), face.uv_box().unwrap());
    let (i, j) = (over.x_interval(), over.y_interval());
    let knots = |e: Extent1d| {
        let (a, b) = (e.min(), e.max());
        KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap()
    };
    let mut points = Vec::new();
    for (a, u) in [0.0, 0.5, 1.0].into_iter().enumerate() {
        for (b, v) in [0.0, 0.5, 1.0].into_iter().enumerate() {
            let mut p = s
                .point(Point2::new(i.evaluate(u), j.evaluate(v)))
                .to_array();
            if (a, b) == (1, 1) {
                // the middle control point's share there is a quarter
                p = [0, 1, 2].map(|k| p[k] + 4.0 * bow * out[k]);
            }
            points.push(p);
        }
    }
    let net = NurbsSurface::new(knots(i), knots(j), Net::new(3, 3, points).unwrap(), None).unwrap();
    let mut d = body.into_draft();
    d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.finish(&Document::default()).unwrap().0
}

/// A block's corner at the origin, 20 by 20 by `h`.
fn plate(h: f64) -> Corner {
    Corner {
        name: format!("plate {h}"),
        body: prism(&square(0.0, 20.0), 0.0, h),
        at: [[10.0, 0.0, h], [0.0, 10.0, h], [0.0, 0.0, 0.5 * h]],
        pair: 20.0,
        odd: h,
        half: 0.25 * PI,
        concave: false,
    }
}

fn corners() -> Vec<Corner> {
    vec![kite(45.0), kite(90.0), kite(120.0), pocket()]
}

/// The odd round the larger: the ring torus's solid, as on stored planes, in both orders.
#[test]
fn a_larger_odd_round_between_nets_is_rolled_round() {
    for c in corners() {
        let net = twin(&c.body);
        // every setting and order at one corner, one of each at the others
        let whole = c.name == "kite 90";
        for big in [3.0, 4.0] {
            let r = 2.0;
            let moved = c.moved(r, big);
            let want = vol(&c.body) + if c.concave { moved } else { -moved };
            for (i, (mode, s)) in settings().into_iter().enumerate() {
                for reversed in [false, true] {
                    // Prove and Sample, promotion off, the orders turned about
                    if !(whole && big < 4.0 || i % 2 == 1 && reversed == (i == 1)) {
                        continue;
                    }
                    let name = format!("{} R {big} {mode} reversed {reversed}", c.name);
                    let out = c
                        .rounded(&net, [r, big], reversed, &s)
                        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    let body = &out.done.body;
                    assert!(out.fills.is_empty(), "{name}: filled");
                    assert_eq!(body.faces().count(), c.body.faces().count() + 4, "{name}");
                    let v = vol(body);
                    // each round's net lies within the approximation tolerance of the rolled
                    // ball: the volume within its area times that
                    let area = 0.5 * PI * (2.0 * c.pair * r + c.odd * big) + 4.0 * PI * r * big;
                    let tol = body.resolution().approx().mm();
                    assert!((v - want).abs() <= area * tol, "{name}: {v} for {want}");
                    let found = with_cx(&s, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
                    assert_eq!(found.class, Class::Solid, "{name}");
                    assert!(found.list.is_empty(), "{name}: {:?}", found.list);
                }
            }
        }
    }
}

/// The odd round the smaller: refused by name until the tight corner is built beside nets.
#[test]
fn a_smaller_odd_round_between_nets_is_refused_by_name() {
    for c in corners() {
        let net = twin(&c.body);
        for small in [0.5, 1.0] {
            assert!(
                (c.rounded(&c.body, [2.0, small], false, &Settings::new())).is_ok(),
                "{} on planes",
                c.name
            );
            for (mode, s) in settings() {
                for reversed in [false, true] {
                    let got = c.rounded(&net, [2.0, small], reversed, &s);
                    let why = match got {
                        Err(InsertError::ViaSetback { why, .. }) => why,
                        other => panic!("{} R {small} {mode}: {:?}", c.name, other.map(|_| ())),
                    };
                    assert_eq!(why, SetbackWhy::UnequalSizes, "{} R {small} {mode}", c.name);
                }
            }
        }
    }
}

/// A net near its plane, not on it: one wall of a cube's corner bowed out in its middle, its
/// edges where they were; the tolerance is 5e-6. Bowed 1e-6 its control points are held to the
/// corner's plane and the odd round goes first; bowed 4e-6 they are not, though no point of
/// the wall is 5e-6 off, and the corner is refused by name, never filled. Where a side is bowed
/// the arc the first pass leaves is asked for on its body: under `Sample` the side's fitted
/// round meets the pair's piece at an angle, which is refused at the corner.
#[test]
fn a_wall_near_its_plane_is_rolled_along_or_refused() {
    let c = plate(20.0);
    let (top, side) = (
        ([10.0, 10.0, 20.0], [0.0, 0.0, 1.0]),
        ([10.0, 0.0, 10.0], [0.0, -1.0, 0.0]),
    );
    let want = c.moved(2.0, 3.0);
    for ((q, out), is_side) in [(top, false), (side, true)] {
        for bow in [1e-6, 4e-6] {
            let net = bowed(twin(&c.body), q, out, bow);
            let v = net
                .vertices()
                .find(|v| (v.point() - Point3::new(0.0, 0.0, 20.0)).length() < 1e-9)
                .unwrap()
                .id();
            for (i, (mode, s)) in settings().into_iter().enumerate() {
                let name = format!("side {is_side} bow {bow:e} {mode}");
                let sampled = i >= 2;
                match c.rounded(&net, [2.0, 3.0], false, &s) {
                    Ok(o) if bow < 2e-6 && !(is_side && sampled) => {
                        assert!(o.fills.is_empty(), "{name}: filled");
                        let took = vol(&net) - vol(&o.done.body);
                        // the rounds' area by the tolerance, as above
                        let area = 0.5 * PI * (2.0 * 20.0 * 2.0 + 20.0 * 3.0) + 24.0 * PI;
                        let tol = net.resolution().approx().mm();
                        assert!(
                            (took - want).abs() <= area * tol,
                            "{name}: {took} for {want}"
                        );
                    }
                    Err(InsertError::RollRefused { vertex, why }) if bow < 2e-6 => {
                        assert!(is_side && sampled, "{name}");
                        assert_eq!((vertex, why), (v, RollRefusedWhy::NoArc), "{name}");
                    }
                    Err(InsertError::ViaSetback { vertex, why, .. }) if bow > 2e-6 => {
                        assert_eq!((vertex, why), (v, SetbackWhy::UnequalSizes), "{name}");
                    }
                    other => panic!("{name}: {:?}", other.map(|_| ())),
                }
            }
        }
    }
}
