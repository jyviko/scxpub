// Written for solidcorex. Apache-2.0.
//! Row `PF7072` (a case-lab report, `disc_rim_overflow`): a disc `r 50`, 20 high, with a bite
//! `r 10` cut through it about a point of its rim, its top rim blended. Where the bite leaves
//! the wall's own seam, the seam ends on the rim and the rim is two edges between the same top
//! and the same wall. Its blend is one band all the same: one face, running over the seam,
//! which ends on that face's rail. The seam stays where the body has it. A rim parted by a
//! split of the wall into two faces is another body: its blend keeps an edge there.
//!
//! The volumes are derived here, not read from scx: the part turned whole, `2 pi ∫ rho h(rho)`,
//! less the bite, `∫ 2 theta(rho) rho h(rho)` with `theta` the bite's half-angle at `rho`, both by
//! tanh-sinh quadrature over the smooth pieces of the height `h`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, Size, blend_with};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

/// The disc's radius and height, and the bite's radius.
const R: f64 = 50.0;
const H: f64 = 20.0;
const B: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A disc about `(x, 0)` whose wall's seam stands at `seam` degrees, less a bite about each of
/// the rim's points at `bites` degrees.
fn disc(x: f64, seam: f64, bites: &[f64]) -> Brep {
    with_cx(Proofs::Sample, |cx| {
        let at = |x: f64, y: f64, z: f64, turn: f64| {
            let (s, c) = fmath::sin_cos(turn.to_radians());
            Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap()
        };
        let mut body = scx_make::cylinder(&at(x, 0.0, 0.0, seam), mm(R), mm(H), cx)
            .unwrap()
            .body;
        for a in bites {
            let (s, c) = fmath::sin_cos(a.to_radians());
            let hole = at(x + R * c, R * s, -1.0, 0.0);
            let bite = scx_make::cylinder(&hole, mm(B), mm(H + 2.0), cx)
                .unwrap()
                .body;
            body = boolean(&body, &bite, BooleanOp::Subtract, cx).unwrap().body;
        }
        body
    })
}

/// The top rim's edges: the arcs of the disc's radius at its height.
fn rim(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => (c.radius().mm() - R).abs() < 1e-9 && (c.frame().origin().z - H).abs() < 1e-9,
            _ => false,
        })
        .map(|e| e.id())
        .collect()
}

/// What is asked of the rim.
#[derive(Debug, Clone, Copy)]
enum Ask {
    Round(f64, EdgeOverflow),
    Bevel(f64),
}

fn blended(body: &Brep, edges: Vec<EdgeId>, ask: Ask, proofs: Proofs) -> Result<Brep, String> {
    let (size, section, law) = match ask {
        Ask::Round(r, law) => (Size::Radius(mm(r)), Section::Circle, law),
        Ask::Bevel(d) => (
            Size::Chamfer(Chamfer::Equal(mm(d))),
            Section::Chord,
            EdgeOverflow::default(),
        ),
    };
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    let opts = BlendOptions {
        edge_overflow: law,
        ..BlendOptions::default()
    };
    with_cx(proofs, |cx| blend_with(body, &asks, &opts, cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `∫ g` over `[a, b]` by tanh-sinh quadrature, halving the step until two agree to 1e-14.
fn tanh_sinh(g: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let (c, m) = (f64::midpoint(a, b), (b - a) / 2.0);
    let sum = |h: f64| {
        let mut s = 0.0;
        for k in 0..100_000 {
            let t = f64::from(k) * h;
            let u = PI / 2.0 * fmath::sinh(t);
            let w = PI / 2.0 * fmath::cosh(t) / (fmath::cosh(u) * fmath::cosh(u));
            let x = fmath::tanh(u);
            if w < 1e-300 || 1.0 - x.abs() < 1e-17 {
                break;
            }
            s += w * g(c + m * x);
            if k > 0 {
                s += w * g(c - m * x);
            }
        }
        s * h * m
    };
    let (mut h, mut last) = (1.0, f64::NAN);
    for _ in 0..12 {
        let v = sum(h);
        if (v - last).abs() <= 1e-14 * v.abs() {
            return v;
        }
        last = v;
        h /= 2.0;
    }
    last
}

/// The blended disc's volume less `bites` bites that do not meet (module docs).
fn truth(ask: Ask, bites: f64) -> f64 {
    // where the blend leaves the top, where it leaves the part, and the height between
    let (from, to, h): (f64, f64, Box<dyn Fn(f64) -> f64>) = match ask {
        Ask::Round(r, law) => {
            let z = H - r;
            // past the wall the ball keeps the bottom rim, or rolls on to the bottom
            let run = if r > H { (r * r - z * z).sqrt() } else { r };
            let c = match law {
                EdgeOverflow::RollPast => R - r,
                _ => R - run,
            };
            let arc = move |x: f64| z + (r * r - (x - c) * (x - c)).max(0.0).sqrt();
            (c, c + run, Box::new(arc))
        }
        Ask::Bevel(d) => (R - d, R, Box::new(move |x: f64| H - (x - (R - d)))),
    };
    let theta = |x: f64| fmath::acos(((x * x + R * R - B * B) / (2.0 * R * x)).clamp(-1.0, 1.0));
    let ring = |x: f64| 2.0 * PI * x;
    let lost = |x: f64| bites * 2.0 * theta(x) * x;
    let reach = R - B;
    let mut v = PI * from * from * H;
    v += tanh_sinh(|x| ring(x) * h(x), from, to);
    if from > reach {
        v -= tanh_sinh(|x| lost(x) * H, reach, from);
    }
    v - tanh_sinh(|x| lost(x) * h(x), from.max(reach), to)
}

/// The blend's own faces: on neither a plane nor the disc's or a bite's upright cylinder.
fn bands(b: &Brep) -> usize {
    b.faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
        .count()
}

const KEEP: EdgeOverflow = EdgeOverflow::KeepEdges;

#[test]
fn look() {
    let asks = [
        Ask::Round(12.0, KEEP),
        Ask::Round(5.0, KEEP),
        Ask::Round(19.0, KEEP),
        Ask::Round(22.0, KEEP),
        Ask::Round(22.0, EdgeOverflow::RollPast),
        Ask::Bevel(12.0),
    ];
    let line = |name: String, body: &Brep, edges: Vec<EdgeId>, ask: Ask, bites: f64, p: Proofs| {
        let n = edges.len();
        match blended(body, edges, ask, p) {
            Err(e) => println!(
                "LOOK {name} {ask:?} {p:?} rim {n}: refused {}",
                e.chars().take(160).collect::<String>()
            ),
            Ok(b) => {
                let r = with_cx(p, |cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
                let c = |k: usize| k;
                println!(
                    "LOOK {name} {ask:?} {p:?} rim {n}: f{} e{} v{} bands {} {:?} findings {} undecided {} dv {:e}",
                    c(b.faces().count()),
                    c(b.edges().count()),
                    c(b.vertices().count()),
                    bands(&b),
                    r.class,
                    r.list.len(),
                    r.undecided.len(),
                    vol(&b) - truth(ask, bites)
                );
            }
        }
    };
    for ask in asks {
        for (seam, at) in [
            (0.0, -30.0),
            (0.0, 30.0),
            (0.0, 90.0),
            (0.0, 180.0),
            (0.0, -8.34),
            (70.0, -30.0),
            (-30.0, -30.0),
        ] {
            let b = disc(0.0, seam, &[at]);
            line(
                format!("seam {seam} at {at}"),
                &b,
                rim(&b),
                ask,
                1.0,
                Proofs::Sample,
            );
        }
        let b = disc(2000.0, 0.0, &[-30.0]);
        line("x2000".into(), &b, rim(&b), ask, 1.0, Proofs::Sample);
        let b = disc(0.0, 0.0, &[-30.0]);
        line("prove".into(), &b, rim(&b), ask, 1.0, Proofs::Prove);
        let one = rim(&b).into_iter().take(1).collect();
        line("one edge".into(), &b, one, ask, 1.0, Proofs::Sample);
        let b = disc(0.0, 0.0, &[-30.0, 150.0]);
        line("two bites".into(), &b, rim(&b), ask, 2.0, Proofs::Sample);
        let b = disc(0.0, 0.0, &[]);
        line("no bite".into(), &b, rim(&b), ask, 0.0, Proofs::Sample);
        for at in [-30.0, -8.34] {
            let b = disc(0.0, 0.0, &[at]);
            let e = rim(&b);
            let t = scx_bodyq::nurbs_twin(&b, &[]).unwrap();
            line(
                format!("twin at {at}"),
                &t.body,
                e,
                ask,
                1.0,
                Proofs::Sample,
            );
        }
    }
    let b = split_wall();
    line(
        "split wall".into(),
        &b,
        rim(&b),
        asks[0],
        1.0,
        Proofs::Sample,
    );
    for ask in [asks[0], asks[5]] {
        let b = disc(0.0, 0.0, &[-30.0]);
        let out = blended(&b, rim(&b), ask, Proofs::Sample).unwrap();
        for f in out.faces() {
            println!("LOOK face {:?} {:?}", f.id(), f.surface());
        }
        for e in out.edges() {
            if let EdgeShape::Curve { curve, interval } = e.shape() {
                let pts: Vec<String> = (0..=32)
                    .map(|k| {
                        let q =
                            curve.point(interval.min() + interval.length() * f64::from(k) / 32.0);
                        format!("{:.3},{:.3},{:.3}", q.x, q.y, q.z)
                    })
                    .collect();
                let fs: Vec<_> = e.fins().map(|f| f.face).collect();
                println!("LOOK edge {:?} {fs:?} {}", e.id(), pts.join(" "));
            }
        }
    }
}

/// The disc bitten at -30 degrees, its wall cut into two faces by the plane `y = 0`: at the
/// seam's place and across from it.
fn split_wall() -> Brep {
    let body = disc(0.0, 0.0, &[-30.0]);
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - R).abs() < 1e-9))
        .unwrap()
        .id();
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cut = Surface::Plane(Plane::new(f));
    with_cx(Proofs::Sample, |cx| {
        split_faces(&body, &[wall], &[Tool::Surface(&cut)], cx)
            .unwrap()
            .body
    })
}
