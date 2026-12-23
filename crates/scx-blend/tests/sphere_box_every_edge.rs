// Written for solidcorex. Apache-2.0.
//! Rows `PF6218` (Brett's case-lab report 59771d78, `sphere_box` point
//! `edges_all_seam_corner`) and `PF5932` (points `edges_both`, `edges_all`): a square box
//! standing out of the top of a sphere, united with it, and every edge rounded in one blend:
//! the junction loop (concave), the box's four upright edges and its four top edges (convex).
//!
//! Where an upright edge meets the sphere, one convex round meets two concave ones (a Mixed
//! corner). Every edge rounded at the asked radius is the box's edges rounded first and the
//! junction then rounded along the loop they leave on the sphere: the ball rolls on the
//! sphere and on the box's flat sides (tori) and round the upright rounds' cylinders (canal
//! surfaces, the ball's centre on the cylinder of radius 2r about the upright's axis and on
//! the sphere of radius R + r). It is the closing of the sphere united with the opened box.
//!
//! Truth (docs/12 `pin-sphere-box-mixed-corner-not-rolled`): the volume as the sphere, the
//! opened box over the sphere's top and the junction round's band integrated over its
//! parametric surface (`z dx^dy`, the band's arcs between the ball's two contacts, Gauss-
//! Legendre in both directions, 24 to 64 points agreeing to 1e-12), less the sphere's top
//! under the band. The pin builds the same body in two steps (round the box's convex edges,
//! unite, round the junction) to 1e-11 of it, at every turn. The solid does not depend on the
//! box's turn about z (the sphere's seam through a face's middle at turn 0, through the
//! upright edge at the corner's turn): one truth for both.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeMap;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const R: f64 = 10.0;

/// Brett's point's truth (the 6 mm box, every edge rounded 1).
const TRUTH_6: f64 = 4_302.054_064_896_564;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_cx_on(proofs, true, f)
}

/// [`with_cx`] with geometry promotion on (the default) or, `promotes` false, disabled (row
/// `PF6194`).
fn with_cx_on<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(!promotes),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The case lab's box: `w` along its own x and `d` along its own y, its bottom `sink` below
/// the junction's lowest point, its top `rise` above the sphere's, turned by `turn` radians
/// about z.
struct Placed {
    w: f64,
    d: f64,
    rise: f64,
    sink: f64,
    turn: f64,
}

/// The sphere united with the box.
fn joined(b: &Placed, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        let hd = fmath::hypot(b.w, b.d) / 2.0;
        let bottom = (R * R - hd * hd).sqrt() - b.sink;
        let top = R + b.rise;
        let (s, c) = fmath::sin_cos(b.turn);
        // the box's own corner (-w/2, -d/2), turned
        let at = Point3::new(
            -0.5 * b.w * c + 0.5 * b.d * s,
            -0.5 * b.w * s - 0.5 * b.d * c,
            bottom,
        );
        let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let block = block(&f, [mm(b.w), mm(b.d), mm(top - bottom)], cx)
            .unwrap()
            .body;
        boolean(&ball, &block, BooleanOp::Union, cx).unwrap().body
    })
}

/// Every edge between two faces (all but the sphere's seam): the junction loop, the box's
/// upright edges and, with `top`, its top edges (the edges whose ends are both on the top).
fn edges(body: &Brep, b: &Placed, top: bool) -> Vec<EdgeId> {
    let z_top = R + b.rise;
    body.edges()
        .filter(|e| {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            let on_top = e
                .ends()
                .iter()
                .all(|&v| (body.vertex(v).unwrap().point().z - z_top).abs() < 1e-9);
            faces.len() == 2 && faces[0] != faces[1] && (top || !on_top)
        })
        .map(scx_brep::Edge::id)
        .collect()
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

/// `asks` on `body` in one blend under `proofs`: built and Full-clean; `what` names it.
fn blended(body: &Brep, asks: &[BlendAsk], proofs: Proofs, what: &str) -> Brep {
    let out = with_cx(proofs, |cx| {
        blend_with(body, asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e}"))
            .done
            .body
    });
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}, {proofs:?}: {found:?}"
    );
    out
}

/// The edges rounded `fillet` in one blend under `proofs`, on the joined body or, with
/// `net`, on its NURBS twin (every face its exact NURBS image): built and Full-clean.
fn rounded_on(b: &Placed, fillet: f64, top: bool, proofs: Proofs, net: bool) -> Brep {
    let mut body = joined(b, proofs);
    if net {
        body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    }
    let asks = [BlendAsk {
        edges: edges(&body, b, top),
        size: Size::Radius(mm(fillet)),
        section: Section::Circle,
    }];
    let what = format!("w {} d {} turned {} net {net}", b.w, b.d, b.turn);
    blended(&body, &asks, proofs, &what)
}

fn rounded(b: &Placed, fillet: f64, top: bool, proofs: Proofs) -> Brep {
    rounded_on(b, fillet, top, proofs, false)
}

/// A build and the truth agree within the resolution (1e-5) over the rounds' faces, twice
/// (the build's faces and the truth's may each lie it off): `area` bounds the rounds' area.
/// The physical ceiling; [`near`] is the tighter check each form meets.
fn same_solid(v: f64, truth: f64, area: f64) {
    let within = 2.0 * 1e-5 * area;
    assert!(
        (v - truth).abs() <= within,
        "{v} vs {truth} (within {within})"
    );
}

/// The analytic build's error: its faces are the closed forms, so only the volume
/// integral's and the canal faces' traced spines are off (2.1e-7 at the 6 mm box, 1.5e-6 at
/// the 10 mm one): within 1e-9 of the volume.
const ANALYTIC: f64 = 1e-9;

/// The NURBS twin's error: the rounds are traced on the sphere's rational image (1.2e-5 at
/// the 6 mm box): within 1e-8 of the volume.
const NET: f64 = 1e-8;

fn near(v: f64, truth: f64, share: f64, what: &str) {
    let within = share * truth;
    assert!(
        (v - truth).abs() <= within,
        "{what}: {v} vs {truth} (within {within})"
    );
}

/// Brett's point: the 6 mm box, rise 3, sink 1, every edge rounded 1. At turn 0 the seam
/// crosses a face's middle; at 45 degrees it runs through an upright edge, where the pin
/// leaves the corner a sharp notch (4302.304999884272) and scx refused (`blend_end_faces`).
/// The rounds' area: the junction's 28.0, the uprights' 12.9, the top's 25.1 and 6.3, under 80.
#[test]
fn every_edge_of_a_box_on_a_sphere_rounds_to_the_rolling_ball() {
    for turn in [0.0, std::f64::consts::FRAC_PI_4] {
        let b = Placed {
            w: 6.0,
            d: 6.0,
            rise: 3.0,
            sink: 1.0,
            turn,
        };
        for (net, share, proofs) in [
            (false, ANALYTIC, Proofs::Prove),
            (false, ANALYTIC, Proofs::Sample),
            (true, NET, Proofs::Sample),
            (true, NET, Proofs::Prove),
        ] {
            // the Prove twin at 45 degrees builds, but the check leaves the balls about the
            // junction round's corners open there and its pairs undecided: row PF6275's rest
            if !(net && matches!(proofs, Proofs::Prove) && turn != 0.0) {
                let out = rounded_on(&b, 1.0, true, proofs, net);
                let v = vol(&out);
                same_solid(v, TRUTH_6, 80.0);
                near(
                    v,
                    TRUTH_6,
                    share,
                    &format!("turned {turn} net {net} {proofs:?}"),
                );
            }
        }
    }
}

/// The 10 mm box, rise 5, sink 2, its junction and upright edges rounded 3 (point
/// `edges_both`; the pin 4742.171148, its corner patches too full), and with its top edges
/// too (`edges_all`; the pin 4682.994150). The rounds' area is under 300 (each three times
/// the 6 mm box's scaled by 3 squared, at most).
#[test]
fn a_box_on_a_sphere_with_its_junction_and_upright_edges_rounded_3() {
    let b = Placed {
        w: 10.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: 0.0,
    };
    for (top, truth) in [(false, 4_734.264_041_870_8), (true, 4_675.087_043_517_72)] {
        let v = vol(&rounded(&b, 3.0, top, Proofs::Sample));
        same_solid(v, truth, 300.0);
        near(v, truth, ANALYTIC, &format!("top {top}"));
    }
}

/// Every point of the rounds about the box's corners (the 6 mm box turned 45 degrees, the
/// sphere's seam through one upright edge, where the pin leaves a notch) has
/// its ball: `p + n` (the radius 1 along the face's normal, out of the material) lies at
/// `R + 1` from the sphere's centre and either at 2 from the upright round's axis (the ball
/// rolling round the upright round) or at 1 off a side's plane (rolling on the side). Read
/// at the faces' edges and between them, in each face's own parameters; both forms.
#[test]
fn the_seam_corner_s_junction_rolls_at_its_radius() {
    use scx_brep::EdgeShape;
    use scx_nurbs::Approach;
    use scx_surface::Surface;
    let b = Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: std::f64::consts::FRAC_PI_4,
    };
    let hd = fmath::hypot(b.w, b.w) / 2.0;
    // the four corners, each along (cos a, sin a), its sides' normals 45 degrees either way
    let corners: Vec<(f64, f64)> = (0..4)
        .map(|k| fmath::sin_cos(f64::from(k) * std::f64::consts::FRAC_PI_2))
        .map(|(sn, cs)| (cs, sn))
        .collect();
    let k = std::f64::consts::FRAC_1_SQRT_2;
    let side = |c: Point3, (ux, uy): (f64, f64)| -> f64 {
        [
            (ux * k - uy * k, ux * k + uy * k),
            (ux * k + uy * k, uy * k - ux * k),
        ]
        .iter()
        .map(|&(nx, ny)| ((nx * c.x + ny * c.y - b.w / 2.0) - 1.0).abs())
        .fold(f64::INFINITY, f64::min)
    };
    for net in [false, true] {
        let out = rounded_on(&b, 1.0, true, Proofs::Sample, net);
        let mut read = 0;
        for f in out.faces() {
            let s = f.surface();
            if matches!(
                s,
                Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
            ) {
                continue;
            }
            let pts: Vec<Point3> = f
                .uses()
                .flat_map(|u| match u.edge().shape() {
                    EdgeShape::Curve { curve, interval } => (0..=6)
                        .map(|i| curve.point(interval.evaluate(f64::from(i) / 6.0)))
                        .collect::<Vec<_>>(),
                    EdgeShape::Collapsed => Vec::new(),
                })
                .collect();
            // the junction's rounds within reach of the corner, below the top's rounds
            let Some(&u) = corners.iter().find(|&&(ux, uy)| {
                pts.iter()
                    .all(|p| fmath::hypot(p.x - hd * ux, p.y - hd * uy) < 3.0 && p.z < R + 1.0)
            }) else {
                continue;
            };
            let axis = (
                (hd - std::f64::consts::SQRT_2) * u.0,
                (hd - std::f64::consts::SQRT_2) * u.1,
            );
            let foot = |p: Point3| {
                s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .into_foot()
                    .at
            };
            let uvs: Vec<_> = pts.iter().map(|&p| foot(p)).collect();
            let n = uvs.len();
            let inner = (0..n).map(|i| {
                let (a, c) = (uvs[i], uvs[(i + n / 2) % n]);
                scx_num::vector2d::Point2::new((a.x + c.x) / 2.0, (a.y + c.y) / 2.0)
            });
            for uv in uvs.clone().into_iter().chain(inner) {
                let p = s.point(uv);
                let nv = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
                let c = [p + nv, p - nv]
                    .into_iter()
                    .min_by(|x, y| {
                        let d = |q: &Point3| (q.to_vec().length() - (R + 1.0)).abs();
                        d(x).total_cmp(&d(y))
                    })
                    .unwrap();
                let on_sphere = (c.to_vec().length() - (R + 1.0)).abs();
                let round = (fmath::hypot(c.x - axis.0, c.y - axis.1) - 2.0).abs();
                assert!(
                    on_sphere < 1e-7 && round.min(side(c, u)) < 1e-7,
                    "net {net}: the ball at {p:?} off by {on_sphere:e} (sphere), \
                     {round:e} (upright round), {:e} (side)",
                    side(c, u)
                );
                read += 1;
            }
        }
        assert!(read > 40, "net {net}: {read} points read");
    }
}

/// The junction asked in two radii (1 on the sides facing +x, 0.8 on the others) with the
/// upright edges 1: the corners between the two radii have no one ball to roll, so the rolled
/// passes are not taken there; the blend answers the same whichever ask comes first.
#[test]
fn a_junction_of_two_radii_answers_alike_in_either_order() {
    let b = Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: 0.0,
    };
    let body = joined(&b, Proofs::Sample);
    let all = edges(&body, &b, false);
    let junction = |e: EdgeId| {
        let edge = body.edge(e).unwrap();
        edge.ends()
            .iter()
            .any(|&v| body.vertex(v).unwrap().point().z < R)
            && edge
                .ends()
                .iter()
                .all(|&v| body.vertex(v).unwrap().point().z < R)
    };
    let (low, upright): (Vec<EdgeId>, Vec<EdgeId>) = all.into_iter().partition(|&e| junction(e));
    let mid_x = |e: EdgeId| {
        let edge = body.edge(e).unwrap();
        edge.ends()
            .iter()
            .map(|&v| body.vertex(v).unwrap().point().x)
            .sum::<f64>()
    };
    let (one, other): (Vec<EdgeId>, Vec<EdgeId>) = low.into_iter().partition(|&e| mid_x(e) > 0.0);
    let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let answer = |asks: &[BlendAsk]| {
        with_cx(Proofs::Sample, |cx| {
            blend_with(&body, asks, &BlendOptions::default(), cx)
                .map(|o| vol(&o.done.body))
                .map_err(|e| e.to_string())
        })
    };
    let a = answer(&[
        ask(one.clone(), 1.0),
        ask(other.clone(), 0.8),
        ask(upright.clone(), 1.0),
    ]);
    let z = answer(&[ask(upright, 1.0), ask(other, 0.8), ask(one, 1.0)]);
    match (&a, &z) {
        (Ok(x), Ok(y)) => assert!((x - y).abs() < 1e-9 * x, "{x} vs {y}"),
        (Err(x), Err(y)) => assert_eq!(x, y),
        _ => panic!("{a:?} vs {z:?}"),
    }
}

/// A hair off the seam corner's turn (row `PF6274`, Brett's design a hair off 45 degrees) the
/// seam crosses a side's junction edge inside the upright round's setback, leaving a short
/// link there (6e-3 mm) that the round swallows whole. The seam's vertex is no feature of the
/// solid: the pair edge is read on through it to the next corner, so the rolled passes are
/// taken and the solid is the seam corner's own (the truth does not depend on the turn),
/// either side of the turn, under both proofs: the same faces as at the turn (27), and one edge
/// and one vertex more (58, 32 against 57, 31: at the turn the seam's foot is a vertex the
/// rounds have anyway; off it, a vertex of its own parting one rail). The pin refuses it
/// (`TooLarge`, bug:pin-sphere-box-mixed-corner-not-rolled). The NURBS twin is not yet built
/// there (the second pass's rib on the rational sphere, `RibNeedsGeneral`, with promotion or
/// without, row `PF6099`).
#[test]
fn a_short_seam_link_inside_the_setback_rolls_as_at_the_turn() {
    let placed = |turn: f64| Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn,
    };
    let at_turn = rounded(
        &placed(std::f64::consts::FRAC_PI_4),
        1.0,
        true,
        Proofs::Sample,
    );
    let count = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
    assert_eq!(count(&at_turn), (27, 57, 31));
    for off in [-1e-3, 1e-3] {
        let b = placed(std::f64::consts::FRAC_PI_4 + off);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let out = rounded(&b, 1.0, true, proofs);
            let v = vol(&out);
            let what = format!("off {off} {proofs:?}");
            same_solid(v, TRUTH_6, 80.0);
            near(v, TRUTH_6, ANALYTIC, &what);
            // the turn's faces, and one edge and one vertex more: the seam's foot parts a rail
            assert_eq!(count(&out), (27, 58, 32), "{what}");
        }
    }
}

/// [`a_short_seam_link_inside_the_setback_rolls_as_at_the_turn`] with each edge its own ask
/// (row `PF6274`, t2 1221zzRX), picked in the body's order and reversed, a hair either side of
/// the turn, under both proofs. Where the run's surviving piece is another edge's ask than the
/// pair edge the bridge arc is named by, each made face still names an edge of its own ask and
/// a plan chain holding that edge (the first pass's swallowed short link once named the arc's
/// faces by the piece's ask). The faces, edges and vertices are the turn's own (27, 57, 31)
/// with one edge and one vertex more, the seam's foot parting a rail (27, 58, 32); the volume
/// the truth's; the swallowed link is rounded with its run, so no pick is said not honoured.
/// The same for `PF6331`'s oblong box at 45 degrees, rounded 3 (its seam inside the setback;
/// [`an_oblong_box_s_seam_inside_the_setback_rolls_to_the_truth`], 27, 58, 32).
#[test]
fn per_edge_asks_with_a_seam_link_in_the_setback_name_their_own_edges() {
    use scx_brep::op::WarningKind;
    let quarter = std::f64::consts::FRAC_PI_4;
    let square = |off: f64| Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: quarter + off,
    };
    let oblong = Placed {
        w: 13.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: quarter,
    };
    let cases = [
        (square(-1e-3), 1.0, TRUTH_6),
        (square(1e-3), 1.0, TRUTH_6),
        (oblong, 3.0, 4_875.831_431_947_879),
    ];
    for (b, radius, truth) in &cases {
        let off = format!("w {} d {} turn {}", b.w, b.d, b.turn);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = joined(b, proofs);
            let picked = edges(&body, b, true);
            for reversed in [false, true] {
                let mut picked = picked.clone();
                if reversed {
                    picked.reverse();
                }
                let asks: Vec<BlendAsk> = picked
                    .iter()
                    .map(|&e| BlendAsk {
                        edges: vec![e],
                        size: Size::Radius(mm(*radius)),
                        section: Section::Circle,
                    })
                    .collect();
                let what = format!("{off} {proofs:?} reversed {reversed}");
                let got = with_cx(proofs, |cx| {
                    blend_with(&body, &asks, &BlendOptions::default(), cx)
                        .unwrap_or_else(|e| panic!("{what}: {e}"))
                });
                let out = &got.done.body;
                let found = with_cx(proofs, |cx| scx_check::check(out, cx, Scope::Full).unwrap());
                assert!(
                    found.list.is_empty() && found.undecided.is_empty(),
                    "{what}: {found:?}"
                );
                near(vol(out), *truth, ANALYTIC, &what);
                assert_eq!(
                    (
                        out.faces().count(),
                        out.edges().count(),
                        out.vertices().count()
                    ),
                    (27, 58, 32),
                    "{what}"
                );
                let plan = scx_blend::plan(
                    &body,
                    &asks,
                    body.resolution().approx(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert!(!got.made.is_empty(), "{what}");
                for m in &got.made {
                    assert_eq!(
                        asks[m.ask()].edges,
                        vec![m.edge()],
                        "{what}: face {:?} names edge {:?} under ask {}",
                        m.face(),
                        m.edge(),
                        m.ask()
                    );
                    let chain = plan
                        .chains()
                        .get(m.chain())
                        .unwrap_or_else(|| panic!("{what}: face {:?} no chain", m.face()));
                    assert!(
                        chain.chain().links().iter().any(|l| l.edge() == m.edge()),
                        "{what}: face {:?} chain {} lacks edge {:?}",
                        m.face(),
                        m.chain(),
                        m.edge()
                    );
                }
                let unhonoured: Vec<_> = got
                    .done
                    .report
                    .warnings
                    .iter()
                    .filter(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. }))
                    .collect();
                assert!(unhonoured.is_empty(), "{what}: {unhonoured:?}");
            }
        }
    }
}

/// Row `PF6331` (Brett's case-lab report a5f7a74a, `sphere_box` point
/// `edges_all_seam_in_setback_wd`): a 13 x 10 box, rise 5, sink 2, turned 45 degrees, every
/// edge rounded 3. The box is not square, so at 45 degrees the seam misses the corner: it
/// crosses the -d side's junction edge 1.5 from the corner, inside the upright round's setback
/// (3), leaving a short link there. The corner rolls as `PF6274`'s does a hair off the turn.
/// Truth 4875.831431947879: the closing of the sphere and the opened box (the 10 mm box's
/// derivation with the sides' half-widths 6.5 and 5, Gauss-Legendre 24, 48 and 64 points
/// agreeing to 1e-12). Before `PF6274` scx refused (`blend_corner_solve`); the pin refuses
/// (`BlendFailed`, bug:pin-sphere-box-mixed-corner-not-rolled). 27 faces, 58 edges and 32
/// vertices: the 26 smooth faces with the sphere's face parted by the seam's own vertex on the
/// rail, as off the turn at the 6 mm box.
#[test]
fn an_oblong_box_s_seam_inside_the_setback_rolls_to_the_truth() {
    const TRUTH: f64 = 4_875.831_431_947_879;
    let b = Placed {
        w: 13.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: std::f64::consts::FRAC_PI_4,
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let out = rounded(&b, 3.0, true, proofs);
        let v = vol(&out);
        let what = format!("{proofs:?}");
        same_solid(v, TRUTH, 300.0);
        near(v, TRUTH, ANALYTIC, &what);
        assert_eq!(
            (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count()
            ),
            (27, 58, 32),
            "{what}"
        );
    }
}

/// What the check left undecided on a box of `b` rounded `r`, counted by kind and by which
/// faces: the floor (the sphere), a side, an upright's round, the junction's round along a side
/// or about a corner, the top or its rounds.
fn open_pairs(
    out: &Brep,
    undecided: &[scx_check::Undecided],
    b: &Placed,
    r: f64,
) -> BTreeMap<String, usize> {
    use scx_brep::{EdgeShape, FaceId};
    use scx_check::Undecided;
    let (sn, cs) = fmath::sin_cos(b.turn);
    let part = |f: FaceId| -> &'static str {
        // the boundary in the box's own axes
        let pts: Vec<Point3> = out
            .face(f)
            .unwrap()
            .uses()
            .filter_map(|u| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
                EdgeShape::Collapsed => None,
            })
            .flat_map(|(c, i)| (0..=4).map(move |k| c.point(i.evaluate(f64::from(k) / 4.0))))
            .map(|p| Point3::new(p.x * cs + p.y * sn, p.y * cs - p.x * sn, p.z))
            .collect();
        let all = |g: &dyn Fn(&Point3) -> bool| pts.iter().all(g);
        let (w, d, top) = (b.w / 2.0, b.d / 2.0, R + b.rise);
        if all(&|p| (p.to_vec().length() - R).abs() < 1e-4) {
            "floor"
        } else if all(&|p| p.z > top - r - 1e-4) {
            "top"
        } else if all(&|p| (p.x.abs() - w).abs() < 1e-4) || all(&|p| (p.y.abs() - d).abs() < 1e-4) {
            "side"
        } else if all(&|p| p.x.abs() < w + 1e-4 && p.y.abs() < d + 1e-4) {
            "upright"
        } else if all(&|p| p.x.abs() > w - r - 1e-4 && p.y.abs() > d - r - 1e-4) {
            "corner"
        } else {
            "along"
        }
    };
    let mut count = BTreeMap::new();
    for u in undecided {
        let (kind, a, b) = match u {
            Undecided::SsiRefused { a, b, .. } => ("ssi", *a, *b),
            Undecided::FacesCross { a, b, .. } => ("cross", *a, *b),
            Undecided::FacesTangent { a, b, .. } => ("tangent", *a, *b),
            other => {
                *count.entry(format!("other {other:?}")).or_insert(0) += 1;
                continue;
            }
        };
        let mut pair = [part(a), part(b)];
        pair.sort_unstable();
        *count
            .entry(format!("{kind} {} {}", pair[0], pair[1]))
            .or_insert(0) += 1;
    }
    count
}

/// The NURBS twins rounded with geometry promotion disabled (row `PF6609`), under both proofs
/// against the analytic bodies' truths: Brett's 6 mm box at turn 0 and with the sphere's seam
/// through an upright edge, and the 10 mm box rounded 3, its top edges with the rest and left
/// sharp. The corner's route is read from the sides' points and normals, so no NURBS edge or
/// face has to read as a line or a plane. Until then the twins kept the one pass, whose corner
/// patches are tangent to their neighbours but no rounds of the asked radius: 4302.071379
/// (Prove, clean) and 4302.153948 (Sample) at turn 0, both refused at 45 degrees, and 1.45
/// and 1.86 over the 10 mm box's truths. Sample's bodies are Full-clean. The check finds nothing
/// wrong with Prove's, and leaves pairs of faces undecided (row `PF6275`), each the intersector's
/// refusal between a side's junction round and the floor or an upright's round, no more than
/// counted.
#[test]
fn the_twins_with_promotion_disabled_round_to_the_truth() {
    let small = |turn: f64| Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn,
    };
    let big = || Placed {
        w: 10.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: 0.0,
    };
    for (b, r, top, truth, area, known) in [
        (
            small(0.0),
            1.0,
            true,
            TRUTH_6,
            80.0,
            &[("ssi along floor", 4), ("ssi along upright", 4)][..],
        ),
        (
            small(std::f64::consts::FRAC_PI_4),
            1.0,
            true,
            TRUTH_6,
            80.0,
            &[("ssi along floor", 6), ("ssi along upright", 3)],
        ),
        (
            big(),
            3.0,
            true,
            4_675.087_043_517_72,
            300.0,
            &[("ssi along upright", 4)],
        ),
        (
            big(),
            3.0,
            false,
            4_734.264_041_870_8,
            300.0,
            &[("ssi along upright", 4)],
        ),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("w {} turned {} top {top} {proofs:?}", b.w, b.turn);
            let body = scx_bodyq::nurbs_twin(&joined(&b, proofs), &[])
                .unwrap()
                .body;
            let asks = [BlendAsk {
                edges: edges(&body, &b, top),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            let out = with_cx_on(proofs, false, |cx| {
                blend_with(&body, &asks, &BlendOptions::default(), cx)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .done
                    .body
            });
            let found = with_cx_on(proofs, false, |cx| {
                scx_check::check(&out, cx, Scope::Full).unwrap()
            });
            assert!(found.list.is_empty(), "{what}: {found:?}");
            let open = open_pairs(&out, &found.undecided, &b, r);
            let known: &[(&str, usize)] = match proofs {
                Proofs::Prove => known,
                _ => &[],
            };
            let known: BTreeMap<String, usize> =
                known.iter().map(|&(k, n)| (k.to_string(), n)).collect();
            // no other kind and no more of any; a later proof may clear them
            assert!(
                open.iter()
                    .all(|(k, n)| known.get(k).is_some_and(|m| n <= m)),
                "{what}: {open:?}, {:?}",
                found.undecided
            );
            let v = vol(&out);
            same_solid(v, truth, area);
            near(v, truth, NET, &what);
        }
    }
}
