// Written for solidcorex. Apache-2.0.
//! A convex edge chamfered wider than the short face beside it, whose far side is concave (row
//! `PF7856`, the pin's `rim_run_out`): a low boss's top rim, a shallow counterbore's rim, a low
//! step's top edge. What lies past that far side is the part's own floor: the chamfer never cuts
//! into it.
//!
//! In the section, `a` along the kept face and `b` down the short one, `h` high, `b > h`: at `u`
//! from the wall the chamfer is `b (1 - u / a)` deep. Rolled past the far side it takes that down to
//! the floor; keeping the far side it is the line to it, `h (1 - u / a)` deep. Turned about the axis
//! at radius `R -+ u`, integrated in closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, EdgeOverflow, Size, WallFoot, blend_with};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{arc, block, cut, cylinder, edge_at, extrude_xy, line, mm, union, vol, with_cx};

/// The integrals over `u` of the depth and of the depth times `u`.
fn section(h: f64, a: f64, b: f64, keep: bool) -> [f64; 2] {
    if keep {
        return [h * a / 2.0, h * a * a / 6.0];
    }
    // the floor to `c`, the line past it
    let c = a * (1.0 - h / b);
    let line = |u: f64| {
        [
            b * (u - u * u / (2.0 * a)),
            b * (u * u / 2.0 - u * u * u / (3.0 * a)),
        ]
    };
    let (at_a, at_c) = (line(a), line(c));
    [
        h * c + at_a[0] - at_c[0],
        h * c * c / 2.0 + at_a[1] - at_c[1],
    ]
}

fn chamfered(
    b: &Brep,
    e: EdgeId,
    size: Chamfer,
    over: EdgeOverflow,
    wall_foot: WallFoot,
) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(size),
        section: Section::Chord,
    };
    let options = BlendOptions {
        edge_overflow: over,
        wall_foot,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &[ask], &options, cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("refused: {e:.200}"))
}

fn flat_beside(b: &Brep, e: EdgeId) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().z.abs() > 0.5)
                && f.uses().any(|u| u.record().edge == e)
        })
        .unwrap()
        .id()
}

/// The part, its edge and what the chamfer takes for a section's two integrals.
type Part = (&'static str, Brep, EdgeId, fn([f64; 2]) -> f64);

fn parts(h: f64) -> Vec<Part> {
    let up = [0.0, 0.0, 1.0];
    let plate = block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
    let boss = union(&plate, &cylinder([0.0, 0.0, 10.0], up, 5.0, h));
    let bore = cut(&plate, &cylinder([0.0, 0.0, 10.0 - h], up, 5.0, h + 1.0));
    // half the boss, its rim an open arc that ends on a face through the axis
    let half = vec![
        arc([0.0, 0.0], 5.0, -PI / 2.0, PI),
        line([0.0, 5.0], [0.0, -5.0]),
    ];
    let half = union(&plate, &extrude_xy(half, vec![], 10.0, 10.0 + h));
    let step = union(&plate, &block([-10.0, 0.0, 10.0], [20.0, 10.0, h]));
    let at = |b: &Brep, p: [f64; 3]| edge_at(b, p);
    vec![
        (
            "boss",
            boss.clone(),
            at(&boss, [0.0, 5.0, 10.0 + h]),
            |[s, m]| 2.0 * PI * (5.0 * s - m),
        ),
        (
            "counterbore",
            bore.clone(),
            at(&bore, [0.0, 5.0, 10.0]),
            |[s, m]| 2.0 * PI * (5.0 * s + m),
        ),
        (
            "half a boss",
            half.clone(),
            at(&half, [5.0, 0.0, 10.0 + h]),
            |[s, m]| PI * (5.0 * s - m),
        ),
        (
            "step",
            step.clone(),
            at(&step, [0.0, 0.0, 10.0 + h]),
            |[s, _]| 20.0 * s,
        ),
    ]
}

#[test]
fn a_chamfer_wider_than_the_short_face_beside_it_stops_at_the_floor() {
    let mut wrong = Vec::new();
    for (h, a, b) in [
        (0.2, 1.0, 1.0),
        (0.5, 2.0, 2.0),
        (1.0, 1.01, 1.01),
        (0.5, 1.0, 2.0),
        (0.5, 2.0, 1.0),
    ] {
        for (what, body, e, turned) in parts(h) {
            // cut under the foot, the whole triangle goes, into the floor (the owner's d7)
            let whole = turned([a * b / 2.0, a * a * b / 6.0]);
            let [kept, rolled] = [true, false].map(|k| turned(section(h, a, b, k)));
            for (over, foot, takes) in [
                (EdgeOverflow::KeepEdges, WallFoot::Stop, rolled),
                (EdgeOverflow::RollPast, WallFoot::Stop, rolled),
                (EdgeOverflow::KeepEdges, WallFoot::CutUnder, whole),
                (EdgeOverflow::RollPast, WallFoot::CutUnder, whole),
            ] {
                let size = if a == b {
                    Chamfer::Equal(mm(a))
                } else {
                    Chamfer::Distances {
                        first: mm(a),
                        second: mm(b),
                        along: flat_beside(&body, e),
                    }
                };
                let case = format!("{what} h {h} chamfer {a} x {b} {over:?} {foot:?}");
                match chamfered(&body, e, size, over, foot) {
                    Err(e) => wrong.push(format!("{case}: {e}")),
                    Ok(o) => {
                        let took = vol(&body) - vol(&o);
                        let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                        let clean = report.is_clean() && report.class == Class::Solid;
                        println!("{case}: took {took}, not kept {kept}, clean {clean}");
                        if !clean || (took - takes).abs() > 1e-8 {
                            wrong.push(format!("{case}: took {took}, not {takes}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The same parts written as nets: the step is cut the same. A rim's foot is read only where its
/// circle and its faces are exact, so a net's is refused with the size that fits, never cut into
/// the floor.
#[test]
fn a_chamfer_past_a_short_net_face_stops_at_the_floor_or_is_refused() {
    let mut wrong = Vec::new();
    for (what, body, e, turned) in parts(0.2) {
        let p = match body.edge(e).unwrap().shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
            scx_brep::EdgeShape::Collapsed => unreachable!(),
        };
        let net = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        let e = edge_at(&net, [p.x, p.y, p.z]);
        let rolled = turned(section(0.2, 1.0, 1.0, false));
        let size = Chamfer::Equal(mm(1.0));
        match chamfered(&net, e, size, EdgeOverflow::RollPast, WallFoot::Stop) {
            Err(e) if what != "step" && e.contains("too large; it builds up to 0.1") => {}
            Err(e) => wrong.push(format!("net {what}: {e}")),
            Ok(o) => {
                let took = vol(&net) - vol(&o);
                if (took - rolled).abs() > 1e-6 {
                    wrong.push(format!("net {what}: took {took}, not {rolled}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A chamfer wider than the boss itself, its foot on the top past the axis: nothing is left to
/// roll on, and it is refused, the limit named.
#[test]
fn a_chamfer_past_the_axis_of_a_low_boss_is_refused() {
    let (_, body, e, _) = parts(0.2).remove(0);
    for over in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
        let made = chamfered(&body, e, Chamfer::Equal(mm(6.0)), over, WallFoot::Stop);
        let why = made.map(|b| vol(&body) - vol(&b)).unwrap_err();
        assert!(
            why.contains("the geometry limits the radius to 5 mm"),
            "{over:?}: {why}"
        );
    }
}
