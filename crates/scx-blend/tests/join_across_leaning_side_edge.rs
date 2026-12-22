// Written for solidcorex. Apache-2.0.
//! Row PF4403: a plain Join across a sharp side edge that does not lie in the Join's section
//! plane (SolidCraft's 708563958131 fillet; the pin's `make_join_topology`). The plate of
//! `chamfers_join_across_arcs` (two top arcs, radius 50 into radius 40 turning `k`, joined
//! across the vertical side edge at `v`) with its top cut by a plane sloping `s` along the
//! arcs: the side edge then stands at `90 - atan(s)` degrees to the chain, so the first
//! link's rail on its wall crosses the side edge off the section's plane, and the second
//! link's rail on the other wall starts a gap from it. Both links end on one section: one end
//! where the first link's rail crosses the side edge, the other at its contact on the top,
//! each moved end's gap recorded in its vertex's accuracy, and no sliver between the two
//! links' rail ends on the top. The result is Full-clean, solid, with the plate's faces, and
//! takes off no more than the two rounds' spandrels.
//!
//! Row PF4526: turning 1 and 3 degrees, the large round meets the small one's side face at a
//! grazing angle beside the side edge; under Sample the cut between them is the pin's
//! two-point trace from given end to given end (`DecisionSite::SideCutTwoPoint`), and both
//! cases build at the pin's volume.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The top plane's height at `x = 0`.
const TOP: f64 = 1.5;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_cx_in(Proofs::Prove, f)
}

fn with_cx_in<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// The plate turning `k` degrees at `v` with its top at `z = TOP + s x`, its two top arcs,
/// and their length.
fn plate(k: f64, s: f64) -> (Brep, [EdgeId; 2], f64) {
    let k = k.to_radians();
    let p = Point2::new;
    let v = p(0.0, 0.0);
    let (c1, c2) = (p(0.0, 50.0), p(-40.0 * fmath::sin(k), 40.0 * fmath::cos(k)));
    let a = c1 + (v - c1).rotate(-PI / 3.0);
    let e = c2 + (v - c2).rotate(PI / 3.0);
    let doc = Document::default();
    let segs = vec![
        Segment::arc(c1, a, v, Sense::Forward),
        Segment::arc(c2, v, e, Sense::Forward),
        Segment::line(e, p(0.0, 60.0)),
        Segment::line(p(0.0, 60.0), a),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let plate = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // the slab above the sloping top
    let q = Point3::new;
    let z = |x: f64| TOP + s * x;
    let corners = [
        q(-60.0, -10.0, z(-60.0)),
        q(60.0, -10.0, z(60.0)),
        q(60.0, 70.0, z(60.0)),
        q(-60.0, 70.0, z(-60.0)),
        q(-60.0, -10.0, 5.0),
        q(60.0, -10.0, 5.0),
        q(60.0, 70.0, 5.0),
        q(-60.0, 70.0, 5.0),
    ];
    let rings = [
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    let body = with_cx(|cx| {
        let slab = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        boolean(&plate, &slab, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    // a top arc: its middle on the sloping top and on its wall
    let top = |c: Point2, radius: f64| {
        body.edges()
            .find(|x| match x.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let m = curve.point(interval.mid());
                    (m.z - z(m.x)).abs() < 1e-6
                        && ((Point2::new(m.x, m.y) - c).length() - radius).abs() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let edges = [top(c1, 50.0), top(c2, 40.0)];
    (body, edges, 50.0 * PI / 3.0 + 40.0 * PI / 3.0)
}

#[test]
fn rounds_joined_across_a_side_edge_off_the_section_share_one_section() {
    // (k degrees, slope, radius): the top stays inside the plate's own (the slope at most
    // 0.01), so the plate keeps its 8 faces
    for (k, s, r) in [
        (0.001, 0.001, 0.3),
        (0.005, 0.003, 0.2),
        (0.005, 0.01, 0.2),
        (0.001, 0.01, 0.3),
    ] {
        let what = format!("k {k} s {s} r {r}");
        let (body, edges, along) = plate(k, s);
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let out = with_cx(|cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
        assert!(found.is_clean(), "{what}: {:?}", found.list);
        assert_eq!(found.class, Class::Solid, "{what}");
        assert_eq!(out.faces().count(), 8, "{what}");
        // the spandrels along the two arcs: square ones, less on the walls' convex curve, the
        // top's slope turning the walls' angle to it by at most 0.01
        let lost = vol(&body) - vol(&out);
        let square = (1.0 - PI / 4.0) * r * r * along;
        assert!(
            lost > 0.9 * square && lost < 1.05 * square,
            "{what}: lost {lost} of {square}"
        );
    }
}

/// The top sloping the other way: the side edge leans toward the second link, which owns the
/// section; and the walls turning the other way, either link owning it. In both pick orders.
#[test]
fn rounds_joined_across_a_side_edge_leaning_to_the_second_link_share_its_section() {
    for (k, s, r) in [
        (0.001, -0.001, 0.3),
        (0.005, -0.003, 0.2),
        (0.005, -0.01, 0.2),
        (0.001, -0.01, 0.3),
        (-0.001, -0.01, 0.3),
        (-0.005, -0.003, 0.2),
        (-0.001, 0.01, 0.3),
    ] {
        let (body, edges, along) = plate(k, s);
        let [a, b] = edges;
        for picked in [vec![a, b], vec![b, a]] {
            let what = format!("k {k} s {s} r {r} {picked:?}");
            let ask = BlendAsk {
                edges: picked,
                size: Size::Radius(Length::from_mm(r)),
                section: Section::Circle,
            };
            let out = with_cx(|cx| blend(&body, &[ask], cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
            assert!(found.is_clean(), "{what}: {:?}", found.list);
            assert_eq!(found.class, Class::Solid, "{what}");
            assert_eq!(out.faces().count(), 8, "{what}");
            let lost = vol(&body) - vol(&out);
            let square = (1.0 - PI / 4.0) * r * r * along;
            assert!(
                lost > 0.9 * square && lost < 1.05 * square,
                "{what}: lost {lost} of {square}"
            );
        }
    }
}

/// Row PF4526: the plate turning 1 and 3 degrees, its top sloping 0.01 and 0.1, rounds of 0.2.
/// The large round meets the small one's side face at the turn's grazing angle, so its cut
/// there, solved onto both surfaces from ends a sampled rail leaves a hair off the side face,
/// moves past the march's reach: under Sample the cut is the pin's two-point trace from given
/// end to given end, and both build solid at the pin's volume (solidcore 22ba5d37ce:
/// `3952.186310226`, `2855.34109012`), Full-clean. Under Prove the 3-degree case builds
/// Full-clean at the same volume by the march (the 1-degree case refuses at its mitre under
/// Prove, row PF4525).
///
/// Changed on purpose with row PF4556: at 1 degree the cut is an edge about `1.3e-4` long
/// whose given ends stand `3e-5` across the surfaces' crossing. Its trims' radius was read
/// against the speed's tolerance (the box over a parameter length below 1), and the Full
/// check's shape readings marked that one edge and nothing else. The trim test now reads the pin's
/// `bounded_radius_tol` on the mapped box (WR-560), the box over at most one parameter unit,
/// which is smaller there, so the trims pass and the body is Full-clean.
///
/// At 1 degree the mitre ends on the pin's crossing X (row PF4598), where the side rails share
/// the one vertex the pin's `SM_FV_RAIL_X_EDGEUSE` keeps (row PF4528).
#[test]
fn a_grazing_side_turn_builds_under_sample_at_the_pins_volume() {
    for (proofs, k, s, pin) in [
        (Proofs::Sample, 1.0, 0.01, 3_952.186_310_226),
        (Proofs::Sample, 3.0, 0.1, 2_855.341_090_12),
        (Proofs::Prove, 3.0, 0.1, 2_855.341_090_12),
    ] {
        let what = format!("{proofs:?} k {k} s {s}");
        let (body, edges, _) = plate(k, s);
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(0.2)),
            section: Section::Circle,
        };
        let out = with_cx_in(proofs, |cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let found = with_cx_in(proofs, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(found.is_clean(), "{what}: {:?}", found.list);
        assert_eq!(found.class, Class::Solid, "{what}");
        let v = vol(&out);
        assert!(
            (v - pin).abs() <= 1e-6 * pin,
            "{what}: {v} against the pin's {pin}"
        );
    }
}

/// Row PF4528: on a turn of a few degrees the two links' side rails leave the side edge
/// within the corner's tolerance (four times its edges' accuracy, the pin's
/// `adjust_concave_corner_topology`), so both stay on one vertex, where the first link's rail
/// crosses the side edge. Before, scx made the pin's bevel-gap patch there, its edge along
/// the side edge a few hundredths of a micron long with every pole inside the zone (a Full
/// check's `InnerPoles`). The result has the pin's 17 edges and its volume, within the zone
/// over the rounds' area.
#[test]
fn side_rails_within_the_corner_tolerance_share_one_vertex() {
    // (k degrees, slope, radius, proofs, the pin's volume)
    for (k, s, r, proofs, pin) in [
        (3.0, 0.003, 0.2, Proofs::Sample, 3_984.150_948_205),
        (0.5, 0.003, 1.0, Proofs::Sample, 4_008.180_541_753),
        (3.0, 0.003, 0.2, Proofs::Prove, 3_984.150_948_205),
    ] {
        let what = format!("k {k} s {s} r {r} {proofs:?}");
        let (body, edges, along) = plate(k, s);
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let out = with_cx_in(proofs, |cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let found = with_cx_in(proofs, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
        // under Prove the two rounds' faces stay undecided at the top vertex, as on main
        // (row PF4549)
        if proofs == Proofs::Sample {
            assert!(found.is_clean(), "{what}: {:?}", found.undecided);
        }
        assert_eq!(found.class, Class::Solid, "{what}");
        assert_eq!(out.faces().count(), 8, "{what}");
        assert_eq!(out.edges().count(), 17, "{what}");
        let area = r * PI / 2.0 * along;
        let v = vol(&out);
        assert!(
            (v - pin).abs() < 1e-5 * area,
            "{what}: volume {v}, the pin's {pin}"
        );
    }
}

/// RD96 not used (row PF4598): the turn's route is chosen up front, as the pin's
/// `section_pair` chooses it. Under Sample a round whose other face leans on the plane fails
/// the pin's upright gate (`upright_round`), so the turn takes the pin's two-point trace to its
/// X, and these cases, where scx's section mitre misses, build Full-clean at the pin's volume
/// (solidcore 22ba5d37ce). Under Prove the section mitre stays first, proved or refused, with
/// nothing tried after it.
#[test]
fn under_sample_a_leaning_turn_takes_the_pins_trace_not_the_section_mitre() {
    // (k degrees, slope, the pin's volume), rounds of 0.2
    for (k, s, pin) in [
        (0.1, 0.003, 4_034.172_128_257),
        (0.02, 0.03, 3_716.028_101_874),
        (0.5, 0.01, 3_961.550_661_200),
    ] {
        let what = format!("k {k} s {s}");
        let (body, edges, _) = plate(k, s);
        let ask = BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(0.2)),
            section: Section::Circle,
        };
        let out = with_cx_in(Proofs::Sample, |cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let found = with_cx_in(Proofs::Sample, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(found.is_clean(), "{what}: {:?}", found.list);
        assert_eq!(found.class, Class::Solid, "{what}");
        let v = vol(&out);
        assert!(
            (v - pin).abs() <= 1e-7 * pin,
            "{what}: {v} against the pin's {pin}"
        );
    }
}
