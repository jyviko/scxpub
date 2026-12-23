// Written for solidcorex. Apache-2.0.
//! A sheet's edge run off flat ([`Continuation::Ruled`], SolidCraft's Tangent since #31971).
//! Every expected value is a closed form or an integral worked out here.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing
)]

use crate::common;

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use common::{class, doc, edge_through, mm, plain, rel, total_area, with_cx};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, EdgeId};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendUnsupported, Extended, LocalCause, LocalError, Measure, extend_sheet,
};
use scx_make::{Span, extrude_sheet, nurbs_sheet};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Polycurve, Segment};
use scx_surface::{Plane, Surface};

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// `chain` in z = 0, extruded along z from `z0` to `z1`.
fn walls(chain: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    extrude_sheet(
        &Polycurve::new(chain, doc().resolution()).unwrap(),
        &plain(),
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The quarter circle of radius `r` about the origin from the x axis to the y axis.
fn quarter(r: f64) -> Segment {
    Segment::arc(p2(0.0, 0.0), p2(r, 0.0), p2(0.0, r), Sense::Forward)
}

/// The quarter cylinder of radius `r` about z, `h` high.
fn strip(r: f64, h: f64) -> Brep {
    walls(vec![quarter(r)], 0.0, h)
}

/// [`strip`] as one rational B-spline face.
fn rational_strip(r: f64, h: f64) -> Brep {
    let w = FRAC_1_SQRT_2;
    let arc = [[r, 0.0], [r, r], [0.0, r]];
    let net: Vec<[f64; 3]> = arc
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], h]])
        .collect();
    let s = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, net).unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap()),
    )
    .unwrap();
    nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn grown(
    b: &Brep,
    edges: &[EdgeId],
    d: f64,
    how: Continuation,
    proofs: Proofs,
) -> Result<Done<Extended>, LocalError> {
    let doc = doc();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    extend_sheet(b, edges, mm(d), how, Measure::AllAlong, &mut cx)
}

/// `b` past the edge through `at`, built with no warning, in both modes alike.
fn built(b: &Brep, at: [f64; 3], d: f64, how: Continuation) -> Brep {
    let e = edge_through(b, at);
    let [p, s] = [Proofs::Prove, Proofs::Sample].map(|proofs| {
        let done = grown(b, &[e], d, how, proofs).unwrap_or_else(|x| panic!("{how:?} {d}: {x}"));
        assert!(
            done.report.warnings.is_empty(),
            "{how:?} {d} {proofs:?}: {:?}",
            done.report.warnings
        );
        done.body
    });
    assert_eq!(total_area(&p).to_bits(), total_area(&s).to_bits());
    p
}

/// The box of the vertices, `[x0, y0, z0, x1, y1, z1]`.
fn vbox(b: &Brep) -> [f64; 6] {
    let mut out = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        -f64::INFINITY,
        -f64::INFINITY,
        -f64::INFINITY,
    ];
    for v in b.vertices() {
        let p = v.point();
        for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            out[i] = out[i].min(c);
            out[i + 3] = out[i + 3].max(c);
        }
    }
    out
}

/// The polynomial cubic with controls `c` in x, z, or in x, y where `up`, swept `w` along the third
/// axis, one B-spline face.
fn cubic_sheet(c: [[f64; 2]; 4], w: f64, up: bool) -> Brep {
    let at = |p: [f64; 2], t: f64| if up { [p[0], p[1], t] } else { [p[0], t, p[1]] };
    let net = c.iter().flat_map(|&p| [at(p, 0.0), at(p, w)]).collect();
    let s = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, net).unwrap(),
        None,
    )
    .unwrap();
    nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The plane through `at` with normal `n`.
fn plane(at: [f64; 3], n: [f64; 3]) -> Surface {
    let n = Vec3::new(n[0], n[1], n[2]);
    let x = if n.z.abs() > 0.5 * n.length() {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let x = x - n * (x.dot(n) / n.dot(n));
    Surface::Plane(Plane::new(
        Frame::new(Point3::new(at[0], at[1], at[2]), n, x).unwrap(),
    ))
}

/// SolidCraft's strip, 0 to 90 degrees, radius 10, 20 tall, its side at (0, 10) run off flat: along
/// -x on the plane y = 10, `20 d` more, one face, nothing said (its
/// `a_tangent_extension_runs_off_flat..`, 10 to 40 mm; the old Tangent curled back through the face from
/// 26 on). The same as a cylinder, as its B-spline, and 2000 times as large.
#[test]
fn the_strips_side_runs_off_flat_at_every_length() {
    for k in [1.0, 2000.0] {
        for b in [
            strip(10.0 * k, 20.0 * k),
            rational_strip(10.0 * k, 20.0 * k),
        ] {
            for d in [10.0, 15.0, 20.0, 26.0, 30.0, 40.0] {
                let out = built(&b, [0.0, 10.0 * k, 10.0 * k], d * k, Continuation::Ruled);
                let want = (5.0 * PI + d) * 20.0 * k * k;
                assert!(
                    rel(total_area(&out), want) < 1e-9,
                    "{k} {d}: {}",
                    total_area(&out)
                );
                assert_eq!(out.faces().count(), 1);
                let bx = vbox(&out);
                assert!(
                    (bx[0] + d * k).abs() < 1e-8 * k && (bx[4] - 10.0 * k).abs() < 1e-8 * k,
                    "{bx:?}"
                );
                assert_eq!(class(&out), Class::Sheet);
            }
        }
    }
}

/// `b` cut by `tool`, the part holding `keep` kept.
fn cut_by(b: &Brep, tool: &Surface, keep: [f64; 3]) -> Brep {
    with_cx(|cx| {
        let keep = [Point3::new(keep[0], keep[1], keep[2])];
        scx_boolean::trim_by(b, scx_boolean::Tool::Surface(tool), &keep, cx)
    })
    .unwrap()
    .body
}

/// `b` past the edge through `at` has no flat run-off on its surface.
fn no_run_off(b: &Brep, at: [f64; 3], d: f64) {
    let e = edge_through(b, at);
    let err = grown(b, &[e], d, Continuation::Ruled, Proofs::Prove).unwrap_err();
    assert!(
        matches!(
            &err,
            LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::FlatRunOff(x))) if *x == e
        ),
        "{err:?}"
    );
}

/// The strip's top, a circle square to its axis: the cylinder is straight across it, so its flat
/// run-off is the cylinder itself.
#[test]
fn a_cylinders_top_runs_off_on_the_cylinder() {
    let b = strip(10.0, 20.0);
    let s = 10.0 * FRAC_1_SQRT_2;
    let up = built(&b, [s, s, 20.0], 5.0, Continuation::Ruled);
    assert!(rel(total_area(&up), 125.0 * PI) < 1e-12);
    let f = up.faces().next().unwrap();
    assert!(matches!(f.surface(), Surface::Cylinder(_)));
}

/// SolidCraft's `extend_tangent_off_a_side_trimmed_within_its_cylinder_runs_off_flat`: the half on
/// x < 0 of a cylinder of radius 5.75, 10.5 high, either side run off 10 along
/// +x: 5.75 pi 10.5 + 105.
#[test]
fn a_side_of_a_cut_cylinder_runs_off_flat() {
    let r = 5.75;
    let half = Segment::arc(p2(0.0, 0.0), p2(0.0, r), p2(0.0, -r), Sense::Forward);
    let b = walls(vec![half], 0.0, 10.5);
    assert_eq!(b.faces().count(), 1);
    for y in [r, -r] {
        let out = built(&b, [0.0, y, 5.0], 10.0, Continuation::Ruled);
        let want = PI * r * 10.5 + 105.0;
        assert!(rel(total_area(&out), want) < 1e-9, "{}", total_area(&out));
        let bx = vbox(&out);
        assert!((bx[3] - 10.0).abs() < 1e-9, "{bx:?}");
        assert!(bx[4] < r + 1e-9 && bx[1] > -r - 1e-9, "{bx:?}");
    }
}

/// SolidCraft's `extend_a_trimmed_edge_of_a_half_cylinder`: the half cylinder of radius 10, 20
/// high, cut flat at z = 15, is straight across its top, so a flat run-off of 5 is the cylinder
/// itself (200 pi). Cut on a slant it bends across the top: the flat run-off is not on its
/// surface, and is refused as such for the caller to build from the edge.
#[test]
fn a_trimmed_top_runs_off_only_where_its_surface_is_straight_across() {
    let half = Segment::arc(p2(0.0, 0.0), p2(10.0, 0.0), p2(-10.0, 0.0), Sense::Forward);
    let half = walls(vec![half], 0.0, 20.0);
    let cut = |n: [f64; 3]| cut_by(&half, &plane([0.0, 0.0, 15.0], n), [0.0, 10.0, 1.0]);
    let out = built(
        &cut([0.0, 0.0, 1.0]),
        [0.0, 10.0, 15.0],
        5.0,
        Continuation::Ruled,
    );
    assert!(rel(total_area(&out), 200.0 * PI) < 1e-9);
    assert_eq!(out.faces().count(), 1);
    no_run_off(&cut([0.0, 0.5, 1.0]), [0.0, 10.0, 10.0], 5.0);
}

/// SolidCraft's `tangent_runs_off_flat_where_the_surface_bends_only_past_the_edge` (#31971): the
/// S-shaped cubic z = 5 (2 s^3 + 1.5 s), s = x / 20, over y 0..10, cut at x = 0, where it is flat,
/// and by y + 0.2 x = 10. It bends past the edge on x = 0, so it is not its own run-off there.
/// (`scx_surfacing::law::law_extend` at 0 builds the strip SolidCraft sews on.)
#[test]
fn a_surface_flat_at_the_edge_that_bends_past_it_is_not_its_run_off() {
    let c = [
        [-10.0, -5.0],
        [-10.0 / 3.0, 0.0],
        [10.0 / 3.0, 0.0],
        [10.0, 5.0],
    ];
    let b = cubic_sheet(c, 10.0, false);
    let on = |x: f64, y: f64| {
        let s = x / 20.0;
        [x, y, 5.0 * (2.0 * s * s * s + 1.5 * s)]
    };
    let b = cut_by(&b, &plane([0.0; 3], [1.0, 0.0, 0.0]), on(5.0, 5.0));
    let b = cut_by(&b, &plane([0.0, 10.0, 0.0], [0.2, 1.0, 0.0]), on(5.0, 2.0));
    no_run_off(&b, [0.0, 5.0, 0.0], 5.0);
}

/// SolidCraft's `tangent_faces_curved_across_their_edges_meet_at_their_corner` (#31971): two
/// quarter strips stacked on the arc at z = 10, their straight sides at (0, 10) run off 5
/// together: each on the plane y = 10 out to x = -5, both ending on (-5, 10, 10) and sharing
/// one edge: 100 pi + 100.
#[test]
fn faces_curved_across_their_edges_run_off_to_one_corner() {
    let halves = [
        walls(vec![quarter(10.0)], 0.0, 10.0),
        walls(vec![quarter(10.0)], 10.0, 20.0),
    ];
    let b = with_cx(|cx| {
        scx_stitch::stitch(&[&halves[0], &halves[1]], scx_stitch::Want::Sheets, cx).unwrap()
    })
    .done
    .body;
    assert_eq!(b.faces().count(), 2);
    let picks = [5.0, 15.0].map(|z| edge_through(&b, [0.0, 10.0, z]));
    let done = grown(&b, &picks, 5.0, Continuation::Ruled, Proofs::Prove).unwrap();
    assert!(
        done.report.warnings.is_empty(),
        "{:?}",
        done.report.warnings
    );
    let out = done.body;
    assert_eq!(out.faces().count(), 2);
    let want = 100.0 * PI + 100.0;
    assert!(rel(total_area(&out), want) < 1e-9, "{}", total_area(&out));
    let bx = vbox(&out);
    assert!(
        (bx[0] + 5.0).abs() < 1e-9 && (bx[4] - 10.0).abs() < 1e-9,
        "{bx:?}"
    );
    let corner = Point3::new(-5.0, 10.0, 10.0);
    assert!(out.vertices().any(|v| v.point().distance(corner) < 1e-9));
    assert_eq!(out.edges().filter(|e| e.fins().len() == 2).count(), 1);
    assert_eq!(class(&out), Class::Sheet);
}
