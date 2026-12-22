// Written for solidcorex. Apache-2.0.
//! `extrude` of ellipse arcs and cubics (research 72 MK18): every wall is the exact linear
//! extrusion of its segment's curve, its rims that curve at each height.
//!
//! Truths: the volume is the region's area (scx-planar's exact area) times the height, read
//! by `scx_mass::mass`; one face per segment plus the two caps; `scx_check::contract`
//! passes; the rims are the segment at each height (sampled against `Segment::point_at`);
//! the same input gives the same body (`Brep::same_content`). Involute outlines of TE6
//! (a shaft, a hub) and TE9 (an external and an internal spur gear) come through, and the
//! pin's short-cubic profile.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_check::Contacts;
use scx_curve::{Curve, Curve2};
use scx_make::{ExtrudeFaces, Made, Span, extrude, sheet};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_teeth::section::outline_loop;
use scx_teeth::{HubFit, InvoluteRack, Outline, external, hub};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A frame far from the origin, its axes along no coordinate direction.
fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn make(r: &Region, frame: &Frame, span: [f64; 2]) -> Made<ExtrudeFaces> {
    extrude(
        r,
        frame,
        Span::new(Length::from_mm(span[0]), Length::from_mm(span[1])),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

fn contract(b: &Brep) {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let doc = doc();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn volume(b: &Brep, about: Point3) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(about);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "got {got}, want {want}"
    );
}

/// Every truth on one extrusion: faces, contract, volume, rims on the segment at each
/// height, the general walls NURBS and the others as before, the same body twice.
fn truths(r: &Region, frame: &Frame, span: [f64; 2], rel: f64) -> Made<ExtrudeFaces> {
    let m = make(r, frame, span);
    let segs =
        r.outer().segments().len() + r.holes().iter().map(|h| h.segments().len()).sum::<usize>();
    assert_eq!(m.body.faces().len(), segs + 2);
    contract(&m.body);
    let h = (span[1] - span[0]).abs();
    close(volume(&m.body, frame.origin()), r.area() * h, rel);
    let loops = core::iter::once(r.outer()).chain(r.holes());
    for (walls, l) in m.faces.walls.iter().zip(loops) {
        assert_eq!(walls.len(), l.segments().len());
        for &w in walls {
            let face = m.body.face(w).unwrap();
            let general = matches!(face.surface(), Surface::Nurbs(_));
            let analytic = matches!(face.surface(), Surface::Plane(_) | Surface::Cylinder(_));
            assert!(general || analytic, "{:?}", face.surface());
        }
    }
    // Each edge has two fins of opposite senses; each use's pcurve is of the kind its
    // surface and edge call for.
    for e in m.body.edges() {
        let f: Vec<_> = e.fins().collect();
        assert_eq!(f.len(), 2, "{:?}", e.id());
        assert_ne!(f[0].sense, f[1].sense, "{:?}", e.id());
    }
    for face in m.body.faces() {
        for u in face.uses() {
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                panic!("a point use")
            };
            let EdgeShape::Curve { curve: c3, .. } = u.edge().shape() else {
                panic!("a collapsed edge")
            };
            let ok = matches!(
                (face.surface(), c3, curve),
                (
                    Surface::Nurbs(_),
                    Curve::Nurbs(_) | Curve::Line(_),
                    Curve2::Line(_)
                ) | (Surface::Plane(_), Curve::Nurbs(_), Curve2::Nurbs(_))
                    | (
                        Surface::Plane(_) | Surface::Cylinder(_),
                        Curve::Line(_),
                        Curve2::Line(_)
                    )
                    | (Surface::Plane(_), Curve::Circle(_), Curve2::Circle(_))
                    | (Surface::Cylinder(_), Curve::Circle(_), Curve2::AngleLine(_))
            );
            assert!(ok, "{:?} on {:?}", curve, face.surface());
        }
    }
    // The rims: every NURBS edge is a general segment at one of the two heights, its ends
    // the segment's, its points on the segment (a cubic's at the same parameter, an
    // ellipse arc's on the ellipse).
    let general: Vec<Segment> = core::iter::once(r.outer())
        .chain(r.holes())
        .flat_map(|l| l.segments().iter().copied())
        .filter(Segment::is_general)
        .collect();
    let mut rims = 0;
    for e in m.body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let Curve::Nurbs(_) = curve else { continue };
        rims += 1;
        let (t0, t1) = (interval.min(), interval.max());
        let local = |s: f64| {
            let d = curve.point(t0 + s * (t1 - t0)) - frame.origin();
            (d.dot(*frame.x()), d.dot(*frame.y()), d.dot(*frame.z()))
        };
        let z = local(0.0).2;
        assert!(
            (z - span[0]).abs() < 1e-9 || (z - span[1]).abs() < 1e-9,
            "rim at {z}"
        );
        let near = |(x, y, _): (f64, f64, f64), q: Point2| fmath::hypot(x - q.x, y - q.y) < 1e-9;
        let g = general
            .iter()
            .find(|g| near(local(0.0), g.start()) && near(local(1.0), g.end()))
            .unwrap_or_else(|| panic!("rim {:?} has no segment's ends", e.id()));
        for k in 0..=16 {
            let s = f64::from(k) / 16.0;
            let q = local(s);
            assert!((q.2 - z).abs() < 1e-9);
            match *g {
                Segment::Cubic { .. } | Segment::Conic { .. } | Segment::Bezier(_) => {
                    assert!(near(q, g.point_at(s)));
                }
                Segment::Ellipse {
                    centre,
                    major,
                    ratio,
                    ..
                } => {
                    let (dx, dy) = (q.0 - centre.x, q.1 - centre.y);
                    let a2 = major.x * major.x + major.y * major.y;
                    let u = (dx * major.x + dy * major.y) / a2;
                    let v = (dy * major.x - dx * major.y) / (a2 * ratio);
                    assert!((u * u + v * v - 1.0).abs() < 1e-9, "{u} {v}");
                }
                _ => unreachable!(),
            }
        }
    }
    assert_eq!(rims, 2 * general.len());
    let again = make(r, frame, span);
    assert!(m.body.same_content(&again.body), "not deterministic");
    m
}

/// The ellipse `a` by `b` about `c`, axes along x and y, as two half arcs.
fn ellipse(c: Point2, a: f64, b: f64, sense: Sense) -> Vec<Segment> {
    let m = Vec2::new(a, 0.0);
    let (e, w) = (p(c.x + a, c.y), p(c.x - a, c.y));
    vec![
        Segment::ellipse(c, m, b / a, [e, w], sense),
        Segment::ellipse(c, m, b / a, [w, e], sense),
    ]
}

/// A "D": a line from `(0, -1)` to `(0, 1)` closed by a cubic bulging to `-x`, its tangent turning
/// less than a half turn.
fn d_shape(k: f64) -> Vec<Segment> {
    vec![
        Segment::cubic(p(0.0, 1.0), p(-k, 0.5), p(-k, -0.5), p(0.0, -1.0)),
        Segment::line(p(0.0, -1.0), p(0.0, 1.0)),
    ]
}

#[test]
fn an_ellipse_extrudes_to_pi_a_b_h() {
    let r = region(ellipse(p(1.0, -2.0), 3.0, 2.0, Sense::Forward), vec![]);
    close(r.area(), PI * 6.0, 1e-12);
    truths(&r, &plain(), [0.0, 5.0], 1e-8);
    truths(&r, &tilted(), [2.0, -3.0], 1e-8);
}

#[test]
fn an_ellipse_hole_and_a_tilted_axis() {
    // An ellipse turned 30 degrees inside a square: area 100 - pi a b.
    let (sn, cs) = fmath::sin_cos(PI / 6.0);
    let (a, b) = (3.0, 1.5);
    let m = Vec2::new(a * cs, a * sn);
    let e = p(m.x, m.y);
    let w = p(-m.x, -m.y);
    let o = p(0.0, 0.0);
    let hole = vec![
        Segment::ellipse(o, m, b / a, [e, w], Sense::Reversed),
        Segment::ellipse(o, m, b / a, [w, e], Sense::Reversed),
    ];
    let sq = vec![
        Segment::line(p(-5.0, -5.0), p(5.0, -5.0)),
        Segment::line(p(5.0, -5.0), p(5.0, 5.0)),
        Segment::line(p(5.0, 5.0), p(-5.0, 5.0)),
        Segment::line(p(-5.0, 5.0), p(-5.0, -5.0)),
    ];
    let r = region(sq, vec![hole]);
    close(r.area(), 100.0 - PI * a * b, 1e-12);
    truths(&r, &plain(), [0.0, 2.0], 1e-8);
    truths(&r, &tilted(), [0.0, 2.0], 1e-8);
}

#[test]
fn an_ellipse_arc_off_its_axes_closes_with_a_chord() {
    // The arc from 20 to 160 degrees of the ellipse 4 by 2, and its chord: the segment of
    // area a b (t - sin t) / 2 cut off ... checked against scx-planar's exact area below.
    let (a, b) = (4.0, 2.0);
    let at = |deg: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        p(a * c, b * s)
    };
    let (s0, s1) = (at(20.0), at(160.0));
    let outer = vec![
        Segment::ellipse(
            p(0.0, 0.0),
            Vec2::new(a, 0.0),
            b / a,
            [s0, s1],
            Sense::Forward,
        ),
        Segment::line(s1, s0),
    ];
    let r = region(outer, vec![]);
    // Sector of the ellipse from t0 to t1 minus the triangle to the centre, scaled.
    let (t0, t1) = (20.0_f64.to_radians(), 160.0_f64.to_radians());
    let sector = 0.5 * a * b * (t1 - t0);
    let tri = 0.5 * (s0.x * s1.y - s0.y * s1.x);
    close(r.area(), sector - tri, 1e-12);
    truths(&r, &plain(), [0.0, 1.5], 1e-8);
    truths(&r, &tilted(), [-1.0, 1.0], 1e-8);
}

/// A thin ellipse arc, 10 by 0.2, whose neighbour starts 2.5e-7 off its end is the conic that ends
/// there in the region, and its extrusion closes on it.
///
/// **Truth.** A conic's area over its chord is its control triangle's times a number its weight
/// alone sets. So the arc's is the ellipse's segment, `a b (t - sin t) / 2`, times the ratio of the
/// triangles after and before the move; under it is the polygon of the chord and the lines.
#[test]
fn a_thin_ellipse_arc_ending_at_a_moved_joint_extrudes_closed() {
    let (a, b, t0, t1, moved) = (10.0, 0.2, 0.8, 2.3, 2.5e-7);
    let at = |t: f64, k: f64| {
        let (s, c) = fmath::sin_cos(t);
        p(k * a * c, k * b * s)
    };
    let (s0, s1) = (at(t0, 1.0), at(t1, 1.0));
    let (sin, cos) = fmath::sin_cos(t1);
    let joint = s1 + *Vec2::new(b * cos, a * sin).normalized().unwrap() * moved;
    let major = Vec2::new(a, 0.0);
    let arc = Segment::ellipse(p(0.0, 0.0), major, b / a, [s0, s1], Sense::Forward);
    let low = [p(-7.0, -5.0), p(7.0, -5.0)];
    let outer = vec![
        arc,
        Segment::line(joint, low[0]),
        Segment::line(low[0], low[1]),
        Segment::line(low[1], s0),
    ];
    let r = region(outer, vec![]);
    let held = r.outer().segments()[0];
    assert!(matches!(held, Segment::Conic { .. }), "{held:?}");
    assert_eq!([held.start(), held.end()], [s0, joint]);
    let apex = at(0.5 * (t0 + t1), 1.0 / fmath::cos(0.5 * (t1 - t0)));
    let triangle = |end: Point2| (end - s0).cross(apex - s0).abs();
    let over = 0.5 * a * b * (t1 - t0 - fmath::sin(t1 - t0)) * triangle(joint) / triangle(s1);
    let corners = [s0, joint, low[0], low[1]];
    let polygon: f64 = (0..4)
        .map(|i| corners[i].to_vec().cross(corners[(i + 1) % 4].to_vec()))
        .sum();
    close(r.area(), 0.5 * polygon + over, 1e-12);
    truths(&r, &plain(), [0.0, 2.0], 1e-9);
    truths(&r, &tilted(), [-1.0, 1.0], 1e-8);
}

#[test]
fn a_cubic_d_and_a_cubic_hole() {
    let r = region(d_shape(1.5), vec![]);
    // The area by the shoelace sum over 2000 chords of the cubic (the line closes it on
    // the y axis, adding nothing), independent of scx-planar's exact area.
    let s = Segment::cubic(p(0.0, 1.0), p(-1.5, 0.5), p(-1.5, -0.5), p(0.0, -1.0));
    let n = 2000;
    let mut green = 0.0;
    for i in 0..n {
        let (u, v) = (f64::from(i) / f64::from(n), f64::from(i + 1) / f64::from(n));
        let (a, b) = (s.point_at(u), s.point_at(v));
        green += 0.5 * (a.x * b.y - a.y * b.x);
    }
    close(r.area(), green.abs(), 1e-6);
    truths(&r, &plain(), [0.0, 3.0], 1e-8);
    // The D as a hole in a disc.
    let hole: Vec<Segment> = d_shape(1.5).iter().rev().map(Segment::reversed).collect();
    let disc = vec![Segment::circle(p(0.0, 0.0), 4.0, Sense::Forward)];
    let r = region(disc, vec![hole]);
    truths(&r, &tilted(), [0.0, 3.0], 1e-8);
}

fn rack(module: f64, teeth: u32) -> InvoluteRack {
    InvoluteRack {
        module,
        teeth,
        pressure_angle: 20.0_f64.to_radians(),
        addendum: 1.0,
        dedendum: 1.25,
        shift: 0.0,
        tip_round: 0.3,
        thinning: 0.0,
    }
}

fn loop_of(o: &Outline) -> Vec<Segment> {
    let within = doc().resolution().approx().mm();
    outline_loop(o, 0.0, within, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .segments
}

/// TE6: an involute shaft of 12 teeth, extruded on its own and as the hole of a hub ring.
#[test]
fn an_involute_shaft_and_hub_extrude() {
    let o = external(&rack(2.0, 12), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let segs = loop_of(&o);
    assert!(segs.iter().any(|s| matches!(s, Segment::Cubic { .. })));
    let r = region(segs, vec![]);
    truths(&r, &plain(), [0.0, 8.0], 1e-8);
    let fit = HubFit {
        side_clearance: 0.06,
        hub_addendum: 0.5,
        tip_clearance: 0.2,
        hub_fillet_radius: 0.3,
        form_clearance: 0.05,
    };
    let h = hub(&rack(2.0, 20), &fit, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let ring = vec![Segment::circle(p(0.0, 0.0), 30.0, Sense::Forward)];
    let r = region(ring, vec![loop_of(&h)]);
    truths(&r, &tilted(), [0.0, 5.0], 1e-8);
}

/// TE9: an external spur gear (ISO 53 A, module 1.5, 18 teeth) and an internal one as the
/// hole of a ring.
#[test]
fn spur_gears_extrude() {
    let g = InvoluteRack::spur(1.5, 18);
    let o = external(&g, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let r = region(loop_of(&o), vec![]);
    truths(&r, &plain(), [0.0, 10.0], 1e-8);
    let ring = InvoluteRack::spur(1.5, 40)
        .internal()
        .unwrap()
        .outline()
        .unwrap();
    let rim = vec![Segment::circle(p(0.0, 0.0), 40.0, Sense::Forward)];
    let r = region(rim, vec![loop_of(&ring)]);
    truths(&r, &plain(), [0.0, 6.0], 1e-8);
}

/// A sheet of a cubic region: one planar face, area the region's.
#[test]
fn a_sheet_takes_cubics_and_ellipses() {
    let r = region(d_shape(1.5), vec![]);
    let e = region(ellipse(p(10.0, 0.0), 2.0, 1.0, Sense::Forward), vec![]);
    let m = sheet(
        &[r.clone(), e.clone()],
        &plain(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(m.faces.faces.len(), 2);
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let area = mass(
        &m.body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .area;
    close(area, r.area() + e.area(), 1e-8);
}

/// The pin's `a_profile_with_a_short_cubic_extrudes_to_a_valid_solid` (its #17735) as an
/// outcome: a cubic 0.025 long about 14 from the origin, closed by its chord, extruded 1.
#[test]
fn a_profile_with_a_short_cubic_extrudes_to_a_valid_solid() {
    let q = [
        p(6.505, 14.3),
        p(6.5084, 14.2944),
        p(6.5134, 14.2944),
        p(6.53, 14.3),
    ];
    let r = region(
        vec![
            Segment::cubic(q[0], q[1], q[2], q[3]),
            Segment::line(q[3], q[0]),
        ],
        vec![],
    );
    truths(&r, &plain(), [0.0, 1.0], 1e-8);
}

/// The kind of each outer wall, in loop order.
fn wall_kinds(m: &Made<ExtrudeFaces>) -> Vec<&'static str> {
    m.faces.walls[0]
        .iter()
        .map(|&w| match m.body.face(w).unwrap().surface() {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            Surface::Nurbs(_) => "nurbs",
            _ => "other",
        })
        .collect()
}

/// A cubic whose control points lie on its chord, running forward, is that line: its wall
/// a plane (PF1126; the pin reads it so in `prism/read.rs`, and rounds it to a cylinder).
/// The 30 by 20 rectangle extrudes to 6000 over 10.
#[test]
fn a_collinear_cubic_extrudes_as_a_plane() {
    let r = region(
        vec![
            Segment::cubic(p(0.0, 0.0), p(10.0, 0.0), p(20.0, 0.0), p(30.0, 0.0)),
            Segment::line(p(30.0, 0.0), p(30.0, 20.0)),
            Segment::line(p(30.0, 20.0), p(0.0, 20.0)),
            Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        ],
        vec![],
    );
    let m = truths(&r, &plain(), [0.0, 10.0], 1e-12);
    assert_eq!(wall_kinds(&m), ["plane"; 4]);
    close(volume(&m.body, Point3::ORIGIN), 6000.0, 1e-12);
}

/// An ellipse arc of ratio one is the circular arc between its ends: its wall a cylinder
/// (PF1126; the pin reads a rational conic on a circle so). A 10 by 10 square with a
/// half disc of radius 5 on its right: 100 + 25 pi / 2, times 10.
#[test]
fn a_circular_ellipse_arc_extrudes_as_a_cylinder() {
    let r = region(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::ellipse(
                p(10.0, 5.0),
                Vec2::new(0.0, -5.0),
                1.0,
                [p(10.0, 0.0), p(10.0, 10.0)],
                Sense::Forward,
            ),
            Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ],
        vec![],
    );
    let m = truths(&r, &plain(), [0.0, 10.0], 1e-12);
    assert_eq!(wall_kinds(&m), ["plane", "cylinder", "plane", "plane"]);
    close(
        volume(&m.body, Point3::ORIGIN),
        10.0 * (100.0 + 12.5 * PI),
        1e-12,
    );
}

#[test]
fn a_hyperbola_arc_and_a_bezier_extrude() {
    // A hyperbola's arc (area-sweep-surf3 slice 2) closed by two lines along the axes.
    let h = Segment::rational(p(3.0, 0.0), p(3.0, 1.0), p(0.0, 1.0), 2.0).unwrap();
    let r = region(
        vec![
            h,
            Segment::line(p(0.0, 1.0), p(0.0, 0.0)),
            Segment::line(p(0.0, 0.0), p(3.0, 0.0)),
        ],
        vec![],
    );
    truths(&r, &plain(), [0.0, 2.0], 1e-8);
    // A quintic Bezier closed by its chord on the x axis.
    let b = Segment::bezier(&[
        p(0.0, 0.0),
        p(1.0, 2.0),
        p(2.0, 3.0),
        p(3.0, 3.0),
        p(4.0, 2.0),
        p(5.0, 0.0),
    ])
    .unwrap();
    let r = region(
        vec![Segment::line(p(0.0, 0.0), p(5.0, 0.0)), b.reversed()],
        vec![],
    );
    truths(&r, &tilted(), [0.0, 3.0], 1e-8);
}

/// PF513: walls meeting tangentially along shared smooth seams (an ellipse's two halves,
/// four cubics joined G1 with each wall curved across the join) are decided by the full
/// check, nothing found and nothing undecided. Their pairs are tangent along each seam, and
/// the bands beside a smooth joint (scx-check cross, "Shared edges") keep the asks off it.
/// PF513 measured such pairs on an offset elliptic prism (behind PF508, parked) running to
/// the rim-strip width, 20 to 170 s a pair; these walls take a few milliseconds a body.
#[test]
fn walls_tangent_along_smooth_seams_check_clean() {
    let shapes = [
        ("ellipse", ellipse(p(0.0, 0.0), 5.0, 3.0, Sense::Forward)),
        ("round", four_cubics(1.5, 1.5, 1.0)),
        ("lopsided", four_cubics(4.0, 0.6, 2.5)),
    ];
    for (name, outline) in shapes {
        let walls = outline.len();
        let m = make(&region(outline, vec![]), &plain(), [0.0, 10.0]);
        assert_eq!(m.body.faces().count(), walls + 2, "{name}");
        let (settings, stop, d) = (Settings::new(), Stop::new(), doc());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&m.body, &mut cx, scx_check::Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{name}: {:?}", found.list);
        assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
        assert_eq!(found.class, scx_check::Class::Solid, "{name}");
    }
}

/// A closed outline of four cubics meeting tangentially, each curved across its joins:
/// reaching `r` to the right, `l` to the left and `h` up and down.
fn four_cubics(r: f64, l: f64, h: f64) -> Vec<Segment> {
    let k = 0.55;
    vec![
        Segment::cubic(p(0.0, -h), p(k * r, -h), p(r, -k * h), p(r, 0.0)),
        Segment::cubic(p(r, 0.0), p(r, k * h), p(k * r, h), p(0.0, h)),
        Segment::cubic(p(0.0, h), p(-k * l, h), p(-l, k * h), p(-l, 0.0)),
        Segment::cubic(p(-l, 0.0), p(-l, -k * h), p(-k * l, -h), p(0.0, -h)),
    ]
}
