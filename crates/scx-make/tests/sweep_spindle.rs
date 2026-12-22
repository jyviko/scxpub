// Written for solidcorex. Apache-2.0.
//! A plain sweep round an arc piece whose profile arc lies on a circle that crosses the
//! piece's axis outside the arc (a spindle torus's circle; the pin's #22569 `cusp_block` cut
//! 3, row PF1604): the arc's wall is the exact revolution of the arc, no torus. Judged by
//! Pappus (the section square to the path: the volume is the turn times the section's first
//! moment about the axis), the full check, and the wall's surface.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_6, PI};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{MakeError, Path, PathFrame, Piece, Refusal, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The path's radius: the profile's origin is `PATH_R` from the axis.
const PATH_R: f64 = 18.0;
/// The profile circle's centre, `(-6, 0)`: 12 from the axis, as the pin's cut 3.
const CX: f64 = -6.0;
/// The profile circle's radius, above its centre's distance from the axis.
const R: f64 = 30.0;
/// The profile's far side, past the arc.
const FAR: f64 = 40.0;

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The arc's ends, at `+-30` degrees about the circle's centre: `(c0, -+15)`.
fn c0() -> f64 {
    CX + R * fmath::cos(FRAC_PI_6)
}

/// The circular segment past the chord `x = c0`: its area and its centroid's `x`.
fn segment() -> (f64, f64) {
    let a = FRAC_PI_6;
    let k = 2.0 * a - fmath::sin(2.0 * a);
    let area = 0.5 * R * R * k;
    let s = fmath::sin(a);
    (area, CX + 4.0 * R * s * s * s / (3.0 * k))
}

/// The plain sweep of `outer` (in the plane through the axis, `x` away from it) a quarter
/// turn about z from `(PATH_R, 0, 0)`.
fn swept(outer: Vec<Segment>, doc: Document) -> Brep {
    turned(outer, FRAC_PI_2, doc)
}

/// [`swept`], `angle` round.
fn turned(outer: Vec<Segment>, angle: f64, doc: Document) -> Brep {
    try_turned(outer, angle, doc).unwrap()
}

/// [`turned`], or why it is refused.
fn try_turned(outer: Vec<Segment>, angle: f64, doc: Document) -> Result<Brep, MakeError> {
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Arc {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start: Point3::new(PATH_R, 0.0, 0.0),
            angle,
        }],
        doc.resolution(),
    )
    .unwrap();
    let start = Frame::new(Point3::new(PATH_R, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    sweep(
        &region,
        &start,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|made| made.body)
}

/// Checked clean as a solid, one procedural face (the arc's wall) of 6 and its volume `want`.
fn assert_body(b: &Brep, doc: Document, want: f64) {
    assert_faces(b, doc, [6, 1], want);
}

/// Checked clean as a solid of `faces` faces, `walls` of them procedural, and volume `want`.
fn assert_faces(b: &Brep, doc: Document, counts: [usize; 2], want: f64) {
    assert_faces_open_at(b, doc, counts, want, None);
}

/// [`assert_faces`]; with `pole`, the check may leave open, once, the touch at that vertex
/// of the two walls pointed there, and of no other pair (row PF6800).
fn assert_faces_open_at(
    b: &Brep,
    doc: Document,
    counts: [usize; 2],
    want: f64,
    pole: Option<Point3>,
) {
    let volume = checked_volume(b, doc, counts, pole);
    assert!(
        (volume - want).abs() <= (1e-9 * want).min(1e-6),
        "volume {volume} vs {want}"
    );
}

/// [`assert_faces_open_at`] but for the volume, which it returns.
fn checked_volume(
    b: &Brep,
    doc: Document,
    [faces, walls]: [usize; 2],
    pole: Option<Point3>,
) -> f64 {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    // Nothing undecided (PF1620): the revolution's rims are certified on its definition
    // (the rails its parallels, the rims its generator's arcs) and its crossings asked of
    // its net within the net's bound.
    let pointed = pole.map(|p| pointed_walls(b, p));
    let open = |u: &scx_check::Undecided| match (u, pole, pointed) {
        (
            &scx_check::Undecided::SsiRefused {
                a: f,
                b: g,
                cause: scx_ssi::SsiError::Unresolved { at, .. },
            },
            Some(p),
            Some([v, w]),
        ) => ((f, g) == (v, w) || (f, g) == (w, v)) && at.distance(p) < 1e-4,
        _ => false,
    };
    assert!(
        found.list.is_empty() && found.undecided.len() <= 1 && found.undecided.iter().all(open),
        "{pointed:?}: {found:?}"
    );
    assert_eq!(found.class, Class::Solid);
    assert_eq!(b.faces().len(), faces);
    let procedural = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .count();
    assert_eq!(procedural, walls);
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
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

/// The signed distance from the axis (positive on the path's side) of each revolution wall's
/// own generator, at its end nearer the axis: the wall's points in the start section, whose
/// plane is `y = 0`. None may lie past the axis anywhere on it, to rounding.
fn generator_tips(b: &Brep) -> Vec<f64> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => Some(p),
            _ => None,
        })
        .map(|p| {
            let d = p.domain();
            let scx_num::domain::ParamDomain::Bounded(v) = d.v else {
                panic!("{d:?}")
            };
            let (lo, hi) = (v.min(), v.max());
            let xs: Vec<f64> = (0..=256)
                .map(|i| {
                    let s = f64::from(i) / 256.0;
                    let at = p.point(q(0.0, lo + s * (hi - lo)));
                    assert!(at.y.abs() < 1e-12, "{at:?}");
                    at.x
                })
                .collect();
            for x in &xs {
                assert!(*x > -1e-13, "the generator passes the axis: {x}");
            }
            xs[0].min(xs[256])
        })
        .collect()
}

/// The two walls that close to the vertex at `pole`: its faces but the flat ends.
fn pointed_walls(b: &Brep, pole: Point3) -> [FaceId; 2] {
    let v = b
        .vertices()
        .find(|v| v.point().distance(pole) < 1e-9)
        .unwrap();
    let mut at: Vec<FaceId> = v
        .edges()
        .flat_map(|e| e.uses().map(scx_brep::Use::face).collect::<Vec<_>>())
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    at.sort_unstable();
    at.dedup();
    at.try_into().unwrap()
}

/// The rectangle `[0, c0] x [-15, 15]` and the segment beyond it: the arc bulges away from
/// the axis.
#[test]
fn a_spindle_arc_bulging_out_sweeps_its_revolution() {
    let doc = Document::default();
    let c = c0();
    let outer = vec![
        Segment::line(q(0.0, -15.0), q(c, -15.0)),
        Segment::arc(q(CX, 0.0), q(c, -15.0), q(c, 15.0), Sense::Forward),
        Segment::line(q(c, 15.0), q(0.0, 15.0)),
        Segment::line(q(0.0, 15.0), q(0.0, -15.0)),
    ];
    let (sa, sx) = segment();
    let moment = 30.0 * c * (PATH_R + 0.5 * c) + sa * (PATH_R + sx);
    assert_body(&swept(outer, doc), doc, FRAC_PI_2 * moment);
}

/// The rectangle `[c0, 40] x [-15, 15]` less the segment: the arc runs clockwise, the
/// profile outside its circle.
#[test]
fn a_spindle_arc_hollowed_in_sweeps_its_revolution() {
    let doc = Document::default();
    let c = c0();
    let outer = vec![
        Segment::line(q(c, -15.0), q(FAR, -15.0)),
        Segment::line(q(FAR, -15.0), q(FAR, 15.0)),
        Segment::line(q(FAR, 15.0), q(c, 15.0)),
        Segment::arc(q(CX, 0.0), q(c, 15.0), q(c, -15.0), Sense::Reversed),
    ];
    let (sa, sx) = segment();
    let moment = 30.0 * (FAR - c) * (PATH_R + 0.5 * (c + FAR)) - sa * (PATH_R + sx);
    assert_body(&swept(outer, doc), doc, FRAC_PI_2 * moment);
}

/// The first moment about the axis of the region inside `outer` (counter-clockwise), by
/// Green's theorem over its lines and arcs in closed form.
fn moment_of(outer: &[Segment]) -> f64 {
    // the integral of x^2 / 2 dy round the outline, x from the axis
    outer
        .iter()
        .map(|s| match *s {
            Segment::Line { start, end } => {
                let (a, b) = (start.x + PATH_R, end.x + PATH_R);
                (end.y - start.y) * (a * a + a * b + b * b) / 6.0
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let c = centre.x + PATH_R;
                let (u, w) = (start - centre, end - centre);
                let r = u.length();
                let (t0, t1) = (fmath::atan2(u.y, u.x), fmath::atan2(w.y, w.x));
                let turn = if sense == Sense::Forward {
                    (t1 - t0).rem_euclid(2.0 * PI)
                } else {
                    -((t0 - t1).rem_euclid(2.0 * PI))
                };
                // (c + r cos t)^2 r cos t / 2, integrated
                let f = |t: f64| {
                    let (s, k) = (fmath::sin(t), fmath::cos(t));
                    let (i1, i2) = (s, 0.5 * (t + s * k));
                    let i3 = s - s * s * s / 3.0;
                    0.5 * r * (c * c * i1 + 2.0 * c * r * i2 + r * r * i3)
                };
                f(t0 + turn) - f(t0)
            }
            _ => panic!("a line or an arc"),
        })
        .sum()
}

/// An arc ending on the axis (PF6370): its wall is the same revolution, its end the
/// revolution's pole, where the wall closes to one vertex. Three outlines, each at a quarter
/// turn, a half turn and nearly a whole one: the arc bulging out and starting on the axis, the
/// arc hollowed in and ending on it, and a lens of two arcs with its tip on it (the end of a
/// star's spike on the bend's axis). The outline's two walls at the pole share only that point,
/// both pointed there: the full check may leave open whether that pair meets beside it (row
/// PF6800), and nothing else; the volume holds.
#[test]
fn a_spindle_arc_ending_on_the_axis_sweeps_to_its_pole() {
    let doc = Document::default();
    let c = c0();
    let h = (R * R - (PATH_R + CX) * (PATH_R + CX)).sqrt();
    let pole = q(-PATH_R, -h);
    let bulging = vec![
        Segment::arc(q(CX, 0.0), pole, q(c, -15.0), Sense::Forward),
        Segment::line(q(c, -15.0), q(c, 15.0)),
        Segment::line(q(c, 15.0), pole),
    ];
    let hollowed = vec![
        Segment::line(pole, q(0.0, -FAR)),
        Segment::line(q(0.0, -FAR), q(c, -FAR)),
        Segment::line(q(c, -FAR), q(c, -15.0)),
        Segment::arc(q(CX, 0.0), q(c, -15.0), pole, Sense::Reversed),
    ];
    // tips (-18, 0) on the axis and (18, 0), through (0, -+3.6): circles of radius 46.8
    let (tip, far) = (q(-PATH_R, 0.0), q(PATH_R, 0.0));
    let lens = vec![
        Segment::arc(q(0.0, 43.2), tip, far, Sense::Forward),
        Segment::arc(q(0.0, -43.2), far, tip, Sense::Forward),
    ];
    for (outer, faces, walls) in [(bulging, 5, 1), (hollowed, 6, 1), (lens, 4, 2)] {
        for angle in [FRAC_PI_2, PI, 6.2] {
            let b = turned(outer.clone(), angle, doc);
            let at = b
                .vertices()
                .map(scx_brep::Vertex::point)
                .find(|p| fmath::hypot(p.x, p.y) < 1e-6);
            assert!(at.is_some(), "no vertex on the axis");
            let want = angle * moment_of(&outer);
            assert_faces_open_at(&b, doc, [faces, walls], want, at);
        }
    }
}

/// A lens whose tip lies `a` off the axis, a part of the zone (PF6370, t2's review), either way:
/// it builds the same body. Past the axis (`a < 0`) its two arcs stop at the axis, so neither
/// wall has a pole inside itself. The part left out is within the zone of the tip while the arcs
/// are flat there; on steep ones (centres 1.8 off the lens's middle, not 43.2) the circles meet
/// the axis `sqrt(1.8^2 + 36 |a| - a^2) - 1.8` = 8e-5 from the tip at `a` = -8e-6, a resolved
/// piece past the axis: refused, the reach named.
#[test]
fn an_arc_ending_a_hair_past_the_axis_stops_at_it() {
    let doc = Document::default();
    let zone = 1e-5;
    let lens = |c: f64, a: f64| {
        let (tip, far) = (q(a - PATH_R, 0.0), q(a + PATH_R, 0.0));
        vec![
            Segment::arc(q(a, c), tip, far, Sense::Forward),
            Segment::arc(q(a, -c), far, tip, Sense::Forward),
        ]
    };
    for (c, a) in [
        (43.2, -0.8 * zone),
        (43.2, -0.4 * zone),
        (43.2, 0.4 * zone),
        (43.2, 0.8 * zone),
        (1.8, -8e-7),
        (1.8, 0.0),
        (1.8, 8e-6),
    ] {
        let outer = lens(c, a);
        let b = turned(outer.clone(), FRAC_PI_2, doc);
        let pole = b
            .vertices()
            .map(scx_brep::Vertex::point)
            .find(|p| fmath::hypot(p.x, p.y) < 1e-6);
        assert!(pole.is_some(), "{c} {a}: no vertex on the axis");
        let want = FRAC_PI_2 * moment_of(&outer);
        assert_faces_open_at(&b, doc, [4, 2], want, pole);
        // every rim's distance from the axis at its end by the pole: none past it
        let pole = pole.unwrap();
        let mut ends = 0;
        for e in b.edges() {
            let scx_brep::EdgeShape::Curve {
                curve, interval, ..
            } = e.shape()
            else {
                continue;
            };
            for t in [interval.min(), interval.max()] {
                let p = curve.point(t);
                if p.distance(pole) < 1e-4 {
                    ends += 1;
                    let off = fmath::hypot(p.x, p.y);
                    assert!((off - a.max(0.0)).abs() < 1e-12, "{c} {a}: {off}");
                    assert!(p.distance(pole) <= zone, "{c} {a}: {p:?}");
                }
            }
        }
        assert_eq!(ends, 4, "{c} {a}");
        for x in generator_tips(&b) {
            assert!((x - a.max(0.0)).abs() < 1e-13, "{c} {a}: {x}");
        }
    }
    let e = try_turned(lens(1.8, -8e-6), FRAC_PI_2, doc).unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::TightArc { reach, .. })
                if (reach - PATH_R - 8e-6).abs() < 1e-12
        ),
        "{e:?}"
    );
}

/// The same lens with its far point `off` its place, so each arc's two ends differ in their
/// distance from its centre, `R1` at the tip and `R2` at the far point, by 3.1e-6 (PF6370, t2's
/// second review). An arc has one circle, of their mean `R`, in its wall, its rims and the
/// caps, also once it is stopped at the axis: read again from the shorter arc its radius would
/// be another, and the wall's generator pass the axis inside the wall by 3e-7. The generator's
/// own end, signed: on the axis where the circle is past it at the tip, though the tip itself
/// may be on it (`a = 0`), and `(R1 - R) 18 / R1` short of it where the circle is.
#[test]
fn an_arc_with_unequal_ends_keeps_one_circle_to_the_axis() {
    let doc = Document::default();
    let c = 43.2;
    for (a, off) in [(-1e-6, 8e-6), (0.0, 8e-6), (0.0, -8e-6)] {
        let (tip, far) = (q(a - PATH_R, 0.0), q(a + PATH_R + off, 0.0));
        let outer = vec![
            Segment::arc(q(a, c), tip, far, Sense::Forward),
            Segment::arc(q(a, -c), far, tip, Sense::Forward),
        ];
        let b = turned(outer.clone(), FRAC_PI_2, doc);
        let (r1, r2) = (fmath::hypot(18.0, c), fmath::hypot(18.0 + off, c));
        let short = (r1 - 0.5 * (r1 + r2)) * 18.0 / r1;
        let tips = generator_tips(&b);
        assert_eq!(tips.len(), 2);
        for x in tips {
            assert!((x - (a + short).max(0.0)).abs() < 1e-12, "{a} {off}: {x}");
        }
        let pole = b
            .vertices()
            .map(scx_brep::Vertex::point)
            .find(|p| fmath::hypot(p.x, p.y) < 1e-6);
        assert!(pole.is_some(), "{a} {off}: no vertex on the axis");
        let volume = checked_volume(&b, doc, [4, 2], pole);
        // the circle is `|r1 - r2| / 2` from either end's, so the section's first moment is
        // known to that times each arc's length (under 40) and its reach from the axis
        let want = FRAC_PI_2 * moment_of(&outer);
        let known = FRAC_PI_2 * 2.0 * 0.5 * (r1 - r2).abs() * 40.0 * 36.1;
        assert!((volume - want).abs() <= known, "{a} {off}: {volume} {want}");
    }
}
