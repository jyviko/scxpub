// Written for solidcorex. Apache-2.0.
//! Bent round pipes whose meshes were refused at fine chords.
//!
//! - **A tight elbow** (PF7259): the outside of the bend is several times as far from its axis
//!   as the inside. Refused as `Defect(Refinement)` on the torus, a plain elbow as well as the
//!   last bend of a pipe of diameter 62.
//! - **A corner after a bend** (PF7177): the corner's plane cuts one pipe in an ellipse and the
//!   next in a curve that meets it at both ends along one tangent, with a thin flat face between
//!   the two. Refused as `Defect(Crossing)` on that face.
//!
//! **Truth.** An elbow of tube `r` and bend `R` through `a` has `pi r^2 R a` (Pappus). Every
//! mesh is closed, no point of it farther than the chord from the surface it stands for, and its
//! volume within the chord times its area of the body's.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::print_stdout
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_tess::{TessSpec, tessellate};
use scx_testkit::mesh as oracle;

/// `body` turned about a slanted axis and moved 1000 mm.
fn moved(body: &Brep) -> Brep {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let doc = Document::default();
    let mut draft = body.edit();
    draft.transform(&turn, &doc).unwrap();
    let shift = Affine::translation(Vec3::new(600.0, -640.0, 480.0));
    draft.transform(&shift, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The disc of radius `r` swept along `pieces`, which start along `along`; `x` is square to it.
fn pipe(r: f64, pieces: &[Piece], along: Vec3, x: Vec3) -> Brep {
    let doc = Document::default();
    let path = Path::new(pieces, doc.resolution()).unwrap();
    let from = match pieces[0] {
        Piece::Line { from, .. } => from,
        Piece::Arc { start, .. } => start,
        Piece::Helix { .. } => panic!("no helix here"),
    };
    let plane = Frame::new(from, along, x).unwrap();
    let circle = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
    let disc = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
    let mut cx = PlainCx::new();
    let shape = PathFrame::Shaped(Shape::PLAIN);
    sweep(&disc, &plane, &path, &shape, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// A quarter elbow of tube 10 and radius `bend`.
fn elbow(bend: f64) -> Brep {
    let piece = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: UnitVec3::Y,
        start: Point3::new(bend, 0.0, 0.0),
        angle: FRAC_PI_2,
    };
    pipe(10.0, &[piece], -Vec3::Z, Vec3::Y)
}

/// The arc through three points.
fn through(start: Point3, mid: Point3, end: Point3) -> Piece {
    let (vb, vc) = (mid - start, end - start);
    let n = vb.cross(vc);
    let centre = start + (n.cross(vb) * vc.dot(vc) + vc.cross(n) * vb.dot(vb)) * (0.5 / n.dot(n));
    let axis = n.normalized().unwrap();
    let (u, v) = (start - centre, end - centre);
    let angle = atan2(u.cross(v).dot(*axis), u.dot(v));
    Piece::Arc {
        centre,
        axis,
        start,
        angle,
    }
}

/// A line, a bend, a sharp corner after its line, and a last bend; `exact` with both bends
/// quarter circles, else through points rounded to 1e-3, the last one then an arc of radius
/// 1046.
fn cornered(d: f64, exact: bool) -> Brep {
    let p = Point3::new;
    let (start, end, next) = (
        p(100.0, 0.0, 0.0),
        p(150.0, 0.0, 50.0),
        p(150.0, 80.0, 50.0),
    );
    let quarter = |centre, axis, start| Piece::Arc {
        centre,
        axis,
        start,
        angle: FRAC_PI_2,
    };
    let (first, last) = if exact {
        (
            quarter(p(100.0, 0.0, 50.0), -UnitVec3::Y, start),
            quarter(p(150.0, 80.0, 100.0), UnitVec3::X, next),
        )
    } else {
        (
            through(start, p(135.355, 0.0, 14.645), end),
            through(next, p(150.0, 95.355, 64.645), p(150.0, 130.0, 100.0)),
        )
    };
    let from = p(0.0, 0.0, 0.0);
    let line = |from, to| Piece::Line { from, to };
    let pieces = [line(from, start), first, line(end, next), last];
    pipe(0.5 * d, &pieces, Vec3::X, Vec3::Y)
}

fn volume(body: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    mass(body, &spec, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .volume
}

/// What is wrong with `body`'s mesh at `chord`, `None` for nothing: a refusal, a side open or
/// folded, the volume, or the middle of a triangle or of its side farther than the chord from the
/// face's surface.
fn wrong(body: &Brep, volume: f64, chord: f64) -> Option<String> {
    let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
    let m = match tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()) {
        Ok(m) => m,
        Err(e) => return Some(format!("{e:?}")),
    };
    let mut off: f64 = 0.0;
    // One triangle in seven: each foot is an inversion.
    for (t, of) in m.triangles.iter().zip(&m.face_of).step_by(7) {
        let face = body.faces().find(|f| f.id().index() == of.index()).unwrap();
        let [a, b, c] = t.map(|i| m.positions[i as usize]);
        let middle = a + ((b - a) + (c - a)) * (1.0 / 3.0);
        for p in [middle, a.midpoint(b), b.midpoint(c), c.midpoint(a)] {
            let foot = face
                .surface()
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .into_foot();
            off = off.max(foot.distance);
        }
    }
    let m = oracle::Mesh {
        vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: m.triangles,
    };
    let bad = oracle::violations(&m, oracle::Limits::default());
    let gap = oracle::volume_gap(&m, volume, oracle::chord_bound(chord, m.area()));
    println!(
        "chord {chord}: {} triangles, off {off:.3e}",
        m.triangles.len()
    );
    // An edge stands off its faces by its own accuracy, within the zone.
    let within = off <= chord + body.resolution().zone().mm();
    (!(bad.is_empty() && gap.holds() && within))
        .then(|| format!("{:?}, {gap:?}, off {off:e}", bad.get(..bad.len().min(4))))
}

/// The meshes of `body` at `chords` that have something wrong.
fn all_wrong(what: &str, body: &Brep, volume: f64, chords: &[f64]) -> Vec<String> {
    println!("{what}");
    chords
        .iter()
        .filter_map(|&c| wrong(body, volume, c).map(|w| format!("{what}, chord {c}: {w}")))
        .collect()
}

/// Bends of 16 to 21 (the chart mapped along the tube) and 29.9 and 30.1, on either side of
/// where it is one scale.
#[test]
fn a_tight_elbow_is_meshed_at_fine_chords() {
    let mut bad = Vec::new();
    for bend in [16.0, 17.0, 18.0, 19.0, 20.0, 21.0, 29.9, 30.1] {
        let truth = PI * 100.0 * bend * FRAC_PI_2;
        let body = elbow(bend);
        let what = format!("bend {bend}");
        bad.extend(all_wrong(&what, &body, truth, &[0.02, 0.01]));
        bad.extend(all_wrong(
            &format!("{what} moved"),
            &moved(&body),
            truth,
            &[0.02],
        ));
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

const CHORDS: [f64; 5] = [0.2, 0.1, 0.05, 0.02, 0.01];

/// Every chord where the body is drawn, and there turned and moved to the finest but one.
fn at_every_chord(what: &str, body: &Brep) {
    let v = volume(body);
    let mut bad = all_wrong(what, body, v, &CHORDS);
    bad.extend(all_wrong(
        &format!("{what} moved"),
        &moved(body),
        v,
        &CHORDS[..4],
    ));
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn a_pipe_with_a_thin_flat_face_at_its_corner_is_meshed_at_every_chord() {
    at_every_chord("d 40", &cornered(40.0, false));
}

#[test]
fn a_wide_pipe_with_exact_bends_is_meshed_at_every_chord() {
    at_every_chord("d 62", &cornered(62.0, true));
}

/// A straight pipe mitred onto a bend of radius 1000: the thin flat face alone.
#[test]
fn a_pipe_mitred_onto_a_gentle_bend_is_meshed_at_every_chord() {
    let mut bad = Vec::new();
    let corner = Point3::new(0.0, 80.0, 0.0);
    let half = 0.5 * core::f64::consts::SQRT_2;
    let line = Piece::Line {
        from: Point3::ORIGIN,
        to: corner,
    };
    let bend = Piece::Arc {
        centre: corner + Vec3::new(0.0, -half, half) * 1000.0,
        axis: UnitVec3::X,
        start: corner,
        angle: 0.06,
    };
    for d in [30.0, 40.0, 50.0] {
        let body = pipe(0.5 * d, &[line, bend], Vec3::Y, Vec3::X);
        let v = volume(&body);
        bad.extend(all_wrong(&format!("mitred d {d}"), &body, v, &CHORDS));
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
