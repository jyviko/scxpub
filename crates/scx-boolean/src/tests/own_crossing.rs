// Written for solidcorex. Apache-2.0.
//! Two parallel rods sunk a hair into each other (PF6253): each end of their lens is cut once,
//! and a pair of walls parted into many faces is decided within its budget.

use core::f64::consts::PI;

use scx_brep::FaceId;
use scx_num::fmath;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::cylinder;

use super::*;
use crate::faceface::face_face;
use crate::own_crossing::OwnCrossings;
use crate::pairs::face_pairs;
use crate::{Tool, split_faces};

const R: f64 = 5.0;
const DEPTH: f64 = 1e-5;

/// A rod of radius [`R`] standing at `(x, 0)` over `z`, its seam at `turn`, with its wall and its
/// caps, bottom then top.
struct Rod {
    body: Brep,
    wall: FaceId,
    caps: [(f64, FaceId); 2],
}

fn rod(x: f64, z: [f64; 2], turn: f64, doc: Document) -> Rod {
    let frame = Frame::new(
        pt([x, 0.0, z[0]]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap();
    let r = Length::from_mm(R);
    let made = cylinder(&frame, r, Length::from_mm(z[1] - z[0]), &doc).unwrap();
    Rod {
        wall: made.faces.wall,
        caps: [(z[0], made.faces.bottom), (z[1], made.faces.top)],
        body: made.body,
    }
}

/// Where a cap of one rod stands between the ends of the other, the lens ends there on one arc of
/// the other's wall: stage 4 gives that arc once (in two pieces where a seam runs through the cap),
/// and no stretch of the cap's rim on the wall beside it, which would be a second curve for it.
#[test]
fn each_end_of_the_lens_is_cut_once() {
    let doc = Document::default();
    let d = 2.0 * R - DEPTH;
    let arc = 2.0 * R * fmath::asin((R * R - d * d / 4.0).sqrt() / R);
    for (za, zb, turns, pieces) in [
        ([-30.0, 30.0], [-10.0, 10.0], [1.0, 1.0], 1),
        ([-30.0, 30.0], [-10.0, 10.0], [0.0, 1.0], 2),
        (
            [-30.0, 30.0],
            [-50.0, 30.0],
            [1.0, 2.828_427_360_332_161e-4],
            2,
        ),
        ([-30.0, 30.0], [0.0, 60.0], [0.0, 0.0], 2),
    ] {
        let a = rod(0.0, za, turns[0], doc);
        let b = rod(d, zb, PI + turns[1], doc);
        for (x, y) in [(&a, &b), (&b, &a)] {
            let ops = Operands {
                a: &x.body,
                b: &y.body,
            };
            let mut found = run(&x.body, &y.body).unwrap();
            let ff = face_face(ops, &mut found, &mut Budget::unlimited(), &Stop::new()).unwrap();
            for (side, own, other) in [(Side::A, x, y), (Side::B, y, x)] {
                let [lo, hi] = other.caps.map(|c| c.0);
                for (z, cap) in own.caps {
                    if z <= lo || z >= hi {
                        continue;
                    }
                    let at = format!("z {z} of {side:?}, turns {turns:?}");
                    let along = ff.lying.iter().filter(|l| {
                        l.side == side
                            && l.face == other.wall
                            && own
                                .body
                                .edge(l.edge)
                                .is_some_and(|e| e.fins().any(|fin| fin.face == cap))
                    });
                    assert_eq!(along.count(), 0, "{at}: the rim on the wall");
                    let faces = match side {
                        Side::A => [cap, other.wall],
                        Side::B => [other.wall, cap],
                    };
                    let cut: Vec<f64> = ff
                        .sections
                        .iter()
                        .filter(|s| s.faces == faces)
                        .map(|s| {
                            let [p, q] = [s.t.min(), s.t.max()].map(|t| s.curve.point(t));
                            p.distance(q)
                        })
                        .collect();
                    assert_eq!(cut.len(), pieces, "{at}: {cut:?}");
                    // the chords are the arc to a part in 1e6
                    assert!(
                        (cut.iter().sum::<f64>() - arc).abs() < 1e-6 * arc,
                        "{at}: {cut:?} for {arc}"
                    );
                }
            }
        }
    }
}

/// The rod's wall parted into `2 n` strips by planes through its axis, none through its seam or
/// a line of the lens.
fn parted(r: &Rod, x: f64, n: u32, doc: Document) -> Brep {
    let planes: Vec<Surface> = (0..n)
        .map(|k| {
            let turn = 0.05 + PI * f64::from(k) / f64::from(n);
            let frame = Frame::new(
                pt([x, 0.0, 0.0]),
                Vec3::new(-fmath::sin(turn), fmath::cos(turn), 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            )
            .unwrap();
            Surface::Plane(Plane::new(frame))
        })
        .collect();
    let tools: Vec<Tool<'_>> = planes.iter().map(Tool::Surface).collect();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    split_faces(&r.body, &[r.wall], &tools, &mut cx)
        .unwrap()
        .body
}

/// The walls of a pair parted into many faces are asked once: a unit a pair of faces for the
/// closed form, and a few scans. Every pair of their faces then answers with the two lines, one
/// unit less is refused, and a stop is heard.
#[test]
fn walls_in_many_faces_are_decided_once_within_the_budget() {
    let doc = Document::default();
    let d = 2.0 * R - DEPTH;
    let (a, b) = (
        rod(0.0, [-30.0, 30.0], 0.0, doc),
        rod(d, [-30.0, 30.0], PI + 1.0, doc),
    );
    let (a, b) = (parted(&a, 0.0, 12, doc), parted(&b, d, 12, doc));
    let ops = Operands { a: &a, b: &b };
    let walls = |r: &Brep| -> Vec<FaceId> {
        r.faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect()
    };
    let (wa, wb) = (walls(&a), walls(&b));
    assert!(wa.len() >= 24 && wb.len() >= 24);
    let pairs = face_pairs(ops, &Stop::new()).unwrap();
    let mut budget = Budget::unlimited();
    let got = OwnCrossings::of(ops, &pairs, &mut budget, &Stop::new()).unwrap();
    for &f in &wa {
        for &g in &wb {
            assert!(got.lines(Side::A, f, g).is_some());
            assert_eq!(got.lines(Side::A, f, g), got.lines(Side::B, g, f));
        }
    }
    assert!(!got.is_empty());
    let scan = a.faces().count() + b.faces().count();
    let used = budget.used();
    assert_eq!(used, (1 + 2 * scan + wa.len() * wb.len()) as u64);
    for limit in [0, 1, used / 2, used - 1] {
        assert_eq!(
            OwnCrossings::of(ops, &pairs, &mut Budget::new(limit), &Stop::new()).unwrap_err(),
            BooleanError::Exhausted { limit }
        );
    }
    OwnCrossings::of(ops, &pairs, &mut Budget::new(used), &Stop::new()).unwrap();
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        OwnCrossings::of(ops, &pairs, &mut Budget::unlimited(), &stop).unwrap_err(),
        BooleanError::Cancelled
    );
}
