// Written for solidcorex. Apache-2.0.
//! Which of two edges found apart is off its own faces (PF7153, `scx_lab::own`), on a block of
//! 10 whose edge is moved off one face by a known distance.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::faulty::{EdgeOffFace, edge_off_face};
use scx_lab::own::Off;
use scx_lab::pin::{Allowance, Comparison, EdgeDiff, Verdict, compare};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

/// A block of `size` with its corner at `(at, at, at)`.
fn block(at: f64, size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(Point3::new(at, at, at), Vec3::Z, Vec3::X).unwrap();
    scx_make::block(
        &frame,
        size.map(Length::from_mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn cube() -> Brep {
    block(0.0, [10.0; 3])
}

fn compared(a: &Brep, b: &Brep) -> Comparison {
    compare(a, b, Allowance::NONE).unwrap()
}

fn one(list: &[EdgeDiff]) -> &EdgeDiff {
    let [d] = list else {
        panic!("one edge: {list:?}")
    };
    d
}

/// The faulty edge is 10 zones (1e-4) off one of its planes by construction: the bracket holds
/// that distance, the block's own edge is on its planes, and the comparison says which is off
/// from either side, its verdict and reach as they were.
#[test]
fn the_edge_moved_off_its_face_is_named_and_the_good_one_is_not() {
    let good = cube();
    let EdgeOffFace {
        body, edge, gap, ..
    } = edge_off_face(&good).unwrap();
    let c = compared(&good, &body);
    assert_eq!(c.verdict, Verdict::Fails);
    assert_eq!(c.reach, 2e-5);
    let (m, x) = (one(&c.moved), one(&c.extra));
    assert_eq!((m.edge, x.edge), (edge.raw(), edge.raw()));
    assert_eq!((m.off(), x.off()), (Off::Nearest, Off::Edge));
    let (fine, moved) = (m.own[0].unwrap(), m.own[1].unwrap());
    assert!(fine.upper < 1e-12, "{fine:?}");
    // the bracket holds the distance moved, to the rounding of coordinates of 10
    assert!(
        moved.lower <= gap.mm() + 1e-14 && moved.upper >= gap.mm() - 1e-14,
        "{moved:?}"
    );
    assert!(moved.upper - moved.lower < 1e-6, "{moved:?}");
    // the bodies the other way round: the same edge is the one off
    let c = compared(&body, &good);
    let (m, x) = (one(&c.moved), one(&c.extra));
    assert_eq!((m.off(), x.off()), (Off::Edge, Off::Nearest));
}

/// Two blocks 1e-3 different in length: every moved edge lies on its own faces, so neither
/// edge is called off.
#[test]
fn blocks_of_two_sizes_blame_neither_edge() {
    let c = compared(&cube(), &block(0.0, [10.001, 10.0, 10.0]));
    assert_eq!(c.verdict, Verdict::Fails);
    assert!(!c.moved.is_empty());
    for d in c.moved.iter().chain(&c.extra) {
        assert_eq!(d.off(), Off::Neither, "{d:?}");
    }
}

/// An edge off its faces does not explain a gap: the other block's edge stands 10 zones off its
/// face and is shifted 6 zones along itself besides. The two are within the reach and the miss
/// of each other (sqrt(136) = 11.7 zones, under 12), and with the miss taken away they would
/// still be 6 apart, three times the reach. Both edges stay reported, with their brackets.
#[test]
fn an_edge_off_its_faces_and_shifted_along_itself_stays_reported() {
    let good = cube();
    let away = edge_off_face(&good).unwrap();
    let zone = away.gap.mm() / 10.0;
    let e = good.edge(away.edge).unwrap();
    let (a, b) = (e.start().point(), e.end().point());
    let along = (b - a) * (6.0 * zone / (b - a).length());
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN + along, Vec3::Z, Vec3::X).unwrap();
    let shifted = scx_make::block(
        &frame,
        [Length::from_mm(10.0); 3],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let off = edge_off_face(&shifted).unwrap();
    assert_eq!(off.edge, away.edge);
    let c = compared(&good, &off.body);
    assert_eq!(c.verdict, Verdict::Fails);
    let id = away.edge.raw();
    let of = |l: &[EdgeDiff]| l.iter().find(|d| d.edge == id).cloned().unwrap();
    let (m, x) = (of(&c.moved), of(&c.extra));
    assert_eq!((m.nearest, x.nearest), (Some(id), Some(id)));
    assert_eq!((m.off(), x.off()), (Off::Nearest, Off::Edge));
    let miss = m.own[1].unwrap();
    assert!(m.distance <= c.reach + miss.upper, "{m:?}");
    assert!(m.distance > miss.upper + zone, "{m:?}");
}
