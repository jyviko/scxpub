// Written for solidcorex. Apache-2.0.
//! What is said of a blend's contacts where the read ends early or can't tell, and where the ends'
//! planes meet on the part's own skin.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Mm, PlainCx, WarningKind};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made;

use super::{Contacts, contacts, noted};
use crate::flat::Flats;
use crate::{BlendAsk, BlendOptions, Chamfer, InsertError, Size};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The part of outline `ring` in x and y, z from 0 to 20.
fn part(ring: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let next = ring.iter().cycle().skip(1);
    let sides = (ring.iter().zip(next))
        .map(|(p, q)| Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1])));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let up = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let span = made::Span::new(mm(0.0), mm(20.0));
    made::extrude(&region, &up.unwrap(), span, &doc)
        .unwrap()
        .body
}

fn less(a: &Brep, corner: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(
        Point3::new(corner[0], corner[1], corner[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let tool = made::block(&at.unwrap(), size.map(mm), &Document::default());
    without(a, &tool.unwrap().body)
}

fn without(a: &Brep, tool: &Brep) -> Brep {
    let doc = Document::default();
    boolean(a, tool, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The edge along x 0 at height `z`.
fn edge_at(b: &Brep, z: f64) -> EdgeId {
    let on = |p: Point3| p.x.abs() < 1e-9 && (p.z - z).abs() < 1e-9 && p.y > -1e-9 && p.y < 10.1;
    let mut found = b
        .edges()
        .filter(|e| on(e.start().point()) && on(e.end().point()));
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

fn ask(e: EdgeId, size: Size, section: Section) -> BlendAsk {
    BlendAsk {
        edges: vec![e],
        size,
        section,
    }
}

fn read(body: &Brep, ask: &BlendAsk) -> Contacts {
    let doc = Document::default();
    contacts(
        body,
        (ask, ask.edges[0], false),
        &|_| false,
        &mut Flats::default(),
        &mut Budget::unlimited(),
        &PlainCx::new().cx(&doc),
    )
    .unwrap()
}

/// t2's 1300K: the round of 5 beside a side turned by 30 degrees reaches both its faces (they part at 5.77). A
/// budget that ends in the read gives the body all the same, charges no more than the whole read, and says of
/// the edge that its contacts were not read; no face is named, whichever of the two the edge has first.
#[test]
fn a_budget_that_ends_in_the_read_names_no_face() {
    let doc = Document::default();
    let t = 10.0 * fmath::tan(30.0_f64.to_radians());
    let planes = part(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 20.0],
        [-t, 20.0],
        [0.0, 10.0],
    ]);
    let nets = scx_bodyq::nurbs_twin(&planes, &[]).unwrap().body;
    // the same part with its side cut out of a block, whose edges have their two faces the other way round
    let block = part(&[[-20.0, 0.0], [10.0, 0.0], [10.0, 20.0], [-20.0, 20.0]]);
    let beside = part(&[
        [-21.0, -1.0],
        [0.0, -1.0],
        [0.0, 10.0],
        [-1.1 * t, 21.0],
        [-21.0, 21.0],
    ]);
    let carved = without(&block, &beside);
    let mut firsts = BTreeSet::new();
    let mut ended = 0;
    for body in [&planes, &nets, &carved] {
        for z in [0.0, 20.0] {
            let e = edge_at(body, z);
            let first: FaceId = body.edge(e).unwrap().fins().next().unwrap().face;
            let cap = body.face(first).unwrap().bounding_box().unwrap();
            let is_cap = cap.z_max() - cap.z_min() < 1.0;
            let asks = [ask(e, Size::Radius(mm(5.0)), Section::Circle)];
            let opts = BlendOptions::default();
            let made = crate::blend_step(body, &asks, &opts, &mut PlainCx::new().cx(&doc)).unwrap();
            let edges = made.done.body.edges().count();
            let spent = 1000;
            let of = |limit: u64| {
                let mut plain = PlainCx::with_budget(limit);
                let out = noted(
                    body,
                    &asks,
                    made.clone(),
                    (spent, opts.surface_extension),
                    &mut plain.cx(&doc),
                )
                .unwrap();
                assert_eq!(out.done.body.edges().count(), edges);
                let kinds: Vec<_> = out.done.report.warnings.iter().map(|w| w.kind).collect();
                let lost = |k: &WarningKind| matches!(k, WarningKind::BlendLostContact { .. });
                assert!(!kinds.iter().any(lost), "{z} {limit}");
                (
                    kinds.contains(&WarningKind::BlendContactsUnread),
                    plain.charged(),
                )
            };
            let (unread, work) = of(u64::MAX);
            assert!(!unread, "{z}");
            let step = usize::try_from(work / 100 + 1).unwrap();
            for k in (0..work).step_by(step) {
                let (unread, charged) = of(spent + k);
                // (the charge that ends the budget is counted, as in every read)
                assert!(unread && charged <= work, "{z}: {k} of {work}, {charged}");
                ended += 1;
                firsts.insert(is_cap);
            }
            assert!(!of(spent + work).0);
        }
    }
    assert!(ended > 0 && firsts.len() == 2, "{ended} {firsts:?}");
    // a stop is the caller's, not a warning: a round of 6 has the line in the part read
    let stop = Stop::new();
    stop.set();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    cx.stop = &stop;
    let six = ask(
        edge_at(&planes, 20.0),
        Size::Radius(mm(6.0)),
        Section::Circle,
    );
    let (flats, budget) = (&mut Flats::default(), &mut Budget::unlimited());
    let out = contacts(
        &planes,
        (&six, six.edges[0], false),
        &|_| false,
        flats,
        budget,
        &cx,
    );
    assert!(out.is_err_and(|e| e.kind() == InsertError::Stopped.kind()));
}

/// The planes `y = 0` and `y = 10 - 5 x` meet at x 2, on the part's own end face. What stands beside that line in
/// the part decides, however thin: a lip 0.00005 thick before a pocket or a notch still carries the contact to
/// 2 (t2's 1300K), and a cut flush with the line takes it or leaves it by the side it is on.
#[test]
fn a_lip_or_a_flush_cut_where_the_ends_meet_is_read_on_the_line() {
    let wide = part(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 15.0],
        [-1.0, 15.0],
        [0.0, 10.0],
    ]);
    let narrow = part(&[
        [0.0, 0.0],
        [2.0, 0.0],
        [2.0, 15.0],
        [-1.0, 15.0],
        [0.0, 10.0],
    ]);
    let lip = 0.000_05;
    for (what, body, limit) in [
        ("whole", wide.clone(), Some(2.0)),
        ("just as wide", narrow, Some(2.0)),
        (
            "lip, pocket",
            less(&wide, [1.5, lip, 19.0], [1.5, 5.0, 2.0]),
            Some(2.0),
        ),
        (
            "lip, notch",
            less(&wide, [1.5, lip, -1.0], [1.5, 5.0, 30.0]),
            Some(2.0),
        ),
        (
            "pocket",
            less(&wide, [1.5, -1.0, 19.0], [1.5, 6.0, 2.0]),
            Some(3.0),
        ),
        (
            "notch",
            less(&wide, [1.5, -1.0, -1.0], [1.5, 6.0, 30.0]),
            None,
        ),
        (
            "notch up to it",
            less(&wide, [1.0, -1.0, -1.0], [1.0, 6.0, 30.0]),
            None,
        ),
        (
            "notch from it",
            less(&wide, [2.0, -1.0, -1.0], [1.0, 6.0, 30.0]),
            Some(2.0),
        ),
    ] {
        let nets = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        for (on, body) in [("planes", &body), ("nets", &nets)] {
            let e = edge_at(body, 20.0);
            for d in [1.9, 1.9999, 2.0001, 2.1, 2.9, 3.1, 6.0] {
                let got = read(
                    body,
                    &ask(e, Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
                );
                match (got, limit.filter(|l| d > *l)) {
                    (Contacts::Lost(f, Some(up_to)), Some(l)) => {
                        assert!((up_to - l).abs() < 1e-9 * l, "{what}, {on}, {d}: {up_to}");
                        let b = body.face(f).unwrap().bounding_box().unwrap();
                        assert!(b.z_min() > 19.9, "{what}, {on}, {d}: not the top");
                    }
                    (Contacts::Kept, None) => {}
                    (got, want) => panic!("{what}, {on}, {d}: {got:?} for {want:?}"),
                }
            }
        }
    }
}

/// A section whose curve is not read: on the top it reaches as far as its contact, so the size is known. Over a
/// pocket 1 deep it takes the line below no earlier than a chamfer, at 3: up to there the contact is kept,
/// and past it whether it is lost is not known, and no face is named.
#[test]
fn a_section_not_read_below_the_face_is_unread_only_past_the_chord() {
    let wide = part(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 15.0],
        [-1.0, 15.0],
        [0.0, 10.0],
    ]);
    let pocket = less(&wide, [1.5, -1.0, 19.0], [1.5, 6.0, 2.0]);
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let of = |body: &Brep, d: f64| read(body, &ask(edge_at(body, 20.0), Size::Radius(mm(d)), g2));
    assert_eq!(of(&wide, 1.9), Contacts::Kept);
    let Contacts::Lost(_, Some(up_to)) = of(&wide, 2.1) else {
        panic!("{:?}", of(&wide, 2.1));
    };
    assert!((Mm::new(up_to).mm() - 2.0).abs() < 1e-9);
    assert_eq!(of(&pocket, 2.9), Contacts::Kept);
    assert_eq!(of(&pocket, 3.1), Contacts::Unread);
}
