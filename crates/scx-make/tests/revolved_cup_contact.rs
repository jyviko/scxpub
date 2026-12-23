// Written for solidcorex. Apache-2.0.
//! What touches the wall of a plainly revolved cup (row PF7298). A revolve gives the cup's inner
//! sphere the reversed sense, on which `v` runs against the frame's axis. Read along the axis, the
//! wall was taken for the other half of its ball, and a plug that lies on it was passed over.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs
)]

use scx_bodyq::{faces_contact, flush_contact};
use scx_boolean::{Interference, interference};
use scx_brep::{Brep, Face, FaceId};
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_planar::Segment;
use scx_surface::{Aim, Surface};

use crate::sc_b26::{cyl, frame, p2, region, with_cx};

/// `outline`, radius and height, turned once about z.
fn turned(outline: Vec<Segment>) -> Brep {
    let half_plane = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| revolve(&region(outline, Vec::new()), &half_plane, Turn::Full, cx))
        .unwrap()
        .body
}

/// The lower half shell between the spheres of radii 5 and 8 about the origin.
fn cup() -> Brep {
    let o = p2(0.0, 0.0);
    let outline = vec![
        Segment::arc(o, p2(0.0, -8.0), p2(8.0, 0.0), Sense::Forward),
        Segment::line(p2(8.0, 0.0), p2(5.0, 0.0)),
        Segment::arc(o, p2(5.0, 0.0), p2(0.0, -5.0), Sense::Reversed),
        Segment::line(p2(0.0, -5.0), p2(0.0, -8.0)),
    ];
    let cup = turned(outline);
    let inner = |f: &Face<'_>| matches!(f.surface(), Surface::Sphere(s) if s.radius().mm() < 6.0 && s.sense() == Sense::Reversed);
    assert!(cup.faces().any(|f| inner(&f)), "no reversed sphere");
    cup
}

/// The foot of the ball of radius 5, 2 high, lying in the cup: it covers the wall over a zone of
/// that height, `2 pi 5 2`. Either way round.
#[test]
fn a_plug_lies_flush_on_a_revolved_cup() {
    let (o, foot, rim) = (p2(0.0, 0.0), p2(0.0, -5.0), p2(4.0, -3.0));
    let plug = turned(vec![
        Segment::arc(o, foot, rim, Sense::Forward),
        Segment::line(rim, p2(0.0, -3.0)),
        Segment::line(p2(0.0, -3.0), foot),
    ]);
    let (cup, want) = (cup(), 20.0 * core::f64::consts::PI);
    for (a, b, order) in [(&cup, &plug, "cup, plug"), (&plug, &cup, "plug, cup")] {
        let f = flush_contact(a, b, &mut Budget::new(1 << 24), &Stop::new()).unwrap();
        assert!(
            f.flush.len() == 1 && f.unsettled.is_empty(),
            "{order}: {f:?}"
        );
        let area = f.flush[0].area;
        assert!((area - want).abs() < 1e-6 * want, "{order}: {area}");
    }
}

/// A post of radius 3 standing in the cup from the height -4: its rim is `sqrt(9 + 16) = 5` from the centre,
/// so it touches the wall all round.
#[test]
fn a_post_standing_in_a_revolved_cup_touches_it() {
    let cup = cup();
    let post = cyl([0.0, 0.0, -4.0], [0.0, 0.0, 1.0], 3.0, 20.0);
    let ids = |b: &Brep| -> Vec<FaceId> { b.faces().map(Face::id).collect() };
    for (a, b, order) in [(&cup, &post, "cup, post"), (&post, &cup, "post, cup")] {
        let mut budget = Budget::new(1 << 20);
        let aim = Aim::Width(1e-6);
        let g = faces_contact(a, &ids(a), b, &ids(b), aim, &mut budget, &Stop::new())
            .unwrap_or_else(|e| panic!("{order}: {e}"));
        assert!(
            g.gap.lower() <= 1e-12 && g.gap.upper() <= 1e-6,
            "{order}: {:?}",
            g.gap
        );
        let met = with_cx(|cx| interference(a, b, cx));
        assert!(
            !matches!(met, Ok(Interference::Apart { .. })),
            "{order}: {met:?}"
        );
    }
}
