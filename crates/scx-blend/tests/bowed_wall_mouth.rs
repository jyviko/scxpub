// Written for solidcorex. Apache-2.0.
//! A slot's floor arc and its two uprights rounded on a wall no plane, cylinder or ball holds
//! (row `PF7397`): the prism 20 high over `0 <= x <= 10 - y^2 / 20`, `|y| <= 8`, less a slot 6
//! wide with its floor at 14, its mouth rounded 1. A corner found by a stepped mitre on a net was
//! once off a cylinder's net by 0.081 (row `PF7233`); here each corner stands on the wall.
//!
//! **The truth**, with no kernel: the prism less the slot is `2504.066666666666`; the rounds take
//! the parts of slices between the wall's own parallel curves and the uprights' circles,
//! integrated in the plane, which leaves `2496.472102534165` with the floor's corners mitred.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{area, block, cut, edge_at, extrude_xy, mm, vol, with_cx};

/// The wall's `x` at `y`.
fn wall(y: f64) -> f64 {
    10.0 - y * y / 20.0
}

/// The prism less the slot, its bowed wall one cubic net.
fn bowed() -> Brep {
    let p = Point2::new;
    let (a, b, end) = (p(0.0, -8.0), p(0.0, 8.0), wall(8.0));
    // the parabola's end tangents meet at x = 13.2; its cubic's middle points stand two thirds
    // of the way there
    let x = end + (13.2 - end) * 2.0 / 3.0;
    let third = 8.0 / 3.0;
    let outline = vec![
        Segment::line(a, p(end, -8.0)),
        Segment::cubic(p(end, -8.0), p(x, -third), p(x, third), p(end, 8.0)),
        Segment::line(p(end, 8.0), b),
        Segment::line(b, a),
    ];
    let post = extrude_xy(outline, vec![], 0.0, 20.0);
    cut(&post, &block([-1.0, -3.0, 14.0], [40.0, 6.0, 20.0]))
}

#[test]
fn a_slots_mouth_on_a_bowed_wall_is_rounded_as_the_slices_say() {
    let body = bowed();
    let bowed: Vec<_> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .collect();
    assert_eq!(bowed.len(), 1);
    assert!((vol(&body) - 2_504.066_666_666_666).abs() < 1e-8);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let picks = [
        [10.0, 0.0, 14.0],
        [wall(3.0), 3.0, 17.0],
        [wall(3.0), -3.0, 17.0],
    ];
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (form, on, off) in [
            ("made", &body, false),
            ("twin", &twin, false),
            ("nets", &twin, true),
        ] {
            let label = format!("{form}, {proofs:?}");
            let asks = [BlendAsk {
                edges: picks.iter().map(|q| edge_at(on, *q)).collect(),
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            }];
            let doc = Document::default();
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(off);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = blend_with(on, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("{label}: {e}"))
                .done
                .body;
            let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
            assert!(
                report.list.is_empty()
                    && report.undecided.is_empty()
                    && report.class == Class::Solid,
                "{label}: {report:?}"
            );
            assert_eq!(got.faces().count(), 13, "{label}");
            let approx = got.resolution().approx().mm();
            let v = vol(&got);
            assert!(
                (v - 2_496.472_102_534_165).abs() <= area(&got) * approx,
                "{label}: {v}"
            );
            // the rounds' two lower corners at the wall: one on each side, on the wall
            let corners: Vec<_> = got
                .vertices()
                .map(scx_brep::Vertex::point)
                .filter(|q| q.x > 8.7 && q.y.abs() > 4.0 && (q.z - 13.0).abs() < 1e-3)
                .collect();
            assert_eq!(corners.len(), 2, "{label}: {corners:?}");
            for q in corners {
                assert!((q.x - wall(q.y)).abs() <= approx, "{label}: {q:?}");
            }
        }
    }
}
