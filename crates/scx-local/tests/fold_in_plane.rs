// Written for solidcorex. Apache-2.0.
//! Row `PF6936`: the top of the box 2 by 3 by 1, refitted as a bicubic of one span, with its
//! inner control point `(2/3, 1, 1)` moved by `-s` in the top's own plane. The top folds over
//! `x = 0` from `s = 1.5` on (`scx-make`'s `face_folds` has the closed form), by 1.1e-7 at
//! 1.501 and 1.1e-5 at 1.51; the full check names it once that is past the zone.

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_check::{Finding, Scope, Undecided};
use scx_local::{face_net, move_face_cvs, rebuild_face};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

#[test]
fn a_box_top_that_folds_in_its_plane_is_found() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&frame, [2.0, 3.0, 1.0].map(Length::from_mm), cx).unwrap();
    let top = block.faces.top;
    let body = rebuild_face(&block.body, top, (3, 3), (1, 1), 1e-6, cx)
        .unwrap()
        .done
        .body;
    let net = face_net(&body, top, cx).unwrap().surface.clone();
    let points = net.points();
    let inner = (0..points.nrows())
        .flat_map(|i| (0..points.ncols()).map(move |j| (i, j)))
        .find(|&(i, j)| {
            points
                .get(i, j)
                .is_some_and(|p| (p[0] - 2.0 / 3.0).abs() < 1e-8 && (p[1] - 1.0).abs() < 1e-8)
        })
        .unwrap();
    for (s, folded) in [
        (1.0, false),
        (1.49, false),
        (1.5, false),
        (1.501, false),
        (1.51, true),
        (1.6, true),
        (2.0, true),
        (4.67, true),
    ] {
        let moved = move_face_cvs(&body, top, &[(inner, [2.0 / 3.0 - s, 1.0, 1.0])], cx).unwrap();
        let found = scx_check::check(&moved.body, cx, Scope::Full).unwrap();
        let folds = |f: &Finding| matches!(f, Finding::FaceFolds { face, .. } if *face == top);
        assert_eq!(
            found.list.iter().any(folds),
            folded,
            "s {s}: {:?}",
            found.list
        );
        // the top is refitted, flat to rounding: the net's own flag is kept there too (`PF7028`)
        let flagged = |f: &Finding| matches!(f, Finding::SurfaceFlaw { face, flaw: scx_surface::Flaw::Folds, .. } if *face == top);
        assert_eq!(
            found.list.iter().any(flagged),
            folded,
            "s {s}: {:?}",
            found.list
        );
        let open = |u: &Undecided| matches!(u, Undecided::FaceFolds { .. });
        assert!(
            !found.undecided.iter().any(open),
            "s {s}: {:?}",
            found.undecided
        );
        if !folded {
            assert!(
                found.is_clean(),
                "s {s}: {:?} {:?}",
                found.list,
                found.undecided
            );
        }
    }
}
