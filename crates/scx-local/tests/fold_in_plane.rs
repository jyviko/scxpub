// Written for solidcorex. Apache-2.0.
//! Row `PF6936`: the top of the box 2 by 3 by 1, refitted as a bicubic of one span, with its
//! inner control point `(2/3, 1, 1)` moved by `-s` in the top's own plane. The top folds over
//! `x = 0` from `s = 1.5` on (`scx-make`'s `face_folds` has the closed form), by 1.1e-7 at
//! 1.501 and 1.1e-5 at 1.51; the edit is refused by that name once that is past
//! the zone. The same top as a sheet, which no edit refuses, shows what the check says of it.

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_check::{Finding, Scope};
use scx_local::{LocalError, LocalRefusal, NetRefusal, face_net, move_face_cvs, rebuild_face};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::Net;
use scx_surface::Flaw;

#[test]
fn a_box_top_moved_until_it_folds_in_its_plane_is_refused() {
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
        // the top is refitted, flat to rounding: the check names the fold and keeps the net's own
        // flag there too (`PF7028`)
        let mut cvs = points.points().to_vec();
        *cvs.get_mut(inner.0 * points.ncols() + inner.1).unwrap() = [2.0 / 3.0 - s, 1.0, 1.0];
        let cvs = Net::new(points.nrows(), points.ncols(), cvs).unwrap();
        let alone = scx_make::nurbs_sheet(net.with_points(cvs).unwrap(), None, cx).unwrap();
        let said = scx_check::check(&alone.body, cx, Scope::Full).unwrap();
        let named = |f: &Finding| matches!(f, Finding::FaceFolds { .. });
        let flagged = |f: &Finding| {
            matches!(
                f,
                Finding::SurfaceFlaw {
                    flaw: Flaw::Folds,
                    ..
                }
            )
        };
        assert_eq!(
            [
                said.list.iter().any(named),
                said.list.iter().any(flagged),
                said.undecided.is_empty()
            ],
            [folded, folded, true],
            "s {s}: {said:?}"
        );
        let moved = move_face_cvs(&body, top, &[(inner, [2.0 / 3.0 - s, 1.0, 1.0])], cx);
        if folded {
            assert!(
                matches!(
                    moved,
                    Err(LocalError::Refused(LocalRefusal::Net(
                        NetRefusal::FaceFolds { face }
                    ))) if face == top
                ),
                "s {s}: {moved:?}"
            );
            continue;
        }
        let found = scx_check::check(&moved.unwrap().body, cx, Scope::Full).unwrap();
        assert!(
            found.is_clean(),
            "s {s}: {:?} {:?}",
            found.list,
            found.undecided
        );
    }
}
