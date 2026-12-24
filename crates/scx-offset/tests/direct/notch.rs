// Written for solidcorex. Apache-2.0.
//! A second blend on the arc where a round ends (#393, #395): what is read as one, and
//! what stays as it was drawn.
use super::bar::in_both;
use super::*;
use scx_blend::Chamfer;
use scx_boolean::{BooleanOp, boolean};
use scx_offset::{BlendWhy, OffsetError, OffsetUnsupported};

/// A corner along Z at the origin less a unit round about (-1, -1): the round opens to a cone
/// of 45 degrees over the last `d` below `top`, as wide there as `1 + d`.
fn corner(bottom: f64, top: f64, d: f64, cx: &mut Cx<'_>) -> Brep {
    let stock = [mm(2.), mm(2.), mm(top - bottom + 2.)];
    let stock = scx_make::block(&frame(-1., -1., bottom - 1.), stock, cx)
        .unwrap()
        .body;
    let height = mm(top - bottom + 4.);
    let bar = scx_make::cylinder(&frame(-1., -1., bottom - 2.), mm(1.), height, cx)
        .unwrap()
        .body;
    let at = frame(-1., -1., top - d - 0.5);
    let cone = scx_make::cone(&at, [mm(0.5), mm(2.5 + d)], mm(d + 2.), cx)
        .unwrap()
        .body;
    let left = boolean(&stock, &bar, BooleanOp::Subtract, cx).unwrap().body;
    boolean(&left, &cone, BooleanOp::Subtract, cx).unwrap().body
}

fn plane(b: &Brep, normal: Vec3, at: Point3) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if {
                let n = p.frame().z().as_vec();
                n.dot(normal).abs() > 0.99 && (at - p.frame().origin()).dot(n).abs() < 1e-7
            })
        })
        .unwrap()
        .id()
}

/// A cone drawn at the end of a round has the radii, the slope and the two hyperbolas of a
/// chamfer, but faces the other way. Read as one it came back as a chamfer, a body nobody drew.
#[test]
fn a_flare_or_an_undercut_at_the_end_of_a_round_is_no_chamfer() {
    in_both(|cx| {
        let block = scx_make::block(&frame(-10., -10., 0.), [mm(10.); 3], cx)
            .unwrap()
            .body;
        let piece = corner(0., 10., 0.3, cx);
        let flare = boolean(&block, &piece, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let block = scx_make::block(&frame(-10., -10., 0.), [mm(20.); 3], cx)
            .unwrap()
            .body;
        let tool = scx_make::block(&frame(-30., -30., -5.), [mm(30.), mm(30.), mm(15.)], cx)
            .unwrap()
            .body;
        let piece = corner(-6., 10., 0.3, cx);
        let tool = boolean(&tool, &piece, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let undercut = boolean(&block, &tool, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        for (name, b) in [("flare", flare), ("undercut", undercut)] {
            valid(&b, cx);
            let side = plane(&b, Vec3::X, Point3::new(0., 0., 5.));
            for d in [0.1, -0.1] {
                let made = direct::move_faces(&b, &[side], Motion::Offset(mm(d)), cx);
                // It may be built one day, with its cone. It may not be another body.
                assert!(
                    matches!(made, Err(OffsetError::Local(_))),
                    "{name} {d}: {:?}",
                    made.map(|m| valid(&m.body, cx))
                );
            }
        }
    });
}

pub(super) fn shared(b: &Brep, f: FaceId, g: FaceId) -> EdgeId {
    let mut all = b
        .edges()
        .filter(|e| e.fins().any(|n| n.face == f) && e.fins().any(|n| n.face == g));
    let e = all.next().unwrap().id();
    assert!(all.next().is_none());
    e
}

/// One edge blended: the body, its new face and where `ids` went.
pub(super) fn put<const N: usize>(
    b: &Brep,
    edge: EdgeId,
    (size, section): (Size, Section),
    ids: [FaceId; N],
    cx: &mut Cx<'_>,
) -> (Brep, FaceId, [FaceId; N]) {
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    let made = scx_blend::blend(b, &[ask], cx).unwrap();
    let face = made.made.first().unwrap().face();
    let ids = ids.map(|f| *made.done.changes.faces.kept(f).first().unwrap());
    (made.done.body, face, ids)
}

/// On an end square to it, a second blend is stored as a plain cone or torus. Both are read,
/// and the sharp faces they stand on may move either way and back. The blends keep their
/// sizes, so a face of area `a` moved by `d` adds `a d`: 336 for the L-shaped bottom of the
/// notched block, 240 for the floor of the step.
#[test]
fn a_bevel_or_a_round_on_a_square_end_follows_its_round() {
    in_both(|cx| {
        let cube = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
            .unwrap()
            .body;
        for (at, floor, area) in [
            (frame(12., 12., -2.), Point3::new(1., 1., 0.), 336.),
            (frame(-5., 8., 8.), Point3::new(1., 9., 8.), 240.),
        ] {
            let tool = scx_make::block(&at, [mm(35.); 3], cx).unwrap().body;
            let stock = boolean(&cube, &tool, BooleanOp::Subtract, cx).unwrap().body;
            let step = floor.z > 0.;
            let side = if step { 8. } else { 12. };
            let end = if step { 0. } else { 12. };
            let ids = [
                plane(&stock, Vec3::Z, floor),
                plane(&stock, Vec3::Y, Point3::new(15., side, 15.)),
                plane(&stock, Vec3::X, Point3::new(end, 15., 15.)),
            ];
            let edge = shared(&stock, ids[0], ids[1]);
            let first = (Size::Radius(mm(1.)), Section::Circle);
            let (rounded, round, ids) = put(&stock, edge, first, ids, cx);
            let arc = shared(&rounded, round, ids[2]);
            for second in [
                (Size::Chamfer(Chamfer::Equal(mm(0.4))), Section::Chord),
                (Size::Radius(mm(0.4)), Section::Circle),
            ] {
                let bevel = second.1 == Section::Chord;
                let (b, patch, [round, floor, ..]) =
                    put(&rounded, arc, second, [round, ids[0], ids[1], ids[2]], cx);
                let is_plain = |b: &Brep, f: FaceId| match b.face(f).unwrap().surface() {
                    Surface::Cone(_) => bevel,
                    Surface::Torus(_) => !bevel,
                    _ => false,
                };
                assert!(is_plain(&b, patch));
                let before = valid(&b, cx);
                for d in [0.25, -0.5] {
                    let out = direct::move_faces(&b, &[floor], Motion::Offset(mm(d)), cx).unwrap();
                    no_tool(&out.changes);
                    assert!((valid(&out.body, cx) - before - area * d).abs() < 1e-6);
                    assert_eq!(out.body.faces().len(), b.faces().len());
                    assert_eq!(out.body.edges().len(), b.edges().len());
                    assert_eq!(out.changes.faces.kept(round).len(), 1);
                    let new = out.changes.faces.kept(patch);
                    assert!(new.len() == 1 && is_plain(&out.body, new[0]));
                    let floor = out.changes.faces.kept(floor);
                    let back =
                        direct::move_faces(&out.body, &floor, Motion::Offset(mm(-d)), cx).unwrap();
                    assert!((valid(&back.body, cx) - before).abs() < 1e-6);
                }
            }
        }
    });
}

/// A third blend, on the edge where the second meets the wall, stands on a face that comes off
/// before it. Its move is refused, naming a blend. No body comes back.
#[test]
fn a_third_blend_on_the_second_is_refused_by_name() {
    in_both(|cx| {
        let cube = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
            .unwrap()
            .body;
        let tool = scx_make::block(&frame(12., 12., -2.), [mm(35.); 3], cx)
            .unwrap()
            .body;
        let stock = boolean(&cube, &tool, BooleanOp::Subtract, cx).unwrap().body;
        let ids = [
            plane(&stock, Vec3::Z, Point3::new(1., 1., 0.)),
            plane(&stock, Vec3::Y, Point3::new(15., 12., 15.)),
            plane(&stock, Vec3::X, Point3::new(12., 15., 15.)),
        ];
        let edge = shared(&stock, ids[0], ids[1]);
        let first = (Size::Radius(mm(1.)), Section::Circle);
        let (b, round, ids) = put(&stock, edge, first, ids, cx);
        let second = (Size::Radius(mm(0.4)), Section::Circle);
        let (b, patch, ids) = put(&b, shared(&b, round, ids[2]), second, ids, cx);
        let third = (Size::Chamfer(Chamfer::Equal(mm(0.05))), Section::Chord);
        let (b, _, ids) = put(&b, shared(&b, patch, ids[1]), third, ids, cx);
        valid(&b, cx);
        for pick in [ids[0], ids[1]] {
            let made = direct::move_faces(&b, &[pick], Motion::Offset(mm(0.1)), cx);
            assert!(
                matches!(
                    made,
                    Err(OffsetError::Unsupported(OffsetUnsupported::Blend { .. }))
                ),
                "{:?}",
                made.map(|m| valid(&m.body, cx))
            );
        }
    });
}

/// A step whose round has a second round at each of its square ends, one of them with a third
/// blend on it. That one can't be read, whichever end it is and whichever the round lists first.
#[test]
fn a_third_blend_is_seen_at_either_end_of_a_round() {
    in_both(|cx| {
        let cube = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
            .unwrap()
            .body;
        let tool = scx_make::block(&frame(-5., 8., 8.), [mm(35.); 3], cx)
            .unwrap()
            .body;
        let stock = boolean(&cube, &tool, BooleanOp::Subtract, cx).unwrap().body;
        let ids = [
            plane(&stock, Vec3::Z, Point3::new(1., 9., 8.)),
            plane(&stock, Vec3::Y, Point3::new(1., 8., 9.)),
            plane(&stock, Vec3::X, Point3::new(0., 1., 1.)),
            plane(&stock, Vec3::X, Point3::new(20., 1., 1.)),
        ];
        let first = (Size::Radius(mm(1.)), Section::Circle);
        let edge = shared(&stock, ids[0], ids[1]);
        let (b, round, ids) = put(&stock, edge, first, ids, cx);
        let second = || (Size::Radius(mm(0.4)), Section::Circle);
        let edge = shared(&b, round, ids[2]);
        let (b, near, [round, floor, wall, _, cap]) = put(
            &b,
            edge,
            second(),
            [round, ids[0], ids[1], ids[2], ids[3]],
            cx,
        );
        let edge = shared(&b, round, cap);
        let (b, far, [near, round, floor, wall]) =
            put(&b, edge, second(), [near, round, floor, wall], cx);
        // With both ends readable the floor moves.
        let before = valid(&b, cx);
        let made = direct::move_faces(&b, &[floor], Motion::Offset(mm(0.1)), cx).unwrap();
        assert!((valid(&made.body, cx) - before - 24.).abs() < 1e-6);
        let third = || (Size::Chamfer(Chamfer::Equal(mm(0.05))), Section::Chord);
        let mut unread_first = Vec::new();
        for spoiled in [near, far] {
            let edge = shared(&b, spoiled, wall);
            let (b, _, [unread, other, round, floor, wall]) = put(
                &b,
                edge,
                third(),
                [
                    spoiled,
                    if spoiled == near { far } else { near },
                    round,
                    floor,
                    wall,
                ],
                cx,
            );
            valid(&b, cx);
            let at = |id| {
                let mut uses = b.face(round).unwrap().uses();
                uses.position(|u| u.edge().fins().any(|n| n.face == id))
                    .unwrap()
            };
            unread_first.push(at(unread) < at(other));
            for pick in [floor, wall] {
                let made = direct::move_faces(&b, &[pick], Motion::Offset(mm(0.1)), cx);
                assert!(
                    matches!(
                        made,
                        Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                            face,
                            why: BlendWhy::Chain,
                        })) if face == unread
                    ),
                    "{:?}",
                    made.map(|m| valid(&m.body, cx))
                );
            }
        }
        assert_ne!(unread_first[0], unread_first[1]);
    });
}

/// Three layers follow (`nested`): a chamfer, a round that stands on it, a chamfer that stops on
/// the round. One more chamfer, on the far end of the last, is a fourth, and it is named.
#[test]
fn a_chamfer_on_a_third_layer_is_refused_by_name() {
    in_both(|cx| {
        let cube = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
            .unwrap()
            .body;
        let ids = [
            plane(&cube, Vec3::X, Point3::ORIGIN),
            plane(&cube, Vec3::Y, Point3::ORIGIN),
            plane(&cube, Vec3::Z, Point3::new(0., 0., 20.)),
            plane(&cube, Vec3::X, Point3::new(20., 0., 0.)),
        ];
        let bevel = |d| (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord);
        let edge = shared(&cube, ids[0], ids[2]);
        let (b, front, [x, y, top, far]) = put(&cube, edge, bevel(4.), ids, cx);
        let round = (Size::Radius(mm(1.)), Section::Circle);
        let edge = shared(&b, y, front);
        let (b, _, ids) = put(&b, edge, round, [x, y, top, far, front], cx);
        let edge = shared(&b, ids[1], ids[2]);
        let (b, last, [x, y, top, far, front]) = put(&b, edge, bevel(2.), ids, cx);
        let edge = shared(&b, last, far);
        let ids = [x, y, top, far, front, last];
        let (b, fourth, [x, y, top, far, front, last]) = put(&b, edge, bevel(0.2), ids, cx);
        valid(&b, cx);
        for named in [[front, last, fourth], [fourth, last, front]] {
            let made = direct::prepare_with_chamfers(&b, &[x, y, top, far], &named, cx)
                .and_then(|p| p.apply(Motion::Translate(Vec3::new(0.1, 0.1, 0.05)), cx));
            assert!(
                matches!(
                    made,
                    Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                        face,
                        why: BlendWhy::Chain,
                    })) if face == fourth
                ),
                "{:?}",
                made.map(|m| valid(&m.body, cx))
            );
        }
    });
}

/// A named chamfer between two rounds of its own size. At each end its rail meets the round's,
/// and it can't be taken off without them. The wall under it has the section 20 x 20 less two
/// corners of 4: 384 for each unit it moves.
#[test]
fn a_chamfer_between_two_rounds_of_its_size_follows_the_wall() {
    in_both(|cx| {
        let upside = Frame::new(Point3::new(0., 0., 0.), -Vec3::Z, Vec3::Y).unwrap();
        for at in [Frame::WORLD, upside] {
            let block = scx_make::block(&at, [mm(20.); 3], cx).unwrap().body;
            let (x, y, z) = (at.x().as_vec(), at.y().as_vec(), at.z().as_vec());
            let ids = [
                plane(&block, x, Point3::ORIGIN),
                plane(&block, x, Point3::ORIGIN + x * 20.),
                plane(&block, z, Point3::ORIGIN + z * 20.),
                plane(&block, y, Point3::ORIGIN),
            ];
            let bevel = |d| (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord);
            let round = || (Size::Radius(mm(1.)), Section::Circle);
            let edge = shared(&block, ids[0], ids[2]);
            let (b, near, ids) = put(&block, edge, bevel(4.), ids, cx);
            let edge = shared(&b, near, ids[3]);
            let (b, _, ids) = put(&b, edge, round(), ids, cx);
            let edge = shared(&b, ids[1], ids[2]);
            let (b, far, ids) = put(&b, edge, bevel(4.), ids, cx);
            let edge = shared(&b, far, ids[3]);
            let (b, _, ids) = put(&b, edge, round(), ids, cx);
            let edge = shared(&b, ids[3], ids[2]);
            let (b, last, [.., wall]) = put(&b, edge, bevel(1.), ids, cx);
            let before = valid(&b, cx);
            for d in [-0.1, 0.45] {
                let go = |b: &Brep, wall, named, d: f64, cx: &mut Cx<'_>| {
                    let plan = direct::prepare_with_chamfers(b, &[wall], &[named], cx).unwrap();
                    plan.apply(Motion::Translate(y * d), cx).unwrap()
                };
                let made = go(&b, wall, last, d, cx);
                no_tool(&made.changes);
                assert!((valid(&made.body, cx) - before + 384. * d).abs() < 1e-6);
                assert_eq!(made.body.faces().len(), b.faces().len());
                assert_eq!(made.body.edges().len(), b.edges().len());
                let [wall, last] = [wall, last].map(|f| {
                    let now = made.changes.faces.kept(f);
                    assert_eq!(now.len(), 1);
                    now[0]
                });
                let back = go(&made.body, wall, last, -d, cx);
                assert!((valid(&back.body, cx) - before).abs() < 1e-6);
            }
        }
    });
}
