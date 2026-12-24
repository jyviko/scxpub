// Written for solidcorex. Apache-2.0.
//! A second blend on the arc where a round ends (#393, #395): what is read as one, and
//! what stays as it was drawn.
use super::bar::in_both;
use super::*;
use scx_blend::Chamfer;
use scx_boolean::{BooleanOp, boolean};
use scx_offset::{OffsetError, OffsetUnsupported};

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

fn shared(b: &Brep, f: FaceId, g: FaceId) -> EdgeId {
    let mut all = b
        .edges()
        .filter(|e| e.fins().any(|n| n.face == f) && e.fins().any(|n| n.face == g));
    let e = all.next().unwrap().id();
    assert!(all.next().is_none());
    e
}

/// One edge blended: the body, its new face and where `ids` went.
fn put<const N: usize>(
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
