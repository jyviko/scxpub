// Written for solidcorex. Apache-2.0.
//! The faces an offset uses up where a strip comes off or the winding rule builds it (row
//! `PF7500`, Brett's D128):
//! tapered blocks whose walls lean in 1 in 2, so a block `w` wide closes `w` up, and every
//! place, distance and volume below is worked out by hand from that.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Ended, Mm, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The profile of points (across, up) extruded `depth` from the frame at `from` along `to`.
fn prism(pts: &[[f64; 2]], from: Point3, to: Vec3, across: Vec3, depth: f64) -> Brep {
    let area: f64 = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum();
    let mut pts: Vec<Point2> = pts.iter().map(|&[x, y]| Point2::new(x, y)).collect();
    if area < 0.0 {
        pts.reverse();
    }
    let outer = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let region = Region::new(outer, vec![], Document::default().resolution()).unwrap();
    let at = Frame::new(from, to, across).unwrap();
    with_cx(|cx| scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(depth)), cx))
        .unwrap()
        .body
}

/// The tapered block on the z axis, `2 a` by `2 b` at height `foot`, 6 high to its small end,
/// up or (`up` = -1) down.
fn tapered(a: f64, b: f64, foot: f64, up: f64) -> Brep {
    let side = |w: f64| {
        let end = foot + 6.0 * up;
        [[-w, foot], [w, foot], [w - 3.0, end], [3.0 - w, end]]
    };
    let along_y = prism(
        &side(a),
        Point3::new(0.0, b + 1.0, 0.0),
        -Vec3::Y,
        Vec3::X,
        2.0 * b + 2.0,
    );
    let along_x = prism(
        &side(b),
        Point3::new(-a - 1.0, 0.0, 0.0),
        Vec3::X,
        Vec3::Y,
        2.0 * a + 2.0,
    );
    op(&along_y, &along_x, BooleanOp::Intersect)
}

/// The box between two corners.
fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let [x0, y0, z0] = lo;
    let [x1, y1, z1] = hi;
    let foot = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    prism(&foot, Point3::new(0.0, 0.0, z0), Vec3::Z, Vec3::X, z1 - z0)
}

/// The one level face of `b` at height `h`.
fn level(b: &Brep, h: f64) -> FaceId {
    let mut on = b.faces().filter(|f| {
        let e = f.bounding_box().unwrap();
        e.min().z > h - 0.1 && e.max().z < h + 0.1
    });
    let f = on.next().unwrap().id();
    assert!(on.next().is_none());
    f
}

/// The four leaning sides of [`tapered`] alone, first the one toward +x.
fn sides(b: &Brep) -> Vec<FaceId> {
    let mut on: Vec<(f64, FaceId)> = b
        .faces()
        .filter_map(|f| {
            let e = f.bounding_box().unwrap();
            (e.max().z - e.min().z > 1.0).then(|| (-e.min().x, f.id()))
        })
        .collect();
    on.sort_by(|p, q| p.0.total_cmp(&q.0));
    on.into_iter().map(|(_, f)| f).collect()
}

/// `b` with `faces` offset by `d`: the sound solid of volume `want`, and what it warns.
fn moved(b: &Brep, asks: &[(FaceId, f64)], want: f64) -> (Brep, Vec<Warning>) {
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    let done = with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).unwrap();
    let got = volume(
        &done.body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() < 1e-8 * want, "{got} is not {want}");
    let class = with_cx(|cx| {
        scx_check::check(&done.body, cx, Scope::Import)
            .unwrap()
            .class
    });
    assert_eq!(class, Class::Solid);
    assert_eq!(done.report.closed, []);
    (done.body, done.report.warnings)
}

fn close(got: [Mm; 3], want: [f64; 3]) {
    for (g, w) in got.iter().zip(want) {
        assert!((g.mm() - w).abs() < 1e-9, "{got:?} is not {want:?}");
    }
}

/// `warnings` are the one that `face` alone was used up, at `at`, `after` along the move, the
/// body standing `clear` off its plane.
fn used_up(warnings: &[Warning], face: FaceId, at: [f64; 3], after: f64, clear: f64) {
    let [w] = warnings else {
        panic!("{warnings:?}")
    };
    let WarningKind::FaceUsedUp {
        at: got,
        after: Some(a),
        clear: Some(c),
        others: 0,
    } = w.kind
    else {
        panic!("{w:?}")
    };
    assert_eq!(w.entity, Entity::Face(face));
    close(got, at);
    assert!((a.mm() - after).abs() < 1e-9, "{w:?}");
    assert!((c.mm() - clear).abs() < 1e-9, "{w:?}");
}

/// `warnings` are the one that the end asked of `face` is not reached: the walls meet at `at`,
/// `reached` of `asked` along, and the vertex named is at `vertex`.
fn short(
    (body, warnings): &(Brep, Vec<Warning>),
    face: FaceId,
    (at, vertex): ([f64; 3], [f64; 3]),
    (reached, asked): (Option<f64>, f64),
    what: Ended,
) {
    let [w] = &warnings[..] else {
        panic!("{warnings:?}")
    };
    let WarningKind::EndedShort {
        at: got,
        reached: r,
        asked: a,
        lost,
        what: kind,
    } = w.kind
    else {
        panic!("{w:?}")
    };
    close(got, at);
    let Entity::Vertex(v) = w.entity else {
        panic!("{w:?}")
    };
    let p = body.vertex(v).unwrap().point();
    close([p.x, p.y, p.z].map(Mm::new), vertex);
    assert_eq!(r.is_some(), reached.is_some(), "{w:?}");
    if let (Some(r), Some(want)) = (r, reached) {
        assert!((r.mm() - want).abs() < 1e-9, "{w:?}");
    }
    assert!((a.mm() - asked).abs() < 1e-12, "{w:?}");
    assert_eq!((lost, kind), (Some(face), what));
}

const PYRAMID: f64 = 1000.0 / 3.0;

/// 10 x 10 at its foot, 6 high, the walls meeting at 10. The top up 2 is still there, 2 wide
/// at 8; up 4 it is used up exactly; up 10 the part ends 6 short.
#[test]
fn a_top_pushed_to_its_point_is_used_up_and_past_it_ends_short() {
    let b = tapered(5.0, 5.0, 0.0, 1.0);
    let top = level(&b, 6.0);
    assert_eq!(moved(&b, &[(top, 2.0)], PYRAMID * 0.992).1, []);
    let apex = [0.0, 0.0, 10.0];
    let (_, exact) = moved(&b, &[(top, 4.0)], PYRAMID);
    used_up(&exact, top, apex, 4.0, 0.0);
    let past = moved(&b, &[(top, 10.0)], PYRAMID);
    short(&past, top, (apex, apex), (Some(4.0), 10.0), Ended::Part);
}

/// 14 x 10 at its foot the walls meet along a ridge 4 long: shown on its middle, the vertex
/// one of its ends.
#[test]
fn a_top_pushed_past_a_ridge_ends_short_on_the_middle_of_it() {
    let b = tapered(7.0, 5.0, 0.0, 1.0);
    let top = level(&b, 6.0);
    // sections (14 - z)(10 - z) over 10
    let want = 1400.0 - 24.0 * 50.0 + 1000.0 / 3.0;
    let past = moved(&b, &[(top, 10.0)], want);
    let p = {
        let Entity::Vertex(v) = past.1.first().unwrap().entity else {
            panic!("{:?}", past.1)
        };
        past.0.vertex(v).unwrap().point()
    };
    assert!((p.x.abs() - 2.0).abs() < 1e-9, "{p:?}");
    let end = [2.0f64.copysign(p.x), 0.0, 10.0];
    short(
        &past,
        top,
        ([0.0, 0.0, 10.0], end),
        (Some(4.0), 10.0),
        Ended::Part,
    );
}

/// A wall offset in by `d` is `d sqrt 5 / 2` in at any height. The top, 4 wide, is not asked
/// of: it is used up on the way, and the part ends lower than it stood.
#[test]
fn walls_pushed_in_use_up_the_top_between_them() {
    let b = tapered(5.0, 5.0, 0.0, 1.0);
    let (top, walls) = (level(&b, 6.0), sides(&b));
    let root = 5f64.sqrt();
    // all four in 2.5: the foot is 10 - 2.5 root wide, and that is the height
    let h = 10.0 - 2.5 * root;
    let asks: Vec<_> = walls.iter().map(|&f| (f, -2.5)).collect();
    let (_, four) = moved(&b, &asks, h * h * h / 3.0);
    used_up(&four, top, [0.0, 0.0, h], 4.0 / root, 6.0 - h);
    // one in 5: a ridge as high, half its foot in from the wall across
    let wall = *walls.first().unwrap();
    // sections (h - z)(10 - z)
    let want = 5.0 * h * h - h * h * h / 6.0;
    let (_, one) = moved(&b, &[(wall, -5.0)], want);
    used_up(&one, top, [h / 2.0 - 5.0, 0.0, h], 8.0 / root, 6.0 - h);
}

/// The top asked up 1 as the four walls go in 2.5: the part ends 1.590 under where the top
/// began, so no length along the ask is told, and the end is still said to be missed.
#[test]
fn an_end_carried_back_past_where_it_began_has_no_length_reached() {
    let b = tapered(5.0, 5.0, 0.0, 1.0);
    let top = level(&b, 6.0);
    let h = 10.0 - 2.5 * 5f64.sqrt();
    let mut asks: Vec<_> = sides(&b).into_iter().map(|f| (f, -2.5)).collect();
    asks.push((top, 1.0));
    let made = moved(&b, &asks, h * h * h / 3.0);
    let apex = [0.0, 0.0, h];
    short(&made, top, (apex, apex), (None, 1.0), Ended::Part);
}

/// The block on a plate: the point is as far as the boss goes, and nothing stands higher.
#[test]
fn a_boss_pushed_past_its_point_ends_short_on_a_body_that_is_not_convex() {
    let plate = cuboid([-15.0, -15.0, -5.0], [15.0, 15.0, 0.0]);
    let b = op(&plate, &tapered(5.0, 5.0, 0.0, 1.0), BooleanOp::Union);
    let apex = [0.0, 0.0, 10.0];
    let top = level(&b, 6.0);
    let (_, exact) = moved(&b, &[(top, 4.0)], 4500.0 + PYRAMID);
    used_up(&exact, top, apex, 4.0, 0.0);
    let past = moved(&b, &[(top, 10.0)], 4500.0 + PYRAMID);
    short(&past, top, (apex, apex), (Some(4.0), 10.0), Ended::Part);
}
