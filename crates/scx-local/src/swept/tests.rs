// Written for solidcorex. Apache-2.0.
//! The space made again to the plane asked for, where its walls carry a landing to a gap that
//! may be none or a whole zone ([`super::space`]).

use super::*;
use scx_brep::op::PlainCx;
use scx_planar::Segment;

/// A tilt, 2^-51, that is parallel to rounding.
const TILT: f64 = 2.0 * f64::EPSILON;

/// The block 60 x 50 x 65 on z = 0 with a pocket down to z 50 whose walls at x 17 and 31 run
/// apart by 0.25 a height downward: they reach x 4.5 and 43.5 at the underside. With it the
/// pocket's floor and the block's underside.
fn pocketed(cx: &mut Cx<'_>) -> (Brep, FaceId, Surface) {
    let v = |x, y, z| Vec3::new(x, y, z);
    let stock = scx_make::block(&Frame::WORLD, [60.0, 50.0, 65.0].map(Length::from_mm), cx)
        .unwrap()
        .body;
    let at = Frame::new(
        Point3::new(0.0, 30.0, 0.0),
        v(0.0, -1.0, 0.0),
        v(1.0, 0.0, 0.0),
    )
    .unwrap();
    let at_corner = [[17.0, 50.0], [31.0, 50.0], [26.0, 70.0], [22.0, 70.0]];
    let sides = (0..4)
        .map(|i| {
            let [a, b] = [at_corner[i], at_corner[(i + 1) % 4]];
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let tool = scx_make::extrude(&region, &at, span, cx).unwrap().body;
    let body = scx_boolean::boolean(&stock, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let level = |z: f64| {
        let mut hit = body.faces().filter(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - z).abs() < 1e-9)
        });
        let one = hit.next().unwrap();
        assert!(hit.next().is_none());
        (one.id(), one.surface().clone())
    };
    let (floor, under) = (level(50.0).0, level(0.0).1);
    (body, floor, under)
}

/// The plane at the height `mid + rise (x - 24)`.
fn sloped(mid: f64, rise: f64) -> Surface {
    let at = Frame::new(
        Point3::new(24.0, 25.0, mid),
        Vec3::new(-rise, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Surface::Plane(Plane::new(at))
}

/// t2 1226C: over the floor (x 17 to 31) the gap to the underside is a web, and at the wall's
/// foot (x 43.5) it is a zone and more, or less than nothing. The space then ends on the plane
/// asked for, with no web, as if it had not been told of the landing, and what the first try
/// cost is counted too. A gap that is a web all over is landed on.
#[test]
fn a_space_its_walls_carry_past_a_web_is_made_to_the_plane_asked_for() {
    let doc = scx_brep::Document::default();
    let zone = doc.resolution().zone().mm();
    for (mid, rise, lands) in [
        (zone - 12.0 * TILT, TILT, false),
        (12.0 * TILT, -TILT, false),
        (0.5 * zone, TILT, true),
    ] {
        let mut own = PlainCx::new();
        let mut cx = own.cx(&doc);
        let (body, floor, under) = pocketed(&mut cx);
        let to = sloped(mid, rise);
        let (Surface::Plane(q), Surface::Plane(past)) = (&to, &under) else {
            panic!()
        };
        // Over the floor alone it is a web.
        let down = Vec3::new(0.0, 0.0, -1.0);
        let own_box = body.face(floor).unwrap().bounding_box().unwrap();
        let most = gaps(own_box, q.frame(), past.frame(), down);
        assert!(is_web(&most, zone), "{most:?}");
        let most = most.iter().fold(0.0_f64, |a, h| a.max(h.hi));

        let mut made = |land: Option<&Landing>| {
            let since = cx.scratch.unreported();
            let s = space(&body, floor, &to, land, &mut cx).unwrap().unwrap();
            (s, cx.scratch.take_unreported(since))
        };
        let (plain, once) = made(None);
        let (s, work) = made(Some(&(under.clone(), most)));
        assert!(!s.add && plain.web.is_none());
        assert_eq!(s.web.is_some(), lands, "{mid}");
        assert!(once > 0);
        let cap = |s: &Space| {
            let b = s.body.bounding_box().unwrap();
            let floor_of = s.body.faces().filter(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().z.abs() > 0.5 && p.frame().origin().z < 25.0)
            });
            let at: Vec<f64> = floor_of
                .map(|f| match f.surface() {
                    Surface::Plane(p) => p.frame().origin().z,
                    _ => f64::NAN,
                })
                .collect();
            assert_eq!(at.len(), 1);
            (at[0], b.max().x - b.min().x)
        };
        let ((z, wide), (z0, wide0)) = (cap(&s), cap(&plain));
        // The rounding of the 50 the space is long.
        assert!((z0 - mid).abs() < 1e-13, "{z0} for {mid}");
        assert!((wide0 - 39.0).abs() < 4.0 * zone, "{wide0}");
        if lands {
            assert!(z.abs() < 1e-13, "{z}");
        } else {
            assert_eq!((z, wide), (z0, wide0));
            // The space to the landing, thrown away, and the one kept.
            assert!(work >= 2 * once, "{work} of {once}");
        }
    }
}

/// The block 200 x 50 x 400 on z = 0 with a pocket 10 along y, 14 wide at its floor on z 350, whose
/// walls run apart by `lean` a height downward. The underside is the plane `under` where given.
fn deep_pocket(lean: f64, under: Option<Surface>, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let stock = scx_make::block(&Frame::WORLD, [200.0, 50.0, 400.0].map(Length::from_mm), cx)
        .unwrap()
        .body;
    let at = Frame::new(
        Point3::new(100.0, 30.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let top = 7.0 - 60.0 * lean;
    let corners = [[-7.0, 350.0], [7.0, 350.0], [top, 410.0], [-top, 410.0]];
    let sides = (0..4)
        .map(|i| {
            let [a, b] = [corners[i], corners[(i + 1) % 4]];
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    let tool = scx_make::extrude(&region, &at, span, cx).unwrap().body;
    let mut body = scx_boolean::boolean(&stock, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let level = |body: &Brep, z: f64| {
        body.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - z).abs() < 1e-9)
            })
            .unwrap()
            .id()
    };
    if let Some(under) = under {
        let old = level(&body, 0.0);
        body = replace_faces(&body, &[(old, under)], cx).unwrap().body;
    }
    let floor = level(&body, 350.0);
    (body, floor)
}

/// t2 1242N: the space is made longer along its end's own normal, outward, however the end leans
/// against the way and whichever side its normal is given on. At a slope of 5 a step along the
/// way buys a fifth of itself.
#[test]
fn a_space_with_a_turned_end_is_longer_by_the_whole_step_along_the_ends_normal() {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let mut cx = own.cx(&doc);
    let (body, floor) = deep_pocket(0.05, None, &mut cx);
    for flip in [1.0, -1.0] {
        let n = Vec3::new(5.0, 0.0, 1.0) * flip;
        let at = Frame::new(Point3::new(100.0, 25.0, 250.0), n, Vec3::new(0.0, 1.0, 0.0)).unwrap();
        let s = space(&body, floor, &Surface::Plane(Plane::new(at)), None, &mut cx)
            .unwrap()
            .unwrap();
        let by = 1e-3;
        let long = longer(&s, by, &mut cx).unwrap().unwrap();
        // The corners of the end on one wall, by the distance past the plane asked for.
        let out = Vec3::new(-5.0, 0.0, -1.0) * (1.0 / 26.0_f64.sqrt());
        let past = |b: &Brep| {
            let of = b.face(s.cap).unwrap();
            of.uses()
                .map(|u| (u.start().point() - Point3::new(100.0, 25.0, 250.0)).dot(out))
                .collect::<Vec<_>>()
        };
        let (was, is) = (past(&s.body), past(&long));
        assert_eq!((was.len(), is.len()), (4, 4));
        assert!(was.iter().all(|h| h.abs() < 1e-10), "{flip}: {was:?}");
        assert!(is.iter().all(|h| (h - by).abs() < 1e-10), "{flip}: {is:?}");
    }
}

/// t2 1242N: the underside falls away from the end by 1e-6 a length, three reaches off at the
/// edge of the floor and one at the foot of a wall 20 farther out. The film's bound holds the gap
/// over all of the end, though over the floor itself the two are nowhere one place.
#[test]
fn a_film_is_bounded_where_the_walls_carry_the_space_to_it() {
    let doc = scx_brep::Document::default();
    let zone = doc.resolution().zone().mm();
    let mut own = PlainCx::new();
    let mut cx = own.cx(&doc);
    // The walls stand 7 off the middle at the floor and 27 off it at the underside.
    let (lean, rise) = (20.0 / 350.0, 1e-6);
    let mid = -3.0 * zone - 7.0 * rise;
    let at = Frame::new(
        Point3::new(100.0, 25.0, mid),
        Vec3::new(-rise, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let under = Surface::Plane(Plane::new(at));
    let (body, floor) = deep_pocket(lean, Some(under), &mut cx);
    let to = Surface::Plane(Plane::new(Frame::WORLD));
    let s = space(&body, floor, &to, None, &mut cx).unwrap().unwrap();
    let wide = {
        let b = s.body.bounding_box().unwrap();
        b.max().x - b.min().x
    };
    assert!((wide - 54.0).abs() < 1e-4, "{wide}");
    let bound = film_bound(&body, &body, &s, &mut cx).unwrap().unwrap();
    // The gap is `-mid - rise x`, so the space between holds 54 x 10 x -mid, but for the walls'
    // lean, which only adds.
    let between = 54.0 * 10.0 * -mid;
    assert!(bound >= between, "{bound} of {between}");
}
