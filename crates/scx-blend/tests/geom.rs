// Written for solidcorex. Apache-2.0.
//! The blend face geometry against closed forms (row `BL8b`'s truth). A block's edge rounded
//! at `r` is a cylinder of radius `r` about the edge moved `r` into both faces; its rails lie
//! on the faces at distance `r` from that axis, and its end ribs are quarter circles on the
//! end faces. A cylinder's rim rounded at `r` is a torus about the cylinder's axis, its tube
//! of radius `r` on the circle `R - r` at height `h - r`. A slanted end face cuts the
//! cylinder in an ellipse; a tangent line and arc share one section where they join. Every
//! pcurve lifts onto its curve. A round that is no analytic surface (a conic section) is the
//! certified net, its rails on the faces within their bounds. A NURBS support takes
//! the traced rail as its pcurve, within its bound (`BL8n`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, BlendFace, FaceEnd, GeomError, Plan, Rib, Size, faces, plan};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{ExactRound, NetFit, Rho, Section};
use scx_surface::{NetProof, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const TOL: f64 = 1e-4;

/// How far a closed form may stand from its truth: rounding only.
const EXACT: f64 = 1e-9;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block() -> Brep {
    made::block(&frame([0.0; 3]), [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn extrude(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    extrude(segs, h)
}

/// A wall along `y = 0` running on into a quarter cylinder about `(10, 5)`, closed by two
/// lines, `h` high.
fn line_and_arc(h: f64) -> Brep {
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    extrude(segs, h)
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn surface_of(body: &Brep, f: FaceId) -> Surface {
    body.face(f).unwrap().surface().clone()
}

fn plan_with(body: &Brep, edges: Vec<EdgeId>, r: f64, section: Section) -> Plan {
    let mut budget = Budget::new(10_000_000);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section,
    };
    plan(body, &[ask], mm(TOL), &mut budget, &Stop::new()).unwrap()
}

fn faces_of(body: &Brep, plan: &Plan, chain: usize) -> Result<Vec<BlendFace>, GeomError> {
    let mut budget = Budget::new(10_000_000);
    faces(
        body,
        plan,
        chain,
        mm(TOL),
        NetFit::Exact,
        &mut budget,
        &Stop::new(),
    )
}

fn samples(over: Extent1d) -> impl Iterator<Item = f64> {
    (0..=16).map(move |k| over.min() + over.length() * f64::from(k) / 16.0)
}

/// `pc` on `s` lifts onto `c` over `over` within `within`.
fn lifts(s: &Surface, pc: &Curve2, c: &Curve, over: Extent1d, within: f64) {
    for t in samples(over) {
        let d = (s.point(pc.point(t)) - c.point(t)).length();
        assert!(d <= within, "a pcurve lifts {d} from its curve at {t}");
    }
}

/// The distance from `q` to the line through `o` along `d`.
fn off_line(q: Point3, o: Point3, d: Vec3) -> f64 {
    let d = d.normalized().unwrap().as_vec();
    let w = q - o;
    (w - d * w.dot(d)).length()
}

/// The distance from `q` to the circle of radius `rho` about the z axis at height `z`,
/// centred at `(cx, cy)`.
fn off_circle(q: Point3, cx: f64, cy: f64, rho: f64, z: f64) -> f64 {
    let r = fmath::hypot(q.x - cx, q.y - cy);
    fmath::hypot(r - rho, q.z - z)
}

fn rib_of(end: &FaceEnd) -> &Rib {
    match end {
        FaceEnd::Join { rib, .. } | FaceEnd::Cut { rib, .. } => rib,
        _ => panic!("no rib at {end:?}"),
    }
}

fn ends_of(rib: &Rib) -> [Point3; 2] {
    let o = rib.over();
    [rib.curve().point(o.min()), rib.curve().point(o.max())]
}

fn rail_end(f: &BlendFace, j: usize, end: usize) -> Point3 {
    let r = &f.rails()[j];
    let o = r.over();
    r.curve().point(if end == 0 { o.min() } else { o.max() })
}

/// Each end of `rib` is one of the rails' ends at `end`, one each.
fn rib_meets_rails(f: &BlendFace, end: usize, within: f64) {
    let [a, b] = ends_of(rib_of(&f.ends()[end]));
    let [r0, r1] = [rail_end(f, 0, end), rail_end(f, 1, end)];
    let d =
        ((a - r0).length().max((b - r1).length())).min((a - r1).length().max((b - r0).length()));
    assert!(
        d <= within,
        "the rib's ends are {d} from the rails' at end {end}"
    );
}

/// Checks every pcurve of `f` lifts: the rails on the face and on the supports (within the
/// rail's bound), the ribs on the face and on the end faces.
fn check_lifts(body: &Brep, f: &BlendFace, within: f64) {
    for r in f.rails() {
        lifts(f.surface(), r.on_blend(), r.curve(), r.over(), within);
        let gap = r.bound().expect("a certified rail");
        lifts(
            &surface_of(body, r.face()),
            r.on_support(),
            r.curve(),
            r.over(),
            gap + within,
        );
    }
    for end in f.ends() {
        let (rib, face) = match end {
            FaceEnd::Join { rib, .. } => (rib, None),
            FaceEnd::Cut { rib, face, .. } => (rib, Some(*face)),
            _ => continue,
        };
        lifts(f.surface(), rib.on_blend(), rib.curve(), rib.over(), within);
        if let Some(face) = face {
            let on = rib.on_face().expect("a cut's pcurve on its face");
            lifts(&surface_of(body, face), on, rib.curve(), rib.over(), within);
        }
    }
}

#[test]
fn a_block_edge_round_is_a_cylinder_about_the_offset_edge() {
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let plan = plan_with(&body, vec![e], 1.0, Section::Circle);
    let got = faces_of(&body, &plan, 0).unwrap();
    assert_eq!(got.len(), 1);
    let f = &got[0];
    assert_eq!(f.edge(), e);
    assert!(
        matches!(f.exact(), Some(ExactRound::Cylinder(_))),
        "{:?}",
        f.exact()
    );
    assert!(matches!(f.surface(), Surface::Cylinder(_)));
    assert!(f.proof().is_none());
    // the axis: the edge moved 1 into both faces, y = 1, z = 9 along x
    let (o, d) = (p(0.0, 1.0, 9.0), Vec3::new(1.0, 0.0, 0.0));
    for r in f.rails() {
        assert!(r.closed_form(), "a rail on a plane has the closed form");
        assert!(
            matches!(r.on_support(), Curve2::Line(_)),
            "{:?}",
            r.on_support()
        );
        assert_eq!(r.bound(), Some(0.0));
        assert!(matches!(r.curve(), Curve::Line(_)), "{:?}", r.curve());
        for t in samples(r.over()) {
            let q = r.curve().point(t);
            assert!(
                (off_line(q, o, d) - 1.0).abs() <= EXACT,
                "{q:?} off the axis"
            );
            // on the top z = 10 at y = 1, or the wall y = 0 at z = 9
            let top = (q.z - 10.0).abs() + (q.y - 1.0).abs();
            let wall = q.y.abs() + (q.z - 9.0).abs();
            assert!(top.min(wall) <= EXACT, "{q:?} is on neither support");
            // the surface at the rail's pcurve, and across the face
            let s = f.surface().point(r.on_blend().point(t));
            assert!((off_line(s, o, d) - 1.0).abs() <= EXACT);
        }
        // from end face to end face
        let xs = [rail_end(f, 0, 0).x, rail_end(f, 0, 1).x];
        assert!((xs[0].min(xs[1])).abs() <= TOL && (xs[0].max(xs[1]) - 10.0).abs() <= TOL);
    }
    check_lifts(&body, f, EXACT);
    // each end a quarter circle about the axis on its end face
    for (end, at) in f.ends().iter().enumerate() {
        let FaceEnd::Cut { rib, face, .. } = at else {
            panic!("a block edge ends on its end faces: {at:?}");
        };
        assert!(matches!(surface_of(&body, *face), Surface::Plane(_)));
        assert!(matches!(rib.curve(), Curve::Circle(_)), "{:?}", rib.curve());
        let x0 = rail_end(f, 0, end).x;
        for t in samples(rib.over()) {
            let q = rib.curve().point(t);
            assert!((off_line(q, o, d) - 1.0).abs() <= EXACT && (q.x - x0).abs() <= TOL);
        }
        assert!((rib.over().length() - core::f64::consts::FRAC_PI_2).abs() <= 1e-6);
        rib_meets_rails(f, end, TOL);
    }
}

#[test]
fn a_cylinder_rim_round_is_a_torus() {
    let body = made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &Document::default())
        .unwrap()
        .body;
    let e = edge_at(&body, p(-5.0, 0.0, 4.0));
    let plan = plan_with(&body, vec![e], 1.0, Section::Circle);
    let got = faces_of(&body, &plan, 0).unwrap();
    assert_eq!(got.len(), 1);
    let f = &got[0];
    assert!(matches!(f.surface(), Surface::Torus(_)), "{:?}", f.exact());
    for r in f.rails() {
        assert!(matches!(r.curve(), Curve::Circle(_)), "{:?}", r.curve());
        assert!((r.over().length() - core::f64::consts::TAU).abs() <= 1e-9);
        for t in samples(r.over()) {
            let q = r.curve().point(t);
            // the tube's centre circle: radius 4 at z = 3
            assert!((off_circle(q, 0.0, 0.0, 4.0, 3.0) - 1.0).abs() <= EXACT);
            let rho = fmath::hypot(q.x, q.y);
            let cap = (rho - 4.0).abs() + (q.z - 4.0).abs();
            let wall = (rho - 5.0).abs() + (q.z - 3.0).abs();
            assert!(cap.min(wall) <= EXACT, "{q:?} is on neither support");
        }
    }
    check_lifts(&body, f, EXACT);
    // the rim closes on itself: the section where it does is shared by both ends
    for end in 0..2 {
        let FaceEnd::Join { rib, .. } = &f.ends()[end] else {
            panic!("a closed rim joins itself: {:?}", f.ends()[end]);
        };
        for t in samples(rib.over()) {
            let q = rib.curve().point(t);
            assert!((off_circle(q, 0.0, 0.0, 4.0, 3.0) - 1.0).abs() <= 1e-6);
        }
        rib_meets_rails(f, end, TOL);
    }
    let [a, b] = [ends_of(rib_of(&f.ends()[0])), ends_of(rib_of(&f.ends()[1]))];
    assert!((a[0] - b[0]).length().max((a[1] - b[1]).length()) <= TOL);
}

#[test]
fn a_slanted_end_face_cuts_the_cylinder_in_an_ellipse() {
    let body = prism(&[[0.0, 0.0], [10.0, 0.0], [8.0, 6.0], [2.0, 6.0]], 10.0);
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let plan = plan_with(&body, vec![e], 1.0, Section::Circle);
    let got = faces_of(&body, &plan, 0).unwrap();
    let f = &got[0];
    assert!(matches!(f.surface(), Surface::Cylinder(_)));
    check_lifts(&body, f, EXACT);
    let (o, d) = (p(0.0, 1.0, 9.0), Vec3::new(1.0, 0.0, 0.0));
    for (end, at) in f.ends().iter().enumerate() {
        let FaceEnd::Cut { rib, .. } = at else {
            panic!("the edge ends on its slanted faces: {at:?}");
        };
        assert!(
            matches!(rib.curve(), Curve::Ellipse(_)),
            "{:?}",
            rib.curve()
        );
        // the wall through (0, 0) and (2, 6), or through (10, 0) and (8, 6)
        let (a, n) = if end == 0 {
            (p(0.0, 0.0, 0.0), Vec3::new(-6.0, 2.0, 0.0))
        } else {
            (p(10.0, 0.0, 0.0), Vec3::new(6.0, 2.0, 0.0))
        };
        let n = n.normalized().unwrap().as_vec();
        let (lo, hi) = (rail_end(f, 0, end).x, rail_end(f, 1, end).x);
        assert!(
            (lo - hi).abs() > 0.1,
            "the rails leave at different x: {lo} {hi}"
        );
        for t in samples(rib.over()) {
            let q = rib.curve().point(t);
            let on_wall = (q - a).dot(n).abs();
            assert!(
                (off_line(q, o, d) - 1.0).abs() <= 1e-6 && on_wall <= 1e-6,
                "{q:?}"
            );
        }
        rib_meets_rails(f, end, TOL);
    }
}

#[test]
fn a_tangent_line_and_arc_share_their_section_and_the_arc_is_a_torus() {
    let body = line_and_arc(4.0);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    let c = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let arc = edge_at(&body, p(10.0 + c, 5.0 - c, 4.0));
    let plan = plan_with(&body, vec![line, arc], 1.0, Section::Circle);
    assert_eq!(plan.chains().len(), 1);
    let got = faces_of(&body, &plan, 0).unwrap();
    assert_eq!(got.len(), 2);
    let by_edge = |e| got.iter().find(|f| f.edge() == e).unwrap();
    let (fl, fa) = (by_edge(line), by_edge(arc));
    assert!(matches!(fl.surface(), Surface::Cylinder(_)));
    assert!(matches!(fa.surface(), Surface::Torus(_)));
    for f in [fl, fa] {
        check_lifts(&body, f, EXACT);
    }
    // the joint at (10, 0, 4): one section, on both faces
    let joint = |f: &BlendFace| {
        f.ends()
            .iter()
            .find_map(|e| match e {
                FaceEnd::Join { rib, .. } => Some(ends_of(rib)),
                _ => None,
            })
            .expect("a join")
    };
    let (a, b) = (joint(fl), joint(fa));
    let d = ((a[0] - b[0]).length().max((a[1] - b[1]).length()))
        .min((a[0] - b[1]).length().max((a[1] - b[0]).length()));
    assert!(d <= TOL, "the joint's sections are {d} apart");
    for q in a {
        assert!((q.x - 10.0).abs() <= TOL, "{q:?} is off the joint's plane");
    }
    // the arc ends on the wall y = 5, a plane through the torus's axis: a meridian circle (the
    // plan leaves the arc run's leaves unsettled, its wall rail crossing the smooth seam at the
    // joint, so the end face is read off the corner)
    let cut = fa
        .ends()
        .iter()
        .find_map(|e| match e {
            FaceEnd::Cut { rib, .. } => Some(rib),
            _ => None,
        })
        .expect("the arc ends on its wall");
    assert!(matches!(cut.curve(), Curve::Circle(_)), "{:?}", cut.curve());
    for t in samples(cut.over()) {
        let q = cut.curve().point(t);
        assert!((q.y - 5.0).abs() <= 1e-6);
        assert!(
            (off_circle(q, 10.0, 5.0, 4.0, 3.0) - 1.0).abs() <= 1e-6,
            "{q:?}"
        );
    }
    for (end, at) in fa.ends().iter().enumerate() {
        if matches!(at, FaceEnd::Cut { .. }) {
            rib_meets_rails(fa, end, TOL);
        }
    }
}

#[test]
fn a_conic_round_is_the_certified_net_with_its_rails_on_the_faces() {
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let rho = Rho::new(0.5).unwrap();
    let plan = plan_with(&body, vec![e], 1.0, Section::Conic(rho));
    let got = faces_of(&body, &plan, 0).unwrap();
    let f = &got[0];
    assert!(f.exact().is_none());
    assert!(matches!(f.surface(), Surface::Procedural(_)));
    let Some(NetProof::Certified { bound }) = f.proof() else {
        panic!("the net is certified: {:?}", f.proof());
    };
    assert!(bound <= TOL, "net bound {bound}");
    for r in f.rails() {
        // a plane has every curve's closed form
        assert!(r.closed_form());
        let gap = r.bound().unwrap();
        for t in samples(r.over()) {
            let q = r.curve().point(t);
            let top = (q.z - 10.0).abs() + (q.y - 1.0).abs();
            let wall = q.y.abs() + (q.z - 9.0).abs();
            assert!(top.min(wall) <= TOL, "{q:?} is on neither foot line");
        }
        assert!(gap <= EXACT);
    }
    check_lifts(&body, f, 1e-7);
    for (end, at) in f.ends().iter().enumerate() {
        let FaceEnd::Cut { rib, .. } = at else {
            panic!("a block edge ends on its end faces: {at:?}");
        };
        let x0 = rail_end(f, 0, end).x;
        for t in samples(rib.over()) {
            assert!((rib.curve().point(t).x - x0).abs() <= 1e-7);
        }
        rib_meets_rails(f, end, TOL);
    }
}

/// A conic round (a net, no analytic surface) ended by slanted walls (row `BL7p`): the net's
/// end section is on no wall, so each end is the net cut by its wall's plane. Truth: every
/// point of the cut lies on the wall and on the round (its pcurve lifts onto the net), its
/// ends are the rails' ends, and it stays on the slab's top edge region: no farther from the
/// edge line than the rails' set-back.
#[test]
fn a_slanted_end_face_cuts_a_conic_net_on_its_wall() {
    let body = prism(&[[0.0, 0.0], [10.0, 0.0], [8.0, 6.0], [2.0, 6.0]], 10.0);
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let rho = Rho::new(0.5).unwrap();
    let plan = plan_with(&body, vec![e], 1.0, Section::Conic(rho));
    let got = faces_of(&body, &plan, 0).unwrap();
    let f = &got[0];
    assert!(matches!(f.surface(), Surface::Procedural(_)));
    check_lifts(&body, f, TOL);
    for (end, at) in f.ends().iter().enumerate() {
        let FaceEnd::Cut { rib, .. } = at else {
            panic!("the edge ends on its slanted faces: {at:?}");
        };
        let (a, n) = if end == 0 {
            (p(0.0, 0.0, 0.0), Vec3::new(-6.0, 2.0, 0.0))
        } else {
            (p(10.0, 0.0, 0.0), Vec3::new(6.0, 2.0, 0.0))
        };
        let n = n.normalized().unwrap().as_vec();
        let (lo, hi) = (rail_end(f, 0, end).x, rail_end(f, 1, end).x);
        assert!(
            (lo - hi).abs() > 0.1,
            "the rails leave at different x: {lo} {hi}"
        );
        for t in samples(rib.over()) {
            let q = rib.curve().point(t);
            assert!((q - a).dot(n).abs() <= TOL, "{q:?} is off the wall");
            // inside the set-back square of the edge (0..1 into y, 9..10 in z)
            assert!(
                q.y >= -TOL && q.y <= 1.0 + TOL && q.z >= 9.0 - TOL && q.z <= 10.0 + TOL,
                "{q:?} leaves the round's box"
            );
        }
        rib_meets_rails(f, end, TOL);
    }
}

/// `body` with the face `f` rewritten as the NURBS image of its surface over its uv box.
fn as_nurbs(body: &Brep, f: FaceId) -> Brep {
    let face = body.faces().find(|x| x.id() == f).unwrap();
    let b = face.uv_box().unwrap();
    let over = Extent2d::from_bounds(
        b.x_interval().min(),
        b.y_interval().min(),
        b.x_interval().max(),
        b.y_interval().max(),
    )
    .unwrap();
    let image = face.surface().to_nurbs(&over).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

#[test]
fn a_nurbs_support_takes_the_traced_rail() {
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let plan = plan_with(&body, vec![e], 1.0, Section::Circle);
    let top = plan.chains()[0].trace().unwrap().runs()[0]
        .faces()
        .into_iter()
        .find(|&f| matches!(surface_of(&body, f), Surface::Plane(pl) if pl.frame().z().as_vec().z > 0.5))
        .unwrap();
    let body = as_nurbs(&body, top);
    let plan = plan_with(&body, vec![e], 1.0, Section::Circle);
    let got = faces_of(&body, &plan, 0).unwrap();
    assert_eq!(got.len(), 1);
    let rails = got[0].rails();
    let on_top = rails.iter().find(|r| r.face() == top).unwrap();
    // the top's net is a plane's own, an affine map: the traced rail's pcurve there is exact
    // (row PF6562)
    assert!(on_top.closed_form());
    let bound = on_top.bound().unwrap();
    assert!(bound <= TOL, "{bound}");
    // the rail lies on the plane z = 10, a radius in from the front edge, within its bound
    let over = on_top.over();
    for k in 0..=8 {
        let t = over.min() + (over.max() - over.min()) * f64::from(k) / 8.0;
        let q = on_top.curve().point(t);
        assert!((q.z - 10.0).abs() <= bound + 1e-12, "{q:?}");
        assert!((q.y - 1.0).abs() <= bound + 1e-12, "{q:?}");
    }
}

#[test]
fn bad_reads_are_named() {
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let plan = plan_with(&body, vec![e], 1.0, Section::Circle);
    assert_eq!(
        faces_of(&body, &plan, 1).unwrap_err(),
        GeomError::NoChain { chain: 1 }
    );
    let mut budget = Budget::new(1_000_000);
    let err = faces(
        &body,
        &plan,
        0,
        mm(0.0),
        NetFit::Exact,
        &mut budget,
        &Stop::new(),
    )
    .unwrap_err();
    assert_eq!(err, GeomError::Tolerance);
    let mut budget = Budget::new(0);
    let err = faces(
        &body,
        &plan,
        0,
        mm(TOL),
        NetFit::Exact,
        &mut budget,
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(err, GeomError::Exhausted(_)), "{err:?}");
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::new(1_000_000);
    let err = faces(&body, &plan, 0, mm(TOL), NetFit::Exact, &mut budget, &stop).unwrap_err();
    assert_eq!(err, GeomError::Stopped);
}

/// Row BL26: the fit is the caller's choice and nothing retries. A conic round's net is
/// certified within the fit's stated bound under reduce and taper; a Gⁿ round answers by name
/// (62 F16) under either, and builds under exact.
#[test]
fn fit_modes_pass_to_the_net_and_a_smooth_round_answers_by_name() {
    use scx_surface::blend::{Fullness, NetError, SmoothOrder};
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let rho = Rho::new(0.5).unwrap();
    let plan = plan_with(&body, vec![e], 1.0, Section::Conic(rho));
    let loose = 1e-4;
    for fit in [
        NetFit::Reduce { bound: loose },
        NetFit::Taper { bound: loose },
    ] {
        let mut budget = Budget::new(10_000_000);
        let got = faces(&body, &plan, 0, mm(TOL), fit, &mut budget, &Stop::new()).unwrap();
        let Some(NetProof::Certified { bound }) = got[0].proof() else {
            panic!("certified: {:?}", got[0].proof());
        };
        assert!(bound <= loose, "{fit:?}: {bound}");
    }
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let plan = plan_with(&body, vec![e], 1.0, g2);
    faces_of(&body, &plan, 0).unwrap();
    for fit in [
        NetFit::Reduce { bound: loose },
        NetFit::Taper { bound: loose },
    ] {
        let mut budget = Budget::new(10_000_000);
        let err = faces(&body, &plan, 0, mm(TOL), fit, &mut budget, &Stop::new()).unwrap_err();
        let GeomError::Net { cause, .. } = err else {
            panic!("{err:?}");
        };
        assert_eq!(
            cause,
            NetError::ContactNeedsExact {
                fit,
                order: SmoothOrder::G2
            }
        );
    }
}
