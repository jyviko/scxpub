// Written for solidcorex. Apache-2.0.
//! PF6293: SolidCraft's rounded edge-weld corner (`EdgeCorner::Round`). A convex cap 6 wide
//! and 1.5 high runs up `+y`, turns about the upright through its inner toe, and runs on
//! along the turned direction: two straight pieces (the cap's section extruded) and the turn
//! (the section revolved about the inner toe's upright), unioned. The section the turn is
//! made from is drawn as SolidCraft's profiles draw an arc: a rational quadratic NURBS of two
//! spans (`profiles::revolve_curves` into `scx_make::revolve_joined`), so the turn's wall is
//! a procedural revolution whose generator meets its axis at the inner toe, a singular foot.
//!
//! At a quarter turn this checked clean; at an eighth the Full check was undecided
//! (`SsiRefused` between the turn's wall and the second piece's cylinder, `Unresolved` beside
//! the pole). The singular-foot half-space proof (scx-check `corner::half_space`) cut the
//! cylinder's uv box into cells to prove it below the plane of the arc the two share, but
//! that box was the hull of the pcurves' enclosures: the turn's NURBS arc charted on the
//! diagonal cylinder is enclosed past the toe and back across the plane, over points of the
//! cylinder off the face that lie above it, so no cell there settled and the ball stayed
//! open. The proof now reads each face's region enclosure (`Face::uv_enclosure`).
//!
//! Truth: the pieces meet face to face on the two planes of the turn's ends and nowhere
//! else, so the union is one clean solid, its volume by Pappus the section's area times the
//! straight lengths plus the path of the section's centroid round the turn.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_curve::{Curve, Line};
use scx_make::{Span, Turn};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};

/// The cap's width (toe to toe) and height (crown over the toes).
const W: f64 = 6.0;
const H: f64 = 1.5;
/// How far the first piece runs up `+y` before the turn's corner, and the second after it.
const RUN: f64 = 30.0;

/// The cap's arc radius: through the toes (±W/2, 0) and the crown (0, H).
fn radius() -> f64 {
    (W * W / 4.0 + H * H) / (2.0 * H)
}

/// The section's area: the circular segment of chord `W` and height `H`.
fn area() -> f64 {
    let r = radius();
    r * r * fmath::asin(W / 2.0 / r) - W / 2.0 * (r - H)
}

/// The cap's section for the straight pieces, an exact arc: toes at `u = ±W/2` on `v = 0`,
/// the crown at `v = H`.
fn section(doc: Document) -> Region {
    let r = radius();
    let (p, q) = (Point2::new(-W / 2.0, 0.0), Point2::new(W / 2.0, 0.0));
    let c = Point2::new(0.0, -(r - H));
    Region::new(
        vec![Segment::line(p, q), Segment::arc(c, q, p, Sense::Forward)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap()
}

/// The cap's arc in the plane `y = y0` from the toe `(3, y0, 0)` over the crown to
/// `(-3, y0, 0)`, as SolidCraft draws an arc: a rational quadratic NURBS of two spans, each
/// half the arc, its middle weight the cosine of a span's half angle.
fn nurbs_arc(y0: f64) -> Curve {
    let r = radius();
    let c = (0.0, -(r - H));
    let a0 = fmath::atan2(r - H, W / 2.0);
    let half = (FRAC_PI_2 - a0) / 2.0;
    let at = |a: f64, k: f64| [c.0 + k * fmath::cos(a), y0, c.1 + k * fmath::sin(a)];
    let far = r / fmath::cos(half);
    let points = vec![
        [W / 2.0, y0, 0.0],
        at(a0 + half, far),
        [0.0, y0, H],
        at(FRAC_PI_2 + half, far),
        [-W / 2.0, y0, 0.0],
    ];
    let w = fmath::cos(half);
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    Curve::from(NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0, w, 1.0])).unwrap())
}

/// The turn: the section at `y = y0` (its arc a NURBS, its chord a line) revolved `turn`
/// right-handed about the downward upright through the inner toe `(3, y0, 0)`, as
/// SolidCraft's `profiles::revolve_curves` makes it.
fn turn_piece(y0: f64, turn: f64, cx: &mut Cx<'_>) -> Brep {
    let res = cx.doc.resolution();
    let toe = |x: f64| Point3::new(x, y0, 0.0);
    let pieces = vec![
        (
            Curve::Line(Line::through(toe(-W / 2.0), toe(W / 2.0)).unwrap()),
            Extent1d::new(0.0, 1.0).unwrap(),
        ),
        (nurbs_arc(y0), Extent1d::new(0.0, 2.0).unwrap()),
    ];
    let mut budget = Budget::unlimited();
    let found = scx_planar::region_of_curves(&pieces, res, &mut budget, cx.stop).unwrap();
    let axis = Vec3::new(0.0, 0.0, -1.0);
    let n = found.frame.z().as_vec();
    let z = (n - axis * n.dot(axis)).normalized().unwrap().as_vec();
    let frame = Frame::new(toe(W / 2.0), z, axis.cross(z)).unwrap();
    let mut regions =
        scx_planar::regions_in_frame(&pieces, &frame, res, &mut budget, cx.stop).unwrap();
    assert_eq!(regions.len(), 1);
    let r = regions.pop().unwrap();
    let to = Turn::Partial {
        from: 0.0,
        to: turn,
    };
    scx_make::revolve_joined(&r.region, &r.joins, &frame, to, cx)
        .unwrap()
        .body
}

/// The first piece up `+y` to `y0`, the second from the turn's end on along the turned
/// direction `(sin turn, cos turn)`, `RUN` past the corner, and the turn between.
fn pieces(turn: f64, cx: &mut Cx<'_>) -> [Brep; 3] {
    let mm = Length::from_mm;
    let back = W / 2.0 * fmath::tan(turn / 2.0);
    let y0 = RUN - back;
    let (s, c) = fmath::sin_cos(turn);
    let frame = |o: Point3, z: Vec3, x: Vec3| Frame::new(o, z, x).unwrap();
    // the section's u along -x, v up z
    let up = scx_make::extrude(
        &section(*cx.doc),
        &frame(Point3::ORIGIN, Vec3::Y, -Vec3::X),
        Span::new(mm(0.0), mm(y0)),
        cx,
    )
    .unwrap()
    .body;
    // from the corner (0, RUN) on along (s, c): u along (-c, s), the inner toe on the right
    let on = scx_make::extrude(
        &section(*cx.doc),
        &frame(
            Point3::new(0.0, RUN, 0.0),
            Vec3::new(s, c, 0.0),
            Vec3::new(-c, s, 0.0),
        ),
        Span::new(mm(back), mm(RUN)),
        cx,
    )
    .unwrap()
    .body;
    [up, on, turn_piece(y0, turn, cx)]
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cap round an eighth turn (the case that was undecided) and a quarter turn (clean
/// before): each piece and the union check clean and decided, and the union's volume is
/// Pappus's.
#[test]
fn a_weld_cap_turned_round_its_inner_toe_checks_clean() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    // the section's centroid lies W/2 from the inner toe across the chord
    let path = W / 2.0;
    for turn in [FRAC_PI_4, FRAC_PI_2] {
        let [up, on, bend] = pieces(turn, &mut cx);
        for (name, p) in [("up", &up), ("on", &on), ("turn", &bend)] {
            let f = scx_check::check(p, &mut cx, Scope::Full).unwrap();
            assert!(
                f.list.is_empty() && f.undecided.is_empty(),
                "{turn} {name}: {f:?}"
            );
        }
        let body = boolean_all(&bend, &[&up, &on], BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let found = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{turn}: {found:?}");
        assert!(found.undecided.is_empty(), "{turn}: {found:?}");
        assert_eq!(found.class, scx_check::Class::Solid, "{turn}");
        let back = W / 2.0 * fmath::tan(turn / 2.0);
        let want = area() * (2.0 * (RUN - back) + path * turn);
        let got = vol(&body);
        assert!((got - want).abs() <= 1e-9 * want, "{turn}: {got} vs {want}");
        // the turn alone by Pappus
        let turned = area() * path * turn;
        assert!(
            (vol(&bend) - turned).abs() <= 1e-9 * turned,
            "{turn}: turn {}",
            vol(&bend)
        );
    }
}
