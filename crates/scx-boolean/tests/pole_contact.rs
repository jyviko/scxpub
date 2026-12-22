// Written for solidcorex. Apache-2.0.
//! PF6524: what counts as a point of a face at its surface's pole, asked by the distance between
//! two bodies. A pole the trim holds (a whole ball's, one inside a patch, a corner's, one a rim
//! runs through) is a point of the face; the pole of the surface that a rim passes a zone short
//! of is not, though the seam's vertex may be stored there.
//!
//! Truth: every gap is its construction's, a block's wall set off a ball's piece by `k`
//! allowances; both orders of the bodies and both charts of the ball are asked.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods // the closed form; the tested paths use fmath
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Aim;
use scx_testkit::bodies::made::{block, cone, cylinder, sphere};

const R: f64 = 10.0;
/// The allowance asked, one zone.
const A: f64 = 1e-5;
const BIG: f64 = 2.0 * R;

/// The ball's charts: a pole at `+z`, and on the equator of the first.
const CHARTS: [(&str, Vec3, Vec3); 2] = [("ZX", Vec3::Z, Vec3::X), ("YZ", Vec3::Y, Vec3::Z)];

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame, size, &Document::default()).unwrap().body
}

fn ball(at: [f64; 3], (_, z, x): (&str, Vec3, Vec3)) -> Brep {
    let frame = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
    sphere(&frame, Length::from_mm(R), &Document::default())
        .unwrap()
        .body
}

/// The part of the ball about the origin inside the block `lo..hi`.
fn piece(chart: (&str, Vec3, Vec3), lo: [f64; 3], hi: [f64; 3]) -> Brep {
    inside(&ball([0.0; 3], chart), lo, hi)
}

/// The part of `b` inside the block `lo..hi`.
fn inside(b: &Brep, lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let doc = Document::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(b, &cuboid(lo, hi), BooleanOp::Intersect, &mut cx)
        .unwrap_or_else(|e| panic!("{lo:?}: {e}"))
        .body
}

/// Asks whether `make(k)`'s two bodies come within the allowance of each other, `k` allowances
/// apart by construction: the lines that are wrong.
fn asked(name: &str, make: &dyn Fn(f64) -> [Brep; 2]) -> Vec<String> {
    let mut bad = Vec::new();
    for k in [0.0, 0.5, 0.99, 1.01, 1.5, 3.0] {
        let [a, b] = make(k * A);
        for (x, y) in [(&a, &b), (&b, &a)] {
            let mut budget = Budget::new(2_000_000);
            let aim = Aim::near_at(A, BIG);
            let (fx, fy) = (ids(x), ids(y));
            let said = scx_bodyq::faces_contact(x, &fx, y, &fy, aim, &mut budget, &Stop::new());
            let past = said.as_ref().ok().and_then(|g| g.gap.exceeds(A));
            if past != Some(k > 1.0) {
                bad.push(format!("{name} at {k}: {past:?}, {said:?}"));
            }
        }
    }
    bad
}

fn ids(b: &Brep) -> Vec<scx_brep::FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// A block over height `z`, and one whose wall is at `x`, both reaching past the ball.
fn over(z: f64) -> Brep {
    cuboid([-BIG, -BIG, z], [BIG, BIG, z + 1.0])
}

fn beside(x: f64) -> Brep {
    cuboid([x - 1.0, -BIG, -BIG], [x, BIG, BIG])
}

fn all_right(bad: &[String]) {
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// The top of the ball, a pole in the first chart, is a point of the whole ball, of a cap with
/// the pole inside, of the octant whose corner it is and of the half whose rim runs through it.
#[test]
fn a_pole_the_trim_holds_touches() {
    let mut bad = Vec::new();
    for c in CHARTS {
        let whole = ball([0.0; 3], c);
        let cap = piece(c, [-BIG, -BIG, 5.0], [BIG; 3]);
        let octant = piece(c, [0.0; 3], [BIG; 3]);
        let half = piece(c, [0.0, -BIG, -BIG], [BIG; 3]);
        for (name, b) in [
            ("whole", whole),
            ("cap", cap),
            ("octant", octant),
            ("half", half),
        ] {
            let name = format!("{name} {}", c.0);
            bad.extend(asked(&name, &|g| [b.clone(), over(R + g)]));
        }
        for other in CHARTS {
            let name = format!("two balls {} {}", c.0, other.0);
            bad.extend(asked(&name, &|g| {
                [ball([0.0; 3], c), ball([0.0, 0.0, BIG + g], other)]
            }));
        }
    }
    all_right(&bad);
}

/// A cone with its apex at the origin.
fn point_up() -> Brep {
    let f = Frame::new(Point3::new(0.0, 0.0, -3.0), Vec3::Z, Vec3::X).unwrap();
    let radii = [Length::from_mm(2.0), Length::ZERO];
    cone(&f, radii, Length::from_mm(3.0), &Document::default())
        .unwrap()
        .body
}

/// A cone's apex under a plane is a point of the cone.
#[test]
fn an_apex_touches() {
    let cone = point_up();
    all_right(&asked("apex", &|g| [cone.clone(), over(g)]));
}

/// A plate's top bored round the z axis, the bore's rim on the cone of slope `down` radians under
/// the origin, `r` from it.
fn bored(r: f64, down: f64) -> Brep {
    let (rho, z) = (r * down.cos(), -r * down.sin());
    let plate = cuboid([-BIG, -BIG, z - 2.0], [BIG, BIG, z]);
    let f = Frame::new(Point3::new(0.0, 0.0, z - 3.0), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let rod = cylinder(&f, mm(rho), mm(4.0), &Document::default())
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let doc = Document::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&plate, &rod, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// A ball over a bore stands off its rim by the rim's distance from its centre less its radius,
/// at every latitude the rim meets it: the first three are where a cell's arc, read from the
/// middle of its `v`, stopped short of the cell's end.
#[test]
fn a_ball_over_a_bore_stands_off_its_rim() {
    let mut bad = Vec::new();
    for c in CHARTS {
        for down in [46.0_f64, 45.5, 68.7, 30.0, 80.0] {
            let name = format!("rim {down} down {}", c.0);
            bad.extend(asked(&name, &|g| {
                [ball([0.0; 3], c), bored(R + g, down.to_radians())]
            }));
        }
    }
    all_right(&bad);
}

/// The least `x` of the edges `b` stores, all arcs and lines in planes along the axes: at an end
/// or half way.
fn reach(b: &Brep) -> f64 {
    let mut least = f64::INFINITY;
    for e in b.edges() {
        if let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() {
            for t in [interval.min(), interval.mid(), interval.max()] {
                least = least.min(curve.point(t).x);
            }
        }
    }
    least
}

/// Where the boolean stores the rim asked for at `d`: there, but for a rim one zone from an edge
/// that runs through the ball's seam or its poles, which stands for the rim within the edge's own
/// accuracy, the zone. That edge, at `x = 0`, is then the face's bound.
fn stored(name: &str, chart: &str, d: f64) -> f64 {
    let onto = matches!(
        (name, chart),
        ("quarter", "ZX") | ("half" | "quarter", "YZ")
    );
    if onto && d <= A { 0.0 } else { d }
}

/// The half and the quarter whose rim runs through the pole reach the wall there; those whose rim
/// stops a zone or two short of the pole do not: a wall 1.5 allowances off the rim is half an
/// allowance from the pole at `d` one zone, and at two zones past it. The wall stands off the rim
/// the body stores ([`stored`]).
#[test]
fn a_pole_past_the_rim_is_no_point_of_the_face() {
    let mut bad = Vec::new();
    for c in CHARTS {
        for d in [0.0, A, 2.0 * A] {
            for (name, lo) in [("half", [d, -BIG, -BIG]), ("quarter", [d, 0.0, -BIG])] {
                let b = piece(c, lo, [BIG; 3]);
                let rim = stored(name, c.0, d);
                assert!((reach(&b) - rim).abs() < 1e-14, "{name} {} {d:e}", c.0);
                let name = format!("{name} {} rim {d:e}", c.0);
                bad.extend(asked(&name, &|g| [b.clone(), beside(rim - g)]));
            }
        }
    }
    all_right(&bad);
}

/// The controls beside the touching cases: the cap with the pole inside it, the octant whose
/// corner is the pole and the cone, each cut by a wall through the pole or the apex, which is
/// then a point of what is left, and by one two zones past it, which leaves it out: a wall 1.5
/// allowances off the rim is half an allowance past where the pole was.
#[test]
fn a_pole_cut_away_is_no_point_of_what_is_left() {
    let mut bad = Vec::new();
    let cone = point_up();
    for d in [0.0, 2.0 * A] {
        let mut bodies = vec![("cone".to_owned(), inside(&cone, [d, -BIG, -BIG], [BIG; 3]))];
        for c in CHARTS {
            let cap = piece(c, [d, -BIG, 5.0], [BIG; 3]);
            let octant = piece(c, [d, 0.0, 0.0], [BIG; 3]);
            bodies.push((format!("cap {}", c.0), cap));
            bodies.push((format!("octant {}", c.0), octant));
        }
        for (name, b) in bodies {
            let name = format!("{name} cut at {d:e}");
            assert!((reach(&b) - d).abs() < 1e-14, "{name}: {:e}", reach(&b));
            bad.extend(asked(&name, &|g| [b.clone(), beside(d - g)]));
        }
    }
    all_right(&bad);
}

/// The two caps either side of a strip two zones wide, whose middle holds the pole a zone from
/// each rim: two allowances apart, not touching. In the chart whose seam runs half round the rim
/// both store that half on the seam, at `x = 0` ([`stored`]), and touch along it; the caps of a
/// strip four zones wide are apart there too.
#[test]
fn caps_either_side_of_a_pole_are_apart() {
    for c in CHARTS {
        for d in [A, 2.0 * A] {
            let right = piece(c, [d, -BIG, -BIG], [BIG; 3]);
            let left = piece(c, [-BIG; 3], [-d, BIG, BIG]);
            let apart = stored("half", c.0, d) > 0.0;
            for (x, y) in [(&right, &left), (&left, &right)] {
                let mut budget = Budget::new(2_000_000);
                let aim = Aim::near_at(A, BIG);
                let (fx, fy) = (ids(x), ids(y));
                let said = scx_bodyq::faces_contact(x, &fx, y, &fy, aim, &mut budget, &Stop::new());
                let past = said.as_ref().ok().and_then(|g| g.gap.exceeds(A));
                assert_eq!(past, Some(apart), "{} {d:e}: {said:?}", c.0);
            }
        }
    }
}
