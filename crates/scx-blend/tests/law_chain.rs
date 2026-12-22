// Written for solidcorex. Apache-2.0.
//! A rolling ball of varying radius along an open tangent chain, a line and two arcs of radius
//! 5 (row `PF6400`): the front of a 40 x 5 x 10 plate whose two front upright edges are
//! rounded, its top edge from (0, 5) round to (40, 5), the back plane ending the chain
//! square at both ends. And the other way about, arcs that bend into the material: a step's
//! front between two shoulders, its inside corners rounded.
//!
//! Where the line meets an arc the edge is smooth but its curvature jumps. The ball's centre,
//! `r` in from the edge, runs at the edge's own speed beside the line and at `1 - r / 5` of
//! it beside an arc (`1 + r / 5` beside one that bends into the material), so with the
//! radius changing the ball there touches the round before and the round after on two
//! circles, through the same two feet. On the side where they lie apart the ball itself is
//! the round between them; where they pass each other the two rounds cross.
//!
//! The volumes are apart from both kernels: over each point near the edge the plate is left up
//! to the highest ball of the law (the law carried on in a straight line past both ends),
//! integrated by the midpoint rule at 160, 320 and 640 divisions and extrapolated (each step
//! a quarter of the one before). The same integral of a constant 2 gives its closed form.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, Size, blend_with};
use scx_brep::op::{Cx, PlainCx};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn prism(segs: Vec<Segment>) -> Brep {
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), cx))
        .unwrap()
        .body
}

fn plate() -> Brep {
    let p = Point2::new;
    let segs = vec![
        Segment::arc(p(5.0, 5.0), p(0.0, 5.0), p(5.0, 0.0), Sense::Forward),
        Segment::line(p(5.0, 0.0), p(35.0, 0.0)),
        Segment::arc(p(35.0, 5.0), p(35.0, 0.0), p(40.0, 5.0), Sense::Forward),
        Segment::line(p(40.0, 5.0), p(0.0, 5.0)),
    ];
    prism(segs)
}

/// The step's front along y = 0, an arc about (5, -5) and (35, -5) at each end down to the
/// shoulders on y = -5, 10 wide.
fn step() -> Brep {
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(-10.0, -5.0), p(0.0, -5.0)),
        Segment::arc(p(5.0, -5.0), p(0.0, -5.0), p(5.0, 0.0), Sense::Reversed),
        Segment::line(p(5.0, 0.0), p(35.0, 0.0)),
        Segment::arc(p(35.0, -5.0), p(35.0, 0.0), p(40.0, -5.0), Sense::Reversed),
        Segment::line(p(40.0, -5.0), p(50.0, -5.0)),
        Segment::line(p(50.0, -5.0), p(50.0, 10.0)),
        Segment::line(p(50.0, 10.0), p(-10.0, 10.0)),
        Segment::line(p(-10.0, 10.0), p(-10.0, -5.0)),
    ];
    prism(segs)
}

/// `body` with its front top chain, the three edges that meet the front line's ends, rounded by
/// the law of `degree`, `knots` and `radii` from the chain's end `(x, y)`; checked as a solid
/// and under the contract.
fn built(
    body: &Brep,
    degree: usize,
    knots: &[f64],
    radii: &[f64],
    [x, y]: [f64; 2],
) -> Result<Brep, String> {
    let chain: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let m = curve.point(0.5 * (interval.min() + interval.max()));
            (m.z - 10.0).abs() < 1e-9 && m.x > 0.0 && m.x < 40.0 && m.y > -4.0 && m.y < 4.0
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(chain.len(), 3);
    let from = body
        .vertices()
        .find(|v| {
            let q = v.point();
            (q.x - x).abs() < 1e-9 && (q.y - y).abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9
        })
        .unwrap()
        .id();
    let radii: Vec<Length> = radii.iter().map(|&r| mm(r)).collect();
    let round = LawRound::RollingBall;
    let law = EdgeLaw::bspline(Measure::Radius, round, degree, knots, &radii, from).unwrap();
    let ask = BlendAsk {
        edges: chain,
        size: Size::law(law),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .map_err(|e| format!("{e:?}"))?
        .done
        .body;
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    if class != Class::Solid {
        return Err(format!("{class:?}"));
    }
    with_cx(|cx| scx_check::contract(&out, cx, Contacts::Refused)).map_err(|e| format!("{e:?}"))?;
    Ok(out)
}

/// The volume and face count of [`built`]'s body.
fn rounded(
    body: &Brep,
    degree: usize,
    knots: &[f64],
    radii: &[f64],
    from: [f64; 2],
) -> Result<(f64, usize), String> {
    let out = built(body, degree, knots, radii, from)?;
    let v = volume(
        &out,
        RelAccuracy::new(1e-9).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("{e:?}"))?;
    Ok((v.value, out.faces().count()))
}

/// Holds the plate rounded by the law of `degree`, `knots` and `radii`, from its end at each of
/// `starts`, to the volume `want`, and to the plate's 6 faces with `more` of the round's.
fn holds(degree: usize, knots: &[f64], radii: &[f64], starts: &[f64], want: f64, more: usize) {
    for &x in starts {
        let got = rounded(&plate(), degree, knots, radii, [x, 5.0]);
        assert!(
            got.as_ref()
                .is_ok_and(|(v, n)| (v - want).abs() < 1e-5 && *n == 6 + more),
            "{radii:?} from x = {x}: want {want}, got {got:?}"
        );
    }
}

const STRAIGHT: [f64; 4] = [0.0, 0.0, 1.0, 1.0];

/// 2 to 3 from either end (the plate is its own mirror image): the three edges' rounds, the
/// ball between two of them at the joint where the circles lie apart, a crossing at the other.
#[test]
fn a_law_rising_along_a_chain_takes_the_balls_volume() {
    let want = 1_833.138_574;
    holds(1, &STRAIGHT, &[2.0, 3.0], &[0.0, 40.0], want, 4);
}

/// 2 to 3 to 2 through a cubic, the slope the same either side of each joint: the line's round
/// in two pieces, which cross the arcs' at both joints.
#[test]
fn a_smooth_law_that_peaks_along_a_chain_takes_the_balls_volume() {
    // SolidCraft's cubic through 2, 3, 2: slopes 2, 0, -2 at t 0, 0.5, 1
    let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
    let third = 1.0 / 3.0;
    let radii = [2.0, 2.0 + third, 3.0, 3.0, 3.0, 2.0 + third, 2.0];
    holds(3, &knots, &radii, &[0.0], 1_827.908_128, 4);
}

/// 2 to 3 to 2 straight: as the cubic, with a crease of the law's own at the line's middle.
#[test]
fn a_straight_law_that_peaks_along_a_chain_takes_the_balls_volume() {
    let knots = [0.0, 0.0, 0.5, 1.0, 1.0];
    holds(1, &knots, &[2.0, 3.0, 2.0], &[40.0], 1_832.174_705, 4);
}

/// 1 to 4, the steepest here: at the far joint the arc's centre runs at under a third of
/// the line's speed.
#[test]
fn a_steep_law_along_a_chain_takes_the_balls_volume() {
    holds(1, &STRAIGHT, &[1.0, 4.0], &[0.0], 1_828.352_552, 4);
}

/// Laws so slight that at the crossing joint the two rounds stand off each other's circles by
/// less than the tolerance (2 to 2.002 and 2.15), and one just past that (2 to 2.3).
#[test]
fn a_slight_law_along_a_chain_takes_the_balls_volume() {
    for (r, want) in [
        (2.002, 1_854.630_332),
        (2.15, 1_851.796_036),
        (2.3, 1_848.796_020),
    ] {
        holds(1, &STRAIGHT, &[2.0, r], &[0.0], want, 4);
    }
}

/// 2 to 3 round the step's front, its arcs bending into the material: the ball's centre runs
/// faster beside them, so the joint that crosses is the other one.
#[test]
fn a_law_rising_along_a_chain_that_bends_inward_takes_the_balls_volume() {
    let got = rounded(&step(), 1, &STRAIGHT, &[2.0, 3.0], [0.0, -5.0]);
    let want = 7_042.636_351;
    assert!(
        got.as_ref()
            .is_ok_and(|(v, n)| (v - want).abs() < 1e-5 && *n == 14),
        "want {want}, got {got:?}"
    );
}

/// How far the edge's curve stands from its image on the use's face, the largest at 256 even
/// steps.
fn seen(u: scx_brep::Use<'_>, curve: &scx_curve::Curve, over: scx_num::extent1d::Extent1d) -> f64 {
    let UseGeom::Pcurve { curve: image, .. } = u.geom() else {
        panic!("a joint's use has a curve");
    };
    (0..=256)
        .map(|k| {
            let t = over.min() + over.length() * f64::from(k) / 256.0;
            (u.face().surface().point(image.point(t)) - curve.point(t)).length()
        })
        .fold(0.0, f64::max)
}

/// The records of the edges on which an arc's round and the line's meet, by themselves (not
/// through a ball between them): each such edge is one touch circle, both its
/// uses hold it within the bound they record, the same for both and the larger of the two
/// fits' (the edge's own accuracy), and it is owed the crossing's proof. How many of the two
/// uses are on cones, edge by edge.
fn joints(out: &Brep) -> Vec<usize> {
    let mut cones = Vec::new();
    for e in out.edges() {
        let uses: Vec<_> = e.uses().collect();
        let [a, b] = uses[..] else {
            panic!("an edge of a solid has two uses");
        };
        let round = |s: &Surface| {
            matches!(
                s,
                Surface::Cone(_) | Surface::Nurbs(_) | Surface::Procedural(_)
            )
        };
        if !(round(a.face().surface()) && round(b.face().surface())) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            panic!("a joint is a curve");
        };
        // the line's own round is in two pieces where the law's spans meet, at x = 20: a plain
        // join of one round
        if (curve.point(interval.mid()).x - 20.0).abs() < 1.0 {
            continue;
        }
        assert!(matches!(curve, scx_curve::Curve::Circle(_)), "{curve:?}");
        let rec = e.accuracy().expect("the crossing's proof is owed");
        assert_eq!(
            rec.basis,
            Basis::Sampled {
                owed: Owed::RibTangentEnd
            }
        );
        for u in [a, b] {
            let bound = u.bound().expect("a fitted joint's uses are bounded");
            let far = seen(u, curve, *interval);
            assert_eq!(bound.acc, rec.acc, "one bound, the larger");
            assert!(bound.acc.length().mm() <= Document::default().resolution().approx().mm());
            // the evaluation's own rounding, on coordinates up to 40
            assert!(
                far <= bound.acc.length().mm() + 1e-13,
                "{far} past {bound:?}"
            );
        }
        cones.push(
            [a, b]
                .iter()
                .filter(|u| matches!(u.face().surface(), Surface::Cone(_)))
                .count(),
        );
    }
    cones
}

/// 2 to 2.15 from either end: the joint whose two rounds are within the tolerance of one
/// circle has the arc's net before the line's cone from one end and after it from the other.
/// The net's use keeps the distance its fit proved either way.
#[test]
fn a_cone_and_a_net_on_one_circle_both_record_the_nets_distance() {
    for x in [0.0, 40.0] {
        let out = built(&plate(), 1, &STRAIGHT, &[2.0, 2.15], [x, 5.0]).unwrap();
        assert_eq!(joints(&out), [1], "from x = {x}");
    }
}

/// 2 to 2.05 to 2 through a cubic: all three rounds are nets, and both joints cross, the
/// arc's net first at one and the line's at the other. Each joint's uses record the larger of
/// its two fits' distances.
#[test]
fn two_nets_on_one_circle_both_record_the_larger_distance() {
    let knots = [0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
    let third = 2.0 + 0.05 / 3.0;
    let radii = [2.0, third, 2.05, 2.05, 2.05, third, 2.0];
    for x in [0.0, 40.0] {
        let out = built(&plate(), 3, &knots, &radii, [x, 5.0]).unwrap();
        assert_eq!(joints(&out), [0, 0], "from x = {x}");
    }
    holds(3, &knots, &radii, &[0.0, 40.0], 1_853.530_913, 4);
}
