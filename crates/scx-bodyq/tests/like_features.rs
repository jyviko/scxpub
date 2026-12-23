// Written for solidcorex. Apache-2.0.
//! [`like_features`]: the pin's tests of its grouping rules (`query/like_features.rs`,
//! #28583), on real bodies, and the cases its rules leave open. Every size is the one the body
//! is drawn with. The bodies a Boolean makes are in `scx-boolean`'s `like_features` test.
//!
//! The pin's `bad_input_is_refused` has nothing to port: a body holds no bad number, no frame
//! with parallel axes and no edge index past its table.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_bodyq::{BodyqError, RoundFeature, like_features};
use scx_brep::{Brep, Document, EdgeGeom, EdgeId, EdgeShape, VertexId};
use scx_curve::{Curve, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::made::{Region, Segment, Span, cylinder, extrude};

use crate::common;
use crate::recognize::revolved_hole_plate;

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn like(body: &Brep) -> Vec<Vec<RoundFeature>> {
    like_features(body, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn counts(groups: &[Vec<RoundFeature>]) -> Vec<usize> {
    let mut n: Vec<usize> = groups.iter().map(Vec::len).collect();
    n.sort_unstable();
    n
}

/// The groups' sizes as (how many, radius, length, hole), by radius then length.
fn sizes(groups: &[Vec<RoundFeature>]) -> Vec<(usize, f64, f64, bool)> {
    let mut out: Vec<_> = groups
        .iter()
        .map(|g| (g.len(), g[0].radius, g[0].length, g[0].inward))
        .collect();
    out.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.2.total_cmp(&b.2)));
    out
}

fn assert_sizes(groups: &[Vec<RoundFeature>], want: &[(usize, f64, f64, bool)]) {
    let got = sizes(groups);
    assert_eq!(got.len(), want.len(), "{got:?}");
    for (g, w) in got.iter().zip(want) {
        assert!(
            g.0 == w.0 && g.3 == w.3 && (g.1 - w.1).abs() < 1e-9 && (g.2 - w.2).abs() < 1e-9,
            "{got:?} against {want:?}"
        );
    }
}

fn whole(x: f64, y: f64, r: f64) -> Vec<Segment> {
    vec![Segment::circle(pt(x, y), r, Sense::Forward)]
}

/// The plate [0, 60] x [0, 40], 8 thick, in `frame`, with `holes` through it.
fn plate(frame: &Frame, holes: Vec<Vec<Segment>>) -> Brep {
    let corners = [pt(0.0, 0.0), pt(60.0, 0.0), pt(60.0, 40.0), pt(0.0, 40.0)];
    let outer = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    extrude(&region, frame, Span::new(mm(0.0), mm(8.0)), &doc)
        .unwrap()
        .body
}

/// The pin's five holes: four of radius 3 and one of radius 5.
fn five_holes(frame: &Frame) -> Brep {
    plate(
        frame,
        vec![
            whole(10.0, 10.0, 3.0),
            whole(50.0, 10.0, 3.0),
            whole(10.0, 30.0, 3.0),
            whole(50.0, 30.0, 3.0),
            whole(30.0, 20.0, 5.0),
        ],
    )
}

fn assert_five_holes(body: &Brep, frame: &Frame) {
    let groups = like(body);
    assert_sizes(&groups, &[(4, 3.0, 8.0, true), (1, 5.0, 8.0, true)]);
    let four = groups.iter().find(|g| g.len() == 4).unwrap();
    let mut at: Vec<[i64; 2]> = Vec::new();
    for f in four {
        // Its ends are on the plate's two faces, on the hole's own centre.
        let d = f.origin - frame.origin();
        let tip = d + *f.axis * f.length;
        let up = |v: Vec3| v.dot(*frame.z());
        let (lo, hi) = (up(d).min(up(tip)), up(d).max(up(tip)));
        assert!(lo.abs() < 1e-9 && (hi - 8.0).abs() < 1e-9, "{f:?}");
        let (x, y) = (d.dot(*frame.x()), d.dot(*frame.y()));
        assert!((x - x.round()).abs() < 1e-9 && (y - y.round()).abs() < 1e-9);
        #[allow(clippy::cast_possible_truncation)]
        at.push([x.round() as i64, y.round() as i64]);
        assert!(!f.faces.is_empty() && f.faces.is_sorted());
    }
    at.sort_unstable();
    assert_eq!(at, [[10, 10], [10, 30], [50, 10], [50, 30]]);
}

/// The pin's `four_like_holes_are_one_group_and_a_bigger_one_is_its_own`, at the origin, moved
/// to x = 2000, and tilted there.
#[test]
fn four_like_holes_are_one_group_and_a_bigger_one_is_its_own() {
    let far = Point3::new(2000.0, 0.0, 0.0);
    for frame in [
        Frame::WORLD,
        Frame::new(far, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        Frame::new(far, Vec3::new(1.0, 2.0, 3.0), Vec3::new(0.3, -1.0, 0.2)).unwrap(),
    ] {
        assert_five_holes(&five_holes(&frame), &frame);
    }
}

/// The same plate with every surface written as NURBS: each wall is proved a cylinder, so the
/// answer is the same. The pin leaves such walls out.
#[test]
fn walls_written_as_nurbs_are_grouped_where_they_are_proved_cylinders() {
    let twin = common::nurbs_twin(&five_holes(&Frame::WORLD));
    assert!(
        twin.faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
    );
    let got = sizes(&like(&twin));
    let want = [(4, 3.0), (1, 5.0)];
    assert_eq!(got.len(), want.len(), "{got:?}");
    for (g, (n, r)) in got.iter().zip(want) {
        // Proved within the resolution, 1e-5.
        assert!(
            g.0 == n && (g.1 - r).abs() <= 1e-5 && (g.2 - 8.0).abs() <= 1e-5 && g.3,
            "{got:?}"
        );
    }
}

/// Rims written as rational curves, as a file may give them, are the circles they trace.
#[test]
fn rims_written_as_nurbs_are_read_by_their_height() {
    let body = five_holes(&Frame::WORLD);
    let rims: Vec<(EdgeId, EdgeShape)> = body
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } if matches!(curve, Curve::Circle(_)) => {
                let written = Curve::Nurbs(Arc::new(curve.nurbs_over(*interval).unwrap()));
                Some((
                    e.id(),
                    EdgeShape::Curve {
                        curve: written,
                        interval: *interval,
                    },
                ))
            }
            _ => None,
        })
        .collect();
    assert!(rims.len() >= 10);
    let mut d = body.edit();
    for (id, shape) in rims {
        d.edge_mut(id).unwrap().shape = shape;
    }
    let (written, _) = d.finish(&Document::default()).unwrap();
    assert_five_holes(&written, &Frame::WORLD);
}

/// The pin's `sizes_are_alike_within_the_tolerance_and_a_boss_is_no_hole`: radii within the
/// resolution (1e-5) of the group's first are one size, radii past it are two. Its lengths and
/// its boss are in `scx-boolean`'s test.
#[test]
fn radii_are_alike_within_the_resolution() {
    let pair = |r: f64| {
        plate(
            &Frame::WORLD,
            vec![whole(10.0, 10.0, 3.0), whole(40.0, 10.0, r)],
        )
    };
    assert_eq!(counts(&like(&pair(3.0 + 0.9e-5))), [2]);
    assert_eq!(counts(&like(&pair(3.0 + 1.1e-5))), [1, 1]);
    assert_eq!(counts(&like(&pair(3.0 + 1e-3))), [1, 1]);
}

/// An edge recorded to 1e-3 on the plate's outside does not make holes of radius 3 and 3.0005
/// one size (one tolerance for the whole body would); the same record on a hole's own rim does,
/// since that hole's size is only known so far.
#[test]
fn only_a_features_own_accuracy_widens_its_size() {
    let body = plate(
        &Frame::WORLD,
        vec![whole(10.0, 10.0, 3.0), whole(40.0, 10.0, 3.0005)],
    );
    let loosened = |circle: bool| {
        let edge = body
            .edges()
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve, .. }
                    if matches!(curve, Curve::Circle(_)) == circle)
                    // An outside edge touches no hole.
                    && (circle || e.bounding_box().is_some_and(|b| b.max().y < 1.0))
            })
            .unwrap()
            .id();
        let mut d = body.edit();
        d.edge_mut(edge).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(mm(1e-3)).unwrap(),
            basis: Basis::Measured,
        }));
        d.finish(&Document::default()).unwrap().0
    };
    assert_eq!(counts(&like(&body)), [1, 1]);
    assert_eq!(counts(&like(&loosened(false))), [1, 1]);
    assert_eq!(counts(&like(&loosened(true))), [2]);
}

/// The pin's `a_hole_split_along_its_axis_is_one_feature`: a hole of radius 2 through 10, its
/// wall two bands that meet in a circle at height 4.
#[test]
fn a_hole_split_along_its_axis_is_one_feature() {
    let body = revolved_hole_plate(10.0, &[(2.0, 10.0), (2.0, 4.0), (2.0, 0.0)]);
    let groups = like(&body);
    assert_sizes(&groups, &[(1, 2.0, 10.0, true)]);
    assert_eq!(groups[0][0].faces.len(), 2);
}

/// A wall split along its axis into two halves is one hole, like the whole one beside it.
#[test]
fn a_hole_split_into_arcs_is_one_feature() {
    let c = pt(20.0, 20.0);
    let (a, b) = (pt(23.0, 20.0), pt(17.0, 20.0));
    let halves = vec![
        Segment::arc(c, a, b, Sense::Forward),
        Segment::arc(c, b, a, Sense::Forward),
    ];
    let groups = like(&plate(&Frame::WORLD, vec![halves, whole(50.0, 20.0, 3.0)]));
    assert_sizes(&groups, &[(2, 3.0, 8.0, true)]);
}

/// The pin's open half cylinder of `walls_not_closed_between_two_square_circles_are_left_out`:
/// the two ends of an obround slot, whose sides are lines. (Its slanted rim is a cut, in
/// `scx-boolean`'s test.)
#[test]
fn the_ends_of_a_slot_are_left_out() {
    let slot = vec![
        Segment::line(pt(23.0, 17.0), pt(23.0, 23.0)),
        Segment::arc(
            pt(20.0, 23.0),
            pt(23.0, 23.0),
            pt(17.0, 23.0),
            Sense::Forward,
        ),
        Segment::line(pt(17.0, 23.0), pt(17.0, 17.0)),
        Segment::arc(
            pt(20.0, 17.0),
            pt(17.0, 17.0),
            pt(23.0, 17.0),
            Sense::Forward,
        ),
    ];
    assert!(like(&plate(&Frame::WORLD, vec![slot])).is_empty());
}

/// A countersink (45 degrees, radius 2.5 to 4 over the top 1.5 of 2) is no part of the hole
/// under it: the feature is the wall, 0.5 long.
#[test]
fn a_countersink_does_not_lengthen_the_hole() {
    let body = revolved_hole_plate(2.0, &[(4.0, 2.0), (2.5, 0.5), (2.5, 0.0)]);
    assert_sizes(&like(&body), &[(1, 2.5, 0.5, true)]);
}

/// A cylinder standing alone is a boss.
#[test]
fn a_cylinder_is_a_boss() {
    let body = cylinder(&Frame::WORLD, mm(2.5), mm(2.0), &Document::default())
        .unwrap()
        .body;
    assert_sizes(&like(&body), &[(1, 2.5, 2.0, false)]);
}

/// The body's resolution: what a rim's heights and two walls' radii may differ by.
const Z: f64 = 1e-5;
const TAU: f64 = std::f64::consts::TAU;

/// How the slanted rim is written: the angles its arcs start at, going up (the wall's seam is at
/// the first), whether the arcs are made last to first, and whether each is written as one rational
/// quadratic rather than the ellipse.
#[derive(Debug, Clone)]
struct Cut {
    at: Vec<f64>,
    reversed: bool,
    written: bool,
}

impl Cut {
    fn equal(arcs: usize, phase: f64, reversed: bool) -> Self {
        Self {
            at: (0..arcs)
                .map(|i| phase + TAU / arcs as f64 * i as f64)
                .collect(),
            reversed,
            written: false,
        }
    }

    /// Rational arcs from these angles, in degrees.
    fn written(degrees: &[f64]) -> Self {
        Self {
            at: degrees.iter().map(|d| d.to_radians()).collect(),
            reversed: false,
            written: true,
        }
    }
}

/// A boss of radius 2 on z = 0 about the vertical through `x`, whose top is the plane
/// `z = height + rise (X - x) / 2`: its upper rim is the ellipse
/// `(x + 2 cos t, 2 sin t, height + rise cos t)`, exact on the wall and on the top. The wall's
/// frame stands at `z = foot`.
#[derive(Debug, Clone)]
struct Boss {
    x: f64,
    height: f64,
    rise: f64,
    foot: f64,
    cut: Cut,
}

fn slanted_boss(rise: f64, foot: f64, cut: Cut) -> Brep {
    bosses(&[Boss {
        x: 0.0,
        height: 8.0,
        rise,
        foot,
        cut,
    }])
}

fn bosses(all: &[Boss]) -> Brep {
    let mut b = common::Builder::new();
    for (i, boss) in all.iter().enumerate() {
        if i > 0 {
            b.new_solid();
        }
        add_boss(&mut b, boss);
    }
    b.finish()
}

fn add_boss(b: &mut common::Builder, boss: &Boss) {
    let Boss {
        x,
        height,
        rise,
        foot,
        ref cut,
    } = *boss;
    let slope = rise / 2.0;
    let (n, phase) = (cut.at.len(), cut.at[0]);
    let dir = |t: f64| Vec3::new(fmath::cos(t), fmath::sin(t), 0.0);
    let upright =
        |z: f64| Frame::new(Point3::new(x, 0.0, z), Vec3::new(0.0, 0.0, 1.0), dir(phase)).unwrap();
    let low = {
        let d = dir(phase);
        b.vertex([x + 2.0 * d.x, 2.0 * d.y, 0.0])
    };
    let base = b.arc(upright(0.0), 2.0, 0.0, TAU, [low, low]);
    let mut order: Vec<usize> = (0..n).collect();
    if cut.reversed {
        order.reverse();
    }
    let mut corner = vec![None; n];
    for &i in &order {
        let d = dir(cut.at[i]);
        corner[i] = Some(b.vertex([x + 2.0 * d.x, 2.0 * d.y, height + rise * d.x]));
    }
    let corner: Vec<VertexId> = corner.into_iter().map(Option::unwrap).collect();
    let tilted = Frame::new(
        Point3::new(x, 0.0, height),
        Vec3::new(-slope, 0.0, 1.0),
        Vec3::new(1.0, 0.0, slope),
    )
    .unwrap();
    let rim = Curve::Ellipse(
        Ellipse::new(
            tilted,
            mm(2.0 * fmath::hypot(1.0, slope)),
            mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let mut arcs = vec![None; n];
    for &i in &order {
        let end = cut.at.get(i + 1).copied().unwrap_or(phase + TAU);
        let over = Extent1d::new(cut.at[i], end).unwrap();
        let shape = if cut.written {
            // One span: `nurbs_over` would cut the ellipse at its quarters, so where it is
            // highest and lowest.
            let (mid, w) = (0.5 * (cut.at[i] + end), fmath::cos(0.5 * (end - cut.at[i])));
            let point = |t: f64, w: f64| {
                let d = dir(t) / w;
                [x + 2.0 * d.x, 2.0 * d.y, height + rise * d.x]
            };
            let points = vec![point(cut.at[i], 1.0), point(mid, w), point(end, 1.0)];
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let written = NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0])).unwrap();
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(written)),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            }
        } else {
            EdgeShape::Curve {
                curve: rim.clone(),
                interval: over,
            }
        };
        let ends = [corner[i], corner[(i + 1) % n]];
        arcs[i] = Some(b.draft.add_edge(EdgeGeom::new(shape, ends)).unwrap());
    }
    let arcs: Vec<EdgeId> = arcs.into_iter().map(Option::unwrap).collect();
    let down = Frame::new(
        Point3::new(x, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    b.face(
        Surface::Plane(Plane::new(down)),
        &[vec![(base, Sense::Reversed)]],
    );
    let top = Surface::Plane(Plane::new(tilted));
    b.face(top, &[arcs.iter().map(|&e| (e, Sense::Forward)).collect()]);
    let seam = b.line(low, corner[0]);
    let mut wall = vec![(base, Sense::Forward), seam];
    wall.extend(arcs.iter().rev().map(|&e| (e, Sense::Reversed)));
    wall.push((seam.0, seam.1.reversed()));
    let side = Surface::Cylinder(Cylinder::new(upright(foot), mm(2.0), Sense::Forward).unwrap());
    if cut.written {
        b.fitted_face(side, &[wall]);
    } else {
        b.face(side, &[wall]);
    }
}

/// A rim is judged whole. One that leans by `0.9 Z cos t` spans `1.8 Z` and is not square to the
/// axis, though each quarter of it spans only `0.9 Z`; one that spans `0.8 Z` in all is. Neither
/// depends on how the rim is cut, on where its seam is, on the order of its edges or on how far
/// off along the axis the wall's frame stands.
#[test]
fn a_slanted_rim_is_judged_whole_however_it_is_cut() {
    for foot in [0.0, -1e7] {
        for arcs in [1, 2, 4, 7] {
            for phase in [0.0, TAU / 8.0, 1.0] {
                for reversed in [false, true] {
                    let cut = Cut::equal(arcs, phase, reversed);
                    let slanted = like(&slanted_boss(0.9 * Z, foot, cut.clone()));
                    assert!(slanted.is_empty(), "{foot} {cut:?}: {slanted:?}");
                    // Its height is the middle of the whole rim's: 8, whichever arc is first.
                    let square = like(&slanted_boss(0.4 * Z, foot, cut.clone()));
                    assert_eq!(counts(&square), [1], "{foot} {cut:?}");
                    let f = &square[0][0];
                    assert!(
                        !f.inward
                            && f.radius == 2.0
                            && (f.length - 8.0).abs() < 2e-8
                            && fmath::hypot(f.origin.x, f.origin.y) < 1e-12,
                        "{foot} {cut:?}: {f:?}"
                    );
                }
            }
        }
    }
}

/// The rational quarters of a rim from -1 degree, and the same rim split where it is lowest and
/// where it is highest as well.
fn quarters() -> [Cut; 4] {
    [
        Cut::written(&[-1.0, 89.0, 179.0, 269.0]),
        Cut::written(&[-1.0, 89.0, 179.0, 180.0, 269.0]),
        Cut::written(&[-1.0, 0.0, 89.0, 179.0, 269.0]),
        Cut::written(&[-1.0, 0.0, 89.0, 179.0, 180.0, 269.0]),
    ]
}

/// A rim spanning `0.9996 Z` is square to the axis within `Z`, though the control points of its
/// rational quarters span `1.001 Z`; one spanning `1.0004 Z` is not. Neither moves with a split
/// where the rim is lowest or highest, which narrows the control points and not the rim.
#[test]
fn a_rim_near_the_limit_is_judged_by_its_heights_and_not_by_its_control_points() {
    for cut in quarters() {
        let square = like(&slanted_boss(0.4998 * Z, 0.0, cut.clone()));
        assert_eq!(counts(&square), [1], "{cut:?}");
        assert!((square[0][0].length - 8.0).abs() < Z / 1024.0, "{cut:?}");
        let slanted = like(&slanted_boss(0.5002 * Z, 0.0, cut.clone()));
        assert!(slanted.is_empty(), "{cut:?}: {slanted:?}");
    }
}

/// A boss 8 long whose rim leans by `0.4 Z` beside a square one of length `8 + 1.00015 Z`: two
/// sizes, and with `8 + 0.99985 Z` one, in either order. Split where the rim is lowest only, the
/// middle of its control points is `0.0003 Z` up, more than what is left to either limit.
#[test]
fn a_length_near_the_limit_does_not_move_with_a_split() {
    for cut in quarters() {
        for (more, want) in [(1.00015, vec![1, 1]), (0.99985, vec![2])] {
            let leaning = Boss {
                x: 0.0,
                height: 8.0,
                rise: 0.4 * Z,
                foot: 0.0,
                cut: cut.clone(),
            };
            let square = Boss {
                x: 10.0,
                height: 8.0 + more * Z,
                rise: 0.0,
                foot: 0.0,
                cut: Cut::equal(1, 0.0, false),
            };
            let groups = like(&bosses(&[leaning.clone(), square.clone()]));
            assert_eq!(counts(&groups), want, "{more} {cut:?}");
            let groups = like(&bosses(&[square, leaning]));
            assert_eq!(counts(&groups), want, "{more} {cut:?}");
        }
    }
}

/// Lengths 8, `8 + 0.9 Z` and `8 + 1.8 Z`: the middle one is like both others and they are not
/// like each other. Grouping goes by the first feature, so met first the middle one takes both,
/// and met last it goes with the first.
#[test]
fn grouping_a_chain_of_lengths_goes_by_the_first() {
    let of = |lengths: [f64; 3]| {
        let all: Vec<Boss> = lengths
            .iter()
            .zip([0.0, 10.0, 20.0])
            .map(|(l, x)| Boss {
                x,
                height: 8.0 + l * Z,
                rise: 0.0,
                foot: 0.0,
                cut: Cut::equal(1, 0.0, false),
            })
            .collect();
        counts(&like(&bosses(&all)))
    };
    assert_eq!(of([0.9, 0.0, 1.8]), [3]);
    assert_eq!(of([0.0, 0.9, 1.8]), [1, 2]);
    assert_eq!(of([0.0, 1.8, 0.9]), [1, 2]);
}

/// One band of a stack: its cylinder's radius, how far its axis leans from z about the band's
/// upper rim, and the height of its upper rim.
#[derive(Debug, Clone, Copy)]
struct Band {
    radius: f64,
    lean: f64,
    top: f64,
}

/// A pin standing on z = 0 whose wall is `bands` from the bottom up, their faces made in the
/// order `order`. Two bands meet in the circle of their mean radius, square to z, and the
/// lowest rim lies on the first band's axis.
fn stack(bands: &[Band], order: &[usize]) -> Brep {
    let mut b = common::Builder::new();
    let x = Vec3::new(1.0, 0.0, 0.0);
    let n = bands.len();
    let mut rims = Vec::new();
    for i in 0..=n {
        let (r, at, z) = if i == 0 {
            let f = bands[0];
            (f.radius, -fmath::tan(f.lean) * f.top, 0.0)
        } else {
            let (below, above) = (bands[i - 1], bands[i.min(n - 1)]);
            (0.5 * below.radius + 0.5 * above.radius, 0.0, below.top)
        };
        let v = b.vertex([at + r, 0.0, z]);
        let frame = Frame::new(Point3::new(at, 0.0, z), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        rims.push((b.arc(frame, r, 0.0, TAU, [v, v]), v, frame));
    }
    let foot = Frame::new(rims[0].2.origin(), Vec3::new(0.0, 0.0, -1.0), x).unwrap();
    b.face(
        Surface::Plane(Plane::new(foot)),
        &[vec![(rims[0].0, Sense::Reversed)]],
    );
    b.face(
        Surface::Plane(Plane::new(rims[n].2)),
        &[vec![(rims[n].0, Sense::Forward)]],
    );
    for &i in order {
        let band = bands[i];
        let axis = Vec3::new(fmath::sin(band.lean), 0.0, fmath::cos(band.lean));
        let frame = Frame::new(Point3::new(0.0, 0.0, band.top), axis, x).unwrap();
        let (low, high) = (rims[i], rims[i + 1]);
        let seam = b.line(low.1, high.1);
        b.fitted_face(
            Surface::Cylinder(Cylinder::new(frame, mm(band.radius), Sense::Forward).unwrap()),
            &[vec![
                (low.0, Sense::Forward),
                seam,
                (high.0, Sense::Reversed),
                (seam.0, seam.1.reversed()),
            ]],
        );
    }
    b.finish()
}

/// Three bands whose radii go up by `0.9 Z` agree in turn, and the ends differ by `1.8 Z`: they
/// are no one cylinder, whichever face comes first and whichever radius is in the middle. Going
/// up by `0.4 Z` they are one, with the same numbers for every order.
#[test]
fn a_feature_is_one_cylinder_and_not_a_chain_of_them() {
    let orders = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    let bands = |step: f64| {
        [0, 1, 2].map(|i| Band {
            radius: 2.0 + step * f64::from(i),
            lean: 0.0,
            top: 3.0 * f64::from(i + 1),
        })
    };
    let mut seen: Option<RoundFeature> = None;
    for order in orders {
        let chain = like(&stack(&bands(0.9 * Z), &order));
        assert!(chain.is_empty(), "{order:?}: {chain:?}");
        let one = like(&stack(&bands(0.4 * Z), &order));
        assert_eq!(counts(&one), [1], "{order:?}");
        let mut f = one[0][0].clone();
        assert_eq!(f.faces.len(), 3);
        assert!((f.length - 9.0).abs() < 1e-9 && (f.radius - 2.0).abs() <= 0.8 * Z + 1e-12);
        f.faces.clear();
        assert_eq!(*seen.get_or_insert_with(|| f.clone()), f, "{order:?}");
    }
}

/// A short band under a long one, its axis leaning about the rim they share. Leaning by 2e-6 it
/// stays within `Z` of the long band's axis over itself, and the long band leaves the short one's
/// by `20 Z`: two features, whichever face is first. Leaning by 2e-8 they are one.
#[test]
fn a_short_wall_beside_a_long_one_is_compared_over_both() {
    let bands = |lean: f64| {
        [
            Band {
                radius: 2.0,
                lean,
                top: 1.0,
            },
            Band {
                radius: 2.0,
                lean: 0.0,
                top: 101.0,
            },
        ]
    };
    for order in [[0, 1], [1, 0]] {
        assert_sizes(
            &like(&stack(&bands(2e-6), &order)),
            &[(1, 2.0, 1.0, false), (1, 2.0, 100.0, false)],
        );
        assert_sizes(
            &like(&stack(&bands(2e-8), &order)),
            &[(1, 2.0, 101.0, false)],
        );
    }
}

#[test]
fn like_features_charges_the_budget_and_polls_the_stop() {
    let body = five_holes(&Frame::WORLD);
    let e = like_features(&body, &mut Budget::new(2), &Stop::new());
    assert!(matches!(e, Err(BodyqError::Exhausted { .. })), "{e:?}");
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        like_features(&body, &mut Budget::unlimited(), &stop),
        Err(BodyqError::Cancelled)
    );
}
