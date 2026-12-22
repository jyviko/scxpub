// Written for solidcorex. Apache-2.0.
//! PF6447, PF6166: a round exactly as wide as its face, on NURBS faces. Its rail then lies on
//! the face's far edge, along part of it where the rounded edge is shorter than the face (a
//! notch over a lip). That part of the edge is the rail: one edge between the round and the
//! face across, and the edge is cut where the rail stops.
//!
//! **The body.** The block `x` 0..100, `y` 0..40, `z` 0..`top`, less a notch `y` 0..10,
//! `z` 20..40. At `top` 40 the notch is open upwards and leaves one lip under it; at `top` 60
//! there is a lip on either side. The vertical edge of the notch's wall `y` = 10 with the end
//! `x` = 100, `z` 20..40, is rounded by 30, the end's width past the wall.
//!
//! **Truth.** The round takes a quarter-round corner's section, `k r²` with `k = 1 - π/4`,
//! along the edge's 20, ended by the lips' planes. It meets the end `x` = 100 on the line
//! `y` = 40, the end's far edge, so between the lips nothing of the end is left: with one lip
//! the end keeps its part under the lip's plane, with two it is two faces, one each side.
//!
//! **Counts.** Rounding takes the edge's two vertices and adds a foot at each end of each
//! rail; at 30 the feet on the end's far edge at the block's own corners are those corners.
//! `E = V + F - 2` throughout.
//!
//! - One lip, 8 faces and 12 vertices: at 30, three new feet (the fourth is the corner
//!   `(100, 40, 40)`) and the round, 9 faces, 13 vertices, 20 edges. Short of 30, four new
//!   feet: 14 vertices, 21 edges.
//! - Two lips, 10 faces and 16 vertices: four new feet either way, 18 vertices. At 30 the end
//!   is two faces, so 12 faces and 28 edges; short of 30 it is one, 11 and 27.
//!
//! **Two rails on one edge, one rail on two edges.** The block of `z` 0..100 with the notch
//! at `z` 20..40 and again at 60..80 has 14 faces and 24 vertices; both notch edges rounded by
//! 30 rest on the one far edge, in two runs, and part the end in three: 18 faces, 28 vertices,
//! 44 edges, either edge asked first. With two lips and a wedge on the back over `z` 30..60 (its
//! faces' section the triangle `(100, 40)`, `(0, 40)`, `(0, 60)`), the end's far edge is two
//! edges met at `z` 30, inside the rail: the rail is cut there.
//!
//! **The zone.** Within the model's zone the strip of the end left beside the rail has no
//! width, and the rail is the edge. The size asked decides that, not the rail as built. Five zones wide it is face and is kept. In between, its
//! short side may be no longer than the reach at which the insert makes two new vertices one,
//! and the strip closes on that, on both kinds of face: at two zones scx and the pin close it.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean_with};
use scx_brep::op::{Cx, MergeFaces, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

const K: f64 = 1.0 - PI / 4.0;

/// The exact rational images' volume converges to the analytic one within this.
const REL: f64 = 1e-9;

fn with_cx<T>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The `(y, z)` outline `pts` swept along `x` from 0 to 100.
fn prism(pts: &[[f64; 2]]) -> Brep {
    let p = |k: usize| Point2::new(pts[k % pts.len()][0], pts[k % pts.len()][1]);
    let segs = (0..pts.len())
        .map(|k| Segment::line(p(k), p(k + 1)))
        .collect();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    with_cx(Settings::new(), |cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(100.0));
        scx_make::extrude(&region, &frame, span, cx).unwrap().body
    })
}

/// The block with the lip under the notch only.
fn one_lip() -> Brep {
    prism(&[
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 40.0],
        [10.0, 40.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ])
}

/// The block with a lip on either side of the notch.
fn two_lips() -> Brep {
    prism(&[
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 60.0],
        [0.0, 60.0],
        [0.0, 40.0],
        [10.0, 40.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ])
}

/// The block 100 high with two notches, `z` 20..40 and 60..80.
fn two_notches() -> Brep {
    prism(&[
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 100.0],
        [0.0, 100.0],
        [0.0, 80.0],
        [10.0, 80.0],
        [10.0, 60.0],
        [0.0, 60.0],
        [0.0, 40.0],
        [10.0, 40.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ])
}

/// [`two_lips`] with the wedge on its back over `z` 30..60.
fn split_far_edge() -> Brep {
    let p = [[100.0, 40.0], [0.0, 60.0], [0.0, 40.0]].map(|[x, y]| Point2::new(x, y));
    let segs = (0..3)
        .map(|k| Segment::line(p[k], p[(k + 1) % 3]))
        .collect();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 30.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(Settings::new(), |cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(30.0));
        let wedge = scx_make::extrude(&region, &frame, span, cx).unwrap().body;
        let merge = MergeFaces::AcrossOperandEdges;
        boolean_with(&two_lips(), &wedge, BooleanOp::Union, merge, cx)
            .unwrap()
            .body
    })
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_at(b: &Brep, p: Point3) -> EdgeId {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(((curve.point(interval.mid()) - p).length(), e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// `b` with its end edge on the notch rounded by `r`, geometry promotion disabled where `off`.
fn rounded(b: &Brep, r: f64, proofs: Proofs, off: bool, what: &str) -> Brep {
    rounded_at(b, &[30.0], r, proofs, off)
        .unwrap_or_else(|e| panic!("{what}: {e}"))
        .done
        .body
}

/// `b` with its end edges on the notches at the heights `at` rounded by `r`, asked in that
/// order.
fn rounded_at(
    b: &Brep,
    at: &[f64],
    r: f64,
    proofs: Proofs,
    off: bool,
) -> Result<Blended, InsertError> {
    let settings = Settings::new()
        .with_geometry_promotion_disabled(off)
        .with_proofs(proofs);
    let ask = BlendAsk {
        edges: at
            .iter()
            .map(|z| edge_at(b, Point3::new(100.0, 10.0, *z)))
            .collect(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    with_cx(settings, |cx| blend(b, &[ask], cx))
}

/// `b`'s end edge on the notch rounded by `r` in both proof modes, geometry promotion on and
/// off: a clean solid of volume `before - 20 k r²` with `counts` (faces, edges, vertices).
fn rounds_to(b: &Brep, before: f64, r: f64, counts: [usize; 3], what: &str) {
    rounds_all_to(b, before, &[30.0], r, counts, what);
}

/// [`rounds_to`] for the end edges at the heights `at`, asked in that order.
fn rounds_all_to(b: &Brep, before: f64, at: &[f64], r: f64, counts: [usize; 3], what: &str) {
    let n = at.len() as f64;
    // a strip `30 - r` within the zone is closed on the far edge: the faces' integral lacks
    // at most the strip, over the edge's 20 and the round's 30
    let strip = 30.0 - r;
    let left_out = if strip <= b.resolution().zone().mm() {
        n * 20.0 * 30.0 * strip
    } else {
        0.0
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for off in [true, false] {
            let what = format!("{what} r {r} {proofs:?} promotion off {off}");
            let out = rounded_at(b, at, r, proofs, off)
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .done
                .body;
            let found = with_cx(Settings::new(), |cx| {
                scx_check::check(&out, cx, Scope::Full)
            })
            .unwrap();
            assert!(found.is_clean(), "{what}: {found:?}");
            assert_eq!(found.class, Class::Solid, "{what}");
            let got = [
                out.faces().count(),
                out.edges().count(),
                out.vertices().count(),
            ];
            assert_eq!(got, counts, "{what}: faces, edges, vertices");
            let v = volume(
                &out,
                RelAccuracy::new(1e-12).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let want = before - n * 20.0 * K * r * r;
            assert!(
                (v - want).abs() <= REL * want + left_out,
                "{what}: volume {v:.9} against {want:.9}"
            );
        }
    }
}

/// The lab's `none_f2_30` on NURBS faces: the rail runs from the far edge's top down to the
/// lip's plane, the end of the edge below it left.
#[test]
fn a_rail_along_one_end_of_the_far_edge_is_that_part_of_it() {
    let nurbs = scx_bodyq::nurbs_twin(&one_lip(), &[]).unwrap().body;
    rounds_to(&nurbs, 140_000.0, 30.0, [9, 20, 13], "one lip");
}

/// The rail along the middle of the far edge: the end is parted into a face on each lip.
#[test]
fn a_rail_along_the_middle_of_the_far_edge_parts_the_face() {
    let nurbs = scx_bodyq::nurbs_twin(&two_lips(), &[]).unwrap().body;
    rounds_to(&nurbs, 220_000.0, 30.0, [12, 28, 18], "two lips");
}

/// A strip of the end left beside the rail (0.1 wide): the far edge stays whole, and the
/// end keeps its strip.
#[test]
fn a_rail_short_of_the_far_edge_leaves_it_whole() {
    let nurbs = scx_bodyq::nurbs_twin(&one_lip(), &[]).unwrap().body;
    rounds_to(&nurbs, 140_000.0, 29.9, [9, 21, 14], "one lip");
    let nurbs = scx_bodyq::nurbs_twin(&two_lips(), &[]).unwrap().body;
    rounds_to(&nurbs, 220_000.0, 29.9, [11, 27, 18], "two lips");
}

/// The farthest any vertex of either body stands from the other's nearest; as many in each.
fn vertices_apart(a: &Brep, b: &Brep) -> f64 {
    let points = |x: &Brep| {
        x.vertices()
            .map(scx_brep::Vertex::point)
            .collect::<Vec<Point3>>()
    };
    let (pa, pb) = (points(a), points(b));
    assert_eq!(pa.len(), pb.len());
    let far = |from: &[Point3], to: &[Point3]| {
        from.iter()
            .map(|p| {
                to.iter()
                    .map(|q| (*p - *q).length())
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    };
    far(&pa, &pb).max(far(&pb, &pa))
}

/// A plane's resting rail is read as off the face before the round is built (`trace::rest`),
/// a NURBS face's is joined to the edge in the insert: the same body, vertex for vertex.
#[test]
fn the_analytic_and_the_nurbs_bodies_are_one() {
    for (b, before, counts, what) in [
        (one_lip(), 140_000.0, [9, 20, 13], "one lip"),
        (two_lips(), 220_000.0, [12, 28, 18], "two lips"),
    ] {
        rounds_to(&b, before, 30.0, counts, what);
        let zone = b.resolution().zone().mm();
        let nurbs = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let [x, y] = [&b, &nurbs].map(|b| rounded(b, 30.0, proofs, true, what));
            let apart = vertices_apart(&x, &y);
            assert!(apart <= zone, "{what} {proofs:?}: {apart}");
        }
    }
}

/// On both kinds of face alike a strip of five zones is kept and one of half a zone is not.
#[test]
fn a_strip_within_the_zone_is_closed_and_a_wider_one_is_kept() {
    let exact = one_lip();
    let zone = exact.resolution().zone().mm();
    let nurbs = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
    for (b, what) in [(&exact, "analytic"), (&nurbs, "nurbs")] {
        rounds_to(b, 140_000.0, 30.0 - 5.0 * zone, [9, 21, 14], what);
        rounds_to(b, 140_000.0, 30.0 - 0.5 * zone, [9, 20, 13], what);
    }
}

/// Two rails on one far edge, in two runs: the second run's cuts are on the edge the first
/// has cut already. Either notch asked first, on both kinds of face.
#[test]
fn two_rails_on_one_far_edge_cut_it_in_either_order() {
    let exact = two_notches();
    let nurbs = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
    for (b, what) in [(&exact, "analytic"), (&nurbs, "nurbs")] {
        for at in [[30.0, 70.0], [70.0, 30.0]] {
            let what = format!("two notches, {what}, {at:?}");
            rounds_all_to(b, 360_000.0, &at, 30.0, [18, 44, 28], &what);
        }
    }
}

/// One rail on two far edges that meet inside it: the rail is cut where they meet. The wedge
/// adds 1000 x 30; before the round the body has 12 faces and 19 vertices (the wedge's five
/// new corners less the block's back corner at `(0, 40, 60)`, now inside an edge), after it
/// one face more for the round and one for the parted end, and the four feet less the edge's
/// two vertices.
#[test]
fn a_rail_on_two_far_edges_is_cut_where_they_meet() {
    let exact = split_far_edge();
    let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
    assert_eq!(counts(&exact), [12, 29, 19]);
    let nurbs = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
    for (b, what) in [(&exact, "analytic"), (&nurbs, "nurbs")] {
        rounds_to(b, 250_000.0, 30.0, [14, 33, 21], what);
    }
}

/// The lengths of the edges of `b` along the line `x` = 100, `y` = 40, shortest first.
fn along_far_line(b: &Brep) -> Vec<f64> {
    let mut out: Vec<f64> = b
        .edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t));
                let on = |p: Point3| (p.x - 100.0).abs() < 1e-9 && (p.y - 40.0).abs() < 1e-9;
                (on(p) && on(q)).then(|| (p - q).length())
            }
            EdgeShape::Collapsed => None,
        })
        .collect();
    out.sort_by(f64::total_cmp);
    out
}

/// A strip of exactly one zone: 30 less the size is under the zone by a rounding, so the rail
/// is the far edge, cut at the lip. The rail built stands a rounding inside the zone or past
/// it by the proof mode; the size asked decides, and the body is one in both. The next size
/// down is past the zone by a rounding, and its far edge stays whole, as at two zones: the
/// curves at both sizes are within a rounding of each other.
#[test]
fn a_strip_of_the_zone_itself_is_closed_in_both_modes_and_the_next_size_down_is_not() {
    let exact = one_lip();
    let zone = exact.resolution().zone().mm();
    let nurbs = scx_bodyq::nurbs_twin(&exact, &[]).unwrap().body;
    let at = 30.0 - zone;
    for (b, what) in [(&exact, "analytic"), (&nurbs, "nurbs")] {
        for (r, far) in [
            (at, vec![20.0, 20.0]),
            (at.next_down(), vec![40.0]),
            (30.0 - 2.0 * zone, vec![40.0]),
        ] {
            rounds_to(b, 140_000.0, r, [9, 20, 13], what);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for off in [true, false] {
                    let what = format!("{what} r {r} {proofs:?} promotion off {off}");
                    let got = along_far_line(&rounded(b, r, proofs, off, &what));
                    assert_eq!(got.len(), far.len(), "{what}: {got:?}");
                    let same = got.iter().zip(&far).all(|(a, b)| (a - b).abs() < 1e-9);
                    assert!(same, "{what}: {got:?}");
                }
            }
        }
    }
}

/// Two rails joined to one far edge in one insert, one a strip of the zone itself from it and
/// one on it: only the first's piece of the edge may stand past the zone, and by no more than
/// a fit's share.
#[test]
fn a_join_at_the_zone_widens_no_other_edge() {
    let nurbs = scx_bodyq::nurbs_twin(&two_notches(), &[]).unwrap().body;
    let zone = nurbs.resolution().zone().mm();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new()
            .with_geometry_promotion_disabled(true)
            .with_proofs(proofs);
        let asks = [(30.0, 30.0 - zone), (70.0, 30.0)].map(|(z, r)| BlendAsk {
            edges: vec![edge_at(&nurbs, Point3::new(100.0, 10.0, z))],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        });
        let out = with_cx(settings, |cx| blend(&nurbs, &asks, cx))
            .unwrap_or_else(|e| panic!("{proofs:?}: {e}"))
            .done
            .body;
        let found = with_cx(Settings::new(), |cx| {
            scx_check::check(&out, cx, Scope::Full)
        })
        .unwrap();
        assert!(found.is_clean(), "{proofs:?}: {found:?}");
        assert_eq!(along_far_line(&out).len(), 5, "{proofs:?}");
        let joined = edge_at(&out, Point3::new(100.0, 40.0, 30.0));
        let mut past = Vec::new();
        for e in out.edges() {
            let acc = e.geometry().accuracy.as_deref();
            let acc = acc.map_or(0.0, |r| r.acc.length().mm());
            if acc > zone {
                past.push((e.id(), acc));
            }
        }
        assert!(
            past.iter().all(|(e, a)| *e == joined && *a <= zone * 1.002),
            "{proofs:?}: {past:?}, the joined edge {joined}"
        );
        if proofs.proves() {
            assert_eq!(past.len(), 1, "{past:?}");
        }
    }
}

/// A block `x` 0..100, `y` -50..40, `z` 0..20, and on it to `z` 40 the part of it past a wall
/// from `(100, 10)` to `(0, -40)`: the wall stands to the end `x` = 100 at an angle whose
/// cosine is `-1 / sqrt(5)`, so a ball of radius `r` in the edge between them touches the end
/// `r (sqrt(5) - 1) / 2` from it.
fn slanting_wall() -> Brep {
    let up = |pts: &[[f64; 2]], z: [f64; 2]| {
        let p = |k: usize| Point2::new(pts[k % pts.len()][0], pts[k % pts.len()][1]);
        let segs = (0..pts.len())
            .map(|k| Segment::line(p(k), p(k + 1)))
            .collect();
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        with_cx(Settings::new(), |cx| {
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            let span = Span::new(Length::from_mm(z[0]), Length::from_mm(z[1]));
            scx_make::extrude(&region, &frame, span, cx).unwrap().body
        })
    };
    let base = up(
        &[[0.0, -50.0], [100.0, -50.0], [100.0, 40.0], [0.0, 40.0]],
        [0.0, 20.0],
    );
    let top = up(
        &[[0.0, -40.0], [100.0, 10.0], [100.0, 40.0], [0.0, 40.0]],
        [20.0, 40.0],
    );
    with_cx(Settings::new(), |cx| {
        let merge = MergeFaces::AcrossOperandEdges;
        boolean_with(&base, &top, BooleanOp::Union, merge, cx)
            .unwrap()
            .body
    })
}

/// At a wedge that is not square no double is the size of a strip of exactly one zone: the
/// distance the ask gives is known to a few roundings, and where those hold the zone the
/// round is refused, alike in both modes, naming the end, its far edge and the rounded edge.
/// A thousandth of the zone to either side it is decided, and builds.
#[test]
fn a_strip_not_told_from_the_zone_is_refused_naming_the_face_and_both_edges() {
    let nurbs = scx_bodyq::nurbs_twin(&slanting_wall(), &[]).unwrap().body;
    let zone = nurbs.resolution().zone().mm();
    let far = edge_at(&nurbs, Point3::new(100.0, 40.0, 20.0));
    let asked = edge_at(&nurbs, Point3::new(100.0, 10.0, 30.0));
    let size = |strip: f64| (30.0 - strip) * 2.0 / (5.0_f64.sqrt() - 1.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let e = rounded_at(&nurbs, &[30.0], size(zone), proofs, true).unwrap_err();
        let InsertError::RestUnsettled {
            face,
            edge,
            of,
            gap: Ok(gap),
        } = &e
        else {
            panic!("{proofs:?}: {e}");
        };
        assert_eq!((*edge, *of), (far, asked), "{proofs:?}");
        let on = |x: EdgeId| nurbs.edge(x).unwrap().fins().any(|f| f.face == *face);
        assert!(on(far) && on(asked), "{proofs:?}: {face}");
        assert!(
            gap.lower() <= zone && zone < gap.upper(),
            "{proofs:?}: {gap:?}"
        );
        assert!(gap.width() < 1e-12, "{proofs:?}: {gap:?}");
        for (share, pieces) in [(0.999, 2), (1.001, 1)] {
            let out = rounded(&nurbs, size(share * zone), proofs, true, "slanting wall");
            let found = with_cx(Settings::new(), |cx| {
                scx_check::check(&out, cx, Scope::Full)
            })
            .unwrap();
            assert!(found.is_clean(), "{proofs:?} {share}: {found:?}");
            let got = along_far_line(&out);
            assert_eq!(got.len(), pieces, "{proofs:?} {share}: {got:?}");
        }
    }
}

/// `b` with its face from `x` = 0 along the edge asked on the bilinear net through `from`,
/// `to` and `beyond` (`x` and `y`), over `z` 20..40, a knot at each: the face lies on the first
/// span, up to its end or short of it, and no face reaches the second.
fn wall_on(b: &Brep, [from, to, beyond]: [[f64; 2]; 3]) -> Brep {
    let edge = b.edge(edge_at(b, Point3::new(100.0, 10.0, 30.0))).unwrap();
    let wall = edge
        .fins()
        .map(|f| f.face)
        .find(|f| {
            b.edges()
                .filter(|e| e.fins().any(|g| g.face == *f))
                .any(|e| e.start().point().x < 1.0)
        })
        .unwrap();
    let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = [from, to, beyond].map(|[x, y]| [[x, y, 20.0], [x, y, 40.0]]);
    let net = Net::new(3, 2, rows.concat()).unwrap();
    let patch = NurbsSurface::new(u, v, net, None).unwrap();
    let mut draft = b.clone().into_draft();
    draft.face_mut(wall).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(patch));
    let doc = Document::default();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    draft
        .write_pcurves_fitting(wall, &doc, Proofs::Prove, &mut budget, &stop)
        .unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// `b` rounded by `r` in both proof modes: clean, with the far line in `pieces` edges.
fn rounds_with(b: &Brep, r: f64, pieces: usize, what: &str) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("{what} r {r} {proofs:?}");
        let out = rounded(b, r, proofs, true, &what);
        let found = with_cx(Settings::new(), |cx| {
            scx_check::check(&out, cx, Scope::Full)
        })
        .unwrap();
        assert!(found.is_clean(), "{what}: {found:?}");
        let got = along_far_line(&out);
        assert_eq!(got.len(), pieces, "{what}: {got:?}");
    }
}

/// The wall's surface goes on past the edge, where no face lies on it, straight or turned: the
/// same body, so the same round. At this size the strip is 1e-9 mm short of the zone,
/// `r (sqrt(1 + m²) - m)` at the wall's own slope `m` of 1/2, and past it at the slope of the
/// whole net, 0.5000000001. The turn is at the edge, or 20 past it.
#[test]
fn a_wall_s_surface_past_its_face_does_not_move_the_size_a_rail_joins_at() {
    let b = scx_bodyq::nurbs_twin(&slanting_wall(), &[]).unwrap().body;
    for to in [[100.0, 10.0], [120.0, 20.0]] {
        for beyond in [60.0, 60.000_000_02] {
            let b = wall_on(&b, [[0.0, -40.0], to, [200.0, beyond]]);
            let what = format!("knot at {to:?}, beyond {beyond}");
            rounds_with(&b, 48.541_003_483_774_986, 2, &what);
        }
    }
}

/// A wall square to the end is read to the last bit wherever its surface goes past its face:
/// a strip of the zone itself is closed, and at the next size down it is not.
#[test]
fn a_square_wall_whose_surface_turns_past_its_face_is_read_to_the_last_bit() {
    let b = scx_bodyq::nurbs_twin(&one_lip(), &[]).unwrap().body;
    let at = 30.0 - b.resolution().zone().mm();
    for to in [100.0, 120.0] {
        for beyond in [10.0, 10.5] {
            let b = wall_on(&b, [[0.0, 10.0], [to, 10.0], [200.0, beyond]]);
            let what = format!("knot at {to}, beyond {beyond}");
            rounds_with(&b, at, 2, &what);
            rounds_with(&b, at.next_down(), 1, &what);
        }
    }
}
