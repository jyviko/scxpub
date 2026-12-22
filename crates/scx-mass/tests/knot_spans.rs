// Written for solidcorex. Apache-2.0.
//! The pin's #2091 (`issue_2091_precise_volume_spans`): where a NURBS surface's derivatives
//! jump at a knot, the integrals must split there and never take a piece's end from the
//! span beyond it. Here a block's top face is replaced by a NURBS surface with the same
//! boundary and a bump inside it, C0 at a double v knot (its v derivative jumps) and C1 at
//! a simple u knot; the volume holds accuracies 1e-9 to 1e-12 against its closed form and
//! the area against tensor Gauss-Legendre, knot span by knot span.
//!
//! The Kronrod rules never evaluate a piece's end (their nodes are interior), so the pin's
//! second check (a piece's end evaluated in its own span) has no counterpart here.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::record::UseGeom;
use scx_brep::{Brep, Document, FaceId, FaceSide};
use scx_curve::Curve2;
use scx_mass::{MassSpec, RelAccuracy, area, face_area, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::made::{Span, extrude};
use scx_testkit::bodies::{Kind, generate};

/// The bump's height.
const H: f64 = 0.4;
/// The u knots (degree 2, a simple knot at 0.4) and the bump's u coefficients.
const U: [f64; 7] = [0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0];
const CU: [f64; 4] = [0.0, 1.0, 0.6, 0.0];
/// The v knots (degree 2, a double knot at 0.5: C0) and the bump's v coefficients.
const V: [f64; 8] = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
const CV: [f64; 5] = [0.0, 1.0, 0.3, 0.8, 0.0];

/// The degree-`p` Greville abscissae of `knots`, each basis function's integral, over the
/// face's `[lo, hi]` (the knots are on `[0, 1]`).
fn greville(p: usize, knots: &[f64], lo: f64, hi: f64) -> (Vec<f64>, Vec<f64>) {
    let s = |t: f64| lo + t * (hi - lo);
    let n = knots.len() - p - 1;
    let xi = (0..n)
        .map(|i| s(knots[i + 1..=i + p].iter().sum::<f64>() / p as f64))
        .collect();
    let int = (0..n)
        .map(|i| (knots[i + p + 1] - knots[i]) * (hi - lo) / (p + 1) as f64)
        .collect();
    (xi, int)
}

/// The seed-0 block with its top face bumped; the signed volume the bump adds.
fn bumped() -> (Brep, FaceId, f64) {
    bumped_on((2, &U, &CU), (2, &V, &CV))
}

/// The seed-0 block with its top face bumped by `H` times the products of the coefficients
/// on a net of the given degrees and unit knots; the signed volume the bump adds.
fn bumped_on(
    (pu, u_knots, cu): (usize, &[f64], &[f64]),
    (pv, v_knots, cv): (usize, &[f64], &[f64]),
) -> (Brep, FaceId, f64) {
    let doc = Document::default();
    // The same seed twice: one finished to find the top face, the other bumped.
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let top = found
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
        .unwrap();
    let id = top.id();
    let uv = top.uv_box().unwrap();
    let outward = top.shell(FaceSide::Back).region().is_solid();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let rec = d.face_mut(id).unwrap();
    let Surface::Plane(plane) = rec.surface.clone() else {
        panic!("the block's top is a plane");
    };
    let flat = Surface::Plane(plane);
    let at = |u: f64, v: f64| flat.point(Point2::new(u, v));
    let p0 = at(0.0, 0.0);
    let normal = (at(1.0, 0.0) - p0)
        .cross(at(0.0, 1.0) - p0)
        .normalized()
        .unwrap();
    let n: Vec3 = normal.into();
    let (xu, iu) = greville(pu, u_knots, uv.x_min(), uv.x_max());
    let (xv, iv) = greville(pv, v_knots, uv.y_min(), uv.y_max());
    let mut pts = Vec::new();
    for (i, &u) in xu.iter().enumerate() {
        for (j, &v) in xv.iter().enumerate() {
            let p = at(u, v) + n * (H * cu[i] * cv[j]);
            pts.push([p.x, p.y, p.z]);
        }
    }
    let scale = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let ku = KnotVector::new(pu, scale(u_knots, uv.x_min(), uv.x_max())).unwrap();
    let kv = KnotVector::new(pv, scale(v_knots, uv.y_min(), uv.y_max())).unwrap();
    let net = Net::new(xu.len(), xv.len(), pts).unwrap();
    rec.surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
    let added: f64 = H
        * iu.iter().zip(cu).map(|(a, c)| a * c).sum::<f64>()
        * iv.iter().zip(cv).map(|(a, c)| a * c).sum::<f64>();
    let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let sign = if outward { 1.0 } else { -1.0 };
    (b, id, sign * added)
}

/// Gauss-Legendre nodes and weights on `[-1, 1]` (Newton on `P_n`).
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = fmath::cos(std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5));
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The surface's area span by span, 24 points a span each way.
fn reference_area(s: &Surface, ku: &[f64], kv: &[f64]) -> f64 {
    let gl = gauss_legendre(24);
    let spans = |k: &[f64]| -> Vec<(f64, f64)> {
        k.windows(2)
            .filter(|w| w[0] < w[1])
            .map(|w| (w[0], w[1]))
            .collect()
    };
    let mut sum = 0.0;
    for (u0, u1) in spans(ku) {
        for (v0, v1) in spans(kv) {
            for &(x, wx) in &gl {
                for &(y, wy) in &gl {
                    let u = u0 + 0.5 * (x + 1.0) * (u1 - u0);
                    let v = v0 + 0.5 * (y + 1.0) * (v1 - v0);
                    let j = s.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
                    let c = j.get(1, 0).unwrap().cross(j.get(0, 1).unwrap()).length();
                    sum += wx * wy * c * 0.25 * (u1 - u0) * (v1 - v0);
                }
            }
        }
    }
    sum
}

#[test]
fn a_volume_across_a_c0_knot_holds_its_accuracy() {
    let (b, _, added) = bumped();
    let want = 1.0 + added;
    assert!(added.abs() > 0.01, "the bump moves the volume: {added}");
    for e in 9..=12 {
        let acc = fmath::powi(10.0, -e);
        let r = RelAccuracy::new(acc).unwrap();
        let v = volume(
            &b,
            r,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let miss = (v.value - want).abs();
        assert!(
            miss <= acc,
            "1e-{e}: {} against {want}, miss {miss:e}",
            v.value
        );
        assert!(
            miss <= v.error.max(1e-14),
            "1e-{e}: miss {miss:e}, estimate {:e}",
            v.error
        );
        let spec = MassSpec::new(r);
        let m = mass(
            &b,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            (m.volume - want).abs() <= acc,
            "1e-{e}: mass volume {}",
            m.volume
        );
    }
}

#[test]
fn an_area_across_a_c0_knot_holds_its_accuracy() {
    let (b, id, _) = bumped();
    let face = b.faces().find(|f| f.id() == id).unwrap();
    let s = face.surface();
    let Surface::Nurbs(n) = s else {
        panic!("the top is the NURBS surface")
    };
    let want = reference_area(
        s,
        n.knots(scx_nurbs_surface::ParamAxis::U),
        n.knots(scx_nurbs_surface::ParamAxis::V),
    );
    assert!(want > 1.01, "the bump adds area: {want}");
    for e in 9..=12 {
        let acc = fmath::powi(10.0, -e);
        let r = RelAccuracy::new(acc).unwrap();
        let a = face_area(
            face,
            r,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let miss = (a.value - want).abs();
        assert!(
            miss <= acc * want,
            "1e-{e}: {} against {want}, miss {miss:e}",
            a.value
        );
        assert!(
            miss <= a.error.max(1e-14),
            "1e-{e}: miss {miss:e}, estimate {:e}",
            a.error
        );
        let total = area(
            &b,
            r,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            (total.value - (5.0 + want)).abs() <= 6.0 * acc,
            "1e-{e}: body area {}",
            total.value
        );
    }
}

#[test]
fn the_bumped_face_moves_the_centroid_upward() {
    let (b, _, added) = bumped();
    let spec =
        MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::new(0.0, 0.0, 0.0));
    let m = mass(
        &b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let c = m.centroid().unwrap();
    assert!(added > 0.0 && c.z > 0.5, "{c:?}");
}

/// The certified enclosure across the same knots (the pin's NURBS cases of #2972): the
/// bumped block's enclosure holds `1 + added` to 1e-9, and its shells are outward.
#[test]
fn an_enclosure_across_a_c0_knot_holds_its_closed_form() {
    let (b, _, added) = bumped();
    let want = 1.0 + added;
    let e = scx_mass::enclose_volume(&b, 1e-9, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(e.holds(want) && e.width() <= 1e-9, "{e:?} against {want}");
    scx_mass::outward(
        &b,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
}

/// A trim crossing a `C0` knot line in `u` (88 `PF1161`): the top edge of the bumped face
/// crosses the double knot at `0.4`, its column ends a bisected parameter there, and its
/// cells at that end take the proved bracket apart (no series over it, each span's range
/// from its net) instead of hulling both patches at every split. The enclosure holds
/// `1 + added` to 1e-9 and to 1e-12.
#[test]
fn an_enclosure_across_a_c0_u_knot_holds_its_closed_form() {
    let u = [0.0, 0.0, 0.0, 0.4, 0.4, 1.0, 1.0, 1.0];
    let cu = [0.0, 1.0, 0.6, 0.8, 0.0];
    let (b, _, added) = bumped_on((2, &u, &cu), (2, &V, &CV));
    let want = 1.0 + added;
    assert!(added.abs() > 0.01, "the bump moves the volume: {added}");
    for w in [1e-9, 1e-12] {
        let e = scx_mass::enclose_volume(&b, w, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(e.holds(want) && e.width() <= w, "{e:?} against {want}");
    }
}

/// A net ending in a span far shorter than the rest (88 `PF99`: a blend's net whose last
/// station falls 1.6e-7 short of its run, SD1b's fillets case 1): there its partials are
/// sums of control points over the gap, which round at the polygon's size over it, far
/// above their own, and the inner rules differ by that however they cut. Degree 3 along
/// `u` with knots `0.5` and `1 - 1e-9` inside, the bump zero over the last two control
/// points; the volume holds `1 + added` from 1e-9 to 1e-12 within its stated error.
#[test]
fn a_net_ending_in_a_short_span_holds_its_accuracy() {
    let u = [0.0, 0.0, 0.0, 0.0, 0.5, 1.0 - 1e-9, 1.0, 1.0, 1.0, 1.0];
    let cu = [0.0, 1.0, 0.6, 0.3, 0.0, 0.0];
    let (b, _, added) = bumped_on((3, &u, &cu), (2, &V, &CV));
    let want = 1.0 + added;
    assert!(added.abs() > 0.01, "the bump moves the volume: {added}");
    for e in 9..=12 {
        let acc = fmath::powi(10.0, -e);
        let v = volume(
            &b,
            RelAccuracy::new(acc).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|f| panic!("1e-{e}: {f:?}"));
        let miss = (v.value - want).abs();
        assert!(miss <= acc * want, "1e-{e}: {} against {want}", v.value);
        assert!(
            miss <= v.error && v.error <= acc * want,
            "1e-{e}: miss {miss:e}, stated {:e}",
            v.error
        );
    }
}

/// PF6898: a triangular prism whose top is a flat net running twice as fast past the corner's
/// `u`: `S_u` jumps at an inner knot of the face, and two of its trims meet on that knot, one
/// ending `ulps` floats below it, as a corner solved in place does. The closing path between
/// them is as long as those floats, so some of its samples round onto the knot; read from the
/// span above, where `S_u x S_v` is twice as large, they made the outer rule meet a jump no
/// halving passes, and the body had no volume at any accuracy.
fn cornered_on_a_knot(frame: &Frame, ulps: u32) -> Brep {
    let doc = Document::default();
    let corners = [[0.0, 0.0], [3.0, 0.4], [1.0, 1.0]].map(|[x, y]| Point2::new(x, y));
    let sides = (0..3)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 3]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(2.0));
    let made = extrude(&region, frame, span, &doc).unwrap();
    let id = made.faces.end;
    let mut d = made.body.into_draft();
    let rec = d.face_mut(id).unwrap();
    let flat = rec.surface.clone();
    let ends = |g: &UseGeom| {
        let UseGeom::Pcurve { curve, interval } = g else {
            panic!("a side of the triangle has a pcurve");
        };
        let (a, b) = (interval.min(), interval.max());
        ([a, b], [curve.point(a), curve.point(b)])
    };
    // the corners' places along the top's own x, in order: the net's knots 0, 1 and 2
    let uses = &rec.loops[0].uses;
    let mut xs: Vec<f64> = uses
        .iter()
        .flat_map(|u| ends(&u.geom).1)
        .map(|p| p.x)
        .collect();
    xs.sort_by(f64::total_cmp);
    let (lo, mid, hi) = (xs[0], xs[2], xs[5]);
    assert!(mid - lo > 0.1 && hi - mid > 0.1 && (hi - mid - (mid - lo)).abs() > 0.1);
    let onto = |x: f64| {
        if (x - mid).abs() < 1e-9 {
            1.0
        } else if x < mid {
            (x - lo) / (mid - lo)
        } else {
            1.0 + (x - mid) / (hi - mid)
        }
    };
    let ys: Vec<f64> = uses
        .iter()
        .flat_map(|u| ends(&u.geom).1)
        .map(|p| p.y)
        .collect();
    let y0 = ys.iter().copied().fold(f64::INFINITY, f64::min);
    let y1 = ys.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut points = Vec::new();
    for x in [lo, mid, hi] {
        for y in [y0, y1] {
            let p = flat.point(Point2::new(x, y));
            points.push([p.x, p.y, p.z]);
        }
    }
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(1, vec![y0, y0, y1, y1]).unwrap();
    let net = NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), None).unwrap();
    let below = (0..ulps).fold(1.0_f64, |u, _| u.next_down());
    for u in &mut rec.loops[0].uses {
        let ([a, b], [p, q]) = ends(&u.geom);
        let (mut from, mut to) = ([onto(p.x), p.y], [onto(q.x), q.y]);
        // the side below the knot ends short of it
        if from[0].max(to[0]) <= 1.0 {
            for end in [&mut from, &mut to] {
                if end[0] == 1.0 {
                    end[0] = below;
                }
            }
        }
        let (knots, places) = if from[0].min(to[0]) < 1.0 && from[0].max(to[0]) > 1.0 {
            // the side over the knot turns there
            let s = (mid - p.x) / (q.x - p.x);
            let over = [1.0, p.y + s * (q.y - p.y)];
            (vec![a, a, a + s * (b - a), b, b], vec![from, over, to])
        } else {
            (vec![a, a, b, b], vec![from, to])
        };
        let curve = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), places, None).unwrap();
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(curve)),
            interval: Extent1d::new(a, b).unwrap(),
        };
    }
    rec.surface = Surface::Nurbs(Arc::new(net));
    rec.made_over = None;
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// PF6898: the triangle's area `1.3` by the height `2`, in place and turned and moved, its
/// corner on the knot or up to four floats below it, at every accuracy.
#[test]
fn a_corner_a_rounding_short_of_an_inner_crease_has_its_volume() {
    let turned = Frame::new(
        Point3::new(7.3, -11.9, 4.1),
        Vec3::new(1.0, 2.0, 2.0),
        Vec3::new(2.0, 1.0, -2.0),
    )
    .unwrap();
    for (place, frame) in [("in place", &Frame::WORLD), ("turned", &turned)] {
        for ulps in 0..=4 {
            let b = cornered_on_a_knot(frame, ulps);
            for acc in [1e-6, 1e-9, 1e-12] {
                let v = volume(
                    &b,
                    RelAccuracy::new(acc).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{place}, {ulps} floats short, {acc:e}: {e:?}"));
                assert!(
                    (v.value - 2.6).abs() <= v.error.max(1e-13) && v.error <= 10.0 * acc * 2.6,
                    "{place}, {ulps} floats short, {acc:e}: {v:?}"
                );
            }
        }
    }
}
