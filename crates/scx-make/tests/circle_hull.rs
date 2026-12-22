// Written for solidcorex. Apache-2.0.
//! `hull_of_circles` (PF6392): the hull of two circles in planes that are not parallel. The
//! oloid is held to its closed forms (area `4 pi r^2`, volume by complete elliptic
//! integrals). Every other pair is held to a quadrature that finds the matching another way:
//! the tangent line at a point of one circle meets the other's plane, and the tangents from
//! there touch the other circle.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Located, Locus};
use scx_check::{Findings, Scope, Undecided};
use scx_curve::{Circle, Curve};
use scx_make::{
    CircleHullFaces, CircleHullRefusal, CircleHullShape, Made, MakeError, Refusal, Unsupported,
    hull_of_circles,
};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::expansion::Expansion;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::Surface;

/// Two circles on the x axis's planes: the first in `z = 0`, the second in the plane through
/// the x axis turned `lean` from it. Each is `[along x, off the axis, radius]`.
#[derive(Debug, Clone, Copy)]
struct Pair {
    a: [f64; 3],
    b: [f64; 3],
    lean: f64,
}

const OLOID: Pair = Pair {
    a: [0.0, 0.0, 10.0],
    b: [10.0, 0.0, 10.0],
    lean: FRAC_PI_2,
};
/// `4 (2 E(3/4) + K(3/4)) r^3 / 6` with `r = 10`, and `4 pi r^2`.
const OLOID_VOLUME: f64 = 3_052.418_468_424_375;
const OLOID_AREA: f64 = 400.0 * PI;

impl Pair {
    /// The off-axis direction of the second circle's plane.
    fn off(&self) -> Vec3 {
        Vec3::new(0.0, self.lean.cos(), self.lean.sin())
    }

    fn on_a(&self, t: f64) -> Vec3 {
        let [x, y, r] = self.a;
        Vec3::new(x + r * t.cos(), y + r * t.sin(), 0.0)
    }

    fn on_b(&self, t: f64) -> Vec3 {
        let [x, y, r] = self.b;
        Vec3::new(x + r * t.cos(), 0.0, 0.0) + self.off() * (y + r * t.sin())
    }

    fn circles(&self) -> [Circle; 2] {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let circle = |c: [f64; 3], f: Vec3| {
            let o = (x * c[0] + f * c[1]).to_point();
            let frame = Frame::new(o, x.cross(f), x).unwrap();
            Circle::new(frame, Length::from_mm(c[2]), Sense::Forward).unwrap()
        };
        [
            circle(self.a, Vec3::new(0.0, 1.0, 0.0)),
            circle(self.b, self.off()),
        ]
    }

    fn scaled(&self, k: f64) -> Self {
        Self {
            a: self.a.map(|x| x * k),
            b: self.b.map(|x| x * k),
            lean: self.lean,
        }
    }

    /// The two angles of the second circle whose tangents meet the axis where the first's
    /// tangent at `t` does, on the same side of the hull: the planes there touch both circles.
    fn matched(&self, t: f64) -> [f64; 2] {
        let ([xa, ya, ra], [xb, yb, rb]) = (self.a, self.b);
        let (s, c) = t.sin_cos();
        // The first's support at `t`, and `c (rb + yb sin f + xb cos f) = support cos f`.
        let support = ra + ya * s + xa * c;
        let (p, q) = (c * xb - support, c * yb);
        let middle = q.atan2(p);
        let half = (-c * rb / p.hypot(q)).clamp(-1.0, 1.0).acos();
        [middle + half, middle - half]
    }

    /// Volume and area of the walls by `n` rulings of each quarter, each strip between two
    /// rulings taken as two triangles: off by a series in `1 / n^2`.
    fn strips(&self, n: usize) -> [f64; 2] {
        let ([xa, ya, ra], [xb, yb, rb]) = (self.a, self.b);
        // The first circle's own tip on the axis: the end of its chord outside the other's.
        let (ha, hb) = ((ra * ra - ya * ya).sqrt(), (rb * rb - yb * yb).sqrt());
        let way = if xa - ha < xb - hb { -1.0 } else { 1.0 };
        let tip = (-ya).atan2(way * ha);
        // Where the tangents from the second's tip touch the first.
        let far = [xb - way * hb - xa, -ya];
        let d = far[0].hypot(far[1]);
        let (mid, open) = (far[1].atan2(far[0]), (ra / d).acos());
        let (mut volume, mut area) = (0.0, 0.0);
        for side in [1.0, -1.0] {
            let touch = mid + side * open;
            // from the touch round to the tip, away from the second's tip
            let turn = (side * (tip - touch)).rem_euclid(TAU) * side;
            let rulings: Vec<(Vec3, [Vec3; 2])> = (0..=n)
                .map(|i| {
                    let s = (FRAC_PI_2 * i as f64 / n as f64).sin();
                    let t = touch + turn * s * s;
                    (self.on_a(t), self.matched(t).map(|f| self.on_b(f)))
                })
                .collect();
            for w in rulings.windows(2) {
                for k in 0..2 {
                    let (p, q) = (w[0].0, w[1].0);
                    let (f, g) = (w[0].1[k], w[1].1[k]);
                    // both ways of cutting the strip, so its error is even in the step
                    for (u, v, m) in [(p, q, f), (q, g, f), (p, q, g), (p, g, f)] {
                        area += 0.25 * (v - u).cross(m - u).length();
                        volume += u.dot(v.cross(m)).abs() / 12.0;
                    }
                }
            }
        }
        [volume, area]
    }
}

impl Pair {
    /// The pair moved so that the origin is inside the hull, which [`Pair::strips`]' cones
    /// from the origin need.
    fn centred(&self) -> Self {
        let ends = |c: [f64; 3]| {
            let h = (c[2] * c[2] - c[1] * c[1]).sqrt();
            [c[0] - h, c[0] + h]
        };
        let ([a0, a1], [b0, b1]) = (ends(self.a), ends(self.b));
        let x = 0.5 * (a0.min(b0) + a1.max(b1));
        let mut out = *self;
        out.a[0] -= x;
        out.b[0] -= x;
        out
    }

    /// Volume and area: [`Pair::strips`] at two steps, their leading error removed.
    fn truth(&self) -> [f64; 2] {
        let p = self.centred();
        let (coarse, fine) = (p.strips(4000), p.strips(8000));
        [0, 1].map(|i| (4.0 * fine[i] - coarse[i]) / 3.0)
    }
}

fn hull(circles: &[Circle; 2], tol: f64) -> Result<Made<CircleHullFaces>, MakeError> {
    hull_of_circles(
        circles,
        Length::from_mm(tol),
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn measure(b: &Brep) -> Mass {
    mass(
        b,
        &MassSpec::new(RelAccuracy::new(1e-11).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn check(b: &Brep, proofs: Proofs) -> Findings {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Full).unwrap()
}

/// The bench's case (brepbench's oloid): one closed solid of four panels, its volume and
/// area the closed forms', and clean.
#[test]
fn the_oloid_has_its_closed_form_volume_and_area() {
    let m = hull(&OLOID.circles(), 1e-6).unwrap();
    let g = measure(&m.body);
    assert_near(g.volume, OLOID_VOLUME, 1e-12, "volume");
    assert_near(g.area, OLOID_AREA, 1e-12, "area");
    let b = &m.body;
    let counts = (b.faces().count(), b.edges().count(), b.vertices().count());
    assert_eq!(counts, (4, 8, 6));
    assert_clean(&m);
}

/// As the oloid, two circles apart: nothing is found by the whole check.
#[test]
fn a_hull_of_two_circles_apart_is_clean() {
    assert_clean(&hull(&PAIRS[2].circles(), 1e-6).unwrap());
}

/// Nothing is found by the whole check in either mode; the only pairs left undecided are
/// panels that meet at a turning edge, one for each at most, and only when proving.
fn assert_clean(m: &Made<CircleHullFaces>) {
    assert_body_clean(&m.body, m);
}

/// [`assert_clean`] on `b`, `m`'s body or an image of it (which keeps its ids).
fn assert_body_clean(b: &Brep, m: &Made<CircleHullFaces>) {
    let turns: Vec<_> = m.faces.walls[0].turns.iter().map(|t| t.edge).collect();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let c = check(b, proofs);
        assert!(c.list.is_empty(), "{proofs:?}: {:?}", c.list);
        let mut left: Vec<_> = Vec::new();
        for u in &c.undecided {
            let Undecided::SsiRefused { a, b: other, .. } = u else {
                panic!("{proofs:?}: {u:?}");
            };
            let shared = b.edges().find(|e| {
                turns.contains(&e.id())
                    && e.fins().any(|f| f.face == *a)
                    && e.fins().any(|f| f.face == *other)
            });
            left.push(shared.unwrap().id());
        }
        let n = left.len();
        left.sort();
        left.dedup();
        assert_eq!(left.len(), n, "{proofs:?}: one a turning edge");
        assert!(
            proofs == Proofs::Prove || n == 0,
            "{proofs:?}: {n} undecided"
        );
    }
}

/// Where a rim's edge rests, its first four control points inward are one point twice and two
/// more on one line through it, in the stored numbers: the turn between the second and third
/// derivatives there is zero, not a rounding. Read in whole numbers.
#[test]
fn a_resting_end_is_on_one_line_exactly() {
    let far = |c: Circle| {
        let f = c.frame();
        let o = f.origin() + Vec3::new(900.0, -4000.0, 70.0);
        let frame = Frame::new(o, *f.z(), *f.x()).unwrap();
        Circle::new(frame, c.radius(), Sense::Forward).unwrap()
    };
    for p in PAIRS {
        for (circles, tols) in [
            (p.circles(), &[1e-1, 1e-3, 1e-6, 1e-8][..]),
            (p.circles().map(far), &[1e-1, 1e-3, 1e-6][..]),
        ] {
            for &tol in tols {
                let m = hull(&circles, tol).unwrap_or_else(|e| panic!("{p:?} {tol:e}: {e}"));
                assert!(m.faces.fit.within.mm() <= tol);
                for f in &m.faces.walls[0].panels {
                    for rim in f.rims {
                        assert_rests(&m.body, rim, &format!("{p:?} {tol:e}"));
                    }
                }
            }
        }
    }
}

/// Row `PF6632`: the oloid turned or moved by the body transform, which rounds every control
/// point, still has its rims' resting ends on one line in the stored numbers, is clean in both
/// modes, and has its volume and area. The rims' control points stand within `1e-8` mm of the
/// map's own images, a thousandth of the resolution.
#[test]
fn a_turned_oloid_is_clean() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    assert_image_clean(&turn, 1.0);
}

/// As the turned one, turned and moved by `(900, -4000, 70)` in one map.
#[test]
fn an_oloid_turned_and_moved_far_is_clean() {
    assert_image_clean(&turned_far(), 1.0);
}

/// As the turned one, only moved.
#[test]
fn an_oloid_moved_far_is_clean() {
    let by = Vec3::new(900.0, -4000.0, 70.0);
    assert_image_clean(&Affine::translation(by), 1.0);
}

/// As the turned one, turned about z, the axis of its first circle.
#[test]
fn an_oloid_turned_about_z_is_clean() {
    assert_image_clean(
        &Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.7).unwrap(),
        1.0,
    );
}

/// As the turned one, moved by less than its own size.
#[test]
fn an_oloid_moved_a_little_is_clean() {
    assert_image_clean(&Affine::translation(Vec3::new(0.1, 0.2, 0.3)), 1.0);
}

/// As the turned one, scaled to a tenth.
#[test]
fn an_oloid_scaled_down_is_clean() {
    let a = Affine::uniform_scaling(Point3::ORIGIN, 0.1).unwrap();
    assert_image_clean(&a, 0.1);
}

/// As the turned one, from inches: row `PF6737`'s case, whose check did not end.
#[test]
fn an_oloid_scaled_up_is_clean() {
    let a = Affine::uniform_scaling(Point3::ORIGIN, 25.4).unwrap();
    assert_image_clean(&a, 25.4);
}

/// As the turned one, mirrored in a plane oblique to every axis.
#[test]
fn a_mirrored_oloid_is_clean() {
    let a = Affine::reflection(Point3::ORIGIN, Vec3::new(1.0, 1.0, 0.5)).unwrap();
    assert_image_clean(&a, 1.0);
}

fn turned_far() -> Affine {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    Affine::translation(Vec3::new(900.0, -4000.0, 70.0)) * turn
}

fn net(b: &Brep, edge: scx_brep::EdgeId) -> Vec<[f64; 3]> {
    let scx_brep::EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        ..
    } = b.edge(edge).unwrap().shape()
    else {
        panic!("a rim is a rational curve");
    };
    c.points().to_vec()
}

/// A rim whose fourth control point is off the line by the last place of one coordinate is a
/// cusp, not a stop: the transform gives each of its points the map's own image and mends
/// nothing.
#[test]
fn a_mapped_cusp_stays_a_cusp() {
    let m = hull(&OLOID.circles(), 1e-6).unwrap();
    let rim = m.faces.walls[0].panels[0].rims[0];
    let mut points = net(&m.body, rim);
    let n = points.len();
    let start = points[0] == points[1];
    let at = if start { 3 } else { n - 4 };
    let (end, third) = if start { (0, 2) } else { (n - 1, n - 3) };
    // across the line: the axis along which the points beside it run least
    let k = (0..3)
        .min_by(|&i, &j| {
            let run = |k: usize| (points[third][k] - points[end][k]).abs();
            run(i).total_cmp(&run(j))
        })
        .unwrap();
    points[at][k] = points[at][k].next_up();
    let mut d = m.body.edit();
    {
        let g = d.edge_mut(rim).unwrap();
        let scx_brep::EdgeShape::Curve {
            curve: Curve::Nurbs(c),
            interval,
        } = &g.shape
        else {
            panic!("a rim is a rational curve");
        };
        let weights = c.weights().map(<[f64]>::to_vec);
        let c = NurbsCurve::new(c.knot_vector().clone(), points.clone(), weights).unwrap();
        g.shape = scx_brep::EdgeShape::Curve {
            curve: Curve::Nurbs(std::sync::Arc::new(c)),
            interval: *interval,
        };
    }
    let b = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let a = turned_far();
    let mapped: Vec<_> = points
        .iter()
        .map(|&p| a.apply(Point3::from(p)).to_array())
        .collect();
    assert_eq!(net(&image(&b, &a), rim), mapped);
}

/// A certificate on a rim that the transform keeps covers what its resting end was moved by.
#[test]
fn a_kept_certificate_covers_a_mended_stop() {
    let m = hull(&OLOID.circles(), 1e-6).unwrap();
    let a = turned_far();
    let bound = 1e-12;
    let mut d = m.body.edit();
    let rims: Vec<_> = m.faces.walls[0]
        .panels
        .iter()
        .flat_map(|f| f.rims)
        .collect();
    for &rim in &rims {
        d.edge_mut(rim).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(bound)).unwrap(),
            basis: Basis::Certified(Cert {
                claim: Claim::CurveOnSurfaces,
                bound: Length::from_mm(bound),
                method: Method::Interval,
                reads: Reads::NONE,
            }),
        }));
    }
    let b = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let c = image(&b, &a);
    let mut most = 0.0_f64;
    for rim in rims {
        let off = net(&b, rim)
            .into_iter()
            .zip(net(&c, rim))
            .map(|(p, q)| (a.apply(Point3::from(p)) - Point3::from(q)).length())
            .fold(0.0, f64::max);
        let e = c.edge(rim).unwrap();
        let Some(Basis::Certified(kept)) = e.accuracy().map(|r| r.basis) else {
            panic!("a rigid motion keeps the certificate");
        };
        assert!(
            kept.bound.mm() >= bound + off,
            "{} < {off}",
            kept.bound.mm()
        );
        most = most.max(off);
    }
    assert!(most > 0.0, "a stop was mended");
}

fn image(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// `a` a similarity of scale `k`.
fn assert_image_clean(a: &Affine, k: f64) {
    let m = hull(&OLOID.circles(), 1e-6).unwrap();
    let b = image(&m.body, a);
    assert_rims_rest(&m, &b, a);
    let g = measure(&b);
    assert_near(g.volume, OLOID_VOLUME * k * k * k, 1e-11, "volume");
    assert_near(g.area, OLOID_AREA * k * k, 1e-11, "area");
    assert_body_clean(&b, &m);
}

/// Every map the transform takes, and one after another, keeps the resting ends exactly.
#[test]
fn a_mapped_rim_still_rests() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for p in PAIRS {
        let m = hull(&p.circles(), 1e-6).unwrap();
        for a in [
            turn,
            Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.7).unwrap(),
            Affine::translation(Vec3::new(1024.0, 0.0, 0.0)),
            Affine::reflection(Point3::ORIGIN, Vec3::new(1.0, 1.0, 0.5)).unwrap(),
            Affine::uniform_scaling(Point3::ORIGIN, 25.4).unwrap(),
            Affine::uniform_scaling(Point3::ORIGIN, 0.1).unwrap(),
        ] {
            let once = image(&m.body, &a);
            assert_rims_rest(&m, &once, &a);
            let twice = image(&once, &turn);
            for f in &m.faces.walls[0].panels {
                for rim in f.rims {
                    assert_stops(&twice, rim, &format!("{p:?} {a:?} turned"));
                }
            }
        }
    }
}

/// `b`, the image of `m`'s body under `a`, rests where `m` does, near the map's own points.
fn assert_rims_rest(m: &Made<CircleHullFaces>, b: &Brep, a: &Affine) {
    for f in &m.faces.walls[0].panels {
        for rim in f.rims {
            assert_stops(b, rim, &format!("{a:?}"));
            for (p, q) in net(&m.body, rim).into_iter().zip(net(b, rim)) {
                let off = (a.apply(Point3::from(p)) - Point3::from(q)).length();
                assert!(off <= 1e-8, "{a:?}: a control point moved by {off:e}");
            }
        }
    }
}

/// `edge`'s end where two control points are the same: the next two are on one line through it
/// and all four have weight 1, in exact arithmetic. A mapped point need not be on the grid the
/// maker writes ([`assert_rests`]): one the map itself left in line is kept as it is.
fn assert_stops(b: &Brep, edge: scx_brep::EdgeId, what: &str) {
    let scx_brep::EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        ..
    } = b.edge(edge).unwrap().shape()
    else {
        panic!("a rim is a rational curve");
    };
    let mut points = c.points().to_vec();
    let mut weights = c.weights().unwrap().to_vec();
    if points[0] != points[1] {
        points.reverse();
        weights.reverse();
    }
    assert_eq!(points[0], points[1], "{what}");
    assert_ne!(points[0], points[2], "{what}");
    assert_eq!(weights[..4], [1.0; 4], "{what}");
    let from_end = |i: usize| [0, 1, 2].map(|k| Expansion::difference(points[i][k], points[0][k]));
    let (d, e) = (from_end(2), from_end(3));
    for (i, j) in [(1, 2), (2, 0), (0, 1)] {
        let turn = d[i].mul(&e[j]).sub(&d[j].mul(&e[i]));
        assert_eq!(turn.sign(), 0, "{what}: {:?}", &points[..4]);
    }
}

/// `edge`'s control points at the one end where two of them are the same.
fn assert_rests(b: &Brep, edge: scx_brep::EdgeId, what: &str) {
    let scx_brep::EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        ..
    } = b.edge(edge).unwrap().shape()
    else {
        panic!("a rim is a rational curve");
    };
    let mut points = c.points().to_vec();
    let mut weights = c.weights().unwrap().to_vec();
    if points[0] != points[1] {
        points.reverse();
        weights.reverse();
    }
    assert_eq!(points[0], points[1], "{what}");
    assert_eq!(weights[..4], [1.0; 4], "{what}");
    let largest = points[..4]
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    // Every coordinate there is a whole number of these.
    let unit = 2.0_f64.powi(largest.log2().floor() as i32 - 52);
    let from_end = |i: usize| {
        [0, 1, 2].map(|k| {
            let [p, o] = [points[i][k], points[0][k]].map(|x| x / unit);
            assert!(p.fract() == 0.0 && o.fract() == 0.0, "{what}: off the grid");
            p as i128 - o as i128
        })
    };
    let (d, e) = (from_end(2), from_end(3));
    assert_ne!(d, [0; 3], "{what}");
    let turn = [(1, 2), (2, 0), (0, 1)].map(|(i, j)| d[i] * e[j] - d[j] * e[i]);
    assert_eq!(turn, [0; 3], "{what}");
}

fn assert_near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want} (relative {rel:e})"
    );
}

/// The support of `c` in the direction `n`, by the definition.
fn support(c: &Circle, n: Vec3) -> f64 {
    let z = c.frame().z().as_vec();
    n.dot(c.frame().origin().to_vec()) + c.radius().mm() * (n - z * n.dot(z)).length()
}

/// At places over every panel, the wall's own tangent plane touches both circles within
/// `tol`, both on its inner side.
fn assert_supported(m: &Made<CircleHullFaces>, circles: &[Circle; 2], tol: f64) {
    for f in m.body.faces() {
        let Surface::Nurbs(s) = f.surface() else {
            panic!("a wall is a NURBS surface");
        };
        for i in 1..64 {
            for v in [0.25, 0.5, 0.75] {
                let u = f64::from(i) / 64.0;
                let jet = s
                    .jet::<1>([u, v], [Approach::Above, Approach::Above])
                    .unwrap();
                let d = |a: usize, b: usize| Vec3::from_array(jet.get(a, b).unwrap());
                let n = d(1, 0).cross(d(0, 1)).normalized().unwrap().as_vec();
                let h = n.dot(d(0, 0));
                for c in circles {
                    let over = support(c, n) - h;
                    assert!(over.abs() <= tol, "at {u}, {v}: {over}");
                }
            }
        }
    }
}

/// Interleaved and separate chords, unequal radii, centres off the line, acute and obtuse
/// leans: each has the quadrature's volume and area, four panels, and every wall plane
/// touches both circles.
const PAIRS: [Pair; 8] = [
    OLOID,
    Pair {
        a: [0.0, 0.0, 10.0],
        b: [14.142_135_623_730_951, 0.0, 10.0],
        lean: FRAC_PI_2,
    },
    Pair {
        a: [0.0, 0.0, 10.0],
        b: [30.0, 0.0, 10.0],
        lean: FRAC_PI_2,
    },
    Pair {
        a: [0.0, 0.0, 10.0],
        b: [20.0, 0.0, 10.0],
        lean: FRAC_PI_2,
    },
    Pair {
        a: [0.0, 3.0, 10.0],
        b: [9.0, -2.0, 7.0],
        lean: 1.0,
    },
    Pair {
        a: [0.0, -9.0, 10.0],
        b: [9.0, 6.0, 7.0],
        lean: 2.4,
    },
    Pair {
        a: [0.0, 1.0, 2.0],
        b: [25.0, 8.0, 20.0],
        lean: 0.6,
    },
    Pair {
        a: [0.0, 9.9, 10.0],
        b: [9.0, 0.0, 9.0],
        lean: 1.2,
    },
];

#[test]
fn volumes_and_areas_are_the_quadratures() {
    for p in PAIRS {
        let [volume, area] = p.truth();
        for circles in [p.circles(), {
            let [a, b] = p.circles();
            [b, a]
        }] {
            let m = hull(&circles, 1e-6).unwrap();
            let g = measure(&m.body);
            assert_near(g.volume, volume, 5e-8, &format!("{p:?} volume"));
            assert_near(g.area, area, 5e-8, &format!("{p:?} area"));
            assert_eq!(m.body.faces().count(), 4, "{p:?}");
            assert!(m.faces.fit.within.mm() <= 1e-6, "{p:?}");
            assert_supported(&m, &circles, 1e-6);
        }
    }
}

/// Just inside every limit of what is made: chords that end a little apart, a circle that
/// crosses the line by a little, planes that lean by little. The contact runs one way along
/// each arc and the solid has the quadrature's volume.
#[test]
fn just_inside_the_limits_it_is_made() {
    let mut pairs = Vec::new();
    for d in [1e-1, 1e-2, 1e-3] {
        // the second's chord just inside the first's, and just past its end
        pairs.push(Pair {
            a: [0.0, 0.0, 10.0],
            b: [5.0 - d, 0.0, 5.0],
            lean: 1.3,
        });
        pairs.push(Pair {
            a: [0.0, 0.0, 10.0],
            b: [5.0 + d, 0.0, 5.0],
            lean: 1.3,
        });
        pairs.push(Pair {
            a: [0.0, 10.0 - d, 10.0],
            b: [10.0, 0.0, 10.0],
            lean: 1.3,
        });
        pairs.push(Pair {
            a: [0.0, 0.0, 10.0],
            b: [10.0, 0.0, 10.0],
            lean: d,
        });
    }
    for p in pairs {
        let [a, b] = [p.a, p.b];
        let ends = |c: [f64; 3]| {
            let half = (c[2] * c[2] - c[1] * c[1]).sqrt();
            [c[0] - half, c[0] + half]
        };
        let ([a0, a1], [b0, b1]) = (ends(a), ends(b));
        let nested = b0 > a0 && b1 < a1;
        if nested {
            assert!(matches!(
                shape_of(&p.circles()),
                CircleHullShape::Nested { inner: 1, .. }
            ));
            continue;
        }
        let m = hull(&p.circles(), 1e-5).unwrap_or_else(|e| panic!("{p:?}: {e}"));
        let g = measure(&m.body);
        assert_near(g.volume, p.truth()[0], 1e-6, &format!("{p:?} volume"));
        for panel in &m.faces.walls[0].panels {
            for rim in panel.rims {
                one_way(&m.body, rim, &format!("{p:?}"));
            }
        }
    }
}

/// The edge runs one way round its circle: its direction always turns the same way.
fn one_way(b: &Brep, edge: scx_brep::EdgeId, what: &str) {
    let e = b.edge(edge).unwrap();
    let scx_brep::EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        ..
    } = e.shape()
    else {
        panic!("a rim is a rational curve");
    };
    let at = |i: u32| Point3::from_array(c.point(f64::from(i) / 512.0, Approach::Above).unwrap());
    let mut normal: Option<Vec3> = None;
    for i in 1..511 {
        let (p, q, r) = (at(i - 1), at(i), at(i + 1));
        let turn = (q - p).cross(r - q);
        if turn.length() < 1e-14 {
            continue;
        }
        assert!(
            normal.is_none_or(|n| n.dot(turn) > 0.0),
            "{what}: turns back at {i}"
        );
        normal = Some(turn);
    }
}

fn shape_of(circles: &[Circle; 2]) -> CircleHullShape {
    match hull(circles, 1e-6) {
        Err(MakeError::Unsupported(Unsupported::CircleHull(s))) => s,
        other => panic!("{other:?}"),
    }
}

/// Each hull not made yet is refused by its shape, with a place on the circles.
#[test]
fn other_hulls_are_refused_by_shape_and_place() {
    let place = |s: CircleHullShape| {
        let e = MakeError::Unsupported(Unsupported::CircleHull(s));
        assert!(matches!(e.loci().first(), Some(Locus::Point(_))), "{s:?}");
    };
    let pair = |a: [f64; 3], b: [f64; 3]| shape_of(&Pair { a, b, lean: 1.2 }.circles());
    let s = pair([0.0, 20.0, 10.0], [0.0, 20.0, 10.0]);
    assert!(matches!(s, CircleHullShape::BothFlat { .. }), "{s:?}");
    place(s);
    let s = pair([0.0, 0.0, 10.0], [0.0, 20.0, 10.0]);
    assert!(
        matches!(s, CircleHullShape::OneFlat { circle: 0, .. }),
        "{s:?}"
    );
    place(s);
    let s = pair([0.0, 20.0, 10.0], [0.0, 0.0, 10.0]);
    assert!(
        matches!(s, CircleHullShape::OneFlat { circle: 1, .. }),
        "{s:?}"
    );
    let s = pair([0.0, 0.0, 10.0], [1.0, 0.0, 5.0]);
    assert!(
        matches!(s, CircleHullShape::Nested { inner: 1, .. }),
        "{s:?}"
    );
    place(s);
    let s = pair([0.0, 0.0, 10.0], [0.0, 10.0, 10.0]);
    assert!(
        matches!(s, CircleHullShape::Touching { circle: 1, .. }),
        "{s:?}"
    );
    place(s);
    let s = pair([0.0, 0.0, 10.0], [5.0, 0.0, 5.0]);
    let CircleHullShape::SharedEnd { at } = s else {
        panic!("{s:?}");
    };
    assert!(at.distance(Point3::new(10.0, 0.0, 0.0)) < 1e-9);

    let frame = |z: f64| Frame::new(Point3::new(1.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let round = |z: f64, r: f64| Circle::new(frame(z), Length::from_mm(r), Sense::Forward).unwrap();
    let s = shape_of(&[round(0.0, 10.0), round(5.0, 4.0)]);
    assert!(
        matches!(s, CircleHullShape::Parallel { rise, .. } if rise == 5.0),
        "{s:?}"
    );
    let refusal = |c: [Circle; 2], tol: f64| match hull(&c, tol) {
        Err(MakeError::Refused(Refusal::CircleHull(r))) => r,
        other => panic!("{other:?}"),
    };
    let r = refusal([round(0.0, 10.0), round(0.0, 4.0)], 1e-6);
    assert!(matches!(r, CircleHullRefusal::Coplanar { .. }), "{r:?}");
    let r = refusal([round(0.0, 10.0), round(5.0, 1e-7)], 1e-6);
    assert!(
        matches!(r, CircleHullRefusal::Radius { circle: 1, .. }),
        "{r:?}"
    );
    for tol in [1e-17, 0.0, -1.0, f64::NAN, f64::INFINITY] {
        let r = refusal(OLOID.circles(), tol);
        assert!(
            matches!(r, CircleHullRefusal::Tolerance { .. }),
            "{tol}: {r:?}"
        );
    }
}

/// The solid is the circles' alone: turned, moved far off, their normals reversed and their
/// parameters started elsewhere it has the same volume and area; scaled, the scale's powers.
/// The record's arcs are the circles' own points under each rim.
#[test]
fn the_solid_is_the_circles_alone() {
    let p = PAIRS[4];
    let g = measure(&hull(&p.circles(), 1e-6).unwrap().body);
    let z = Vec3::new(1.0, -2.0, 0.5);
    let to = Frame::new(Point3::new(900.0, -4000.0, 70.0), z, Vec3::X).unwrap();
    let turn = |v: Vec3| *to.x() * v.x + *to.y() * v.y + *to.z() * v.z;
    let moved = p.circles().map(|c| {
        let f = c.frame();
        let o = to.origin() + turn(f.origin().to_vec());
        let x = turn(*f.x() * 0.3_f64.cos() + *f.y() * 0.3_f64.sin());
        let frame = Frame::new(o, -turn(*f.z()), x).unwrap();
        Circle::new(frame, c.radius(), Sense::Reversed).unwrap()
    });
    let m = hull(&moved, 1e-6).unwrap();
    let far = measure(&m.body);
    assert_near(far.volume, g.volume, 1e-9, "moved volume");
    assert_near(far.area, g.area, 1e-9, "moved area");
    let group = &m.faces.walls[0];
    for panel in &group.panels {
        for k in 0..2 {
            let ends = m.body.edge(panel.rims[k]).unwrap().ends();
            for (v, t) in ends.into_iter().zip(panel.arcs[k]) {
                let at = m.body.vertex(v).unwrap().point();
                let on = moved[group.sources[k]].point(t);
                assert!(at.distance(on) < 1e-9, "{at:?} vs {on:?}");
            }
        }
    }
    for k in [0.1, 100.0] {
        let s = measure(&hull(&p.scaled(k).circles(), 1e-6).unwrap().body);
        assert_near(s.volume, g.volume * k.powi(3), 1e-9, "scaled volume");
        assert_near(s.area, g.area * k * k, 1e-9, "scaled area");
    }
}
