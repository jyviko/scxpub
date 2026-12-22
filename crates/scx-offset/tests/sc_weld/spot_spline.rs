// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_spot_tests.rs` on B-spline faces: a sheet extruded from a B-spline
//! profile, one whose top curls over, and two sheets a bicubic sheet cuts from one slab.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_bodyq::face_normal_angle;
use scx_brep::{Brep, EntityKind, UseGeom};
use scx_curve::{Curve, Curve2, Line};
use scx_make::{Span, extrude_joined, nurbs_sheet};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::spot::met;
use super::{
    along, apart, back, column, dish_zone, dished, mark_zones, over_disc, side_holding, zones,
};
use crate::sc_b12::{
    area, block, common, copy_faces, cut, face_at, frame, mm, near, p3, sound, sphere, vol, with_cx,
};

const D: f64 = 5.0;
const RADII: [f64; 3] = [0.275 * D, 0.5 * D, 0.525 * D];
const H: f64 = 0.006 * D;
const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// A clamped cubic B-spline in the x, z plane.
struct Spline {
    points: Vec<[f64; 2]>,
    knots: Vec<f64>,
}

impl Spline {
    /// The place at `t` (de Boor's scheme) and the rate there.
    fn at(&self, t: f64) -> ([f64; 2], [f64; 2]) {
        let last = self.points.len() - 1;
        let k = (3..=last).rev().find(|&k| self.knots[k] <= t).unwrap_or(3);
        let mut d = [0, 1, 2, 3].map(|j| self.points[k - 3 + j]);
        let mut rate = [0.0; 2];
        for r in 1..=3 {
            if r == 3 {
                let w = self.knots[k + 1] - self.knots[k];
                rate = [0, 1].map(|m| 3.0 * (d[3][m] - d[2][m]) / w);
            }
            for j in (r..=3).rev() {
                let (lo, hi) = (self.knots[k - 3 + j], self.knots[k + 1 + j - r]);
                let a = (t - lo) / (hi - lo);
                d[j] = [0, 1].map(|m| (1.0 - a) * d[j - 1][m] + a * d[j][m]);
            }
        }
        (d[3], rate)
    }

    /// The parameters in `(from, to)` where the curve crosses `x`, by bisection between 2000
    /// steps.
    fn crossings(&self, x: f64, [from, to]: [f64; 2]) -> Vec<f64> {
        let past = |t: f64| self.at(t).0[0] > x;
        let step = |i: u32| from + (to - from) * f64::from(i) / 2000.0;
        (0..2000)
            .filter(|&i| past(step(i)) != past(step(i + 1)))
            .map(|i| {
                let (mut lo, mut hi) = (step(i), step(i + 1));
                let first = past(lo);
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if past(mid) == first {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                0.5 * (lo + hi)
            })
            .collect()
    }

    /// The area between the curve and `z = 0`: the integral of `z dx`, by three Gauss points a
    /// span, exact for its degree 5.
    fn area(&self) -> f64 {
        let g = 0.6f64.sqrt();
        let mut sum = 0.0;
        for k in self.knots.windows(2).filter(|k| k[0] < k[1]) {
            let (mid, half) = (0.5 * (k[0] + k[1]), 0.5 * (k[1] - k[0]));
            for (s, w) in [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)] {
                let ([_, z], [dx, _]) = self.at(mid + s * half);
                sum += w * half * z * dx;
            }
        }
        sum
    }

    /// The sheet from `z = 0` up to the curve, over `y` from -20 to 20, its top one face.
    fn sheet(&self) -> Brep {
        let (a, b) = (self.points[0], self.points[self.points.len() - 1]);
        let line = |a: [f64; 2], b: [f64; 2]| {
            let [a, b] = [a, b].map(|p| p3([p[0], -20.0, p[1]]));
            let unit = Extent1d::new(0.0, 1.0).unwrap();
            (Curve::Line(Line::through(a, b).unwrap()), unit)
        };
        let points = self.points.iter().map(|p| [p[0], -20.0, p[1]]).collect();
        let knots = KnotVector::new(3, self.knots.clone()).unwrap();
        let top = NurbsCurve::new(knots, points, None).unwrap();
        let over = top.domain();
        let pieces = [
            line([b[0], 0.0], [a[0], 0.0]),
            line([a[0], 0.0], a),
            (Curve::from(top), over),
            line(b, [b[0], 0.0]),
        ];
        let f = frame([0.0, -20.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        with_cx(|cx| {
            let res = cx.doc.resolution();
            let mut budget = Budget::unlimited();
            let found = scx_planar::regions_in_frame(&pieces, &f, res, &mut budget, &Stop::new());
            let [r] = &found.unwrap()[..] else {
                panic!("one region");
            };
            extrude_joined(&r.region, &r.joins, &f, Span::new(mm(0.0), mm(40.0)), cx)
                .unwrap()
                .body
        })
    }
}

/// The part of the ball of radius `r` beyond a face that stands `k(a)` up from its centre at
/// `a` along the direction it varies in, inside the ball between two places only: at each `a` a
/// circle's segment, over `a = m + w sin t`, which leaves no root at the ends.
fn past(r: f64, k: impl Fn(f64) -> f64) -> f64 {
    let end = |s: f64| {
        let (mut lo, mut hi) = (0.0, r);
        for _ in 0..80 {
            let a = 0.5 * (lo + hi);
            if k(s * a) < (r * r - a * a).sqrt() {
                lo = a;
            } else {
                hi = a;
            }
        }
        s * lo
    };
    let (from, to) = (end(-1.0), end(1.0));
    let (m, w) = (0.5 * (from + to), 0.5 * (to - from));
    let n = 2000;
    let step = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let t = -FRAC_PI_2 + (f64::from(i) + 0.5) * step;
            let a = m + w * fmath::sin(t);
            let (r2, k) = (r * r - a * a, k(a));
            let c = (k / r2.sqrt()).clamp(-1.0, 1.0);
            let segment = r2 * fmath::acos(c) - k * (r2 - k * k).max(0.0).sqrt();
            segment * w * fmath::cos(t) * step
        })
        .sum()
}

/// The sheets of `a_spot_on_an_extruded_spline_face_builds_every_look`: one whose top is a gentle
/// bump along x, on a flat one 1.5 thick, picked at x = 4, off the crest, so the spot's line
/// leans and crosses the flat underside at a slant.
struct OnBump {
    bump: Spline,
    upper: Brep,
    lower: Brep,
    /// The outer faces: the bump and the underside.
    top: Brep,
    under: Brep,
    /// The spot's line: up along `n`, through `q` on the underside, `mid` between the sheets and
    /// `p` on the bump.
    n: [f64; 3],
    p: [f64; 3],
    q: [f64; 3],
    mid: [f64; 3],
    /// The line's length between the outer faces.
    length: f64,
    slope: f64,
    c: f64,
}

impl OnBump {
    fn new() -> Self {
        let third = 1.0 / 3.0;
        let bump = Spline {
            points: vec![
                [-30.0, 1.0],
                [-15.0, 1.0],
                [-5.0, 2.0],
                [5.0, 2.0],
                [15.0, 1.0],
                [30.0, 1.0],
            ],
            knots: vec![0.0, 0.0, 0.0, 0.0, third, 2.0 * third, 1.0, 1.0, 1.0, 1.0],
        };
        let upper = bump.sheet();
        let lower = block([-30.0, -20.0, -1.5], [60.0, 40.0, 1.5]);
        let ([_, z0], [dx, dz]) = bump.at(bump.crossings(4.0, [0.0, 1.0])[0]);
        let slope = dz / dx;
        let c = 1.0 / fmath::hypot(slope, 1.0);
        let n = [-slope * c, 0.0, c];
        let p = [4.0, 3.0, z0];
        let length = (z0 + 1.5) / c;
        let q = along(p, n, -length);
        OnBump {
            top: copy_faces(&upper, &[p]),
            under: copy_faces(&lower, &[q]),
            mid: along(p, n, -z0 / c),
            bump,
            upper,
            lower,
            n,
            p,
            q,
            length,
            slope,
            c,
        }
    }

    /// The height along the line, off the plane square to it at `p`, of the curve `s` out of the
    /// bump, `a` along that plane.
    fn height(&self, s: f64, a: f64) -> f64 {
        let at = |t: f64| {
            let ([x, z], [dx, dz]) = self.bump.at(t);
            let l = fmath::hypot(dx, dz);
            let (x, z) = (x - s * dz / l - self.p[0], z + s * dx / l - self.p[2]);
            let (slope, c) = (self.slope, self.c);
            [x * c + z * slope * c, z * c - x * slope * c]
        };
        let (mut lo, mut hi) = (0.3, 0.95);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if at(mid)[0] < a {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        at(0.5 * (lo + hi))[1]
    }

    /// The volume between that plane and the bump over the disc of radius `rho`.
    fn sag(&self, rho: f64) -> f64 {
        over_disc(rho, |a| self.height(0.0, a))
    }

    /// `body`, `r` about the line, cut by both outer faces: the part on the faying face.
    fn between(&self, body: Brep, r: f64) -> Brep {
        [(&self.top, self.p), (&self.under, self.q)]
            .into_iter()
            .fold(body, |kept, (face, at)| {
                let cutter = common(face, &column(at, self.n, 1.05 * r, [-4.0, 4.0]));
                side_holding(&kept, &cutter, self.mid)
            })
    }

    /// The pin of radius `r` between the outer faces, and its volume.
    fn pin(&self, r: f64) -> (Brep, f64) {
        let pin = self.between(column(self.mid, self.n, r, [-6.0, 6.0]), r);
        (pin, PI * r * r * self.length + self.sag(r))
    }
}

/// `a_spot_on_an_extruded_spline_face_builds_every_look`, but its dished pin (the next test): the
/// looks' bodies between the curve, its offset, the slanted underside and the look's spheres and
/// cylinders.
#[test]
fn a_spot_on_an_extruded_spline_face_builds_its_marks_pin_and_ball() {
    let on = OnBump::new();
    sound("the bump", &on.upper);
    near("the bump", vol(&on.upper), 40.0 * on.bump.area(), 1e-9);
    let dish = [RADII[2], 0.04 * D, 0.004 * D];
    let flat = [
        mark_zones(&on.top, on.p, on.n, &RADII, H, 4.0),
        mark_zones(&on.under, on.q, back(on.n), &RADII, H, 4.0),
    ];
    let hollow = [
        zones(
            &dished(&on.top, on.p, on.n, dish, 4.0),
            on.p,
            on.n,
            &RADII,
            4.0,
        ),
        zones(
            &dished(&on.under, on.q, back(on.n), dish, 4.0),
            on.q,
            on.n,
            &RADII,
            4.0,
        ),
    ];
    let shell = |rho: f64| over_disc(rho, |a| on.height(H, a) - on.height(0.0, a));
    let mut inner = 0.0;
    for (k, rho) in RADII.into_iter().enumerate() {
        let between = dish_zone(inner, rho, dish);
        let slant = PI * (rho * rho - inner * inner) * H / on.c;
        for (what, zone, sheet, want) in [
            (
                "on the bump",
                &flat[0][k],
                &on.upper,
                shell(rho) - shell(inner),
            ),
            ("on the underside", &flat[1][k], &on.lower, slant),
            (
                "dished on the bump",
                &hollow[0][k],
                &on.upper,
                between - on.sag(rho) + on.sag(inner),
            ),
            // the slanted plane is as far above the square one on one side as below on the other
            ("dished on the underside", &hollow[1][k], &on.lower, between),
        ] {
            let case = format!("{what}, zone to {rho}");
            sound(&case, zone);
            near(&case, vol(zone), want, 1e-6);
            assert!(apart(zone, sheet), "{case}: inside its sheet");
        }
        inner = rho;
    }

    let (pin, want) = on.pin(0.275 * D);
    sound("thin pin", &pin);
    near("thin pin", vol(&pin), want, 1e-6);

    // the ball reaches both outer faces: past the bump, and a cap past the plane 1.5 down
    let r = D / 2.0;
    let ball = on.between(sphere(on.mid, r), r);
    sound("ball", &ball);
    let below = PI * (3.0 * r - 1.0) / 3.0;
    let above = past(r, |a| on.p[2] / on.c + on.height(0.0, a));
    let want = 4.0 / 3.0 * PI * r * r * r - below - above;
    near("ball", vol(&ball), want, 1e-6);
}

/// The dished pin of `a_spot_on_an_extruded_spline_face_builds_every_look`: a pin whose top a
/// ball dishes 0.3 of the sheet deep, down to the rim the bump cuts.
#[test]
fn a_pin_under_an_extruded_spline_face_is_dished_by_a_ball() {
    let on = OnBump::new();
    let r = D / 2.0;
    let deep = 0.3 * on.p[2] / on.c;
    let radius = (r * r + deep * deep) / (2.0 * deep);
    let (whole, full) = on.pin(r);
    let pin = cut(&whole, &sphere(along(on.p, on.n, radius - deep), radius));
    sound("dished pin", &pin);
    let taken = past(radius, |a| radius - deep - on.height(0.0, a));
    near("dished pin", vol(&pin), full - taken, 1e-6);
    // the rim ends a hair past a knot of its section; no trim keeps the piece between (PF6563)
    for u in pin
        .faces()
        .flat_map(scx_brep::Face::loops)
        .flat_map(scx_brep::Loop::uses)
    {
        if let UseGeom::Pcurve { curve, .. } = u.geom()
            && let Curve2::Nurbs(n) = curve
        {
            let steps = n.knots().windows(2).map(|k| k[1] - k[0]);
            let least = steps.filter(|&d| d > 0.0).fold(f64::MAX, f64::min);
            assert!(least > 1e-6, "a trim with a span {least:e} long");
        }
    }
}

/// `a_face_curling_over_within_the_footprint_is_not_single_valued`: one B-spline face that runs
/// out to a ledge, back over it and out again. Its normal turns past a quarter turn from the
/// spot's line, an upright beside the spot crosses it three times, and the footprint about the
/// line is one patch up to where the curl first comes over it and two past that.
#[test]
fn a_face_curling_over_is_crossed_three_times_beside_the_spot() {
    let curl = Spline {
        points: vec![
            [-30.0, 1.0],
            [-10.0, 1.0],
            [1.0, 1.0],
            [3.0, 1.0],
            [3.0, 4.0],
            [0.0, 4.0],
            [1.0, 5.5],
            [30.0, 5.5],
        ],
        knots: vec![0.0, 0.0, 0.0, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.0, 1.0, 1.0],
    };
    let sheet = curl.sheet();
    sound("the curl", &sheet);
    near("the curl", vol(&sheet), 40.0 * curl.area(), 1e-9);

    // the profile's turn from flat, at its steepest
    let turn = (0..=20_000u32)
        .map(|i| {
            let (_, [dx, dz]) = curl.at(f64::from(i) / 20_000.0);
            fmath::atan2(dz, dx).abs()
        })
        .fold(0.0, f64::max);
    assert!(turn > FRAC_PI_2, "the curl turns over");
    let first = curl.at(curl.crossings(0.0, [0.0, 1.0])[0]).0[1];
    let face = face_at(&sheet, [0.0, 0.0, first]);
    let [lo, hi] = face_normal_angle(
        &sheet,
        face,
        Vec3::Z,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(
        lo <= 1e-6 && hi >= turn - 1e-6 && hi < PI,
        "{lo} {hi}, turn {turn}"
    );

    for (x, count) in [(0.0, 1), (0.5, 1), (1.2, 3), (2.0, 3), (2.7, 3), (3.2, 1)] {
        let mut want = vec![0.0];
        want.extend(
            curl.crossings(x, [0.0, 1.0])
                .iter()
                .map(|&t| curl.at(t).0[1]),
        );
        assert_eq!(want.len(), count + 1, "at x {x}");
        let got: Vec<f64> = met(&sheet, [x, 0.0, -10.0], UP, EntityKind::Face, 0.0)
            .iter()
            .map(|h| h.depth - 10.0)
            .collect();
        assert_eq!(got.len(), want.len(), "at x {x}: {got:?} for {want:?}");
        for (g, w) in got.iter().zip(&want) {
            assert!((g - w).abs() < 1e-6, "at x {x}: {got:?} for {want:?}");
        }
    }

    // where the curl comes back nearest the line, 0.718 from it
    let nearest = (0..=20_000u32)
        .map(|i| curl.at(0.6 + 0.4 * f64::from(i) / 20_000.0).0[0])
        .fold(f64::INFINITY, f64::min);
    let top = copy_faces(&sheet, &[[0.0, 0.0, first]]);
    let foot = |rho: f64| common(&top, &column([0.0; 3], UP, rho, [-1.0, 8.0]));
    let one = foot(0.98 * nearest);
    assert_eq!(one.faces().len(), 1);
    let stretch = |a: f64| {
        let [dx, dz] = curl.at(curl.crossings(a, [0.0, 0.45])[0]).1;
        fmath::hypot(dz / dx, 1.0)
    };
    let want = over_disc(0.98 * nearest, stretch);
    near("footprint", area(&one), want, 1e-6);
    assert_eq!(foot(1.05 * nearest).faces().len(), 2);
}

/// `a_spot_across_b_spline_faying_faces_builds_every_look`: a slab from z = -2 to 4 cut in two by
/// the bicubic patch `z = 3 w(t) w(s)`, `w(t) = 3 t (1 - t)`, over 60 by 60, `t = (x + 30) / 60`.
/// Each half is its closed-form volume, the upright through a point crosses the patch at its
/// height there, and the looks on the flat outer faces build, the ball cut by the nearer one.
#[test]
fn a_spot_across_b_spline_faying_faces_builds_every_look() {
    let xs = [-30.0, -10.0, 10.0, 30.0];
    let middle = |v: f64| v.abs() < 20.0;
    let points = xs
        .iter()
        .flat_map(|&x| xs.map(|y| [x, y, if middle(x) && middle(y) { 3.0 } else { 0.0 }]))
        .collect();
    let knots = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let net = Net::new(4, 4, points).unwrap();
    let patch = NurbsSurface::new(knots(), knots(), net, None).unwrap();
    let cutter = with_cx(|cx| nurbs_sheet(patch, None, cx).unwrap().body);
    let slab = block([-20.0, -20.0, -2.0], [40.0, 40.0, 6.0]);
    let lower = side_holding(&slab, &cutter, [3.0, 2.0, -1.0]);
    let upper = side_holding(&slab, &cutter, [3.0, 2.0, 3.0]);
    sound("lower", &lower);
    sound("upper", &upper);
    // the integral of w over x from -20 to 20, t from 1/6 to 5/6: 60 (1 - 31/54) = 230/9
    let bump = 3.0 * (230.0 / 9.0) * (230.0 / 9.0);
    near("lower", vol(&lower), 3200.0 + bump, 1e-7);
    near("upper", vol(&upper), 6400.0 - bump, 1e-7);

    let w = |x: f64| {
        let t = (x + 30.0) / 60.0;
        3.0 * t * (1.0 - t)
    };
    let z = 3.0 * w(3.0) * w(2.0);
    for (sheet, want) in [(&lower, [8.0, 10.0 + z]), (&upper, [10.0 + z, 14.0])] {
        let hits = met(sheet, [3.0, 2.0, -10.0], UP, EntityKind::Face, 0.0);
        let got: Vec<f64> = hits.iter().map(|h| h.depth).collect();
        assert_eq!(got.len(), 2, "{got:?}");
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() < 1e-6, "{got:?} for {want:?}");
        }
    }

    // under a disc of radius r about (3, 2): w is a square in x, so the product's even moments
    let bent = -3.0 / 3600.0;
    let under = |r: f64| {
        let r2 = r * r;
        let (a, b) = (w(3.0), w(2.0));
        3.0 * PI * r2 * (a * b + bent * (a + b) * r2 / 4.0 + bent * bent * r2 * r2 / 24.0)
    };
    let r = D / 2.0;
    let mid = [3.0, 2.0, z];
    let post = column(mid, UP, r, [-10.0, 10.0]);
    let disc = PI * r * r;
    for (what, sheet, want) in [
        ("post in the lower sheet", &lower, 2.0 * disc + under(r)),
        ("post in the upper sheet", &upper, 4.0 * disc - under(r)),
    ] {
        let plug = common(sheet, &post);
        sound(what, &plug);
        near(what, vol(&plug), want, 1e-6);
    }

    let (p, q) = ([3.0, 2.0, 4.0], [3.0, 2.0, -2.0]);
    let dish = [RADII[2], 0.04 * D, 0.004 * D];
    for (sheet, p, out) in [(&upper, p, UP), (&lower, q, back(UP))] {
        let face = copy_faces(sheet, &[p]);
        let marks = mark_zones(&face, p, out, &RADII, H, 7.0);
        let hollow = zones(&dished(&face, p, out, dish, 7.0), p, out, &RADII, 7.0);
        let mut inner = 0.0;
        for ((flat, hollow), rho) in marks.iter().zip(&hollow).zip(RADII) {
            let case = format!("at {p:?}, zone to {rho}");
            sound(&case, flat);
            let ring = PI * (rho * rho - inner * inner) * H;
            near(&case, vol(flat), ring, 1e-9);
            sound(&case, hollow);
            near(&case, vol(hollow), dish_zone(inner, rho, dish), 1e-9);
            assert!(apart(flat, sheet) && apart(hollow, sheet), "{case}");
            inner = rho;
        }
    }
    // the ball about the faying face there reaches the top alone
    let face = copy_faces(&upper, &[p]);
    let cutter = common(&face, &column(p, UP, 1.05 * r, [-7.0, 7.0]));
    let ball = side_holding(&sphere(mid, r), &cutter, mid);
    sound("ball", &ball);
    let h = r - (4.0 - z);
    let want = 4.0 / 3.0 * PI * r * r * r - PI * h * h * (3.0 * r - h) / 3.0;
    near("ball", vol(&ball), want, 1e-9);
}
