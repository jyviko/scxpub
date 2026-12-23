// Written for solidcorex. Apache-2.0.
//! PF763: the union of two solids cut from one ball, one of them holding the whole ball's
//! top with its pole (the cavity's terms of a cut ball shelled with its top open, PF611).
//! Also the cylinder, cone and torus walls holed across their seams the same way.
#![allow(
    clippy::disallowed_methods, // the closed form; the tested paths use fmath
    clippy::unwrap_used,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(o: Point3, z: Vec3) -> Frame {
    let hint = if z.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    Frame::new(o, z, hint).unwrap()
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, o, &mut cx)
        .map_err(|e| format!("{o:?}: {e:?}"))?
        .body;
    scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused)
        .map_err(|e| format!("{o:?} contract: {e:?}"))?;
    Ok(body)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Half the box's diagonal side, as the shell's terms take it.
const B: f64 = 19.124_057_021_040_535;
const TOP: f64 = 15.124_057_021_040_493;
const BIG: f64 = 128.043_270_357_976_44;
const R: f64 = 9.0;
/// The hole: radius 2 about x = 6.5, its floor at z = -3.
const HX: f64 = 6.5;
const HR: f64 = 2.0;
const FLOOR: f64 = -3.0;

/// The two terms: the ball below the floor, and the ball outside the hole's side.
fn terms() -> (Brep, Brep) {
    let doc = Document::default();
    let bx = || {
        let fr = frame(Point3::new(-B, -B, -B), Vec3::Z);
        made::block(&fr, [mm(2.0 * B), mm(2.0 * B), mm(TOP + B)], &doc)
            .unwrap()
            .body
    };
    let ball = made::sphere(&frame(Point3::ORIGIN, Vec3::Z), mm(R), &doc)
        .unwrap()
        .body;
    let below = {
        let n = Vec3::new(0.0, 0.0, -1.0);
        let fr = frame(Point3::new(HX, 0.0, FLOOR), n);
        let (x, y) = (fr.x().as_vec(), fr.y().as_vec());
        let fr = Frame::new(Point3::new(HX, 0.0, FLOOR) - x * BIG - y * BIG, n, x).unwrap();
        made::block(&fr, [mm(2.0 * BIG); 3], &doc).unwrap().body
    };
    let outside = {
        let (a, b) = (-B - 1.0 - (-2.0), TOP + 1.0 - (-2.0));
        let fr = frame(Point3::new(HX, 0.0, -2.0 + a), Vec3::Z);
        let rod = made::cylinder(&fr, mm(HR), mm(b - a), &doc).unwrap().body;
        op(&bx(), &rod, BooleanOp::Subtract).unwrap()
    };
    let t1 = op(
        &op(&bx(), &ball, BooleanOp::Intersect).unwrap(),
        &below,
        BooleanOp::Intersect,
    )
    .unwrap();
    let t2 = op(
        &op(&bx(), &ball, BooleanOp::Intersect).unwrap(),
        &outside,
        BooleanOp::Intersect,
    )
    .unwrap();
    (t1, t2)
}

/// The area common to discs of radii `a` and `b` whose centres are `d` apart.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        let r = a.min(b);
        return PI * r * r;
    }
    let x = (d * d + a * a - b * b) / (2.0 * d * a);
    let y = (d * d + b * b - a * a) / (2.0 * d * b);
    let k = (-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b);
    a * a * x.acos() + b * b * y.acos() - 0.5 * k.sqrt()
}

/// The hole's part of the ball above the floor: slices of the ball's disc and the hole's,
/// by Simpson's rule between the levels where the hole's side meets the sphere.
fn hole_in_ball() -> f64 {
    let rho = |z: f64| (R * R - z * z).max(0.0).sqrt();
    let level = |s: f64| (R * R - s * s).sqrt();
    let (lo, hi) = (level(HX + HR), level(HX - HR));
    let cuts = [FLOOR, lo, hi];
    let mut total = 0.0;
    for w in cuts.windows(2) {
        let &[a, b] = w else {
            continue;
        };
        let n = 400_000;
        let h = (b - a) / f64::from(n);
        let f = |z: f64| lens(rho(z), HR, HX);
        let mut s = f(a) + f(b);
        for i in 1..n {
            s += f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        total += s * h / 3.0;
    }
    total
}

/// The union is the ball less the hole above its floor; the result checks clean and agrees
/// with the slices, and with the two terms less their common part.
#[test]
fn a_ball_with_its_pole_joins_the_ball_below_a_floor() {
    let (t1, t2) = terms();
    let u = op(&t1, &t2, BooleanOp::Union).unwrap();
    let want = 4.0 / 3.0 * PI * R.powi(3) - hole_in_ball();
    let got = volume(&u);
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "union {got}, want {want}"
    );
    let common = volume(&op(&t1, &t2, BooleanOp::Intersect).unwrap());
    let sum = volume(&t1) + volume(&t2) - common;
    assert!((got - sum).abs() <= 1e-9 * want, "union {got}, terms {sum}");
    assert_eq!(u.regions().filter(|r| r.is_solid()).count(), 1);
}

/// The cylinder's, cone's and torus's analogue (PF763's slice 2): a body's wall holed by a
/// level rod in each of four directions (one of them across the wall's seam), joined to the
/// body below a floor that fills the hole wholly (rod below the floor) or half (rod on it).
/// Every union builds in both orders, checks clean in full, and is the two terms less their common
/// part, so `seam_through` stays a sphere's: these walls' seams already run whole.
#[test]
fn a_wall_holed_across_its_seam_joins_the_body_below_a_floor() {
    let doc = Document::default();
    let below = |z: f64| {
        let n = Vec3::new(0.0, 0.0, -1.0);
        let fr = frame(Point3::new(0.0, 0.0, z), n);
        let (x, y) = (fr.x().as_vec(), fr.y().as_vec());
        let fr = Frame::new(Point3::new(0.0, 0.0, z) - x * BIG - y * BIG, n, x).unwrap();
        made::block(&fr, [mm(2.0 * BIG); 3], &doc).unwrap().body
    };
    let base = frame(Point3::new(0.0, 0.0, -9.0), Vec3::Z);
    let ring = frame(Point3::ORIGIN, Vec3::Z);
    // The body, the floor, the rod's level below the floor and the rod's radius.
    let bodies = [
        (
            "cylinder",
            made::cylinder(&base, mm(9.0), mm(18.0), &doc).unwrap().body,
            -3.0,
            -6.0,
            2.0,
        ),
        (
            "cone",
            made::cone(&base, [mm(9.0), mm(5.0)], mm(18.0), &doc)
                .unwrap()
                .body,
            -3.0,
            -6.0,
            2.0,
        ),
        (
            "torus",
            made::torus(&ring, mm(9.0), mm(3.0), &doc).unwrap().body,
            -1.0,
            -2.0,
            0.8,
        ),
    ];
    for (name, body, floor, under, rr) in &bodies {
        let t1 = op(body, &below(*floor), BooleanOp::Intersect).unwrap();
        for rz in [*under, *floor] {
            for d in [Vec3::X, Vec3::Y, -Vec3::X, -Vec3::Y] {
                let fr = frame(Point3::new(0.0, 0.0, rz), d);
                let rod = made::cylinder(&fr, mm(*rr), mm(30.0), &doc).unwrap().body;
                let t2 = op(body, &rod, BooleanOp::Subtract).unwrap();
                let common = volume(&op(&t1, &t2, BooleanOp::Intersect).unwrap());
                let want = volume(&t1) + volume(&t2) - common;
                for (a, b) in [(&t1, &t2), (&t2, &t1)] {
                    let u = op(a, b, BooleanOp::Union)
                        .unwrap_or_else(|e| panic!("{name} rod at {rz} along {d:?}: {e}"));
                    let got = volume(&u);
                    assert!(
                        (got - want).abs() <= 1e-9 * want,
                        "{name} rod at {rz} along {d:?}: union {got}, terms {want}"
                    );
                    assert_eq!(u.regions().filter(|r| r.is_solid()).count(), 1);
                    // PF6930: the seam pieces beside the hole's half left as slits in the wall
                    let mut plain = PlainCx::new();
                    let r = scx_check::check(&u, &mut plain.cx(&doc), scx_check::Scope::Full);
                    let r = r.unwrap();
                    assert!(
                        r.list.is_empty() && r.undecided.is_empty(),
                        "{name} rod at {rz} along {d:?}: {r:?}"
                    );
                }
            }
        }
    }
}
