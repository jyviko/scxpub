// Written for solidcorex. Apache-2.0.
//! Row `PF5936` (peer S, 12-20): a 20 mm wedge (the cube [0, 20]^3 below the plane z = y) with
//! a spherical dimple (radius 10 about (10, 5, 15)) that breaks into a square notch (x 5..15,
//! y 10..21, z up to 10). The three curves where the sphere meets the notch's side walls
//! (x = 5, x = 15) and its front wall (y = 10) are rounded or chamfered (the case lab's
//! `wedge_dimple_notch` at `edges` curves).
//!
//! Each curve is a circle about the line through the sphere's centre square to its wall, so
//! each round is a torus. The chain turns twice where the front wall meets a side wall (each a
//! reflex turn on the sphere) and runs out at the notch's ceiling (z = 10) at both ends. The
//! two run-out ends lie on the one ceiling plane, so the crease trim proves their regions
//! apart there before it takes the ends one by one: each end's section is the triangle of the
//! edge's point and its rails on that plane, widened by how far the round's sides stand off
//! its straight sides. On the sphere that side is the minor arc of a great circle (the round
//! turns about an axis through the sphere's centre, so its meridian planes cut the sphere in
//! great circles), standing off its chord by at most the sagitta. Before row `PF5936` the
//! sphere had no such bound, the ends were not proved apart, and every ask refused.
//!
//! **Truth**, derived apart from both kernels (each piece integrated in its torus's own
//! coordinates, `s` along the axis and `rho` out from it). With `c` the sphere's centre and
//! each wall 5 from it, a section is the curvilinear triangle between the edge (`s` 5,
//! `rho` sqrt 75), the foot on the wall and the foot on the sphere: for a round, the ball
//! `r` off the wall and `10 + r` from `c`; for a chamfer, the feet `r` from the edge along the
//! wall and along the sphere's great circle (ruling D59, docs/12
//! `chamfer-section-chord-setback`). The material taken is
//! - each side wall's round where the wall bounds the material (y > 10) and below the ceiling
//!   (z < 10): the integral of `rho (acos(5/rho) - asin(5/rho))` over its section;
//! - the front wall's round between the side walls: of `rho 2 asin(5/rho)` over its section;
//! - at each reflex corner, the points in both run-on regions (the crossing model,
//!   `(W1 n F2+) u (W2 n F1+) u (W1 n W2)`): the length in x of the two regions' common part,
//!   integrated over (y, z).
//!
//! The unblended body is 2815.78859129 (its x-length of material integrated over (y, z)); the
//! rounds 1 take 6.18753495157 (side walls 0.146346970867 each, front 5.784795479065, corners
//! 0.055022765388 each), 2809.60105632; the rounds 0.5 take 1.70499239695, 2814.08359887;
//! the chamfers 1 take 7.85289821743, 2807.93569305. The rounds agree with the pin's body
//! (2809.6010562799) to 5e-8, the quadratures' own accuracy; the pin's chamfer stands its
//! sphere foot by chord (2807.9324068622, the same quadrature by chord 7.85618439163 off).
//! The test allows 1e-6.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn block(f: &Frame, s: [f64; 3]) -> Brep {
    scx_make::block(f, s.map(mm), &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx).unwrap().body
}

/// The wedge with its dimple and notch (the case lab's construction); `flip`, the same
/// reflected in the plane z = 10 (z to 20 - z): every turn and edge then runs the other way
/// about its axis, and the body's volume is the same.
fn body(flip: bool) -> Brep {
    let z = |z: f64| if flip { 20.0 - z } else { z };
    let cube = block(&frame([0.0; 3], Vec3::Z, Vec3::X), [20.0; 3]);
    // the half-space y - z >= 0 (y + z >= 20 flipped): a box whose z axis is the plane's
    // normal, its bottom face on the plane z = y; flipped, its y side runs the other way, so
    // its corner moves along that side's length
    let h = 20.0 * 2.0_f64.sqrt();
    let n = 0.5_f64.sqrt();
    let half = if flip {
        block(
            &frame(
                [-20.0, h - 80.0 * n, 20.0 - h + 80.0 * n],
                Vec3::new(0.0, n, n),
                Vec3::X,
            ),
            [60.0, 80.0, 60.0],
        )
    } else {
        block(
            &frame([-20.0, h, h], Vec3::new(0.0, n, -n), Vec3::X),
            [60.0, 80.0, 60.0],
        )
    };
    let ball = scx_make::sphere(
        &frame([10.0, 5.0, z(15.0)], Vec3::Z, Vec3::X),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let notch = block(
        &frame(
            [5.0, 10.0, if flip { 10.0 } else { -1.0 }],
            Vec3::Z,
            Vec3::X,
        ),
        [10.0, 11.0, 11.0],
    );
    let wedge = op(&cube, &half, BooleanOp::Intersect);
    op(
        &op(&wedge, &ball, BooleanOp::Subtract),
        &notch,
        BooleanOp::Subtract,
    )
}

/// The edge of `b` with a point within `1e-2` of `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let n = 2000;
                (0..=n).any(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / f64::from(n);
                    (curve.point(t) - p).length() < 1e-2
                })
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// The three break curves of `body(flip)` rounded (or chamfered) `r`, asked in the order
/// side, side, front, or `reversed`, front, side, side.
fn rounded(
    b: &Brep,
    flip: bool,
    reversed: bool,
    r: f64,
    section: Section,
) -> Result<Blended, InsertError> {
    // a point of each curve: on the side walls at y = 11, (y - 5)^2 + (z - 15)^2 = 75; on the
    // front wall at x = 10, (z - 15)^2 = 75
    let z = |z: f64| if flip { 20.0 - z } else { z };
    let side = z(15.0 - 39.0_f64.sqrt());
    let mut edges = vec![
        edge_at(b, [5.0, 11.0, side]),
        edge_at(b, [15.0, 11.0, side]),
        edge_at(b, [10.0, 10.0, z(15.0 - 75.0_f64.sqrt())]),
    ];
    if reversed {
        edges.reverse();
    }
    let size = match section {
        Section::Circle => Size::Radius(mm(r)),
        _ => Size::Chamfer(scx_blend::Chamfer::Equal(mm(r))),
    };
    let asks = vec![BlendAsk {
        edges,
        size,
        section,
    }];
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
}

/// The body's volume, after its Full check finds a clean solid.
fn clean_volume(b: &Brep) -> f64 {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The unblended body's volume (module docs).
const BODY: f64 = 2_815.788_591_29;

/// The quadratures' accuracy and the mass's at 1e-12 together stay below this (module docs).
const ALLOWED: f64 = 1e-6;

#[test]
fn the_break_curves_rounded_meet_at_the_corners_and_end_on_the_ceiling() {
    let b = body(false);
    assert!((clean_volume(&b) - BODY).abs() <= ALLOWED);
    let out = rounded(&b, false, false, 1.0, Section::Circle).unwrap();
    // the three tori, the ceiling run on to their caps
    assert_eq!(out.done.body.faces().count(), 13);
    let v = clean_volume(&out.done.body);
    assert!((v - (BODY - 6.187_534_951_57)).abs() <= ALLOWED, "{v}");
}

/// The same asked the other way round, and reflected: each corner and end is decided from
/// the geometry, not from the order of the edges or the sense they run in.
#[test]
fn the_rounds_are_the_same_reversed_and_reflected() {
    for (flip, reversed) in [(false, true), (true, false), (true, true)] {
        let b = body(flip);
        assert!(
            (clean_volume(&b) - BODY).abs() <= ALLOWED,
            "{flip} {reversed}"
        );
        let out = rounded(&b, flip, reversed, 1.0, Section::Circle).unwrap();
        assert_eq!(out.done.body.faces().count(), 13, "{flip} {reversed}");
        let v = clean_volume(&out.done.body);
        assert!(
            (v - (BODY - 6.187_534_951_57)).abs() <= ALLOWED,
            "{flip} {reversed} {v}"
        );
    }
}

#[test]
fn the_break_curves_rounded_half_as_much() {
    let b = body(false);
    let out = rounded(&b, false, false, 0.5, Section::Circle).unwrap();
    assert_eq!(out.done.body.faces().count(), 13);
    let v = clean_volume(&out.done.body);
    assert!((v - (BODY - 1.704_992_396_95)).abs() <= ALLOWED, "{v}");
}

#[test]
fn the_break_curves_chamfered() {
    let b = body(false);
    let out = rounded(&b, false, false, 1.0, Section::Chord).unwrap();
    assert_eq!(out.done.body.faces().count(), 13);
    let v = clean_volume(&out.done.body);
    assert!((v - (BODY - 7.852_898_217_43)).abs() <= ALLOWED, "{v}");
}

/// A wall 4 thick (x -2..2, y 0.25..20, z 0..20) less a ball of radius 10 about the origin:
/// the two circles where the ball leaves the wall's sides run between the same two end
/// planes, `y = 0.25` and `z = 0`.
fn trough() -> Brep {
    let wall = block(
        &frame([-2.0, 0.25, 0.0], Vec3::Z, Vec3::X),
        [4.0, 19.75, 20.0],
    );
    let ball = scx_make::sphere(
        &frame([0.0; 3], Vec3::Z, Vec3::X),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    op(&wall, &ball, BooleanOp::Subtract)
}

/// Two rounds side by side on one sphere, ending on the same planes. Truth, about the x axis:
/// a section's `rho (pi/2 - asin(0.25 / rho))` integrated over it (between the sphere and the
/// ball tangent to it and to the wall): the body is 1279.96140351 and each round 1.8 takes
/// 13.1970192098, their feet on the sphere 0.34 apart. At 2.05 the feet have crossed and the
/// rounds overlap: together they take 33.29398883, 2.2e-4 less than twice one, so a body
/// built as if they only touched is off by that.
#[test]
fn two_rounds_on_one_sphere_are_built_apart_and_never_overlapped() {
    let b = trough();
    let v = clean_volume(&b);
    assert!((v - 1_279.961_403_512).abs() <= ALLOWED, "{v}");
    let up = 96.0_f64.sqrt();
    let (y, z) = (up * 0.6, up * 0.8);
    let ask = |r: f64| {
        let doc = Document::with_resolution(b.resolution());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: vec![edge_at(&b, [-2.0, y, z]), edge_at(&b, [2.0, y, z])],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        blend_with(&b, &asks, &BlendOptions::default(), &mut cx)
    };
    let v = clean_volume(&ask(1.8).unwrap().done.body);
    assert!(
        (v - (1_279.961_403_512 - 26.394_038_419_7)).abs() <= ALLOWED,
        "{v}"
    );
    if let Ok(out) = ask(2.05) {
        let v = clean_volume(&out.done.body);
        assert!(
            (v - (1_279.961_403_512 - 33.293_988_828_4)).abs() <= ALLOWED,
            "{v}"
        );
    }
}
