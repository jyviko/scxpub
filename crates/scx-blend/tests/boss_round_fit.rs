// Written for solidcorex. Apache-2.0.
//! The size that fits a round rolled onto a boss (the pin's #16016,
//! `tangent_rollover.rs::a_boss_round_too_large_names_the_size_that_fits_the_boss`).
//!
//! The arm and boss: the profile `(0,-65) (0,-40) (-72,-40) (-72,-90)`, the arc about
//! `(-54,-90)` of radius 18 through `(-54,-108)` to `(-36,-90)`, then `(-36,-65)`, swept 5
//! along z. The round at C = `(-36,-65)` wider than the side x = -36 (25 long) rolls over the
//! side's tangent edge onto the boss's cylinder. Its ball touches y = -65 and the boss: the
//! centre is at `(x, -65 - r)`, `18 + r` from B = `(-54, -90)`, so `(x + 54)^2 = 86 r - 301`,
//! and its contact on y = -65 is straight above it. That contact stays on the face (x up to
//! 0) while `r <= (54^2 + 301) / 86 = 3217 / 86`. A larger round is refused as too large, and
//! the refusal names that bound less the fit margin (a thousand of the edge's accuracy,
//! 1e-5), at which it builds.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Span};

/// The largest round at C that builds, in closed form (module docs).
const BOSS_ROUND_FITS: f64 = 3217.0 / 86.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The arm and boss, swept 5 (the pin's `arm_and_boss`).
fn arm_and_boss() -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, -65.0), p(0.0, -40.0)),
        Segment::line(p(0.0, -40.0), p(-72.0, -40.0)),
        Segment::line(p(-72.0, -40.0), p(-72.0, -90.0)),
        Segment::arc(
            p(-54.0, -90.0),
            p(-72.0, -90.0),
            p(-36.0, -90.0),
            Sense::Forward,
        ),
        Segment::line(p(-36.0, -90.0), p(-36.0, -65.0)),
        Segment::line(p(-36.0, -65.0), p(0.0, -65.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `p` at its middle.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn try_round(b: &Brep, r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge_at(b, [-36.0, -65.0, 2.5])],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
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

/// The section area the round `r` adds at C (the pin's `boss_round_area`): bounded by
/// y = -65 from C to the ball's contact, the ball's arc to its contact on the boss, the
/// boss's arc to (-36, -90) and the side back to C, by Green's theorem.
fn boss_round_area(r: f64) -> f64 {
    let (bx, by, rb) = (-54.0, -90.0, 18.0);
    let cy = -65.0 - r;
    let cx = bx + ((rb + r) * (rb + r) - (cy - by) * (cy - by)).sqrt();
    let line = |a: (f64, f64), b: (f64, f64)| 0.5 * (a.0 * b.1 - b.0 * a.1);
    let arc = |ox: f64, oy: f64, rad: f64, from: f64, to: f64| {
        0.5 * (rad * rad * (to - from) + ox * rad * (fmath::sin(to) - fmath::sin(from))
            - oy * rad * (fmath::cos(to) - fmath::cos(from)))
    };
    let toward_b = fmath::atan2(by - cy, bx - cx);
    let total = line((-36.0, -65.0), (cx, -65.0))
        + arc(cx, cy, r, PI / 2.0, toward_b)
        + arc(bx, by, rb, toward_b - PI, 0.0)
        + line((-36.0, -90.0), (-36.0, -65.0));
    total.abs()
}

/// The round `r` at C builds a sound solid with the closed-form volume.
fn assert_boss_round_builds(r: f64) {
    let b = arm_and_boss();
    let got = try_round(&b, r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "r {r}");
    let profile = 72.0 * 25.0 + 36.0 * 25.0 + PI * 18.0 * 18.0 / 2.0;
    let want = 5.0 * (profile + boss_round_area(r));
    let after = vol(&got);
    assert!(
        (after - want).abs() < 1e-6 * want,
        "r {r}: the volume {after}, not {want}"
    );
}

/// A round at C too large for the face y = -65 is refused as too large, naming the largest
/// size at which its rails stay on the faces it rolls on, y = -65 and the boss it rolled
/// onto: the closed form [`BOSS_ROUND_FITS`] less the fit margin. Not the width of the side
/// it rolled off (25). The named size builds, as do radii between the built ones and it.
#[test]
fn a_boss_round_too_large_names_the_size_that_fits_the_boss() {
    // the closed form puts the contact on y = -65 at that face's end, x = 0
    let at = -54.0 + (86.0 * BOSS_ROUND_FITS - 301.0).sqrt();
    assert!(at.abs() < 1e-12, "the closed form's contact {at}");
    let mut named = Vec::new();
    for r in [38.0_f64, 40.0] {
        match try_round(&arm_and_boss(), r) {
            Err(InsertError::TooLarge { fits, site, .. }) => {
                assert!(
                    (fits - (BOSS_ROUND_FITS - 0.01)).abs() < 1e-9,
                    "r {r}: fit {fits}, the closed form {BOSS_ROUND_FITS} less 0.01"
                );
                // at the face y = -65's far end, x = 0
                let at = site.and_then(|s| s.at).unwrap();
                assert!(
                    at.x.abs() < 1e-6 && (at.y + 65.0).abs() < 1e-6,
                    "r {r}: the bound at {at:?}"
                );
                named.push(fits);
            }
            other => panic!("r {r}: {:?}", other.err()),
        }
    }
    for r in [32.0, 34.0, 36.0, 37.0, 37.4] {
        assert!(r < BOSS_ROUND_FITS);
        assert_boss_round_builds(r);
    }
    for size in named {
        assert_boss_round_builds(size);
    }
}

fn try_chamfer(b: &Brep, d: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge_at(b, [-36.0, -65.0, 2.5])],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// Row `PF1897`: an equal chamfer at C, whose rail on the side rolls over onto the boss as the
/// round's does, builds a sound solid at every size the pin builds it (pin probe, 12-07:
/// 26, 36, 37, 37.39, under the round's bound [`BOSS_ROUND_FITS`]); past the bound both
/// refuse it without naming a size (the pin's surface computation fails, status 1001; here
/// the rolled rail leaves its face, `Unrolled`). Its fit, sized as its ball's radius, is
/// checked in `insert`'s unit test.
#[test]
fn an_equal_chamfer_rolled_onto_the_boss_builds_where_the_pin_does() {
    let b = arm_and_boss();
    let before = vol(&b);
    let mut last = before;
    for d in [26.0, 36.0, 37.0, 37.39] {
        let got = try_chamfer(&b, d).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "d {d}");
        // a concave chamfer adds material, more the larger it is
        let v = vol(&got);
        assert!(v > last, "d {d}: {v} after {last}");
        last = v;
    }
    // refused naming the size (the pin's fit of a concave overflow, row PF6362), past the
    // last built above
    let got = try_chamfer(&b, 37.5).map(|b| vol(&b));
    assert!(
        matches!(got, Err(InsertError::TooLarge { fits, .. }) if fits > 37.3 && fits < 37.5),
        "{got:?}"
    );
}
