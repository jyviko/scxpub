// Written for solidcorex. Apache-2.0.
//! t2 review 1221zzVW (row PF6346): the part of a face a concave round really passes over.
//!
//! A quarter of a boss of radius 10 stands on a plate, cut by the plane x + y = 10 through the
//! ends of its arc, (10, 0) and (0, 10), flush with the plate's side. The plate's side runs out
//! past each end along x + y = 10, then turns along y = -c (x = -c). The round of 1 at the
//! boss's foot runs on past the arc's end up to the plate's side there, so with c = 0.4 it
//! passes over the plate's rim at y = -0.4, which lies wholly outside the arc's own quarter. A
//! second boss beside the plate's far side puts the plan on the crease trim's route for a
//! reason of its own.
//!
//! Truth: every round's fill stands on the plate at the distance d from its boss's wall
//! `1 - sqrt(1 - (1 - d)^2)` high, over the plate only, by quadrature over d.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_4, TAU};

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeShape};
use scx_check::Scope;
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::cylinder;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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

fn prism(segs: Vec<Segment>, low: f64, high: f64, cx: &mut Cx<'_>) -> Brep {
    let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(low), Length::from_mm(high));
    extrude(&region, &Frame::WORLD, span, cx).unwrap().body
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect()
}

/// A whole boss of `radius` at `(x, y)`, 5 high over the plate's top z = 0.
fn boss([x, y]: [f64; 2], radius: f64) -> Brep {
    let f = Frame::new(Point3::new(x, y, -1.0), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    cylinder(&f, mm(radius), mm(6.0), &Document::default())
        .unwrap()
        .body
}

/// [`added_at`] the size 1.
fn added(body: &Brep, proofs: Proofs) -> Result<f64, InsertError> {
    added_at(body, 1.0, proofs)
}

/// `body` with the circles on its plate's top rounded `size`: what that adds, the result
/// checked.
fn added_at(body: &Brep, size: f64, proofs: Proofs) -> Result<f64, InsertError> {
    let foot = |e: &Edge<'_>| {
        matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
            if c.frame().origin().z.abs() <= 1e-9)
    };
    let asks = [BlendAsk {
        edges: body.edges().filter(foot).map(Edge::id).collect(),
        size: Size::Radius(Length::from_mm(size)),
        section: Section::Circle,
    }];
    let out = with_cx(proofs, |cx| {
        blend_with(body, &asks, &BlendOptions::default(), cx).map(|b| b.done.body)
    })?;
    let found = with_cx(proofs, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{proofs:?}: {found:?}"
    );
    Ok(vol(&out) - vol(body))
}

/// The round of `size` about a boss of radius `r`, over the angle `over(rho)` of the plate at
/// the distance `rho` from the boss's axis. With `rho = r + size (1 - cos t)` the height is
/// `size (1 - sin t)`, and the angle is smooth but at the given cuts of `rho`; composite
/// Gauss-Legendre between.
fn round(r: f64, size: f64, over: &dyn Fn(f64) -> f64, cuts: &[f64]) -> f64 {
    const X: [f64; 3] = [
        0.238_619_186_083_196_9,
        0.661_209_386_466_264_5,
        0.932_469_514_203_152,
    ];
    const W: [f64; 3] = [
        0.467_913_934_572_691,
        0.360_761_573_048_138_6,
        0.171_324_492_379_170_36,
    ];
    let f = |t: f64| {
        let rho = r + size * (1.0 - fmath::cos(t));
        over(rho) * rho * size * size * (1.0 - fmath::sin(t)) * fmath::sin(t)
    };
    let mut at: Vec<f64> = cuts
        .iter()
        .filter(|c| **c > r && **c < r + size)
        .map(|c| fmath::acos((r + size - c) / size))
        .collect();
    at.extend([0.0, core::f64::consts::FRAC_PI_2]);
    at.sort_unstable_by(f64::total_cmp);
    let mut sum = 0.0;
    for (a, b) in at.iter().zip(at.iter().skip(1)) {
        // the angle starts as a square root at a cut: graded towards both ends
        let n = 400_u32;
        let g = |i: u32| {
            let u = f64::from(i) / f64::from(n);
            a + (b - a) * u * u * (3.0 - 2.0 * u)
        };
        for i in 0..n {
            let (c, h) = (0.5 * (g(i) + g(i + 1)), 0.5 * (g(i + 1) - g(i)));
            for (x, w) in X.iter().zip(W) {
                sum += w * h * (f(c - h * x) + f(c + h * x));
            }
        }
    }
    sum
}

/// The whole ring about a boss of radius `r` less what lies more than `wall` from its axis to
/// one side.
fn ring_behind(r: f64, wall: f64) -> f64 {
    ring_behind_at(r, wall, 1.0)
}

/// [`ring_behind`] for a round of `size`.
fn ring_behind_at(r: f64, wall: f64, size: f64) -> f64 {
    let over = |rho: f64| TAU - 2.0 * fmath::acos((wall / rho).min(1.0));
    round(r, size, &over, &[wall])
}

/// The quarter's round over the plate: at `rho`, from the plane x + y = 10 or the rim `c` past
/// the end, whichever is nearer, at each end.
fn quarter(c: [f64; 2]) -> f64 {
    quarter_at(c, 1.0)
}

/// [`quarter`] for a round of `size`.
fn quarter_at(c: [f64; 2], size: f64) -> f64 {
    let end = |rho: f64, c: f64| {
        let side = fmath::acos((10.0 / (rho * 2.0_f64.sqrt())).min(1.0));
        side.min(FRAC_PI_4 + fmath::asin(c / rho))
    };
    // x + y = 10 and y = -c meet at the radius hypot(10 + c, c)
    let cuts: Vec<f64> = c.iter().map(|c| fmath::hypot(10.0 + c, *c)).collect();
    round(10.0, size, &|rho| end(rho, c[0]) + end(rho, c[1]), &cuts)
}

/// The quarter boss on its plate, the plate's side turning `c` past each end of the arc; with
/// `second`, a boss of radius 4 whose axis is 4.8 from the plate's side x = 40.
fn plate(c: [f64; 2], second: bool, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let top = [
            [-c[1], 10.0 + c[1]],
            [10.0 + c[0], -c[0]],
            [40.0, -c[0]],
            [40.0, 20.0],
            [-c[1], 20.0],
        ];
        let slab = prism(polygon(&top), -5.0, 0.0, cx);
        let (a, b) = (Point2::new(10.0, 0.0), Point2::new(0.0, 10.0));
        let sector = vec![
            Segment::arc(Point2::new(0.0, 0.0), a, b, Sense::Forward),
            Segment::line(b, a),
        ];
        let sector = prism(sector, -1.0, 5.0, cx);
        let body = boolean(&slab, &sector, BooleanOp::Union, cx).unwrap().body;
        if !second {
            return body;
        }
        let other = boss([35.2, 7.0], 4.0);
        boolean(&body, &other, BooleanOp::Union, cx).unwrap().body
    })
}

/// Whether `e` names the room beside the second boss of `plate([3, 3])`: 4.8 from its axis to
/// the side x = 40 less its radius 4, so 0.8 less at most the fit's margin, at the side's
/// nearest point (40, 7, 0); and that size builds, both rounds whole on the plate.
fn names_the_second_boss_s_room(e: &InsertError, proofs: Proofs) -> bool {
    let InsertError::TooLarge {
        fits,
        site: Some(site),
        ..
    } = e
    else {
        return false;
    };
    let c = [3.0, 3.0];
    let truth = quarter_at(c, *fits) + ring_behind_at(4.0, 4.8, *fits);
    *fits < 0.8
        && 0.8 - fits < 0.0101
        && site
            .at
            .is_some_and(|p| (p - Point3::new(40.0, 7.0, 0.0)).length() < 1e-3)
        && added_at(&plate(c, true, proofs), *fits, proofs).is_ok_and(|v| (v - truth).abs() <= 1e-6)
}

/// The plate's rim past either end of the arc, or both, beside a second overflow and alone: the
/// round is clipped by it or refused, never built past it. With the rim out of reach and no
/// second overflow it builds whole.
#[test]
fn a_round_past_its_arc_s_end_is_clipped_by_the_rim_there_or_refused() {
    let mut wrong = Vec::new();
    for c in [[0.4, 0.4], [0.4, 3.0], [3.0, 0.4], [3.0, 3.0]] {
        for second in [true, false] {
            let truth = quarter(c) + if second { ring_behind(4.0, 4.8) } else { 0.0 };
            for proofs in MODES {
                let got = added(&plate(c, second, proofs), proofs);
                let alone = c == [3.0, 3.0] && !second;
                let right = match &got {
                    Ok(v) => (v - truth).abs() <= 1e-6,
                    // the crease trim takes no concave round run on past its end face
                    Err(InsertError::Unrolled { .. }) => !alone,
                    // where only the second boss's round leaves the plate, the refusal names
                    // the size that stays on it (row PF6362)
                    Err(e) if c == [3.0, 3.0] && second => names_the_second_boss_s_room(e, proofs),
                    Err(_) => false,
                };
                if !right {
                    wrong.push(format!("{c:?} {second} {proofs:?}: {got:?}, truth {truth}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A whole ring: a boss of radius 9.5 half a millimetre from the plate's side x = 10, the plate
/// notched beyond x = -20 down to y = 10.2. The notch's wall, continued, would cut the round
/// (it reaches y = 10.5) where the plate goes on; only x = 10 ends it.
#[test]
fn a_notch_out_of_reach_does_not_cap_a_boss_s_round() {
    let truth = ring_behind(9.5, 10.0);
    for proofs in MODES {
        let body = with_cx(proofs, |cx| {
            let top = [
                [-40.0, -30.0],
                [10.0, -30.0],
                [10.0, 30.0],
                [-20.0, 30.0],
                [-20.0, 10.2],
                [-40.0, 10.2],
            ];
            let slab = prism(polygon(&top), -5.0, 0.0, cx);
            boolean(&slab, &boss([0.0, 0.0], 9.5), BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        let got = added(&body, proofs);
        assert!(
            got.as_ref().is_ok_and(|v| (v - truth).abs() <= 1e-6),
            "{proofs:?}: {got:?}, truth {truth}"
        );
    }
}
