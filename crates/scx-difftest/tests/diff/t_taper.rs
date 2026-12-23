// Written for solidcorex. Apache-2.0.
//! The tapered-extrusion outcome difftest (research 78 TA5): `scx_taper::extrude` and the
//! pin's drafted `extrude` (`solidcore-ops`), each judged against closed forms.
//!
//! **Truth, not the other side.** Every case states its truths (`Want`):
//! - frusta and prismatoids by the prismatoid formula `h/6 (A0 + 4 Am + A1)` (exact for a
//!   section area quadratic in the height: polygons moved in by `z t`, circles);
//! - a circle's frustum `pi h/3 (R^2 + R r + r^2)` and its cone `pi r^2 (r/t)/3`;
//! - the apex solid of a triangle (`A h/3`, `h` its inradius over `t`) and a strip's ridge
//!   (`b^2 (3a - b)/(12 t)`);
//! - a rounded outward corner by Steiner's formula, `A h + P t h^2/2 + pi t^2 h^3/3`;
//! - the pin's half disc under `Tangent`, the integral of `pi r^2/2 + 2 r k z`, whose value
//!   is 6555.9139 (derived here, not read from the pin);
//! - the half disc under `Extend`, the integral of the offset region's area, by Gauss
//!   quadrature of a closed-form integrand;
//! - the faces by construction: a wall per profile piece, the caps, and a wall per corner
//!   the rule inserts (none when the solid closes at its apex).
//!
//! **The result contract.** Operations do not run it (04, 27 Nov); this test applies
//! `scx_check::contract` to every solid scx builds.
//!
//! **Events.** Walls that meet below the end go on in stages (research 88, make-primitives
//! slice 3): the dumbbell past its neck, a chamfer that vanishes, a V notch that splits the
//! section and a rounded corner that closes before the ridge each build with their closed
//! form. Angles at or past 90 degrees are refused (`t_taper_refusals`).
//!
//! **Findings.** A pin answer that contradicts truth must be covered by a
//! `pin_defects::taper` entry naming the case and the quantity, with its reason. An entry
//! that covers nothing fails the run. Every scx check must pass.
//!
//! **Run twice.** scx's build is run twice per case: each answer's bits, and the body's
//! encoding, must agree. There is no work row: `extrude` keeps no counter.

#![allow(clippy::disallowed_methods, clippy::expect_used)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;
use std::collections::BTreeSet;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_taper::{Corner, Span, Taper, TaperError, TaperFaces, TaperRefusal, extrude};

#[cfg(scx_pin_recorder)]
use crate::pin_cache;
#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::Pins;
#[cfg(not(scx_pin_recorder))]
use crate::pin_defects;
use crate::pin_got::{Got, PinCall, dec_got, pin_call};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Who {
    Both,
    Scx,
}

/// `|got - value| <= abs + rel |value|`.
#[derive(Clone, Copy, Debug)]
struct Want {
    what: &'static str,
    value: f64,
    rel: f64,
    abs: f64,
    who: Who,
}

impl Want {
    fn holds(&self, got: f64) -> bool {
        (got - self.value).abs() <= self.abs + self.rel * self.value.abs()
    }
}

/// A volume both sides are asked: the pin's own claim is 1e-6.
fn volume(value: f64) -> Want {
    Want {
        what: "volume",
        value,
        rel: 1e-6,
        abs: 1e-9,
        who: Who::Both,
    }
}

fn faces(n: usize, who: Who) -> Want {
    Want {
        what: "faces",
        value: n as f64,
        rel: 0.0,
        abs: 0.0,
        who,
    }
}

struct Built {
    body: Brep,
    faces: TaperFaces,
}

struct Case {
    name: &'static str,
    wants: Vec<Want>,
    scx: fn() -> Result<Built, String>,
    pin: Result<PinCall, &'static str>,
}

// ---------------------------------------------------------------------------------------
// scx's side

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, Document::default().resolution()).unwrap()
}

fn polygon(pts: &[Point2]) -> Vec<Segment> {
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect()
}

fn rect(a: f64, b: f64) -> Vec<Segment> {
    polygon(&[p(0.0, 0.0), p(a, 0.0), p(a, b), p(0.0, b)])
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(p(0.0, 0.0), r, Sense::Forward)]
}

fn half_disc() -> Vec<Segment> {
    vec![
        Segment::line(p(-20.0, 0.0), p(20.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(20.0, 0.0), p(-20.0, 0.0), Sense::Forward),
    ]
}

fn dumbbell() -> Vec<Segment> {
    polygon(&[
        p(0.0, 0.0),
        p(4.0, 0.0),
        p(4.0, 1.5),
        p(6.0, 1.5),
        p(6.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 4.0),
        p(6.0, 4.0),
        p(6.0, 2.5),
        p(4.0, 2.5),
        p(4.0, 4.0),
        p(0.0, 4.0),
    ])
}

/// The dumbbell's volume to `h`: below the neck (closing at 0.5) the region moved in, above
/// it two 3 x 3 squares closing at their apexes at 2.
fn dumbbell_volume(h: f64) -> f64 {
    let below = |h: f64| 34.0 * h - 34.0 * h * h / 2.0 + 4.0 * h * h * h / 3.0;
    if h <= 0.5 {
        return below(h);
    }
    let s = 3.0 - 2.0 * (h.min(2.0) - 0.5);
    below(0.5) + 2.0 * (27.0 - s * s * s) / 6.0
}

/// The 10 x 4 rectangle with a 0.5 chamfer at (10, 4).
fn chamfered() -> Vec<Segment> {
    polygon(&[
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 3.5),
        p(9.5, 4.0),
        p(0.0, 4.0),
    ])
}

/// The chamfered rectangle at 45 degrees to its ridge at 2. The chamfer closes at
/// `d0 = 0.5 sqrt 2 / (2 tan 22.5)`; the section at `d` is `(10 - 2d)(4 - 2d)` less the cut
/// corner, whose legs shrink linearly to 0 at `d0`. Its area is quadratic on each side of
/// `d0`, so the prismatoid formula is exact per piece.
fn chamfered_volume() -> f64 {
    let d0 = 0.5 * 2f64.sqrt() / (2.0 * tan(22.5));
    let area = |d: f64| {
        let c = if d < d0 { 0.5 * (1.0 - d / d0) } else { 0.0 };
        (10.0 - 2.0 * d) * (4.0 - 2.0 * d) - c * c / 2.0
    };
    prismatoid(d0, area) + prismatoid(2.0 - d0, |z| area(d0 + z))
}

/// A V notch from the top whose tip, 1 above the base, meets it at `d = 1 / (1 + sqrt 10)`.
fn notched() -> Vec<Segment> {
    polygon(&[
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(10.0, 4.0),
        p(6.0, 4.0),
        p(5.0, 1.0),
        p(4.0, 4.0),
        p(0.0, 4.0),
    ])
}

/// The V notch to 1. Below the split at `s = 1 / (1 + sqrt 10)` the section's area is
/// `A0 - P d + K d^2` (`K`, the sum of `cot(a/2)` over the interior angles `a`); above it
/// two mirror-image quadrilaterals go on, each by the same formula from its own section at
/// `s`. No other event comes before 1.
fn notched_volume() -> f64 {
    let r = 10f64.sqrt();
    let s = 1.0 / (1.0 + r);
    let piece = |a: f64, per: f64, k: f64, h: f64| a * h - per * h * h / 2.0 + k * h * h * h / 3.0;
    let below = piece(37.0, 26.0 + 2.0 * r, 1.0 + 2.0 * (r - 1.0) / 3.0, s);
    // the left part at s: bottom y = s from x = s to 5, top y = 4 - s from x = s to `xt`
    let hgt = 4.0 - 2.0 * s;
    let xt = (12.0 + s - r * s) / 3.0;
    let area = hgt * ((5.0 - s) + (xt - s)) / 2.0;
    let per = (5.0 - s) + hgt + (xt - s) + hgt * r / 3.0;
    below + 2.0 * piece(area, per, 2.0 + 2.0 * r / 3.0, 1.0 - s)
}

/// The 10 x 4 rectangle with its (10, 4) corner rounded at radius 1: the arc closes at 1,
/// then the ridge at 2.
fn rounded() -> Vec<Segment> {
    vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 3.0)),
        Segment::arc(p(9.0, 3.0), p(10.0, 3.0), p(9.0, 4.0), Sense::Forward),
        Segment::line(p(9.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ]
}

/// The rectangle's hip roof to 2 less the rounded corner's missing area
/// `(1 - pi/4)(1 - d)^2` below 1.
fn rounded_volume() -> f64 {
    let roof = |h: f64| 40.0 * h - 14.0 * h * h + 4.0 * h * h * h / 3.0;
    roof(2.0) - (1.0 - PI / 4.0) / 3.0
}

fn taper_scx(r: &Region, span: [f64; 2], deg: f64, corner: Corner) -> Result<Built, TaperError> {
    extrude(
        r,
        &Frame::WORLD,
        Span::new(mm(span[0]), mm(span[1])),
        Taper::new(deg.to_radians(), corner),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .map(|m| Built {
        body: m.body,
        faces: m.faces,
    })
}

fn build(
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    h: f64,
    deg: f64,
    corner: Corner,
) -> Result<Built, String> {
    taper_scx(&region(outer, holes), [0.0, h], deg, corner).map_err(|e| format!("{e:?}"))
}

const ACCURACY: f64 = 1e-10;

fn measure_volume(b: &Brep) -> Result<f64, String> {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(ACCURACY).map_err(|e| e.to_string())?,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|e| e.value)
    .map_err(|e| e.to_string())
}

fn read(b: &Brep) -> Got {
    vec![
        ("volume", measure_volume(b)),
        ("faces", Ok(b.faces().len() as f64)),
    ]
}

// ---------------------------------------------------------------------------------------
// The pin's side: built by the recorder only (`cfg(scx_pin_recorder)`, 80 QK10, QK13)

// pin driver: begin
#[cfg(scx_pin_recorder)]
mod pin_side {
    use super::Got;
    use core::f64::consts::{PI, TAU};
    pub use ops::sweep::DraftCorner as Pk;
    use solidcore_ops as ops;

    pub fn pin_curves(outer: &[Pc]) -> Vec<ops::sweep::Curve> {
        outer
            .iter()
            .map(|c| match *c {
                Pc::Line(a, b) => ops::sweep::Curve::Line {
                    start: [a[0], a[1], 0.0],
                    end: [b[0], b[1], 0.0],
                },
                Pc::Arc(c, r, start, end) => ops::sweep::Curve::Arc {
                    center: [c[0], c[1], 0.0],
                    axis: [0.0, 0.0, 1.0],
                    reference: [1.0, 0.0, 0.0],
                    radius: r,
                    start,
                    end,
                },
            })
            .collect()
    }

    /// A profile piece in the pin's terms, counter-clockwise in the xy plane.
    #[derive(Clone, Copy)]
    pub enum Pc {
        Line([f64; 2], [f64; 2]),
        Arc([f64; 2], f64, f64, f64),
    }

    pub fn pin_polygon(pts: &[[f64; 2]]) -> Vec<Pc> {
        (0..pts.len())
            .map(|i| Pc::Line(pts[i], pts[(i + 1) % pts.len()]))
            .collect()
    }

    pub fn pin_rect(a: f64, b: f64) -> Vec<Pc> {
        pin_polygon(&[[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]])
    }

    pub fn pin_circle(r: f64) -> Vec<Pc> {
        vec![Pc::Arc([0.0, 0.0], r, 0.0, TAU)]
    }

    pub fn pin_half_disc() -> Vec<Pc> {
        vec![
            Pc::Line([-20.0, 0.0], [20.0, 0.0]),
            Pc::Arc([0.0, 0.0], 20.0, 0.0, PI),
        ]
    }

    pub fn pin_taper(profile: &[Pc], h: f64, deg: f64, corner: ops::sweep::DraftCorner) -> Got {
        ops::session::set_thread_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied())
            .unwrap();
        match ops::sweep::extrude(
            &pin_curves(profile),
            [0.0, 0.0, 1.0],
            h,
            deg.to_radians(),
            corner,
            true,
        ) {
            Ok(b) => vec![
                ("volume", b.volume(1e-8).map_err(|e| format!("{e:?}"))),
                (
                    "faces",
                    b.counts()
                        .map(|c| c[0] as f64)
                        .map_err(|e| format!("{e:?}")),
                ),
            ],
            Err(e) => vec![("error", Err(format!("{e:?}")))],
        }
    }
}
#[cfg(scx_pin_recorder)]
use pin_side::*;

/// The record file, beside the count files, and the sources of its driver.
const PIN_RECORD: &str = "taper_pin.txt";
const PIN_DRIVERS: [&str; 2] = ["t_taper.rs", "pin_got.rs"];

/// Records the pin's answer to every case that has one (the recorder's `taper`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let pins = Pins::open("taper", PIN_RECORD, &PIN_DRIVERS);
    pin_cache::par(
        &cases(),
        || {},
        |c| {
            if let Ok(call) = &c.pin {
                pins.record(c.name, call.inputs(c.name), call.run, |g| {
                    let mut e = Enc::default();
                    crate::pin_got::enc_got(&mut e, g);
                    e.0
                });
            }
        },
    );
    pins.finish();
}
// pin driver: end

/// The record, opened once per process.
fn pins() -> &'static Pins {
    static PINS: std::sync::OnceLock<Pins> = std::sync::OnceLock::new();
    PINS.get_or_init(|| Pins::open("taper", PIN_RECORD, &PIN_DRIVERS))
}

// ---------------------------------------------------------------------------------------
// Closed forms

/// `integral_0^h f(z) dz` by Gauss-Legendre on 64 panels of 5 points: exact to rounding
/// for these smooth integrands.
fn integral(h: f64, f: impl Fn(f64) -> f64) -> f64 {
    let x = [0.0, 0.538_469_310_105_683_1, 0.906_179_845_938_664_0];
    let w = [
        0.568_888_888_888_888_9,
        0.478_628_670_499_366_5,
        0.236_926_885_056_189_1,
    ];
    let n = 64;
    let dz = h / f64::from(n);
    let mut s = 0.0;
    for i in 0..n {
        let m = (f64::from(i) + 0.5) * dz;
        s += w[0] * f(m);
        for k in 1..3 {
            s += w[k] * (f(m - 0.5 * dz * x[k]) + f(m + 0.5 * dz * x[k]));
        }
    }
    s * 0.5 * dz
}

/// The prismatoid formula for a section area `area(z)` that is quadratic in `z`.
fn prismatoid(h: f64, area: impl Fn(f64) -> f64) -> f64 {
    h / 6.0 * (area(0.0) + 4.0 * area(0.5 * h) + area(h))
}

fn tan(deg: f64) -> f64 {
    deg.to_radians().tan()
}

/// A rectangle `a x b` moved in by `z t` on every side.
fn rect_prismatoid(a: f64, b: f64, h: f64, deg: f64) -> f64 {
    let t = tan(deg);
    prismatoid(h, |z| (a - 2.0 * z * t) * (b - 2.0 * z * t))
}

/// A circle of radius `r` moved in by `z t`.
fn disc_prismatoid(r: f64, h: f64, deg: f64) -> f64 {
    let t = tan(deg);
    prismatoid(h, |z| PI * (r - z * t) * (r - z * t))
}

// ---------------------------------------------------------------------------------------
// The cases

fn cases() -> Vec<Case> {
    let hd_t = |h: f64, deg: f64| {
        // Tangent: a half disc of radius r + d on a strip 2 (r + d) wide and d deep, d = z k.
        let k = tan(-deg);
        integral(h, |z| {
            let r = 20.0 + k * z;
            PI * r * r / 2.0 + 2.0 * r * k * z
        })
    };
    let hd_ext = |h: f64, deg: f64| {
        // Extend: the line moves out to y = -d, the arc to radius 20 + d.
        let k = tan(-deg);
        integral(h, |z| {
            let (r, d) = (20.0 + k * z, k * z);
            PI * r * r / 2.0
                + d * (r * r - d * d).sqrt()
                + r * r * (d / (r * r - d * d).sqrt()).atan()
        })
    };
    // Steiner's rounded offset of a convex region: A + P d + pi d^2.
    let steiner = |a: f64, per: f64, h: f64, deg: f64| {
        let t = tan(-deg);
        a * h + per * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0
    };
    vec![
        Case {
            name: "frustum-square-in-10",
            wants: vec![
                volume(rect_prismatoid(10.0, 10.0, 4.0, 10.0)),
                faces(6, Who::Both),
            ],
            scx: || build(rect(10.0, 10.0), vec![], 4.0, 10.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_rect(10.0, 10.0),
                4.0,
                10.0,
                Pk::Curvature
            ))),
        },
        Case {
            name: "frustum-square-out-10",
            wants: vec![
                volume(rect_prismatoid(10.0, 10.0, 4.0, -10.0)),
                faces(6, Who::Both),
            ],
            scx: || build(rect(10.0, 10.0), vec![], 4.0, -10.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_rect(10.0, 10.0),
                4.0,
                -10.0,
                Pk::Curvature
            ))),
        },
        Case {
            name: "frustum-square-in-30",
            wants: vec![
                volume(rect_prismatoid(10.0, 10.0, 4.0, 30.0)),
                faces(6, Who::Both),
            ],
            scx: || build(rect(10.0, 10.0), vec![], 4.0, 30.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_rect(10.0, 10.0),
                4.0,
                30.0,
                Pk::Curvature
            ))),
        },
        Case {
            name: "prismatoid-rect-6x3-in-10",
            wants: vec![
                volume(rect_prismatoid(6.0, 3.0, 2.0, 10.0)),
                faces(6, Who::Both),
            ],
            scx: || build(rect(6.0, 3.0), vec![], 2.0, 10.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_rect(6.0, 3.0),
                2.0,
                10.0,
                Pk::Curvature
            ))),
        },
        Case {
            // Rounded outward: a cone at each of the four corners, 4 + 4 + 2 faces.
            name: "rect-6x3-round-out-10",
            wants: vec![
                volume(steiner(18.0, 18.0, 2.0, -10.0)),
                faces(10, Who::Both),
            ],
            scx: || build(rect(6.0, 3.0), vec![], 2.0, -10.0, Corner::Round),
            pin: Ok(pin_call!(pin_taper(
                &pin_rect(6.0, 3.0),
                2.0,
                -10.0,
                Pk::Round
            ))),
        },
        Case {
            name: "frustum-circle-in-15",
            wants: vec![volume(disc_prismatoid(5.0, 3.0, 15.0)), faces(3, Who::Both)],
            scx: || build(circle(5.0), vec![], 3.0, 15.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_circle(5.0),
                3.0,
                15.0,
                Pk::Curvature
            ))),
        },
        Case {
            name: "frustum-circle-out-15",
            wants: vec![
                volume(disc_prismatoid(5.0, 3.0, -15.0)),
                faces(3, Who::Both),
            ],
            scx: || build(circle(5.0), vec![], 3.0, -15.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_circle(5.0),
                3.0,
                -15.0,
                Pk::Curvature
            ))),
        },
        Case {
            // r = 2 at 45 degrees closes at height 2: the cone, with no end cap.
            name: "cone-circle-apex",
            wants: vec![volume(PI * 4.0 * 2.0 / 3.0), faces(2, Who::Scx)],
            scx: || {
                let b = build(circle(2.0), vec![], 10.0, 45.0, Corner::Extend)?;
                if !b.faces.ends.is_empty() {
                    return Err("an end cap on a solid that closes".into());
                }
                Ok(b)
            },
            pin: Ok(pin_call!(pin_taper(
                &pin_circle(2.0),
                10.0,
                45.0,
                Pk::Curvature
            ))),
        },
        Case {
            // The 3-4-5 triangle's inradius is 1: it closes at height 1, volume A h/3 = 2.
            name: "pyramid-triangle-apex",
            wants: vec![volume(2.0), faces(4, Who::Scx)],
            scx: || {
                let tri = polygon(&[p(0.0, 0.0), p(4.0, 0.0), p(0.0, 3.0)]);
                let b = build(tri, vec![], 5.0, 45.0, Corner::Extend)?;
                if !b.faces.ends.is_empty() {
                    return Err("an end cap on a solid that closes".into());
                }
                Ok(b)
            },
            pin: Ok(pin_call!(pin_taper(
                &pin_polygon(&[[0.0, 0.0], [4.0, 0.0], [0.0, 3.0]]),
                5.0,
                45.0,
                Pk::Curvature,
            ))),
        },
        Case {
            // A 3 x 2 rectangle at 45 degrees closes at height 1 to a ridge 1 long:
            // integral of (3 - 2z)(2 - 2z) over [0, 1] = 6 - 5 + 4/3.
            name: "ridge-strip-3x2",
            wants: vec![volume(7.0 / 3.0), faces(5, Who::Scx)],
            scx: || build(rect(3.0, 2.0), vec![], 10.0, 45.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_rect(3.0, 2.0),
                10.0,
                45.0,
                Pk::Curvature
            ))),
        },
        Case {
            // (10 - 2d)^2 - pi (2 + d)^2, d = z t: the hole's wall widens as the outer
            // narrows. The pin's drafted extrude takes one closed loop.
            name: "square-round-hole-in-10",
            wants: vec![
                volume({
                    let t = tan(10.0);
                    let hole = prismatoid(2.0, |z| PI * (2.0 + z * t) * (2.0 + z * t));
                    rect_prismatoid(10.0, 10.0, 2.0, 10.0) - hole
                }),
                faces(7, Who::Scx),
            ],
            scx: || {
                let hole = vec![Segment::circle(p(5.0, 5.0), 2.0, Sense::Reversed)];
                build(rect(10.0, 10.0), vec![hole], 2.0, 10.0, Corner::Extend)
            },
            pin: Err(
                "the pin's drafted extrude takes one closed loop (a profile with a hole is refused)",
            ),
        },
        Case {
            name: "half-disc-extend-out-3",
            wants: vec![volume(hd_ext(10.0, -3.0)), faces(4, Who::Both)],
            scx: || build(half_disc(), vec![], 10.0, -3.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_half_disc(),
                10.0,
                -3.0,
                Pk::Curvature
            ))),
        },
        Case {
            // 6555.9139: the pin's own golden figure, derived here.
            name: "half-disc-tangent-out-3",
            wants: vec![volume(hd_t(10.0, -3.0)), faces(6, Who::Both)],
            scx: || build(half_disc(), vec![], 10.0, -3.0, Corner::Tangent),
            pin: Ok(pin_call!(pin_taper(
                &pin_half_disc(),
                10.0,
                -3.0,
                Pk::Tangent
            ))),
        },
        Case {
            // The half disc is convex: A = pi r^2/2, P = pi r + 2 r.
            name: "half-disc-round-out-3",
            wants: vec![
                volume(steiner(PI * 200.0, PI * 20.0 + 40.0, 10.0, -3.0)),
                faces(6, Who::Both),
            ],
            scx: || build(half_disc(), vec![], 10.0, -3.0, Corner::Round),
            pin: Ok(pin_call!(pin_taper(
                &pin_half_disc(),
                10.0,
                -3.0,
                Pk::Round
            ))),
        },
        Case {
            // The neck 1 wide closes at 0.5 at 45 degrees; below it, with A0 = 34, P = 34
            // and net four convex corners: A0 H - P H^2/2 + 4 H^3/3.
            name: "dumbbell-below-the-neck",
            wants: vec![volume({
                let h = 0.4;
                34.0 * h - 34.0 * h * h / 2.0 + 4.0 * h * h * h / 3.0
            })],
            scx: || build(dumbbell(), vec![], 0.4, 45.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_polygon(&[
                    [0.0, 0.0],
                    [4.0, 0.0],
                    [4.0, 1.5],
                    [6.0, 1.5],
                    [6.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 4.0],
                    [6.0, 4.0],
                    [6.0, 2.5],
                    [4.0, 2.5],
                    [4.0, 4.0],
                    [0.0, 4.0],
                ]),
                0.4,
                45.0,
                Pk::Curvature,
            ))),
        },
        Case {
            // Past the neck: two squares go on; the bulbs' sides by the neck are one face
            // each, so 10 walls, the base and the two ends.
            name: "dumbbell-past-the-neck",
            wants: vec![volume(dumbbell_volume(1.2)), faces(13, Who::Scx)],
            scx: || build(dumbbell(), vec![], 1.2, 45.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_polygon(&[
                    [0.0, 0.0],
                    [4.0, 0.0],
                    [4.0, 1.5],
                    [6.0, 1.5],
                    [6.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 4.0],
                    [6.0, 4.0],
                    [6.0, 2.5],
                    [4.0, 2.5],
                    [4.0, 4.0],
                    [0.0, 4.0],
                ]),
                1.2,
                45.0,
                Pk::Curvature,
            ))),
        },
        Case {
            // To the squares' apexes: no end cap.
            name: "dumbbell-to-the-apexes",
            wants: vec![volume(dumbbell_volume(2.0)), faces(11, Who::Scx)],
            scx: || build(dumbbell(), vec![], 2.0, 45.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_polygon(&[
                    [0.0, 0.0],
                    [4.0, 0.0],
                    [4.0, 1.5],
                    [6.0, 1.5],
                    [6.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 4.0],
                    [6.0, 4.0],
                    [6.0, 2.5],
                    [4.0, 2.5],
                    [4.0, 4.0],
                    [0.0, 4.0],
                ]),
                2.0,
                45.0,
                Pk::Curvature,
            ))),
        },
        Case {
            // The chamfer's wall closes at d0, then the hip roof at 2.
            name: "chamfer-vanishes",
            wants: vec![volume(chamfered_volume()), faces(6, Who::Scx)],
            scx: || build(chamfered(), vec![], 2.0, 45.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &pin_polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 3.5], [9.5, 4.0], [0.0, 4.0]]),
                2.0,
                45.0,
                Pk::Curvature,
            ))),
        },
        Case {
            // The notch's tip meets the base: two parts go on, each with its end cap.
            name: "v-notch-splits",
            wants: vec![volume(notched_volume()), faces(10, Who::Scx)],
            scx: || {
                let b = build(notched(), vec![], 1.0, 45.0, Corner::Extend)?;
                if b.faces.ends.len() != 2 {
                    return Err(format!("{} end caps, not 2", b.faces.ends.len()));
                }
                Ok(b)
            },
            pin: Ok(pin_call!(pin_taper(
                &pin_polygon(&[
                    [0.0, 0.0],
                    [10.0, 0.0],
                    [10.0, 4.0],
                    [6.0, 4.0],
                    [5.0, 1.0],
                    [4.0, 4.0],
                    [0.0, 4.0],
                ]),
                1.0,
                45.0,
                Pk::Curvature,
            ))),
        },
        Case {
            // Two events in one span: the arc closes at 1, the ridge at 2.
            name: "rounded-corner-two-events",
            wants: vec![volume(rounded_volume()), faces(6, Who::Scx)],
            scx: || build(rounded(), vec![], 2.0, 45.0, Corner::Extend),
            pin: Ok(pin_call!(pin_taper(
                &[
                    Pc::Line([0.0, 0.0], [10.0, 0.0]),
                    Pc::Line([10.0, 0.0], [10.0, 3.0]),
                    Pc::Arc([9.0, 3.0], 1.0, 0.0, FRAC_PI_2),
                    Pc::Line([9.0, 4.0], [0.0, 4.0]),
                    Pc::Line([0.0, 4.0], [0.0, 0.0]),
                ],
                2.0,
                45.0,
                Pk::Curvature,
            ))),
        },
        Case {
            // A descending span (3 down to -1) is the same solid as an ascending one.
            name: "frustum-square-descending-span",
            wants: vec![
                Want {
                    who: Who::Scx,
                    ..volume(rect_prismatoid(10.0, 10.0, 4.0, 10.0))
                },
                faces(6, Who::Scx),
            ],
            scx: || {
                taper_scx(
                    &region(rect(10.0, 10.0), vec![]),
                    [3.0, -1.0],
                    10.0,
                    Corner::Extend,
                )
                .map_err(|e| format!("{e:?}"))
            },
            pin: Err(
                "the pin's extrude has a direction and a distance from the profile's plane; the same solid is the ascending case",
            ),
        },
    ]
}

// ---------------------------------------------------------------------------------------
// Judging

struct Finding {
    case: &'static str,
    what: &'static str,
    text: String,
}

fn bits(g: &Got) -> Vec<(&'static str, Result<u64, String>)> {
    g.iter()
        .map(|(k, r)| (*k, r.clone().map(f64::to_bits)))
        .collect()
}

/// The scx side: its answers against the truths, the contract, and two runs in bits.
fn judge_scx(c: &Case) -> Vec<String> {
    let mut f = Vec::new();
    let (a, b) = ((c.scx)(), (c.scx)());
    let (a, b) = match (a, b) {
        (Ok(a), Ok(b)) => (a, b),
        (Err(e), _) | (_, Err(e)) => return vec![format!("scx fails: {e}")],
    };
    let (ga, gb) = (read(&a.body), read(&b.body));
    for w in c.wants.iter() {
        match ga.iter().find(|(k, _)| *k == w.what) {
            Some((_, Ok(v))) if w.holds(*v) => {}
            Some((_, Ok(v))) => f.push(format!(
                "{}: truth {}, scx {v} (difference {:.2e})",
                w.what,
                w.value,
                v - w.value
            )),
            Some((_, Err(e))) => f.push(format!("{}: scx fails: {e}", w.what)),
            None => f.push(format!("{}: scx gives no answer", w.what)),
        }
    }
    // faces by construction: the walls TaperFaces names, plus the caps; a wall that goes on
    // past an event is one face for several profile pieces, so the faces are counted once
    let named = a
        .faces
        .walls
        .iter()
        .flatten()
        .flatten()
        .chain(a.faces.corners.iter().map(|(_, f)| f))
        .chain(core::iter::once(&a.faces.start))
        .chain(&a.faces.ends)
        .collect::<BTreeSet<_>>()
        .len();
    if named != a.body.faces().len() {
        f.push(format!(
            "faces by construction: {named} named, {} in the body",
            a.body.faces().len()
        ));
    }
    // the contract, applied by the test
    let d = Document::with_resolution(a.body.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::default();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    if let Err(e) = scx_check::contract(&a.body, &mut cx, scx_check::Contacts::Refused) {
        f.push(format!("contract: {e} ({e:?})"));
    }
    if bits(&ga) != bits(&gb) {
        f.push("two runs answer differently".into());
    }
    match (scx_record::encode(&a.body), scx_record::encode(&b.body)) {
        (Ok(x), Ok(y)) if x == y => {}
        (Ok(_), Ok(_)) => f.push("two runs encode differently".into()),
        (Err(e), _) | (_, Err(e)) => f.push(format!("encode: {e}")),
    }
    f
}

fn judge_pin(c: &Case, got: &Got) -> Vec<Finding> {
    let mut out = Vec::new();
    for w in c.wants.iter().filter(|w| w.who == Who::Both) {
        match got.iter().find(|(k, _)| *k == w.what) {
            Some((_, Ok(v))) if w.holds(*v) => {}
            Some((_, Ok(v))) => out.push(Finding {
                case: c.name,
                what: w.what,
                text: format!(
                    "truth {}, pin {v} (difference {:.2e})",
                    w.value,
                    v - w.value
                ),
            }),
            Some((_, Err(e))) => out.push(Finding {
                case: c.name,
                what: w.what,
                text: format!("pin fails: {e}"),
            }),
            None => {
                let err = got
                    .iter()
                    .find(|(k, _)| *k == "error")
                    .and_then(|(_, r)| r.as_ref().err().cloned())
                    .unwrap_or_else(|| "no answer".into());
                out.push(Finding {
                    case: c.name,
                    what: w.what,
                    text: format!("pin fails: {err}"),
                });
            }
        }
    }
    out
}

#[cfg(not(scx_pin_recorder))]
#[test]
fn t_taper() {
    let cs = cases();
    let results: Vec<(Vec<String>, Option<Vec<Finding>>)> = std::thread::scope(|s| {
        let hs: Vec<_> = cs
            .iter()
            .map(|c| {
                s.spawn(move || {
                    let scx = judge_scx(c);
                    // the pin's body is a thread's own: run it on this thread
                    let pin = c.pin.as_ref().ok().map(|call| {
                        judge_pin(c, &pins().answer(c.name, call.inputs(c.name), dec_got))
                    });
                    (scx, pin)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let defects = pin_defects::taper();
    let mut used: BTreeSet<usize> = BTreeSet::new();
    let mut failures = Vec::new();
    let (mut scx_pass, mut agree, mut recorded, mut no_pin) = (0, 0, 0, 0);
    for (c, (scx, pin)) in cs.iter().zip(&results) {
        if scx.is_empty() {
            scx_pass += 1;
        }
        for t in scx {
            failures.push(format!("scx {}: {t}", c.name));
        }
        match pin {
            None => {
                no_pin += 1;
                if let Err(why) = c.pin {
                    println!("difftest t_taper no pin entry: {}: {why}", c.name);
                }
            }
            Some(fs) => {
                if fs.is_empty() {
                    agree += 1;
                }
                for f in fs {
                    match defects
                        .iter()
                        .position(|d| d.case == f.case && d.what == f.what)
                    {
                        Some(i) => {
                            used.insert(i);
                            recorded += 1;
                        }
                        None => failures.push(format!(
                            "pin {} {}: {} (no pin_defects::taper entry)",
                            f.case, f.what, f.text
                        )),
                    }
                }
            }
        }
    }
    for (i, d) in defects.iter().enumerate() {
        if !used.contains(&i) {
            failures.push(format!(
                "pin defect {} {} covers no finding (stale): {}",
                d.case, d.what, d.reason
            ));
        }
    }
    println!(
        "difftest t_taper: {} cases, {scx_pass} scx pass, {agree} pin agree with truth, {recorded} pin findings recorded, {no_pin} with no pin entry, {} failures",
        cs.len(),
        failures.len()
    );
    assert!(
        failures.is_empty(),
        "t_taper: {} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

/// The refusals, by name.
#[test]
fn t_taper_refusals() {
    // angles at or past a quarter turn, and NaN
    for a in [FRAC_PI_2, -FRAC_PI_2, 2.0, f64::NAN] {
        let e = extrude(
            &region(rect(1.0, 1.0), vec![]),
            &Frame::WORLD,
            Span::new(mm(0.0), mm(1.0)),
            Taper::new(a, Corner::Extend),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .map(|_| ())
        .expect_err("refused");
        assert!(
            matches!(e, TaperError::Refused(TaperRefusal::AngleOutOfRange { .. })),
            "{e:?}"
        );
    }
}

/// The harness catches what it exists to catch.
#[cfg(not(scx_pin_recorder))]
#[test]
fn t_taper_controls() {
    let w = volume(8.0);
    assert!(w.holds(8.0 + 1e-8));
    assert!(!w.holds(8.0 * (1.0 + 1e-4)));
    // a wrong truth is a failure on the scx side
    let wrong = Case {
        name: "control",
        wants: vec![volume(rect_prismatoid(10.0, 10.0, 4.0, 10.0) * 1.001)],
        scx: || build(rect(10.0, 10.0), vec![], 4.0, 10.0, Corner::Extend),
        pin: Err("control"),
    };
    assert!(
        judge_scx(&wrong)
            .iter()
            .any(|t| t.starts_with("volume: truth")),
    );
    // a wrong face count is a failure too
    let wrong = Case {
        wants: vec![faces(7, Who::Both)],
        ..wrong
    };
    assert!(
        judge_scx(&wrong)
            .iter()
            .any(|t| t.starts_with("faces: truth"))
    );
    // the pin's answer is judged on the quantities asked of it
    let got: Got = vec![("volume", Ok(9.0)), ("faces", Ok(6.0))];
    let case = Case {
        wants: vec![volume(8.0), faces(6, Who::Both)],
        ..wrong
    };
    let fs = judge_pin(&case, &got);
    assert_eq!(fs.len(), 1);
    assert_eq!(fs[0].what, "volume");
}
