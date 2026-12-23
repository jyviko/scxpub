// Written for solidcorex. Apache-2.0.
//! A face whose normal turns over near its rim (PF6861). Its area's integrand `|S_u x S_v|`
//! has a crease along the turn. Past a quadrature rule's last node no sample sees it, both
//! rules agree on the wrong value and the stated error is false, unless the normal is read at
//! the piece's ends too.
//!
//! The face is a block's flat top, its net's inside pushed over one rim and back: `x = t + a(s)
//! t (1 - t)` across the rim, `a` the ramp `0, A, A, 0` along it. The outline is the square's,
//! so the volume is the block's; where `a > 1` the sheet runs `(a - 1)^2 / 4a` past the rim and
//! back over itself, from `t = (1 + a) / 2a`, and its area counts that strip twice.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document, FaceId};
use scx_mass::{Estimate, MassSpec, RelAccuracy, face_area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, generate};

/// Where the ramp along the rim reaches its height, and leaves it.
const RAMP: [f64; 2] = [0.1, 0.9];

/// Which way the sheet is pushed over: across a rim of constant `u` or `v`, at its start or end.
#[derive(Debug, Clone, Copy)]
struct Over {
    across_u: bool,
    at_end: bool,
}

const ALL: [Over; 4] = [
    Over {
        across_u: true,
        at_end: true,
    },
    Over {
        across_u: true,
        at_end: false,
    },
    Over {
        across_u: false,
        at_end: true,
    },
    Over {
        across_u: false,
        at_end: false,
    },
];

/// The seed-0 block, its top pushed over a rim with ramp height `a`.
fn pushed(over: Over, a: f64) -> (Brep, FaceId) {
    let doc = Document::default();
    let found = generate(Kind::Block, 0, 1).unwrap().draft;
    let found = found.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let top = found
        .faces()
        .find(|f| f.bounding_box().is_some_and(|b| b.z_min() > 0.5))
        .unwrap();
    let id = top.id();
    let uv = top.uv_box().unwrap();
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let rec = d.face_mut(id).unwrap();
    let flat = rec.surface.clone();
    // Across the rim: degree 2 on one span, `t + a t (1 - t)` in Bezier form. Along it: degree
    // 1 on the ramp's knots.
    let heights = [0.0, a, a, 0.0];
    let along = [0.0, RAMP[0], RAMP[1], 1.0];
    let push = |i: usize, j: usize| {
        let t = [0.0, 0.5 + 0.5 * heights[j], 1.0][i];
        if over.at_end { t } else { 1.0 - t }
    };
    let place = |t: f64, s: f64| {
        let (x, y) = if over.across_u { (t, s) } else { (s, t) };
        let p = flat.point(Point2::new(
            uv.x_min() + x * (uv.x_max() - uv.x_min()),
            uv.y_min() + y * (uv.y_max() - uv.y_min()),
        ));
        [p.x, p.y, p.z]
    };
    // The net's index runs up its parameter whichever end is pushed over.
    let row = |i: usize| if over.at_end { i } else { 2 - i };
    let mut pts = Vec::new();
    if over.across_u {
        for i in 0..3 {
            for (j, &s) in along.iter().enumerate() {
                pts.push(place(push(row(i), j), s));
            }
        }
    } else {
        for (j, &s) in along.iter().enumerate() {
            for i in 0..3 {
                pts.push(place(push(row(i), j), s));
            }
        }
    }
    let on = |k: &[f64], lo: f64, hi: f64| k.iter().map(|t| lo + t * (hi - lo)).collect();
    let across = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let ramp = [0.0, 0.0, RAMP[0], RAMP[1], 1.0, 1.0];
    let (u, v) = ((uv.x_min(), uv.x_max()), (uv.y_min(), uv.y_max()));
    let net = if over.across_u {
        let ku = KnotVector::new(2, on(&across, u.0, u.1)).unwrap();
        let kv = KnotVector::new(1, on(&ramp, v.0, v.1)).unwrap();
        NurbsSurface::new(ku, kv, Net::new(3, 4, pts).unwrap(), None)
    } else {
        let ku = KnotVector::new(1, on(&ramp, u.0, u.1)).unwrap();
        let kv = KnotVector::new(2, on(&across, v.0, v.1)).unwrap();
        NurbsSurface::new(ku, kv, Net::new(4, 3, pts).unwrap(), None)
    };
    rec.surface = Surface::Nurbs(Arc::new(net.unwrap()));
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, id)
}

/// The pushed top's area: the unit square, and twice the strip past the rim, `(a - 1)^2 / 4a`
/// over the flat of the ramp and `(1 / 10A) int_1^A (a - 1)^2 / 4a da` over each slope.
fn closed_form(a: f64) -> f64 {
    let flat = (a - 1.0) * (a - 1.0) / (4.0 * a);
    let slope = (0.5 * (a * a - 1.0) - 2.0 * (a - 1.0) + fmath::ln(a)) / 4.0;
    1.0 + 2.0 * ((RAMP[1] - RAMP[0]) * flat + 2.0 * RAMP[0] / a * slope)
}

fn top_area(b: &Brep, id: FaceId, acc: f64) -> Estimate {
    let face = b.faces().find(|f| f.id() == id).unwrap();
    face_area(
        face,
        RelAccuracy::new(acc).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The area holds its closed form within the stated error, whichever rim the sheet is pushed
/// over and however near it the normal turns: from 0.0002 of the face's width, far past the last
/// node of the 15-point rule (0.0043), to a fifth of it.
#[test]
fn a_normal_turning_over_beside_a_rim_is_seen() {
    let mut wrong = Vec::new();
    for over in ALL {
        for a in [1.0005, 1.002, 1.006, 1.0085, 1.02, 1.06, 1.2, 1.7] {
            let (b, id) = pushed(over, a);
            let want = closed_form(a);
            for acc in [1e-6, 1e-9] {
                let got = top_area(&b, id, acc);
                let miss = (got.value - want).abs();
                if miss > got.error.max(1e-14) || got.error > acc * want {
                    wrong.push(format!(
                        "{over:?} a {a} at {acc:e}: miss {miss:e}, stated {:e}",
                        got.error
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A body's whole mass reads the same sheet: its area as above, its volume the block's.
#[test]
fn a_mass_with_a_normal_turning_over_holds_its_area_and_volume() {
    let acc = 1e-9;
    let spec = MassSpec::new(RelAccuracy::new(acc).unwrap());
    for over in ALL {
        for a in [1.002, 1.006, 1.2] {
            let (b, _) = pushed(over, a);
            let m = mass(
                &b,
                &spec,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let want = 5.0 + closed_form(a);
            assert!(
                (m.area - want).abs() <= acc * want,
                "{over:?} a {a}: {}",
                m.area
            );
            assert!(
                (m.volume - 1.0).abs() <= acc,
                "{over:?} a {a}: {}",
                m.volume
            );
        }
    }
}
