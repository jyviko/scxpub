// Written for solidcorex. Apache-2.0.
//! Blends that take a polygon face whole at its limit (rows `PF7618`, `PF7857`, `PF7919`, the pin's
//! #34897 and #34947): the face goes, and the blends meet along the ridge or at the apex it shrinks
//! to. Volumes are closed forms, never a kernel's answer.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::print_stdout,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::InsertError;
use scx_brep::Brep;
use scx_check::{Class, Scope};
use scx_num::fmath;

use crate::sc::{block, chamfer, edges_at, extrude_xy, polygon, rel, round, vol, with_cx};

/// Every case of a test, printed; those that went wrong said together at its end.
#[derive(Default)]
struct Cases(Vec<String>);

impl Cases {
    /// `r` built, sound, of volume `want` to `by` of it.
    fn built(&mut self, what: &str, r: Result<Brep, InsertError>, want: f64, by: f64) {
        let said = match r {
            Err(e) => Err(format!("refused: {e:.260}")),
            Ok(o) => {
                let got = vol(&o);
                let report = with_cx(|cx| scx_check::check(&o, cx, Scope::Full).unwrap());
                let off = rel(got, want);
                if !(report.is_clean() && report.class == Class::Solid) {
                    Err(format!("volume {got}, not sound: {report:.300?}"))
                } else if off.is_finite() && off <= by {
                    Ok(format!("volume {got}, {} faces", o.faces().count()))
                } else {
                    Err(format!("volume {got}, not {want}"))
                }
            }
        };
        match said {
            Ok(s) => println!("ok    {what}: {s}"),
            Err(s) => {
                println!("WRONG {what}: {s}");
                self.0.push(format!("{what}: {s}"));
            }
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{:#?}", self.0);
    }
}

/// The middles of the four edges round a box's face at height `z`.
fn ring([l, w, _]: [f64; 3], z: f64) -> [[f64; 3]; 4] {
    [
        [l / 2.0, 0.0, z],
        [l, w / 2.0, z],
        [l / 2.0, w, z],
        [0.0, w / 2.0, z],
    ]
}

/// What a box keeps with its top edges rounded at `r <= W / 2`, rolled past sides lower than `r`:
/// at height `t` over the rounds' axes the section is `(L - 2r + 2a) (W - 2r + 2a)`,
/// `a = sqrt(r^2 - t^2)`.
fn rounded_top([l, w, h]: [f64; 3], r: f64) -> f64 {
    let low = (r - h).max(0.0);
    let root =
        PI * r * r / 4.0 - 0.5 * (low * (r * r - low * low).sqrt() + r * r * fmath::asin(low / r));
    let square = r * r * (r - low) - (fmath::powi(r, 3) - fmath::powi(low, 3)) / 3.0;
    let (long, short) = (l - 2.0 * r, w - 2.0 * r);
    l * w * (h - r).max(0.0) + long * short * (r - low) + 2.0 * (long + short) * root + 4.0 * square
}

/// The top edges of a block blended at the size that takes the top whole, a part per billion and
/// a few resolutions under it: a ridge (30 x 20) or an apex (30 x 30). Chamfers of `s` keep
/// `L W H - s^2 (L + W) + 4 s^3 / 3`, rounds [`rounded_top`].
#[test]
fn blends_that_take_a_top_whole_build_its_ridge_or_apex() {
    let mut cases = Cases::default();
    for (dims, chamfered) in [
        ([30.0, 20.0, 15.0], true),
        ([30.0, 20.0, 15.0], false),
        ([30.0, 30.0, 20.0], true),
        ([30.0, 30.0, 20.0], false),
        ([30.0, 20.0, 8.0], false),
        ([30.0, 30.0, 6.0], false),
    ] {
        let [l, w, h] = dims;
        let limit: f64 = w / 2.0;
        for off in [0.0, 1e-9 * limit, -1e-9 * limit, -1e-6, -1e-5, -3e-5] {
            let size = limit + off;
            let s = size.min(limit);
            let want = if chamfered {
                l * w * h - s * s * (l + w) + 4.0 * fmath::powi(s, 3) / 3.0
            } else {
                rounded_top(dims, s)
            };
            let b = block([0.0; 3], dims);
            let top = edges_at(&b, &ring(dims, h));
            let made = if chamfered {
                chamfer(&b, &top, size)
            } else {
                round(&b, &top, size)
            };
            let kind = if chamfered { "chamfer" } else { "round" };
            // built at the limit, a radius within the resolution of it is off by that much
            let by = 1e-8 + off.abs() * (l + w) * 2.0 * s / want;
            cases.built(&format!("{kind} {dims:?} off {off:e}"), made, want, by);
        }
    }
    cases.done();
}

/// A 40 x 10 side of a 40 x 20 x 10 plate (`20515`), its four edges blended at half its thickness: the side goes, and
/// the blends meet along a ridge. Chamfers keep `6916 2/3`, rounds the body [`rounded_top`] gives.
#[test]
fn a_side_of_a_plate_blended_at_half_its_thickness_is_a_ridge() {
    let mut cases = Cases::default();
    let b = block([0.0; 3], [40.0, 20.0, 10.0]);
    let end = edges_at(
        &b,
        &[
            [20.0, 20.0, 0.0],
            [20.0, 20.0, 10.0],
            [0.0, 20.0, 5.0],
            [40.0, 20.0, 5.0],
        ],
    );
    let want = rounded_top([40.0, 10.0, 20.0], 5.0);
    cases.built("rounds", round(&b, &end, 5.0), want, 1e-9);
    cases.built("chamfers", chamfer(&b, &end, 5.0), 20750.0 / 3.0, 1e-9);
    cases.done();
}

/// The same tops written as nets: what the exact ones give, to the nets' own accuracy.
#[test]
fn a_top_taken_whole_builds_alike_on_nets() {
    let mut cases = Cases::default();
    for dims in [[30.0, 20.0, 15.0], [30.0, 30.0, 20.0]] {
        let b = scx_bodyq::nurbs_twin(&block([0.0; 3], dims), &[])
            .unwrap()
            .body;
        let top = edges_at(&b, &ring(dims, dims[2]));
        let [l, w, h] = dims;
        for off in [0.0, -1e-9 * w, -1e-6, -1e-5] {
            let s = w / 2.0 + off;
            let cut = l * w * h - s * s * (l + w) + 4.0 * fmath::powi(s, 3) / 3.0;
            let by = 1e-8 + off.abs() * (l + w) * 2.0 * s / cut;
            cases.built(
                &format!("round {dims:?} off {off:e}"),
                round(&b, &top, s),
                rounded_top(dims, s),
                by,
            );
            cases.built(
                &format!("chamfer {dims:?} off {off:e}"),
                chamfer(&b, &top, s),
                cut,
                by,
            );
        }
    }
    cases.done();
}

/// Tops that are no rectangle: a regular hexagon of inradius 10 and a 3-4-5 triangle (inradius 10),
/// 20 high, chamfered at the inradius. The cut is `s` deep all round, so the top is a pyramid of
/// height 10 over the whole section: `A (20 - 10) + A 10 / 3`.
#[test]
fn a_hexagon_s_and_a_triangle_s_top_shrink_to_an_apex() {
    let mut cases = Cases::default();
    let side = 20.0 / 3.0_f64.sqrt();
    let hexagon: Vec<[f64; 2]> = (0..6)
        .map(|i| {
            let t = PI / 3.0 * f64::from(i);
            [side * fmath::cos(t), side * fmath::sin(t)]
        })
        .collect();
    let triangle = vec![[0.0, 0.0], [40.0, 0.0], [0.0, 30.0]];
    for (what, corners, area) in [
        ("hexagon", hexagon, 3.0 * side * 10.0),
        ("triangle", triangle, 600.0),
    ] {
        let b = extrude_xy(polygon(&corners), vec![], 0.0, 20.0);
        let n = corners.len();
        let middles: Vec<[f64; 3]> = (0..n)
            .map(|i| {
                let (p, q) = (corners[i], corners[(i + 1) % n]);
                [(p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0, 20.0]
            })
            .collect();
        let want = area * (10.0 + 10.0 / 3.0);
        let made = chamfer(&b, &edges_at(&b, &middles), 10.0);
        cases.built(what, made, want, 1e-9);
        // a triangle's sides are no two parallel: its nets are not read as planes yet
        if n == 3 {
            continue;
        }
        let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let made = chamfer(&nets, &edges_at(&nets, &middles), 10.0);
        cases.built(&format!("{what} on nets"), made, want, 1e-8);
    }
    cases.done();
}

/// The top edges of a plus, arms 10 wide and 30 across, 20 high, chamfered at 5, where the arms'
/// tops shrink to ridges: 8666.67 with the chamfers meeting at the inside corners, and never the
/// 8833.33 that keeps a wedge at each. Refused by the pin.
#[test]
fn a_plus_chamfered_at_its_limit_keeps_no_wedge() {
    let p = [
        [10.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [30.0, 10.0],
        [30.0, 20.0],
        [20.0, 20.0],
        [20.0, 30.0],
        [10.0, 30.0],
        [10.0, 20.0],
        [0.0, 20.0],
        [0.0, 10.0],
        [10.0, 10.0],
    ];
    let b = extrude_xy(polygon(&p), vec![], 0.0, 20.0);
    let top: Vec<[f64; 3]> = (0..12)
        .map(|i| {
            let (a, c) = (p[i], p[(i + 1) % 12]);
            [f64::midpoint(a[0], c[0]), f64::midpoint(a[1], c[1]), 20.0]
        })
        .collect();
    match chamfer(&b, &edges_at(&b, &top), 5.0) {
        Err(e) => println!("ok    plus: refused: {e:.260}"),
        Ok(o) => {
            let mut cases = Cases::default();
            cases.built("plus", Ok(o), 26_000.0 / 3.0, 1e-8);
            cases.done();
        }
    }
}
