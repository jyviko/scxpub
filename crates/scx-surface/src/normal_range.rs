// Written for solidcorex. Apache-2.0.
//! The closed-form range of the angle between a round kind's normals over a uv box and a
//! direction ([`round_normal_range`]).
//!
//! Every normal of a cylinder, a cone, a sphere or a torus is
//! `n = s (cos w D(phi) + sin w Z)`, with `D(phi)` the radial direction at the angle `phi`
//! about the axis, `Z` the axis and `w` the lean toward it (0 on a cylinder, one value on a
//! nappe of a cone, the latitude on a sphere, the angle round the tube on a torus). For a unit
//! `d`, `D . d = g(phi) = A cos(phi - phi_d)` and `Z . d = h`, so
//! `n . d = s (g cos w + h sin w)`. This is linear in `g` at each `w`, so its ends over the box
//! are among those at the two ends of `g`, each a wave in `w`: both ends are attained, and the
//! range is the box's own but for its outward rounding. The pin reads a partial cylinder so
//! (`query::face_normal_angle::cylinder_arc_interval`) and a rim round by its heights
//! (`torus_axial_interval`).

use core::f64::consts::{PI, TAU};

use scx_curve::arcs::Arcs;
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector3d::Vec3;

use crate::common::Axes;
use crate::surface::Surface;
use crate::{cone, sphere, torus};

/// The proved range `[lo, hi]` (radians, within `0..=PI`) of the angle between `d` and the
/// normal `S_u x S_v` over `r`, closed form (module docs). `None` for a plane, a net or a
/// procedural surface, a box that reaches a cone's apex or past a sphere's poles, and a number
/// not finite.
pub(crate) fn round_normal_range(s: &Surface, r: Extent2d, d: Vec3) -> Option<[f64; 2]> {
    let (lo, hi) = (r.min(), r.max());
    let turn = |arcs: Arcs| [arcs.angle(lo.x), arcs.angle(hi.x)];
    let (axes, phi, lean, sign) = match s {
        Surface::Cylinder(c) => (c.axes(), turn(c.arcs()), [0.0, 0.0], c.sense().sign()),
        Surface::Cone(c) => {
            let [a, b] = [lo.y, hi.y].map(|v| c.radius().mm() + c.slope() * v);
            // affine in `v`: one strict sign at both ends keeps the box on one nappe
            if (a * b).is_nan() || a * b <= 0.0 {
                return None;
            }
            // the normal is `(s D - k z) cos(half) sign(rho)`: with `Z = s z` it is
            // `s sign(rho) (cos(half) D - sin(half) Z)`, a lean of `-half`
            let w = -c.half_angle();
            let axes = Axes::new(c.frame(), c.sense());
            let sign = c.sense().sign() * a.signum();
            (axes, turn(cone::U), [w, w], sign)
        }
        Surface::Sphere(c) => {
            // past the poles the arcs run back and the cross product turns
            if lo.y < 0.0 || hi.y > 1.0 {
                return None;
            }
            let lat = [sphere::V.angle(lo.y), sphere::V.angle(hi.y)];
            let axes = Axes::new(c.frame(), c.sense());
            (axes, turn(sphere::U), lat, c.sense().sign())
        }
        Surface::Torus(c) => {
            let tube = [torus::TURN.angle(lo.y), torus::TURN.angle(hi.y)];
            let axes = Axes::new(c.frame(), c.sense());
            (axes, turn(torus::TURN), tube, c.sense().sign())
        }
        _ => return None,
    };
    let d = d * (1.0 / d.length());
    let (x, y, h) = (d.dot(axes.x), d.dot(axes.y), d.dot(axes.z));
    let [least, most] = wave(fmath::hypot(x, y), fmath::atan2(y, x), phi)?;
    let at = |g: f64| wave(fmath::hypot(g, h), fmath::atan2(h, g), lean);
    let ([a, b], [p, q]) = (at(least)?, at(most)?);
    let (low, top) = (a.min(p), b.max(q));
    let (low, top) = if sign < 0.0 { (-top, -low) } else { (low, top) };
    // `n . d` is a few roundings of numbers at most 1 (the frame's unit axes included): both
    // ends go outward by them, then by the arc cosine's own
    let e = gamma(64);
    let down = fmath::acos((top + e).min(1.0)) - gamma(8) * PI;
    let up = fmath::acos((low - e).max(-1.0)) + gamma(8) * PI;
    (down.is_finite() && up.is_finite()).then_some([down.max(0.0), up.min(PI)])
}

/// The range of `a cos(t - at)` over `t` in `over`, `a >= 0`: its ends and the crests and
/// troughs `over` reaches, `over` first widened by the rounding of the angles. `None` for a
/// number not finite.
fn wave(a: f64, at: f64, over: [f64; 2]) -> Option<[f64; 2]> {
    let [from, to] = over;
    let e = gamma(32) * (1.0 + from.abs().max(to.abs()) + at.abs());
    let (lo, hi) = (from - at - e, to - at + e);
    if !(a.is_finite() && lo.is_finite() && hi.is_finite()) {
        return None;
    }
    // whether the stretch holds `phase` or a whole number of turns from it
    let reaches = |phase: f64| ((lo - phase) / TAU).ceil() * TAU + phase <= hi;
    let (p, q) = (fmath::cos(lo), fmath::cos(hi));
    let top = if reaches(0.0) { 1.0 } else { p.max(q) };
    let low = if reaches(PI) { -1.0 } else { p.min(q) };
    Some([a * low, a * top])
}
