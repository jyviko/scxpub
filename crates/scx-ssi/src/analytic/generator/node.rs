// Written for solidcorex. Apache-2.0.
//! A cone and a cylinder that touch along the generator they share and cross in a conic that
//! runs through it (row PF6725, [`super`]).
//!
//! **The pair.** A cylinder whose axis stands on the cone's normal at the generator is tangent to
//! the cone all along it, and the rest of the two walls' quartic is a plane conic, the cubic with
//! `mu_1 = 0` over its common factor: at the angle `phi` of the pencil's plane
//!
//! `P(phi) = A + r mu_0 (V_0 cos^2 phi + V_1 cos phi sin phi + V_2 sin^2 phi) / (c zeta)`,
//!
//! an ellipse about `A + k (V_0 + V_2) / 2`, `k = r mu_0 / (c zeta)`, with the half axes
//! `k (V_0 - V_2) / 2 = k zeta (2 c m' - zeta d) / 2` and `k V_1 / 2 = k c zeta k'`, square to each other and the first the
//! longer, in the angle `2 phi`. It crosses the generator at `phi = pi / 2`, the node
//! `A + r mu_0 c / zeta d`: there the cone bends across the generator as the cylinder does. To one
//! side of the node along the generator the cylinder holds the cone and to the other the
//! cone the cylinder, until the conic. So the section is the generator, touched on either side of the
//! node, and the conic, crossed on either side of it: four curves that end at one place.
//!
//! **The stored pair** is that one only to the rounding, and its own section has no node: it comes
//! along one arc of the conic, turns beside the generator and runs on along it. How far off it is
//! not told by how far the walls are moved: three curves' worth of contact meet at the node, and a
//! cylinder moved by `e` crosses the cone some `(2 r e n)^(1/3)` off, 2e-5 for the slender rod at
//! `e` = 1e-15. So the pair is answered so only where a bound on the stored numbers, tilt,
//! offset and turn together, proves every point of its section within the slack of the generator or
//! the conic ([`stand`]), and where every side of either extent ends the section where it ends the two
//! curves, to the same slack, and none passes at the node but along the generator ([`firm`]). Any other pair is read as before.

use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Closed;

use super::super::Contact::{Tangent, Transversal};
use super::super::Intersection;
use super::super::clip::{Clip, Shape};
use super::super::section::{self, Found};
use super::{Generator, Reach};

mod stand;

pub(super) use stand::Stand;

/// The turned cylinder's conic (module docs) and what turning it moves.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Conic {
    /// Its centre and half axes, the longer first.
    centre: Point3,
    axes: [Vec3; 2],
    /// Where it crosses the generator.
    node: Point3,
    /// The most the stored pair's section stands from the kept pieces of the generator and the conic.
    near: f64,
}

/// The pair as the class's own, where the node is inside both extents and the stored pair's section
/// is proved within the slack of the answer (module docs); else `None`. One touch along the
/// generator where the crescents beside it are thin as [`Generator::slim`] proves.
pub(super) fn reading(g: &Generator, clip: &Clip<'_>) -> Option<Reach> {
    let stand = g.stand?;
    let own = g.slack - stand.rough();
    let share = stand.share(own);
    if share.is_nan() || share >= 1.0 {
        return None;
    }
    // Every term of the share grows by the distance's inverse cube at the most as it shrinks; the
    // nearer distance is claimed only where the whole bound, its conditions too, holds there.
    let nearer = own * fmath::cbrt(share) * (1.0 + 1e-9);
    let nearer = if stand.share(nearer) <= 1.0 {
        nearer
    } else {
        own
    };
    let [r, mu0, _] = g.chord;
    // `mu_0` of a cylinder on the normal is `1` or `-1`: the spans and the conic are the one curve's.
    let num = g.turned.map(|v| v / mu0.abs());
    let [v0, v1, v2, _] = num.map(|v| v / g.den);
    let mut conic = Conic {
        centre: g.apex + (v0 + v2) * 0.5,
        axes: [(v0 - v2) * 0.5, v1 * 0.5],
        node: g.apex + v2,
        near: nearer + stand.rough(),
    };
    if !clip.contains(conic.node) {
        return None;
    }
    conic.near = firm(g, &conic, &stand, clip, nearer)? + stand.rough();
    let turned = Generator {
        num,
        turned: num,
        chord: [r, mu0.signum(), 0.0],
        ..*g
    };
    let bare = clip.runs(g.apex, g.d).is_empty();
    let spans = turned.rest_spans(clip).filter(|s| !s.is_empty())?;
    if !spans.iter().all(|&s| turned.slim(s)) {
        return Some(Reach::Node(conic));
    }
    // Beside no run of the generator the thin pieces are read as any others are.
    (!bare).then(|| Reach::Near(turned.widest(&spans)))
}

/// The most the stored pair's section inside both extents stands from the kept pieces of the generator
/// and the conic, `near` its distance from the two whole curves; `None` where that is past the slack.
///
/// - **A side along the generator** ([`along`]: a face that ends there) holds the generator and is square to
///   the conic at the node. Let `q` be a point of the section inside it, `near` from the conic's point
///   `p`. Where `p` is past the side it is so by `near` at most, so it is beside the node (or the
///   conic's other end, which has to stand clear outside the extents), and the conic's point at `q`'s own
///   distance from the side is kept, no further from `q` than `near` and what the conic bends over that run.
///   Where two such sides leave no conic, `q` is that near the node itself.
/// - **A side the conic lies within** ([`beyond`]: a face that ends at the node, the conic on it) takes nothing
///   of the conic, whose every point the extent holds to its tolerance, and ends the generator alone, squarely.
///   A point of the section `near` from the generator, inside the side, is no further than `near` over
///   the sine of the generator's angle with it from the generator's part inside.
/// - No other side may pass within the slack of the node, or cut either curve nearer it than half the
///   nearest one's distance. (A side square to the generator there is tangent to the conic. A face that
///   lies beyond it, off the conic, may hold some of the section much further than the slack from
///   the node, and goes the general way.)
/// - Further off than that the section is within `e` of one of the curves ([`Stand::apart`]). A point of it
///   inside both extents is then within `e` of a point of the curve that is inside every side moved out by
///   `e`; with each crossing staying put to the slack less `e` as its side moves by `e` either way, and no
///   two crossings of any sides meeting or changing places meanwhile ([`Clip::holds`]), that point is on a
///   kept piece or that far past the end of one.
fn firm(g: &Generator, conic: &Conic, stand: &Stand, clip: &Clip<'_>, near: f64) -> Option<f64> {
    let within = g.slack - stand.rough();
    let (mut nearest, mut most, mut held) = (f64::INFINITY, near, false);
    for (w, c) in clip.sides() {
        if let Some(more) = along(g, conic, stand, (w, c), near) {
            most = most.max(near + more);
            held = true;
        } else if let Some(more) = beyond(g, conic, clip, (w, c), near) {
            most = most.max(near + more);
        } else {
            nearest = nearest.min((w.dot(conic.node.to_vec()) + c).abs());
        }
    }
    let half = 0.5 * nearest;
    if half.is_nan() || half <= g.slack || most > within {
        return None;
    }
    let [a, b] = conic.axes;
    // The conic's other end, clear of every side but those, outside.
    let other = conic.centre + (conic.centre - conic.node);
    let flat = |w: Vec3, c: f64| along(g, conic, stand, (w, c), near).is_some();
    let clear =
        |(w, c): (Vec3, f64)| flat(w, c) || (w.dot(other.to_vec()) + c).abs() > 4.0 * g.slack;
    let skip = |w: Vec3, c: f64| flat(w, c) || beyond(g, conic, clip, (w, c), near).is_some();
    if held && (clip.contains(other) || !clip.sides().into_iter().all(clear)) {
        return None;
    }
    let [off_conic, off_line] = stand.apart(half);
    let round = Shape::Conic {
        c: conic.centre,
        a,
        b,
        circle: false,
    };
    let line = Shape::Line { o: g.apex, d: g.d };
    let ends = clip.holds(&round, off_conic, within, skip)?;
    Some(
        most.max(ends)
            .max(clip.holds(&line, off_line, within, skip)?),
    )
}

/// Where the side `w . p + c = 0` passes the node to the slack with the whole conic on the extents' side
/// of it, to half the slack, how much further than `near` a point of the section inside it may be
/// from the generator's part there ([`firm`]). `None` for any other side.
fn beyond(
    g: &Generator,
    conic: &Conic,
    clip: &Clip<'_>,
    (w, c): (Vec3, f64),
    near: f64,
) -> Option<f64> {
    let value = |p: Point3| w.dot(p.to_vec()) + c;
    let [a, b] = conic.axes;
    let (middle, swing) = (value(conic.centre), fmath::hypot(w.dot(a), w.dot(b)));
    let passes = value(conic.node).abs() <= g.slack;
    if !(passes && middle.abs() - swing >= -0.5 * g.slack) {
        return None;
    }
    // A place of the conic eight tolerances inside the side, on either arm from the node: held by the
    // extents, which reach one tolerance past their sides, only where they lie on this side of it.
    let tol = clip.tolerance();
    let depth = 8.0 * tol / swing;
    let (s, co) = ((depth * (2.0 - depth)).sqrt(), 1.0 - depth);
    let out = conic.node - conic.centre;
    let held = [s, -s]
        .into_iter()
        .map(|s| conic.centre + out * co + b * s)
        .any(|p| value(p).abs() > 4.0 * tol && clip.contains(p));
    let sine = w.dot(g.d).abs();
    let more = near * (1.0 / sine - 1.0) * (1.0 + 1e-9);
    (held && more <= 1e-1 * near).then_some(more)
}

/// Where the side `w . p + c = 0` holds the generator and stands square to the conic at the node,
/// how much further than `near` a point of the section inside it may be from the conic's part there
/// ([`firm`]): the side's distance from the generator over the extents, and how far the conic runs along the
/// side while it goes `2 near` from it either way. `None` for any other side.
fn along(
    g: &Generator,
    conic: &Conic,
    stand: &Stand,
    (w, c): (Vec3, f64),
    near: f64,
) -> Option<f64> {
    let [a, b] = conic.axes;
    let lies = (w.dot(conic.node.to_vec()) + c).abs() + w.dot(g.d).abs() * stand.reach();
    let across = w.dot(b).abs();
    // `|sin t|` at most, `t` the conic's angle from the node, where it is `2 near` from the side.
    let turn = (2.0 * near + lies + 2.0 * w.dot(a).abs()) / across;
    // `1 - cos t <= sin^2 t` there.
    if turn.is_nan() || turn > 0.5 {
        return None;
    }
    let run = 2.0 * (a.length() * turn * turn + (b - w * w.dot(b)).length() * turn);
    (lies + run <= 1e-2 * near).then_some((lies + run) * (1.0 + 1e-9))
}

/// The touch along the generator and the conic, each cut at the node (module docs).
pub(super) fn section(
    g: &Generator,
    conic: &Conic,
    clip: &Clip<'_>,
    tol: f64,
) -> Closed<Intersection> {
    let mut found = Found::default();
    if found.line(g.apex, g.d, Tangent).is_none() {
        return Closed::General;
    }
    let [a, b] = conic.axes;
    found.conic(conic.centre, a, b, false, Transversal);
    found.branches.push(conic.node);
    let mut answer = section::clipped(clip, found, tol);
    if let Closed::Solved(Intersection::Pieces { curves, .. }) = &mut answer {
        for c in curves {
            c.near = Length::from_mm(conic.near);
        }
    }
    answer
}
