// Written for solidcorex. Apache-2.0.
//! A cone and a cylinder sharing a generator (row PF1996): the cylinder's axis parallel to
//! one of the cone's generators and its radius that generator's distance from the axis. The
//! pair meets in a quartic that holds the generator, so the rest is a cubic.
//!
//! **The generator.** With the cone's apex `A`, its axis `z` (sense included), slope `k` and
//! the cylinder's axis `z_y`, the generator nearest the cylinder's axis direction runs along
//! `d = (z + k e) / sqrt(1 + k^2)`, `e` the unit radial direction of `sigma z_y` square to `z`
//! (times the sign of `k`), `sigma` the sign of `z_y . z`: it lies on the cone to the rounding.
//! The cylinder tilted about its frame's origin onto `d` moves no point of its extent by more
//! than `|sigma z_y - d|` times its reach, and then moved square to `d` until its axis stands
//! its radius from the generator, by `|dist - r|` more. Where those two together are within
//! the tolerance (less the rounding of evaluating the answer, as Miller-Goldman's move is in
//! [`super::quadric`]), the pair is this class: the generator lies on the cone and within the
//! move of the cylinder.
//!
//! **The rest.** Every plane through the generator `A + s d` cuts the moved cylinder in one
//! more ruling and the cone in one more generator; the two meet at a point of the rest (Levin's
//! pencil of planes through a common line). With `k'` the unit `d x z`, `m' = k' x d`,
//! `c = d . z = 1 / sqrt(1 + k^2)`, `zeta = m' . z` and `m` the unit from the generator towards
//! the moved axis, the plane along `e(t) = m' + t k'` gives the point
//!
//! `P(t) = A + r (mu_0 + mu_1 t) (V_0 + V_1 t + V_2 t^2) / (c zeta (1 + t^2))`,
//!
//! `mu_i` = `m . m'` and `m . k'`, `V_0 = (c^2 - zeta^2) d + 2 c zeta m'`, `V_1 = 2 c zeta k'`,
//! `V_2 = c^2 d`, `r` the cylinder's radius: a rational cubic over all real `t`, through the apex
//! (where `mu = 0`) and off to infinity along the generator (`t` to either infinity).
//!
//! **Answered when the rest misses both extents.** A side `w . x + c_s` of either extent is,
//! times the denominator, a cubic in `t`; its roots on `[-1, 1]` and those of the reversed cubic
//! in `1 / t` there (Bernstein form, [`bernstein_roots`]) cut the parameter, taken as the angle
//! `atan t` over `(-pi / 2, pi / 2)`, into spans each wholly in or out of both extents. Where no
//! span's middle lies in both (to the tolerance), the answer is the generator alone, clipped to
//! both extents. The surfaces' normals along it are constant along it on each, so they cross
//! there at one angle, or are tangent along it: the cylinder lying on the cone's tangent plane
//! there, its axis off the generator along the cone's normal (`m = +-m'`, `mu_1 = 0`; row PF3335).
//! The angle is `asin |mu_1|`; where turning the cylinder through it about the generator stays
//! within the tolerance with the moves above (the same rule), the generator is a tangent line
//! where the rest misses both extents. The rest read is the pair's own, never the turned
//! pair's conic (PF3431): the turn moves the cylinder by little, but where its curvature
//! across the generator nears the cone's (its axis on the cone's inner side, near where the
//! turned conic meets the generator, `r mu_0 c / zeta` from the apex) the pair's own rest
//! runs far off the generator, about twice the turn over the curvatures' difference. A rod
//! of radius 0.5 about the cone of radius 0.5 to 0.05 over 9, on its inner side, turned by
//! 4.7e-6, crosses it 1.03e-4 off the ruling where the turned conic misses both extents. A
//! rest that reaches both extents is read as below, whatever the turn; where it is further
//! off than the crescent bound allows, the turned conic still decides: missing both extents,
//! the turned cylinder lies on one side of the cone there, touching it along the generator,
//! and this one within the slack of it, so the crescent parts the walls by no more than the
//! slack (proved one-sided, however far its own rest runs) and the pair is `Tangent` with the
//! rest's widest chord reported. The crescent bound adds the two sagittas, far too loose on
//! the cone's inner side where both walls bend the same way: a rod of radius `2.04 sqrt(1.04)`
//! osculating the cone of radius 2 to 2.8 over 4 at height 0.2, turned by 1e-7 to 2e-6,
//! crosses it 0.054 to 0.148 off the ruling, the crescent there 2.7e-9 to 1.5e-7 thick (an
//! independent search on the rod's circles).
//!
//! **A rest that reaches both extents (PF3390, PF3410).** The rest stands `2 r |mu_0 cos phi +
//! mu_1 sin phi|` off the generator at the angle `phi = atan t` (its part square to `d` is `2 r
//! (mu_0 + mu_1 t) (m' + t k') / (1 + t^2)`): the moved cylinder's chord along the plane through
//! the generator at that angle. Its pieces inside both extents are read against the generator:
//! - all within the tolerance of it (less the moves and the rounding): the lens between the
//!   two is one place with the generator (docs/09; Brett's 12-10 sub-resolution ruling, clause
//!   (a)), so a crossing generator is a tangent line and the answer the generator alone, as
//!   above (a cylinder turned about the ruling by a hair past the turn bound);
//! - further off, but the crescent between the generator and the rest parting the walls by no
//!   more than the tolerance anywhere (PF3410, the coordinator's ruling: the band reading
//!   of PF670's `band.rs`): every point of the crescent is within the tolerance of a wall, so
//!   the pair is one touch along the generator, the generator alone, `Tangent`. The exact rest
//!   beside it would leave a crescent a few 1e-11 thick that stage 4 refuses as a thin wall at
//!   every point it tries, and traced, two crossings whose reaches pass their gap
//!   (`EdgesWithinCoincidence`: a rod on the cone r 4 to 1 turned about its ruling by 1e-5).
//!   The bound ([`crescent`]) is read in the plane square to `d` through a point of the rest:
//!   there the moved cylinder is a circle of radius `r` and the cone a conic, both through the
//!   rest's point and its foot on the generator, the chord between them. The cone's conic
//!   `a^2 cos 2 alpha + a s sin 2 alpha + b^2 cos^2 alpha = 0` (`a` along the cone's normal,
//!   `b` across, `s` the foot's distance from the apex, `alpha` the half angle) has its vertex
//!   at the foot, on its major axis where it is an ellipse, so its curvature nowhere passes the
//!   cone's there, `kappa_0 = cos alpha / rho`, `rho` the foot's radius, and `b` across from it is
//!   `kappa_0 (1 + (e b kappa_0)^2)^(-3/2)`, `e = tan alpha` its eccentricity. A convex arc whose
//!   curvature is at most `kappa` parts from its chord `c` by at most the circle's sagitta `(1 -
//!   sqrt(1 - (kappa c / 2)^2)) / kappa`, and nowhere passes that circle's arc over the chord; one
//!   whose curvature is at least `kappa` nowhere falls under it. So where the walls bend to
//!   either side of the chord (a rod on the cone's outer side) the crescent there is at most the
//!   sum of the two sagittas, and where both bend to one (on its inner side) the difference of
//!   the more bent one's and the less bent one's (PF3990), and it is no thicker square to the
//!   walls than across this plane. The foot's run along the generator is `r (mu_0 + mu_1 t)
//!   (c^2 - zeta^2 / (1 + t^2)) / (c zeta)`, which bounds its radius over a span of directions;
//!   so does the cone's extent, less the chord and the tolerance its sides are read to, each
//!   times `max(tan alpha, 1)` (a point of the plane that far off the foot lies up to that much
//!   times `sin alpha` past the extent's heights, where the radius falls by `tan alpha` per
//!   unit, and up to that much nearer the axis across it). The foot has to be on the nappe of the
//!   cone's extent, as the rest's point is: near the apex of a wide cone the foot of a point across
//!   the cone lies past the apex, no arc of the plane's conic joins the two, and the pair crosses
//!   there however little the two chords' sagittas come to ([`Generator::parting`]). A span is halved until each piece's
//!   bound holds, or one plane alone is seen to hold more ([`Generator::thin`]): a slender
//!   cone's radius changes tenfold along one crescent, and where a rod's bending is the cone's
//!   the chord is wide and the walls still one;
//! - further still, beside a piece that is near by one of those two rules, and apart from it
//!   ([`far`], PF3990): the near piece is one place with the generator, a `Tangent` line, and
//!   the far one a crossing of its own, answered with its exact cubic. A rod past both ends of
//!   a cone crosses it so when it is turned a hair about their ruling: once a few 1e-5 beside
//!   the ruling and once more round the cone. Traced whole, the pair's section ran down the
//!   middle of the crescent and not along the ruling, and the crescent was refused as a thin
//!   wall. The far piece is apart where the least it stands off the generator passes the most
//!   the near one does by the two places' tolerance and every rounding: no piece that runs
//!   into the crescent, or on from it, is cut in two by its distance. And the near piece runs
//!   beside the generator all along it inside both extents, so that the contact there is one
//!   and not a touch on one stretch and a crossing on the next. A face whose side falls between
//!   the generator and the near piece holds no run of the generator, so no touch stands for that
//!   piece beside the far one: the pair is traced;
//! - further still, with no piece near, on a cylinder within the turn bound (PF6940): the
//!   crescent has closed onto the generator, which is a touch by the rule above, and the far
//!   pieces are crossings of their own, as beside a near piece;
//! - further still otherwise, or not apart: traced as before.
//!
//! **A face that leaves the generator out (PF6944).** A side of either face may run between the
//! generator and a near piece. The crescent is as thin, but the walls still meet, along that
//! piece: with no generator in either extent the touch is the piece's own cubic, `Tangent`, and
//! never an empty answer. What the faces keep of the crescent is thin only if the whole of it
//! is: its pieces are read with both walls whole round, and must run beside the generator over
//! all the heights the extents share ([`Generator::thin`]). A piece that is near only as far
//! as a side cuts it off is traced.
//!
//! A rest past the tolerance alone, through the apex, or with a crossing not isolated, is
//! [`Closed::General`]: the general path traces it as before. The pin traces the
//! whole pair (its quadric intersector has no closed form for it); its generator was a cubic
//! NURBS, which a blend on that edge could not read as a ruling (`ledger-blend-54`'s probe).

use core::f64::consts::FRAC_PI_2;

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Closed;

use super::Contact::{self, Tangent, Transversal};
use super::clip::Clip;
use super::coaxial::{Form, Revolution};
use super::section::{self, Found};
use super::{Intersection, SharedCrescent, SharedGenerator};

mod far;
mod node;

/// A piece of the rest inside both extents, from one direction to another ([`rest_spans`]).
type Span = [[f64; 2]; 2];

/// A cone and a cylinder sharing a generator (module docs): the generator, clipped, where the
/// rest misses both extents, lies there within the tolerance of the generator (PF3390) or
/// leaves a crescent parting the walls by no more than it (PF3410), with the exact cubic of
/// each piece of the rest that stands apart from a near one (PF3990). `General` for every
/// other pair, and where the rest reaches both extents further off otherwise.
pub(super) fn shared(
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Closed<Intersection> {
    let (cone, cyl) = match (ra.form, rb.form) {
        (Form::Cone { .. }, Form::Cylinder { .. }) => (ra, rb),
        (Form::Cylinder { .. }, Form::Cone { .. }) => (rb, ra),
        _ => return Closed::General,
    };
    let Some(g) = class(cone, cyl, tol) else {
        return Closed::General;
    };
    let Some(spans) = g.rest_spans(clip) else {
        return Closed::General;
    };
    let mut own = Vec::new();
    let contact = match g.reading(&spans, clip) {
        Reach::Missed => g.contact,
        // The rest inside both extents lies within the tolerance of the generator, or parts the
        // walls by no more than it (PF3410, the band reading): the lens between them is
        // one place with it (Brett's 12-10 sub-resolution ruling, clause (a)), so the surfaces
        // touch along the generator and part on both sides of it.
        Reach::Near(_) => Tangent,
        // The same touch where the ruling is outside the extents: it runs along the rest's own
        // pieces there, the places the walls meet (PF6944).
        Reach::Beside(beside) => {
            own.extend(beside.into_iter().map(|span| (span, Tangent)));
            Tangent
        }
        // Near pieces, one place with the generator as above, and far ones apart from them,
        // each a crossing of its own (PF3990).
        Reach::Parted { far, .. } => {
            own.extend(far.into_iter().map(|span| (span, Transversal)));
            Tangent
        }
        // The touch along the generator and the turned cylinder's conic, crossing it at the node
        // (PF6725).
        Reach::Node(conic) => return node::section(&g, &conic, clip, tol),
        // Further off, and the crescent between them parting the walls by more than the
        // tolerance somewhere (module docs): a crossing the exact route resolves; traced.
        Reach::Off => return Closed::General,
    };
    let mut apart = Vec::new();
    for (span, contact) in own {
        let Some(piece) = far::piece(&g, [cone, cyl], (span, contact), clip, tol) else {
            return Closed::General;
        };
        apart.push(piece);
    }
    let mut found = Found::default();
    if found.line(g.apex, g.d, contact).is_none() {
        return Closed::General;
    }
    // The line is the touch, within the slack of both walls: an edge made of it records no
    // more (the build reads the walls leaving it alike across the crescent's widest chord,
    // [`crescent_line`], PF3410).
    let answer = section::clipped(clip, found, tol);
    if apart.is_empty() {
        return answer;
    }
    let (mut curves, mut points) = match answer {
        Closed::Solved(Intersection::Pieces { curves, points }) => (curves, points),
        // No run of the generator inside both extents.
        Closed::Solved(Intersection::Empty) => (Vec::new(), Vec::new()),
        other => return other,
    };
    for piece in apart {
        match piece {
            far::Piece::Curve(c) => curves.push(*c),
            far::Piece::Point(p) => points.push(p),
        }
    }
    Closed::Solved(Intersection::pieces(curves, points))
}

/// The shared generator `(apex, d)` where [`shared`] reads the pair as one touch along it
/// past its turn bound, the rest inside both extents near it (PF3390, PF3410): the crescent
/// between them is one place with it, with the most the rest stands off the generator
/// inside both extents where that is past the slack (the crescent's widest chord), else
/// zero. A piece of the rest apart from the crescent (PF3990) is no part of that: an edge
/// that crosses it meets the other wall there, not at the generator. The pair's edge-level reading, as `band::holds` is a band's: an edge of either wall
/// meets the other wall over the crescent at no determined place but the generator.
/// [`SharedCrescent::Beside`] where the extents hold no run of the generator: the touch is along
/// the rest's own pieces (PF6944). `None` for every other pair.
pub(super) fn crescent_line(
    [ra, rb]: [&Revolution; 2],
    clip: &Clip<'_>,
    tol: f64,
) -> Option<SharedCrescent> {
    let (cone, cyl) = match (ra.form, rb.form) {
        (Form::Cone { .. }, Form::Cylinder { .. }) => (ra, rb),
        (Form::Cylinder { .. }, Form::Cone { .. }) => (rb, ra),
        _ => return None,
    };
    let g = class(cone, cyl, tol)?;
    let spans = g.rest_spans(clip)?;
    let (wide, class): (f64, fn(SharedGenerator) -> SharedCrescent) = match g.reading(&spans, clip)
    {
        Reach::Near(wide)
        | Reach::Parted {
            wide: Some(wide), ..
        } => (wide, SharedCrescent::Along),
        Reach::Beside(beside) => (g.widest(&beside), SharedCrescent::Beside),
        Reach::Node(_) => (0.0, SharedCrescent::Along),
        // With no `wide` the walls part from the generator on both sides: no crescent.
        Reach::Missed | Reach::Parted { wide: None, .. } | Reach::Off => return None,
    };
    let (off, turn) = rounding(cone, cyl)?;
    Some(class(SharedGenerator {
        apex: g.apex,
        d: g.d,
        wide: Length::from_mm(wide),
        off,
        turn,
    }))
}

/// How far the evaluated generator stands from the exact one of the surfaces' stored numbers
/// and of what those round: its apex, in mm along each axis, and its unit direction (row
/// PF3990). Forward
/// bounds on [`class`]'s steps, `u` the unit roundoff, `c = cos alpha`, `gamma_n` as
/// [`gamma`]:
/// - a stored unit direction is within `gamma_4` of the one it rounds (a square root and a
///   division), a stored point within `gamma_4` of each coordinate, the half angle within `u` of
///   itself, which moves the direction by at most `gamma_4` and `1 / k` by `gamma_4 / c`
///   of itself;
/// - `t = g - z (g . z)`: two directions and five operations a component, `gamma_16`; made
///   unit, `2 gamma_16 / |t| + gamma_4`;
/// - `z + e k`, of length `1 / c`: `gamma_4`, `|k|` times the last, and two operations on
///   terms of at most `1 + |k|`; made unit, twice `c` times that, and `c (1 + |k|) <= 3 / 2`;
/// - the apex, `o - z r / k`: the origin's own, and `r / k` with its division, the product and
///   the sum.
///
/// `None` where `t` vanishes (no class there).
fn rounding(cone: &Revolution, cyl: &Revolution) -> Option<([f64; 3], f64)> {
    let Form::Cone { r, k } = cone.form else {
        return None;
    };
    let (z, zy) = (cone.axes.z, cyl.axes.z);
    let t = (zy - z * zy.dot(z)).length();
    if t == 0.0 {
        return None;
    }
    let c = 1.0 / fmath::hypot(1.0, k);
    let turn = 4.0 * c * k.abs() * gamma(16) / t + gamma(32);
    let o = cone.axes.o;
    let off = [o.x, o.y, o.z].map(|o| gamma(8) * o.abs() + gamma(16) * (r / k).abs() / c);
    Some((off, turn))
}

/// Where the rest lies inside both extents, against the generator (PF3390).
#[derive(Clone, Debug, PartialEq)]
enum Reach {
    /// Nowhere inside both.
    Missed,
    /// Only within the tolerance (less the class's moves and the rounding) of the generator,
    /// or with the crescent between them parting the walls by no more than that
    /// (PF3410, module docs): with how far the rest stands from the generator at most where
    /// that is past the slack (the crescent's widest chord), else zero. The generator runs
    /// beside every piece, and its crescent is so thin all along it (PF6944).
    Near(f64),
    /// As [`Self::Near`], with no run of the generator inside both extents: the pieces the
    /// walls meet along there (PF6944, module docs).
    Beside(Vec<Span>),
    /// In pieces near the generator (`wide` as [`Self::Near`]'s) and pieces `far` off it, every
    /// far one apart from every near one (PF3990, module docs). `wide` is `None` where the
    /// walls touch along the generator with no piece near it at all (PF6940).
    Parted { wide: Option<f64>, far: Vec<Span> },
    /// The cylinder stands on the cone's normal, but for what is proved to leave the pair's section
    /// within the slack of the generator and the conic that crosses it inside both extents (PF6725,
    /// [`node`]).
    Node(node::Conic),
    /// Further off somewhere with no piece near, or not apart from one, or through the apex.
    Off,
}

/// The pair moved onto the class: the shared generator `apex + s d` and the rest's terms.
#[derive(Clone, Copy)]
struct Generator {
    apex: Point3,
    d: Vec3,
    /// The rest's `P(t) - apex = num(t) / den(t)`: the cubic's coefficients, lowest first.
    num: [Vec3; 4],
    /// `den(t) = den * (1 + t^2)`.
    den: f64,
    /// The rest's numerator of the cylinder turned about the generator onto the cone's normal
    /// (`mu_1 = 0`): a conic (PF3335, PF3431).
    turned: [Vec3; 4],
    /// How the surfaces meet along the generator: [`Tangent`] where the cylinder turned
    /// about it onto the cone's normal there stays within the tolerance (module docs).
    contact: Contact,
    /// The cylinder's radius and the unturned `mu_0, mu_1`: the rest stands `2 r |mu_0 cos
    /// phi + mu_1 sin phi|` off the generator at the angle `phi = atan t` (module docs).
    chord: [f64; 3],
    /// The tolerance less the class's moves and the rounding.
    slack: f64,
    /// How the stored pair stands from one whose cylinder is on the cone's normal, where it is that
    /// one to the rounding (PF6725, [`node`]).
    stand: Option<node::Stand>,
    /// The tolerance the rest's spans are read inside the extents to.
    tol: f64,
    /// The cone's `cos alpha` (its half angle's) and its least and most radius over its
    /// extent's heights (the least `0` where the apex lies in them): its curvature across the
    /// generators at a radius `rho` is `cos alpha / rho` (module docs, PF3410).
    cone: [f64; 3],
    /// Which way along `d` from the apex the nappe of the cone's extent is, `1` or `-1`; `0` where
    /// its heights hold a part of both.
    nappe: f64,
}

/// The shared generator and the rest, when moving the cylinder onto the class stays within
/// the tolerance less the rounding (module docs).
fn class(cone: &Revolution, cyl: &Revolution, tol: f64) -> Option<Generator> {
    let (Form::Cone { r, k }, Form::Cylinder { r: ry }) = (cone.form, cyl.form) else {
        return None;
    };
    if k == 0.0 {
        return None;
    }
    let (z, zy) = (cone.axes.z, cyl.axes.z);
    let sigma = zy.dot(z);
    if sigma == 0.0 {
        return None;
    }
    let g = zy * sigma.signum();
    let e = *(g - z * g.dot(z)).normalized()? * k.signum();
    let d = *(z + e * k).normalized()?;
    let apex = cone.axes.point([0.0, 0.0, -r / k]);
    let tilt = (g - d).length() * cyl.reach;
    let w = cyl.axes.o - apex;
    let across = w - d * w.dot(d);
    let dist = across.length();
    let rounding = 16.0 * f64::EPSILON * (apex.to_vec().length() + cone.reach + cyl.reach);
    if tilt + (dist - ry).abs() > tol - rounding {
        return None;
    }
    let m = *across.normalized()?;
    let kp = *d.cross(z).normalized()?;
    let mp = kp.cross(d);
    let c = d.dot(z);
    let zeta = mp.dot(z);
    // The surfaces' normals along the generator are constant on each: the cone's is `m'`,
    // the moved cylinder's `m`. They part by the angle `asin |mu_1|` about it; turning the
    // cylinder that far about the generator, onto the cone's normal, moves no point of its
    // extent by more than the angle times its farthest from the generator (the axis's
    // distance plus the reach). Where that, with the moves above, stays within the
    // tolerance less the rounding, the pair is tangent along the generator (PF3335) where
    // its own rest, unturned, misses both extents (PF3431, module docs).
    let (mu0, mu1) = (m.dot(mp), m.dot(kp));
    let chord = [ry, mu0, mu1];
    let slack = tol - rounding - tilt - (dist - ry).abs();
    let turn = fmath::asin(mu1.abs().min(1.0)) * (dist + cyl.reach);
    let contact = if turn <= slack { Tangent } else { Transversal };
    let v0 = d * (c * c - zeta * zeta) + mp * (2.0 * c * zeta);
    let v1 = kp * (2.0 * c * zeta);
    let v2 = d * (c * c);
    let num = [
        v0 * (ry * mu0),
        (v1 * mu0 + v0 * mu1) * ry,
        (v2 * mu0 + v1 * mu1) * ry,
        v2 * (ry * mu1),
    ];
    let turned = [
        v0 * (ry * mu0),
        v1 * (ry * mu0),
        v2 * (ry * mu0),
        Vec3::ZERO,
    ];
    let den = c * zeta;
    // The turn alone uses the slack up past `2 r |mu_1| n = slack^2` (`n = r c / zeta`): the exact
    // reading is made of the pairs under it.
    let turned_by = 2.0 * ry * mu1.abs() * ry * c;
    let stand = if tilt + (dist - ry).abs() <= rounding && turned_by <= slack * slack * zeta.abs() {
        node::Stand::of(cone, cyl, mu0.signum(), tol)
    } else {
        None
    };
    let [rho0, rho1] = cone.heights.map(|h| r + k * h);
    let least = if rho0 * rho1 > 0.0 {
        rho0.abs().min(rho1.abs())
    } else {
        0.0
    };
    // `d` runs up the cone's axis, along which its signed radius grows as `k` does.
    let nappe = if rho0 * rho1 < 0.0 || rho0 + rho1 == 0.0 {
        0.0
    } else {
        (rho0 + rho1).signum() * k.signum()
    };
    (den != 0.0).then_some(Generator {
        apex,
        d,
        num,
        den,
        turned,
        contact,
        chord,
        slack,
        stand,
        tol,
        cone: [c, least, rho0.abs().max(rho1.abs())],
        nappe,
    })
}

impl Generator {
    /// `den(t) = den * (1 + t^2)` as a cubic's coefficients, lowest first.
    fn den_poly(&self) -> [f64; 4] {
        [self.den, 0.0, self.den, 0.0]
    }

    /// [`rest_spans`] of the rest.
    fn rest_spans(&self, clip: &Clip<'_>) -> Option<Vec<Span>> {
        rest_spans(self.apex, &self.num, self.den_poly(), Degree::Cubic, clip)
    }

    /// Whether the cylinder lies within its turn bound of one lying on one side of the cone
    /// inside both extents (PF3431): the contact is [`Tangent`] (the cylinder turned about the
    /// generator onto the cone's normal moves within the slack) and the turned pair's rest, a
    /// conic, misses both extents, so the turned cylinder meets the cone there only along the
    /// generator, tangent, and every point of this one is within the slack of it. Then the
    /// crescent between this cylinder and the cone parts the walls by no more than the
    /// slack, wherever its own rest runs (module docs).
    fn one_sided(&self, clip: &Clip<'_>) -> bool {
        let turned = Generator {
            num: self.turned,
            ..*self
        };
        self.contact == Tangent
            && turned
                .rest_spans(clip)
                .is_some_and(|spans| spans.is_empty())
    }

    /// How the pair is read ([`Self::reach`]). Where the pieces do not decide it, a cylinder
    /// within the turn bound of one whose rest misses both extents (PF3431) lies within the
    /// slack of one side of the cone, so the crescent parts the walls by no more than the
    /// slack: the touch all the same, along the generator, or along the rest's pieces where
    /// the extents hold no run of it (PF6944).
    fn reading(&self, spans: &[Span], clip: &Clip<'_>) -> Reach {
        if let Some(read) = node::reading(self, clip) {
            return read;
        }
        let runs = clip.runs(self.apex, self.d);
        match self.reach(spans, &runs, clip) {
            Reach::Parted { .. } | Reach::Off if self.one_sided(clip) => {
                if runs.is_empty() {
                    Reach::Beside(spans.to_vec())
                } else {
                    Reach::Near(self.widest(spans))
                }
            }
            read => read,
        }
    }

    /// The most the rest stands off the generator over `spans` ([`Self::rest_spans`]): the
    /// moved cylinder's chord, at most `2 r` (as [`Self::reach`], the apex not excluded).
    fn widest(&self, spans: &[Span]) -> f64 {
        spans.iter().map(|&s| self.most(s)).fold(0.0, f64::max)
    }

    /// Where the rest's pieces inside both extents, `spans` ([`Self::rest_spans`]), lie
    /// against the generator: its distance from it at `(c, s)` is `2 r |mu_0 c + mu_1 s| /
    /// |(c, s)|` (the moved cylinder's chord along the plane through the generator at that
    /// angle), a `|cos|` of the angle less `psi = atan2(mu_1, mu_0)`. Over a span with no zero
    /// of it (the apex) its most is at an end or at `psi` (or `psi + pi`) inside. A span
    /// further off than the slack is still `Near` where the crescent it leaves parts the walls
    /// by no more than the slack ([`crescent`], PF3410). The least over a span is at an end.
    ///
    /// Any other span is far, and the rest is [`Reach::Parted`] where there is a near span too
    /// and the least of the far ones passes the most of the near ones, its true chord also
    /// where that is within the slack, by more than twice the tolerance (a place of the near
    /// crescent and one of the far piece are then two places, whatever the class's moves and
    /// the extents' reading, each within the tolerance) and the chords' own rounding; and only
    /// where the near spans run beside the generator all along it ([`Self::covered`]): the
    /// contact along it is one, decided once.
    ///
    /// With no near span and the contact [`Tangent`] the far ones are as far apart from the
    /// generator itself (PF6940): the crescent of a cylinder turned by nothing has closed onto
    /// it, and one turned within the bound is within the slack of that.
    ///
    /// With no far span the same holds of the ruling, or, where a side of a face cuts the near
    /// spans short of it or leaves the ruling out, the whole crescent is read at every angle
    /// ([`Self::thin`]). One not so proved is [`Reach::Off`] (PF6944): a piece near the
    /// generator does not show that the faces miss each other, nor how far they overlap
    /// where it is cut off.
    fn reach(&self, spans: &[Span], runs: &[[f64; 2]], clip: &Clip<'_>) -> Reach {
        let sorted = self.sort(spans);
        let Some(Sorted {
            wide,
            near,
            beside,
            nearest,
            far,
        }) = sorted
        else {
            return Reach::Off;
        };
        let apart = 2.0 * self.tol + 4.0 * self.chord[0] * gamma(16);
        match near {
            None if far.is_empty() => Reach::Missed,
            Some(most) if far.is_empty() => {
                if runs.is_empty() {
                    if self.thin(&beside, clip) {
                        return Reach::Beside(beside);
                    }
                } else if self.covered(&beside, most, runs)
                    || (self.held(&beside, most, runs) && self.thin(&beside, clip))
                {
                    return Reach::Near(wide);
                }
                Reach::Off
            }
            Some(most) if nearest - most > apart && self.covered(&beside, most, runs) => {
                Reach::Parted {
                    wide: Some(wide),
                    far,
                }
            }
            // The generator's own contact is a touch, and nothing of the rest runs beside it.
            None if self.contact == Tangent && nearest > apart => Reach::Parted { wide: None, far },
            _ => Reach::Off,
        }
    }

    /// Whether the crescent the near spans `beside` lie along parts the walls by no more than
    /// the slack at every place of it at the extents' common heights, so also wherever the
    /// extents hold a part of it (PF6944). Read with both walls whole round: the rest's near
    /// pieces there run beside the generator from one end of those heights to the other
    /// ([`Self::covered`]), and each of `beside` is a part of one of them. A wall's sign
    /// against the other changes only at the generator and the rest, so what a side of a face
    /// leaves of the overlap beside such a piece is a part of that crescent.
    // perf: the rest's spans once more, only where a side of a face cuts the crescent (PF6944).
    fn thin(&self, beside: &[Span], clip: &Clip<'_>) -> bool {
        let round = clip.round();
        let Some(Sorted {
            near: Some(most),
            beside: whole,
            ..
        }) = self.rest_spans(&round).and_then(|s| self.sort(&s))
        else {
            return false;
        };
        let cross = |[a, b]: [f64; 2], [c, d]: [f64; 2]| a * d - b * c;
        let part = |&[p, q]: &Span| {
            // A middle of the piece: its ends are the whole piece's too where no side cuts it.
            let m = [p, q].map(|[c, s]| [c, s].map(|x| x / fmath::hypot(c, s)));
            let m = [m[0][0] + m[1][0], m[0][1] + m[1][1]];
            whole
                .iter()
                .any(|&[a, b]| cross(a, m) > 0.0 && cross(m, b) > 0.0)
        };
        beside.iter().all(part) && self.covered(&whole, most, &round.runs(self.apex, self.d))
    }

    /// The spans sorted into near and far ones ([`Self::reach`]); `None` where one passes the
    /// apex.
    fn sort(&self, spans: &[Span]) -> Option<Sorted> {
        let (mut wide, mut nearest) = (0.0_f64, f64::INFINITY);
        // The near spans' most, and the far ones.
        let (mut near, mut far): (Option<f64>, Vec<Span>) = (None, Vec::new());
        let mut beside: Vec<Span> = Vec::new();
        for &span in spans {
            let [fp, fq] = span.map(|at| self.off(at));
            if fp * fq <= 0.0 {
                return None;
            }
            let most = self.most(span);
            if most.is_nan() {
                return None;
            }
            if most > self.slack {
                if !self.slim(span) {
                    nearest = nearest.min(fp.abs().min(fq.abs()));
                    far.push(span);
                    continue;
                }
                wide = wide.max(most);
            }
            near = Some(near.unwrap_or(0.0).max(most));
            beside.push(span);
        }
        Some(Sorted {
            wide,
            near,
            beside,
            nearest,
            far,
        })
    }

    /// Whether the near spans `beside`, at most `wide` off the generator, and its `runs` inside
    /// both extents stand beside each other: every run beside spans, every span beside a run. Each span is one connected piece, so
    /// it stands beside at least the runs between its ends'. A side of an extent leaning on the
    /// generator cuts the two apart by up to `max(tan alpha, 1)` times their distance, and each
    /// is read to the tolerance: so far a run may pass the spans beside it. That pays for its
    /// ends and never for the whole of it: a span runs beside it by more than the tolerance, or
    /// comes within it of a run no longer than that (two faces that meet at one place of the
    /// generator: a point).
    fn covered(&self, beside: &[Span], wide: f64, runs: &[[f64; 2]]) -> bool {
        let (spans, slip) = self.runs_of(beside, wide);
        self.held(beside, wide, runs)
            && runs.iter().all(|&[lo, hi]| {
                let mut to = lo;
                let mut shared = f64::NEG_INFINITY;
                for &[a, b] in &spans {
                    shared = shared.max(b.min(hi) - a.max(lo));
                    if a <= to + slip {
                        to = to.max(b);
                    }
                }
                let least = if hi - lo > self.tol {
                    self.tol
                } else {
                    -self.tol
                };
                shared > least && to + slip >= hi
            })
    }

    /// Whether every near span stands beside one of the generator's `runs` ([`Self::covered`]).
    fn held(&self, beside: &[Span], wide: f64, runs: &[[f64; 2]]) -> bool {
        let (spans, slip) = self.runs_of(beside, wide);
        spans.iter().all(|&[a, b]| {
            runs.iter()
                .any(|&[lo, hi]| a >= lo - slip && b <= hi + slip)
        })
    }

    /// Where the near spans run along the generator, in order, and how far past them a run of it
    /// may reach ([`Self::covered`]).
    fn runs_of(&self, beside: &[Span], wide: f64) -> (Vec<[f64; 2]>, f64) {
        let [r, mu0, mu1] = self.chord;
        let cos = self.cone[0];
        let square = cos * cos;
        let sine = (1.0 - square).max(0.0).sqrt();
        // The rest's run along the generator, `(P - apex) . d`.
        let run = |[c, s]: [f64; 2]| {
            let along = mu0 + if mu1 == 0.0 { 0.0 } else { mu1 * s / c };
            r * along * (square - (1.0 - square) * c * c / (c * c + s * s)) / (cos * sine)
        };
        let mut spans: Vec<[f64; 2]> = beside
            .iter()
            .map(|s| s.map(run))
            .map(|[a, b]| [a.min(b), a.max(b)])
            .collect();
        spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let slip = 2.0 * (wide * (sine / cos).max(1.0) + self.tol);
        (spans, slip)
    }

    /// How far the rest stands off the generator at the direction `(c, s)`, signed (module docs).
    fn off(&self, [c, s]: [f64; 2]) -> f64 {
        let [r, mu0, mu1] = self.chord;
        2.0 * r * (mu0 * c + mu1 * s) / fmath::hypot(c, s)
    }

    /// The most the rest stands off the generator over `span`: at an end, or `2 r` where the
    /// chord is a diameter inside it.
    fn most(&self, [p, q]: Span) -> f64 {
        let [r, mu0, mu1] = self.chord;
        let cross = |[a, b]: [f64; 2], [c, d]: [f64; 2]| a * d - b * c;
        let peak = |psi: [f64; 2]| cross(p, psi) >= 0.0 && cross(psi, q) >= 0.0;
        if peak([mu0, mu1]) || peak([-mu0, -mu1]) {
            2.0 * r
        } else {
            self.off(p).abs().max(self.off(q).abs())
        }
    }

    /// Whether the crescent between the generator and the rest over `span` is proved to part the
    /// walls by no more than the slack (module docs, PF3410, PF3990): over the whole span, or
    /// over the pieces it is halved into. A piece whose middle plane alone holds more ends it.
    ///
    /// perf: a few dozen operations a piece, at most [`PIECES`] of them; a far span mostly ends
    /// at its first middle.
    fn slim(&self, span: Span) -> bool {
        let mut left = vec![span];
        for _ in 0..PIECES {
            let Some(piece) = left.pop() else {
                return true;
            };
            if self
                .parting(piece)
                .is_some_and(|[_, most]| most <= self.slack)
            {
                continue;
            }
            let [p, q] = piece.map(|[c, s]| {
                let l = fmath::hypot(c, s);
                [c / l, s / l]
            });
            let m = [p[0] + q[0], p[1] + q[1]];
            if self
                .parting([m, m])
                .is_none_or(|[least, _]| least > self.slack)
            {
                return false;
            }
            left.push([p, m]);
            left.push([m, q]);
        }
        left.is_empty()
    }

    /// Bounds on the most the walls part across the crescent in the planes of `piece`'s
    /// directions (module docs); the lower holds at one direction (both ends the same).
    ///
    /// The arcs are those of the module docs only where the rest's point is on the foot's own nappe
    /// of the cone: a plane square to the generator cuts the other one in another branch, or
    /// not at all. The point is on the extent's nappe, so the foot has to be shown to be: its
    /// radius is signed along that nappe, and a piece whose least is not over zero has no bound. Both
    /// arcs are then under half a turn, as each is where the chord is under the diameter of its
    /// most bent circle ([`crescent`]).
    ///
    /// `None` where a wall's arc is not bounded.
    fn parting(&self, piece: Span) -> Option<[f64; 2]> {
        let [r, ..] = self.chord;
        let [cos, least, most] = self.cone;
        let sin = (1.0 - cos * cos).max(0.0).sqrt();
        let tan = sin / cos;
        // Up by the rounding of `mu_0`, `mu_1` and the direction, absolute where they cancel.
        let chord = self.most(piece) + 2.0 * r * gamma(16);
        let [lo, hi] = self.foot_radius(piece);
        // And by the extent's of the rest's point: over zero, it shows the foot's nappe too.
        let reach = (chord + self.tol) * tan.max(1.0) * (1.0 + gamma(8));
        let small = lo.max(least - reach);
        let large = hi.min(most + reach);
        if !(self.nappe != 0.0 && small > 0.0 && large >= small && r > 0.0) {
            return None;
        }
        crescent(
            chord,
            1.0 / r,
            bends([cos, tan], [small, large], chord),
            self.together(piece),
        )
    }

    /// Bounds on the cone's radius at the foot on the generator of the rest's points in the planes
    /// of `piece`'s directions, over zero on the nappe of the cone's extent and under it on the
    /// other: by the foot's run along the generator, `sin alpha` times `r (mu_0 + mu_1 t) (c^2 -
    /// zeta^2 / (1 + t^2)) / (c zeta)`, `t` between the ends' and `zeta = sin alpha`. Each factor's
    /// terms cancel, so each is out by its terms' rounding.
    fn foot_radius(&self, piece: Span) -> [f64; 2] {
        let [r, mu0, mu1] = self.chord;
        let [cos, ..] = self.cone;
        let sine = (1.0 - cos * cos).max(0.0);
        let first = piece.map(|[c, s]| {
            let term = if mu1 == 0.0 { 0.0 } else { mu1 * s / c };
            let by = gamma(16) * (1.0 + term.abs());
            [mu0 + term - by, mu0 + term + by]
        });
        let a = first[0][0].min(first[1][0]);
        let b = first[0][1].max(first[1][1]);
        let square = |[c, s]: [f64; 2]| c * c / (c * c + s * s);
        let [f, g] = piece.map(square);
        let high = if piece[0][1] * piece[1][1] <= 0.0 {
            1.0
        } else {
            f.max(g)
        };
        let part = |x: f64| r * (cos * cos - sine * x) / cos;
        let out = r * gamma(64) / cos;
        let ends = [part(high) - out, part(f.min(g)) + out];
        let runs = [a * ends[0], a * ends[1], b * ends[0], b * ends[1]].map(|x| x * self.nappe);
        // Along the generator to infinity (`c` zero) nothing is known.
        if first.iter().flatten().chain(&runs).any(|x| !x.is_finite()) {
            return [f64::NEG_INFINITY, f64::INFINITY];
        }
        let lo = runs.iter().fold(f64::INFINITY, |m, x| m.min(*x));
        let hi = runs.iter().fold(f64::NEG_INFINITY, |m, x| m.max(*x));
        [lo - lo.abs() * gamma(64), hi + hi.abs() * gamma(64)]
    }

    /// Whether both walls are proved to bend towards one side of the chord in every plane of
    /// `piece`: their centres stand on it, the cylinder's along `m` and the cone's, on its extent's
    /// nappe, along `m'` times that nappe's way. Which side of the chord `m` is on is the sign of
    /// `mu_0 s - mu_1 c`, linear in the direction, so its sign at both ends, past its
    /// rounding, is that at every direction between them, less than half a turn apart; and so is
    /// that of `s` for `m'`.
    fn together(&self, piece: Span) -> bool {
        let [_, mu0, mu1] = self.chord;
        let side = |[c, s]: [f64; 2]| {
            let at = mu0 * s - mu1 * c;
            // `mu_0` and `mu_1` are parts of a unit vector, out by its rounding.
            (at.abs() > gamma(32) * (c.abs() + s.abs()))
                .then(|| at.signum() * s.signum() * self.nappe)
        };
        piece[0][1] * piece[1][1] > 0.0 && piece.iter().all(|&at| side(at) == Some(1.0))
    }
}

/// The rest's spans sorted by [`Generator::sort`].
struct Sorted {
    /// The crescent's widest chord where that is past the slack, else zero.
    wide: f64,
    /// The near spans' most.
    near: Option<f64>,
    /// The near spans.
    beside: Vec<Span>,
    /// The far spans' least, and them.
    nearest: f64,
    far: Vec<Span>,
}

/// The most pieces [`Generator::slim`] reads a span in: past it the span is not proved thin.
const PIECES: usize = 64;

/// The degree of a rational curve's [`rest_spans`] polynomials: a cubic's, or a conic's
/// (its coefficients of `t^3` zero), read as one so the reversed form has no zero at `1 / t
/// = 0` of its own.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Degree {
    Cubic,
    Quadratic,
}

/// The point `apex + num(t) / den(t)` of a rational curve through the pencil of planes on a
/// shared line (module docs), `num` and `den` cubics' coefficients, lowest first.
pub(super) fn rest_at(apex: Point3, num: &[Vec3; 4], den: [f64; 4], t: f64) -> Point3 {
    let [n0, n1, n2, n3] = *num;
    let v = n0 + (n1 + (n2 + n3 * t) * t) * t;
    let w = den[0] + (den[1] + (den[2] + den[3] * t) * t) * t;
    apex + v / w
}

/// The pieces of the rational curve `apex + num(t) / den(t)` ([`rest_at`]) inside both
/// extents, as spans of directions `[(c, s); 2]` of the `(1, t)` plane from one to the other
/// counterclockwise, each under a half turn and with `c > 0` inside; `None` where a crossing
/// with a side, or a zero of `den` (the curve off to infinity), is not isolated. Each side
/// `w . x + c_s` times `den` is a polynomial of `degree` in `t`: its roots on `[-1, 1]` and
/// those of the reversed polynomial in `1 / t` there (Bernstein form, [`bernstein_roots`]),
/// with `den`'s own, cut the parameter, taken as the angle `atan t` over `(-pi / 2, pi / 2)`,
/// into spans each wholly in or out of both extents, read at their middles.
pub(super) fn rest_spans(
    apex: Point3,
    num: &[Vec3; 4],
    den: [f64; 4],
    degree: Degree,
    clip: &Clip<'_>,
) -> Option<Vec<Span>> {
    // Each cut as its angle `atan t` (for the order) and its direction.
    let mut cuts: Vec<(f64, [f64; 2])> = Vec::new();
    // `den`'s own zeros, where it has any: `d_0 + d_2 t^2` of one sign has none.
    let mut polys: Vec<[f64; 4]> = Vec::new();
    if den[1] != 0.0 || den[3] != 0.0 || den[0] * den[2] <= 0.0 {
        polys.push(den);
    }
    for (w, c) in clip.sides() {
        let at = w.dot(apex.to_vec()) + c;
        let [n0, n1, n2, n3] = num.map(|n| w.dot(n));
        let [d0, d1, d2, d3] = den;
        polys.push([at * d0 + n0, at * d1 + n1, at * d2 + n2, at * d3 + n3]);
    }
    for f in polys {
        // `t` in `[-1, 1]`, then `u = 1 / t` there (the coefficients reversed).
        let reversed = match degree {
            Degree::Cubic => [f[3], f[2], f[1], f[0]],
            Degree::Quadratic => [f[2], f[1], f[0], 0.0],
        };
        for (poly, inverse) in [(f, false), (reversed, true)] {
            for (lo, sign) in [(0.0, 1.0), (-1.0, -1.0)] {
                // On `[-1, 0]` as `t = -s`, `s` over `[0, 1]`.
                let q = [poly[0], poly[1] * sign, poly[2], poly[3] * sign];
                let b = match degree {
                    Degree::Cubic => bernstein(q).to_vec(),
                    Degree::Quadratic => vec![q[0], q[0] + q[1] / 2.0, q[0] + q[1] + q[2]],
                };
                let roots = bernstein_roots(&b, 0.0, 1.0, RootLimits::DEFAULT);
                if !roots.isolated {
                    return None;
                }
                for (i, &s) in roots.places.iter().enumerate() {
                    let next = i
                        .checked_sub(1)
                        .into_iter()
                        .chain([i + 1])
                        .filter_map(|j| roots.places.get(j).copied());
                    let s = sharpened(q, s, next);
                    let x = if lo < 0.0 { -s } else { s };
                    if inverse {
                        if x == 0.0 {
                            continue;
                        }
                        // `t = 1 / x`: the direction `(x, 1)`, turned into `c > 0`.
                        let k = x.signum();
                        cuts.push((fmath::atan(1.0 / x), [x * k, k]));
                    } else {
                        cuts.push((fmath::atan(x), [1.0, x]));
                    }
                }
            }
        }
    }
    cuts.push((-FRAC_PI_2, [0.0, -1.0]));
    cuts.push((FRAC_PI_2, [0.0, 1.0]));
    cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
    cuts.dedup_by(|b, a| a.0 == b.0);
    let mut out: Vec<Span> = Vec::new();
    let mut open = false;
    for w in cuts.windows(2) {
        let &[(a, da), (b, db)] = w else { continue };
        let inside = b > a && clip.contains(rest_at(apex, num, den, fmath::tan(0.5 * (a + b))));
        match out.last_mut() {
            Some(last) if inside && open => last[1] = db,
            _ if inside => out.push([da, db]),
            _ => {}
        }
        open = inside;
    }
    Some(out)
}

/// The root `s` in `[0, 1]` of the cubic with power coefficients `q` after one Newton step, kept
/// where the cubic is nearer zero there and the step cannot reach another root. The root finder
/// stops short of the last places of a root near zero, and a rest that runs all but along the
/// generator goes through many millimetres of it over directions that small (PF6944: turned by
/// 2e-10, 1.2e-8 mm at one end).
///
/// The step stays at its root: over the interval twice the step to either side of `s` (cut to
/// `[0, 1]`) the slope's enclosure holds no zero and the cubic's values at the two ends are
/// enclosed on opposite sides of zero, so it holds one root exactly; and neither root found
/// beside `s`, `beside`, is in it. The cubic is nearer zero by the enclosures too. In interval
/// arithmetic throughout: next to a root the rounded values' signs are the rounding's, and a
/// rounded zero is no root. Else `s` stands as it was found.
fn sharpened(q: [f64; 4], s: f64, beside: impl IntoIterator<Item = f64>) -> f64 {
    let [a0, a1, a2, a3] = q.map(Ivl::from);
    let at = |s: f64| {
        let s = Ivl::from(s);
        a0 + s * (a1 + s * (a2 + s * a3))
    };
    let slope = |s: Ivl| a1 + s * (Ivl::from(2.0) * a2 + s * (Ivl::from(3.0) * a3));
    let next = s - at(s).mid() / slope(Ivl::from(s)).mid();
    if !(0.0..=1.0).contains(&next) {
        return s;
    }
    let h = 2.0 * (next - s).abs();
    let (lo, hi) = ((s - h).max(0.0), (s + h).min(1.0));
    let (first, last) = (at(lo), at(hi));
    let one = slope(Ivl::new(lo, hi)).mig() > 0.0
        && ((first.hi < 0.0 && last.lo > 0.0) || (first.lo > 0.0 && last.hi < 0.0))
        && !beside.into_iter().any(|r| (lo..=hi).contains(&r));
    if one && at(next).mag() < at(s).mig() {
        next
    } else {
        s
    }
}

/// The least and the most the cone bends in a plane square to its generator over a chord of at
/// most `chord` from it, its foot's radius between `small` and `large` (module docs, PF3990):
/// `kappa_0 = cos alpha / rho` at the foot, and `kappa_0 (1 + (tan alpha b kappa_0)^2)^(-3/2)` at
/// `b` across.
fn bends([cos, tan]: [f64; 2], [small, large]: [f64; 2], chord: f64) -> [f64; 2] {
    let (hi, lo) = (cos / small, cos / large);
    let x = tan * chord * hi;
    let fall = 1.0 + x * x;
    [lo / (fall * fall.sqrt()), hi]
}

/// Bounds on the most two walls part between their two shared points `chord` apart, one bent
/// `kappa` and the other between `lo` and `hi` (module docs): the sagittas' sum where they bend
/// to either side of the chord, their difference where both bend to one (`together`), out by the
/// rounding of both sagittas and not of what is left of them. `None` where a sagitta has no bound (the chord past the bending's
/// diameter): the crescent is not thin.
fn crescent(chord: f64, kappa: f64, [lo, hi]: [f64; 2], together: bool) -> Option<[f64; 2]> {
    let sagitta = |kappa: f64| {
        let x = 0.5 * kappa * chord;
        (x < 1.0).then(|| chord * chord * kappa / (4.0 * (1.0 + (1.0 - x * x).sqrt())))
    };
    let (a, least, most) = (sagitta(kappa)?, sagitta(lo)?, sagitta(hi)?);
    let slip = (a + most) * gamma(64);
    let [low, high] = if together {
        [(a - most).max(least - a), (most - a).max(a - least)]
    } else {
        [a + least, a + most]
    };
    Some([low - slip, high + slip])
}

/// The Bernstein coefficients on `[0, 1]` of the cubic with power coefficients `a`, lowest
/// first: `b_i = sum_(j <= i) C(i, j) / C(3, j) a_j`.
fn bernstein([a0, a1, a2, a3]: [f64; 4]) -> [f64; 4] {
    [
        a0,
        a0 + a1 / 3.0,
        a0 + a1 * (2.0 / 3.0) + a2 / 3.0,
        a0 + a1 + a2 + a3,
    ]
}

#[cfg(test)]
mod tests {
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cone, Cylinder, Surface};

    use scx_curve::Curve;
    use scx_num::units::{Accuracy, Resolution};

    use super::super::coaxial::Revolution;
    use super::super::{Contact, Intersection, intersect};
    use super::{bernstein, class, crescent, rest_at};

    /// The rest's points lie on both surfaces: the slope-1/2 cone about `z` from the origin
    /// and the rod of radius 20 along its generator through `(5, 0, 10)`, `20` off it along
    /// `y`, on either nappe (the distance from the cone's axis less `|h| k`, and from the
    /// rod's axis less its radius), over `t` from -50 to 50.
    #[test]
    fn the_rest_lies_on_both_surfaces() {
        let k = 0.5;
        let cone = Cone::new(
            Frame::new(
                Point3::new(0.0, 0.0, 10.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(5.0),
            fmath::atan(k),
            Sense::Forward,
        )
        .unwrap();
        let d = *Vec3::new(k, 0.0, 1.0).normalized().unwrap();
        let x = d.cross(Vec3::new(0.0, 1.0, 0.0));
        let rod = Cylinder::new(
            Frame::new(Point3::new(0.0, 20.0, 0.0), d, x).unwrap(),
            Length::from_mm(20.0),
            Sense::Forward,
        )
        .unwrap();
        let e = Extent2d::spanning(Point2::new(0.0, 0.0), Point2::new(1.0, 10.0)).unwrap();
        let (a, b) = (Surface::Cone(cone), Surface::Cylinder(rod));
        let (ra, rb) = (
            Revolution::of(&a, &e).unwrap(),
            Revolution::of(&b, &e).unwrap(),
        );
        let g = class(&ra, &rb, 1e-8).unwrap();
        assert!(g.apex.distance(Point3::ORIGIN) <= 1e-14, "{:?}", g.apex);
        for i in -50..=50 {
            let q = rest_at(g.apex, &g.num, g.den_poly(), f64::from(i));
            let off_cone = (fmath::hypot(q.x, q.y) - k * q.z.abs()).abs();
            let w = q - Point3::new(0.0, 20.0, 0.0);
            let off_rod = ((w - d * w.dot(d)).length() - 20.0).abs();
            assert!(
                off_cone <= 1e-12 * (1.0 + q.to_vec().length()),
                "cone {i}: {q:?}"
            );
            assert!(
                off_rod <= 1e-12 * (1.0 + q.to_vec().length()),
                "rod {i}: {q:?}"
            );
        }
    }

    /// The slope-1/2 cone about `z` from the origin and a rod of radius `ry` along its
    /// generator through `(5, 0, 10)`, its axis `off` from the generator along `side`.
    fn rod_on_generator(side: Vec3, ry: f64) -> (Revolution, Revolution, Vec3) {
        let k = 0.5;
        let cone = Cone::new(
            Frame::new(
                Point3::new(0.0, 0.0, 10.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(5.0),
            fmath::atan(k),
            Sense::Forward,
        )
        .unwrap();
        let d = *Vec3::new(k, 0.0, 1.0).normalized().unwrap();
        let x = d.cross(Vec3::new(0.0, 1.0, 0.0));
        let axis = Point3::new(5.0, 0.0, 10.0) + side * ry;
        let rod = Cylinder::new(
            Frame::new(axis, d, x).unwrap(),
            Length::from_mm(ry),
            Sense::Forward,
        )
        .unwrap();
        let e = Extent2d::spanning(Point2::new(0.0, 0.0), Point2::new(1.0, 10.0)).unwrap();
        let (a, b) = (Surface::Cone(cone), Surface::Cylinder(rod));
        (
            Revolution::of(&a, &e).unwrap(),
            Revolution::of(&b, &e).unwrap(),
            d,
        )
    }

    /// PF3335: a rod lying on the cone's tangent plane along a generator, its axis off it
    /// along the cone's normal (outside or inside), is tangent there; off it along `y` (the
    /// tangent plane) it crosses at a right angle; a hair off the normal, within the
    /// tolerance over the rod's reach, still tangent, and a turn past it crossing.
    #[test]
    fn a_rod_along_the_normal_is_tangent_along_the_generator() {
        // The cone's outward normal along the generator through (5, 0, 10).
        let n = *Vec3::new(1.0, 0.0, -0.5).normalized().unwrap();
        let y = Vec3::new(0.0, 1.0, 0.0);
        for (side, want) in [
            (n, Contact::Tangent),
            (-n, Contact::Tangent),
            (y, Contact::Transversal),
        ] {
            let (ra, rb, _) = rod_on_generator(side, 2.0);
            let g = class(&ra, &rb, 1e-8).unwrap();
            assert_eq!(g.contact, want, "{side:?}");
        }
        // Turned about the generator by `w`: the rod's farthest from it is a few tens, so a
        // turn of 1e-11 moves it under the 1e-8 tolerance and one of 1e-7 past it.
        for (w, want) in [(1e-11, Contact::Tangent), (1e-7, Contact::Transversal)] {
            let side = n * fmath::cos(w) + y * fmath::sin(w);
            let (ra, rb, _) = rod_on_generator(side, 2.0);
            let g = class(&ra, &rb, 1e-8).unwrap();
            assert_eq!(g.contact, want, "turn {w}");
        }
    }

    /// The slope-1/2 cone about `z` from radius 5 at height 10 and a rod of radius 2 along
    /// its generator through `(5, 0, 10)`, its axis 2 off it along the cone's outward normal
    /// turned about the generator by `w`, both over heights 0 to 10 and a radian either side
    /// of their frames' `x`, as surfaces.
    fn turned_rod(w: f64) -> [(Surface, Extent2d); 2] {
        let k = 0.5;
        let cone = Cone::new(
            Frame::new(
                Point3::new(0.0, 0.0, 10.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(5.0),
            fmath::atan(k),
            Sense::Forward,
        )
        .unwrap();
        let d = *Vec3::new(k, 0.0, 1.0).normalized().unwrap();
        let n = *Vec3::new(1.0, 0.0, -0.5).normalized().unwrap();
        let side = n * fmath::cos(w) + Vec3::new(0.0, 1.0, 0.0) * fmath::sin(w);
        let x = d.cross(Vec3::new(0.0, 1.0, 0.0));
        let rod = Cylinder::new(
            Frame::new(Point3::new(5.0, 0.0, 10.0) + side * 2.0, d, x).unwrap(),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        let e = Extent2d::spanning(Point2::new(-1.0, 0.0), Point2::new(1.0, 10.0)).unwrap();
        [(Surface::Cone(cone), e), (Surface::Cylinder(rod), e)]
    }

    /// PF3390: the rod turned about the generator by 2e-10 is past the turn bound at the 1e-9
    /// tolerance (the turn moves its far side about 8e-10, with the rod's reach 4e-9), but the
    /// rest inside both extents stays within the tolerance of the generator (about `2 w` over
    /// the summed curvatures, 6e-10): the surfaces touch along it, the line alone,
    /// `Tangent`, either order. PF3410: turned by 1e-7 or 1e-5 either way the rest stands
    /// about 3e-7 or 3e-5 off it, but the crescent between them parts the walls by about `0.7
    /// w^2` (the chord squared times the summed curvatures over eight), 7e-15 or 7e-11, under
    /// the tolerance: still one touch. Turned by 1e-3 it parts them by about 7e-7: a
    /// crossing.
    #[test]
    fn a_rod_turned_a_hair_about_the_generator_touches_along_it() {
        let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-9)).unwrap();
        for w in [2e-10, 1e-7, -1e-7, 1e-5, -1e-5] {
            let [(c, ce), (r, re)] = turned_rod(w);
            for x in [
                intersect(&c, &ce, &r, &re, [a, a], res),
                intersect(&r, &re, &c, &ce, [a, a], res),
            ] {
                let Some(Intersection::Pieces { curves, .. }) = x.as_solved() else {
                    panic!("{w:e}: {x:?}")
                };
                assert!(
                    matches!(curves.as_slice(), [p] if matches!(p.curve, Curve::Line(_)) && p.contact == Contact::Tangent),
                    "{w:e}: {curves:?}"
                );
            }
        }
        // Turned by 1e-3 the crescent parts the walls past the tolerance: no closed
        // form here calls the line a touch.
        let [(c, ce), (r, re)] = turned_rod(1e-3);
        let x = intersect(&c, &ce, &r, &re, [a, a], res);
        if let Some(Intersection::Pieces { curves, .. }) = x.as_solved() {
            assert!(
                curves.iter().all(|p| p.contact == Contact::Transversal),
                "{curves:?}"
            );
        }
    }

    /// PF3410, PF3990: the walls part by the two sagittas over the chord where they bend apart,
    /// by their difference where they bend together; `None` where a sagitta has no bound. The
    /// sagitta of a bend `k` over the chord `c` is `k c^2 / 8 (1 + q / 16 + q^2 / 128)`, `q = (k
    /// c)^2`, to a part in 1e17 here: the bounds hold it, and stand off it by no more than 1e-12.
    #[test]
    fn the_crescent_is_the_two_sagittas_or_their_difference() {
        let near = |got: [f64; 2], want: [f64; 2]| {
            assert!(got[0] <= want[0] && want[1] <= got[1], "{got:?} {want:?}");
            let by = |i: usize| (got[i] - want[i]).abs() <= 1e-12;
            assert!(by(0) && by(1), "{got:?} {want:?}");
        };
        let of = |bend, bends, together| crescent(1e-3, bend, bends, together).unwrap();
        let s = |bend: f64| {
            let q = bend * bend * 1e-6;
            bend * 1.25e-7 * (1.0 + q / 16.0 + q * q / 128.0)
        };
        near(of(1.0, [1.0, 1.0], false), [2.0 * s(1.0); 2]);
        near(
            of(1.0, [0.5, 2.0], false),
            [s(1.0) + s(0.5), s(1.0) + s(2.0)],
        );
        near(of(1.0, [1.0, 1.0], true), [0.0, 0.0]);
        near(
            of(1.0, [2.0, 4.0], true),
            [s(2.0) - s(1.0), s(4.0) - s(1.0)],
        );
        near(
            of(4.0, [1.0, 2.0], true),
            [s(4.0) - s(2.0), s(4.0) - s(1.0)],
        );
        // A chord past the rod's diameter, and past the cone's.
        assert_eq!(crescent(2.5, 1.0, [0.1, 0.1], false), None);
        assert_eq!(crescent(1e-3, 1.0, [1.0, 2e3], true), None);
    }

    /// PF3990: the cone's section square to a generator bends at the foot by `cos alpha / rho`
    /// and less off it, by the conic's own curvature: read against three points of the section
    /// close together (the cone `hypot(R + a / s, b) = R - k^2 a / s`, `s = sqrt(1 + k^2)`).
    #[test]
    fn a_cones_section_square_to_its_generator_bends_less_off_the_foot() {
        for (k, big) in [(0.05_f64, 0.5), (0.3, 2.0), (3.0, 1.0)] {
            let s = fmath::hypot(1.0, k);
            let a = |b: f64| {
                let half = big * (1.0 + k * k);
                -s * b * b / (half + (half * half - (1.0 - k * k * k * k) * b * b).sqrt())
            };
            for b in [0.0, 0.1 * big, 0.4 * big] {
                let h = 1e-3 * big;
                let first = (a(b + h) - a(b - h)) / (2.0 * h);
                let second = (a(b + h) - 2.0 * a(b) + a(b - h)) / (h * h);
                let bend = second.abs() / {
                    let square = 1.0 + first * first;
                    square * square.sqrt()
                };
                let [lo, hi] = super::bends([1.0 / s, k], [big, big], b);
                assert!((lo - bend).abs() <= 1e-4 * bend, "{k} {b}: {lo} {bend}");
                assert!((hi - 1.0 / (s * big)).abs() <= 1e-12 * hi, "{k} {b}");
            }
        }
    }

    /// `(t - 1/2)^3` and `t^3 - t`: the Bernstein form agrees with the power form at sample
    /// points (de Casteljau's sum `sum b_i C(3, i) t^i (1 - t)^(3 - i)`).
    #[test]
    fn the_bernstein_form_is_the_power_form() {
        for a in [[-0.125, 0.75, -1.5, 1.0], [0.0, -1.0, 0.0, 1.0]] {
            let b = bernstein(a);
            for i in 0..=8 {
                let t = f64::from(i) / 8.0;
                let s = 1.0 - t;
                let power = a[0] + a[1] * t + a[2] * t * t + a[3] * t * t * t;
                let form = b[0] * s * s * s
                    + 3.0 * b[1] * t * s * s
                    + 3.0 * b[2] * t * t * s
                    + b[3] * t * t * t;
                assert!((power - form).abs() <= 1e-15, "{a:?} at {t}");
            }
        }
    }

    /// The cone of radius 0.5 to 0.05 over heights 0 to 9 about `z` and a rod of radius 0.5
    /// along its generator through `(0.4775, 0, 0.45)`, 0.9 slant long, its axis on the
    /// cone's inner side turned about the generator by `w`, as surfaces.
    fn rod_inside_a_slender_cone(w: f64) -> [(Surface, Extent2d); 2] {
        let k = -0.05;
        let cone = Cone::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(0.5),
            fmath::atan(k),
            Sense::Forward,
        )
        .unwrap();
        let d = *Vec3::new(k, 0.0, 1.0).normalized().unwrap();
        let n = *Vec3::new(1.0, 0.0, -k).normalized().unwrap();
        let y = Vec3::new(0.0, 1.0, 0.0);
        let side = n * fmath::cos(w) + y * fmath::sin(w);
        let len = 0.9 * fmath::hypot(1.0, k);
        let rod = Cylinder::new(
            Frame::new(Point3::new(0.4775, 0.0, 0.45) - side * 0.5, d, d.cross(y)).unwrap(),
            Length::from_mm(0.5),
            Sense::Forward,
        )
        .unwrap();
        let ce = Extent2d::spanning(Point2::new(0.0, 0.0), Point2::new(1.0, 9.0)).unwrap();
        let re = Extent2d::spanning(
            Point2::new(0.0, 0.0),
            Point2::new(2.0 * core::f64::consts::PI * 0.5, len),
        )
        .unwrap();
        [(Surface::Cone(cone), ce), (Surface::Cylinder(rod), re)]
    }

    /// PF3431: the rod's curvature across the generator is near the cone's at its base (the
    /// cone's radius there 0.5 over `cos alpha`), so turned by 4.7e-6, well within PF3335's
    /// turn bound at the 1e-5 tolerance, the pair's own rest crosses the cone 1.029e-4 off
    /// the generator inside both extents (an independent sign-change search on the rod's
    /// circles: 1.02899876e-4), where the turned pair's conic misses them. The answer is the
    /// one touch along the generator only by the band reading (PF3410): the crescent's
    /// widest chord, an upper bound on the crossing's distance, is reported (before: no
    /// crescent, the crossing lost).
    #[test]
    fn an_osculating_rod_turned_inside_a_cone_reports_its_far_crossing() {
        let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        for w in [4.714_251_748_134_595e-6, -4.714_251_748_134_595e-6] {
            let [(c, ce), (r, re)] = rod_inside_a_slender_cone(w);
            for x in [
                intersect(&c, &ce, &r, &re, [a, a], res),
                intersect(&r, &re, &c, &ce, [a, a], res),
            ] {
                let Some(Intersection::Pieces { curves, .. }) = x.as_solved() else {
                    panic!("{x:?}")
                };
                assert!(
                    matches!(curves.as_slice(), [p] if p.contact == Contact::Tangent),
                    "{curves:?}"
                );
            }
            let chord =
                super::super::crescent_generator((&c, &ce), (&r, &re), Length::from_mm(1e-5))
                    .unwrap()
                    .wide;
            assert!(
                (1.028_998_7e-4..=1.03e-4).contains(&chord.mm()),
                "{w}: {chord:?}"
            );
        }
    }

    /// The cone of radius 2 to 2.8 over heights 0 to 4 about `z` and a rod of radius `2.04
    /// sqrt(1.04)` along its generator from height 0.2, `0.4 sqrt(1.04)` long, its axis on the
    /// cone's inner side turned about the generator by `w`, as surfaces: the rod osculates
    /// the cone at its start.
    fn rod_osculating_a_widening_cone(w: f64) -> [(Surface, Extent2d); 2] {
        let k = 0.2;
        let cone = Cone::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(2.0),
            fmath::atan(k),
            Sense::Forward,
        )
        .unwrap();
        let s = fmath::hypot(1.0, k);
        let d = *Vec3::new(k, 0.0, 1.0).normalized().unwrap();
        let n = *Vec3::new(1.0, 0.0, -k).normalized().unwrap();
        let y = Vec3::new(0.0, 1.0, 0.0);
        let side = n * fmath::cos(w) + y * fmath::sin(w);
        let r = 2.04 * s;
        let rod = Cylinder::new(
            Frame::new(Point3::new(2.04, 0.0, 0.2) - side * r, d, side.cross(d)).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        let ce = Extent2d::spanning(Point2::new(0.0, 0.0), Point2::new(1.0, 4.0)).unwrap();
        let re = Extent2d::spanning(
            Point2::new(0.0, 0.0),
            Point2::new(2.0 * core::f64::consts::PI * r, 0.4 * s),
        )
        .unwrap();
        [(Surface::Cone(cone), ce), (Surface::Cylinder(rod), re)]
    }

    /// PF3431 fix round: turned by 2e-6 the pair's own rest crosses the cone 0.1475 off the
    /// generator (an independent search on the rod's circles: 1.4753791e-1), past what the
    /// crescent bound allows, but the rod lies within the turn bound of one whose rest (the
    /// turned conic) misses both extents: one-sided, the crescent at most the slack (truth
    /// 1.44e-7). One Tangent piece both orders, the widest chord reported at or above the
    /// truth's reach (before: `General`, and the Boolean refused `SsiPair`).
    #[test]
    fn a_rod_within_its_turn_of_one_sided_touches_however_far_its_rest_runs() {
        let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        for w in [2e-6, -2e-6] {
            let [(c, ce), (r, re)] = rod_osculating_a_widening_cone(w);
            for x in [
                intersect(&c, &ce, &r, &re, [a, a], res),
                intersect(&r, &re, &c, &ce, [a, a], res),
            ] {
                let Some(Intersection::Pieces { curves, .. }) = x.as_solved() else {
                    panic!("{x:?}")
                };
                assert!(
                    matches!(curves.as_slice(), [p] if p.contact == Contact::Tangent),
                    "{curves:?}"
                );
            }
            let chord =
                super::super::crescent_generator((&c, &ce), (&r, &re), Length::from_mm(1e-5))
                    .unwrap()
                    .wide;
            assert!(
                (0.147_537_911..=0.154).contains(&chord.mm()),
                "{w}: {chord:?}"
            );
        }
    }

    /// A cone from the origin about `z`, radius `r0` and slope `k`, `h` high, and a rod of radius
    /// `r` along its ruling at the angle 0 from the height `from` to `to`, its axis on the cone's
    /// inner side turned about the ruling by `w` and then moved `out` along its radius to the
    /// ruling and `off` along `y`: the walls, each over the whole turn.
    fn rod_past_both_ends(
        [r0, k, h, r]: [f64; 4],
        [from, to]: [f64; 2],
        w: f64,
        [out, off]: [f64; 2],
    ) -> [(Surface, Extent2d); 2] {
        let s = fmath::hypot(1.0, k);
        let (d, n) = (
            Vec3::new(k / s, 0.0, 1.0 / s),
            Vec3::new(1.0 / s, 0.0, -k / s),
        );
        let y = Vec3::new(0.0, 1.0, 0.0);
        let side = n * fmath::cos(w) + y * fmath::sin(w);
        let o = Point3::new(r0 + k * from, 0.0, from) - side * (r - out) + y * off;
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let cone = Cone::new(
            frame.unwrap(),
            Length::from_mm(r0),
            fmath::atan(k),
            Sense::Forward,
        );
        let rod = Cylinder::new(
            Frame::new(o, d, side).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        );
        let turn = core::f64::consts::TAU;
        let cone = Surface::Cone(cone.unwrap());
        let rod = Surface::Cylinder(rod.unwrap());
        // `u` and `v` as STEP's: an angle and a height.
        let over = |s: &Surface, h: f64| {
            let [lo, hi] = [Point2::new(0.0, 0.0), Point2::new(turn, h)].map(|p| match s {
                Surface::Cone(c) => c.from_step(p),
                Surface::Cylinder(c) => c.from_step(p),
                _ => unreachable!(),
            });
            Extent2d::spanning(lo, hi).unwrap()
        };
        let (ce, re) = (over(&cone, h), over(&rod, (to - from) * s));
        [(cone, ce), (rod, re)]
    }

    /// PF3990: a rod past both ends of a cone, on its inner side, turned a hair about their
    /// ruling: the walls cross a few 1e-5 to 1e-3 beside the ruling and once more round the cone.
    /// The answer is the ruling, one touch, and the far crossing its own cubic: from one end of
    /// the cone round it and back, on both walls to the rounding, at least a millimetre off the ruling, run
    /// along the product of the normals. The edges' reading of the ruling is as wide as the
    /// crescent alone. The cylinder moved off the class, inside the tolerance (1e-8 out of its wall, 3e-7 along
    /// it), says how far its section may stand from the curve, and it stands no farther (its
    /// points found apart, by Newton steps from the curve's).
    #[test]
    fn a_crossing_apart_from_the_crescent_is_its_own_cubic() {
        let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        // The second rod runs on far enough that its end, square to it, passes the crossing on
        // the rod's far side too: one far piece.
        for (pair, top) in [([1.0, 0.3, 5.0, 1.0], 1.1), ([4.0, -0.5, 6.0, 1.0], 1.3)] {
            let [r0, k, h, r] = pair;
            for (w, off) in [
                (0.0, [0.0; 2]),
                (3e-6, [0.0; 2]),
                (-3e-6, [0.0; 2]),
                (3e-5, [0.0; 2]),
                (-1e-4, [0.0; 2]),
                (3e-5, [1e-8, 0.0]),
                (3e-5, [0.0, 3e-7]),
            ] {
                let tag = format!("{pair:?} {w:e} {off:?}");
                let [(c, ce), (b, be)] = rod_past_both_ends(pair, [-0.1 * h, top * h], w, off);
                let [out, aside] = off;
                for (one, two, sign) in [((&c, &ce), (&b, &be), 1.0), ((&b, &be), (&c, &ce), -1.0)]
                {
                    let x = intersect(one.0, one.1, two.0, two.1, [a, a], res);
                    let Some(Intersection::Pieces { curves, points }) = x.as_solved() else {
                        panic!("{tag}: {x:?}")
                    };
                    assert!(points.is_empty(), "{tag}: {points:?}");
                    let [line, far] = curves.as_slice() else {
                        panic!("{tag}: {curves:?}")
                    };
                    assert!(matches!(line.curve, Curve::Line(_)), "{tag}: {line:?}");
                    assert_eq!(line.contact, Contact::Tangent, "{tag}");
                    assert_eq!(far.contact, Contact::Transversal, "{tag}");
                    let near = far.near.mm();
                    if off == [0.0; 2] {
                        // The numbers' rounding alone.
                        assert!((0.0..=1e-11).contains(&near), "{tag}: {near:e}");
                    } else {
                        // Moved along its wall the rod is all but turned about the ruling, and
                        // the section moves by far less than the rod; out of its wall, by more.
                        assert!(
                            near > 0.0 && (out..=1e-5).contains(&near),
                            "{tag}: {near:e}"
                        );
                    }
                    let Surface::Cylinder(rod) = &b else {
                        unreachable!()
                    };
                    let (f, axis) = (rod.frame(), rod.frame().z().as_vec());
                    let mut ends = [f64::INFINITY, f64::NEG_INFINITY];
                    for i in 0..=40 {
                        let t = far.span.min()
                            + (far.span.max() - far.span.min()) * f64::from(i) / 40.0;
                        let p = far.curve.point(t);
                        let rho = fmath::hypot(p.x, p.y);
                        let q = p - f.origin();
                        let away = q - axis * q.dot(axis);
                        let slack = out + aside + 1e-13 * (1.0 + h);
                        assert!((rho - r0 - k * p.z).abs() <= slack, "{tag} at {t}");
                        assert!((away.length() - r).abs() <= slack, "{tag} at {t}");
                        let to = p - Point3::new(r0, 0.0, 0.0);
                        let d = Vec3::new(k, 0.0, 1.0) / fmath::hypot(1.0, k);
                        assert!((to - d * to.dot(d)).length() > 1.0, "{tag} at {t}");
                        ends = [ends[0].min(p.z), ends[1].max(p.z)];
                        // Along the normals' product.
                        let nc = Vec3::new(p.x / rho, p.y / rho, -k);
                        let run = far
                            .curve
                            .tangent_dir(t, scx_nurbs::Approach::Above)
                            .unwrap()
                            .as_vec();
                        assert!(run.dot(nc.cross(away)) * sign > 0.0, "{tag} at {t}");
                        // The section's own point beside it: both walls' distances met by
                        // Newton steps along their normals.
                        let mut x = p;
                        for _ in 0..8 {
                            let rho = fmath::hypot(x.x, x.y);
                            let slant = fmath::hypot(1.0, k);
                            let n = Vec3::new(x.x / rho, x.y / rho, -k) / slant;
                            let q = x - f.origin();
                            let q = q - axis * q.dot(axis);
                            let m = q / q.length();
                            let (e, g) = ((rho - r0 - k * x.z) / slant, q.length() - r);
                            let c = n.dot(m);
                            let det = 1.0 - c * c;
                            x = x - n * ((e - c * g) / det) - m * ((g - c * e) / det);
                        }
                        let stand = x.distance(p);
                        assert!(stand <= near + 1e-12 * (1.0 + h), "{tag} at {t}: {stand:e}");
                    }
                    // It enters and leaves through one end of the cone, all of it inside.
                    let [z0, z1] = [far.span.min(), far.span.max()].map(|t| far.curve.point(t).z);
                    let at_end = |z: f64| z.abs() < 1e-9 || (z - h).abs() < 1e-9;
                    assert!(at_end(z0) && at_end(z1), "{tag}: {z0} {z1}");
                    assert!(ends[0] > -1e-9 && ends[1] < h + 1e-9, "{tag}: {ends:?}");
                }
                let g =
                    super::super::crescent_generator((&c, &ce), (&b, &be), Length::from_mm(1e-5));
                // Not turned at all, the walls leave no crescent beside the ruling (PF6940).
                if w == 0.0 {
                    assert_eq!(g, None, "{tag}");
                    continue;
                }
                let g = g.unwrap();
                assert!(g.wide.mm() < 100.0 * w.abs(), "{tag}: {:?}", g.wide);
            }
        }
    }

    /// PF6725: the slender cone's rod past both its ends, of the cone's own bend across the ruling
    /// at the height 0.01248. Not turned, or by so little that the crossing runs within the resolution of
    /// the unturned one, the two touch along the
    /// ruling and cross on the unturned rod's ellipse, all four pieces ending at that node: the
    /// ellipse's from the base's circle a quarter turn round. Every place answered is on the cone
    /// and within the turn of the rod.
    #[test]
    fn a_rod_of_the_cones_own_bend_inside_it_meets_it_along_the_ruling_and_a_conic() {
        let (r0, k, h, r) = (0.5, -0.05, 9.0, 0.5);
        let slant = fmath::hypot(1.0, k);
        for w in [0.0, 1e-15, -1e-15] {
            let [(c, ce), (b, be)] =
                rod_past_both_ends([r0, k, h, r], [-0.1 * h, 1.1 * h], w, [0.0; 2]);
            let tag = format!("{w:e}");
            let (a, res) = (
                Accuracy::new(Length::from_mm(1e-5)).unwrap(),
                Resolution::DEFAULT,
            );
            let x = intersect(&c, &ce, &b, &be, [a, a], res);
            let Some(Intersection::Pieces { curves, points }) = x.as_solved() else {
                panic!("{tag}: {x:?}")
            };
            // The node itself, a touch.
            // Where the cone's radius is `r cos alpha`: its bend across the ruling is the rod's.
            let z = (r / slant - r0) / k;
            let node = Point3::new(r0 + k * z, 0.0, z);
            let [at] = points.as_slice() else {
                panic!("{tag}: {points:?}")
            };
            assert_eq!(at.contact, Contact::Tangent, "{tag}");
            assert!(at.point.distance(node) < 1e-12, "{tag}: {at:?}");
            let of = |contact| curves.iter().filter(move |c| c.contact == contact);
            assert_eq!(
                [
                    of(Contact::Tangent).count(),
                    of(Contact::Transversal).count()
                ],
                [2, 2],
                "{tag}"
            );
            let axis = {
                let Surface::Cylinder(rod) = &b else {
                    unreachable!()
                };
                (rod.frame().origin(), rod.frame().z().as_vec())
            };
            for c in curves {
                let ends = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
                let far = match ends.map(|p| p.distance(node)) {
                    [a, b] if a < 1e-12 && b > 1e-3 => ends[1],
                    [a, b] if b < 1e-12 && a > 1e-3 => ends[0],
                    other => panic!("{tag}: {other:?}"),
                };
                let turn = 2.0 * r * w.abs();
                if c.contact == Contact::Tangent {
                    assert!(matches!(c.curve, Curve::Line(_)), "{tag}");
                    assert!(far.y.abs() < 1e-12, "{tag}: {far:?}");
                    assert!(far.z.abs() < 1e-9 || (far.z - h).abs() < 1e-9, "{tag}");
                } else {
                    // The ellipse meets the base where `cos^2` of the plane's angle is 1/2.
                    assert!(far.z.abs() < 1e-9 && far.x.abs() < 1e-3, "{tag}: {far:?}");
                    assert!((far.y.abs() - r).abs() < 1e-3, "{tag}: {far:?}");
                }
                // How far the stored pair's own section is proved to stand from the four at most: near the
                // node 5e-17 between the walls are 8e-6 along them.
                let near = c.near.mm();
                assert!(near > 5e-6 && near < 1e-5, "{tag}: {near:e}");
                for i in 0..=40 {
                    let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 40.0;
                    let p = c.curve.point(t);
                    let cone = (fmath::hypot(p.x, p.y) - r0 - k * p.z) / slant;
                    let q = p - axis.0;
                    let rod = (q - axis.1 * q.dot(axis.1)).length() - r;
                    assert!(cone.abs() < 1e-13, "{tag} at {t}: {cone:e}");
                    assert!(rod.abs() <= turn + 1e-13, "{tag} at {t}: {rod:e}");
                }
            }
        }
    }

    /// PF3990: a piece that runs on from the crescent is not cut from it: the slender cone's rod
    /// past both its ends (their curvatures across the ruling are one inside the cone's height)
    /// is traced whole where it is turned or moved off the ruling, and so is a far crossing with no crescent beside the ruling (the cone of
    /// radius 840 to 360 and a rod of radius 400 on its inner side). The slender walls are no one
    /// touch: unturned, the rod's section with the plane of the cone's base is an ellipse of
    /// semi-axes 0.5 and `0.5 sqrt(1.0025)` through the ruling's foot, which meets the base's
    /// circle again a quarter turn round, a chord of 0.707, and parts from it by 1.6e-4 between.
    #[test]
    fn a_far_piece_not_apart_from_a_near_one_is_traced_whole() {
        for (pair, at, w, out) in [
            ([0.5, -0.05, 9.0, 0.5], [-0.9, 9.9], 0.0, 1e-8),
            ([0.5, -0.05, 9.0, 0.5], [-0.9, 9.9], 1e-10, 0.0),
            ([0.5, -0.05, 9.0, 0.5], [-0.9, 9.9], 3e-6, 0.0),
            ([0.5, -0.05, 9.0, 0.5], [-0.9, 9.9], -3e-5, 0.0),
            ([0.5, -0.05, 9.0, 0.5], [-0.9, 9.9], 3e-4, 0.0),
            ([0.5, -0.05, 9.0, 0.5], [-0.9, 9.9], -3e-4, 0.0),
            ([840.0, -0.2, 2400.0, 400.0], [200.0, 2300.0], 5e-5, 0.0),
        ] {
            let [(c, ce), (b, be)] = rod_past_both_ends(pair, at, w, [out, 0.0]);
            let of = |s: &Surface, e: &Extent2d| Revolution::of(s, e).unwrap();
            let part = |s, e| super::super::clip::Part::of(s, e).unwrap();
            let clip = super::Clip::new(part(&c, &ce), part(&b, &be), 1e-5);
            let walls = [&of(&c, &ce), &of(&b, &be)];
            assert_eq!(
                super::shared(walls, &clip, 1e-5),
                super::Closed::General,
                "{pair:?} {w:e} {out:e}"
            );
            assert_eq!(
                super::crescent_line(walls, &clip, 1e-5),
                None,
                "{pair:?} {w:e} {out:e}"
            );
        }
    }

    /// PF3990: the contact along the ruling is decided once. The cone's face ends 1e-3 to one side
    /// of the ruling, and the rod turned by 1e-4 crosses it from about 4.7e-3 beside the ruling at
    /// the narrow end to 3e-4 at the wide one: where the face ends on the crossing's side only a
    /// part of the ruling has the crescent beside it, and the pair is traced whole; where it ends
    /// on the other, all of it has.
    #[test]
    fn a_crescent_beside_part_of_the_ruling_is_no_touch_along_it() {
        for w in [1e-4, -1e-4] {
            let mut touch = Vec::new();
            for u in [[-3.0, 1e-3], [-1e-3, 3.0]] {
                let [(c, _), (b, be)] =
                    rod_past_both_ends([1.0, 0.3, 5.0, 1.0], [-0.5, 5.5], w, [0.0; 2]);
                let Surface::Cone(cone) = &c else {
                    unreachable!()
                };
                let [lo, hi] = u.map(|u| Point2::new(u, 0.0));
                let ce =
                    Extent2d::spanning(cone.from_step(lo), cone.from_step(Point2::new(hi.x, 5.0)))
                        .unwrap();
                let of = |s: &Surface, e: &Extent2d| Revolution::of(s, e).unwrap();
                let part = |s, e| super::super::clip::Part::of(s, e).unwrap();
                let clip = super::Clip::new(part(&c, &ce), part(&b, &be), 1e-5);
                let walls = [&of(&c, &ce), &of(&b, &be)];
                let solved = super::shared(walls, &clip, 1e-5) != super::Closed::General;
                assert_eq!(
                    super::crescent_line(walls, &clip, 1e-5).is_some(),
                    solved,
                    "{w:e} {u:?}"
                );
                touch.push(solved);
            }
            touch.sort_unstable();
            assert_eq!(touch, [false, true], "{w:e}");
        }
    }

    /// The walls of [`rod_past_both_ends`], the cone's face over the angles `u` alone, asked at
    /// the resolution 1e-5.
    fn trimmed(u: [f64; 2], w: f64) -> [(Surface, Extent2d); 2] {
        let [(c, _), rod] = rod_past_both_ends([1.0, 0.3, 5.0, 1.0], [-0.5, 5.5], w, [0.0; 2]);
        let Surface::Cone(cone) = &c else {
            unreachable!()
        };
        let [lo, hi] = [Point2::new(u[0], 0.0), Point2::new(u[1], 5.0)];
        let ce = Extent2d::spanning(cone.from_step(lo), cone.from_step(hi)).unwrap();
        [(c, ce), rod]
    }

    /// PF3990: the cone's face stops 1e-4 before the ruling on one side and 1.9e-4 on the other,
    /// so the ruling is in neither piece of the answer and the far crossing is real: at the cone's
    /// angle `pi` the rod turned by `w` crosses it at the height `(sqrt(1.09) cos w - 1) / 0.3`
    /// (its circle square to the axis, through the ruling). The answer named the ruling for the
    /// pair, which the face does not hold, and came out empty. Over the whole turn the far curve
    /// passes that place.
    #[test]
    fn a_crossing_is_not_lost_with_a_ruling_its_face_does_not_hold() {
        let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let turn = core::f64::consts::TAU;
        for w in [1e-4, -1e-4, 3e-5, -3e-5] {
            let z = (1.09_f64.sqrt() * fmath::cos(w) - 1.0) / 0.3;
            let at = Point3::new(-1.0 - 0.3 * z, 0.0, z);
            for (u, whole) in [([0.0, turn], true), ([1e-4, turn - 1.9e-4], false)] {
                let [(c, ce), (b, be)] = trimmed(u, w);
                for (one, two) in [((&c, &ce), (&b, &be)), ((&b, &be), (&c, &ce))] {
                    let x = intersect(one.0, one.1, two.0, two.1, [a, a], res);
                    if !whole {
                        assert_eq!(x, super::Closed::General, "{w:e}");
                        continue;
                    }
                    let Some(Intersection::Pieces { curves, points }) = x.as_solved() else {
                        panic!("{w:e}: {x:?}")
                    };
                    assert!(points.is_empty(), "{w:e}: {points:?}");
                    let [line, far] = curves.as_slice() else {
                        panic!("{w:e}: {curves:?}")
                    };
                    assert!(matches!(line.curve, Curve::Line(_)), "{w:e}: {line:?}");
                    // The least distance over a fine walk, less than its step's sagitta.
                    let off = (0..=4000)
                        .map(|i| {
                            let t = f64::from(i) / 4000.0;
                            far.curve.point(t).distance(at)
                        })
                        .fold(f64::INFINITY, f64::min);
                    assert!(off <= 5e-3, "{w:e}: {off:e}");
                }
                let g =
                    super::super::crescent_generator((&c, &ce), (&b, &be), Length::from_mm(1e-5));
                assert_eq!(g.is_some(), whole, "{w:e}");
            }
        }
    }

    /// The walls of a rod of radius 1 outside the cone of radius 4 to 1 over 6, past both its
    /// ends, turned about their ruling by `w`, the cone's face over the angles `u` alone.
    fn beside_a_ruling(u: [f64; 2], w: f64) -> [(Surface, Extent2d); 2] {
        let turned = core::f64::consts::PI + w;
        let [(c, _), rod] =
            rod_past_both_ends([4.0, -0.5, 6.0, 1.0], [-0.6, 6.6], turned, [0.0; 2]);
        let Surface::Cone(cone) = &c else {
            unreachable!()
        };
        let [lo, hi] = [Point2::new(u[0], 0.0), Point2::new(u[1], 6.0)];
        let ce = Extent2d::spanning(cone.from_step(lo), cone.from_step(hi)).unwrap();
        [(c, ce), rod]
    }

    /// PF6944: the cone's face stops short of the ruling (1e-3 beside it where the cone's radius
    /// is 2.5) and keeps the crossing 1.47e-3 beside it. The walls part by under 1e-6 between
    /// them, so they touch, and the touch is told where they meet: along the crossing's own
    /// cubic. The answer was empty, which says that they do not meet. In the plane square to the
    /// cone's axis at radius 2.5 (`w` 1e-3) the walls' distance, found apart from the closed
    /// form, `(hypot(2.5 + a / h, x) - 2.5 + a / (4 h)) / h` with `h = sqrt(5) / 2` and `a =
    /// cos w - sqrt(1 - (x - sin w)^2)`, changes sign between 1e-3 and 2e-3. Turned the other way
    /// the crossing is on the side the face leaves out: nothing meets.
    #[test]
    fn a_face_beside_the_ruling_touches_along_the_crossing_it_keeps() {
        let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let (w, h) = (1e-3_f64, 1.25_f64.sqrt());
        let parted = |x: f64| {
            let across = x - fmath::sin(w);
            let a = fmath::cos(w) - (1.0 - across * across).sqrt();
            (fmath::hypot(2.5 + a / h, x) - 2.5 + 0.25 * a / h) / h
        };
        let (mut lo, mut hi) = (1e-3, 2e-3);
        assert!(parted(lo) < 0.0 && parted(hi) > 0.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if parted(mid) < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        // Turned towards `y` the rod crosses on that side, the angle's own sense.
        for (turn, u, meets) in [
            (w, [4e-4, 3.0], true),
            (-w, [-3.0, -4e-4], true),
            (-w, [4e-4, 3.0], false),
            (w, [-3.0, -4e-4], false),
        ] {
            let [(c, ce), (b, be)] = beside_a_ruling(u, turn);
            // The crossing stands `lo` off the ruling at the height read, and at most `2 w` over
            // the rod's curvature alone.
            match super::super::shared_crescent((&c, &ce), (&b, &be), Length::from_mm(1e-5)) {
                Some(super::super::SharedCrescent::Beside(line)) if meets => {
                    assert!((lo..=2.0 * w).contains(&line.wide.mm()), "{line:?}");
                }
                None if !meets => {}
                read => panic!("{turn:e} {u:?}: {read:?}"),
            }
            for (one, two) in [((&c, &ce), (&b, &be)), ((&b, &be), (&c, &ce))] {
                let x = intersect(one.0, one.1, two.0, two.1, [a, a], res);
                if !meets {
                    assert_eq!(
                        x,
                        super::Closed::Solved(Intersection::Empty),
                        "{turn:e} {u:?}"
                    );
                    continue;
                }
                let Some(Intersection::Pieces { curves, points }) = x.as_solved() else {
                    panic!("{turn:e} {u:?}: {x:?}")
                };
                assert!(points.is_empty(), "{turn:e}: {points:?}");
                let [p] = curves.as_slice() else {
                    panic!("{turn:e}: {curves:?}")
                };
                assert_eq!(p.contact, Contact::Tangent, "{turn:e}");
                assert!(p.near.mm() <= 1e-9, "{turn:e}: {:?}", p.near);
                // Its place at the height where the section above was taken: within the slope of
                // the curve (under 1e-3 across per unit along) times the walk's step.
                let at = (0..=20000)
                    .map(|i| {
                        let t =
                            p.span.min() + (p.span.max() - p.span.min()) * f64::from(i) / 20000.0;
                        p.curve.point(t)
                    })
                    .min_by(|p, q| (p.z - 3.0).abs().total_cmp(&(q.z - 3.0).abs()))
                    .unwrap();
                assert!((at.y.abs() - lo).abs() <= 1e-6, "{turn:e}: {at:?} {lo:e}");
                assert!(at.y * u[0] > 0.0, "{turn:e}: {at:?}");
            }
        }
    }

    /// Next to its root a cubic's rounded values are the rounding's: here Horner's rule in doubles
    /// gives `+1.7e-18` and `-8.7e-19` at the ends of the step's window and zero at its middle, where
    /// the exact cubic is `+5.348e-18` and `+2.360e-18` and falls: no root there. The place stays.
    #[test]
    fn a_rounded_change_of_sign_is_no_root() {
        let q = [
            0.004_844_129_495_607_944,
            0.220_006_574_231_638_16,
            -0.959_558_629_334_595_5,
            1.0,
        ];
        let s = 0.476_329_059_871_621_66;
        assert_eq!(super::sharpened(q, s, []), s);
        // From a place off the root by far more than the rounding the step is taken, and it is
        // nearer the root, which the exact values put past `0.476_329_059_871_621_8`.
        let off = super::sharpened(q, s - 1e-9, []);
        assert!((off - s).abs() <= 1e-14, "{off}");
    }

    /// The Newton step stays at the root it starts from: two roots `1e-7` apart, each started from
    /// places up to and past the middle between them, never become one, and a root of `1e-9` found
    /// to `6e-10` of itself comes out to its last places.
    #[test]
    fn a_root_sharpened_stays_the_root_it_was() {
        let (r, gap) = (0.5, 1e-7);
        // `(s - r) (s - r - gap)`, its power coefficients.
        let q = [r * (r + gap), -(2.0 * r + gap), 1.0, 0.0];
        for i in -40..=40 {
            let off = gap * f64::from(i) / 100.0;
            let [lo, hi] = [r + off, r + gap - off];
            for (s, other) in [(lo, hi), (hi, lo)] {
                let got = super::sharpened(q, s, [other]);
                assert!((got - s).abs() <= 0.5 * gap, "{i}: {s} to {got}");
                assert_eq!(got < r + 0.5 * gap, s < r + 0.5 * gap, "{i}: {s} to {got}");
            }
            // The place found for the other root inside the interval: the step is not taken.
            assert_eq!(super::sharpened(q, lo, [lo]), lo, "{i}");
        }
        let small = 1e-9;
        let got = super::sharpened([-small, 1.0, 0.0, 0.0], small * (1.0 + 6e-10), []);
        assert!((got - small).abs() <= 1e-24, "{got:e}");
    }

    /// PF6944: what a face keeps of a crescent is thin only if the whole of it is. Turned by
    /// 5e-3 the crescent parts the walls by 1.0216e-5 at the cone's wide end, more than the
    /// tolerance: a face that keeps the crossing at its narrow end alone, where they part by
    /// 6.6e-6, is traced. Turned by 4.9e-3 they part by 9.811e-6 at the most (both by a search of
    /// the gap in the plane square to the ruling), and the crossing is a touch. And where the
    /// ruling is in the face and only a part of the crossing beside it, the whole crescent thin,
    /// the pair is one touch along the ruling.
    #[test]
    fn a_crescent_cut_off_by_a_side_is_read_whole() {
        for (u, w, line) in [
            ([4.5e-3, 3.0], 5e-3, None),
            ([4.5e-3, 3.0], 4.9e-3, Some(false)),
            ([-3.0, 1e-3], 1e-3, Some(true)),
        ] {
            let [(c, ce), (b, be)] = beside_a_ruling(u, w);
            let of = |s: &Surface, e: &Extent2d| Revolution::of(s, e).unwrap();
            let part = |s, e| super::super::clip::Part::of(s, e).unwrap();
            let clip = super::Clip::new(part(&c, &ce), part(&b, &be), 1e-5);
            let walls = [&of(&c, &ce), &of(&b, &be)];
            let got = super::shared(walls, &clip, 1e-5);
            let is_line = got.as_solved().map(|x| match x {
                Intersection::Pieces { curves, points } => {
                    points.is_empty()
                        && matches!(curves.as_slice(), [p] if matches!(p.curve, Curve::Line(_)) && p.contact == Contact::Tangent)
                }
                _ => false,
            });
            assert_eq!(is_line, line, "{u:?}: {got:?}");
            assert_eq!(
                super::crescent_line(walls, &clip, 1e-5).is_some(),
                line.is_some(),
                "{u:?}"
            );
        }
    }

    /// PF3990: the allowance at a run's ends never pays for a whole run. The crescent runs beside
    /// the ruling from the cone's one end to its other; a run of the ruling inside that is
    /// covered, one passing it by less than the allowance too, and a short one just past it is
    /// not, though the allowance is longer than it; nor is no run.
    #[test]
    fn a_short_run_beside_no_crescent_is_not_covered() {
        let [(c, ce), (b, be)] = trimmed([0.0, core::f64::consts::TAU], 1e-4);
        let of = |s: &Surface, e: &Extent2d| Revolution::of(s, e).unwrap();
        let part = |s, e| super::super::clip::Part::of(s, e).unwrap();
        let clip = super::Clip::new(part(&c, &ce), part(&b, &be), 1e-5);
        let g = class(&of(&c, &ce), &of(&b, &be), 1e-5).unwrap();
        let spans = g.rest_spans(&clip).unwrap();
        let near: Vec<_> = spans
            .into_iter()
            .filter(|s| g.widest(core::slice::from_ref(s)) < 0.01)
            .collect();
        assert!(!near.is_empty());
        let wide = g.widest(&near);
        let runs = clip.runs(g.apex, g.d);
        let &[[lo, hi]] = runs.as_slice() else {
            panic!("{runs:?}")
        };
        assert!((hi - lo - 5.0 * 1.09_f64.sqrt()).abs() <= 1e-9, "{runs:?}");
        assert!(g.covered(&near, wide, &runs));
        assert!(g.covered(&near, wide, &[[lo - wide, hi + wide]]));
        // The allowance is twice the crescent's width or more, and the spans end within it.
        assert!(!g.covered(&near, wide, &[[hi + wide, hi + 1.5 * wide]]));
        assert!(!g.covered(&near, wide, &[[lo, hi], [hi + wide, hi + 1.5 * wide]]));
        assert!(!g.covered(&near, wide, &[]));
        // A piece the ruling's length is no point's.
        assert!(!g.covered(&near, wide, &[[lo, lo + 1e-7]]));
    }

    /// PF3990: the sine the far piece's error is read over is below the one the stored walls'
    /// normals part by at every place of the curve, and no less than about half the least.
    #[test]
    fn the_sine_along_a_far_piece_is_below_the_walls_own() {
        for (pair, top) in [([1.0, 0.3, 5.0, 1.0], 1.1), ([4.0, -0.5, 6.0, 1.0], 1.3)] {
            let [r0, k, h, r] = pair;
            for off in [[0.0; 2], [1e-8, 0.0], [0.0, 3e-7]] {
                let [(c, ce), (b, be)] = rod_past_both_ends(pair, [-0.1 * h, top * h], 3e-5, off);
                let (cone, rod) = (
                    Revolution::of(&c, &ce).unwrap(),
                    Revolution::of(&b, &be).unwrap(),
                );
                let part = |s, e| super::super::clip::Part::of(s, e).unwrap();
                let clip = super::Clip::new(part(&c, &ce), part(&b, &be), 1e-5);
                let g = class(&cone, &rod, 1e-5).unwrap();
                let spans = g.rest_spans(&clip).unwrap();
                let far = spans
                    .into_iter()
                    .find(|s| g.widest(core::slice::from_ref(s)) > 1.0)
                    .unwrap();
                let net = super::far::Net::of(&g, far).unwrap();
                let told = net.sine([&cone, &rod], 1e-7, 1e-3).unwrap();
                let curve = Curve::Nurbs(std::sync::Arc::new(net.curve().unwrap()));
                let least = (0..=2000)
                    .map(|i| {
                        let p = curve.point(f64::from(i) / 2000.0);
                        let n = Vec3::new(p.x, p.y, 0.0) / fmath::hypot(p.x, p.y);
                        let n = (n - Vec3::new(0.0, 0.0, k)) / fmath::hypot(1.0, k);
                        let q = p - rod.axes.o;
                        let q = q - rod.axes.z * q.dot(rod.axes.z);
                        n.cross(q / q.length()).length()
                    })
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    told <= least && told >= 0.45 * least,
                    "{r0} {r} {off:?}: {told:e} {least:e}"
                );
            }
        }
    }

    /// A cone 128e-6 in radius where a rod of radius 40e-6, turned by 0.01 about their ruling, crosses
    /// it twice some 50e-6 off that ruling, as `rod_past_both_ends`'s arguments, with the height and
    /// the angle's sign of the two places: widening up, turned the other way, and narrowing up.
    fn across_the_apex() -> [([f64; 4], [f64; 2], f64, f64); 4] {
        let up = [120e-6, 8.0, 22.5e-6, 40e-6];
        let down = [300e-6, -8.0, 22.5e-6, 40e-6];
        let (over, under) = ([-30.75e-6, 24.75e-6], [-2.25e-6, 53.25e-6]);
        [
            (up, over, 0.01, 1e-6),
            (up, over, -0.01, 1e-6),
            (down, under, 0.01, 21.5e-6),
            (down, under, -0.01, 21.5e-6),
        ]
    }

    /// PF3990: the foot on the ruling of a point across a wide cone lies past its apex, on the other
    /// nappe, and a bend read there is no arc's between the two. The walls cross at the cone's
    /// angles 2.835440285 and 3.454246972 at radius 128e-6, the zeros of the circle's signed distance
    /// from the rod, `hypot((x - 128) / sqrt(65) + 40 cos w, y + 40 sin w) - 40` in 1e-6 mm for `w`
    /// 0.01 (found again here, and at the turned rod's mirror image). The answer keeps both
    /// or is none, never the ruling alone; so with the cone's face cut off on both sides of the
    /// ruling, where the crescent is read with the walls whole round.
    #[test]
    fn a_crossing_whose_foot_is_past_the_apex_is_no_touch() {
        let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let wall = |u: f64, w: f64| {
            let (x, y) = (128.0 * fmath::cos(u), 128.0 * fmath::sin(u));
            let across = (x - 128.0) / 65.0_f64.sqrt() + 40.0 * fmath::cos(w);
            fmath::hypot(across, y + 40.0 * fmath::sin(w)) - 40.0
        };
        for (sizes, along, w, z) in across_the_apex() {
            let places = [2.835_440_285, 3.454_246_972].map(|u| if w > 0.0 { u } else { -u });
            for u in places {
                let (at, past) = (wall(u - 1e-8, w), wall(u + 1e-8, w));
                assert!(at * past < 0.0, "{w}: {at:e} {past:e}");
            }
            let places = places.map(|u| {
                let (sin, cos) = fmath::sin_cos(u);
                Point3::new(128e-6 * cos, 128e-6 * sin, z)
            });
            let [(c, ce), (b, be)] = rod_past_both_ends(sizes, along, w, [0.0; 2]);
            let Surface::Cone(cone) = &c else {
                unreachable!()
            };
            let [lo, hi] = [Point2::new(1.0, 0.0), Point2::new(5.2, sizes[2])];
            let cut = Extent2d::spanning(cone.from_step(lo), cone.from_step(hi)).unwrap();
            for ce in [&ce, &cut] {
                for (one, two) in [((&c, ce), (&b, &be)), ((&b, &be), (&c, ce))] {
                    let x = intersect(one.0, one.1, two.0, two.1, [a, a], res);
                    let Some(answer) = x.as_solved() else {
                        assert_eq!(x, super::Closed::General, "{sizes:?} {w}");
                        continue;
                    };
                    let Intersection::Pieces { curves, .. } = answer else {
                        panic!("{sizes:?} {w}: {answer:?}")
                    };
                    for p in places {
                        let near = |c: &super::super::IntersectionCurve| {
                            (0..=4000).any(|i| {
                                let t = c.span.min() + c.span.length() * f64::from(i) / 4000.0;
                                c.curve.point(t).distance(p) <= 1e-6
                            })
                        };
                        assert!(curves.iter().any(near), "{sizes:?} {w}: {p:?} {curves:?}");
                    }
                }
            }
        }
    }

    /// PF3990: no bound is given on the crescent where the foot on the ruling is on the other nappe
    /// than the rest's point ([`across_the_apex`]), at one direction or over a piece that holds it,
    /// and no span there is thin. The foot is read of the rest's own point.
    #[test]
    fn no_bend_is_read_on_the_other_nappe() {
        for (sizes, along, w, _) in across_the_apex() {
            let [(c, ce), (b, be)] = rod_past_both_ends(sizes, along, w, [0.0; 2]);
            let of = |s: &Surface, e: &Extent2d| Revolution::of(s, e).unwrap();
            let (cone, rod) = (of(&c, &ce), of(&b, &be));
            let g = class(&cone, &rod, 1e-5).unwrap();
            let part = |s, e| super::super::clip::Part::of(s, e).unwrap();
            let clip = super::Clip::new(part(&c, &ce), part(&b, &be), 1e-5);
            let mut past = 0;
            for span in g.rest_spans(&clip).unwrap() {
                let mut held = false;
                for i in 1..64 {
                    let x = f64::from(i) / 64.0;
                    let [p, q] = span.map(|[c, s]| [c, s].map(|v| v / fmath::hypot(c, s)));
                    let at = [0, 1].map(|j| p[j] * (1.0 - x) + q[j] * x);
                    let point = rest_at(g.apex, &g.num, g.den_poly(), at[1] / at[0]);
                    // The cone's radius at the foot, by the way its extent's nappe runs.
                    if (point - g.apex).dot(g.d) * sizes[1].signum() < 0.0 {
                        held = true;
                        assert_eq!(g.parting([at, at]), None, "{sizes:?} {w}");
                    }
                }
                if held {
                    past += 1;
                    assert_eq!(g.parting(span), None, "{sizes:?} {w}");
                    assert!(!g.slim(span), "{sizes:?} {w}");
                }
            }
            assert!(past > 0, "{sizes:?} {w}");
        }
    }

    /// PF3990: the bound on how far a crescent parts the walls is never under it, over the
    /// row's grid: five cones, the rod inside and outside, turned by up to 1e-4 either way, at
    /// every crossing with its foot between the cone's radii. The crescent is found apart, in the
    /// plane square to the ruling at the radius `R` (slope `k`, `s = sqrt(1 + k^2)`, `a` along the
    /// cone's outward normal, `b` across): the cone is `2 R s a + (1 - k^2) a^2 + b^2 = 0`, the rod
    /// `a^2 + b^2 = 2 q (a cos w + b sin w)`, `q` its radius, negative inside; the line through the
    /// ruling at `(sin v, cos v)` meets the rod at `2 q sin(v + w)`, and the cone there where `R =
    /// -q sin(v + w) (1 - k^2 sin^2 v) / (s sin v)`. The parting is read square to that chord at
    /// 63 places. A piece between two planes holds both its ends' the same way.
    #[test]
    fn the_crescents_bound_is_never_under_a_search_of_it() {
        let cones = [
            [840.0, -0.2, 2400.0, 400.0],
            [0.5, -0.05, 9.0, 0.5],
            [1.0, 0.3, 5.0, 1.0],
            [4.0, -0.5, 6.0, 1.0],
            [4.0, -0.1, 6.0, 3.0],
        ];
        // The root nearest zero of `x h^2 + 2 y h + z`.
        let root = |x: f64, y: f64, z: f64| -z / (y + y.signum() * (y * y - x * z).sqrt());
        let mut read = 0;
        for [r0, k, h, r] in cones {
            for out in [-1.0, 1.0] {
                for turn in [1e-6, 3e-6, 4.714e-6, 3e-5, 1e-4] {
                    for w in [turn, -turn] {
                        // The rod's axis on the cone's outer side is its inner one a diameter on.
                        let shift = if out > 0.0 { 2.0 * r } else { 0.0 };
                        let [(c, ce), (b, be)] =
                            rod_past_both_ends([r0, k, h, r], [-0.1 * h, 1.1 * h], w, [0.0; 2]);
                        let (b, be) = if out > 0.0 {
                            moved_out(&b, &be, shift)
                        } else {
                            (b, be)
                        };
                        let of = |s: &Surface, e: &Extent2d| Revolution::of(s, e).unwrap();
                        let g = class(&of(&c, &ce), &of(&b, &be), 1e-5).unwrap();
                        let (s, q) = (fmath::hypot(1.0, k), out * r);
                        let (sw, cw) = fmath::sin_cos(w);
                        let ends = [r0, r0 + k * h];
                        let mut before: Option<([f64; 2], f64)> = None;
                        for i in -400..=400 {
                            // From 1e-9 to 1.4 either way.
                            let v = f64::from(i).signum()
                                * 1e-9
                                * fmath::exp(f64::from(i).abs() / 400.0 * 21.06);
                            if i == 0 {
                                before = None;
                                continue;
                            }
                            let (sv, cv) = fmath::sin_cos(v);
                            let sum = fmath::sin(v + w);
                            let big = -q * sum * (1.0 - k * k * sv * sv) / (s * sv);
                            let chord = 2.0 * q * sum;
                            if !(ends[0].min(ends[1])..=ends[0].max(ends[1])).contains(&big) {
                                before = None;
                                continue;
                            }
                            // Along the chord by `x`, square to it by `h` along `(cv, -sv)`.
                            let mut most = 0.0_f64;
                            for j in 1..64 {
                                let x = chord * f64::from(j) / 64.0;
                                let (a, y) = (x * sv, x * cv);
                                let cone = root(
                                    1.0 - k * k * cv * cv,
                                    big * s * cv + (1.0 - k * k) * a * cv - y * sv,
                                    2.0 * big * s * a + (1.0 - k * k) * a * a + y * y,
                                );
                                let rod = root(
                                    1.0,
                                    -q * (cw * cv - sw * sv),
                                    x * x - 2.0 * q * (a * cw + y * sw),
                                );
                                most = most.max((cone - rod).abs());
                            }
                            let at = [sv, cv];
                            let tag = format!("{r0} {k} {out} {w:e} {v:e}: {most:e}");
                            let dust = 1e-15 * r * (1.0 + chord.abs());
                            if let Some([low, high]) = g.parting([at, at]) {
                                read += 1;
                                assert!(most <= high + dust, "{tag} over {high:e}");
                                assert!(low <= most + dust + 0.01 * most, "{tag} under {low:e}");
                            }
                            if let Some((last, other)) = before
                                && let Some([_, high]) = g.parting([last, at])
                            {
                                assert!(most.max(other) <= high + dust, "{tag}: {high:e}");
                            }
                            before = Some((at, most));
                        }
                    }
                }
            }
        }
        assert!(read > 5000, "{read}");
    }

    /// The rod `b` with its axis carried `by` along its frame's x.
    fn moved_out(b: &Surface, be: &Extent2d, by: f64) -> (Surface, Extent2d) {
        let Surface::Cylinder(rod) = b else {
            unreachable!()
        };
        let f = rod.frame();
        let (x, z) = (f.x().as_vec(), f.z().as_vec());
        let f = Frame::new(f.origin() + x * by, z, x).unwrap();
        let rod = Cylinder::new(f, rod.radius(), Sense::Forward).unwrap();
        (Surface::Cylinder(rod), *be)
    }
}
