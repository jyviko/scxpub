// Written for solidcorex. Apache-2.0.
//! The chamfer where a ball sits in a ring groove, past the groove's rim (row `PF7062`).
//!
//! An equal chamfer's feet lie the asked distance from the edge round the sphere and round the
//! tube (ruling D59), and its face is the cone through them about the groove's axis. Where the
//! wall is narrower than the distance the foot on it is past the rim, on the tube continued: the
//! chamfer keeps its distance and the real outer faces cut the cone, as the pin's concave
//! chamfer past a wall's rim ([`crate::fill_past_rim`]). [`crate::EdgeOverflow`] is a round's
//! option and is not read. A round's size with [`Section::Chord`] is the cone through the ball's
//! two feet.
//!
//! **How far.** Nothing about the tube bounds it: the chord between two points of the tube's
//! disc stays in it. The foot on the sphere does ([`farthest`]): it must stay inside every flat
//! outer face, where the cone starts, and short of the line between the two centres, where the
//! ball on both feet's normals is as wide as the tube. Past that the trace refuses the ball
//! ([`crate::TraceError::TooTight`]) before this route is asked.

use super::{Flat, Groove, Meridian, Profile, Section};
use crate::BlendAsk;
use crate::size::{Chamfer, Size};
use scx_num::fmath;
use scx_num::vector3d::Point3;

/// What a junction in a groove is asked, millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Asked {
    /// A round of this radius.
    Round(f64),
    /// The chord between the feet of a ball of this radius.
    BallChord(f64),
    /// An equal chamfer of this distance.
    Equal(f64),
}

impl Asked {
    /// `None` for an ask this route does not write.
    pub(super) const fn of(ask: &BlendAsk) -> Option<Self> {
        match (&ask.size, ask.section) {
            (Size::Radius(r), Section::Circle) => Some(Self::Round(r.mm())),
            (Size::Radius(r), Section::Chord) => Some(Self::BallChord(r.mm())),
            (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) => Some(Self::Equal(d.mm())),
            _ => None,
        }
    }

    /// The number asked.
    pub(super) const fn size(self) -> f64 {
        match self {
            Self::Round(s) | Self::BallChord(s) | Self::Equal(s) => s,
        }
    }

    /// Its section in the half plane through the axis, at the edge through `from`.
    pub(super) fn meridian(self, g: &Groove, from: Point3) -> Option<Meridian> {
        match self {
            Self::Round(r) => Meridian::of(g, r, from),
            Self::BallChord(r) => {
                let m = Meridian::of(g, r, from)?;
                Some(Meridian {
                    profile: Profile::Chord([r; 2]),
                    ..m
                })
            }
            Self::Equal(d) => equal(g, d, from),
        }
    }

    /// The size whose foot on the wall is at `q`, of the junction through `from`.
    pub(super) fn to_wall(self, g: &Groove, from: Point3, q: Point3) -> Option<f64> {
        let Self::Equal(_) = self else {
            return g.touching(q);
        };
        let [e, q] = [from, q].map(|p| {
            let [rho, h] = g.half(p);
            [rho - g.major, h]
        });
        Some(g.minor * between(e, q).abs()).filter(|d| *d > 0.0)
    }
}

/// The angle from `a` to `b`, in `(-pi, pi]`.
fn between(a: [f64; 2], b: [f64; 2]) -> f64 {
    fmath::atan2(a[0] * b[1] - a[1] * b[0], a[0] * b[0] + a[1] * b[1])
}

/// `a` turned by `angle`.
fn turned(a: [f64; 2], angle: f64) -> [f64; 2] {
    let (s, c) = (fmath::sin(angle), fmath::cos(angle));
    [a[0] * c - a[1] * s, a[0] * s + a[1] * c]
}

/// The edge through `from` seen from the sphere's centre and from the tube circle's, and the
/// way from the first to the second.
fn from_centres(g: &Groove, from: Point3) -> ([f64; 2], [f64; 2], [f64; 2]) {
    let [rho, h] = g.half(from);
    let sh = (g.ball.0 - g.centre).dot(g.axis);
    ([rho, h - sh], [rho - g.major, h], [g.major, -sh])
}

/// The equal chamfer `d` of the junction through `from`: the feet `d` round each circle into
/// the void, which lies on the sphere towards the tube's centre and on the tube away from the
/// sphere's.
fn equal(g: &Groove, d: f64, from: Point3) -> Option<Meridian> {
    let (on_ball, on_tube, across) = from_centres(g, from);
    let sh = -across[1];
    let into = between(on_ball, across).signum();
    let a = turned(on_ball, into * d / g.ball.1);
    let b = turned(on_tube, into * d / g.minor);
    // the point both of whose feet these are, on both normals: `s + a u = t + b v`
    let det = a[0] * b[1] - a[1] * b[0];
    let u = (across[0] * b[1] - across[1] * b[0]) / det;
    let v = (across[0] * a[1] - across[1] * a[0]) / det;
    let off = [(u - 1.0) * g.ball.1, (1.0 - v) * g.minor];
    let centre = [a[0] * u, sh + a[1] * u];
    let [rho, h] = g.half(from);
    centre
        .iter()
        .chain(&off)
        .all(|x| x.is_finite())
        .then_some(Meridian {
            centre,
            wall: [g.major + b[0], b[1]],
            ball: [a[0], sh + a[1]],
            sphere: (sh, g.ball.1),
            edge: [rho, h],
            profile: Profile::Chord(off),
        })
}

/// The equal chamfer whose foot on the sphere reaches the line between the centres, or a flat
/// outer face to within `one`: there the cone would start on that face.
pub(super) fn farthest<'f>(
    g: &Groove,
    flats: impl Iterator<Item = &'f Flat>,
    from: Point3,
    one: f64,
) -> Option<f64> {
    let (on_ball, _, across) = from_centres(g, from);
    let big = g.ball.1;
    let half = between(on_ball, across);
    let mut most = half.abs();
    let start = fmath::atan2(on_ball[1], on_ball[0]);
    for f in flats {
        // from the edge to the first point `c R` from the axis on the way, none where the way
        // leads from the sphere's widest circle on
        let (c, way) = ((f.off - one) / big, start * -half.signum());
        if c < 1.0 && way > 0.0 {
            let to = fmath::acos(c.max(-1.0));
            most = most.min(way - to);
        }
    }
    (most > 0.0).then_some(most * big)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_brep::FaceId;
    use scx_num::vector3d::Vec3;

    fn groove(h: f64, up: f64) -> Groove {
        Groove {
            face: FaceId::from_raw(0),
            centre: Point3::ORIGIN,
            axis: Vec3::Z,
            major: 12.0,
            minor: 5.0,
            ball: (Point3::new(0.0, 0.0, h), 10.0),
            up,
        }
    }

    fn near(a: [f64; 2], b: [f64; 2]) {
        let d = fmath::hypot(a[0] - b[0], a[1] - b[1]);
        assert!(d < 1e-12, "{a:?} {b:?}");
    }

    /// The groove 12/5 and the sphere R 10 on its level meet at `rho` 219/24. A chamfer 1.1
    /// has its feet at the angles `acos(0.9125) - 0.11` on the sphere and
    /// `acos(-0.575) - 0.22` on the tube; the point off both is on both normals.
    #[test]
    fn an_equal_chamfers_feet_are_its_distance_round_each_face() {
        let rho = 219.0 / 24.0;
        let z = (100.0f64 - rho * rho).sqrt();
        for up in [1.0, -1.0] {
            let g = groove(0.0, up);
            let from = Point3::new(0.0, rho, up * z);
            let m = Asked::Equal(1.1).meridian(&g, from).unwrap();
            let a = fmath::acos(0.9125) - 0.11;
            let b = fmath::acos(-0.575) - 0.22;
            near(m.ball, [10.0 * fmath::cos(a), up * 10.0 * fmath::sin(a)]);
            near(
                m.wall,
                [12.0 + 5.0 * fmath::cos(b), up * 5.0 * fmath::sin(b)],
            );
            let Profile::Chord([r1, r2]) = m.profile else {
                unreachable!("a chord")
            };
            near(
                m.centre,
                [
                    (10.0 + r1) * fmath::cos(a),
                    up * (10.0 + r1) * fmath::sin(a),
                ],
            );
            near(
                m.centre,
                [
                    12.0 + (5.0 - r2) * fmath::cos(b),
                    up * (5.0 - r2) * fmath::sin(b),
                ],
            );
            // the wall's foot at a point of the wall gives the distance to it back
            let [p, h] = m.wall;
            let back = Asked::Equal(1.0).to_wall(&g, from, Point3::new(p, 0.0, h));
            assert!((back.unwrap() - 1.1).abs() < 1e-12);
        }
    }

    /// The foot on the sphere reaches the line between the centres, and there the flat faces'
    /// planes at 10, `10 acos(0.9125)` from the edge; planes at 9.5 at `acos(0.95)` over it.
    #[test]
    fn the_farthest_chamfer_stops_at_a_flat_face_or_between_the_centres() {
        let rho = 219.0 / 24.0;
        let g = groove(0.0, 1.0);
        let from = Point3::new(rho, 0.0, (100.0f64 - rho * rho).sqrt());
        let quarter = 10.0 * fmath::acos(0.9125);
        let flat = |off: f64| Flat {
            face: FaceId::from_raw(1),
            out: Vec3::X,
            along: Vec3::Y,
            off,
            wall: [12.0, 5.0],
            lead: 0.0,
        };
        let all = farthest(&g, std::iter::empty(), from, 0.0).unwrap();
        assert!((all - quarter).abs() < 1e-12);
        let past = farthest(&g, [flat(10.5)].iter(), from, 1e-5).unwrap();
        assert!((past - all).abs() < 1e-12);
        let nearer = farthest(&g, [flat(9.5)].iter(), from, 0.0).unwrap();
        assert!((nearer - (quarter - 10.0 * fmath::acos(0.95))).abs() < 1e-12);
        // `10 cos(t) = 10 - 1e-5` at `t = sqrt(2e-6)`
        let short = farthest(&g, [flat(10.0)].iter(), from, 1e-5).unwrap();
        assert!((short - (quarter - 10.0 * 2e-6f64.sqrt())).abs() < 1e-7);
    }
}
