// Written for solidcorex. Apache-2.0.
//! Whether a boss's side carried on below its foot keeps clear of itself (row `PF7036`).
//!
//! Past a net's end a side goes on along the rows' end tangents, `S = C(s) + t D(s)`. Where
//! neighbouring tangents close in on each other the strip collapses and turns over, and a side
//! that is one face round the boss may run into its own far part. Neither is a crossing of two
//! faces, so [`clear_of_itself`] asks it of one, over the whole of the side below the foot: its
//! own net where that still runs, and what was added.
//!
//! **The proof.** Let `h` be the height, `v` the parameter that runs down the side and `s` the
//! other. Over a rectangle of them, let `h` be strictly monotone in `v` and let every normal make
//! less than a right angle with one level direction `a`. Then the surface is regular there and
//! nowhere level; its section at each height is one curve, a graph over `s`, whose tangent is
//! square to the level part of the normal, so it advances strictly along the level direction
//! square to `a`: it does not meet itself. Two points at different heights are apart. So pieces
//! whose common rectangle in `s` passes are clear of each other, and two pieces with a gap along
//! an axis of the foot's frame are too. A pair that does neither is halved; what is left after
//! [`PIECES`] readings is not told. Every reading is an enclosure, none a sample.
//!
//! **One curve at each height.** That a section is one curve needs every column to run through the
//! heights read, so the columns are proved to reach the foot and `used` below it, with nothing let
//! off at either end. Sections run on over the ends of the parameter across only where the surface
//! itself is joined there exactly and the side takes all of it, once ([`joined`]): then the two
//! ends are one column, and the cone and the sense of fall read over both hold across it. A side
//! cropped short of that is read pair by pair, as any two pieces of it.

use core::f64::consts::FRAC_PI_2;

use scx_brep::Face;
use scx_brep::op::Cx;
use scx_num::budget::Budget;
use scx_num::domain::ParamDomain;
use scx_num::eft::two_sum;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::closure::closed_exactly;
use scx_surface::Surface;

use crate::edge_reach::PIECES;
use crate::insert::InsertError;

/// The most pieces of a side's run down [`Side::advances`] reads.
const RUNS: usize = 32;

/// The most pieces of a line across [`Side::reaches`] reads.
const SPANS: usize = 512;

/// How far a normal may turn from the level direction: a right angle less what the sums round.
const WIDEST: f64 = FRAC_PI_2 - 1e-9;

/// A side seen with the parameter that runs down it told from the other.
struct Side<'a> {
    surface: &'a Surface,
    frame: &'a Frame,
    /// Whether that parameter is the surface's first.
    down_u: bool,
    /// What of it is used.
    down: [f64; 2],
}

/// A rectangle of a [`Side`]: its span across, and down.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Patch {
    s: [f64; 2],
    v: [f64; 2],
}

impl Patch {
    fn halves(self, across: bool) -> [Self; 2] {
        let cut = |[a, b]: [f64; 2]| {
            let m = 0.5 * (a + b);
            [[a, m], [m, b]]
        };
        if across {
            cut(self.s).map(|s| Self { s, v: self.v })
        } else {
            cut(self.v).map(|v| Self { s: self.s, v })
        }
    }
}

impl Side<'_> {
    fn rect(&self, s: [f64; 2], v: [f64; 2]) -> Option<Extent2d> {
        if self.down_u {
            Extent2d::from_bounds(v[0], s[0], v[1], s[1])
        } else {
            Extent2d::from_bounds(s[0], v[0], s[1], v[1])
        }
    }

    /// The span along `n` of the patch, from the frame's origin.
    fn span(&self, p: Patch, n: Vec3) -> Option<[f64; 2]> {
        let r = self.surface.range_along(n, self.rect(p.s, p.v)?)?;
        let o = self.frame.origin().to_vec().dot(n);
        (r.lo.is_finite() && r.hi.is_finite()).then_some([r.lo - o, r.hi - o])
    }

    /// Whether the sections over the spans `parts` across, which run on into each other, are
    /// proved not to meet themselves (module docs). Each reading covers all of the side's run
    /// down over its span, in pieces: one enclosure over a side that narrows on the way down mixes
    /// the lengths of its normals, and holds no cone.
    fn advances(&self, parts: &[[f64; 2]]) -> bool {
        let up: Vec3 = self.frame.z().into();
        let mut left: Vec<Patch> = parts.iter().map(|&s| Patch { s, v: self.down }).collect();
        let mut cones = Vec::new();
        let mut falls = None;
        let mut read = 0;
        while let Some(p) = left.pop() {
            read += 1;
            let seen = self.rect(p.s, p.v).and_then(|r| {
                let h = self.surface.along(up, r)?;
                let d = if self.down_u { h.du } else { h.dv };
                let sense = (d.lo > 0.0 || d.hi < 0.0).then_some(d.lo > 0.0)?;
                let (n, half) = self.surface.normal_cone_over(r)?;
                // so wide for its tilt that no level direction can pass: read closer
                let level = n - up * n.dot(up);
                let tilt = fmath::atan2(n.dot(up).abs(), level.length());
                (tilt + half < WIDEST).then_some(((n, half), sense))
            });
            match seen {
                Some((cone, sense)) => {
                    if *falls.get_or_insert(sense) != sense {
                        return false;
                    }
                    cones.push(cone);
                }
                None if read + left.len() < RUNS => left.extend(p.halves(false)),
                None => return false,
            }
        }
        let mean = cones
            .iter()
            .filter_map(|(n, _)| Some(Vec3::from(n.normalized()?)))
            .fold(Vec3::ZERO, |a, n| a + n);
        let level = mean - up * mean.dot(up);
        level.length() > 1e-6
            && cones.iter().all(|&(n, half)| {
                fmath::atan2(n.cross(level).length(), n.dot(level)) + half < WIDEST
            })
    }

    /// Whether the line across at `v` is proved to lie at or above the foot (`foot`), or at or
    /// below `used` under it: read in pieces, a net's hull over the whole width being far wider than
    /// the line.
    fn reaches(&self, s: [f64; 2], v: f64, foot: bool, used: f64) -> bool {
        let up: Vec3 = self.frame.z().into();
        let mut left = vec![Patch { s, v: [v, v] }];
        let mut read = 0;
        while let Some(p) = left.pop() {
            read += 1;
            let there = self
                .span(p, up)
                .is_some_and(|h| if foot { h[0] >= 0.0 } else { h[1] <= -used });
            if there {
                continue;
            }
            if read >= SPANS {
                return false;
            }
            left.extend(p.halves(true));
        }
        true
    }
}

/// Whether what of `face` lies between the foot, `frame`'s plane, and `used` below it is proved
/// clear of itself (module docs); the side is carried to `used` or past it. `true` for a plane, a cylinder, a cone, a sphere and a ring
/// torus, which nowhere meet themselves.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn clear_of_itself(
    face: &Face<'_>,
    frame: &Frame,
    used: f64,
    zone: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let surface = face.surface();
    match surface {
        Surface::Nurbs(_) | Surface::Procedural(_) => {}
        Surface::Torus(t) => return Ok(t.major() > t.minor()),
        _ => return Ok(true),
    }
    match face.uv_box() {
        Some(uv) => clear_over(surface, uv, frame, used, zone, budget, cx),
        None => Ok(false),
    }
}

/// [`clear_of_itself`] for a net or a procedural `surface` over `uv`.
fn clear_over(
    surface: &Surface,
    uv: Extent2d,
    frame: &Frame,
    used: f64,
    zone: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let up: Vec3 = frame.z().into();
    let (lo, hi) = (uv.min(), uv.max());
    let mid = uv.mid();
    // the parameter the height changes faster along, over the box, runs down
    let Some(at) =
        Extent2d::from_bounds(mid.x, mid.y, mid.x, mid.y).and_then(|m| surface.along(up, m))
    else {
        return Ok(false);
    };
    let down_u = at.du.mid().abs() * (hi.x - lo.x) > at.dv.mid().abs() * (hi.y - lo.y);
    let (s, v) = if down_u {
        ([lo.y, hi.y], [lo.x, hi.x])
    } else {
        ([lo.x, hi.x], [lo.y, hi.y])
    };
    let mut side = Side {
        surface,
        frame,
        down_u,
        down: v,
    };
    // what stands above the foot is the boss's as it was, and is left out from either end
    let above = |p: Patch| side.span(p, up).is_some_and(|h| h[0] > zone);
    let [mut top, mut end] = v;
    let mut step = 0.5 * (v[1] - v[0]);
    for _ in 0..24 {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(2)?;
        if top + step < end
            && above(Patch {
                s,
                v: [top, top + step],
            })
        {
            top += step;
        } else if end - step > top
            && above(Patch {
                s,
                v: [end - step, end],
            })
        {
            end -= step;
        }
        step *= 0.5;
    }
    side.down = [top, end];
    // each column of the box must run from the foot down to `used`, so that a section is one curve
    let reaches = |v: f64, foot: bool| side.reaches(s, v, foot, used);
    if !(reaches(top, true) && reaches(end, false) || reaches(end, true) && reaches(top, false)) {
        return Ok(false);
    }
    // a side that is one face round the boss runs on into itself over its seam
    let round = joined(surface, down_u, s);
    let axes: [Vec3; 3] = [frame.x().into(), frame.y().into(), up];
    let whole = Patch { s, v: side.down };
    let mut left = vec![(whole, whole, 0_u32)];
    let mut read = 0;
    while let Some((a, b, deep)) = left.pop() {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(4)?;
        read += 1;
        if a != b {
            let apart = axes.iter().any(|&n| {
                side.span(a, n)
                    .zip(side.span(b, n))
                    .is_some_and(|(p, q)| p[1] + zone < q[0] || q[1] + zone < p[0])
            });
            // or one of them is not between the foot and `used`
            let unused = [a, b].iter().any(|&p| {
                side.span(p, up)
                    .is_some_and(|h| h[0] > zone || h[1] < -used)
            });
            if apart || unused {
                continue;
            }
        }
        let (first, last) = if a.s[0] <= b.s[0] { (a, b) } else { (b, a) };
        if side.advances(&[[first.s[0], last.s[1].max(first.s[1])]]) {
            continue;
        }
        let over_seam = round && first.s[0] == s[0] && last.s[1] == s[1] && first.s[1] < last.s[0];
        if over_seam && side.advances(&[last.s, first.s]) {
            continue;
        }
        if read >= PIECES {
            return Ok(false);
        }
        if a == b {
            let [p, q] = a.halves(true);
            left.extend([(p, p, deep + 1), (p, q, deep + 1), (q, q, deep + 1)]);
        } else {
            for p in a.halves(deep % 3 != 0) {
                for q in b.halves(deep % 3 != 0) {
                    left.push((p, q, deep + 1));
                }
            }
        }
    }
    Ok(true)
}

/// Whether the columns of `surface` at the two ends of `s` are one curve, proved: `surface` is a net
/// whose two end rows are the same points and weights exactly
/// ([`scx_nurbs_surface::closure::closed_exactly`]), and `s` is as long as the net, to the last bit. On a net
/// that records no period `s` is then its whole domain; on one that does, `s` may start anywhere, its
/// ends the one column a period apart. Rows that agree to a tolerance only may cross on the way down,
/// and a box wider than the net holds some columns twice: neither is joined, and the ends are read as
/// any two pieces. No other surface is told joined.
fn joined(surface: &Surface, down_u: bool, s: [f64; 2]) -> bool {
    let Surface::Nurbs(n) = surface else {
        return false;
    };
    let (domain, axis) = if down_u {
        (surface.domain().v, ParamAxis::V)
    } else {
        (surface.domain().u, ParamAxis::U)
    };
    let Some(length) = closed_exactly(n, axis) else {
        return false;
    };
    match domain {
        ParamDomain::Periodic { period, .. } => {
            period == length && two_sum(s[1], -s[0]) == (length, 0.0)
        }
        ParamDomain::Bounded(whole) => s == [whole.min(), whole.max()],
        _ => false,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// A ruled side 4 down from the plane z 0 (and 1 above it), quadratic across through the points
    /// `top` at the plane's height and `low` at the depth, from the seam round to it.
    fn ruled(top: &[[f64; 2]], low: &[[f64; 2]]) -> NurbsSurface<3> {
        let n = top.len();
        let mut across = vec![0.0; 3];
        across.extend((1..n - 2).map(|i| i as f64 / (n - 2) as f64));
        across.extend([1.0; 3]);
        let points = top
            .iter()
            .zip(low)
            .flat_map(|(a, b)| {
                [0.25, -1.0]
                    .map(|t: f64| [a[0] - t * (b[0] - a[0]), a[1] - t * (b[1] - a[1]), 4.0 * t])
            })
            .collect();
        NurbsSurface::new(
            KnotVector::new(2, across).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(n, 2, points).unwrap(),
            None,
        )
        .unwrap()
    }

    fn told(s: &Surface, across: [f64; 2]) -> bool {
        let doc = scx_brep::Document::default();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let up = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let uv = Extent2d::from_bounds(across[0], 0.0, across[1], 1.0).unwrap();
        let mut budget = cx.budget();
        clear_over(s, uv, &up, 3.9, 1e-5, &mut budget, &cx).unwrap()
    }

    /// The points round a circle of radius 3 from -90 degrees, its seam there, `k` as wide.
    fn round(k: f64) -> Vec<[f64; 2]> {
        let at = |i: usize| {
            let a = core::f64::consts::TAU * (i % 12) as f64 / 12.0;
            [3.0 * k * fmath::sin(a), -3.0 * fmath::cos(a)]
        };
        (0..=12).map(at).collect()
    }

    /// A closed side taken whole is joined to itself over its seam and is clear. Cropped, it is not
    /// joined there: clear while its two outer runs keep apart, and not where they come together
    /// below the foot, though the surface it is cut from repeats.
    #[test]
    fn a_side_cropped_short_of_its_seam_is_not_joined_there() {
        // the outer runs, 36 degrees each side of the seam, pass each other 3 down
        let mut low = round(1.0);
        for (i, p) in low.iter_mut().enumerate() {
            match i {
                1 | 2 => p[0] -= 4.0,
                10 | 11 => p[0] += 4.0,
                _ => {}
            }
        }
        for (low, cropped) in [(round(1.0), true), (low, false)] {
            let net = ruled(&round(1.0), &low);
            let repeats = net.clone().with_period(ParamAxis::U).unwrap();
            for s in [net, repeats].map(|n| Surface::Nurbs(n.into())) {
                assert!(joined(&s, false, [0.0, 1.0]));
                assert!(!joined(&s, false, [0.1, 0.9]));
                assert_eq!(told(&s, [0.1, 0.9]), cropped);
                assert_eq!(told(&s, [0.0, 1.0]), cropped);
            }
        }
    }

    /// The ends of a side 0.0004 apart at the foot, and as far apart the other way 4 down, cross 2 down.
    /// 1000 m from the origin a net's ends pass for closed so far apart, with a period or without,
    /// but the side is not joined there. A box wider than the net is not joined either.
    #[test]
    fn a_side_whose_ends_cross_is_not_joined_however_far_out() {
        for far in [0.0, 1e6] {
            let ends = |by: f64| {
                let mut row = round(1.0);
                row[0][0] = by;
                row[12][0] = -by;
                for p in &mut row {
                    p[1] += far;
                }
                row
            };
            for (by, clear) in [(0.0, true), (2e-4, false)] {
                let net = ruled(&ends(by), &ends(-by));
                let repeats = net.clone().with_period(ParamAxis::U).ok();
                assert_eq!(repeats.is_some(), clear || far > 0.0, "{far} {by}");
                for s in repeats.iter().chain([&net]) {
                    let s = Surface::Nurbs(s.clone().into());
                    assert_eq!(joined(&s, false, [0.0, 1.0]), clear, "{far} {by}");
                    assert_eq!(told(&s, [0.0, 1.0]), clear, "{far} {by}");
                }
                let Some(s) = repeats.map(|s| Surface::Nurbs(s.into())) else {
                    continue;
                };
                assert_eq!(joined(&s, false, [0.25, 1.25]), clear);
                for wide in [[0.0, 1.125], [-0.25, 1.0]] {
                    assert!(!joined(&s, false, wide));
                    assert!(!told(&s, wide));
                }
            }
        }
    }

    /// An open side whose ends come together is not joined, and a side that stops short of the depth
    /// by a hair is not read as reaching it.
    #[test]
    fn a_side_is_read_over_every_height_used() {
        let mut open = round(1.0);
        open[12] = [1e-7, -3.0];
        let net = Surface::Nurbs(ruled(&open, &open).into());
        assert!(!joined(&net, false, [0.0, 1.0]));
        let up = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let side = Side {
            surface: &net,
            frame: &up,
            down_u: false,
            down: [0.0, 1.0],
        };
        // the last row is 4 down, read to a few roundings
        assert!(side.reaches([0.0, 1.0], 1.0, false, 4.0 - 1e-9));
        assert!(!side.reaches([0.0, 1.0], 1.0, false, 4.0 + 1e-6));
        assert!(side.reaches([0.0, 1.0], 0.0, true, 4.0));
    }
}
