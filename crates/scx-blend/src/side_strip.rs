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

use core::f64::consts::FRAC_PI_2;

use scx_brep::op::Cx;
use scx_brep::{Face, Use, UseGeom};
use scx_num::budget::Budget;
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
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
    /// below `depth` under it, each to twice `zone`: read in pieces, a net's hull over the whole
    /// width being far wider than the line.
    fn reaches(&self, s: [f64; 2], v: f64, foot: bool, depth: f64, zone: f64) -> bool {
        let up: Vec3 = self.frame.z().into();
        let mut left = vec![Patch { s, v: [v, v] }];
        let mut read = 0;
        while let Some(p) = left.pop() {
            read += 1;
            let there = self.span(p, up).is_some_and(|h| {
                if foot {
                    h[0] >= -2.0 * zone
                } else {
                    h[1] <= 2.0 * zone - depth
                }
            });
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

/// Whether what of `face` lies between the foot, `frame`'s plane, and `depth` below it is proved
/// clear of itself (module docs). `true` for a plane, a cylinder, a cone, a sphere and a ring
/// torus, which nowhere meet themselves.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn clear_of_itself(
    face: &Face<'_>,
    frame: &Frame,
    depth: f64,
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
    let Some(uv) = face.uv_box() else {
        return Ok(false);
    };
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
    // each column of the box must run from the foot to the depth, so that a section is one curve
    let reaches = |v: f64, foot: bool| side.reaches(s, v, foot, depth, zone);
    if !(reaches(top, true) && reaches(end, false) || reaches(end, true) && reaches(top, false)) {
        return Ok(false);
    }
    // a side that is one face round the boss runs on into itself over its seam
    let domain = surface.domain();
    let across = if down_u { domain.v } else { domain.u };
    let round = matches!(across, ParamDomain::Periodic { .. }) || closes(face, down_u, s);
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
            // or neither is between the foot and the depth
            let unused = [a, b].iter().any(|&p| {
                side.span(p, up)
                    .is_some_and(|h| h[0] > zone || h[1] < -depth - zone)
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

/// Whether an edge of `face` runs along both ends `s` of its box across: its seam.
fn closes(face: &Face<'_>, down_u: bool, s: [f64; 2]) -> bool {
    let near = 1e-9 * (s[1] - s[0]);
    let on = |u: &Use<'_>, at: f64| match u.geom() {
        UseGeom::Pcurve {
            curve, interval, ..
        } => {
            let p = curve.enclose_over(interval.min(), interval.max());
            let r = if down_u { p.y } else { p.x };
            r.lo >= at - near && r.hi <= at + near
        }
        UseGeom::Point(_) => false,
    };
    face.uses().any(|a| {
        on(&a, s[0])
            && face
                .uses()
                .any(|b| b.edge().id() == a.edge().id() && on(&b, s[1]))
    })
}
