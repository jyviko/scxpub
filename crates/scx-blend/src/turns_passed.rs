//! Row `PF1992`: two chamfers along the two sides of a slit, turned into each other at both its
//! tips, whose turns pass each other round the closed face the slit is cut in.
//!
//! Past each tip the two rails run on over the face to their crossing. On a face that closes on
//! itself (a tube) the two crossings come toward each other as the size grows, and past one size
//! they have passed: the strip the chamfers cut from the face reaches more than once round it.
//! Where the slit leans, the two ends of the strip may lie beside each other there. Where they
//! lap, no blend face trimmed at the two crossings bounds a body. It is read off the two rails alone, once the
//! turns are placed and before any face goes into the body.

use scx_brep::{Brep, FaceId, VertexId};
use scx_num::domain::ParamDomain;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::geom::{BlendFace, FaceRail};

/// The pieces a rail's run is read in for where it passes a crossing one turn on.
const PIECES: u32 = 256;

/// The pieces the turns' common stretch is read in.
const STATIONS: u32 = 32;

/// The halvings that place such a passing: a piece's length down to the last bit.
const HALVINGS: u32 = 52;

/// The face on which the strip between two shared rails laps itself, with the vertex at one of
/// the rails' two crossings, for the first pair of blend faces of `all` that has one.
///
/// Such a pair shares both ends of its rails on one face that closes along `u` or `v`. Where
/// the crossings are more than a turn apart, the strip is held against itself one turn on, over
/// the stretch the two have in common: it laps where they are not apart all along, or not on
/// one side. `within` is the room for what the rails and their crossings are read to: where the
/// two, or the two crossings, are that near, it is not decided, and it counts as lapped.
// perf: PF1992, each pair of rails on one face compared by four end points; the walk along the
// rails only for a pair that shares both ends on a closed face
pub(crate) fn passed(
    body: &Brep,
    all: &[Vec<BlendFace>],
    within: f64,
) -> Option<(FaceId, VertexId)> {
    let faces: Vec<&BlendFace> = all.iter().flatten().collect();
    let mut rails: Vec<(usize, &FaceRail, [Point3; 2])> = Vec::new();
    for (i, f) in faces.iter().enumerate() {
        for r in f.rails.iter().filter(|r| !r.is_pole()) {
            rails.push((i, r, [r.end_point(0), r.end_point(1)]));
        }
    }
    rails.sort_by_key(|(_, r, _)| r.face);
    for (k, (i, a, [a0, a1])) in rails.iter().enumerate() {
        let on_face = rails
            .iter()
            .skip(k + 1)
            .take_while(|(_, b, _)| b.face == a.face);
        for (j, b, [b0, b1]) in on_face {
            let near = |p: &Point3, q: &Point3| p.distance(*q) <= within;
            if i == j || !((near(a0, b0) && near(a1, b1)) || (near(a0, b1) && near(a1, b0))) {
                continue;
            }
            let Some(s) = body.face(a.face).map(scx_brep::Face::surface) else {
                continue;
            };
            let lapped = [ParamAxis::U, ParamAxis::V]
                .into_iter()
                .filter_map(|axis| Some((axis, turn(s, axis, within)?)))
                .any(|(axis, l)| laps([a, b], axis, l, within));
            if lapped {
                let edge = faces.get(*i).and_then(|f| body.edge(f.edge))?;
                return Some((a.face, edge.start().id()));
            }
        }
    }
    None
}

/// The length of `s`'s turn along `axis`, where it closes.
fn turn(s: &Surface, axis: ParamAxis, within: f64) -> Option<f64> {
    let d = s.domain();
    match if axis == ParamAxis::U { d.u } else { d.v } {
        ParamDomain::Periodic { period, .. } => Some(period),
        ParamDomain::Bounded(x) => match s {
            Surface::Nurbs(n) if scx_nurbs_surface::closure::ends_within(n, axis, within) => {
                Some(x.length())
            }
            _ => None,
        },
        _ => None,
    }
}

/// Whether the strip between two rails that share both ends laps itself along `axis`, whose
/// turn is `l` ([`passed`]).
fn laps([a, b]: [&FaceRail; 2], axis: ParamAxis, l: f64, within: f64) -> bool {
    let along = |p: Point2| if axis == ParamAxis::U { p.x } else { p.y };
    let uv = |r: &FaceRail, t: f64| r.on_support.point(t);
    let ends = [a.over.min(), a.over.max()];
    let [w0, w1] = ends.map(|t| along(uv(a, t)));
    // short of a whole turn the two crossings are the nearest the strip comes to itself
    if a.end_point(0).distance(a.end_point(1)) <= within {
        return (w1 - w0).abs() > 0.5 * l;
    }
    if (w1 - w0).abs() < l {
        return false;
    }
    let by = l.copysign(w1 - w0);
    let across = |p: Point2| if axis == ParamAxis::U { p.y } else { p.x };
    // the other face's rail may be read a whole number of turns off this one's, both ways
    let x0 = a.end_point(0);
    let start = [b.over.min(), b.over.max()]
        .into_iter()
        .min_by(|&s, &t| {
            let off = |t: f64| b.curve.point(t).distance(x0);
            off(s).total_cmp(&off(t))
        })
        .unwrap_or_else(|| b.over.min());
    let shift = uv(b, start) - uv(a, a.over.min());
    // the strip at `w`: where its rails pass it, by their place across and in space
    let strip = |w: f64| {
        let on = |r: &FaceRail, more: Vec2| {
            level(r, |t| along(uv(r, t) - more) - w)
                .into_iter()
                .map(|t| (across(uv(r, t) - more), r.curve.point(t)))
                .collect::<Vec<_>>()
        };
        let mut all = on(a, Vec2::new(0.0, 0.0));
        all.extend(on(b, shift));
        all
    };
    // how far the strip one turn on stands from the strip, and to which side: none where they
    // lap or are within `within`
    let stands = |k: u32| {
        let x = f64::from(k) / f64::from(STATIONS);
        let here = strip(w0 + (w1 - by - w0) * x);
        let on = strip(w0 + (w1 - by - w0) * x + by);
        let reach = |s: &[(f64, Point3)]| {
            s.iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), (c, _)| {
                    (lo.min(*c), hi.max(*c))
                })
        };
        if here.is_empty() || on.is_empty() {
            return None;
        }
        let ((l0, h0), (l1, h1)) = (reach(&here), reach(&on));
        let side = if h0 < l1 {
            1.0
        } else if h1 < l0 {
            -1.0
        } else {
            return None;
        };
        let near = here
            .iter()
            .flat_map(|(_, p)| on.iter().map(|(_, q)| p.distance(*q)))
            .fold(f64::INFINITY, f64::min);
        (near > within).then_some(side * near)
    };
    // between two stations they may come nearer by what they do from one to the next: where
    // that leaves less than `within`, they are not told apart
    let read: Vec<Option<f64>> = (0..=STATIONS).map(stands).collect();
    read.windows(2).any(|w| match w {
        [Some(p), Some(q)] => p.abs().min(q.abs()) - (p - q).abs() <= within,
        _ => true,
    })
}

/// The parameters of `r`'s run at which `f` passes zero, read in [`PIECES`] pieces.
fn level(r: &FaceRail, f: impl Fn(f64) -> f64) -> Vec<f64> {
    let (t0, len) = (r.over.min(), r.over.length());
    let at = |k: u32| t0 + len * f64::from(k) / f64::from(PIECES);
    let mut out = Vec::new();
    for k in 0..PIECES {
        let (mut lo, mut hi) = (at(k), at(k + 1));
        let below = f(lo) <= 0.0;
        if below == (f(hi) <= 0.0) {
            continue;
        }
        for _ in 0..HALVINGS {
            let m = 0.5 * (lo + hi);
            if (f(m) <= 0.0) == below {
                lo = m;
            } else {
                hi = m;
            }
        }
        out.push(0.5 * (lo + hi));
    }
    out
}
