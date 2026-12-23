//! Row `PF1992`: a rail held into a vanishing end that runs along its closed face's own seam
//! from there, and leaves it further on.
//!
//! Such a rail lies on the seam up to one station and then turns off to one side. The rail is
//! fitted, and where it turns off, its fit may swing past the seam to the other side first. Up
//! to the reach of the two edges that is a contact. Further, the rail crosses the seam, and as
//! the seam's piece is not ended where the rail leaves it (row `PF7394`), the face's boundary
//! would cross itself. It is read off the rails, before any face goes into the body.

use scx_brep::{Brep, Edge, FaceId, VertexId};
use scx_num::domain::ParamDomain;
use scx_num::vector2d::Point2;
use scx_surface::Surface;

use crate::geom::{BlendFace, FaceRail};

/// The stations a rail is read at on its way from the end to where it has left the seam, and
/// again over that stretch alone.
const STATIONS: u32 = 2048;

/// How many times `reach` off the seam a rail has left it.
const LEFT: f64 = 8.0;

/// The face whose seam a rail of `all` crosses where it leaves it, with the vertex the rail
/// runs along the seam from. `zone` is what an edge with no larger bound of its own is read to.
// perf: PF1992, four points a rail end; the walk only along a rail that starts at a vertex its
// own closed face's seam goes through
pub(crate) fn crossed(
    body: &Brep,
    all: &[Vec<BlendFace>],
    zone: f64,
) -> Option<(FaceId, VertexId)> {
    for f in all.iter().flatten() {
        for r in f.rails.iter().filter(|r| !r.is_pole()) {
            // the rail's own reach and the seam's
            let reach = r.bound.unwrap_or(0.0).max(zone) + zone;
            for k in [0, 1] {
                let Some(v) = seam_vertex(body, f, r, k, reach) else {
                    continue;
                };
                let surface = body.face(r.face).map(scx_brep::Face::surface)?;
                if swings(surface, r, k, reach) {
                    return Some((r.face, v));
                }
            }
        }
    }
    None
}

/// The vertex rail `r` of `f` stands at at its end `k`, where its face's own seam goes through
/// it.
fn seam_vertex(body: &Brep, f: &BlendFace, r: &FaceRail, k: usize, reach: f64) -> Option<VertexId> {
    let end = r.end_point(k);
    let edge = body.edge(f.sole())?;
    let v = [edge.start(), edge.end()]
        .into_iter()
        .find(|v| v.point().distance(end) <= reach)?;
    let seam = |e: Edge<'_>| e.fins().count() == 2 && e.fins().all(|x| x.face == r.face);
    v.edges().any(seam).then_some(v.id())
}

/// Whether `r`, on the seam of `s` at its end `k`, stands over `reach` to one side of it before
/// it leaves it to the other.
fn swings(s: &Surface, r: &FaceRail, k: usize, reach: f64) -> bool {
    let d = s.domain();
    let closes = |d: &ParamDomain| matches!(d, ParamDomain::Periodic { .. });
    let (from, to) = if k == 0 {
        (r.over.min(), r.over.max())
    } else {
        (r.over.max(), r.over.min())
    };
    let start = r.on_support.point(from);
    // a seam is the line of the closed parameter's value at the end
    let off = |t: f64, u: bool| {
        let p = r.on_support.point(t);
        let (on, by) = if u {
            (Point2::new(start.x, p.y), p.x - start.x)
        } else {
            (Point2::new(p.x, start.y), p.y - start.y)
        };
        s.point(on).distance(s.point(p)).copysign(by)
    };
    let station = |end: f64, i: u32| from + (end - from) * f64::from(i) / f64::from(STATIONS);
    [(closes(&d.u), true), (closes(&d.v), false)]
        .into_iter()
        .filter_map(|(closed, u)| closed.then_some(u))
        .any(|u| {
            let left = (1..=STATIONS)
                .map(|i| station(to, i))
                .find(|&t| off(t, u).abs() > LEFT * reach);
            left.is_some_and(|left| {
                let side = off(left, u).signum();
                (1..STATIONS).any(|i| off(station(left, i), u) * side < -reach)
            })
        })
}
