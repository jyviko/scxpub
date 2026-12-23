// Written for solidcorex. Apache-2.0.
//! Moving a flat on a round bar. Its two end chords can disappear
//! together, or one at a time. After the first loss the wall meets the
//! flat along an elliptic arc. Moving back can grow the chord again.

use super::{Brep, FaceId, FaceSide, Surface};
use crate::thin::outward_plane;
use scx_brep::op::{Removal, Removed};
use scx_num::vector3d::{Point3, Vec3};

pub(super) enum Event {
    /// No chord is left. Where the plane still cuts the wall, by no more
    /// than the resolution anywhere, the segment it leaves out.
    Gone(Option<Removed>),
    Shorten,
    Extend,
}

const EPS: f64 = 64. * f64::EPSILON;

/// Read only a single trimmed outer cylinder with two square ends.
/// At a cap centre x the last point in direction n is at signed height
/// (x-p).n + r |axis x n|. Between the caps this bound is affine.
pub(super) fn event(
    b: &Brep,
    id: FaceId,
    p: Point3,
    n: Vec3,
    d: f64,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Event> {
    let face = b.face(id)?;
    if face.loops().len() != 1 || b.lumps().take(2).count() != 1 {
        return None;
    }
    let mut cylinder = None;
    let mut ends = Vec::new();
    for u in face.uses() {
        tick()?;
        let edge = u.edge();
        if edge.fins().len() != 2 {
            return None;
        }
        let g = b.face(edge.fins().find(|f| f.face != id)?.face)?;
        match g.surface() {
            Surface::Cylinder(c) => cylinder = Some(c),
            Surface::Plane(_) if ends.len() < 2 => ends.push(g.id()),
            _ => return None,
        }
    }
    let c = cylinder?;
    let axis = c.frame().z().as_vec();
    let r = c.radius().mm();
    let o = c.frame().origin();
    let zone = b.resolution().zone().mm();
    let span = r * axis.cross(n).length();
    if ends.is_empty() || span <= zone {
        return None;
    }
    let mut caps = [None; 2];
    for g in b.faces() {
        tick()?;
        match g.surface() {
            Surface::Cylinder(s)
                if s.frame() == c.frame()
                    && s.radius() == c.radius()
                    && g.shell(FaceSide::Front).region().is_solid() != (s.sense().sign() > 0.)
                    && g.shell(FaceSide::Back).region().is_solid() == (s.sense().sign() > 0.) => {}
            Surface::Plane(_) if g.loops().len() == 1 => {
                let (q, m) = outward_plane(g)?;
                if m.cross(axis).length() <= EPS {
                    let x = o + axis * ((q - o).dot(m) / axis.dot(m));
                    let end = caps.get_mut(usize::from(m.dot(axis) > 0.))?;
                    if end.replace((g.id(), x)).is_some() {
                        return None;
                    }
                } else if ends.contains(&g.id()) {
                    return None;
                }
            }
            _ => return None,
        }
    }
    let [Some(a), Some(z)] = caps else {
        return None;
    };
    // The height of the segment left at the higher end.
    let mut left = f64::NEG_INFINITY;
    // The resolution, with the roundoff of a height read as a difference
    // of coordinates: a move by all but one resolution lands on it.
    let far = [p, a.1, z.1].map(|x| x.to_vec().length());
    let round = EPS * (r + far.into_iter().fold(0., f64::max));
    let near = zone + round;
    let mut change = false;
    for (cap, x) in [a, z] {
        let h = (x - p).dot(n) + span;
        if !h.is_finite() || h - d.min(0.) >= span {
            return None;
        }
        left = left.max(h - d);
        // Beside the rim, on either side, the local edit reads a chord and
        // a wall edge as one and its loop crosses itself. The section
        // reads the plane asked for there, so the choice moves no geometry.
        // Half the resolution: a whole one off the rim the local edit holds,
        // and an edge the section joins would lie at the full allowance.
        change |= if d > 0. {
            ends.contains(&cap) && h - d <= 0.5 * zone
        } else {
            !ends.contains(&cap) && h - d >= -0.5 * zone
        };
    }
    // Gone at both ends within the resolution is an event wherever the
    // chord that goes last still stands.
    let gone = d > 0. && left <= near;
    if !change && !gone {
        return None;
    }
    // Other flats must miss the entire swept segment. A point cut
    // by both planes would exceed the disk's support in their summed
    // direction. Prove separation at both ends for the deeper cut.
    for g in b.faces() {
        tick()?;
        if [id, a.0, z.0].contains(&g.id()) {
            continue;
        }
        if let Some((q, m)) = outward_plane(g) {
            let reach = r * axis.cross(n + m).length();
            for x in [a.1, z.1] {
                let gap = (p - x).dot(n) + d.min(0.) + (q - x).dot(m) - reach;
                if !gap.is_finite() || gap <= zone {
                    return None;
                }
            }
        }
    }
    Some(if d < 0. {
        Event::Extend
    } else if gone {
        // Permit roundoff in the cap support comparison. A segment above
        // it is material the result adds: its record says so.
        Event::Gone((left > round.min(zone * 1e-6)).then(|| {
            // Its depth in the disk, and the chord there: the segment lies
            // in their rectangle at every station.
            let tilt = axis.cross(n).length();
            let depth = left / tilt;
            let chord = 2. * (depth * (2. * r - depth)).sqrt();
            let length = (z.1 - a.1).length();
            Removed {
                how: Removal::Closed,
                area: chord * length / tilt,
                bound: chord * depth * length,
            }
        }))
    } else {
        Event::Shorten
    })
}
