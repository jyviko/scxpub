// Written for solidcorex. Apache-2.0.
//! Moving a flat on a round bar. Its two end chords can disappear
//! together, or one at a time. After the first loss the wall meets the
//! flat along an elliptic arc. Moving back can grow the chord again.

use super::{Brep, FaceId, FaceSide, Surface};
use crate::thin::outward_plane;
use scx_brep::op::{Removal, Removed};
use scx_num::interval::Ivl;
use support::{Side, Wall};

mod support;

pub(super) enum Event {
    /// No chord is left. Unless the plane is known to miss the wall, the
    /// segment it still cuts, no higher than the resolution anywhere.
    Gone(Option<Removed>),
    Shorten,
    Extend,
}

const EPS: f64 = 64. * f64::EPSILON;

/// Read only a single trimmed outer cylinder with two square ends.
/// At a cap centre x the last point in direction n is at signed height
/// (x-p).n + r |axis x n|. Between the caps this bound is affine.
/// The flat moves by d from the plane `from` to the plane `to`, and what
/// it leaves is read off `to` as stored.
pub(super) fn event(
    b: &Brep,
    id: FaceId,
    from: Side,
    to: Side,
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
    let wall = Wall::new(c.frame(), c.radius().mm());
    let zone = b.resolution().zone().mm();
    if ends.is_empty() || c.radius().mm() * axis.cross(from.1).length() <= zone {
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
                    let end = caps.get_mut(usize::from(m.dot(axis) > 0.))?;
                    if end.replace((g.id(), (q, m))).is_some() {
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
    // perf: the enclosures cost every move of a flat on a bar about
    // 49,000 instructions, 1.2% of a plain move.
    let mut left = Ivl::from(f64::NEG_INFINITY);
    let deep = if d < 0. { to } else { from };
    let mut change = false;
    for (cap, end) in [a, z] {
        // The deeper cut stays short of the axis.
        let [most, rim] = wall.height(end, deep);
        let [h, _] = wall.height(end, to);
        if !most.is_finite() || !h.is_finite() || most.hi >= rim.lo {
            return None;
        }
        left = Ivl::new(left.lo.max(h.lo), left.hi.max(h.hi));
        // Beside the rim, on either side, the local edit reads a chord and
        // a wall edge as one and its loop crosses itself. The section
        // reads the plane asked for there, so the choice moves no geometry.
        // Half the resolution: a whole one off the rim the local edit holds,
        // and an edge the section joins would lie at the full allowance.
        change |= if d > 0. {
            ends.contains(&cap) && h.mid() <= 0.5 * zone
        } else {
            !ends.contains(&cap) && h.mid() >= -0.5 * zone
        };
    }
    // Gone at both ends within the resolution is an event wherever the
    // chord that goes last still stands. All of the enclosure is within
    // it: where the rounding reaches past, the flat stays.
    let gone = d > 0. && left.hi <= zone;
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
        if let Some(other) = outward_plane(g)
            && ![a.1, z.1]
                .into_iter()
                .all(|end| wall.apart(end, deep, other, zone))
        {
            return None;
        }
    }
    Some(if d < 0. {
        Event::Extend
    } else if gone {
        // Silent only where the plane is known to touch the wall or miss
        // it. Anything else is material the result adds, or may add: its
        // record says so, from above.
        Event::Gone((left.hi > 0.).then(|| {
            let [area, bound] = wall.segment(left, to.1, [a.1, z.1]);
            Removed {
                how: Removal::Closed,
                area,
                bound,
            }
        }))
    } else {
        Event::Shorten
    })
}
