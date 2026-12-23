// Written for solidcorex. Apache-2.0.
//! Turned solids in the case lab (PF7134): a planar profile turned the whole way round an axis
//! it may touch, as SolidCraft's Revolve feature builds it.
//!
//! A script writes `revolved(frame, profile)`: the profile (a [`crate::taper::Profile`]) in the
//! frame's `x, z` half plane, its points `[distance from the axis, height along it]`, turned 360
//! degrees about the frame's `z`. The profile lies at `x >= 0`, touching the axis at most; a
//! side on the axis sweeps no face. The wall's seam lies in the profile's own half plane, so
//! turning the frame's `x` about its `z` turns the seam and nothing else.
//!
//! `turned(shape, point, axis, deg)` is a copy of any shape turned right-handed about the line
//! through `point` along `axis`, as SolidCraft's Move feature copies a body.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `revolved(...)` | `scx_make::revolve`, a full turn (the runs of arcs of one circle joined) | `solidcore_ops::sweep::join_profile_arcs` of the profile's curves placed by the frame, then `sweep::revolve` by a full turn, capped |
//! | `turned(...)` | `Draft::transform` of a copy | `Body::transform` of a copy, the same matrix |

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::Turn;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;

use crate::case::Place;
use crate::run::{NotMade, frame};
use crate::taper::Profile;

/// A profile turned the whole way round (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Revolved {
    /// The frame: the profile in its `x, z` half plane, turned about its `z`.
    pub at: Place,
    /// The profile, `[distance from the axis, height along it]`.
    pub profile: Profile,
}

impl Revolved {
    /// The frame the profile is drawn in: its `x` and `y` are the solid's frame's `x` and `z`,
    /// so the turn is about its `y`. `None` for a degenerate frame.
    #[must_use]
    pub fn frame(&self) -> Option<Frame> {
        let f = frame(&self.at)?;
        Frame::new(f.origin(), -*f.y(), *f.x())
    }
}

/// `r` built on scx. A failure is node `node`'s, by the kernel's name.
///
/// # Errors
///
/// `lab_frame_degenerate`, `lab_profile_degenerate`, and the region's and the revolve's errors.
pub fn build(r: &Revolved, node: usize, cx: &mut Cx<'_>) -> Result<Brep, NotMade> {
    let named = |kind: &str, name: &str| NotMade {
        node,
        kind: kind.to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    };
    let f = r
        .frame()
        .ok_or_else(|| named("refused", "lab_frame_degenerate"))?;
    let segments = r
        .profile
        .segments()
        .ok_or_else(|| named("refused", "lab_profile_degenerate"))?;
    let region = Region::new(segments, Vec::new(), cx.doc.resolution())
        .map_err(|e| named(e.kind().name(), e.name()))?;
    scx_make::revolve(&region, &f, Turn::Full, cx)
        .map(|m| m.body)
        .map_err(|e| named(e.kind().name(), e.name()))
}

/// A copy of a shape turned about a line (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Turned {
    /// The shape's node.
    pub body: usize,
    /// A point of the line.
    pub point: [f64; 3],
    /// The line's direction.
    pub axis: [f64; 3],
    /// The angle, degrees, right-handed about the axis.
    pub angle: f64,
}

impl Turned {
    /// The turn as a map. `None` for an axis with no direction.
    #[must_use]
    pub fn map(&self) -> Option<Affine> {
        let ([px, py, pz], [x, y, z]) = (self.point, self.axis);
        Affine::rotation(
            Point3::new(px, py, pz),
            Vec3::new(x, y, z),
            self.angle.to_radians(),
        )
        .ok()
    }
}

/// `body` turned by `t` on scx, every id kept. A failure is node `node`'s.
///
/// # Errors
///
/// `lab_turn_degenerate` for an axis with no direction, `lab_turn_refused` where the kernel
/// refuses the move.
pub fn turned(body: &Brep, t: &Turned, node: usize, cx: &Cx<'_>) -> Result<Brep, NotMade> {
    let refused = |name: &str| NotMade {
        node,
        kind: "refused".to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    };
    let map = t.map().ok_or_else(|| refused("lab_turn_degenerate"))?;
    let mut draft = body.edit();
    draft
        .transform(&map, cx.doc)
        .map_err(|_| refused("lab_turn_refused"))?;
    draft
        .finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|_| refused("lab_turn_refused"))
}
