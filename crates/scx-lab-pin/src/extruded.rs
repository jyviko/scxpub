// Written for solidcorex. Apache-2.0.
//! The lab's straight extrusions (PF7661, [`scx_lab::extruded`]) on the pin: the outline's
//! curves placed in its frame, the spans of each spline made the one curve they are
//! (`sweep::join_profile_pieces`, as SolidCraft's `extrude_whole_sides` does with the spans it
//! calls one curve), pulled up by `sweep::extrude` without draft, capped. In world coordinates.

use scx_lab::extruded::Outline;
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::sweep::DraftCorner;

/// `o` pulled `height` up on the pin.
///
/// # Errors
///
/// The pin's joining's and extrude's errors.
pub fn make(o: &Outline, height: f64) -> ops::Result<Body> {
    let mut profile = Vec::with_capacity(o.curves.len());
    for c in &o.curves {
        let placed = crate::swept::placed(c.clone(), &o.frame);
        if placed.len() > 1 {
            profile.push(ops::sweep::join_profile_pieces(&placed)?);
        } else {
            profile.extend(placed);
        }
    }
    ops::sweep::extrude(
        &profile,
        o.frame.z().as_vec().to_array(),
        height,
        0.0,
        DraftCorner::Curvature,
        true,
    )
}
