// Written for solidcorex. Apache-2.0.
//! The collapsed directions of any surface at a parameter point (PT64b): one pole test for
//! every kind, in place of the sampled tests on partials and on control points that callers
//! kept (research 88, `PT64b` as built).
//!
//! | kind | the iso-line along `u` (around the axis) | along `v` |
//! |---|---|---|
//! | plane | never a point | never |
//! | cylinder, cone, sphere, torus | at the kind's pole `v` ([`Sphere::poles`], [`Cone::pole`], [`Torus::pole`]) exactly, or a circle about the axis whose diameter is at most `reach` | the sphere's meridian or the torus's tube when its diameter is at most `reach`; a cylinder's or cone's line never |
//! | NURBS | [`NurbsSurface::collapse_near`]: [`NurbsSurface::collapse`] (certified on the control points), a point a little past the knot range asked at the range with the reach less a certified bound on the move (the pin's `SurfaceEval::pole_within`) | the same |
//! | procedural | not a point where two points of the definition on the line stand farther apart than `reach`; one where its net's [`NurbsSurface::collapse`] holds at `reach` less twice the net's proved bound; else not decided ([`CollapseCause::NotCertified`]), and never a collapse on a net's estimate (row PF7071) | the same |
//!
//! [`NurbsSurface::collapse_near`]: scx_nurbs_surface::NurbsSurface::collapse_near
//!
//! The analytic poles are decided on the pole's `v` (exact) and otherwise on the circle's
//! computed radius; a radius within its rounding of `reach / 2` may go either way, which only
//! a caller asking at exactly that reach sees.

use scx_num::interval::{round_down, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{Collapse, CollapseCause, NurbsSurface, ParamAxis};

use crate::error::SurfaceError;
use crate::{Procedural, Result, Surface};

impl Surface {
    /// The directions the surface is collapsed along at `uv`: the iso-lines through `uv` that
    /// are one point, or lie within `reach` of one (their diameter at most `reach`; 0 asks
    /// for an exact pole). See the module for each kind.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Collapse`] for a `uv` or `reach` that is not finite or a negative
    /// `reach`; [`SurfaceError::Nurbs`] from [`NurbsSurface::collapse_near`] (a `uv` past the
    /// knots' box by a shift not under `reach`, `CollapseCause::OffRange`; a line point that
    /// overflows); [`CollapseCause::NotCertified`] for a procedural surface where neither answer
    /// is proved ([`Surface::may_collapse`]); [`SurfaceError::OutsideDomain`] for a procedural surface's `uv` past its
    /// net's knots.
    ///
    /// [`NurbsSurface::collapse_near`]: scx_nurbs_surface::NurbsSurface::collapse_near
    pub fn collapse(&self, uv: Point2, reach: f64) -> Result<Collapse> {
        if !(reach.is_finite() && reach >= 0.0) {
            return Err(SurfaceError::Collapse(CollapseCause::Reach { reach }));
        }
        for (axis, t) in [(ParamAxis::U, uv.x), (ParamAxis::V, uv.y)] {
            if !t.is_finite() {
                return Err(SurfaceError::Collapse(CollapseCause::ParameterNotFinite {
                    axis,
                }));
            }
        }
        let around = |o: Point3, z: scx_num::vector3d::UnitVec3, pole_v: Option<f64>| {
            let d = self.point(uv) - o;
            let radial = d - z.as_vec() * d.dot(z.as_vec());
            pole_v == Some(uv.y) || 2.0 * radial.length() <= reach
        };
        Ok(match self {
            Self::Plane(_) => Collapse::Neither,
            Self::Cylinder(c) => {
                Collapse::of(around(c.frame().origin(), c.frame().z(), None), false)
            }
            Self::Cone(c) => Collapse::of(
                around(c.frame().origin(), c.frame().z(), Some(c.pole().v)),
                false,
            ),
            Self::Sphere(s) => {
                let [lo, hi] = s.poles();
                let u = around(s.frame().origin(), s.frame().z(), Some(lo.v))
                    || around(s.frame().origin(), s.frame().z(), Some(hi.v));
                Collapse::of(u, 2.0 * s.radius().mm() <= reach)
            }
            Self::Torus(t) => Collapse::of(
                around(t.frame().origin(), t.frame().z(), t.pole().map(|p| p.v)),
                2.0 * t.minor().mm() <= reach,
            ),
            Self::Nurbs(n) => n
                .collapse_near([uv.x, uv.y], reach)
                .map_err(SurfaceError::Nurbs)?,
            Self::Procedural(p) => {
                let at = scx_num::extent2d::Extent2d::from_bounds(uv.x, uv.y, uv.x, uv.y);
                let Some((net, bound)) = at.as_ref().and_then(|b| p.net_over(b)) else {
                    let d = p.net().domain();
                    return Err(SurfaceError::OutsideDomain {
                        axis: ParamAxis::U,
                        min: d.x_min(),
                        max: d.x_max(),
                    });
                };
                net_collapse(p, net, bound, uv, reach)?
            }
        })
    }

    /// Whether the surface may be collapsed at `uv`: [`Surface::collapse`] is not
    /// [`Collapse::Neither`], or neither answer is proved. For a caller that divides by the
    /// partials' cross product or leaves such a place out.
    ///
    /// # Errors
    ///
    /// As [`Surface::collapse`], but for an undecided one.
    pub fn may_collapse(&self, uv: Point2, reach: f64) -> Result<bool> {
        match self.collapse(uv, reach) {
            Ok(c) => Ok(c != Collapse::Neither),
            Err(SurfaceError::Collapse(CollapseCause::NotCertified { .. })) => Ok(true),
            Err(e) => Err(e),
        }
    }
}

/// [`Surface::collapse`] for a procedural surface over its net, whose points lie within `bound`
/// of its own at the same parameters, by a proof or by an estimate
/// ([`Procedural::pad_is_estimate`]). The diameters of the two iso-lines differ by at most
/// twice that, so the net proves a collapse only with that much to spare, and an estimate proves
/// none. That there is none, two points of the definition itself show.
fn net_collapse(
    p: &Procedural,
    net: &NurbsSurface<3>,
    bound: f64,
    uv: Point2,
    reach: f64,
) -> Result<Collapse> {
    let on_net = |reach: f64| {
        net.collapse([uv.x, uv.y], reach)
            .map_err(SurfaceError::Nurbs)
    };
    let estimated = p.pad_is_estimate();
    if !estimated && bound <= 0.0 {
        return on_net(reach);
    }
    let left = round_down(reach - round_up(2.0 * bound));
    let proved = if !estimated && left >= 0.0 {
        on_net(left)?
    } else {
        Collapse::Neither
    };
    let over = net.domain();
    let here = p.point(uv);
    let mut along = [false; 2];
    for (yes, axis) in along.iter_mut().zip([ParamAxis::U, ParamAxis::V]) {
        if proved.along(axis) {
            *yes = true;
            continue;
        }
        let parts = (0..=LINE).any(|i| {
            let t = f64::from(i) / f64::from(LINE);
            let q = p.point(match axis {
                ParamAxis::U => Point2::new(over.x_interval().evaluate(t), uv.y),
                ParamAxis::V => Point2::new(uv.x, over.y_interval().evaluate(t)),
            });
            // past the rounding of the two points
            let far = here.to_vec().length().max(q.to_vec().length());
            here.distance(q) > reach + ROUNDING * far
        });
        if !parts {
            return Err(SurfaceError::Collapse(CollapseCause::NotCertified {
                axis,
                uv: [uv.x, uv.y],
            }));
        }
    }
    let [u, v] = along;
    Ok(Collapse::of(u, v))
}

/// The parts of the net's range an iso-line's points are read at: an odd count, so a line that
/// closes on itself is met off its half period too.
const LINE: u32 = 7;

/// The relative rounding allowed a point of the definition evaluated in `f64`.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

#[cfg(test)]
mod tests;
