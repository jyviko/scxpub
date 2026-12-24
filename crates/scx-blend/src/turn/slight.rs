// Written for solidcorex. Apache-2.0.
//! The rib of two rounds at a slight turn just where their common support bends (row `PF7802`).
//!
//! | Rust          | Pin                                                                      |
//! |---------------|--------------------------------------------------------------------------|
//! | [`mitre`]     | `fillet_geom/p3.rs` `line_on_both_fillets`, `line_on_one_fillet` (#37495) |
//! | the two fits  | `blend_corner/proved_trim.rs` `lifted_trim`, `proved_trim_gap`           |
//!
//! A flat top runs on into a round, and the wall below turns by a fraction of a degree at the
//! same place. The two rounds are tangent to the support, and so to each other, where their rib
//! starts on it. As the support bends there, two curves of the rounds' intersection cross at
//! that point, the rib and one that leaves along the support, and the rounds part so slowly
//! beside the rib that no trace holds to it. The rib is drawn on one round between its two ends
//! and proved within the tolerance on both.
//!
//! Differences from the pin. It tries this after its trace has failed; here the faces decide it
//! ([`applies`]) and nothing is tried before or after. It joins the ends by a straight trim on
//! the round; here the round is cut by the plane through both ends that holds the support's
//! normal, which is the mitre of two rounds along straight edges on a plane, and a circle or an
//! ellipse on a cylinder.

use scx_brep::Brep;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_num::{Accuracy, Resolution};
use scx_nurbs::Approach;
use scx_surface::{
    CurveKind, PcurveAim, PcurveError, PcurveFit, PcurveFitError, Plane, Surface, SurfaceKind,
    fit_pcurve,
};

use super::{
    Mitre, Nets, Retried, corner_tol, crossing, curve_foot, on_one, rail_foot, side_cut,
    touches_support,
};
use crate::BlendFace;
use crate::corner::CornerError;

/// Whether the turn of `n` is [`mitre`]'s, read off the faces: two rounds of one radius `r`,
/// their shared rails on the two sides of a split of the support where it changes surface, at
/// a turn `a` so slight that the rails reach the split closer than the pin's corner tolerance
/// ([`corner_tol`]): `r (1 / cos a - 1)` apart at most. Two rounds on one surface, split or not,
/// have one intersection curve there, and at a greater turn the rounds part fast enough for
/// the trace.
pub(super) fn applies(
    n: &Nets<'_>,
    [fa, fb]: [&BlendFace; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    let [[a0, _], [b0, _]] = n.rails;
    if a0.face == b0.face
        || on_one(n.body, a0.face, b0.face)
        || !(touches_support(fa) && touches_support(fb))
    {
        return Ok(false);
    }
    let Some(r) = n.radius else {
        return Ok(false);
    };
    let mut along = Vec::with_capacity(2);
    for rail in [a0, b0] {
        let (t, _) = rail_foot(rail, n.x, budget, stop)?;
        along.push(rail.curve.jet::<1>(t, Approach::Above).d[0].normalized());
    }
    let [Some(u), Some(w)] = along[..] else {
        return Ok(false);
    };
    let cos = u.dot(*w).abs();
    Ok(r * (1.0 - cos) <= corner_tol(n.body, n.edges) * cos)
}

/// The rib of a turn [`applies`] takes, from the shared rails' crossing to the side point:
/// the cut of one round, the analytic one where there is one, by the plane through both ends
/// along the support's normal, its pcurves on both rounds within the pin's corner tolerance
/// ([`corner_tol`]), proved span by span; how far it stands off them past the zone is recorded.
///
/// # Errors
///
/// [`CornerError::Apart`] where the shared rails do not cross within the pin's corner
/// tolerance; [`CornerError::Shape`] where the plane does not cut the round between the ends;
/// [`CornerError::Pcurve`] where the cut is not proved on both; [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
pub(super) fn mitre(
    n: &Nets<'_>,
    faces: [&BlendFace; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Mitre>, CornerError> {
    let [[a0, a1], [b0, b1]] = n.rails;
    let (c, gap) = crossing(a0, b0, n.x, budget, stop)?;
    let within = reach.max(corner_tol(n.body, n.edges));
    if !(gap <= within) {
        return Err(CornerError::Apart { gap });
    }
    // the rib ends on the first round's rail, as the traced mitre's does: where the rails stand
    // apart, that round and the support beside the split touch there and nowhere near it
    let (ta, _) = rail_foot(a0, c, budget, stop)?;
    let c = a0.curve.point(ta);
    let plane = cutting_plane(n, c, budget, stop)?;
    let (cut, owed) = cut(n, faces, &plane, [n.x, c], reach, res, budget, stop)?;
    let (tx, dx) = curve_foot(&cut, n.x, budget, stop)?;
    let (tc, dc) = curve_foot(&cut, c, budget, stop)?;
    if !(dx <= within && dc <= within) {
        return Err(CornerError::Apart { gap: dx.max(dc) });
    }
    let over = shorter(&cut, tx, tc).ok_or(CornerError::Shape)?;
    // the pin proves the line within its corner tolerance: here within the approximation
    // tolerance, or as far as the rails stand apart where that is more; a bound past the zone
    // is recorded
    let aim = PcurveAim::within(res.approx().mm().max(gap));
    let on = |s: &Surface, budget: &mut Budget| match fit_pcurve(
        &cut, s, over, aim, res, budget, stop,
    ) {
        Ok(PcurveFit::Exact(on)) => Ok((on, 0.0)),
        Ok(PcurveFit::Fitted(f)) => Ok((f.curve(), f.bound)),
        Err(PcurveFitError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Pcurve(PcurveError::NoClosedForm {
            curve: CurveKind::of(&cut),
            surface: SurfaceKind::of(s),
        })),
    };
    let ((on_a, off_a), (on_b, off_b)) = (on(n.s[0], budget)?, on(n.s[1], budget)?);
    let off = off_a.max(off_b);
    let mut foot = |rail, p| rail_foot(rail, p, budget, stop).map(|(t, _)| t);
    let ts = [
        [foot(a0, c)?, foot(a1, n.x)?],
        [foot(b0, c)?, foot(b1, n.x)?],
    ];
    Ok(Retried {
        value: Mitre {
            curve: cut,
            over,
            on: [on_a, on_b],
            ts,
            sampled: None,
            stands: (off > res.zone().mm()).then(|| Length::from_mm(off)),
        },
        retried: owed,
    })
}

/// The plane through the shared rails' crossing `c` and the side point that holds the
/// support's normal at `c`.
fn cutting_plane(
    n: &Nets<'_>,
    c: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plane, CornerError> {
    let support: &Brep = n.body;
    let s = support
        .face(n.rails[0][0].face)
        .ok_or(CornerError::Faces)?
        .surface();
    let at = crate::foot::on_surface(s.invert(c, None, None, budget, stop))?
        .ok_or(CornerError::Shape)?
        .into_foot()
        .at;
    let up = s
        .normal(at, [Approach::Above; 2])
        .ok_or(CornerError::Shape)?;
    let across = up.cross(n.x - c);
    Frame::new(c, across, *up)
        .map(Plane::new)
        .ok_or(CornerError::Shape)
}

/// The cut of one of the two rounds by `plane` through `ends`, and what the intersector owes
/// for it: an analytic round's in closed form, else the first net's, certified.
#[allow(clippy::too_many_arguments)]
fn cut(
    n: &Nets<'_>,
    faces: [&BlendFace; 2],
    plane: &Plane,
    ends: [Point3; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Curve, Option<scx_num::Owed>), CornerError> {
    let tol = res.approx();
    if let Some(round) = faces.into_iter().find_map(|f| f.exact.as_ref()) {
        return side_cut(round, plane, ends[0], tol.mm())
            .map(|c| (c, None))
            .ok_or(CornerError::Shape);
    }
    let size = 4.0 * (ends[1] - ends[0]).length();
    let span = Extent1d::new(-size, size).ok_or(CornerError::Shape)?;
    let traced = scx_ssi::general::intersect(
        n.s[0],
        &n.d[0],
        &Surface::Plane(*plane),
        &scx_num::extent2d::Extent2d::from_intervals(span, span),
        [Accuracy::ZERO; 2],
        res,
        tol,
        budget,
        stop,
    )
    .map_err(|cause| match cause {
        scx_ssi::SsiError::Budget(x) => CornerError::Exhausted(x),
        scx_ssi::SsiError::Stopped => CornerError::Stopped,
        cause => CornerError::Trace(cause),
    })?;
    for branch in traced.branches {
        let curve = Curve::Nurbs(branch.curve);
        let mut near = true;
        for p in ends {
            near &= curve_foot(&curve, p, budget, stop)?.1 <= reach;
        }
        if near {
            return Ok((curve, traced.owed));
        }
    }
    Err(CornerError::Trace(scx_ssi::SsiError::Untraced { at: n.x }))
}

/// The arc of `curve` between `s` and `t`; the shorter of the two of a closed one.
fn shorter(curve: &Curve, s: f64, t: f64) -> Option<Extent1d> {
    let (from, to) = match curve.domain().period() {
        Some(p) => {
            let ahead = (t - s).rem_euclid(p);
            if ahead <= 0.5 * p {
                (s, s + ahead)
            } else {
                (t, t + (p - ahead))
            }
        }
        None => (s.min(t), s.max(t)),
    };
    Extent1d::new(from, to).filter(|o| o.length() > 0.0)
}
