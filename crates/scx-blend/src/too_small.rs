// Written for solidcorex. Apache-2.0.
//! A round too small to change the part or to build (the pin's `round_too_small` and
//! `refuse_rounds_too_small`, `blend_refusal.rs` and `edge_refusals.rs`), refused before
//! the blend is planned, with the least radius that is neither.
//!
//! Across an edge whose faces' normals turn by `turn`, a round of radius `r` lies
//! `r (sec(turn / 2) - 1)` inside the sharp edge at its middle, the farthest it moves the
//! part; below the edge's accuracy (at least the body's zone) the round is the edge itself
//! to the model's accuracy. Its width across the faces, the chord `2 r sin(turn / 2)`
//! between its rails, must be at least [`SUPPORTED_ZONES`] zones, raised by one part in a
//! million. The normals face out of the material. `turn` is the least at the pin's stations
//! along the edge (those of its tangency test), where the round is narrowest; how far it
//! reaches is taken at the greatest turn (the pin's #31046). An edge whose faces turn by no more than [`TANGENT`] there is left to the blend,
//! as is one the edge reading does not read.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::units::Length;
use scx_surface::blend::Section;

use crate::insert::InsertError;
use crate::{BlendAsk, Size, TraceError};

/// The fractions of an edge's interval where the turn is read: the pin's `STATIONS`, its
/// kernel's tangency test of an edge.
const STATIONS: [f64; 5] = [0.34, 0.78, 0.55, 0.12, 0.93];

/// The narrowest chord a round builds, in zones: the pin's `SUPPORTED_TOLERANCES`.
const SUPPORTED_ZONES: f64 = 8.0;

/// The first of `setbacks` below the smallest size a round builds on a body of resolution
/// `zone` (mm): [`SUPPORTED_ZONES`] zones, lowered by [`EFF_ZERO_SQRT`] of it; NaN is below
/// too (the pin's `setback_below_resolution` over `is_radius_supported`, #21004). A setback is
/// how far a rail lies back from the edge along its face, given as a distance or computed
/// from an angle or a chord; one that small puts the rail on the edge within the zone, a
/// sliver.
#[must_use]
pub(crate) fn setback_below_resolution(setbacks: [f64; 2], zone: f64) -> Option<f64> {
    setbacks.into_iter().find(|&s| !radius_supported(s, zone))
}

/// Whether `size` (mm) is at least the smallest a round builds on a body of resolution `zone`
/// (mm): [`SUPPORTED_ZONES`] zones, lowered by [`EFF_ZERO_SQRT`] of it; NaN is not (the pin's
/// `is_radius_supported`). An inward shell reads its inside rounds against it (the pin's
/// `sharpen_inside_rounds`, #33441).
#[must_use]
pub fn radius_supported(size: f64, zone: f64) -> bool {
    size >= SUPPORTED_ZONES * zone * (1.0 - EFF_ZERO_SQRT)
}

/// Faces that turn by no more than this (radians) are tangent: the pin's
/// `90 - CREASE_ANGLE` degrees, its blend's tangency angle.
const TANGENT: f64 = (90.0 - 89.5) * core::f64::consts::PI / 180.0;

/// The first constant circular round of `asks` too small to change the part or to build,
/// refused as [`InsertError::TooSmall`] with the least radius that is neither; `None` where
/// every one changes the part and builds.
///
/// # Errors
///
/// [`InsertError::Exhausted`] or [`InsertError::Stopped`] from the readings.
pub(crate) fn rounds_too_small(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<InsertError>, InsertError> {
    for ask in asks {
        let Size::Radius(r) = ask.size else {
            continue;
        };
        let radius = r.mm();
        if ask.section != Section::Circle || !(radius.is_finite() && radius > 0.0) {
            continue;
        }
        for &e in &ask.edges {
            if let Some(fits) = smallest_radius(body, e, radius, budget, stop)? {
                return Ok(Some(InsertError::TooSmall { edge: e, fits }));
            }
        }
    }
    Ok(None)
}

/// The least radius a constant circular round of `radius` on `e` changes the part and builds
/// at, where `radius` is below it; `None` where it is not, or the edge is left to the blend.
/// It is the floor [`crate::blend`] refuses under as [`InsertError::TooSmall`] (module docs),
/// read for a caller that decides before it asks: an offset's picked round whose new radius is
/// below it is gone, its edge left sharp.
///
/// **Cost.** Five readings of the edge's faces' normals.
///
/// # Errors
///
/// [`InsertError::Exhausted`] or [`InsertError::Stopped`] from the readings.
pub fn least_round(
    body: &Brep,
    e: EdgeId,
    radius: Length,
    cx: &Cx<'_>,
) -> Result<Option<Length>, InsertError> {
    Ok(smallest_radius(body, e, radius.mm(), &mut cx.budget(), cx.stop)?.map(Length::from_mm))
}

/// The least radius a round of `radius` on `e` changes the part and builds at, where
/// `radius` is below it; `None` where it is not, or the edge is left to the blend.
fn smallest_radius(
    body: &Brep,
    e: EdgeId,
    radius: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let quiet = |r: TraceError| match r {
        TraceError::Exhausted(x) => Err(InsertError::Exhausted(x)),
        TraceError::Stopped => Err(InsertError::Stopped),
        _ => Ok(None),
    };
    let Some(edge) = body.edge(e) else {
        return Ok(None);
    };
    let [a, b] = match crate::chain::curve_of(body, e) {
        Ok((_, ends)) => ends,
        Err(r) => return quiet(r),
    };
    let (mut turn, mut widest) = (core::f64::consts::PI, 0.0_f64);
    for s in STATIONS {
        let reading = match crate::chain::read(body, e, a + s * (b - a), budget, stop) {
            Ok(r) => r,
            Err(r) => return quiet(r),
        };
        // the faces' outward normals, as the pin's `face_normal`: a face whose front side is
        // the material faces out against its surface's natural normal (a knife edge where a
        // plane meets a hollow cylinder tangentially turns by pi, not 0)
        let (Some(n0), Some(n1)) = (
            crate::chain::outward(body, reading.faces[0], reading.n[0]),
            crate::chain::outward(body, reading.faces[1], reading.n[1]),
        ) else {
            return Ok(None);
        };
        let here =
            scx_num::fmath::acos((n0.dot(n1) / (n0.length() * n1.length())).clamp(-1.0, 1.0));
        if here < turn {
            turn = here;
        }
        widest = widest.max(here);
    }
    // how far the round reaches, at the widest turn (the pin's #31046): a round changes the
    // part wherever it stands past the tolerance, so on an edge whose crease fades to tangent
    // it is not refused for lying on the edge where the crease fades
    let reach = 1.0 / scx_num::fmath::cos(0.5 * widest.max(turn)) - 1.0;
    if turn <= TANGENT || !(reach.is_finite() && reach > 0.0) {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let tolerance = crate::chain::accuracy(body, edge);
    let chord = 2.0 * scx_num::fmath::sin(0.5 * turn);
    let narrowest = SUPPORTED_ZONES * zone / chord * (1.0 + EFF_ZERO_SQRT);
    if radius * reach >= tolerance && radius >= narrowest {
        return Ok(None);
    }
    Ok(Some((tolerance / reach).max(narrowest)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use scx_num::units::Length;

    /// A step of the blend that runs out of the operation's budget is counted in the scratch
    /// ([`scx_brep::op::Scratch::overruns`], row `PF4948`); one that has enough is not.
    #[test]
    fn a_least_round_out_of_budget_is_counted() {
        let doc = scx_brep::Document::default();
        let mm = Length::from_mm;
        let mut own = scx_brep::op::PlainCx::new();
        let frame = scx_num::frame::Frame::WORLD;
        let rod = scx_make::cylinder(&frame, mm(5.0), mm(5.0), &mut own.cx(&doc)).unwrap();
        let of = |limit: u64| {
            let mut own = scx_brep::op::PlainCx::with_budget(limit);
            let cx = own.cx(&doc);
            let rim = rod.body.edges().find(|e| e.start().id() == e.end().id());
            let read = super::least_round(&rod.body, rim.unwrap().id(), mm(1.0), &cx);
            (read, cx.scratch.overruns())
        };
        let (enough, none) = of(u64::MAX);
        assert!(enough.is_ok() && none == 0, "{enough:?} {none}");
        let (short, one) = of(0);
        let e = short.unwrap_err();
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{e:?}");
        assert_eq!(one, 1);
    }
}
