// Written for solidcorex. Apache-2.0.
//! The sampled arms of scx-offset's sites: each takes the fork's [`Licence`] (site lint L8).

use std::collections::BTreeSet;

use scx_brep::{Brep, FaceId};
use scx_curve::Curve;
use scx_num::cert::{Licence, Unproved};
use scx_num::extent1d::Extent1d;
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::stations::{Parting, faces_moved, moved_breaks};

/// The sampled arm of `BoundSite::ThickenSweep` (`thicken`, row PF4462, ruled 12-15): a group
/// of faces on one spline surface is not swept, so nothing is proved of its layers meeting
/// away from a fold: the sweep is owed (`Owed::ThickenSweep`). Each face's fold is still
/// tested, by its layer's own offset (`Read::layer`, the fit's fold check over the face's box), as the pin tests each face's
/// offset as it is made (`refuse_singular_or_folding_offset`).
///
/// # Errors
///
/// None: the route is chosen, never refused.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(crate) const fn unswept(
    lic: &Licence<'_>,
) -> Result<Unproved<Result<(), OffsetError>>, core::convert::Infallible> {
    Ok(lic.unproved(Ok(())))
}

/// The sampled arm of `DecisionSite::PartingSamples` (`thicken`'s near-G1 read, rows `PF4144`,
/// `PF4188`): how far the two faces of an edge `(curve, interval)`, each moved `reach` along
/// its natural normal, part across it, read at the edge's breaks
/// ([`crate::stations::moved_breaks`]) and at the middles of the spans between them, the
/// stations the meet would be fitted on. The edge is smooth where every read is within the
/// zone `tol`, and in the pin's tangent sector ([`crate::smooth::near_tangent`]) where every
/// read is. A parting between the reads is not seen (`Owed::PartingSamples`; Prove encloses it
/// over the whole edge, [`crate::stations::parting`]). `None` with no two pcurves or where a
/// normal is not defined.
///
/// # Errors
///
/// None: the route is chosen, never refused.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(crate) fn parting(
    lic: &Licence<'_>,
    (curve, interval): (&Curve, Extent1d),
    faces: Option<[(&Surface, &scx_curve::Curve2); 2]>,
    reach: f64,
    tol: f64,
) -> Result<Unproved<Result<Option<Parting>, OffsetError>>, core::convert::Infallible> {
    let read = faces.and_then(|faces| {
        let (lo, hi) = (interval.min(), interval.max());
        let breaks = moved_breaks(curve, faces, interval);
        let cuts: Vec<f64> = core::iter::once(lo).chain(breaks).chain([hi]).collect();
        let (mut widest, mut sector) = (0.0_f64, true);
        for w in cuts.windows(2) {
            let [a, b] = *w else {
                continue;
            };
            for t in [a, 0.5 * (a + b)] {
                let (ma, mb) = faces_moved(faces, reach, t)?;
                widest = widest.max((ma - mb).length());
                sector &= crate::smooth::near_tangent(ma, mb, tol);
            }
        }
        Some(Parting {
            smooth: widest <= tol,
            widest,
            sector,
        })
    });
    Ok(lic.unproved(Ok(read)))
}

/// The sampled arm of `DecisionSite::RoundSupports` (`drop`'s read of a stored round, row
/// `PF7689`): the supports of the round `f` by its definition, its net held to `tol` at its samples
/// in place of a bound ([`scx_local::blend::sampled_supports`]). A net that leaves its
/// definition between the samples is not seen (`Owed::RoundSupports`).
///
/// # Errors
///
/// None: the route is chosen, never refused.
// the fork's sampled arm is one call of this function (site lint L7), in the fork's `Result`
#[allow(clippy::unnecessary_wraps)]
pub(crate) fn round_supports(
    lic: &Licence<'_>,
    body: &Brep,
    f: FaceId,
    tol: f64,
) -> Result<Unproved<Option<BTreeSet<FaceId>>>, core::convert::Infallible> {
    Ok(lic.unproved(scx_local::blend::sampled_supports(body, f, tol)))
}
