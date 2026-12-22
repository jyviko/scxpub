// Written for solidcorex. Apache-2.0.
//! The lab's sheets and their split (PF6665, [`scx_lab::sheet`]) on the pin: the sheet's path
//! as one `solidcore_ops::sweep::Curve` in world coordinates ([`Sheet::piece`] in
//! [`Sheet::frame`], the same numbers scx gets) extruded without caps by
//! `solidcore_ops::sweep::extrude`, and a body split by a sheet, the piece at a point kept.
//! (A trim is `solidcore_ops::trim::trim_sheet` as it is.)

use scx_lab::sheet::{Sheet, settles};
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::measure::PointClass;
use solidcore_ops::sweep::DraftCorner;

/// `s` built on the pin in world coordinates.
///
/// # Errors
///
/// [`ops::Error::Argument`] for a degenerate frame or a path that makes no piece; the pin's
/// extrude's error.
pub fn make(s: &Sheet) -> ops::Result<Body> {
    let f = s.frame().ok_or(ops::Error::Argument)?;
    let piece = s.piece().ok_or(ops::Error::Argument)?;
    ops::sweep::extrude(
        &crate::swept::placed(vec![piece], &f),
        f.z().as_vec().to_array(),
        s.width,
        0.0,
        DraftCorner::Curvature,
        false,
    )
}

/// `body` split by the sheet `tool`, the piece at `at`: a solid's side of the tool that `at`
/// is inside, a sheet's region nearest it. `None` where the point settles no piece, as on scx
/// ([`scx_lab::sheet::split`]).
///
/// # Errors
///
/// The pin's; [`ops::Error::CurveDoesNotCut`] for a sheet that does not divide the solid (the
/// pin answers `None`).
pub fn split(body: &Body, tool: &Body, at: [f64; 3]) -> ops::Result<Option<Body>> {
    if body.is_manifold_solid()? {
        let (_, order) = tool.to_record()?;
        let (back, front) = ops::split::split_body_by_sheet(body, tool, &order, 0)?
            .ok_or(ops::Error::CurveDoesNotCut)?;
        for side in [back, front] {
            if side.classify_point(at)? == PointClass::Inside {
                return Ok(Some(side));
            }
        }
        return Ok(None);
    }
    let mut ranked = Vec::new();
    for piece in ops::trim::split_sheet(body, tool)? {
        let (record, order) = piece.to_record()?;
        let mut near = f64::INFINITY;
        for face in 0..record.faces.len() {
            if let [Some(d)] = piece.face_distances(&order, face, &[at])?.as_slice() {
                near = near.min(*d);
            } else {
                // a distance the pin does not answer: which piece is nearest is not known
                return Ok(None);
            }
        }
        ranked.push((near, piece));
    }
    ranked.sort_by(|a, b| a.0.total_cmp(&b.0));
    if let [(near, _), (next, _), ..] = ranked.as_slice()
        && !settles(*near, *next)
    {
        return Ok(None);
    }
    Ok(ranked.into_iter().next().map(|(_, piece)| piece))
}
