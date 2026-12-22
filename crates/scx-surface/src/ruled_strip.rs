// Written for solidcorex. Apache-2.0.
//! The numbers a ruled strip along a chain of edges is checked and refined by, for the law
//! extension (a strip leaving the edges at a constant angle to their surface) and the ruled
//! surface it is built as (the pin's `surface/ruled_strip`, #22629). Each strip has an edge (its
//! base curve) and a far edge, with one parameter between them, joined by straight rulings.
//!
//! - The angle: the law extension's angle to the surface, at most [`ANGLE_LIMIT`] either way,
//!   as the angle from the surface's normal a ruled surface takes ([`ruling_angle`]).
//! - Folding: where the far edge runs against the edge (or stands still), the rulings between
//!   have crossed and the strip overlaps itself ([`folds`], [`strip_folds`] at
//!   [`FOLD_SAMPLES`] parameters).
//! - Closeness: a free far edge is fitted to its rulings' ends; it strays when it passes more
//!   than a tolerance ([`far_tolerance`]) from them at any of [`STRAY_SAMPLES`] parameters
//!   ([`strays`]; sampled only, no whole-span bound). The edge's spans are then halved
//!   (`scx_nurbs::KnotVector::span_midpoints`), at most [`MAX_HALVINGS`] times.
//! - A straight strip whose corners leave no length along its edge ([`cut_away`]).
//! - The strip up to a target: first a little past the least length that can reach it
//!   ([`first_length`]), doubled while the target misses it, shortened while it is too long
//!   (it folds, or runs past what its surface carries), then lengthened by bisection toward
//!   the shortest too long until the target cuts it ([`up_to_target`], the pin's ops search).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `ruling_angle -> Option<f64>` | [`ruling_angle`]: `Result`, [`StripError::AngleOutOfRange`] |
//! | `strip_folds`, `strays -> Option<bool>` (`None` for a point not evaluated, a distance or a tolerance that is not a number) | `Result<bool, `[`StripError`]`>`: [`StripError::NotEvaluated`], [`StripError::NotANumber`] |
//! | `sqrt`-free plain `f64` vectors | [`Vec3`] |
//! | `FAR_TOLERANCE`, `STRAY_SAMPLES` and the others | the same numbers |
//!
//! No recursion. What [`strays`] guarantees is the samples only: a far edge that leaves the
//! tolerance and comes back between two of them is not caught (the pin's known limit, kept:
//! the rulings' ends move at a rate that needs the face's curvature, which this is not given).

use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};

/// The largest law-extension angle (radians, either way): a right angle, where the strip stands
/// along the surface's normal (a perpendicular extension; pin #31971). An angle past it within
/// [`ANGLE_ROUNDING`] (a right angle typed in degrees and converted) is taken as the right angle.
pub const ANGLE_LIMIT: f64 = core::f64::consts::FRAC_PI_2;

/// How far past [`ANGLE_LIMIT`] (radians) an angle is still taken as the right angle: the
/// rounding of a right angle converted from degrees, with room to spare.
pub const ANGLE_ROUNDING: f64 = 1e-12;

/// How near its rulings' ends a law strip's far edge passes, in parts of the body's size and the
/// strip's length together ([`far_tolerance`]).
pub const FAR_TOLERANCE: f64 = 1e-5;

/// Parameters along a strip, ends included, where [`strip_folds`] compares its far edge with its
/// edge.
pub const FOLD_SAMPLES: usize = 64;

/// Parameters along a free strip, ends included, where [`strays`] measures its far edge against
/// its rulings' ends.
pub const STRAY_SAMPLES: usize = 64;

/// Most rounds of halving a free strip's spans while its far edge strays.
pub const MAX_HALVINGS: usize = 6;

/// Why a strip check has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StripError {
    /// The angle is not finite or lies past [`ANGLE_LIMIT`] either way.
    AngleOutOfRange,
    /// The strip could not be evaluated at a sample.
    NotEvaluated,
    /// A distance or the tolerance is not a number (the tolerance must be finite and not
    /// negative): nothing is accepted that was not measured.
    NotANumber,
}

/// The angle from the surface's normal, turned away from the face, that a ruled surface takes
/// for a law extension at `angle` to the surface (0: tangent to it, positive toward the side the
/// face's normal points to): `pi/2 - angle`.
///
/// # Errors
///
/// [`StripError::AngleOutOfRange`] for an angle that is not finite or lies past `+-`[`ANGLE_LIMIT`]
/// by more than [`ANGLE_ROUNDING`]; within it, the right angle itself (0 or `pi`).
pub fn ruling_angle(angle: f64) -> Result<f64, StripError> {
    if angle.is_finite() && angle.abs() <= ANGLE_LIMIT + ANGLE_ROUNDING {
        Ok(core::f64::consts::FRAC_PI_2 - angle.clamp(-ANGLE_LIMIT, ANGLE_LIMIT))
    } else {
        Err(StripError::AngleOutOfRange)
    }
}

/// How near its rulings' ends the far edge of a law strip `length` long, on a body of `size`,
/// must pass: [`FAR_TOLERANCE`] of the two together.
#[must_use]
pub fn far_tolerance(size: f64, length: f64) -> f64 {
    FAR_TOLERANCE * (size + length)
}

/// Whether a strip folds where its edge runs along `along` and its far edge, at the same
/// parameter, along `far`: the far edge does not run forward with the edge (its tangent's
/// component along the edge's is not positive, past rounding), so the rulings there have
/// crossed. A tangent that is not a number folds.
#[must_use]
pub fn folds(along: Vec3, far: Vec3) -> bool {
    let ahead = far.dot(along).partial_cmp(&(1e-9 * along.dot(along)));
    ahead != Some(core::cmp::Ordering::Greater)
}

/// Whether a strip folds anywhere at [`FOLD_SAMPLES`] + 1 parameters `f` from 0 to 1, `at(f)`
/// giving its edge's and its far edge's tangents there ([`folds`]).
///
/// # Errors
///
/// [`StripError::NotEvaluated`] where `at` cannot evaluate one.
pub fn strip_folds(mut at: impl FnMut(f64) -> Option<(Vec3, Vec3)>) -> Result<bool, StripError> {
    for i in 0..=FOLD_SAMPLES {
        let (along, far) = at(i as f64 / FOLD_SAMPLES as f64).ok_or(StripError::NotEvaluated)?;
        if folds(along, far) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether a far edge strays more than `tol` from its rulings' ends at any of
/// [`STRAY_SAMPLES`] + 1 parameters `f` from 0 to 1, `at(f)` giving the far edge's point and the
/// ruling's end there. `Ok(false)` guarantees the far edge lies within `tol` of the ruling's end
/// at each sample, every distance measured finite; between two samples nothing is measured.
///
/// # Errors
///
/// [`StripError::NotEvaluated`] where `at` cannot evaluate one; [`StripError::NotANumber`] for a
/// distance that is not finite, or a tolerance that is not finite and not negative.
pub fn strays(
    tol: f64,
    mut at: impl FnMut(f64) -> Option<(Vec3, Vec3)>,
) -> Result<bool, StripError> {
    if !(tol.is_finite() && tol >= 0.0) {
        return Err(StripError::NotANumber);
    }
    for i in 0..=STRAY_SAMPLES {
        let (far, end) = at(i as f64 / STRAY_SAMPLES as f64).ok_or(StripError::NotEvaluated)?;
        let off = (far - end).length();
        if !off.is_finite() {
            return Err(StripError::NotANumber);
        }
        if off > tol {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The next, shorter length tried for a strip up to a target while it folds: half of `length`.
#[must_use]
pub fn halved_length(length: f64) -> f64 {
    0.5 * length
}

/// The length halfway between a strip `lo` long that the target missed and one `hi` long that
/// folded, tried next; halved first, so lengths near the largest finite number do not overflow.
#[must_use]
pub fn length_between(lo: f64, hi: f64) -> f64 {
    0.5 * lo + 0.5 * hi
}

/// Whether a straight strip's far edge, from corner to corner (`step`), leaves no more than
/// `eps` along its edge's direction `direction`: the corners have cut the strip away.
#[must_use]
pub fn cut_away(step: Vec3, direction: Vec3, eps: f64) -> bool {
    step.dot(direction) <= eps
}

/// Most halvings of a strip up to a target while it is too long ([`up_to_target`]; the pin's
/// ops `FOLD_HALVINGS`).
pub const FOLD_HALVINGS: usize = 60;

/// Most bisections between a strip the target missed and one that was too long
/// ([`up_to_target`]; the pin's ops `FOLD_BISECTIONS`).
pub const FOLD_BISECTIONS: usize = 24;

/// The room an extension up to a target is first built with past the least length that can
/// reach it ([`first_length`]; SolidCraft's `FIRST_ROOM`): a path across a curved surface runs
/// longer than the straight distance (a quarter turn of a cylinder by pi / 2 against sqrt 2,
/// 1.11 times), and a little more room saves a doubling.
pub const FIRST_ROOM: f64 = 1.25;

/// The shortest first length of an extension up to a target, in body sizes ([`first_length`];
/// SolidCraft's `FIRST_REACH`): a target the edges already reach, or nearly, is not searched
/// for from nothing.
pub const FIRST_REACH: f64 = 0.1;

/// What an extension's least length is measured to ([`reach_to`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Toward {
    /// The plane through `origin` square to `normal` (any length but zero).
    Plane {
        /// A point of the plane.
        origin: Point3,
        /// Its normal.
        normal: Vec3,
    },
    /// What lies within a box (a target's bounds).
    Box(Extent3d),
}

/// The least length an extension from the points `from` (on the edges it grows past) runs to
/// reach `toward` from each: the farthest of them from it, a path on a surface being never
/// shorter than the straight distance (the pin's `farthest_from_plane`, `farthest_from_box`).
/// 0 for no points, or points already within the box; `None` for a point that is not finite, a
/// normal of no length or a distance past the largest double.
#[must_use]
pub fn reach_to(from: &[Point3], toward: Toward) -> Option<f64> {
    let distance = |p: Point3| -> Option<f64> {
        let d = match toward {
            Toward::Plane { origin, normal } => {
                (p - origin).dot(normal.normalized()?.as_vec()).abs()
            }
            Toward::Box(b) => Extent3d::from_point(p)?.min_distance(&b),
        };
        d.is_finite().then_some(d)
    };
    from.iter()
        .try_fold(0.0_f64, |far, &p| Some(far.max(distance(p)?)))
}

/// The first length [`up_to_target`] tries for an extension of a body of size `size` from the
/// points `from` (its edges' middles) up to a target at `toward`, held under `longest`
/// (SolidCraft's `first_length`): [`FIRST_ROOM`] times the least that can reach it
/// ([`reach_to`]), at least [`FIRST_REACH`] body sizes; `longest` with nothing to measure to.
/// Only a saving: the search goes on from it either way, without first building an extension
/// many times longer than the target needs, which a curved surface may not carry (round past a
/// full turn, past a pole).
#[must_use]
pub fn first_length(from: &[Point3], toward: Option<Toward>, size: f64, longest: f64) -> f64 {
    toward
        .and_then(|t| reach_to(from, t))
        .map_or(longest, |least| {
            (FIRST_ROOM * least).max(FIRST_REACH * size).min(longest)
        })
}

/// The next, longer length tried for an extension up to a target that it missed, short of any
/// that was too long: twice `length`.
#[must_use]
pub const fn doubled_length(length: f64) -> f64 {
    2.0 * length
}

/// What [`up_to_target`] found.
#[derive(Debug, Clone, PartialEq)]
pub enum Reach<T> {
    /// The strip cut at the target.
    Cut(T),
    /// The longest strip is not too long and the target misses it.
    Missed,
    /// The strip is too long (it folds) before it reaches the target, or so near it that it
    /// can't be built.
    Folded,
}

/// How [`up_to_target`] reads an attempt's failure.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Refused {
    /// The strip or extension is too long (it folds, runs past a pole, a turn or its surface):
    /// a shorter one may build.
    TooLong {
        /// The longest length the refusal names as building, if it names one.
        largest: Option<f64>,
    },
    /// Not a matter of length: the search ends with the failure, but in the bisection and at a
    /// length a refusal named, where a strip that fails is nearly too long and is taken so.
    Other,
    /// The search ends with the failure wherever it is met: the work was stopped, ran out or
    /// went wrong inside.
    Ends,
}

/// The strip up to a target, found by building strips of several lengths (the pin's ops
/// `ruled_strip::up_to_target`): `attempt(length)` builds the strip `length` long and cuts it
/// at the target, `Ok(Some(cut))` where the target cuts it, `Ok(None)` where the target misses
/// it (wholly or in part), `Err(e)` where it fails, `classify(&e)` telling a strip too long
/// from any other failure ([`Refused`]).
///
/// The first strip is `first` long ([`first_length`]), held under `longest` (the longest the
/// caller builds). A strip the target misses, short of any that was too long, is doubled, up
/// to `longest`: the target missed at `longest` is missed. A strip too long is shortened: to
/// the length its refusal names, once, when that lies between the longest strip missed and it;
/// else halved (at most [`FOLD_HALVINGS`] times) until one builds. One that the target misses
/// short of a strip too long is lengthened again by bisection between the two (at most
/// [`FOLD_BISECTIONS`] times). So only a target the strip reaches before it is too long is
/// accepted. A `first` that is not positive, or past `longest`, is `longest`; a `longest` that
/// is not a positive finite length builds nothing: the target is missed.
///
/// With `first` at `longest` this is the search from the longest strip down.
///
/// Unlike the pin, a caller can name a failure that ends the search in the bisection too
/// ([`Refused::Ends`]); there the pin takes every failure as too long.
///
/// # Errors
///
/// The first error of `attempt` classified [`Refused::Ends`], or [`Refused::Other`] before any
/// bisection or named length.
pub fn up_to_target<T, E>(
    first: f64,
    longest: f64,
    mut attempt: impl FnMut(f64) -> Result<Option<T>, E>,
    classify: impl Fn(&E) -> Refused,
) -> Result<Reach<T>, E> {
    if !(longest.is_finite() && longest > 0.0) {
        return Ok(Reach::Missed);
    }
    let mut length = if first > 0.0 && first < longest {
        first
    } else {
        longest
    };
    // The longest strip the target missed, and the shortest one too long.
    let mut missed: Option<f64> = None;
    let mut too_long: Option<f64> = None;
    // Whether `length` is one a refusal named.
    let mut named = false;
    let mut halvings = 0;
    let (mut lo, mut hi) = loop {
        match attempt(length) {
            Ok(Some(cut)) => return Ok(Reach::Cut(cut)),
            Ok(None) => {
                if let Some(hi) = too_long {
                    break (length, hi);
                }
                if length >= longest {
                    return Ok(Reach::Missed);
                }
                missed = Some(length);
                length = doubled_length(length).min(longest);
            }
            Err(e) => {
                let largest = match classify(&e) {
                    Refused::TooLong { largest } => largest,
                    // A strip that fails at the length a refusal named is nearly too long.
                    Refused::Other if named => None,
                    Refused::Other | Refused::Ends => return Err(e),
                };
                too_long = Some(length);
                let floor = missed.unwrap_or(0.0);
                match (largest, missed) {
                    (Some(l), _) if !named && l > floor && l < length => {
                        named = true;
                        length = l;
                    }
                    (_, Some(lo)) => break (lo, length),
                    (_, None) => {
                        named = false;
                        halvings += 1;
                        if halvings > FOLD_HALVINGS {
                            return Ok(Reach::Folded);
                        }
                        length = halved_length(length);
                    }
                }
            }
        }
    };
    for _ in 0..FOLD_BISECTIONS {
        let mid = length_between(lo, hi);
        match attempt(mid) {
            Ok(Some(cut)) => return Ok(Reach::Cut(cut)),
            Ok(None) => lo = mid,
            Err(e) if classify(&e) == Refused::Ends => return Err(e),
            Err(_) => hi = mid,
        }
    }
    Ok(Reach::Folded)
}
