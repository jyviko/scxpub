// Written for solidcorex. Apache-2.0.
//! A circle rolled along a closed planar path, and where it cuts into the curve it traces away
//! from the point it touches (PF5074, research 107 slice S8; SolidCraft's
//! `cad_geom::rolling_circle`, whole): a roller follower riding one flank of a cam lobe narrower
//! than itself cuts into the other flank, and the cam's profile crosses itself.
//!
//! | SolidCraft (`cad_geom::rolling_circle`) | here |
//! |---|---|
//! | `rolling_circle_cut(centre, contact, period, params, radius, margin)` | [`rolling_circle_cut`] of a [`Rolling`] |
//! | `None` for no cut, and for input that gives no answer | `Ok(None)`, and a [`RollingError`] |
//!
//! **Sampled.** The path and the curve are the caller's functions, read at the caller's samples and
//! narrowed between them, as the pin does. `Ok(None)` says that no cut was found at that
//! density, not that there is none.

use scx_num::error::ErrorKind;
use scx_num::vector2d::Point2;

/// Golden-section steps that narrow a bracket (the pin's): 0.618^40 is 4e-9 of it, and a distance
/// at its least changes with the square of a step off it, so the distance found is the least to a
/// double's resolution.
const NARROWING_STEPS: usize = 40;
/// Squared distances that differ by less than this many units in the last place of the squared
/// coordinates' size are one value: rounding, not a nearer centre (the pin's).
const SQUARED_ROUNDING_ULPS: f64 = 32.0;

/// A circle whose centre runs along a closed path, and the curve it traces.
///
/// `centre` and `contact` take any parameter and repeat every `period`; `None` where they have
/// no point.
#[derive(Debug, Clone, Copy)]
pub struct Rolling<'a, C, T> {
    /// The circle's centre at a parameter.
    pub centre: C,
    /// The point the circle touches when centred there, `radius` from the centre.
    pub contact: T,
    /// The parameter's period.
    pub period: f64,
    /// The samples, increasing, over one period.
    pub params: &'a [f64],
    /// The circle's radius.
    pub radius: f64,
}

/// Where the circle cuts into the curve it traces: centred at `centre(centre_at)`, it holds the
/// traced point `contact(contact_at)`, `clearance` from its centre, less than its radius.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RollingCut {
    /// The path's parameter of the circle's centre.
    pub centre_at: f64,
    /// The traced curve's parameter of the point it cuts into.
    pub contact_at: f64,
    /// The distance from the circle's centre to that point.
    pub clearance: f64,
}

/// Why a rolling circle cannot be read.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RollingError {
    /// Fewer than three samples.
    TooFewSamples,
    /// The period or the radius is not a positive finite number, or the margin is negative or not
    /// a number.
    BadSize,
    /// The path or the traced curve has no finite point at this parameter.
    NoPoint {
        /// The parameter.
        at: f64,
    },
}

impl RollingError {
    /// Always [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooFewSamples => "rolling_circle_too_few_samples",
            Self::BadSize => "rolling_circle_bad_size",
            Self::NoPoint { .. } => "rolling_circle_no_point",
        }
    }
}

impl core::fmt::Display for RollingError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::TooFewSamples => f.write_str("a rolling circle is read at three samples or more"),
            Self::BadSize => f.write_str("the period, radius or margin is not a usable number"),
            Self::NoPoint { at } => {
                write!(f, "the path or the traced curve has no point at {at}")
            }
        }
    }
}

impl core::error::Error for RollingError {}

/// One sample: its parameter, the circle's centre there and the point it traces.
#[derive(Clone, Copy)]
struct Sample {
    at: f64,
    centre: Point2,
    traced: Point2,
}

/// A sample with those either side of it round the period, their parameters unwrapped.
#[derive(Clone, Copy)]
struct Beside {
    before: Sample,
    here: Sample,
    after: Sample,
}

impl Beside {
    /// The farther of the sample's two neighbours on a curve: between samples, a point of the
    /// curve lies within this of one of them.
    fn spacing(&self, of: impl Fn(&Sample) -> Point2) -> f64 {
        let here = of(&self.here);
        squared(here, of(&self.before))
            .sqrt()
            .max(squared(here, of(&self.after)).sqrt())
    }
}

/// `samples` each with its neighbours, the ones across the period's seam shifted by it.
fn with_neighbours(samples: &[Sample], period: f64) -> Vec<Beside> {
    let (Some(first), Some(last)) = (samples.first(), samples.last()) else {
        return Vec::new();
    };
    let shifted = |s: &Sample, by: f64| Sample {
        at: s.at + by,
        ..*s
    };
    let before = core::iter::once(shifted(last, -period)).chain(samples.iter().copied());
    let after = samples
        .iter()
        .copied()
        .skip(1)
        .chain([shifted(first, period)]);
    before
        .zip(samples)
        .zip(after)
        .map(|((before, &here), after)| Beside {
            before,
            here,
            after,
        })
        .collect()
}

fn squared(a: Point2, b: Point2) -> f64 {
    (a - b).length_squared()
}

/// Where the circle cuts deepest into the curve it traces: a point of that curve nearer than
/// `radius - margin` to some centre, the nearest found. `None` where no cut was found.
///
/// Each traced sample is measured against every centre sample, and each run of nearest centres is
/// narrowed on the path between its neighbours; where that comes within the samples' spacing of
/// the circle, the traced curve is narrowed between its neighbours as well, so a cut between
/// samples is found. Centres within a sample of a traced point's own (or at its own place) are left
/// out: a cut there is the path's curvature, a radius of curvature under the circle's, which the
/// caller checks point by point. The samples are the caller's to make dense enough: the narrowing
/// takes the path and the traced curve between neighbouring samples to lie within their spacing of
/// them, and sees one nearest point in each bracket.
///
/// The work grows with the square of the samples.
///
/// # Errors
///
/// [`RollingError`].
pub fn rolling_circle_cut<C, T>(
    rolling: &Rolling<'_, C, T>,
    margin: f64,
) -> Result<Option<RollingCut>, RollingError>
where
    C: Fn(f64) -> Option<Point2>,
    T: Fn(f64) -> Option<Point2>,
{
    let (period, radius) = (rolling.period, rolling.radius);
    if rolling.params.len() < 3 {
        return Err(RollingError::TooFewSamples);
    }
    let sized = |v: f64| v.is_finite() && v > 0.0;
    if !sized(period) || !sized(radius) || margin.is_nan() || margin < 0.0 {
        return Err(RollingError::BadSize);
    }
    let point = |p: Option<Point2>, at: f64| {
        p.filter(|p| p.is_finite())
            .ok_or(RollingError::NoPoint { at })
    };
    let centre = |t: f64| point((rolling.centre)(t), t);
    let contact = |t: f64| point((rolling.contact)(t), t);
    let samples = rolling
        .params
        .iter()
        .map(|&at| {
            Ok(Sample {
                at,
                centre: centre(at)?,
                traced: contact(at)?,
            })
        })
        .collect::<Result<Vec<_>, RollingError>>()?;
    // Where neighbouring squared distances are one value to rounding (samples closer than the
    // coordinates resolve, a circle far larger than the path), a run of them is one run.
    let size = samples
        .iter()
        .flat_map(|s| [s.centre, s.traced])
        .fold(0.0_f64, |m, p| m.max(p.max_dimension()));
    let tie = SQUARED_ROUNDING_ULPS * f64::EPSILON * size * size;
    let all = with_neighbours(&samples, period);
    let deep = radius - margin;
    let mut deepest: Option<RollingCut> = None;
    let mut keep = |centre_at: f64, contact_at: f64, clearance: f64| {
        if clearance < deep && deepest.is_none_or(|d| clearance < d.clearance) {
            deepest = Some(RollingCut {
                centre_at,
                contact_at,
                clearance,
            });
        }
    };
    let n = all.len();
    for (j, traced) in all.iter().enumerate() {
        let (p, own) = (traced.here.traced, traced.here.centre);
        let traced_spacing = traced.spacing(|s| s.traced);
        for (i, path) in all.iter().enumerate() {
            let apart = i.abs_diff(j);
            if apart <= 1 || apart == n - 1 || squared(path.here.centre, own) <= margin * margin {
                continue;
            }
            let here = squared(p, path.here.centre);
            if here < deep * deep {
                keep(path.here.at, traced.here.at, here.sqrt());
            }
            // A run of nearest centres: no farther than either neighbour, and nearer than one of
            // them (only a run's ends, of values one to rounding, not each of its samples).
            let before = squared(p, path.before.centre);
            let after = squared(p, path.after.centre);
            let (tied_before, tied_after) =
                ((here - before).abs() <= tie, (here - after).abs() <= tie);
            if (here > before && !tied_before)
                || (here > after && !tied_after)
                || (tied_before && tied_after)
            {
                continue;
            }
            // Between its neighbours the path lies within their spacing of this sample, and the
            // traced curve within its own spacing: farther than both from the circle, no cut.
            let reach = radius + path.spacing(|s| s.centre) + traced_spacing;
            if here >= reach * reach {
                continue;
            }
            let nearest = |q: Point2| {
                narrowed(
                    |s| Ok(squared(q, centre(s)?).sqrt()),
                    path.before.at,
                    path.after.at,
                )
            };
            let (s, clearance) = nearest(p)?;
            keep(s, traced.here.at, clearance);
            // The traced curve narrowed between its neighbours too, each of its points against
            // the path narrowed between this run's neighbours.
            let (t, _) = narrowed(
                |t| nearest(contact(t)?).map(|(_, d)| d),
                traced.before.at,
                traced.after.at,
            )?;
            let (s, clearance) = nearest(contact(t)?)?;
            keep(s, t, clearance);
        }
    }
    Ok(deepest)
}

/// The parameter in `[lo, hi]` where `f` is least, and its value there, by golden-section search:
/// a minimum of `f` in the bracket, the least where it has only one.
fn narrowed(
    f: impl Fn(f64) -> Result<f64, RollingError>,
    mut lo: f64,
    mut hi: f64,
) -> Result<(f64, f64), RollingError> {
    let g = (5.0_f64.sqrt() - 1.0) / 2.0;
    let (mut a, mut b) = (hi - g * (hi - lo), lo + g * (hi - lo));
    let (mut fa, mut fb) = (f(a)?, f(b)?);
    for _ in 0..NARROWING_STEPS {
        if fa <= fb {
            hi = b;
            (b, fb) = (a, fa);
            a = hi - g * (hi - lo);
            fa = f(a)?;
        } else {
            lo = a;
            (a, fa) = (b, fb);
            b = lo + g * (hi - lo);
            fb = f(b)?;
        }
    }
    Ok(if fa <= fb { (a, fa) } else { (b, fb) })
}
