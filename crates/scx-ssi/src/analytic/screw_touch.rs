// Written for solidcorex. Apache-2.0.
//! Where a screw-swept wall's profile touches a cylinder on the screw's axis (row `PF7888`): the
//! pin's `procedural_sweep::cylinder_section::touch` (#36481, #37001), its reading made up front
//! from the profile alone.
//!
//! The wall stands as far from the axis along a row of its net as the profile does at that row
//! ([`super::screw`]), so the wall touches the cylinder where the profile's distance from the axis
//! has an extremum at the radius. A profile that lies along the radius for a length is no touch
//! (a coil with a straight side on a rod: the two share a strip), and one that passes the radius
//! crosses it. The three are told apart by the squared distance from the axis less the radius's
//! square, times the squared weight: a polynomial `f` on each Bezier piece, held in Bernstein
//! form in intervals ([`NurbsCurve::radial_gap`](scx_nurbs::NurbsCurve::radial_gap)). The window
//! is halved until each stretch is one of
//!
//! - **clear**: `f` of one sign and farther from the radius than [`Asked::clear`], the error of
//!   the surfaces and the tolerance together;
//! - **bent**: `f` strictly convex, seen from the side the profile is on, and past the radius by
//!   no more than that.
//!
//! A stretch within that distance of the radius and not bent is a strip. Bent stretches that
//! follow each other hold one extremum: that is the touch, where it is within the distance. It
//! is found by bisection of the profile's own derivative, and how far it stands from the radius
//! is the curve's deviation. So a profile that comes within error and tolerance of the radius,
//! from either side, touches it, and one that passes by more crosses it.
//!
//! | pin | here |
//! |---|---|
//! | `ContactReading::Exact`: the caller asks for the helix, runs its check, and asks again without it | no second try: the profile alone decides |
//! | one band, no wider than the tolerance allows, inside the window | each band its touch; one at the window's end too, where the wall ends (a circle's own start), the same place at both ends once |
//! | the band is no strip: the profile's angle at half way is at least a quarter of that at its ends, sampled | `f`'s second differences of one strict sign over the whole band |

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use super::screw::{Asked, MIN_SINE, Root};

/// The most halvings of a piece.
const DEPTH: u32 = 48;

/// Bisection steps to an extremum: enough to reach the last bit of a parameter.
const BISECTIONS: usize = 128;

/// A sine that is rounding: the profile runs square to the radius there.
const LEVEL: f64 = 1e-12;

/// A stretch of the profile's parameter with `f`'s Bernstein coefficients and the weight's.
struct Stretch {
    v: [f64; 2],
    gap: Vec<Ivl>,
    weight: Vec<Ivl>,
    depth: u32,
}

/// What a stretch shows by itself.
enum Reads {
    /// Farther from the radius than the clearance, on this side of it.
    Clear(f64),
    /// Convex seen from this side, and past the radius by no more than the clearance.
    Bent(f64),
    /// Within the clearance all along and not bent, or not to be told.
    Strip,
    /// Neither: its halves tell.
    Halve,
}

/// The sign every number of `x` has, 0 where there is none.
fn strict(x: impl IntoIterator<Item = Ivl>) -> f64 {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for x in x {
        (lo, hi) = (lo.min(x.lo), hi.max(x.hi));
    }
    if lo > 0.0 && lo <= hi {
        1.0
    } else if hi < 0.0 && lo <= hi {
        -1.0
    } else {
        0.0
    }
}

impl Stretch {
    fn reads(&self, radius: f64, clear: f64) -> Reads {
        let (r, c) = (Ivl::from(radius), Ivl::from(clear));
        let w = |pick: fn(f64, f64) -> f64, from: f64| {
            let end = |x: &Ivl| if from > 0.0 { x.lo } else { x.hi };
            Ivl::from(self.weight.iter().map(end).fold(from, pick)).square()
        };
        // `|d^2 - R^2| > 2 R c + c^2` puts `d` farther than `c` from the radius; under
        // `2 R c - c^2` it is within `c`.
        let (w_most, w_least) = (w(f64::max, 0.0), w(f64::min, f64::INFINITY));
        let past = ((Ivl::from(2.0) * r * c + c * c) * w_most).hi;
        let within = ((Ivl::from(2.0) * r * c - c * c) * w_least).lo;
        let sign = strict(self.gap.iter().copied());
        if sign != 0.0 && self.gap.iter().all(|x| x.mig() > past) {
            return Reads::Clear(sign);
        }
        let bend: Vec<Ivl> = self
            .gap
            .windows(3)
            .filter_map(|c| match c {
                &[a, b, c] => Some((c - b) - (b - a)),
                _ => None,
            })
            .collect();
        let bent = strict(bend);
        let least = |x: &Ivl| if bent > 0.0 { x.lo } else { -x.hi };
        if bent != 0.0 && self.gap.iter().map(least).all(|x| x >= -within) {
            return Reads::Bent(bent);
        }
        if self.gap.iter().all(|x| x.mag() <= within) || self.depth >= DEPTH {
            return Reads::Strip;
        }
        Reads::Halve
    }

    /// Its halves, the first first; `None` where its parameters have no middle.
    fn halve(&self) -> Option<[Self; 2]> {
        let [a, b] = self.v;
        let mid = 0.5 * a + 0.5 * b;
        if !(a < mid && mid < b) {
            return None;
        }
        let ((g0, g1), (w0, w1)) = (halves(&self.gap), halves(&self.weight));
        let part = |v, gap, weight| Self {
            v,
            gap,
            weight,
            depth: self.depth + 1,
        };
        Some([part([a, mid], g0, w0), part([mid, b], g1, w1)])
    }
}

/// The Bernstein coefficients of the two halves of a polynomial piece.
fn halves(c: &[Ivl]) -> (Vec<Ivl>, Vec<Ivl>) {
    let mut row = c.to_vec();
    let (mut left, mut right) = (Vec::with_capacity(c.len()), Vec::with_capacity(c.len()));
    while let (Some(&a), Some(&b)) = (row.first(), row.last()) {
        left.push(a);
        right.push(b);
        row = row
            .windows(2)
            .filter_map(|w| match w {
                &[x, y] => Some((x + y).times_point(0.5)),
                _ => None,
            })
            .collect();
    }
    right.reverse();
    (left, right)
}

/// Where the profile `n` touches the cylinder of [`Asked::radius`] in the window, each place a
/// helix the surfaces are tangent along (module docs); none for a profile farther than
/// [`Asked::clear`] from the radius everywhere. `None` for any other: one that crosses the
/// radius, lies along it, or meets it at a crease or at an angle at its end.
pub(super) fn touches(n: &NurbsCurve<3>, at: &Asked) -> Option<Vec<Root>> {
    let [lo, hi] = at.window;
    if !(lo < hi && at.clear > 0.0 && at.clear < at.radius) {
        return None;
    }
    let x = at.k.normalized()?.any_perp().as_vec();
    let y = at.k.cross(x);
    let point = |v: f64, side| n.point(v, side).ok().map(Point3::from_array);
    // The profile's side of the radius where it is clear of it.
    let mut side = 0.0;
    let agrees = |side: &mut f64, s: f64| {
        let same = *side == 0.0 || *side == s;
        *side = s;
        same
    };
    // perf: a profile whose ends stand on two sides of the radius is a crossing at once.
    let gap = |v, from| {
        let q = point(v, from)? - at.o;
        Some((q - at.k * q.dot(at.k)).length() - at.radius)
    };
    let (g0, g1) = (gap(lo, Approach::Above)?, gap(hi, Approach::Below)?);
    if g0.abs() > at.clear && g1.abs() > at.clear && (g0 > 0.0) != (g1 > 0.0) {
        return None;
    }
    let mut cuts = vec![lo];
    cuts.extend(
        n.knot_vector()
            .breakpoints()
            .map(|(k, _)| k)
            .filter(|&k| k > lo && k < hi),
    );
    cuts.push(hi);
    // The runs of bent stretches that follow each other.
    let mut bands: Vec<Vec<[f64; 2]>> = Vec::new();
    for w in cuts.windows(2) {
        let &[a, b] = w else { return None };
        let (gap, weight) = n.radial_gap(a, b, at.o, x, y, at.radius)?;
        let mut stack = vec![Stretch {
            v: [a, b],
            gap,
            weight,
            depth: 0,
        }];
        // The first half is taken first, so the stretches come in order.
        while let Some(s) = stack.pop() {
            match s.reads(at.radius, at.clear) {
                Reads::Clear(sign) => {
                    if !agrees(&mut side, sign) {
                        return None;
                    }
                }
                Reads::Bent(sign) => {
                    if !agrees(&mut side, sign) {
                        return None;
                    }
                    match bands.last_mut() {
                        Some(band) if band.last().is_some_and(|l| l[1] == s.v[0]) => {
                            band.push(s.v);
                        }
                        _ => bands.push(vec![s.v]),
                    }
                }
                Reads::Strip => return None,
                Reads::Halve => {
                    let [first, second] = s.halve()?;
                    stack.push(second);
                    stack.push(first);
                }
            }
        }
    }
    let mut out: Vec<Root> = Vec::new();
    for band in &bands {
        let v = nearest(n, at, side, band)?;
        let from = if v >= hi {
            Approach::Below
        } else {
            Approach::Above
        };
        let p = point(v, from)?;
        let q = p - at.o;
        let off = side * ((q - at.k * q.dot(at.k)).length() - at.radius);
        if off > at.clear {
            continue;
        }
        if !(off >= -at.clear) {
            return None;
        }
        // A closed profile that starts at its touch ends there too: one place.
        if v >= hi
            && out
                .first()
                .is_some_and(|r| r.v <= lo && r.at.distance(p) <= at.clear)
        {
            continue;
        }
        out.push(Root {
            v,
            at: p,
            side: from,
            touch: true,
        });
    }
    Some(out)
}

/// The parameter in the run `band` of bent stretches where the profile, on `side` of the radius,
/// comes nearest it. `None` where it turns there at an angle: at a crease, or at the window's end.
fn nearest(n: &NurbsCurve<3>, at: &Asked, side: f64, band: &[[f64; 2]]) -> Option<f64> {
    // The sine of the profile's angle with the circle of its radius, positive where it leaves.
    let rate = |v: f64, from: Approach| {
        let [p, d] = n.derivs::<2>(v, from).ok()?;
        let q = Point3::from_array(p) - at.o;
        let (q, d) = (q - at.k * q.dot(at.k), Vec3::from_array(d));
        let sine = side * q.dot(d) / (q.length() * d.length());
        sine.is_finite().then_some(sine)
    };
    // The last place it still nears the radius, and the first it leaves it at.
    let (mut nears, mut leaves): (Option<f64>, Option<f64>) = (None, None);
    let mut level = None;
    for &[a, b] in band {
        for (v, from) in [(a, Approach::Above), (b, Approach::Below)] {
            let sine = rate(v, from)?;
            if sine.abs() <= LEVEL {
                level = level.or(Some(v));
            } else if sine > 0.0 {
                leaves = leaves.or(Some(v));
            } else if leaves.is_some() {
                return None;
            } else {
                nears = Some(v);
            }
        }
    }
    let v = match (level, nears, leaves) {
        (Some(v), ..) => v,
        (None, Some(mut a), Some(mut b)) => {
            for _ in 0..BISECTIONS {
                let mid = 0.5 * a + 0.5 * b;
                if !(a < mid && mid < b) {
                    break;
                }
                if rate(mid, Approach::Above)? < 0.0 {
                    a = mid;
                } else {
                    b = mid;
                }
            }
            0.5 * a + 0.5 * b
        }
        // It leaves from the band's start, or nears to its end: the window's own end.
        (None, None, Some(_)) => band.first()?[0],
        (None, Some(_), None) => band.last()?[1],
        (None, None, None) => return None,
    };
    let ends = [(v, Approach::Below), (v, Approach::Above)];
    let square = |(v, from): (f64, Approach)| rate(v, from).is_some_and(|s| s.abs() <= MIN_SINE);
    let [lo, hi] = at.window;
    let asked = match ends {
        [_, above] if v <= lo => square(above),
        [below, _] if v >= hi => square(below),
        [below, above] => square(below) && square(above),
    };
    asked.then_some(v)
}
