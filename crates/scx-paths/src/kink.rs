// Written for solidcorex. Apache-2.0.
//! How far a skin through a swept wall's sections runs from the wall beside a joint it is not
//! cut at (PF6801; [`Walk::stations`](crate::path_sweep) places the stations by it).
//!
//! Where the wall's velocity steps at a joint by less than a face's edge takes, the skin runs
//! across it: one cubic on knots averaged from the stations. It is linear in its sections, so
//! what it misses there is the step times what the same fit misses of a line that turns by one
//! at the joint. That is computed on the stations themselves with the skin's own fitter
//! ([`scx_nurbs::fit::interpolate`]). No fixed share of the spacing holds it: on averaged knots
//! a spacing that doubles away from the joint lets the miss grow outwards (0.56 of the nearest
//! spacing where that is a fiftieth of the ordinary one, 2.1 at a five hundredth; 0.085 on even
//! stations).
//!
//! Sampled: read at [`READS`] places a cell, by the path's length for the skin's own parameter;
//! part of what [`Owed::PathSkin`](scx_num::cert::Owed::PathSkin) owes.

use scx_nurbs::Approach;
use scx_nurbs::fit::{End, interpolate};

/// Places read inside each cell between two stations.
const READS: usize = 8;
/// The stations read either side of a joint: beside even stations the miss falls to a quarter a
/// station, and it does not grow over [`GROWS`] ones.
const WINDOW: usize = 40;
/// Each spacing's most over the one nearer the joint.
const GROWS: f64 = 1.5;
/// The least share of the spacing beside a joint the skin misses (even stations, 0.085), rounded
/// up: where the spacing is first tried.
const FIRST: f64 = 0.125;
/// The skin's degree across its sections.
const DEGREE: usize = 3;

/// A joint the skin runs across: its fraction of the path and its length along it, and the step of
/// the wall's velocity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Kink {
    pub(crate) u: f64,
    pub(crate) at: f64,
    pub(crate) step: f64,
}

/// The stations of a skin by the path's length, increasing, what it is cut at, and the path's
/// length where it runs on through its start.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Line<'a> {
    pub(crate) at: &'a [f64],
    pub(crate) cuts: &'a [f64],
    pub(crate) round: Option<f64>,
}

impl Line<'_> {
    /// The stations and cuts, three times round where it runs on.
    fn unrolled(&self) -> (Vec<f64>, Vec<f64>) {
        let Some(total) = self.round else {
            return (self.at.to_vec(), self.cuts.to_vec());
        };
        let thrice = |x: &[f64]| {
            let mut out: Vec<f64> = [-total, 0.0, total]
                .iter()
                .flat_map(|by| x.iter().map(move |u| u + by))
                .collect();
            out.sort_by(f64::total_cmp);
            // the start is the end once more
            out.dedup_by(|b, a| *b - *a <= 1e-9 * total);
            out
        };
        (thrice(self.at), thrice(self.cuts))
    }
}

/// How far the skin misses the wall beside each of `kinks`, all of them added up: the most over
/// the places where that one's own share is the greatest. `None` where a fit is refused.
pub(crate) fn missed(line: Line<'_>, kinks: &[Kink]) -> Option<Vec<f64>> {
    let (at, cuts) = line.unrolled();
    let period = if line.round.is_some() {
        (at.len() - 1) / 3
    } else {
        at.len()
    };
    // at each place read, the sum and the greatest share with whose it is
    let mut sums = vec![(0.0_f64, 0.0_f64, 0_usize); period * READS];
    for (j, kink) in kinks.iter().enumerate() {
        let k = nearest(&at, kink.at)?;
        let is_cut = |i: usize| at.get(i).is_some_and(|u| cuts.contains(u));
        let lo = (k.saturating_sub(WINDOW)..k)
            .rev()
            .find(|&i| is_cut(i))
            .unwrap_or(k.saturating_sub(WINDOW));
        let last = (k + WINDOW).min(at.len() - 1);
        let hi = (k + 1..last).find(|&i| is_cut(i)).unwrap_or(last);
        let t = at.get(lo..=hi)?;
        let centre = *at.get(k)?;
        let turned = |u: f64| (u - centre).max(0.0);
        let data: Vec<[f64; 1]> = t.iter().map(|&u| [turned(u)]).collect();
        let degree = DEGREE.min(t.len().checked_sub(1)?);
        let skin = interpolate(&data, t, degree, &End::Point, &End::Point)
            .ok()?
            .into_curve()
            .ok()?;
        for (i, cell) in t.windows(2).enumerate() {
            let [a, b] = cell else { continue };
            for r in 0..READS {
                let u = a + (b - a) * ((r as f64 + 0.5) / READS as f64);
                let [y] = skin.point(u, Approach::Below).ok()?;
                let own = kink.step * (y - turned(u)).abs();
                let place = ((lo + i) % period) * READS + r;
                let (sum, most, whose) = sums.get_mut(place)?;
                *sum += own;
                if own > *most {
                    (*most, *whose) = (own, j);
                }
            }
        }
    }
    let mut out = vec![0.0_f64; kinks.len()];
    for (sum, most, whose) in sums {
        if most > 0.0
            && let Some(x) = out.get_mut(whose)
        {
            *x = x.max(sum);
        }
    }
    Some(out)
}

/// The index of the station of `at` nearest `u`; round a path, of its middle turn.
fn nearest(at: &[f64], u: f64) -> Option<usize> {
    at.iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| (**a - u).abs().total_cmp(&(**b - u).abs()))
        .map(|(i, _)| i)
}

/// The stations to add to `line` for a skin that runs within `limit` of the wall beside `kinks`
/// ([`missed`]): the nearest close enough, each next up to [`GROWS`] times as far apart. Where that
/// takes stations closer than `floor`, the kinks no station holds (by index), to cut the skin at.
pub(crate) fn held(
    line: Line<'_>,
    kinks: &[Kink],
    limit: f64,
    floor: f64,
) -> Result<Vec<f64>, Vec<usize>> {
    let (around, _) = line.unrolled();
    let gaps: Vec<[f64; 2]> = kinks
        .iter()
        .map(|kink| {
            let k = nearest(&around, kink.at).unwrap_or(0);
            let here = around.get(k).copied().unwrap_or(kink.at);
            let before = k.checked_sub(1).and_then(|i| around.get(i));
            let after = around.get(k + 1);
            [
                before.map_or(0.0, |u| here - u),
                after.map_or(0.0, |u| u - here),
            ]
        })
        .collect();
    // never closer than the floor, from the first try on
    let mut near: Vec<f64> = kinks
        .iter()
        .map(|k| (limit / (FIRST * k.step)).max(floor))
        .collect();
    // each pass halves some spacing, none below the floor
    loop {
        let mut added = Vec::new();
        for ((kink, gaps), &near) in kinks.iter().zip(&gaps).zip(&near) {
            for (gap, way) in gaps.iter().zip([-1.0, 1.0]) {
                let (mut d, mut h) = (0.0, near);
                while d + h + 0.5 * GROWS * h < *gap {
                    d += h;
                    h *= GROWS;
                    let u = kink.at + way * d;
                    added.push(
                        line.round
                            .map_or(u, |total| if u < 0.0 { u + total } else { u }),
                    );
                }
            }
        }
        let mut at = line.at.to_vec();
        at.extend(&added);
        at.sort_by(f64::total_cmp);
        at.dedup();
        let all = || (0..kinks.len()).collect::<Vec<_>>();
        let missed = missed(Line { at: &at, ..line }, kinks).ok_or_else(all)?;
        if missed.iter().all(|&m| m <= limit) {
            return Ok(added);
        }
        let mut lost = Vec::new();
        for (j, ((m, near), gaps)) in missed.iter().zip(&mut near).zip(&gaps).enumerate() {
            if *m > limit || m.is_nan() {
                *near = 0.5 * near.min(gaps[0].max(gaps[1]));
                if near.is_nan() || *near < floor {
                    lost.push(j);
                }
            }
        }
        if !lost.is_empty() {
            return Err(lost);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const ZONE: f64 = 1e-5;

    /// PF6801: a bar of 8 whose walls step by 0.0087 (0.499 degrees) half way, on 16 even
    /// spacings: stations doubling away from the joint, the nearest where even ones would hold
    /// the zone, miss the wall by over three zones, as its body did (3.8e-5 mm). The stations
    /// chosen hold it, also beside uneven ones, with a second joint near, and round a path.
    #[test]
    fn a_step_is_held_by_the_stations_chosen_and_not_by_doubled_ones() {
        let even: Vec<f64> = (0..=16).map(|i| 0.5 * f64::from(i)).collect();
        let kink = Kink {
            u: 0.5,
            at: 4.0,
            step: 0.0087,
        };
        let line = |at| Line {
            at,
            cuts: &[],
            round: None,
        };
        let near = ZONE / (FIRST * kink.step);
        let mut doubled = even.clone();
        let mut d = near;
        while 2.0 * d <= 0.5 {
            doubled.extend([4.0 - d, 4.0 + d]);
            d *= 2.0;
        }
        doubled.sort_by(f64::total_cmp);
        let m = missed(line(&doubled), &[kink]).unwrap();
        assert!(m[0] > 3.0 * ZONE && m[0] < 6.0 * ZONE, "{m:?}");

        let uneven = [0.0, 0.5, 1.0, 1.5, 2.7, 3.75, 4.0, 4.4, 4.9, 6.0, 7.0, 8.0];
        let second = Kink {
            u: 0.5625,
            at: 4.5,
            step: 0.004,
        };
        let with_second: Vec<f64> = even.clone();
        for (at, kinks, round) in [
            (&even[..], &[kink][..], None),
            (&uneven[..], &[kink][..], None),
            (&with_second[..], &[kink, second][..], None),
            (
                &even[..],
                &[Kink {
                    u: 0.0,
                    at: 0.0,
                    ..kink
                }][..],
                Some(8.0),
            ),
        ] {
            let line = Line {
                at,
                cuts: &[],
                round,
            };
            let added = held(line, kinks, ZONE, ZONE).unwrap();
            assert!(added.len() < 80, "{}", added.len());
            let mut all = at.to_vec();
            all.extend(added);
            all.sort_by(f64::total_cmp);
            let m = missed(Line { at: &all, ..line }, kinks).unwrap();
            assert!(m.iter().all(|&m| m <= ZONE), "{m:?}");
        }
        // a step no stations as far apart as the floor hold is given up, to be cut
        let steep = Kink {
            u: 0.5,
            at: 4.0,
            step: 40.0,
        };
        assert_eq!(held(line(&even), &[steep], ZONE, ZONE), Err(vec![0]));
    }
}
