// Written for solidcorex. Apache-2.0.
//! A cap's crossing inside the lens its own wall shares with the wall across (row `PF6397`).
//!
//! Two walls that part by no more than the allowance `a` between two crossings are one tangent
//! piece (module doc, "The intersection"): two rods of radius 5 sunk 8e-6 meet along a line, and
//! nothing between their crossings, 1.26e-2 apart, is a crossing of the two. A flat end `P` of
//! the first wall `W` meets the second wall `G` in that lens too, along a curve that stands off
//! the rim of `P` by the lens's depth over the cosine of the end's slant: 1.13e-5 at 45 degrees,
//! past `a`, though the solids overlap by 8e-6 there. Scored by its distance from the rim in the
//! plane of `P`, a contact thinner than the allowance read as a crossing.
//!
//! **The rule.** A stretch of an item of `P` and `G` is the rim's, and not scored, where
//! 1. it runs from the point nearest a vertex `v` the two faces share;
//! 2. at `v` ends an edge of `P` whose other face is `W` (the rim), and an edge both `W` and `G`
//!    use: the line the two walls meet along; and the stretch's far end is nearest a point
//!    within a rim's own interval, so the stretch lies beside the face `W`, not beside its
//!    surface carried on into `P` past the rim's end;
//! 3. the closed form reads `W` and `G`, over their boxes at the pair's reach, as tangent and
//!    nothing else, `W`'s box grown to hold the stretch: every point of it is within `far` of `v`,
//!    so its foot on `W` is within `2 far + a` of the box along `W` (an arc is at most `pi / 2`
//!    chords). A `W` in the plane of `P` crosses `G` there, and gives the rim nothing;
//! 4. every point of it is proved within `a` of the surface of `W` (a certified gap).
//!
//! By 3 the walls do not cross, so the part of `G` within `a` of `W` about their line is `W`, to
//! the allowance; by 4 the stretch lies on that part, and on `P`, so it is where `P` meets `W`.
//! How far it stands from `v` in the plane of `P` says nothing: that is the depth over the
//! cosine of the slant, 2.4e-5 for rods sunk 7e-6 at 73 degrees.
//! What is left of the item is scored as before: where `G` goes on into the body behind `P` its
//! crossing leaves the surface of `W` by more than `a`, and is found there.
//!
//! perf: asked only once a pair is found to cross, so a clean pair pays nothing.

use scx_brep::{Brep, EdgeShape, Face};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_ssi::analytic::{self, Contact, Intersection};
use scx_surface::{Aim, Closed, GapError, Short, Surface, curve_surface_gap, grown_to_hold};

use super::{Corner, Halt, Item, Target};

/// The doublings and halvings a stretch's end is looked for by, each way from the vertex.
const STEPS: u32 = 24;

/// `items` less the stretches the rule above gives to a rim, or `None` where it gives none.
pub(super) fn less_the_lens<'a>(
    body: &Brep,
    faces: [Face<'_>; 2],
    items: &[Item<'a>],
    corners: &[Corner],
    (allowed, res): (f64, Resolution),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Item<'a>>>, Halt> {
    let mut left = items.to_vec();
    let mut found = false;
    let [a, b] = faces;
    for c in corners {
        let Some(v) = body.vertex(c.vertex) else {
            continue;
        };
        for (cap, across) in [(a, b), (b, a)] {
            let has = |fins: &[scx_brep::FaceId], f: Face<'_>| fins.contains(&f.id());
            let ends: Vec<Vec<_>> = v
                .edges()
                .map(|e| e.fins().map(|fin| fin.face).collect())
                .collect();
            let mut walls: Vec<_> = (ends.iter().filter(|e| has(e, cap)).flatten().copied())
                .filter(|&w| w != cap.id() && w != across.id())
                .filter(|w| ends.iter().any(|e| e.contains(w) && has(e, across)))
                .collect();
            walls.sort_unstable();
            walls.dedup();
            for wall in walls.into_iter().filter_map(|w| body.face(w)) {
                let rims: Vec<(&Curve, &Extent1d)> = (v.edges())
                    .filter(|e| {
                        let uses = |f: Face<'_>| e.fins().any(|fin| fin.face == f.id());
                        uses(cap) && uses(wall)
                    })
                    .filter_map(|e| match e.shape() {
                        EdgeShape::Curve { curve, interval } => Some((curve, interval)),
                        EdgeShape::Collapsed => None,
                    })
                    .collect();
                let mut next = Vec::with_capacity(left.len() + 1);
                for it in left {
                    let cut = match it.target {
                        Target::Both if it.claim == 0.0 => {
                            within(&it, c.at, (wall.surface(), &rims), allowed, budget, stop)?
                        }
                        _ => Vec::new(),
                    };
                    let far = (cut.iter())
                        .map(|x| farthest(it.curve, *x, c.at))
                        .fold(0.0, f64::max);
                    let cut = if cut.is_empty()
                        || !touching((wall, far), across, (allowed, res), budget)?
                    {
                        Vec::new()
                    } else {
                        cut
                    };
                    found |= !cut.is_empty();
                    let mut from = it.s0;
                    for x in cut {
                        if from < x.min() {
                            next.push(Item {
                                s0: from,
                                s1: x.min(),
                                ..it
                            });
                        }
                        from = x.max();
                    }
                    if from < it.s1 {
                        next.push(Item { s0: from, ..it });
                    }
                }
                left = next;
            }
        }
    }
    Ok(found.then_some(left))
}

/// An upper bound on how far any point of `curve` over `t` is from `p`: the start's distance and
/// the length; infinite where the length has none.
fn farthest(curve: &Curve, t: Extent1d, p: Point3) -> f64 {
    let start = curve.point(t.min()).distance(p);
    curve
        .length_bracket(t, start)
        .map_or(f64::INFINITY, |b| (start + b.upper) * (1.0 + gamma(8)))
}

/// Whether the closed form reads the two walls as tangent and nothing else, `w` as far as
/// `far` of the vertex (the rule's 3).
fn touching(
    (w, far): (Face<'_>, f64),
    g: Face<'_>,
    (allowed, res): (f64, Resolution),
    budget: &mut Budget,
) -> Result<bool, Halt> {
    let (Some(we), Some(ge)) = (w.uv_box(), g.uv_box()) else {
        return Ok(false);
    };
    if !far.is_finite() {
        return Ok(false);
    }
    let Some(we) = grown_to_hold(w.surface(), we, 2.0 * far + allowed) else {
        return Ok(false);
    };
    let Some(reach) = Accuracy::new(Length::from_mm(allowed)) else {
        return Ok(false);
    };
    budget.charge(1).map_err(|_| Halt::Exhausted)?;
    let met = analytic::intersect(w.surface(), &we, g.surface(), &ge, [reach; 2], res);
    Ok(match met {
        Closed::Solved(Intersection::Pieces { curves, .. }) => {
            !curves.is_empty() && curves.iter().all(|c| c.contact == Contact::Tangent)
        }
        _ => false,
    })
}

/// The stretches of `it` from the point nearest the vertex at `v` proved within `allowed` of
/// `wall`, beside one of its `rims` (the rule's 1, 2 and 4), in order: one, or two at the ends of a closed curve that starts at the vertex.
fn within(
    it: &Item<'_>,
    v: Point3,
    (wall, rims): (&Surface, &[(&Curve, &Extent1d)]),
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Extent1d>, Halt> {
    let Ok(read) = it.curve.invert(v, None) else {
        return Ok(Vec::new());
    };
    let foot = read.foot();
    let beside = |t: f64| {
        let p = it.curve.point(t);
        (rims.iter()).any(|(rim, over)| rim.invert(p, Some(over)).is_ok_and(|x| x.is_inside()))
    };
    let turns: &[f64] = match it.curve {
        Curve::Circle(_) | Curve::Ellipse(_) => &[-1.0, 0.0, 1.0],
        _ => &[0.0],
    };
    let mut holds = |lo: f64, hi: f64| -> Result<bool, Halt> {
        let Some(over) = Extent1d::new(lo, hi) else {
            return Ok(false);
        };
        match curve_surface_gap(it.curve, &over, wall, Aim::Against(allowed), budget, stop) {
            Ok(gap) => Ok(gap.exceeds(allowed) == Some(false)),
            Err(GapError::Undecided { why, .. }) => match why {
                Short::Stopped => Err(Halt::Cancelled),
                Short::Exhausted(_) => Err(Halt::Exhausted),
                _ => Ok(false),
            },
            Err(_) => Ok(false),
        }
    };
    let mut out: Vec<Extent1d> = Vec::new();
    for turn in turns {
        let at = foot.at + turn * core::f64::consts::TAU;
        if at < it.s0 || at > it.s1 {
            continue;
        }
        let mut far = [at; 2];
        for (end, (to, sign)) in far.iter_mut().zip([(it.s0, -1.0), (it.s1, 1.0)]) {
            let whole = (to - at).abs();
            // The longest stretch that holds, by halving from the whole of the item, then
            // between the last that failed and the first that held.
            let mut good = 0.0;
            let mut bad = whole;
            for _ in 0..STEPS {
                let try_ = if good == 0.0 {
                    bad * 0.5
                } else {
                    0.5 * (good + bad)
                };
                let x = at + sign * try_;
                if beside(x) && holds(at.min(x), at.max(x))? {
                    good = try_;
                } else {
                    bad = try_;
                }
            }
            *end = at + sign * good;
        }
        let [lo, hi] = far;
        if lo < hi {
            out.extend(Extent1d::new(lo, hi));
        }
    }
    out.sort_by(|x, y| x.min().total_cmp(&y.min()));
    Ok(out)
}
