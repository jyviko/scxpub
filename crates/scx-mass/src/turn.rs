// Written for solidcorex. Apache-2.0.
//! An integral cut where the surface's normal turns over (PF6861).
//!
//! The area's integrand `|S_u x S_v|` has a crease, `|x|`'s shape, along a line on which the
//! normal passes through zero and comes out the other way (a sheet that folds back over
//! itself). A rule whose nodes all lie to one side of the crease integrates the smooth function
//! it sees there; so does the rule it is judged by, and the two agree on a wrong value. That
//! happens wherever the crease falls between a piece's end and its outermost node, however the
//! piece came to be cut: halving toward a crease can leave one there too.
//!
//! So a range's normals are compared from node to node and on to its two ends, which are read
//! for this alone, and where two neighbours point apart the range is cut at the turn between
//! them, found by root finding on the normals. Each part is then smooth to its end.
//!
//! - What a turn too slight to cut for can hide from the rules, and what is left between the
//!   two sides of a turn where the root finding stops, is added to the stated error.
//! - The inner integral compares the normal itself. The outer one's value bends where the
//!   crease comes to an end of an inner window, so it compares the normals at those ends.
//! - Two turns between neighbouring nodes leave the normals pointing alike and stay unseen,
//!   and so does a crease that closes on itself between the ends of a window.
//! - The planes, cylinders, cones, spheres and tori have no turn inside a face, and a volume's
//!   integrand has no crease: both are integrated as they are.

use scx_num::vector3d::Vec3;

use crate::kronrod::{self, Fail, MAX_COMPONENTS, Meter, Rule, Sample, Tol};
use crate::rounding::larger;

/// The most cuts one range gets. A sheet folded more often in one span is halved as any other
/// integrand, and what its ends may hide is stated.
const MAX_CUTS: u32 = 64;
/// The most steps to a turn: bisection alone, every third step, comes to its rounding.
const MAX_STEPS: u32 = 180;
/// The share of the piece's tolerance that may be left between the two sides of a turn.
const PLACED: f64 = 1.0 / 16.0;
/// A range at most this part of its place wide holds nothing but roundings.
const ROUNDINGS: f64 = 1e-13;

/// The normals read at one parameter, each times the measure it stands for in the integral
/// there, in one order at every parameter of a range.
pub(crate) trait Row: Clone + Default {
    /// Makes room for a new read.
    fn clear(&mut self);
    fn normals(&self) -> &[Vec3];
}

/// The one normal an inner integral reads.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct One([Vec3; 1]);

impl One {
    pub(crate) fn set(&mut self, n: Vec3) {
        self.0 = [n];
    }

    pub(crate) const fn get(self) -> Vec3 {
        let [n] = self.0;
        n
    }
}

impl Row for One {
    fn clear(&mut self) {}

    fn normals(&self) -> &[Vec3] {
        &self.0
    }
}

/// An outer integral's: one of each end of each inner window.
impl Row for Vec<Vec3> {
    fn clear(&mut self) {
        Self::clear(self);
    }

    fn normals(&self) -> &[Vec3] {
        self
    }
}

/// Which end of a range normals are read at: from inside it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum End {
    Start,
    Stop,
    /// A place inside the range.
    Inside,
}

/// How a range is watched for turns.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Watch {
    /// How many of the first components are area terms, the area itself first; none: not
    /// watched.
    pub(crate) areas: usize,
    /// A bound of the size of the point the others weigh the area by.
    pub(crate) size: f64,
    /// The degree of the normals along the range where they are polynomials: how far they can
    /// move past the outermost node is then bounded by their size at the nodes.
    pub(crate) degree: Option<usize>,
}

/// Two neighbouring reads.
type Pair<R> = ((f64, R), (f64, R));

/// Whether `a` and `b` point apart.
fn apart(a: &Vec3, b: &Vec3) -> bool {
    a.dot(*b) < 0.0
}

/// What the turns between the rows `from`, at a node, and `to`, at the range's end `gap` on, can
/// hide from a rule with no node between them. A normal running straight from `a` to `-b` meets
/// zero `b gap / (a + b)` before the end; the rule sees it run on there with its sign, and
/// misses twice the triangle past the zero.
fn hidden(from: &[Vec3], to: &[Vec3], gap: f64) -> f64 {
    from.iter()
        .zip(to)
        .filter(|(a, b)| apart(a, b))
        .map(|(a, b)| {
            let (a, b) = (a.length(), b.length());
            b * b * gap / (a + b)
        })
        .sum()
}

/// The size of the integral between two nodes `gap` apart over the normals that turn over there.
fn turned(from: &[Vec3], to: &[Vec3], gap: f64) -> f64 {
    from.iter()
        .zip(to)
        .filter(|(a, b)| apart(a, b))
        .map(|(a, b)| (a.length() + b.length()) * gap)
        .sum()
}

/// The first pass of each rule over one part: its nodes in the rule's order, the centre, then
/// each pair outward.
struct Pass<R> {
    /// The nearest reads to the left and to the right of what is read next.
    left: (f64, R),
    right: (f64, R),
    now: R,
    /// The nodes read of the rule, and which rule it is.
    read: u64,
    rule: usize,
    centre: f64,
    /// The largest normal read, squared.
    most: f64,
    /// What a turn may weigh and not be cut for.
    held: f64,
    /// What turns not cut for can hide.
    hidden: f64,
    found: Option<Pair<R>>,
}

impl<R: Row> Pass<R> {
    fn new(held: f64) -> Self {
        Self {
            left: (0.0, R::default()),
            right: (0.0, R::default()),
            now: R::default(),
            read: 0,
            rule: 0,
            centre: 0.0,
            most: 0.0,
            held,
            hidden: 0.0,
            found: None,
        }
    }

    /// Takes the row read at the node `x`; [`Fail::Cut`] where it turns over from its neighbour.
    fn node(&mut self, x: f64) -> Result<(), Fail> {
        let size = |r: &R| r.normals().iter().fold(0.0, |m, n| larger(n.dot(*n), m));
        self.read += 1;
        if self.read == 1 {
            self.centre = x;
            self.hidden = 0.0;
            self.most = size(&self.now);
            self.left = (x, self.now.clone());
            self.right = (x, self.now.clone());
            return Ok(());
        }
        if self.now.normals().is_empty() {
            // (a trim standing still along its range there weighs nothing: the next is compared
            // with the read before it)
            return Ok(());
        }
        self.most = larger(size(&self.now), self.most);
        let before = x < self.centre;
        let side = if before {
            &mut self.left
        } else {
            &mut self.right
        };
        let gap = (x - side.0).abs();
        if side.1.normals().len() == self.now.normals().len()
            && turned(side.1.normals(), self.now.normals(), gap) > self.held
        {
            let (near, far) = (side.clone(), (x, self.now.clone()));
            self.found = Some(if before { (far, near) } else { (near, far) });
            return Err(Fail::Cut);
        }
        std::mem::swap(&mut side.1, &mut self.now);
        side.0 = x;
        Ok(())
    }

    /// Compares the outermost nodes of `rule` with the normals at the ends of `part` no turn was
    /// cut at, and keeps what it reads there in their place.
    fn ends<C, N>(
        &mut self,
        part: Part,
        rule: &Rule,
        watch: Watch,
        (cx, normals): (&mut C, &mut N),
        meter: &mut Meter<'_>,
    ) -> Result<(), Fail>
    where
        N: FnMut(&mut C, f64, End, &mut R, &mut Meter<'_>) -> Result<(), Fail>,
    {
        // A polynomial of degree `d` on `[-1, 1]` has a slope of at most `d^2` times its size
        // there (Markov); the size is a little over the largest at the nodes.
        let reach = watch.degree.map_or(f64::INFINITY, |d| {
            let d = d as f64;
            1.1 * d * d * rule.past_last_node()
        });
        let least = reach * reach * self.most;
        for (at, end, cut) in [
            (part.ends.0, End::Start, part.cut.0),
            (part.ends.1, End::Stop, part.cut.1),
        ] {
            let side = if end == End::Start {
                &self.left
            } else {
                &self.right
            };
            if cut || side.1.normals().iter().all(|n| n.dot(*n) > least) {
                continue;
            }
            self.now.clear();
            normals(cx, at, end, &mut self.now, meter)?;
            let hides = hidden(side.1.normals(), self.now.normals(), (at - side.0).abs());
            if hides > self.held {
                let (near, far) = (side.clone(), (at, self.now.clone()));
                self.found = Some(if end == End::Start {
                    (far, near)
                } else {
                    (near, far)
                });
                return Err(Fail::Cut);
            }
            self.hidden += hides;
            let side = if end == End::Start {
                &mut self.left
            } else {
                &mut self.right
            };
            std::mem::swap(&mut side.1, &mut self.now);
            side.0 = at;
        }
        Ok(())
    }
}

/// Part of the range: its ends, and whether each is a turn it was cut at.
#[derive(Clone, Copy)]
struct Part {
    ends: (f64, f64),
    cut: (bool, bool),
}

/// [`kronrod::integrate`] of `sample`, the range cut where its normals turn over as `watch` says
/// (module docs). Given a row, `sample` writes its normals there too; `normals` reads them alone,
/// at the places the last sample read them. Both work in `cx`. Gives the normals at the range's
/// start and end, or at its outermost nodes where the ends, pointing alike, were not read; none
/// where it was not watched or not read up to there.
// perf: the normals at a range's two ends, where the outermost nodes' do not rule a turn out:
// up to 2 surface reads beside an inner rule's 15, and 4 a window beside an outer rule's 105.
// A part with a turn is integrated again from its cuts: what was read of it up to there is
// dropped, at most one pass of each rule.
#[allow(clippy::too_many_arguments)]
pub(crate) fn integrate<R, C, S, N>(
    rules: &[&Rule],
    (start, stop): (f64, f64),
    tol: Tol<'_>,
    watch: Watch,
    value: &mut [f64],
    error: &mut [f64],
    meter: &mut Meter<'_>,
    cx: &mut C,
    mut sample: S,
    mut normals: N,
) -> Result<(Option<R>, Option<R>), Fail>
where
    R: Row,
    S: FnMut(&mut C, f64, Sample<'_>, Option<&mut R>, &mut Meter<'_>) -> Result<(), Fail>,
    N: FnMut(&mut C, f64, End, &mut R, &mut Meter<'_>) -> Result<(), Fail>,
{
    let width = stop - start;
    let watched = watch.areas > 0 && width > ROUNDINGS * start.abs().max(stop.abs());
    if !watched {
        let whole = |x, out: Sample<'_>, m: &mut Meter<'_>| sample(cx, x, out, None, m);
        kronrod::integrate(rules, (start, stop), tol, value, error, meter, whole)?;
        return Ok((None, None));
    }
    let held = tol.accuracy * tol.floor.first().copied().unwrap_or(0.0);
    let mut whole = Some(Part {
        ends: (start, stop),
        cut: (false, false),
    });
    let mut parts = Vec::new();
    let mut cuts = 0;
    let mut at_ends = (None, None);
    let mut stated = 0.0;
    let mut floor = [0.0; MAX_COMPONENTS];
    while let Some(part) = whole.take().or_else(|| parts.pop()) {
        let (a, b) = part.ends;
        let share = if cuts == 0 { 1.0 } else { (b - a) / width };
        let of_part = if cuts == 0 {
            tol
        } else {
            for (s, t) in floor.iter_mut().zip(tol.floor) {
                *s = t * share;
            }
            Tol {
                floor: floor.get(..tol.floor.len()).unwrap_or_default(),
                ..tol
            }
        };
        let mut pass = Pass::<R>::new(if cuts < MAX_CUTS {
            held * share
        } else {
            f64::INFINITY
        });
        let done = kronrod::integrate(rules, (a, b), of_part, value, error, meter, |x, out, m| {
            let rule = rules.get(pass.rule);
            let row = rule.map(|_| {
                pass.now.clear();
                &mut pass.now
            });
            sample(cx, x, out, row, m)?;
            let Some(rule) = rule else {
                return Ok(());
            };
            pass.node(x)?;
            if pass.read == rule.evaluations() {
                pass.read = 0;
                pass.rule += 1;
                pass.ends(part, rule, watch, (&mut *cx, &mut normals), m)?;
            }
            Ok(())
        });
        match (done, pass.found.take()) {
            (Err(Fail::Cut), Some(pair)) => {
                cuts += 1;
                let (first, last, left) =
                    places(&pair, held * share, (&mut *cx, &mut normals), meter)?;
                stated += left;
                parts.push(Part {
                    ends: (last, b),
                    cut: (true, part.cut.1),
                });
                if first < last {
                    parts.push(Part {
                        ends: (first, last),
                        cut: (true, true),
                    });
                }
                parts.push(Part {
                    ends: (a, first),
                    cut: (part.cut.0, true),
                });
            }
            (done, _) => {
                done?;
                stated += pass.hidden;
                if pass.rule > 0 {
                    if a == start {
                        at_ends.0 = Some(pass.left.1);
                    }
                    if b == stop {
                        at_ends.1 = Some(pass.right.1);
                    }
                }
            }
        }
    }
    for (i, e) in error.iter_mut().take(watch.areas).enumerate() {
        *e += stated * if i == 0 { 1.0 } else { watch.size };
    }
    Ok(at_ends)
}

/// The first and the last place between the reads of `pair` where one of their normals turns
/// over, one place where a crease lies square across the range, and what is left between the two
/// sides of them.
fn places<R, C, N>(
    pair: &Pair<R>,
    held: f64,
    (cx, normals): (&mut C, &mut N),
    meter: &mut Meter<'_>,
) -> Result<(f64, f64, f64), Fail>
where
    R: Row,
    N: FnMut(&mut C, f64, End, &mut R, &mut Meter<'_>) -> Result<(), Fail>,
{
    let ((lo, from), (hi, to)) = pair;
    let (from, to) = (from.normals(), to.normals());
    let least = held / from.len().max(1) as f64;
    // where each turns, read straight between the two: only to choose the two to place
    let guess = |i: usize| -> Option<f64> {
        let (a, b) = (from.get(i)?, to.get(i)?);
        let (la, lb) = (a.length(), b.length());
        (apart(a, b) && (la + lb) * (hi - lo) > least).then(|| la / (la + lb))
    };
    let turning = || (0..from.len()).filter_map(|i| Some((guess(i)?, i)));
    let by_place = |a: &(f64, usize), b: &(f64, usize)| a.0.total_cmp(&b.0);
    let (Some((_, i)), Some((_, j))) = (turning().min_by(by_place), turning().max_by(by_place))
    else {
        return Err(Fail::Step);
    };
    let (first, mut left) = place(pair, i, held, (&mut *cx, &mut *normals), meter)?;
    if i == j {
        return Ok((first, first, left));
    }
    let (last, more) = place(pair, j, held, (cx, normals), meter)?;
    left += more;
    Ok((first.min(last), first.max(last), left))
}

/// Where entry `i` of the rows of `pair` turns over, and a bound of the integral of its size
/// between the two sides it was found from: the root of its product with the difference of the
/// two reads, which goes from below zero to above it, by regula falsi (Illinois), every third
/// step a halving.
fn place<R, C, N>(
    ((lo, from), (hi, to)): &Pair<R>,
    i: usize,
    held: f64,
    (cx, normals): (&mut C, &mut N),
    meter: &mut Meter<'_>,
) -> Result<(f64, f64), Fail>
where
    R: Row,
    N: FnMut(&mut C, f64, End, &mut R, &mut Meter<'_>) -> Result<(), Fail>,
{
    let entry = |r: &R| r.normals().get(i).copied().ok_or(Fail::NotFinite);
    let (a, b) = (entry(from)?, entry(to)?);
    let way = b - a;
    let (mut l, mut sl, mut gl) = (*lo, a.length(), a.dot(way));
    let (mut r, mut sr, mut gr) = (*hi, b.length(), b.dot(way));
    // which side the last step moved: the other's value is halved if it moves again
    let mut moved_left = None;
    let mut row = R::default();
    for step in 0..MAX_STEPS {
        if (sl + sr) * (r - l) <= PLACED * held {
            break;
        }
        let mid = 0.5 * (l + r);
        if !(l < mid && mid < r) {
            break;
        }
        let falsi = l - gl * (r - l) / (gr - gl);
        let x = if step % 3 == 2 || !(l < falsi && falsi < r) {
            mid
        } else {
            falsi
        };
        row.clear();
        normals(cx, x, End::Inside, &mut row, meter)?;
        let n = entry(&row)?;
        let g = n.dot(way);
        if g <= 0.0 {
            (l, sl, gl) = (x, n.length(), g);
            if moved_left == Some(true) {
                gr *= 0.5;
            }
            moved_left = Some(true);
        } else {
            (r, sr, gr) = (x, n.length(), g);
            if moved_left == Some(false) {
                gl *= 0.5;
            }
            moved_left = Some(false);
        }
    }
    Ok((if sl <= sr { l } else { r }, (sl + sr) * (r - l)))
}
