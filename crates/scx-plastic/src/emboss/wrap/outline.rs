// Written for solidcorex. Apache-2.0.
//! A partial wall's boundary read exactly in wall coordinates (arc length `x` round the wall
//! from the line of contact, height `y` along the axis), so a profile on a wall that a
//! slanted flat, a slot or a notch bounds is checked against the cut's own edges (PF114,
//! #24713; the pin's `WallEdge`, `WallLoop`, `wall_outline`, `on_face` and `holds`).
//!
//! The edges a cut leaves on a wall are graphs over `x` or stand along `y`: a line along the
//! axis, a circle round it (one height), and the ellipse of a plane across it, kept as the
//! cosine it unrolls to ([`Wave`]), not as chords. A point's side of any of them is decided by
//! comparing heights at its `x`.

use core::f64::consts::TAU;

use scx_bodyq::{Near, Wave, angle_about, circle_round_axis, ellipse_on_wall, line_along_axis};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Point3;
use scx_planar::{Place, Region, Segment};

use super::{Laid, Wall, segments};

/// The most edge uses a wall's boundary is read over (the pin's).
const MAX_EDGES: usize = 4096;
/// The steps an arc or an ellipse is followed round the axis by, each well under half a turn
/// for any edge of a wall in one piece (the pin's).
const SWEEP_STEPS: u32 = 16;
/// The halvings a profile segment and an edge are compared by before they are taken to meet
/// (the pin's).
const MEET_HALVINGS: usize = 256;

/// One edge of a wall's boundary in wall coordinates.
#[derive(Debug, Clone, Copy)]
pub(super) enum WallEdge {
    /// A line along the axis (`a.x == b.x`) or a circle round it (one height).
    Line(Vec2, Vec2),
    /// A plane's cut across the wall from `xa` to `xb` (either order).
    Wave { xa: f64, xb: f64, wave: Wave },
}

impl WallEdge {
    fn height(&self, x: f64) -> f64 {
        match *self {
            Self::Line(a, b) => a.y + (b.y - a.y) * (x - a.x) / (b.x - a.x),
            Self::Wave { wave, .. } => wave.height(x),
        }
    }

    /// One of its ends.
    fn start(&self) -> Vec2 {
        match *self {
            Self::Line(a, _) => a,
            Self::Wave { xa, wave, .. } => Vec2::new(xa, wave.height(xa)),
        }
    }

    fn xs(&self) -> (f64, f64) {
        let (a, b) = match *self {
            Self::Line(a, b) => (a.x, b.x),
            Self::Wave { xa, xb, .. } => (xa, xb),
        };
        (a.min(b), a.max(b))
    }

    fn shifted(&self, dx: f64) -> Self {
        match *self {
            Self::Line(a, b) => Self::Line(a + Vec2::new(dx, 0.0), b + Vec2::new(dx, 0.0)),
            Self::Wave { xa, xb, wave } => Self::Wave {
                xa: xa + dx,
                xb: xb + dx,
                // the height repeats every turn: a whole turn's shift keeps the wave
                wave,
            },
        }
    }

    /// The box round the edge, exact: a wave's extremes are where its derivative is zero.
    pub(super) fn bounds(&self) -> (Vec2, Vec2) {
        match *self {
            Self::Line(a, b) => (
                Vec2::new(a.x.min(b.x), a.y.min(b.y)),
                Vec2::new(a.x.max(b.x), a.y.max(b.y)),
            ),
            Self::Wave { xa, xb, wave } => {
                let [lo, hi, zl, zh] = wave.bounds(xa, xb);
                (Vec2::new(lo, zl), Vec2::new(hi, zh))
            }
        }
    }

    /// The edge cut in two at the middle of its `x` (a line at its middle).
    fn halves(&self) -> (Self, Self) {
        match *self {
            Self::Line(a, b) => {
                let m = (a + b) * 0.5;
                (Self::Line(a, m), Self::Line(m, b))
            }
            Self::Wave { xa, xb, wave } => {
                let m = 0.5 * (xa + xb);
                (
                    Self::Wave { xa, xb: m, wave },
                    Self::Wave { xa: m, xb, wave },
                )
            }
        }
    }
}

/// A loop of a wall's boundary.
#[derive(Debug, Clone)]
pub(super) struct WallLoop {
    pub(super) edges: Vec<WallEdge>,
}

impl WallLoop {
    fn shifted(&self, dx: f64) -> Self {
        Self {
            edges: self.edges.iter().map(|e| e.shifted(dx)).collect(),
        }
    }

    /// Whether `p` is inside: a ray up from it crosses an odd number of edges.
    fn contains(&self, p: Vec2) -> bool {
        self.edges
            .iter()
            .filter(|e| {
                let (lo, hi) = e.xs();
                lo <= p.x && p.x < hi && e.height(p.x) > p.y
            })
            .count()
            % 2
            == 1
    }
}

/// Whether wall point `p` is on the face whose loops are `loops` (the outer loop first).
fn on_face(loops: &[WallLoop], p: Vec2) -> bool {
    loops.first().is_some_and(|o| o.contains(p)) && !loops.iter().skip(1).any(|h| h.contains(p))
}

/// The angle of `p` about the wall's axis, from its line of contact towards `round`.
fn angle(w: &Wall, p: Point3) -> f64 {
    angle_about(p, w.o, w.axis, w.radial, w.round)
}

/// `d` taken into `(-pi, pi]`.
fn wrapped(d: f64) -> f64 {
    let d = d.rem_euclid(TAU);
    if d > TAU / 2.0 { d - TAU } else { d }
}

/// The wall face's boundary in wall coordinates, one loop per loop, the angle followed
/// continuously round each so a seam used twice closes it. `None` (the wall's shape is not
/// read) for an edge that is neither along the axis, round it, nor a plane's cut across it,
/// a pole, an ellipse whose cosine misses its own ends, or a boundary that winds round the
/// axis (no seam).
pub(super) fn read(body: &Brep, face: FaceId, w: &Wall, near: &Near) -> Option<Vec<WallLoop>> {
    let f = body.face(face)?;
    let r = Length::from_mm(w.r);
    let tol = near.coincidence().mm();
    let mut out = Vec::new();
    for lp in f.loops() {
        if lp.len() > MAX_EDGES {
            return None;
        }
        let mut points: Vec<Vec2> = Vec::new();
        let mut waves: Vec<Option<Wave>> = Vec::new();
        let mut running: Option<f64> = None;
        let mut first = None;
        for u in lp.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let (pa, pb) = (u.start().point(), u.end().point());
            let at = angle(w, pa);
            let start = running.map_or(at, |t| t + wrapped(at - t));
            let mut wave = None;
            let sweep = match curve {
                Curve::Line(_) => {
                    if !line_along_axis(pa, pb, w.axis, near).ok()? {
                        return None;
                    }
                    0.0
                }
                Curve::Circle(_) | Curve::Ellipse(_) => {
                    match curve {
                        Curve::Circle(c) => {
                            if !circle_round_axis(c, w.o, w.axis, r, near) {
                                return None;
                            }
                        }
                        Curve::Ellipse(el) => {
                            wave = Some(ellipse_on_wall(
                                el, w.o, w.axis, w.radial, w.round, r, near,
                            )?);
                        }
                        _ => {}
                    }
                    let (t0, t1) = (interval.min(), interval.max());
                    let mut sum = 0.0;
                    let mut prev = angle(w, curve.point(t0));
                    for k in 1..=SWEEP_STEPS {
                        let t = t0 + (t1 - t0) * f64::from(k) / f64::from(SWEEP_STEPS);
                        let a = angle(w, curve.point(t));
                        sum += wrapped(a - prev);
                        prev = a;
                    }
                    match u.sense() {
                        Sense::Forward => sum,
                        Sense::Reversed => -sum,
                    }
                }
                _ => return None,
            };
            first.get_or_insert(start);
            points.push(Vec2::new(start * w.r, (pa - w.o).dot(w.axis)));
            waves.push(wave);
            running = Some(start + sweep);
        }
        let (Some(f0), Some(end)) = (first, running) else {
            return None;
        };
        // a loop that winds round the axis has no seam to unroll at
        if ((end - f0) * w.r).abs() > tol {
            return None;
        }
        let n = points.len();
        let mut edges = Vec::new();
        for i in 0..n {
            let (Some(&a), Some(&c)) = (points.get(i), points.get((i + 1) % n)) else {
                continue;
            };
            match waves.get(i).copied().flatten() {
                Some(wave) => {
                    let edge = WallEdge::Wave {
                        xa: a.x,
                        xb: c.x,
                        wave,
                    };
                    // the cosine runs through both ends of its edge, or it is not this edge's
                    let miss = (edge.height(a.x) - a.y)
                        .abs()
                        .max((edge.height(c.x) - c.y).abs());
                    if miss > tol {
                        return None;
                    }
                    if c.x != a.x {
                        edges.push(edge);
                    }
                }
                None if a != c => edges.push(WallEdge::Line(a, c)),
                None => {}
            }
        }
        if edges.len() < 3 {
            return None;
        }
        out.push(WallLoop { edges });
    }
    Some(out)
}

/// The whole turns of a wall of radius `r` a point is looked for on, as shifts of the outline.
fn turns(r: f64) -> impl Iterator<Item = f64> {
    [0.0, -1.0, 1.0, -2.0, 2.0]
        .into_iter()
        .map(move |k| k * TAU * r)
}

/// Whether `region`, none of whose points tried is on the face, has none on it on any of the turns
/// [`placed`] looks on: its boundary clear of every edge of the face by `tol`, and the face not inside it.
/// `None` where the halvings run out before that is known.
pub(super) fn apart(
    loops: &[WallLoop],
    region: &Region,
    laid: &Laid,
    tol: f64,
    r: f64,
) -> Option<bool> {
    let mut known = Some(true);
    for dx in turns(r) {
        let loops: Vec<WallLoop> = loops.iter().map(|l| l.shifted(dx)).collect();
        for s in segments(region) {
            match crosses(&loops, s, laid, tol) {
                Some(true) => return Some(false),
                Some(false) => {}
                None => known = None,
            }
        }
        if encloses(&loops, region, laid) {
            return Some(false);
        }
    }
    known
}

/// Whether a loop of the face lies inside `region`, whose boundary is clear of them all; also where that
/// is not decided.
pub(super) fn encloses(loops: &[WallLoop], region: &Region, laid: &Laid) -> bool {
    loops
        .iter()
        .filter_map(|l| l.edges.first())
        .any(|e| region.classify(laid.back(e.start())) != Ok(Place::Outside))
}

/// The outline moved by the whole turns that put `probe` on the face (the wall repeats every
/// `tau r` round), or `None` when no such turn does.
pub(super) fn placed(loops: &[WallLoop], probe: Vec2, r: f64) -> Option<Vec<WallLoop>> {
    turns(r)
        .find(|dx| on_face(loops, Vec2::new(probe.x - dx, probe.y)))
        .map(|dx| loops.iter().map(|l| l.shifted(dx)).collect())
}

/// Whether wall point `p` is on the face of (already placed) `loops`.
pub(super) fn holds(loops: &[WallLoop], p: Vec2) -> bool {
    on_face(loops, p)
}

/// The outline's box: its arc length and height extents.
pub(super) fn extent(loops: &[WallLoop]) -> ((f64, f64), (f64, f64)) {
    let mut x = (f64::INFINITY, f64::NEG_INFINITY);
    let mut y = x;
    for (lo, hi) in loops.iter().flat_map(|l| &l.edges).map(WallEdge::bounds) {
        x = (x.0.min(lo.x), x.1.max(hi.x));
        y = (y.0.min(lo.y), y.1.max(hi.y));
    }
    (x, y)
}

/// A piece `[s0, s1]` of a profile segment, laid on the wall.
#[derive(Clone, Copy)]
struct Piece<'a> {
    seg: &'a Segment,
    s0: f64,
    s1: f64,
}

impl Piece<'_> {
    /// A box round the piece on the wall: its middle point padded by the most the segment's
    /// parameter can carry a point in half the piece (a bound on its speed: the length for
    /// an arc, a circle or an ellipse arc, three times the control polygon's for a
    /// cubic and `n` times for a Bezier of degree `n`, `2 (w + 1/4)` times for a hyperbola arc
    /// of weight `w`, `8 / (1 + w)^2` times for a held ellipse arc), through the laying's map.
    fn bounds(&self, laid: &Laid) -> (Vec2, Vec2) {
        // A straight piece's own box: beside an edge it runs level with, no halving parts the padded ones.
        if let Segment::Line { .. } = self.seg {
            let [a, b] = [self.s0, self.s1].map(|s| laid.point(self.seg.point_at(s)));
            return (
                Vec2::new(a.x.min(b.x), a.y.min(b.y)),
                Vec2::new(a.x.max(b.x), a.y.max(b.y)),
            );
        }
        let speed = match self.seg {
            Segment::Cubic { .. } => 3.0 * self.seg.length_bound(),
            // the hodograph's control points are `n` times the legs
            Segment::Bezier(b) => b.degree() as f64 * self.seg.length_bound(),
            // `C' = 2 (w (1-t)^2 a + w t^2 b + t (1-t) (a + b)) / D^2` for legs `a`, `b` and
            // `D = 1 + 2 (w - 1) t (1 - t)`. Above weight 1, `D >= 1`: at most `2 (w + 1/4)`
            // times the legs' sum. Below 1 (a held ellipse arc, PF1614), `D >= (1 + w) / 2`
            // and each leg's coefficient `w (1-t)^2 + t (1-t) <= 1 - t <= 1`: at most
            // `8 / (1 + w)^2` times the legs' sum.
            Segment::Conic { weight, .. } if *weight > 1.0 => {
                2.0 * (weight + 0.25) * self.seg.length_bound()
            }
            Segment::Conic { weight, .. } => {
                8.0 / ((1.0 + weight) * (1.0 + weight)) * self.seg.length_bound()
            }
            _ => self.seg.length_bound(),
        };
        let half = 0.5 * speed * (self.s1 - self.s0);
        let mid = laid.point(self.seg.point_at(0.5 * (self.s0 + self.s1)));
        let pad = Vec2::new(
            half * (laid.x.x.abs() + laid.y.x.abs()),
            half * (laid.x.y.abs() + laid.y.y.abs()),
        );
        (mid - pad, mid + pad)
    }

    fn halves(&self) -> (Self, Self) {
        let m = 0.5 * (self.s0 + self.s1);
        (Self { s1: m, ..*self }, Self { s0: m, ..*self })
    }
}

/// Whether the piece crosses `edge` or comes within `tol` of it: both boxes halved, the
/// larger first, until they part or are both within `tol`; out of `budget` halvings it is
/// taken to meet.
fn meets(edge: WallEdge, piece: Piece<'_>, laid: &Laid, tol: f64, budget: &mut usize) -> bool {
    let ((sl, sh), (el, eh)) = (piece.bounds(laid), edge.bounds());
    if sl.x > eh.x + tol || el.x > sh.x + tol || sl.y > eh.y + tol || el.y > sh.y + tol {
        return false;
    }
    let (ss, es) = ((sh - sl).length(), (eh - el).length());
    if (ss <= tol && es <= tol) || *budget == 0 {
        return true;
    }
    *budget -= 1;
    if ss >= es {
        let (a, b) = piece.halves();
        meets(edge, a, laid, tol, budget) || meets(edge, b, laid, tol, budget)
    } else {
        let (a, b) = edge.halves();
        meets(a, piece, laid, tol, budget) || meets(b, piece, laid, tol, budget)
    }
}

/// Whether profile segment `seg` stays clear by `tol` of every edge of the face.
pub(super) fn clear(loops: &[WallLoop], seg: &Segment, laid: &Laid, tol: f64) -> bool {
    crosses(loops, seg, laid, tol) == Some(false)
}

/// Whether profile segment `seg` comes within `tol` of an edge of the face; `None` where the halvings ran
/// out before that was known of one, and it comes to no other.
fn crosses(loops: &[WallLoop], seg: &Segment, laid: &Laid, tol: f64) -> Option<bool> {
    let whole = Piece {
        seg,
        s0: 0.0,
        s1: 1.0,
    };
    let mut known = Some(false);
    for &e in loops.iter().flat_map(|l| &l.edges) {
        let mut budget = MEET_HALVINGS;
        if meets(e, whole, laid, tol, &mut budget) {
            if budget > 0 {
                return Some(true);
            }
            known = None;
        }
    }
    known
}
