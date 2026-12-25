// Written for solidcorex. Apache-2.0.
//! The difference of two spindle tori's implicit forms (rows PF7135, PF7136, PF8449): the field a
//! seam of one spindle part is read against another by ([`super::spindle_edge`]).
//!
//! With `y = x - o_A`, a torus's form is `F = S^2 - 4 R^2 rho^2`, `S = |y|^2 + R^2 - r^2`,
//! `rho` the distance from its axis. On `A` itself `F_A = 0`, so there `F_B = 0` exactly where
//!
//! `D = F_B - F_A = 0`,
//!
//! and `D` is a cubic at every angle: the quartic terms are equal. Two spindles a hair apart
//! have `F_B` tiny all over `A`, a difference of terms of the size of `r^4`, and its rounding
//! hides the curve. Every coefficient of `D` is itself a difference of the two definitions, is
//! formed exactly here ([`Expansion`]) and rounded once, so `D` over its own size is known to a
//! few units in its last place however near the two are. There is one form for the whole
//! family, from a hair to square axes; nothing here asks whether radii, centres or axes agree.
//!
//! With `d = o_B - o_A`, the axes `a` and `b` (of any length), `N = |a|^2 |b|^2` and
//! `s = |d|^2 + (R_B^2 - R_A^2) - (r_B^2 - r_A^2)`,
//!
//! `N D = (l . y + k) |y|^2 + y . Q y + m . y + c`,
//!
//! | coefficient | value |
//! |---|---|
//! | `l` | `-4 N d` |
//! | `k` | `2 N s` |
//! | `Q` | `4 N d d' + 4 R_B^2 \|a\|^2 b b' - 4 R_A^2 \|b\|^2 a a' - 4 N (R_B^2 - R_A^2) I` |
//! | `m` | `4 N (2 R_B^2 - s - R_A^2 + r_A^2) d - 8 R_B^2 \|a\|^2 (b . d) b` |
//! | `c` | `N (s^2 + 2 (R_A^2 - r_A^2) s - 4 R_B^2 \|d\|^2) + 4 R_B^2 \|a\|^2 (b . d)^2` |
//!
//! all times one power of two that brings the largest term at the tori's size near 1.
//!
//! `F_B` vanishes on the apple and on the lemon. Which one a point is by is told by the sign of
//! `S_B` (`S = +2 R rho` on the apple, `-2 R rho` on the lemon), equal only at the two apexes.
//! `D`'s sign does not tell inside from outside: it is positive in the lemon and again outside
//! the apple.

use scx_algo::bernstein::Bounded;
use scx_num::expansion::Expansion;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_surface::{SpindleTorus, TorusPart};

use super::implicit::times;
use super::net::up;

/// Two spindle parts' recorded tori, in the caller's order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpindlePair {
    tori: [SpindleTorus; 2],
}

impl SpindlePair {
    /// The pair of `tori`. `None` for a torus that is no spindle (`0 < R < r` finite, an axis unit
    /// to `1e-6`).
    #[must_use]
    pub fn new(tori: [SpindleTorus; 2]) -> Option<Self> {
        let sound = |t: &SpindleTorus| {
            let ok = t.major > 0.0 && t.minor > t.major && t.minor.is_finite();
            let at = [t.origin.x, t.origin.y, t.origin.z];
            ok && at.iter().all(|x| x.is_finite())
                && (t.axis.length_squared() - 1.0).abs() <= 1e-6
                && t.within >= 0.0
                && t.within.is_finite()
        };
        tori.iter().all(sound).then_some(Self { tori })
    }

    /// The two tori.
    pub const fn tori(&self) -> &[SpindleTorus; 2] {
        &self.tori
    }
}

/// A torus in the coordinates `y = x - o_A`.
#[derive(Clone, Debug, PartialEq)]
struct Placed {
    centre: Vec3<Ivl>,
    axis: Vec3<Ivl>,
    big: Ivl,
    small: Ivl,
    part: TorusPart,
    /// How far the side's surface may lie from the torus.
    off: f64,
}

impl Placed {
    /// `S = |y - centre|^2 + R^2 - r^2` over the box `y`, and `y - centre`.
    fn power(&self, y: Vec3<Ivl>) -> (Ivl, Vec3<Ivl>) {
        let w = Vec3::new(
            y.x - self.centre.x,
            y.y - self.centre.y,
            y.z - self.centre.z,
        );
        let s = w.x.square()
            + w.y.square()
            + w.z.square()
            + (self.big - self.small) * (self.big + self.small);
        (s, w)
    }

    /// `|grad F|` over the box `y`, enclosed.
    fn slope(&self, y: Vec3<Ivl>) -> Ivl {
        self.normal(y).norm()
    }

    /// `grad F = 4 S w - 8 R^2 (w - (a . w) a / |a|^2)` over the box `y`, enclosed: along the
    /// torus's normal at a point of it.
    fn normal(&self, y: Vec3<Ivl>) -> Vec3<Ivl> {
        let (s, w) = self.power(y);
        let a = self.axis;
        let h = a.dot(w) / a.dot(a);
        let (four, eight) = (Ivl::from(4.0) * s, Ivl::from(8.0) * self.big.square());
        let part = |w: Ivl, a: Ivl| four * w - eight * (w - h * a);
        Vec3::new(part(w.x, a.x), part(w.y, a.y), part(w.z, a.z))
    }

    /// Whether every point of the box `y` is proved farther than `d` from the torus's part, by
    /// the sign of `S`: it is at most 0 on the lemon and at least 0 on the apple, and changes by
    /// at most `(2 |w| + d) d` over a step of `d`.
    fn past_part(&self, y: Vec3<Ivl>, d: f64) -> bool {
        let (s, w) = self.power(y);
        let d = Ivl::from(d);
        let step = ((Ivl::from(2.0) * Ivl::from(w.norm().hi) + d) * d).hi;
        match self.part {
            TorusPart::Lemon => s.lo > step,
            TorusPart::Apple => s.hi < -step,
        }
    }

    /// Whether `S` is proved of the part's own sign over the box.
    fn on_part(&self, y: Vec3<Ivl>) -> bool {
        let (s, _) = self.power(y);
        match self.part {
            TorusPart::Lemon => s.hi < 0.0,
            TorusPart::Apple => s.lo > 0.0,
        }
    }
}

/// The cubic `D` of a [`SpindlePair`] about its first torus's centre (module docs), its
/// coefficients exact.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Difference {
    l: [Expansion; 3],
    k: Expansion,
    /// `Q`'s entries, in the order of [`ENTRIES`].
    q: [Expansion; 6],
    m: [Expansion; 3],
    c: Expansion,
    /// What `F_B - F_A` was multiplied by.
    unit: Ivl,
    own: Placed,
    other: Placed,
}

/// The indices of a symmetric matrix's entries: the diagonal first.
const ENTRIES: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// The exact dot product.
fn dot(a: &[Expansion; 3], b: &[Expansion; 3]) -> Expansion {
    a.iter()
        .zip(b)
        .fold(Expansion::default(), |s, (x, y)| s.add(&x.mul(y)))
}

/// The sum of `terms`; `None` past the Bernstein limit.
fn sum(terms: &[Bounded]) -> Option<Bounded> {
    let (first, rest) = terms.split_first()?;
    rest.iter().try_fold(first.clone(), |s, t| s.add(t).ok())
}

impl Difference {
    /// The difference of `pair`'s two forms, its second's less its first's. `None` where every
    /// coefficient is exactly 0 (one torus, on which no place is told from another), or where the
    /// sizes leave the doubles.
    pub(super) fn of(pair: &SpindlePair) -> Option<Self> {
        let [ta, tb] = pair.tori();
        let ex = Expansion::of;
        let v = |p: Vec3| [ex(p.x), ex(p.y), ex(p.z)];
        let (oa, ob) = (ta.origin, tb.origin);
        let d = [
            Expansion::difference(ob.x, oa.x),
            Expansion::difference(ob.y, oa.y),
            Expansion::difference(ob.z, oa.z),
        ];
        let (a, b) = (v(ta.axis), v(tb.axis));
        let sq = |x: f64| ex(x).mul(&ex(x));
        let (ra2, rb2) = (sq(ta.major), sq(tb.major));
        let (sa2, sb2) = (sq(ta.minor), sq(tb.minor));
        let (na, nb) = (dot(&a, &a), dot(&b, &b));
        let n = na.mul(&nb);
        let dr = rb2.sub(&ra2);
        let dd = dot(&d, &d);
        let bd = dot(&b, &d);
        let s = dd.add(&dr).sub(&sb2.sub(&sa2));
        let ca = ra2.sub(&sa2);
        let (two, four) = (ex(2.0), ex(4.0));
        let four_n = four.mul(&n);
        let four_b = four.mul(&rb2).mul(&na);
        let four_a = four.mul(&ra2).mul(&nb);
        let l = d.each_ref().map(|d| four_n.mul(d).neg());
        let k = two.mul(&n).mul(&s);
        let at = |v: &[Expansion; 3], i: usize| v.get(i).cloned().unwrap_or_default();
        let q = ENTRIES.map(|(i, j)| {
            let e = four_n
                .mul(&at(&d, i))
                .mul(&at(&d, j))
                .add(&four_b.mul(&at(&b, i)).mul(&at(&b, j)))
                .sub(&four_a.mul(&at(&a, i)).mul(&at(&a, j)));
            if i == j { e.sub(&four_n.mul(&dr)) } else { e }
        });
        let along = four_n.mul(&two.mul(&rb2).sub(&s).sub(&ca));
        let turned = two.mul(&four_b).mul(&bd);
        let m = [0, 1, 2].map(|i| along.mul(&at(&d, i)).sub(&turned.mul(&at(&b, i))));
        let c = n
            .mul(
                &s.mul(&s)
                    .add(&two.mul(&ca).mul(&s))
                    .sub(&four.mul(&rb2).mul(&dd)),
            )
            .add(&four_b.mul(&bd).mul(&bd));
        // The largest term at the tori's size, and the power of two that brings it to 1..2.
        let size = ta.minor.max(tb.minor);
        let read = |x: &Expansion| x.enclosure().mag();
        let most = |x: &[Expansion]| x.iter().map(read).fold(0.0, f64::max);
        let top = [
            most(&l) * size * size * size,
            read(&k) * size * size,
            most(&q) * size * size,
            most(&m) * size,
            read(&c),
        ]
        .into_iter()
        .fold(0.0_f64, f64::max);
        let power = f64::from_bits(top.to_bits() & 0x7ff0_0000_0000_0000);
        let one = 1.0 / power;
        if !(top > 0.0 && top.is_finite() && power.is_normal() && one.is_normal()) {
            return None;
        }
        let one = ex(one);
        let coef = |x: &Expansion| x.mul(&one);
        let place = |t: &SpindleTorus, centre: [Ivl; 3]| {
            let [x, y, z] = centre;
            Placed {
                centre: Vec3::new(x, y, z),
                axis: t.axis.map(Ivl::from),
                big: Ivl::from(t.major),
                small: Ivl::from(t.minor),
                part: t.part,
                off: t.within,
            }
        };
        Some(Self {
            l: l.each_ref().map(coef),
            k: coef(&k),
            q: q.each_ref().map(coef),
            m: m.each_ref().map(coef),
            c: coef(&c),
            unit: n.mul(&one).enclosure(),
            own: place(ta, [Ivl::from(0.0); 3]),
            other: place(tb, d.each_ref().map(Expansion::enclosure)),
        })
    }

    /// `W^3 D(c + z / W)` for `z` an arc's local coordinates about the exact point `c` and `W`
    /// its weights: the Taylor terms at `c`, their coefficients exact and rounded once.
    pub(super) fn about(
        &self,
        z: &[Bounded; 3],
        w: &Bounded,
        c: &[Expansion; 3],
    ) -> Option<Bounded> {
        let two = Expansion::of(2.0);
        let l = self.l.clone();
        let [xx, yy, zz, xy, xz, yz] = self.q.each_ref();
        let qc = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]].map(|r| {
            r.iter()
                .zip(c)
                .fold(Expansion::default(), |s, (q, c)| s.add(&q.mul(c)))
        });
        let cc = dot(c, c);
        let lc = dot(&l, c).add(&self.k);
        let mut at_c = lc.mul(&cc).add(&dot(&qc, c)).add(&self.c);
        let mut grad = [(); 3].map(|()| Expansion::default());
        for ((((g, l), c), q), m) in grad.iter_mut().zip(&l).zip(c).zip(&qc).zip(&self.m) {
            at_c = at_c.add(&m.mul(c));
            *g = l.mul(&cc).add(&two.mul(&lc).mul(c)).add(&two.mul(q)).add(m);
        }
        let [z0, z1, z2] = z;
        let along = |x: &[Expansion; 3]| -> Option<Bounded> {
            let [x0, x1, x2] = x;
            sum(&[times(z0, x0)?, times(z1, x1)?, times(z2, x2)?])
        };
        let sq = |b: &Bounded| b.mul(b).ok();
        let size = sum(&[sq(z0)?, sq(z1)?, sq(z2)?])?;
        let lz = along(&l)?;
        let mut second = vec![times(&size, &lc)?, lz.mul(&along(c)?).ok()?.scale(2.0)];
        for (q, (i, j)) in self.q.iter().zip(ENTRIES) {
            let zz = z.get(i)?.mul(z.get(j)?).ok()?;
            let zz = times(&zz, q)?;
            second.push(if i == j { zz } else { zz.scale(2.0) });
        }
        let w2 = sq(w)?;
        let g = sum(&[
            times(&w2.mul(w).ok()?, &at_c)?,
            along(&grad)?.mul(&w2).ok()?,
            sum(&second)?.mul(w).ok()?,
            lz.mul(&size).ok()?,
        ])?;
        g.is_finite().then_some(g)
    }

    /// Past what `|D|` a point in the box `y` within `off` of the first torus is proved farther than
    /// `tol` from the second surface: within `tol` of it, it is within that and the surface's own
    /// distance of the torus `B`, so `|F_B|` is at most `|grad F_B|` times both, `|F_A|` is at most
    /// `|grad F_A| off`, and `D = F_B - F_A`. The first surface's own distance is counted too, so
    /// that `y` may be read off either. Each gradient is the largest over all the way travelled, so
    /// over the box `y` grown by it: beside a tip it grows from 0.
    pub(super) fn past(&self, y: [Ivl; 3], tol: f64, off: f64) -> f64 {
        let [y0, y1, y2] = y;
        let y = Vec3::new(y0, y1, y2);
        let i = Ivl::from;
        let part = |t: &Placed, way: Ivl| {
            let e = Ivl::new(-way.hi, way.hi);
            i(t.slope(Vec3::new(y.x + e, y.y + e, y.z + e)).hi) * way
        };
        let own = part(&self.own, i(self.own.off) + i(off));
        let other = part(&self.other, i(tol) + i(self.other.off) + i(off));
        up((self.unit * (other + own)).hi)
    }

    /// Whether every zero of the second torus's form in the box `y` is proved on its own part.
    pub(super) fn on_other_part(&self, y: [Ivl; 3]) -> bool {
        let [y0, y1, y2] = y;
        self.other.on_part(Vec3::new(y0, y1, y2))
    }

    /// Whether every point in the box `y` within `delta` of the first torus is proved farther than `tol` from the
    /// second surface, being by its torus's other part.
    pub(super) fn by_other_part(&self, y: [Ivl; 3], tol: f64, delta: f64) -> bool {
        let [y0, y1, y2] = y;
        let d = up(tol + up(self.other.off + delta));
        self.other.past_part(Vec3::new(y0, y1, y2), d)
    }
}

#[cfg(test)]
#[path = "tests/difference.rs"]
mod tests;
