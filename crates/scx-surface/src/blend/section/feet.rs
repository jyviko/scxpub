// Written for solidcorex. Apache-2.0.
//! The feet's jets: each foot's curve as the ball shrinks towards the corner, to fourth
//! order at the station's own ball.
//!
//! For `tau` near 1 let `F_i(tau)` be the feet on the two supports of the ball of radius
//! `tau r` in the section's own plane, the one of the station's ball centre and two feet:
//! `S_i + tau r m_i` the same point for both (three equations) and that point on the plane
//! (one), whose normal is `m_1 x m_2` at the station. At `tau = 1` they are the station's
//! feet; for two planes `F_i(tau) = V + tau (F_i - V)` with `V` on the edge. For a ball of
//! one radius that normal is the tangent of its centre's line, which moves on both offset
//! surfaces, so the plane is the pin's (`gn_solve_station_with`, its leader the centre
//! line). It is not the spine's normal plane where the edge and the centre's line are not
//! parallel (row `PF5084`): the station is found in that one, and the ball shrinks in this. The section's form (`super::form`) takes the coefficients
//! `c_ik` of `F_i(1 + e) = sum_k c_ik e^k`.
//!
//! The parameters' series `(du_i, dv_i)(e)` are found by the chord iteration
//! `delta <- delta - J0^-1 G(delta)` in truncated series, `J0` the system's Jacobian at the
//! station: with `J0` exact each step fixes one more coefficient, so four steps fix the
//! four the form of order 4 takes. Each surface enters through its Taylor polynomial of
//! degree five at the foot (a `Surface::jet` of order 5): `du` and `dv` have no constant
//! term, so the polynomial is exact to `e^4`.

use scx_algo::krawczyk::Invert;
use scx_num::ring::Ring;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::tay::{Tay, pow_n, tay_sqrt};
use crate::Surface;
use crate::blend::{Blend, FeetNear};

/// The coefficients kept: `e^0` to `e^4`.
pub(crate) const JETS: usize = 5;
/// The partials' highest total order: one above the coefficients', for the normal.
const ORDER: usize = JETS;

type T5 = Tay<f64, JETS>;
type V5 = Vec3<T5>;

/// Both directions' pieces from above, as the station's feet take them.
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// A surface's Taylor coefficients at a foot, `c[a][b] = S^(a,b) / (a! b!)` for
/// `a + b <= ORDER`.
struct Taylor {
    c: [[Vec3; ORDER + 1]; ORDER + 1],
}

fn factorial(k: usize) -> f64 {
    (1..=k).fold(1.0, |p, m| p * m as f64)
}

impl Taylor {
    /// The coefficients of `s` at `uv`, `None` where a partial is missing or not finite.
    fn at(s: &Surface, uv: scx_num::vector2d::Point2) -> Option<Self> {
        let j = s.jet::<ORDER>(uv, ABOVE);
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let mut c = [[zero; ORDER + 1]; ORDER + 1];
        for (a, row) in c.iter_mut().enumerate() {
            for (b, x) in row.iter_mut().enumerate().take(ORDER + 1 - a) {
                let v = j.get(a, b)?;
                if !(v.x.is_finite() && v.y.is_finite() && v.z.is_finite()) {
                    return None;
                }
                *x = v * (1.0 / (factorial(a) * factorial(b)));
            }
        }
        Some(Self { c })
    }

    fn get(&self, a: usize, b: usize) -> Vec3 {
        self.c
            .get(a)
            .and_then(|r| r.get(b))
            .copied()
            .unwrap_or(Vec3::new(0.0, 0.0, 0.0))
    }

    /// The unit normal at the foot, along `S_u x S_v`; not finite where that vanishes.
    fn normal(&self) -> Vec3 {
        let n = self.get(1, 0).cross(self.get(0, 1));
        n * (1.0 / n.dot(n).sqrt())
    }

    /// The point and the unit normal on the side `sign` at `uv + (du, dv)`, `du` and `dv`
    /// series with no constant term.
    fn offset(&self, sign: f64, du: T5, dv: T5) -> (V5, V5) {
        let pu: [T5; JETS] = core::array::from_fn(|k| pow_n(du, k));
        let pv: [T5; JETS] = core::array::from_fn(|k| pow_n(dv, k));
        let zero = Vec3::new(T5::zero(), T5::zero(), T5::zero());
        let (mut p, mut su, mut sv) = (zero, zero, zero);
        for (a, &ua) in pu.iter().enumerate() {
            for (b, &vb) in pv.iter().enumerate().take(JETS - a) {
                let mono = ua * vb;
                let lift = |v: Vec3| Vec3::new(T5::lift(v.x), T5::lift(v.y), T5::lift(v.z)) * mono;
                p = p + lift(self.get(a, b));
                su = su + lift(self.get(a + 1, b) * (a + 1) as f64);
                sv = sv + lift(self.get(a, b + 1) * (b + 1) as f64);
            }
        }
        let n = su.cross(sv);
        let k = T5::lift(sign) / tay_sqrt(&n.dot(n));
        (p, n * k)
    }
}

/// The vector of coefficient `k`.
fn coefficient(v: V5, k: usize) -> Vec3 {
    Vec3::new(v.x.at(k), v.y.at(k), v.z.at(k))
}

fn finite(v: V5) -> bool {
    [v.x, v.y, v.z]
        .iter()
        .all(|s| s.c.iter().all(|x| x.is_finite()))
}

/// Why the feet's jets are not given: which support's jet is missing or not finite, or
/// `None` where the station's Jacobian is singular.
pub(crate) struct NoJets(pub(crate) Option<usize>);

/// The feet's jets and the supports' unit normals at the feet.
pub(crate) type Jets = ([[Vec3; JETS]; 2], [Vec3; 2]);

/// The coefficients `c[i][k]` of the feet's curves at `station` of `blend` (module docs),
/// and each support's unit normal at its foot.
pub(crate) fn feet_jets(blend: &Blend, station: &FeetNear) -> Result<Jets, NoJets> {
    let [s1, s2] = blend.supports();
    let [uv1, uv2] = station.uv;
    let (sg1, sg2) = (s1.side().sign(), s2.side().sign());
    let t1 = Taylor::at(s1.surface(), uv1).ok_or(NoJets(Some(0)))?;
    let t2 = Taylor::at(s2.surface(), uv2).ok_or(NoJets(Some(1)))?;
    let [r, _] = station.offsets;
    // the plane's normal (either way along it, so the supports' sides do not enter)
    let d = t1.normal().cross(t2.normal());
    let ds = Vec3::new(T5::lift(d.x), T5::lift(d.y), T5::lift(d.z));

    // J0 by columns in (u1, v1, u2, v2): the first coefficient of each offset point along
    // one parameter
    let x = T5::of_terms(0.0, 1.0);
    let o = T5::zero();
    let mut columns = [[0.0_f64; 4]; 4];
    for (k, col) in columns.iter_mut().enumerate() {
        let (du, dv) = if k % 2 == 0 { (x, o) } else { (o, x) };
        let (tay, sign, by) = if k < 2 {
            (&t1, sg1, 1.0)
        } else {
            (&t2, sg2, -1.0)
        };
        let (p, m) = tay.offset(sign, du, dv);
        let g = coefficient(p + m * T5::lift(r), 1);
        let h = if k < 2 { g.dot(d) } else { 0.0 };
        *col = [by * g.x, by * g.y, by * g.z, h];
    }
    let inv = columns.inverse_of_columns().ok_or(NoJets(None))?;

    let tau_r = T5::of_terms(r, r);
    let mut delta = [T5::zero(); 4];
    for _ in 1..JETS {
        let [a1, b1, a2, b2] = delta;
        let (p1, m1) = t1.offset(sg1, a1, b1);
        let (p2, m2) = t2.offset(sg2, a2, b2);
        let v1 = p1 + m1 * tau_r;
        let g = v1 - (p2 + m2 * tau_r);
        // the plane's own point enters the constant term only, which the step drops
        let h = v1.dot(ds);
        let f = [g.x, g.y, g.z, h];
        for (di, row) in delta.iter_mut().zip(&inv) {
            let mut step = T5::zero();
            for (&a, &fj) in row.iter().zip(&f) {
                step = step + fj * T5::lift(a);
            }
            *di = *di - step;
            di.set(0, 0.0);
        }
    }
    let [a1, b1, a2, b2] = delta;
    let (p1, m1) = t1.offset(sg1, a1, b1);
    let (p2, m2) = t2.offset(sg2, a2, b2);
    if !finite(p1) {
        return Err(NoJets(Some(0)));
    }
    if !finite(p2) {
        return Err(NoJets(Some(1)));
    }
    Ok((
        [
            core::array::from_fn(|k| coefficient(p1, k)),
            core::array::from_fn(|k| coefficient(p2, k)),
        ],
        [coefficient(m1, 0), coefficient(m2, 0)],
    ))
}
