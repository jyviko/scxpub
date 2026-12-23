// Written for solidcorex. Apache-2.0.
//! [`Jets`]: the jets of one surface at many parameters, each direction's basis computed once
//! per parameter.
//!
//! A quadrature over a surface reads its jet at parameters that repeat: an inner integral
//! along `v` holds `u` fixed, and the inner integrals of nearby `u` share their nodes in `v`
//! wherever their pieces share ends (the surface's knots). Every jet is the tensor product
//! of a `u` basis and a `v` basis, each a pure function of its knot vector, its parameter
//! and its side, so a basis computed once can be read again with the same bits.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

use scx_num::jet::SurfaceJet;
use scx_nurbs::{Approach, BasisJet};

use crate::{NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

/// The bases kept per direction. Past it a basis is computed and not kept: the table holds
/// the first parameters read, which for a quadrature are the nodes its pieces share.
const KEPT: usize = 4096;

/// [`NurbsSurface::jet`] at many parameters, each direction's basis computed once per
/// parameter and side: [`Jets::jet`] is `surface.jet(uv, side)` bit for bit.
///
/// The bases are kept by the exact bits of their parameter, so a parameter that differs in
/// the last bit is a new one, and the result never depends on what was read before.
/// Built by [`NurbsSurface::jets`].
#[derive(Debug, Clone)]
pub struct Jets<'a, const D: usize, const N: usize> {
    surface: &'a NurbsSurface<D>,
    u: Bases<N>,
    v: Bases<N>,
}

/// The bases of one direction already computed: up to [`KEPT`] in the order they were first read,
/// then one place for the last one computed past them.
#[derive(Debug, Clone, Default)]
struct Bases<const N: usize> {
    /// Each basis is written once: the others say its place here.
    read: Vec<BasisJet<N>>,
    /// The last one computed.
    last: Option<((u64, Approach), usize)>,
    /// Those kept, by parameter bits and side.
    kept: HashMap<(u64, Approach), usize, BuildHasherDefault<Bits>>,
}

impl<const D: usize> NurbsSurface<D> {
    /// The jets of this surface to total order `N` at many parameters, each direction's
    /// basis computed once per parameter (65 §3.1's reuse, for parameters that are not a
    /// grid).
    #[must_use]
    pub fn jets<const N: usize>(&self) -> Jets<'_, D, N> {
        Jets {
            surface: self,
            u: Bases::default(),
            v: Bases::default(),
        }
    }
}

impl<const D: usize, const N: usize> Jets<'_, D, N> {
    /// `S(u, v)` and its partials to total order `N`: [`NurbsSurface::jet`]`::<N>(uv, side)`
    /// bit for bit, errors included.
    pub fn jet(&mut self, uv: [f64; 2], side: [Approach; 2]) -> Result<SurfaceJet<[f64; D], N>> {
        let [u, v] = uv;
        let s = self.surface;
        let nu = self.u.get(s, ParamAxis::U, u, side[0])?;
        let nv = self.v.get(s, ParamAxis::V, v, side[1])?;
        s.jet_with(uv, nu, nv)
    }
}

impl<const N: usize> Bases<N> {
    /// The basis of `axis` at `t` on `side`, read again where it was computed before.
    fn get<const D: usize>(
        &mut self,
        s: &NurbsSurface<D>,
        axis: ParamAxis,
        t: f64,
        side: Approach,
    ) -> Result<&BasisJet<N>> {
        let key = (t.to_bits(), side);
        let known = match self.last {
            Some((k, at)) if k == key => Some(at),
            _ => self.kept.get(&key).copied(),
        };
        let at = if let Some(at) = known {
            at
        } else {
            // The last basis's span is where a walk or a quadrature's next node most often
            // lies: tried first, it spares the search.
            let near = self.last.and_then(|(_, at)| self.read.get(at));
            let b = match near {
                Some(l) => s.basis_jet_near::<N>(axis, t, side, l.span())?,
                None => s.basis_jet_at::<N>(axis, t, side)?,
            };
            let at = self.read.len().min(KEPT);
            if let Some(past) = self.read.get_mut(at) {
                *past = b;
            } else {
                self.read.push(b);
            }
            if at < KEPT {
                self.kept.insert(key, at);
            }
            self.last = Some((key, at));
            at
        };
        self.read.get(at).ok_or(NurbsSurfaceError::Defect {
            why: "a basis just kept was not found",
        })
    }
}

/// A hasher for a parameter's bits and its side: the bits multiplied through a large odd
/// constant, the high half folded down. A table keyed by it holds no secret, and its order
/// is never read.
#[derive(Debug, Clone, Copy, Default)]
struct Bits(u64);

impl Hasher for Bits {
    fn finish(&self) -> u64 {
        self.0
    }

    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(u64::from(b));
        }
    }

    fn write_u64(&mut self, x: u64) {
        let m = (self.0 ^ x).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        self.0 = m ^ (m >> 32);
    }

    fn write_isize(&mut self, x: isize) {
        self.write_u64(x as u64);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    use crate::Net;

    /// A rational biquadratic-by-cubic patch with an interior knot each way.
    fn patch() -> NurbsSurface<3> {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let (rows, cols) = (4, 5);
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..4_u32 {
            for j in 0..5_u32 {
                let (x, y) = (f64::from(i), f64::from(j));
                points.push([x, y, 0.25 * x * y - 0.5 * y + f64::from((i + j) % 3)]);
                weights.push(1.0 + 0.5 * f64::from((i * 3 + j) % 4));
            }
        }
        let net = Net::new(rows, cols, points).unwrap();
        let w = Net::new(rows, cols, weights).unwrap();
        NurbsSurface::new(u, v, net, Some(w)).unwrap()
    }

    /// Every jet from the table is the surface's own, bit for bit: at knots on both sides,
    /// outside the domain, with parameters repeated in either direction, and past the
    /// table's size; and a parameter that errs errs alike.
    #[test]
    fn jets_are_the_surface_jets_bit_for_bit() {
        let s = patch();
        let mut jets = s.jets::<2>();
        let ts = [-0.25, 0.0, 0.1, 0.25, 0.5, 0.7, 1.0, 1.3];
        for _ in 0..2 {
            for &u in &ts {
                for &v in &ts {
                    for side in [[Approach::Above; 2], [Approach::Below, Approach::Above]] {
                        assert_eq!(jets.jet([u, v], side), s.jet::<2>([u, v], side));
                    }
                }
            }
        }
        for bad in [[f64::NAN, 0.5], [0.5, f64::INFINITY]] {
            // Compared by their text: an error may carry the NaN, never equal to itself.
            assert_eq!(
                format!("{:?}", jets.jet(bad, [Approach::Above; 2])),
                format!("{:?}", s.jet::<2>(bad, [Approach::Above; 2]))
            );
        }
        // Past the table: more distinct parameters than it keeps, then the first again.
        let mut many = s.jets::<1>();
        for k in 0..(KEPT + 50) {
            let t = k as f64 / KEPT as f64;
            let uv = [0.3, t];
            assert_eq!(
                many.jet(uv, [Approach::Above; 2]),
                s.jet::<1>(uv, [Approach::Above; 2])
            );
        }
        assert_eq!(many.v.kept.len(), KEPT);
        let uv = [0.3, 0.0];
        assert_eq!(
            many.jet(uv, [Approach::Above; 2]),
            s.jet::<1>(uv, [Approach::Above; 2])
        );
    }
}
