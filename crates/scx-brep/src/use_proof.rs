// Written for solidcorex. Apache-2.0.
//! What a pcurve writer proved of the uses it wrote (`PF107`), handed to the body's check so
//! it is not proved twice.
//!
//! An importer proves each edge's curve near its faces' surfaces ([`OnSurface::prove`]),
//! then writes the faces' pcurves. The writer turns what it proved into one [`UseProof`]
//! per use:
//!
//! - an exact form ([`scx_surface::pcurve_of`]) of a curve proved within `g` of the
//!   surface: the chart's gap of `g` ([`crate::chart_gap`], `QK3c`) where the form is the
//!   curve's image through the surface's chart ([`scx_surface::is_chart_image`]), else the
//!   form's own gap from the curve, searched over the use;
//! - a fit whose spans all came within the aim: their largest certified bound.
//!
//! **Bound to its values.** A proof holds the surface, the edge's curve and interval, and
//! the use's pcurve it was proved for. [`UseProof::cert_for`] answers only for the same
//! values, compared exactly. A use whose geometry changed after writing gets nothing and
//! is proved again.
//!
//! **Only the writer makes one.** Neither type has a public constructor that takes a
//! pcurve. An [`OnSurface`] comes only from its own gap search. A [`UseProof`] is made only
//! inside the writer, from a pcurve the writer computed itself. So a pcurve read from a
//! file, or given to the writer by its caller ([`crate::Given`]), never has one, and the
//! check proves it in full.

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Cert, Claim, Method, Reads};
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_surface::{Aim, Bracket, GapError, Surface, curve_surface_gap_then};

use crate::id::EdgeId;

/// An edge's curve proved within a distance of a surface: the largest distance of the
/// curve, over its interval, from the whole surface. It is the input a pcurve writer needs
/// to prove an exact form's gap.
#[derive(Debug, Clone, PartialEq)]
pub struct OnSurface {
    edge: EdgeId,
    curve: Curve,
    over: Extent1d,
    surface: Surface,
    bound: Length,
}

impl OnSurface {
    /// `edge`'s `curve` over `over` against `surface`, searched to `aim`
    /// ([`curve_surface_gap`](scx_surface::curve_surface_gap)). Returns the bracket, and the proof of its upper end where
    /// that is finite.
    ///
    /// # Errors
    ///
    /// As [`curve_surface_gap`](scx_surface::curve_surface_gap).
    pub fn prove(
        edge: EdgeId,
        curve: &Curve,
        over: &Extent1d,
        surface: &Surface,
        aim: Aim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Bracket, Option<Self>), GapError> {
        Self::prove_then(
            edge,
            curve,
            over,
            surface,
            (aim, aim, |_| false),
            budget,
            stop,
        )
        .map(|(b, _, proof)| (b, proof))
    }

    /// As [`OnSurface::prove`], through [`curve_surface_gap_then`]: the bracket to `first`,
    /// the bracket to `then` where `carry_on` asks it of the first (one search, row SD157),
    /// and the proof of the closer of their upper ends (the second, searched afresh, need not
    /// lie in the first).
    ///
    /// # Errors
    ///
    /// As [`curve_surface_gap_then`].
    pub fn prove_then(
        edge: EdgeId,
        curve: &Curve,
        over: &Extent1d,
        surface: &Surface,
        (first, then, carry_on): (Aim, Aim, impl Fn(Bracket) -> bool),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Bracket, Option<Bracket>, Option<Self>), GapError> {
        let (a, b) =
            curve_surface_gap_then(curve, over, surface, first, then, carry_on, budget, stop)?;
        let proof = [b, Some(a)]
            .into_iter()
            .flatten()
            .filter(|x| x.upper().is_finite())
            .min_by(|x, y| x.upper().total_cmp(&y.upper()))
            .map(|x| Self {
                edge,
                curve: curve.clone(),
                over: *over,
                surface: surface.clone(),
                bound: Length::from_mm(x.upper()),
            });
        Ok((a, b, proof))
    }

    /// The edge.
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
    }

    /// The proved distance, where this proof is of `curve` over `over` against `surface`.
    pub(crate) fn bound_for(
        &self,
        curve: &Curve,
        over: &Extent1d,
        surface: &Surface,
    ) -> Option<Length> {
        (self.over == *over && self.curve == *curve && self.surface == *surface)
            .then_some(self.bound)
    }
}

/// A written use's proved gap `|S(p(t)) - C(t)|` ([`Claim::PcurveOnSurface`]), bound to
/// the values it was proved for.
#[derive(Debug, Clone, PartialEq)]
pub struct UseProof {
    edge: EdgeId,
    surface: Surface,
    curve: Curve,
    over: Extent1d,
    pcurve: Curve2,
    cert: Cert,
}

impl UseProof {
    /// A proof of `pcurve`, as the writer wrote it, with `bound` proved by interval search.
    pub(crate) fn new(
        edge: EdgeId,
        surface: Surface,
        curve: Curve,
        over: Extent1d,
        pcurve: Curve2,
        bound: Length,
    ) -> Self {
        Self {
            edge,
            surface,
            curve,
            over,
            pcurve,
            cert: certificate(bound),
        }
    }

    /// The edge whose use it proves.
    #[must_use]
    pub const fn edge(&self) -> EdgeId {
        self.edge
    }

    /// The certificate, where this proof is of `pcurve` on `surface` against `curve` over
    /// `over`, all compared exactly; `None` for any other values.
    #[must_use]
    pub fn cert_for(
        &self,
        surface: &Surface,
        curve: &Curve,
        over: &Extent1d,
        pcurve: &Curve2,
    ) -> Option<Cert> {
        (self.over == *over
            && self.pcurve == *pcurve
            && self.curve == *curve
            && self.surface == *surface)
            .then_some(self.cert)
    }
}

/// The certificate of a use's gap of `bound`, proved by interval search.
pub(crate) const fn certificate(bound: Length) -> Cert {
    Cert {
        claim: Claim::PcurveOnSurface,
        bound,
        method: Method::Interval,
        reads: Reads::NONE,
    }
}

#[cfg(test)]
mod tests {
    use scx_curve::{Line, Line2};
    use scx_num::frame::Frame;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Plane;

    use super::*;

    fn plane(z: f64) -> Surface {
        let at = Point3::new(0.0, 0.0, z);
        Surface::Plane(Plane::new(
            Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
        ))
    }

    fn line() -> Curve {
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap())
    }

    fn pcurve(y: f64) -> Curve2 {
        Curve2::Line(Line2::new(Point2::new(0.0, y), Vec2::new(1.0, 0.0)).unwrap())
    }

    /// A curve in the surface is proved near it, for its own values only.
    #[test]
    fn on_surface_answers_its_own_values_only() {
        let over = Extent1d::new(0.0, 10.0).unwrap();
        let (b, p) = OnSurface::prove(
            EdgeId::from_raw(3),
            &line(),
            &over,
            &plane(0.0),
            Aim::Against(1e-3),
            &mut Budget::new(1_000_000),
            &Stop::default(),
        )
        .unwrap();
        let p = p.unwrap();
        assert_eq!(p.edge(), EdgeId::from_raw(3));
        let got = p.bound_for(&line(), &over, &plane(0.0)).unwrap();
        assert!(got.mm() <= 1e-3 && got.mm() == b.upper());
        let other = Extent1d::new(0.0, 11.0).unwrap();
        assert_eq!(p.bound_for(&line(), &other, &plane(0.0)), None);
        assert_eq!(p.bound_for(&line(), &over, &plane(1.0)), None);
    }

    /// A use's proof answers only for the pcurve, curve, interval and surface it was made
    /// of: any change, the pcurve above all, gets nothing.
    #[test]
    fn use_proof_answers_its_own_values_only() {
        let over = Extent1d::new(0.0, 10.0).unwrap();
        let p = UseProof::new(
            EdgeId::from_raw(3),
            plane(0.0),
            line(),
            over,
            pcurve(0.0),
            Length::from_mm(0.0),
        );
        let cert = p
            .cert_for(&plane(0.0), &line(), &over, &pcurve(0.0))
            .unwrap();
        assert_eq!(cert.claim, Claim::PcurveOnSurface);
        assert_eq!(p.cert_for(&plane(0.0), &line(), &over, &pcurve(0.5)), None);
        assert_eq!(p.cert_for(&plane(1.0), &line(), &over, &pcurve(0.0)), None);
        let other = Extent1d::new(0.0, 11.0).unwrap();
        assert_eq!(p.cert_for(&plane(0.0), &line(), &other, &pcurve(0.0)), None);
    }
}
