// Written for solidcorex. Apache-2.0.
//! A piece's own formula and certified enclosures of its point and partials to order 2 over
//! any uv box (research 73 §4.4, row SM5).
//!
//! A piece lies on one Bézier cell of its surface: one arc of an analytic kind (the arc that
//! holds its lower corner, as `Surface::box_over` picks it) or one knot span of a NURBS
//! surface. Its **home** is that cell's formula, continued past the cell where a box pokes
//! out of it (an arc's rational quadratic runs on round its circle; a span's polynomial
//! continues as `NurbsSurface::partials_over_piece` continues it). Along a direction a NURBS
//! surface repeats in, the span is one of the copy the piece is on ([`OnCopy`]). A proof over a box that
//! leaves the piece is then a proof about one smooth function, and a root on the piece's
//! edge is inside the box it is proved in.
//!
//! The analytic kinds are evaluated in [`Jet2`], a ring of values with their partials to
//! order 2 over intervals (forward-mode differentiation, rounded outward), through each kind's
//! own `eval` in any [`Ring`]; NURBS surfaces through `partials_over_piece::<2>`; a
//! procedural surface's definition in a dual of a dual of intervals (row PF1739: a round
//! on a twisted sweep's walls proves its stations against the walls themselves). A system
//! that needs only the first partials (an edge's or a ray's seed solve) takes [`Jet1`], the
//! same through [`Grad`] or `partials_over_piece::<1>`, at about half the work.

use core::ops::{Add, Div, Mul, Sub};

use crate::approximate::BoxJet;
use crate::procedural::dual::D1;
use crate::{Generator, Procedural, Surface};
use scx_num::budget::{Budget, Exhausted};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::ring::Ring;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{
    About, CopySpan, EnclosureCause, Expansion, NurbsSurface, NurbsSurfaceError, ParamAxis,
};

/// A surface's point and partials to order 2: over a uv box, each an enclosure
/// (`T = Ivl`, what [`Patch::jet`] gives), or at a point (`T = f64`).
#[derive(Clone, Copy, Debug)]
pub struct Jet<T = Ivl> {
    /// `S`.
    pub p: Vec3<T>,
    /// `S_u`.
    pub su: Vec3<T>,
    /// `S_v`.
    pub sv: Vec3<T>,
    /// `S_uu`.
    pub suu: Vec3<T>,
    /// `S_uv`.
    pub suv: Vec3<T>,
    /// `S_vv`.
    pub svv: Vec3<T>,
}

impl Jet {
    /// `S_u x S_v` over the box.
    pub fn normal(&self) -> Vec3<Ivl> {
        self.su.cross(self.sv)
    }

    /// The longest side of the box holding the point.
    pub fn size(&self) -> f64 {
        let w = |x: Ivl| x.hi - x.lo;
        w(self.p.x).max(w(self.p.y)).max(w(self.p.z))
    }

    /// The middle of the box holding the point.
    pub fn mid(&self) -> Point3 {
        Point3::new(self.p.x.mid(), self.p.y.mid(), self.p.z.mid())
    }

    /// The componentwise hull of two enclosures of jets: it holds every jet of the form
    /// `(1 - θ) J_a + θ J_b`, `θ` in `[0, 1]`, of any jets the two hold (each component's
    /// blend lies between its ends). Two pieces that meet along a knot line give a jet
    /// there for each; their hull holds every surface between them.
    #[must_use]
    pub fn hull(&self, b: &Self) -> Self {
        let h = |x: Vec3<Ivl>, y: Vec3<Ivl>| Vec3::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z));
        Self {
            p: h(self.p, b.p),
            su: h(self.su, b.su),
            sv: h(self.sv, b.sv),
            suu: h(self.suu, b.suu),
            suv: h(self.suv, b.suv),
            svv: h(self.svv, b.svv),
        }
    }

    pub(crate) fn is_finite(&self) -> bool {
        [self.p, self.su, self.sv, self.suu, self.suv, self.svv]
            .iter()
            .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
    }
}

/// A surface's point and first partials over a uv box, each an enclosure: what a system
/// that needs no curvature (an edge or a ray against a piece) evaluates, at about a third
/// of a [`Jet`]'s cost.
#[derive(Clone, Copy, Debug)]
pub struct Jet1 {
    /// `S`.
    pub p: Vec3<Ivl>,
    /// `S_u`.
    pub su: Vec3<Ivl>,
    /// `S_v`.
    pub sv: Vec3<Ivl>,
}

impl Jet1 {
    /// The componentwise hull of two enclosures, as [`Jet::hull`].
    #[must_use]
    pub fn hull(&self, b: &Self) -> Self {
        let h = |x: Vec3<Ivl>, y: Vec3<Ivl>| Vec3::new(x.x.hull(y.x), x.y.hull(y.y), x.z.hull(y.z));
        Self {
            p: h(self.p, b.p),
            su: h(self.su, b.su),
            sv: h(self.sv, b.sv),
        }
    }

    /// The longest side of the box holding the point.
    pub fn size(&self) -> f64 {
        let w = |x: Ivl| x.hi - x.lo;
        w(self.p.x).max(w(self.p.y)).max(w(self.p.z))
    }

    /// The middle of the box holding the point.
    pub fn mid(&self) -> Point3 {
        Point3::new(self.p.x.mid(), self.p.y.mid(), self.p.z.mid())
    }

    fn is_finite(&self) -> bool {
        [self.p, self.su, self.sv]
            .iter()
            .all(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
    }
}

/// Which formula a piece is evaluated with.
#[derive(Clone, Copy, Debug)]
enum Home {
    /// An analytic kind: the arc that holds this point (the piece's lower corner).
    Arc(Point2),
    /// A NURBS surface: the knot span that holds the piece, on the copy it is on along a
    /// direction the surface repeats in.
    Span(OnCopy),
}

/// A piece of a NURBS surface: a knot span of each direction, on the copy of the surface the
/// piece is on ([`NurbsSurface::copy_span`], row `PF7502`). Past the cut of a net with a period
/// the piece is the one points are read on there, not the end span's polynomial carried on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct OnCopy {
    pub(crate) spans: [usize; 2],
    turns: [f64; 2],
}

impl OnCopy {
    /// The piece of `n` that holds `m`, from `sides` on a knot line; `None` for a parameter not
    /// finite.
    pub(crate) fn of(n: &NurbsSurface<3>, m: Point2, [u, v]: [Approach; 2]) -> Option<Self> {
        let u = n.copy_span(ParamAxis::U, m.x, u)?;
        let v = n.copy_span(ParamAxis::V, m.y, v)?;
        Some(Self::from([u, v]))
    }

    /// The box `u x v` in the parameters the piece's own formula takes.
    pub(crate) fn own(&self, n: &NurbsSurface<3>, [u, v]: [Ivl; 2]) -> [Ivl; 2] {
        let [mu, mv] = self.turns;
        [
            n.turned_home(ParamAxis::U, mu, u),
            n.turned_home(ParamAxis::V, mv, v),
        ]
    }
}

impl OnCopy {
    /// The point `at` on the net's own copy, rounded: a point to expand the piece's formula about.
    pub(crate) fn home(&self, n: &NurbsSurface<3>, at: Point2) -> Point2 {
        let [u, v] = self.own(n, [Ivl::from(at.x), Ivl::from(at.y)]);
        Point2::new(u.mid(), v.mid())
    }
}

impl From<[CopySpan; 2]> for OnCopy {
    fn from(s: [CopySpan; 2]) -> Self {
        Self {
            spans: s.map(|s| s.span),
            turns: s.map(|s| s.turns),
        }
    }
}

/// The non-empty knot spans of `axis` that the interval `x` meets: from the span
/// [`Approach::Above`] its low end to the span [`Approach::Below`] its high end (both sides of a
/// knot for a one-point `x` on it; the end spans past the domain's ends), as
/// [`Patch::jet1_over_pieces`] reads them. Along a direction with a period, [`spans_on_copies`].
/// `None` where an end is not finite.
fn spans_over(n: &NurbsSurface<3>, axis: ParamAxis, x: Ivl) -> Option<Vec<CopySpan>> {
    if n.formula().period(axis).is_some() {
        return spans_on_copies(n, axis, x);
    }
    let lo = n.copy_span(axis, x.lo, Approach::Above)?.span;
    let hi = n.copy_span(axis, x.hi, Approach::Below)?.span;
    Some(filled(n.formula(), axis, lo.min(hi)..=lo.max(hi), 0.0).collect())
}

/// The non-empty of the spans `at` of `n` along `axis`, on the copy `turns`.
fn filled(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    at: core::ops::RangeInclusive<usize>,
    turns: f64,
) -> impl Iterator<Item = CopySpan> {
    let knots = n.knot_vector(axis).knots();
    at.filter(|&i| matches!((knots.get(i), knots.get(i + 1)), (Some(a), Some(b)) if a < b))
        .map(move |span| CopySpan { span, turns })
}

/// [`spans_over`] along a direction the surface repeats in. The lines there are rounded as they are
/// written, so a box that stops short of one as written may need the span past it: on each copy the
/// spans are the ones the box **moved home** meets, the move enclosed
/// ([`NurbsSurface::turned_home`]), not the ones its ends are written beside. Where the move is exact
/// a box that ends on a knot reads only the span it lies in; where it rounds, both.
///
/// A piece cut from the copies ([`NurbsSurface::as_piece_of`]) runs on past its two ends as its end
/// spans, so no span past them is listed. `None` where the box is two periods wide or wider, which
/// is no piece's box, an end is not finite, or its copies cannot be told ([`NurbsSurface::copies_met`]).
fn spans_on_copies(n: &NurbsSurface<3>, axis: ParamAxis, x: Ivl) -> Option<Vec<CopySpan>> {
    let of = n.formula();
    let period = of.period(axis)?;
    let long = x.hi - x.lo;
    if long.is_nan() || long >= 2.0 * period {
        return None;
    }
    let (kv, domain) = (of.knot_vector(axis), of.param_domain(axis));
    let knots = kv.knots();
    let (first, last) = (kv.degree(), knots.len().checked_sub(kv.degree() + 2)?);
    let (a, b) = kv.ends();
    // a period that is not the domain's length exactly leaves a rounding between two copies, or
    // over both: the end spans reach over it
    let slack = if domain.turned_back(Ivl::from(b), 1.0) == Ivl::from(a) {
        0.0
    } else {
        4.0 * f64::EPSILON * a.abs().max(b.abs())
    };
    let mut out = Vec::new();
    let copies = of.copies_met(axis, x.lo, x.hi)?;
    for turns in copies.start() - 1..=copies.end() + 1 {
        let turns = turns as f64;
        let own = n.turned_home(axis, turns, x);
        out.extend(filled(of, axis, first..=last, turns).filter(|s| {
            let (Some(&lo), Some(&hi)) = (knots.get(s.span), knots.get(s.span + 1)) else {
                return false;
            };
            let lo = if lo == a { a - slack } else { lo };
            let hi = if hi == b { b + slack } else { hi };
            if own.lo == own.hi {
                lo <= own.lo && own.hi <= hi
            } else {
                lo < own.hi && own.lo < hi
            }
        }));
    }
    if core::ptr::eq(n, of) || n.period(axis).is_some() {
        return Some(out);
    }
    let (start, end) = n.knot_vector(axis).ends();
    let start = n.copy_span(axis, start, Approach::Above)?;
    let end = n.copy_span(axis, end, Approach::Below)?;
    let place = |s: &CopySpan| (s.turns, s.span);
    for s in &mut out {
        if place(s) < place(&start) {
            *s = start;
        } else if place(s) > place(&end) {
            *s = end;
        }
    }
    out.dedup();
    Some(out)
}

/// A piece of a surface with its home formula (module docs).
#[derive(Clone, Copy, Debug)]
pub struct Patch<'s> {
    surface: &'s Surface,
    home: Home,
}

impl<'s> Patch<'s> {
    /// The patch of `surface` over the piece `uv`; `None` when a NURBS span cannot be found
    /// (a parameter not finite).
    pub fn new(surface: &'s Surface, uv: &Extent2d) -> Option<Self> {
        Self::at(surface, uv.mid())
    }

    /// The patch of `surface` whose home holds the point `m` (the knot span above it, or the
    /// arc there); `None` when a NURBS span cannot be found (a parameter not finite).
    pub fn at(surface: &'s Surface, m: Point2) -> Option<Self> {
        Self::at_from(surface, m, [Approach::Above, Approach::Above])
    }

    /// [`Patch::at`] with the side each direction's knot span is taken from where `m` lies
    /// on a knot line: `sides[0]` in `u`, `sides[1]` in `v` (the span below a knot from
    /// [`Approach::Below`], above it from [`Approach::Above`]). Both pieces that meet along a
    /// knot line are then reachable, as a proof that holds either side of it needs.
    pub fn at_from(surface: &'s Surface, m: Point2, sides: [Approach; 2]) -> Option<Self> {
        let home = match surface {
            Surface::Nurbs(n) => Home::Span(OnCopy::of(n, m, sides)?),
            _ => Home::Arc(m),
        };
        Some(Self { surface, home })
    }

    /// The box `uv` in the parameters the home formula takes ([`OnCopy::own`]).
    pub(crate) fn own(&self, uv: [Ivl; 2]) -> [Ivl; 2] {
        match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(piece)) => piece.own(n, uv),
            _ => uv,
        }
    }

    /// The jet over `u x v`, `None` where it cannot be enclosed (a value not finite, or a
    /// NURBS box whose weights the form cannot prove positive).
    pub fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => nurbs_jet(n, span, [u, v])?,
            (Surface::Nurbs(_), Home::Arc(_)) | (_, Home::Span(_)) => return None,
            (Surface::Procedural(p), Home::Arc(near)) => procedural_jet(p, u, v, near),
            (s, Home::Arc(near)) => analytic_jet(s, u, v, near)?,
        };
        j.is_finite().then_some(j)
    }

    /// The point and first partials over `u x v`, as [`Patch::jet`] encloses them.
    pub fn jet1(&self, u: Ivl, v: Ivl) -> Option<Jet1> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => nurbs_jet1(n, span, [u, v])?,
            (Surface::Nurbs(_), Home::Arc(_)) | (_, Home::Span(_)) => return None,
            (Surface::Procedural(p), Home::Arc(near)) => procedural_jet1(p, u, v, near),
            (s, Home::Arc(near)) => analytic_jet1(s, u, v, near)?,
        };
        j.is_finite().then_some(j)
    }

    /// The point and first partials of `surface` over `u x v` through every piece the box
    /// meets (row `PF4778`): each NURBS knot span the box reaches, each enclosed over the
    /// whole box from its own home as [`Patch::jet1`] continues it, hulled (the two pieces
    /// of a knot line's straddle, as the blend station's crossing feet read them). The
    /// surface is continuous and piecewise smooth, so along any segment in the box its
    /// derivative is that of the piece the segment is in (one-sided at a knot line, the
    /// common tangential one along it), and the hull holds them all: a mean-value enclosure
    /// over the box for a Krawczyk test, though no one piece's formula holds the surface
    /// over the whole box. Another kind is one piece, [`Patch::at`]'s at the box's middle.
    ///
    /// The pieces are picked by span index, never by a point inside each part (t2 1218y: the
    /// middle of two adjacent `f64` knots rounds onto the upper one, so a part was read twice
    /// and the span between them never): in each direction, from the span [`Approach::Above`]
    /// the box's low end to the span [`Approach::Below`] its high end, every non-empty span
    /// between. So an end exactly on a knot reads only the span the box lies in; a box one
    /// point wide on a knot reads the spans both sides (both one-sided derivatives); and
    /// past the domain's ends the end spans continue, as [`Patch`] continues them
    /// ([`scx_nurbs::KnotVector::span`]), or the surface's next copy does where it has a period. On
    /// a copy, whose lines are rounded as written, the box is moved home and every span it may meet
    /// there is read (row `PF7502`).
    ///
    /// The work is a jet per piece, `pieces` in each direction multiplied, which `budget`
    /// is charged for beyond the first (a box inside one span costs what [`Patch::jet1`]
    /// does). `Ok(None)` where a piece cannot be enclosed.
    ///
    /// # Errors
    ///
    /// [`Exhausted`] where the pieces past the first exhaust `budget`, before any is read.
    // perf: one jet per piece the box meets (row PF4778); a box inside one span reads one.
    pub fn jet1_over_pieces(
        surface: &Surface,
        u: Ivl,
        v: Ivl,
        budget: &mut Budget,
    ) -> Result<Option<Jet1>, Exhausted> {
        let Surface::Nurbs(n) = surface else {
            let mid = Point2::new(u.mid(), v.mid());
            return Ok(Patch::at(surface, mid).and_then(|p| p.jet1(u, v)));
        };
        let (Some(us), Some(vs)) = (
            spans_over(n, ParamAxis::U, u),
            spans_over(n, ParamAxis::V, v),
        ) else {
            return Ok(None);
        };
        let pieces = (us.len() as u64).saturating_mul(vs.len() as u64);
        budget.charge(pieces.saturating_sub(1))?;
        let mut hull: Option<Jet1> = None;
        for &su in &us {
            for &sv in &vs {
                let patch = Patch {
                    surface,
                    home: Home::Span(OnCopy::from([su, sv])),
                };
                let Some(j) = patch.jet1(u, v) else {
                    return Ok(None);
                };
                hull = Some(hull.map_or(j, |h| h.hull(&j)));
            }
        }
        Ok(hull)
    }

    /// [`Patch::jet`], a NURBS piece's met with its Bernstein form
    /// ([`NurbsSurface::partials_over_piece_tight`]): no wider, and on a wide box of a rational
    /// piece much narrower, at the Bernstein form's cost. An analytic kind's is [`Patch::jet`]'s.
    // perf: the Bernstein form's products, 3.4x to 13x a NURBS jet's Taylor form per call
    // (PF1554, `partials_over_piece_tight`'s module docs); only `Surface::jet_over` pays it.
    pub fn jet_tight(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => jet_of(
                &n.formula()
                    .partials_over_piece_tight::<2>(span.spans, span.own(n, [u, v]))
                    .ok()?,
            )?,
            _ => return self.jet(u, v),
        };
        j.is_finite().then_some(j)
    }

    /// The jet over `u x v` of the surface mapped by the linear map `m`
    /// ([`scx_nurbs_surface::NurbsSurface::partials_over_piece_mapped`]): a NURBS piece's
    /// only, `None` for any other kind or where the Bernstein form is not available.
    pub fn jet_mapped(&self, u: Ivl, v: Ivl, m: &[[f64; 3]; 3]) -> Option<Jet> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => jet_of(
                &n.formula()
                    .partials_over_piece_mapped::<2>(span.spans, span.own(n, [u, v]), m)?,
            )?,
            _ => return None,
        };
        j.is_finite().then_some(j)
    }

    /// [`Patch::jet1`] as [`Patch::jet_tight`] tightens [`Patch::jet`].
    // perf: as `jet_tight`, 3.2x to 6.6x for the first partials (PF1554).
    pub fn jet1_tight(&self, u: Ivl, v: Ivl) -> Option<Jet1> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => jet1_of(
                &n.formula()
                    .partials_over_piece_tight::<1>(span.spans, span.own(n, [u, v]))
                    .ok()?,
            )?,
            _ => return self.jet1(u, v),
        };
        j.is_finite().then_some(j)
    }

    /// The point and partials to total order 4 over `u x v`, as [`Patch::jet`] encloses
    /// them: a NURBS piece through `partials_over_piece::<4>`, an analytic kind's formula in
    /// [`BoxJet`] (each coefficient over the box, scaled back to the partial). For a proof
    /// that needs a function's Taylor series along a path on the surface to order 4 (the
    /// weld feet's series, `scx_weld`).
    pub fn jet4(&self, u: Ivl, v: Ivl) -> Option<SurfaceJet<[Ivl; 3], 4>> {
        let j = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => n
                .formula()
                .partials_over_piece::<4>(span.spans, span.own(n, [u, v]), About::Middle)
                .ok()?,
            (Surface::Nurbs(_), Home::Arc(_)) | (_, Home::Span(_)) => return None,
            (s, Home::Arc(near)) => analytic_jet4(s, u, v, near)?,
        };
        let finite = (0..=4).all(|i| {
            (0..=4 - i).all(|k| j.get(i, k).is_some_and(|c| c.iter().all(|x| x.is_finite())))
        });
        finite.then_some(j)
    }

    /// The patch expanded at the middle of `u x v` ([`Near`]), for the jets (`N = 2`) or the
    /// first partials (`N = 1`) over boxes about that point; `None` where a NURBS piece
    /// cannot be expanded (a range not finite). A NURBS expansion taken one point wide in a
    /// direction holds only the orders a point needs there, so a box wider there is enclosed
    /// on its own, as [`Patch::jet`] encloses it.
    pub fn near<const N: usize>(&self, u: Ivl, v: Ivl) -> Option<Near<'s, N>> {
        let expansion = match (self.surface, self.home) {
            (Surface::Nurbs(n), Home::Span(span)) => Some(
                n.formula()
                    .expansion::<N>(span.spans, span.own(n, [u, v]), About::Middle)
                    .ok()?,
            ),
            _ => None,
        };
        Some(Near {
            patch: *self,
            expansion,
        })
    }

    /// The jet at a point (each part a narrow enclosure).
    #[cfg(test)]
    pub fn jet_at(&self, u: f64, v: f64) -> Option<Jet> {
        self.jet(Ivl::from(u), Ivl::from(v))
    }
}

/// A patch expanded at one point: the jets over the boxes a Krawczyk test asks for about it
/// (a box, the box grown, its middle) share a NURBS piece's expansion there
/// ([`NurbsSurface::expansion`]), so each costs its Taylor sums and quotient alone. The bits
/// are those of [`Patch::jet`] over the box the expansion was taken from, and over another
/// box an enclosure as certified (the Taylor form about a nearby point: rounding apart). An
/// analytic kind shares nothing: its jets are [`Patch::jet`]'s.
#[derive(Clone, Debug)]
pub struct Near<'s, const N: usize> {
    patch: Patch<'s>,
    expansion: Option<Expansion<'s, 3, N>>,
}

impl Near<'_, 2> {
    /// The jet over `u x v`, as [`Patch::jet`] encloses it.
    pub fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let Some(e) = &self.expansion else {
            return self.patch.jet(u, v);
        };
        let j = match e.partials_over(self.patch.own([u, v])) {
            Ok(j) => jet_of(&j)?,
            // Off a one-point direction of the expansion: the box's own enclosure.
            Err(NurbsSurfaceError::Enclosure(EnclosureCause::OffExpansion { .. })) => {
                return self.patch.jet(u, v);
            }
            Err(_) => return None,
        };
        j.is_finite().then_some(j)
    }
}

impl Near<'_, 1> {
    /// The point and first partials over `u x v`, as [`Patch::jet1`] encloses them.
    pub fn jet1(&self, u: Ivl, v: Ivl) -> Option<Jet1> {
        let Some(e) = &self.expansion else {
            return self.patch.jet1(u, v);
        };
        let j = match e.partials_over(self.patch.own([u, v])) {
            Ok(j) => jet1_of(&j)?,
            // Off a one-point direction of the expansion: the box's own enclosure.
            Err(NurbsSurfaceError::Enclosure(EnclosureCause::OffExpansion { .. })) => {
                return self.patch.jet1(u, v);
            }
            Err(_) => return None,
        };
        j.is_finite().then_some(j)
    }
}

fn nurbs_jet(n: &NurbsSurface<3>, piece: OnCopy, uv: [Ivl; 2]) -> Option<Jet> {
    jet_of(
        &n.formula()
            .partials_over_piece::<2>(piece.spans, piece.own(n, uv), About::Middle)
            .ok()?,
    )
}

fn jet_of(j: &SurfaceJet<[Ivl; 3], 2>) -> Option<Jet> {
    let g = |i, k| j.get(i, k).map(|[x, y, z]| Vec3::new(x, y, z));
    Some(Jet {
        p: g(0, 0)?,
        su: g(1, 0)?,
        sv: g(0, 1)?,
        suu: g(2, 0)?,
        suv: g(1, 1)?,
        svv: g(0, 2)?,
    })
}

fn nurbs_jet1(n: &NurbsSurface<3>, piece: OnCopy, uv: [Ivl; 2]) -> Option<Jet1> {
    jet1_of(
        &n.formula()
            .partials_over_piece::<1>(piece.spans, piece.own(n, uv), About::Middle)
            .ok()?,
    )
}

fn jet1_of(j: &SurfaceJet<[Ivl; 3], 1>) -> Option<Jet1> {
    let g = |i, k| j.get(i, k).map(|[x, y, z]| Vec3::new(x, y, z));
    Some(Jet1 {
        p: g(0, 0)?,
        su: g(1, 0)?,
        sv: g(0, 1)?,
    })
}

/// A procedural surface's point and partials to order 2 over `u x v`: its definition read
/// in a dual of a dual of intervals ([`D1::seed2`]) with the formulas of the arc that holds
/// `near`, as the offset's fold check reads a base. The definition is the surface (the
/// `procedural` module docs), so the enclosure is of the surface itself, not of its net.
fn procedural_jet(p: &Procedural, u: Ivl, v: Ivl, near: Point2) -> Jet {
    let [du, dv] = D1::seed2(u, v);
    let s = placed_jet(p, u, v, |g, axis| {
        // the generator's point with its first and second derivatives along its axis
        let [g0, g1, g2] = g;
        let (zero, on_u) = (Ivl::from(0.0), axis == ParamAxis::U);
        let lift = |x: Ivl, y: Ivl| D1 {
            v: x,
            du: if on_u { y } else { zero },
            dv: if on_u { zero } else { y },
        };
        let d = |a: Ivl, b: Ivl, c: Ivl| {
            let z = D1::lift(0.0);
            D1 {
                v: lift(a, b),
                du: if on_u { lift(b, c) } else { z },
                dv: if on_u { z } else { lift(b, c) },
            }
        };
        let g = Point3::new(
            d(g0.x, g1.x, g2.x),
            d(g0.y, g1.y, g2.y),
            d(g0.z, g1.z, g2.z),
        );
        p.placed(du, dv, g, near)
    })
    .unwrap_or_else(|| p.eval(du, dv, near));
    let pick = |f: fn(D1<D1<Ivl>>) -> Ivl| Vec3::new(f(s.x), f(s.y), f(s.z));
    Jet {
        p: pick(|x| x.v.v),
        su: pick(|x| x.v.du),
        sv: pick(|x| x.v.dv),
        suu: pick(|x| x.du.du),
        suv: pick(|x| x.du.dv),
        svv: pick(|x| x.dv.dv),
    }
}

/// [`procedural_jet`]'s point and first partials, read in a dual of intervals.
fn procedural_jet1(p: &Procedural, u: Ivl, v: Ivl, near: Point2) -> Jet1 {
    let (du, dv) = (D1::u(u), D1::v(v));
    let s = placed_jet(p, u, v, |g, axis| {
        let [g0, g1, _] = g;
        let (zero, on_u) = (Ivl::from(0.0), axis == ParamAxis::U);
        let d = |a: Ivl, b: Ivl| D1 {
            v: a,
            du: if on_u { b } else { zero },
            dv: if on_u { zero } else { b },
        };
        let g = Point3::new(d(g0.x, g1.x), d(g0.y, g1.y), d(g0.z, g1.z));
        p.placed(du, dv, g, near)
    })
    .unwrap_or_else(|| p.eval(du, dv, near));
    let pick = |f: fn(D1<Ivl>) -> Ivl| Vec3::new(f(s.x), f(s.y), f(s.z));
    Jet1 {
        p: pick(|x| x.v),
        su: pick(|x| x.du),
        sv: pick(|x| x.dv),
    }
}

/// A procedural surface with a NURBS generator, read through its placing formula
/// ([`Procedural::placed`]) with the generator's point and derivatives `place` is handed
/// (row PF1739). The definition's own evaluation carries the partials through the NURBS
/// basis, where each term's width is the basis function's times the control point's size:
/// a twisted sweep's r 30 rim arc came out 80 times wider than its derivative's change over
/// the box, and its normal's length held zero. Here each derivative is the tighter of that
/// basis form and the centred form `C^(k)(m) + C^(k+1)(t) (t - m)` about the middle `m` (the
/// mean value theorem, on one smooth piece), as [`NurbsCurve::point_over`] already meets its
/// point. `None` (the caller evaluates the definition) for a line or conic generator, which
/// is closed form, a kind with no placing formula, and a box over an inside knot.
///
/// [`NurbsCurve::point_over`]: scx_nurbs::NurbsCurve::point_over
fn placed_jet<T>(
    p: &Procedural,
    u: Ivl,
    v: Ivl,
    place: impl FnOnce([Vec3<Ivl>; 3], ParamAxis) -> Option<Point3<T>>,
) -> Option<Point3<T>> {
    let (Generator::Nurbs(n), axis) = p.generator_along()? else {
        return None;
    };
    let t = if axis == ParamAxis::U { u } else { v };
    let (lo, hi) = (t.lo, t.hi);
    if !(lo <= hi && lo.is_finite() && hi.is_finite())
        || n.knots().iter().any(|&k| lo < k && k < hi)
    {
        return None;
    }
    let (g, [g1, g2, g3]) = n.jet_over::<Ivl, 3>(t, Approach::Above);
    let m = 0.5 * (lo + hi);
    let (_, [m1, m2, _]) = n.jet_over::<Ivl, 3>(Ivl::from(m), Approach::Above);
    let dt = t - Ivl::from(m);
    let meet = |wide: [Ivl; 3], mid: [Ivl; 3], next: [Ivl; 3]| {
        Vec3::from_array(core::array::from_fn(|i| {
            let (w, c) = (at3(wide, i), at3(mid, i) + at3(next, i) * dt);
            if c.lo <= w.hi && c.hi >= w.lo {
                Ivl::new(w.lo.max(c.lo), w.hi.min(c.hi))
            } else {
                w
            }
        }))
    };
    let jets = [Vec3::from_array(g), meet(g1, m1, g2), meet(g2, m2, g3)];
    place(jets, axis)
}

fn at3(x: [Ivl; 3], i: usize) -> Ivl {
    x.get(i).copied().unwrap_or_else(Ivl::whole)
}

fn analytic_jet1(s: &Surface, u: Ivl, v: Ivl, near: Point2) -> Option<Jet1> {
    let (ju, jv) = (Grad::var(u, 0), Grad::var(v, 1));
    let p = match s {
        Surface::Plane(k) => k.eval(ju, jv, near),
        Surface::Cylinder(k) => k.eval(ju, jv, near),
        Surface::Cone(k) => k.eval(ju, jv, near),
        Surface::Sphere(k) => k.eval(ju, jv, near),
        Surface::Torus(k) => k.eval(ju, jv, near),
        _ => return None,
    };
    let pick = |f: fn(Grad) -> Ivl| Vec3::new(f(p.x), f(p.y), f(p.z));
    Some(Jet1 {
        p: pick(|j| j.f),
        su: pick(|j| j.u),
        sv: pick(|j| j.v),
    })
}

fn analytic_jet(s: &Surface, u: Ivl, v: Ivl, near: Point2) -> Option<Jet> {
    let (ju, jv) = (Jet2::var(u, 0), Jet2::var(v, 1));
    let p = match s {
        Surface::Plane(k) => k.eval(ju, jv, near),
        Surface::Cylinder(k) => k.eval(ju, jv, near),
        Surface::Cone(k) => k.eval(ju, jv, near),
        Surface::Sphere(k) => k.eval(ju, jv, near),
        Surface::Torus(k) => k.eval(ju, jv, near),
        _ => return None,
    };
    let pick = |f: fn(Jet2) -> Ivl| Vec3::new(f(p.x), f(p.y), f(p.z));
    Some(Jet {
        p: pick(|j| j.f),
        su: pick(|j| j.u),
        sv: pick(|j| j.v),
        suu: pick(|j| j.uu),
        suv: pick(|j| j.uv),
        svv: pick(|j| j.vv),
    })
}

fn analytic_jet4(s: &Surface, u: Ivl, v: Ivl, near: Point2) -> Option<SurfaceJet<[Ivl; 3], 4>> {
    let (ju, jv) = (BoxJet::<5>::variable(u, 0), BoxJet::<5>::variable(v, 1));
    let p = match s {
        Surface::Plane(k) => k.eval(ju, jv, near),
        Surface::Cylinder(k) => k.eval(ju, jv, near),
        Surface::Cone(k) => k.eval(ju, jv, near),
        Surface::Sphere(k) => k.eval(ju, jv, near),
        Surface::Torus(k) => k.eval(ju, jv, near),
        _ => return None,
    };
    Some(BoxJet::partials(&[p.x, p.y, p.z]))
}

/// A value with its partials in `u` and `v` to order 2, each an interval enclosure over the
/// same box: the ring the analytic kinds' formulas are evaluated in. A quotient by a value
/// that may be 0 is the whole line (as [`Ivl`]'s), so the jet is then not finite.
#[derive(Clone, Copy, Debug)]
struct Jet2 {
    f: Ivl,
    u: Ivl,
    v: Ivl,
    uu: Ivl,
    uv: Ivl,
    vv: Ivl,
}

const Z: Ivl = Ivl::new(0.0, 0.0);

impl Jet2 {
    fn has_zero_partials(&self) -> bool {
        self.u == Z && self.v == Z && self.uu == Z && self.uv == Z && self.vv == Z
    }

    fn finite_first(&self) -> bool {
        self.f.is_finite() && self.u.is_finite() && self.v.is_finite()
    }

    /// The full product rule, also used for unbounded inputs.
    fn product(self, b: Self) -> Self {
        let (a, c) = (self, b);
        // Twice a product by a sum, not a second product: one rounding, not four.
        let (uu, vv) = (a.u * c.u, a.v * c.v);
        Self {
            f: a.f * c.f,
            u: a.u * c.f + a.f * c.u,
            v: a.v * c.f + a.f * c.v,
            uu: a.uu * c.f + (uu + uu) + a.f * c.uu,
            uv: a.uv * c.f + a.u * c.v + a.v * c.u + a.f * c.uv,
            vv: a.vv * c.f + (vv + vv) + a.f * c.vv,
        }
    }

    /// The variable `x` (`which` 0 for `u`, 1 for `v`) over its box.
    fn var(x: Ivl, which: usize) -> Self {
        let (du, dv) = if which == 0 {
            (Ivl::from(1.0), Z)
        } else {
            (Z, Ivl::from(1.0))
        };
        Self {
            f: x,
            u: du,
            v: dv,
            uu: Z,
            uv: Z,
            vv: Z,
        }
    }

    /// `1 / self`, by the chain rule on `1/x`: `r' = -x' r^2`, `r'' = 2 x'x' r^3 - x'' r^2`.
    fn recip(self) -> Self {
        let r = Ivl::from(1.0) / self.f;
        let r2 = r * r;
        let r3 = r2 * r;
        let two = Ivl::from(2.0);
        Self {
            f: r,
            u: Z - self.u * r2,
            v: Z - self.v * r2,
            uu: two * self.u * self.u * r3 - self.uu * r2,
            uv: two * self.u * self.v * r3 - self.uv * r2,
            vv: two * self.v * self.v * r3 - self.vv * r2,
        }
    }
}

impl Add for Jet2 {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            f: self.f + b.f,
            u: self.u + b.u,
            v: self.v + b.v,
            uu: self.uu + b.uu,
            uv: self.uv + b.uv,
            vv: self.vv + b.vv,
        }
    }
}

impl Sub for Jet2 {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            f: self.f - b.f,
            u: self.u - b.u,
            v: self.v - b.v,
            uu: self.uu - b.uu,
            uv: self.uv - b.uv,
            vv: self.vv - b.vv,
        }
    }
}

impl Mul for Jet2 {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let (a, c) = (self, b);
        // Multiplication by a lifted coefficient. Each finite interval
        // times zero widens either sign of zero to the same bounds.
        // Keep the addition order, which depends on the side of the lift.
        if c.has_zero_partials() && a.finite_first() {
            let z = Ivl::checked(0.0, 0.0);
            let twice = z + z;
            return Self {
                f: a.f * c.f,
                u: a.u * c.f + z,
                v: a.v * c.f + z,
                uu: a.uu * c.f + twice + z,
                uv: a.uv * c.f + z + z + z,
                vv: a.vv * c.f + twice + z,
            };
        }
        if a.has_zero_partials() && c.finite_first() {
            let z = Ivl::checked(0.0, 0.0);
            let twice = z + z;
            return Self {
                f: a.f * c.f,
                u: z + a.f * c.u,
                v: z + a.f * c.v,
                uu: z + twice + a.f * c.uu,
                uv: twice + z + a.f * c.uv,
                vv: z + twice + a.f * c.vv,
            };
        }
        a.product(c)
    }
}

impl Div for Jet2 {
    type Output = Self;
    #[allow(
        clippy::suspicious_arithmetic_impl,
        reason = "a quotient of jets is the product with the reciprocal's jet"
    )]
    fn div(self, b: Self) -> Self {
        self * b.recip()
    }
}

impl Ring for Jet2 {
    fn div_pair(self, other: Self, d: Self) -> (Self, Self) {
        let r = d.recip();
        (self * r, other * r)
    }

    fn lift(d: f64) -> Self {
        Self {
            f: Ivl::from(d),
            u: Z,
            v: Z,
            uu: Z,
            uv: Z,
            vv: Z,
        }
    }
}

/// A value with its first partials in `u` and `v`, each an interval enclosure over the same
/// box: [`Jet2`] without the second order.
#[derive(Clone, Copy, Debug)]
struct Grad {
    f: Ivl,
    u: Ivl,
    v: Ivl,
}

impl Grad {
    /// The variable `x` (`which` 0 for `u`, 1 for `v`) over its box.
    fn var(x: Ivl, which: usize) -> Self {
        let (u, v) = if which == 0 {
            (Ivl::from(1.0), Z)
        } else {
            (Z, Ivl::from(1.0))
        };
        Self { f: x, u, v }
    }
}

impl Add for Grad {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self {
            f: self.f + b.f,
            u: self.u + b.u,
            v: self.v + b.v,
        }
    }
}

impl Sub for Grad {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self {
            f: self.f - b.f,
            u: self.u - b.u,
            v: self.v - b.v,
        }
    }
}

impl Mul for Grad {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self {
            f: self.f * b.f,
            u: self.u * b.f + self.f * b.u,
            v: self.v * b.f + self.f * b.v,
        }
    }
}

impl Div for Grad {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        // (a / b)' = (a' - q b') / b, with q = a / b.
        let q = self.f / b.f;
        Self {
            f: q,
            u: (self.u - q * b.u) / b.f,
            v: (self.v - q * b.v) / b.f,
        }
    }
}

impl Ring for Grad {
    fn lift(d: f64) -> Self {
        Self {
            f: Ivl::from(d),
            u: Z,
            v: Z,
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::{Sphere, Torus};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;

    #[test]
    fn lifted_products_and_paired_quotients_keep_every_endpoint() {
        fn bits(a: Jet2) -> [[u64; 2]; 6] {
            [a.f, a.u, a.v, a.uu, a.uv, a.vv].map(|x| [x.lo.to_bits(), x.hi.to_bits()])
        }
        let x = Ivl::new(-0.2, 0.3);
        let y = Ivl::new(0.7, 1.1);
        let a = Jet2::var(x, 0) * Jet2::var(y, 1);
        let b = Jet2 { f: y, ..a };
        for d in [a, b, Jet2::lift(1.0), Jet2::lift(0.0)] {
            let (s, t) = a.div_pair(b, d);
            assert_eq!(bits(s), bits(a / d));
            assert_eq!(bits(t), bits(b / d));
        }
        for f in [x, Z, Ivl::from(-0.0), Ivl::from(1e-300), Ivl::whole()] {
            for u in [y, Z, Ivl::whole()] {
                let j = Jet2 {
                    f,
                    u,
                    v: x,
                    uu: y,
                    uv: f,
                    vv: u,
                };
                for k in [0.0, -0.0, 0.3, -1.0, f64::MAX] {
                    let c = Jet2::lift(k);
                    assert_eq!(bits(c * j), bits(c.product(j)));
                    assert_eq!(bits(j * c), bits(j.product(c)));
                }
            }
        }
    }

    fn frame() -> Frame {
        Frame::new(
            Point3::new(0.5, -0.25, 1.0),
            Vec3::new(0.0, 0.6, 0.8),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// The jet over a box holds the surface's own jet at points in it, and the point jet
    /// is narrow; the first-order jet too; for a sphere, a torus and their NURBS forms.
    #[test]
    fn jets_hold_the_surface_partials() {
        let r = Length::from_mm(2.0);
        let sphere = Surface::Sphere(Sphere::new(frame(), r, Sense::Forward).unwrap());
        let torus = Surface::Torus(
            Torus::new(
                frame(),
                Length::from_mm(3.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let ex = Extent2d::from_bounds(0.3, 0.2, 0.9, 0.7).unwrap();
        let nurbs = |s: &Surface| Surface::Nurbs(std::sync::Arc::new(s.to_nurbs(&ex).unwrap()));
        for s in [sphere.clone(), nurbs(&sphere), torus.clone(), nurbs(&torus)] {
            let piece = Extent2d::from_bounds(0.4, 0.3, 0.5, 0.4).unwrap();
            let patch = Patch::new(&s, &piece).unwrap();
            let over = patch.jet(Ivl::new(0.4, 0.5), Ivl::new(0.3, 0.4)).unwrap();
            let first = patch.jet1(Ivl::new(0.4, 0.5), Ivl::new(0.3, 0.4)).unwrap();
            for (u, v) in [(0.4, 0.3), (0.45, 0.37), (0.5, 0.4)] {
                // The piece's own arcs: from below at its upper ends (the sphere's and torus's
                // quarter arcs join at 0.5, where the second partials jump).
                let side = |x: f64, hi: f64| {
                    if x == hi {
                        Approach::Below
                    } else {
                        Approach::Above
                    }
                };
                let truth = s.jet::<2>(Point2::new(u, v), [side(u, 0.5), side(v, 0.4)]);
                let at = patch.jet_at(u, v).unwrap();
                let holds = |b: Vec3<Ivl>, t: Vec3, slack: f64| {
                    let h = |i: Ivl, x: f64| i.lo - slack <= x && x <= i.hi + slack;
                    h(b.x, t.x) && h(b.y, t.y) && h(b.z, t.z)
                };
                let get = |i, j| truth.get(i, j).unwrap();
                let pairs = [
                    (over.p, at.p, get(0, 0)),
                    (over.su, at.su, get(1, 0)),
                    (over.sv, at.sv, get(0, 1)),
                    (over.suu, at.suu, get(2, 0)),
                    (over.suv, at.suv, get(1, 1)),
                    (over.svv, at.svv, get(0, 2)),
                    (first.p, at.p, get(0, 0)),
                    (first.su, at.su, get(1, 0)),
                    (first.sv, at.sv, get(0, 1)),
                ];
                for (k, (b, a, t)) in pairs.into_iter().enumerate() {
                    assert!(holds(b, t, 1e-9), "{k} {s:?} {b:?} {t:?}");
                    assert!(holds(a, t, 1e-9), "{k} {a:?} {t:?}");
                }
            }
        }
    }

    /// Row PF4778: a box across a NURBS knot line (the sphere's NURBS form joins its quarter
    /// arcs at `u = 0.5`) is read through both pieces: the hull holds the surface's point and
    /// one-sided first partials at points either side of the line and on it from both sides.
    #[test]
    fn a_box_across_a_knot_line_holds_both_pieces() {
        let r = Length::from_mm(2.0);
        let sphere = Surface::Sphere(Sphere::new(frame(), r, Sense::Forward).unwrap());
        let ex = Extent2d::from_bounds(0.3, 0.2, 0.9, 0.7).unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(sphere.to_nurbs(&ex).unwrap()));
        let (u, v) = (Ivl::new(0.45, 0.55), Ivl::new(0.3, 0.4));
        let hull = Patch::jet1_over_pieces(&s, u, v, &mut Budget::unlimited())
            .unwrap()
            .unwrap();
        let holds = |b: Vec3<Ivl>, t: Vec3| {
            let h = |i: Ivl, x: f64| i.lo - 1e-9 <= x && x <= i.hi + 1e-9;
            h(b.x, t.x) && h(b.y, t.y) && h(b.z, t.z)
        };
        for (a, side) in [
            (0.45, Approach::Above),
            (0.5, Approach::Below),
            (0.5, Approach::Above),
            (0.55, Approach::Below),
        ] {
            for b in [0.3, 0.35, 0.4] {
                let t = s.jet::<1>(Point2::new(a, b), [side, Approach::Above]);
                let get = |i, j| t.get(i, j).unwrap();
                assert!(holds(hull.p, get(0, 0)), "p at {a} {b}");
                assert!(holds(hull.su, get(1, 0)), "su at {a} {b} {side:?}");
                assert!(holds(hull.sv, get(0, 1)), "sv at {a} {b}");
            }
        }
        // one piece's own box is that piece's jet
        let one = Patch::jet1_over_pieces(&s, Ivl::new(0.35, 0.45), v, &mut Budget::unlimited())
            .unwrap()
            .unwrap();
        let home = Patch::at(&s, Point2::new(0.4, 0.35))
            .unwrap()
            .jet1(Ivl::new(0.35, 0.45), v)
            .unwrap();
        assert_eq!(format!("{one:?}"), format!("{home:?}"));
    }

    /// The degree-one net through rows `(x, 0, z)`, `(x, 1, z)` for each `(x, z)` of `rows`
    /// on the `u` knots `knots` (clamped, one row per knot): the surface `(x(u), v, z(u))`,
    /// `x` and `z` piecewise linear between the rows (t2 1218y's reductions).
    fn ramp(knots: &[f64], rows: &[(f64, f64)]) -> Surface {
        let mut ku = vec![knots[0]];
        ku.extend_from_slice(knots);
        ku.push(knots[knots.len() - 1]);
        let points: Vec<[f64; 3]> = rows
            .iter()
            .flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let n = NurbsSurface::new(
            KnotVector::new(1, ku).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            scx_nurbs_surface::Net::new(rows.len(), 2, points).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(std::sync::Arc::new(n))
    }

    /// Krawczyk's test on `line(t) - S(u, v) = 0` in `(t, u, v)` about `mid`, with the
    /// inverse `inv` (rows), `line`'s rate `dt`, and the surface read through
    /// [`Patch::jet1_over_pieces`], as the blend's crossing of a face across reads it.
    fn proved(
        s: &Surface,
        line: impl Fn(Ivl) -> [Ivl; 3],
        dt: [f64; 3],
        mid: [f64; 3],
        inv: [[f64; 3]; 3],
    ) -> Option<scx_algo::krawczyk::ProvedRoot<3>> {
        let mut budget = Budget::unlimited();
        let jet =
            |a: Ivl, b: Ivl, budget: &mut Budget| Patch::jet1_over_pieces(s, a, b, budget).unwrap();
        let mut jb = Budget::unlimited();
        scx_algo::krawczyk::krawczyk_region(
            mid,
            inv,
            |[t, a, b]: [Ivl; 3]| -> Result<_, ()> {
                let Some(j) = jet(a, b, &mut budget) else {
                    return Ok(None);
                };
                let c = line(t);
                Ok(Some([c[0] - j.p.x, c[1] - j.p.y, c[2] - j.p.z]))
            },
            |[_, a, b]: [Ivl; 3]| -> Result<_, ()> {
                let Some(j) = jet(a, b, &mut jb) else {
                    return Ok(None);
                };
                Ok(Some([
                    dt.map(Ivl::from),
                    [-j.su.x, -j.su.y, -j.su.z],
                    [-j.sv.x, -j.sv.y, -j.sv.z],
                ]))
            },
        )
        .unwrap()
    }

    /// A net of period `knots.last()` whose height is `z` at its knots, straight between them.
    fn heights(knots: &[f64], z: &[f64]) -> Surface {
        let last = knots.len() - 1;
        let mut u = vec![knots[0]];
        u.extend(knots);
        u.push(knots[last]);
        let points = z.iter().flat_map(|&z| [0.0, 1.0].map(|y| [0.0, y, z]));
        let n = NurbsSurface::new(
            KnotVector::new(1, u).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            scx_nurbs_surface::Net::new(z.len(), 2, points.collect()).unwrap(),
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
        Surface::Nurbs(std::sync::Arc::new(n))
    }

    /// t2 1261K: a copy's line is rounded as written, so a box beside it may need the span past it.
    /// The knot `1/4 + e` on turn -3 stands at `-0.875 - 5e` and is written at `-0.875 - 8e`: a box
    /// from `-0.875 - 6e` is on both sides of it, and one ending at 1.1 as written is past the knot
    /// 0.1 of the copy +1. Both slopes have to be in the hull, and on neither is one piece accepted.
    #[test]
    fn a_box_by_a_line_that_rounds_reads_both_spans() {
        let e = 0.25 * f64::EPSILON;
        let (k, p) = (0.25 + e, 0.375 + 2.0 * e);
        let s = heights(&[0.0, k, 0.3125, p], &[0.0, 1.0, 1.0, 0.0]);
        let v = Ivl::new(0.2, 0.6);
        let slopes = |s: &Surface, u: Ivl| {
            let j = Patch::jet1_over_pieces(s, u, v, &mut Budget::unlimited());
            j.unwrap().unwrap().su.z
        };
        let written = k + -3.0 * p;
        assert_eq!(written, -0.875 - 8.0 * e);
        let u = Ivl::new(written.next_up(), written.next_up().next_up());
        assert_eq!((u.lo, u.hi), (-0.875 - 6.0 * e, -0.875 - 4.0 * e));
        let got = slopes(&s, u);
        assert!(got.lo <= 0.0 && got.hi >= 3.999, "{got:?}");
        // clear of the line, one span
        let got = slopes(&s, Ivl::new(written + 0.01, written + 0.02));
        assert!(got.mag() < 1e-9, "{got:?}");

        let next = 0.1 + 1e-9;
        let s = heights(&[0.0, 0.1, next, 1.0], &[0.0, 0.0, 1.0, 0.0]);
        let got = slopes(&s, Ivl::new(1.05, 0.1 + 1.0));
        assert!(got.lo <= 0.0 && got.hi >= 0.99e9, "{got:?}");
        // on the net's own copy nothing is moved: the span the box lies in alone
        let got = slopes(&s, Ivl::new(0.05, 0.1));
        assert!(got.mag() < 1e-9, "{got:?}");
    }

    /// t2 1264B: so many periods out that a number of turns and the next are one `f64`, no copy's
    /// spans can be told. The box is refused, at no cost, and no piece holds it; nearer, on both
    /// sides, it is read.
    #[test]
    fn a_box_too_many_periods_out_is_refused() {
        let s = heights(&[0.0, 0.5, 1.0], &[0.0, 1.0, 0.0]);
        let v = Ivl::new(0.2, 0.6);
        let over = |u: Ivl| {
            let mut budget = Budget::new(100);
            Patch::jet1_over_pieces(&s, u, v, &mut budget).unwrap()
        };
        let far = (1_u64 << 53) as f64;
        for at in [far + 2.0, -far - 2.0, 2.0 * far, 1e300, -1e300] {
            assert!(over(Ivl::from(at)).is_none(), "{at}");
            assert!(Patch::at(&s, Point2::new(at, 0.5)).is_none(), "{at}");
        }
        assert!(over(Ivl::new(far, far + 2.0)).is_none());
        assert!(over(Ivl::new(-far - 2.0, -far)).is_none());
        let near = (1_u64 << 40) as f64;
        for m in [near, -near] {
            let j = over(Ivl::new(m + 0.125, m + 0.25)).unwrap();
            assert!((j.su.z - Ivl::from(2.0)).mag() < 1e-9, "{:?}", j.su.z);
        }
    }

    /// t2 1218y: across two adjacent `f64` knots `a < b = 0.5` the ramp climbs 1 in one
    /// ulp (`z' = 2^54`); a box over `[a, b]` reads that span (the middle of `[a, b]` rounds
    /// to `b`, and a pick by middles read the span above `b` twice and this one never).
    #[test]
    fn a_box_over_a_one_ulp_span_reads_that_span() {
        let b = 0.5_f64;
        let a = b.next_down();
        let s = ramp(
            &[0.0, a, b, 1.0],
            &[(0.0, 0.0), (a, 0.0), (b, 1.0), (1.0, 1.0)],
        );
        let v = Ivl::new(0.25, 0.75);
        let mut budget = Budget::unlimited();
        let j = Patch::jet1_over_pieces(&s, Ivl::new(a, b), v, &mut budget)
            .unwrap()
            .unwrap();
        let slope = 1.0 / (b - a); // 2^54, one ulp below 0.5
        assert!(j.su.z.lo <= slope && slope <= j.su.z.hi, "{:?}", j.su.z);
        // t2 1218zf: the point over `[a, b] x {0.5}` holds both z(a) = 0 and z(b) = 1 (the
        // blend leaver's foot reads it so, `PF5536`); one piece's formula picked at the box's
        // middle, which rounds to `b`, gave z within 4e-15 of 1
        let j = Patch::jet1_over_pieces(&s, Ivl::new(a, b), Ivl::from(0.5), &mut budget)
            .unwrap()
            .unwrap();
        assert!(j.p.z.lo <= 0.0 && 1.0 <= j.p.z.hi, "{:?}", j.p.z);
        // the box reaching from below `a` past `b` reads all three spans, charged two
        let used = budget.used();
        let j = Patch::jet1_over_pieces(&s, Ivl::new(0.25, 0.75), v, &mut budget)
            .unwrap()
            .unwrap();
        assert!(j.su.z.lo <= 0.0 && slope <= j.su.z.hi, "{:?}", j.su.z);
        assert_eq!(budget.used() - used, 2);
        // a box with an end exactly on a knot reads only the span it lies in
        // (a flat piece's `z'` is 0, enclosed; the jump's is 2^54)
        for x in [Ivl::new(0.0, a), Ivl::new(b, 1.0)] {
            let j = Patch::jet1_over_pieces(&s, x, v, &mut budget)
                .unwrap()
                .unwrap();
            assert!(j.su.z.mag() <= 1e-9, "{x:?}: {:?}", j.su.z);
        }
        // a point on a knot reads both sides' one-sided partials
        let j = Patch::jet1_over_pieces(&s, Ivl::from(b), v, &mut budget)
            .unwrap()
            .unwrap();
        assert!(j.su.z.lo <= 0.0 && slope <= j.su.z.hi, "{:?}", j.su.z);
        assert!(j.p.z.lo <= 1.0 && 1.0 <= j.p.z.hi, "{:?}", j.p.z);
        // past the domain's ends the end spans continue
        let j = Patch::jet1_over_pieces(&s, Ivl::new(1.0, 1.5), v, &mut budget)
            .unwrap()
            .unwrap();
        assert!(j.su.z.mag() <= 1e-9, "{:?}", j.su.z);
        // a budget the extra pieces exhaust refuses before reading any
        let mut tight = Budget::new(1);
        assert!(Patch::jet1_over_pieces(&s, Ivl::new(0.25, 0.75), v, &mut tight).is_err());
    }

    /// t2 1218y: on the ramp above, `(r, 0.5, t) - S(u, v) = 0` with `r = 0.5 + 1e-13` has
    /// its only root at `t = 1` (`u = r`, past the jump). Krawczyk's test about
    /// `(0, 0.5 - 1e-13, 0.5)` (a box `|t| <= 1e-12`) proves no root there: before the pick by
    /// span index it certified `|t| <= 2.44e-26`.
    #[test]
    fn no_root_is_proved_beside_a_one_ulp_jump() {
        let b = 0.5_f64;
        let a = b.next_down();
        let s = ramp(
            &[0.0, a, b, 1.0],
            &[(0.0, 0.0), (a, 0.0), (b, 1.0), (1.0, 1.0)],
        );
        let r = 0.5 + 1e-13;
        let got = proved(
            &s,
            |t| [Ivl::from(r), Ivl::from(0.5), t],
            [0.0, 0.0, 1.0],
            [0.0, 0.5 - 1e-13, 0.5],
            [[0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]],
        );
        if let Some(p) = got {
            assert!(p.root[0].lo <= 1.0 && 1.0 <= p.root[0].hi, "{p:?}");
        }
    }

    /// t2 1218y: at `b = 1e9` with `a` the `f64` below, the ramp `z = u - L` up to `a` and
    /// `u - R` from `b` (`L, R = b -+ 0.0002`, the jump between of slope about -3355) meets
    /// the line `(t - b, 0.5, 0)` three times: at `u = L`, `u = R` and inside `[a, b]`.
    /// Started on the root at `L`, Krawczyk's first box (radius about `1e-3`) holds all three,
    /// so no root is proved unique there: before the pick by span index it was.
    #[test]
    fn three_crossings_in_a_box_are_not_proved_one() {
        let b = 1e9_f64;
        let a = b.next_down();
        let (l, r) = (b - 0.0002, b + 0.0002);
        let s = ramp(
            &[b - 1.0, a, b, b + 1.0],
            &[
                (-1.0, b - 1.0 - l),
                (a - b, a - l),
                (0.0, b - r),
                (1.0, b + 1.0 - r),
            ],
        );
        let got = proved(
            &s,
            |t| [t - Ivl::from(b), Ivl::from(0.5), Ivl::from(0.0)],
            [1.0, 0.0, 0.0],
            [l, l, 0.5],
            [[1.0, 0.0, -1.0], [0.0, 0.0, -1.0], [0.0, -1.0, 0.0]],
        );
        if let Some(p) = got {
            let [_, u, _] = p.region;
            assert!(!(u.lo <= l && r <= u.hi), "three roots in {p:?}");
        }
    }
}
