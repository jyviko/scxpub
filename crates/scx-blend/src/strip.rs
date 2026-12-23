// Written for solidcorex. Apache-2.0.
//! Row `PF6353`: which edge of a strip with no width is a round's rail, and which edge at the
//! rail's end is the round's own section, told by what the insert made, not by what lies near.
//!
//! A strip given to a round ([`crate::insert`]'s `take_strip`) lets the round's section with the
//! face past the strip carry on the strip's own edge with that face as one smooth boundary. That
//! holds for three reasons and only with all of them: the round is tangent to the strip's plane
//! along the rail (a ball of one radius between two planes, [`crate::far_edge::Wedge`]); the
//! edge carried on is the plane's section with the face across, which crosses the plane there;
//! and the curve that carries it on is the same round's section with the same face. A
//! cap's or a corner's edge, a rib, or a section of another blend gives none of them, so each
//! identity is kept from where it is made ([`StripRail`]) and an edge without one is left as it is.
//!
//! A chamfer's rail between two planes is told the same way (row `PF7133`), and takes a strip as
//! narrow. The bevel meets the strip's plane there at an angle, so it stands off the strip's far side
//! by up to the strip's width, and its own end sections are run on to the far edge in place of being
//! carried on by the strip's short edges.

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::Resolution;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::{
    Aim, Bracket, GapError, NEAR, PcurveAim, PcurveError, PcurveFit, PcurveFitError, Short,
    Surface, curve_curve_gap, pcurve_edge_gap, pcurve_of, pcurve_of_projection, spline_pcurve,
};

use crate::insert::InsertError;

/// A rail proved a line on its support's plane, with the blend's own end sections.
#[derive(Debug, Clone, Copy)]
pub(crate) struct StripRail {
    pub(crate) rail: EdgeId,
    /// The face the rail lies on, a plane.
    pub(crate) support: FaceId,
    /// The support plane's unit normal.
    pub(crate) normal: Vec3,
    /// The blend's face.
    pub(crate) blend: FaceId,
    /// At the rail's start and its end, the blend's section that starts there and the end face
    /// it is the section with; `None` where the blend does not end on a face there.
    pub(crate) sections: [Option<(EdgeId, FaceId)>; 2],
    /// Whether the blend is tangent to the support along the rail: a round, not a chamfer.
    pub(crate) smooth: bool,
}

/// The rail a strip on `face` with edges `uses` lies beside: the one rail of that support
/// in its loop, a round's before a chamfer's. `None` for none, and for more than one, where which
/// blend takes the strip is not told.
pub(crate) fn rail_of(rails: &[StripRail], face: FaceId, uses: &[EdgeId]) -> Option<StripRail> {
    let one = |smooth: bool| {
        let mut own = rails
            .iter()
            .filter(|r| r.smooth == smooth && r.support == face && uses.contains(&r.rail));
        (own.next(), own.next())
    };
    match (one(true), one(false)) {
        ((Some(rail), None), _) | ((None, _), (Some(rail), None)) => Some(*rail),
        _ => None,
    }
}

/// A strip taken: its rail, the edges in the rail's place, each with the proved bound of its
/// lift on the blend ([`lift_on`]), and the rail's ends.
#[derive(Debug, Clone)]
pub(crate) struct Stripped {
    pub(crate) rail: StripRail,
    pub(crate) chain: Vec<(EdgeId, f64)>,
    pub(crate) ends: [VertexId; 2],
}

/// The upper end a gap search proved, `None` where it proved none: not known is not zero.
fn proved(gap: Result<Bracket, GapError>) -> Result<Option<Bracket>, InsertError> {
    let b = match gap {
        Ok(b) => b,
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => return Err(InsertError::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => return Err(InsertError::Stopped),
        Err(GapError::Undecided { reached, .. }) => reached,
        Err(_) => return Ok(None),
    };
    Ok(b.upper().is_finite().then_some(b))
}

/// Whether the edge `of` is not told from the curve of `from` at the zone: its one-sided distance is
/// proved no more than `zone`. One proved past it, or left straddling it, is a face's edge: the
/// search's width is no part of the zone.
pub(crate) fn unresolved(
    (of, over): (&Curve, Extent1d),
    (from, along): (&Curve, Extent1d),
    zone: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let zone = zone.mm();
    let gap = curve_curve_gap(of, &over, from, &along, Aim::near(zone), budget, stop);
    Ok(proved(gap)?.is_some_and(|b| b.upper() <= zone))
}

/// The proved upper bound of how far `pc`'s lift on `surface` stands from `curve` at its own
/// parameter, over all of `over`; `None` where none is proved.
pub(crate) fn lift_gap(
    surface: &Surface,
    pc: &Curve2,
    (curve, over): (&Curve, Extent1d),
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let aim = Aim::Width(NEAR * res.approx().mm());
    let gap = pcurve_edge_gap(surface, pc, curve, &over, aim, budget, stop);
    Ok(proved(gap)?.map(|b| b.upper()))
}

/// The pcurve a blend's face `surface` stores for the edge `curve` over `over` of a strip it
/// takes, and the proved bound of its lift from the edge; `None` where no lift is proved within
/// the zone, and the strip stays a face. A round is tangent to the strip and has the edge's own
/// pcurve; a chamfer has its projection. Where neither has a closed form the pcurve is fitted,
/// `off` (the edge's distance from the surface) past the approximation tolerance and never past
/// the zone.
///
/// The bound is of the lift stored and not of the distance to the surface: a circle's closed form
/// on a leaning plane keeps its radius, and lifts to `r (1 - cos)` from the edge beside a plane
/// 1e-8 away.
pub(crate) fn lift_on(
    (curve, over): (&Curve, Extent1d),
    surface: &Surface,
    smooth: bool,
    res: Resolution,
    off: impl FnOnce(&mut Budget) -> Result<f64, InsertError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve2, f64)>, InsertError> {
    #[cfg(test)]
    if tests::refused(stop) {
        return Ok(None);
    }
    let zone = res.zone();
    let form = if smooth {
        pcurve_of(curve, surface, over, res)
    } else {
        pcurve_of_projection(curve, surface, over, res, zone)
    };
    let (pc, lift) = match form {
        Ok(pc) => {
            let lift = lift_gap(surface, &pc, (curve, over), res, budget, stop)?;
            (pc, lift)
        }
        // no closed form, or one it is not near enough: a side slanting off a cylinder's ruling
        // by less than its form is told apart by
        Err(PcurveError::NoClosedForm { .. } | PcurveError::Inexact { .. }) => {
            let aim = PcurveAim::within((res.approx().mm() + off(budget)?).min(zone.mm()));
            match spline_pcurve(curve, surface, over, aim, res, budget, stop) {
                Ok(fit) => {
                    let bound = fit.bound;
                    (PcurveFit::Fitted(fit).curve(), Some(bound))
                }
                Err(PcurveFitError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(PcurveFitError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Ok(None),
            }
        }
        Err(_) => return Ok(None),
    };
    Ok(lift.filter(|l| *l <= zone.mm()).map(|l| (pc, l)))
}

/// Whether the edge leaving the rail's end along the unit `along` is, there, the section of the
/// strip's plane (unit normal `strip`) with the face across (unit normal `across`): the two cross,
/// and it runs along both. The round's section with that face then has its direction.
pub(crate) fn carried_on(strip: Vec3, across: Vec3, along: Vec3) -> bool {
    // planes nearer parallel than this bound no wedge either ([`crate::far_edge`]); the edge's
    // direction is read off its curve, good to the fit's direction (some 1e-7)
    strip.cross(across).length() > 1e-3
        && along.dot(strip).abs() <= 1e-6
        && along.dot(across).abs() <= 1e-6
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use core::f64::consts::PI;
    use scx_brep::Document;
    use scx_curve::{Circle, Line};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::Point3;
    use scx_surface::{Plane, curve_surface_gap};
    use scx_testkit::bodies::made;

    /// A strip is given over at its round's own rail wherever that stands in the loop; one whose
    /// new edges are a rib, a cap's edge or another support's rail is not, nor one with two rails.
    #[test]
    fn a_strip_is_told_by_its_own_rail_in_any_order_and_by_no_other_edge() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let sides = [10.0; 3].map(Length::from_mm);
        let b = made::block(&frame, sides, &Document::default())
            .unwrap()
            .body;
        let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let e: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
        let rail = |rail, support| StripRail {
            rail,
            support,
            normal: Vec3::new(1.0, 0.0, 0.0),
            blend: faces[5],
            sections: [None, Some((e[4], faces[3]))],
            smooth: true,
        };
        let rails = [rail(e[0], faces[0]), rail(e[1], faces[1])];
        let of = |face, uses: &[EdgeId]| rail_of(&rails, face, uses).map(|r| r.rail);
        for uses in [[e[0], e[2], e[3]], [e[2], e[0], e[3]], [e[3], e[2], e[0]]] {
            assert_eq!(of(faces[0], &uses), Some(e[0]));
        }
        // the section of the round itself, a cap's edges, and the other support's rail
        assert_eq!(of(faces[0], &[e[4], e[2], e[3]]), None);
        assert_eq!(of(faces[0], &[e[1], e[2], e[3]]), None);
        // the rail in a loop of a face it is not the support of
        assert_eq!(of(faces[2], &[e[0], e[2], e[3]]), None);
        // two rounds beside one strip
        let both = [rail(e[0], faces[0]), rail(e[2], faces[0])];
        assert!(rail_of(&both, faces[0], &[e[0], e[2], e[3]]).is_none());
        // a chamfer's rail alone, and beside a round's
        let bevel = StripRail {
            smooth: false,
            ..rail(e[2], faces[0])
        };
        let by = |rails: &[StripRail]| rail_of(rails, faces[0], &[e[0], e[2]]).map(|r| r.rail);
        assert_eq!(by(&[bevel]), Some(e[2]));
        assert_eq!(by(&[bevel, rail(e[0], faces[0])]), Some(e[0]));
    }

    /// The far edge of a strip beside a bevel that leans by `lean` from the plane z = 0 about the
    /// x axis: the arc `(cos t, -1 + 9e-6 + sin t, 0)` about its top.
    fn arc_beside(lean: f64) -> (Curve, Extent1d, Surface) {
        let up = Frame::new(Point3::new(0.0, -1.0 + 9e-6, 0.0), Vec3::Z, Vec3::X).unwrap();
        let arc = Circle::new(up, Length::from_mm(1.0), Sense::Forward).unwrap();
        let (s, c) = (fmath::sin(lean), fmath::cos(lean));
        let bevel = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -s, c), Vec3::X).unwrap();
        let mid = core::f64::consts::FRAC_PI_2;
        let over = Extent1d::new(mid - 1e-3, mid + 1e-3).unwrap();
        (Curve::Circle(arc), over, Surface::Plane(Plane::new(bevel)))
    }

    /// The lift recorded is the stored circle's, 4.500078e-6 off the arc, where the arc itself is
    /// within 2.7e-8 of the bevel's plane. Both by hand: the circle in the plane has its top at
    /// `1 + (9e-6 - 1) cos` against the projection's `9e-6 cos`, so it stands `1 - cos` along the
    /// plane and `9e-6 sin` across it.
    #[test]
    fn a_chamfers_record_is_the_stored_lift_and_not_the_distance_to_its_plane() {
        let lean = 0.003;
        let (arc, over, bevel) = arc_beside(lean);
        let res = Resolution::default();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let near = curve_surface_gap(&arc, &over, &bevel, Aim::Width(1e-9), &mut budget, &stop);
        let near = near.unwrap().upper();
        assert!((near - 2.7e-8).abs() < 1.1e-9, "{near:e}");
        let none = |_: &mut Budget| -> Result<f64, InsertError> { unreachable!("a closed form") };
        let made = lift_on((&arc, over), &bevel, false, res, none, &mut budget, &stop);
        let (pc, lift) = made.unwrap().unwrap();
        assert!(matches!(pc, Curve2::Circle(_)));
        let along = 1.0 - fmath::cos(lean);
        let truth = fmath::hypot(along, 9e-6 * fmath::sin(lean));
        assert!((truth - 4.500_078e-6).abs() < 1e-12, "{truth:e}");
        // no less than the truth, and no more past it than the search's width
        let width = NEAR * res.approx().mm();
        assert!(lift >= truth && lift <= truth + width, "{lift:e}");
    }

    /// A strip 1.5e-5 wide is a face although a bevel at 30 degrees stands off its far edge by
    /// 7.5e-6 only, within the zone. So is one past the zone by a rounding of a far crossing
    /// (5e-12), which no search tells from the zone: not proved within it is not within it. The
    /// same width reads the same with the far edge split, though each piece is then its own
    /// search. One 9e-6 wide is not told from its rail.
    #[test]
    fn a_strip_wider_than_the_zone_is_kept_however_near_the_bevel_is() {
        let res = Resolution::default();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let line = |y: f64| Curve::Line(Line::new(Point3::new(0.0, y, 0.0), Vec3::X).unwrap());
        let span = |a, b| Extent1d::new(a, b).unwrap();
        let over = span(0.0, 10.0);
        let (s, c) = (fmath::sin(PI / 6.0), fmath::cos(PI / 6.0));
        let bevel = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -s, c), Vec3::X).unwrap();
        let bevel = Surface::Plane(Plane::new(bevel));
        for (w, gone) in [
            (9e-6, true),
            (1e-5 + 5e-12, false),
            (1.0005e-5, false),
            (1.01e-5, false),
            (1.5e-5, false),
        ] {
            let (rail, far) = (line(0.0), line(w));
            for piece in [over, span(0.0, 3.7), span(3.7, 3.8), span(3.8, 10.0)] {
                let zone = res.zone();
                let told = unresolved((&far, piece), (&rail, over), zone, &mut budget, &stop);
                assert_eq!(told.unwrap(), gone, "{w:e} over {piece:?}");
            }
            let none = |_: &mut Budget| -> Result<f64, InsertError> { unreachable!("a line") };
            let made = lift_on((&far, over), &bevel, false, res, none, &mut budget, &stop);
            let (_, lift) = made.unwrap().unwrap();
            assert!((lift - w * s).abs() <= NEAR * res.approx().mm(), "{lift:e}");
        }
    }

    /// The calls whose lifts are refused, each known by its own [`Stop`], and how many of them
    /// were asked so far.
    static REFUSED: std::sync::Mutex<Vec<(usize, usize)>> = std::sync::Mutex::new(Vec::new());

    /// Whether the lift asked for by the call `stop` is of is refused ([`REFUSED`]).
    pub(super) fn refused(stop: &Stop) -> bool {
        let key = std::ptr::from_ref(stop) as usize;
        let mut calls = REFUSED.lock().unwrap();
        let call = calls.iter_mut().find(|c| c.0 == key);
        call.is_some_and(|c| {
            c.1 += 1;
            true
        })
    }

    /// A strip narrow enough whose lift is not proved is cut as a face is: asked before either way
    /// it is left whole for the round or chamfer is settled, what is left of it once its short side
    /// has gone (a column with a level top, that side as long as the strip is wide) or all of it (a
    /// top that rises 6 in 1, that side past a collapse). The part is a column's side run down onto
    /// a round of 9 (`runon_inclusive`). Refused its lift, the strip stays, one face more, and the
    /// body is a sound solid.
    #[test]
    fn a_strip_with_no_proved_lift_is_cut_as_a_face_before_it_is_left_whole() {
        use crate::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
        use scx_boolean::{BooleanOp, boolean};
        use scx_brep::Brep;
        use scx_num::cert::Proofs;
        use scx_surface::blend::Section;

        let doc = Document::default();
        let mm = Length::from_mm;
        let block = |at: [f64; 3], size: [f64; 3]| {
            let at = Point3::new(at[0], at[1], at[2]);
            let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
            made::block(&frame, size.map(mm), &doc).unwrap().body
        };
        let edge = |b: &Brep, at: Point3| {
            let on = |e: &scx_brep::Edge<'_>| {
                let [p, q] = [e.start().point(), e.end().point()];
                ((p - at).length() + (q - at).length() - (p - q).length()).abs() < 1e-9
            };
            b.edges().find(on).unwrap().id()
        };
        // the blend, its lifts refused where `refuse` says, and how many it asked for then
        let blended_or = |b: &Brep, e: EdgeId, size: Size, section, refuse: bool| {
            let ask = BlendAsk {
                edges: vec![e],
                size,
                section,
            };
            let settings = scx_brep::op::Settings::new().with_proofs(Proofs::Sample);
            let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
            let trace = scx_brep::op::NoTrace;
            let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
            let key = std::ptr::from_ref(&stop) as usize;
            if refuse {
                REFUSED.lock().unwrap().push((key, 0));
            }
            let made = blend_with(b, &[ask], &BlendOptions::default(), &mut cx);
            let mut calls = REFUSED.lock().unwrap();
            let asked = calls.iter().find(|c| c.0 == key).map_or(0, |c| c.1);
            calls.retain(|c| c.0 != key);
            (made.map(|m| m.done.body), asked)
        };
        let blended = |b: &Brep, e, size, section| blended_or(b, e, size, section, false).0;
        let cube = block([0.0; 3], [20.0; 3]);
        let front = edge(&cube, Point3::new(10.0, 0.0, 20.0));
        let cube = blended(&cube, front, Size::Radius(mm(9.0)), Section::Circle).unwrap();
        // the column, 10 x 10 from z 10, its top at `30 + rise y`
        let part = |rise: f64| {
            let at = |y: f64, z: f64| scx_num::vector2d::Point2::new(y, z);
            let outline = [
                at(0.0, 10.0),
                at(10.0, 10.0),
                at(10.0, 30.0 + 10.0 * rise),
                at(0.0, 30.0),
            ];
            let sides = (0..4)
                .map(|k| made::Segment::line(outline[k], outline[(k + 1) % 4]))
                .collect();
            let region = made::Region::new(sides, vec![], doc.resolution()).unwrap();
            let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
            let span = made::Span::new(mm(0.0), mm(10.0));
            let column = made::extrude(&region, &frame, span, &doc).unwrap().body;
            let settings = scx_brep::op::Settings::new();
            let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
            let trace = scx_brep::op::NoTrace;
            let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
            let made = boolean(&cube, &column, BooleanOp::Union, &mut cx).unwrap();
            made.body
        };
        let read = |b: &Brep| {
            let settings = scx_brep::op::Settings::new();
            let (mut scratch, stop) = (scx_brep::op::Scratch::new(), Stop::new());
            let trace = scx_brep::op::NoTrace;
            let mut cx = scx_brep::op::Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
            let report = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
            let sound = report.is_clean() && report.class == scx_check::Class::Solid;
            (b.faces().count(), b.edges().count(), sound)
        };
        let d = 10.0 - 9e-6;
        let mut wrong = Vec::new();
        for rise in [0.0, 6.0] {
            let part = part(rise);
            let e = edge(&part, Point3::new(10.0, 10.0, 25.0));
            let sizes = [
                (Size::Radius(mm(d)), Section::Circle),
                (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord),
            ];
            for (size, section) in sizes {
                let taken = blended(&part, e, size.clone(), section).unwrap();
                let (kept, asked) = blended_or(&part, e, size, section, true);
                let case = format!("{section:?} rise {rise}: asked {asked}");
                match kept {
                    Ok(kept) => {
                        let (was, now) = (read(&taken), read(&kept));
                        if asked == 0 || now.0 != was.0 + 1 || !was.2 || !now.2 {
                            wrong.push(format!("{case}, {was:?} to {now:?}"));
                        }
                    }
                    Err(x) => wrong.push(format!("{case}, {x:?}")),
                }
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    /// An edge along both faces is carried on; one that turns off either, however little past
    /// what a fit's direction is good to, and one where the faces are tangent, is not.
    #[test]
    fn an_edge_that_leaves_either_face_is_not_carried_on() {
        let v = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        let (strip, across) = (v(1.0, 0.0, 0.0), v(0.0, 0.6, 0.8));
        let along = v(0.0, 0.8, -0.6);
        assert!(carried_on(strip, across, along) && carried_on(strip, across, -along));
        let turned = |by: Vec3| {
            let d = along + by;
            d / d.length()
        };
        assert!(!carried_on(strip, across, turned(strip * 1e-3)));
        assert!(!carried_on(strip, across, turned(across * 1e-3)));
        assert!(!carried_on(strip, strip, along));
    }
}
