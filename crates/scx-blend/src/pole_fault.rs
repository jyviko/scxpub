// Written for solidcorex. Apache-2.0.
//! A blend that fails at a pole of a ball's face (row `PF7287`): what shows that it is the pole
//! it fails at, read where it fails.
//!
//! The chart of a ball's face has no direction at a pole: its line there is one point, and `u`
//! jumps across it. A use that runs on over the pole leaves the chart; a rail through the pole
//! has no one pcurve. Each is seen on the draft or the rail that fails, before it is dropped
//! ([`PoleFault`]). [`named`] then calls the blend's failure [`InsertError::AtPole`] where that
//! pole is the end of an edge asked. A failure that shows no such link stays the defect it is,
//! whatever face or vertex it names (a loop that misses closing by a turn among them: that a pole
//! has come to lie inside the face is one reading of it, a misplaced chart copy another); the
//! pole near it is only told with it ([`InsertError::BesidePole`]).

use scx_brep::{
    Brep, Draft, EdgeId, EdgeShape, FaceId, FinishCause, GeometryCause, Locus, Unfinished, UseGeom,
    VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_surface::{PcurveError, Pole, Sphere, Surface};

use crate::corner::CornerError;
use crate::{BlendAsk, InsertError};

/// How a failure meets the pole.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PoleLink {
    /// A use of the draft's ball face runs over the pole and on, off the chart.
    Over {
        /// The draft's edge.
        edge: EdgeId,
        /// The use's sense.
        sense: Sense,
        /// The edge's parameter at the pole.
        at: f64,
    },
    /// A corner's rail runs through the pole on the ball's face.
    Rail {
        /// The rail's parameter at the pole.
        at: f64,
    },
}

/// A failure at a pole of a ball's face, as the failing step saw it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PoleFault {
    /// The ball's face, in the body or draft of that step.
    pub face: FaceId,
    /// Its ball's radius, in mm: with the pole, the ball, but for one that touches it there.
    pub radius: f64,
    /// The pole.
    pub pole: Point3,
    /// How it is met.
    pub link: PoleLink,
}

/// A corner's rail through a pole of a ball's face: what a [`CornerError`] says of the
/// [`PoleFault`] it is, which it is no larger for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PoleRail {
    /// The ball's face, in the body of that step.
    pub face: FaceId,
    /// Its ball's radius, in mm.
    pub radius: f64,
    /// The pole.
    pub pole: Point3,
    /// The rail's parameter there.
    pub at: f64,
}

impl PoleRail {
    const fn fault(self) -> PoleFault {
        PoleFault {
            face: self.face,
            radius: self.radius,
            pole: self.pole,
            link: PoleLink::Rail { at: self.at },
        }
    }
}

/// A [`PoleFault`] of a draft, with the uses its ball's face had there: what tells which face of
/// the body asked it is, whatever id the step gave it.
#[derive(Debug, Clone, PartialEq)]
pub struct DraftFault {
    /// The failure.
    pub fault: PoleFault,
    /// The face's uses along a curve.
    rim: Vec<(EdgeId, Sense, EdgeShape)>,
}

/// The uses of `draft`'s `face` along a curve, each with its edge's shape.
fn rim(draft: &Draft, face: FaceId) -> Option<Vec<(EdgeId, Sense, EdgeShape)>> {
    let kept = draft.face(face)?.uses().filter_map(|u| {
        let shape = u.edge()?.shape()?;
        matches!(shape, EdgeShape::Curve { .. })
            .then(|| (u.record().edge, u.sense(), shape.clone()))
    });
    Some(kept.collect())
}

/// A draft that does not finish at `res`, as the blend's error: with the pole it fails at,
/// where the cause is one ([`of_draft`]).
pub(crate) fn unfinished(res: Resolution) -> impl FnOnce(Box<Unfinished>) -> InsertError {
    move |u| {
        let pole = of_draft(&u.draft, &u.cause, res).map(Box::new);
        InsertError::Finish(Box::new(u.cause), pole)
    }
}

/// The pole of a ball's face `cause` is at in `draft`: a use that leaves the chart over it.
/// `None` for any other cause, and where the draft's own geometry there is not at a pole.
fn of_draft(draft: &Draft, cause: &FinishCause, res: Resolution) -> Option<DraftFault> {
    let fault = in_draft(draft, cause, res)?;
    let rim = rim(draft, fault.face)?;
    Some(DraftFault { fault, rim })
}

fn in_draft(draft: &Draft, cause: &FinishCause, res: Resolution) -> Option<PoleFault> {
    let zone = res.zone().mm();
    match *cause {
        FinishCause::Geometry(GeometryCause::OutsideDomain {
            face,
            edge,
            sense,
            at,
        }) => {
            let f = draft.face(face)?;
            let Surface::Sphere(ball) = f.surface() else {
                return None;
            };
            let used = f
                .uses()
                .find(|u| u.record().edge == edge && u.sense() == sense)?;
            let UseGeom::Pcurve { curve, interval } = used.geom() else {
                return None;
            };
            let (pole, at) = crossed(ball, curve, [interval.min(), interval.max()], at)?;
            // the edge itself is there: not a pcurve astray from its edge
            let EdgeShape::Curve { curve, .. } = used.edge()?.shape()? else {
                return None;
            };
            (curve.point(at).distance(pole.point) <= zone).then_some(PoleFault {
                face,
                radius: ball.radius().mm(),
                pole: pole.point,
                link: PoleLink::Over { edge, sense, at },
            })
        }
        _ => None,
    }
}

/// The pole whose line `v = const` the pcurve `on` crosses on the way from the end of `over`
/// that lies on the chart to `off`, where it has left it; with the parameter there.
fn crossed(ball: &Sphere, on: &Curve2, over: [f64; 2], off: f64) -> Option<(Pole, f64)> {
    let past = |t: f64| on.point(t).y;
    let pole = ball.poles().into_iter().find(|p| {
        if p.v > 0.5 {
            past(off) > p.v
        } else {
            past(off) < p.v
        }
    })?;
    let beyond = |t: f64| {
        if pole.v > 0.5 {
            past(t) > pole.v
        } else {
            past(t) < pole.v
        }
    };
    if !past(off).is_finite() {
        return None;
    }
    let mut within = over
        .into_iter()
        .find(|&t| past(t).is_finite() && !beyond(t))?;
    let mut off = off;
    // the crossing between the two, to the last bit
    loop {
        let mid = f64::midpoint(within, off);
        if mid == within || mid == off {
            return Some((pole, within));
        }
        if !past(mid).is_finite() {
            return None;
        }
        if beyond(mid) {
            off = mid;
        } else {
            within = mid;
        }
    }
}

/// The refusal `why` of the pcurve of a corner's rail `curve` on the body's `face`, whose
/// surface is `support`: at the ball's pole the rail runs through, where it does.
pub(crate) fn over_pole(
    (face, support): (FaceId, &Surface),
    curve: &Curve,
    res: Resolution,
    why: PcurveError,
) -> CornerError {
    let through = || {
        let (Surface::Sphere(ball), PcurveError::CrossesPole { at }) = (support, why) else {
            return None;
        };
        let there = curve.point(at);
        let pole = ball
            .poles()
            .into_iter()
            .find(|p| p.point.distance(there) <= res.zone().mm())?;
        Some(CornerError::OverPole(PoleRail {
            face,
            radius: ball.radius().mm(),
            pole: pole.point,
            at,
        }))
    };
    through().unwrap_or(CornerError::Pcurve(why))
}

/// `refused` by the pole of a ball's face of `body` it fails at, where that is an end of an edge
/// asked ([`InsertError::AtPole`]); a defect with no link shown to a pole, with the pole the
/// corner or the face it names has at such an end ([`InsertError::BesidePole`]); any other as
/// it is.
pub(crate) fn named(body: &Brep, asks: &[BlendAsk], refused: InsertError) -> InsertError {
    if refused.kind() != ErrorKind::Defect {
        return refused;
    }
    let (fault, rim) = match &refused {
        InsertError::Finish(_, Some(seen)) => (Some(seen.fault), &*seen.rim),
        InsertError::CornerSolve {
            cause: CornerError::OverPole(rail),
            ..
        } => (Some(rail.fault()), &[][..]),
        _ => (None, &[][..]),
    };
    if let Some(fault) = fault {
        // that pole, whichever body the step had: not the first picked
        let zone = body.resolution().zone().mm();
        let ends: Vec<End> = ends_on_poles(body, asks)
            .filter(|e| {
                e.pole.distance(fault.pole) <= zone
                    && (e.ball.radius().mm() - fault.radius).abs() <= zone
            })
            .collect();
        return match asked_end(body, &ends, rim) {
            Some((vertex, face)) => InsertError::AtPole {
                face,
                vertex,
                link: fault.link,
                cause: Box::new(refused),
            },
            None => refused,
        };
    }
    let names = scx_brep::Located::loci(&refused);
    let near = ends_on_poles(body, asks).find(|e| match &refused {
        InsertError::CornerSolve { vertex, .. } => *vertex == e.vertex,
        InsertError::Finish(..) => names.contains(&Locus::Entity(e.face.into())),
        _ => false,
    });
    match near {
        Some(End { face, vertex, .. }) => InsertError::BesidePole {
            face,
            vertex,
            cause: Box::new(refused),
        },
        None => refused,
    }
}

/// The vertex of `body` the witness was seen at and its face there, of the asked edges' `ends`
/// on its pole: the face is the one that has a use of the witness's `rim`, along that edge's same
/// curve the same way, and the vertex the end on that face. Where no one face has such a use (a
/// rail keeps none, and its face is another step's id), the vertex alone, if the ends have one.
/// `None` where the witness is on a face that is not there, or two vertices may be its own: two
/// balls that touch at the pole have each their own vertex on the one point.
fn asked_end(
    body: &Brep,
    ends: &[End],
    rim: &[(EdgeId, Sense, EdgeShape)],
) -> Option<(VertexId, Option<FaceId>)> {
    let mut from: Vec<FaceId> = rim
        .iter()
        .filter_map(|(edge, sense, shape)| {
            let e = body.edge(*edge)?;
            (e.shape() == shape).then_some((e, *sense))
        })
        .flat_map(|(e, sense)| e.fins().filter(move |f| f.sense == sense).map(|f| f.face))
        .filter(|&f| {
            let on = body.face(f).map(scx_brep::Face::surface);
            ends.iter().any(|e| on == Some(&Surface::Sphere(e.ball)))
        })
        .collect();
    from.sort_unstable();
    from.dedup();
    let face = match from[..] {
        [one] => Some(one),
        _ => None,
    };
    let mut at: Vec<VertexId> = ends
        .iter()
        .filter(|e| face.is_none_or(|f| f == e.face))
        .map(|e| e.vertex)
        .collect();
    at.sort_unstable();
    at.dedup();
    match at[..] {
        [vertex] => Some((vertex, face)),
        _ => None,
    }
}

/// An end of an asked edge on a pole of a ball's face there.
struct End {
    face: FaceId,
    ball: Sphere,
    vertex: VertexId,
    pole: Point3,
}

fn ends_on_poles<'a>(body: &'a Brep, asks: &'a [BlendAsk]) -> impl Iterator<Item = End> + 'a {
    let zone = body.resolution().zone().mm();
    asks.iter()
        .flat_map(|a| &a.edges)
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| [e.start(), e.end()])
        .flat_map(|v| {
            v.edges()
                .flat_map(scx_brep::Edge::fins)
                .map(move |fin| (v, fin.face))
        })
        .filter_map(move |(v, face)| {
            let Surface::Sphere(ball) = body.face(face)?.surface() else {
                return None;
            };
            let pole = ball
                .poles()
                .into_iter()
                .find(|p| p.point.distance(v.point()) <= zone)?;
            Some(End {
                face,
                ball: *ball,
                vertex: v.id(),
                pole: pole.point,
            })
        })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{EdgeUse, StructureCause};
    use scx_curve::Line2;
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::Vec3;
    use scx_surface::blend::Section;

    use super::*;
    use crate::Size;

    fn with_cx<T>(f: impl FnOnce(&mut scx_brep::op::Cx<'_>) -> T) -> T {
        let doc = scx_brep::Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        f(&mut scx_brep::op::Cx::new(
            &doc,
            &settings,
            &mut scratch,
            &stop,
            &NoTrace,
        ))
    }

    /// The ball of radius 50 about the origin, its seam at 30 degrees, with a 20 x 20 post whose
    /// upright runs out of each pole, and a 10 x 10 peg out of its equator at -90 degrees: the
    /// ball's face has the posts' loop through both poles and the peg's own.
    struct Posts {
        body: Brep,
        ball: FaceId,
        /// The uprights out of the poles, +z first, and the peg's edge on its far end.
        uprights: [EdgeId; 2],
        far: EdgeId,
        /// The poles' vertices, +z first.
        at: [VertexId; 2],
        /// The posts' loop and the peg's.
        loops: [usize; 2],
    }

    fn posts() -> Posts {
        let (s, c) = scx_num::fmath::sin_cos(30f64.to_radians());
        let frame = |at: [f64; 3], x: [f64; 2]| {
            Frame::new(
                Point3::new(at[0], at[1], at[2]),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(x[0], x[1], 0.0),
            )
            .unwrap()
        };
        let mm = Length::from_mm;
        let mut body = with_cx(|cx| {
            scx_make::sphere(&frame([0.0; 3], [c, s]), mm(50.0), cx)
                .unwrap()
                .body
        });
        for (at, size) in [
            ([0.0; 3], [20.0, 20.0, 75.0]),
            ([0.0, 0.0, -75.0], [20.0, 20.0, 75.0]),
            ([-5.0, -75.0, -5.0], [10.0, 50.0, 10.0]),
        ] {
            body = with_cx(|cx| {
                let tool = scx_make::block(&frame(at, [1.0, 0.0]), size.map(mm), cx).unwrap();
                boolean(&body, &tool.body, BooleanOp::Union, cx)
                    .unwrap()
                    .body
            });
        }
        let ball = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap();
        let at = [50.0, -50.0].map(|z| {
            body.vertices()
                .find(|v| v.point().distance(Point3::new(0.0, 0.0, z)) < 1e-6)
                .unwrap()
                .id()
        });
        let ends = |a: Point3, b: Point3| {
            body.edges()
                .find(|e| {
                    let ends = [e.start().point(), e.end().point()];
                    [[a, b], [b, a]]
                        .iter()
                        .any(|to| ends[0].distance(to[0]) < 1e-6 && ends[1].distance(to[1]) < 1e-6)
                })
                .unwrap()
                .id()
        };
        let uprights = [50.0, -50.0].map(|z: f64| {
            ends(
                Point3::new(0.0, 0.0, z),
                Point3::new(0.0, 0.0, 75f64.copysign(z)),
            )
        });
        let far = ends(
            Point3::new(-5.0, -75.0, -5.0),
            Point3::new(5.0, -75.0, -5.0),
        );
        let peg = ball
            .loops()
            .position(|l| l.uses().all(|u| u.end().point().y < -40.0))
            .unwrap();
        let through = ball
            .loops()
            .position(|l| l.uses().any(|u| u.end().id() == at[0]))
            .unwrap();
        assert_ne!(peg, through);
        let (ball, loops) = (ball.id(), [through, peg]);
        Posts {
            body,
            ball,
            uprights,
            far,
            at,
            loops,
        }
    }

    fn ball_of(body: &Brep, face: FaceId) -> Sphere {
        match body.face(face).unwrap().surface() {
            Surface::Sphere(ball) => *ball,
            _ => unreachable!(),
        }
    }

    /// `u` translated by `by` in uv, over the same interval.
    fn moved(u: &EdgeUse, by: Vec2) -> EdgeUse {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            unreachable!()
        };
        let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
        let along = (b - a) * interval.length().recip();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(a + by - along * interval.min(), along).unwrap()),
            interval: *interval,
        };
        EdgeUse::new(u.edge, u.sense, geom)
    }

    /// The ball of [`posts`] alone, cut off above the plane z = `at`: its face runs from that
    /// circle down to the south pole, with its seam to it, and holds the north one only above the
    /// ball's middle (`at` past the ball: whole). With the face.
    fn below(at: f64) -> (Brep, FaceId) {
        let (s, c) = scx_num::fmath::sin_cos(30f64.to_radians());
        let mm = Length::from_mm;
        let body = with_cx(|cx| {
            let z = Vec3::new(0.0, 0.0, 1.0);
            let on = Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vec3::new(c, s, 0.0)).unwrap();
            let ball = scx_make::sphere(&on, mm(50.0), cx).unwrap().body;
            let x = Vec3::new(1.0, 0.0, 0.0);
            let off = Frame::new(Point3::new(-60.0, -60.0, at), z, x).unwrap();
            let tool = scx_make::block(&off, [120.0, 120.0, 120.0].map(mm), cx).unwrap();
            boolean(&ball, &tool.body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let ball = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)));
        let ball = ball.unwrap().id();
        (body, ball)
    }

    /// The first joint of `face` in `draft` that is open, as the finish says it.
    fn first_open(draft: &Draft, face: FaceId) -> FinishCause {
        let ends = |u: scx_brep::Use<'_, scx_brep::Drafting<'_>>| {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                unreachable!()
            };
            let ends = [curve.point(interval.min()), curve.point(interval.max())];
            match u.sense() {
                Sense::Forward => ends,
                Sense::Reversed => [ends[1], ends[0]],
            }
        };
        let f = draft.face(face).unwrap();
        let open = f.loops().enumerate().find_map(|(lp, ring)| {
            let at = ring.uses().position(|u| {
                let (a, b) = (ends(u)[1], ends(u.next())[0]);
                (a.x - b.x).abs() > 1e-7 || (a.y - b.y).abs() > 1e-7
            })?;
            Some((lp, at))
        });
        let (lp, at) = open.unwrap();
        FinishCause::Geometry(GeometryCause::LoopOpenInUv {
            face,
            lp,
            at,
            gap: 1.0,
            allowed: 1e-7,
        })
    }

    /// A southern hemisphere with its seam to the south pole, one use of the equator
    /// put a turn off. Two joints are open, by opposite turns, and the pole that is on no loop is
    /// not in the face: a misplaced chart copy is no pole left inside, though the edge asked ends
    /// on the north one.
    #[test]
    fn a_hemisphere_with_a_use_a_turn_off_holds_no_pole_and_stays_a_defect() {
        let p = posts();
        let (half, ball) = below(0.0);
        let mut draft = half.edit();
        let ring = half.face(ball).unwrap().loops().next().unwrap();
        let k = ring
            .uses()
            .position(|u| u.start().point().z.abs() < 1e-9 && u.end().point().z.abs() < 1e-9)
            .unwrap();
        for by in [1.0, -1.0] {
            draft.edit_face(ball, |f| {
                let u = &mut f.loops[0].uses[k];
                *u = moved(u, Vec2::new(by, 0.0));
            });
            let cause = first_open(&draft, ball);
            assert_eq!(of_draft(&draft, &cause, half.resolution()), None);
            let got = named(&p.body, &ask(&[p.uprights[0]]), finish(&p, &draft, cause));
            assert_eq!(
                (got.kind(), got.name()),
                (ErrorKind::Defect, "blend_finish")
            );
            draft = half.edit();
        }
    }

    /// Faces of one ball meet at the pole asked: the witness's own face is named, by the uses
    /// it kept, whichever the fins give first; and neither where nothing tells them apart.
    #[test]
    fn of_two_faces_of_the_ball_on_the_pole_the_witnesss_own_is_named() {
        let p = posts();
        let (s, c) = scx_num::fmath::sin_cos(45f64.to_radians());
        let across = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(s, c, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let plane = Surface::Plane(scx_surface::Plane::new(across.unwrap()));
        let body = with_cx(|cx| {
            let tools = [scx_boolean::Tool::Surface(&plane)];
            scx_boolean::split_faces(&p.body, &[p.ball], &tools, cx)
                .unwrap()
                .body
        });
        let pieces: Vec<FaceId> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            .map(scx_brep::Face::id)
            .collect();
        // the plane parts the face, and the ball's seam the side with the posts: each piece meets
        // the pole
        assert_eq!(pieces.len(), 3);
        for &piece in &pieces {
            let f = body.face(piece).unwrap();
            assert!(
                f.uses()
                    .any(|u| { u.end().point().distance(Point3::new(0.0, 0.0, 50.0)) < 1e-6 })
            );
        }
        let up = body
            .edges()
            .find(|e| {
                let mut z = [e.start(), e.end()].map(scx_brep::Vertex::point);
                z.sort_by(|a, b| a.z.total_cmp(&b.z));
                z[0].distance(Point3::new(0.0, 0.0, 50.0)) < 1e-6
                    && z[1].distance(Point3::new(0.0, 0.0, 75.0)) < 1e-6
            })
            .unwrap()
            .id();
        for piece in pieces {
            let ball = ball_of(&body, piece);
            let fault = PoleFault {
                // the id is the step's own, and tells nothing
                face: p.ball,
                radius: ball.radius().mm(),
                pole: Point3::new(0.0, 0.0, 50.0),
                link: PoleLink::Rail { at: 0.5 },
            };
            for (kept, want) in [
                (rim(&body.edit(), piece).unwrap(), Some(piece)),
                (Vec::new(), None),
            ] {
                let cause = open(&p, 0, 0);
                let seen = DraftFault { fault, rim: kept };
                let refused = InsertError::Finish(Box::new(cause), Some(Box::new(seen)));
                let InsertError::AtPole { face, .. } = named(&body, &ask(&[up]), refused) else {
                    unreachable!()
                };
                assert_eq!(face, want);
            }
        }
    }

    /// The ball of radius 50 about `z`, its frame's axis +z.
    fn ball_at(z: f64) -> Brep {
        let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let on = Frame::new(Point3::new(0.0, 0.0, z), up, x).unwrap();
        let mm = Length::from_mm;
        with_cx(|cx| scx_make::sphere(&on, mm(50.0), cx).unwrap().body)
    }

    /// Two balls of one radius that touch at a pole of each, with a vertex each on the one point:
    /// a witness that kept its face's uses names that ball's vertex and face together, whichever
    /// is picked first; one that kept none, or a rail, cannot tell the two and stays a defect.
    #[test]
    fn of_two_balls_touching_at_the_pole_the_vertex_and_face_named_are_one_balls() {
        let doc = scx_brep::Document::default();
        let (low, high) = (ball_at(0.0), ball_at(100.0));
        let (body, _) = scx_brep::compound(&[&low, &high], &doc).unwrap();
        let touch = Point3::new(0.0, 0.0, 50.0);
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        // each ball's seam: its end on the point, and the edge asked
        let own: Vec<(EdgeId, VertexId)> = faces
            .iter()
            .map(|&f| {
                let used = body.face(f).unwrap().uses().find_map(|u| {
                    let e = u.edge();
                    let v = [e.start(), e.end()]
                        .into_iter()
                        .find(|v| v.point().distance(touch) < 1e-9)?;
                    matches!(e.shape(), EdgeShape::Curve { .. }).then_some((e.id(), v.id()))
                });
                used.unwrap()
            })
            .collect();
        assert_eq!(faces.len(), 2);
        assert_ne!(own[0].1, own[1].1);
        let fault = PoleFault {
            face: faces[0],
            radius: 50.0,
            pole: touch,
            link: PoleLink::Rail { at: 0.5 },
        };
        let cause = FinishCause::Geometry(GeometryCause::OutsideDomain {
            face: faces[0],
            edge: own[0].0,
            sense: Sense::Forward,
            at: 0.0,
        });
        for picked in [[own[0].0, own[1].0], [own[1].0, own[0].0]] {
            for (&face, &(_, vertex)) in faces.iter().zip(&own) {
                let seen = DraftFault {
                    fault,
                    rim: rim(&body.edit(), face).unwrap(),
                };
                let refused = InsertError::Finish(Box::new(cause.clone()), Some(Box::new(seen)));
                let want = InsertError::AtPole {
                    face: Some(face),
                    vertex,
                    link: fault.link,
                    cause: Box::new(refused.clone()),
                };
                assert_eq!(named(&body, &ask(&picked), refused), want);
            }
            let bare = DraftFault {
                fault,
                rim: Vec::new(),
            };
            let bare = InsertError::Finish(Box::new(cause.clone()), Some(Box::new(bare)));
            let rail = InsertError::CornerSolve {
                vertex: own[0].1,
                at: None,
                cause: CornerError::OverPole(PoleRail {
                    face: faces[0],
                    radius: 50.0,
                    pole: touch,
                    at: 0.5,
                }),
            };
            for refused in [bare, rail] {
                assert_eq!(named(&body, &ask(&picked), refused.clone()), refused);
            }
        }
        // one ball's edge alone asked: the rail's vertex is no other's, its face not told
        let rail = InsertError::CornerSolve {
            vertex: own[0].1,
            at: None,
            cause: CornerError::OverPole(PoleRail {
                face: faces[0],
                radius: 50.0,
                pole: touch,
                at: 0.5,
            }),
        };
        let got = named(&body, &ask(&[own[0].0]), rail);
        assert!(
            matches!(got, InsertError::AtPole { face: None, vertex, .. } if vertex == own[0].1),
            "{got:?}"
        );
    }

    fn ask(edges: &[EdgeId]) -> [BlendAsk; 1] {
        [BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }]
    }

    fn finish(p: &Posts, draft: &Draft, cause: FinishCause) -> InsertError {
        let pole = of_draft(draft, &cause, p.body.resolution()).map(Box::new);
        InsertError::Finish(Box::new(cause), pole)
    }

    fn open(p: &Posts, lp: usize, at: usize) -> FinishCause {
        FinishCause::Geometry(GeometryCause::LoopOpenInUv {
            face: p.ball,
            lp,
            at,
            gap: 1.0,
            allowed: 1e-7,
        })
    }

    /// Both poles ends of asked edges: the pole of the witness is named, not the first picked.
    #[test]
    fn a_failure_at_a_pole_is_named_by_that_pole_in_either_order_of_the_picks() {
        let p = posts();
        let [up, down] = p.uprights;
        for (i, v) in p.at.into_iter().enumerate() {
            let link = PoleLink::Rail { at: 0.5 };
            let fault = PoleFault {
                face: p.ball,
                radius: ball_of(&p.body, p.ball).radius().mm(),
                pole: p.body.vertex(v).unwrap().point(),
                link,
            };
            let seen = DraftFault {
                fault,
                rim: rim(&p.body.edit(), p.ball).unwrap(),
            };
            let refused =
                InsertError::Finish(Box::new(open(&p, p.loops[0], 0)), Some(Box::new(seen)));
            for picked in [[up, down], [down, up]] {
                let got = named(&p.body, &ask(&picked), refused.clone());
                assert_eq!(
                    (got.kind(), got.name()),
                    (ErrorKind::Unsupported, "blend_at_pole")
                );
                let want = InsertError::AtPole {
                    face: Some(p.ball),
                    vertex: v,
                    link,
                    cause: Box::new(refused.clone()),
                };
                assert_eq!(got, want);
            }
            // the other pole's edge asked alone: this pole is no end of it
            let got = named(&p.body, &ask(&[p.uprights[1 - i]]), refused.clone());
            assert_eq!(got, refused);
        }
    }

    /// A failure that names the ball's face or the vertex on its pole, but is not at the pole,
    /// stays the defect it is, the pole told beside it.
    #[test]
    fn a_failure_elsewhere_on_the_ball_or_with_another_cause_stays_a_defect() {
        let p = posts();
        let mut draft = p.body.edit();
        let peg = p.body.face(p.ball).unwrap().loops().nth(p.loops[1]);
        let used = peg.unwrap().uses().next().unwrap();
        let (edge, sense) = (used.record().edge, used.sense());
        // that use's pcurve astray from its edge, off the chart past the +z pole's line
        let over = match used.geom() {
            UseGeom::Pcurve { interval, .. } => *interval,
            UseGeom::Point(_) => unreachable!(),
        };
        let line = Line2::new(
            Point2::new(0.7, 0.5 - over.min() / over.length()),
            Vec2::new(0.0, 1.0 / over.length()),
        );
        draft.edit_face(p.ball, |f| {
            f.loops[p.loops[1]].uses[0].geom = UseGeom::Pcurve {
                curve: Curve2::Line(line.unwrap()),
                interval: over,
            };
        });
        // the same use a whole turn round from its neighbours
        let mut turned = p.body.edit();
        let [a, b] = match used.geom() {
            UseGeom::Pcurve { curve, interval } => {
                [curve.point(interval.min()), curve.point(interval.max())]
            }
            UseGeom::Point(_) => unreachable!(),
        };
        let velocity = (b - a) * over.length().recip();
        let from = a - velocity * over.min();
        let line = Line2::new(Point2::new(from.x + 1.0, from.y), velocity);
        turned.edit_face(p.ball, |f| {
            f.loops[p.loops[1]].uses[0].geom = UseGeom::Pcurve {
                curve: Curve2::Line(line.unwrap()),
                interval: over,
            };
        });
        let geometry = |cause| finish(&p, &draft, FinishCause::Geometry(cause));
        let corner = InsertError::CornerSolve {
            vertex: p.at[0],
            at: Some(Point3::new(0.0, 0.0, 50.0)),
            cause: CornerError::Faces,
        };
        for (refused, name) in [
            (
                finish(
                    &p,
                    &draft,
                    FinishCause::Structure(StructureCause::EmptyLoop {
                        face: p.ball,
                        lp: p.loops[1],
                    }),
                ),
                "blend_finish",
            ),
            (
                geometry(GeometryCause::PcurveOffEdge {
                    face: p.ball,
                    edge,
                    sense,
                    at: over.min(),
                    gap: Length::from_mm(1.0),
                    allowed: Length::from_mm(1e-5),
                }),
                "blend_finish",
            ),
            (
                geometry(GeometryCause::OutsideDomain {
                    face: p.ball,
                    edge,
                    sense,
                    at: over.max(),
                }),
                "blend_finish",
            ),
            // the peg's loop open, by some of a turn and by a whole one; and the posts' loop said
            // to be open where it is not
            (finish(&p, &draft, open(&p, p.loops[1], 0)), "blend_finish"),
            (finish(&p, &turned, open(&p, p.loops[1], 0)), "blend_finish"),
            (finish(&p, &draft, open(&p, p.loops[0], 0)), "blend_finish"),
            (corner, "blend_corner_solve"),
        ] {
            let got = named(&p.body, &ask(&[p.uprights[0]]), refused.clone());
            assert_eq!((got.kind(), got.name()), (ErrorKind::Defect, name));
            let beside = InsertError::BesidePole {
                face: p.ball,
                vertex: p.at[0],
                cause: Box::new(refused.clone()),
            };
            assert_eq!(got, beside);
            // no edge asked ends on a pole
            assert_eq!(named(&p.body, &ask(&[p.far]), refused.clone()), refused);
        }
    }
}
