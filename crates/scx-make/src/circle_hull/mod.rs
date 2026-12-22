// Written for solidcorex. Apache-2.0.
//! [`hull_of_circles`]: the convex hull of two circles whose planes are not parallel (row
//! PF6392). The oloid is one: two equal circles in perpendicular planes, each through the
//! other's centre.
//!
//! **The matching.** The support of a circle of centre `C` and radius `r` in the direction `n`
//! is `n . C + r |P n|`, with `P` the projection into its plane, reached at the point
//! `C + r P n / |P n|`. The hull's curved walls are the segments between the two circles'
//! points for the directions `n` in which the two supports are equal: the planes that touch
//! both circles with the whole hull on one side. One point can lie on two such segments, and
//! every one is kept.
//!
//! **Which walls there are** follows from the line common to the two planes and the chord each
//! disc cuts from it:
//!
//! | The line | Flat faces | Curved walls | Made |
//! |---|---|---|---|
//! | misses both discs | both discs | one band between the whole rims | no |
//! | cuts one, misses the other | the disc cut | one band | no |
//! | cuts both, neither chord inside the other | none | one band of four panels | yes |
//! | cuts both, one chord inside the other | none | two bands | no |
//!
//! A row not made, a circle that touches the line and chords that end at one point are refused
//! by name and place ([`CircleHullShape`]); parallel planes are [`loft_hull`](crate::loft::loft_hull)'s.
//! The comparisons are made on intervals that hold the exact values, against the resolution.
//!
//! **The sweep.** Take the origin on the line, halfway between the hull's two ends on it, `m`
//! from each, and `e` along the line. A touching plane `n . X = H` has `H > 0`: the origin is
//! inside the hull, for a plane touching the hull there would hold the whole line, so would
//! cut one of the discs. Both ends are in the hull, so `x = m (n . e) / H` is in `[-1, 1]`.
//! For each `x` in between, a circle with chord ends `e_1`, `e_2` (both in `[-m, m]`) has two
//! contacts, one either side of the line, the roots of a quadratic whose discriminant
//! `(1 - e_1 x / m)(1 - e_2 x / m)` is positive. The four sign pairs are the four panels, and
//! they are all the walls. Along each the contact runs one way round its circle: with the plane
//! scaled to `H = 1`, its part in the circle's plane is `(w, y)` and the contact
//! `(X, Y)`, `X w + Y y = 1` and `dy/dw = -X / Y`, so the angle's rate is
//! `(w dy/dw - y) / (w^2 + y^2) = -1 / (Y (w^2 + y^2))`, and `Y`, the contact's height off the
//! line, is zero only at the circle's own chord ends.
//!
//! At `x = -1` one circle's two contacts meet at its own tip on the line and the other's are
//! where the tangents from that tip touch it, and the other way round at `x = 1`: four straight
//! edges, where the wall turns from one panel to the next. With `x = s^2 - c^2`,
//! `s = 2z / (1 + z^2)`, `c = (1 - z^2) / (1 + z^2)` every contact is smooth in `z` over
//! `[0, 1]`, the tips included.
//!
//! **The faces.** Each circle's contact is written on `q`, the tangent of half its angle from
//! the middle of its arc, and `q(z)` is fitted by cubics with matching slopes. The circle is
//! rational of degree 2 in `q`, so each rim is a rational curve of degree 6 that lies on its
//! circle whatever the fit: only which points a ruling joins is approximate. The two control
//! points next to a resting end are the exception (below). Weights are scaled to 1 at both
//! ends, so the straight edges run at constant speed on their faces. Both panels
//! at an edge are written from the same row, so they share it exactly.
//!
//! **The bound.** Over each span the exact contact is enclosed by a Taylor model with outward
//! rounding, and the cubic subtracted from it: the largest value left bounds how far the fit
//! moves a point along its circle. A wall point a fraction of the way along its ruling moves by
//! no more than the larger of its ends does, and what the resting ends' control points are
//! moved by is bounded and added, so [`HullFit::within`] bounds every wall point's
//! distance from the hull's own ruling point, and the hull's from the wall. The spans are halved
//! until it is within the caller's tolerance.
//!
//! **The panels' corners.** Where a ruling is tangent to a circle its contact stands still to
//! first order while the other moves. No parameter gives both a finite speed that is not zero,
//! so the panel's chart is singular at that one corner, and the rim's edge starts or ends there
//! at rest. It is a regular curve slowed to a stop only while its second and third derivatives
//! there are parallel: turned apart by rounding alone they make a cusp of radius zero. So the
//! control points at a resting end are stored on one line exactly, in whole steps of a grid
//! (`fit::Rest`), and the end's vertex is on the grid too. That is so for the body as made;
//! a turn or a move rounds the points again. The two panels either side of it have one tangent
//! plane there.

mod error;
mod fit;
mod support;

use std::sync::Arc as Shared;

use scx_brep::op::Cx;
use scx_brep::{EdgeId, EdgeUse, FaceId, LoopRecord, UseGeom, VertexId};
use scx_curve::{Circle, Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve, NurbsError};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError};

pub use error::{CircleHullRefusal, CircleHullShape};
use fit::{Cubic, Rest};
use support::{Arc, Tip};

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError};
use crate::face_nurbs::face_surface;
use crate::loft::{LoftDefect, LoftError};

/// The faces of a [`hull_of_circles`], and how closely its walls hold the hull.
#[derive(Debug, Clone, PartialEq)]
pub struct CircleHullFaces {
    /// The flat faces, each a circle's disc: none where each circle crosses the other's plane
    /// inside the hull.
    pub caps: Vec<HullCap>,
    /// The curved walls, a group for each closed run of rulings.
    pub walls: Vec<HullGroup>,
    /// How closely the walls hold the hull.
    pub fit: HullFit,
}

/// A flat face of a [`CircleHullFaces`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HullCap {
    /// The circle whose disc it is, by input order.
    pub source: usize,
    /// The face.
    pub face: FaceId,
}

/// A closed run of rulings between two circles: panels that meet at the straight edges where
/// the wall turns.
#[derive(Debug, Clone, PartialEq)]
pub struct HullGroup {
    /// The two circles, by input order.
    pub sources: [usize; 2],
    /// The panels in order round the group.
    pub panels: Vec<HullPanel>,
    /// The turning edges: `turns[i]` is between `panels[i]` and the next, the last between the
    /// last panel and the first.
    pub turns: Vec<HullTurn>,
}

/// One smooth panel of a [`HullGroup`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HullPanel {
    /// The face.
    pub face: FaceId,
    /// Its rim on each of the group's circles.
    pub rims: [EdgeId; 2],
    /// The arc of each of the group's circles it stands on, in the circle's own parameter
    /// (radians), from the panel's turning edge at one end to the one at the other. The second
    /// angle is less than the first where the arc runs against the circle, and either may be
    /// past a turn.
    pub arcs: [[f64; 2]; 2],
}

/// A straight edge at which a [`HullGroup`] turns: tangent to one of the circles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HullTurn {
    /// The edge.
    pub edge: EdgeId,
    /// The circle it is tangent to, by input order.
    pub tangent_to: usize,
}

/// How closely a [`hull_of_circles`] holds the exact hull.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HullFit {
    /// Every wall point is proved within this of the exact hull's surface, and every point of
    /// that surface within this of a wall. Not above the tolerance asked.
    pub within: Length,
    /// The cubic spans of each rim.
    pub spans: usize,
}

/// The convex hull of two circles whose planes are not parallel (the [module](self)'s walls),
/// its walls within `tolerance` of the exact hull.
///
/// Made where the line common to the two planes cuts both discs and neither chord on it holds
/// the other. A circle's frame, its sense and where its parameter starts do not change the
/// solid; the order of the circles names them in the record.
///
/// # Errors
///
/// [`Refusal::CircleHull`](crate::Refusal::CircleHull) for a circle that is not finite or not
/// larger than the resolution, circles in one plane, and a tolerance the walls are not proved
/// within; [`Unsupported::CircleHull`](crate::Unsupported::CircleHull) naming the hull's shape
/// where it is not made yet; the constructor's defects; [`MakeError::Stopped`].
pub fn hull_of_circles(
    circles: &[Circle; 2],
    tolerance: Length,
    cx: &mut Cx<'_>,
) -> Result<Made<CircleHullFaces>, MakeError> {
    cx.stop.check()?;
    let zone = cx.doc.resolution().zone().mm();
    let place = support::crossed(
        circles.each_ref().map(|c| (c.frame(), c.radius().mm())),
        zone,
    )?;
    // The first circle holds the sweep's start; each on the line's two sides.
    let (a, b) = (
        [place.arc(0, 1.0), place.arc(0, -1.0)],
        [place.arc(1, 1.0), place.arc(1, -1.0)],
    );
    let fitted = fit::fit(&[a[0], a[1], b[0], b[1]], tolerance.mm(), cx)?;
    let [fit_a0, fit_a1, fit_b0, fit_b1] = &fitted.rows;
    let [low, high] = place.tips();
    // Where the tangents from the other circle's tip touch each circle.
    let [rest_a0, rest_a1, rest_b0, rest_b1] = &fitted.rests;
    let (touch_a, touch_b) = ([rest_a0.end, rest_a1.end], [rest_b0.end, rest_b1.end]);
    let rows_a = [
        row(&a[0], fit_a0, low, rest_a0),
        row(&a[1], fit_a1, low, rest_a1),
    ];
    let rows_b = [
        row(&b[0], fit_b0, high, rest_b0),
        row(&b[1], fit_b1, high, rest_b1),
    ];
    let mut knots = vec![0.0; 7];
    for &z in fitted.knots.iter().skip(1) {
        // Degree 6 with one continuous derivative: the cubics' slopes match.
        knots.extend([z; 5]);
    }
    knots.extend([1.0; 2]);
    let knots = KnotVector::new(6, knots).map_err(nurbs)?;

    let mut asm = Assembly::new(cx.doc)?;
    let [v_low, v_high] = [asm.vertex(low)?, asm.vertex(high)?];
    let va = [asm.vertex(touch_a[0])?, asm.vertex(touch_a[1])?];
    let vb = [asm.vertex(touch_b[0])?, asm.vertex(touch_b[1])?];
    let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
    let rim = |asm: &mut Assembly<'_>, row: &Row, v: [VertexId; 2]| {
        let curve = NurbsCurve::new(knots.clone(), row.points.clone(), Some(row.weights.clone()))
            .map_err(nurbs)?;
        asm.edge(Curve::Nurbs(Shared::new(curve)), unit, v)
    };
    let rims_a = [
        rim(&mut asm, &rows_a[0], [v_low, va[0]])?,
        rim(&mut asm, &rows_a[1], [v_low, va[1]])?,
    ];
    let rims_b = [
        rim(&mut asm, &rows_b[0], [vb[0], v_high])?,
        rim(&mut asm, &rows_b[1], [vb[1], v_high])?,
    ];
    // The turning edges, each from the first circle to the second.
    let straight = |asm: &mut Assembly<'_>, p: Point3, q: Point3, v: [VertexId; 2]| {
        let line = Line::new(p, q - p).map_err(|e| MakeError::Defect(Defect::Curve(e)))?;
        asm.edge(Curve::Line(line), unit, v)
    };
    let start = [
        straight(&mut asm, low, touch_b[0], [v_low, vb[0]])?,
        straight(&mut asm, low, touch_b[1], [v_low, vb[1]])?,
    ];
    let end = [
        straight(&mut asm, touch_a[0], high, [va[0], v_high])?,
        straight(&mut asm, touch_a[1], high, [va[1], v_high])?,
    ];

    let sources = place.discs.map(|d| d.source);
    let [source_a, source_b] = sources;
    let angles = |arc: &Arc, source: usize| {
        let [c0, c1] = circles;
        interval(arc, if source == 0 { c0 } else { c1 })
    };
    let [arc_a0, arc_a1] = &a;
    let [arc_b0, arc_b1] = &b;
    let [row_a0, row_a1] = &rows_a;
    let [row_b0, row_b1] = &rows_b;
    let side = |arc, source, row, rim, turn| Side {
        row,
        rim,
        turn,
        angles: angles(arc, source),
    };
    let (a0, a1) = (
        side(arc_a0, source_a, row_a0, rims_a[0], end[0]),
        side(arc_a1, source_a, row_a1, rims_a[1], end[1]),
    );
    let (b0, b1) = (
        side(arc_b0, source_b, row_b0, rims_b[0], start[0]),
        side(arc_b1, source_b, row_b1, rims_b[1], start[1]),
    );
    let mut panels = Vec::with_capacity(4);
    let mut turns = Vec::with_capacity(4);
    // Round the group. `S_z x S_v` from the first circle to the second points out where the
    // sides differ (`e` and the circles' `f` are right-handed): the panels that run `forward`.
    // Those share the sweep's start with the next panel, the others its end.
    for (a, b, forward) in [
        (&a0, &b0, false),
        (&a0, &b1, true),
        (&a1, &b1, false),
        (&a1, &b0, true),
    ] {
        let (low, high) = if forward { (a, b) } else { (b, a) };
        let panel = Panel {
            low,
            high,
            start: b.turn,
            end: a.turn,
            forward,
        };
        panels.push(HullPanel {
            face: panel.face(&knots, unit, &mut asm)?,
            rims: [a.rim, b.rim],
            arcs: [a.angles, b.angles],
        });
        turns.push(HullTurn {
            edge: if forward { b.turn } else { a.turn },
            tangent_to: if forward { source_b } else { source_a },
        });
    }
    Ok(Made {
        body: asm.finish()?,
        faces: CircleHullFaces {
            caps: Vec::new(),
            walls: vec![HullGroup {
                sources,
                panels,
                turns,
            }],
            fit: HullFit {
                within: Length::from_mm(fitted.within),
                spans: fitted.knots.len().saturating_sub(1),
            },
        },
    })
}

/// The angles of `circle`'s own parameter at the start and end of `arc`.
fn interval(arc: &Arc, circle: &Circle) -> [f64; 2] {
    let frame = circle.frame();
    let way = match circle.sense() {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    };
    let angle = |v: Vec3| fmath::atan2(way * frame.y().dot(v), frame.x().dot(v));
    let middle = angle(arc.x);
    // whether the arc's angle grows with the circle's
    let with = frame.z().dot(arc.x.cross(arc.y)) * way > 0.0;
    let half = 2.0 * fmath::atan(arc.reach);
    let half = if with { half } else { -half };
    [middle - half, middle + half]
}

/// A rim's control points and weights, its first and last weights 1.
struct Row {
    points: Vec<[f64; 3]>,
    weights: Vec<f64>,
}

/// The rational curve of degree 6 that `arc` runs with `q` the `cubics`, between its own `tip`
/// on the line and the end where its contact stands still.
fn row(arc: &Arc, cubics: &[Cubic], tip: Point3, rest: &Rest) -> Row {
    // C(3, i) C(3, j) / C(6, i + j): a cubic, and its square, at degree 6
    const CUBE: [f64; 4] = [1.0, 3.0, 3.0, 1.0];
    const SIXTH: [f64; 7] = [1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0];
    let scale = 1.0 / (1.0 + arc.reach * arc.reach);
    let count = cubics.len();
    let mut out = Row {
        points: Vec::with_capacity(5 * count + 2),
        weights: Vec::with_capacity(5 * count + 2),
    };
    for (n, q) in cubics.iter().enumerate() {
        for (k, sixth) in SIXTH.into_iter().enumerate() {
            // the point where two spans meet lies between its neighbours: no control point
            if (k == 0 && n > 0) || (k == 6 && n + 1 < count) {
                continue;
            }
            let (mut q1, mut q2) = (0.0, 0.0);
            for (i, (qi, ci)) in q.iter().zip(CUBE).enumerate() {
                for (j, (qj, cj)) in q.iter().zip(CUBE).enumerate() {
                    if i + j == k {
                        q1 += qi * (ci * cj / sixth);
                        q2 += qi * qj * (ci * cj / sixth);
                    }
                }
            }
            let w = 1.0 + q2;
            let p = arc.centre + (arc.x * (1.0 - q2) + arc.y * (2.0 * q1)) * (arc.radius / w);
            out.points.push([p.x, p.y, p.z]);
            out.weights.push(w * scale);
        }
    }
    // The arc's own tip at one end, and inward from the other where the contact stands still.
    let from_start = [
        (0, tip),
        (0, rest.end),
        (1, rest.end),
        (2, rest.third),
        (3, rest.fourth),
    ];
    let last = out.points.len().saturating_sub(1);
    for (n, (i, p)) in from_start.into_iter().enumerate() {
        let at_start = (n == 0) == (arc.tip == Tip::Start);
        let i = if at_start { i } else { last.saturating_sub(i) };
        if let (Some(point), Some(weight)) = (out.points.get_mut(i), out.weights.get_mut(i)) {
            (*point, *weight) = ([p.x, p.y, p.z], 1.0);
        }
    }
    out
}

/// One circle's arc on one side of the line: its row and rim, the turning edge at its far end
/// (tangent to it) and its angles.
struct Side<'a> {
    row: &'a Row,
    rim: EdgeId,
    turn: EdgeId,
    angles: [f64; 2],
}

/// One panel to be written: its sides at `v = 0` and `v = 1`, and the turning edges at the
/// sweep's start and end, which run along `v` where `forward`, else against it.
struct Panel<'a> {
    low: &'a Side<'a>,
    high: &'a Side<'a>,
    start: EdgeId,
    end: EdgeId,
    forward: bool,
}

impl Panel<'_> {
    fn face(
        &self,
        knots: &KnotVector,
        unit: Extent1d,
        asm: &mut Assembly<'_>,
    ) -> Result<FaceId, MakeError> {
        let (low, high) = (self.low.row, self.high.row);
        let n = low.points.len();
        let points = low.points.iter().zip(&high.points);
        let weights = low.weights.iter().zip(&high.weights);
        let surface = NurbsSurface::new(
            knots.clone(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(nurbs)?,
            Net::new(n, 2, points.flat_map(|(p, q)| [*p, *q]).collect()).map_err(surf)?,
            Some(Net::new(n, 2, weights.flat_map(|(p, q)| [*p, *q]).collect()).map_err(surf)?),
        )
        .map_err(surf)?;
        let along = |u: f64, v: f64, d: Vec2| -> Result<UseGeom, MakeError> {
            let line = Line2::new(Point2::new(u, v), d);
            Ok(UseGeom::Pcurve {
                curve: Curve2::Line(line.map_err(|e| MakeError::Defect(Defect::Curve(e)))?),
                interval: unit,
            })
        };
        let (x, y) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
        let side = |u: f64| {
            if self.forward {
                along(u, 0.0, y)
            } else {
                along(u, 1.0, -y)
            }
        };
        let (up, down) = if self.forward {
            (Sense::Forward, Sense::Reversed)
        } else {
            (Sense::Reversed, Sense::Forward)
        };
        let uses = vec![
            EdgeUse::new(self.low.rim, Sense::Forward, along(0.0, 0.0, x)?),
            EdgeUse::new(self.end, up, side(1.0)?),
            EdgeUse::new(self.high.rim, Sense::Reversed, along(0.0, 1.0, x)?),
            EdgeUse::new(self.start, down, side(0.0)?),
        ];
        asm.face_records(
            face_surface(Shared::new(surface)),
            vec![LoopRecord::new(uses)],
        )
    }
}

fn nurbs(e: NurbsError) -> MakeError {
    LoftError::Defect(LoftDefect::Nurbs(e)).into()
}

fn surf(e: NurbsSurfaceError) -> MakeError {
    LoftError::Defect(LoftDefect::Surface(e)).into()
}
