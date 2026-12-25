// Written for solidcorex. Apache-2.0.
//! One round or chamfer read by itself, for a route that knows what the blend takes before it is
//! planned ([`crate::used_up`]): its section as [`section`] reads it, places measured along and
//! across it, and its region run on past both ends.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Blend;

use super::{CreaseError, Cut, Nets, Round, Turned, region, section, turned_region, unit};
use crate::flat::Flats;
use crate::{BlendAsk, InsertError};

/// The blend of one edge ([`Round`]), of constant size on a line or an arc.
pub(crate) struct Lone(Round);

/// Where a point stands against the blend: how far along the edge from its start (mm, or radians
/// about the axis), and how far in from the edge on the face asked about.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Place {
    /// Along the edge.
    pub(crate) along: f64,
    /// In from the edge toward the foot, in mm.
    pub(crate) in_mm: f64,
}

/// A blend's section under its flat top, in the plane square to the edge: how far in from the
/// edge a point stands, and how far below the top.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Under {
    /// How far in the foot on the top stands.
    pub(crate) foot: f64,
    /// How far below the top the foot on the wall stands.
    pub(crate) low: f64,
    /// The unit normal of the line through both feet, away from the edge.
    normal: [f64; 2],
}

impl Under {
    /// How far the point `in_mm` in and `below` the top is known to stand clear of the blend's
    /// solid; negative where it is not known to. The solid lies between the edge and the line
    /// through the feet, a round's arc bending toward the edge, and no deeper than the wall's
    /// foot. A point `d` away is clear by `d` less at most.
    pub(crate) fn clear(&self, in_mm: f64, below: f64) -> f64 {
        let [x, y] = self.normal;
        ((in_mm - self.foot) * x + below * y).max(below - self.low)
    }
}

impl Lone {
    /// The blend of `edge` as ask `ask_index` gives it; `None` where the section is not one this
    /// module reads, tapers, stands on a wall that bends across the edge, or goes a whole turn.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, or a reading of the edge that fails.
    pub(crate) fn read(
        body: &Brep,
        (ask_index, ask): (usize, &BlendAsk),
        edge: EdgeId,
        nets: &Nets,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Self>, InsertError> {
        let mut flats = Flats::default();
        let read = section(
            body, 0, ask_index, ask, edge, true, nets, &mut flats, budget, cx,
        )?;
        Ok(read
            .ok()
            .filter(|r| {
                r.taper.is_none()
                    && r.walls.iter().all(Option::is_none)
                    && r.blend.is_some()
                    && r.turned.as_ref().is_none_or(|t| !t.whole)
            })
            .map(Self))
    }

    /// The blend's definition.
    pub(crate) const fn blend(&self) -> Option<&Blend> {
        self.0.blend.as_ref()
    }

    /// How far the foot on `face` stands from the edge.
    pub(crate) fn foot(&self, face: FaceId) -> Option<f64> {
        Some(self.toward(face)?.length())
    }

    /// The blend's section between the plane face `top`, whose unit direction into the part is
    /// `down`, and its other face.
    pub(crate) fn section_under(&self, top: FaceId, down: Vec3) -> Option<Under> {
        let k = self.0.faces.iter().position(|f| *f == top)?;
        let on_top = *self.0.feet.get(k)?;
        let on_wall = *self.0.feet.get(1 - k)?;
        let into = unit(on_top)?;
        let (foot, low) = (on_top.length(), on_wall.dot(down));
        let (x, y) = (low, foot - on_wall.dot(into));
        let long = (x * x + y * y).sqrt();
        (low > 0.0 && long > 0.0).then_some(Under {
            foot,
            low,
            normal: [x / long, y / long],
        })
    }

    fn toward(&self, face: FaceId) -> Option<Vec3> {
        let k = self.0.faces.iter().position(|f| *f == face)?;
        self.0.feet.get(k).copied()
    }

    /// How far the edge runs, as [`Place::along`] measures it.
    pub(crate) fn run(&self, body: &Brep) -> Option<f64> {
        if let Some(t) = &self.0.turned {
            return Some(t.sweep);
        }
        let e = body.edge(self.0.edge)?;
        Some((e.end().point() - e.start().point()).length())
    }

    /// Where `p`, a point of the plane face `face`, stands. `None` on the axis.
    pub(crate) fn place(&self, face: FaceId, p: Point3) -> Option<Place> {
        let r = &self.0;
        let into = unit(self.toward(face)?)?;
        let Some(t) = &r.turned else {
            let w = p - r.start;
            return Some(Place {
                along: w.dot(r.dir),
                in_mm: w.dot(into),
            });
        };
        let out = unit(r.start - t.centre)?;
        let w = p - t.centre;
        let w = w - t.axis * w.dot(t.axis);
        // from the arc's middle, so that an arc past a half turn reads each of its sides near it
        let mid = t.turn(out, 0.5 * t.sweep);
        let angle = fmath::atan2(t.axis.cross(mid).dot(w), mid.dot(w));
        Some(Place {
            along: 0.5 * t.sweep + angle,
            in_mm: (unit(w)?.dot(w) - t.radius) * out.dot(into),
        })
    }

    /// Whether the edge is an arc.
    pub(crate) const fn is_turned(&self) -> bool {
        self.0.turned.is_some()
    }

    /// The point inside the segment from `a` to `b` nearest an arc's axis: over a line the
    /// distance in from an arc turns there. `None` at an end, and for a straight edge.
    pub(crate) fn nearest_axis(&self, a: Point3, b: Point3) -> Option<Point3> {
        let t = self.0.turned.as_ref()?;
        let flat = |w: Vec3| w - t.axis * w.dot(t.axis);
        let run = flat(b - a);
        let at = flat(t.centre - a).dot(run) / run.dot(run);
        (at > 0.0 && at < 1.0).then(|| a + (b - a) * at)
    }

    /// The points of a circle about `centre` of radius `b`, in the plane face `face`, where its
    /// distance from the edge or its place along it can be greatest or least.
    pub(crate) fn turning(&self, face: FaceId, centre: Point3, b: f64) -> Vec<Point3> {
        let r = &self.0;
        let Some(into) = self.toward(face).and_then(unit) else {
            return Vec::new();
        };
        let dirs = match &r.turned {
            None => vec![into, r.dir],
            Some(t) => {
                let w = centre - t.centre;
                let w = w - t.axis * w.dot(t.axis);
                let d = w.length();
                let Some(u) = unit(w) else {
                    return Vec::new();
                };
                let side = t.axis.cross(u);
                // the lines through the axis that touch the circle
                let s = b / d;
                let touching = if s < 1.0 {
                    let c = (1.0 - s * s).sqrt();
                    vec![side * c - u * s, side * -c - u * s]
                } else {
                    Vec::new()
                };
                let mut dirs = vec![u];
                dirs.extend(touching);
                dirs
            }
        };
        dirs.into_iter()
            .flat_map(|d| [centre + d * b, centre - d * b])
            .collect()
    }

    /// The solid between the blend and its edge, over `[from, to]` along the edge, and its face on
    /// the blend. `None` where the region is not one [`region`] or [`turned_region`] makes.
    ///
    /// # Errors
    ///
    /// The region's own.
    pub(crate) fn region(
        &self,
        body: &Brep,
        [from, to]: [f64; 2],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<(Brep, FaceId)>, CreaseError> {
        let r = &self.0;
        let made = if let Some(t) = &r.turned {
            let back = |w: Vec3| t.turn(w, from);
            let run = Turned {
                sweep: to - from,
                ..*t
            };
            let r = Round {
                start: t.centre + back(r.start - t.centre),
                dir: back(r.dir),
                feet: r.feet.map(back),
                circle: r.circle.map(|(c, rad)| (back(c), rad)),
                turned: Some(run),
                ..r.clone()
            };
            turned_region(&r, &run, &[None, None], &[], None, budget, cx)?
        } else {
            let cut = |x: f64, normal: Vec3| Cut {
                at: r.start + r.dir * x,
                normal,
                past: None,
                cliff: None,
                on: None,
                gap: None,
                crossing: None,
                wall: None,
                beside: None,
                end_wall: None,
                touches: false,
            };
            let cuts = [cut(from, r.dir), cut(to, -r.dir)];
            region(r, &cuts, &[], None, body, budget, cx)?
        };
        Ok(made.ok())
    }
}
