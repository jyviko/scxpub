// Written for solidcorex. Apache-2.0.
//! The round where a ball sits in a ring groove, its contact on the groove's wall past the
//! groove's sharp rim (row PF6362, beyond the pin, which refuses it by size): a concave round
//! turned about the axis of a torus wall and a sphere centred on it, the wall ending at flat
//! faces along the axis.
//!
//! Keeping the edges (the default) the ball rolls on the rim where the wall has run out; rolled
//! past ([`crate::EdgeOverflow::RollPast`]) the round keeps its torus, on the wall continued
//! past its rim, and the flat faces cut it. Both are written into the body's faces by
//! [`crate::groove_ring`]. A rim rounded before is no sharp edge: under either option the ball
//! rolls on from the wall onto that round, over the smooth edge between them, and back (row
//! `PF6364`). A chamfered rim is refused, naming the size that stays on the wall.
//!
//! **How far.** Past the size at which the contact reaches a corner of the rim no wall is left
//! at that corner and neither body is derived: refused, naming that size. In closed form: the
//! ball of radius `r` touching the wall at `q` (`n` the unit normal there towards the ball)
//! has its centre at `q + r n`, and touches the sphere (centre `s`, radius `R`) from outside
//! where `|q + r n - s| = R + r`, so `r = (|q - s|^2 - R^2) / (2 (R - (q - s).n))`; the least
//! over the rim's corners.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::groove_net::Flat;
use crate::{Bend, Plan, Planned};

/// The groove's two faces at a turned edge: its wall, a torus about the axis, and the ball in
/// it, a sphere centred on the axis.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Groove {
    /// The wall.
    pub(crate) face: FaceId,
    pub(crate) centre: Point3,
    pub(crate) axis: Vec3,
    /// The tube's circle: its radius, and the tube's radius.
    pub(crate) major: f64,
    pub(crate) minor: f64,
    pub(crate) ball: (Point3, f64),
    /// The side of the tube's circle the edge rounded is on along the axis, 1 or -1: the rim
    /// there bounds the round, not the one across the groove.
    pub(crate) up: f64,
}

impl Groove {
    /// The groove of `chain`'s round, its two faces read as what the plan reads them as (a NURBS
    /// face's torus or sphere); `None` where they are not one, or the chain's edges are not all
    /// between the same two faces.
    pub(crate) fn of(body: &Brep, plan: &Plan, chain: &Planned, tol: f64) -> Option<Self> {
        let faces_at = |e: EdgeId| -> Option<[FaceId; 2]> {
            let faces: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
            let &[a, b] = faces.as_slice() else {
                return None;
            };
            Some(if a < b { [a, b] } else { [b, a] })
        };
        let links = chain.chain().links();
        let faces = faces_at(links.first()?.sole())?;
        let at = body.edge(links.first()?.sole())?.start().point();
        if !links.iter().all(|l| faces_at(l.sole()) == Some(faces)) {
            return None;
        }
        let read = |f: &FaceId| Some((*f, plan.surface_of(*f, body.face(*f)?.surface())));
        let [a, b] = [read(&faces[0])?, read(&faces[1])?];
        let (((face, Surface::Torus(torus)), (_, Surface::Sphere(sphere)))
        | ((_, Surface::Sphere(sphere)), (face, Surface::Torus(torus)))) = (a, b)
        else {
            return None;
        };
        let (centre, axis) = (torus.frame().origin(), Vec3::from(torus.frame().z()));
        let ball = sphere.frame().origin();
        let w = ball - centre;
        if (w - axis * w.dot(axis)).length() > tol {
            return None;
        }
        Some(Self {
            face,
            centre,
            axis,
            major: torus.major().mm(),
            minor: torus.minor().mm(),
            ball: (ball, sphere.radius().mm()),
            up: (at - centre).dot(axis).signum(),
        })
    }

    /// The largest round that touches the wall short of every corner of its rims, and the
    /// corner it reaches; `None` where no corner bounds it. The corners are the wall's
    /// vertices, off the sphere, where its rim passes from one face to another (not where the
    /// wall's own seam ends on the rim).
    pub(crate) fn limit(
        &self,
        body: &Brep,
        flats: &BTreeMap<FaceId, Flat>,
        tol: f64,
    ) -> Option<(f64, Point3)> {
        let mut least: Option<(f64, Point3)> = None;
        for u in body.face(self.face)?.uses() {
            let e = body.edge(u.record().edge)?;
            for v in [e.start(), e.end()] {
                let q = v.point();
                if !self.off_ball(q, tol) || !self.beside(q) || !self.corner(v, flats) {
                    continue;
                }
                if let Some(r) = self.touching(q)
                    && least.is_none_or(|(l, _)| r < l)
                {
                    least = Some((r, q));
                }
            }
        }
        least
    }

    /// Whether `q`, on the wall, is off the sphere.
    fn off_ball(&self, q: Point3, tol: f64) -> bool {
        ((q - self.ball.0).length() - self.ball.1).abs() > tol
    }

    /// The radius of the ball touching the wall at `q` and the sphere (module docs); `None`
    /// where none does.
    fn touching(&self, q: Point3) -> Option<f64> {
        let (s, big) = self.ball;
        // towards the tube's circle: the groove is the void inside the tube
        let w = q - self.centre;
        let x = crate::crease::unit(w - self.axis * w.dot(self.axis))?;
        let n = (self.centre + x * self.major - q) * (1.0 / self.minor);
        let d = q - s;
        let below = 2.0 * (big - d.dot(n));
        let r = (d.dot(d) - big * big) / below;
        (below > 0.0 && r > 0.0).then_some(r)
    }

    /// The largest round whose contact stays on the wall short of the sharp rim at every one of
    /// `flats`, and the point of the rim it reaches there, nearest the axis.
    pub(crate) fn reaches_rim(&self, flats: &BTreeMap<FaceId, Flat>) -> Option<(f64, Point3)> {
        let mut least: Option<(f64, Point3)> = None;
        for f in flats.values().filter(|f| f.lead <= 0.0) {
            let h = f.off - self.major;
            let z = (self.minor * self.minor - h * h).sqrt();
            let q = self.centre + f.out * f.off + self.axis * (z * self.up);
            if let Some(r) = self.touching(q)
                && least.is_none_or(|(l, _)| r < l)
            {
                least = Some((r, q));
            }
        }
        least
    }

    /// Whether `q` is on the edge's side of the tube's circle ([`Self::up`]).
    pub(crate) fn beside(&self, q: Point3) -> bool {
        (q - self.centre).dot(self.axis) * self.up > 0.0
    }

    /// Whether two or more faces other than the wall meet at `v`, the rounds of one flat
    /// face's rim taken as one.
    fn corner(&self, v: scx_brep::Vertex<'_>, flats: &BTreeMap<FaceId, Flat>) -> bool {
        let mut others: Vec<FaceId> = v
            .edges()
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .filter(|f| *f != self.face)
            .map(|f| flats.get(&f).map_or(f, |x| x.face))
            .collect();
        others.sort_unstable();
        others.dedup();
        others.len() > 1
    }
}

/// Whether every chain of `plan` is a concave one on a groove's wall and the ball in it: the
/// plan whose rim [`crate::EdgeOverflow`] decides.
pub(crate) fn takes(body: &Brep, plan: &Plan, tol: f64) -> bool {
    !plan.chains().is_empty()
        && plan
            .chains()
            .iter()
            .all(|c| c.bend() == Bend::Concave && Groove::of(body, plan, c, tol).is_some())
}
