// Written for solidcorex. Apache-2.0.
//! The tight corner (row `PF102`; the pin's #24283, `blend_corner/tight_corner.rs`): a round
//! of radius `R` along a tangent chain that runs past a tighter corner cylinder `Cr` (radius
//! `r < R`, of the round's convexity) standing square on the base plane `F` between two plane
//! walls `W1`, `W2`. The ball does not fit in `Cr`, so the round's march along the arc refuses
//! (`TraceError::TooTight`); the arc is bridged instead.
//!
//! **The geometry** ([`Tight`]), all closed form. With `n_F` the base's ball-side normal, `O`
//! the axis's point on `F`, `n_i` the walls' ball-side normals (toward `O`), `c = |n1 + n2| / 2`
//! the half-turn cosine and `b = (n1 + n2) / |n1 + n2|`:
//!
//! - `V_i = O - r n_i`, the arc's ends (the walls' contacts with `Cr`);
//! - `V0 = O - (r / c) b`, the walls' sharp corner on `F`;
//! - `P = O + ((R - r) / c) b`, the point of `F` at `R` from both walls (the pole);
//! - `U_i = V_i + R n_F`, the flanks' wall rail ends, on `Cr`.
//!
//! Each flank (the round of `F` and `W_i`, a cylinder) ends on the plane through `V_i` and `P`
//! square to `F`. Its section there (the seam) is the quarter ellipse from `U_i` to `P`: the
//! rational quadratic `[U_i, V_i, P]`, weights `[1, 1/sqrt 2, 1]` ([`Tight::seam`]). The patch
//! is the rational biquadratic Bezier with rows (in `v`) the arc of `Cr` at height `R`
//! (`[U_1, V0 + R n_F, U_2]`, weights `[1, c, 1]`), the base row `[V_1, V0, V_2]` and the pole
//! `[P, P, P]`, weights `w_u w_v` with `w_v = [1, 1/sqrt 2, 1]` ([`Tight::patch`]). Its sides
//! `u = 0, 1` are the seams, `v = 0` the arc ([`Tight::arc`]) and `v = 1` the pole.
//!
//! **The volume** the bridge adds in the kite `V0 Q_1 P Q_2` (the patch and the flanks' ends past
//! their sections at `V_i`) is `R ((R^2 - r^2) tan(theta/2) + r^2 theta / 2) / 3`,
//! `theta = 2 acos c` ([`Tight::corner_volume`]); the cases' truths are the pin's closed forms.
//!
//! **Where it applies** ([`bridge_at`]): the pin's `derive_from_supports` and
//! `detect_bridge_for_solver` checks, read off the body: the arc is a circle edge between a
//! plane and a cylinder of its radius, square to the plane; at each end one flank (a line
//! edge between the base and a plane wall square to it) and one vertical edge (a line between
//! the wall and `Cr`) meet it; each wall touches `Cr` on the ball's side; and the room proofs
//! (the base's setback inside both flanks, the pole `P` inside the base face, the vertical
//! edges longer than `R` and leaving along `n_F`, and the arc the minor one). The faces are
//! read as the quadrics they stand for (the pin's `classify_base_quadric`): a NURBS or offset
//! face proved a plane or a cylinder ([`crate::stand_in`]) counts as one. The pin's three
//! `contact_in_face` proofs are kept: each rail end `U_i` on its wall, the pole `P` strictly
//! inside the base, and the arc's middle at height `R` on the corner cylinder.
//!
//! **A chamfer** (row `PF3899`, the pin's #12127): an equal chamfer of distance `R` along the
//! same chain is the round's chord, its section the straight segment between the ball's feet,
//! so its rails are the round's ([`Profile::Chord`]). Past `r` its rail on the base is the
//! walls' offset by `R`, which comes to the sharp corner `P`, and its rail on `Cr` stays the arc
//! at height `R`. Its corner is the chord surface of the patch: the exact oblique cone ruled from
//! that arc straight to `P`, rational of degree `(2, 1)`, rows `[U_1, V0 + R n_F, U_2]` and
//! `[P, P, P]`, both weighted `[1, c, 1]` (the pin's `chord_patch_for_rails`). Its seams
//! `U_i -> P` are straight and lie on the flanking chamfers' planes, which are its tangent
//! planes there (G1). The chamfer's bridge needs `P` past the flanks' end sections by more than
//! the fit margin ([`crate::plan::FIT_MARGIN`] of the arc's tolerances, the pin's open bound
//! `setback > 0`): within it the chamfer is the arc's own and refused as before.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UvSide, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{PcurveAim, PcurveFitError, StandIn, Surface, fit_pcurve, pcurve_of};

use crate::corner::{self, Contact, CornerError, CornerFace, SidesFrom};
use crate::geom::{BlendFace, FaceEnd};

/// The least half-turn cosine taken (the pin's `MIN_HALF_TURN_COS`): walls nearer
/// antiparallel leave `P` too far.
const MIN_HALF_TURN_COS: f64 = 1e-4;

/// How near square (a cosine) the walls must stand on the base and the axis to it (the pin's
/// `ORTHO_TOL`).
const ORTHO_TOL: f64 = 1e-6;

/// The least sine between the walls (the pin's 3-plane determinant bound).
const MIN_WALL_SINE: f64 = 1e-6;

/// How near (a cosine) an edge must leave its vertex along the direction the bridge reads
/// (the pin's `1 - 1e-3`).
const LEAVES_ALONG: f64 = 1.0 - 1.0e-3;

const FRAC_1_SQRT_2: f64 = core::f64::consts::FRAC_1_SQRT_2;

/// The bridged blend's section (the pin's `constant_equal_offset`): the flanks and the arc
/// are all of one kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Profile {
    /// A round's ball of radius `R`: the corner is the rational biquadratic patch.
    Ball,
    /// An equal chamfer of distance `R`, the ball's chord (#12127): the corner is the cone
    /// from the arc to `P`.
    Chord,
}

/// The closed-form tight corner (the pin's `TightCornerSpec`).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Tight {
    /// The base's ball-side unit normal `n_F`.
    pub(crate) up: Vec3,
    /// The axis's point on the base, `O`.
    pub(crate) axis: Point3,
    /// The walls' ball-side unit normals `n_i`, toward `O`.
    pub(crate) walls: [Vec3; 2],
    /// The corner cylinder's radius `r`.
    pub(crate) r: f64,
    /// The round's radius `R` (a chamfer's distance).
    pub(crate) big: f64,
    /// A round's or a chamfer's corner.
    pub(crate) profile: Profile,
}

impl Tight {
    /// The corner of base normal `up`, axis point `axis`, wall normals `walls`, cylinder radius
    /// `r`, round radius (chamfer distance) `big` and section `profile`; `None` where the walls
    /// are near parallel or antiparallel, the round is not larger than the cylinder, or a value
    /// is not finite.
    pub(crate) fn new(
        up: Vec3,
        axis: Point3,
        walls: [Vec3; 2],
        r: f64,
        big: f64,
        profile: Profile,
    ) -> Option<Self> {
        let t = Self {
            up,
            axis,
            walls,
            r,
            big,
            profile,
        };
        let [n1, n2] = walls;
        let ok = r > 0.0
            && big > r
            && big.is_finite()
            && axis.is_finite()
            && n1.cross(n2).length() > MIN_WALL_SINE
            && t.half_turn_cos() > MIN_HALF_TURN_COS;
        ok.then_some(t)
    }

    /// `c = |n1 + n2| / 2`, the cosine of half the walls' turn.
    pub(crate) fn half_turn_cos(&self) -> f64 {
        let [n1, n2] = self.walls;
        (n1 + n2).length() / 2.0
    }

    /// `b`, the unit bisector of the walls' normals.
    fn bisector(&self) -> Option<Vec3> {
        let [n1, n2] = self.walls;
        (n1 + n2).normalized().map(scx_num::math::UnitVec3::as_vec)
    }

    /// `V0`, the walls' sharp corner on the base.
    pub(crate) fn sharp_corner(&self) -> Option<Point3> {
        Some(self.axis - self.bisector()? * (self.r / self.half_turn_cos()))
    }

    /// `P`, the base's point at `R` from both walls: the patch's pole.
    pub(crate) fn apex(&self) -> Option<Point3> {
        Some(self.axis + self.bisector()? * ((self.big - self.r) / self.half_turn_cos()))
    }

    /// `V_i`, the walls' contacts with the cylinder on the base: the arc's ends.
    pub(crate) fn contacts(&self) -> [Point3; 2] {
        self.walls.map(|n| self.axis - n * self.r)
    }

    /// `U_i`, the flanks' wall rail ends, on the cylinder at height `R`.
    pub(crate) fn rail_ends(&self) -> [Point3; 2] {
        self.contacts().map(|v| v + self.up * self.big)
    }

    /// `(R - r) tan(theta / 2)`, how far `P` lies past the flanks' base contacts at `V_i`.
    pub(crate) fn setback(&self) -> f64 {
        let c = self.half_turn_cos();
        (self.big - self.r) * (1.0 - c * c).max(0.0).sqrt() / c
    }

    /// The seam on side `i`: the flank's section by the plane through `V_i` and `P` square to
    /// the base, from `U_i` (`s = 0`) to `P` (`s = 1`): a round's exact quarter ellipse, a
    /// chamfer's straight segment (the pin's `chord_seam_curve`), each the patch's side there
    /// pointwise.
    pub(crate) fn seam(&self, i: usize) -> Option<NurbsCurve<3>> {
        let v = *self.contacts().get(i)?;
        let u = *self.rail_ends().get(i)?;
        match self.profile {
            Profile::Ball => quadratic([u, v, self.apex()?], [1.0, FRAC_1_SQRT_2, 1.0]),
            Profile::Chord => {
                let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?;
                NurbsCurve::new(knots, vec![u.to_array(), self.apex()?.to_array()], None).ok()
            }
        }
    }

    /// The arc of the cylinder at height `R` from `U_1` (`s = 0`) to `U_2` (`s = 1`): the
    /// patch's side `v = 0`, an exact circular arc.
    pub(crate) fn arc(&self) -> Option<NurbsCurve<3>> {
        let [u1, u2] = self.rail_ends();
        let top = self.sharp_corner()? + self.up * self.big;
        quadratic([u1, top, u2], [1.0, self.half_turn_cos(), 1.0])
    }

    /// The patch: `u` from side 1 to side 2, `v` from the arc (`v = 0`) to the pole (`v = 1`).
    /// A round's is the rational biquadratic; a chamfer's its chord surface, the cone ruled
    /// from the arc straight to `P`, degree 1 in `v` (the pin's `chord_patch_from_points`).
    pub(crate) fn patch(&self) -> Option<NurbsSurface<3>> {
        let c = self.half_turn_cos();
        let [v1, v2] = self.contacts();
        let v0 = self.sharp_corner()?;
        let p = self.apex()?;
        let up = self.up * self.big;
        let base = [v1, v0, v2];
        let wu = [1.0, c, 1.0];
        // the rows in `v`: each its offset from the base row (`None`: the pole) and weight
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let rows: &[(Option<Vec3>, f64)] = match self.profile {
            Profile::Ball => &[(Some(up), 1.0), (Some(zero), FRAC_1_SQRT_2), (None, 1.0)],
            Profile::Chord => &[(Some(up), 1.0), (None, 1.0)],
        };
        let mut points = Vec::with_capacity(base.len() * rows.len());
        let mut weights = Vec::with_capacity(base.len() * rows.len());
        for (b, w) in base.into_iter().zip(wu) {
            for &(off, x) in rows {
                points.push(off.map_or(p, |o| b + o).to_array());
                weights.push(w * x);
            }
        }
        let v_degree = rows.len() - 1;
        let knots =
            |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).ok();
        NurbsSurface::new(
            knots(2)?,
            knots(v_degree)?,
            Net::new(3, rows.len(), points).ok()?,
            Some(Net::new(3, rows.len(), weights).ok()?),
        )
        .ok()
    }

    #[cfg(test)]
    /// `theta = 2 acos c`, the walls' turn, and `tan(theta / 2)`.
    fn turn(&self) -> (f64, f64) {
        let c = self.half_turn_cos();
        let s = (1.0 - c * c).max(0.0).sqrt();
        (2.0 * scx_num::fmath::acos(c.clamp(-1.0, 1.0)), s / c)
    }

    #[cfg(test)]
    /// The volume the bridge adds in the kite `V0 Q_1 P Q_2` (the pin's
    /// `corner_volume_delta`): `R ((R^2 - r^2) tan(theta/2) + r^2 theta / 2) / 3`.
    pub(crate) fn corner_volume(&self) -> f64 {
        let (theta, tan) = self.turn();
        let (r, big) = (self.r, self.big);
        big * ((big * big - r * r) * tan + 0.5 * r * r * theta) / 3.0
    }

    #[cfg(test)]
    /// The volume under the patch alone (the pin's `patch_volume_delta`):
    /// `R (r (R - r) tan(theta/2) + r^2 theta / 2) / 3`.
    pub(crate) fn patch_volume(&self) -> f64 {
        let (theta, tan) = self.turn();
        let (r, big) = (self.r, self.big);
        big * (r * (big - r) * tan + 0.5 * r * r * theta) / 3.0
    }
}

/// The rational quadratic Bezier of `points` and `weights` over `[0, 1]`.
fn quadratic(points: [Point3; 3], weights: [f64; 3]) -> Option<NurbsCurve<3>> {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?;
    NurbsCurve::new(
        knots,
        points.map(Point3::to_array).to_vec(),
        Some(weights.to_vec()),
    )
    .ok()
}

/// A bridge: the arc edge `edge` from `vertices[0]` to `vertices[1]` between the base `base`
/// and the corner cylinder `cylinder`, its flanks `flanks[i]` (on wall `walls[i]`) and
/// vertical edges `uprights[i]` at `vertices[i]`, and its geometry.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Bridge {
    pub(crate) edge: EdgeId,
    pub(crate) vertices: [VertexId; 2],
    pub(crate) flanks: [EdgeId; 2],
    pub(crate) uprights: [EdgeId; 2],
    pub(crate) base: FaceId,
    pub(crate) cylinder: FaceId,
    pub(crate) walls: [FaceId; 2],
    pub(crate) tight: Tight,
}

/// Solves bridge `b` over the faces `all`: each flank's rails trimmed at the plane through
/// its arc end `V_i` and the pole `P` square to the base, the flank ended there on its seam
/// (slot `i`, both keyed at the bridge's first vertex so the patch finds them), and the
/// patch returned, on the seams, the arc's contact with the corner cylinder and the pole.
/// Each trimmed rail must end within `reach` of its seam's end.
pub(crate) fn solve(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    b: &Bridge,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CornerFace, CornerError> {
    let t = &b.tight;
    let p = t.apex().ok_or(CornerError::Shape)?;
    let patch = Surface::Nurbs(Arc::new(t.patch().ok_or(CornerError::Shape)?));
    let over = Extent1d::new(0.0, 1.0).ok_or(CornerError::Shape)?;
    let [first, _] = b.vertices;
    let mut ribs = Vec::with_capacity(2);
    let mut like = None;
    let sides = b
        .vertices
        .into_iter()
        .zip(t.contacts().into_iter().zip(t.rail_ends()));
    for (i, (v, (c, u))) in sides.enumerate() {
        let at = corner::ends_at(all, v);
        let [x] = at.as_slice() else {
            return Err(CornerError::Faces);
        };
        let n = (p - c)
            .cross(t.up)
            .normalized()
            .ok_or(CornerError::Shape)?
            .as_vec();
        let f = corner::face_at(all, *x)?;
        let (surface, edge) = (f.surface.clone(), f.sole());
        for rail in &mut f.rails {
            let q = corner::trim_rail(body, &surface, rail, x.2, c, n, res, edge)?;
            if !(q.distance(u) <= reach || q.distance(p) <= reach) {
                return Err(CornerError::Trim { edge });
            }
        }
        let seam = Curve::Nurbs(Arc::new(t.seam(i).ok_or(CornerError::Shape)?));
        let rib = corner::rib_on(f, &seam, over, res)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: first,
                slot: i,
                rib,
            };
        }
        let on_patch = pcurve_of(&seam, &patch, over, res).map_err(CornerError::Pcurve)?;
        ribs.push((i, on_patch));
        like.get_or_insert(*x);
    }
    let arc = Curve::Nurbs(Arc::new(t.arc().ok_or(CornerError::Shape)?));
    let cylinder = body.face(b.cylinder).ok_or(CornerError::Faces)?.surface();
    let contact = Contact {
        on_face_stands: None,
        face: b.cylinder,
        on_corner: pcurve_of(&arc, &patch, over, res).map_err(CornerError::Pcurve)?,
        on_face: on_cylinder(&arc, cylinder, over, res, budget, stop)?,
        curve: arc,
        over,
    };
    Ok(CornerFace {
        vertex: first,
        surface: patch,
        ribs,
        like: like.ok_or(CornerError::Faces)?,
        sides: SidesFrom::Rib,
        contacts: vec![contact],
        seams: Vec::new(),
        pole: true,
    })
}

/// The pcurve of the arc `arc` on the corner cylinder's face `cylinder`: its closed form, or
/// on a NURBS face standing for the cylinder ([`crate::stand_in`]) a fit certified within the
/// approximation tolerance, the bound an exact pcurve is held to ([`pcurve_of`]).
fn on_cylinder(
    arc: &Curve,
    cylinder: &Surface,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Curve2, CornerError> {
    let aim = PcurveAim::within(res.approx().mm());
    match fit_pcurve(arc, cylinder, over, aim, res, budget, stop) {
        Ok(fit) => Ok(fit.curve()),
        Err(PcurveFitError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(PcurveFitError::Stopped) => Err(CornerError::Stopped),
        Err(_) => Err(CornerError::Patch),
    }
}

/// The two faces of edge `e`.
pub(crate) fn faces_of(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let faces: Vec<FaceId> = body.edge(e)?.fins().map(|f| f.face).collect();
    let [a, b] = faces.as_slice() else {
        return None;
    };
    (a != b).then_some([*a, *b])
}

/// The analytic surface face `f` stands for: its entry in `stands` (a NURBS or offset face
/// read as the quadric it is, [`crate::stand_in`]), else its own surface (the pin's
/// `classify_base_quadric`).
fn standing<'a>(
    body: &'a Brep,
    stands: &'a BTreeMap<FaceId, StandIn>,
    f: FaceId,
) -> Option<&'a Surface> {
    match stands.get(&f) {
        Some(s) => Some(s.surface()),
        None => Some(body.face(f)?.surface()),
    }
}

/// The plane face `f` stands for: a point and its unit normal.
fn plane(body: &Brep, stands: &BTreeMap<FaceId, StandIn>, f: FaceId) -> Option<(Point3, Vec3)> {
    match standing(body, stands, f)? {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec())),
        _ => None,
    }
}

/// Whether `point` lies on face `f` within `tol` and inside its bounds: strictly inside
/// (`strict`), or inside or on its boundary (the pin's `contact_in_face`, which classifies the
/// point against the trimmed face). The face's own surface is read, so the foot's uv is the
/// face's. On its boundary is within coincidence of one of its edges
/// ([`scx_bodyq::face_contains`]): a point the walls' contacts put on an edge of the wall can
/// fall a rounding outside the loops' uv, where the uv side alone would read it off the face.
pub(crate) fn on_face(
    body: &Brep,
    f: FaceId,
    point: Point3,
    tol: f64,
    strict: bool,
) -> Option<bool> {
    let face = body.face(f)?;
    let at = face
        .surface()
        .invert(point, None, None, &mut Budget::unlimited(), &Stop::new())
        .ok()?
        .foot()
        .at;
    if exceeds(face.surface().point(at).distance(point), tol) {
        return Some(false);
    }
    Some(match face.contains_uv(at)? {
        UvSide::Inside => true,
        UvSide::Near => !strict,
        // perf: an edge read only where the uv side puts the point outside, on a bridge's
        // room proof (one per wall)
        UvSide::Outside if !strict => {
            scx_bodyq::face_contains(body, f, point, &mut Budget::unlimited(), &Stop::new()).ok()?
        }
        UvSide::Outside => false,
    })
}

/// The length of line edge `e` and its unit direction leaving `v`.
fn line_leaving(body: &Brep, e: EdgeId, v: VertexId) -> Option<(f64, Vec3)> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve {
        curve: Curve::Line(_),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let [a, b] = edge.ends();
    let far = if a == v {
        b
    } else if b == v {
        a
    } else {
        return None;
    };
    let d = body.vertex(far)?.point() - body.vertex(v)?.point();
    let len = d.length();
    Some((len, d.normalized()?.as_vec()))
}

/// The bridge across arc edge `edge` for a round of radius `big` (a chamfer of distance `big`,
/// `profile` [`Profile::Chord`]), where every check holds (the module docs), `tol` the edge
/// tolerance; `None` otherwise. It reads only the body: whether the flanks are asked with the
/// arc is the plan's.
pub(crate) fn bridge_at(
    body: &Brep,
    stands: &BTreeMap<FaceId, StandIn>,
    edge: EdgeId,
    big: f64,
    profile: Profile,
    tol: f64,
) -> Option<Bridge> {
    let e = body.edge(edge)?;
    let EdgeShape::Curve {
        curve: Curve::Circle(circle),
        interval,
    } = e.shape()
    else {
        return None;
    };
    let r = circle.radius().mm();
    if not_below(r, big - tol) {
        return None;
    }
    let vertices = e.ends();
    let [s, t] = vertices;
    if s == t {
        return None;
    }
    let mid = circle.point(interval.mid());
    // the base plane and the corner cylinder, its axis square to the base
    let [fa, fb] = faces_of(body, edge)?;
    let (base, cylinder) = match (standing(body, stands, fa)?, standing(body, stands, fb)?) {
        (Surface::Plane(_), Surface::Cylinder(_)) => (fa, fb),
        (Surface::Cylinder(_), Surface::Plane(_)) => (fb, fa),
        _ => return None,
    };
    let (origin, normal) = plane(body, stands, base)?;
    let Surface::Cylinder(cyl) = standing(body, stands, cylinder)? else {
        return None;
    };
    if exceeds((cyl.radius().mm() - r).abs(), tol) {
        return None;
    }
    let dir = cyl.frame().z().as_vec();
    if exceeds(dir.cross(normal).length(), ORTHO_TOL) {
        return None;
    }
    let a0 = cyl.frame().origin();
    let axis = a0 - normal * (a0 - origin).dot(normal);
    // at each end: the flank (base and a wall) and the upright (the wall and the cylinder)
    let mut flanks = [edge; 2];
    let mut uprights = [edge; 2];
    let mut walls = [base; 2];
    let mut normals = [Vec3::new(0.0, 0.0, 0.0); 2];
    let mut ups = [Vec3::new(0.0, 0.0, 0.0); 2];
    let mut lengths = [0.0; 2];
    let far = [t, s];
    for (i, &v) in vertices.iter().enumerate() {
        let vx = body.vertex(v)?;
        let others: Vec<EdgeId> = vx
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&x| x != edge)
            .collect();
        let [x, y] = others.as_slice() else {
            return None;
        };
        let (flank, upright) = if faces_of(body, *x)?.contains(&base) {
            (*x, *y)
        } else {
            (*y, *x)
        };
        let fl = faces_of(body, flank)?;
        let wall = if fl.first() == Some(&base) {
            *fl.get(1)?
        } else if fl.get(1) == Some(&base) {
            *fl.first()?
        } else {
            return None;
        };
        let up_faces = faces_of(body, upright)?;
        if !(up_faces.contains(&wall) && up_faces.contains(&cylinder)) {
            return None;
        }
        let (w0, wn) = plane(body, stands, wall)?;
        if exceeds(wn.dot(normal).abs(), ORTHO_TOL) {
            return None;
        }
        // the ball's side of the wall is the base's (toward the arc's far end)
        let p = vx.point();
        let to_far = body.vertex(*far.get(i)?)?.point() - p;
        let n = if wn.dot(to_far) > 0.0 { wn } else { -wn };
        // tangent to the cylinder on the ball's side: the axis at r from the wall, inward
        if exceeds(((axis - w0).dot(n) - r).abs(), tol) {
            return None;
        }
        let (len, along) = line_leaving(body, flank, v)?;
        let (rise, up) = line_leaving(body, upright, v)?;
        // the flank runs back along the wall (away from the arc), the upright off the base
        if !(along.dot(n.cross(normal)).abs() >= LEAVES_ALONG && along.dot(to_far) < 0.0) {
            return None;
        }
        if !(up.dot(normal).abs() >= LEAVES_ALONG && rise > big + tol) {
            return None;
        }
        if let (Some(fs), Some(us), Some(ws), Some(ns), Some(ps), Some(ls)) = (
            flanks.get_mut(i),
            uprights.get_mut(i),
            walls.get_mut(i),
            normals.get_mut(i),
            ups.get_mut(i),
            lengths.get_mut(i),
        ) {
            *fs = flank;
            *us = upright;
            *ws = wall;
            *ns = n;
            *ps = up;
            *ls = len;
        }
    }
    let [u0, u1] = ups;
    // the walls rise to the ball's side of the base: n_F along both uprights
    if not_below(0.0, u0.dot(u1)) {
        return None;
    }
    let up = if normal.dot(u0) > 0.0 {
        normal
    } else {
        -normal
    };
    let tight = Tight::new(up, axis, normals, r, big, profile)?;
    // the arc's ends are the walls' contacts, and it is the minor arc (toward V0)
    let [c0, c1] = tight.contacts();
    let [p0, p1] = vertices.map(|v| body.vertex(v).map(scx_brep::Vertex::point));
    if !(p0?.distance(c0) <= tol && p1?.distance(c1) <= tol) {
        return None;
    }
    if not_below((mid - axis).dot(tight.bisector()?), 0.0) {
        return None;
    }
    // room: the base's setback inside both flanks
    let setback = tight.setback();
    if !(setback > 0.0 && lengths.iter().all(|&l| setback < l - tol)) {
        return None;
    }
    // (#12127) a chamfer's flanks end on the seam to `P`, `setback` past their end sections on
    // the base; `setback > 0` is an open bound (at 0 the corner is the arc's own cone), honoured
    // less the fit margin of the arc's tolerance as every open bound of the blend: within it
    // the chamfer is the arc's own, refused as before
    if profile == Profile::Chord
        && not_below(
            crate::plan::FIT_MARGIN * crate::chain::accuracy(body, e),
            setback,
        )
    {
        return None;
    }
    // room (the pin's `contact_in_face`): each rail end `U_i` on its wall, inside or on its
    // bounds; the pole `P` strictly inside the base face; the arc's middle at height `R` on
    // the corner cylinder, inside or on its bounds
    for (w, u) in walls.into_iter().zip(tight.rail_ends()) {
        if !on_face(body, w, u, tol, false)? {
            return None;
        }
    }
    if !on_face(body, base, tight.apex()?, tol, true)? {
        return None;
    }
    let top = tight.axis - tight.bisector()? * tight.r + tight.up * tight.big;
    if !on_face(body, cylinder, top, tol, false)? {
        return None;
    }
    Some(Bridge {
        edge,
        vertices,
        flanks,
        uprights,
        base,
        cylinder,
        walls,
        tight,
    })
}

/// `x > limit`, or either is NaN: a guard that fails closed.
fn exceeds(x: f64, limit: f64) -> bool {
    x.partial_cmp(&limit).is_none_or(std::cmp::Ordering::is_gt)
}

/// `x >= limit`, or either is NaN: a guard that fails closed.
fn not_below(x: f64, limit: f64) -> bool {
    x.partial_cmp(&limit).is_none_or(std::cmp::Ordering::is_ge)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath;
    use scx_nurbs::Approach;

    /// The pin's `make_spec_angle`: walls at turn `theta` about the z axis, base z = 0.
    fn spec(theta: f64, r: f64, big: f64) -> Tight {
        let h = (core::f64::consts::PI - theta) / 2.0;
        // n1, n2 symmetric about +x, the turn between the walls theta
        let n1 = Vec3::new(fmath::cos(h), fmath::sin(h), 0.0);
        let n2 = Vec3::new(fmath::cos(h), -fmath::sin(h), 0.0);
        Tight::new(
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
            [n1, n2],
            r,
            big,
            Profile::Ball,
        )
        .unwrap()
    }

    fn at(c: &NurbsCurve<3>, s: f64) -> Point3 {
        Point3::from_array(c.point(s, Approach::Above).unwrap())
    }

    /// The pin's `right_angle_17346_points_and_exact_continuity`: the pocket's corner, r 2
    /// under R 4.
    #[test]
    fn right_angle_points() {
        // walls x = 10 (n +x) and y = 10 (n -y), the r 2 axis at (12, 8), base z = 10
        let t = Tight::new(
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(12.0, 8.0, 10.0),
            [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0)],
            2.0,
            4.0,
            Profile::Ball,
        )
        .unwrap();
        let near = |a: Point3, b: [f64; 3]| a.distance(Point3::from_array(b)) < 1e-12;
        assert!(near(t.sharp_corner().unwrap(), [10.0, 10.0, 10.0]));
        assert!(near(t.apex().unwrap(), [14.0, 6.0, 10.0]));
        let [v1, v2] = t.contacts();
        assert!(near(v1, [10.0, 8.0, 10.0]) && near(v2, [12.0, 10.0, 10.0]));
        let [u1, u2] = t.rail_ends();
        assert!(near(u1, [10.0, 8.0, 14.0]) && near(u2, [12.0, 10.0, 14.0]));
        assert!((t.setback() - 2.0).abs() < 1e-12);
    }

    /// Each seam lies on its flank's cylinder (axis along the wall at `R` from base and wall,
    /// radius `R`) and the arc on the corner cylinder at height `R`; the patch's sides are the
    /// seams, the arc and the pole.
    #[test]
    fn seams_arc_and_patch_are_exact() {
        for theta in [0.3, 1.0, core::f64::consts::FRAC_PI_2, 2.0, 2.8] {
            for (r, big) in [(2.0, 4.0), (2.0, 5.0), (0.5, 3.0)] {
                let t = spec(theta, r, big);
                let patch = t.patch().unwrap();
                let arc = t.arc().unwrap();
                let p = t.apex().unwrap();
                for k in 0..=16 {
                    let s = f64::from(k) / 16.0;
                    // the arc on the cylinder of radius r about the axis, at height R
                    let a = at(&arc, s);
                    let radial = Vec3::new(a.x - t.axis.x, a.y - t.axis.y, 0.0).length();
                    assert!((radial - r).abs() < 1e-12 && (a.z - big).abs() < 1e-12);
                    let q =
                        Point3::from_array(patch.point([s, 0.0], [Approach::Above; 2]).unwrap());
                    assert!(q.distance(a) < 1e-12);
                    assert!(
                        Point3::from_array(patch.point([s, 1.0], [Approach::Above; 2]).unwrap())
                            .distance(p)
                            < 1e-12
                    );
                    for (i, u) in [(0, 0.0), (1, 1.0)] {
                        let seam = t.seam(i).unwrap();
                        let x = at(&seam, s);
                        // on the flank cylinder: its axis through V_i + R (n_i + up) along
                        // the wall's line
                        let n = *t.walls.get(i).unwrap();
                        let v = *t.contacts().get(i).unwrap();
                        let line = n.cross(t.up);
                        let c = v + (n + t.up) * big;
                        let d = x - c;
                        let off = d - line * d.dot(line);
                        assert!((off.length() - big).abs() < 1e-12, "{theta} {r} {big} {s}");
                        let y =
                            Point3::from_array(patch.point([u, s], [Approach::Above; 2]).unwrap());
                        assert!(y.distance(x) < 1e-12);
                    }
                }
            }
        }
    }

    /// The pin's `closed_form_volume_matches_numerical_integration_and_issue_17346`: the
    /// 17346 cases' corner volumes, and the patch's closed form against its volume by the
    /// divergence theorem over the patch and its plane sides.
    #[test]
    fn closed_form_volumes() {
        let t = spec(core::f64::consts::FRAC_PI_2, 2.0, 4.0);
        let (theta, tan) = t.turn();
        assert!((theta - core::f64::consts::FRAC_PI_2).abs() < 1e-15 && (tan - 1.0).abs() < 1e-15);
        // r 2 under R 4: (4 / 3)(12 + pi); under R 5: (5 / 3)(21 + pi)
        let pi = core::f64::consts::PI;
        assert!((t.corner_volume() - 4.0 * (12.0 + pi) / 3.0).abs() < 1e-12);
        let t5 = spec(core::f64::consts::FRAC_PI_2, 2.0, 5.0);
        assert!((t5.corner_volume() - 5.0 * (21.0 + pi) / 3.0).abs() < 1e-12);
        // the patch's volume: the solid between the patch, the base (z = 0), the cylinder's
        // vertical face below the arc and the two seam planes; by the divergence theorem with
        // the field (0, 0, z) only the patch contributes (z = 0 on the base, n_z = 0 on the
        // vertical sides): V = |∮ z n_z dA| over the patch, by Gauss-Legendre
        for (theta, r, big) in [(core::f64::consts::FRAC_PI_2, 2.0, 4.0), (1.0, 1.0, 3.0)] {
            let t = spec(theta, r, big);
            let patch = t.patch().unwrap();
            let (x, w) = gauss(48);
            let mut v = 0.0;
            for (&u, &wu) in x.iter().zip(&w) {
                for (&s, &ws) in x.iter().zip(&w) {
                    let h = 1e-6;
                    let p = |a: f64, b: f64| {
                        Point3::from_array(patch.point([a, b], [Approach::Above; 2]).unwrap())
                    };
                    let su = (p(u + h, s) - p(u - h, s)) * (0.5 / h);
                    let sv = (p(u, s + h) - p(u, s - h)) * (0.5 / h);
                    v += wu * ws * p(u, s).z * su.cross(sv).z;
                }
            }
            assert!(
                (v.abs() - t.patch_volume()).abs() < 1e-6 * t.patch_volume(),
                "{v}"
            );
        }
    }

    /// The pin's `chord_patch_is_the_cone_from_the_arc_to_the_apex_and_g1_to_its_flanks`
    /// (#12127): the chamfer's corner on the #17346 corner (axis (28, 8, 10), r 2, R 5, P =
    /// (25, 5, 10)). Its `v = 0` side is the arc on `Cr` at height `R`, its `v = 1` side the apex
    /// `P`, every `u` section the straight segment between them (a cone, apex `P`); its sides
    /// `u = 0, 1` are the seams pointwise; along each seam `dS/du` runs along the wall and the
    /// tangent plane's normal is the flanking chamfer plane's, `(n_i + n_F) / sqrt 2` (G1).
    #[test]
    fn chord_patch_is_the_cone_from_the_arc_to_the_apex_and_g1_to_its_flanks() {
        let up = Vec3::new(0.0, 0.0, 1.0);
        let walls = [Vec3::new(0.0, -1.0, 0.0), Vec3::new(-1.0, 0.0, 0.0)];
        let t = Tight::new(
            up,
            Point3::new(28.0, 8.0, 10.0),
            walls,
            2.0,
            5.0,
            Profile::Chord,
        )
        .unwrap();
        let apex = Point3::new(25.0, 5.0, 10.0);
        assert!(t.apex().unwrap().distance(apex) < 1e-12);
        let patch = t.patch().unwrap();
        let p =
            |u: f64, v: f64| Point3::from_array(patch.point([u, v], [Approach::Above; 2]).unwrap());
        for iu in 0..=20 {
            let u = f64::from(iu) / 20.0;
            let top = p(u, 0.0);
            assert!((top.z - 15.0).abs() < 1e-12);
            let radial = Vec3::new(top.x - 28.0, top.y - 8.0, 0.0);
            assert!((radial.length() - 2.0).abs() < 1e-12, "u {u}");
            assert!(p(u, 1.0).distance(apex) < 1e-12, "u {u}");
            for iv in 1..10 {
                let v = f64::from(iv) / 10.0;
                assert!(
                    p(u, v).distance(top + (apex - top) * v) < 1e-12,
                    "u {u} v {v}"
                );
            }
        }
        // the walls' directions away from the corner: along the arc's tangent at each end
        let rulings = [Vec3::new(-1.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0)];
        for (side, (ruling, n)) in rulings.into_iter().zip(walls).enumerate() {
            let u = if side == 0 { 0.0 } else { 1.0 };
            let seam = t.seam(side).unwrap();
            let flank = (n + up).normalized().unwrap().as_vec();
            let h = 1e-6;
            for iv in 0..=20 {
                let v = f64::from(iv) / 20.0;
                assert!(p(u, v).distance(at(&seam, v)) < 1e-12, "side {side} v {v}");
                // at the apex (v = 1) the cone's u-derivative vanishes
                if iv < 20 {
                    let (ua, ub) = if side == 0 { (0.0, h) } else { (1.0 - h, 1.0) };
                    let du = (p(ub, v) - p(ua, v)) * (1.0 / h);
                    let dv = at(&seam, (v + h).min(1.0)) - at(&seam, v);
                    let du1 = du.normalized().unwrap().as_vec();
                    assert!(du1.cross(ruling).length() < 1e-5, "side {side} v {v}");
                    let normal = du.cross(dv).normalized().unwrap().as_vec();
                    assert!(normal.cross(flank).length() < 1e-5, "side {side} v {v}");
                }
            }
        }
    }

    /// Gauss-Legendre nodes and weights on [0, 1].
    fn gauss(n: usize) -> (Vec<f64>, Vec<f64>) {
        let mut x = Vec::with_capacity(n);
        let mut w = Vec::with_capacity(n);
        for i in 0..n {
            #[allow(clippy::cast_precision_loss)]
            let mut z = fmath::cos(core::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5));
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, z);
                for k in 2..=n {
                    #[allow(clippy::cast_precision_loss)]
                    let k = k as f64;
                    let p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
                    p0 = p1;
                    p1 = p2;
                }
                #[allow(clippy::cast_precision_loss)]
                let nf = n as f64;
                dp = nf * (z * p1 - p0) / (z * z - 1.0);
                let dz = p1 / dp;
                z -= dz;
                if dz.abs() < 1e-16 {
                    break;
                }
            }
            x.push(0.5 * (1.0 - z));
            w.push(1.0 / ((1.0 - z * z) * dp * dp));
        }
        (x, w)
    }
}
