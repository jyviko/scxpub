// Written for solidcorex. Apache-2.0.
//! A record's groups to geometry: the entity kinds, one function each.

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{EllipseArc2, Segment};

use crate::error::{DxfCause, DxfError, Malformed, SplineFault, Unsupported};
use crate::model::{Geometry, Insert, Normal, OpenTurn, Path, SkipReason, Spline, SplineSource};
use crate::space::Turn;
use crate::tokens::{Group, Value};

/// The result of reading one entity record.
#[allow(clippy::large_enum_variant)] // one value a record, moved once into the drawing
pub(crate) enum Outcome {
    /// Geometry, with the plane's height and thickness (world, see [`crate::Entity`]) and the
    /// normal.
    Entity {
        geometry: Geometry,
        elevation: f64,
        thickness: f64,
        normal: Normal,
        open_turn: Option<OpenTurn>,
    },
    /// Returned raw.
    Skip(SkipReason),
}

/// The vertices (and `SEQEND`-closed sub-records) after a `POLYLINE`: the groups of each
/// vertex record in one buffer, `starts[i]` where vertex `i` begins.
pub(crate) struct Vertices<'g, 'a> {
    pub groups: &'g [Group<'a>],
    pub starts: &'g [usize],
}

impl<'g, 'a> Vertices<'g, 'a> {
    fn iter(&self) -> impl Iterator<Item = &'g [Group<'a>]> + '_ {
        let ends = self
            .starts
            .iter()
            .skip(1)
            .copied()
            .chain(core::iter::once(self.groups.len()));
        self.starts
            .iter()
            .zip(ends)
            .filter_map(|(&s, e)| self.groups.get(s..e))
    }
}

/// One record's groups, with the line for errors.
#[derive(Clone, Copy)]
pub(crate) struct Fields<'g, 'a> {
    pub groups: &'g [Group<'a>],
    pub line: u64,
}

fn real_of(v: Value<'_>) -> Option<f64> {
    match v {
        Value::Real(x) => Some(x),
        Value::Int(i) => Some(i as f64),
        Value::Text(_) => None,
    }
}

impl<'a> Fields<'_, 'a> {
    fn err(&self, m: Malformed) -> DxfError {
        DxfError::malformed(self.line, m)
    }

    /// The value of the one group with `code`; two is [`Malformed::DuplicateGroup`].
    fn find(&self, code: i32) -> Result<Option<Value<'a>>, DxfError> {
        let mut it = self.groups.iter().filter(|g| g.code == code);
        let first = it.next().map(|g| g.value);
        if it.next().is_some() {
            return Err(self.err(Malformed::DuplicateGroup { code }));
        }
        Ok(first)
    }

    fn real_opt(&self, code: i32) -> Result<Option<f64>, DxfError> {
        match self.find(code)? {
            None => Ok(None),
            Some(v) => real_of(v)
                .map(Some)
                .ok_or_else(|| self.err(Malformed::WrongType { code })),
        }
    }

    /// The real of `code`, or `default` (the format's own default, named at the call).
    pub(crate) fn real_or(&self, code: i32, default: f64) -> Result<f64, DxfError> {
        Ok(self.real_opt(code)?.unwrap_or(default))
    }

    fn real_req(&self, code: i32) -> Result<f64, DxfError> {
        self.real_opt(code)?
            .ok_or_else(|| self.err(Malformed::MissingGroup { code }))
    }

    pub(crate) fn int_opt(&self, code: i32) -> Result<Option<i64>, DxfError> {
        match self.find(code)? {
            None => Ok(None),
            Some(Value::Int(i)) => Ok(Some(i)),
            Some(_) => Err(self.err(Malformed::WrongType { code })),
        }
    }

    pub(crate) fn text_opt(&self, code: i32) -> Result<Option<&'a [u8]>, DxfError> {
        match self.find(code)? {
            None => Ok(None),
            Some(Value::Text(t)) => Ok(Some(t)),
            Some(_) => Err(self.err(Malformed::WrongType { code })),
        }
    }

    fn point(&self, cx: i32, cy: i32) -> Result<Point2, DxfError> {
        Ok(Point2::new(self.real_req(cx)?, self.real_req(cy)?))
    }

    /// The extrusion: `Ok(Err(n))` for a direction other than `(0, 0, c)`.
    fn normal(&self) -> Result<Result<Normal, [f64; 3]>, DxfError> {
        // The format's defaults are (0, 0, 1) component by component.
        let n = [
            self.real_or(210, 0.0)?,
            self.real_or(220, 0.0)?,
            self.real_or(230, 1.0)?,
        ];
        Ok(if n[0] == 0.0 && n[1] == 0.0 && n[2] > 0.0 {
            Ok(Normal::Up)
        } else if n[0] == 0.0 && n[1] == 0.0 && n[2] < 0.0 {
            Ok(Normal::Down)
        } else {
            Err(n)
        })
    }

    fn thickness(&self) -> Result<f64, DxfError> {
        self.real_or(39, 0.0)
    }
}

/// `x` made `+0` when it is `-0`.
fn plain(x: f64) -> f64 {
    x + 0.0
}

/// The entity, with `z` in its own coordinate system (`ocs`: an object coordinate system the
/// normal turns; otherwise the world's) and its thickness along the normal.
fn entity(geometry: Geometry, z: f64, thickness: f64, normal: Normal, ocs: bool) -> Outcome {
    Outcome::Entity {
        geometry,
        elevation: plain(if ocs { normal.sign() * z } else { z }),
        thickness: plain(normal.sign() * thickness),
        normal,
        open_turn: None,
    }
}

fn mirror_point(p: Point2) -> Point2 {
    Point2::new(-p.x, p.y)
}

/// The mirror image in x: a negation of every x, and the sense reversed.
pub(crate) fn mirror_segment(s: Segment) -> Segment {
    match s {
        Segment::Line { start, end } => Segment::line(mirror_point(start), mirror_point(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(
            mirror_point(centre),
            mirror_point(start),
            mirror_point(end),
            sense.reversed(),
        ),
        Segment::Circle {
            centre,
            radius,
            sense,
            ..
        } => Segment::circle(mirror_point(centre), radius, sense.reversed()),
        // `Segment` may grow; a variant added there is mirrored here when it does.
        other => other,
    }
}

/// The segment from `p0` to `p1` of bulge `b`: the arc of sweep `4 atan b` (counter-clockwise
/// for `b > 0`) with the chord for its ends, or the line for `b == 0`.
///
/// The centre is `mid + perp(p1 - p0) (1/b - b)/4`: it lies on the chord's perpendicular
/// bisector at the signed distance `chord (1 - b^2)/(4 b)` from the midpoint (negative past a
/// half circle, `|b| > 1`), and the form has no `b^2` to overflow.
pub(crate) fn bulge_segment(
    line: u64,
    p0: Point2,
    p1: Point2,
    b: f64,
) -> Result<Segment, DxfError> {
    if b == 0.0 {
        return Ok(Segment::line(p0, p1));
    }
    let d = p1 - p0;
    if d.x == 0.0 && d.y == 0.0 {
        return Err(DxfError::malformed(line, Malformed::ZeroChord));
    }
    let k = (1.0 / b - b) * 0.25;
    let mid = Point2::new(p0.x + d.x * 0.5, p0.y + d.y * 0.5);
    let centre = Point2::new(mid.x - d.y * k, mid.y + d.x * k);
    if !(centre.x.is_finite() && centre.y.is_finite()) {
        return Err(DxfError::at(
            line,
            DxfCause::Unsupported(Unsupported::ArcCentreOverflow),
        ));
    }
    let sense = if b > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Ok(Segment::arc(centre, p0, p1, sense))
}

/// The path through `vertices` (point, outgoing bulge), closing it when `closed`.
fn build_path(
    line: u64,
    vertices: &[(Point2, f64)],
    closed: bool,
    mirror: bool,
) -> Result<Option<Path>, DxfError> {
    if vertices.len() < 2 {
        return Ok(None);
    }
    let mut segments = Vec::with_capacity(vertices.len());
    for (a, b) in vertices.iter().zip(vertices.iter().skip(1)) {
        segments.push(bulge_segment(line, a.0, b.0, a.1)?);
    }
    if closed && let (Some(last), Some(first)) = (vertices.last(), vertices.first()) {
        segments.push(bulge_segment(line, last.0, first.0, last.1)?);
    }
    if mirror {
        for s in &mut segments {
            *s = mirror_segment(*s);
        }
    }
    Ok(Some(Path { segments, closed }))
}

/// Reads a record that is the entity `kind`.
///
/// Kinds not listed are [`SkipReason::NotCurve`]. `vertices` belongs to a `POLYLINE`.
pub(crate) fn convert(
    kind: &[u8],
    f: &Fields<'_, '_>,
    vertices: &Vertices<'_, '_>,
) -> Result<Outcome, DxfError> {
    match kind {
        b"LINE" => line(f),
        b"POINT" => point(f),
        b"CIRCLE" => circle(f),
        b"ARC" => arc(f),
        b"LWPOLYLINE" => lwpolyline(f),
        b"POLYLINE" => polyline(f, vertices),
        b"ELLIPSE" => ellipse(f),
        b"SPLINE" => spline(f),
        b"INSERT" => insert(f),
        _ => Ok(Outcome::Skip(SkipReason::NotCurve)),
    }
}

/// The normal of an object-coordinate-system entity, or the skip for a tilted one.
macro_rules! normal_or_skip {
    ($f:expr) => {
        match $f.normal()? {
            Ok(n) => n,
            Err(normal) => return Ok(Outcome::Skip(SkipReason::OutOfPlane { normal })),
        }
    };
}

fn line(f: &Fields<'_, '_>) -> Result<Outcome, DxfError> {
    let p = f.point(10, 20)?;
    let q = f.point(11, 21)?;
    let z0 = f.real_or(30, 0.0)?;
    let z1 = f.real_or(31, 0.0)?;
    if z0 != z1 {
        return Ok(Outcome::Skip(SkipReason::Sloped));
    }
    let thickness = f.thickness()?;
    // The ends are in the world; the normal only gives the thickness its direction.
    let normal = match f.normal()? {
        Ok(n) => n,
        Err(_) if thickness == 0.0 => Normal::Up,
        Err(normal) => return Ok(Outcome::Skip(SkipReason::OutOfPlane { normal })),
    };
    Ok(entity(
        Geometry::Segment(Segment::line(p, q)),
        z0,
        thickness,
        normal,
        false,
    ))
}

fn point(f: &Fields<'_, '_>) -> Result<Outcome, DxfError> {
    let normal = normal_or_skip!(f);
    let mut p = f.point(10, 20)?;
    if normal == Normal::Down {
        p = mirror_point(p);
    }
    Ok(entity(
        Geometry::Point(p),
        f.real_or(30, 0.0)?,
        f.thickness()?,
        normal,
        true,
    ))
}

fn radius(f: &Fields<'_, '_>) -> Result<f64, DxfError> {
    let r = f.real_req(40)?;
    if r > 0.0 {
        Ok(r)
    } else {
        Err(f.err(Malformed::BadValue { code: 40 }))
    }
}

fn circle(f: &Fields<'_, '_>) -> Result<Outcome, DxfError> {
    let normal = normal_or_skip!(f);
    let seg = Segment::circle(f.point(10, 20)?, radius(f)?, Sense::Forward);
    let seg = if normal == Normal::Down {
        mirror_segment(seg)
    } else {
        seg
    };
    Ok(entity(
        Geometry::Segment(seg),
        f.real_or(30, 0.0)?,
        f.thickness()?,
        normal,
        true,
    ))
}

fn arc(f: &Fields<'_, '_>) -> Result<Outcome, DxfError> {
    let normal = normal_or_skip!(f);
    let c = f.point(10, 20)?;
    let r = radius(f)?;
    let a0 = f.real_req(50)?;
    let a1 = f.real_req(51)?;
    // Degree trigonometry: exact at every multiple of 90 degrees, so a quadrant arc ends on
    // `(r, 0)` and `(0, r)` from its centre.
    let (s0, c0) = fmath::sincosd(a0);
    let (s1, c1) = fmath::sincosd(a1);
    let start = Point2::new(c.x + r * c0, c.y + r * s0);
    let end = Point2::new(c.x + r * c1, c.y + r * s1);
    // perf: telling a whole turn and keeping the open one is 3% of reading an ARC.
    // Two angles written as one are no arc. Some writers store a circle as an ARC from 0 to 360.
    let Some(turn) = Turn::of([a0, a1]) else {
        return Ok(Outcome::Skip(SkipReason::Degenerate));
    };
    // The angles alone make a whole turn. A longer arc whose ends round to one point, far from the
    // origin, is kept with its open turn: whether it closes is asked at its scale in the sketch.
    let whole = turn.is_whole();
    if start == end && turn.sweep <= 180.0 {
        return Ok(Outcome::Skip(SkipReason::Degenerate));
    }
    let seg = if whole {
        Segment::circle(c, r, Sense::Forward)
    } else {
        Segment::arc(c, start, end, Sense::Forward)
    };
    let seg = if normal == Normal::Down {
        mirror_segment(seg)
    } else {
        seg
    };
    let mut out = entity(
        Geometry::Segment(seg),
        f.real_or(30, 0.0)?,
        f.thickness()?,
        normal,
        true,
    );
    if let Outcome::Entity { open_turn, .. } = &mut out {
        *open_turn = (!whole && turn.sweep > 180.0).then_some(OpenTurn {
            radius: r,
            left_out: turn.left_out,
            towards_start: Vec2::new(normal.sign() * c0, s0),
        });
    }
    Ok(out)
}

/// The vertices of a `LWPOLYLINE`: `10` starts one, `20` is its y, `42` its outgoing bulge.
fn lw_vertices(f: &Fields<'_, '_>) -> Result<Vec<(Point2, f64)>, DxfError> {
    let mut out: Vec<(Point2, f64)> = Vec::new();
    let mut awaiting_y = false;
    let mut bulge_set = false;
    for g in f.groups {
        let code = g.code;
        if !matches!(code, 10 | 20 | 42) {
            continue;
        }
        let v = real_of(g.value).ok_or_else(|| f.err(Malformed::WrongType { code }))?;
        match code {
            10 => {
                if awaiting_y {
                    return Err(f.err(Malformed::VertexOrder));
                }
                out.push((Point2::new(v, 0.0), 0.0));
                awaiting_y = true;
                bulge_set = false;
            }
            20 => {
                let last = out
                    .last_mut()
                    .ok_or_else(|| f.err(Malformed::VertexOrder))?;
                if !awaiting_y {
                    return Err(f.err(Malformed::VertexOrder));
                }
                last.0.y = v;
                awaiting_y = false;
            }
            _ => {
                let last = out
                    .last_mut()
                    .ok_or_else(|| f.err(Malformed::VertexOrder))?;
                if bulge_set {
                    return Err(f.err(Malformed::VertexOrder));
                }
                last.1 = v;
                bulge_set = true;
            }
        }
    }
    if awaiting_y {
        return Err(f.err(Malformed::MissingGroup { code: 20 }));
    }
    Ok(out)
}

fn lwpolyline(f: &Fields<'_, '_>) -> Result<Outcome, DxfError> {
    let normal = normal_or_skip!(f);
    let flags = f.int_opt(70)?.unwrap_or(0);
    let declared = f
        .int_opt(90)?
        .ok_or_else(|| f.err(Malformed::MissingGroup { code: 90 }))?;
    let vertices = lw_vertices(f)?;
    if i64::try_from(vertices.len()).ok() != Some(declared) {
        return Err(f.err(Malformed::VertexCount {
            declared,
            found: vertices.len() as u64,
        }));
    }
    let z = f.real_or(38, 0.0)?;
    let thickness = f.thickness()?;
    match build_path(f.line, &vertices, flags & 1 != 0, normal == Normal::Down)? {
        None => Ok(Outcome::Skip(SkipReason::Degenerate)),
        Some(p) => Ok(entity(Geometry::Path(p), z, thickness, normal, true)),
    }
}

fn polyline(f: &Fields<'_, '_>, verts: &Vertices<'_, '_>) -> Result<Outcome, DxfError> {
    let flags = f.int_opt(70)?.unwrap_or(0);
    // Curve-fit and spline-fit vertices, polygon and polyface meshes.
    if flags & (2 | 4 | 16 | 64) != 0 {
        return Ok(Outcome::Skip(SkipReason::PolylineKind));
    }
    let three_d = flags & 8 != 0;
    let normal = if three_d {
        Normal::Up
    } else {
        normal_or_skip!(f)
    };
    let mut vertices: Vec<(Point2, f64)> = Vec::with_capacity(verts.starts.len());
    let mut z_all: Option<f64> = None;
    let mut sloped = false;
    for groups in verts.iter() {
        let v = Fields {
            groups,
            line: f.line,
        };
        vertices.push((v.point(10, 20)?, v.real_or(42, 0.0)?));
        if three_d {
            let z = v.real_or(30, 0.0)?;
            match z_all {
                None => z_all = Some(z),
                Some(z0) => sloped |= z0 != z,
            }
        }
    }
    if sloped {
        return Ok(Outcome::Skip(SkipReason::Sloped));
    }
    let (z, ocs) = if three_d {
        (z_all.unwrap_or(0.0), false)
    } else {
        (f.real_or(30, 0.0)?, true)
    };
    let thickness = f.thickness()?;
    match build_path(
        f.line,
        &vertices,
        flags & 1 != 0,
        !three_d && normal == Normal::Down,
    )? {
        None => Ok(Outcome::Skip(SkipReason::Degenerate)),
        Some(p) => Ok(entity(Geometry::Path(p), z, thickness, normal, ocs)),
    }
}

fn ellipse(f: &Fields<'_, '_>) -> Result<Outcome, DxfError> {
    let normal = normal_or_skip!(f);
    let centre = f.point(10, 20)?;
    let major = Vec2::new(f.real_req(11)?, f.real_req(21)?);
    if f.real_or(31, 0.0)? != 0.0 {
        return Ok(Outcome::Skip(SkipReason::Sloped));
    }
    let ratio = f.real_req(40)?;
    // The format's defaults: the whole ellipse.
    let start = f.real_or(41, 0.0)?;
    let end = f.real_or(42, core::f64::consts::TAU)?;
    let z = f.real_or(30, 0.0)?;
    // About a normal that points down the parameter runs clockwise seen from above: the same
    // curve is counter-clockwise in the negated parameter.
    let (s, e) = if normal == Normal::Down {
        (-end, -start)
    } else {
        (start, end)
    };
    let arc =
        EllipseArc2::new(centre, major, ratio, s, e).map_err(|e| f.err(Malformed::Ellipse(e)))?;
    Ok(entity(Geometry::Ellipse(arc), z, 0.0, normal, false))
}

/// The groups of `code` as reals.
fn reals(f: &Fields<'_, '_>, code: i32) -> Result<Vec<f64>, DxfError> {
    f.groups
        .iter()
        .filter(|g| g.code == code)
        .map(|g| real_of(g.value).ok_or_else(|| f.err(Malformed::WrongType { code })))
        .collect()
}

/// Points from the x, y and (optional) z group lists: the heights, the points.
fn points(
    f: &Fields<'_, '_>,
    cx: i32,
    cy: i32,
    cz: i32,
) -> Result<(Vec<f64>, Vec<[f64; 2]>), DxfError> {
    let xs = reals(f, cx)?;
    let ys = reals(f, cy)?;
    let zs = reals(f, cz)?;
    if ys.len() != xs.len() {
        return Err(f.err(Malformed::Spline(SplineFault::Count { code: cy })));
    }
    if !zs.is_empty() && zs.len() != xs.len() {
        return Err(f.err(Malformed::Spline(SplineFault::Count { code: cz })));
    }
    let pts = xs.iter().zip(&ys).map(|(&x, &y)| [x, y]).collect();
    Ok((zs, pts))
}

fn spline(f: &Fields<'_, '_>) -> Result<Outcome, DxfError> {
    let flags = f.int_opt(70)?.unwrap_or(0);
    // A spline's points are in the world; the normal is there for a planar one.
    if (f.find(210)?.is_some() || f.find(220)?.is_some() || f.find(230)?.is_some())
        && let Err(normal) = f.normal()?
    {
        return Ok(Outcome::Skip(SkipReason::OutOfPlane { normal }));
    }
    if flags & 2 != 0 {
        return Ok(Outcome::Skip(SkipReason::SplineKind));
    }
    let closed = flags & 1 != 0;
    let (cz, control) = points(f, 10, 20, 30)?;
    let (fz, fit) = points(f, 11, 21, 31)?;
    let z_of = |zs: &[f64]| -> Option<f64> {
        let z0 = zs.first().copied().unwrap_or(0.0);
        zs.iter().all(|&z| z == z0).then_some(z0)
    };
    let (Some(z), Some(zf)) = (z_of(&cz), z_of(&fz)) else {
        return Ok(Outcome::Skip(SkipReason::Sloped));
    };
    let fit_points: Vec<Point2> = fit.iter().map(|&[x, y]| Point2::new(x, y)).collect();
    if let Some(declared) = f.int_opt(73)?
        && i64::try_from(control.len()).ok() != Some(declared)
    {
        return Err(f.err(Malformed::Spline(SplineFault::Count { code: 73 })));
    }
    let (curve, source, z) = if control.is_empty() {
        if fit.len() < 2 {
            return Err(f.err(Malformed::MissingGroup { code: 10 }));
        }
        if closed {
            return Ok(Outcome::Skip(SkipReason::SplineKind));
        }
        // The format's default degree.
        let degree = usize::try_from(f.int_opt(71)?.unwrap_or(3))
            .map_err(|_| f.err(Malformed::BadValue { code: 71 }))?;
        match fit_curve(f, &fit, degree)? {
            Ok(c) => (c, SplineSource::FitPoints, zf),
            Err(name) => return Ok(Outcome::Skip(SkipReason::SplineFit(name))),
        }
    } else {
        let degree = f
            .int_opt(71)?
            .ok_or_else(|| f.err(Malformed::MissingGroup { code: 71 }))?;
        let degree =
            usize::try_from(degree).map_err(|_| f.err(Malformed::BadValue { code: 71 }))?;
        let knots = KnotVector::new(degree, reals(f, 40)?)
            .map_err(|e| f.err(Malformed::Spline(SplineFault::Nurbs(e.name()))))?;
        let weights = reals(f, 41)?;
        let weights = if weights.is_empty() {
            if flags & 4 != 0 {
                return Err(f.err(Malformed::MissingGroup { code: 41 }));
            }
            None
        } else {
            Some(weights)
        };
        let curve = NurbsCurve::new(knots, control, weights)
            .map_err(|e| f.err(Malformed::Spline(SplineFault::Nurbs(e.name()))))?;
        (curve, SplineSource::Control, z)
    };
    Ok(entity(
        Geometry::Spline(Spline {
            curve,
            source,
            closed,
            fit_points,
        }),
        z,
        0.0,
        Normal::Up,
        false,
    ))
}

/// The interpolation of `fit` (chord-length parameters; the degree capped at the points
/// less one; an end tangent where the file gives one), or why the curve layer cannot.
fn fit_curve(
    f: &Fields<'_, '_>,
    fit: &[[f64; 2]],
    degree: usize,
) -> Result<Result<NurbsCurve<2>, &'static str>, DxfError> {
    let degree = degree.min(fit.len() - 1).max(1);
    let t = match parameters(fit, Param::ChordLength) {
        Ok(t) => t,
        Err(e) => return Ok(Err(e.name())),
    };
    let length: f64 = fit
        .iter()
        .zip(fit.iter().skip(1))
        .map(|(a, b)| fmath::hypot(b[0] - a[0], b[1] - a[1]))
        .sum();
    let tangent = |cx: i32, cy: i32| -> Result<End<2>, DxfError> {
        let v = [f.real_or(cx, 0.0)?, f.real_or(cy, 0.0)?];
        let n = fmath::hypot(v[0], v[1]);
        Ok(if n > 0.0 && degree >= 2 {
            End::Tangent {
                d1: [v[0] / n * length, v[1] / n * length],
            }
        } else {
            End::Point
        })
    };
    let (start, end) = (tangent(12, 22)?, tangent(13, 23)?);
    let spline = match interpolate(fit, &t, degree, &start, &end) {
        Ok(s) => s,
        Err(e) => return Ok(Err(e.name())),
    };
    Ok(spline.into_curve().map_err(|e| e.name()))
}

fn insert(f: &Fields<'_, '_>) -> Result<Outcome, DxfError> {
    let normal = normal_or_skip!(f);
    let name = f
        .text_opt(2)?
        .ok_or_else(|| f.err(Malformed::MissingGroup { code: 2 }))?;
    let at = f.point(10, 20)?;
    let z = f.real_or(30, 0.0)?;
    // The format's defaults: a scale of 1, no rotation, a 1 by 1 array with no spacing.
    let scale = [
        f.real_or(41, 1.0)?,
        f.real_or(42, 1.0)?,
        f.real_or(43, 1.0)?,
    ];
    for (s, code) in scale.iter().zip([41, 42, 43]) {
        if *s == 0.0 {
            return Err(f.err(Malformed::BadValue { code }));
        }
    }
    let count = |code: i32| -> Result<u32, DxfError> {
        let n = f.int_opt(code)?.unwrap_or(1);
        u32::try_from(n)
            .ok()
            .filter(|&n| n >= 1)
            .ok_or_else(|| f.err(Malformed::BadValue { code }))
    };
    let ins = Insert {
        block: crate::text::RawName(name.to_vec()),
        at,
        scale,
        rotation_degrees: f.real_or(50, 0.0)?,
        columns: count(70)?,
        rows: count(71)?,
        column_spacing: f.real_or(44, 0.0)?,
        row_spacing: f.real_or(45, 0.0)?,
    };
    Ok(entity(Geometry::Insert(ins), z, 0.0, normal, true))
}
