// Written for solidcorex. Apache-2.0.
//! Swept solids in the case lab (PF6366): a planar profile, with holes or without, swept
//! along a line, an arc, a helix or a drawn 3D spline, twisted and scaled along the way, as
//! SolidCraft's Sweep feature builds it (`solid.sweep` with a twist, an end scale and the
//! default, perpendicular, orientation).
//!
//! A script writes `swept(frame, profile, path)` or `swept(frame, profile, path, #{ twist:
//! deg, scale: s })`: the profile (a [`crate::taper::Profile`], or `holed(outer, [inner,
//! ...])`, a profile with holes) in the frame's `x, y` plane, the path starting at the frame's
//! origin along its `z` (so the profile is square to it there), in the frame's coordinates:
//! - `line(length)`: straight along `z`;
//! - `arc_path(radius, deg)`: the arc of `radius` bending toward the frame's `+x` (its centre
//!   at `radius` along `x`, its axis the frame's `y`), `deg` degrees long;
//! - `helix_path(radius, pitch, turns)`: the helix of `radius` rising `pitch` a turn, `turns`
//!   turns long, bending toward the frame's `-x`, its axis tilted so it leaves the origin
//!   along `z`: length `2 pi turns sqrt(radius^2 + (pitch / 2 pi)^2)`;
//! - `spline_path([[x, y, z], ...])`: the drawn 3D spline through the points (three or more,
//!   the first the frame's origin), scx's centripetal Catmull-Rom (`scx_paths::catmull_rom`):
//!   it leaves the origin along its own tangent, the profile as drawn in the frame.
//!
//! The twist (degrees) turns the profile about the path, linear in the path's length; the
//! scale grows it from 1 at the start to `scale` at the end, linear in the length.
//!
//! The edges a sweep made, named from its construction and read on the body from the start
//! section, whose corners stand where the frame puts them (PF7090). Open sweeps only: a path that
//! comes back to its start makes no caps to read. `sweep_edges(shape, "along" | "start" | "end")`:
//! - `start`, `end`: the edges between a cap and a wall. An edge between the two caps, the cut
//!   a bend's axis makes through a section reaching past it, is neither's. Where one plane holds
//!   both sections (a half turn), the corners that move tell the caps apart: the edge each sweeps
//!   runs from the start's cap to the end's.
//! - `along`: the edges the profile's corners sweep. Each is followed from its corner in the
//!   start section, edge by edge where the walls are creased on the way, to the end cap: on
//!   either side of a bend's axis. A corner on the axis turns in place and sweeps none.
//!
//! `near_path(edges, lo, hi)` keeps the `along` edges of the corners `lo` to `hi` from the path
//! in the profile as drawn: the star's roots at `rc`, its hole corners nearer. `at_corner(edges,
//! [x, y])` keeps those of the profile's one corner there: `along` the edge it sweeps, `start`
//! and `end` the cap edges meeting it there, which a corner turning in place on the axis has too.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `swept(...)` | `scx_paths::sweep_point_path` of the region (holes too) along the path's segments (`scx_paths::PathSeg`: line, arc, helix, the spline's cubic spans), [`scx_make::PathFrame::Shaped`] perpendicular with the twist (radians) and the end scale | `solidcore_ops::sweep::controlled::sweep_controlled` of the profile's curves placed by the frame along the path's pieces (line, arc, helix), perpendicular, the twist (radians) and the end scale; a spline path, which that sweep has no piece for: `solidcore_ops::sweep::sweep_placed` (the spans as one C1 cubic) when neither twisted nor scaled, else refused (`Unsupported`) |

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, Vertex};
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PointPath, SpaceBezier, catmull_rom};
use scx_planar::Region;

use crate::case::Place;
use crate::run::{NotMade, frame};
use crate::taper::Profile;

/// A path a sweep follows, in its frame's coordinates (module docs).
#[derive(Debug, Clone, PartialEq)]
pub enum Path {
    /// Straight along the frame's `z`, `length` long.
    Line {
        /// Its length.
        length: f64,
    },
    /// The arc of `radius` bending toward the frame's `+x`, `angle` degrees long.
    Arc {
        /// Its radius.
        radius: f64,
        /// Its angle (degrees).
        angle: f64,
    },
    /// The helix of `radius` rising `pitch` a turn, `turns` turns long, leaving the origin
    /// along `z` and bending toward `-x`.
    Helix {
        /// Its radius about its axis.
        radius: f64,
        /// Its rise a turn.
        pitch: f64,
        /// Its turns.
        turns: f64,
    },
    /// The drawn 3D spline through `points` (the first the origin).
    Spline {
        /// The fit points.
        points: Vec<[f64; 3]>,
    },
}

/// A profile with holes: `outer` with each of `holes` cut out.
#[derive(Debug, Clone, PartialEq)]
pub struct Holed {
    /// The outer loop.
    pub outer: Profile,
    /// The holes, each inside `outer`, none inside another.
    pub holes: Vec<Profile>,
}

/// A swept solid (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Swept {
    /// The profile's frame: the path starts at its origin along its `z`.
    pub at: Place,
    /// The profile, with its holes.
    pub section: Holed,
    /// The path, in the frame's coordinates.
    pub path: Path,
    /// The twist over the path (degrees).
    pub twist: f64,
    /// The profile's scale at the path's end.
    pub scale: f64,
}

/// Which edges of a sweep [`Edges::Swept`](crate::case::Edges::Swept) takes ([`pick`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Part {
    /// Those the profile's corners sweep along the path.
    Along,
    /// Those of the start section.
    Start,
    /// Those of the end section.
    End,
}

impl Part {
    /// The part named `name` (`along`, `start`, `end`).
    #[must_use]
    pub fn named(name: &str) -> Option<Self> {
        match name {
            "along" => Some(Self::Along),
            "start" => Some(Self::Start),
            "end" => Some(Self::End),
            _ => None,
        }
    }

    /// Its name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Along => "along",
            Self::Start => "start",
            Self::End => "end",
        }
    }
}

/// How far (mm) a point may lie off a section's plane and be in it, or off a corner of the
/// start section and be it: the kernels place both within their roundings (1e-9 here), far
/// below any edge of a case.
pub const IN_SECTION: f64 = 1e-6;

impl Swept {
    /// The path's segments in world coordinates, placed by `f`. `None` for a path that makes
    /// none (a length, radius, angle, pitch or turn count not above 0, fewer than three spline
    /// points or a spline whose spans do not come out finite).
    #[must_use]
    pub fn segs(&self, f: &Frame) -> Option<Vec<PathSeg>> {
        let w = |x: f64, y: f64, z: f64| f.to_world(Point3::new(x, y, z));
        let d = |x: f64, y: f64, z: f64| f.dir_to_world(Vec3::new(x, y, z));
        let positive = |x: f64| x.is_finite() && x > 0.0;
        let o = w(0.0, 0.0, 0.0);
        match self.path {
            Path::Line { length } if positive(length) => Some(vec![PathSeg::Line {
                a: o,
                b: w(0.0, 0.0, length),
            }]),
            Path::Arc { radius, angle } if positive(radius) && positive(angle) => {
                Some(vec![PathSeg::Arc {
                    a: o,
                    centre: w(radius, 0.0, 0.0),
                    axis: d(0.0, 1.0, 0.0),
                    angle: angle.to_radians(),
                }])
            }
            Path::Helix {
                radius,
                pitch,
                turns,
            } if positive(radius) && positive(pitch) && positive(turns) => {
                // rise c a radian; the axis (0, -r, c)/s makes the start's tangent z
                let c = pitch / (2.0 * core::f64::consts::PI);
                let s = fmath::hypot(radius, c);
                Some(vec![PathSeg::Helix {
                    a: o,
                    centre: w(-radius, 0.0, 0.0),
                    axis: d(0.0, -radius / s, c / s),
                    angle: 2.0 * core::f64::consts::PI * turns,
                    rise: c,
                }])
            }
            Path::Spline { ref points } if points.len() >= 3 => {
                let fit: Vec<Point3> = points.iter().map(|p| w(p[0], p[1], p[2])).collect();
                let spans = catmull_rom::beziers(&fit)?;
                spans
                    .into_iter()
                    .map(|p| SpaceBezier::cubic(p).map(PathSeg::Bezier))
                    .collect::<Option<Vec<_>>>()
                    .filter(|s| !s.is_empty())
            }
            _ => None,
        }
    }

    /// The section planes: the start's (the frame's origin, its `z`) and the end's (the path's
    /// end, its direction there), each a point and a unit normal. `None` for a path with no
    /// segments or no direction at its end.
    #[must_use]
    pub fn sections(&self, f: &Frame) -> Option<[(Point3, Vec3); 2]> {
        let segs = self.segs(f)?;
        let last = segs.last()?;
        let (_, t1) = last.tangents()?;
        Some([
            (f.origin(), f.z().as_vec()),
            (last.end(), t1.normalized()?.as_vec()),
        ])
    }

    /// The profile's corners, where its segments meet: the outer loop's, then each hole's.
    /// `None` for a loop that makes no segments.
    #[must_use]
    pub fn corners(&self) -> Option<Vec<[f64; 2]>> {
        let mut out = Vec::new();
        for l in core::iter::once(&self.section.outer).chain(&self.section.holes) {
            out.extend(l.segments()?.iter().map(|g| {
                let p = g.start();
                [p.x, p.y]
            }));
        }
        Some(out)
    }

    /// Whether the profile's corner `c` stands on the bend's axis and turns in place: it is one
    /// point of both sections. A twist or a scale moves it off the axis.
    fn stands_still(&self, c: [f64; 2]) -> bool {
        matches!(self.path, Path::Arc { radius, .. } if (c[0] - radius).abs() <= IN_SECTION)
            && self.twist == 0.0
            && self.scale - 1.0 == 0.0
    }
}

/// Which of the profile's corners a [`crate::case::Edges::Swept`] selection keeps to.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Where {
    /// `near_path(.., lo, hi)`: the corners this far from the path, in the profile as drawn.
    pub path: Option<[f64; 2]>,
    /// `at_corner(.., [x, y])`: the corner there, in the profile as drawn (within
    /// [`IN_SECTION`]).
    pub corner: Option<[f64; 2]>,
}

/// The sweep or the body does not read as one: no section planes, a path that comes back to its
/// start, an edge with no middle, two caps in one plane that no moving corner tells apart, or a
/// corner whose edge does not go on as one edge to the end cap.
const UNREAD: &str = "lab_swept_unread";
/// The profile has no corner where the selection asks.
const NO_CORNER: &str = "lab_swept_no_corner";
/// None of the corners asked for sweeps an edge of the body: each stands on the bend's axis and
/// turns in place, its walls join smoothly, or a later operation took it.
const CORNER_GONE: &str = "lab_swept_corner_gone";

/// A swept body read from its start section: which faces are the caps, and where each corner's
/// edge runs (module docs).
struct Reading<'a> {
    body: &'a Brep,
    /// The caps, [`Part::Start`] or [`Part::End`].
    caps: BTreeMap<FaceId, Part>,
    /// Each of the profile's corners: its drawn place and its place in the start section.
    corners: Vec<([f64; 2], Point3)>,
}

impl<'a> Reading<'a> {
    fn new(s: &Swept, body: &'a Brep) -> Option<Self> {
        let f = frame(&s.at)?;
        let sections = s.sections(&f)?;
        let [(o0, n0), (o1, n1)] = sections;
        if o0.distance(o1) <= IN_SECTION && (n0 - n1).length() <= IN_SECTION {
            return None;
        }
        let corners: Vec<_> = s
            .corners()?
            .into_iter()
            .map(|c| (c, f.to_world(Point3::new(c[0], c[1], 0.0))))
            .collect();
        let mut caps = BTreeMap::new();
        let mut shared = BTreeSet::new();
        for face in body.faces() {
            let mut points = Vec::new();
            for u in face.uses() {
                let e = u.edge();
                points.extend([e.start().point(), e.end().point()]);
                if swept(e) {
                    points.push(scx_bodyq::edge_middle(body, e.id())?);
                }
            }
            let on = |(o, n): (Point3, Vec3)| {
                !points.is_empty() && points.iter().all(|&p| (p - o).dot(n).abs() <= IN_SECTION)
            };
            let part = match (on(sections[0]), on(sections[1])) {
                (true, false) => Part::Start,
                (false, true) => Part::End,
                (false, false) => continue,
                // a half turn: one plane holds both sections; named below
                (true, true) => {
                    shared.insert(face.id());
                    Part::Start
                }
            };
            caps.insert(face.id(), part);
        }
        let mut r = Self {
            body,
            caps,
            corners,
        };
        if !shared.is_empty() {
            let named = r.told_apart(s, &shared)?;
            r.caps.extend(named);
        }
        Some(r)
    }

    /// Which cap each of `shared`, the caps in the one plane that holds both sections, is, by the
    /// corners that move: the edge each sweeps leaves the start's cap and arrives at the end's.
    /// A corner on the bend's axis, and a point that is a corner of both sections, says nothing.
    /// `None` for a cap with no such corner, or whose corners disagree.
    fn told_apart(&self, s: &Swept, shared: &BTreeSet<FaceId>) -> Option<BTreeMap<FaceId, Part>> {
        let (mut from, mut to) = (BTreeMap::new(), BTreeMap::new());
        for &(c, p) in &self.corners {
            if s.stands_still(c) {
                continue;
            }
            if let Some((_, Some([a, b]))) = self.track(p) {
                from.insert(a.id(), a);
                to.insert(b.id(), b);
            }
        }
        let at_a_start = |v: Vertex<'_>| {
            self.corners
                .iter()
                .any(|&(_, p)| v.point().distance(p) <= IN_SECTION)
        };
        let starts = from.iter().filter(|(v, _)| !to.contains_key(v));
        let ends = to.iter().filter(|&(_, &v)| !at_a_start(v));
        let mut named = BTreeMap::new();
        for (v, part) in starts
            .map(|(_, &v)| (v, Part::Start))
            .chain(ends.map(|(_, &v)| (v, Part::End)))
        {
            for face in v.edges().flat_map(|e| e.fins().map(|f| f.face)) {
                if shared.contains(&face) && *named.entry(face).or_insert(part) != part {
                    return None;
                }
            }
        }
        (named.len() == shared.len()).then_some(named)
    }

    /// The cap `e` bounds with a wall; `None` for an edge of no cap or between two.
    fn rim(&self, e: Edge<'_>) -> Option<Part> {
        let mut parts = e.fins().map(|f| self.caps.get(&f.face).copied());
        match (parts.next()?, parts.next()?, parts.next()) {
            (Some(p), None, None) | (None, Some(p), None) => Some(p),
            _ => None,
        }
    }

    /// The edges at `v` between two different walls.
    fn between_walls(&self, v: Vertex<'a>) -> Vec<Edge<'a>> {
        v.edges()
            .filter(|&e| {
                let faces: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
                swept(e) && faces.len() == 2 && faces.iter().all(|f| !self.caps.contains_key(f))
            })
            .collect()
    }

    /// The edges the corner at `at` sweeps, in order from the start section to the first cap they
    /// come to, and the vertices they leave and arrive at; empty where it sweeps none. `None`
    /// where they do not go on as one edge.
    fn track(&self, at: Point3) -> Option<Track<'a>> {
        let mut first = self
            .body
            .vertices()
            .filter(|v| v.point().distance(at) <= IN_SECTION)
            .flat_map(|v| self.between_walls(v).into_iter().map(move |e| (v, e)));
        let Some((mut v, mut e)) = first.next() else {
            return Some((Vec::new(), None));
        };
        if first.next().is_some() {
            return None;
        }
        let from = v;
        let mut out = vec![e.id()];
        loop {
            v = if e.start().id() == v.id() {
                e.end()
            } else {
                e.start()
            };
            if v.edges().any(|e| self.rim(e).is_some()) {
                return Some((out, Some([from, v])));
            }
            // a crease of the walls across the path: the corner goes on in the edge that shares
            // no face with this one
            let faces: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
            let on: Vec<_> = self
                .between_walls(v)
                .into_iter()
                .filter(|n| n.fins().all(|f| !faces.contains(&f.face)))
                .collect();
            let [next] = on.as_slice() else {
                return None;
            };
            if out.contains(&next.id()) {
                return None;
            }
            e = *next;
            out.push(e.id());
        }
    }
}

/// The edges a corner sweeps, and the vertices they leave and arrive at ([`Reading::track`]).
type Track<'a> = (Vec<EdgeId>, Option<[Vertex<'a>; 2]>);

/// Whether `e` has a length: the closed side of a wall at a pole has none.
fn swept(e: Edge<'_>) -> bool {
    matches!(e.shape(), EdgeShape::Curve { .. })
}

/// The edges of `body` a [`crate::case::Edges::Swept`] selection of `s` takes, in id order:
/// of `part`, of the corners `at` keeps to (module docs). Shared by the lab's scx and pin
/// builds (the pin's body read into scx).
///
/// # Errors
///
/// `lab_swept_unread` for a sweep whose frame, profile or path makes no sections or a body that
/// does not read as one, `lab_swept_no_corner` where the profile has no corner that `at` asks
/// for, `lab_swept_corner_gone` where none of those it has sweeps an edge.
pub fn pick(s: &Swept, body: &Brep, part: Part, at: Where) -> Result<Vec<EdgeId>, &'static str> {
    let r = Reading::new(s, body).ok_or(UNREAD)?;
    let rims = || body.edges().filter(|&e| swept(e) && r.rim(e) == Some(part));
    if part != Part::Along && at == Where::default() {
        return Ok(rims().map(Edge::id).collect());
    }
    let corners: Vec<_> = r
        .corners
        .iter()
        .filter(|([x, y], _)| {
            at.path
                .is_none_or(|[lo, hi]| (lo..=hi).contains(&fmath::hypot(*x, *y)))
                && at
                    .corner
                    .is_none_or(|[u, v]| fmath::hypot(x - u, y - v) <= IN_SECTION)
        })
        .collect();
    if corners.is_empty() {
        return Err(NO_CORNER);
    }
    let mut out = BTreeSet::new();
    let meeting = |p: Point3| {
        let at = move |v: Vertex<'_>| v.point().distance(p) <= IN_SECTION;
        rims()
            .filter(move |e| at(e.start()) || at(e.end()))
            .map(Edge::id)
    };
    for &(c, p) in corners {
        // the end section has a corner that stands still where the start section has it
        if part == Part::Start || part == Part::End && s.stands_still(c) {
            out.extend(meeting(p));
            continue;
        }
        let (edges, ends) = r.track(p).ok_or(UNREAD)?;
        let Some([_, to]) = ends else {
            continue;
        };
        if !to.edges().any(|e| r.rim(e) == Some(Part::End)) {
            return Err(UNREAD);
        }
        if part == Part::Along {
            out.extend(edges);
        } else {
            out.extend(rims().filter(|e| e.ends().contains(&to.id())).map(Edge::id));
        }
    }
    if out.is_empty() {
        return Err(CORNER_GONE);
    }
    Ok(out.into_iter().collect())
}

/// `s` built on scx in world coordinates ([`scx_paths::sweep_point_path`], module docs).
///
/// # Errors
///
/// `lab_frame_degenerate`, `lab_profile_degenerate` for a loop that makes no region,
/// `lab_path_degenerate` for a path that makes no segments; the region's
/// [`scx_planar::PlanarError`] or the sweep's [`scx_paths::PathSweepCause`].
pub fn build(s: &Swept, node: usize, cx: &mut Cx<'_>) -> Result<Brep, NotMade> {
    use scx_paths::Caused as _;
    let named = |kind: &str, name: &str| NotMade {
        node,
        kind: kind.to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    };
    let f = frame(&s.at).ok_or_else(|| named("refused", "lab_frame_degenerate"))?;
    let outer = s
        .section
        .outer
        .segments()
        .ok_or_else(|| named("refused", "lab_profile_degenerate"))?;
    let holes = s
        .section
        .holes
        .iter()
        .map(Profile::segments)
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| named("refused", "lab_profile_degenerate"))?;
    let region = Region::new(outer, holes, cx.doc.resolution())
        .map_err(|e| named(e.kind().name(), e.name()))?;
    let segs = s
        .segs(&f)
        .ok_or_else(|| named("refused", "lab_path_degenerate"))?;
    let path = PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    };
    let how = scx_make::PathFrame::Shaped(scx_make::Shape {
        orientation: scx_make::Orientation::Perpendicular,
        twist: s.twist.to_radians(),
        end_scale: s.scale,
    });
    scx_paths::sweep_point_path(&region, &f, &path, &how, cx, &mut Budget::unlimited())
        .map(|m| m.body)
        .map_err(|e| named(e.kind().name(), e.name()))
}

type Fallible<T> = Result<T, Box<rhai::EvalAltResult>>;

/// A finite number from a script value: a float, or an integer taken as one.
fn number(d: &rhai::Dynamic, what: &str) -> Fallible<f64> {
    #[allow(clippy::cast_precision_loss)]
    let x = match (d.as_float(), d.as_int()) {
        (Ok(x), _) => x,
        (_, Ok(i)) => i as f64,
        _ => return Err(format!("{what}: not a number").into()),
    };
    if x.is_finite() {
        Ok(x)
    } else {
        Err(format!("{what}: not finite").into())
    }
}

/// `p` if it makes segments, else the script's error naming `what`.
fn checked(p: Path, what: &str) -> Fallible<Path> {
    let at = Place {
        origin: [0.0; 3],
        z: [0.0, 0.0, 1.0],
        x: [1.0, 0.0, 0.0],
    };
    let s = Swept {
        at,
        section: Holed {
            outer: Profile::Disc {
                centre: [0.0; 2],
                radius: 1.0,
                breaks: None,
            },
            holes: Vec::new(),
        },
        path: p,
        twist: 0.0,
        scale: 1.0,
    };
    match frame(&s.at).and_then(|f| s.segs(&f)) {
        Some(_) => Ok(s.path),
        None => Err(format!(
            "{what}: makes no path (a size not above 0, or fewer than three spline points)"
        )
        .into()),
    }
}

/// Registers the paths' and the holed profile's script functions, `line`, `arc_path`,
/// `helix_path`, `spline_path` and `holed` (module docs), and their types. `swept` itself and
/// the sweep's edge selections are registered with the other shapes (`script`).
pub(crate) fn register(e: &mut rhai::Engine) {
    use rhai::{Array, Dynamic};
    e.register_type_with_name::<Path>("Path")
        .register_type_with_name::<Holed>("Holed");
    e.register_fn("line", |l: Dynamic| -> Fallible<Path> {
        checked(
            Path::Line {
                length: number(&l, "line length")?,
            },
            "line",
        )
    });
    e.register_fn("arc_path", |r: Dynamic, a: Dynamic| -> Fallible<Path> {
        checked(
            Path::Arc {
                radius: number(&r, "arc_path radius")?,
                angle: number(&a, "arc_path angle")?,
            },
            "arc_path",
        )
    });
    e.register_fn(
        "helix_path",
        |r: Dynamic, p: Dynamic, t: Dynamic| -> Fallible<Path> {
            checked(
                Path::Helix {
                    radius: number(&r, "helix_path radius")?,
                    pitch: number(&p, "helix_path pitch")?,
                    turns: number(&t, "helix_path turns")?,
                },
                "helix_path",
            )
        },
    );
    e.register_fn("spline_path", |pts: Array| -> Fallible<Path> {
        let points = pts
            .iter()
            .map(|q| {
                let a = q
                    .read_lock::<Array>()
                    .ok_or_else(|| -> Box<rhai::EvalAltResult> {
                        "spline_path point: not [x, y, z]".into()
                    })?;
                match a.as_slice() {
                    [x, y, z] => Ok([
                        number(x, "spline_path point")?,
                        number(y, "spline_path point")?,
                        number(z, "spline_path point")?,
                    ]),
                    _ => Err("spline_path point: not three numbers".into()),
                }
            })
            .collect::<Fallible<Vec<_>>>()?;
        checked(Path::Spline { points }, "spline_path")
    });
    e.register_fn("holed", |outer: Profile, holes: Array| -> Fallible<Holed> {
        let holes = holes
            .iter()
            .map(|h| {
                h.clone()
                    .try_cast::<Profile>()
                    .ok_or_else(|| -> Box<rhai::EvalAltResult> {
                        format!("holed: a hole is {}, not a profile", h.type_name()).into()
                    })
            })
            .collect::<Fallible<Vec<_>>>()?;
        Ok(Holed { outer, holes })
    });
}
