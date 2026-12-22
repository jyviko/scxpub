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
//! The edges a sweep made: `sweep_edges(shape, "along" | "start" | "end")`, the edges of
//! faces descended from a sweep of `shape`'s whose ends and middle all lie in the start
//! section's plane (`start`), all in the end section's plane (`end`), or not (`along`: the
//! edges the profile's corners sweep, [`Swept::part`]). `near_path(edges, lo, hi)` keeps those whose middle
//! lies `lo` to `hi` from the path in the profile's own units (the distance over the scale
//! there, [`Swept::near`]): the star's roots at `rc`, its hole corners nearer.
//! `ends_at(edges, [x, y, z])` keeps those with an end at a world point ([`Where::end`]).
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `swept(...)` | `scx_paths::sweep_point_path` of the region (holes too) along the path's segments (`scx_paths::PathSeg`: line, arc, helix, the spline's cubic spans), [`scx_make::PathFrame::Shaped`] perpendicular with the twist (radians) and the end scale | `solidcore_ops::sweep::controlled::sweep_controlled` of the profile's curves placed by the frame along the path's pieces (line, arc, helix), perpendicular, the twist (radians) and the end scale; a spline path, which that sweep has no piece for: `solidcore_ops::sweep::sweep_placed` (the spans as one C1 cubic) when neither twisted nor scaled, else refused (`Unsupported`) |

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId};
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

/// Which edges of a sweep [`Edges::Swept`](crate::case::Edges::Swept) takes ([`Swept::part`]).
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

/// How far (mm) an edge's points may lie off a section's plane and be in it: the kernels
/// place a cap's edges in its plane within their roundings (1e-9 here), while an edge along
/// the path leaves it by the path's length at its middle.
pub const IN_SECTION: f64 = 1e-6;

/// The samples a segment of the path is read at to find the point nearest an edge's middle,
/// before the nearest is refined.
const NEAR_SAMPLES: usize = 256;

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

    /// The scale at `fraction` of the path's length: linear from 1 to [`Swept::scale`].
    #[must_use]
    pub fn scale_at(&self, fraction: f64) -> f64 {
        1.0 + (self.scale - 1.0) * fraction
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

    /// Which part of the sweep the edge through `points` (its ends and middle) is: the start
    /// or end section's where all lie within [`IN_SECTION`] of its plane, else along the path.
    #[must_use]
    pub fn part(sections: &[(Point3, Vec3); 2], points: &[Point3]) -> Part {
        let on =
            |(o, n): (Point3, Vec3)| points.iter().all(|&p| (p - o).dot(n).abs() <= IN_SECTION);
        if on(sections[0]) {
            Part::Start
        } else if on(sections[1]) {
            Part::End
        } else {
            Part::Along
        }
    }

    /// How far `p` lies from the path in the profile's own units: its distance from the
    /// nearest point of the path over the scale there ([`Swept::scale_at`]). Each segment is
    /// read at [`NEAR_SAMPLES`] points by length and the nearest refined by golden sections
    /// between its neighbours. `None` for a path that makes no segments or does not evaluate.
    #[must_use]
    pub fn near(&self, f: &Frame, p: Point3) -> Option<f64> {
        let segs = self.segs(f)?;
        let lengths = segs
            .iter()
            .map(PathSeg::length)
            .collect::<Option<Vec<_>>>()?;
        let total: f64 = lengths.iter().sum();
        if !(total > 0.0 && total.is_finite()) {
            return None;
        }
        let mut best: Option<f64> = None;
        let mut before = 0.0;
        for (seg, len) in segs.iter().zip(&lengths) {
            let dist = |x: f64| seg.along(x).map(|(q, _)| q.distance(p));
            #[allow(clippy::cast_precision_loss)]
            let step = 1.0 / NEAR_SAMPLES as f64;
            let mut k_best = (0.0, f64::INFINITY);
            for k in 0..=NEAR_SAMPLES {
                #[allow(clippy::cast_precision_loss)]
                let x = k as f64 * step;
                let d = dist(x)?;
                if d < k_best.1 {
                    k_best = (x, d);
                }
            }
            let (mut lo, mut hi) = ((k_best.0 - step).max(0.0), (k_best.0 + step).min(1.0));
            let g = 0.5 * (5f64.sqrt() - 1.0);
            for _ in 0..60 {
                let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
                if dist(a)? <= dist(b)? {
                    hi = b;
                } else {
                    lo = a;
                }
            }
            let x = 0.5 * (lo + hi);
            let d = dist(x)?.min(k_best.1);
            let s = self.scale_at((before + x * len) / total);
            let d = d / s;
            if best.is_none_or(|b| d < b) {
                best = Some(d);
            }
            before += len;
        }
        best
    }
}

/// How far (mm) an edge's end may lie from the point `ends_at` names: ten times the pin's
/// 1e-5 mm body tolerance, and far below any edge of a case.
pub const AT_POINT: f64 = 1e-4;

/// Where a [`crate::case::Edges::Swept`] selection's edges must lie, beyond their part.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Where {
    /// `near_path(.., lo, hi)`: the edge's middle this far from the path (profile units).
    pub path: Option<[f64; 2]>,
    /// `ends_at(.., point)`: an end of the edge at this point (world, within [`AT_POINT`]).
    pub end: Option<[f64; 3]>,
}

/// Whether `edge` of `body` is one a [`crate::case::Edges::Swept`] selection of `s` takes:
/// of `part`, with an end where `at` asks, and its middle near the path where `at` asks ([`Swept::near`]). Shared by the lab's scx and pin builds
/// (the pin's body read into scx).
///
/// # Errors
///
/// `lab_swept_unread` for a sweep whose frame or path makes no section planes or an edge
/// with no middle.
pub fn takes(
    s: &Swept,
    body: &Brep,
    edge: EdgeId,
    part: Part,
    at: Where,
) -> Result<bool, &'static str> {
    let f = frame(&s.at).ok_or("lab_swept_unread")?;
    let sections = s.sections(&f).ok_or("lab_swept_unread")?;
    let e = body.edge(edge).ok_or("lab_swept_unread")?;
    let mid = scx_bodyq::edge_middle(body, edge).ok_or("lab_swept_unread")?;
    let points = [e.start().point(), mid, e.end().point()];
    if Swept::part(&sections, &points) != part {
        return Ok(false);
    }
    if let Some([x, y, z]) = at.end {
        let p = Point3::new(x, y, z);
        if points[0].distance(p).min(points[2].distance(p)) > AT_POINT {
            return Ok(false);
        }
    }
    if let Some([lo, hi]) = at.path {
        let d = s.near(&f, mid).ok_or("lab_swept_unread")?;
        if !(lo..=hi).contains(&d) {
            return Ok(false);
        }
    }
    Ok(true)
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
