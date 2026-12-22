// Written for solidcorex. Apache-2.0.
//! The kernel half of SolidCraft's spot, seam and projection weld tests (row PF6461): the
//! operations those welds are made of, run on the same sheets, each body held to its closed
//! form. SolidCraft draws a resistance weld as marks on the two outer faces of a stack of
//! sheets, with a ball or a pin between them: on flat sheets it turns or sweeps a profile; on
//! curved ones it copies the outer face, cuts the weld's footprint from it by a cylinder,
//! thickens that, and cuts the zones by cylinders. Its refusals of sizes and picks are its own.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod edge;
mod fusion;
mod plug;
mod projection;
mod seam;
mod spot;
mod spot_curved;
mod spot_spline;
mod stake;
mod stud;
mod surfacing;
mod tab;
mod tack;

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Tool, boolean, split};
use scx_brep::{Brep, Document};
use scx_make::{Turn, revolve};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Thicken;
use scx_planar::{Region, Segment, Sense};

use crate::sc_b12::{common, cut, cylinder, inside, p2, p3, sphere, thick, with_cx};

/// SolidCraft's move of its turned and read back tests: 37 degrees about (1, 2, 3), then by
/// (10, -20, 5).
pub fn moving() -> Affine {
    let turn = Affine::rotation(p3([0.0; 3]), Vec3::new(1.0, 2.0, 3.0), 37f64.to_radians());
    Affine::translation(Vec3::new(10.0, -20.0, 5.0)) * turn.unwrap()
}

/// `body` moved by `map` and read back from its record.
pub fn moved(body: &Brep, map: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    draft.transform(map, &doc).unwrap();
    let bytes = scx_record::encode(&draft.finish(&doc).unwrap().0).unwrap();
    scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap()
}

/// The place `s` along `u` from `p`.
pub fn along(p: [f64; 3], u: [f64; 3], s: f64) -> [f64; 3] {
    [p[0] + s * u[0], p[1] + s * u[1], p[2] + s * u[2]]
}

pub fn back(u: [f64; 3]) -> [f64; 3] {
    u.map(|v| -v)
}

/// The closed profile `outline`, its points `(rho, z)`, turned once about the line through
/// `at` along the unit `u`.
pub fn turn(at: [f64; 3], u: [f64; 3], outline: Vec<Segment>) -> Brep {
    let y = Vec3::new(u[0], u[1], u[2]);
    let x = y.cross(if u[0].abs() > 0.5 { Vec3::Y } else { Vec3::X });
    let frame = Frame::new(p3(at), x.cross(y), x).unwrap();
    with_cx(|cx| {
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        revolve(&region, &frame, Turn::Full, cx).unwrap().body
    })
}

pub fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
}

/// The arc about `(0, zc)` from `a` to `b`, clockwise or not.
pub fn arc(zc: f64, a: [f64; 2], b: [f64; 2], clockwise: bool) -> Segment {
    let sense = if clockwise {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    Segment::arc(p2(0.0, zc), p2(a[0], a[1]), p2(b[0], b[1]), sense)
}

/// The cylinder of radius `r` about the line through `at` along `u`, from `low` to `high`.
pub fn column(at: [f64; 3], u: [f64; 3], r: f64, [low, high]: [f64; 2]) -> Brep {
    cylinder(along(at, u, low), u, r, high - low)
}

/// The mark on the outer face `sheet`, looking out along `out` at `p`: the part of the face
/// within `radii[last] + h` of the line made a solid `h` thick, cut into the zones between
/// consecutive `radii` (the first from the line itself). `reach` is how far the face runs along
/// the line from `p`, either way.
pub fn mark_zones(
    sheet: &Brep,
    p: [f64; 3],
    out: [f64; 3],
    radii: &[f64],
    h: f64,
    reach: f64,
) -> Vec<Brep> {
    let last = radii[radii.len() - 1];
    let patch = common(sheet, &column(p, out, last + h, [-reach, reach]));
    let slab = thick(
        &patch,
        Thicken::Toward {
            point: Point3::from(along(p, out, h)),
            thickness: crate::sc_b12::mm(h),
        },
    )
    .unwrap_or_else(|e| panic!("mark {h} thick: {e:?}"));
    zones(&slab, p, out, radii, reach)
}

/// `slab` cut into the zones between consecutive `radii` about the line, the first from the
/// line itself.
pub fn zones(slab: &Brep, p: [f64; 3], out: [f64; 3], radii: &[f64], reach: f64) -> Vec<Brep> {
    let span = [-reach - 1.0, reach + 1.0];
    let mut inner = None;
    let mut made = Vec::new();
    for &r in radii {
        let disc = common(slab, &column(p, out, r, span));
        made.push(match inner {
            None => disc,
            Some(r) => cut(&disc, &column(p, out, r, span)),
        });
        inner = Some(r);
    }
    made
}

/// The parts `body` falls into where the sheet `tool` cuts it, that holding `at`.
pub fn side_holding(body: &Brep, tool: &Brep, at: [f64; 3]) -> Brep {
    let facing = tool.faces().next().unwrap().id();
    let how = Tool::Sheet {
        sheet: tool,
        facing,
    };
    let sides = with_cx(|cx| split(body, &how, cx)).unwrap_or_else(|e| panic!("split: {e:?}"));
    sides
        .front
        .iter()
        .chain(&sides.back)
        .map(|&r| sides.done.body.part(&[r], &Document::default()).unwrap().0)
        .find(|b| inside(b, at))
        .unwrap()
}

/// The solid between the outer face `sheet` and the sphere that stands `middle` off it at `p`
/// and `rim` at radius `ro`: a column a little wider, cut by the face, less the ball.
pub fn dished(
    sheet: &Brep,
    p: [f64; 3],
    out: [f64; 3],
    [ro, rim, middle]: [f64; 3],
    reach: f64,
) -> Brep {
    let c = rim - middle;
    let radius = (ro * ro + c * c) / (2.0 * c);
    let top = middle + radius;
    let cutter = common(sheet, &column(p, out, 1.1 * ro, [-reach, reach]));
    let col = column(p, out, 1.05 * ro, [-reach, top]);
    let above = side_holding(&col, &cutter, along(p, out, 0.5 * middle));
    cut(&above, &sphere(along(p, out, top), radius))
}

/// Whether two bodies share no volume.
pub fn apart(a: &Brep, b: &Brep) -> bool {
    let both = with_cx(|cx| boolean(a, b, BooleanOp::Intersect, cx)).unwrap();
    !both.body.regions().any(scx_brep::Region::is_solid)
}

/// The volume over the disc of radius `rho` of a height `f` that varies along one direction
/// only: the integral of `2 sqrt(rho^2 - a^2) f(a)`. With `a = rho sin t` it is a smooth periodic
/// integrand, which the trapezoid rule takes to rounding.
pub fn over_disc(rho: f64, f: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 400;
    let step = PI / f64::from(N);
    (0..N)
        .map(|i| {
            let t = -PI / 2.0 + (f64::from(i) + 0.5) * step;
            2.0 * rho * rho * fmath::cos(t) * fmath::cos(t) * f(rho * fmath::sin(t)) * step
        })
        .sum()
}

/// The volume between a face and the sphere's cap that stands `rim` off it at radius `ro` and
/// `middle` on the axis, between radii `a` and `b`, the face flat.
pub fn dish_zone(a: f64, b: f64, [ro, rim, middle]: [f64; 3]) -> f64 {
    let c = rim - middle;
    let rs = (ro * ro + c * c) / (2.0 * c);
    let cube = |r: f64| fmath::powf(rs * rs - r * r, 1.5);
    PI * (middle + rs) * (b * b - a * a) + 2.0 * PI / 3.0 * (cube(b) - cube(a))
}

/// The cap of height `c` of a ball, its rim of radius `r`.
pub fn cap(r: f64, c: f64) -> f64 {
    PI * c * (3.0 * r * r + c * c) / 6.0
}
