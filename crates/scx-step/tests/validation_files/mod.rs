// Written for solidcorex. Apache-2.0.
//! What the validation tests share: files written and read back by this crate, and the caller's
//! side of a comparison (the parts read, their bodies measured) as an application makes it.

#![allow(
    dead_code,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_boolean::{BooleanOp, Faces, Membership, Rule, boolean, merge};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, RegionId, UseGeom};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_p21::Exchange;
use scx_planar::{Region, Segment};
use scx_step::validation::{self, Found, Measured, PartBodies, PartItem, Report};
use scx_step::write::{Part, WriteOptions, write};
use scx_step::{ClosedModels, Import, ReadOptions, SolidOrSheet, import};
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, loose};

pub fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The frame at `o` with Z along `z` and X along `x`.
pub fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The frame at `o`, not turned.
pub fn at(o: [f64; 3]) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// A block with a corner at the origin.
pub fn block(size: [f64; 3]) -> Brep {
    block_at([0.0; 3], size)
}

/// A block with its least corner at `o`.
pub fn block_at(o: [f64; 3], size: [f64; 3]) -> Brep {
    run(|cx| scx_make::block(&at(o), size.map(Length::from_mm), cx))
        .unwrap()
        .body
}

/// A cube of 10 mm with a sheet inside it: 4 x 4 mm across z, its middle at (2, 5, 5), with one
/// side on the cube's wall at x = 0. One solid of one shell, which the sheet has on both sides.
pub fn cube_with_a_flap() -> Brep {
    let half = |z: f64| {
        let size = [4.0, 4.0, 2.0].map(Length::from_mm);
        run(|cx| scx_make::block(&at([0.0, 3.0, z]), size, cx))
            .unwrap()
            .body
    };
    // Of the faces of two blocks in the cube the one between them stays.
    let (below, above) = (half(3.0), half(5.0));
    run(|cx| {
        let flap = |m: Membership, o: Membership| (m.bits() | o.bits()) & 0b110 == 0b110;
        let rule = Rule {
            solid: &|m: Membership| m.bits() & 1 == 1,
            faces: Faces::Where(&flap),
        };
        merge(&[&block([10.0; 3]), &below, &above], cx)
            .unwrap()
            .select(&rule, cx)
            .unwrap()
            .body
    })
}

/// A rectangular sheet of one face, `size` from the origin of `on` along its x and y.
pub fn sheet(on: &Frame, size: [f64; 2]) -> Brep {
    let [w, h] = size;
    let corners = [[0.0, 0.0], [w, 0.0], [w, h], [0.0, h]].map(|[x, y]| Point2::new(x, y));
    let next = [corners[1], corners[2], corners[3], corners[0]];
    let sides = corners.iter().zip(next).map(|(&a, b)| Segment::line(a, b));
    let region = |cx: &Cx<'_>| Region::new(sides.collect(), vec![], cx.doc.resolution()).unwrap();
    run(|cx| scx_make::sheet(&[region(cx)], on, cx))
        .unwrap()
        .body
}

/// What a gap of 1e-5 mm between a trim and its edge rests on: samples, or a proof.
fn basis(sampled: bool) -> Basis {
    if sampled {
        let owed = Owed::CurveOnSurface;
        return Basis::Sampled { owed };
    }
    Basis::Certified(Cert {
        claim: Claim::PcurveOnSurface,
        bound: Length::from_mm(1e-5),
        method: Method::Interval,
        reads: Reads::NONE,
    })
}

/// The plane `on` as a net of the same parameters, 128 mm across. A gap that is only sampled stays so on
/// it: the measure searches for a proof of one on analytic surfaces alone (row PF8739).
fn as_net(on: &Surface) -> Surface {
    assert!(matches!(on, Surface::Plane(_)));
    let ends = [-64.0, 64.0];
    let knots = || KnotVector::new(1, vec![-64.0, -64.0, 64.0, 64.0]).unwrap();
    let points = ends.map(|u| ends.map(|v| on.point(Point2::new(u, v)).to_array()));
    let net = Net::new(2, 2, points.concat()).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(knots(), knots(), net, None).unwrap(),
    ))
}

/// `body` with a gap of 1e-5 mm recorded for the trims of each face that has material on both sides.
/// Where they are only `sampled` its flat faces are nets ([`as_net`]).
pub fn gaps_inside(body: Brep, sampled: bool) -> Brep {
    let inside = |f: &scx_brep::Face<'_>| {
        let sides = scx_brep::FaceSide::BOTH;
        sides.iter().all(|&side| f.shell(side).region().is_solid())
    };
    let faces: Vec<FaceId> = (body.faces().filter(inside).map(scx_brep::Face::id)).collect();
    assert!(!faces.is_empty());
    let acc = Accuracy::new(Length::from_mm(1e-5)).unwrap();
    let mut d = body.into_draft();
    for f in faces {
        let face = d.face_mut(f).unwrap();
        if sampled && matches!(face.surface, Surface::Plane(_)) {
            face.surface = as_net(&face.surface);
        }
        for u in (face.loops.iter_mut()).flat_map(|l| &mut l.uses) {
            let basis = basis(sampled);
            if matches!(u.geom, UseGeom::Pcurve { .. }) {
                u.bound = Some(Arc::new(Recorded { acc, basis }));
            }
        }
    }
    run(|cx| d.finish(cx.doc)).map_err(|u| u.cause).unwrap().0
}

/// A cube of 10 mm around a cone 4 mm high, or a cylinder, each a solid of its own: the inner one's
/// faces are between the two, and touch no other.
pub fn round_in_a_cube(cone: bool) -> Brep {
    let round = run(|cx| {
        let radii = [2.0, if cone { 0.0 } else { 2.0 }].map(Length::from_mm);
        scx_make::cone(&at([5.0, 5.0, 3.0]), radii, Length::from_mm(4.0), cx)
    })
    .unwrap()
    .body;
    run(|cx| {
        let every = |_: Membership, _: Membership| true;
        let rule = Rule {
            solid: &|m: Membership| m.bits() != 0,
            faces: Faces::Where(&every),
        };
        merge(&[&block([10.0; 3]), &round], cx)
            .unwrap()
            .select(&rule, cx)
            .unwrap()
            .body
    })
}

/// A body of `kind` whose faces' trims stand 1e-5 off their edges. The gaps of face `f` (its place
/// in the body's list) are proved, or only sampled where `sampled(f)`, a flat face that is a net then
/// ([`as_net`]). Its material is in the regions `solid` says, in their order, the outside not counted.
pub fn stood_off(kind: Kind, solid: &[bool], sampled: impl Fn(usize) -> bool) -> Brep {
    let mut d = loose(kind, 0, 1, 1e-5).unwrap();
    let faces: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for (at, f) in faces.into_iter().enumerate() {
        let basis = basis(sampled(at));
        let face = d.face_mut(f).unwrap();
        if sampled(at) {
            face.surface = as_net(&face.surface);
        }
        for u in (face.loops.iter_mut()).flat_map(|l| &mut l.uses) {
            let made = u.bound.take();
            u.bound = made.map(|r| Arc::new(Recorded { acc: r.acc, basis }));
        }
    }
    let material = d.regions().filter(|r| r.is_solid());
    let regions: Vec<RegionId> = material.map(scx_brep::Region::id).collect();
    assert_eq!(regions.len(), solid.len());
    for (region, &solid) in regions.into_iter().zip(solid) {
        d.region_mut(region).unwrap().solid = solid;
    }
    run(|cx| d.finish(cx.doc)).map_err(|u| u.cause).unwrap().0
}

/// The plate 40 x 30 x 12 with two holes of diameter 6 through it.
pub fn plate() -> Brep {
    let mut plate = block([40.0, 30.0, 12.0]);
    for x in [10.0, 30.0] {
        let hole = run(|cx| {
            let (r, h) = (Length::from_mm(3.0), Length::from_mm(14.0));
            scx_make::cylinder(&at([x, 15.0, -1.0]), r, h, cx)
        })
        .unwrap()
        .body;
        plate = run(|cx| boolean(&plate, &hole, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    plate
}

/// The text of the file of `parts`, the last of them the root.
pub fn file(parts: &[Part<'_>], opts: &WriteOptions) -> String {
    run(|cx| write(parts, parts.len() - 1, opts, cx))
        .unwrap()
        .into_parts()
        .0
        .text
}

/// A file read, its parts, and its bodies measured in their part's coordinates.
pub struct Opened {
    pub ex: Exchange,
    pub import: Import,
    pub parts: Vec<PartBodies>,
    pub measured: BTreeMap<usize, Measured>,
}

/// `text` read and built, and every built body measured: each part's items are those its
/// instances' own representations list.
pub fn open(text: &str) -> Opened {
    open_as(text, ClosedModels::Solids)
}

/// [`open`], with the surface models of closed shells read as `closed`.
pub fn open_as(text: &str, closed: ClosedModels) -> Opened {
    let ex = scx_p21::parse(text).unwrap().exchange;
    let opts = ReadOptions::default()
        .keeping_refused_as_surfaces()
        .reading_closed_models(closed);
    let import = run(|cx| import(&ex, &opts, cx)).unwrap();
    let tree = &import.read.products;
    let index = |entity: u64| import.built.iter().position(|b| b.entity == entity);
    let mut parts: Vec<PartBodies> = tree
        .instances
        .iter()
        .map(|i| PartBodies {
            definition: tree.parts[i.part].definition,
            name: tree.parts[i.part].name.clone(),
            assembly: false,
            items: Vec::new(),
        })
        .collect();
    for i in &tree.instances {
        if let Some(parent) = i.parent {
            parts[parent].assembly = true;
        }
    }
    for p in tree.placed.iter().filter(|p| p.mapped_by.is_empty()) {
        let items = &mut parts[p.instance].items;
        if !items.iter().any(|i| i.item == p.body) {
            items.push(PartItem {
                item: p.body,
                body: index(p.body),
            });
        }
    }
    let mut measured = BTreeMap::new();
    for (i, b) in import.built.iter().enumerate() {
        let spec =
            MassSpec::new(RelAccuracy::new(1e-7).unwrap()).with_about(Point3::new(0.0, 0.0, 0.0));
        let Ok(m) = run(|cx| mass(&b.body, &spec, cx.scratch, &mut cx.budget(), cx.stop)) else {
            continue;
        };
        let closed = b.kind == SolidOrSheet::Solid && b.surfaces.is_none();
        let (w, first) = if closed {
            (m.volume, m.first)
        } else {
            (m.area, m.area_first)
        };
        // A solid's shells are those of its material: the outside has the same ones.
        let shells = b.body.regions().filter(|r| r.is_solid());
        measured.insert(
            i,
            Measured {
                volume: m.volume,
                area: m.area,
                shells: shells.map(|r| r.shells().count()).sum(),
                centroid: [first.x / w, first.y / w, first.z / w],
                closed,
            },
        );
    }
    Opened {
        ex,
        import,
        parts,
        measured,
    }
}

impl Opened {
    pub fn compare(&self) -> Report {
        let found = Found::new(&self.parts, &self.measured);
        let tree = &self.import.read.products;
        validation::compare(&self.ex, &found.placed_by(tree))
    }
}
