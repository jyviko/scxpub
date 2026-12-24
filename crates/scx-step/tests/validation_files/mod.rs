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

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::Exchange;
use scx_step::validation::{self, Found, Measured, PartBodies, PartItem, Report};
use scx_step::write::{Part, WriteOptions, write};
use scx_step::{Import, ReadOptions, SolidOrSheet, import};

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
    let ex = scx_p21::parse(text).unwrap().exchange;
    let opts = ReadOptions::default().keeping_refused_as_surfaces();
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
        validation::compare(&self.ex, &Found::new(&self.parts, &self.measured))
    }
}
