// Written for solidcorex. Apache-2.0.
//! The files a run starts from: test files of `scx-step` already in the repository, and one file
//! scx writes itself.

use std::path::Path;

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::pmi::{
    Compartment, Datum, DatumRef, Dimension, Item, Limits, Location, Material, Measured, On, Pmi,
    Qualifier, Size, Standard, Tolerance, ToleranceKind, Zone,
};
use scx_step::write::{Body, Part, WriteOptions, write};

/// The files, under `crates/scx-step/tests/data/`. Each is this project's own: SolidCraft's
/// people or tools wrote it by hand, from formulas or with the kernel (the `NOTICE` beside them,
/// or the test that reads it, says which). `curve_warnings_block.step` is not here, as its part comes from another
/// project's data set, nor are the two files over [`MAX_INPUT`](crate::mutate::MAX_INPUT).
pub const FILES: &[&str] = &[
    "b19_cr_edgetol_0001.step",
    "b19_cylinders_offset_by_a_strip.step",
    "b19_net_steps_back_within_tolerance.step",
    "b19_swept_tube_last_wall.step",
    "b19_torus_patch_and_rest.step",
    "b19_torus_patch_and_rest_revolved.step",
    "b19_tube_windows_covering_every_angle.step",
    "bent_strip_micrometre_cuts.step",
    "block_bore_rim_edge_without_curve.step",
    "block_edge_off_its_face.step",
    "cone_band_rims_same_winding.step",
    "cone_band_split_rim_same_winding.step",
    "cylinder_placed.step",
    "cylinder_rim_off_its_wall.step",
    "cylinder_rim_two_edges_at_spline_seam.step",
    "cylinder_spline_rims.step",
    "grooved_shaft_one_cylinder_face.step",
    "grooved_shaft_without_outer_bound.step",
    "hole_round_revolved.step",
    "rounded_disc_cut_vertices_off.step",
    "spindle_pin_end_in_halves.step",
    "spline_tube_top_vertex_off_seam.step",
    "stepped_block_lens.step",
    "stepped_block_plain.step",
    "stepped_block_wide_lens.step",
    "synthetic-step/cr_mix_0054.step",
    "synthetic-step/cr_mix_0076.step",
    "synthetic-step/cr_plate_0012.step",
    "synthetic-step/cr_plate_0014.step",
    "synthetic-step/cr_shaft_0000.step",
    "synthetic-step/cr_shaft_0002.step",
    "synthetic-step/cr_spline_block_0020.step",
    "synthetic-step/cr_spline_block_0022.step",
    "synthetic-step/cr_washer_0006.step",
    "synthetic-step/cr_washer_0008.step",
    "thread_crest_band.step",
    "tiny_knot_span_block.step",
    "tiny_rounds_coarse_tolerance.step",
    "torus_ring_flat_one_loop.step",
    "tube_fitted_edge_seam_vertex.step",
    "tube_patch_shorter_than_its_face.step",
    "washer.step",
];

/// The text of each of [`FILES`].
///
/// # Errors
///
/// The file that cannot be read.
pub fn files() -> Result<Vec<String>, String> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../scx-step/tests/data");
    FILES
        .iter()
        .map(|name| {
            let path = dir.join(name);
            std::fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))
        })
        .collect()
}

/// A block with product data as scx writes it: no test file in the repository holds any. The
/// data covers what the reader tells apart (datums on a face and an edge, sizes, distances, an
/// angle, deviations and a fit, and tolerances with and without datums); its values mean nothing.
///
/// # Errors
///
/// What the block or its writing was refused for.
pub fn product_data() -> Result<String, String> {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&doc);
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .ok_or("no frame")?;
    let size = [40.0, 30.0, 10.0].map(Length::from_mm);
    let made = scx_make::block(&frame, size, &mut cx).map_err(|e| format!("{e:?}"))?;
    let block = made.body;
    let on = |item| On { body: 0, item };
    let faces: Vec<On> = block.faces().map(|f| on(Item::Face(f.id()))).collect();
    let edges: Vec<On> = block.edges().map(|e| on(Item::Edge(e.id()))).collect();
    let corners: Vec<On> = block.vertices().map(|v| on(Item::Vertex(v.id()))).collect();
    let of = |v: &[On], i: usize| v.get(i).copied().into_iter().collect::<Vec<On>>();
    let datum = |letters: &str, items| Datum {
        letters: letters.to_owned(),
        items,
    };
    let distance = |location, from, to| Measured::Distance { location, from, to };
    let dimension = |measured, value, limits, qualifier, datum: Option<&str>| Dimension {
        measured,
        value,
        limits,
        qualifier,
        datum: datum.map(str::to_owned),
    };
    let to = |letters: &str, material| {
        Compartment::from(DatumRef {
            letters: letters.to_owned(),
            material,
        })
    };
    let tolerance = |kind, zone, material, datums, items| Tolerance {
        kind,
        name: "F".to_owned(),
        value_mm: 0.1,
        zone,
        material,
        datums,
        items,
        lower: Vec::new(),
    };
    let pmi = Pmi {
        standard: Some(Standard::Asme2009),
        targets: Vec::new(),
        datums: vec![datum("A", of(&faces, 0)), datum("B", of(&edges, 0))],
        dimensions: vec![
            dimension(
                Measured::Size {
                    size: Size::Diameter,
                    items: of(&faces, 1),
                },
                10.0,
                None,
                None,
                Some("C"),
            ),
            dimension(
                distance(Location::Linear, of(&faces, 2), of(&faces, 3)),
                30.0,
                Some(Limits::Fit {
                    deviation: "h".to_owned(),
                    grade: "7".to_owned(),
                }),
                None,
                None,
            ),
            dimension(
                distance(Location::Linear, of(&edges, 1), of(&corners, 0)),
                10.0,
                Some(Limits::Deviations {
                    upper: 0.1,
                    lower: -0.05,
                }),
                None,
                None,
            ),
            dimension(
                Measured::Angle {
                    from: of(&faces, 0),
                    to: of(&faces, 2),
                },
                1.5,
                None,
                Some(Qualifier::Theoretical),
                None,
            ),
        ],
        tolerances: vec![
            tolerance(
                ToleranceKind::Flatness,
                Zone::Width,
                None,
                Vec::new(),
                of(&faces, 0),
            ),
            tolerance(
                ToleranceKind::Position,
                Zone::Diameter,
                Some(Material::Maximum),
                vec![to("A", None), to("B", Some(Material::Least))],
                of(&faces, 1),
            ),
        ],
    };
    let part = Part {
        name: "Part",
        part_number: "",
        revision: "",
        bodies: vec![Body::new("Block", &block)],
        children: Vec::new(),
        pmi,
    };
    let opts = WriteOptions::default().without_validation();
    let made = write(&[part], 0, &opts, &mut cx).map_err(|e| format!("{e:?}"))?;
    Ok(made.into_parts().0.text)
}

/// Every seed: [`files`] and [`product_data`].
///
/// # Errors
///
/// Theirs.
pub fn all() -> Result<Vec<String>, String> {
    let mut v = files()?;
    v.push(product_data()?);
    Ok(v)
}
