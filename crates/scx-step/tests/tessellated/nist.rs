// Written for solidcorex. Apache-2.0.
//! The one NIST PMI file with tessellated geometry (a US Government work, fetched by
//! `cargo xtask corpus fetch nist-pmi`, never committed): its solid and its shell, against the
//! numbers an independent script reads from the file.

use scx_step::tessellated::MeshKind;

use crate::fixture::{area, near, read_file, volume, whole};

/// Without `SCX_CORPUS_CACHE` (or the file) the test says so and passes. A file that is there and
/// cannot be read fails it.
#[test]
fn the_nist_part_reads_as_a_closed_mesh_of_its_faces() {
    let Some(dir) = std::env::var_os("SCX_CORPUS_CACHE").map(std::path::PathBuf::from) else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST file is not read");
        return;
    };
    let path = dir.join("nist-pmi/NIST-PMI-STEP-Files/nist_ftc_08_asme1_ap242-e1-tg.stp");
    let text = match std::fs::read(&path) {
        Ok(text) => text,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            eprintln!("no {}: not read", path.display());
            return;
        }
        Err(e) => panic!("{}: {e}", path.display()),
    };
    let got = read_file(&String::from_utf8_lossy(&text));
    let find = |id| got.meshes.iter().find(|m| m.entity == id).unwrap();

    let solid = find(11_436);
    assert_eq!(solid.kind, MeshKind::Solid);
    let m = solid.mesh.as_ref().unwrap();
    whole(m);
    assert_eq!((m.faces.len(), m.triangles.len()), (272, 3_388));
    assert_eq!(m.closed, Ok(()));
    near(volume(m), 503_280.820, 5e-4);
    near(area(m), 191_437.912, 5e-4);
    // Every face names its exact surface and has the part's colour.
    assert!(
        m.faces
            .iter()
            .all(|f| f.link.is_some() && f.style.is_some())
    );

    let shell = find(25_216);
    assert_eq!(shell.kind, MeshKind::Shell);
    let m = shell.mesh.as_ref().unwrap();
    assert_eq!((m.faces.len(), m.triangles.len()), (1, 2));
    assert!(m.closed.is_err());
    near(area(m), 3_406.445, 5e-4);

    // The solid is the part's shape, where the part is; the shell is no part's shape.
    let tree = &got.read.products;
    let placed: Vec<_> = tree.placements_of_mesh(11_436).collect();
    assert_eq!(placed.len(), 1);
    let world = placed[0].world.placed().unwrap();
    assert_eq!(*world, scx_num::math::Affine::IDENTITY);
    assert_eq!(tree.placements_of_mesh(25_216).count(), 0);
}
