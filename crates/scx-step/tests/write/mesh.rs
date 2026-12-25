// Written for solidcorex. Apache-2.0.
//! Meshes written as tessellated solids and shells, alone and beside the bodies they are of,
//! and read back.

use std::collections::BTreeMap;

use scx_brep::FaceId;
use scx_mesh::mesh_mass;
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_step::tessellated::{Counted, GivenNormals, MAX_VERTICES, MeshKind, TessellatedMesh};
use scx_step::write::{Mesh, MeshCause, MeshFace};
use scx_step::{ImportWarning, ImportedMesh};
use scx_tess::{TessSpec, face_id, tessellate};

use super::*;

/// The mesh of `body` within `chord`, as body `at` of the first part.
fn mesh_of(body: &Brep, chord: f64, at: usize) -> Mesh {
    let spec = TessSpec::new(mm(chord), doc().resolution()).unwrap();
    let m = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let faces = m.face_of.into_iter().map(face_id);
    let triangles = faces.zip(m.triangles).zip(m.normals);
    Mesh::of_body(
        "mesh",
        0,
        at,
        m.positions,
        triangles.map(|((f, t), n)| (f, t, n)),
    )
}

/// One part `P` of `bodies` with `meshes`: what the write says, the file and what it reads as.
fn with(bodies: &[Body<'_>], meshes: Vec<Mesh>) -> (Written, Exchange, Import) {
    let opts = WriteOptions::default().with_meshes(meshes);
    let w = run(|cx| write_bodies("P", bodies, &opts, cx)).unwrap();
    let file = w.clone().into_parts().0;
    let (ex, imp) = read_back(&file.text);
    assert_eq!(ex, file.exchange, "parse(write(x)) == x");
    (w, ex, imp)
}

fn tessellation(m: &ImportedMesh) -> &TessellatedMesh {
    m.mesh.as_ref().unwrap()
}

/// The corners of each triangle, in order, and their normals.
fn drawn(m: &TessellatedMesh) -> Vec<([V; 3], [V; 3])> {
    m.triangles
        .iter()
        .zip(&m.normals)
        .map(|(t, n)| {
            let at = t.map(|i| m.positions[i as usize].to_array());
            (at, n.map(|n| n.to_array()))
        })
        .collect()
}

fn volume(m: &TessellatedMesh) -> f64 {
    mesh_mass(&m.positions, &m.triangles)
        .unwrap()
        .signed_volume()
}

/// The box 1 x 2 x 3 of six faces of two triangles, with no body and no normals.
fn plain_box() -> Mesh {
    let p = |x, y, z| Point3::new(x, y, z);
    let corners = vec![
        p(0., 0., 0.),
        p(1., 0., 0.),
        p(1., 2., 0.),
        p(0., 2., 0.),
        p(0., 0., 3.),
        p(1., 0., 3.),
        p(1., 2., 3.),
        p(0., 2., 3.),
    ];
    let sides = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let faces = sides.map(|[a, b, c, d]| MeshFace::new(vec![[a, b, c], [a, c, d]]));
    Mesh::new("Box", corners, faces.to_vec())
}

#[test]
fn no_mesh_is_written_unless_asked_for() {
    let unit = block([0.0; 3], [1.0; 3]);
    let w = written(&unit, "B");
    assert!(w.meshes.is_empty());
    let text = w.into_parts().0.text;
    assert!(!text.contains("TESSELLATED") && !text.contains("COORDINATES_LIST"));
}

#[test]
fn a_mesh_beside_its_body_is_tied_to_it_and_reads_back_to_the_bit() {
    // A rod of radius 5 and length 10: its wall has a normal at every corner, its ends one each.
    let rod = scx_make::cylinder(
        &at([0.0; 3]),
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let mesh = mesh_of(&rod, 0.05, 0);
    let (w, ex, imp) = with(&[Body::new("Rod", &rod)], vec![mesh.clone()]);
    let [(0, item)] = w.meshes[..] else {
        panic!("{:?}", w.meshes);
    };

    // The exact body is there as without the mesh, and both are placed once.
    let tree = &imp.read.products;
    assert_eq!((imp.built.len(), imp.meshes.len()), (1, 1));
    assert_eq!((tree.placed.len(), tree.meshes.len()), (1, 1));
    assert!(tree.shapes.iter().all(|s| !s.alternative));

    // The solid is tied to the solid, and each face to the face it is a mesh of.
    let got = &imp.meshes[0];
    assert_eq!((got.entity, &got.kind), (item, &MeshKind::Solid));
    assert_eq!(got.name, "mesh");
    assert_eq!(got.link, Some(solids(&ex)[0]));
    let m = tessellation(got);
    let written: BTreeMap<FaceId, u64> = w.faces[0][0].iter().copied().collect();
    let links: Vec<_> = m.faces.iter().map(|f| f.link).collect();
    let want: Vec<_> = mesh
        .faces
        .iter()
        .map(|f| Some(written[&f.face.unwrap()]))
        .collect();
    assert_eq!(links, want);
    let mut given: Vec<_> = m.faces.iter().map(|f| f.given).collect();
    given.sort_by_key(|g| *g == GivenNormals::Each);
    assert_eq!(
        given,
        [GivenNormals::One, GivenNormals::One, GivenNormals::Each]
    );

    // Every corner and normal as given, and a closed mesh a little inside 250 pi.
    let triangles = mesh
        .faces
        .iter()
        .flat_map(|f| f.triangles.iter().zip(&f.normals));
    let want: Vec<_> = triangles
        .map(|(t, n)| {
            let at = t.map(|i| mesh.positions[i as usize].to_array());
            (at, n.map(|n| n.to_array()))
        })
        .collect();
    let read = drawn(m);
    assert_eq!(read.len(), want.len());
    for (g, w) in read.iter().zip(&want) {
        assert_eq!(g.0, w.0);
        for (g, w) in g.1.iter().flatten().zip(w.1.iter().flatten()) {
            assert!((g - w).abs() <= 1e-15, "{g} {w}");
        }
    }
    assert_eq!(m.closed, Ok(()));
    let (v, full) = (volume(m), 250.0 * PI);
    assert!(v < full && v > 0.97 * full, "{v}");
}

#[test]
fn a_colour_of_the_body_is_reached_through_the_link() {
    let unit = block([0.0; 3], [1.0; 3]);
    let red = Colour::opaque([1.0, 0.0, 0.0]).unwrap();
    let body = Body {
        colour: Some(&red),
        ..Body::new("B", &unit)
    };
    let (_, _, imp) = with(&[body], vec![mesh_of(&unit, 0.1, 0)]);
    let style = imp.meshes[0].style.as_ref().unwrap();
    assert_eq!(style.colour, [1.0, 0.0, 0.0]);
}

#[test]
fn a_colour_of_the_body_that_the_link_does_not_have_is_the_mesh_s() {
    let sheet = scx_make::sheet(
        &[rectangle(0.0, 0.0, 2.0, 1.0)],
        &at([0.0; 3]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let unit = block([0.0; 3], [1.0; 3]);
    let [red, blue] = [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]].map(|c| Colour::opaque(c).unwrap());
    let coloured = |body| Body {
        colour: Some(&red),
        ..Body::new("B", body)
    };
    // The sheet's colour is on its surface model and the mesh is tied to the shell; the open mesh
    // of the solid is tied to nothing.
    let of_sheet = mesh_of(&sheet, 0.1, 0);
    let mut open = mesh_of(&unit, 0.1, 1);
    open.faces.pop();
    let mut own = of_sheet.clone();
    own.colour = Some(blue);
    let (_, _, imp) = with(
        &[coloured(&sheet), coloured(&unit)],
        vec![of_sheet, open, own],
    );
    let of = |m: &ImportedMesh| m.style.as_ref().map(|s| s.colour);
    let got: Vec<_> = imp.meshes.iter().map(of).collect();
    assert_eq!(
        got,
        [Some(red.rgb()), Some(red.rgb()), Some([0.0, 0.0, 1.0])]
    );
}

#[test]
fn a_mesh_of_a_face_of_two_regions_has_the_colour_of_that_face() {
    // Two unit blocks that share the wall x = 1: a solid each in the file, and the wall in both.
    let [a, b] = [0.0, 1.0].map(|x| block([x, 0.0, 0.0], [1.0; 3]));
    let both = run(|cx| scx_boolean::merge(&[&a, &b], cx)?.cells(cx)).unwrap();
    let both = both.done.body;
    let written = &written(&both, "B").faces[0][0];
    let times = |f: FaceId| written.iter().filter(|x| x.0 == f).count();
    let twice: Vec<FaceId> = both
        .faces()
        .map(|f| f.id())
        .filter(|&f| times(f) == 2)
        .collect();
    let [wall] = twice[..] else {
        panic!("{written:?}");
    };
    let red = Colour::opaque([1.0, 0.0, 0.0]).unwrap();
    let body = Body {
        faces: &[(wall, red.clone())],
        ..Body::new("B", &both)
    };
    let p = |y, z| Point3::new(1.0, y, z);
    let mut mesh = Mesh::new(
        "wall",
        vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)],
        vec![MeshFace::new(vec![[0, 1, 2], [0, 2, 3]])],
    );
    mesh.body = Some(0);
    mesh.faces[0].face = Some(wall);
    let (_, ex, imp) = with(&[body], vec![mesh]);
    assert_eq!(solids(&ex).len(), 2);
    let face = &tessellation(&imp.meshes[0]).faces[0];
    let style = face.style.as_ref().map(|s| s.colour);
    assert_eq!(style, Some(red.rgb()));
}

#[test]
fn a_part_of_a_mesh_alone_is_placed_in_its_assembly() {
    let parts = [
        Part {
            name: "Pair",
            children: [0.0, 9.0]
                .map(|x| Child {
                    part: 1,
                    placement: at([x, 0.0, 0.0]),
                    name: "",
                })
                .to_vec(),
            ..Part::default()
        },
        Part {
            name: "Block",
            ..Part::default()
        },
    ];
    let mut mesh = plain_box();
    mesh.part = 1;
    let opts = WriteOptions::default().with_meshes([mesh]);
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let (_, imp) = read_back(&w.into_parts().0.text);
    assert!(imp.built.is_empty());
    let said = &imp.read.report.warnings;
    assert!(said.contains(&ImportWarning::OnlyMeshes { meshes: 1 }));
    let got = &imp.meshes[0];
    assert_eq!((got.name.as_str(), &got.kind), ("Box", &MeshKind::Solid));
    assert_eq!(got.link, None);
    let m = tessellation(got);
    assert_eq!(
        (m.faces.len(), m.triangles.len(), m.positions.len()),
        (6, 12, 8)
    );
    assert!(m.faces.iter().all(|f| f.given == GivenNormals::None));
    close(volume(m), 6.0, 1e-12);
    let tree = &imp.read.products;
    let at: Vec<f64> = tree
        .meshes
        .iter()
        .map(|p| {
            p.world
                .placed()
                .unwrap()
                .apply(Point3::new(0.0, 0.0, 0.0))
                .x
        })
        .collect();
    assert_eq!(at, [0.0, 9.0]);
}

#[test]
fn a_mesh_that_does_not_close_is_a_shell() {
    // A box without its lid, of no body and of a body that is whole.
    let unit = block([0.0; 3], [1.0, 2.0, 3.0]);
    let mut open = plain_box();
    open.faces.pop();
    let mut of_body = mesh_of(&unit, 0.1, 0);
    of_body.faces.pop();
    let (_, _, imp) = with(&[Body::new("B", &unit)], vec![open, of_body]);
    assert_eq!(imp.meshes.len(), 2);
    for got in &imp.meshes {
        assert_eq!((&got.kind, got.link), (&MeshKind::Shell, None));
        assert_eq!(tessellation(got).faces.len(), 5);
    }
    // The faces are those of the body all the same.
    let faces = |m: &ImportedMesh| {
        tessellation(m)
            .faces
            .iter()
            .filter(|f| f.link.is_some())
            .count()
    };
    assert_eq!((faces(&imp.meshes[0]), faces(&imp.meshes[1])), (0, 5));
}

#[test]
fn the_mesh_of_a_sheet_is_tied_to_its_shell() {
    let sheet = scx_make::sheet(
        &[rectangle(0.0, 0.0, 2.0, 1.0)],
        &at([0.0; 3]),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let (_, ex, imp) = with(&[Body::new("S", &sheet)], vec![mesh_of(&sheet, 0.1, 0)]);
    let got = &imp.meshes[0];
    assert_eq!(got.kind, MeshKind::Shell);
    assert_eq!(get(&ex, got.link.unwrap()).name(), "OPEN_SHELL");
    let m = tessellation(got);
    assert_eq!(get(&ex, m.faces[0].link.unwrap()).name(), "ADVANCED_FACE");
}

#[test]
fn a_mesh_read_from_a_file_is_written_as_it_was() {
    let mut mesh = plain_box();
    mesh.colour = Some(Colour::new([0.2, 0.4, 0.6], 0.5, "steel").unwrap());
    mesh.layer = "Meshes".into();
    mesh.faces[1].name = "top".into();
    mesh.faces[1].colour = Some(Colour::opaque([1.0, 0.0, 0.0]).unwrap());
    let up = Vec3::new(0.0, 0.6, 0.8);
    mesh.faces[1].normals = vec![[Vec3::Z, up, Vec3::Z]; 2];
    let (_, _, first) = with(&[], vec![mesh]);
    let again = Mesh::of_import(&first.meshes[0], 0).unwrap();
    let (_, _, second) = with(&[], vec![again]);
    for imp in [&first, &second] {
        let got = &imp.meshes[0];
        let style = got.style.as_ref().unwrap();
        assert_eq!((style.colour, style.opacity), ([0.2, 0.4, 0.6], Some(0.5)));
        assert_eq!(style.name.as_deref(), Some("steel"));
        assert_eq!(
            got.layers.iter().map(|l| &**l).collect::<Vec<_>>(),
            ["Meshes"]
        );
        let top = &tessellation(got).faces[1];
        assert_eq!((&*top.name, top.given), ("top", GivenNormals::Each));
        assert_eq!(top.style.as_ref().unwrap().colour, [1.0, 0.0, 0.0]);
    }
    let (a, b) = (
        tessellation(&first.meshes[0]),
        tessellation(&second.meshes[0]),
    );
    assert_eq!(drawn(a), drawn(b));
    assert_eq!(a.closed, Ok(()));
    // One that did not read, or has no triangles, is no mesh to write.
    let mut none = first.meshes[0].clone();
    none.mesh = Err(scx_step::tessellated::TessellatedError::Cancelled { entity: 1 });
    assert_eq!(Mesh::of_import(&none, 0), None);
}

#[test]
fn a_normal_of_no_length_is_written_as_the_first_of_its_face() {
    let mut mesh = plain_box();
    mesh.faces[0].normals = vec![
        [Vec3::ZERO, Vec3::new(0.0, 0.0, -2.0), Vec3::ZERO],
        [Vec3::new(f64::NAN, 0.0, 0.0), Vec3::ZERO, Vec3::ZERO],
    ];
    mesh.faces[1].normals = vec![[Vec3::ZERO; 3]; 2];
    let (_, _, imp) = with(&[], vec![mesh]);
    let m = tessellation(&imp.meshes[0]);
    let down = [0.0, 0.0, -1.0];
    assert_eq!(m.faces[0].given, GivenNormals::One);
    assert!(drawn(m)[..2].iter().all(|t| t.1 == [down; 3]));
    assert_eq!(m.faces[1].given, GivenNormals::None);
}

#[test]
fn a_mesh_that_cannot_be_written_refuses_the_file() {
    let unit = block([0.0; 3], [1.0; 3]);
    let refused = |mesh: Mesh| {
        // After one that writes: the error names the second.
        let opts = WriteOptions::default().with_meshes([plain_box(), mesh]);
        let e = run(|cx| write_bodies("P", &[Body::new("B", &unit)], &opts, cx)).unwrap_err();
        let WriteError::Mesh { mesh: 1, cause } = e else {
            panic!("{e:?}");
        };
        cause
    };
    let changed = |f: &dyn Fn(&mut Mesh)| {
        let mut m = plain_box();
        f(&mut m);
        refused(m)
    };
    assert_eq!(changed(&|m| m.part = 1), MeshCause::NotAPart);
    assert_eq!(changed(&|m| m.body = Some(1)), MeshCause::NotItsBody);
    assert_eq!(changed(&|m| m.faces.clear()), MeshCause::Empty);
    assert_eq!(changed(&|m| m.faces[2].triangles.clear()), MeshCause::Empty);
    assert_eq!(
        changed(&|m| m.faces[2].triangles[0][1] = 8),
        MeshCause::Index
    );
    assert_eq!(
        changed(&|m| m.positions[3].y = f64::NAN),
        MeshCause::Coordinate
    );
    assert_eq!(changed(&|m| m.positions[3].y = -1e9), MeshCause::Coordinate);
    let normals = vec![[Vec3::Z; 3]];
    assert_eq!(
        changed(&|m| m.faces[0].normals.clone_from(&normals)),
        MeshCause::NormalCount
    );
    // A face of the body, in a mesh of no body; and one of another body.
    let face = unit.faces().next().unwrap().id();
    let at = scx_brep::Entity::Face(face);
    assert_eq!(
        changed(&|m| m.faces[0].face = Some(face)),
        MeshCause::NotItsFace { at }
    );
    let many = changed(&|m| {
        m.positions
            .resize(MAX_VERTICES - 7, Point3::new(0.0, 0.0, 0.0))
    });
    assert_eq!(many, MeshCause::TooMany(Counted::Points));
    assert_eq!(many.kind(), ErrorKind::Exhausted);
}

#[test]
fn a_face_of_more_points_with_a_normal_than_a_file_may_have_refuses_the_file() {
    // Each corner has a normal of its own, so three triangles of the same points have nine.
    let planned = |triangles: usize| {
        let mut mesh = plain_box();
        mesh.faces.truncate(1);
        mesh.faces[0].triangles = vec![[0, 1, 2]; triangles];
        let normal = |i: usize| Vec3::new(1.0, i as f64, 0.0);
        let corners = |t: usize| [3 * t, 3 * t + 1, 3 * t + 2].map(normal);
        mesh.faces[0].normals = (0..triangles).map(corners).collect();
        let part = Part {
            name: "P",
            ..Part::default()
        };
        let opts = WriteOptions::default().with_meshes([mesh]);
        run(|cx| scx_step::write::plan(&[part], 0, &opts, cx)).map(|_| ())
    };
    assert_eq!(planned(MAX_VERTICES / 3), Ok(()));
    let cause = MeshCause::TooMany(Counted::Points);
    let refused = Err(WriteError::Mesh { mesh: 0, cause });
    assert_eq!(planned(MAX_VERTICES / 3 + 1), refused);
}

#[test]
fn a_mesh_of_a_part_the_root_does_not_reach_is_left_out_with_it() {
    let unit = block([0.0; 3], [1.0; 3]);
    let parts = [
        Part {
            name: "P",
            bodies: vec![Body::new("B", &unit)],
            ..Part::default()
        },
        Part::default(),
    ];
    let mut mesh = plain_box();
    mesh.part = 1;
    // Nor is one looked at that could not be written.
    let mut empty = mesh.clone();
    empty.faces.clear();
    let opts = WriteOptions::default().with_meshes([mesh.clone(), empty]);
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    assert!(w.meshes.is_empty());
    assert!(!w.into_parts().0.text.contains("TESSELLATED"));
    // It takes nothing of the points the file may have.
    let mut large = plain_box();
    large.positions.resize(MAX_VERTICES, Point3::ORIGIN);
    let opts = WriteOptions::default().with_meshes([mesh, large]);
    run(|cx| scx_step::write::plan(&parts, 0, &opts, cx)).unwrap();
    // Of such a part alone there is nothing to write.
    let e = run(|cx| write(&parts[1..], 0, &WriteOptions::default(), cx)).unwrap_err();
    assert_eq!(e, WriteError::Nothing);
}
