// Written for solidcorex. Apache-2.0.
//! PF5078: a closed display mesh's volume, centre and inertia against closed forms, and a mesh
//! that is another placed. The tests of SolidCraft's `cad_geom::{mass, placed_copy}`, and the
//! inputs they get wrong (docs/12 `closed-mesh-negative-zero-reads-open`,
//! `placed-copy-tolerance-of-the-unscaled-mesh`).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::disallowed_methods,
    clippy::indexing_slicing
)]

use scx_mass::Sym3;
use scx_mesh::{DrawnMesh, MeshError, MeshMass, MeshRefusal, is_placed_copy, mesh_mass};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

const BLOCK: [[u32; 3]; 12] = [
    [0, 2, 1],
    [1, 2, 3],
    [4, 5, 6],
    [5, 7, 6],
    [0, 1, 4],
    [1, 5, 4],
    [2, 6, 3],
    [3, 6, 7],
    [0, 4, 2],
    [2, 4, 6],
    [1, 3, 5],
    [3, 7, 5],
];

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The corners of the block of `size` from `at`, for [`BLOCK`].
fn corners(at: Point3, size: Vec3) -> Vec<Point3> {
    (0..8)
        .map(|i| {
            let on = |bit: i32| f64::from((i >> bit) & 1);
            at + Vec3::new(on(0) * size.x, on(1) * size.y, on(2) * size.z)
        })
        .collect()
}

/// Every triangle with corners of its own.
fn unwelded(points: &[Point3], triangles: &[[u32; 3]]) -> (Vec<Point3>, Vec<[u32; 3]>) {
    let at = triangles.iter().flatten().map(|&i| points[i as usize]);
    let own = (0..triangles.len() as u32).map(|t| [3 * t, 3 * t + 1, 3 * t + 2]);
    (at.collect(), own.collect())
}

fn turned_over(triangles: &[[u32; 3]]) -> Vec<[u32; 3]> {
    triangles.iter().map(|&[a, b, c]| [a, c, b]).collect()
}

/// The block's volume, centre and inertia, `V (b^2 + c^2) / 12` on the diagonal.
fn is_block(m: &MeshMass, at: Point3, size: Vec3, tol: f64) {
    let (a, b, c) = (size.x, size.y, size.z);
    let v = a * b * c;
    let rel = |got: f64, want: f64| assert!((got - want).abs() <= tol * want, "{got} for {want}");
    rel(m.mass.volume, v);
    rel(m.mass.area, 2.0 * (a * b + b * c + c * a));
    let centre = m.centre().unwrap();
    let far = centre.distance(at + size / 2.0);
    let coordinate = at.max_dimension() * f64::EPSILON * 2.0;
    assert!(
        far <= tol * size.max_dimension() + coordinate,
        "{centre:?} off by {far}"
    );
    let i: Sym3 = m.inertia().unwrap();
    rel(i.xx, v * (b * b + c * c) / 12.0);
    rel(i.yy, v * (c * c + a * a) / 12.0);
    rel(i.zz, v * (a * a + b * b) / 12.0);
    for off in [i.yz, i.zx, i.xy] {
        assert!(off.abs() <= tol * v * (a * a + b * b + c * c), "{off}");
    }
    // The bounds hold, and are small.
    assert!((m.mass.volume - v).abs() <= m.mass.error.volume + v * 1e-15);
    assert!(m.mass.error.volume <= 1e-13 * v, "{}", m.mass.error.volume);
    assert!(m.mass.error.area <= 1e-13 * m.mass.area);
}

#[test]
fn a_block_has_its_volume_centre_and_inertia() {
    let (at, size) = (p(1.0, 2.0, 3.0), Vec3::new(1.0, 1.0, 1.0));
    let m = mesh_mass(&corners(at, size), &BLOCK).unwrap();
    assert!(!m.inside_out);
    assert_eq!(m.signed_volume(), 1.0);
    is_block(&m, at, size, 1e-14);
    // At any size: SolidCraft's has no mass for a volume of 1e-12 or less.
    for scale in [1e-6, 1.0, 1e5] {
        let size = Vec3::new(2.0, 3.0, 7.0) * scale;
        let m = mesh_mass(&corners(Point3::ORIGIN, size), &BLOCK).unwrap();
        is_block(&m, Point3::ORIGIN, size, 1e-13);
    }
}

/// A block a million out, each triangle with corners of its own: closed by position. Turned
/// inside out, the volume is negative and the rest the same.
#[test]
fn a_far_unwelded_block_measures_as_at_the_origin() {
    let (at, size) = (p(1e6, -2e6, 3e6), Vec3::new(1.0, 2.0, 4.0));
    let (points, triangles) = unwelded(&corners(at, size), &BLOCK);
    let m = mesh_mass(&points, &triangles).unwrap();
    is_block(&m, at, size, 1e-14);
    let over = mesh_mass(&points, &turned_over(&triangles)).unwrap();
    assert!(over.inside_out);
    assert_eq!(over.signed_volume(), -m.signed_volume());
    is_block(&over, at, size, 1e-14);
}

/// A corner at -0 is the corner at 0. SolidCraft's keys a coordinate by its bits, reads the mesh
/// as open and measures it from the origin.
#[test]
fn a_corner_at_minus_zero_is_the_corner_at_zero() {
    let size = Vec3::new(1.0, 2.0, 4.0);
    let (mut points, triangles) = unwelded(&corners(Point3::ORIGIN, size), &BLOCK);
    for q in points.iter_mut().step_by(2) {
        *q = q.map(|x| if x == 0.0 { -0.0 } else { x });
    }
    is_block(
        &mesh_mass(&points, &triangles).unwrap(),
        Point3::ORIGIN,
        size,
        1e-14,
    );
}

/// A tetrahedron with three edges of 1 along the axes, whose moments are not symmetric:
/// `∫ x² = 1/60`, `∫ x y = 1/120`, centre a quarter along each.
#[test]
fn a_corner_tetrahedron_has_its_products_of_inertia() {
    let points = [
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0),
        p(0.0, 0.0, 1.0),
    ];
    let m = mesh_mass(&points, &[[1, 2, 3], [0, 2, 1], [0, 1, 3], [0, 3, 2]]).unwrap();
    let near = |a: f64, b: f64| assert!((a - b).abs() < 1e-16, "{a} for {b}");
    near(m.mass.volume, 1.0 / 6.0);
    assert!(m.centre().unwrap().distance(p(0.25, 0.25, 0.25)) < 1e-15);
    let i = m.inertia().unwrap();
    let square = 1.0 / 60.0 - 1.0 / 96.0;
    for d in [i.xx, i.yy, i.zz] {
        near(d, 2.0 * square);
    }
    for off in [i.yz, i.zx, i.xy] {
        near(off, 1.0 / 96.0 - 1.0 / 120.0);
    }
    // The three legs' faces, and the face across them of sides sqrt 2.
    assert!((m.mass.area - (1.5 + 3.0_f64.sqrt() / 2.0)).abs() < 1e-15);
}

/// Two blocks that touch along an edge, welded: four triangles meet there. SolidCraft's mass has
/// none for it.
#[test]
fn two_blocks_that_touch_along_an_edge_are_closed() {
    let size = Vec3::new(1.0, 1.0, 1.0);
    let mut points = corners(Point3::ORIGIN, size);
    points.extend(corners(p(1.0, 1.0, 0.0), size));
    // The second block's corners 0 and 4 are the first's 3 and 7.
    let second = |i: u32| match i {
        0 => 3,
        4 => 7,
        i => i + 8,
    };
    let mut triangles = BLOCK.to_vec();
    triangles.extend(BLOCK.map(|t| t.map(second)));
    let m = mesh_mass(&points, &triangles).unwrap();
    assert!((m.mass.volume - 2.0).abs() < 1e-14);
    assert!(m.centre().unwrap().distance(p(1.0, 1.0, 0.5)) < 1e-14);
}

#[test]
fn a_closed_mesh_with_no_volume_has_no_centre() {
    // A triangle and its back; the same leaning, so the corners are rounded.
    let flat = [p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0)];
    let leaning = flat.map(|q| {
        p(
            0.1 + q.x * 0.7,
            0.2 + q.y * 0.3,
            0.3 + q.x * 0.1 + q.y * 0.9,
        )
    });
    for points in [flat, leaning] {
        let m = mesh_mass(&points, &[[0, 1, 2], [0, 2, 1]]).unwrap();
        assert!(m.mass.volume <= m.mass.error.volume);
        assert_eq!((m.centre(), m.inertia()), (None, None));
        assert!(m.mass.area > 0.5);
    }
    // A flat quadrilateral cut one way in front and the other behind: four faces of no volume.
    let mut points = leaning.to_vec();
    points.push(leaning[1] + (leaning[2] - leaning[0]));
    let m = mesh_mass(&points, &[[0, 1, 3], [0, 3, 2], [0, 2, 1], [1, 2, 3]]).unwrap();
    assert_eq!(m.centre(), None, "{m:?}");
}

#[test]
fn an_open_or_broken_mesh_is_refused() {
    let points = corners(p(1.0, 2.0, 3.0), Vec3::new(1.0, 1.0, 1.0));
    let why = |points: &[Point3], triangles: &[[u32; 3]]| match mesh_mass(points, triangles) {
        Err(MeshError::Refused(why)) => why,
        other => panic!("{other:?}"),
    };
    assert_eq!(why(&points, &[]), MeshRefusal::Empty);
    // Without its first triangle, 0 2 1, the block's first open edge is from 0 to 2 to 1's place.
    let MeshRefusal::OpenEdge { a, b } = why(&points, &BLOCK[1..]) else {
        panic!("not open")
    };
    let gap = [a.index(), b.index()];
    assert!([[1, 2], [2, 0], [0, 1]].contains(&gap), "{gap:?}");
    let doubled = [BLOCK[0], BLOCK[0]];
    assert!(matches!(
        why(&points, &doubled),
        MeshRefusal::OpenEdge { .. }
    ));
    let mut past = BLOCK;
    past[4] = [0, 1, 99];
    let MeshRefusal::IndexOutOfRange { at } = why(&points, &past) else {
        panic!("in range")
    };
    assert_eq!((at.triangle.index(), at.corner), (4, 2));
    for bad in [f64::NAN, f64::INFINITY] {
        let mut broken = points.clone();
        broken[7].y = bad;
        assert!(matches!(
            why(&broken, &BLOCK),
            MeshRefusal::NotFinite { .. }
        ));
        // A corner no triangle names is not looked at.
        let mut spare = points.clone();
        spare.push(p(bad, 0.0, 0.0));
        assert!(mesh_mass(&spare, &BLOCK).is_ok());
    }
    for huge in [1e80, 1e200] {
        let points = corners(Point3::ORIGIN, Vec3::new(huge, huge, huge));
        assert_eq!(why(&points, &BLOCK), MeshRefusal::MassOverflow);
    }
}

/// Cubes from 1e-58 to 1e61 across have every figure, one of 1e-50 far from the origin of its
/// own size too. One of 1e-90 has a volume and an area that are numbers, 1e-270 and 6e-180, but a
/// centre and an inertia that cannot be told: it is refused, not measured as nothing.
#[test]
fn a_cube_too_small_to_weigh_is_refused_and_no_other() {
    let cube = |side: f64, at: Point3| corners(at, Vec3::new(side, side, side));
    for (side, at) in [
        (1e-58, 0.0),
        (1e-50, 0.0),
        (1e-50, 3e-49),
        (1e-3, 0.0),
        (1e-3, 7.0),
        (1e61, 0.0),
    ] {
        let at = p(at, at, at);
        let m = mesh_mass(&cube(side, at), &BLOCK).unwrap();
        // The corners themselves are rounded where the cube lies off the origin.
        let tol = 1e-13 + 8.0 * f64::EPSILON * at.max_dimension() / side;
        let near = |got: f64, want: f64| {
            assert!((got - want).abs() <= tol * want, "{got} for {want}");
        };
        near(m.mass.volume, side * side * side);
        near(m.mass.area, 6.0 * side * side);
        let i = m.inertia().unwrap();
        for d in [i.xx, i.yy, i.zz] {
            near(d, side * side * side * side * side / 6.0);
        }
        let middle = at + Vec3::new(side, side, side) * 0.5;
        assert!(m.centre().unwrap().distance(middle) <= 4.0 * tol * side);
        assert!(m.mass.error.volume > 0.0 && m.mass.error.volume < 1e-13 * m.mass.volume);
        assert!(m.mass.error.area > 0.0 && m.mass.error.area < 1e-13 * m.mass.area);
    }
    for side in [1e-90, 1e-120, 1e-300] {
        for at in [Point3::ORIGIN, p(side, side, side)] {
            assert_eq!(
                mesh_mass(&cube(side, at), &BLOCK),
                Err(MeshError::Refused(MeshRefusal::MassUnderflow))
            );
        }
    }
}

/// A needle 1 long and 1e-170 thick: its sides' areas are numbers, though their squares are not,
/// and its volume, 1e-340, is not one. The error of each says so.
#[test]
fn a_needle_s_area_is_not_lost_with_its_square() {
    let thick = 1e-170;
    let points = corners(Point3::ORIGIN, Vec3::new(1.0, thick, thick));
    let m = mesh_mass(&points, &BLOCK).unwrap();
    assert!((m.mass.area - 4.0 * thick).abs() <= m.mass.error.area);
    assert!(m.mass.error.area < 2e-13 * m.mass.area);
    assert!(m.mass.volume <= m.mass.error.volume);
    assert!(m.mass.error.volume > 0.0);
    assert_eq!((m.centre(), m.inertia()), (None, None));
}

/// Blocks whose volume is a number and whose moments are not all: each was measured, with its
/// centre at a corner or with no inertia about its length. A block as thin whose moments are
/// numbers has them all.
#[test]
fn a_block_too_thin_for_its_moments_is_refused() {
    let two = |e: i32| 2.0_f64.powi(e);
    for (x, y, z) in [
        // The first moments pass 2^-1161.
        (-160, -420, -420),
        // The one along the length is a number, 2^-941; the one across, 2^-1201, is not.
        (-160, -200, -420),
        // Every figure is a number, but the thickness squared is lost beside the length.
        (200, -200, -200),
        // Only the second moment across is lost.
        (0, 0, -400),
    ] {
        for axes in [[x, y, z], [z, x, y], [y, z, x]] {
            let [a, b, c] = axes.map(two);
            let size = Vec3::new(a, b, c);
            assert!(a * b * c >= two(-1000));
            for triangles in [BLOCK.to_vec(), turned_over(&BLOCK)] {
                assert_eq!(
                    mesh_mass(&corners(Point3::ORIGIN, size), &triangles),
                    Err(MeshError::Refused(MeshRefusal::MassUnderflow)),
                    "{axes:?}"
                );
            }
        }
    }
    for (x, y, z) in [
        (-160, -180, -190),
        (0, -200, -200),
        (100, -100, -100),
        (0, 0, -300),
    ] {
        let size = Vec3::new(two(x), two(y), two(z));
        let m = mesh_mass(&corners(Point3::ORIGIN, size), &BLOCK).unwrap();
        is_block(&m, Point3::ORIGIN, size, 1e-13);
        // Along each side by itself, not only to the length.
        let centre = m.centre().unwrap().to_array();
        for (got, side) in centre.into_iter().zip(size.to_array()) {
            assert!((got - side * 0.5).abs() <= 1e-13 * side, "{got} of {side}");
        }
    }
}

/// A quarter turn about Z, then a move by `by`.
fn turned_and_moved(by: [f64; 3]) -> Affine {
    Affine::from_axes(Vec3::Y, -Vec3::X, Vec3::Z, Point3::from_array(by))
}

const TRIANGLE: [[u32; 3]; 1] = [[0, 1, 2]];

fn drawn<'a>(positions: &'a [Point3], normals: &'a [Vec3]) -> DrawnMesh<'a> {
    DrawnMesh {
        positions,
        normals,
        triangles: &TRIANGLE,
    }
}

fn triangle(at: Point3) -> [Point3; 3] {
    [
        Vec3::ZERO,
        Vec3::new(10.0, 0.0, 0.0),
        Vec3::new(0.0, 20.0, 5.0),
    ]
    .map(|v| at + v)
}

#[test]
fn a_mesh_moved_by_the_placement_is_its_copy_far_from_the_origin_too() {
    for at in [Point3::ORIGIN, p(2.0e6, -3.0e6, 1.0e6)] {
        let of = triangle(at);
        let m = turned_and_moved([40.0, -7.0, 3.0]);
        let copy = of.map(|q| m.apply(q));
        let is = |by| is_placed_copy(&drawn(&of, &[]), &drawn(&copy, &[]), &turned_and_moved(by));
        assert!(is([40.0, -7.0, 3.0]), "{at:?}");
        // A hair past the tolerance of a 20 mm mesh, and the rounding of coordinates.
        assert!(!is([40.0 + 1e-4, -7.0, 3.0]), "{at:?}");
        assert!(is([40.0 + 1e-9, -7.0, 3.0]), "{at:?}");
    }
}

/// The tolerance is of the copy, where the two are compared: a mesh of 20000 shrunk to 20 is
/// held to 2e-5, not to 2e-2.
#[test]
fn a_shrunk_copy_is_held_to_its_own_size() {
    let of = triangle(Point3::ORIGIN).map(|q| p(q.x * 1e3, q.y * 1e3, q.z * 1e3));
    let shrink = |by| {
        let k = 1e-3;
        Affine::from_axes(Vec3::X * k, Vec3::Y * k, Vec3::Z * k, p(by, 0.0, 0.0))
    };
    let copy = of.map(|q| shrink(0.0).apply(q));
    let is = |by| is_placed_copy(&drawn(&of, &[]), &drawn(&copy, &[]), &shrink(by));
    assert!(is(0.0) && is(1e-6));
    assert!(!is(1e-3));
}

#[test]
fn other_triangles_vertex_counts_and_bad_numbers_are_no_copy() {
    let of = triangle(Point3::ORIGIN);
    let mesh = drawn(&of, &[]);
    let same = Affine::IDENTITY;
    assert!(is_placed_copy(&mesh, &mesh, &same));
    let turned = DrawnMesh {
        triangles: &[[0, 2, 1]],
        ..mesh
    };
    assert!(!is_placed_copy(&mesh, &turned, &same));
    let longer = [of[0], of[1], of[2], p(1.0, 1.0, 1.0)];
    assert!(!is_placed_copy(&mesh, &drawn(&longer, &[]), &same));
    let none = DrawnMesh {
        positions: &[],
        normals: &[],
        triangles: &[],
    };
    assert!(!is_placed_copy(&none, &none, &same));
    for bad in [f64::NAN, f64::INFINITY] {
        let nowhere = Affine::translation(Vec3::new(bad, 0.0, 0.0));
        assert!(!is_placed_copy(&mesh, &mesh, &nowhere));
        // The last vertex too, which no other one hides.
        for k in 0..3 {
            let mut endless = of;
            endless[k].x = bad;
            let endless = drawn(&endless, &[]);
            assert!(!is_placed_copy(&endless, &endless, &same));
            assert!(!is_placed_copy(&mesh, &endless, &same));
            assert!(!is_placed_copy(&endless, &mesh, &same));
        }
        let normals = [Vec3::Z, Vec3::Z, Vec3::new(0.0, 0.0, bad)];
        let unlit = drawn(&of, &normals);
        assert!(!is_placed_copy(&unlit, &unlit, &same));
    }
}

#[test]
fn a_copy_is_shaded_as_its_own_mesh_is() {
    let of = triangle(p(5.0, 6.0, 7.0));
    let normals = [Vec3::Z, Vec3::X, Vec3::Y];
    let m = turned_and_moved([40.0, -7.0, 3.0]);
    // (x, y, z) turns to (-y, x, z): the normals turn with the mesh and do not move.
    let copy = of.map(|q| m.apply(q));
    let is = |shaded: &[Vec3]| is_placed_copy(&drawn(&of, &normals), &drawn(&copy, shaded), &m);
    assert!(is(&[Vec3::Z, Vec3::Y, -Vec3::X]));
    // The same vertices and triangles shaded another way are another mesh.
    assert!(!is(&[Vec3::Z, Vec3::new(0.0, 0.6, 0.8), -Vec3::X]));
    assert!(!is(&normals));
    assert!(!is(&[]));
}
