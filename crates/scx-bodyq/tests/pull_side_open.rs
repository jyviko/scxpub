// Written for solidcorex. Apache-2.0.
//! What `scx_bodyq::pull_side_facts` says of a net and a face it shares an edge with when it does
//! not list the two as tangent: nothing where an angle is proved, and the edge, with why, where it
//! could not be told.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::along_common;

use along_common::{
    between, plane_beside_a_tilt_in_the_middle, plane_into_bezier, plane_into_bezier_in, tangency,
};
use scx_bodyq::{
    Pull, PullFacts, Tangency, Unresolved, UnresolvedFace, nurbs_twin_of, pull_side_facts,
};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

/// The angle a net is held to.
const SMOOTH: f64 = 4.472_136e-4;

/// A profile that leaves the floor level.
const LEVEL: [[f64; 2]; 3] = [[0.0, 0.0], [1.0, 0.0], [2.0, 1.0]];

fn facts(b: &Brep) -> Vec<PullFacts> {
    let pull = Pull {
        origin: Point3::ORIGIN,
        direction: Vec3::Z,
        on_plane: 1e-9,
    };
    pull_side_facts(b, &pull, &mut Budget::new(200_000), &Stop::new()).unwrap()
}

/// The faces `face` is told to be tangent to, and what is open about it.
fn of(all: &[PullFacts], face: FaceId) -> (Vec<FaceId>, &[UnresolvedFace]) {
    let f = all.iter().find(|f| f.face == face).unwrap();
    assert!(f.tangent.iter().all(|t| t.shares_edge));
    (f.tangent.iter().map(|t| t.face).collect(), &f.unresolved)
}

fn other(b: &Brep, face: FaceId) -> FaceId {
    b.faces().find(|f| f.id() != face).unwrap().id()
}

/// A smooth edge whose pcurve is one line is tangent; the same line in 1100 pieces takes more
/// than an edge is given, and the pair is open at both faces, not cleared.
#[test]
fn a_smooth_edge_in_too_many_pieces_is_open_and_not_cleared() {
    let (b, _, net) = plane_into_bezier_in(&LEVEL, 1);
    let floor = other(&b, net);
    let all = facts(&b);
    assert_eq!(of(&all, net), (vec![floor], &[][..]));
    assert_eq!(of(&all, floor), (vec![net], &[][..]));

    let (b, edge, net) = plane_into_bezier_in(&LEVEL, 1100);
    let floor = other(&b, net);
    let all = facts(&b);
    for (f, face) in [(net, floor), (floor, net)] {
        let why = Unresolved::Ceiling;
        assert_eq!(
            of(&all, f),
            (vec![], &[UnresolvedFace { face, edge, why }][..])
        );
    }
    // it is smooth: asked with the work it needs, it is proved
    let told = tangency(&b, edge, SMOOTH);
    assert!(matches!(told, Tangency::Tangent { .. }), "{told:?}");
}

/// Two faces smooth along their edge but for a 128th of a millimetre in its middle, where they
/// meet at up to 0.01: an angle is proved, so the pair is neither tangent nor open. Level there
/// too, it is tangent.
#[test]
fn a_kink_inside_an_edge_is_an_angle_and_not_open() {
    for (slope, tangent) in [(0.01, false), (0.0, true)] {
        let (b, _, net) = plane_beside_a_tilt_in_the_middle(slope);
        let floor = other(&b, net);
        let all = facts(&b);
        for (f, g) in [(net, floor), (floor, net)] {
            let with = if tangent { vec![g] } else { vec![] };
            assert_eq!(of(&all, f), (with, &[][..]), "{slope}");
        }
    }
}

/// A net that meets the floor all along at the very angle it is held to can not be told.
#[test]
fn an_angle_at_the_bound_is_open() {
    let rise = 2.0 * fmath::tan(SMOOTH);
    let (b, edge, net) = plane_into_bezier(&[[0.0, 0.0], [2.0, rise]]);
    let all = facts(&b);
    let (with, open) = of(&all, net);
    assert!(with.is_empty());
    let [o] = open else { panic!("{open:?}") };
    assert_eq!((o.face, o.edge), (other(&b, net), edge));
    assert!(matches!(o.why, Unresolved::Undecided { .. }), "{o:?}");
}

/// A cone's end as a net: a net and a cone are not read across the rim they share, and that is
/// said at both.
#[test]
fn a_net_beside_a_cone_is_not_read() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let cone = made::cone(&Frame::WORLD, [mm(5.0), mm(3.0)], mm(4.0), &doc)
        .unwrap()
        .body;
    let is_end = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
    let end = cone.faces().find(is_end).unwrap().id();
    let b = nurbs_twin_of(&cone, &[end]).unwrap().body;
    let is_cone = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cone(_));
    let wall = b.faces().find(is_cone).unwrap().id();
    let all = facts(&b);
    let why = Unresolved::NotRead;
    for (f, face) in [(end, wall), (wall, end)] {
        let want: Vec<UnresolvedFace> = between(&b, f, face)
            .into_iter()
            .map(|edge| UnresolvedFace { face, edge, why })
            .collect();
        assert!(!want.is_empty());
        assert_eq!(of(&all, f), (vec![], &want[..]));
    }
}
