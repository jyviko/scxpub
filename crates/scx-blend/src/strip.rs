// Written for solidcorex. Apache-2.0.
//! Row `PF6353`: which edge of a strip with no width is a round's rail, and which edge at the
//! rail's end is the round's own section, told by what the insert made, not by what lies near.
//!
//! A strip given to a round ([`crate::insert`]'s `take_strip`) lets the round's section with the
//! face past the strip carry on the strip's own edge with that face as one smooth boundary. That
//! holds for three reasons and only with all of them: the round is tangent to the strip's plane
//! along the rail (a ball of one radius between two planes, [`crate::far_edge::Wedge`]); the
//! edge carried on is the plane's section with the face across, which crosses the plane there;
//! and the curve that carries it on is the same round's section with the same face. A
//! chamfer's rail, a cap's or a corner's edge, a rib, or a section of another blend gives none
//! of them, so each identity is kept from where it is made ([`TangentRail`]) and an edge without
//! one is left as it is.

use scx_brep::{EdgeId, FaceId};
use scx_num::vector3d::Vec3;

/// A rail its round is tangent to its support's plane along, with the round's own end sections.
#[derive(Debug, Clone, Copy)]
pub(crate) struct TangentRail {
    pub(crate) rail: EdgeId,
    /// The face the rail lies on, a plane.
    pub(crate) support: FaceId,
    /// The support plane's unit normal.
    pub(crate) normal: Vec3,
    /// The round's face.
    pub(crate) blend: FaceId,
    /// At the rail's start and its end, the round's section that starts there and the end face
    /// it is the section with; `None` where the round does not end on a face there.
    pub(crate) sections: [Option<(EdgeId, FaceId)>; 2],
}

/// The rail a strip on `face` with edges `uses` lies beside: the one tangent rail of that support
/// in its loop. `None` for none, and for more than one, where which round takes the strip is not
/// told.
pub(crate) fn rail_of(rails: &[TangentRail], face: FaceId, uses: &[EdgeId]) -> Option<TangentRail> {
    let mut own = rails
        .iter()
        .filter(|r| r.support == face && uses.contains(&r.rail));
    let one = own.next()?;
    own.next().is_none().then_some(*one)
}

/// Whether the edge leaving the rail's end along the unit `along` is, there, the section of the
/// strip's plane (unit normal `strip`) with the face across (unit normal `across`): the two cross,
/// and it runs along both. The round's section with that face then has its direction.
pub(crate) fn carried_on(strip: Vec3, across: Vec3, along: Vec3) -> bool {
    // planes nearer parallel than this bound no wedge either ([`crate::far_edge`]); the edge's
    // direction is read off its curve, good to the fit's direction (some 1e-7)
    strip.cross(across).length() > 1e-3
        && along.dot(strip).abs() <= 1e-6
        && along.dot(across).abs() <= 1e-6
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made;

    /// A strip is given over at its round's own rail wherever that stands in the loop; one whose
    /// new edges are a rib, a cap's edge or another support's rail is not, nor one with two rails.
    #[test]
    fn a_strip_is_told_by_its_own_rail_in_any_order_and_by_no_other_edge() {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let sides = [10.0; 3].map(Length::from_mm);
        let b = made::block(&frame, sides, &Document::default())
            .unwrap()
            .body;
        let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let e: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
        let rail = |rail, support| TangentRail {
            rail,
            support,
            normal: Vec3::new(1.0, 0.0, 0.0),
            blend: faces[5],
            sections: [None, Some((e[4], faces[3]))],
        };
        let rails = [rail(e[0], faces[0]), rail(e[1], faces[1])];
        let of = |face, uses: &[EdgeId]| rail_of(&rails, face, uses).map(|r| r.rail);
        for uses in [[e[0], e[2], e[3]], [e[2], e[0], e[3]], [e[3], e[2], e[0]]] {
            assert_eq!(of(faces[0], &uses), Some(e[0]));
        }
        // the section of the round itself, a cap's edges, and the other support's rail
        assert_eq!(of(faces[0], &[e[4], e[2], e[3]]), None);
        assert_eq!(of(faces[0], &[e[1], e[2], e[3]]), None);
        // the rail in a loop of a face it is not the support of
        assert_eq!(of(faces[2], &[e[0], e[2], e[3]]), None);
        // two rounds beside one strip
        let both = [rail(e[0], faces[0]), rail(e[2], faces[0])];
        assert!(rail_of(&both, faces[0], &[e[0], e[2], e[3]]).is_none());
    }

    /// An edge along both faces is carried on; one that turns off either, however little past
    /// what a fit's direction is good to, and one where the faces are tangent, is not.
    #[test]
    fn an_edge_that_leaves_either_face_is_not_carried_on() {
        let v = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
        let (strip, across) = (v(1.0, 0.0, 0.0), v(0.0, 0.6, 0.8));
        let along = v(0.0, 0.8, -0.6);
        assert!(carried_on(strip, across, along) && carried_on(strip, across, -along));
        let turned = |by: Vec3| {
            let d = along + by;
            d / d.length()
        };
        assert!(!carried_on(strip, across, turned(strip * 1e-3)));
        assert!(!carried_on(strip, across, turned(across * 1e-3)));
        assert!(!carried_on(strip, strip, along));
    }
}
