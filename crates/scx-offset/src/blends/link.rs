// Written for solidcorex. Apache-2.0.
//! The round ends of a link, which blend no edge (solidcore's #37343, row `PF8061`).
//!
//! A link's sides run from a large round end to a small one. The large end turns through more than
//! half a circle: the faces it touches meet behind it, so there is no sharp corner it rounds. The
//! small end is the round of the sides' corner, and would follow a side that moves; but the large
//! end stays, and the small one stays with it. Both are ordinary faces of the move.

use scx_brep::{Brep, EdgeShape, Face, FaceId};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};

use super::{PIN_TANGENCY_DEG, rules};
use crate::features::{full_round, hollow_round};

/// Under this the sum of the unit directions to the two contacts is rounding: a half round
/// between parallel faces, which blends no edge either way (`at_an_angle`).
const PARALLEL: f64 = 1e-6;

/// Whether the cylinder face `f` is a round end of a link: it turns through more than half a
/// circle between the two faces it touches, or a larger cylinder does so of the same two planes.
pub(super) fn end_of_link(body: &Brep, f: FaceId) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    let Surface::Cylinder(c) = face.surface() else {
        return false;
    };
    let mut contacts: Vec<(FaceId, Vec3)> = Vec::new();
    for u in face
        .uses()
        .filter(|u| rules(face.surface(), u.edge().shape()))
    {
        for n in u.edge().fins().filter(|n| n.face != f) {
            let other = body
                .face(n.face)
                .is_some_and(|g| g.surface() != face.surface());
            if other && contacts.iter().all(|k| k.0 != n.face) {
                contacts.push((
                    n.face,
                    outward(c, u.edge().start().point() - c.frame().origin()),
                ));
            }
        }
    }
    let &[(s1, r1), (s2, r2)] = contacts.as_slice() else {
        return false;
    };
    let middle = r1 + r2;
    if middle.length() <= PARALLEL {
        return false;
    }
    turns_past_half(face, c, middle) || larger_end(body, f, c, [s1, s2], [r1, r2])
}

/// Whether the cylinder face `face` of `c`, touched at the directions whose sum is `middle`, turns
/// through more than half a circle. An arc of under half a turn keeps every point on the contacts'
/// side of the axis; one of more, in however many edges, has the middle or an end of one of them
/// on the other.
fn turns_past_half(face: Face<'_>, c: &Cylinder, middle: Vec3) -> bool {
    face.uses().any(|u| match u.edge().shape() {
        EdgeShape::Curve { curve, interval } => [0.0, 0.5, 1.0].iter().any(|s| {
            let p = curve.point(interval.min() + s * interval.length());
            outward(c, p - c.frame().origin()).dot(middle) < 0.0
        }),
        EdgeShape::Collapsed => false,
    })
}

/// The unit direction from `c`'s axis to the point `from` its origin; zero on the axis.
fn outward(c: &Cylinder, from: Vec3) -> Vec3 {
    let axis = c.frame().z().as_vec();
    let off = from - axis * axis.dot(from);
    let l = off.length();
    if l > 0.0 { off * (1.0 / l) } else { off }
}

fn plane_of(body: &Brep, f: FaceId) -> Option<&Plane> {
    match body.face(f)?.surface() {
        Surface::Plane(p) => Some(p),
        _ => None,
    }
}

/// Whether another cylinder of `body`, larger than `c` and on an axis beside its own, facing out
/// as it does and turning past half a circle, is the large end of a link of which `f` is the small
/// one (the pin's `small_end_of_cut_link`): it touches both `sides` from the side `c` touches them
/// from (`contacts`), and both run to it ([`runs_to`]) in one section, at heights they share with
/// `f`. A boss near a corner is neither joined to its sides nor parted from them by an opening.
/// Two faces within the pin's tangency of tangent leave `R (1 - cos)` between them.
fn larger_end(
    body: &Brep,
    f: FaceId,
    c: &Cylinder,
    sides: [FaceId; 2],
    contacts: [Vec3; 2],
) -> bool {
    if !body.face(f).is_some_and(full_round) {
        return false;
    }
    let tol = body.resolution().zone().mm();
    let slack = 1.0 - fmath::cos(PIN_TANGENCY_DEG.to_radians());
    let axis = c.frame().z().as_vec();
    // the heights at which each side touches `f`
    let own = sides.map(|s| meeting(body, s, |g| g.id() == f, axis));
    body.faces().filter(|g| g.id() != f).any(|g| {
        let Surface::Cylinder(o) = g.surface() else {
            return false;
        };
        let (at, big) = (o.frame().origin(), o.radius().mm());
        let apart = at - c.frame().origin();
        if !full_round(g)
            || big <= c.radius().mm() + tol
            || !turns_past_half(g, o, contacts[0] + contacts[1])
            || axis.cross(o.frame().z().as_vec()).length() > slack
            || (apart - axis * axis.dot(apart)).length() <= tol
        {
            return false;
        }
        let reach = |side: FaceId, to: Vec3| {
            let p = plane_of(body, side)?;
            let n = p.frame().z().as_vec();
            let n = n * n.dot(to).signum();
            if ((p.frame().origin() - at).dot(n) - big).abs() > tol + big * slack {
                return None;
            }
            runs_to(body, side, g, at + n * big, axis)
        };
        let [s1, s2] = sides;
        let runs = [
            own[0],
            own[1],
            reach(s1, contacts[0]),
            reach(s2, contacts[1]),
        ];
        runs.into_iter()
            .try_fold([f64::NEG_INFINITY, f64::INFINITY], |[lo, hi], r| {
                r.map(|[a, b]| [lo.max(a), hi.min(b)])
            })
            .is_some_and(|[lo, hi]| hi - lo > tol)
    })
}

/// The heights along `axis` at which the face `side` runs to the cylinder of `end`: along an edge
/// they share, or up to an opening, a hole along the axis that holds the place `touch` where the
/// two would touch and that meets both.
fn runs_to(
    body: &Brep,
    side: FaceId,
    end: Face<'_>,
    touch: Point3,
    axis: Vec3,
) -> Option<[f64; 2]> {
    let onto = |g: Face<'_>| g.surface() == end.surface();
    if let Some(joined) = meeting(body, side, onto, axis) {
        return Some(joined);
    }
    let slack = 1.0 - fmath::cos(PIN_TANGENCY_DEG.to_radians());
    body.face(side)?
        .uses()
        .flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
        .filter_map(|h| body.face(h))
        .filter(|h| match h.surface() {
            Surface::Cylinder(w) => {
                let off = touch - w.frame().origin();
                hollow_round(*h)
                    && axis.cross(w.frame().z().as_vec()).length() <= slack
                    && (off - axis * axis.dot(off)).length() < w.radius().mm()
            }
            _ => false,
        })
        .find_map(|h| {
            let [a, b] = meeting(body, side, |g| g.id() == h.id(), axis)?;
            let [c, d] = meeting(body, h.id(), onto, axis)?;
            (a.max(c) < b.min(d)).then(|| [a.max(c), b.min(d)])
        })
}

/// The heights along `axis` of the edge along it that the face `f` shares with a face `with`
/// takes; `None` where there is none.
fn meeting(
    body: &Brep,
    f: FaceId,
    with: impl Fn(Face<'_>) -> bool,
    axis: Vec3,
) -> Option<[f64; 2]> {
    let slack = 1.0 - fmath::cos(PIN_TANGENCY_DEG.to_radians());
    body.face(f)?.uses().find_map(|u| {
        let e = u.edge();
        if !e
            .fins()
            .any(|n| n.face != f && body.face(n.face).is_some_and(&with))
        {
            return None;
        }
        let ends = [e.start().point(), e.end().point()];
        let along = ends[1] - ends[0];
        let straight = along.length() > 0.0
            && along.length() - along.dot(axis).abs() <= slack * along.length();
        let [a, b] = ends.map(|p| (p - Point3::new(0.0, 0.0, 0.0)).dot(axis));
        straight.then(|| [a.min(b), a.max(b)])
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, FaceId};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment, Sense};
    use scx_surface::Surface;

    use super::end_of_link;

    fn prism(outline: Vec<Segment>, from: f64, to: f64) -> Brep {
        let doc = Document::default();
        let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
        let span = scx_make::Span::new(Length::from_mm(from), Length::from_mm(to));
        scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn disc(at: [f64; 2], r: f64, from: f64, to: f64) -> Brep {
        let c = Point2::new(at[0], at[1]);
        prism(vec![Segment::circle(c, r, Sense::Forward)], from, to)
    }

    fn with(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
        let doc = Document::default();
        boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The face on the cylinder of radius `r` facing out about the upright through `at`.
    fn round(b: &Brep, r: f64, at: [f64; 2]) -> FaceId {
        b.faces()
            .find(|f| match f.surface() {
                Surface::Cylinder(c) => {
                    let off = c.frame().origin() - Point3::new(at[0], at[1], 0.0);
                    (c.radius().mm() - r).abs() < 1e-9
                        && (off - Vec3::Z * off.dot(Vec3::Z)).length() < 1e-9
                }
                _ => false,
            })
            .unwrap()
            .id()
    }

    /// A link 8 high from the round 12 about the origin to the round 5 about (30, 0).
    fn link() -> Brep {
        let (a, b, l) = (12.0_f64, 5.0_f64, 30.0_f64);
        let s = (a - b) / l;
        let c = (1.0 - s * s).sqrt();
        let (p, q) = ([a * s, a * c], [l + b * s, b * c]);
        let at = |x: f64, y: f64| Point2::new(x, y);
        let arc = |o: f64, from: [f64; 2], to: [f64; 2]| {
            Segment::arc(
                at(o, 0.0),
                at(from[0], from[1]),
                at(to[0], to[1]),
                Sense::Forward,
            )
        };
        let outline = vec![
            Segment::line(at(q[0], q[1]), at(p[0], p[1])),
            arc(0.0, p, [p[0], -p[1]]),
            Segment::line(at(p[0], -p[1]), at(q[0], -q[1])),
            arc(l, [q[0], -q[1]], q),
        ];
        prism(outline, 0.0, 8.0)
    }

    #[test]
    fn both_ends_of_a_link_are_told_drilled_or_not() {
        let whole = link();
        let drilled = with(
            &whole,
            &disc([0.0, 12.0], 4.0, -1.0, 9.0),
            BooleanOp::Subtract,
        );
        assert!(end_of_link(&whole, round(&whole, 12.0, [0.0, 0.0])));
        // drilled, the large end runs into the hole, tangent to it nowhere: it is no round there
        for b in [whole, drilled] {
            assert!(end_of_link(&b, round(&b, 5.0, [30.0, 0.0])));
        }
    }

    /// A 40 x 30 x 10 plate with one corner rounded 5, and a boss of 8 near its two sides: on top,
    /// or in the plate's own section but in a pocket, joined to neither side.
    #[test]
    fn a_corner_s_round_is_no_link_s_end_beside_a_boss() {
        let at = |x: f64, y: f64| Point2::new(x, y);
        let outline = vec![
            Segment::line(at(0.0, 0.0), at(40.0, 0.0)),
            Segment::line(at(40.0, 0.0), at(40.0, 25.0)),
            Segment::arc(
                at(35.0, 25.0),
                at(40.0, 25.0),
                at(35.0, 30.0),
                Sense::Forward,
            ),
            Segment::line(at(35.0, 30.0), at(0.0, 30.0)),
            Segment::line(at(0.0, 30.0), at(0.0, 0.0)),
        ];
        let plate = prism(outline, 0.0, 10.0);
        for gap in [0.0001, 0.004, 0.006, 1.0] {
            let boss = disc([32.0 - gap, 22.0 - gap], 8.0, 10.0, 15.0);
            let b = with(&plate, &boss, BooleanOp::Union);
            assert!(!end_of_link(&b, round(&b, 5.0, [35.0, 25.0])), "{gap}");
        }
    }
}
