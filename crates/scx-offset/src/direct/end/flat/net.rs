// Written for solidcorex. Apache-2.0.
//! A finite rational patch has no implicit extension. Require a proof of
//! the entire cylindrical flank, its trims past the net's ends included,
//! before joining it to its neighbour.
use super::super::{Brep, Cx, FaceId, OffsetError, Surface, scan};
use scx_brep::{Changes, EdgeShape};
use scx_curve::Curve;
use scx_num::{
    budget::Budget,
    error::ErrorKind,
    extent2d::Extent2d,
    frame::Sense,
    interval::Ivl,
    math::Affine,
    units::{Accuracy, Length},
    vector3d::Point3,
};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, StandIn, normals_oppose};
use std::sync::Arc;

/// Two ruled patches bounded by the same analytic rim. The rim gives
/// the exact axis and radius independently of either parameterization.
fn flanks(
    b: &Brep,
    id: FaceId,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<([FaceId; 2], Cylinder)> {
    let mut sides = Vec::new();
    for u in b.face(id)?.uses() {
        tick()?;
        let e = u.edge();
        if e.fins().len() != 2 {
            return None;
        }
        let f = b.face(e.fins().find(|f| f.face != id)?.face)?;
        match f.surface() {
            Surface::Nurbs(net)
                if sides.len() < 2
                    && net.degree(ParamAxis::U) == 2
                    && net.degree(ParamAxis::V) == 1
                    && net.is_rational()
                    && f.loops().len() == 1
                    && f.uses().take(5).count() == 4 =>
            {
                sides.push(f);
            }
            Surface::Plane(_) => {}
            _ => return None,
        }
    }
    let [a, z] = sides.as_slice() else {
        return None;
    };
    if a.id() == z.id() {
        return None;
    }
    for u in a.uses() {
        tick()?;
        let EdgeShape::Curve {
            curve: Curve::Circle(rim),
            ..
        } = u.edge().shape()
        else {
            continue;
        };
        if z.uses().any(
            |v| matches!(v.edge().shape(),EdgeShape::Curve{curve:Curve::Circle(c),..} if c==rim),
        ) {
            let c = Cylinder::new(*rim.frame(), rim.radius(), Sense::Forward).ok()?;
            return Some(([a.id(), z.id()], c));
        }
    }
    None
}

/// How far a flank may stand from the cylinder it is read as, as a share of
/// the resolution: what a file that keeps twelve digits leaves, and far under
/// anything the model tells apart. Every point of the wall moves by less.
const CLOSE: f64 = 1e-4;

/// What a flank face reads of its net: the whole domain, and past an end of
/// it as far as the face's trims go, where the net is its end pieces
/// continued. A direction that closes has every turn in its domain.
fn scope(net: &NurbsSurface<3>, trims: Extent2d) -> Option<Extent2d> {
    let own = net.domain();
    let along = |axis, [a, b]: [f64; 2], [lo, hi]: [f64; 2]| match net.period(axis) {
        Some(_) => [a, b],
        None => [a.min(lo), b.max(hi)],
    };
    let (p, q, lo, hi) = (own.min(), own.max(), trims.min(), trims.max());
    let [ua, ub] = along(ParamAxis::U, [p.x, q.x], [lo.x, hi.x]);
    let [va, vb] = along(ParamAxis::V, [p.y, q.y], [lo.y, hi.y]);
    Extent2d::from_bounds(ua, va, ub, vb)
}

/// Prove distance and normal side over all that the face reads of the net.
/// The distance is proved beside the rim's origin, on the net's stored
/// numerators moved there: in place, large coordinates hide it. The side is
/// proved on the net itself as well, since a move may open or close a narrow
/// row.
fn agrees(
    s: &Surface,
    c: Cylinder,
    trims: Extent2d,
    zone: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let Surface::Nurbs(net) = s else {
        return Ok(false);
    };
    let Some(over) = scope(net, trims) else {
        return Ok(false);
    };
    let c0 = Surface::Cylinder(c);
    let o = c.frame().origin();
    let local = Affine::translation(Point3::ORIGIN - o);
    let (Ok((patch, off)), Ok((claim, _))) = (net.less([o.x, o.y, o.z]), c0.transformed(&local))
    else {
        return Ok(false);
    };
    let left = (Ivl::from(zone) * Ivl::from(CLOSE) - Ivl::from(off)).lo;
    let Some(within) = Accuracy::new(Length::from_mm(left)) else {
        return Ok(false);
    };
    let ended = |kind| match kind {
        ErrorKind::Exhausted => Err(OffsetError::Exhausted),
        ErrorKind::Cancelled => Err(OffsetError::Stopped),
        _ => Ok(false),
    };
    let before = budget.used();
    let patch = Surface::Nurbs(Arc::new(patch));
    let near = StandIn::proved(&patch, claim, over, within, within, budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    if let Err(e) = near {
        return ended(e.kind());
    }
    let before = budget.used();
    let side = normals_oppose(&c0, s, &over, Length::ZERO, budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    match side {
        Ok(side) => Ok(side.is_some_and(|n| !n.opposed && n.owed.is_empty() && n.short.is_none())),
        Err(e) => ended(e.kind()),
    }
}

pub(in super::super) fn stock(
    b: &Brep,
    id: FaceId,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<(Brep, Changes, Cylinder)>, OffsetError> {
    if !cx.promotes() {
        return Ok(None);
    }
    let Some((sides, c)) = scan(cx, budget, |tick| flanks(b, id, tick))? else {
        return Ok(None);
    };
    let mut draft = b.edit();
    for face in sides {
        let Some(f) = b.face(face) else {
            return Ok(None);
        };
        let Some(trims) = f.uv_box() else {
            return Ok(None);
        };
        if !agrees(
            f.surface(),
            c,
            trims,
            b.resolution().zone().mm(),
            budget,
            cx,
        )? {
            return Ok(None);
        }
        let Some(rec) = draft.face_mut(face) else {
            return Ok(None);
        };
        rec.surface = Surface::Cylinder(c);
        if draft.write_pcurves(face, cx.doc).is_err() {
            return Ok(None);
        }
    }
    Ok(draft
        .finish(cx.doc)
        .ok()
        .map(|(body, changes)| (body, changes, c)))
}

#[test]
fn an_interior_pole_off_the_circle_prevents_extension() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{budget::Stop, frame::Frame};
    let c = Cylinder::new(Frame::WORLD, Length::from_mm(11.), Sense::Forward).unwrap();
    let domain = Extent2d::from_bounds(23., 0., 28., 17.).unwrap();
    let net = Surface::Cylinder(c).to_nurbs(&domain).unwrap();
    let zone = 1e-5;
    let original = Surface::Nurbs(Arc::new(net.clone()));
    let mut pc = PlainCx::new();
    let doc = Document::default();
    let stopped = Stop::new();
    stopped.set();
    assert!(matches!(
        agrees(
            &original,
            c,
            domain,
            zone,
            &mut Budget::unlimited(),
            &mut pc.cx_stopping(&doc, &stopped)
        ),
        Err(OffsetError::Stopped)
    ));
    assert!(matches!(
        agrees(
            &original,
            c,
            domain,
            zone,
            &mut Budget::new(0),
            &mut pc.cx(&doc)
        ),
        Err(OffsetError::Exhausted)
    ));
    let mut check = |n| {
        let mut budget = Budget::unlimited();
        let before = pc.charged();
        let ok = agrees(
            &Surface::Nurbs(Arc::new(n)),
            c,
            domain,
            zone,
            &mut budget,
            &mut pc.cx(&doc),
        )
        .unwrap();
        assert!(budget.used() > 0);
        assert_eq!(pc.charged() - before, budget.used());
        ok
    };
    assert!(check(net.clone()));
    let mut index = 0;
    let points = net.points().map(|p| {
        let mut q = *p;
        if index == 2 {
            q[0] += 1e-8;
        }
        index += 1;
        q
    });
    let bowed = net.with_points(points).unwrap();
    assert!(!check(bowed));
}

/// A flank of the cylinder of radius 1 about Z, 120 degrees wide, its rows at the heights and
/// radii of `rows`.
#[cfg(test)]
fn ruled(rows: &[(f64, f64)], heights: Vec<f64>) -> NurbsSurface<3> {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    let half = 3_f64.sqrt() / 2.;
    // The polygon's corner stands at twice the radius, with half the weight.
    let columns = [(0.5, -half, 0.75), (2., 0., 0.375), (0.5, half, 0.75)];
    let points = columns
        .iter()
        .flat_map(|&(x, y, _)| rows.iter().map(move |&(z, r)| [x * r, y * r, z]));
    let weights = columns
        .iter()
        .flat_map(|&(_, _, w)| rows.iter().map(move |_| w));
    NurbsSurface::new(
        KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
        KnotVector::new(1, heights).unwrap(),
        Net::new(3, rows.len(), points.collect()).unwrap(),
        Some(Net::new(3, rows.len(), weights.collect()).unwrap()),
    )
    .unwrap()
}

#[cfg(test)]
fn reads(net: NurbsSurface<3>, height: f64, trims: [f64; 2]) -> bool {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{frame::Frame, vector3d::Vec3};
    let rim = Frame::new(Point3::new(0., 0., height), Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(rim, Length::from_mm(1.), Sense::Forward).unwrap();
    let doc = Document::default();
    agrees(
        &Surface::Nurbs(Arc::new(net)),
        c,
        Extent2d::from_bounds(0., trims[0], 1., trims[1]).unwrap(),
        1e-5,
        &mut Budget::unlimited(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
}

/// The last span, 1e-6 tall, widens by 4e-10. Inside the net that is nothing; continued to a
/// trim 5e-6 above its end it is 2.4e-9, past the ten-thousandth of the resolution allowed.
#[test]
fn a_trim_past_the_net_s_end_is_part_of_the_proof() {
    let h = 1e-6;
    let net = |wide: f64| {
        ruled(
            &[(0., 1.), (1., 1.), (1. + h, 1. + wide)],
            vec![0., 0., 1., 1. + h, 1. + h],
        )
    };
    assert!(reads(net(4e-10), 0., [0., 1. + h]));
    assert!(!reads(net(4e-10), 0., [0., 1. + 6. * h]));
    // One that goes straight on is the cylinder there too.
    assert!(reads(net(0.), 0., [0., 1. + 6. * h]));
}

/// Two rows one stored step apart, whose weighted heights are one number: the net has no
/// normal, though its points tell the rows apart.
#[test]
fn a_row_closed_by_its_weights_is_no_flank() {
    let step = 1e6_f64.next_up() - 1e6;
    let (low, high) = (1e6 + 2. * step, 1e6 + 3. * step);
    assert!(low < high && (low * 0.75).to_bits() == (high * 0.75).to_bits());
    assert!(!reads(
        ruled(&[(low, 1.), (high, 1.)], vec![0., 0., 1., 1.]),
        1e6,
        [0., 1.]
    ));
    assert!(reads(
        ruled(&[(1e6, 1.), (1e6 + 1., 1.)], vec![0., 0., 1., 1.]),
        1e6,
        [0., 1.]
    ));
}
