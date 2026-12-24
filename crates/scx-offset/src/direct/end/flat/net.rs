// Written for solidcorex. Apache-2.0.
//! A finite rational patch has no implicit extension. Require a proof
//! of the entire cylindrical flank before joining it to its neighbour.
use super::super::{Brep, Cx, FaceId, OffsetError, Surface, scan};
use scx_brep::{Changes, EdgeShape};
use scx_curve::Curve;
use scx_num::{
    budget::Budget,
    error::ErrorKind,
    frame::Sense,
    math::Affine,
    units::{Accuracy, Length},
    vector3d::Point3,
};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Cylinder, StandIn};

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

/// Prove distance and normal side over the full net in the rim's
/// local frame. A scale changes the 3D controls without changing the UV
/// domain.
fn agrees(
    s: &Surface,
    c: Cylinder,
    zone: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let Surface::Nurbs(net) = s else {
        return Ok(false);
    };
    let o = c.frame().origin();
    // One rounding of a stored coordinate as large as `x`.
    let step = |x: f64| x.abs().next_up() - x.abs();
    let far = |p: &[f64; 3]| p.iter().fold(0., |m: f64, x| m.max(x.abs()));
    // The net is proved where it stands beside the origin. Reading its points and moving them
    // rounds each coordinate by less than one step, which is not the net's to spend.
    let reach = net
        .points()
        .points()
        .iter()
        .map(far)
        .fold(far(&[o.x, o.y, o.z]), f64::max);
    let Some(accuracy) = Accuracy::new(Length::from_mm(zone * CLOSE - 2. * step(reach))) else {
        return Ok(false);
    };
    let local = Affine::translation(Point3::ORIGIN - o);
    let (Ok((patch, _)), Ok((claim, _))) = (
        s.transformed(&local),
        Surface::Cylinder(c).transformed(&local),
    ) else {
        return Ok(false);
    };
    let before = budget.used();
    let proof = StandIn::proved(
        &patch,
        claim,
        net.domain(),
        accuracy,
        accuracy,
        budget,
        cx.stop,
    );
    cx.scratch.note_charged(budget.used() - before);
    match proof {
        Ok(_) => Ok(true),
        Err(e) if e.kind() == ErrorKind::Exhausted => Err(OffsetError::Exhausted),
        Err(e) if e.kind() == ErrorKind::Cancelled => Err(OffsetError::Stopped),
        Err(_) => Ok(false),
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
        if !agrees(f.surface(), c, b.resolution().zone().mm(), budget, cx)? {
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
    use scx_num::{budget::Stop, extent2d::Extent2d, frame::Frame, units::Length};
    let c = Cylinder::new(Frame::WORLD, Length::from_mm(11.), Sense::Forward).unwrap();
    let domain = Extent2d::from_bounds(23., 0., 28., 17.).unwrap();
    let net = Surface::Cylinder(c).to_nurbs(&domain).unwrap();
    let zone = 1e-5;
    let original = Surface::Nurbs(std::sync::Arc::new(net.clone()));
    let mut pc = PlainCx::new();
    let doc = Document::default();
    let stopped = Stop::new();
    stopped.set();
    assert!(matches!(
        agrees(
            &original,
            c,
            zone,
            &mut Budget::unlimited(),
            &mut pc.cx_stopping(&doc, &stopped)
        ),
        Err(OffsetError::Stopped)
    ));
    assert!(matches!(
        agrees(&original, c, zone, &mut Budget::new(0), &mut pc.cx(&doc)),
        Err(OffsetError::Exhausted)
    ));
    let mut check = |n| {
        let mut budget = Budget::unlimited();
        let before = pc.charged();
        let ok = agrees(
            &Surface::Nurbs(std::sync::Arc::new(n)),
            c,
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
