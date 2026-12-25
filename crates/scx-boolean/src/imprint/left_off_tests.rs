// Written for solidcorex. Apache-2.0.
//! PF8515: an edge written on a face farther off it than its reach says records the gap
//! ([`record_left_off`]), and nothing where the search did not finish.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_brep::{Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, UseGeom, VertexRecord};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface};

use super::record_left_off;
use crate::error::BooleanError;

const ZONE: f64 = 1e-5;
/// How far off the plane `z = 0` the edges stand.
const OFF: f64 = 1.5 * ZONE;

fn recorded(mm: f64, basis: Basis) -> Arc<Recorded> {
    let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
    Arc::new(Recorded { acc, basis })
}

/// An edge on a cubic at the height [`OFF`]: no closed form, so its gap is searched for.
fn edge(draft: &mut Draft, y: f64, had: Option<Arc<Recorded>>) -> EdgeId {
    let net = vec![
        [0.0, y, OFF],
        [1.0, y + 0.5, OFF],
        [2.0, y - 0.5, OFF],
        [3.0, y, OFF],
    ];
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let ends = [0.0, 3.0].map(|x| {
        draft
            .add_vertex(VertexRecord::new(Point3::new(x, y, OFF)))
            .unwrap()
    });
    let shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap())),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    let mut geom = EdgeGeom::new(shape, ends);
    geom.accuracy = had;
    draft.add_edge(geom).unwrap()
}

/// A use of `e` certified within three resolutions of it: past the reach of every edge here.
fn on_plane(e: EdgeId, sense: Sense) -> EdgeUse {
    let bound = 3.0 * ZONE;
    let mut u = EdgeUse::new(e, sense, UseGeom::Point(Point2::new(0.0, 0.0)));
    u.bound = Some(recorded(
        bound,
        Basis::Certified(Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(bound),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    ));
    u
}

fn record(
    draft: &mut Draft,
    uses: &[EdgeUse],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    record_left_off(draft, uses, &[], &plane, ZONE, budget, stop)
}

fn states(draft: &Draft, e: EdgeId) -> Option<Recorded> {
    draft.edge(e).unwrap().accuracy().copied()
}

/// With no work allowed, and with one unit less than the two searches take, the call is
/// exhausted and neither edge is recorded, also the one whose search had finished; a stop cancels.
#[test]
fn a_search_the_budget_ends_records_nothing() {
    let mut draft = Draft::new();
    let made = [0.0, 5.0].map(|y| edge(&mut draft, y, None));
    let uses = made.map(|e| on_plane(e, Sense::Forward));
    let mut whole = Budget::unlimited();
    record(&mut draft.clone(), &uses, &mut whole, &Stop::new()).unwrap();
    let work = whole.used();
    assert!(work > 1, "the gap needs a search: {work}");
    for limit in [0, work - 1] {
        let got = record(&mut draft, &uses, &mut Budget::new(limit), &Stop::new());
        assert_eq!(
            got,
            Err(BooleanError::Exhausted { limit }),
            "{limit} of {work}"
        );
        assert_eq!(
            made.map(|e| states(&draft, e)),
            [None, None],
            "{limit} of {work}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let got = record(&mut draft, &uses, &mut Budget::unlimited(), &stop);
    assert_eq!(got, Err(BooleanError::Cancelled));
    assert_eq!(made.map(|e| states(&draft, e)), [None, None]);
    record(&mut draft, &uses, &mut Budget::new(work), &Stop::new()).unwrap();
    assert!(made.iter().all(|&e| states(&draft, e).is_some()));
}

/// An edge used twice records its gap once, to the writer's width; one that owes a proof keeps the debt;
/// one whose own accuracy holds the gap keeps its record, though its use's bound is past it.
#[test]
fn the_gap_joins_what_the_edge_has() {
    let owed = Owed::MarchCert;
    let mut draft = Draft::new();
    let plain = edge(&mut draft, 0.0, None);
    let owing = edge(
        &mut draft,
        5.0,
        Some(recorded(1e-7, Basis::Sampled { owed })),
    );
    let held = recorded(2.0 * ZONE, Basis::Measured);
    let within = edge(&mut draft, 10.0, Some(Arc::clone(&held)));
    let uses = [
        on_plane(plain, Sense::Forward),
        on_plane(owing, Sense::Forward),
        on_plane(plain, Sense::Reversed),
        on_plane(within, Sense::Forward),
    ];
    record(&mut draft, &uses, &mut Budget::unlimited(), &Stop::new()).unwrap();
    for e in [plain, owing] {
        let mm = states(&draft, e).unwrap().acc.length().mm();
        assert!((OFF..OFF + ZONE / 32.0).contains(&mm), "{mm:e}");
    }
    assert_eq!(states(&draft, plain).unwrap().basis, Basis::Measured);
    assert_eq!(states(&draft, owing).unwrap().basis.owed(), Some(owed));
    assert_eq!(states(&draft, within), Some(*held));
}
