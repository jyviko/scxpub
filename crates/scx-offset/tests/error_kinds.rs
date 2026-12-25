// Written for solidcorex. Apache-2.0.
//! Row `PF3739`: the offset's causes audited by row `PF3727`'s rule, and its context frames
//! named by their cause.
//!
//! [`ErrorKind::Refused`] where the input cannot be built as asked (the caller changes it),
//! [`ErrorKind::Unsupported`] only where scx lacks the route or the proof. A frame that only
//! wraps another operation's refusal names that refusal, and the row that builds it where
//! the cause has one.

use scx_blend::{InsertError, PlanError, TraceError};
use scx_brep::{EdgeId, FaceId, Located, Locus, VertexId};
use scx_local::{GapCause, LocalDefect, LocalError, LocalRefusal, ReplaceRefusal};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_offset::{OffsetError, OffsetFacesError, OffsetSurfaceError};
use scx_ssi::SsiError;
use scx_surface::SurfaceError;

fn edge() -> EdgeId {
    EdgeId::from_raw(3)
}

/// A tube folding over itself is past what the edge's bend holds: the caller's distance, as
/// the pin's `OffsetFolds`. A tube neither proved regular nor folding is a proof not made.
#[test]
fn a_folding_tube_is_refused_and_an_uncertified_one_unsupported() {
    let folds = OffsetError::TubeFolds {
        edge: edge(),
        largest: Some(Length::from_mm(0.5)),
    };
    assert_eq!(
        (folds.kind(), folds.name(), folds.row()),
        (ErrorKind::Refused, "offset_tube_folds", None)
    );
    let open = OffsetError::TubeNotCertified { edge: edge() };
    assert_eq!(open.kind(), ErrorKind::Unsupported);
}

/// A section that leaves a tangent end the pin builds names the row that builds it.
#[test]
fn a_tangent_end_outside_names_its_row() {
    let e = OffsetError::TangentEndOutside {
        edge: edge(),
        at: Point3::new(0.0, 0.0, 0.0),
        cause: SsiError::Unresolved {
            at: Point3::new(0.0, 0.0, 0.0),
            size: Length::from_mm(1.0),
        },
    };
    assert_eq!(
        (e.kind(), e.row()),
        (ErrorKind::Unsupported, Some("PF2941"))
    );
}

/// A round or reblend refused by the rolling ball names the ball's cause and its row, as
/// `scx_blend::PlanError` does since `PF3727`.
#[test]
fn a_round_refused_by_the_ball_names_the_ball_s_cause() {
    for cause in [
        TraceError::AtSeam {
            edge: edge(),
            face: FaceId::from_raw(1),
        },
        TraceError::Osculating { edge: edge() },
    ] {
        let insert = InsertError::Plan(PlanError::Trace { ask: 0, cause });
        for e in [
            OffsetError::Round(insert.clone()),
            OffsetError::Reblend(insert.clone()),
        ] {
            assert_eq!(e.kind(), cause.kind(), "{e:?}");
            assert_eq!(e.name(), cause.name(), "{e:?}");
            assert_eq!(e.row(), cause.row(), "{e:?}");
        }
    }
}

/// A face whose surface has no offset names the surface's cause.
#[test]
fn a_face_with_no_offset_names_the_surface_s_cause() {
    let cause = OffsetSurfaceError::NotFinite { value: f64::NAN };
    let faces = OffsetFacesError::Face {
        face: FaceId::from_raw(1),
        cause,
    };
    assert_eq!(faces.name(), cause.name());
    let e = OffsetError::Faces(faces);
    assert_eq!((e.kind(), e.name()), (cause.kind(), cause.name()));
}

/// Faces that could not be put on their offsets say why and where: the gap's own cause, and
/// every face, edge and vertex the refusal holds.
#[test]
fn faces_not_put_on_their_offsets_say_why_and_where() {
    let faces = vec![FaceId::from_raw(4), FaceId::from_raw(9)];
    let (vertex, face) = (VertexId::from_raw(6), FaceId::from_raw(11));
    let e = OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
        ReplaceRefusal::GapDoesNotClose {
            faces: faces.clone(),
            cause: GapCause::OffSurface { vertex, face },
        },
    )));
    assert_eq!(
        e.loci(),
        [
            Locus::Entity(faces[0].into()),
            Locus::Entity(faces[1].into()),
            Locus::Entity(vertex.into()),
            Locus::Entity(face.into()),
        ]
    );
    let said = e.to_string();
    for part in [
        "do not meet",
        "v6's new place is off",
        "face f11",
        "(at f4, f9, v6, f11)",
    ] {
        assert!(said.contains(part), "{part}: {said}");
    }
    // a side that could not be continued says whose it is
    let cause = SurfaceError::SideNotAtFormEnd { at: 0.5, end: 1.0 };
    let words = cause.to_string();
    let e = OffsetError::Local(LocalError::Defect(LocalDefect::Extension { face, cause }));
    assert_eq!(e.loci(), [Locus::Entity(face.into())]);
    let said = e.to_string();
    assert!(said.contains("f11: ") && said.contains(&words), "{said}");
    // a cause that names no place ends with its own words
    let e = OffsetError::Local(LocalError::Refused(LocalRefusal::EveryFace));
    assert!(e.to_string().ends_with("nothing would be left"), "{e}");
}
