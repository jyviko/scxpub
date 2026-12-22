// Written for solidcorex. Apache-2.0.
//! A body's display plan and mesh as data (PF1667): the types scx-tess's tessellator fills, on
//! scx's base crates only, so a kernel that is not scx can build a [`TessPlan`] and its
//! [`Mesh`], and the code that draws them never links scx-brep.
//!
//! - plan: [`TessPlan`], [`FacePlan`], [`PlanSurface`] (and [`Form`]), [`PoleNode`],
//!   [`PoleRule`], [`NodeMesh`];
//! - mesh: [`Mesh`], [`EdgePolyline`], [`GuidedMesh`], [`DisplayGuide`],
//!   [`DisplayGuidePoint`], [`IsoLine`];
//! - spec and stats: [`TessSpec`], [`SizeField`], [`MeshTolerance`], [`PreviewBudget`],
//!   [`PlanStats`];
//! - the errors, [`TessError`], and the display constants.
//!
//! Faces and edges are named by [`FaceIndex`] and [`EdgeIndex`], plain numbers: scx-tess
//! fills them from a body's ids, another kernel from its own numbering. Every type is built
//! from its public fields or a constructor that checks its arguments. Nothing here reads a
//! body: a plan is complete on its own. scx-tess re-exports everything, so `scx_tess::` paths
//! are unchanged.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod error;
pub mod form;
pub mod guided;
pub mod index;
pub mod mesh;
pub mod plan;
pub mod preview;
pub mod spec;
pub mod stats;
pub mod tolerance;

pub use error::{
    ChartFault, CurveSampleError, GuideFault, TessDefect, TessError, TessRefusal, TessUnsupported,
};
pub use form::{Form, MAX_PLAN_DEGREE, MAX_PLAN_KNOTS, MAX_PLAN_POINTS, NoForm, PlanSurface};
pub use guided::{DisplayGuide, DisplayGuidePoint, GuidedMesh, IsoLine, MAX_ISOPARMS};
pub use index::{EdgeIndex, FaceIndex};
pub use mesh::{EdgePolyline, Mesh};
pub use plan::{FacePlan, NodeMesh, PoleNode, PoleRule, SHADER_AGREEMENT, TessPlan};
pub use preview::PreviewBudget;
pub use spec::{
    CurvedFaces, FaceModes, MAX_ANGLE_BOUNDARY, MAX_MESH_MIN_ANGLE, MAX_RELAX, MESH_MIN_ANGLE,
    PlanarFaces, SizeField, TessSpec,
};
pub use stats::{
    AveragedPole, OverChord, PinchedSide, PlanStats, RefineCap, RefusedEdge, RefusedFace,
    ShapeLimit, Unshaped,
};
pub use tolerance::{DISPLAY_ANGLE, DISPLAY_ANGLE_FLOOR, MIN_DISPLAY_ANGLE, MeshTolerance};
