// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md §4, DX1).
//! solidcorex layer 4: reading DXF to planar geometry (research 79 §4, DX1 and DX2).
//!
//! [`read`] takes the bytes of an ASCII or binary file and returns a [`Drawing`]: the
//! entities as exact [`Segment`](scx_planar::Segment)s, [`Path`]s of lines and arcs (a bulge
//! is an exact arc of sweep `4 atan b`, whatever its size),
//! [`EllipseArc2`](scx_planar::EllipseArc2)s, splines and block references; the blocks; the
//! drawing's [`Units`]; each record that is not geometry, raw and with the reason. Nothing is
//! scaled, joined or dropped, and no default is invented: what the format defaults is named
//! where it is used. [`Drawing::expand`] places the inserts.
//!
//! For a drawing read as lines in space, [`object_frame`], [`arc_pieces`], [`circle_pieces`]
//! and [`bulge_middle`] give an entity's points in the world, and [`WirePlacement`] puts them in
//! a sketch.
//!
//! Below that, [`Tokens`] and [`Reader`] are the lexical and section structure of the format.
//!
//! A DXF file is a sequence of *groups*: an integer group code and a value whose type the
//! code fixes (text, integer or real). The ASCII form writes each as two lines; the binary
//! form writes a code and a typed value in bytes. [`Tokens`] reads either, giving each
//! [`Group`] with its text borrowed from the input (nothing is copied or allocated per
//! group). [`Reader`] adds the file's section structure: `SECTION`, a name, groups, `ENDSEC`,
//! and `EOF`.
//!
//! Writing is [`write_dxf`] (research 79 DX4): planar paths to R12 and R2000 entities through
//! `scx-planar`'s certified conversion, every real spelled as the shortest decimal that reads
//! back to the same bits ([`spell_real`]).
//!
//! - Every call takes the [`Budget`](scx_num::budget::Budget) and
//!   [`Stop`](scx_num::budget::Stop) it works under; a group costs one unit and one more per
//!   64 bytes it spans.
//! - Nothing here panics on any input: a file that is not DXF is a [`DxfError`] with a typed
//!   cause and the line it was found on.
//! - The result depends only on the bytes: the same input gives the same groups or the same
//!   error.
//!
//! The group-code types are those of Autodesk's published DXF reference (the "Group Code
//! Value Types" table); the binary layout is the reference's "Binary DXF" section.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod convert;
mod error;
mod file;
mod model;
mod number;
mod parse;
mod place;
mod reader;
mod space;
mod text;
mod tokens;
mod units;
mod write;

pub use error::{DxfCause, DxfError, Malformed, SplineFault, Unsupported};
pub use file::FileModel;
pub use model::{
    Block, Blocks, ClosedArc, Drawing, Entity, Geometry, Insert, LayerId, LostGap, Normal,
    OpenTurn, Path, RawGroup, RawValue, SkipReason, Skipped, Spline, SplineSource, TurnEnds,
};
pub use number::{MIN_ELLIPSE_RATIO, dxf_encoding, spell_real};
pub use parse::read;
pub use place::{Expanded, RefusalCause, Refused, Transform2};
pub use reader::{Item, Reader};
pub use space::{
    ArcPieces, ClosedGap, NoArc, WirePlacement, arc_pieces, bulge_middle, circle_pieces,
    object_frame,
};
pub use text::{CodePage, DecodeError, Encoding, RawName, decode};
pub use tokens::{Format, Group, Tokens, Value, ValueKind, value_kind};
pub use units::Units;
pub use write::{
    EntityCounts, FreeForm, FreeFormKind, PathJoin, Version, WriteCause, WriteOptions,
    WriteRefusal, WrittenDxf, write_dxf, write_shapes,
};
