// Written for solidcorex. Apache-2.0.
//! Structural frames (01 §1.2, research 86 §4): members and their end trims and mitres (FR2); tube copes (FR3); gussets (FR4, [`gusset`]); section corners (FR5, [`corners`]); plates over a joint of members (PF5076, [`joint_plate`], [`joint_lines`]) and what an end plate asks of the wall behind it ([`end_plate`]). Not scx-make's `frames`
//! module, which is the rotation-minimising frame a sweep carries its profile by (86 Q8).
//!
//! A helper crate (86 R18): it computes only closed-form placement (a section's axes, the
//! planes its ends lie in) and calls scx-make for the body. It returns an operation's
//! [`Done`](scx_brep::op::Done) and leaves the result contract to the caller (86 R19).
//!
//! | Rust                 | The pin's (`solidcore-ops` `frame_member`, kernel `sweep::member`) |
//! |----------------------|--------------------------------------------------------------------|
//! | [`order`]            | `orient(&mut [Piece])`, returning scx-make's [`Path`](scx_make::Path) |
//! | [`reversed`]         | `Piece::reverse(&mut self)`                                        |
//! | [`Axes::square_to`]  | `member_axes -> Option<(Vec3, Vec3)>`, total on a unit tangent     |
//! | [`Member::end_frames`] | `section_plane`, `terminal_planes -> [Plane; 2]`                 |
//! | [`Member::end_planes`] | the plane each [`End`] lies in (the pin's `[Option<Plane>; 2]`) |
//! | [`member`]           | the sweep of the member (`sweep_along_segments`), its ends cut in one Boolean |
//! | [`axis`], [`extent`], [`trim`] | `frame_trim`'s `axis`, `extent`, `trim` (kernel `prism::member`) |
//! | the sweep's `TightArc` | `check_bend_clearance`                                           |
//! | [`cope`](crate::cope()), [`fit`], [`Terminal::of`], [`Template`], [`ends_cross`] | kernel `query::tube_cope`'s `fit`, `terminal_at`, `template`, `ends_cross` |
//! | [`End::Cope`]        | the cope's body: the mates' cylinders subtracted in the ends' one Boolean |
//!
//! Not ported: the pieces' record twins (`data`, `from_data`; application document types,
//! 86 R23), the `retained_line` and planar-sketch constructors (scx-make's [`Piece`](scx_make::Piece) is
//! built directly), and the section's anchor offset (the caller draws the section with the
//! path through its origin).

// Comparisons written `!(x >= limit)` are meant to refuse a NaN too.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]
#![allow(clippy::neg_cmp_op_on_partial_ord)]

pub mod cope;
pub mod corners;
mod cut;
pub mod end_plate;
mod error;
pub mod gusset;
pub mod joint_lines;
pub mod joint_plate;
mod member;
mod path;
mod trim;

pub use cope::{Cope, CopeError, Mate, Template, Terminal, Tube, cope, ends_cross, fit};
pub use cut::{MAX_REACH, MIN_CROSSING, MIN_LENGTH};
pub use error::{Defect, FramesError, Which};
pub use member::{Axes, Cut, End, Ends, Framed, Member, NoItems, Turn, VERTICAL_SINE, member};
pub use path::{order, reversed};
pub use trim::{Axis, Extent, Moves, Side, Target, axis, extent, trim};
