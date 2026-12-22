// Written for solidcorex. Apache-2.0.
//! Drawing features (research 89): the 2-D geometry under a drawing's hatches, breaks and
//! centre marks, on `scx-planar`'s validated regions.
//!
//! - [`dash_phase`]: a dash pattern carried on along the consecutive pieces of one path;
//! - [`in_line`]: the straight strokes in line with an extension line or a leader, which it is
//!   drawn past (SolidCraft's `cad_geom::in_line`);
//! - [`line_family`]: families of parallel dashed lines clipped to a polygon or circular
//!   region with certified contacts, the geometry under a hatch pattern (research 88 PT23);
//! - [`paper_gaps`]: a paper stroke cut around crossings and boxes, extended past its ends and
//!   crossed through a circle's centre, the geometry under a drawing's breaks and centre marks
//!   (research 86 IN1);
//! - [`view_break`]: a view shortened by parallel breaks, its strokes cut there and its break
//!   marks (research 107 S9);
//! - [`dimension`]: a dimension's lines, arrows and grips, and a centre mark's strokes;
//!   [`dimension_snap`]: where its text snaps while it is dragged (S9);
//! - [`text_frame`]: a turned text box and a table's lines (S9);
//! - [`sight`]: a view's line of sight and its turn on paper; [`torus_view`]: a torus as a view
//!   shows it (S9).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod chords;
pub mod dash_phase;
pub mod dimension;
pub mod dimension_snap;
pub mod in_line;
pub mod line_family;
pub mod paper_gaps;
pub mod sight;
pub mod text_frame;
pub mod torus_view;
pub mod view_break;
