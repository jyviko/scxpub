// Written for solidcorex. Apache-2.0.
//! A turned text box on a drawing plane whose y runs down, as the board and drawing files that
//! use one write their coordinates, and the lines of a table of such boxes (PF5075, research 107
//! slice S9; SolidCraft's `cad_geom::annotation`). The importers choose which justification and
//! which lines a file asks for; the places are worked out here.
//!
//! | SolidCraft (`cad_geom::annotation`) | here |
//! |---|---|
//! | `TextFrame::turned` then `include` | [`TextFrame::around`]: a frame always reaches somewhere |
//! | `extent` `[s0, s1, t0, t1]` | an [`Extent2d`], x along the text and y down its lines |
//! | `anchor`'s margins `[left, top, right, bottom]` and pair | [`Margins`], [`Anchor`] |
//! | `on_axes_of`, `at`, `corners`, `table_lines`, `TableLines`, `Align` | the same names |
//! | `Line` | [`TableLine`] |
//! | `dimension_lines` | [`crate::dimension::dimension_lines`] |

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};

/// Two edges of a table closer than this are one (the pin's).
const NEAR: f64 = 1e-6;

/// Where text sits along one of its box's axes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Align {
    /// Where the text starts: the box's left side (its right one for mirrored text), or its top.
    Start,
    /// Halfway between the margins.
    Middle,
    /// Where the text ends: the box's right side (its left one for mirrored text), or its
    /// bottom.
    End,
}

impl Align {
    fn between(self, start: f64, end: f64) -> f64 {
        match self {
            Self::Start => start,
            Self::Middle => f64::midpoint(start, end),
            Self::End => end,
        }
    }
}

/// How far text keeps off each side of its box. One that is not finite and above 0 is none.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Margins {
    /// Off the left side.
    pub left: f64,
    /// Off the top.
    pub top: f64,
    /// Off the right side.
    pub right: f64,
    /// Off the bottom.
    pub bottom: f64,
}

/// Where text is written in its box.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Anchor {
    /// The point it is written from.
    pub at: Point2,
    /// The width between the margins, which its lines wrap to.
    pub width: f64,
}

/// A text box: the way its text runs, and its extent along the text (x) and down its lines (y).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TextFrame {
    along: UnitVec2,
    extent: Extent2d,
}

/// `lo..hi` less `a` at its start and `b` at its end; its middle where nothing is left.
fn inset(lo: f64, hi: f64, a: f64, b: f64) -> (f64, f64) {
    let [a, b] = [a, b].map(|m| if m.is_finite() && m > 0.0 { m } else { 0.0 });
    if lo + a <= hi - b {
        (lo + a, hi - b)
    } else {
        let middle = f64::midpoint(lo, hi);
        (middle, middle)
    }
}

impl TextFrame {
    /// The least box round `points` for text turned `degrees` counter-clockwise as seen, so
    /// clockwise in the numbers of a plane whose y runs down. `None` for no points, or a point
    /// or an angle that is not finite.
    #[must_use]
    pub fn around(degrees: f64, points: impl IntoIterator<Item = Point2>) -> Option<Self> {
        let (sin, cos) = fmath::sincosd(degrees);
        Self::along(Vec2::new(cos, -sin).normalized()?, points)
    }

    fn along(along: UnitVec2, points: impl IntoIterator<Item = Point2>) -> Option<Self> {
        let down = along.perp();
        let on_axes = |p: Point2| {
            let v = p.to_vec();
            Point2::new(v.dot(*along), v.dot(*down))
        };
        let points: Vec<Point2> = points.into_iter().map(on_axes).collect();
        let extent = Extent2d::hull(points.iter().copied())?;
        points
            .iter()
            .all(|p| p.is_finite())
            .then_some(Self { along, extent })
    }

    /// How far it reaches along its text (x) and down its lines (y).
    #[must_use]
    pub const fn extent(&self) -> Extent2d {
        self.extent
    }

    /// The point `s` along the text and `t` down its lines.
    #[must_use]
    pub fn at(&self, s: f64, t: f64) -> Point2 {
        (*self.along * s + *self.along.perp() * t).to_point()
    }

    /// Its corners, round from where its text starts: along the text first, then down.
    #[must_use]
    pub fn corners(&self) -> [Point2; 4] {
        let (low, high) = (self.extent.min(), self.extent.max());
        [
            self.at(low.x, low.y),
            self.at(high.x, low.y),
            self.at(high.x, high.y),
            self.at(low.x, high.y),
        ]
    }

    /// The least box on `axes`' axes that holds this one. `None` where a corner is not finite.
    #[must_use]
    pub fn on_axes_of(&self, axes: &Self) -> Option<Self> {
        Self::along(axes.along, self.corners())
    }

    /// Where text aligned `along` its line and `down` its lines is written, inside `margins`.
    /// `mirrored` text runs the other way, so it starts at the box's right side; the margins stay
    /// on their sides. Margins wider than the box leave the text on its middle.
    #[must_use]
    pub fn anchor(&self, margins: Margins, along: Align, down: Align, mirrored: bool) -> Anchor {
        let (low, high) = (self.extent.min(), self.extent.max());
        let (s0, s1) = inset(low.x, high.x, margins.left, margins.right);
        let (t0, t1) = inset(low.y, high.y, margins.top, margins.bottom);
        let (start, end) = if mirrored { (s1, s0) } else { (s0, s1) };
        Anchor {
            at: self.at(along.between(start, end), down.between(t0, t1)),
            width: s1 - s0,
        }
    }
}

/// A line of a table: straight, or its closed outline.
#[derive(Debug, Clone, PartialEq)]
pub struct TableLine {
    /// The points it runs through.
    pub points: Vec<Point2>,
    /// Whether it goes back to its first point.
    pub closed: bool,
    /// How wide it is drawn.
    pub width: f64,
}

/// How wide a table's lines are drawn, `None` for those it does not draw.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct TableLines {
    /// The line round the table.
    pub outline: Option<f64>,
    /// The line under its first row: as [`TableLines::rows`] where `None`.
    pub header: Option<f64>,
    /// The lines between its rows.
    pub rows: Option<f64>,
    /// The lines between its columns.
    pub cols: Option<f64>,
}

/// The lines of the table in the box `table`, each of `cells` an extent on that box's axes: the
/// outline, then for each cell the line on its right and the one under it, but where the outline
/// is. So no line crosses a merged cell.
#[must_use]
pub fn table_lines(table: &TextFrame, cells: &[Extent2d], widths: TableLines) -> Vec<TableLine> {
    let (top, right, bottom) = (
        table.extent.y_min(),
        table.extent.x_max(),
        table.extent.y_max(),
    );
    let at_top = |cell: &Extent2d| (cell.y_min() - top).abs() <= NEAR;
    // The first row ends at the nearest bottom of a cell that starts at the top: a taller cell
    // there is merged with the rows below.
    let first_row = cells
        .iter()
        .filter(|cell| at_top(cell))
        .map(Extent2d::y_max)
        .fold(f64::INFINITY, f64::min);
    let mut lines = Vec::new();
    if let Some(width) = widths.outline {
        lines.push(TableLine {
            points: table.corners().to_vec(),
            closed: true,
            width,
        });
    }
    let straight = |from: Point2, to: Point2, width: f64| TableLine {
        points: vec![from, to],
        closed: false,
        width,
    };
    for cell in cells {
        let (low, high) = (cell.min(), cell.max());
        let far_side = [table.at(high.x, low.y), table.at(high.x, high.y)];
        let under = [table.at(low.x, high.y), table.at(high.x, high.y)];
        if let Some(width) = widths.cols
            && high.x < right - NEAR
        {
            let [from, to] = far_side;
            lines.push(straight(from, to, width));
        }
        let in_first_row = at_top(cell) && (high.y - first_row).abs() <= NEAR;
        let row = if in_first_row {
            widths.header.or(widths.rows)
        } else {
            widths.rows
        };
        if let Some(width) = row
            && high.y < bottom - NEAR
        {
            let [from, to] = under;
            lines.push(straight(from, to, width));
        }
    }
    lines
}
