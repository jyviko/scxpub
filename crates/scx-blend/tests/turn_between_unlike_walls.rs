// Written for solidcorex. Apache-2.0.
//! Two rounds of one radius at a turn whose two edges share no wall, the walls above and below
//! them leaning by unlike angles: the rounds' axes pass apart, and their seam stands off the
//! mitre plane.
//!
//! The bar's section in `(y, z)` is the wedge at the origin between the walls through
//! `-LOW` and `-HIGH`, squared off behind. It runs along `x` from `-L` to 0, then on to `L`
//! moving by `-k` in `y` for each unit of `x`.
//!
//! **Truth.** At each height `z` the bar's outer wall stands at `Y(z)`, the first round at
//! `Y1(z)` and the second at `Y2(z) - k x`, and what lies past either round is taken: in all
//! `L (S1 + S2) + the integral of (Y1 - Y2)^2 / (2 k)`, `S1` and `S2` the areas the rounds take
//! from a section across `x`, closed forms. An end folded at `z = FOLD`, its lower face going back
//! by `b` for each unit down, takes `the integral of b (FOLD - z) (Y - Y1)` under the fold less.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use crate::two_end_faces::{close, edge_at, polyhedron, sound, vol};

const L: f64 = 7.0;
/// How far the bar goes behind the edges.
const BACK: f64 = 5.0;
/// The wall under the edges and the one over them, as `y` and `z` from the edge.
const LOW: [f64; 2] = [0.9, -2.1];
const HIGH: [f64; 2] = [1.5, 1.7];
/// Where the near end is folded, between the first round's two feet.
const FOLD: f64 = -0.15;

/// The bar, its walls through `-low` and `-high` in `y`; its near end folded, the lower face
/// going back by `fold`, or flat.
fn bar([low, high]: [[f64; 2]; 2], k: f64, fold: Option<f64>) -> Brep {
    let section = [
        [0.0, 0.0],
        [-high[0], high[1]],
        [-BACK, high[1]],
        [-BACK, low[1]],
        [-low[0], low[1]],
    ];
    let mut points: Vec<Point3> = [(-L, 0.0), (0.0, 0.0), (L, -k * L)]
        .into_iter()
        .flat_map(|(x, by)| section.map(|[y, z]| Point3::new(x, y + by, z)))
        .collect();
    let n = section.len();
    let mut faces: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (2 * n..3 * n).collect()];
    for part in [0, n] {
        for i in 0..n {
            let j = (i + 1) % n;
            faces.push([i, j, j + n, i + n].map(|q| q + part).to_vec());
        }
    }
    if let Some(by) = fold {
        let (on_low, on_back) = (points.len(), points.len() + 1);
        points.push(Point3::new(-L, -low[0] * FOLD / low[1], FOLD));
        points.push(Point3::new(-L, -BACK, FOLD));
        for i in [3, 4] {
            points[i] = Point3::new(-L + by * (FOLD - low[1]), points[i].y, low[1]);
        }
        faces[0] = vec![on_back, 2, 1, 0, on_low];
        faces.push(vec![4, 3, on_back, on_low]);
        // the fold's ends last: a face's plane is read at its first corner, theirs may be hollow
        for face in &mut faces {
            if face[..] == [2, 3, 3 + n, 2 + n] {
                *face = vec![3, 3 + n, 2 + n, 2, on_back];
            } else if face[..] == [4, 0, n, 4 + n] {
                *face = vec![0, n, 4 + n, 4, on_low];
            }
        }
    }
    let faces: Vec<&[usize]> = faces.iter().map(Vec::as_slice).collect();
    polyhedron(&points, &faces)
}

/// The round in the section square to an edge whose walls stand at `scale` times their `y`: its
/// centre, and the area it takes.
fn rolled(walls: [[f64; 2]; 2], scale: f64, r: f64) -> ([f64; 2], f64) {
    let [t0, t1] = walls.map(|[y, z]| {
        let (y, long) = (-scale * y, fmath::hypot(scale * y, z));
        [y / long, z / long]
    });
    // half the wedge's angle: the walls' directions lie either side of the bisector by it
    let half = 0.5 * fmath::acos(t0[0] * t1[0] + t0[1] * t1[1]);
    let to = r / fmath::sin(half);
    let mid = [t0[0] + t1[0], t0[1] + t1[1]];
    let long = fmath::hypot(mid[0], mid[1]);
    let turn = core::f64::consts::FRAC_PI_2 - half;
    (
        mid.map(|c| c * to / long),
        r * r * (fmath::tan(turn) - turn),
    )
}

/// What the two rounds of `r` take, the near end's lower face going `back`.
fn taken(walls: [[f64; 2]; 2], k: f64, r: f64, back: f64) -> f64 {
    let along = fmath::hypot(k, 1.0);
    let [(c1, s1), (c2, s2)] = [1.0, 1.0 / along].map(|scale| rolled(walls, scale, r));
    // where each round stands at height `z`: on its circle between its feet, else on the wall
    let at = |z: f64, c: [f64; 2], scale: f64| {
        let wall = if z < 0.0 { walls[0] } else { walls[1] };
        let y = -scale * wall[0] * z / wall[1];
        let long = fmath::hypot(scale * wall[0], wall[1]);
        // the foot of the centre on the wall
        let foot = (-scale * wall[0] * c[0] + wall[1] * c[1]) / long * wall[1] / long;
        let on = if z.abs() < foot.abs() {
            c[0] + (r * r - (z - c[1]) * (z - c[1])).max(0.0).sqrt()
        } else {
            y
        };
        on / scale
    };
    let n = 20_000;
    let step = 2.0 * r / f64::from(n);
    let apart: f64 = (0..n)
        .map(|i| {
            let z = (f64::from(i) + 0.5) * step - r;
            let gap = at(z, c1, 1.0) - at(z, c2, 1.0 / along);
            gap * gap
        })
        .sum();
    let under = (FOLD + r) / f64::from(n);
    let folded: f64 = (0..n)
        .map(|i| {
            let z = (f64::from(i) + 0.5) * under - r;
            let wall = -walls[0][0] * z / walls[0][1];
            back * (FOLD - z) * (wall - at(z, c1, 1.0))
        })
        .sum();
    L * (s1 + s2 * along) + apart * step / (2.0 * k) - folded * under
}

fn edges(body: &Brep, k: f64) -> Vec<EdgeId> {
    [
        Point3::new(-0.5 * L, 0.0, 0.0),
        Point3::new(0.5 * L, -0.5 * k * L, 0.0),
    ]
    .map(|q| edge_at(body, q))
    .to_vec()
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let stop = scx_num::budget::Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx)
}

/// The rounds build and take what they should; whether their seam is a flat one.
fn builds(walls: [[f64; 2]; 2], k: f64, r: f64, back: Option<f64>) -> bool {
    let body = bar(walls, k, back);
    sound(&body);
    let made = round(&body, edges(&body, k), r)
        .unwrap_or_else(|e| panic!("{walls:?} {k} {r} {back:?}: {e} {e:?}"))
        .done
        .body;
    sound(&made);
    close(
        vol(&body) - vol(&made),
        taken(walls, k, r, back.unwrap_or(0.0)),
    );
    made.edges().any(|e| {
        matches!(e.shape(), scx_brep::EdgeShape::Curve { curve: Curve::Ellipse(c), .. }
            if c.frame().origin().x.abs() < r)
    })
}

/// Slight and wide turns, at radii whose axes pass from 1e-5 to 1e-2 apart (once refused as too
/// near straight to place the mitre, or as axes that do not meet).
#[test]
fn rounds_whose_axes_pass_apart_meet_in_their_own_section() {
    for (k, r) in [(0.03, 0.7), (0.05, 0.7), (0.05, 0.3), (0.3, 0.7)] {
        builds([LOW, HIGH], k, r, None);
    }
}

/// The limit: walls that lean alike, whose rounds' axes meet and whose seam is the mitre's flat
/// one.
#[test]
fn rounds_between_walls_that_lean_alike_meet_in_a_flat_seam() {
    let up = [LOW[0], -LOW[1]];
    for (k, r) in [(0.05, 0.7), (0.3, 0.7)] {
        assert!(builds([LOW, up], k, r, None), "{k}");
    }
}

/// The rounds end on a wall folded within their depth, cut there by each of its faces in turn
/// (once refused: the turn's four edges kept the end from the trim that cuts a lone round).
#[test]
fn rounds_that_turn_end_on_a_folded_wall() {
    let up = [LOW[0], -LOW[1]];
    for walls in [[LOW, HIGH], [LOW, up]] {
        for back in [0.6, -0.3] {
            builds(walls, 0.05, 0.7, Some(back));
        }
    }
}
