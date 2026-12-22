// Written for solidcorex. Apache-2.0.
//! How thick the film between two NURBS faces read as one place is, proved (row PF6815).
//!
//! No closed form bounds two nets ([`crate::guard::pair_depth`] reads the other kinds), and
//! two whole faces overhang each other, so neither's distance from the other's surface says
//! anything of the film. What the build makes one place are draft pieces: the imprint has cut
//! both faces at each other's edges, seams included, and the classification read each piece
//! on its partner. So a film is bounded piece against piece, before the selection removes
//! any:
//!
//! - **Matched pieces.** A piece of `a`'s face read on `b`'s and one of `b`'s read on `a`'s
//!   are matched where their rims are the same draft edges, loop for loop, in one cyclic
//!   order and one sense (turned over for opposite normals, so that both lie on one side of
//!   every edge). A rim the imprint missed on one side (a hole, an overhang) leaves them
//!   unmatched. A piece with no rim, or using an edge or a vertex twice (a closed wall's
//!   seam), says too little by its rim and is left unmatched, as is one of two alike.
//! - **Both ways.** Every point of either piece is proved within the resolution of the other
//!   piece itself, its trim included ([`SheetCover`]); the film is the larger. One way alone
//!   would miss a spike narrower than the bound.
//!
//! A film answers only for its own pieces ([`NetFilms`]): asked at an edge, a point or a
//! piece, never for a pair of faces. What is not proved stays as thick as it may be, and the
//! guard refuses it as before.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, Face, FaceId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_surface::{CoverError, SheetCover, Surface};

use crate::cells::{Labels, Rule};
use crate::classify::Classes;
use crate::error::{BooleanDefect, BooleanError, NurbsSite};
use crate::faceface::{Coincidence, FaceFace};
use crate::geom::{Operands, Side};
use crate::imprint::Imprint;

pub(crate) type Piece<'a> = Face<'a, scx_brep::Drafting<'a>>;

/// The film between one matched pair of pieces.
#[derive(Debug, Clone)]
struct NetFilm {
    /// `a`'s face, then `b`'s.
    faces: [FaceId; 2],
    /// Their matched pieces.
    pieces: [FaceId; 2],
    /// The points the guard asks the pair at ([`crate::guard::coincident_at`]) proved inside
    /// `a`'s piece.
    points: Vec<Point3>,
    /// The largest distance of either piece from the other, proved.
    bound: f64,
}

/// The films proved between matched pieces of coincident NURBS faces (module docs).
#[derive(Debug, Clone, Default)]
pub(crate) struct NetFilms {
    films: Vec<NetFilm>,
    /// For each pair with a film, the edges both its faces have a piece of one place on, all
    /// of it matched, for the pieces using that edge: elsewhere the pair may part unproved.
    edges: BTreeMap<[FaceId; 2], BTreeSet<EdgeId>>,
    /// The draft edge of each stage-4 lying piece ([`Imprint::lying`]), where a film is held.
    lying: Vec<Option<EdgeId>>,
}

impl NetFilms {
    /// The film of `faces` along the lying piece `i` of [`FaceFace::lying`]: the largest of the pair's films, where
    /// every piece the pair could stand apart between there is matched.
    pub(crate) fn at_lying(&self, faces: [FaceId; 2], i: usize) -> Option<f64> {
        let e = (*self.lying.get(i)?)?;
        self.edges
            .get(&faces)
            .is_some_and(|es| es.contains(&e))
            .then(|| self.largest(faces))
    }

    /// The film of `faces` at `p`, one of the points the guard asks the pair at.
    pub(crate) fn at_point(&self, faces: [FaceId; 2], p: Point3) -> Option<f64> {
        self.films
            .iter()
            .any(|f| f.faces == faces && f.points.contains(&p))
            .then(|| self.largest(faces))
    }

    /// The film between the piece `f` of one operand and the other's face `g`.
    pub(crate) fn of_piece(&self, side: Side, f: FaceId, g: FaceId) -> Option<f64> {
        let (own, other) = match side {
            Side::A => (0, 1),
            Side::B => (1, 0),
        };
        self.films
            .iter()
            .find(|x| x.pieces.get(own) == Some(&f) && x.faces.get(other) == Some(&g))
            .map(|x| x.bound)
    }

    /// The largest film of the pair's matched pieces: what its kept edges are recorded off by.
    fn largest(&self, faces: [FaceId; 2]) -> f64 {
        self.films
            .iter()
            .filter(|f| f.faces == faces)
            .fold(0.0, |m, f| m.max(f.bound))
    }
}

/// Reads the films of `ff`'s coincident pairs of two nets where the selection could lose a
/// wall between them ([`crate::guard::may_lose`]), from the draft before it drops a piece.
///
/// # Errors
///
/// The budget's end and the operation's stop; a search's defect.
// perf: for a coincident pair of two unlike nets the selection could lose a wall between, one
// foot and one cover per matched piece each way (31 to 65 boxes at 1e-8 apart, at most 4096).
#[expect(clippy::too_many_arguments, reason = "the build's read-only context")]
pub(crate) fn net_films(
    ops: Operands<'_>,
    ff: &FaceFace,
    m: &Imprint,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NetFilms, BooleanError> {
    let mut out = NetFilms::default();
    let mut seen = BTreeSet::new();
    for c in &ff.coincident {
        let (Some(fa), Some(fb)) = (ops.a.face(c.faces[0]), ops.b.face(c.faces[1])) else {
            continue;
        };
        let nets = matches!(
            (fa.surface(), fb.surface()),
            (Surface::Nurbs(_), Surface::Nurbs(_))
        );
        if !nets
            || fa.surface() == fb.surface()
            || !seen.insert(c.faces)
            || !crate::guard::may_lose(ops, c.faces, rule, labels)?
        {
            continue;
        }
        pair_films(ops, m, cls, c, &mut out, budget, stop)?;
    }
    if !out.films.is_empty() {
        out.lying.clone_from(&m.lying);
    }
    Ok(out)
}

/// The films of one pair's matched pieces, added to `out`.
fn pair_films(
    ops: Operands<'_>,
    m: &Imprint,
    cls: &Classes,
    c: &Coincidence,
    out: &mut NetFilms,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let [fa, fb] = c.faces;
    let read = |side: Side, of: FaceId, on: FaceId| -> Vec<FaceId> {
        let all = m.pieces.get(&(side, of)).into_iter().flatten();
        all.copied()
            .filter(|p| cls.read_on.get(p) == Some(&on))
            .collect()
    };
    let rims = |pieces: Vec<FaceId>, turned: bool| -> Vec<(FaceId, Option<Rim>)> {
        pieces
            .into_iter()
            .map(|p| (p, m.draft.face(p).and_then(|f| rim(f, turned))))
            .collect()
    };
    let of_a = rims(read(Side::A, fa, fb), false);
    let of_b = rims(read(Side::B, fb, fa), !c.same);
    let zone = ops.a.resolution().zone().mm();
    let before = out.films.len();
    for (pa, ra) in &of_a {
        let Some(ra) = ra else {
            continue;
        };
        let same = |x: &&(FaceId, Option<Rim>)| x.1.as_ref() == Some(ra);
        let mut mates = of_b.iter().filter(same);
        let (Some(&(pb, _)), None, 1) =
            (mates.next(), mates.next(), of_a.iter().filter(same).count())
        else {
            continue;
        };
        stop.check()?;
        let (Some(a), Some(b)) = (m.draft.face(*pa), m.draft.face(pb)) else {
            continue;
        };
        let Some(bound) = apart([(a, fa), (b, fb)], zone, budget, stop)? else {
            continue;
        };
        let points = crate::guard::coincident_at(c, false)
            .into_iter()
            .filter(|&uv| a.contains_uv(uv) == Some(UvSide::Inside))
            .map(|uv| a.surface().point(uv))
            .collect();
        out.films.push(NetFilm {
            faces: c.faces,
            pieces: [*pa, pb],
            points,
            bound,
        });
    }
    let found = out.films.get(before..).unwrap_or_default();
    if found.is_empty() {
        return Ok(());
    }
    // An edge both faces have an unmatched piece on: the pair may stand apart beside it by
    // more than was read.
    let edges = |side: Side, of: FaceId, k: usize| {
        let (mut matched, mut bare) = (BTreeSet::new(), BTreeSet::new());
        for &p in m.pieces.get(&(side, of)).into_iter().flatten() {
            let to = if found.iter().any(|f| f.pieces.get(k) == Some(&p)) {
                &mut matched
            } else {
                &mut bare
            };
            if let Some(f) = m.draft.face(p) {
                to.extend(f.uses().map(|u| u.record().edge));
            }
        }
        (matched, bare)
    };
    let ((on_a, bare_a), (on_b, bare_b)) = (edges(Side::A, fa, 0), edges(Side::B, fb, 1));
    let proved = on_a
        .intersection(&on_b)
        .copied()
        .filter(|e| !(bare_a.contains(e) && bare_b.contains(e)))
        .collect();
    out.edges.insert(c.faces, proved);
    Ok(())
}

/// A piece's rim: each loop's edges with their senses in order, from its least edge, the
/// loops ascending.
pub(crate) type Rim = Vec<Vec<(EdgeId, bool)>>;

/// The rim of `f`, `turned` over as seen from its other side: its loops run backwards, each
/// edge used the other way. `None` for one that does not tell its piece alone: no loop, an
/// edge or a vertex used twice, an edge that is a point.
pub(crate) fn rim(f: Piece<'_>, turned: bool) -> Option<Rim> {
    let (mut edges, mut ends) = (BTreeSet::new(), BTreeSet::new());
    let mut out = Rim::new();
    for l in f.loops() {
        let mut walk = Vec::new();
        for u in l.uses() {
            let e = u.record().edge;
            let whole = edges.insert(e) && ends.insert(u.start()?.id());
            if !whole {
                return None;
            }
            walk.push((e, (u.record().sense == Sense::Forward) != turned));
        }
        if turned {
            walk.reverse();
        }
        let first = walk.iter().enumerate().min_by_key(|(_, (e, _))| *e)?.0;
        walk.rotate_left(first);
        out.push(walk);
    }
    out.sort_unstable();
    (!out.is_empty()).then_some(out)
}

/// The largest distance of either piece from the other, each with its operand's face, proved
/// at most `aim`; tightened once both ways are proved. `None` where one is not.
pub(crate) fn apart(
    pieces: [(Piece<'_>, FaceId); 2],
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let [a, b] = pieces;
    let ways = [(a, b, Side::B), (b, a, Side::A)];
    let mut sides = [
        (a.0.cell_sides(), b.0.cell_sides()),
        (b.0.cell_sides(), a.0.cell_sides()),
    ];
    let mut covers = Vec::with_capacity(2);
    for (((s, _), (g, of), side), (own, partner)) in ways.into_iter().zip(&mut sides) {
        let (Some(uv), Some(window)) = (enclosure(s), enclosure(g)) else {
            return Ok(None);
        };
        budget.charge(1)?;
        let near = g
            .surface()
            .invert(
                s.surface().point(uv.mid()),
                None,
                Some(&window),
                budget,
                stop,
            )
            .map_err(|e| BooleanError::of_surface(e, side.operand(), of, NurbsSite::SurfaceFoot))?
            .into_foot()
            .at;
        let cover = SheetCover::prove(
            s.surface(),
            (uv, near),
            g.surface(),
            aim,
            &mut |x| told(own.side_of(*x)),
            &mut |x| told(partner.side_of(*x)),
            budget,
            stop,
        )
        .map_err(cover_error)?;
        let Some(cover) = cover else {
            return Ok(None);
        };
        covers.push(cover);
    }
    let mut most: f64 = 0.0;
    for (cover, (own, partner)) in covers.iter_mut().zip(&mut sides) {
        cover
            .tighten(
                TIGHT * aim,
                &mut |x| told(own.side_of(*x)),
                &mut |x| told(partner.side_of(*x)),
                budget,
                stop,
            )
            .map_err(cover_error)?;
        most = most.max(cover.bound());
    }
    Ok(Some(most))
}

/// A bound this small a part of the resolution is not tightened further.
const TIGHT: f64 = 0.01;

fn enclosure(f: Piece<'_>) -> Option<Extent2d> {
    f.uv_enclosure().or_else(|| f.uv_box())
}

/// A box proved in the piece (`true`) or off it (`false`); `None` for one that may meet its
/// rim or is not told.
fn told(side: Option<UvSide>) -> Option<bool> {
    match side? {
        UvSide::Inside => Some(true),
        UvSide::Outside => Some(false),
        UvSide::Near => None,
    }
}

fn cover_error(e: CoverError) -> BooleanError {
    match e {
        CoverError::Exhausted(x) => x.into(),
        CoverError::Stopped(x) => x.into(),
    }
}
