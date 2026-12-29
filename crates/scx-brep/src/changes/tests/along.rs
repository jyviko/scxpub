// Written for solidcorex. Apache-2.0.
//! What a new entity comes from, where it was made at one of another kind: a face along an edge that
//! came of a face it lies on, an edge on a face made along an edge.

use super::*;

const TOOL: Operand = Operand::from_raw(1);

/// A face with no loops, from `origin`.
fn face(d: &mut Draft, shell: ShellId, origin: Origin) -> FaceId {
    let f = d
        .add_face(FaceRecord::new(plane(0.0), [shell, shell], Vec::new()))
        .unwrap();
    d.derive(f, origin).unwrap();
    f
}

/// A face made along an edge that ran on over a piece lying on a wall, or along such a piece alone,
/// is no piece of the wall: in one edit, over two, and as a tool's.
#[test]
fn a_face_made_along_an_edge_is_no_piece_of_the_wall_the_edge_lies_on() {
    let (mut s, _) = edit_of(2);
    let (wall, e) = (s.faces[0], s.bottom[0]);
    let ends = s.draft.edge(e).unwrap().ends();
    let [on, alone] = [0; 2].map(|_| segment(&mut s.draft, ends));
    for n in [on, alone] {
        s.draft.derive(n, Origin::Face(wall)).unwrap();
    }
    s.draft.merge_edge(on, e).unwrap();
    let along = |d: &mut Draft| [e, alone].map(|x| face(d, s.shell, Origin::Edge(x)));

    let mut once = s.draft.clone();
    let made_once = along(&mut once);
    let (_, once) = done(once);
    let (body, first) = done(s.draft.clone());
    let mut d = body.edit();
    let made = along(&mut d);
    let (after, next) = done(d);
    let two = first.clone().then(next, &after, |o| o);
    for (c, [f, g]) in [(&once, made_once), (&two, made)] {
        assert_eq!(c.faces.origins(f).unwrap().as_slice(), [Origin::Edge(e)]);
        assert_eq!(c.faces.origins(g).unwrap().as_slice(), [Origin::Free]);
        assert_eq!(c.faces.kept(wall), [wall]);
    }

    let (s, before) = edit_of(2);
    let mut d = before.edit();
    let made = [e, alone].map(|x| face(&mut d, s.shell, Origin::Operand(TOOL, x.into())));
    let (after, boolean) = done(d);
    let k = Operand::from_raw(7);
    let joined = Changes::default().join(&first, boolean, &after, k);
    let of = |f| joined.faces.origins(f).unwrap().as_slice().to_vec();
    let along_e = vec![Origin::Operand(k, e.into())];
    assert_eq!(made.map(of), [along_e, vec![Origin::Free]]);
}

/// An edge lying on a face made along an edge, and one made at a vertex cut on it, are no pieces of
/// that edge; nor a vertex on an edge made at a vertex one of that.
#[test]
fn an_edge_on_a_round_is_no_piece_of_the_edge_it_rounds() {
    let (mut s, _) = edit_of(2);
    let e = s.bottom[0];
    let ends = s.draft.edge(e).unwrap().ends();
    let point = |d: &mut Draft, origin: Origin| {
        let at = d.vertex(ends[0]).unwrap().point();
        let v = d.add_vertex(VertexRecord::new(at)).unwrap();
        d.derive(v, origin).unwrap();
        v
    };
    let edge = |d: &mut Draft, origin: Origin| {
        let x = segment(d, ends);
        d.derive(x, origin).unwrap();
        x
    };
    let round = face(&mut s.draft, s.shell, Origin::Edge(e));
    let cut = point(&mut s.draft, Origin::Edge(e));
    let up = edge(&mut s.draft, Origin::Vertex(ends[0]));
    let (body, first) = done(s.draft.clone());
    let mut d = body.edit();
    let on = [Origin::Face(round), Origin::Vertex(cut)].map(|o| edge(&mut d, o));
    let v = point(&mut d, Origin::Edge(up));
    let (after, next) = done(d);
    let two = first.then(next, &after, |o| o);
    for x in on {
        assert_eq!(two.edges.origins(x).unwrap().as_slice(), [Origin::Free]);
    }
    assert_eq!(two.vertices.origins(v).unwrap().as_slice(), [Origin::Free]);
    assert_eq!(two.edges.kept(e), [e]);
}
