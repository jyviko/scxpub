// Written for solidcorex. Apache-2.0.
// A slab 40 x 40 x 5 with a post, a notch, an L-shaped boss or an L-shaped pocket, its edges
// rounded or chamfered `r` in one blend (PF7198).
//
// At a notch's corner a concave upright meets two convex top edges, and its round comes
// first; at a post's foot a convex upright meets two concave foot edges, and the foot turns
// about the rounded upright. With both in one blend each place keeps its own order; in the
// L shapes the two kinds of corner hang together.
// Expected: the closed forms of crates/scx-blend/tests/pass_order.rs, the pin's volumes too.

describe("both_bends_round", "A notch, posts, an L boss or an L pocket on a slab: rounds of both bends in one blend, each corner in its own order");

let shape = choice("shape", "post_notch", ["post_notch", "l_boss", "l_pocket", "pocket_post"]);
let blend = choice("blend", "round", ["none", "round", "chamfer"]);
let edges = choice("edges", "no_post_top", ["no_post_top", "all"]);
let px    = param("px", 0.0, #{ min: -10.0, max: 3000.0, unit: "mm" });
let py    = param("py", 0.0, #{ min: -10.0, max: 6.0, unit: "mm" });
let r     = param("r", 1.0, #{ min: 0.25, max: 2.5, unit: "mm" });

let up = [0.0, 0.0, 1.0];
let far = px > 100.0;
let slab = box(frame([-20.0, -20.0, -5.0], up), if far { px + 40.0 } else { 40.0 }, 40.0, 5.0);
fn around(b, z) {
    let o = [];
    for s in ["-x", "+x", "-y", "+y"] { o.push(between(face(b, s), z)); }
    o
}
fn uprights(b) {
    [between(face(b, "-x"), face(b, "-y")), between(face(b, "-y"), face(b, "+x")),
     between(face(b, "+x"), face(b, "+y")), between(face(b, "+y"), face(b, "-x"))]
}

let body = slab;
let picks = [];
if shape == "post_notch" {
    let notch = box(frame([10.0, 10.0, -6.0], up), if far { 10.0 } else { 20.0 }, 20.0, 12.0);
    let post = box(frame([px - 3.0, py - 3.0, -1.0], up), 6.0, 6.0, 9.0);
    body = union(subtract(slab, notch), post);
    picks = [between(face(notch, "-x"), face(notch, "-y")), between(face(notch, "-x"), face(slab, "+z")),
             between(face(notch, "-y"), face(slab, "+z"))] + uprights(post) + around(post, face(slab, "+z"));
    if edges == "all" { picks += around(post, face(post, "+z")); }
} else if shape == "pocket_post" {
    let pocket = box(frame([-8.0, -8.0, -3.0], up), 16.0, 16.0, 9.0);
    let post = box(frame([-3.0, -3.0, -4.0], up), 6.0, 6.0, 9.0);
    let floor = face(pocket, "-z");
    body = union(subtract(slab, pocket), post);
    picks = uprights(pocket) + around(pocket, floor) + around(pocket, face(slab, "+z"))
          + uprights(post) + around(post, floor);
    if edges == "all" { picks += around(post, face(post, "+z")); }
} else {
    let boss = shape == "l_boss";
    let square = box(frame([px - 6.0, -6.0, if boss { -1.0 } else { -3.0 }], up), 12.0, 12.0, 9.0);
    let quarter = box(frame([px, 0.0, -4.0], up), 20.0, 20.0, 14.0);
    let l = subtract(square, quarter);
    body = if boss { union(slab, l) } else { subtract(slab, l) };
    let low = if boss { face(slab, "+z") } else { face(square, "-z") };
    let high = if boss { face(square, "+z") } else { face(slab, "+z") };
    picks = [between(face(quarter, "-x"), face(quarter, "-y")), between(face(square, "-x"), face(square, "-y")),
             between(face(square, "-y"), face(square, "+x")), between(face(square, "+x"), face(quarter, "-y")),
             between(face(quarter, "-x"), face(square, "+y")), between(face(square, "+y"), face(square, "-x"))];
    for s in [face(square, "-x"), face(square, "-y"), face(square, "+x"), face(square, "+y"), face(quarter, "-x"), face(quarter, "-y")] {
        picks.push(between(s, low));
        picks.push(between(s, high));
    }
}

show(if blend == "none" { body } else if blend == "round" { round(body, picks, r) } else { chamfer(body, picks, r) });

sweep("shape", #{ shape: ["post_notch", "l_boss", "l_pocket", "pocket_post"], blend: ["round", "chamfer"], edges: ["no_post_top", "all"] });
sweep("size", #{ shape: ["post_notch", "l_boss", "l_pocket"], r: [0.25, 0.5, 1.0, 1.5, 2.0] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{});
gate(#{ px: 6.0, py: 6.0 });
gate(#{ shape: "l_boss" });
gate(#{ shape: "l_pocket" });
gate(#{ shape: "pocket_post" });
