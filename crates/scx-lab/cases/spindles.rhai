// Written for solidcorex. Apache-2.0.
// A spindle: the arc of radius 109/6 about (-91/6, 0) from (0, -10) through (3, 0) to (0, 10)
// in the half plane (distance from the axis, height), turned the whole way round its axis: a
// sharp-ended lemon of one face, 20 mm long and 6 mm across, its middle on the origin. Two
// bodies made of spindles, the second the first turned `turn` degrees about z and combined
// with it:
// - `one`: one spindle on z, so the turn is about its own axis and the two are one body whose
//   seams alone differ;
// - `crossed`: a spindle on z joined with one on x;
// - `star`: four spindles in the plane y = 0, on z and leaning 45, 90 and 135 degrees from it;
// - `stars`: the star joined with three copies of it, turned 1, 2 and 3 times `turn`.
// Every body holds the spindle on z, so at `tilt` 0 the operands share it exactly. `tilt`
// leans each body's spindles that much further about y before the turn, given as how far the
// tip of the spindle on z stands off the axis: the shared spindles then stand a hair apart.
// `flip` on turns the moved second body end for end first (about x: at `tilt` 0 the same body).
// `copy` says how the second body is made: `moved`, a copy of the finished first body turned,
// as SolidCraft's Move copies one; `made`, each of its spindles revolved where it stands and
// joined there.
//
// Expected, from geometry alone: every ray from the origin meets each spindle once, farther
// out the nearer it is to that spindle's axis, so the union reaches along each ray as far as
// the spindle with the nearest axis and the common part as far as the farthest. The volumes
// below integrate r^3 / 3 over the nearest axes' cells (Gauss, 40 points a piece, the pieces
// split where the nearest axis changes); a face is one such cell on one half of a spindle, two
// for a spindle (one a tip) wherever its middle is covered:
// - one spindle 309.235462178 (1 face); joined with itself at any turn, the same;
// - crossed 481.598779192; turned 45 and joined 613.154991056 (6 faces); 90, 640.987070661;
// - the star 681.678882643 (8 faces); two stars at 45, 958.578016785 (14 faces); all four at
//   45, 1420.839188280 (26 faces: 13 different axes).
// Tilted, two spindles stand up to 0.77 tilt apart: `one` at turn 45 has 4 faces and volume
// 329.834763001 at tilt 1, 315.492186996 at 0.3, 310.175660878 at 0.045, 309.338899367 at
// 0.005, 309.237106735 at 0.00045 (45 times the zone, 1e-5: two surfaces, never one).
//
// Known: PF7134 (at tilt 0 every body is refused: a spindle and its copy turned about its own
// axis are not seen to be one surface; nor are their NURBS images); PF7135 (at tilt 0.00045 to
// 0.045 the join of two spindles runs without an end, so no test point stands there until it is
// bounded: run it by hand); PF7136 (at tilt 0.1 `one`, and `crossed` at 0.045 and 1, are
// refused; so is a star `made` at 45, where the four spindles touch at one point off the
// coordinate axes).

describe("spindles", "Sharp-ended spindles through one point, crossed and in stars, combined with a copy turned about a spindle's own axis, exactly or a hair off it");

let bodies = choice("bodies", "one", ["one", "crossed", "star", "stars"]);
let turn   = param("turn", 45.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let tilt   = param("tilt", 0.0, #{ min: 0.0, max: 1.0, unit: "mm" });
let op     = choice("op", "union", ["union", "subtract", "intersect"]);
let flip   = choice("flip", "off", ["off", "on"]);
let copy   = choice("copy", "moved", ["moved", "made"]);

// the half profile: the axis, then the arc back through (3, 0)
let lens = arc_polygon([[0.0, 10.0], [0.0, -10.0]], [3.0, 0.0]);
// the lean a tip `tilt` off z makes, degrees (the tip is 10 from the origin)
let lean = asin(tilt / 10.0) * 180.0 / pi();

// the frame of the spindle leaning `a` degrees from z towards x, turned `t` about z
fn along(a, t) {
    let ca = cos_deg(a);
    let sa = sin_deg(a);
    let ct = cos_deg(t);
    let st = sin_deg(t);
    frame([0.0, 0.0, 0.0], [sa * ct, sa * st, ca], [ca * ct, ca * st, -sa])
}

fn body(kind, lens, lean, t) {
    let b = revolved(along(lean, t), lens);
    let more = if kind == "one" { [] } else if kind == "crossed" { [90.0] } else { [45.0, 90.0, 135.0] };
    for a in more {
        b = union(b, revolved(along(lean + a, t), lens));
    }
    b
}

let o = [0.0, 0.0, 0.0];
let kind = if bodies == "stars" { "star" } else { bodies };
let a = body(kind, lens, lean, 0.0);
let from = if flip == "on" { turned(a, o, [1.0, 0.0, 0.0], 180.0) } else { a };
let copies = if bodies == "stars" { 3 } else { 1 };
let out = a;
for k in 1..(copies + 1) {
    let b = if copy == "made" {
        body(kind, lens, lean, turn * k)
    } else {
        turned(from, o, [0.0, 0.0, 1.0], turn * k)
    };
    out = if op == "union" {
        union(out, b)
    } else if op == "subtract" {
        subtract(out, b)
    } else {
        intersect(out, b)
    };
}
if tilt == 0.0 && bodies == "one" && op != "subtract" {
    expect(out, #{ check: "clean", faces: 1 });
} else if tilt == 0.0 && turn == 45.0 && op == "union" {
    let faces = if bodies == "crossed" { 6 } else if bodies == "star" { 14 } else { 26 };
    expect(out, #{ check: "clean", faces: faces });
} else {
    expect(out, #{ check: "clean" });
}
show(out);

sweep("turn", #{ turn: [0.0, 15.0, 45.0, 90.0, 180.0, 300.0], bodies: ["one", "crossed"] });
sweep("op", #{ op: ["union", "subtract", "intersect"], bodies: ["one", "crossed"], flip: ["off", "on"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{});
gate(#{ turn: 90.0 });
gate(#{ bodies: "crossed" });
gate(#{ bodies: "star" });
gate(#{ bodies: "stars" });
