// Written for solidcorex. Apache-2.0.
// A flat sheet and a round one (a strip of a cylinder, R 5, about a line along y) whose lowest
// line lies on the flat, `dip` below it: one is trimmed or split by the other. PF6665, the lab
// case of PF6582 (a SolidCraft trim whose tool only touches the sheet).
// - dip 0: they touch along a line. Nothing passes through, so nothing is cut: the true answer
//   is a refusal;
// - 0 < dip <= 1e-5 (the coincidence): the round sheet dips past the flat and back within what
//   the kernels take for one place: still a touch;
// - dip > 1e-5: it crosses along two lines, a = sqrt(2 R dip - dip^2) either side of the
//   middle, and the sheet is in three pieces.
// Kept areas, exact (each sheet cut is 10 long in y, the tool 12):
// - the flat cut (x from -6 to 8): the side at x > a: 10 (8 - a); the middle: 20 a;
// - the round cut (60 degrees either side of its lowest line), f = acos(1 - dip / R): the side
//   at x > 0: 10 R (pi/3 - f); the middle: 20 R f.
// tests/trim_touch.rs holds the closed forms.

describe("trim_touch", "A flat sheet and a round one that touches it, dips a hair past it or crosses it: one trimmed or split by the other");

let dip   = param("dip", 1.0, #{ min: 0.0, max: 2.0, unit: "mm" });
let sheet_cut = choice("sheet", "flat", ["flat", "round"]);
let op    = choice("op", "trim", ["trim", "split"]);
let keep  = choice("keep", "side", ["side", "middle"]);

let R = 5.0;
let s = sin_deg(60.0);
let c = cos_deg(60.0);
// each sheet from y = -over to 10 + over: the tool runs past the sheet it cuts
let flat = |over| sheet(frame([-6.0, -over, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]), line(14.0), 10.0 + 2.0 * over);
// from its right end down through its lowest line, (0, y, -dip), to its left end
let round_strip = |over| sheet(frame([R * s, -over, R - dip - R * c], [-c, 0.0, -s], [-s, 0.0, c]), arc_path(R, 120.0), 10.0 + 2.0 * over);

let cut_flat = sheet_cut == "flat";
let target = if cut_flat { flat.call(0.0) } else { round_strip.call(0.0) };
let tool = if cut_flat { round_strip.call(1.0) } else { flat.call(1.0) };
// a point well inside the piece kept
let at = if keep == "middle" {
    [0.0, 5.0, if cut_flat { 0.0 } else { -dip }]
} else if cut_flat {
    [7.0, 5.0, 0.0]
} else {
    [R * sin_deg(57.0), 5.0, R - dip - R * cos_deg(57.0)]
};
let out = if op == "trim" { trim(target, tool, [at]) } else { split(target, tool, at) };
expect(out, #{ check: "clean", faces: 1, edges: 4, vertices: 4 });
show(out);

sweep("touch", #{ dip: [0.0, 3e-6, 9e-6, 1.1e-5, 3e-5, 1e-3, 1.0], sheet: ["flat", "round"], op: ["trim", "split"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{});
gate(#{ sheet: "round" });
gate(#{ keep: "middle", op: "split" });
