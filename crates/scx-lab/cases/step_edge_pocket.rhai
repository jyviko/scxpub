// Written for solidcorex. Apache-2.0.
// A block 20 x 20 x 12 stepped down to z = 6 for x > 8, with a round pocket (radius a, axis at
// (8 - d, 10), floor at z = 2) sunk across the step's floor edge, so the pocket parts that edge
// in two. Both spans are rounded at once with radius r (PF5115, the shape of
// tangency-labs/solidcraft#20515 in planes).
//
// The pocket reaches a - d past the step's wall:
// - r < a - d: each span's round ends on the pocket's wall (two round faces);
// - r > a - d: the round runs on past the pocket, one face with a bite out of its wall side;
// - r = a - d: the round's foot line touches the pocket's wall.
//
// Expected (one closed form for every r): the whole edge rounded, less the pocket. The round
// adds (1 - pi/4) r^2 20, less what of it stands in the pocket; tests/step_edge_pocket.rs.

describe("step_edge_pocket", "A step's floor edge parted by a round pocket, both spans rounded: ending on the pocket's wall or running on past it");

let a = param("a", 1.3, #{ min: 0.5, max: 4.0, unit: "mm" });
let d = param("d", 1.0, #{ min: 0.0, max: 3.0, unit: "mm" });
let r = param("r", 0.6, #{ min: 0.1, max: 4.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round"]);

let up = [0.0, 0.0, 1.0];
let across = [1.0, 0.0, 0.0];
let block = box(frame([0.0, 0.0, 0.0], up, across), 20.0, 20.0, 12.0);
let step = box(frame([8.0, -1.0, 6.0], up, across), 13.0, 22.0, 7.0);
let pocket = cylinder(frame([8.0 - d, 10.0, 2.0], up, across), a, 11.0);
let body = subtract(subtract(block, step), pocket);
// a pocket wider than d parts the step's wall and its floor edge
if a > d + 0.001 {
    expect(body, #{ check: "clean", faces: 11 });
} else {
    expect(body, #{ check: "clean" });
}
show(body);

if blend == "round" {
    let out = round(body, between(face(step, "-x"), face(step, "-z")), r);
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("size", #{ r: [0.1, 0.2, 0.25, 0.29, 0.3, 0.31, 0.6, 1.0, 2.0, 4.0] });
sweep("grid", #{ a: [1.3, 2.5, 4.0], d: [0.0, 1.0], r: [0.25, 0.6, 1.0, 2.0] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{});
gate(#{ r: 0.25 });
gate(#{ r: 1.0 });
