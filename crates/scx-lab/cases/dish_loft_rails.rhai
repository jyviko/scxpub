// Written for solidcorex. Apache-2.0.
// A shallow flared dish: a loft through four level squares on guide rails up its corners, its
// middle starting level (PF7396).
//
// The squares are centred on the z axis at heights z(k) = rise (k/3)^3, k = 0..3, the first
// 10 mm half-side; each corner stands 10 mm from the corner below, so the loft's parameter is
// 0, 1/3, 2/3, 1 and its middle rises as rise v^3: at the first section it stands still, and
// the loft has no direction of its own there. The sections' planes say which way they face,
// and the next section which way up.
//
//   rise   the last square's height (mm). At 0.5 and 0.9 scx found no direction at the first
//          section and refused the loft; at 5 it built.
//   rails  how many corners have a rail, a polyline through that corner of every section, in
//          the order (-,-), (+,+), (+,-), (-,+). solidcore refuses one and two.
//   wires  how a section is drawn: pieces, its four sides; nurbs, one NURBS curve round it.
//   down   on: the sections given last to first, so the middle stands still at the last one.
//
// Truth with four rails: a station is a square on a level plane with its corners on the rails,
// so the solid is three frustums stacked,
//   V = sum over k of dz (A(k) + A(k+1) + sqrt(A(k) A(k+1))) / 3, A = (2 h)^2:
// 1320.001268 at rise 0.5, 2375.066214 at 0.9, 12965.669411 at 5. A smooth skin rounds the two
// rims between the frustums: the loft holds the rails, polylines that turn there, within its
// tolerance (1e-4 of its size, some 9e-3 mm), and the volume comes out a little off (scx 2.50 mm3
// at rise 0.5, solidcore 2.19).
//
// Counts: each side makes one wall and two caps close them, 6 faces, 12 edges, however a
// section is drawn: one nurbs curve round it is cut at the square's corners.

describe("dish_loft_rails", "Shallow dish lofted through four level squares on corner rails, its middle starting level");

let rise  = param("rise", 0.5, #{ min: 0.05, max: 12.0, unit: "mm" });
let rails = param("rails", 4.0, #{ min: 1.0, max: 4.0 });
let wires = choice("wires", "pieces", ["pieces", "nurbs"]);
let down  = choice("down", "off", ["off", "on"]);

let up = [0.0, 0.0, 1.0];
let ahead = [1.0, 0.0, 0.0];
let z = [];
let h = [10.0];
for k in 0..4 {
    let v = k / 3.0;
    z.push(rise * v * v * v);
    if k > 0 {
        let dz = z[k] - z[k - 1];
        h.push(h[k - 1] + sqrt((100.0 - dz * dz) / 2.0));
    }
}

let frames = [];
let squares = [];
let corners = [[-1.0, -1.0], [1.0, 1.0], [1.0, -1.0], [-1.0, 1.0]];
let guides = [];
for c in 0..4 {
    if c < rails { guides.push([]); }
}
for i in 0..4 {
    let k = if down == "on" { 3 - i } else { i };
    let s = h[k];
    frames.push(frame([0.0, 0.0, z[k]], up, ahead));
    squares.push(polygon([[-s, -s], [s, -s], [s, s], [-s, s]]));
    for c in 0..guides.len() {
        guides[c].push([corners[c][0] * s, corners[c][1] * s, z[k]]);
    }
}

let body = rail_loft(frames, squares, guides, #{ wires: wires });
expect(body, #{ check: "clean", faces: 6, edges: 12 });
show(body);

sweep("rise", #{ rise: [0.1, 0.5, 0.9, 1.1, 2.0, 5.0], rails: [3.0, 4.0], wires: ["pieces", "nurbs"] });
sweep("rails", #{ rails: [1.0, 2.0, 3.0, 4.0], rise: [0.5, 5.0], down: ["off", "on"] });

gate(#{});
gate(#{ rise: 0.9 });
gate(#{ rise: 5.0 });
gate(#{ down: "on" });
gate(#{ wires: "nurbs" });
gate(#{ wires: "nurbs", rise: 5.0 });
