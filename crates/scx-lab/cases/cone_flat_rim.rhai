// Written for solidcorex. Apache-2.0.
// A cone of radius 100 at z = 0 and 50 at z = 100, cut by an upright flat y = d. The rim of the
// top and the flat's outline on the cone (a hyperbola) are rounded in one blend (SolidCraft
// #26813's body at d = 50; row PF6586).
//
// The shape turns on d against the top's radius 50:
//   d < 50   the flat cuts a straight edge off the top, 2 sqrt(50^2 - d^2) long. It is not
//            picked. Near 50 it is short and the two rounds use it up; further in, a piece of it
//            stays sharp between them.
//   d = 50   a touch: the flat meets the rim at the one point (0, 50, 100), where the outline
//            and the rim leave along one line. No edge between the flat and the top.
//   d > 50   the outline turns 2 (d - 50) below the rim. Near 50 the two rounds overlap on the
//            cone there; further out some cone is left between them.
//
// Rounds that run into each other meet in a sharp line, each cut where it meets the other
// (Brett's decision D97), so the shape is continuous in d and s through the touch. The pin rolls
// the ball over the touching point at d = 50, as if the flat and the top had an edge there, and
// refuses the sizes beside it (docs/12 pin-round-at-a-cone-rim-s-touch-rolled).
//
// Expected: a clean body, 4 faces unblended (cone, flat, top, base) and 6 rounded, one round for
// the rim and one for the outline, no face rolled over the touch; 7 a little inside the touch,
// where the rim's round meets the flat below the top of the outline's and parts it in two.
// Volumes, by integration between the two rounds' surfaces (scx-blend tests/touching_flat.rs):
// s = 5 gives 1595947.324257 at d = 49.5, 1601342.766550 at 50, 1606677.580648 at 50.5.

describe("cone_flat_rim", "Cone cut by an upright flat that just touches, crosses or passes the rim of its top; the rim and the flat's outline rounded together");

let d     = param("d", 50.0, #{ min: 45.0, max: 60.0, unit: "mm" });
let s     = param("s", 5.0, #{ min: 0.25, max: 20.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round"]);

const H = 100.0;

// The cone runs 10 past both ends, so the top, the base and the flat are all the slab's faces,
// each picked by name.
let at = frame([0.0, 0.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
let cone = tapered(at, disc([0.0, 0.0], 105.0), H + 20.0, atan(0.5) * 180.0 / pi());
let slab = box(frame([-150.0, -150.0, 0.0], [0.0, 0.0, 1.0]), 300.0, 150.0 + d, H);
let body = intersect(cone, slab);
expect(body, #{ check: "clean", faces: 4 });
show(body);

if blend == "round" {
    // the rim and the outline; the straight edge between the flat and the top (d < 50) is not
    let out = round(body, [between(cone, face(slab, "+z")), between(cone, face(slab, "+y"))], s);
    if d >= 50.0 { expect(out, #{ check: "clean", faces: 6 }); } else { expect(out, #{ check: "clean" }); }
    show(out);
}

sweep("touch", #{ d: [49.0, 49.5, 50.0, 50.5, 51.0], s: [2.0, 5.0, 10.0] });

gate(#{ blend: "none" });
gate(#{ });
