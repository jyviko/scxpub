// Written for solidcorex. Apache-2.0.
// Brett's case-lab pick C (12-19, row PF5977; row PF5933): one blend over several joints, the
// pieces optionally tapered (Brett, 12-20).
//
// A tower (-5..5)^2 x 0..H with two wings, x 5..5+L (y -5..5) and y 5..5+L (x -5..5), height h. At
// the vertex (5, 5, h) six edges meet: three concave (tower/wing, tower/wing, wing/wing) and three
// convex (the tower's upright edge above h, each wing's top edge beside the other wing).
// Each of the three pieces standing out from the central box (-5..5)^2 x 0..h (the tower above h,
// the wings along +x and +y) may be tapered: taper_tower, taper_wing_x, taper_wing_y, degrees,
// signed (positive drafts in), each tilting all four of that piece's side walls about its root
// along its own extrusion direction. Built as the central box united with the three pieces, each a
// slab cut by its four walls (half-space boxes, each its own shape), so every edge at the vertex is
// between two named walls; at nonzero tapers the six edges meet at non-right angles.
// Expected (closed form), unblended at any tapers: 100 h plus each piece's volume, a rectangle a x b
// shrinking k = tan(taper) per unit length on every side over length L: a b L - k (a + b) L^2 +
// 4 k^2 L^3 / 3 (tower a = b = 10, L = H - h; wings a = 10, b = h, L = 10). Blended, untapered: with
// H = 2h and L = 10 the solid near the vertex is the point-reflection of
// its complement, so rounding all six with one radius adds as much as it removes: V = 4000 mm3
// exactly for every r < 5 (the pin builds 4000.000000, 24 faces). concave alone and convex alone
// differ from 4000 by the same amount with opposite signs (scx: +-6.213970 at r 1). Otherwise
// (h != H/2, or tapered) the pin as reference.

// The default is a point both kernels build (the viewer draws and compares each published case at
// its defaults); the design point is gated beside it.
describe("six_edge_vertex", "Tower with two wings: three concave and three convex edges meet at one vertex; round some or all of them, the pieces tapered or not");

let h     = param("h", 10.0, #{ min: 5.0, max: 15.0, unit: "mm" });
let H     = param("H", 20.0, #{ min: 16.0, max: 30.0, unit: "mm" });
let r     = param("r", 3.0, #{ min: 0.25, max: 4.9, unit: "mm" });
let tt    = param("taper_tower", 0.0, #{ min: -10.0, max: 10.0, unit: "deg" });
let twx   = param("taper_wing_x", 0.0, #{ min: -10.0, max: 10.0, unit: "deg" });
let twy   = param("taper_wing_y", 0.0, #{ min: -10.0, max: 10.0, unit: "deg" });
let edges = choice("edges", "none", ["none", "concave", "convex", "all"]);
let blend = choice("blend", "round", ["round", "chamfer"]);

// The half-space on the material side of a piece's wall: the wall passes through c + half o (c the
// piece's root centre, o the wall's outward axis, e the extrusion direction), tilted by t degrees
// about o x e so that it leans in along e. A box with its bottom face on the plane.
fn wall(c, o, e, half, t) {
    let ct = cos_deg(t);
    let st = sin_deg(t);
    let n = [-(o[0] * ct + e[0] * st), -(o[1] * ct + e[1] * st), -(o[2] * ct + e[2] * st)];
    let u = [o[1] * e[2] - o[2] * e[1], o[2] * e[0] - o[0] * e[2], o[0] * e[1] - o[1] * e[0]];
    let v = [n[1] * u[2] - n[2] * u[1], n[2] * u[0] - n[0] * u[2], n[0] * u[1] - n[1] * u[0]];
    let p = [c[0] + half * o[0], c[1] + half * o[1], c[2] + half * o[2]];
    let k = [p[0] - 50.0 * u[0] - 50.0 * v[0], p[1] - 50.0 * u[1] - 50.0 * v[1], p[2] - 50.0 * u[2] - 50.0 * v[2]];
    box(frame(k, n, u), 100.0, 100.0, 100.0)
}

let X = [1.0, 0.0, 0.0];
let Y = [0.0, 1.0, 0.0];
let Z = [0.0, 0.0, 1.0];
let MX = [-1.0, 0.0, 0.0];
let MY = [0.0, -1.0, 0.0];
let MZ = [0.0, 0.0, -1.0];

let core = box(frame([-5.0, -5.0, 0.0], Z), 10.0, 10.0, h);
// the tower: z from h to H
let ct = [0.0, 0.0, h];
let tpx = wall(ct, X, Z, 5.0, tt);
let tpy = wall(ct, Y, Z, 5.0, tt);
let tmx = wall(ct, MX, Z, 5.0, tt);
let tmy = wall(ct, MY, Z, 5.0, tt);
let tower = intersect(intersect(intersect(intersect(box(frame([-40.0, -40.0, h], Z), 80.0, 80.0, H - h), tpx), tpy), tmx), tmy);
// wing x: x from 5 to 15
let cx = [5.0, 0.0, 0.5 * h];
let xpy = wall(cx, Y, X, 5.0, twx);
let xmy = wall(cx, MY, X, 5.0, twx);
let xpz = wall(cx, Z, X, 0.5 * h, twx);
let xmz = wall(cx, MZ, X, 0.5 * h, twx);
let wing_x = intersect(intersect(intersect(intersect(box(frame([5.0, -40.0, -40.0], Z), 10.0, 80.0, 80.0), xpy), xmy), xpz), xmz);
// wing y: y from 5 to 15
let cy = [0.0, 5.0, 0.5 * h];
let ypx = wall(cy, X, Y, 5.0, twy);
let ymx = wall(cy, MX, Y, 5.0, twy);
let ypz = wall(cy, Z, Y, 0.5 * h, twy);
let ymz = wall(cy, MZ, Y, 0.5 * h, twy);
let wing_y = intersect(intersect(intersect(intersect(box(frame([-40.0, 5.0, -40.0], Z), 80.0, 10.0, 80.0), ypx), ymx), ypz), ymz);
let body = union(union(union(core, tower), wing_x), wing_y);
expect(body, #{ check: "clean" });
show(body);

if edges != "none" {
    // concave: the tower's +x wall on wing x's top, its +y wall on wing y's top, the wings' facing walls
    let concave = [between(tpx, xpz), between(tpy, ypz), between(xpy, ypx)];
    // convex: the tower's upright edge, each wing's top edge beside the other wing
    let convex  = [between(tpx, tpy), between(xpz, xpy), between(ypz, ypx)];
    let js = if edges == "concave" { concave } else if edges == "convex" { convex } else { concave + convex };
    let out = if blend == "round" { round(body, js, r) } else { chamfer(body, js, r) };
    if blend == "round" && edges == "all" {
        // The six rounds are closed by one patch whose shape is free but not its tangency (D104):
        // each of the six is held on its own, its radius, both rails and its run into the patch,
        // and so is every edge with a point near the vertex, within scx's G1 angle. The patch and
        // its joins come within 1.5 r of the vertex; an edge left sharp there would too. The base,
        // h below, is no part of the corner.
        let reach = if 1.5 * r < 0.9 * h { 1.5 * r } else { 0.9 * h };
        expect(out, #{ check: "clean", smooth: #{ near: [5.0, 5.0, h], within: reach, angle: 0.5 } });
    } else {
        expect(out, #{ check: "clean" });
    }
    show(out);
}

sweep("grid", #{ r: [1.0, 3.0, 4.9], edges: ["concave", "convex", "all"], blend: ["round", "chamfer"] });
sweep("lopsided", #{ h: [7.0, 15.0], r: [1.0, 3.0], edges: ["all"] });
sweep("tapers", #{ taper_tower: [-5.0, 0.0, 5.0], taper_wing_x: [-5.0, 0.0, 5.0], taper_wing_y: [-5.0, 0.0, 5.0], edges: ["all"] });

gate(#{ });
gate(#{ edges: "all" });
gate(#{ edges: "concave" });
gate(#{ edges: "convex" });
gate(#{ blend: "chamfer", r: 1.0, edges: "all" });
gate(#{ h: 15.0, edges: "all" });
gate(#{ taper_tower: 5.0, edges: "all" });
gate(#{ taper_tower: 10.0, edges: "all" });
gate(#{ taper_tower: -5.0, edges: "all" });
gate(#{ taper_wing_x: 5.0, edges: "all" });
gate(#{ taper_wing_x: -5.0, edges: "all" });
gate(#{ taper_wing_y: 5.0, edges: "all" });
gate(#{ taper_wing_y: -5.0, edges: "all" });
gate(#{ taper_tower: 5.0, taper_wing_x: 5.0, taper_wing_y: 5.0, edges: "all" });
gate(#{ taper_tower: 5.0, taper_wing_x: -5.0, taper_wing_y: 5.0, edges: "all" });
gate(#{ taper_tower: 5.0, taper_wing_x: 5.0, taper_wing_y: 5.0, edges: "none" });
gate(#{ taper_tower: 5.0, taper_wing_x: -5.0, taper_wing_y: 5.0, edges: "none" });
