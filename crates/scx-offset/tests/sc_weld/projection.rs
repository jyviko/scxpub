// Written for solidcorex. Apache-2.0.
//! SolidCraft's `weld_projection_tests.rs`: the marks of an elongated and of a ring projection,
//! flat or dished across their centre line, and a ring's on a rolled sheet. A round projection
//! is a spot.

use core::f64::consts::PI;

use scx_brep::Brep;
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_offset::Thicken;
use scx_planar::{Region, Segment, Sense};

use super::{along, apart, back, column, dish_zone, line, moved, moving, over_disc};
use crate::sc_b12::{
    common, copy_faces, cut, frame, mm, near, p2, p3, sound, thick, union, vol, with_cx,
};

/// The radii of the zones across a centre line for a width `d`.
fn radii(d: f64) -> [f64; 4] {
    [0.0, 0.275 * d, 0.5 * d, 0.525 * d]
}

/// The top of a projection's marks: 0.006 of the width high, or under the circle that stands
/// 0.04 of it off the face at the edge zone's radius and 0.004 on the centre line.
#[derive(Clone, Copy)]
struct Top {
    d: f64,
    dished: bool,
}

impl Top {
    /// The dish's edge radius, its height there and its height in the middle.
    fn dish(self) -> [f64; 3] {
        [0.525 * self.d, 0.04 * self.d, 0.004 * self.d]
    }

    /// The dish's circle: its radius and its centre's height.
    fn circle(self) -> [f64; 2] {
        let [ro, rim, middle] = self.dish();
        let c = rim - middle;
        let r = (ro * ro + c * c) / (2.0 * c);
        [r, middle + r]
    }

    fn at(self, s: f64) -> f64 {
        if self.dished {
            let [r, centre] = self.circle();
            centre - (r * r - s * s).sqrt()
        } else {
            0.006 * self.d
        }
    }

    /// The outline from `s = a` to `b` across a centre line at `x`, on the face at height 0.
    fn outline(self, x: f64, a: f64, b: f64) -> Vec<Segment> {
        let (l, r) = ([x + a, self.at(a)], [x + b, self.at(b)]);
        let top = if self.dished {
            let [_, centre] = self.circle();
            Segment::arc(
                p2(x, centre),
                p2(r[0], r[1]),
                p2(l[0], l[1]),
                Sense::Reversed,
            )
        } else {
            line(r, l)
        };
        vec![
            line([x + a, 0.0], [x + b, 0.0]),
            line([x + b, 0.0], r),
            top,
            line(l, [x + a, 0.0]),
        ]
    }

    /// The outline's area from `a` to `b`, `a >= 0`.
    fn area(self, a: f64, b: f64) -> f64 {
        if !self.dished {
            return (b - a) * self.at(0.0);
        }
        let [r, centre] = self.circle();
        let under = |s: f64| s / 2.0 * (r * r - s * s).sqrt() + r * r / 2.0 * fmath::asin(s / r);
        centre * (b - a) - under(b) + under(a)
    }

    /// The outline's volume turned about its own centre line's upright.
    fn turned(self, a: f64, b: f64) -> f64 {
        if self.dished {
            dish_zone(a, b, self.dish())
        } else {
            PI * (b * b - a * a) * self.at(0.0)
        }
    }
}

/// Zone `k`'s spans across the centre line: the core's through it, the others' on each side.
fn across(r: [f64; 4], k: usize) -> Vec<[f64; 2]> {
    if k == 0 {
        vec![[-r[1], r[1]]]
    } else {
        vec![[-r[k + 1], -r[k]], [r[k], r[k + 1]]]
    }
}

/// `outline`, in `f`'s x, y plane, turned once about its y axis.
fn turned(f: &Frame, outline: Vec<Segment>) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        revolve(&region, f, Turn::Full, cx).unwrap().body
    })
}

/// The face's upright and the projection's direction, as `up` and `x`: on the world's axes, and
/// leaning.
const PLACES: [([f64; 3], [f64; 3], [f64; 3]); 2] = [
    ([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
    (
        [10.0, -3.0, 7.0],
        [1.0 / 3.0, 2.0 / 3.0, -2.0 / 3.0],
        [2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0],
    ),
];

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `an_elongated_projection_is_an_oval_flat_or_dished`: an oval 4 wide and 10 long. Each zone is
/// its strips along the straight 6 and a half disc at each end, the disc turned whole and cut
/// by a box over the straight part.
#[test]
fn an_oval_s_zones_are_strips_and_half_discs() {
    let (d, half) = (4.0, 3.0);
    let r = radii(d);
    for (at, up, x) in PLACES {
        for dished in [false, true] {
            let top = Top { d, dished };
            for k in 0..3 {
                let case = format!("at {at:?}, dished {dished}, zone {k}");
                let left = cross(up, x);
                // x across the strip and y up, so z runs along the straight part
                let start = along(at, x, -half);
                for [a, b] in across(r, k) {
                    let strip = with_cx(|cx| {
                        let outline = top.outline(0.0, a, b);
                        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
                        let span = Span::new(mm(0.0), mm(2.0 * half));
                        extrude(&region, &frame(start, x, left), span, cx)
                            .unwrap()
                            .body
                    });
                    sound(&case, &strip);
                    let sides = if k == 0 { 2.0 } else { 1.0 };
                    let want = sides * top.area(r[k], r[k + 1]) * 2.0 * half;
                    near(&case, vol(&strip), want, 1e-9);
                }
                for s in [1.0, -1.0] {
                    let out = x.map(|v| s * v);
                    let end = along(at, out, half);
                    // the outline's plane holds `out` and `up`
                    let seat = frame(end, cross(out, up), out);
                    let disc = turned(&seat, top.outline(0.0, r[k], r[k + 1]));
                    let side = cross(up, out);
                    let corner = along(along(along(end, out, -8.0), side, -8.0), up, -1.0);
                    let size = [8.0, 16.0, 3.0].map(mm);
                    let over = with_cx(|cx| {
                        scx_make::block(&frame(corner, up, out), size, cx)
                            .unwrap()
                            .body
                    });
                    let cap = cut(&disc, &over);
                    sound(&case, &cap);
                    near(&case, vol(&cap), top.turned(r[k], r[k + 1]) / 2.0, 1e-9);
                }
            }
        }
    }
}

/// `a_ring_projection_is_a_ring_flat_or_dished`: a ring 12 across and 6 inside, so 3 wide about a
/// circle of radius 4.5: the two sides of a zone together are twice its area across times the
/// centre circle's length.
#[test]
fn a_ring_projection_s_zones_are_turned_about_its_middle() {
    let (d, middle) = (3.0, 4.5);
    let r = radii(d);
    for (at, up, x) in PLACES {
        for dished in [false, true] {
            let top = Top { d, dished };
            for k in 0..3 {
                let case = format!("at {at:?}, dished {dished}, zone {k}");
                let seat = frame(at, cross(x, up), x);
                let mut got = 0.0;
                for [a, b] in across(r, k) {
                    let ring = turned(&seat, top.outline(middle, a, b));
                    sound(&case, &ring);
                    got += vol(&ring);
                }
                let want = 4.0 * PI * middle * top.area(r[k], r[k + 1]);
                near(&case, got, want, 1e-9);
            }
        }
    }
}

/// The ring of `rings_and_ovals_on_curved_sheets_follow_the_faces`: 12 across and 6 inside on
/// the outside and the inside of a sheet rolled to R 50 to 52.5. Each zone is the marks' shell
/// between the cylinders about the line that bound it, `sqrt(b^2 - y^2) - sqrt(a^2 - y^2)` thick
/// along the line. The same on the sheet turned 37 degrees about (1, 2, 3), moved by (10, -20, 5)
/// and read back from its record (`rings_and_ovals_on_curved_sheets_follow_them_turned_and_read_
/// back`).
#[test]
fn a_ring_projection_on_a_tube_is_a_shell_between_cylinders() {
    let (d, middle) = (3.0, 4.5);
    let h = 0.006 * d;
    let r = radii(d);
    let u = [fmath::cos(0.5), fmath::sin(0.5), 0.0];
    let sheet = with_cx(|cx| {
        let corners = [[50.0, -15.0], [52.5, -15.0], [52.5, 15.0], [50.0, 15.0]];
        let outline = (0..4)
            .map(|k| line(corners[k], corners[(k + 1) % 4]))
            .collect();
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let turn = Turn::Partial { from: 0.0, to: 1.0 };
        revolve(&region, &f, turn, cx).unwrap().body
    });
    let map = moving();
    let moved = moved(&sheet, &map);
    let v = map.apply_vec(Vec3::new(u[0], u[1], u[2]));
    let places = [
        ("as made", &sheet, [0.0; 3], u),
        ("moved", &moved, [10.0, -20.0, 5.0], [v.x, v.y, v.z]),
    ];
    for (what, sheet, o, u) in places {
        for (radius, s) in [(52.5, 1.0), (50.0, -1.0)] {
            let p = along(o, u, radius);
            let (a, b) = if s > 0.0 {
                (radius, radius + h)
            } else {
                (radius - h, radius)
            };
            let disc =
                |rho: f64| over_disc(rho, |y| (b * b - y * y).sqrt() - (a * a - y * y).sqrt());
            let tube = |out: f64, inner: f64, reach: f64| {
                let span = [-reach, reach];
                cut(
                    &column(p, u, out, span),
                    &column(p, u, inner, [span[0] - 1.0, span[1] + 1.0]),
                )
            };
            let patch = common(
                &copy_faces(sheet, &[p]),
                &tube(middle + r[3] + h, middle - r[3] - h, 2.0),
            );
            let how = Thicken::Toward {
                point: p3(along(o, u, radius + s * h)),
                thickness: mm(h),
            };
            let slab = thick(&patch, how).unwrap_or_else(|e| panic!("{what}, R {radius}: {e:?}"));
            for k in 0..3 {
                for [lo, hi] in across(r, k) {
                    let case = format!("{what}, R {radius}, zone {k} from {lo} to {hi}");
                    let zone = common(&slab, &tube(middle + hi, middle + lo, 3.0));
                    sound(&case, &zone);
                    near(
                        &case,
                        vol(&zone),
                        disc(middle + hi) - disc(middle + lo),
                        1e-6,
                    );
                    assert!(apart(&zone, sheet), "{case}: inside its sheet");
                }
            }
        }
    }
}

/// The band of a ring projection on a rolled sheet, both its sides one body of two lumps, on the
/// inside of one sheet and the outside of another: the lumps are apart, so nothing about them is
/// undecided (row PF6567). The inner lump's wall passes through the hole of the outer lump's top
/// and bottom, where it meets the cylinder they lie on along the wall's own rim. The tubes' seams
/// lie square to the sheet's axis, at a rim's lowest place. Volumes as in
/// [`a_ring_projection_on_a_tube_is_a_shell_between_cylinders`].
#[test]
fn a_ring_projection_s_band_of_two_lumps_on_a_tube_is_sound() {
    let reach = 90.0;
    // the sheet's radii, whether the ring is on its outside, the ring's widths across and
    // inside, its place round the sheet and along it
    for (low, high, outside, [across_it, inside], angle, z) in [
        (40.0, 41.0, false, [4.0, 3.0], 0.6, -6.0),
        (20.0, 22.0, true, [6.0, 2.0], 0.5, -6.0),
    ] {
        let case = format!("R {low} to {high}");
        let (d, middle) = ((across_it - inside) / 2.0, (across_it + inside) / 4.0);
        let h = 0.006 * d;
        let r = radii(d);
        let sheet = with_cx(|cx| {
            let corners = [[low, -15.0], [high, -15.0], [high, 15.0], [low, 15.0]];
            let outline = (0..4)
                .map(|k| line(corners[k], corners[(k + 1) % 4]))
                .collect();
            let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
            let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
            let turn = Turn::Partial { from: 0.0, to: 1.0 };
            revolve(&region, &f, turn, cx).unwrap().body
        });
        let u = [fmath::cos(angle), fmath::sin(angle), 0.0];
        let (radius, other, s) = if outside {
            (high, low, 1.0)
        } else {
            (low, high, -1.0)
        };
        // on the sheet's other face, looking in, the tubes' seams towards `x`
        let site = [other * u[0], other * u[1], z];
        let (n, x) = (back(u), [u[1], -u[0], 0.0]);
        let seat = frame(site, cross(x, n), x);
        let p = [radius * u[0], radius * u[1], z];
        let out = u.map(|v| s * v);
        let face = copy_faces(&sheet, &[p]);
        let patch = common(&face, &column(p, out, middle + r[3] + h, [-reach, reach]));
        let how = Thicken::Toward {
            point: p3(along(p, out, h)),
            thickness: mm(h),
        };
        let slab = thick(&patch, how).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        let tool = across(r, 1)
            .into_iter()
            .map(|[lo, hi]| {
                let (lo, hi) = (middle + lo, middle + hi);
                let corners = [[lo, -reach], [hi, -reach], [hi, reach], [lo, reach]];
                let outline = (0..4).map(|k| line(corners[k], corners[(k + 1) % 4]));
                turned(&seat, outline.collect())
            })
            .reduce(|a, b| union(&a, &b))
            .unwrap();
        let zone = common(&slab, &tool);
        assert_eq!(
            zone.regions().filter(|r| r.is_solid()).count(),
            2,
            "{case}: lumps"
        );
        sound(&case, &zone);
        let (a, b) = if outside {
            (radius, radius + h)
        } else {
            (radius - h, radius)
        };
        let disc = |rho: f64| over_disc(rho, |y| (b * b - y * y).sqrt() - (a * a - y * y).sqrt());
        let want: f64 = across(r, 1)
            .into_iter()
            .map(|[lo, hi]| disc(middle + hi) - disc(middle + lo))
            .sum();
        near(&case, vol(&zone), want, 1e-6);
        assert!(apart(&zone, &sheet), "{case}: inside its sheet");
    }
}
