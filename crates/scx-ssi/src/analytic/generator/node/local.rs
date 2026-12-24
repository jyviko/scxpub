// Written for solidcorex. Apache-2.0.
//! The class's generator and conic in the pair's own place ([`super`]), as intervals.
//!
//! They are read from the stored axes, origins and sizes as offsets from the cone's origin, so nothing
//! of them is rounded to the world's coordinates. With `z` the cone's unit axis, `e` the unit from it
//! towards the generator, `q = |k|`, `c = 1 / sqrt(1 + q^2)`, `y = e x z` and `s` the cylinder's radius with the
//! sign of `mu_0`, the vectors of [`super`] are `d = c (z + q e)`, `m' = c (q z - e)`, `k' = y`, `zeta = c q`, and
//! - the apex is `-(r_0 / k) z`;
//! - the node is `s (c / q) (z + q e)` from the apex;
//! - the conic's centre is `s (c / 2 q) ((2 + q^2) z - q^3 e)` from the apex;
//! - its half axes are `s (c / 2) (q z - (2 + q^2) e)` and `s y`.
//!
//! `e` and `y` are cross products of the stored axes, which are exact before they are made units: two axes that
//! are nearly parallel lose nothing.

use scx_num::certified::gamma;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;

use super::super::super::clip::holds::{Around, Course, Own, length, sum, times};
use super::super::super::coaxial::{Form, Revolution};
use super::stand::{Exact, cross, vec};

/// The class's node and two curves ([`super`]), offsets from `base`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Local {
    pub(super) base: Point3,
    pub(super) node: Around,
    /// The generator from the apex, and its unit direction.
    pub(super) line: [Around; 2],
    /// The conic's centre and half axes, the longer first.
    pub(super) conic: [Around; 3],
    rough: f64,
    reach: f64,
}

/// `v` made a unit.
fn unit(v: &Exact) -> Around {
    let [x, y, z] = v;
    let v = [x.enclosure(), y.enclosure(), z.enclosure()];
    let l = length(&v);
    v.map(|x| x / l)
}

impl Local {
    /// Of the cone and the cylinder on the side `side` of the generator; `off` the most the axes'
    /// defects move either wall's radius and slope, of themselves (the arcs' stored middle direction and the half angle's
    /// tangent, a few units in the last place, are added). The curves are asked for `reach` along the
    /// generator, a place of a stored wall known to `rough`.
    pub(super) fn of(
        cone: &Revolution,
        cyl: &Revolution,
        side: f64,
        off: f64,
        [rough, reach]: [f64; 2],
    ) -> Option<Self> {
        let (Form::Cone { r: r0, k }, Form::Cylinder { r }) = (cone.form, cyl.form) else {
            return None;
        };
        let up = cyl.axes.z.dot(cone.axes.z).signum();
        let (z, g) = (vec(cone.axes.z), vec(cyl.axes.z * up));
        let y = cross(&g, &z);
        let e = cross(&z, &y);
        let (z, e, y) = (unit(&z), unit(&e), unit(&y));
        let off = off + gamma(16);
        let (one, two) = (Ivl::from(1.0), Ivl::from(2.0));
        let about = |x: f64| Ivl::from(x) * (one + Ivl::checked(-off, off));
        let q = about(k.abs());
        let c = one / (one + q.square()).sqrt();
        let s = about(side * r);
        let in_plane = |along: Ivl, out: Ivl| sum(&times(&z, along), &times(&e, out));
        let apex = times(&z, Ivl::from(0.0) - Ivl::from(r0) / about(k));
        let to_node = s * c / q;
        let to_centre = to_node / two;
        let cube = Ivl::from(0.0) - q * q.square();
        let half = s * c / two;
        let more = two + q.square();
        let all = Self {
            base: cone.axes.o,
            node: sum(&apex, &in_plane(to_node, to_node * q)),
            line: [apex, in_plane(c, c * q)],
            conic: [
                sum(&apex, &in_plane(to_centre * more, to_centre * cube)),
                in_plane(half * q, Ivl::from(0.0) - half * more),
                times(&y, s),
            ],
            rough,
            reach,
        };
        let finite = |v: &Around| v.iter().all(|x| x.is_finite());
        ([&all.node].into_iter().chain(&all.line).chain(&all.conic))
            .all(finite)
            .then_some(all)
    }

    fn own(&self, course: Course) -> Own {
        Own {
            base: self.base,
            rough: self.rough,
            course,
        }
    }

    /// The generator, for the clip's proof.
    pub(super) fn generator(&self) -> Own {
        let ([o, d], reach) = (self.line, self.reach);
        self.own(Course::Line { o, d, reach })
    }

    /// The conic, for the clip's proof.
    pub(super) fn ellipse(&self) -> Own {
        let [c, a, b] = self.conic;
        self.own(Course::Conic { c, a, b })
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::TAU;

    use scx_num::extent2d::Extent2d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_surface::{Cone, Cylinder, Surface};

    use super::*;
    use crate::analytic::clip::{Clip, Part, Shape};
    use crate::analytic::generator::class;

    const TOL: f64 = 1e-5;

    /// A cone of slope 3/4 with its apex at `(0, 0, base)`, from 0.2 up to `1 + top`, and the unit rod
    /// touching it from the inside along the ruling `(3, 0, 4) / 5`, its origin on its own axis at the height
    /// `base`, with room at both ends.
    fn pair(base: f64, top: f64) -> [(Surface, Extent2d); 2] {
        let mm = Length::from_mm(1.0);
        let at = |x: f64, z: f64| Point3::new(x, 0.0, base + z);
        let (up, along) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.6, 0.0, 0.8));
        let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let cone = Cone::new(
            Frame::new(at(0.0, 1.0), up, x).unwrap(),
            Length::from_mm(0.75),
            fmath::atan(0.75),
            Sense::Forward,
        )
        .unwrap();
        let rod = Cylinder::new(
            Frame::new(at(-1.25, 0.0), along, y).unwrap(),
            mm,
            Sense::Forward,
        )
        .unwrap();
        let turn = |[from, to]: [f64; 2]| [Point2::new(0.0, from), Point2::new(TAU, to)];
        let [a, b] = turn([-0.8, top]).map(|q| cone.from_step(q));
        let of_cone = Extent2d::spanning(a, b).unwrap();
        let [a, b] = turn([-4.0, 4.0]).map(|q| rod.from_step(q));
        let of_rod = Extent2d::spanning(a, b).unwrap();
        [
            (Surface::Cone(cone), of_cone),
            (Surface::Cylinder(rod), of_rod),
        ]
    }

    /// The drop of the cap below the conic's highest point, 5/3 over the apex: 184.84 of 2^-23.
    const DROP: f64 = 5.0 / 3.0 - 1.0 - TOP;
    /// 5592220.49 of 2^-23, the spacing of the doubles at 2^29.
    const TOP: f64 = 5_592_220.49 / 8_388_608.0;

    /// What [`Clip::holds`] says of the conic's ends with nothing but the numbers' own rounding to bear, in
    /// both orders of the walls, and how far off its true place the clip cuts it.
    ///
    /// The conic is `41/30 + 0.3 cos t` up the axis from the apex and `sin t` across, so the cap cuts it at
    /// `sin t = sqrt(2 d / 0.3 - (d / 0.3)^2)`, `d` the drop.
    fn ends(base: f64) -> ([Option<f64>; 2], f64) {
        let walls = pair(base, TOP);
        let of = |i: usize| Revolution::of(&walls[i].0, &walls[i].1).unwrap();
        let g = class(&of(0), &of(1), TOL).unwrap();
        let conic = g.stand.unwrap().local().ellipse();
        let [v0, v1, v2, _] = g.turned.map(|v| v / (g.chord[1].abs() * g.den));
        let shape = Shape::Conic {
            c: g.apex + (v0 + v2) * 0.5,
            a: (v0 - v2) * 0.5,
            b: v1 * 0.5,
            circle: false,
        };
        let part = |i: usize| Part::of(&walls[i].0, &walls[i].1).unwrap();
        let both = [[0, 1], [1, 0]].map(|[a, b]| Clip::new(part(a), part(b), TOL));
        let held = both.map(|clip| {
            let cap = |w: Vec3, p: f64| w.z == 1.0 && (p - (1.0 + TOP)).abs() < 1e-5;
            let cuts: Vec<f64> = clip
                .sides()
                .into_iter()
                .filter(|&(w, c)| cap(w, -c - base))
                .flat_map(|side| shape.cuts(side))
                .collect();
            let d = DROP / 0.3;
            let y = (2.0 * d - d * d).sqrt();
            assert_eq!(cuts.len(), 2);
            let off = cuts.iter().map(|&t| (shape.at(t).y.abs() - y).abs());
            let off = off.fold(0.0, f64::max);
            (clip.holds(&shape, &conic, [1e-13, g.slack], |_| false), off)
        });
        assert_eq!(held[0].1, held[1].1);
        (held.map(|h| h.0), held[0].1)
    }

    /// PF6725, the reviewer's control: at 2^29 the conic's centre and the cap each round to the world's spacing, which reads
    /// the drop as 185.4 of it for 184.84, and the cap only grazes the conic: the clip cuts either arm
    /// 1.8e-5 off its place, past the tolerance, and no bound may be told. The same walls nearer the
    /// origin are cut as near as the bound says: what is asked to bear, 1e-13, and the rounding there are
    /// divided by the conic's slope at the cap, 0.3 sin t = 0.0036.
    #[test]
    fn a_grazing_end_is_held_only_where_the_rounded_side_cuts_it_in_its_place() {
        let (held, off) = ends(fmath::powi(2.0, 29));
        assert!(off > 1.7e-5 && off < 1.9e-5, "{off}");
        assert_eq!(held, [None, None]);
        for (base, most) in [(0.0, 5e-11), (1024.0, 1e-9), (fmath::powi(2.0, 20), 2e-7)] {
            let (held, off) = ends(base);
            for held in held {
                let held = held.unwrap_or_else(|| panic!("{base}: {off}"));
                assert!(off <= held && held <= most, "{base}: {off} of {held}");
            }
        }
    }

    /// The generator, node and conic are the ones the class stores, to the rounding.
    #[test]
    fn the_curves_in_their_own_place_are_the_stored_ones() {
        let walls = pair(0.0, 3.0);
        let of = |i: usize| Revolution::of(&walls[i].0, &walls[i].1).unwrap();
        let g = class(&of(0), &of(1), TOL).unwrap();
        let local = *g.stand.unwrap().local();
        // From the cone's origin, 1 over the apex.
        let near = |v: &Around, want: [f64; 3]| {
            for (x, want) in v.iter().zip(want) {
                assert!(x.lo <= want + 1e-15 && want - 1e-15 <= x.hi, "{v:?}");
                assert!(x.hi - x.lo < 1e-13, "{v:?}");
            }
        };
        near(&local.node, [0.8, 0.0, 16.0 / 15.0 - 1.0]);
        near(&local.line[0], [0.0, 0.0, -1.0]);
        near(&local.line[1], [0.6, 0.0, 0.8]);
        near(&local.conic[0], [-0.225, 0.0, 41.0 / 30.0 - 1.0]);
        near(&local.conic[1], [-1.025, 0.0, 0.3]);
        assert!((length(&local.conic[2]).mid() - 1.0).abs() < 1e-14);
    }
}
