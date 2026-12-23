// Written for solidcorex. Apache-2.0.
//! Row PF7608: a wall standing across the sharp corner of a skewed planar net. Its line runs over
//! the net for a stretch far shorter than the wall, beginning over one side and ending over the
//! other.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::intersect;

fn net(k: [usize; 2], points: Vec<[f64; 3]>) -> Surface {
    let kv = |n: usize| KnotVector::new(n - 1, [vec![0.0; n], vec![1.0; n]].concat()).unwrap();
    let net = Net::new(k[0], k[1], points).unwrap();
    Surface::from(NurbsSurface::new(kv(k[0]), kv(k[1]), net, None).unwrap())
}

/// The planar patch `(x0 + u + v, lean v, 0)`: its corner at `(x0 + 2, lean)` is sharp, and
/// `lean s` wide a way `s` short of it.
fn skewed(x0: f64, lean: f64) -> Surface {
    let at = |u: f64, v: f64| [x0 + u + v, lean * v, 0.0];
    net(
        [2, 2],
        vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)],
    )
}

/// The wall square to `z = 0` over the line `x`, from `y0` to `y1`, bowed `bow` at its middle.
fn wall(x: f64, y0: f64, y1: f64, bow: f64) -> Surface {
    let row = [[x, y0], [x + bow, 0.5 * (y0 + y1)], [x, y1]];
    net(
        [3, 2],
        row.iter()
            .flat_map(|p| [[p[0], p[1], -1.0], [p[0], p[1], 1.0]])
            .collect(),
    )
}

/// Walls `s` short of the corner cross the patch along `lean s`: a curve of that length, or one
/// touch where that is within the resolution. Walls as far past the corner meet nothing.
#[test]
fn a_wall_across_a_sharp_corner_meets_it_however_short_the_stretch() {
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let mut wrong = Vec::new();
    for x0 in [0.0, 1000.0] {
        for lean in [0.01, 0.1, 0.5, 2.0] {
            for chord in [3e-6, 9e-6, 1.3e-4, 1e-2] {
                for [y0, y1] in [[-3.0, 4.0], [-0.7, 9.0]] {
                    for (short, swapped) in
                        [(true, false), (true, true), (false, false), (false, true)]
                    {
                        let s = chord / lean;
                        let at = x0 + 2.0 - if short { s } else { -s };
                        let (p, w) = (skewed(x0, lean), wall(at, lean + y0, lean + y1, 0.0));
                        let (a, b) = if swapped { (&w, &p) } else { (&p, &w) };
                        let (mut budget, stop) = (Budget::new(400_000), Stop::new());
                        let got = intersect(
                            a,
                            &whole,
                            b,
                            &whole,
                            [Accuracy::ZERO; 2],
                            Resolution::new(Length::from_mm(1e-5)).unwrap(),
                            Length::from_mm(1e-6),
                            &mut budget,
                            &stop,
                        );
                        let tag =
                            format!("x0 {x0} lean {lean} chord {chord:e} {y0} {short} {swapped}");
                        let t = match got {
                            Ok(t) => t,
                            Err(e) => {
                                wrong.push(format!("{tag}: {e:?}"));
                                continue;
                            }
                        };
                        let n = [t.branches.len(), t.touches.len(), t.coincident.len()];
                        let want = match (short, chord > 1e-5) {
                            (false, _) => [0, 0, 0],
                            (true, true) => [1, 0, 0],
                            (true, false) => [0, 1, 0],
                        };
                        let long = t.branches.first().map(|b| {
                            let d = b.curve.domain();
                            let y = |x| b.curve.point(x, scx_nurbs::Approach::Above).unwrap()[1];
                            (y(d.max()) - y(d.min())).abs()
                        });
                        if n != want || long.is_some_and(|l| (l - chord).abs() > 2e-6) {
                            wrong.push(format!("{tag}: {n:?} {long:?} used {}", budget.used()));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}
