// Written for solidcorex. Apache-2.0.
//! The small crease at a corner of a groove's kept rim (row `PF7062`).
//!
//! **Geometry.** The ball at a corner `V` touches the sphere (centre `s`) and passes through
//! `V`, so its centre turns about the line `s V` and every section there lies in a half plane
//! of that line. Its circle meets the line at `V` and again at `A = V - L k`, with `k` the
//! line's direction and `L = 2 (V - C) . k` for a centre `C`. While `L > 0` the arc from the
//! sphere reaches the line at `A`, bulges past it and comes back to `V`: between `A` and `V`
//! the ball's contact runs backwards as it turns, and the faces it rolls on either side of the
//! corner run into each other. They end on the curve where they cross, from `A` to `V`, and the
//! ball's turn is left from the sphere up to `A` alone.
//!
//! **The curve.** Both faces leave the corner's sections square to the half planes, so each
//! plane across the line between `A` and `V` meets the curve once. Its point there is the
//! limit of the points where that plane and the two faces' tangent planes at the last one's
//! feet meet. The curve is the cubic through such points with their tangents, halved until it
//! holds the points between. That is how it is found, not what is claimed of it: its uses on
//! the two faces are fitted with a proved distance, as every edge's here are.

use super::{Curve, Point2, Point3, Surface, Torus, Vec3};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_nurbs::Approach;

/// The point of a tube's circle or of a net nearest a point, as the steps go on.
enum Foot<'a> {
    Torus(&'a Torus),
    /// The net, its domain and the parameters of the last foot.
    Net(&'a Surface, Extent2d, Point2),
}

impl Foot<'_> {
    /// The point of the surface nearest `x`, along it to `off`, and the unit normal there.
    fn of(&mut self, x: Point3, off: f64) -> Option<(Point3, Vec3)> {
        match self {
            Self::Torus(t) => {
                let (o, z) = (t.frame().origin(), Vec3::from(t.frame().z()));
                let w = x - o;
                let out = crate::crease::unit(w - z * w.dot(z))?;
                let c = o + out * t.major().mm();
                let n = crate::crease::unit(x - c)?;
                Some((c + n * t.minor().mm(), n))
            }
            Self::Net(s, over, at) => {
                let (us, vs) = (over.x_interval(), over.y_interval());
                // a net's one-sided derivatives, from inside its domain
                let side = |t: f64, over: Extent1d| {
                    if t < over.max() {
                        Approach::Above
                    } else {
                        Approach::Below
                    }
                };
                for _ in 0..STEPS {
                    let j = s.jet::<1>(*at, [side(at.x, us), side(at.y, vs)]);
                    let (du, dv) = (j.get(1, 0)?, j.get(0, 1)?);
                    let p = Point3::ORIGIN + j.point();
                    let d = x - p;
                    let (a, b, c) = (du.dot(du), du.dot(dv), dv.dot(dv));
                    let (e, f, det) = (d.dot(du), d.dot(dv), a * c - b * b);
                    let to = Point2::new(
                        (at.x + (e * c - f * b) / det).clamp(us.min(), us.max()),
                        (at.y + (f * a - e * b) / det).clamp(vs.min(), vs.max()),
                    );
                    if !(to.x.is_finite() && to.y.is_finite()) {
                        return None;
                    }
                    if (du * (to.x - at.x) + dv * (to.y - at.y)).length() <= off {
                        return Some((p, crate::crease::unit(du.cross(dv))?));
                    }
                    *at = to;
                }
                None
            }
        }
    }
}

/// The two faces at a corner, and the line from the sphere's centre through it.
pub(super) struct Crossing<'a> {
    feet: [Foot<'a>; 2],
    /// The corner, the line's direction, and how far short of it the balls meet the line again.
    corner: Point3,
    along: Vec3,
    length: f64,
    /// The centre and radius of the ball on one of the corner's sections.
    ball: (Point3, f64),
}

/// The most steps to a point: they converge at the rate of Newton's.
const STEPS: usize = 32;
/// The most spans of the curve.
const SPANS: usize = 256;

impl<'a> Crossing<'a> {
    /// Of the faces on `surfaces`, a net's corner given by its parameters; `None` where one is
    /// neither a torus nor a net.
    pub(super) fn new(
        surfaces: [(&'a Surface, Point2); 2],
        corner: Point3,
        along: Vec3,
        length: f64,
        ball: (Point3, f64),
    ) -> Option<Self> {
        let foot = |(s, at): (&'a Surface, Point2)| match s {
            Surface::Torus(t) => Some(Foot::Torus(t)),
            Surface::Nurbs(n) => Some(Foot::Net(s, n.domain(), at)),
            _ => None,
        };
        let [a, b] = surfaces;
        Some(Self {
            feet: [foot(a)?, foot(b)?],
            corner,
            along,
            length,
            ball,
        })
    }

    /// The section's point at the share `t` of the way from the corner. The curve is beside it by
    /// a small share of the bulge: from the line itself, off both faces by the bulge, faces
    /// nearly along each other would send the first step far off.
    fn section(&self, t: f64) -> Option<Point3> {
        let (c, r) = self.ball;
        let on = self.corner - self.along * (t * self.length);
        let w = c - on;
        let h = w.dot(self.along);
        let w = w - self.along * h;
        let bulge = ((r - h) * (r + h)).max(0.0).sqrt() - w.length();
        Some(on - crate::crease::unit(w)? * bulge)
    }

    /// The curve's point at the share `t` of the way from the corner, found from `x`, and its
    /// derivative by `t`; each face within `off` of the point.
    fn at(&mut self, t: f64, x: Point3, off: f64) -> Option<(Point3, Vec3)> {
        let k = self.along;
        let on = self.corner - k * (t * self.length);
        let mut x = x - k * (x - on).dot(k);
        for _ in 0..STEPS {
            let [a, b] = &mut self.feet;
            let ((p, m), (q, n)) = (a.of(x, off)?, b.of(x, off)?);
            let line = m.cross(n);
            let det = line.dot(k);
            let (dp, dq) = ((p - x).dot(m), (q - x).dot(n));
            if (p - x).length().max((q - x).length()) <= off {
                let d = line * (-self.length / det);
                return d.is_finite().then_some((x, d));
            }
            // where the tangent planes and the plane across meet
            let step = (n.cross(k) * dp + k.cross(m) * dq) * (1.0 / det);
            if !step.is_finite() {
                return None;
            }
            x += step;
        }
        None
    }

    /// The curve over `[0, 1]` from the corner, within `within` of the points read on it.
    pub(super) fn curve(&mut self, within: f64) -> Option<Curve> {
        let off = 1e-3 * within;
        let mut spans = 2;
        let mut points = Vec::new();
        for i in 0..=spans {
            let t = f64::from(i) / f64::from(spans);
            points.push(self.at(t, self.section(t)?, off)?);
        }
        loop {
            let n = u32::try_from(points.len()).ok()? - 1;
            let ts: Vec<f64> = (0..=n).map(|i| f64::from(i) / f64::from(n)).collect();
            let place = |p: &(Point3, Vec3)| [p.0.x, p.0.y, p.0.z];
            let rate = |p: &(Point3, Vec3)| [p.1.x, p.1.y, p.1.z];
            let (at, by): (Vec<_>, Vec<_>) = points.iter().map(|p| (place(p), rate(p))).unzip();
            let c = scx_nurbs::fit::interpolate_tangents(&at, &by, &ts, 3).ok()?;
            let c = Curve::Nurbs(std::sync::Arc::new(c.into_curve().ok()?));
            let mut finer = Vec::with_capacity(2 * points.len());
            let mut held = true;
            for (i, p) in points.iter().enumerate() {
                finer.push(*p);
                if i + 1 == points.len() {
                    break;
                }
                let t = (f64::from(u32::try_from(i).ok()?) + 0.5) / f64::from(n);
                let m = self.at(t, c.point(t), off)?;
                held &= (m.0 - c.point(t)).length() <= within;
                finer.push(m);
            }
            if held {
                return Some(c);
            }
            spans *= 2;
            if usize::try_from(spans).ok()? > SPANS {
                return None;
            }
            points = finer;
        }
    }
}
