#!/usr/bin/env python3
# Written for solidcorex. Apache-2.0.
"""PF7095. The V-groove's two rim chamfers trimmed on each other, at any tilt and past s*.

The solid is C_a u C_b: C_w is the host cut by wall w alone, its whole rim chamfered by the D59
section (wrap_truth.py's). On the untilted groove this is option F (the bisector is where the
two bevels meet); it needs no mirror plane, and a bevel that runs round the host is no
special case. exposed.py's "below the higher of the two profiles" is the same solid below s*.

Two integrals:
- rays (default): along x', square to the slit's upright plane (y', z), C_a is x' >= g_a and
  C_b is x' <= g_b, each g the wall inside its foot's loop and the bevel, run on straight,
  outside it. The solid loses the host's stretch of [g_b, g_a], in closed form on each ray;
  polar midpoint sums in (y', z), the cells at a kink split in 400.
- sweep: each ring by its normal-plane sections, dV = |c'| (1 + u m'.T/|c'|) dw du dv, where
  the other wall's part does not hold the point (half each where both rings do), and the slit's
  own volume from base.py.

usage: union_truth.py HOST zA half s tilt NTHETA NR   |   ... sweep NW NU NV
Rays at 800 4000 against the untilted truths:
  sphere 6.15 5 1.5 4109.790791 (4109.790782), 8 10 0.3 4182.861819 (4182.861817),
  7 20 1 4145.513910 (4145.513905); torus 6.15 5 1.2 69036.954415 (69036.95441),
  1.5 69010.152443 (69010.15243); cylinder 6 5 1.5 25053.635121 (25053.634730)
and tilted against exposed.py: torus 8 45 0.3 15 69058.922895 (69058.922889), 7.2 32.5 1.5 20
69011.654881 (69011.654594).
The torus's slit turned 15 degrees, zA 6.15, half 5 (rays 800 4000, 1600 8000; sweep 512 64 12,
1024 128 16):
  s 1.5       69010.530020 69010.530017; 69010.536344 69010.531105
  s 1.412966  69019.163012 69019.163009; 69019.159133 69019.163840
Turned 20 degrees (rays 200 1000; sweep 512 64 16), a foot 11.4 from the axis:
  s 1.2       69036.747492; 69036.747421
  s 1.5       69010.710353; 69010.705818
(the sweep at 1024 128 16 is 5e-4 off on the untilted torus at s 1.5, 1.1e-3 on the sphere).
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import base  # noqa: E402
import wrap_truth as wt  # noqa: E402

RM = 35.0
KEEP = 60  # Fourier terms of a foot's loop
REACH = 14.0  # the rays' outer radius; `rays` refuses where the slit reaches it
NT = 8192  # table steps round a loop


def section(F, G, cen, apex, n, e1, w, s, M=64):
    """At rim angles w: the rim point, |c'|, tangent, wall direction, host foot."""
    c, dc, o = wt.rim(F, G, cen, apex, n, e1, w)
    speed = np.linalg.norm(dc, axis=1)
    T = dc / speed[:, None]
    m = np.cross(n, T)
    m *= np.sign(((o - c) * m).sum(-1))[:, None]

    def step(p):
        d = np.cross(T, G(p))
        d /= np.linalg.norm(d, axis=1)[:, None]
        return d * np.sign((d * n).sum(-1))[:, None]
    h, p = s / M, c.copy()
    for _ in range(M):
        k1 = step(p)
        k2 = step(p + h / 2 * k1)
        k3 = step(p + h / 2 * k2)
        k4 = step(p + h * k3)
        p = p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return c, speed, T, m, p


def table(loop):
    """A periodic loop's points and derivatives at NT + 1 angles, from its Fourier sum."""
    c = np.fft.rfft(loop, axis=0) / len(loop)
    w = np.arange(NT + 1) * 2 * math.pi / NT
    P, D = np.zeros((NT + 1, 3)), np.zeros((NT + 1, 3))
    for i in range(KEEP):
        f = np.exp(1j * i * w)[:, None] * c[i] * (1 if i == 0 else 2)
        P += f.real
        D += (1j * i * f).real
    return P, D


def look(tab, w):
    """The table's cubic Hermite value and derivative at w."""
    P, D = tab
    h = 2 * math.pi / NT
    x = np.mod(w, 2 * math.pi) / h
    i = np.minimum(x.astype(int), NT - 1)
    f = (x - i)[:, None]
    p0, p1, m0, m1 = P[i], P[i + 1], D[i] * h, D[i + 1] * h
    v = ((2 * f - 3) * f * f + 1) * p0 + ((f - 2) * f + 1) * f * m0 + (3 - 2 * f) * f * f * p1 + (f - 1) * f * f * m1
    d = (6 * f * f - 6 * f) * (p0 - p1) + (3 * f * f - 4 * f + 1) * m0 + (3 * f * f - 2 * f) * m1
    return v, d / h


class Groove:
    def __init__(self, host, zA, half, s, tilt):
        self.host, self.zA, self.half, self.s, self.tilt = host, zA, half, s, tilt
        self.t = math.tan(math.radians(half))
        self.F, self.G, self.cen = wt.host_fns(host, RM)
        self.apex, nr, nl, self.e1 = wt.walls(zA, half, tilt)
        self.ex = wt.rot_z(np.array([1.0, 0.0, 0.0]), tilt)
        self.n = (nr, nl)
        self.sg = (1.0, -1.0)
        to = np.stack([self.e1, [0.0, 0.0, 1.0], self.ex], 1)  # (y', z, x')
        self.prof = []
        w = np.arange(2048) * 2 * math.pi / 2048
        for n in self.n:
            c, _, _, m, foot = section(self.F, self.G, self.cen, self.apex, n, self.e1, w, s)
            wall = c + s * m
            A, D = table(wall @ to), table((foot - wall) @ to)
            mid = (wall @ to).mean(0)[:2]
            q = A[0][:-1]
            th = np.arctan2(q[:, 1] - mid[1], q[:, 0] - mid[0])
            i = np.argsort(th)
            rr = np.hypot(q[:, 1] - mid[1], q[:, 0] - mid[0])
            self.prof.append((A, D, mid, th[i], rr[i], (np.arange(NT) * 2 * math.pi / NT)[i]))

    def g(self, k, Y, Z):
        """Part k's boundary x' over (y', z): the wall, or outside its foot's loop the bevel."""
        A, D, mid, th, rr, wo = self.prof[k]
        g = self.sg[k] * (Z - self.zA) * self.t
        a = np.arctan2(Z - mid[1], Y - mid[0])
        r = np.hypot(Y - mid[0], Z - mid[1])
        r0 = np.interp(a, th, rr, period=2 * math.pi)
        j = np.where(r > r0 - 1e-3)[0]
        y, z = Y[j], Z[j]
        w = wo[np.searchsorted(th, a[j]) % NT].copy()
        lam = (r[j] - r0[j]) / 1.2
        for _ in range(8):
            p, dp = look(A, w)
            q, dq = look(D, w)
            e0, e1 = p[:, 0] + lam * q[:, 0] - y, p[:, 1] + lam * q[:, 1] - z
            a11, a21 = dp[:, 0] + lam * dq[:, 0], dp[:, 1] + lam * dq[:, 1]
            det = a11 * q[:, 1] - a21 * q[:, 0]
            w = w - np.clip((e0 * q[:, 1] - e1 * q[:, 0]) / det, -0.2, 0.2)
            lam = lam - np.clip((a11 * e1 - a21 * e0) / det, -1, 1)
        p, _ = look(A, w)
        q, _ = look(D, w)
        off = np.hypot(p[:, 0] + lam * q[:, 0] - y, p[:, 1] + lam * q[:, 1] - z)
        if ((off > 1e-8) & (lam < 1.5)).any():
            raise SystemExit("a bevel's point not found")
        g[j] = np.where(lam > 0, p[:, 2] + lam * q[:, 2], g[j])
        return g

    def held(self, Y, Z, lo, hi):
        """The length of the host on [lo, hi] of each ray."""
        st, ct = math.sin(math.radians(self.tilt)), math.cos(math.radians(self.tilt))
        r = np.sqrt(np.maximum(100 - Z * Z, 0))
        ok = Z * Z < 100

        def cut(a, b):
            return np.maximum(np.minimum(hi, b) - np.maximum(lo, a), 0)
        if self.host == "cylinder":
            if st < 1e-12:
                return np.where(ok & (np.abs(Y) < r), np.maximum(hi - lo, 0), 0)
            return np.where(ok, cut((-r - Y * ct) / st, (r - Y * ct) / st), 0)
        if self.host == "sphere":
            h = np.sqrt(np.maximum(100 - Y * Y - Z * Z, 0))
            return cut(-h, h)
        b, k = RM * st, Y + RM * ct
        o, i = (np.sqrt(np.maximum(q * q - k * k, 0)) for q in (RM + r, RM - r))
        return np.where(ok, cut(-b - o, -b + o) - cut(-b - i, -b + i), 0)

    def rays(self, nth, nr):
        h = REACH / nr
        rad = (np.arange(nr) + 0.5) * h
        split = 400
        off = (np.arange(split) + 0.5) / split
        tot = 0.0

        def f(r, a):
            Y, Z = r * math.cos(a), r * math.sin(a)
            return self.held(Y, Z, self.g(1, Y, Z), self.g(0, Y, Z)) * r
        for k in range(nth):
            a = (k + 0.5) * 2 * math.pi / nth
            v = f(rad, a)
            if v[-1] != 0:
                raise SystemExit("the slit reaches past the rays")
            d = np.abs(np.diff(v, 2, prepend=v[0], append=v[-1]))
            b = np.where(d > 2e-3 * h * 1000 / REACH)[0]
            b = np.unique(np.concatenate([b - 1, b, b + 1]))
            b = b[(b >= 0) & (b < nr)]
            m = (v.sum() - v[b].sum()) * h
            if len(b):
                m += f((b[:, None] * h + off * h).ravel(), a).sum() * h / split
            tot += m * 2 * math.pi / nth
        whole = {"torus": 2 * math.pi**2 * RM * 100, "cylinder": 8000 * math.pi, "sphere": 4000 * math.pi / 3}
        return whole[self.host] - tot

    def ring(self, k, nw, nu, nv):
        n, no, s, o = self.n[k], self.n[1 - k], self.s, 1 - k
        w = (np.arange(nw) + 0.5) * 2 * math.pi / nw
        hw = 1e-5

        def at(w):
            return section(self.F, self.G, self.cen, self.apex, n, self.e1, w, s)
        c, speed, T, m, foot = at(w)
        turn = ((at(w + hw)[3] - at(w - hw)[3]) / (2 * hw) * T).sum(-1) / speed
        fu, fv = ((foot - c) * m).sum(-1), (foot - c) @ n
        gx, gw = np.polynomial.legendre.leggauss(nv)

        def share(a):  # the part of each cell where a >= 0, a taken straight across it
            a0, a1 = a[:, :-1], a[:, 1:]
            r = np.clip(-a0 / np.where(a0 == a1, 1, a1 - a0), 0, 1)
            return np.where(a0 >= 0, np.where(a1 >= 0, 1.0, r), np.where(a1 >= 0, 1 - r, 0.0))
        tot = 0.0
        for x, q in zip(gx, gw):
            v = fv * (1 + x) / 2
            ua = fu * (1 + x) / 2  # the host's section at height v
            for _ in range(12):
                p = c + ua[:, None] * m + v[:, None] * n
                ua = ua - self.F(p) / (self.G(p) * m).sum(-1)
            uc = s + (fu - s) * (1 + x) / 2  # the chord's
            U = ua[:, None] + (uc - ua)[:, None] * np.linspace(0, 1, nu + 1)
            p = (c[:, None] + U[..., None] * m[:, None] + v[:, None, None] * n).reshape(-1, 3)
            gone = (self.sg[o] * (self.g(o, p @ self.e1, p[:, 2]) - p @ self.ex)).reshape(U.shape)
            both = ((p - self.apex) @ no).reshape(U.shape)
            keep = share(gone) * (1 - 0.5 * share(both))
            um = (U[:, :-1] + U[:, 1:]) / 2
            cell = fv / 2 * (uc - ua) / nu * speed
            tot += q * (cell * (keep * (1 + um * turn[:, None])).sum(1)).sum() * 2 * math.pi / nw
        return tot

    def sweep(self, nw, nu, nv):
        if self.host == "torus":
            b = base.torus_base(self.zA, self.half, self.tilt)
        else:
            b = (base.sphere_base if self.host == "sphere" else base.cyl_base)(self.zA, self.half)
        return b - self.ring(0, nw, nu, nv) - self.ring(1, nw, nu, nv)


if __name__ == "__main__":
    a = sys.argv
    G = Groove(a[1], *map(float, a[2:6]))
    got = G.sweep(*map(int, a[7:10])) if a[6] == "sweep" else G.rays(int(a[6]), int(a[7]))
    print(" ".join(a[1:]), f"{got:.6f}")
