"""The drawings of the noncommutative geometry inspired black hole of Nicolini, Smailagic and Spallucci, Phys. Lett. B
632, 547 (2006), arXiv:gr-qc/0510112, f = 1 - 2m/r with m = M erf(r/(2 sqrt(theta))) - (M r/sqrt(pi theta))
e^{-r^2/(4 theta)}.

Every drawing of the neutral hole is at theta = 1 and M = 3 sqrt(theta), where the horizons, the roots of f, are
r_- = 1.6026 and r_+ = 5.9973, with surface gravities kappa_- = 0.4017 and kappa_+ = 0.0827. The tortoise coordinate
r_* = int_0^r dr/f has no closed form; in partial fractions

    r_* = r + A_+ ln|r/r_+ - 1| + A_- ln|r/r_- - 1| + h(r),   A_+- = 1/f'(r_+-) = +-1/(2 kappa_+-),

with h(r) = int_0^r (1/f - 1 - A_+/(s - r_+) - A_-/(s - r_-)) ds smooth, found by quadrature on a table and a cubic
spline through it out to r = 14, where m = M to a part in 1e-21, and beyond as Schwarzschild's, 1/f = 1 + 2M/(r - 2M).
f(0) = 1, so r_*(0) = 0 and the centre r = 0 is a timelike line, a regular centre, as in Hayward's drawing
(conformal.hayward): the conformal diagram is Reissner and Nordstrom's tower with r = 0 on the vertical lines X =
+-pi/2, as Arraut, Batic and Nowakowski draw it, arXiv:1001.2226, their Fig. 1. The charged hole is drawn at M = 3
sqrt(theta) and Q = sqrt(theta), and the hole in five dimensions at M = 24 theta. noncommutative_black_hole.md
beside this file records every choice.
"""
import math

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import erf

METRIC = "noncommutative_black_hole"
EQUATOR = {"vartheta": "pi/2", "phi": "0"}
FIVE = {"psi": "pi/2", "vartheta": "pi/2", "phi": "0"}
HOLE = {"M": 3, "theta": 1}
CHARGED = {"M": 3, "Q": 1, "theta": 1}
HIGHER = {"M": 24, "theta": 1}
MASS = 3.0
PLANE = "($\\vartheta = \\pi/2$, $\\phi = 0$"
UNIT = "$\\sqrt\\theta$"
SHORT = "$M = 3\\sqrt\\theta$."


def mass(r):
    """m(r) at theta = 1 and M = 3."""
    r = np.asarray(r, dtype=float)
    return MASS * (erf(r / 2) - r / math.sqrt(math.pi) * np.exp(-r * r / 4))


def density(r):
    r = np.asarray(r, dtype=float)
    return MASS * np.exp(-r * r / 4) / (4 * math.pi) ** 1.5


def lapse(r):
    r = np.asarray(r, dtype=float)
    return 1 - 2 * mass(r) / r


def slope(r):
    """df/dr = 2m/r^2 - 8 pi r rho."""
    r = np.asarray(r, dtype=float)
    return 2 * mass(r) / (r * r) - 8 * math.pi * r * density(r)


RM, RP = brentq(lapse, 0.5, 3.0, xtol=1e-15, rtol=1e-15), brentq(lapse, 3.0, 10.0, xtol=1e-15, rtol=1e-15)
RESIDUES = (1 / float(slope(RP)), 1 / float(slope(RM)))      # A_+ = 1/(2 kappa_+) and A_- = -1/(2 kappa_-)
KAPPA = (abs(float(slope(RP))) / 2, abs(float(slope(RM))) / 2)
FAR = 14.0
LAMBDA = MASS / math.sqrt(math.pi)                             # M/(sqrt(pi) theta^(3/2)) at theta = 1
ELL = math.sqrt(3 / LAMBDA)                                    # the radius of de Sitter's sphere, pi^(1/4)


def _raw(s):
    return 1 / lapse(s) - 1 - RESIDUES[0] / (s - RP) - RESIDUES[1] / (s - RM)


GAP = 1e-4


def _remainder(s):
    """1/f less its two poles, smooth; within GAP of a pole, where the two cancel to a few digits, the straight line
    between its values GAP on either side, which differs from it by less than 1e-8 there."""
    s = np.asarray(s, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = _raw(s)
        for root in (RP, RM):
            lo, hi = float(_raw(root - GAP)), float(_raw(root + GAP))
            out = np.where(np.abs(s - root) < GAP, lo + (hi - lo) * (s - root + GAP) / (2 * GAP), out)
    return out


# The table of h, by a 24-point Gauss-Legendre rule on each step of 0.005; the horizons are nodes of the table.
_NODES = np.unique(np.concatenate([np.linspace(0.0, FAR, 2801), [RM, RP]]))
_GX, _GW = np.polynomial.legendre.leggauss(24)
_MID, _HALF = (_NODES[1:] + _NODES[:-1]) / 2, (_NODES[1:] - _NODES[:-1]) / 2
_STEPS = (_remainder(_MID[:, None] + _HALF[:, None] * _GX[None, :]) * _GW[None, :]).sum(axis=1) * _HALF
_H = np.concatenate([[0.0], np.cumsum(_STEPS)])
_SPLINE = CubicSpline(_NODES, _H)
_H_FAR = float(_H[-1])


def rstar(r):
    """The tortoise coordinate above, in units of sqrt(theta), zero at the centre."""
    r = np.asarray(r, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        logs = r + RESIDUES[0] * np.log(np.abs(r / RP - 1)) + RESIDUES[1] * np.log(np.abs(r / RM - 1))
        beyond = (_H_FAR + 2 * MASS * np.log((r - 2 * MASS) / (FAR - 2 * MASS))
                  - RESIDUES[0] * np.log((r - RP) / (FAR - RP)) - RESIDUES[1] * np.log((r - RM) / (FAR - RM)))
        h = np.where(r <= FAR, _SPLINE(np.clip(r, 0.0, FAR)), beyond)
    return logs + h


def away(gap=0.05):
    return lambda x, r: np.all([np.abs(r - z) > gap for z in (RP, RM)], axis=0) & (r > 1e-3)


# ---------------------------------------------------------------- the spacetime diagrams

def register_null(nr):
    x_label, t_label = "$r/\\sqrt\\theta$", "$t/\\sqrt\\theta$"
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, "static", "radial", "$t$ and $r$", ("t", "r"), (0, 8, -4, 4), x_label, t_label, HOLE, EQUATOR,
                   orient="ingoing", areal=True),
        nr.Diagram(METRIC, "eddington_finkelstein_ingoing", "finkelstein", "against $v - r$", ("v", "r"), (0, 10, -9, 3),
                   x_label, "$(v - r)/\\sqrt\\theta$", HOLE, EQUATOR, to_display=nr.FINKELSTEIN_IN, orient="ingoing",
                   tau="v - r", areal=True, step=0.001),
        nr.Diagram(METRIC, "eddington_finkelstein_outgoing", "finkelstein", "against $u + r$", ("u", "r"), (0, 10, -3, 9),
                   x_label, "$(u + r)/\\sqrt\\theta$", HOLE, EQUATOR, to_display=nr.FINKELSTEIN_OUT, orient="outgoing",
                   tau="u + r", areal=True, step=0.001),
        nr.Diagram(METRIC, "charged", "radial", "$t$ and $r$", ("t", "r"), (0, 8, -4, 4), x_label, t_label, CHARGED,
                   EQUATOR, orient="ingoing", areal=True),
        nr.Diagram(METRIC, "hyperspherical_five", "radial", "$t$ and $r$", ("t", "r"), (0, 6, -3, 3), x_label, t_label,
                   HIGHER, FIVE, orient="ingoing", areal=True),
    ))
    nr.CAPTIONS.update({
        (METRIC, "static", "radial"): [
            f"The plane of $t$ and $r$ {PLANE}, $M = 3\\sqrt\\theta$), the light cones narrowing to a line at the two "
            "horizons ($r_- = 1.60\\sqrt\\theta$, $r_+ = 6.00\\sqrt\\theta$) and widening to those of flat space at the "
            "regular centre $r = 0$."],
        (METRIC, "eddington_finkelstein_ingoing", "finkelstein"): [
            f"The plane of $v$ and $r$ {PLANE}, $M = 3\\sqrt\\theta$), the ingoing light rays at constant $v$ and the "
            "outgoing ones at constant $r$ on the two horizons ($r_- = 1.60\\sqrt\\theta$, $r_+ = 6.00\\sqrt\\theta$), "
            "both edges of every future cone between them pointing to smaller $r$."],
        (METRIC, "eddington_finkelstein_outgoing", "finkelstein"): [
            f"The plane of $u$ and $r$ {PLANE}, $M = 3\\sqrt\\theta$), the outgoing light rays at constant $u$ and the "
            "ingoing ones at constant $r$ on the two horizons ($r_- = 1.60\\sqrt\\theta$, $r_+ = 6.00\\sqrt\\theta$), "
            "both edges of every future cone between them pointing to larger $r$, in the white hole."],
        (METRIC, "charged", "radial"): [
            f"The plane of $t$ and $r$ {PLANE}) of the charged hole ($M = 3\\sqrt\\theta$, $Q = \\sqrt\\theta$), the "
            "light cones narrowing to a line at the two horizons ($r_- = 1.68\\sqrt\\theta$, $r_+ = 5.82\\sqrt\\theta$) "
            "and widening to those of flat space at the regular centre $r = 0$."],
        (METRIC, "hyperspherical_five", "radial"): [
            "The plane of $t$ and $r$ ($\\psi = \\vartheta = \\pi/2$, $\\phi = 0$) of the hole in five dimensions "
            "($M = 24\\theta$), the light cones narrowing to a line at the two horizons ($r_- = 1.51\\sqrt\\theta$, "
            "$r_+ = 4.41\\sqrt\\theta$) and widening to those of flat space at the regular centre $r = 0$."],
    })


# ---------------------------------------------------------------- the embedding diagrams

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: static_views(eb, ck, src)
    eb.CAPTIONS.update({
        (METRIC, "outside"): [
            "The equator ($\\vartheta = \\pi/2$) at $t = 0$ outside the outer horizon, joining a second "
            "exterior at the throat $r_+ = 6.00\\sqrt\\theta$ ($M = 3\\sqrt\\theta$)."],
        (METRIC, "inside"): [
            "The equator ($\\vartheta = \\pi/2$) at $t = 0$ inside the inner horizon ($M = 3\\sqrt\\theta$), "
            "from the regular centre, a cap of de Sitter's sphere, through the widest circle $r_- = 1.60\\sqrt\\theta$ "
            "into a second region."],
    })


def static_views(eb, ck, src):
    """The slice t = 0 outside r_+, through the outer bifurcation sphere into a second exterior, and inside r_-, from
    the centre through the inner bifurcation sphere, the widest circle, into the second region inside r_-. g_rr = 1/f
    with f = 1 - 2m/r at most 1, since m >= 0, so flat space holds each, dz/dr = sqrt(1/f - 1); at the centre the
    surface is the sphere of radius ell = sqrt(3/Lambda) of de Sitter's core, z = r^2/(2 ell) + O(r^4), which is
    checked. Between the horizons g_rr < 0 and a slice of constant t is no moment of space."""
    name = "Noncommutative black hole"
    sl = eb.Slice(src, METRIC, "static", "r", "\\phi", {"t": 0, **EQUATOR}, HOLE)
    rp, rm = sl.horizon_between(4.0, 8.0), sl.horizon_between(1.0, 2.5)
    ck.add(f"{name}: the horizons are at 5.9973 and 1.6026 sqrt(theta)", abs(rp - RP) + abs(rm - RM), 1e-12)
    ck.stops(f"{name}, between the horizons", sl, np.linspace(rm, rp, 402)[1:-1])
    top, radii = 15.0, (8.0, 10.0, 12.0)
    size = 2 * top
    end = "the surface extends to $r \\to \\infty$"
    near = eb.Piece("exterior", "sheet", sl, rp, top, 0.0, 1,
                    (("throat", "the throat $r = r_+$, the bifurcation sphere of the outer horizon, where the other "
                                "exterior begins"), ("edge", end)),
                    [(rp, "horizon", "$r = r_+$")] + [(r, "r", None) for r in radii] + [(top, "r", None)], size)
    far = eb.Piece("other_exterior", "sheet2", sl, rp, top, 0.0, -1, (("throat", "the throat $r = r_+$"), ("edge", end)),
                   [(r, "r2", None) for r in radii] + [(top, "r2", None)], size)
    for p in (near, far):
        ck.isometry(f"{name} outside, {p.id}", p)
        ck.radius(f"{name} outside, {p.id}, rho = r", p, lambda r: r, size)
    ck.join(f"{name} outside, the two sheets at the throat", near, rp, far, rp)
    outside = eb.Surface([near, far])
    fig = eb.figure_of([outside], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], rp, 0.0, "$r = r_+$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *near.at(10.0), "$10\\sqrt\\theta$")
    eb.ring_label(fig, [0, 0, 0], *near.at(top), "$15\\sqrt\\theta$")
    fig.legend("fill", "cover", "the exterior that $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, at $8$, $10$, $12$ and $15\\sqrt\\theta$")
    fig.legend("line", "r2", "the same radii on the other exterior")
    fig.legend("line", "horizon", "the throat $r = r_+$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    between = "Between the horizons $r$ is a time, and a slice of constant $t$ is no moment of space."
    views = [eb.view("outside", "Outside $r_+$", UNIT, [outside], fig.done(), settings=SHORT, stops=[between])]

    size = 2 * rm
    lo = eb.Piece("inside", "sheet", sl, 0.0, rm, 0.0, 1,
                  (("axis", "the regular centre $r = 0$, a cap of de Sitter's sphere"),
                   ("join", "the inner horizon $r = r_-$, the widest circle")),
                  [(0.5, "r", None), (1.0, "r", None), (rm, "horizon", "$r = r_-$")], size)
    lo.z = lo.z - lo.z[-1]
    hi = eb.Piece("other_inside", "sheet2", sl, 0.0, rm, -lo.z[0], -1,
                  (("axis", "the centre of the other region"), ("join", "the inner horizon $r = r_-$")),
                  [(0.5, "r2", None), (1.0, "r2", None)], size)
    for p in (lo, hi):
        ck.isometry(f"{name} inside, {p.id}", p)
        ck.radius(f"{name} inside, {p.id}, rho = r", p, lambda r: r, size)
    ck.join(f"{name} inside, the two sides at r-", lo, rm, hi, rm)
    small = np.array([p for p in lo.data()["points"] if 0 < p[0] <= 0.05])
    ck.add(f"{name} inside: at the centre the surface is de Sitter's sphere of radius pi^(1/4), z = r^2/(2 ell)",
           float(np.max(np.abs((small[:, 2] - lo.data()["points"][0][2]) - small[:, 0] ** 2 / (2 * ELL)))), 2e-5)
    inside = eb.Surface([lo, hi])
    fig = eb.figure_of([inside], {"sheet": "cover"}, size, eb.Camera(-90, 22))
    eb.ring_label(fig, [0, 0, 0], rm, 0.0, "$r = r_-$", dx=10)
    fig.legend("fill", "cover", "the region that $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, at $0.5$ and $1\\sqrt\\theta$")
    fig.legend("line", "r2", "the same radii in the other region")
    fig.legend("line", "horizon", "the widest circle $r = r_-$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    views.append(eb.view("inside", "Inside $r_-$", UNIT, [inside], fig.done(), settings=SHORT, stops=[between]))
    return views


# ---------------------------------------------------------------- the moments on the other drawings

def register_slices(sl):
    def marks(sign=0):
        """The moment t = 0 outside r_+ and inside r_-: along r in the static chart (sign 0), and in the ingoing (1)
        or outgoing (-1) chart as v = r_* or u = -r_*, each part crowding toward its horizon."""
        out = []
        for view_id in ("outside", "inside"):
            m, = sl.moments(METRIC, view_id)
            lo, hi = m.reach("static", "r")
            if not sign:
                out.append(sl.Mark(m, sl.along(0.0, lo, hi)))
                continue
            r = sl.near(lo, hi) if view_id == "outside" else (lo + hi) - sl.near(lo, hi)[::-1]
            out.append(sl.Mark(m, [np.column_stack([sign * rstar(r), r])]))
        return out
    sl.FLAT.update({
        (METRIC, "static", "radial"): lambda: marks(),
        (METRIC, "eddington_finkelstein_ingoing", "finkelstein"): lambda: marks(1),
        (METRIC, "eddington_finkelstein_outgoing", "finkelstein"): lambda: marks(-1),
        # The charged hole and the hole in five dimensions are other spacetimes, with no moment of the neutral one.
        (METRIC, "charged", "radial"): lambda: [],
        (METRIC, "hyperspherical_five", "radial"): lambda: [],
    })
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: tower_views(cf, ck, src)
    text = ("The maximal extension ($M = 3\\sqrt\\theta$), each point in the diagram a 2-sphere, the Reissner-Nordström sequence of "
            "regions with the regular centre $r = 0$ a timelike line inside each inner horizon.")
    cf.CAPTIONS.update({(METRIC, "static"): [text], (METRIC, "ingoing"): [text], (METRIC, "outgoing"): [text]})


def make_tower(cf, ck, pl):
    """A tower of the two horizons whose tortoise coordinate is the one above, checked against the published metric at
    points: (dr_*/dr) f = 1 by a centred difference, f(r_+-) = 0 and kappa = |f'|/2 at each root, r_*(0) = 0, and
    the two branches of h equal at r = 14."""
    sp = cf.sp
    r = pl.x1
    G = sp.lambdify(r, -pl.g[0, 0], cf.nr.numeric_modules(-pl.g[0, 0]))
    F = sp.lambdify(r, pl.gi[1, 1], cf.nr.numeric_modules(pl.gi[1, 1]))
    x = np.array([0.3, 1.0, 2.5, 4.0, 7.0, 12.0, 13.9, 14.1, 20.0, 35.0])
    d = 1e-5
    ck.limit("Noncommutative black hole: (dr_*/dr) f = 1 against the published g_tt",
             (rstar(x + d) - rstar(x - d)) / (2 * d) * G(x), [1.0] * len(x), 1e-7)
    ck.limit("Noncommutative black hole: g_tt g_rr = -1", G(x) / F(x), [1.0] * len(x), 1e-12)
    ck.limit("Noncommutative black hole: the published g^rr vanishes at both horizons", F(np.array([RP, RM])),
             [0.0, 0.0], 1e-12)
    ck.limit("Noncommutative black hole: r_*(0) = 0", [float(rstar(1e-12))], [0.0], 1e-10)
    ck.limit("Noncommutative black hole: the two branches of h meet at r = 14",
             [float(rstar(FAR - 1e-9)) - float(rstar(FAR + 1e-9))], [0.0], 1e-7)

    class Tower(cf.Tower):
        def __init__(self):
            self.roots = [sp.Float(RP, 17), sp.Float(RM, 17)]
            self.A = [sp.Float(a, 17) for a in RESIDUES]
            self.kappa = [sp.Float(k, 17) for k in KAPPA]
            for Ai, ki in zip(self.A, self.kappa):
                assert abs(abs(float(Ai)) - 1 / (2 * float(ki))) < 1e-12, "a residue is not 1/2k"
            self.kp = KAPPA[0]
            self.Af = list(RESIDUES)
            self.rf = [RP, RM]

        def rstar(self, x):
            return rstar(x)
    return Tower()


def tower_views(cf, ck, src):
    """Reissner and Nordstrom's tower with the regular centre, as Hayward's drawing has it (conformal.hayward): r_*(0) =
    0, so r = 0 is the vertical line X = pi/2 of each inner cell III, as Arraut, Batic and Nowakowski draw it. The
    static chart covers the exterior I, the black hole II and the inner region III; the ingoing chart I, II and the
    inner region III' on the other side, where the cell's own time is r_* - v; the outgoing chart I, the white hole IV
    and the inner region below it, where the cell's own time is -u - r_*. Each is checked against its own published
    metric in each cell and to be continuous across both horizons."""
    name = "Noncommutative black hole"
    HALF, PI, Q4 = cf.HALF, cf.PI, cf.Q4
    pl = cf.Plane(src, METRIC, "static", ("t", "r"), EQUATOR, HOLE)
    assert pl.g[0, 1] == 0
    T = make_tower(cf, ck, pl)
    rp, rm = T.rf
    ck.limit(f"{name}: the surface gravities are 0.0827 and 0.4017 over sqrt(theta)", list(KAPPA),
             [0.0827389058853458, 0.401662053250499], 1e-9)

    def cell(c, k=0):
        return lambda t, r: tuple(x + k * PI for x in T.pq(c, t, r))
    span = 15
    for c, lo, hi, future in (("I", rp + 1e-3, 40, (1, 0)), ("II", rm + 1e-3, rp - 1e-3, (0, -1)),
                              ("III", 1e-3, rm - 1e-3, (-1, 0)), ("III'", 1e-3, rm - 1e-3, (-1, 0)),
                              ("IV", rm + 1e-3, rp - 1e-3, (0, 1)), ("I'", rp + 1e-3, 40, (-1, 0))):
        ck.chart(f"{name} static, cell {c}", pl, cell(c), ck.uniform(-span, span), ck.uniform(lo, hi),
                 lambda t, r, future=future: future)
    for c in ("III", "III'"):
        ck.chart(f"{name} static, cell {c} a period down", pl, cell(c, -1), ck.uniform(-span, span),
                 ck.uniform(1e-3, rm - 1e-3), lambda t, r: (-1, 0))
    p, q = T.pq("III", np.array([-6.0, 0.0, 6.0]), np.zeros(3))
    ck.limit(f"{name}: r = 0 lies on the vertical line X = pi/2", q - p, [HALF] * 3, 1e-10)
    ck.settles(f"{name}: the Kretschmann scalar settles at the centre",
               pl.kretschmann(np.zeros(3), np.full(3, 1e-3)), pl.kretschmann(np.zeros(3), np.full(3, 1e-4)))
    ck.limit(f"{name}: the Kretschmann scalar at the centre is de Sitter's 8 Lambda^2/3",
             pl.kretschmann(0.0, 1e-4), [8 * LAMBDA ** 2 / 3], 1e-6)
    ck.finite(f"{name}: the Kretschmann scalar is finite at both horizons",
              pl.kretschmann(np.zeros(2), np.array([rp, rm])))

    def ingoing(w, r):
        w, r = np.broadcast_arrays(np.asarray(w, dtype=float), np.asarray(r, dtype=float))
        rs = T.rstar(r)
        p, q = np.empty(w.shape), np.empty(w.shape)
        for mask, c, t in ((r > rp, "I", w - rs), ((r < rp) & (r > rm), "II", w - rs), (r < rm, "III'", rs - w)):
            if mask.any():
                p[mask], q[mask] = T.pq(c, t[mask], r[mask])
        return p, q

    def outgoing(w, r):
        w, r = np.broadcast_arrays(np.asarray(w, dtype=float), np.asarray(r, dtype=float))
        rs = T.rstar(r)
        p, q = np.empty(w.shape), np.empty(w.shape)
        for mask, c, t, k in ((r > rp, "I", w + rs, 0), ((r < rp) & (r > rm), "IV", w + rs, 0),
                              (r < rm, "III'", -w - rs, -1)):
            if mask.any():
                p[mask], q[mask] = cell(c, k)(t[mask], r[mask])
        return p, q
    planes = {"ingoing": cf.Plane(src, METRIC, "eddington_finkelstein_ingoing", ("v", "r"), EQUATOR, HOLE),
              "outgoing": cf.Plane(src, METRIC, "eddington_finkelstein_outgoing", ("u", "r"), EQUATOR, HOLE)}
    for way, fmap, future in (("ingoing", ingoing, (1, -60)), ("outgoing", outgoing, (1, 60))):
        for part, lo, hi in (("outside r+", rp + 1e-3, 40), ("between the horizons", rm + 1e-3, rp - 1e-3),
                             ("inside r-", 1e-3, rm - 1e-3)):
            ck.chart(f"{name} {way}, {part}", planes[way], fmap, ck.uniform(-span, span), ck.uniform(lo, hi),
                     lambda w, r, future=future: future)
    w = np.array([-3.0, 0.0, 2.5])
    power = T.kp / KAPPA[1]
    for way, fmap, index, edge in (("ingoing", ingoing, 0, HALF), ("outgoing", outgoing, 1, -HALF)):
        ck.limit(f"{name} {way}: the map is continuous across r+",
                 fmap(w, np.full(3, rp + 1e-9)), fmap(w, np.full(3, rp - 1e-9)), 1e-6)
        # Across r_- the map is continuous and no more: on either side the coordinate that changes along the ray
        # closes on the same edge of the cell as |r - r_-|^(kappa_+/kappa_-), the power 0.206, so each side is held
        # to that law: ln tan d against ln|r - r_-| has the slope kappa_+/kappa_-.
        for side, text in ((1, "above"), (-1, "below")):
            logs = [np.log(np.tan(np.abs(fmap(w, np.full(3, rm + side * d))[index] - edge)))
                    for d in (2.0 ** -20, 2.0 ** -36)]
            ck.limit(f"{name} {way}: {text} r-, the map closes on the edge of its cell as (r - r_-)^(k+/k-)",
                     (logs[0] - logs[1]) / (16 * math.log(2)), [power] * 3, 1e-6)
    ck.limit(f"{name}: an ingoing ray keeps q = arctan e^(k v) through all three cells",
             ingoing(np.full(3, 0.7), np.array([8.0, 3.0, 0.8]))[1], [float(np.arctan(np.exp(T.kp * 0.7)))] * 3, 1e-12)
    ck.limit(f"{name}: an outgoing ray keeps p = -arctan e^(-k u) through all three cells",
             outgoing(np.full(3, 0.7), np.array([8.0, 3.0, 0.8]))[0], [-float(np.arctan(np.exp(-T.kp * 0.7)))] * 3,
             1e-12)
    ck.limit(f"{name}: the ingoing and static coordinates put one event at one point",
             ingoing(2.0 + T.rstar(8.0), 8.0), T.pq("I", 2.0, 8.0), 1e-12)
    ck.limit(f"{name}: the outgoing and static coordinates put one event at one point",
             outgoing(2.0 - T.rstar(8.0), 8.0), T.pq("I", 2.0, 8.0), 1e-12)

    box = [-PI - 0.45, PI + 0.45, -2 * PI - 0.1, 2 * PI + 0.1]
    T0, T1 = box[2], box[3]
    polygons = dict(cf.CELL_POLYGON)
    polygons["III"] = [(0, HALF), (HALF, HALF), (HALF, PI)]
    polygons["III'"] = [(HALF, 0), (HALF, HALF), (PI, HALF)]
    CELLS = [("I", 0), ("I'", 0), ("II", 0), ("IV", 0), ("III", 0), ("III'", 0), ("III", -1), ("III'", -1),
             ("IV", 1), ("II", -1), ("I", 1), ("I'", 1), ("I", -1), ("I'", -1)]

    def polygon(c, k):
        return cf.clip_polygon([cf.point(pp + k * PI, qq + k * PI) for pp, qq in polygons[c]], T0, T1)

    def clipped(p, q):
        X, Tm = cf.xt(p, q)
        bad = (Tm < T0) | (Tm > T1)
        return np.where(bad, np.nan, p), np.where(bad, np.nan, q)

    def segment(v, cls, a, b, k):
        (xa, ta), (xb, tb) = cf.point(a[0] + k * PI, a[1] + k * PI), cf.point(b[0] + k * PI, b[1] + k * PI)
        if ta > tb:
            (xa, ta), (xb, tb) = (xb, tb), (xa, ta)
        lo, hi = max(ta, T0), min(tb, T1)
        if lo >= hi and ta != tb:
            return
        if ta != tb:
            xa, xb = (xa + (xb - xa) * (lo - ta) / (tb - ta), xa + (xb - xa) * (hi - ta) / (tb - ta))
            ta, tb = lo, hi
        v.line(cls, [[[xa, ta], [xb, tb]]])

    def edges(v):
        for c, k in CELLS:
            if c == "I":
                segment(v, "scri", (-HALF, 0), (-HALF, HALF), k)
                segment(v, "scri", (-HALF, HALF), (0, HALF), k)
                segment(v, "horizon", (0, 0), (0, HALF), k)
                segment(v, "horizon", (-HALF, 0), (0, 0), k)
            elif c == "I'":
                segment(v, "scri", (0, -HALF), (HALF, -HALF), k)
                segment(v, "scri", (HALF, -HALF), (HALF, 0), k)
                segment(v, "horizon", (0, 0), (HALF, 0), k)
                segment(v, "horizon", (0, -HALF), (0, 0), k)
            elif c in ("II", "IV"):
                sign = 1 if c == "II" else -1
                for a, b in (((0, 0), (HALF, 0)), ((HALF, 0), (HALF, HALF)), ((HALF, HALF), (0, HALF)), ((0, HALF), (0, 0))):
                    segment(v, "horizon", (sign * a[0], sign * a[1]), (sign * b[0], sign * b[1]), k)
            elif c == "III":
                segment(v, "centre", (0, HALF), (HALF, PI), k)
            else:
                segment(v, "centre", (HALF, 0), (PI, HALF), k)

    times = [c / T.kp for c in (-1.6, -0.6, 0, 0.6, 1.6)]
    rI = cf.nice_all(cf.even_radii(T, "I", 4, rp, np.inf), [rp])
    rII = cf.nice_all(cf.even_radii(T, "II", 4, rm, rp), [rm, rp])
    rIII = cf.nice_all(cf.even_radii(T, "III", 3, 0, rm, xmax=HALF), [0, rm])
    radii = {"I": rI, "I'": rI, "II": rII, "IV": rII, "III": rIII, "III'": rIII}
    ranges = {"I": (rp, np.inf), "I'": (rp, np.inf), "II": (rm, rp), "IV": (rm, rp), "III": (0, rm), "III'": (0, rm)}
    tt = cf.spread(-np.inf, np.inf, 500, 10)

    def labels(v):
        for sx in (1, -1):
            v.layers.append({"kind": "point", "class": "infinity", "at": [round(sx * PI, 4), 0.0]})
            v.label_xt([sx * PI, 0], "$i^0$", "l" if sx > 0 else "r", dx=6 * sx)
            for dT, text, anchor, dy in ((HALF, "$i^+$", "b", -2), (-HALF, "$i^-$", "t", 2)):
                v.layers.append({"kind": "point", "class": "infinity", "at": [round(sx * HALF, 4), round(dT, 4)]})
                v.label_xt([sx * HALF, dT], text, anchor + ("l" if sx > 0 else "r"), dx=5 * sx, dy=dy)
            v.label_xt([sx * 3 * Q4, Q4], "$\\mathscr{I}^+$", "bl" if sx > 0 else "br", dx=4 * sx, dy=-3)
            v.label_xt([sx * 3 * Q4, -Q4], "$\\mathscr{I}^-$", "tl" if sx > 0 else "tr", dx=4 * sx, dy=3)
            v.label_xt([sx * HALF, 0.3], "exterior", cls="region")
            for up in (1, -1):
                v.label_xt([sx * HALF, up * (PI + 0.7)], "$r = 0$", "l" if sx > 0 else "r", dx=8 * sx)
                v.label_xt([sx * 0.9, up * (PI + 0.2)], "$r < r_-$", cls="region")
        v.label_xt([0, HALF + 0.1], "black hole", cls="region")
        v.label_xt([0, -HALF - 0.1], "white hole", cls="region")
        v.label_xt([Q4, Q4], "$r_+$", "tl", "small", dx=5, dy=1)
        v.label_xt([Q4, 3 * Q4], "$r_-$", "bl", "small", dx=5, dy=-1)

    outside, inside = cf.slices.moments(METRIC, "outside")[0], cf.slices.moments(METRIC, "inside")[0]

    def through(cells, k, far, near):
        p, q = cf.through_bifurcation(T, cells, far, near)
        return p + k * PI, q + k * PI
    out_line = through(("I'", "I"), 0, *outside.reach("static", "r")[::-1])
    in_reach = inside.reach("static", "r")

    views = []
    for vid, label, system, cover, k_inside in (
            ("static", "Static Spherical", "static", (("I", 0), ("II", 0), ("III", 0)), 0),
            ("ingoing", "Ingoing Eddington-Finkelstein", "eddington_finkelstein_ingoing",
             (("I", 0), ("II", 0), ("III'", 0)), 0),
            ("outgoing", "Outgoing Eddington-Finkelstein", "eddington_finkelstein_outgoing",
             (("I", 0), ("IV", 0), ("III'", -1)), -1)):
        v = cf.View(vid, label, box, system)
        for c, k in CELLS:
            v.fill("region", polygon(c, k))
        for c, k in cover:
            v.fill("cover", polygon(c, k))
        for c, k in CELLS:
            for r in radii[c]:
                v.curve("r", *clipped(*cell(c, k)(tt, np.full_like(tt, r))))
        if vid == "static":
            for c, k in CELLS:
                rr = cf.spread(*ranges[c], 600, 16)
                for t0 in times:
                    v.curve("t", *clipped(*cell(c, k)(np.full_like(rr, t0), rr)))
            v.legend("cover", "the regions $t$ and $r$ cover")
            v.legend("t", "$t$ constant")
        else:
            fmap, coordinate, kind = (ingoing, "v", "an ingoing") if vid == "ingoing" else (outgoing, "u", "an outgoing")
            for r0 in (0.0, rm, rp):
                rr = cf.spread(r0, rm if r0 == 0.0 else rp if r0 == rm else np.inf, 400, 14)
                for w in (-12, -8, -4, 0, 4, 8, 12):
                    v.curve("null", *clipped(*fmap(np.full_like(rr, w), rr)))
            v.legend("cover", f"the regions ${coordinate}$ and $r$ cover")
            v.legend("null", f"${coordinate}$ constant, {kind} light ray")
        edges(v)
        labels(v)
        v.set(fade={"top": 0.9, "bottom": 0.9})
        v.legend("r", "$r$ constant")
        v.legend("horizon", "the horizons $r_+$ and $r_-$")
        v.legend("centre", "the regular centre $r = 0$")
        v.legend("scri", "null infinity $\\mathscr{I}^\\pm$")
        v.set(settings=SHORT)
        v.slice(outside, [out_line])
        v.slice(inside, [through(("III'", "III"), k_inside, *in_reach)])
        views.append(v)
    return views


# ---------------------------------------------------------------- the curvature figure

CURVATURE_REACH = 8
K_SCALE = {"kind": "log", "from": 1e-3, "to": 1e2}
R_SCALE = {"kind": "symlog", "from": -1, "to": 10, "linear": 1e-2}


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: [curvature(cv, ck, src)]
    cv.RICCI_BESIDE.update({(METRIC, "hole"): "Schwarzschild's $R = 0$"})


def curvature(cv, ck, src):
    """Both published scalars of the static hole against r at theta = 1 and M = 3, with Schwarzschild's at r_s = 2M.
    The Kretschmann scalar is greatest at the regular centre, de Sitter's 8 Lambda^2/3 with Lambda = M/(sqrt(pi)
    theta^(3/2)), and the Ricci scalar, 4 pi rho (8 theta - r^2)/theta, changes sign at r = 2 sqrt(2 theta). The null
    charts publish the same scalars."""
    name = METRIC
    params = {"M": MASS, "\\theta": 1.0}
    names, values = list(params), list(params.values())
    where = f"{name} hole"
    x_axis = cv.axis("$r/\\sqrt\\theta$", 0, CURVATURE_REACH)
    panels = [{"id": f, "name": f"${f}\\,\\theta^{n}$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}
              for f, n, scale in (("K", 2, K_SCALE), ("R", 1, R_SCALE))]
    panels[1]["name"] = "$R\\,\\theta$"
    cv.shape_checks(ck, where, [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    K = cv.nr_published(src, name, "static", "kretschmann", ["r"], names)
    R = cv.nr_published(src, name, "static", "ricci_scalar", ["r"], names)
    grr = cv.nr_published(src, name, "static", "inverse_metric_components", ["r"], names, ("r", "r"))
    K_s = cv.nr_published(src, "schwarzschild", "spherical", "kretschmann", ["r"], ["r_s"])
    R_s = cv.nr_published(src, "schwarzschild", "spherical", "ricci_scalar", ["r"], ["r_s"])
    out = np.linspace(0, CURVATURE_REACH, cv.SAMPLES)[1:]
    for system in ("eddington_finkelstein_ingoing", "eddington_finkelstein_outgoing"):
        for field, fn in (("kretschmann", K), ("ricci_scalar", R)):
            other = cv.nr_published(src, name, system, field, ["r"], names)
            ck(f"{where} the {system} chart publishes the static chart's {field}",
               np.allclose(other(out, *values), fn(out, *values), rtol=1e-12, atol=0))
    marks = [{"class": "horizon", "x": x} for x in cv.zeros(ck, f"{where} horizons", grr, 1e-9, CURVATURE_REACH, values)]
    ck(f"{where} its two horizons, r_- = 1.6026 and r_+ = 5.9973 sqrt(theta)",
       len(marks) == 2 and all(abs(m["x"] - x) < 1e-8 for m, x in zip(marks, (RM, RP))), f"{marks}")
    fine = np.linspace(1e-3, CURVATURE_REACH, 40000)
    k = K(fine, *values)
    ck(f"{where} K is greatest at the centre, de Sitter's 8 Lambda^2/3 = 7.639/theta^2, and falls outward",
       bool(np.all(np.diff(k) < 0)) and abs(float(k[0]) / (8 * LAMBDA ** 2 / 3) - 1) < 1e-5, f"{k[0]}")
    ck(f"{where} R at the centre is 4 Lambda", abs(float(R(fine[:1], *values)[0]) / (4 * LAMBDA) - 1) < 1e-5)
    signs = cv.zeros(ck, f"{where} R", R, 1e-9, CURVATURE_REACH, values)
    ck(f"{where} R changes sign at r = 2 sqrt(2 theta) alone",
       len(signs) == 1 and abs(signs[0] - 2 * math.sqrt(2)) < 1e-6, f"{signs}")
    curves = (cv.line_curves(ck, f"{where} Schwarzschild", "K", "reference", K_s, "r", x_axis, K_SCALE, height["K"],
                             {"r_s": 2 * MASS})
              + cv.line_curves(ck, f"{where} Schwarzschild", "R", "reference", R_s, "r", x_axis, R_SCALE, height["R"],
                               {"r_s": 2 * MASS})
              + cv.line_curves(ck, where, "K", "K", K, "r", x_axis, K_SCALE, height["K"], params)
              + cv.line_curves(ck, where, "R", "R", R, "r", x_axis, R_SCALE, height["R"], params))
    # The published K divides by r^6, so at the point r = 0 itself it evaluates to nothing; its limit there is the
    # 7.64 checked above, inside the panel.
    up, down = cv.beyond(K, x_axis, K_SCALE, values)
    ck(f"{where} K stays in its panel, the point r = 0 aside", all(a == b == 0.0 for a, b in up) and not down,
       f"{up} {down}")
    up, down = cv.beyond(R, x_axis, R_SCALE, values)
    ck(f"{where} R stays in its panel", not up and not down, f"{up} {down}")
    return {
        "id": "hole", "label": "$M = 3\\sqrt\\theta$", "kind": "line", "x": x_axis, "panels": panels,
        "curves": curves, "marks": marks,
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "reference", "Schwarzschild"],
                   ["line", "horizon", "horizon"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the static hole against $r$ "
                    "($M = 3\\sqrt\\theta$), beside Schwarzschild's ($r_s = 2M$), $K$ greatest at the regular centre "
                    "($8\\Lambda^2/3 = 7.64/\\theta^2$) and $R$ changing sign at $r = 2\\sqrt{2\\theta}$."],
        "ricci_sentences": [],
        "settings": SHORT, "clip": "Log; signed log.",
        "per_scalar": cv.scalar_clips("Log.", "Signed log.", reference="Schwarzschild's $R = 0$"),
    }
