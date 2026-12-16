"""The drawings of the Kehagias-Sfetsos black hole, Phys. Lett. B 678, 123 (2009), arXiv:0905.0477, f = 1 + omega r^2 -
sqrt(omega^2 r^4 + 4 omega M r), and of Park's family, JHEP 09 (2009) 123, arXiv:0905.4480.

Every drawing of the static chart is at omega M^2 = 5/8 in units of M, where the horizons, the roots of
2 omega r^2 - 4 omega M r + 1, are r_pm = M (1 pm 1/sqrt 5), r_- = 0.5528 M and r_+ = 1.4472 M, with surface gravities
kappa_+ = 0.1211/M and kappa_- = 0.2347/M, a ratio of 1.94 that keeps the region inside r_- clear of r = 0 in the
conformal diagram. The tortoise coordinate r_* = int_0^r dr/f has no closed form, since 1/f = (1 + omega r^2 + W)/
(2 omega (r - r_+)(r - r_-)) holds the radical; in partial fractions

    r_* = r + A_+ ln|r/r_+ - 1| + A_- ln|r/r_- - 1| + h(r),   A_pm = 1/f'(r_pm) = pm 1/(2 kappa_pm),

with h(r) = int_0^r (1/f - 1 - A_+/(s - r_+) - A_-/(s - r_-)) ds smooth, found by quadrature on a table and a cubic spline
through it out to r = 100 M, and beyond as Schwarzschild's, 1/f = 1 + 2M/(r - 2M), whose difference from 1/f is of order
2M^2/(omega r^4), below 4e-8 there. f(0) = 1, so r_*(0) = 0 and r = 0 is a timelike line: the conformal diagram is Reissner
and Nordstrom's tower with r = 0 on the vertical lines X = pi/2, a curvature singularity where the Kretschmann scalar
diverges as 81 omega M/(4 r^3). Park's chart is drawn in units of 1/sqrt(omega), at Lambda_W = -omega/5 and beta = 5 sqrt(omega), its horizons at
0.224 and 1.756.
kehagias_sfetsos.md beside this file records every choice.
"""
import math

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

METRIC = "kehagias_sfetsos"
EQUATOR = {"theta": "pi/2", "phi": "0"}
OMEGA, MASS = 0.625, 1.0
HOLE = {"M": 1, "omega": "5/8"}
PARK = {"omega": "1", "Lambda_W": "-1/5", "beta": "5"}
PLANE = "($\\theta = \\pi/2$, $\\phi = 0$"
UNIT = "$M$"
SHORT = "$\\omega M^2 = 5/8$."


def lapse(r, omega=OMEGA, mass=MASS):
    r = np.asarray(r, dtype=float)
    return 1 + omega * r * r - np.sqrt(omega * omega * r ** 4 + 4 * omega * mass * r)


def slope(r, omega=OMEGA, mass=MASS):
    """df/dr = 2 omega r - 2 omega (omega r^3 + M)/W."""
    r = np.asarray(r, dtype=float)
    return 2 * omega * r - 2 * omega * (omega * r ** 3 + mass) / np.sqrt(omega * omega * r ** 4 + 4 * omega * mass * r)


def park_lapse(r, omega=1.0, Lambda=-0.2, beta=5.0):
    r = np.asarray(r, dtype=float)
    return 1 + (omega - Lambda) * r * r - np.sqrt(omega * (omega - 2 * Lambda) * r ** 4 + beta * r)


RP, RM = MASS * (1 + 1 / math.sqrt(5)), MASS * (1 - 1 / math.sqrt(5))
RESIDUES = (1 / float(slope(RP)), 1 / float(slope(RM)))      # A_+ = 1/(2 kappa_+) and A_- = -1/(2 kappa_-)
KAPPA = (abs(float(slope(RP))) / 2, abs(float(slope(RM))) / 2)
PARK_RP, PARK_RM = brentq(park_lapse, 1.0, 3.0, xtol=1e-15), brentq(park_lapse, 0.05, 0.9, xtol=1e-15)
FAR = 100.0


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


# The table of h, by a 24-point Gauss-Legendre rule on each step of 0.005 M; the horizons are nodes of the table,
# and near the centre, where 1/f = 1 + 2 sqrt(omega M r) + ..., nodes spaced by factors of 1.1 hold the spline
# to the square root.
_NODES = np.unique(np.concatenate([np.linspace(0.0, FAR, 20001), [RM, RP], np.geomspace(1e-10, 0.05, 220)]))
_GX, _GW = np.polynomial.legendre.leggauss(24)
_MID, _HALF = (_NODES[1:] + _NODES[:-1]) / 2, (_NODES[1:] - _NODES[:-1]) / 2
_STEPS = (_remainder(_MID[:, None] + _HALF[:, None] * _GX[None, :]) * _GW[None, :]).sum(axis=1) * _HALF
_H = np.concatenate([[0.0], np.cumsum(_STEPS)])
_SPLINE = CubicSpline(_NODES, _H)
_H_FAR = float(_H[-1])


def rstar(r):
    """The tortoise coordinate above, in units of M, zero at the centre."""
    r = np.asarray(r, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        logs = r + RESIDUES[0] * np.log(np.abs(r / RP - 1)) + RESIDUES[1] * np.log(np.abs(r / RM - 1))
        beyond = (_H_FAR + 2 * MASS * np.log((r - 2 * MASS) / (FAR - 2 * MASS))
                  - RESIDUES[0] * np.log((r - RP) / (FAR - RP)) - RESIDUES[1] * np.log((r - RM) / (FAR - RM)))
        h = np.where(r <= FAR, _SPLINE(np.clip(r, 0.0, FAR)), beyond)
    return logs + h


# ---------------------------------------------------------------- the spacetime diagrams

def register_null(nr):
    x_label, t_label = "$r/M$", "$ct/M$"
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, "static", "radial", "$t$ and $r$", ("t", "r"), (0, 3, -1.5, 1.5), x_label, t_label, HOLE,
                   EQUATOR, orient="ingoing", areal=True),
        nr.Diagram(METRIC, "park", "radial", "$t$ and $r$", ("t", "r"), (0, 3, -1.5, 1.5), "$r\\sqrt\\omega$",
                   "$ct\\sqrt\\omega$", PARK, EQUATOR, orient="ingoing", areal=True),
    ))
    nr.CAPTIONS.update({
        (METRIC, "static", "radial"): [
            f"The plane of $t$ and $r$ {PLANE}, $\\omega M^2 = 5/8$), the light cones narrowing to a line at the two "
            f"horizons ($r_- = {RM:.3f}M$, $r_+ = {RP:.3f}M$) and widening toward those of flat space at the timelike "
            "curvature singularity $r = 0$."],
        (METRIC, "park", "radial"): [
            f"The plane of $t$ and $r$ {PLANE}) of Park's family in units of $1/\\sqrt\\omega$ "
            f"($\\Lambda_W = -\\omega/5$, $\\beta = 5\\sqrt\\omega$), the light cones narrowing to a line at the two "
            f"horizons ($r = {PARK_RM:.2f}$, ${PARK_RP:.2f}$) and widening toward flat space's at the singularity $r = 0$."],
    })


# ---------------------------------------------------------------- the embedding diagrams

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: static_views(eb, ck, src)
    eb.CAPTIONS.update({
        (METRIC, "outside"): [
            f"The equator ($\\theta = \\pi/2$) at $t = 0$ outside the outer horizon, joining a second exterior at the "
            f"throat $r_+ = {RP:.3f}M$ ($\\omega M^2 = 5/8$)."],
        (METRIC, "inside"): [
            f"The equator ($\\theta = \\pi/2$) at $t = 0$ inside the inner horizon ($\\omega M^2 = 5/8$), from the "
            f"curvature singularity $r = 0$ through the widest circle $r_- = {RM:.3f}M$ into a second region."],
    })


# z rises as r^(5/4) from the centre, where a chord from r = 0 to r = a misses its proper length by about
# 0.02 sqrt(a/M) of it, so knots spaced by factors of two down to 2^-20 M keep the first chord well within the check's
# 2e-4 along and across, with rho and z written to 1e-11 of the piece, so their rounding stays far below it.
CENTRE_KNOTS = tuple(2.0 ** -k for k in range(6, 21))


def static_views(eb, ck, src):
    """The slice t = 0 outside r_+, through the outer bifurcation sphere into a second exterior, and inside r_-, from
    the centre through the inner bifurcation sphere, the widest circle, into the second region inside r_-. g_rr = 1/f
    with f at most 1, since omega r^2 <= W, so flat space holds each, dz/dr = sqrt(1/f - 1); near the centre
    1/f - 1 = 2 sqrt(omega M r) + ..., so the surface leaves r = 0 flat, z = (4 sqrt 2/5)(omega M)^(1/4) r^(5/4) + ....
    Between the horizons g_rr < 0 and a slice of constant t is no moment of space."""
    name = "Kehagias-Sfetsos black hole"
    sl = eb.Slice(src, METRIC, "static", "r", "\\phi", {"t": 0, **EQUATOR}, HOLE)
    rp, rm = sl.horizon_between(1.0, 2.0), sl.horizon_between(0.2, 0.9)
    ck.add(f"{name}: the horizons are at M (1 pm 1/sqrt 5)", abs(rp - RP) + abs(rm - RM), 1e-12)
    ck.stops(f"{name}, between the horizons", sl, np.linspace(rm, rp, 402)[1:-1])
    top, radii = 5.0, (2.0, 3.0, 4.0)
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
    eb.ring_label(fig, [0, 0, 0], *near.at(3.0), "$3M$")
    eb.ring_label(fig, [0, 0, 0], *near.at(top), "$5M$")
    fig.legend("fill", "cover", "the exterior that $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, at $2$, $3$, $4$, and $5M$")
    fig.legend("line", "r2", "the same radii on the other exterior")
    fig.legend("line", "horizon", "the throat $r = r_+$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    between = "Between the horizons $r$ is a time, and a slice of constant $t$ is no moment of space."
    views = [eb.view("outside", "Outside $r_+$", UNIT, [outside], fig.done(), settings=SHORT, stops=[between])]

    size = 2 * rm
    lo = eb.Piece("inside", "sheet", sl, 0.0, rm, 0.0, 1,
                  (("axis", "the centre $r = 0$, a curvature singularity"),
                   ("join", "the inner horizon $r = r_-$, the widest circle")),
                  [(0.2, "r", None), (0.4, "r", None), (rm, "horizon", "$r = r_-$")], size, digits=1e-11, knots=CENTRE_KNOTS)
    lo.z = lo.z - lo.z[-1]
    hi = eb.Piece("other_inside", "sheet2", sl, 0.0, rm, -lo.z[0], -1,
                  (("axis", "the centre of the other region"), ("join", "the inner horizon $r = r_-$")),
                  [(0.2, "r2", None), (0.4, "r2", None)], size, digits=1e-11, knots=CENTRE_KNOTS)
    for p in (lo, hi):
        ck.isometry(f"{name} inside, {p.id}", p)
        ck.radius(f"{name} inside, {p.id}, rho = r", p, lambda r: r, size)
    ck.join(f"{name} inside, the two sides at r-", lo, rm, hi, rm)
    inside = eb.Surface([lo, hi])
    fig = eb.figure_of([inside], {"sheet": "cover"}, size, eb.Camera(-90, 22))
    eb.ring_label(fig, [0, 0, 0], rm, 0.0, "$r = r_-$", dx=10)
    fig.legend("fill", "cover", "the region that $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, at $0.2$ and $0.4M$")
    fig.legend("line", "r2", "the same radii in the other region")
    fig.legend("line", "horizon", "the widest circle $r = r_-$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    views.append(eb.view("inside", "Inside $r_-$", UNIT, [inside], fig.done(), settings=SHORT, stops=[between]))
    return views


# ---------------------------------------------------------------- the moments on the other drawings

def register_slices(sl):
    def marks():
        """The moment t = 0 outside r_+ and inside r_-, along r in the static chart."""
        out = []
        for view_id in ("outside", "inside"):
            m, = sl.moments(METRIC, view_id)
            lo, hi = m.reach("static", "r")
            out.append(sl.Mark(m, sl.along(0.0, lo, hi)))
        return out
    sl.FLAT.update({
        (METRIC, "static", "radial"): lambda: marks(),
        # Park's family at Lambda_W < 0 is another spacetime, with no moment of the static hole.
        (METRIC, "park", "radial"): lambda: [],
    })
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: tower_views(cf, ck, src)
    cf.CAPTIONS.update({(METRIC, "tower"): [
        "The maximal extension ($\\omega M^2 = 5/8$), each point in the diagram a 2-sphere, the Reissner-Nordström "
        "sequence of regions with the curvature singularity $r = 0$ a timelike line inside each inner horizon."]})


def make_tower(cf, ck, pl):
    """A tower of the two horizons whose tortoise coordinate is the one above, checked against the published metric at
    points: (dr_*/dr) f = 1 by a centred difference, f(r_pm) = 0 and kappa = |f'|/2 at each root, r_*(0) = 0, and the
    two branches of h equal at r = 100 M."""
    sp = cf.sp
    r = pl.x1
    G = sp.lambdify(r, -pl.g[0, 0], cf.nr.numeric_modules(-pl.g[0, 0]))
    F = sp.lambdify(r, pl.gi[1, 1], cf.nr.numeric_modules(pl.gi[1, 1]))
    x = np.array([0.05, 0.3, 0.8, 1.2, 2.0, 5.0, 20.0, 99.9, 100.1, 150.0])
    d = 1e-5
    name = "Kehagias-Sfetsos black hole"
    ck.limit(f"{name}: (dr_*/dr) f = 1 against the published g_tt",
             (rstar(x + d) - rstar(x - d)) / (2 * d) * G(x), [1.0] * len(x), 1e-7)
    ck.limit(f"{name}: g_tt g_rr = -1", G(x) / F(x), [1.0] * len(x), 1e-12)
    ck.limit(f"{name}: the published g^rr vanishes at both horizons", F(np.array([RP, RM])), [0.0, 0.0], 1e-12)
    ck.limit(f"{name}: r_*(0) = 0", [float(rstar(1e-12))], [0.0], 1e-10)
    ck.limit(f"{name}: the two branches of h meet at r = 100 M",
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
    """Reissner and Nordstrom's tower with r = 0 a timelike curvature singularity, as conformal.reissner_nordstrom draws
    it: r_*(0) = 0, so r = 0 is the vertical line X = pi/2 of each inner cell III. The static chart covers the exterior
    I, the black hole II and the region III inside r_-, each checked against the published metric."""
    name = "Kehagias-Sfetsos black hole"
    PI, HALF = cf.PI, cf.HALF
    pl = cf.Plane(src, METRIC, "static", ("t", "r"), EQUATOR, HOLE)
    assert pl.g[0, 1] == 0
    T = make_tower(cf, ck, pl)
    rp, rm = T.rf
    # At a horizon W = 1 + omega r^2, so f' = 2 omega (r - M)/(1 + omega r^2) and kappa = omega |r - M|/(1 + omega r^2).
    ck.limit(f"{name}: the surface gravities are omega |r_pm - M|/(1 + omega r_pm^2)", list(KAPPA),
             [OMEGA * abs(x - MASS) / (1 + OMEGA * x * x) for x in (RP, RM)], 1e-10)
    cf.tower_checks(ck, name, pl, T, 0.01, 15)
    p, q = T.pq("III", np.array([-6.0, 0, 6]), np.full(3, 1e-12))
    ck.limit(f"{name}: r -> 0 lands on the vertical line X = pi/2", q - p, [HALF] * 3, 1e-9)
    ck.diverges(f"{name}: the Kretschmann scalar diverges at r = 0", pl.kretschmann(0, 1e-2), pl.kretschmann(0, 1e-3))
    ck.finite(f"{name}: the Kretschmann scalar is finite at both horizons",
              pl.kretschmann(np.zeros(2), np.array([rp, rm])))

    D = cf.TowerDrawing(T, True, 0.0)
    box = [-PI - 0.45, PI + 0.45, -PI - 0.1, 3 * PI + 0.1]
    times = [c / T.kp for c in (-1.6, -0.6, 0, 0.6, 1.6)]
    rI = cf.nice_all(cf.even_radii(T, "I", 4, rp, np.inf), [rp])
    rII = cf.nice_all(cf.even_radii(T, "II", 4, rm, rp), [rm, rp])
    rIII = cf.nice_all(cf.even_radii(T, "III", 3, 0, rm, xmax=HALF), [0, rm])
    grids = {"I": (rI, times), "II": (rII, times), "IV": (rII, times), "III": (rIII, times)}
    v = cf.View("tower", "Maximal extension", box, "static")
    D.draw(v, grids, cover=[("I", False), ("II", False), ("III", False)])
    D.labels(v)
    v.set(fade={"top": 0.9, "bottom": 0.9})
    v.legend("cover", "the regions $t$ and $r$ cover")
    v.legend("r", "$r$ constant")
    v.legend("t", "$t$ constant")
    v.legend("horizon", f"the horizons $r_+ = {rp:.3f}M$ and $r_- = {rm:.3f}M$")
    v.legend("singular", "the curvature singularity $r = 0$")
    v.legend("scri", "null infinity $\\mathscr{I}^\\pm$")
    v.set(settings=SHORT)
    outside, inside = cf.slices.moments(METRIC, "outside")[0], cf.slices.moments(METRIC, "inside")[0]
    v.slice(outside, [cf.through_bifurcation(T, ("I'", "I"), *outside.reach("static", "r")[::-1])])
    v.slice(inside, [cf.through_bifurcation(T, ("III'", "III"), *inside.reach("static", "r"))])
    return [v]


# ---------------------------------------------------------------- the curvature figure

CURVATURE_REACH = 4
K_SCALE = {"kind": "log", "from": 1e-3, "to": 1e3}
R_SCALE = {"kind": "symlog", "from": -1, "to": 100, "linear": 1e-2}


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: [curvature(cv, ck, src)]
    cv.RICCI_BESIDE.update({(METRIC, "hole"): "Schwarzschild's $R = 0$"})


def curvature(cv, ck, src):
    """Both published scalars of the static hole against r at omega M^2 = 5/8 and M = 1, with Schwarzschild's at
    r_s = 2M. The Kretschmann scalar diverges at the centre as 81 omega M/(4 r^3), more slowly than Schwarzschild's
    12 r_s^2/r^6, and the Ricci scalar, 15 sqrt(omega M)/(2 r^(3/2)) near the centre, changes sign once, where
    3 omega^2 r^4 + 6 omega r^2 W = 5 W^2."""
    name = METRIC
    params = {"M": MASS, "\\omega": OMEGA}
    names, values = list(params), list(params.values())
    where = f"{name} hole"
    x_axis = cv.axis("$r/M$", 0, CURVATURE_REACH)
    panels = [{"id": f, "name": name_, "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}
              for f, name_, scale in (("K", "$K M^4$", K_SCALE), ("R", "$R M^2$", R_SCALE))]
    cv.shape_checks(ck, where, [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    K = cv.nr_published(src, name, "static", "kretschmann", ["r"], names)
    R = cv.nr_published(src, name, "static", "ricci_scalar", ["r"], names)
    grr = cv.nr_published(src, name, "static", "inverse_metric_components", ["r"], names, ("r", "r"))
    K_s = cv.nr_published(src, "schwarzschild", "spherical", "kretschmann", ["r"], ["r_s"])
    R_s = cv.nr_published(src, "schwarzschild", "spherical", "ricci_scalar", ["r"], ["r_s"])
    marks = [{"class": "horizon", "x": x} for x in cv.zeros(ck, f"{where} horizons", grr, 1e-9, CURVATURE_REACH, values)]
    ck(f"{where} its two horizons, r_- = 0.5528 M and r_+ = 1.4472 M",
       len(marks) == 2 and all(abs(m["x"] - x) < 1e-8 for m, x in zip(marks, (RM, RP))), f"{marks}")
    tiny = np.array([1e-6, 1e-8])
    ck(f"{where} K r^3/(omega M) tends to 81/4 at the centre",
       bool(np.all(np.abs(K(tiny, *values) * tiny ** 3 / (OMEGA * MASS) - 81 / 4) < 1e-2)),
       f"{K(tiny, *values) * tiny ** 3 / (OMEGA * MASS)}")
    ck(f"{where} R r^(3/2)/sqrt(omega M) tends to 15/2 at the centre",
       bool(np.all(np.abs(R(tiny, *values) * tiny ** 1.5 / math.sqrt(OMEGA * MASS) - 7.5) < 1e-2)))
    fine = np.linspace(1e-3, CURVATURE_REACH, 40000)
    k = K(fine, *values)
    ck(f"{where} K falls outward", bool(np.all(np.diff(k) < 0)), f"{k[:3]}")
    signs = cv.zeros(ck, f"{where} R", R, 1e-9, CURVATURE_REACH, values)
    x = 4 * MASS / (OMEGA * ((6 + math.sqrt(96)) ** 2 / 100 - 1))
    ck(f"{where} R changes sign once, at r = 1.623 M", len(signs) == 1 and abs(signs[0] - x ** (1 / 3)) < 1e-6,
       f"{signs} {x ** (1 / 3)}")
    curves = (cv.line_curves(ck, f"{where} Schwarzschild", "K", "reference", K_s, "r", x_axis, K_SCALE, height["K"],
                             {"r_s": 2 * MASS})
              + cv.line_curves(ck, f"{where} Schwarzschild", "R", "reference", R_s, "r", x_axis, R_SCALE, height["R"],
                               {"r_s": 2 * MASS})
              + cv.line_curves(ck, where, "K", "K", K, "r", x_axis, K_SCALE, height["K"], params)
              + cv.line_curves(ck, where, "R", "R", R, "r", x_axis, R_SCALE, height["R"], params))
    # K and R diverge at the centre, so each leaves the top of its panel there and only there.
    for label, fn, scale in (("K", K, K_SCALE), ("R", R, R_SCALE)):
        up, down = cv.beyond(fn, x_axis, scale, values)
        ck(f"{where} {label} leaves its panel only at the top, near the centre",
           all(a == 0.0 and b < 0.5 for a, b in up) and not down, f"{up} {down}")
    return {
        "id": "hole", "label": "$\\omega M^2 = 5/8$", "kind": "line", "x": x_axis, "panels": panels,
        "curves": curves, "marks": marks,
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "reference", "Schwarzschild"],
                   ["line", "horizon", "horizon"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the Kehagias-Sfetsos black hole against $r$ "
                    "($\\omega M^2 = 5/8$), beside Schwarzschild's ($r_s = 2M$), $K$ diverging at the centre as "
                    f"$81\\omega M/(4r^3)$ and $R$ changing sign at $r = {x ** (1 / 3):.2f}M$."],
        "ricci_sentences": [],
        "settings": SHORT, "clip": "Log; signed log.",
        "per_scalar": cv.scalar_clips("Log.", "Signed log.", reference="Schwarzschild's $R = 0$"),
    }
