"""The drawings of the black universe, the regular black hole of Bronnikov and Fabris, Phys. Rev. Lett. 96,
251101 (2006), arXiv:gr-qc/0511109, flat as rho -> +infinity with the mass m.

Every drawing is at m = 1 and b = 2m, in the asymptotically flat chart and in the quasiglobal chart, where the
same member has k = -3 pi/4 and rho_0 = 3m:

    A = 1 + 3 rho/4 + (3(rho^2 + 4)/8)(arctan(rho/2) - pi/2).

Then 3 pi m > 2b, A(0) = 1 - 3 pi/4 < 0, and the one horizon rho_h = 1.6102m lies at a positive rho, with the
least sphere rho = 0 beyond it, in the Kantowski-Sachs region, where it is a bounce of the scale factor r. As
rho -> -infinity, A -> -Lambda rho^2/3 with Lambda = 9 pi m/b^3 = 9 pi/8. The tortoise coordinate
r_* = int d rho/A has no closed form; it is a quadrature, normalised so that r_* -> 0 as rho -> -infinity,

    r_*(rho) = ln|rho - rho_h|/A'(rho_h) + Phi(rho_h) + int_{rho_h}^{rho} (1/A - 1/(A'(rho_h)(s - rho_h))) ds,

with Phi(rho_h) fixed by int_{-infinity}^{rho} d rho/A on the far side. So the de Sitter infinity rho -> -infinity
lands where Schwarzschild's singularity does in Kruskal and Szekeres's diagram, as Bronnikov and Fabris state on
their p. 4: the causal structure is Schwarzschild's, with the singularity r = 0 of the Carter-Penrose diagram
replaced by r = infinity. black_universe.md beside this file records every choice.
"""
import functools
import math
import warnings

import numpy as np
from scipy.integrate import IntegrationWarning, quad
from scipy.optimize import brentq

METRIC = "black_universe"
SYSTEMS = ("quasiglobal", "asymptotically_flat")
M, B = 1.0, 2.0
LAMBDA = 9 * math.pi * M / B ** 3
PARAMS = {"quasiglobal": {"b": 2, "k": "-3*pi/4", "rho_0": 3}, "asymptotically_flat": {"b": 2, "m": 1}}
EQUATOR = {"theta": "pi/2", "varphi": "0"}
SETTINGS = "$m = 1$, $b = 2m$, so $k = -3\\pi/4$ and $\\rho_0 = 3m$."
PLANE = "($\\theta = \\pi/2$, $\\varphi = 0$)"
REACH = 6.0                                           # the drawings run over -6m < rho < 6m
TOP = 6.0                                             # the embedding runs out to rho = 6m


def A(rho):
    rho = np.asarray(rho, dtype=float)
    return 1 + 3 * M * rho / B ** 2 + 3 * M * (rho ** 2 + B ** 2) / B ** 3 * (np.arctan(rho / B) - np.pi / 2)


def dA(rho):
    """The first integral (7), dA/d rho = 2(rho(A - 1) + 3m)/(rho^2 + b^2)."""
    rho = np.asarray(rho, dtype=float)
    return 2 * (rho * (A(rho) - 1) + 3 * M) / (rho ** 2 + B ** 2)


H = brentq(lambda x: float(A(x)), 0.5, 3.0, xtol=1e-15, rtol=1e-15)
SLOPE = float(dA(H))
KAPPA = SLOPE / 2


def _pole_free(s):
    return 1 / float(A(s)) - 1 / (SLOPE * (s - H))


def _smooth(s):
    """1/A less its pole at the horizon, finite there; within 1e-5 of it, the mean of its values 2e-5 away."""
    if abs(s - H) < 1e-5:
        return 0.5 * (_pole_free(H - 2e-5) + _pole_free(H + 2e-5))
    return _pole_free(s)


def _quiet(*args, **kwargs):
    """quad, with its notice of roundoff near the horizon silenced: the slope of r_* is held to 1/A to 1e-6 in
    conformal_views, which is the accuracy the drawings need."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", IntegrationWarning)
        return quad(*args, **kwargs)


def _phi_h():
    near = H - 0.5
    far = _quiet(lambda s: 1 / float(A(s)), -np.inf, near, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
    return far - math.log(abs(near - H)) / SLOPE + _quiet(_smooth, near, H, epsabs=1e-11, epsrel=1e-10, limit=400)[0]


PHI_H = _phi_h()


@functools.lru_cache(maxsize=None)
def _rstar(rho):
    if rho == H:
        return -np.inf
    return (math.log(abs(rho - H)) / SLOPE + PHI_H
            + _quiet(_smooth, H, rho, epsabs=1e-11, epsrel=1e-10, limit=400)[0])


def rstar(rho):
    """The tortoise coordinate in units of m, r_* -> 0 as rho -> -infinity."""
    rho = np.asarray(rho, dtype=float)
    flat = np.array([_rstar(float(x)) for x in rho.ravel()])
    return flat.reshape(rho.shape) if rho.shape else float(flat[0])


def areal(rho):
    rho = np.asarray(rho, dtype=float)
    return np.sqrt(rho ** 2 + B ** 2)


def away(gap=0.04):
    return lambda t, r: np.abs(r - H) > gap


# ---------------------------------------------------------------- the spacetime diagrams

CAPTIONS_NULL = {
    "asymptotically_flat": (f"The plane of $t$ and $\\rho$ {PLANE} of the black universe ($b = 2m$), the light cones "
                            "narrowing to a line at the horizon $\\rho_h = 1.61m$. Beyond it $\\rho$ is a time, and every "
                            "future cone points to smaller $\\rho$."),
    "quasiglobal": (f"The plane of $t$ and $\\rho$ {PLANE} in the quasiglobal chart ($k = -3\\pi/4$, $\\rho_0 = 3m$, "
                    "$b = 2m$), the light cones narrowing to a line at the horizon $\\rho_h = 1.61m$."),
}


def register_null(nr):
    for system in SYSTEMS:
        nr.DIAGRAMS.append(nr.Diagram(
            METRIC, system, "radial", "$t$ and $\\rho$", ("t", "\\rho"), (-REACH, REACH, -REACH, REACH),
            "$\\rho/m$", "$ct/m$", PARAMS[system], EQUATOR, orient="ingoing", areal=True))
        nr.CAPTIONS[(METRIC, system, "radial")] = [CAPTIONS_NULL[system]]
        nr.CLOSED_FORMS[(METRIC, system, "radial")] = (
            lambda t, r: t + rstar(r), lambda t, r: t - rstar(r), away())


# ---------------------------------------------------------------- the moment on the other drawings

def register_slices(sl):
    def marks():
        m, = sl.moments(METRIC, "outside")
        lo, hi = m.reach("asymptotically_flat", "\\rho")
        return [sl.Mark(m, sl.along(0.0, lo, hi))]
    for system in SYSTEMS:
        sl.FLAT[(METRIC, system, "radial")] = marks
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding_views(eb, ck, src)
    eb.CAPTIONS[(METRIC, "outside")] = [
        "The equator ($\\theta = \\pi/2$) at one moment of $t$ outside the horizon, joining a second exterior at the "
        "horizon $\\rho = \\rho_h$ ($b = 2m$)."]


def embedding_views(eb, ck, src):
    """The slice t = 0 outside the horizon, through the bifurcation sphere into a second exterior, as
    Schwarzschild's: g_rho rho - (dr/drho)^2 = 1/A - rho^2/r^2 is positive on (rho_h, infinity), so flat space
    holds it; beyond the horizon g_rho rho < 0 and a slice of constant t is no moment of space."""
    name = "Black universe"
    system = "asymptotically_flat"
    sl = eb.Slice(src, METRIC, system, "\\rho", "\\varphi", {"t": 0, "theta": "pi/2"}, PARAMS[system])
    # The slice's own g_rho rho - (dr/drho)^2, read from the published chart, is 1/A - rho^2/r^2: it grows without
    # bound toward rho_h from outside, and agrees with the quadrature's A at points.
    xs = np.array([H + 1e-3, 2.0, 3.0, 5.0])
    ck.add(f"{name}: the published slice has g_rho rho - (dr/drho)^2 = 1/A - rho^2/r^2",
           float(np.max(np.abs(sl.defect_at(xs) - (1 / A(xs) - xs ** 2 / areal(xs) ** 2)))), 1e-9)
    # The horizon is no algebraic root, so the slice finds it in eighty digits and remembers it, as Born and
    # Infeld's is found; the profile starts there.
    h = sl.horizon_between(1.0, 2.5)
    ck.add(f"{name}: rho_h = 1.6102m, the one zero of A, as the slice and the quadrature find it",
           abs(h - 1.6102) + abs(h - H), 1e-4)
    ck.stops(f"{name}, beyond the horizon", sl, np.linspace(-REACH, H, 402)[:-1])
    size = 2 * float(areal(TOP))
    radii = (2.5, 4.0)
    near = eb.Piece("exterior", "sheet", sl, h, TOP, 0.0, 1,
                    (("throat", "the horizon $\\rho = \\rho_h$, the bifurcation sphere, where the other exterior "
                                "begins"),
                     ("edge", "the surface continues to $\\rho \\to \\infty$")),
                    [(h, "horizon", "$\\rho = \\rho_h$")] + [(x, "r", None) for x in radii] + [(TOP, "r", None)],
                    size)
    far = eb.Piece("other_exterior", "sheet2", sl, h, TOP, 0.0, -1,
                   (("throat", "the horizon $\\rho = \\rho_h$"), ("edge", "the surface continues to $\\rho \\to \\infty$")),
                   [(x, "r2", None) for x in radii] + [(TOP, "r2", None)], size)
    for p in (near, far):
        ck.isometry(f"{name}, {p.id}", p)
        ck.radius(f"{name}, {p.id}, r = sqrt(rho^2 + b^2)", p, areal, size)
    ck.join(f"{name}, the two sheets at the horizon", near, h, far, h)
    surface = eb.Surface([near, far])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(h), "$\\rho = \\rho_h$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *near.at(4.0), "$4\\,m$")
    eb.ring_label(fig, [0, 0, 0], *near.at(TOP), "$6\\,m$")
    fig.legend("fill", "cover", "the exterior $t$ and $\\rho$ cover")
    fig.legend("line", "r", "$\\rho$ constant, $2.5m$, $4m$, and $6m$")
    fig.legend("line", "r2", "the same values on the other exterior")
    fig.legend("line", "horizon", "the horizon $\\rho = \\rho_h$")
    fig.legend("line", "meridian", "$\\varphi$ constant, every $15°$")
    beyond = "Beyond the horizon $\\rho$ is a time, and a slice of constant $t$ is no moment of space."
    return [eb.view("outside", "Outside the horizon", "$m$", [surface], fig.done(), settings=SETTINGS, stops=[beyond])]


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(cf, ck, src)
    text = ("The maximal extension of the black universe ($b = 2m$), each point in the diagram a 2-sphere, "
            "Schwarzschild's diagram with the de Sitter infinity $\\rho \\to -\\infty$ in place of the singularity.")
    cf.CAPTIONS.update({(METRIC, system): [text] for system in SYSTEMS})


def make_tower(cf):
    class Hole(cf.Tower):
        """The tower of the one root rho_h, with the tortoise coordinate the quadrature above."""
        def __init__(self):
            self.roots = [H]
            self.kappa = [KAPPA]
            self.A = [1 / SLOPE]
            self.kp = KAPPA
            self.Af = [1 / SLOPE]
            self.rf = [H]

        def rstar(self, x):
            return rstar(x)
    return Hole()


def conformal_views(cf, ck, src):
    """Kruskal and Szekeres's cells I, II, IV and I' of the one root rho_h, with p = arctan U, q = arctan V. Since
    r_* -> 0 as rho -> -infinity, the de Sitter infinity lands on p + q = +-pi/2, the straight lines T = +-pi/2
    where Schwarzschild's singularity lies; it is spacelike, and the Kretschmann scalar tends there to de Sitter's
    8 Lambda^2/3. Each chart is checked against its own published metric in each cell."""
    name = "Black universe"
    HALF, PI, Q4 = cf.HALF, cf.PI, cf.Q4
    T = make_tower(cf)
    planes = {s: cf.Plane(src, METRIC, s, ("t", "\\rho"), EQUATOR, PARAMS[s]) for s in SYSTEMS}
    for system, pl in planes.items():
        assert pl.g[0, 1] == 0
        g = pl.g[0, 0]
        ck.limit(f"{name} {system}: -g_tt is A", [float(-g.subs(pl.x1, x)) for x in (-3.0, 0.5, 4.0)],
                 [float(A(x)) for x in (-3.0, 0.5, 4.0)], 1e-12)
        for cell, lo, hi, future in (("I", H + 1e-3, 40, (1, 0)), ("II", -40, H - 1e-3, (0, -1)),
                                     ("IV", -40, H - 1e-3, (0, 1)), ("I'", H + 1e-3, 40, (-1, 0))):
            ck.chart(f"{name} {system}, cell {cell}", pl, lambda t, r, cell=cell: T.pq(cell, t, r),
                     ck.uniform(-15, 15), ck.uniform(lo, hi), lambda t, r, future=future: future)
    p, q = T.pq("II", np.array([-5.0, 0, 5]), np.full(3, -1e7))
    ck.limit(f"{name}: rho -> -infinity in II lands on T = pi/2", p + q, [HALF] * 3, 1e-6)
    p, q = T.pq("I", np.array([0.0]), np.array([1e8]))
    ck.limit(f"{name}: rho -> infinity at t = 0 lands on i0, (X, T) = (pi, 0)", cf.point(p[0], q[0]), [PI, 0], 1e-3)
    p, q = T.pq("I", np.array([3.0]), np.array([H + 1e-12]))
    ck.limit(f"{name}: rho -> rho_h at fixed t lands on the bifurcation sphere", cf.point(p[0], q[0]), [0, 0], 1e-4)
    rr = np.array([-30.0, -3.0, 0.0, 1.0, 2.0, 5.0, 30.0])
    ck.limit(f"{name}: the quadrature r_* has the slope 1/A", [(rstar(x + 1e-5) - rstar(x - 1e-5)) / 2e-5 for x in rr],
             [1 / float(A(x)) for x in rr], 1e-6)
    K = planes["asymptotically_flat"].kretschmann
    ck.finite(f"{name}: the Kretschmann scalar is finite at the horizon and the least sphere",
              K(np.zeros(3), np.array([H, 0.0, -1.0])))
    ck.limit(f"{name}: the Kretschmann scalar tends to de Sitter's 8 Lambda^2/3 as rho -> -infinity",
             [float(K(0.0, -1e4))], [8 * LAMBDA ** 2 / 3], 1e-4)

    box = [-PI - 0.25, PI + 0.25, -HALF - 0.25, HALF + 0.25]
    hexagon = [[PI, 0], [HALF, HALF], [-HALF, HALF], [-PI, 0], [-HALF, -HALF], [HALF, -HALF]]
    exterior = [[0, 0], [HALF, -HALF], [PI, 0], [HALF, HALF]]
    inside = [[0, 0], [HALF, HALF], [-HALF, HALF]]
    t = cf.spread(-np.inf, np.inf, 500, 9)
    moment = cf.slices.moments(METRIC, "outside")[0]
    lo, hi = moment.reach("asymptotically_flat", "\\rho")
    line = cf.through_bifurcation(T, ("I'", "I"), hi, lo)

    def edges(v):
        v.line("scri", [[[PI, 0], [HALF, HALF]], [[PI, 0], [HALF, -HALF]],
                        [[-PI, 0], [-HALF, HALF]], [[-PI, 0], [-HALF, -HALF]]])
        v.line("horizon", [[[-HALF, -HALF], [HALF, HALF]], [[HALF, -HALF], [-HALF, HALF]]])
        v.line("scri", [[[-HALF, HALF], [HALF, HALF]], [[-HALF, -HALF], [HALF, -HALF]]])
        for at in ((PI, 0), (-PI, 0), (HALF, HALF), (HALF, -HALF), (-HALF, HALF), (-HALF, -HALF)):
            v.layers.append({"kind": "point", "class": "infinity", "at": cf.rounded(at)})
        v.label_xt([PI, 0], "$i^0$", "l", dx=6)
        v.label_xt([-PI, 0], "$i^0$", "r", dx=-6)
        for sx in (1, -1):
            v.label_xt([sx * 3 * Q4, Q4], "$\\mathscr{I}^+$", "bl" if sx > 0 else "br", dx=4 * sx, dy=-4)
            v.label_xt([sx * 3 * Q4, -Q4], "$\\mathscr{I}^-$", "tl" if sx > 0 else "tr", dx=4 * sx, dy=4)
        v.label_xt([0, HALF], "$\\rho \\to -\\infty$", "b", dy=-8)
        v.label_xt([0, -HALF], "$\\rho \\to -\\infty$", "t", dy=8)
        v.label_xt([-Q4, Q4], "$\\rho = \\rho_h$", "tr", "small", dx=-6, dy=2)
        v.label_xt([HALF, -0.95], "exterior", cls="region")
        v.label_xt([-HALF, 0], "exterior", cls="region")
        v.label_xt([0, 1.15], "black hole", cls="region")
        v.label_xt([0, -1.15], "white hole", cls="region")
        v.legend("horizon", "the horizon $\\rho = \\rho_h$")
        v.legend("scri", "null infinity $\\mathscr{I}^\\pm$ and the spacelike infinity $\\rho \\to -\\infty$")

    views = []
    for system in SYSTEMS:
        v = cf.View(system, "Quasiglobal" if system == "quasiglobal" else "Asymptotically flat", box, system)
        v.fill("region", hexagon)
        v.fill("cover", exterior)
        v.fill("cover", inside)
        for r in (2.5, 4.0, 8.0):
            v.curve("r", *T.pq("I", t, np.full_like(t, r)))
        for r in (-4.0, 0.0, 1.0):
            v.curve("r", *T.pq("II", t, np.full_like(t, r)))
        rr = cf.spread(H, np.inf, 400, 14)
        for t0 in (-4, -2, -1, 0, 1, 2, 4):
            v.curve("t", *T.pq("I", np.full_like(rr, t0), rr))
        edges(v)
        v.legend("cover", "the regions $t$ and $\\rho$ cover")
        v.legend("r", "$\\rho$ constant")
        v.legend("t", "$ct$ constant, in units of $m$")
        v.set(settings=SETTINGS)
        v.slice(moment, [line])
        views.append(v)
    return views


# ---------------------------------------------------------------- the curvature figure

K_SCALE = {"kind": "log", "from": 1e-4, "to": 1e3}
R_SCALE = {"kind": "symlog", "from": -100, "to": 100, "linear": 1e-2}


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: [curvature(cv, ck, src)]


def curvature(cv, ck, src):
    """Both published scalars of the asymptotically flat chart against rho at m = 1 and b = 2m. The Kretschmann
    scalar is finite everywhere, tends to de Sitter's 8 Lambda^2/3 as rho -> -infinity and falls as
    48m^2/rho^6 toward the flat end; the quasiglobal chart publishes the same scalars at k = -3 pi/4, rho_0 = 3m."""
    where = f"{METRIC} hole"
    system = "asymptotically_flat"
    params = {"b": B, "m": M}
    names, values = list(params), list(params.values())
    x_axis = cv.axis("$\\rho/m$", -REACH, REACH)
    panels = [{"id": f, "name": f"${f}\\,m^{n}$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}
              for f, n, scale in (("K", 4, K_SCALE), ("R", 2, R_SCALE))]
    cv.shape_checks(ck, where, [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    K = cv.nr_published(src, METRIC, system, "kretschmann", ["rho"], names)
    R = cv.nr_published(src, METRIC, system, "ricci_scalar", ["rho"], names)
    grr = cv.nr_published(src, METRIC, system, "inverse_metric_components", ["rho"], names, ("\\rho", "\\rho"))
    xs = np.linspace(-REACH, REACH, cv.SAMPLES)
    other = {"b": B, "k": -3 * math.pi / 4, "rho_0": 3 * M}
    for field, fn in (("kretschmann", K), ("ricci_scalar", R)):
        published = cv.nr_published(src, METRIC, "quasiglobal", field, ["rho"], list(other))
        ck(f"{where} the quasiglobal chart publishes the same {field} at k = -3 pi/4, rho_0 = 3m",
           np.allclose(published(xs, *other.values()), fn(xs, *values), rtol=1e-10, atol=1e-14))
    marks = [{"class": "horizon", "x": x} for x in cv.zeros(ck, f"{where} horizon", grr, -REACH, REACH, values)]
    ck(f"{where} its one horizon, rho_h = 1.6102m", len(marks) == 1 and abs(marks[0]["x"] - H) < 1e-9, f"{marks}")
    ck(f"{where} K tends to 8 Lambda^2/3 = 33.31/m^4 as rho -> -infinity",
       abs(float(K.exact([-1e4, *values])) / (8 * LAMBDA ** 2 / 3) - 1) < 1e-6)
    ck(f"{where} R tends to 4 Lambda = 14.14/m^2 as rho -> -infinity",
       abs(float(R.exact([-1e4, *values])) / (4 * LAMBDA) - 1) < 1e-6)
    signs = cv.zeros(ck, f"{where} R", R, -REACH, REACH, values)
    ck(f"{where} R changes sign once, at rho = 3.54m", len(signs) == 1 and abs(signs[0] - 3.5415) < 1e-3, f"{signs}")
    curves = (cv.line_curves(ck, where, "K", "K", K, "rho", x_axis, K_SCALE, height["K"], params)
              + cv.line_curves(ck, where, "R", "R", R, "rho", x_axis, R_SCALE, height["R"], params))
    up, down = cv.beyond(K, x_axis, K_SCALE, values)
    ck(f"{where} K stays in its panel", not up and not down, f"{up} {down}")
    up, down = cv.beyond(R, x_axis, R_SCALE, values)
    ck(f"{where} R stays in its panel", not up and not down, f"{up} {down}")
    return {
        "id": "hole", "label": "$b = 2m$", "kind": "line", "x": x_axis, "panels": panels,
        "curves": curves, "marks": marks,
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "horizon", "horizon"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the black universe ($b = 2m$) against "
                    "$\\rho$, finite everywhere, tending to de Sitter's $8\\Lambda^2/3$ and $4\\Lambda$ as "
                    "$\\rho \\to -\\infty$ and to zero at the flat end, $R$ changing sign at $\\rho = 3.54m$."],
        "ricci_sentences": [[0, 0]],
        "settings": "$m = 1$, $b = 2m$.", "clip": "Log; signed log.",
        "per_scalar": cv.scalar_clips("Log.", "Signed log."),
    }
