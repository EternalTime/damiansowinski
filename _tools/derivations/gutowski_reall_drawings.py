"""The drawings of Gutowski and Reall's supersymmetric black hole of anti-de Sitter space.

Every drawing takes R_0 = L, the unit of every length, so Delta = sqrt(7)/L next to
the horizon. The horizon is R = L and the radius where the Hopf circles are null,
Lambda = 0, is R_* = 0.4866 L.

The plane of t and R is drawn with the Hopf fibre divided out, as the plane of BMPV's hole is: the quotient
metric is -(U/Lambda) c^2dt^2 + dR^2/U, whose null curves are the projections of the null geodesics with no
angular momentum, and which is positive definite inside R_*. Its tortoise coordinate is the shift of
Gutowski and Reall's ingoing time,

    dr_*/dR = sqrt(Lambda)/U,   c du = c dt + dr_*,

measured from the conformal boundary outside the horizon and from R_* inside it. With x = (R/L)^2 it is
the integral of h/(4(x - 1)^2) dx with h = sqrt(4x^3 + 4x - 1)/(x + 3), whose double pole at the degenerate
horizon is integrated in closed form. gutowski_reall.md beside this file is the derivation.
"""
import functools
import math

import numpy as np
from scipy import integrate

METRIC = "gutowski_reall"
PARAMS = {"R_0": 1, "L": 1}
NEAR_PARAMS = {"Delta": "sqrt(7)", "L": 1}
CONE = "future cone of no angular momentum"
SETTINGS = "$R_0 = L$."


def cubic(x):
    """4x^3 + 4x - 1 = 4 (R/L)^6 Lambda at R_0 = L, x = (R/L)^2."""
    return 4 * x ** 3 + 4 * x - 1


X_STAR = float(np.roots([4, 0, 4, -1])[np.abs(np.roots([4, 0, 4, -1]).imag) < 1e-12].real[0])
R_STAR = math.sqrt(X_STAR)
H1 = math.sqrt(7) / 4                # h(1)
H1P = H1 * 25 / 28                   # h'(1)
SPLIT = 4.0


def h(x):
    return math.sqrt(max(cubic(x), 0.0)) / (x + 3)


def _regular(x):
    """(h - h(1) - h'(1)(x - 1))/(4(x - 1)^2), regular at the horizon x = 1."""
    if abs(x - 1) < 1e-4:
        x = 1 + math.copysign(1e-4, x - 1)
    return (h(x) - H1 - H1P * (x - 1)) / (4 * (x - 1) ** 2)


def _pole(x):
    """A primitive of (h(1) + h'(1)(x - 1))/(4(x - 1)^2)."""
    return -H1 / (4 * (x - 1)) + H1P / 4 * math.log(abs(x - 1))


_QUAD = dict(epsabs=1e-12, epsrel=1e-12, limit=400)


@functools.lru_cache(maxsize=None)
def _far(x):
    """int_x^inf h/(4(x - 1)^2) dx for x >= SPLIT, in w = x^{-1/2}."""
    def g(w):
        if w < 1e-9:
            return 1.0
        s = 1 / (w * w)
        return h(s) / (4 * (s - 1) ** 2) * 2 / w ** 3
    return integrate.quad(g, 0.0, 1 / math.sqrt(x), **_QUAD)[0]


@functools.lru_cache(maxsize=None)
def _outside(x):
    if x >= SPLIT:
        return -_far(x)
    return -(integrate.quad(_regular, x, SPLIT, **_QUAD)[0] + _pole(SPLIT) - _pole(x) + _far(SPLIT))


@functools.lru_cache(maxsize=None)
def _inside(x):
    """int from R_*, in y = sqrt(x - x_*), in which the square root at R_* is regular."""
    top = math.sqrt(max(x - X_STAR, 0.0))
    return (integrate.quad(lambda y: 2 * y * _regular(X_STAR + y * y), 0.0, top, **_QUAD)[0]
            + _pole(x) - _pole(X_STAR))


def rstar(R):
    """r_*(R) outside the horizon, zero on the conformal boundary (L = R_0 = 1)."""
    return np.array([_outside(float(r) ** 2) for r in np.atleast_1d(np.asarray(R, dtype=float))])


def inner_rstar(R):
    """r_*(R) between R_* and the horizon, zero at R_*."""
    return np.array([_inside(float(r) ** 2) for r in np.atleast_1d(np.asarray(R, dtype=float))])


def kahler_radius(R):
    """The radius r of the Kahler base, R^2 = r^2 + R_0^2."""
    return np.sqrt(np.maximum(np.asarray(R, dtype=float) ** 2 - 1, 0.0))


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    # The corotating chart draws no plane of its own: with the Hopf fibre divided out its plane of t and R
    # is the static chart's, the same radius and time.
    at = {"theta": "pi/2", "psi": "0"}
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "gutowski_reall", "radial", "$t$ and $R$", ("t", "R"), (0.5, 2, -0.75, 0.75),
                   "$R/L$", "$ct/L$", PARAMS, at, orient="ingoing", quotient="phi", cone=CONE),
        nr.Diagram(METRIC, "kahler", "radial", "$t$ and $r$", ("t", "r"), (0, 1.5, -0.75, 0.75),
                   "$r/L$", "$ct/L$", PARAMS, at, orient="ingoing", quotient="phi", cone=CONE),
        nr.Diagram(METRIC, "ingoing", "radial", "$u$ and $R$", ("u", "R"), (0.5, 2, -3, -1.5),
                   "$R/L$", "$(cu - R)/L$", PARAMS, at, to_display=nr.FINKELSTEIN_IN, tau="u - R", orient="ingoing",
                   quotient="tildephi", cone=CONE),
        nr.Diagram(METRIC, "near_horizon", "radial", "$u$ and $r$", ("u", "r"), (-0.75, 0.75, -0.75, 0.75),
                   "$r/L$", "$(cu - r)/L$", NEAR_PARAMS, at, to_display=nr.FINKELSTEIN_IN, tau="u - r", orient="ingoing",
                   quotient="phi", cone=CONE),
        nr.Diagram(METRIC, "nil", "radial", "$t$ and $S$", ("t", "S"), (0.6, 1.6, -0.5, 0.5),
                   "$S$", "$ct/L$", {"L": 1}, {"x": "0", "y": "0"}, orient="ingoing", quotient="z", cone=CONE),
    ])
    shadow = "Its null curves are the projections of the null geodesics with no angular momentum."
    nr.CAPTIONS.update({
        (METRIC, "gutowski_reall", "radial"): [
            "The plane of $t$ and $R$ ($\\theta = \\pi/2$, $\\psi = 0$, $R_0 = L$) with the Hopf fibre $\\phi$ divided "
            "out, each point a squashed 3-sphere. " + shadow + " The cones close at the horizon $R = R_0$."],
        (METRIC, "kahler", "radial"): [
            "The plane of $t$ and the radius $r$ of the Kähler base ($\\theta = \\pi/2$, $\\psi = 0$, $R_0 = L$) "
            "with the Hopf fibre $\\phi$ divided out, each point a squashed 3-sphere. " + shadow + " The cones close at "
            "the horizon $r = 0$."],
        (METRIC, "ingoing", "radial"): [
            "The plane of $u$ and $R$ ($\\theta = \\pi/2$, $\\psi = 0$, $R_0 = L$) with $\\tilde\\phi$ divided out. "
            + shadow + " The ingoing rays cross the horizon $R = R_0$."],
        (METRIC, "near_horizon", "radial"): [
            "The plane of $u$ and $r$ ($\\theta = \\pi/2$, $\\psi = 0$, $\\Delta = \\sqrt{7}/L$) with $\\phi$ divided out, "
            "anti-de Sitter space of two dimensions. " + shadow + " The horizon is $r = 0$."],
        (METRIC, "nil", "radial"): [
            "The plane of $t$ and $S$ ($x = y = 0$) with $z$ divided out, each point a copy of the group Nil. " + shadow
            + " The cones close at the horizon $S = 1$."],
    })


# ---------------------------------------------------------------- slices: the moment t = 0

HIDDEN_REASON = "another geometry than the one embedded"


def register_slices(sl):
    for system in ("gutowski_reall", "kahler", "ingoing"):
        sl.FLAT[(METRIC, system, "radial")] = lambda system=system: slice_marks(sl, system)
    sl.FLAT_METRICS.add(METRIC)
    for system in ("near_horizon", "nil"):
        sl.HIDDEN[(METRIC, system, "radial")] = HIDDEN_REASON


def slice_marks(slices, system):
    """The moment t = 0 of the embedding, read in the static chart, on the spacetime diagram of each chart:
    t = 0 along the same R, along the radius of the Kahler base, and on the ingoing chart along cu = r_*(R)."""
    m, = slices.moments(METRIC, "fibre")
    lo, hi = m.reach("gutowski_reall", "R")
    if system == "gutowski_reall":
        return [slices.Mark(m, slices.along(0.0, lo, hi))]
    R = slices.near(lo, hi)
    if system == "kahler":
        return [slices.Mark(m, [np.column_stack([np.zeros_like(R), kahler_radius(R)])])]
    return [slices.Mark(m, [np.column_stack([rstar(R), R])])]


# ---------------------------------------------------------------- the embedding diagram
#
# The moment t = 0 of the static chart at theta = 0, where the Hopf circle is phi and psi turning together:
# the metric of R and the circle is dR^2/U + R^2 Lambda dpsi^2, so each circle has the radius R sqrt(Lambda).
# Toward the degenerate horizon g_RR grows as 1/(R - R_0)^2 and the throat runs on without end, its circles
# closing on R_0 sqrt(Lambda(R_0)) = sqrt(7)/2 L. Far out the circles grow faster than the distance, and the
# surface is drawn in three dimensional Minkowski space.

EMBED_LO, EMBED_TOP = 1.01, 2.5


def circle_radius(R):
    R = np.asarray(R, dtype=float)
    return np.sqrt(cubic(R ** 2)) / (2 * R ** 2)


def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "fibre")] = [
        "The surface of $R$ and the Hopf circle at $\\theta = 0$ and one moment of $t$, each circle of radius "
        "$R\\sqrt{\\Lambda}$. An infinitely long throat, drawn down to $R = 1.01\\,L$."]


def level_radius(slices):
    """The radius where g_RR = (drho/dR)^2, the surface level: with x = R^2 the root between 2 and 3 of
    (2x^3 - 2x + 1)^2 (x - 1)^2 (x + 3) = x^5 (4x^3 + 4x - 1), told exactly to every slice."""
    import sympy as sp
    R = slices[0].x
    x = R ** 2
    level = sp.Poly(sp.expand((2 * x ** 3 - 2 * x + 1) ** 2 * (x - 1) ** 2 * (x + 3) - x ** 5 * (4 * x ** 3 + 4 * x - 1)), R)
    root, = [z for z in level.real_roots() if 1.4 < float(z) < 1.6]
    for one in slices:
        one.exact[float(root)] = root
    return float(root)


def embedding_views(ck, src, em):
    arguments = (src, METRIC, "gutowski_reall", "R", "\\psi", {"t": 0, "theta": 0}, PARAMS)
    sl = em.Slice(*arguments, swept={"phi": "psi"})
    msl = em.Slice(*arguments, swept={"phi": "psi"}, space="minkowski")
    name = "Gutowski-Reall black hole, the Hopf circle"
    lo, top = EMBED_LO, EMBED_TOP
    level = level_radius((sl, msl))
    size = 2 * float(circle_radius(top))
    end = math.sqrt(7) / 2
    join = "at $R = 1.50\\,L$ the surface lies level, in flat space nearer the horizon and in Minkowski space beyond"
    throat = em.Piece("throat", "sheet", sl, lo, level, 0.0, 1,
                      (("edge", "the throat, running on toward the horizon $R = R_0$"), ("join", join)),
                      [(lo, "r", None), (1.1, "r", None), (1.25, "r", None), (level, "space", None)], size)
    out = em.Piece("exterior", "sheet", msl, level, top, throat.at(level)[1], 1,
                   (("join", join), ("edge", "the sheet runs on toward a light cone, to $R \\to \\infty$")),
                   [(2.0, "r", None), (top, "r", None)], size)
    for p, space in ((throat, "in flat space"), (out, "in Minkowski space")):
        ck.isometry(f"{name}, {space}", p)
        ck.radius(f"{name}, the circle radius R sqrt(Lambda) {space}", p, circle_radius, size)
    ck.add(f"{name}: the circles close on sqrt(7) L/2", abs(float(circle_radius(1 + 1e-12)) - end), 1e-9)
    ck.join(f"{name}, flat and Minkowski space at R = 1.50 L", throat, level, out, level)
    ck.stops(f"{name}, beyond R = 1.50 L in flat space", sl, np.linspace(level, 20, 402)[1:])
    inner = msl.defect_at(np.linspace(1.001, level, 402)[:-1])
    ck.add(f"{name}: nearer the horizon no surface in Minkowski space has this metric", float(max(0.0, np.max(-inner))), 0.0)
    surface = em.Surface([throat, out])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *throat.at(lo), "$R = 1.01\\,L$")
    em.ring_label(fig, [0, 0, 0], *out.at(top), "$2.5\\,L$")
    fig.legend("fill", "cover", "one moment of $t$")
    fig.legend("line", "r", "$R$ constant, at $1.01$, $1.1$, $1.25$, $2$, and $2.5\\,L$")
    fig.legend("line", "space", "$R = 1.50\\,L$: flat space inside, Minkowski space beyond")
    fig.legend("line", "meridian", "$\\psi$ constant, every $15°$")
    return [em.view("fibre", "The Hopf circle", "$L$", [surface], fig.done(), settings=SETTINGS)]


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    sphere = "with the Hopf circles divided out, each point in the diagram a squashed 3-sphere"
    cf.CAPTIONS[(METRIC, "static")] = [
        "The plane of $t$ and $R$ " + sphere + ", and its extension inside the horizon to $R_*$."]
    cf.CAPTIONS[(METRIC, "ingoing")] = [
        "The plane of $u$ and $R$ " + sphere + ", from $R_*$ out to the conformal boundary."]


def conformal_views(ck, src, cf):
    PI, HALF = cf.PI, cf.HALF
    at = {"theta": "pi/2", "psi": "0"}
    static = cf.Plane(src, METRIC, "gutowski_reall", ("t", "R"), at, PARAMS, quotient="phi")
    ingoing = cf.Plane(src, METRIC, "ingoing", ("u", "R"), at, PARAMS, quotient="tildephi")
    name = "Gutowski-Reall black hole"

    def E(t, R):
        """The exterior, from its time."""
        rs = rstar(R)
        t = np.asarray(t, dtype=float)
        return np.arctan(t - rs), np.arctan(t + rs)

    def I(t, R):
        """Between R_* and the horizon, across the future horizon of the exterior."""
        rs = inner_rstar(R)
        t = np.asarray(t, dtype=float)
        return np.arctan(t - rs) + PI, np.arctan(t + rs)

    def from_u(u, R):
        """The ingoing chart, on either side of the horizon."""
        u, R = np.asarray(u, dtype=float), np.asarray(R, dtype=float)
        p, q = np.empty_like(R), np.arctan(u)
        out = R > 1
        if out.any():
            p[out] = np.arctan(u[out] - 2 * rstar(R[out]))
        if (~out).any():
            p[~out] = np.arctan(u[~out] - 2 * inner_rstar(R[~out])) + PI
        return p, q

    ck.chart(f"{name}, the exterior", static, E, ck.uniform(-4, 4, 300), ck.uniform(1.05, 8, 300), lambda t, R: (1, 0))
    ck.chart(f"{name}, the ingoing chart outside the horizon", ingoing, from_u, ck.uniform(-3, 3, 300),
             ck.uniform(1.05, 8, 300), lambda u, R: (1, 0))
    ck.chart(f"{name}, the ingoing chart inside the horizon", ingoing, from_u, ck.uniform(-3, 3, 300),
             ck.uniform(R_STAR + 0.01, 0.95, 300), lambda u, R: (1, 0))
    xs = np.array([0.6, 0.8, 1.2, 1.5, 2.0, 5.0])
    U = (1 - 1 / xs ** 2) ** 2 * (3 + xs ** 2)
    lam = cubic(xs ** 2) / (4 * xs ** 6)
    g00, _, g11 = static.metric(np.zeros(6), xs)[:3]
    ck.limit(f"{name}: the quotient metric is -(U/Lambda) dt^2 + dR^2/U",
             [float(v) for v in -g00 * lam / U] + [float(v) for v in g11 * U], [1.0] * 12, 1e-9)
    ck.limit(f"{name}: Lambda vanishes at R_*", [cubic(X_STAR)], [0.0], 1e-12)
    step = 1e-5
    for fn, where in ((rstar, np.array([1.1, 1.5, 1.999, 2.001, 4.0])), (inner_rstar, np.array([0.55, 0.7, 0.9]))):
        slope = np.sqrt(cubic(where ** 2)) / (2 * where ** 3) / ((1 - 1 / where ** 2) ** 2 * (3 + where ** 2))
        ck.limit(f"{name}: dr_*/dR is sqrt(Lambda)/U by {fn.__name__}", (fn(where + step) - fn(where - step)) / (2 * step) / slope,
                 np.ones_like(where), 1e-6)
    p, q = E(np.array([-2.0, 0.0, 2.0]), np.full(3, 1e5))
    ck.limit(f"{name}: R -> infinity lands on the line X = 0", q - p, [0.0] * 3, 1e-4)
    p, q = I(np.array([-2.0, 0.0, 2.0]), np.full(3, R_STAR + 1e-9))
    ck.limit(f"{name}: R -> R_* lands on the line X = -pi", q - p, [-PI] * 3, 1e-4)
    p, q = from_u(np.array([-1.0, 0.0, 1.0]), np.full(3, 1 + 1e-5))
    ck.limit(f"{name}: the horizon is p = pi/2 from outside", p, [HALF] * 3, 1e-3)
    p, q = from_u(np.array([-1.0, 0.0, 1.0]), np.full(3, 1 - 1e-5))
    ck.limit(f"{name}: the horizon is p = pi/2 from inside", p, [HALF] * 3, 1e-3)
    ck.finite(f"{name}: the Kretschmann scalar is finite at the horizon",
              ingoing.kretschmann(np.zeros(2), np.array([1 - 1e-6, 1 + 1e-6])))
    K = ingoing.kretschmann(np.zeros(2), np.array([R_STAR + 1e-7, R_STAR + 1e-5]))
    ck.limit(f"{name}: the Kretschmann scalar is regular at R_*", [float(K[0] / K[1])], [1.0], 1e-2)

    top, bottom = 2 * PI + 0.15, -PI - 0.15
    box = [-PI - 1.0, 1.0, bottom, top]
    outer = [[0, -PI], [0, PI], [-PI, 0]]
    inner = [[-PI, 0], [0, PI], [-PI, 2 * PI]]
    above = [[0, PI], [0, top], [top - 3 * PI, top], [-PI, 2 * PI]]
    below = [[-PI, 0], [0, -PI], [bottom + PI, bottom], [-PI, bottom]]
    t = cf.spread(-np.inf, np.inf, 500, 10)
    moment, = cf.slices.moments(METRIC, "fibre")
    lo, hi = moment.reach("gutowski_reall", "R")
    along = np.geomspace(lo, hi, 400)
    far = 1 + cf.spread(0.0, np.inf, 500, 14)
    near = R_STAR + (1 - R_STAR) * np.linspace(0.0, 1.0, 400)[1:-1]
    views = []
    for vid, label, system, cover, words in (
            ("static", "Static at Infinity", "gutowski_reall", [outer], "the exterior, which $t$ and $R$ cover"),
            ("ingoing", "Ingoing", "ingoing", [outer, inner], "the region $R > R_*$, which $u$ and $R$ cover")):
        v = cf.View(vid, label, box, system)
        for shape in (outer, inner, above, below):
            v.fill("region", shape)
        for shape in cover:
            v.fill("cover", shape)
        for R in (1.1, 1.25, 1.5, 2.5):
            v.curve("r", *E(t, np.full_like(t, R)))
        for R in (0.8, 0.9, 0.95):
            v.curve("r", *I(t, np.full_like(t, R)))
        for s in (-2.0, -0.7, 0.0, 0.7, 2.0):
            v.curve("t", *E(np.full_like(far, s), far))
            v.curve("t", *I(np.full_like(near, s), near))
        q0 = math.atan(-0.6)
        v.line("null", [[[0, 2 * q0], [-PI, 2 * q0 + PI], [0, 2 * q0 + 2 * PI]]])
        v.line("horizon", [[[-PI, 0], [0, PI]], [[0, -PI], [-PI, 0]], [[0, PI], [-PI, 2 * PI]]])
        v.line("boundary", [[[0, -PI], [0, PI]], [[0, PI], [0, top]]])
        v.line("chartedge", [[[-PI, 0], [-PI, 2 * PI]], [[-PI, bottom], [-PI, 0]]])
        v.label_xt([-0.85, 0.15], "exterior", cls="region")
        v.label_xt([-2.35, PI + 0.15], "inside", cls="region")
        v.label_xt([-0.75, 2 * PI - 0.5], "exterior", cls="region")
        v.label_xt([0, -0.6], "$R \\to \\infty$", "l", dx=8)
        v.label_xt([-PI, PI - 0.9], "$R = R_*$", "r", dx=-8)
        v.label_xt([-HALF - 0.35, HALF - 0.35], "$R = R_0$", "br", "small", dx=-4, dy=-3)
        v.legend("cover", words)
        v.legend("r", "$R$ constant")
        v.legend("t", "$t$ constant")
        v.legend("null", "a null geodesic with no angular momentum")
        v.legend("chartedge", "the radius $R_*$, where the Hopf circles are null")
        v.legend("horizon", "the horizon $R = R_0$")
        v.legend("boundary", "the conformal boundary")
        v.slice(moment, [E(np.zeros_like(along), along)])
        v.set(fade={"top": 0.9, "bottom": 0.9}, settings=SETTINGS,
              restriction="The plane $\\theta = \\pi/2$, $\\psi = 0$.")
        views.append(v)
    return views


# ---------------------------------------------------------------- the curvature figure
#
# The published Kretschmann and Ricci scalars of the ingoing chart against R at R_0 = L, from R = L/2, beside
# R_*, out: K = 224.5/L^4 and the Ricci scalar -23/L^2 at the horizon, and far out anti-de Sitter space's
# 40/L^4 and -20/L^2. K has a minimum of 13.1/L^4 at R = 1.14 L and a maximum of 46.4/L^4 at R = 1.56 L.

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    params = {"R_0": 1.0, "L": 1.0}
    names, values = list(params), list(params.values())
    K = cv.Published(src, METRIC, "ingoing", "kretschmann", ["R"], names)
    Ric = cv.Published(src, METRIC, "ingoing", "ricci_scalar", ["R"], names)
    lo, hi = 0.5, 3.0
    x_axis = cv.axis("$R/L$", lo, hi)
    K_scale = {"kind": "log", "from": 1e0, "to": 1e7}
    R_scale = {"kind": "linear", "from": -50.0, "to": 0.0}
    panels = [{"id": "K", "name": "$K\\,L^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
              {"id": "R", "name": "$\\mathcal{R}\\,L^2$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    curves = (cv.line_curves(ck, METRIC, "K", "K", K, "R", x_axis, K_scale, height["K"], params)
              + cv.line_curves(ck, METRIC, "R", "R", Ric, "R", x_axis, R_scale, height["R"], params))
    rs = np.linspace(lo, hi, cv.SAMPLES)
    k, r = K(rs, *values), Ric(rs, *values)
    name = "Gutowski-Reall black hole"
    ck(f"{name}: at the horizon K = 449/2 and the Ricci scalar is -23",
       abs(float(K(np.array([1.0]), *values)[0]) - 224.5) < 1e-9 and abs(float(Ric(np.array([1.0]), *values)[0]) + 23) < 1e-9)
    ck(f"{name}: K is positive and the Ricci scalar negative over the range drawn", bool(np.all(k > 0) and np.all(r < 0)))
    fine = np.linspace(1.0, 2.0, 200001)
    kf = K(fine, *values)
    ck(f"{name}: K has its minimum 13.0856 at R = 1.1416 and a maximum 46.377 at R = 1.5618",
       abs(float(kf.min()) - 13.0856) < 1e-3 and abs(float(fine[kf.argmin()]) - 1.1416) < 1e-3
       and abs(float(kf[fine > 1.2].max()) - 46.377) < 1e-2)
    far = np.array([1e4])
    ck(f"{name}: far out K tends to 40/L^4 and the Ricci scalar to -20/L^2",
       abs(float(K(far, *values)[0]) - 40) < 1e-6 and abs(float(Ric(far, *values)[0]) + 20) < 1e-6)
    ck(f"{name}: both curves stay inside their panels",
       not any(cv.beyond(K, x_axis, K_scale, values)) and not any(cv.beyond(Ric, x_axis, R_scale, values)))
    return [{
        "id": "radial", "label": "against $R$", "kind": "line", "system": "ingoing", "x": x_axis, "panels": panels,
        "curves": curves, "marks": [{"class": "horizon", "x": 1.0}],
        "legend": [["line", "K", "$K$"], ["line", "R", "$\\mathcal{R}$"], ["line", "horizon", "the horizon"]],
        "caption": [
            "The Kretschmann scalar $K$ and the Ricci scalar $\\mathcal{R}$ of the black hole ($R_0 = L$) against $R$. "
            "The Kretschmann scalar is $224.5/L^4$ at the horizon, least at $R = 1.14\\,L$ ($13.1/L^4$), and $40/L^4$ "
            "far out.",
            "The Ricci scalar is $-23/L^2$ at the horizon and $-20/L^2$ far out."],
        "ricci_sentences": [[1, 0]],
        "per_scalar": cv.scalar_clips("Logarithmic, $1$ to $10^7$.", "Linear, $-50$ to $0$."),
        "settings": SETTINGS,
        "clip": "Logarithmic $K$ and linear $\\mathcal{R}$.",
    }]
