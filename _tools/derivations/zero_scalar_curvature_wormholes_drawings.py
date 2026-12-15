"""The drawings of the two families of vanishing scalar curvature, in units of r_s, r_s = 1.

The family with Schwarzschild's space is drawn at the wormhole kappa = 2, lambda = 1 in its isotropic, throat
and compact charts, where -g_tt runs from (kappa - lambda)^2 = 1 at one far end to (kappa + lambda)^2 = 9 at the
other, and in its areal chart at kappa = -1/2, lambda = 1, a member whose lapse kappa + lambda v vanishes on this
side, at v = 1/2, r = 4r_s/3, a naked curvature singularity. On the plane of t and the radius the metric is
N^2 (-c^2 dt^2 + dx_*^2) with dx_* = 2 r_s dv/(N (1 - v^2)^2) in v = sqrt(1 - r_s/r) and its continuation through
the throat, so the rays keep ct -+ x_*, with x_* in closed form for both members:

    kappa = 2:     x_* = (2/9) ln((2 + v)/(2(1 - v))) + (3 - 6v)/(9(v^2 - 1)) + 1/3, zero at the throat,
                   running from -infinity at v -> -1 to +infinity at v -> 1;
    kappa = -1/2:  x_* = (32/9) ln(v - 1/2) - 3 ln(1 - v) - (5/9) ln(1 + v) - (6v + 12)/(9(v^2 - 1)), on v > 1/2,
                   running to -infinity at the singularity, where the cones close.

The family with Schwarzschild's g_tt is drawn at the symmetric wormhole r_0 = 3r_s/2 in its throat chart and at
the black hole r_0 = 7r_s/8, regular everywhere, in its areal chart, with the horizon r = r_s and the smallest
sphere r = r_0 inside it. On the wormhole's plane of t and y the metric is f (-c^2 dt^2 + dy_*^2), f = 1 - r_s/r,
with dy_* = (y^2 + r_0) sqrt(4y^2 + 4r_0 - 3r_s) dy/(y^2 + r_0 - r_s), which at r_0 = 3/2 is

    y_* = (y/2) sqrt(4y^2 + 3) + (11/4) asinh(2y/sqrt 3) + sqrt 2 arctan(sqrt 2 y/sqrt(4y^2 + 3)),

zero at the throat and odd in y, so both conformal diagrams are the full diamond. The slice t = 0 of the first
family is Flamm's paraboloid for every kappa and lambda, z = 2 sqrt(r_s) x in the throat chart, and the second
family's wormhole embeds with dz/dy = sqrt(g_yy - 4y^2), real everywhere, sqrt 7 far out.
"""
import math

import numpy as np

METRIC = "zero_scalar_curvature_wormholes"
KAPPA, LAMBDA = 2.0, 1.0
NAKED_KAPPA = -0.5
NAKED_R = 4.0 / 3.0
R0_WORMHOLE, R0_HOLE = 1.5, 0.875
SPACE = {"r_s": 1, "kappa": 2, "lambda": 1}
NAKED = {"r_s": 1, "kappa": "-1/2", "lambda": 1}
WORMHOLE = {"r_s": 1, "r_0": "3/2"}
HOLE = {"r_s": 1, "r_0": "7/8"}
SPACE_SETTINGS = "$r_s = 1$, the unit of every length, $\\kappa = 2$, and $\\lambda = 1$."
NAKED_SETTINGS = "$r_s = 1$, the unit of every length, $\\kappa = -1/2$, and $\\lambda = 1$."
WORMHOLE_SETTINGS = "$r_s = 1$, the unit of every length, and $r_0 = 3r_s/2$."
HOLE_SETTINGS = "$r_s = 1$, the unit of every length, and $r_0 = 7r_s/8$."
# The reach of each embedding, symmetric about the throat.
X_REACH, Y_REACH = 3.0, 3.0
EQUATOR = {"theta": "pi/2", "phi": "0"}


def v_of_x(x):
    """v = sqrt(1 - r_s/r) carried through the throat, in the throat chart's x, r = r_s + x^2."""
    x = np.asarray(x, dtype=float)
    return x / np.sqrt(x ** 2 + 1)


def rho_of_x(x):
    """The isotropic radius at the throat chart's x: rho = (sqrt(x^2 + r_s) + x)^2/4."""
    x = np.asarray(x, dtype=float)
    return (np.sqrt(x ** 2 + 1) + x) ** 2 / 4


def v_of_rho(rho):
    rho = np.asarray(rho, dtype=float)
    return (4 * rho - 1) / (4 * rho + 1)


def xstar(v):
    """The tortoise coordinate of the wormhole kappa = 2, lambda = 1 in v, zero at the throat."""
    v = np.asarray(v, dtype=float)
    return (2 / 9) * np.log((2 + v) / (2 * (1 - v))) + (3 - 6 * v) / (9 * (v ** 2 - 1)) + 1 / 3


def naked_xstar(r):
    """The tortoise coordinate of the member kappa = -1/2, lambda = 1 in the areal radius, on r > 4r_s/3."""
    v = np.sqrt(1 - 1 / np.asarray(r, dtype=float))
    return ((32 / 9) * np.log(v - 0.5) - 3 * np.log(1 - v) - (5 / 9) * np.log(1 + v)
            - (6 * v + 12) / (9 * (v ** 2 - 1)))


def ystar(y):
    """The tortoise coordinate of the wormhole r_0 = 3r_s/2 in its throat chart's y, zero at the throat."""
    y = np.asarray(y, dtype=float)
    root = np.sqrt(4 * y ** 2 + 3)
    return y * root / 2 + (11 / 4) * np.arcsinh(2 * y / math.sqrt(3)) + math.sqrt(2) * np.arctan(math.sqrt(2) * y / root)


def lapse_profile_slope(y):
    """dz/dy = sqrt(g_yy - (dr/dy)^2) of the wormhole r_0 = 3r_s/2 at t = 0."""
    y = np.asarray(y, dtype=float)
    g = (y ** 2 + R0_WORMHOLE) * (4 * y ** 2 + 4 * R0_WORMHOLE - 3) / (y ** 2 + R0_WORMHOLE - 1)
    return np.sqrt(g - 4 * y ** 2)


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, "space_areal", "radial", "$t$ and $r$", ("t", "r"), (NAKED_R, NAKED_R + 4, -2, 2), "$r/r_s$",
        "$ct/r_s$", NAKED, nr.EQUATOR, areal=True))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, "space_isotropic", "radial", "$t$ and $\\rho$", ("t", "\\rho"), (0, 2, -1, 1), "$\\rho/r_s$",
        "$ct/r_s$", SPACE, nr.EQUATOR, families=nr.SIDEWAYS, areal=True, areal_contours=(1.5, 2.0, 3.0),
        # rho -> 0 is the far end of the other side, where the conformal factor (1 + r_s/4 rho)^4 diverges and
        # g^rho rho vanishes with it, and no horizon.
        where="rho", where_is_infinity=True))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, "space_throat", "radial", "$t$ and $x$", ("t", "x"), (-2, 2, -2, 2), "$x/\\sqrt{r_s}$",
        "$ct/r_s$", SPACE, nr.EQUATOR, families=nr.SIDEWAYS, areal=True, areal_contours=(1.5, 2.0, 3.0)))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, "space_compact", "radial", "$t$ and $v$", ("t", "v"), (-1, 1, -1, 1), "$v$", "$ct/r_s$",
        SPACE, nr.EQUATOR, families=nr.SIDEWAYS, areal=True, areal_contours=(1.5, 2.0, 3.0),
        # v = +-1 are the two far ends, where g_vv diverges and g^vv vanishes with it, and no horizon.
        where="1 - v**2", where_is_infinity=True))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, "lapse_areal", "radial", "$t$ and $r$", ("t", "r"), (R0_HOLE, R0_HOLE + 4, -2, 2), "$r/r_s$",
        "$ct/r_s$", HOLE, nr.EQUATOR, orient="ingoing", areal=True))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, "lapse_throat", "radial", "$t$ and $y$", ("t", "y"), (-2, 2, -2, 2), "$y/\\sqrt{r_s}$",
        "$ct/r_s$", WORMHOLE, nr.EQUATOR, families=nr.SIDEWAYS, areal=True, areal_contours=(2.0, 3.0, 4.0)))
    nr.CAPTIONS[(METRIC, "space_areal", "radial")] = [
        "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$) of the member $\\kappa = -1/2$, $\\lambda = 1$ "
        "outside its naked singularity $r = 4r_s/3$, where $g_{tt}$ vanishes and the cones close."]
    nr.CAPTIONS[(METRIC, "space_isotropic", "radial")] = [
        "The plane of $t$ and $\\rho$ ($\\theta = \\pi/2$, $\\phi = 0$) of the wormhole $\\kappa = 2$, $\\lambda = 1$, "
        "through the throat $\\rho = r_s/4$ to the far end $\\rho \\to 0$ of the other side, where clocks at rest "
        "run at a third of the rate of clocks at rest far out on this side."]
    nr.CAPTIONS[(METRIC, "space_throat", "radial")] = [
        "The plane of $t$ and $x$ ($\\theta = \\pi/2$, $\\phi = 0$) of the wormhole $\\kappa = 2$, $\\lambda = 1$, with "
        "$-g_{tt} \\to 9$ far out at $x > 0$ and $-g_{tt} \\to 1$ far out at $x < 0$, every ray crossing the throat "
        "$x = 0$."]
    nr.CAPTIONS[(METRIC, "space_compact", "radial")] = [
        "The plane of $t$ and $v$ ($\\theta = \\pi/2$, $\\phi = 0$) of the wormhole $\\kappa = 2$, $\\lambda = 1$, with "
        "the throat $v = 0$ and the far ends $v = \\pm 1$, where the cones close."]
    nr.CAPTIONS[(METRIC, "lapse_areal", "radial")] = [
        "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$) of the black hole $r_0 = 7r_s/8$, regular "
        "everywhere, with its horizon $r = r_s$ and its smallest sphere $r = r_0$ inside the horizon."]
    nr.CAPTIONS[(METRIC, "lapse_throat", "radial")] = [
        "The plane of $t$ and $y$ ($\\theta = \\pi/2$, $\\phi = 0$) of the symmetric wormhole $r_0 = 3r_s/2$, "
        "through its throat $y = 0$, where $-g_{tt} = 1/3$."]
    nr.CLOSED_FORMS[(METRIC, "space_areal", "radial")] = (
        lambda t, r: t + naked_xstar(r), lambda t, r: t - naked_xstar(r), lambda t, r: r > NAKED_R + 0.01)
    nr.CLOSED_FORMS[(METRIC, "space_isotropic", "radial")] = (
        lambda t, rho: t + xstar(v_of_rho(rho)), lambda t, rho: t - xstar(v_of_rho(rho)), lambda t, rho: rho > 0.005)
    nr.CLOSED_FORMS[(METRIC, "space_throat", "radial")] = (
        lambda t, x: t + xstar(v_of_x(x)), lambda t, x: t - xstar(v_of_x(x)), None)
    nr.CLOSED_FORMS[(METRIC, "space_compact", "radial")] = (
        lambda t, v: t + xstar(v), lambda t, v: t - xstar(v), lambda t, v: np.abs(v) < 0.995)
    nr.CLOSED_FORMS[(METRIC, "lapse_throat", "radial")] = (
        lambda t, y: t + ystar(y), lambda t, y: t - ystar(y), None)


HIDDEN = {
    (METRIC, "space_areal", "radial"):
        "the member kappa = -1/2, lambda = 1 with a naked singularity on this side, another member of the family "
        "than the wormhole kappa = 2, lambda = 1 embedded",
    (METRIC, "lapse_areal", "radial"):
        "the black hole r_0 = 7r_s/8, another member of the family than the wormhole r_0 = 3r_s/2 embedded",
    (METRIC, "hole"):
        "the black hole r_0 = 7r_s/8, another member of the family than the wormhole r_0 = 3r_s/2 embedded",
}


def register_slices(sl):
    def space(system, convert, lo_edge, hi_edge):
        m = sl.moments(METRIC, "space")[0]
        lo, hi = m.reach("space_throat", "x")
        return [sl.Mark(m, sl.along(0.0, max(float(convert(lo)), lo_edge), min(float(convert(hi)), hi_edge)))]

    def lapse():
        m = sl.moments(METRIC, "lapse")[0]
        return [sl.Mark(m, sl.along(0.0, *m.reach("lapse_throat", "y")))]
    sl.FLAT[(METRIC, "space_throat", "radial")] = lambda: space("space_throat", lambda x: x, -2.0, 2.0)
    sl.FLAT[(METRIC, "space_isotropic", "radial")] = lambda: space("space_isotropic", rho_of_x, 0.0, 2.0)
    sl.FLAT[(METRIC, "space_compact", "radial")] = lambda: space("space_compact", v_of_x, -1.0, 1.0)
    sl.FLAT[(METRIC, "lapse_throat", "radial")] = lapse
    sl.FLAT_METRICS.add(METRIC)
    sl.HIDDEN.update(HIDDEN)


# ---------------------------------------------------------------- embedding diagrams

def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "space")] = [
        "The equatorial plane ($\\theta = \\pi/2$) at $t = 0$ of the wormhole $\\kappa = 2$, $\\lambda = 1$, Flamm's "
        "paraboloid $z = 2\\sqrt{r_s}\\,x$ through the throat $x = 0$, the same for every $\\kappa$ and $\\lambda$."]
    em.CAPTIONS[(METRIC, "lapse")] = [
        "The equatorial plane ($\\theta = \\pi/2$) at $t = 0$ of the symmetric wormhole $r_0 = 3r_s/2$, the same on "
        "both sides of its throat $y = 0$."]


def embedding_views(ck, src, em):
    """The slice t = 0 on the equator of each family's wormhole, one piece through the throat, the surface
    rising with the throat coordinate. The first family's circles have the areal radius x^2 + r_s and its
    height is z = 2 sqrt(r_s) x, Flamm's paraboloid, for every kappa and lambda, since its space is
    Schwarzschild's; the second family's circles have the areal radius y^2 + r_0 and dz/dy = sqrt(g_yy - 4y^2),
    real everywhere. Each reach runs between two spheres of equal radius on the two sides, which the checks
    hold to equal heights above and below the throat."""
    views = []
    for vid, label, system, coordinate, params, reach, settings in (
            ("space", "Schwarzschild's Space", "space_throat", "x", SPACE, X_REACH, SPACE_SETTINGS),
            ("lapse", "Schwarzschild's $g_{tt}$", "lapse_throat", "y", WORMHOLE, Y_REACH, WORMHOLE_SETTINGS)):
        throat_r = 1.0 if vid == "space" else R0_WORMHOLE

        def areal(s, throat_r=throat_r):
            return np.asarray(s, dtype=float) ** 2 + throat_r
        name = f"{METRIC} {vid}"
        sl = em.Slice(src, METRIC, system, coordinate, "\\phi", {"t": 0, **em.EQUATOR}, params)
        size = 2 * float(areal(reach))
        marks = [(-reach, "r", None), (-2.0, "r", None), (-1.0, "r", None), (0.0, "throat", f"${coordinate} = 0$"),
                 (1.0, "r", None), (2.0, "r", None), (reach, "r", None)]
        whole = em.Piece("whole", "sheet", sl, -reach, reach, 0.0, 1,
                         (("edge", f"the side ${coordinate} < 0$ runs on to its own flat region"),
                          ("edge", f"the side ${coordinate} > 0$ runs on to its own flat region")),
                         marks, size)
        ck.isometry(f"{name}, through the throat", whole)
        ck.radius(f"{name}, the areal radius", whole, areal, size)
        zt = whole.at(0.0)[1]
        for s in (1.0, 2.0, reach):
            (r1, z1), (r2, z2) = whole.at(-s), whole.at(s)
            ck.add(f"{name}: {coordinate} = -{s} and {s} have one circumference", abs(r1 - r2), 1e-6 * size)
            ck.add(f"{name}: {coordinate} = -{s} and {s} stand as far below and above the throat",
                   abs((zt - z1) - (z2 - zt)), 2e-3 * size)
        if vid == "space":
            for s in (1.0, 2.0, reach):
                ck.add(f"{name}: Flamm's height 2 sqrt(r_s) x at x = {s}", abs((whole.at(s)[1] - zt) - 2 * s),
                       2e-3 * size)
        surface = em.Surface([whole])
        fig = em.figure_of([surface], {"sheet": "cover"}, size)
        em.ring_label(fig, [0, 0, 0], *whole.at(0.0), f"${coordinate} = 0$", dx=14)
        em.ring_label(fig, [0, 0, 0], *whole.at(2.0), "$2$" if vid == "lapse" else "$2\\sqrt{r_s}$")
        fig.legend("fill", "cover", f"the slice $t = 0$, which $t$ and ${coordinate}$ cover")
        fig.legend("line", "r", f"${coordinate}$ constant")
        circumference = "2\\pi r_s" if vid == "space" else "3\\pi r_s"
        fig.legend("line", "throat", f"the throat, of circumference ${circumference}$")
        fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
        unit = "$r_s$"
        views.append(em.view(vid, label, unit, [surface], fig.done(), settings=settings))
    return views


# ---------------------------------------------------------------- conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    cf.CAPTIONS[(METRIC, "space_throat")] = [
        "The wormhole $\\kappa = 2$, $\\lambda = 1$ in $t$ and $x$, each point a sphere, with its two flat regions, "
        "$x \\to \\infty$ on the right and $x \\to -\\infty$ on the left, joined at the throat, and no horizon."]
    cf.CAPTIONS[(METRIC, "space_isotropic")] = [
        "The wormhole $\\kappa = 2$, $\\lambda = 1$ in $t$ and $\\rho$, each point a sphere, with its flat regions "
        "$\\rho \\to \\infty$ and $\\rho \\to 0$ on the right and left, joined at the throat, and no horizon."]
    cf.CAPTIONS[(METRIC, "space_compact")] = [
        "The wormhole $\\kappa = 2$, $\\lambda = 1$ in $t$ and $v$, each point a sphere, with its two flat regions, "
        "$v \\to 1$ on the right and $v \\to -1$ on the left, joined at the throat, and no horizon."]
    cf.CAPTIONS[(METRIC, "hole")] = [
        "The black hole $r_0 = 7r_s/8$ in $t$ and $r$, each point a sphere, a chain of exteriors, black holes, and "
        "white holes, with the smallest sphere $r = r_0$ across each black hole."]
    cf.CAPTIONS[(METRIC, "lapse_throat")] = [
        "The symmetric wormhole $r_0 = 3r_s/2$ in $t$ and $y$, each point a sphere, with its two flat regions, "
        "$y \\to \\infty$ on the right and $y \\to -\\infty$ on the left, joined at the throat, and no horizon."]


def conformal_views(ck, src, cf):
    """Each family's wormhole on its charts' planes of t and the radius, in the full diamond
    p, q = arctan(ct -+ s_*) with s_* the closed tortoise coordinate of the module's docstring: the first family's
    in its throat, isotropic and compact charts through v = x/sqrt(x^2 + r_s), (4 rho - r_s)/(4 rho + r_s) and v
    itself, and the second family's in its throat chart. Each map is checked against the published metric at
    random points of both sides; the curvature is finite on the throat, and s_* runs to -+infinity at both ends,
    which are the two spatial infinities."""
    views = []
    rng = np.random.default_rng(2002)
    space_x = lambda x: xstar(v_of_x(x))  # noqa: E731
    rows = (
        ("space_throat", "x", SPACE, space_x, SPACE_SETTINGS, "Schwarzschild's Space", (-4, -2, -1, -0.5, 0.5, 1, 2, 4),
         rng.uniform(-30, 30, 4000), 0.0, (-1e6, 1e6), (2.0, "$x = 2\\sqrt{r_s}$", "b", 0), lambda x: x, "space"),
        ("space_isotropic", "\\rho", SPACE, lambda rho: xstar(v_of_rho(rho)), SPACE_SETTINGS, "Isotropic",
         (0.01, 0.04, 0.1, 0.6, 1.5, 6.0), 10.0 ** rng.uniform(-3, 3, 4000), 0.25, (1e-9, 1e9),
         (1.5, "$\\rho = 3r_s/2$", "b", 0), rho_of_x, "space"),
        ("space_compact", "v", SPACE, xstar, SPACE_SETTINGS, "Compact", (-0.9, -0.6, -0.3, 0.3, 0.6, 0.9),
         rng.uniform(-0.999, 0.999, 4000), 0.0, (-1 + 1e-12, 1 - 1e-12), (0.6, "$v = 0.6$", "b", 0), v_of_x, "space"),
        ("lapse_throat", "y", WORMHOLE, ystar, WORMHOLE_SETTINGS, "Schwarzschild's $g_{tt}$",
         (-4, -2, -1, -0.5, 0.5, 1, 2, 4), rng.uniform(-30, 30, 4000), 0.0, (-1e6, 1e6),
         (0.5, "$y = \\sqrt{r_s}/2$", "br", -2), lambda y: y, "lapse"))
    for (system, coordinate, params, star, settings, label, lines, sample, throat, ends, (at, text, anchor, dx),
         from_throat_chart, moment_view) in rows:
        name = f"{METRIC} {system}"
        pl = cf.Plane(src, METRIC, system, ("t", coordinate), cf.EQUATOR, params)

        def fmap(t, s, star=star):
            return cf.mink_pq(t, star(s))
        ck.chart(name, pl, fmap, rng.uniform(-20, 20, sample.size), sample, lambda t, s: (1, 0))
        ck.finite(f"{name}: the curvature is finite on the throat",
                  pl.kretschmann(rng.uniform(-5, 5, 50), np.full(50, throat)))
        ck.limit(f"{name}: the tortoise coordinate runs to -infinity and to infinity at the two ends",
                 [float(np.tanh(star(ends[0]) / 1e3)), float(np.tanh(star(ends[1]) / 1e3))], [-1.0, 1.0], 1e-6)
        v = cf.View(system, label, [-cf.PI - 0.35, cf.PI + 0.35, -cf.PI - 0.25, cf.PI + 0.25], system)
        v.fill("region", cf.DIAMOND)
        v.fill("cover", cf.DIAMOND)
        cf.grid(v, "r", lambda s, t: fmap(t, s), lines, cf.S_ALL)
        cf.grid(v, "t", fmap, (-4, -2, -1, 0, 1, 2, 4), cf.S_ALL)
        v.line("throat", [[[0, -cf.PI], [0, cf.PI]]])
        cf.diamond_edges(v)
        # A sphere near the throat, its label set where it stands clear of i^0.
        cf.label_on(v, fmap(0, at), text, anchor=anchor, dx=dx)
        v.label_xt([0, 0.3], "throat", "l", "small", dx=6)
        v.legend("cover", f"the whole spacetime, which $t$ and ${coordinate}$ cover")
        v.legend("r", f"${coordinate}$ constant")
        v.legend("t", "$ct$ constant")
        throat_text = {"space_isotropic": "$\\rho = r_s/4$"}.get(system, f"${coordinate} = 0$")
        v.legend("throat", f"the throat {throat_text}")
        v.set(settings=settings)
        moment = cf.slices.moments(METRIC, moment_view)[0]
        lo, hi = moment.reach("space_throat" if moment_view == "space" else "lapse_throat",
                              "x" if moment_view == "space" else "y")
        s = np.linspace(float(from_throat_chart(lo)), float(from_throat_chart(hi)), 200)
        v.slice(moment, [fmap(0 * s, s)])
        views.append(v)
    views.append(hole_view(ck, src, cf))
    return views


def hole_ystar(y):
    """The tortoise coordinate of the black hole r_0 = 7r_s/8 in the throat chart's y, odd in y and zero at
    y = 0: dy_*/dy = (y^2 + 7/8) sqrt(4y^2 + 1/2)/(y^2 - 1/8), with the horizons y = +-h, h = 1/(2 sqrt 2),
    y_* = (y/2) sqrt(4y^2 + 1/2) + (17/8) asinh(2 sqrt 2 y) + (1/2h) ln|(y - hS)/(y + hS)|, S = sqrt(4y^2 + 1/2)."""
    y = np.asarray(y, dtype=float)
    h = HOLE_H
    S = np.sqrt(4 * y ** 2 + 0.5)
    with np.errstate(divide="ignore", invalid="ignore"):
        return y * S / 2 + (17 / 8) * np.arcsinh(2 * math.sqrt(2) * y) + np.log(np.abs((y - h * S) / (y + h * S))) / (2 * h)


HOLE_H = math.sqrt(1 - R0_HOLE)


def hole_view(ck, src, cf):
    """The black hole r_0 = 7r_s/8 as Carter's tower, the cells of cf.Tower in the throat chart's y with the
    closed tortoise coordinate hole_ystar: the exterior I of y > h, the black hole II of |y| < h, whose
    horizons are y = h below and y = -h above and whose smallest sphere y = 0, r = r_0, has y_* = 0 and so
    lies on the straight line T = pi/2 through its middle, the exterior III of y < -h beyond the white hole,
    and the same again above. Both horizons have the surface gravity h/r_s = sqrt(1 - r_0/r_s)/r_s, the
    coefficient 1/2h of the logarithm in y_*, so one Kruskal coordinate is smooth across both, as for Simpson
    and Visser's black bounce. The cells are checked against the published throat chart, and the exterior and
    the half of the black hole before y = 0 against the published areal chart through y = sqrt(r - r_0)."""
    h = HOLE_H

    class HoleTower(cf.Tower):
        def __init__(self):
            self.rf, self.kp = [h, -h], h

        def rstar(self, y):
            return hole_ystar(y)

    T = HoleTower()
    name = f"{METRIC} black hole r_0 = 7r_s/8"
    throat = cf.Plane(src, METRIC, "lapse_throat", ("t", "y"), cf.EQUATOR, HOLE)
    areal = cf.Plane(src, METRIC, "lapse_areal", ("t", "r"), cf.EQUATOR, HOLE)
    ys = np.concatenate([ck.uniform(-30, -h - 1e-3, 200), ck.uniform(-h + 1e-3, h - 1e-3, 200),
                         ck.uniform(h + 1e-3, 30, 200)])
    g = throat.metric(0 * ys, ys)
    step = 1e-6 * np.maximum(1, np.abs(ys))
    slope = (hole_ystar(ys + step) - hole_ystar(ys - step)) / (2 * step)
    ck.limit(f"{name}: dy_*/dy squared is -g_yy/g_tt of the published chart", slope ** 2 / (-g[2] / g[0]),
             np.ones_like(ys), 1e-6)
    ck.limit(f"{name}: y_* is odd in y", hole_ystar(ys) + hole_ystar(-ys), 0 * ys, 1e-9)
    near = h + np.array([1e-6, 1e-7])
    ck.limit(f"{name}: (y - h) dy_*/dy tends to 1/2k at the horizon, k = sqrt(1 - r_0/r_s)/r_s",
             (near - h) * (hole_ystar(near + 1e-12) - hole_ystar(near - 1e-12)) / 2e-12, [1 / (2 * h)] * 2, 1e-3)
    ck.finite(f"{name}: the curvature is finite on the horizons and on the smallest sphere",
              throat.kretschmann(np.zeros(3), np.array([-h, 0.0, h])))
    # The cells of cf.tower_checks, out to y = 6 alone: y_* grows as y^2, and Kruskal's exp(-k u) leaves the
    # floating point range near y = 40, where the shared check samples.
    for cell, lo, hi, future in (("I", h + 1e-3, 6.0, (1, 0)), ("II", -h + 1e-3, h - 1e-3, (0, -1)),
                                 ("III", -6.0, -h - 1e-3, (-1, 0))):
        ck.chart(f"{name}, cell {cell}", throat, lambda t, y, cell=cell: T.pq(cell, t, y),
                 ck.uniform(-12, 12), ck.uniform(lo, hi), lambda t, y, future=future: future)
    ck.chart(f"{name}, areal chart, exterior", areal, lambda t, r: T.pq("I", t, np.sqrt(np.asarray(r) - R0_HOLE)),
             ck.uniform(-12, 12), ck.uniform(1.001, 40), lambda t, r: (1, 0))
    ck.chart(f"{name}, areal chart, inside the horizon", areal,
             lambda t, r: T.pq("II", t, np.sqrt(np.asarray(r) - R0_HOLE)),
             ck.uniform(-12, 12), ck.uniform(R0_HOLE + 1e-3, 0.999), lambda t, r: (0, -1))
    pb, qb = T.pq("II", np.array([-6.0, 0.0, 7.0]), np.zeros(3))
    ck.limit(f"{name}: the smallest sphere is the straight line T = pi/2 of the black hole", pb + qb, [cf.HALF] * 3, 1e-12)

    D = cf.TowerDrawing(T, False, -np.inf)
    v = cf.View("hole", "$r_0 = 7r_s/8$", [-cf.PI - 0.45, cf.PI + 0.45, -cf.PI - 0.1, 3 * cf.PI + 0.1], "lapse_areal")
    times = [c / T.kp for c in (-1.6, -0.6, 0, 0.6, 1.6)]
    yI = cf.nice_all(cf.even_radii(T, "I", 4, h, np.inf), [h])
    yII = cf.nice_all(cf.even_radii(T, "II", 4, -h, h), [-h, h])
    D.draw(v, {"I": (yI, times), "II": (yII, times), "IV": (yII, times), "III": ([-y for y in yI], times)},
           cover=[("I", False)])
    v.fill("cover", [[0, 0], [cf.HALF, cf.HALF], [-cf.HALF, cf.HALF]])
    for base in (-cf.HALF, cf.HALF, 3 * cf.HALF, 5 * cf.HALF):
        v.line("throat", [[[-cf.HALF, base], [cf.HALF, base]]])
    D.labels(v, inner="exterior")
    for label in v.labels:
        # The horizons of both sides are the spheres r = r_s, and the regions' names stand clear of the
        # smallest sphere through the middle of each.
        if label["text"] in ("$r_+$", "$r_-$"):
            label["text"] = "$r = r_s$"
        if label["text"] in ("black hole", "white hole"):
            label["at"][1] = round(label["at"][1] + (-0.5 if label["text"] == "black hole" else 0.5)
                                   * (1 if abs(label["at"][1] - cf.HALF) < 0.5 or abs(label["at"][1] - 3 * cf.HALF) < 0.5
                                      else -1), 4)
    v.label_xt([0, cf.HALF], "$r = r_0$", "b", "small", dy=-3)
    v.set(fade={"top": 0.9, "bottom": 0.9})
    v.legend("cover", "an exterior and its black hole to $r = r_0$, which $t$ and $r$ cover")
    v.legend("r", "$r$ constant")
    v.legend("t", "$t$ constant")
    v.legend("horizon", "the horizons $r = r_s$")
    v.legend("throat", "the smallest sphere $r = r_0$")
    v.legend("scri", "null infinity")
    v.set(settings=HOLE_SETTINGS)
    return v


# ---------------------------------------------------------------- curvature figures

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    """The stored Kretschmann scalars, read from the metric file and never recomputed, of the four members
    drawn: the first family's wormhole against x, finite everywhere and 6/r_s^4 on the throat; its member
    kappa = -1/2 against r, growing without bound toward its naked singularity r = 4r_s/3; the second family's
    wormhole against y, even in y; and its black hole against r, finite on the horizon, 5/r_s^4 there, and
    on the smallest sphere r = r_0. Every stored Ricci scalar vanishes."""
    figures = []

    def figure(fid, label, system, coordinate, names, params, lo, hi, scale, axis, caption, settings, clip,
               marks=(), legend=()):
        x_axis = cv.axis(axis, lo, hi)
        panels = [{"id": "K", "name": "$K\\,r_s^4$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}]
        cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
        K = cv.nr_published(src, METRIC, system, "kretschmann", [coordinate], names)
        Ric = cv.nr_published(src, METRIC, system, "ricci_scalar", [coordinate], names)
        values = [params[n] for n in names]
        for at in np.linspace(lo, hi, 7):
            ck(f"{METRIC} {system} R = 0 at {coordinate} = {at:.3f}", abs(float(Ric.exact([at, *values]))) < 1e-30)
        xs = np.linspace(lo, hi, cv.SAMPLES)
        Kx = K(xs, *values)
        ck(f"{METRIC} {system} K lies within its scale",
           bool(np.all(Kx > scale["from"]) and np.all(Kx < scale["to"])))
        curves = cv.line_curves(ck, METRIC, "K", "K", K, coordinate, x_axis, scale, cv.PLOT_W / 2, params)
        figures.append({
            "id": fid, "label": label, "kind": "line", "system": system, "x": x_axis, "panels": panels,
            "curves": curves, "marks": [{"class": "front", "x": m} for m in marks],
            "legend": [["line", "K", "$K$"], *legend], "caption": [caption], "settings": settings, "clip": clip})
        return K, values

    names = ["r_s", "kappa", "lambda"]
    K, values = figure(
        "space", "The wormhole", "space_throat", "x", names, {"r_s": 1.0, "kappa": KAPPA, "lambda": LAMBDA},
        -3.0, 3.0, {"kind": "log", "from": 1e-6, "to": 10}, "$x/\\sqrt{r_s}$",
        "The Kretschmann scalar $K$ of the wormhole $\\kappa = 2$, $\\lambda = 1$ against $x$, finite everywhere and "
        "$6/r_s^4$ on the throat. The Ricci scalar is zero.", SPACE_SETTINGS, "Logarithmic, none clipped.",
        marks=(0.0,), legend=(["line", "front", "the throat $x = 0$"],))
    ck(f"{METRIC} space_throat K = 6/r_s^4 on the throat", abs(float(K.exact([0.0, *values])) - 6) < 1e-20)

    K, values = figure(
        "naked", "A naked singularity", "space_areal", "r", names, {"r_s": 1.0, "kappa": NAKED_KAPPA, "lambda": LAMBDA},
        1.4, 6.0, {"kind": "log", "from": 1e-4, "to": 1e3}, "$r/r_s$",
        "The Kretschmann scalar $K$ of the member $\\kappa = -1/2$, $\\lambda = 1$ against $r$, growing without bound "
        "toward its naked singularity $r = 4r_s/3$. The Ricci scalar is zero.", NAKED_SETTINGS,
        "Logarithmic, from $r = 1.4\\,r_s$.")
    # The lapse vanishes linearly at the singularity, so K grows as the inverse square of the distance to it.
    near, nearer = (float(K.exact([NAKED_R + d, *values])) for d in (1e-4, 1e-5))
    ck(f"{METRIC} space_areal K grows without bound toward r = 4r_s/3", near > 1e6 and nearer > 50 * near)

    names = ["r_s", "r_0"]
    K, values = figure(
        "lapse_wormhole", "The symmetric wormhole", "lapse_throat", "y", names, {"r_s": 1.0, "r_0": R0_WORMHOLE},
        -3.0, 3.0, {"kind": "log", "from": 1e-5, "to": 10}, "$y/\\sqrt{r_s}$",
        "The Kretschmann scalar $K$ of the symmetric wormhole $r_0 = 3r_s/2$ against $y$, finite everywhere and the "
        "same on both sides of the throat. The Ricci scalar is zero.", WORMHOLE_SETTINGS,
        "Logarithmic, none clipped.", marks=(0.0,), legend=(["line", "front", "the throat $y = 0$"],))
    for y in (0.5, 1.0, 2.5):
        ck(f"{METRIC} lapse_throat K is even in y at {y}",
           abs(float(K.exact([y, *values])) - float(K.exact([-y, *values]))) < 1e-20)

    K, values = figure(
        "lapse_hole", "The black hole", "lapse_areal", "r", names, {"r_s": 1.0, "r_0": R0_HOLE},
        R0_HOLE, 5.0, {"kind": "log", "from": 1e-4, "to": 1e2}, "$r/r_s$",
        "The Kretschmann scalar $K$ of the black hole $r_0 = 7r_s/8$ against $r$, finite on the horizon $r = r_s$, "
        "where it is $5/r_s^4$, and on the smallest sphere $r = r_0$. The Ricci scalar is zero.", HOLE_SETTINGS,
        "Logarithmic, none clipped.", marks=(1.0,), legend=(["line", "front", "the horizon $r = r_s$"],))
    ck(f"{METRIC} lapse_areal K = 5/r_s^4 on the horizon", abs(float(K.exact([1.0, *values])) - 5) < 1e-20)
    return figures
