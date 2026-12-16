"""The drawings of the phantom energy wormholes, in units of the throat radius r_0, r_0 = 1.

Each chart covers one side of the throat, r >= r_0, and every drawing takes the second side to be the
same as the first, as Sushkov and Lobo build their wormholes. Three members are drawn, one for each chart:

    power_law       Lobo's wormhole, l = 0 and w = -2, so n = 1/2, b = sqrt(r_0 r), g_tt = -1 and
                    g_rr = 1/(1 - (r_0/r)^{1/2}); r_1 is absent at l = 0 and is set to r_0;
    constant_density  Sushkov's wormhole at q = 2, so w = -7/3 and b = r_0 + (r^3 - r_0^3)/(7r_0^2), joined
                    at a = 3r_0/2 to Schwarzschild's exterior of r_s = b(a) = 75r_0/56, with
                    C = 16 3^{2/5}/567, which makes -g_tt = 1 - r_s/a = 3/28 on the join from both sides;
    finite_mass     the wormhole of Lobo, Parsaei, and Riazi at w = -2, g_tt = -(1 - r_0/(2r))^3 and
                    g_rr = 2r^2/((r - r_0)(2r - r_0)), flat far away with 2GM/c^2 = 3r_0/2.

On each plane of t and r the metric is -g_tt (-c^2dt^2 + dr_*^2) with dr_*/dr = sqrt(-g_rr/g_tt), r_* = 0 on
the throat, so the rays keep ct -+ r_*:

    Lobo:     r_* = 3 theta/2 + sinh(2 theta) + sinh(4 theta)/8,          cosh(theta)^4 = r/r_0;
    finite:   r_* = (tanh(phi) + 3 gd(phi) + 3 phi + sinh(phi))/2,          cosh(phi/2)^2 = r/r_0,
              gd the Gudermann function, gd(phi) = 2 arctan(tanh(phi/2));
    Sushkov:  r_* = int_0^u 2 sqrt(7r/((r + 3)(2 - r) C Psi(r))) du,  r = 1 + u^2, inside the join, which
              has no closed form and is taken by quadrature, and Schwarzschild's r + r_s ln(r/r_s - 1)
              beyond it, matched at r = a.

Both closed forms come from the substitutions written beside them and are checked against the published
charts. Every r_* runs from 0 on the throat to infinity far away, so each conformal diagram is the full
diamond, the throat its vertical middle line and the second side its reflection. The slices t = 0 embed
with dz/dr = sqrt(g_rr - 1): Lobo's is z = (4r_0/3) sqrt(sqrt(r/r_0) - 1)(sqrt(r/r_0) + 2), which grows
without bound as r^{3/4}; Sushkov's phantom energy meets Flamm's paraboloid of r_s = 75r_0/56 with one
tangent at r = a, since b and so g_rr are continuous there.
"""
import math

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad

METRIC = "phantom_wormholes"
EQUATOR = {"theta": "pi/2", "phi": "0"}

LOBO = {"w": -2, "l": 0, "r_0": 1, "r_1": 1}
SUSHKOV = {"r_0": 1, "q": 2, "a": "3/2", "C": "16*3**(2/5)/567"}
FINITE = {"w": -2, "r_0": 1}
LOBO_SETTINGS = "$r_0 = 1$, the unit of every length, $l = 0$, and $w = -2$."
SUSHKOV_SETTINGS = "$r_0 = 1$, the unit of every length, $q = 2$, $a = 3r_0/2$, and $C = 16\\cdot 3^{2/5}/567$."
FINITE_SETTINGS = "$r_0 = 1$, the unit of every length, and $w = -2$."

A = 1.5                                   # Sushkov's join, a = 3r_0/2
RS = 75 / 56                              # Schwarzschild's r_s = b(a) beyond it
C = 16 * 3 ** 0.4 / 567
TOP = 5.0                                 # the reach of each embedding and of each wide spacetime diagram


def lobo_rstar(r):
    """The tortoise coordinate of Lobo's wormhole l = 0, w = -2, zero on the throat."""
    theta = np.arccosh(np.asarray(r, dtype=float) ** 0.25)
    return 1.5 * theta + np.sinh(2 * theta) + np.sinh(4 * theta) / 8


def finite_rstar(r):
    """The tortoise coordinate of the wormhole of Lobo, Parsaei, and Riazi at w = -2, zero on the throat."""
    phi = 2 * np.arccosh(np.sqrt(np.asarray(r, dtype=float)))
    return (np.tanh(phi) + 6 * np.arctan(np.tanh(phi / 2)) + 3 * phi + np.sinh(phi)) / 2


def sushkov_psi(r):
    """Sushkov's Psi at q = 2, r_0 = 1: (1/r)(2 - r)^{21/5}(3 + r)^{14/5}."""
    r = np.asarray(r, dtype=float)
    return (2 - r) ** 4.2 * (3 + r) ** 2.8 / r


def _sushkov_speed(u):
    """dr_*/du on the phantom energy, r = 1 + u^2, finite on the throat."""
    r = 1 + u * u
    return 2 * np.sqrt(7 * r / ((r + 3) * (2 - r) * C * sushkov_psi(r)))


_U = np.linspace(0.0, math.sqrt(A - 1), 200001)
_RSTAR_IN = cumulative_trapezoid(_sushkov_speed(_U), _U, initial=0)
RSTAR_A = quad(_sushkov_speed, 0.0, math.sqrt(A - 1), epsabs=1e-13, epsrel=1e-13)[0]


def sushkov_rstar(r):
    """The tortoise coordinate of Sushkov's wormhole through its join, zero on the throat."""
    r = np.asarray(r, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        inside = np.interp(np.sqrt(np.clip(r - 1, 0, None)), _U, _RSTAR_IN)
        outside = RSTAR_A + (r + RS * np.log(np.abs(r / RS - 1))) - (A + RS * math.log(A / RS - 1))
    return np.where(r <= A, inside, outside)


def lobo_height(r):
    """z of Lobo's slice t = 0 above the throat."""
    u = np.sqrt(np.asarray(r, dtype=float))
    return 4 / 3 * np.sqrt(np.maximum(u - 1, 0)) * (u + 2)


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, "power_law", "radial", "$t$ and $r$", ("t", "r"), (1, 1 + 4, -2, 2), "$r/r_0$", "$ct/r_0$",
        LOBO, nr.EQUATOR, areal=True))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, "constant_density", "radial", "$t$ and $r$", ("t", "r"), (1, A, -0.5, 0.5), "$r/r_0$",
        "$ct/r_0$", SUSHKOV, nr.EQUATOR, areal=True))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, "finite_mass", "radial", "$t$ and $r$", ("t", "r"), (1, 1 + 4, -2, 2), "$r/r_0$", "$ct/r_0$",
        FINITE, nr.EQUATOR, areal=True))
    nr.CAPTIONS[(METRIC, "power_law", "radial")] = [
        "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$) of Lobo's wormhole ($l = 0$, $w = -2$) on one "
        "side of the throat $r = r_0$, the edge of this chart, with $g_{tt} = -1$ everywhere."]
    nr.CAPTIONS[(METRIC, "constant_density", "radial")] = [
        "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$) of Sushkov's wormhole ($q = 2$, $a = 3r_0/2$) in "
        "its phantom energy of constant density, from the throat $r = r_0$ to the join $r = a$ with "
        "Schwarzschild's exterior."]
    nr.CAPTIONS[(METRIC, "finite_mass", "radial")] = [
        "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$) of the wormhole of Lobo, Parsaei, and Riazi "
        "($w = -2$) on one side of the throat $r = r_0$, where $-g_{tt} = 1/8$, flat far away with "
        "$2GM/c^2 = 3r_0/2$."]
    nr.CLOSED_FORMS[(METRIC, "power_law", "radial")] = (
        lambda t, r: t + lobo_rstar(r), lambda t, r: t - lobo_rstar(r), lambda t, r: r > 1.0005)
    nr.CLOSED_FORMS[(METRIC, "finite_mass", "radial")] = (
        lambda t, r: t + finite_rstar(r), lambda t, r: t - finite_rstar(r), lambda t, r: r > 1.0005)


def register_slices(sl):
    def mark(view, system, edge):
        m = sl.moments(METRIC, view)[0]
        lo, hi = m.reach(system, "r")
        return [sl.Mark(m, sl.along(0.0, lo, min(hi, edge)))]
    sl.FLAT[(METRIC, "power_law", "radial")] = lambda: mark("lobo", "power_law", 1 + 4.0)
    sl.FLAT[(METRIC, "constant_density", "radial")] = lambda: mark("sushkov", "constant_density", A)
    sl.FLAT[(METRIC, "finite_mass", "radial")] = lambda: mark("finite_mass", "finite_mass", 1 + 4.0)
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- embedding diagrams

def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "lobo")] = [
        "The equatorial plane ($\\theta = \\pi/2$) at $t = 0$ of Lobo's wormhole ($l = 0$, $w = -2$), "
        "$z = \\pm(4r_0/3)\\sqrt{\\sqrt{r/r_0} - 1}\\,(\\sqrt{r/r_0} + 2)$ on the two sides of the throat, growing "
        "as $r^{3/4}$."]
    em.CAPTIONS[(METRIC, "sushkov")] = [
        "The equatorial plane ($\\theta = \\pi/2$) at $t = 0$ of Sushkov's wormhole ($q = 2$, $a = 3r_0/2$), the "
        "surface of the region of phantom energy joined at $r = a$ to Flamm's paraboloid ($r_s = 75r_0/56$) with a "
        "common tangent, on both sides."]
    em.CAPTIONS[(METRIC, "finite_mass")] = [
        "The equatorial plane ($\\theta = \\pi/2$) at $t = 0$ of the wormhole of Lobo, Parsaei, and Riazi "
        "($w = -2$), the same on both sides of the throat $r = r_0$, with "
        "$dz/dr = \\sqrt{r_0(3r - r_0)/((r - r_0)(2r - r_0))}$."]


def embedding_views(ck, src, em):
    """The slice t = 0 on the equator of each member, both sides of the throat from the one chart, the
    second side the reflection of the first, joined at the throat, where every surface stands vertical.
    Lobo's surface is held to its closed form z = (4/3) sqrt(sqrt r - 1)(sqrt r + 2); Sushkov's phantom
    energy, a piece of the constant_density chart from r_0 to a, meets Schwarzschild's exterior of
    r_s = 75/56 from the schwarzschild entry with one tangent at r = a, and that exterior is held to
    Flamm's 2 sqrt(r_s (r - r_s)) plus a constant."""
    views = []
    radii = (1.5, 2.0, 3.0, 4.0)
    size = 2 * TOP
    for vid, label, system, params, settings in (
            ("lobo", "Lobo's Wormhole", "power_law", LOBO, LOBO_SETTINGS),
            ("finite_mass", "The Finite Mass Wormhole", "finite_mass", FINITE, FINITE_SETTINGS)):
        name = f"{METRIC} {vid}"
        sl = em.Slice(src, METRIC, system, "r", "\\phi", {"t": 0, **em.EQUATOR}, params)
        near = em.Piece("near", "sheet", sl, 1.0, TOP, 0.0, 1,
                        (("throat", "the throat $r = r_0$, where the two sides join"),
                         ("edge", "the side runs on, flattening, to $r \\to \\infty$")),
                        [(1.0, "throat", "$r = r_0$")] + [(r, "r", None) for r in radii] + [(TOP, "r", None)], size)
        far = em.Piece("far", "sheet2", sl, 1.0, TOP, 0.0, -1,
                       (("throat", "the throat $r = r_0$"),
                        ("edge", "the other side runs on, flattening, to $r \\to \\infty$")),
                       [(r, "r2", None) for r in radii] + [(TOP, "r2", None)], size)
        for p in (near, far):
            ck.isometry(f"{name}, {p.id} side", p)
            ck.radius(f"{name}, {p.id} side, the areal radius", p, lambda r: np.asarray(r, dtype=float), size)
        ck.join(f"{name}, the two sides at the throat", near, 1.0, far, 1.0)
        if vid == "lobo":
            for p in (near, far):
                ck.form(f"{name}, {p.id} side, z = (4/3) sqrt(sqrt r - 1)(sqrt r + 2)", p,
                        lambda r, s=p.sense: s * lobo_height(r), size)
        surface = em.Surface([near, far])
        fig = em.figure_of([surface], {"sheet": "cover"}, size)
        em.ring_label(fig, [0, 0, 0], 1.0, 0.0, "$r = r_0$", dx=14)
        em.ring_label(fig, [0, 0, 0], *near.at(3.0), "$3\\,r_0$")
        em.ring_label(fig, [0, 0, 0], *far.at(3.0), "$3\\,r_0$")
        fig.legend("fill", "cover", "the side $t$ and $r$ cover")
        fig.legend("line", "r", "$r$ constant, $1.5$ to $5\\,r_0$")
        fig.legend("line", "r2", "the same on the other side")
        fig.legend("line", "throat", "the throat $r = r_0$")
        fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
        views.append(em.view(vid, label, "$r_0$", [surface], fig.done(), settings=settings))
    views.insert(1, sushkov_view(ck, src, em))
    return views


def sushkov_view(ck, src, em):
    size = 2 * TOP
    name = f"{METRIC} sushkov"
    inner = em.Slice(src, METRIC, "constant_density", "r", "\\phi", {"t": 0, **em.EQUATOR}, SUSHKOV)
    outer = em.Slice(src, "schwarzschild", "spherical", "r", "\\phi", {"t": 0, **em.EQUATOR}, {"r_s": "75/56"})
    pieces = []
    for sense, cls_in, cls_out, line, side in ((1, "star", "sheet", "r", "the side"),
                                               (-1, "sheet2", "sheet2", "r2", "the other side")):
        inside = em.Piece(f"phantom{'' if sense > 0 else '_far'}", cls_in, inner, 1.0, A, 0.0, sense,
                          (("throat", "the throat $r = r_0$, where the two sides join"),
                           ("join", "the sphere $r = a$, where the phantom energy ends")),
                          ([(1.0, "throat", "$r = r_0$")] if sense > 0 else []) + [(1.25, line, None)], size)
        z_a = inside.at(A)[1]
        beyond = em.Piece(f"exterior{'' if sense > 0 else '_far'}", cls_out, outer, A, TOP, z_a, sense,
                          (("join", "the sphere $r = a$"),
                           ("edge", f"{side} runs on, flattening, to $r \\to \\infty$")),
                          [(A, "surface", "$r = a$" if sense > 0 else None)]
                          + [(r, line, None) for r in (2.0, 3.0, 4.0, TOP)], size)
        ck.isometry(f"{name}, the phantom energy, {side}", inside)
        ck.isometry(f"{name}, Schwarzschild's exterior, {side}", beyond)
        ck.radius(f"{name}, the phantom energy, {side}, the areal radius", inside,
                  lambda r: np.asarray(r, dtype=float), size)
        ck.join(f"{name}, the phantom energy meets the exterior at r = a, {side}", inside, A, beyond, A)
        ck.form(f"{name}, the exterior is Flamm's paraboloid, {side}", beyond,
                lambda r, s=sense, z=z_a: z + s * 2 * np.sqrt(RS * (np.asarray(r, dtype=float) - RS))
                - s * 2 * math.sqrt(RS * (A - RS)), size)
        pieces += [inside, beyond]
    ck.join(f"{name}, the two sides at the throat", pieces[0], 1.0, pieces[2], 1.0)
    surface = em.Surface(pieces)
    fig = em.figure_of([surface], {"star": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], 1.0, 0.0, "$r = r_0$", dx=14)
    em.ring_label(fig, [0, 0, 0], *pieces[1].at(A), "$r = a$", dx=10)
    em.ring_label(fig, [0, 0, 0], *pieces[1].at(3.0), "$3\\,r_0$")
    fig.legend("fill", "cover", "what $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant")
    fig.legend("line", "r2", "the same on the other side")
    fig.legend("line", "surface", "the join $r = a$")
    fig.legend("line", "throat", "the throat $r = r_0$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    return em.view("sushkov", "Sushkov's Wormhole", "$r_0$", [surface], fig.done(),
                   settings="$r_0 = 1$, the unit of every length, $q = 2$, and $a = 3r_0/2$.")


# ---------------------------------------------------------------- conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    cf.CAPTIONS[(METRIC, "power_law")] = [
        "Lobo's wormhole ($l = 0$, $w = -2$) in $t$ and $r$, two identical sides joined at the throat $r = r_0$ "
        "with no horizon, each point in the diagram a 2-sphere."]
    cf.CAPTIONS[(METRIC, "constant_density")] = [
        "Sushkov's wormhole in $t$ and $r$, two identical sides of phantom energy out to $r = a$ and "
        "Schwarzschild's exterior beyond, each point in the diagram a 2-sphere."]
    cf.CAPTIONS[(METRIC, "finite_mass")] = [
        "The wormhole of Lobo, Parsaei, and Riazi ($w = -2$) in $t$ and $r$, two identical sides joined at the "
        "throat $r = r_0$, each flat far away with $2GM/c^2 = 3r_0/2$, each point in the diagram a 2-sphere."]


def conformal_views(ck, src, cf):
    """Each member in the full diamond p, q = arctan((ct -+ r_*)/L), r_* the tortoise coordinate of the module's
    docstring on the side r >= r_0 and -r_* on the other side, the throat r_* = 0 the vertical middle line, and
    L a length chosen so that the radii drawn spread across the side: 2r_0 for Lobo's wormhole, r_*(a) for
    Sushkov's, which puts the join on X = pi/2, and 4r_0 for the wormhole of Lobo, Parsaei, and Riazi, whose
    clocks run slow near the throat.
    Each map is checked against the published chart at random points of its side, Sushkov's against the
    constant_density chart inside the join and against the schwarzschild entry's chart of r_s = 75/56 beyond
    it, after checking that g_tt is one value on the join from both sides, so that t is one coordinate."""
    views = []
    rng = np.random.default_rng(2005)
    box = [-cf.PI - 0.35, cf.PI + 0.35, -cf.PI - 0.25, cf.PI + 0.25]
    for system, label, params, rstar, settings, view, ell in (
            ("power_law", "Lobo's Wormhole", LOBO, lobo_rstar, LOBO_SETTINGS, "lobo", 2.0),
            ("constant_density", "Sushkov's Wormhole", SUSHKOV, sushkov_rstar, SUSHKOV_SETTINGS, "sushkov", RSTAR_A),
            ("finite_mass", "The Finite Mass Wormhole", FINITE, finite_rstar, FINITE_SETTINGS, "finite_mass", 4.0)):
        name = f"{METRIC} {system}"
        pl = cf.Plane(src, METRIC, system, ("t", "r"), cf.EQUATOR, params)

        def pq(t, s, ell=ell):
            return cf.mink_pq(t, s, ell)

        def fmap(t, r, rstar=rstar, ell=ell):
            return cf.mink_pq(t, rstar(r), ell)
        if system == "constant_density":
            outer = cf.Plane(src, "schwarzschild", "spherical", ("t", "r"), cf.EQUATOR, {"r_s": "75/56"})
            ck.limit(f"{name}: g_tt is one value on the join r = a from both sides",
                     [float(pl.g[0, 0].subs(pl.x1, A))], [float(outer.g[0, 0].subs(outer.x1, A))], 1e-12)
            ck.limit(f"{name}: -g_tt on the join is 1 - r_s/a = 3/28", [float(-pl.g[0, 0].subs(pl.x1, A))],
                     [3 / 28], 1e-12)
            ck.limit(f"{name}: the quadrature and the table agree on the join", [float(_RSTAR_IN[-1])], [RSTAR_A],
                     1e-9)
            ck.chart(name, pl, fmap, rng.uniform(-20, 20, 4000), rng.uniform(1.001, A - 1e-3, 4000),
                     lambda t, r: (1, 0))
            ck.chart(f"{name}, Schwarzschild's exterior beyond the join", outer, fmap, rng.uniform(-20, 20, 4000),
                     rng.uniform(A + 1e-3, 30, 4000), lambda t, r: (1, 0))
            ck.finite(f"{name}: the curvature is finite on the throat and on the join",
                      pl.kretschmann(rng.uniform(-5, 5, 50), np.concatenate([np.full(25, 1.0), np.full(25, A)])))
        else:
            ck.chart(name, pl, fmap, rng.uniform(-20, 20, 4000), rng.uniform(1.001, 30, 4000), lambda t, r: (1, 0))
            ck.finite(f"{name}: the curvature is finite on the throat",
                      pl.kretschmann(rng.uniform(-5, 5, 50), 1 + rng.uniform(1e-6, 1e-3, 50)))
        ck.limit(f"{name}: r_* is zero on the throat and runs to infinity far away",
                 [float(rstar(1.0)), float(np.tanh(rstar(1e6) / 1e3))], [0.0, 1.0], 1e-6)
        v = cf.View(system, label, box, system)
        v.fill("region", cf.DIAMOND)
        if system == "constant_density":
            ps, qs = pq(cf.S_ALL, np.full_like(cf.S_ALL, RSTAR_A))
            v.fill("cover", [[0, -cf.PI]] + [[round(float(p), 4), round(float(q), 4)] for p, q in zip(ps, qs)]
                   + [[0, cf.PI]])
            for r in (1.1, 1.25, 1.4):
                v.curve("r", *fmap(cf.S_ALL, np.full_like(cf.S_ALL, r)))
                v.curve("r", *pq(cf.S_ALL, np.full_like(cf.S_ALL, -rstar(r))))
            for r in (2.0, 3.0, 6.0):
                v.curve("r2", *fmap(cf.S_ALL, np.full_like(cf.S_ALL, r)))
                v.curve("r2", *pq(cf.S_ALL, np.full_like(cf.S_ALL, -rstar(r))))
            for sx in (1, -1):
                v.curve("surface", *pq(cf.S_ALL, np.full_like(cf.S_ALL, sx * RSTAR_A)))
            cf.label_on(v, pq(0, RSTAR_A), "$r = a$")
        else:
            v.fill("cover", cf.TRIANGLE)
            for r in (1.1, 1.5, 2.5, 5.0):
                v.curve("r", *fmap(cf.S_ALL, np.full_like(cf.S_ALL, r)))
                v.curve("r2", *pq(cf.S_ALL, np.full_like(cf.S_ALL, -rstar(r))))
            cf.label_on(v, fmap(0, 1.5), "$r = 1.5\\,r_0$")
        cf.grid(v, "t", pq, tuple(ell * c for c in (-4, -2, -1, 0, 1, 2, 4)), cf.S_ALL)
        v.line("throat", [[[0, -cf.PI], [0, cf.PI]]])
        cf.diamond_edges(v)
        v.label_xt([0, 0.3], "throat", "l", "small", dx=6)
        v.legend("t", "$ct$ constant")
        if system == "constant_density":
            v.legend("cover", "what $t$ and $r$ cover")
            v.legend("r", "$r$ constant, $r < a$")
            v.legend("r2", "$r$ constant, $r > a$")
            v.legend("surface", "the join $r = a$")
        else:
            v.legend("cover", "the side $t$ and $r$ cover")
            v.legend("r", "$r$ constant, $1.1$ to $5\\,r_0$")
            v.legend("r2", "the same on the other side")
        v.legend("throat", "the throat $r = r_0$")
        v.set(settings=settings)
        moment = cf.slices.moments(METRIC, view)[0]
        s = rstar(moment.reach()[1])
        v.slice(moment, [pq(np.zeros(3), np.array([-s, 0.0, s]))])
        views.append(v)
    return views


# ---------------------------------------------------------------- curvature figures

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    """The stored Kretschmann scalars, read from the metric file and never recomputed, of the three
    members drawn, each against r on its chart's side from the throat: Lobo's wormhole and the wormhole of
    Lobo, Parsaei, and Riazi out to 5r_0, both finite on the throat and falling far away, and Sushkov's
    phantom energy from the throat to the join r = a."""
    figures = []

    def figure(fid, label, system, names, params, hi, scale, caption, settings, clip, legend_front):
        x_axis = cv.axis("$r/r_0$", 1.0, hi)
        panels = [{"id": "K", "name": "$K\\,r_0^4$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}]
        cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
        K = cv.nr_published(src, METRIC, system, "kretschmann", ["r"], names)
        values = [params[n] for n in names]
        xs = np.linspace(1.0, hi, cv.SAMPLES)
        Kx = K(xs, *values)
        ck(f"{METRIC} {system} K lies within its scale",
           bool(np.all(Kx > scale["from"]) and np.all(Kx < scale["to"])))
        curves = cv.line_curves(ck, METRIC, "K", "K", K, "r", x_axis, scale, cv.PLOT_W / 2, params)
        figures.append({
            "id": fid, "label": label, "kind": "line", "system": system, "x": x_axis, "panels": panels,
            "curves": curves, "marks": [{"class": "front", "x": 1.0}],
            "legend": [["line", "K", "$K$"], ["line", "front", legend_front]], "caption": [caption],
            "settings": settings, "clip": clip})
        return K, values

    K, values = figure(
        "lobo", "Lobo's Wormhole", "power_law", ["w", "l", "r_0", "r_1"],
        {"w": -2.0, "l": 0.0, "r_0": 1.0, "r_1": 1.0}, TOP, {"kind": "log", "from": 1e-3, "to": 10},
        "The Kretschmann scalar $K = 9r_0/(2r^5)$ of Lobo's wormhole ($l = 0$, $w = -2$) against $r$, finite on "
        "the throat.", LOBO_SETTINGS, "Logarithmic, none clipped.", "the throat $r = r_0$")
    for r in (1.0, 1.5, 2.0, 5.0, 100.0):
        ck(f"{METRIC} power_law K = 9r_0/(2r^5) at r = {r}",
           abs(float(K.exact([r, *values])) * r ** 5 / 4.5 - 1) < 1e-12)

    K, values = figure(
        "sushkov", "Sushkov's Wormhole", "constant_density", ["r_0", "q", "a", "C"],
        {"r_0": 1.0, "q": 2.0, "a": A, "C": C}, A, {"kind": "log", "from": 1, "to": 10},
        "The Kretschmann scalar $K$ of Sushkov's wormhole ($q = 2$, $a = 3r_0/2$) against $r$ in its phantom "
        "energy, finite from the throat $r = r_0$ to the join $r = a$.", SUSHKOV_SETTINGS,
        "Logarithmic, none clipped.", "the throat $r = r_0$")
    ck(f"{METRIC} constant_density K is finite on the throat and on the join",
       bool(np.all(np.isfinite([float(K.exact([r, *values])) for r in (1.0, A)]))))

    K, values = figure(
        "finite_mass", "The Finite Mass Wormhole", "finite_mass", ["w", "r_0"], {"w": -2.0, "r_0": 1.0}, TOP,
        {"kind": "log", "from": 1e-3, "to": 10},
        "The Kretschmann scalar $K$ of the wormhole of Lobo, Parsaei, and Riazi ($w = -2$) against $r$, "
        "$81/(16r_0^4)$ on the throat and tending to Schwarzschild's $12r_s^2/r^6$ ($r_s = 3r_0/2$) far away.",
        FINITE_SETTINGS, "Logarithmic, none clipped.", "the throat $r = r_0$")
    ck(f"{METRIC} finite_mass K = 81/(16 r_0^4) on the throat",
       abs(float(K.exact([1.0, *values])) - 81 / 16) < 1e-12)
    for r in (1e4, 1e6):
        ck(f"{METRIC} finite_mass K r^6 tends to 12 r_s^2 = 27 r_0^2 far away, at r = {r:g}",
           abs(float(K.exact([r, *values])) * r ** 6 / 27 - 1) < 10 / r)
    return figures
