"""The drawings of the black holes of BHT massive gravity. bht_black_holes.md beside this file records
every choice.

The static hole is drawn at l = 1, the unit of every length, b = 1/l, and mu = 2, so that

    f = r^2/l^2 + br - mu = (r - r_+)(r - r_-)/l^2,   r_+ = l,   r_- = -2l,

one horizon about a spacelike singularity at r = 0 (Oliva, Tempo, and Troncoso, Sec. III A, b > 0 and
mu > 0). With r_* = int dr/f = (l^2/(r_+ - r_-)) ln|(r - r_+)/(r - r_-)|, which vanishes as r -> infinity,
and the surface gravity kappa = f'(r_+)/2 = (r_+ - r_-)/(2l^2) = 3/(2l), Kruskal's U = -exp(-kappa u),
V = exp(kappa v), u, v = ct -+ r_*, give

    UV = (r_+ - r)/(r - r_-) = (l - r)/(r + 2l),

analytic through the horizon: -1 on the conformal boundary r -> infinity, 0 on the horizon and
r_+/|r_-| = 1/2 at the singularity. With p = arctan U and q = arctan V the boundary is the pair of
vertical lines X = +-pi/2 and the singularity tan p tan q = 1/2 is a curve from corner to corner that
bows toward the centre, reaching T = 2 arctan(sqrt(1/2)) = 1.231 on the axis.

The embedding diagram draws the moment t = 0 through both exteriors, as the BTZ hole's is drawn: in
flat space from the bifurcation circle r_+ out to the circle where f = 1, r = (sqrt(13) - 1)l/2, and in
three dimensional Minkowski space beyond it, where 1/f < 1. The curvature figure is the stored
Kretschmann scalar of the static chart against r, (2b^2l^4 + 8bl^2r + 12r^2)/(l^4r^2), which does not depend on mu.
"""
import math

import numpy as np

METRIC = "bht_black_holes"
STATIC = "static"
L, BH, MU = 1.0, 1.0, 2.0
PARAMS = {"l": 1, "b": 1, "mu": 2}
FIXED = {"phi": "0"}
RP, RM = 1.0, -2.0
KAPPA = (RP - RM) / (2 * L ** 2)
TOP = 3.0
S_SINGULAR = RP / -RM               # UV at r = 0
SETTINGS = "$l = 1$, the unit of every length, $b = 1/l$, and $\\mu = 2$, so that $r_+ = l$."


def F(r):
    r = np.asarray(r, dtype=float)
    return r ** 2 / L ** 2 + BH * r - MU


def rstar(r):
    """The tortoise coordinate, zero as r -> infinity."""
    r = np.asarray(r, dtype=float)
    with np.errstate(divide="ignore"):
        return L ** 2 / (RP - RM) * np.log(np.abs((r - RP) / (r - RM)))


def UV(r):
    """Kruskal's UV, one formula for every r > 0."""
    r = np.asarray(r, dtype=float)
    return (RP - r) / (r - RM)


LEVEL = (math.sqrt(13.0) - 1.0) / 2.0     # f = 1, where the slice lies level


# ---------------------------------------------------------------- spacetime diagrams

CAPTIONS = {
    "static": [
        "The plane of $t$ and $r$ ($\\phi = 0$) of the static black hole ($b = 1/l$, $\\mu = 2$, so $r_+ = l$), each "
        "point in the diagram a circle, with cones that narrow to a line at the horizon $r_+$ and point to the "
        "singularity $r = 0$ inside it."],
    "soliton": [
        "The plane of $t$ and $\\rho$ ($\\phi = 0$) of the gravitational soliton ($\\alpha = 1/2$), each point in the "
        "diagram a circle, regular at the centre $\\rho = 0$, with no horizon, and with cones that widen outward."],
    "kink": [
        "The plane of $t$ and $z$ ($\\phi = 0$) of the gravitational kink ($b = -1/l$), each point in the diagram a line "
        "of $\\phi$, with no horizon and no singularity, from a static universe of negative spatial curvature as "
        "$z \\to -\\infty$, where the cones have a fixed width, to anti-de Sitter space as $z \\to \\infty$, where they "
        "widen without bound."],
    "wormhole": [
        "The flat plane of $t$ and $z$ ($\\phi = 0$) of the wormhole ($\\rho_0 = 1$), with no horizon, each point in the "
        "diagram a circle of radius $\\rho_0l\\cosh z$, smallest at the neck $z = 0$, which every ray crosses."],
    "de_sitter": [
        "The plane of $t$ and $r$ ($\\phi = 0$) of the black hole of positive cosmological constant ($b = 3/l$, "
        "$\\mu = 2$), each point in the diagram a circle, with cones that narrow to lines at the event horizon $r_+ = l$ "
        "and the cosmological horizon $r_{++} = 2l$ and point to the singularity $r = 0$ inside $r_+$ and outward past "
        "$r_{++}$."],
    "flat": [
        "The plane of $t$ and $r$ ($\\phi = 0$) of the black hole with no cosmological constant ($\\mu = 1$, so "
        "$r_+ = 1/b$), each point in the diagram a circle, with cones that narrow to a line at the horizon $r_+$, "
        "widen with $r$ outside it, and point to the singularity $r = 0$ inside it."],
}


def register_null(nr):
    D = nr.Diagram
    nr.DIAGRAMS.extend([
        D(METRIC, "static", "radial", "$t$ and $r$", ("t", "r"), (0, 3, -1.5, 1.5), "$r/l$", "$ct/l$",
          PARAMS, FIXED, orient="ingoing"),
        D(METRIC, "soliton", "radial", "$t$ and $\\rho$", ("t", "\\rho"), (0, 3, -1.5, 1.5), "$\\rho$", "$ct/l$",
          {"l": 1, "alpha": "1/2"}, FIXED),
        D(METRIC, "kink", "radial", "$t$ and $z$", ("t", "z"), (-2, 2, -2, 2), "$z$", "$ct/l$",
          {"l": 1, "b": -1}, FIXED),
        D(METRIC, "wormhole", "radial", "$t$ and $z$", ("t", "z"), (-2, 2, -2, 2), "$z$", "$ct/l$",
          {"l": 1, "rho_0": 1}, FIXED),
        D(METRIC, "de_sitter", "radial", "$t$ and $r$", ("t", "r"), (0, 3, -1.5, 1.5), "$r/l$", "$ct/l$",
          {"l": 1, "b": 3, "mu": 2}, FIXED, orient="split", split=1.5),
        D(METRIC, "flat", "radial", "$t$ and $r$", ("t", "r"), (0, 3, -1.5, 1.5), "$r/r_+$", "$ct/r_+$",
          {"b": 1, "mu": 1}, FIXED, orient="ingoing"),
    ])
    for system, caption in CAPTIONS.items():
        nr.CAPTIONS[(METRIC, system, "radial")] = caption


HIDDEN = ("another spacetime than the static black hole whose moment t = 0 is embedded: a black hole of another "
          "sign of the cosmological constant or a solution with no horizon")


def register_slices(sl):
    def static():
        return sl.one(METRIC, lambda m: sl.along(0.0, *m.reach(STATIC, "r")), view_id="throat")
    sl.FLAT[(METRIC, STATIC, "radial")] = static
    sl.FLAT_METRICS.add(METRIC)
    for system in ("soliton", "kink", "wormhole", "de_sitter", "flat"):
        sl.HIDDEN[(METRIC, system, "radial")] = HIDDEN
        sl.HIDDEN[(METRIC, system)] = HIDDEN


# ---------------------------------------------------------------- embedding diagram

def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "throat")] = [
        f"The moment $t = 0$ of the static black hole through both exteriors, joined at the bifurcation circle "
        f"$r = r_+$, in Euclidean space to $r = {LEVEL:.2f}\\,l$ and Minkowski space beyond."]


def embedding_views(ck, src, em):
    """Both exteriors of the moment t = 0, as the BTZ hole's is drawn, each a piece in flat space from
    the throat to the level circle f = 1 and a piece in Minkowski space from there to r = 3l."""
    import sympy as sp
    name = "BHT static"
    sl = em.Slice(src, METRIC, STATIC, "r", "\\phi", {"t": 0}, PARAMS)
    msl = em.Slice(src, METRIC, STATIC, "r", "\\phi", {"t": 0}, PARAMS, space="minkowski")
    # The level circle f = 1 is the positive root of r^2 + r - 3 = 0, named exactly.
    exact = (sp.sqrt(13) - 1) / 2
    ck.add(f"{name}: the level circle is the positive root of r^2 + r - 3", abs(float(exact) - LEVEL), 1e-12)
    sl.known = msl.known = {LEVEL: exact}
    rp = sl.horizons()[0]
    size = 2 * TOP
    ck.add(f"{name}: the horizon is at r_+ = l", abs(rp - RP), 1e-12)
    ck.add(f"{name}: the surface lies level where f = 1, at r = {LEVEL:.6f} l",
           abs(float(sl.defect_at(np.array([LEVEL]))[0])), 1e-9)
    ck.stops(f"{name}, beyond f = 1 in flat space", sl, np.linspace(LEVEL, 40, 402)[1:])
    inward = np.linspace(rp, LEVEL, 402)[1:-1]
    ck.add(f"{name}: between r_+ and f = 1 no surface in Minkowski space carries the slice, (drho/dr)^2 - g_rr < 0",
           float(max(0.0, np.max(-msl.defect_at(inward)))), 0.0)
    if not np.all(msl.defect_at(inward) > 0):
        ck.items[-1]["ok"] = False

    join = "where $g_{rr} = 1$ the surface lies level, in Euclidean space nearer the horizon and in Minkowski space beyond"
    edge = "the sheet goes on toward a light cone, to $r \\to \\infty$"
    near = em.Piece("exterior", "sheet", sl, rp, LEVEL, 0.0, 1,
                    (("throat", "the throat $r = r_+$, the bifurcation circle, where the other exterior begins"),
                     ("join", join)),
                    [(rp, "horizon", "$r = r_+$"), (1.15, "r", None), (LEVEL, "space", None)], size)
    out = em.Piece("exterior_minkowski", "sheet", msl, LEVEL, TOP, near.at(LEVEL)[1], 1, (("join", join), ("edge", edge)),
                   [(2.0, "r", None), (TOP, "r", None)], size)
    far = em.Piece("other_exterior", "sheet2", sl, rp, LEVEL, 0.0, -1, (("throat", "the throat $r = r_+$"), ("join", join)),
                   [(1.15, "r2", None), (LEVEL, "space", None)], size)
    far_out = em.Piece("other_exterior_minkowski", "sheet2", msl, LEVEL, TOP, far.at(LEVEL)[1], -1,
                       (("join", join), ("edge", edge)), [(2.0, "r2", None), (TOP, "r2", None)], size)
    for p in (near, out, far, far_out):
        space = "in Minkowski space" if p.sl.lorentz else "in flat space"
        ck.isometry(f"{name}, {p.id} {space}", p)
        ck.radius(f"{name}, {p.id}, rho = r {space}", p, lambda r: r, size)
    ck.join(f"{name}, the two sheets at the throat", near, rp, far, rp)
    for a, b in ((near, out), (far, far_out)):
        ck.join(f"{name}, {a.id} in flat space and {b.id} in Minkowski space where f = 1", a, LEVEL, b, LEVEL)
        pa, pb = a.data()["points"][-1], b.data()["points"][0]
        ck.add(f"{name}, {a.id} and {b.id} as written: one point where f = 1",
               max(abs(pa[0] - pb[0]), abs(pa[1] - pb[1]), abs(pa[2] - pb[2])), 10.0 ** -min(a.decimals, b.decimals))

    surface = em.Surface([near, out, far, far_out])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], rp, 0.0, "$r = r_+$", dx=14)
    em.ring_label(fig, [0, 0, 0], *out.at(TOP), "$3l$")
    fig.legend("fill", "cover", "covered by $t$ and $r$")
    fig.legend("line", "r", "$r$ constant")
    fig.legend("line", "r2", "$r$ constant, the other exterior")
    fig.legend("line", "horizon", "the throat $r = r_+$")
    fig.legend("line", "space", "$g_{rr} = 1$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    return [em.view("throat", "Through the throat", "$l$", [surface], fig.done(),
                    settings="$l = 1$, $b = 1/l$, $\\mu = 2$, so $r_+ = l$; beyond $g_{rr} = 1$, lengths in "
                             "$dX^2 + dY^2 - dZ^2$.")]


# ---------------------------------------------------------------- conformal diagram

def pq(cf, cell, t, r):
    """(p, q) of points (t, r) of a cell, t the static time of its region: U = -+exp(-kappa u),
    V = +-exp(kappa v), u, v = ct -+ r_*, p = arctan U, q = arctan V, the cells of a Tower."""
    t = np.asarray(t, dtype=float)
    rs = rstar(r)
    u, v = t - rs, t + rs

    def G(w):
        return cf.atan_exp(-KAPPA * np.asarray(w, dtype=float))
    return {"I": (-G(u), G(-v)), "II": (G(u), G(-v)), "IV": (-G(u), -G(-v)), "I'": (G(u), -G(-v))}[cell]


def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    cf.CAPTIONS[(METRIC, "static")] = [
        "The static black hole ($b = 1/l$, $\\mu = 2$) maximally extended in Kruskal's coordinates, each point in the "
        "diagram a circle, with a timelike boundary $r \\to \\infty$ and a spacelike singularity $r = 0$."]


def conformal_views(ck, src, cf):
    """The static chart on Kruskal's extension of the module docstring: the conformal boundary on the
    straight lines X = +-pi/2 and the singularity on tan p tan q = 1/2."""
    import sympy as sp
    HALF = cf.HALF
    name = "BHT static"
    r = sp.Symbol("r", positive=True)
    rs_sym = sp.Rational(1, 3) * sp.log((r - 1) / (r + 2))
    st = cf.Plane(src, METRIC, STATIC, ("t", "r"), FIXED, PARAMS)
    gi = st.gi[1, 1].subs(st.x1, r)
    ck.limit(f"{name}: dr_*/dr is the published g^rr inverted", [float(sp.simplify(sp.diff(rs_sym, r) * gi - 1))], [0.0], 1e-15)
    rr = np.array([0.05, 0.3, 0.7, 1.4, 3.0, 20.0])
    ck.limit(f"{name}: exp(2 kappa r_*) is |UV|", np.exp(2 * KAPPA * rstar(rr)), np.abs(UV(rr)), 1e-12)
    ck.limit(f"{name}: kappa = f'(r_+)/2 = (r_+ - r_-)/(2l^2)", [KAPPA], [float(sp.diff(gi, r).subs(r, 1) / 2)], 1e-12)
    ck.limit(f"{name}: UV is -1 as r -> infinity and r_+/|r_-| at r = 0", UV(np.array([1e12, 0.0])),
             [-1.0, S_SINGULAR], 1e-9)
    for cell, ranges, future, where in (("I", (1.001, 40), (1, 0), "exterior"), ("II", (0.01, 0.999), (0, -1), "black hole"),
                                        ("IV", (0.01, 0.999), (0, 1), "white hole"),
                                        ("I'", (1.001, 40), (-1, 0), "other exterior")):
        ck.chart(f"{name} static, {where}", st, lambda t, r, c=cell: pq(cf, c, t, r),
                 ck.uniform(-4, 4), ck.uniform(*ranges), lambda t, r, d=future: d)
    p, q = pq(cf, "I", np.array([-0.5, 0.0, 0.5]), np.full(3, 1e9))
    ck.limit(f"{name}: r -> infinity lands on the vertical line X = pi/2", q - p, [HALF] * 3, 1e-6)
    p, q = pq(cf, "II", np.array([-1.0, 0.0, 1.0]), np.full(3, 1e-9))
    ck.limit(f"{name}: r -> 0 lands on tan p tan q = 1/2", np.tan(p) * np.tan(q), [S_SINGULAR] * 3, 1e-6)
    mid = 2 * math.atan(math.sqrt(S_SINGULAR))
    ck.limit(f"{name}: the singularity crosses the axis at T = 2 arctan sqrt(1/2) = 1.231", (p + q)[1], mid, 1e-6)
    p, q = pq(cf, "I", np.array([0.5]), np.array([RP * (1 + 1e-12)]))
    ck.limit(f"{name}: r -> r_+ at fixed t lands on the bifurcation circle", cf.point(p[0], q[0]), [0, 0], 1e-4)
    K = st.kretschmann
    # K grows as 2b^2/r^2, so the points are taken where it has passed 10^8.
    ck.diverges(f"{name}: the Kretschmann scalar diverges at r = 0", K(0, 1e-4), K(0, 1e-5))
    ck.finite(f"{name}: the Kretschmann scalar is finite at r = r_+", K(np.zeros(3), np.array([0.999, 1, 1.001])))

    box = [-HALF - 0.3, HALF + 0.3, -HALF - 0.25, HALF + 0.25]
    a = np.linspace(1e-6, HALF - 1e-6, 400)
    top = [cf.point(x, math.atan(S_SINGULAR / math.tan(x))) for x in a]      # from the left corner to the right
    bottom = [[X, -T] for X, T in top]
    right = [[HALF, -HALF], [HALF, HALF]]
    whole = [[-HALF, -HALF]] + bottom + [[HALF, -HALF], [HALF, HALF]] + top[::-1] + [[-HALF, HALF]]
    R_OUT, TS = (1.2, 1.5, 2.0, 4.0), (-0.8, -0.4, -0.2, 0, 0.2, 0.4, 0.8)

    v = cf.View("static", "Static", box, STATIC)
    v.fill("region", whole)
    v.fill("cover", [[0, 0], [HALF, -HALF], [HALF, HALF]])
    t = cf.spread(-np.inf, np.inf, 500, 6)
    for rv in R_OUT:
        v.curve("r", *pq(cf, "I", t, np.full_like(t, rv)))
    rr = cf.spread(RP, np.inf, 500, 14)
    for tt in TS:
        v.curve("t", *pq(cf, "I", np.full_like(rr, tt), rr))
    v.line("boundary", [right, [[-HALF, -HALF], [-HALF, HALF]]])
    v.line("horizon", [[[-HALF, -HALF], [HALF, HALF]], [[HALF, -HALF], [-HALF, HALF]]])
    v.line("singular", [top, bottom], zig=True)
    v.label_xt([0, mid], "$r = 0$", "b", dy=-8)
    v.label_xt([0, -mid], "$r = 0$", "t", dy=8)
    v.label_xt([HALF, 0.9], "$r \\to \\infty$", "l", "small", dx=6)
    v.label_xt([-HALF, 0.9], "$r \\to \\infty$", "r", "small", dx=-6)
    v.label_xt([-cf.Q4, cf.Q4], "$r_+$", "tr", "small", dx=-6, dy=2)
    v.legend("cover", "covered by $t$ and $r > r_+$")
    v.legend("r", "$r$ constant")
    v.legend("t", "$ct$ constant")
    v.legend("horizon", "the horizon $r_+$")
    v.legend("boundary", "$r \\to \\infty$")
    v.legend("singular", "the singularity $r = 0$")
    moment, = cf.slices.moments(METRIC, "throat")
    lo, hi = moment.reach(STATIC, "r")
    rm = np.linspace(hi, lo, 300)
    a_, b_ = pq(cf, "I'", 0 * rm, rm), pq(cf, "I", 0 * rm, rm[::-1])
    line = (np.concatenate([a_[0], b_[0]]), np.concatenate([a_[1], b_[1]]))
    v.set(settings="$l = 1$, $b = 1/l$, and $\\mu = 2$, so $r_+ = l$.")
    v.slice(moment, [line])
    return [v]


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    """The stored Kretschmann scalar of the static chart at b = 1/l and mu = 2 against r, from r = l/4 to
    3l, read from the metric file and never recomputed. Checks hold K to (2b^2l^4 + 8bl^2r + 12r^2)/(l^4r^2),
    to its independence of mu, and to falling outward toward 12/l^4, and the stored R to -6/l^2 - 2b/r."""
    lo, hi = 0.25, TOP
    xaxis = cv.axis("$r/l$", lo, hi)
    scale = {"kind": "log", "from": 10, "to": 100}
    panels = [{"id": "K", "name": "$K\\,l^4$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}]
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    K = cv.nr_published(src, METRIC, STATIC, "kretschmann", ["r"], list(PARAMS))
    R = cv.nr_published(src, METRIC, STATIC, "ricci_scalar", ["r"], list(PARAMS))
    for at in (0.3, 1.0, 2.5):
        want = (2 * BH ** 2 * L ** 4 + 8 * BH * L ** 2 * at + 12 * at ** 2) / (L ** 4 * at ** 2)
        ck(f"{METRIC} K at r = {at}l is (2b^2l^4 + 8bl^2r + 12r^2)/(l^4r^2)", abs(float(K.exact([at, 1, 1, 2])) - want) < 1e-9 * want)
        ck(f"{METRIC} K at r = {at}l is the same at mu = -1/2", abs(float(K.exact([at, 1, 1, -0.5])) - want) < 1e-9 * want)
        ck(f"{METRIC} R at r = {at}l is -6/l^2 - 2b/r", abs(float(R.exact([at, 1, 1, 2])) + 6 + 2 / at) < 1e-12)
    xs = np.linspace(lo, hi, 400)
    values = K(xs, 1, 1, 2)
    ck(f"{METRIC} K lies within its scale and falls outward",
       bool(np.all(values > scale["from"]) and np.all(values < scale["to"]) and np.all(np.diff(values) < 0)))
    ck(f"{METRIC} K tends to 12/l^4 far out", abs(float(K(np.array([1e7]), 1, 1, 2)[0]) - 12) < 1e-5)
    curves = cv.line_curves(ck, METRIC, "K", "K", K, "r", xaxis, scale, cv.PLOT_W / 2, {"l": 1.0, "b": 1.0, "mu": 2.0})
    marks = [{"class": "horizon", "x": RP}]
    return [{"id": "hole", "label": "Static black hole", "kind": "line", "system": STATIC, "x": xaxis,
             "panels": panels, "curves": curves, "marks": marks,
             "legend": [["line", "K", "$K$"], ["line", "horizon", "the horizon $r_+$"]],
             "caption": ["The Kretschmann scalar $K$ of the static black hole ($b = 1/l$, $\\mu = 2$) against $r$, "
                         "finite on the horizon, growing without bound toward the singularity $r = 0$, and falling to "
                         "$12/l^4$ far away; $K$ does not depend on $\\mu$, and the Ricci scalar is $-6/l^2 - 2b/r$."],
             "settings": SETTINGS, "clip": "Logarithmic, none clipped."}]
