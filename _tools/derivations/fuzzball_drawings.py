"""The drawings of the fuzzball geometries of a circular profile and of the naive geometry of the D1
and D5 branes.

Every drawing takes Q_1 = Q_5 = 1, so that (Q_1Q_5)^{1/4} = 1 is the unit of every length, and the
smooth circular geometry a = 1/2, R = 2, a = sqrt(Q_1Q_5)/R.

On the axis theta = 0 the plane of t and r of the D1-D5 chart, y, phi and psi held fixed, has the metric
-c^2dt^2/h + h dr^2 with h = 1 + 1/(r^2 + a^2), and the null geodesics with no momentum along y, phi and
psi keep to it, since every component is even in theta about the axis and g_ty = g_tpsi = 0 there. Its
tortoise coordinate is r_* = r + arctan(r/a)/a, finite at r = 0, the centre of the disc r = 0 of the
oblate coordinates, where a ray passes through to the far side. The frame of the fundamental string has
g_ty != 0, and with the circle y divided out its plane on the axis has the quotient metric
-c^2dt^2 f^2/((f + Q_1)(f + Q_5)) + dr^2 = (-c^2dt^2/h + h dr^2)/h, the same light cones and the same
tortoise coordinate, so it is checked against the same map and not drawn again. The naive geometry's plane is -c^2dt^2/h + h dr^2 with h = 1 + 1/r^2, whose tortoise
coordinate r_* = r - 1/r runs to -infinity at r = 0, the horizon of zero area.

The embedding diagrams are the surfaces of r and y at t = 0 on the plane theta = pi/2, phi = 0, where
g_ypsi = g_psipsi = 0: the circle of y has the radius R/sqrt(h) = 2r/sqrt(r^2 + 1) in both geometries,
and the distance along r is sqrt(h) r dr/sqrt(r^2 + a^2) in the circular one and sqrt(h) dr in the naive
one. y has the period 2 pi R = 4 pi, so each slice sweeps y = 2 psi, and at theta = pi/2 the angle psi
itself moves nothing. fuzzball.md beside this file is the derivation.
"""
import math

import numpy as np

METRIC = "fuzzball"
A = 0.5
PARAMS = {"a": "1/2", "Q_1": 1, "Q_5": 1}
NAIVE = {"Q_1": 1, "Q_5": 1}
AXIS = {"y": "0", "theta": "0", "phi": "0", "psi": "0"}
UNIT = "(Q_1Q_5)^{1/4}"
SETTINGS = "$Q_1 = Q_5$, $a = (Q_1Q_5)^{1/4}/2$, and $R = 2(Q_1Q_5)^{1/4}$."
SETTINGS_NAIVE = "$Q_1 = Q_5$."


def rstar(r):
    """r_* of the plane of t and r on the axis theta = 0 at Q_1 = Q_5 = 1, zero at r = 0."""
    r = np.asarray(r, dtype=float)
    return r + np.arctan(r / A) / A


def rstar_naive(r):
    """r_* = r - 1/r of the naive geometry at Q_1 = Q_5 = 1."""
    r = np.asarray(r, dtype=float)
    return r - 1 / r


def register_null(nr):
    box = (0, 3, -2, 2)
    x, t = f"$r/{UNIT}$", f"$ct/{UNIT}$"
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "d1d5_circle", "radial", "$t$ and $r$", ("t", "r"), box, x, t, PARAMS, AXIS),
        nr.Diagram(METRIC, "naive_d1d5", "radial", "$t$ and $r$", ("t", "r"), box, x, t, NAIVE,
                   {"y": "0", "theta": "pi/4", "phi": "0", "psi": "0"}),
    ])
    nr.CAPTIONS.update({
        (METRIC, "d1d5_circle", "radial"): [
            "The plane of $t$ and $r$ on the axis $\\theta = 0$ ($a = (Q_1Q_5)^{1/4}/2$, $Q_1 = Q_5$), with the "
            "light cones narrowing down the throat and opening again in the cap, through whose centre $r = 0$ "
            "the rays pass."],
        (METRIC, "naive_d1d5", "radial"): [
            "The plane of $t$ and $r$ ($Q_1 = Q_5$), each point a 3-sphere times the circle $y$, with the light "
            "cones closing on the horizon of zero area at $r = 0$."],
    })


# ---------------------------------------------------------------- slices: the moment t = 0

def slice_marks(slices, system):
    """The moment t = 0 of each embedding along r on the spacetime diagram of its chart."""
    view = "cap" if system == "d1d5_circle" else "throat"
    m = slices.moments(METRIC, view)[0]
    lo, hi = m.reach(system, "r")
    return [slices.Mark(m, slices.along(0.0, lo, hi))]


def register_slices(sl):
    for system in ("d1d5_circle", "naive_d1d5"):
        sl.FLAT[(METRIC, system, "radial")] = lambda system=system: slice_marks(sl, system)
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagrams

def circle_radius(r):
    r = np.asarray(r, dtype=float)
    return 2 * r / np.sqrt(r ** 2 + 1)


def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(em, ck, src)
    em.CAPTIONS.update({
        (METRIC, "cap"): [
            "The surface of $r$ and $y$ at $\\theta = \\pi/2$ and one moment of $t$, each circle the circle of the "
            "branes, closing smoothly at the circle of the profile $r = 0$."],
        (METRIC, "throat"): [
            "The surface of $r$ and $y$ at $\\theta = \\pi/2$ and one moment of $t$ in the naive geometry, each circle "
            "the circle of the branes. An infinitely long throat, drawn down to $r = 0.05\\,(Q_1Q_5)^{1/4}$."]})


def embedding_views(em, ck, src):
    top, size = 4.0, 4.4
    radii = (0.25, 0.5, 1.0, 2.0)
    fixed = {"t": 0, "theta": "pi/2", "phi": 0}
    sl = em.Slice(src, METRIC, "d1d5_circle", "r", "\\psi", dict(fixed), PARAMS, swept={"y": "2*psi"})
    name = "fuzzball, the cap"
    cap = em.Piece("cap", "sheet", sl, 0.0, top, 0.0, 1,
                   (("axis", "the circle of the profile $r = 0$, where the circle of the branes closes to a point"),
                    ("edge", "the surface runs on to $r \\to \\infty$, a cylinder of radius $R$")),
                   [(r, "r", None) for r in radii] + [(top, "r", None)], size)
    ck.isometry(name, cap)
    ck.radius(f"{name}, the circle radius 2r/sqrt(r^2 + 1)", cap, circle_radius, size)
    tip = sl.slope(0.0, "+")
    ck.add(f"{name}: the circle closes smoothly at r = 0, drho/ds = 1", float(np.hypot(tip[0] - 1, tip[1])), 1e-9)
    r = np.linspace(0.01, 50.0, 400)
    ck.add(f"{name}: drho/ds = 2 sqrt(r^2 + a^2)/(r^2 + 1)^2 <= 1 along the cap",
           float(np.max(np.abs(sl._drho(r) / np.sqrt(sl.gxx_at(r)) - 2 * np.sqrt(r ** 2 + A ** 2) / (r ** 2 + 1) ** 2))),
           1e-12)
    surface = em.Surface([cap])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *cap.at(1.0), "$r = (Q_1Q_5)^{1/4}$")
    em.ring_label(fig, [0, 0, 0], *cap.at(top), "$4(Q_1Q_5)^{1/4}$")
    fig.legend("fill", "cover", "the surface $\\theta = \\pi/2$ at one moment of $t$")
    fig.legend("line", "r", "$r$ constant, at $0.25$, $0.5$, $1$, $2$, and $4\\,(Q_1Q_5)^{1/4}$")
    fig.legend("line", "meridian", "$y$ constant, every $\\pi R/12$")
    views = [em.view("cap", "The cap", f"${UNIT}$", [surface], fig.done(), settings=SETTINGS)]

    lo = 0.05
    sn = em.Slice(src, METRIC, "naive_d1d5", "r", "\\psi", {"t": 0, "theta": "pi/2", "phi": 0}, NAIVE,
                  swept={"y": "2*psi"})
    name = "fuzzball, the naive throat"
    throat = em.Piece("throat", "sheet", sn, lo, top, 0.0, 1,
                      (("edge", "the throat, running on toward the horizon of zero area $r = 0$"),
                       ("edge", "the surface runs on to $r \\to \\infty$, a cylinder of radius $R$")),
                      [(lo, "r", None)] + [(r, "r", None) for r in radii] + [(top, "r", None)], size)
    ck.isometry(name, throat)
    ck.radius(f"{name}, the circle radius 2r/sqrt(r^2 + 1)", throat, circle_radius, size)
    surface = em.Surface([throat])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *throat.at(lo), "$r = 0.05\\,(Q_1Q_5)^{1/4}$")
    em.ring_label(fig, [0, 0, 0], *throat.at(top), "$4(Q_1Q_5)^{1/4}$")
    fig.legend("fill", "cover", "the surface $\\theta = \\pi/2$ at one moment of $t$")
    fig.legend("line", "r", "$r$ constant, at $0.05$, $0.25$, $0.5$, $1$, $2$, and $4\\,(Q_1Q_5)^{1/4}$")
    fig.legend("line", "meridian", "$y$ constant, every $\\pi R/12$")
    views.append(em.view("throat", "The naive throat", f"${UNIT}$", [surface], fig.done(),
                         settings="$Q_1 = Q_5$ and $R = 2(Q_1Q_5)^{1/4}$."))
    return views


# ---------------------------------------------------------------- the conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(cf, ck, src)
    cf.CAPTIONS.update({
        (METRIC, "circle"): [
            "The plane of $t$ and $r$ on the axis $\\theta = 0$, "
            "$p, q = \\arctan\\left((ct \\mp r_*)/(Q_1Q_5)^{1/4}\\right)$ with "
            "$r_* = r + \\sqrt{Q_1Q_5}\\,\\arctan(r/a)/a$, a triangle whose left edge is the centre $r = 0$ of the cap."],
        (METRIC, "naive"): [
            "The plane of $t$ and $r$ of the naive geometry, "
            "$p, q = \\arctan\\left((ct \\mp r_*)/(Q_1Q_5)^{1/4}\\right)$ with $r_* = r - \\sqrt{Q_1Q_5}/r$. "
            "The horizon of zero area $r = 0$ lies on the two left edges."]})


def conformal_views(cf, ck, src):
    views = []
    tri_box = [-0.35, cf.PI + 0.35, -cf.PI - 0.25, cf.PI + 0.25]
    t = cf.spread(-np.inf, np.inf, 500, 10)

    def E(tt, x):
        rs = rstar(x)
        tt = np.asarray(tt, dtype=float)
        return np.arctan(tt - rs), np.arctan(tt + rs)

    def En(tt, x):
        rs = rstar_naive(x)
        tt = np.asarray(tt, dtype=float)
        return np.arctan(tt - rs), np.arctan(tt + rs)

    planes = {system: cf.Plane(src, METRIC, system, ("t", "r"), extra, PARAMS, quotient=quotient)
              for system, extra, quotient in (("d1d5_circle", AXIS, None),
                                              ("fp_circle", {"theta": "0", "phi": "0", "psi": "0"}, "y"))}
    for system, plane in planes.items():
        ck.chart(f"{METRIC} {system}, the plane on the axis", plane, E, ck.uniform(-20, 20, 400),
                 ck.uniform(0.0, 40, 400), lambda tt, x: (1, 0))
    ck.finite(f"{METRIC}: the Kretschmann scalar is finite at the centre of the cap",
              planes["d1d5_circle"].kretschmann(np.zeros(3), np.array([1e-6, 1e-4, 1e-2])))
    v = cf.View("circle", "The circular profile", tri_box, "d1d5_circle")
    v.fill("region", cf.TRIANGLE)
    v.fill("cover", cf.TRIANGLE)
    cf.grid(v, "r", lambda r, tt: E(tt, r), (0.25, 0.5, 1.0, 2.0), t)
    xs = cf.spread(0.0, np.inf, 600, 16)
    for tt in (-3.0, -1.0, 0.0, 1.0, 3.0):
        v.curve("t", *E(np.full_like(xs, tt), xs))
    cf.triangle_edges(v)
    v.legend("cover", "the plane on the axis")
    v.legend("r", "$r$ constant, at $0.25$, $0.5$, $1$, and $2\\,(Q_1Q_5)^{1/4}$")
    v.legend("t", "$ct$ constant")
    v.legend("centre", "$r = 0$, the centre of the cap")
    moment = cf.slices.moments(METRIC, "cap")[0]
    lo, hi = moment.reach("d1d5_circle", "r")
    rr = np.linspace(lo, hi, 400)
    v.slice(moment, [E(np.zeros_like(rr), rr)])
    v.set(settings=SETTINGS, restriction="The axis $\\theta = 0$, $y$, $\\phi$, and $\\psi$ fixed.")
    views.append(v)

    dia_box = [-cf.PI - 0.25, cf.PI + 0.25, -cf.PI - 0.25, cf.PI + 0.25]
    naive = cf.Plane(src, METRIC, "naive_d1d5", ("t", "r"), {"y": "0", "theta": "pi/4", "phi": "0", "psi": "0"},
                     NAIVE)
    ck.chart(f"{METRIC} naive_d1d5, the plane", naive, En, ck.uniform(-20, 20, 400), ck.uniform(0.02, 40, 400),
             lambda tt, x: (1, 0))
    pp, qq = En(np.array([-6.0, 0.0, 6.0]), np.full(3, 1e-6))
    ck.limit(f"{METRIC}: r -> 0 lands on the left edges, q = -pi/2", qq, [-cf.HALF] * 3, 1e-4)
    ck.finite(f"{METRIC}: the Kretschmann scalar of the naive geometry is finite toward r = 0",
              naive.kretschmann(np.zeros(3), np.array([1e-4, 1e-3, 1e-2])))
    v = cf.View("naive", "The naive geometry", dia_box, "naive_d1d5")
    v.fill("region", cf.DIAMOND)
    v.fill("cover", cf.DIAMOND)
    cf.grid(v, "r", lambda r, tt: En(tt, r), (0.25, 0.5, 1.0, 2.0), t)
    xs = cf.spread(0.0, np.inf, 600, 16)[1:]
    for tt in (-3.0, -1.0, 0.0, 1.0, 3.0):
        v.curve("t", *En(np.full_like(xs, tt), xs))
    v.line("horizon", [[[-cf.PI, 0], [0, cf.PI]], [[0, -cf.PI], [-cf.PI, 0]]])
    v.line("scri", [[[0, cf.PI], [cf.PI, 0]], [[cf.PI, 0], [0, -cf.PI]]])
    for at, text, anchor, dx in (((cf.PI, 0), "$i^0$", "l", 6), ((0, cf.PI), "$i^+$", "l", 6),
                                 ((0, -cf.PI), "$i^-$", "l", 6)):
        v.layers.append({"kind": "point", "class": "infinity", "at": [round(at[0], 4), round(at[1], 4)]})
        v.label_xt(list(at), text, anchor, dx=dx)
    v.label_xt([-cf.HALF, cf.HALF], "$r = 0$", "br", "small", dx=-5, dy=-1)
    v.legend("cover", "the plane, which $t$ and $r$ cover")
    v.legend("r", "$r$ constant, at $0.25$, $0.5$, $1$, and $2\\,(Q_1Q_5)^{1/4}$")
    v.legend("t", "$ct$ constant")
    v.legend("horizon", "the horizon of zero area $r = 0$")
    v.legend("scri", "null infinity $\\mathscr{I}^\\pm$")
    moment = cf.slices.moments(METRIC, "throat")[0]
    lo, hi = moment.reach("naive_d1d5", "r")
    rr = np.geomspace(lo, hi, 400)
    v.slice(moment, [En(np.zeros_like(rr), rr)])
    v.set(settings=SETTINGS_NAIVE, restriction="The plane $\\theta = \\pi/4$, $y$, $\\phi$, and $\\psi$ fixed.")
    views.append(v)
    return views


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(cv, ck, src)


def curvature_views(cv, ck, src):
    """K of the circular geometry against r on the axis theta = 0 and in the plane theta = pi/2, from the
    stored scalar of the D1-D5 chart at a = 1/2 and Q_1 = Q_5 = 1, where the Ricci scalar vanishes. Down
    the throat, a < r < 1, the geometry is close to anti-de Sitter space of three dimensions times a
    3-sphere, both of radius 1, whose K is 24; the naive geometry's K tends to 24 at r = 0."""
    import math
    Ks = cv.nr_published(src, METRIC, "d1d5_circle", "kretschmann", ["r", "theta"], ["a", "Q_1", "Q_5"])
    Kn = cv.nr_published(src, METRIC, "naive_d1d5", "kretschmann", ["r"], ["Q_1", "Q_5"])
    Rs = cv.nr_published(src, METRIC, "d1d5_circle", "ricci_scalar", ["r", "theta"], ["a", "Q_1", "Q_5"])
    params = {"a": A, "Q_1": 1.0, "Q_5": 1.0}
    values = [A, 1.0, 1.0]
    x_r = cv.axis(f"$r/{UNIT}$", 0, 3)
    scale = {"kind": "log", "from": 1e-3, "to": 1e3}
    panels = [{"id": "axis", "name": "$K(r, 0)\\,Q_1Q_5$", "aspect": 2, "scale": scale,
               "ticks": cv.value_ticks(scale)},
              {"id": "plane", "name": "$K(r, \\pi/2)\\,Q_1Q_5$", "aspect": 2, "scale": scale,
               "ticks": cv.value_ticks(scale)}]
    cv.shape_checks(ck, f"{METRIC} line", [p["aspect"] for p in panels])
    height = cv.PLOT_W / 2
    on_axis, in_plane = cv.Held(Ks, {"\\theta": 0.0}), cv.Held(Ks, {"\\theta": math.pi / 2})
    curves = (cv.line_curves(ck, f"{METRIC} axis", "axis", "K", on_axis, "r", x_r, scale, height, params)
              + cv.line_curves(ck, f"{METRIC} plane", "plane", "K", in_plane, "r", x_r, scale, height, params))
    rs = np.linspace(0.0, 3.0, 301)
    ck(f"{METRIC} R vanishes for Q_1 = Q_5 on the axis and in the plane",
       all(abs(float(Rs.exact([r, th] + values))) < 1e-40 for r in rs[::30] for th in (0.0, math.pi / 2)))
    ck(f"{METRIC} K is finite and positive at every r drawn on the axis and in the plane",
       bool(np.all(np.isfinite(on_axis(rs, *values)) & (on_axis(rs, *values) > 0)))
       and bool(np.all(np.isfinite(in_plane(rs[1:], *values)) & (in_plane(rs[1:], *values) > 0))))
    naive = float(Kn.exact([1e-8, 1.0, 1.0]))
    ck(f"{METRIC} the naive geometry's K tends to 24/(Q_1Q_5) at r = 0", abs(naive - 24) < 1e-9, f"{naive}")
    at_centre = float(on_axis.exact([0.0] + values))
    on_ring = float(in_plane.exact([1e-9] + values))
    ck(f"{METRIC} both curves stay inside their panels",
       not any(cv.beyond(on_axis, x_r, scale, values)) and not any(cv.beyond(in_plane, x_r, scale, values)),
       f"{cv.beyond(on_axis, x_r, scale, values)} {cv.beyond(in_plane, x_r, scale, values)}")
    return [{
        "id": "directions", "label": "the axis and the plane $\\theta = \\pi/2$", "kind": "line", "x": x_r,
        "panels": panels, "curves": curves, "marks": [],
        "legend": [["line", "K", "$K$, the Kretschmann scalar"]],
        "caption": [
            "The Kretschmann scalar $K$ of the circular geometry against $r$ on the axis, $\\theta = 0$, and in the "
            "plane $\\theta = \\pi/2$, finite on both, "
            f"${cv.tex_number(at_centre)}/(Q_1Q_5)$ at the centre of the cap and ${cv.tex_number(on_ring)}/(Q_1Q_5)$ "
            "on the circle of the profile.",
            "The Ricci scalar vanishes for $Q_1 = Q_5$."],
        "settings": SETTINGS,
        "clip": "Logarithmic, $10^{-3}$ to $10^3$.",
    }]
