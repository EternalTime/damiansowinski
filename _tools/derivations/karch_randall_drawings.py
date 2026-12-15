"""The drawings of the Karch-Randall wall, in units of the radius L of anti-de Sitter space, at r_0 = L,
so that the wall's radius is l = L cosh 1 = 1.543 L below the critical tension and its horizons stand a
distance L from it above that tension.

On the plane of t and r, at rho = 0 in the global chart and at x_1 = x_2 = x_3 = 0 in the horospheric
and de Sitter charts, the metric is -a^2 c^2dt^2 + dr^2, so the rays keep ct -+ Z(r), with Z the
conformal distance int_0^r dr/a:

    below the critical tension  Z = sgn(r) l (gd(r_0/L) - gd((r_0 - |r|)/L)), gd(x) = arctan(sinh x),
                                finite as |r| grows, Z -> l (gd(r_0/L) + pi/2): a ray reaches the
                                boundary in a finite time;
    above it                    Z = sgn(r) L sinh(r_0/L) ln(tanh(r_0/2L)/tanh((r_0 - |r|)/2L)), which
                                grows without bound at the horizons |r| = r_0.

On the plane of t and w of the one-sided Poincare chart at z = L the metric is -c^2dt^2 + dw^2, and on
the plane of t and chi of the one-sided global chart along psi = 0 it is L^2(-cosh^2 chi c^2dt^2/l^2
+ d chi^2), whose rays keep ct -+ l gd(chi).

The slice t = 0 of the horospheric chart, x_1 = x_2 = 0, is embedded with x_3 rolled up with period
2 pi L, so that each circle has radius L a; across a circle the radius changes by -sgn(r) T a dr =
-sgn(r) sinh((r_0 - |r|)/L) dr/cosh(r_0/L), whose size reaches 1 where sinh((|r| - r_0)/L) = cosh(r_0/L),
so the surface is drawn out to |r| = r_0 + L arcsinh(cosh(r_0/L)) = 2.22 L. karch_randall.md beside this
file records each choice.
"""
import math

import numpy as np

METRIC = "karch_randall"
R0 = 1.0                                    # r_0 in units of L
ELL = math.cosh(R0)                         # the wall's radius, l = L cosh(r_0/L)
EDGE = ELL * (math.atan(math.sinh(R0)) + math.pi / 2)   # Z at the boundary, finite
REACH = R0 + math.asinh(math.cosh(R0))     # |r| out to which the slice embeds in flat space
WALL_W = math.sinh(R0)                      # the wall on the plane z = L of the Poincare chart
PARAMS = {"L": "1", "r_0": "1"}
FIXED_GLOBAL = {"rho": "0", "theta": "pi/2", "phi": "0"}
FIXED_FLAT = {"x_1": "0", "x_2": "0", "x_3": "0"}
FIXED_POINCARE = {"x_1": "0", "x_2": "0", "z": "1"}
FIXED_ONE_SIDE = {"psi": "0", "theta": "pi/2", "phi": "0"}
WALL = "the wall"


def gd(x):
    return np.arctan(np.sinh(x))


def Z(r):
    """The conformal distance from the wall below the critical tension, odd in r."""
    r = np.asarray(r, dtype=float)
    return np.sign(r) * ELL * (gd(R0) - gd(R0 - np.abs(r)))


def Z_ds(r):
    """The conformal distance from the wall above the critical tension, odd in r, infinite at |r| = r_0."""
    r = np.asarray(r, dtype=float)
    return np.sign(r) * math.sinh(R0) * np.log(math.tanh(R0 / 2) / np.tanh((R0 - np.abs(r)) / 2))


def Z_chi(chi):
    """ct along a ray of the one-sided global chart's plane psi = 0, from the centre."""
    return ELL * gd(np.asarray(chi, dtype=float))


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, "global", "tr", "$t$ and $r$", ("t", "r"), (-3, 3, -4, 4),
                   "$r/L$", "$ct/L$", PARAMS, FIXED_GLOBAL, families=nr.SIDEWAYS, cones=(6, 7),
                   lines=(("shell", "r", "0", WALL),)),
        nr.Diagram(METRIC, "horospheric", "tr", "$t$ and $r$", ("t", "r"), (-3, 3, -4, 4),
                   "$r/L$", "$ct/L$", PARAMS, FIXED_FLAT, families=nr.SIDEWAYS, cones=(6, 7),
                   lines=(("shell", "r", "0", WALL),)),
        nr.Diagram(METRIC, "de_sitter", "tr", "$t$ and $r$", ("t", "r"), (-1, 1, -1, 1),
                   "$r/L$", "$ct/L$", PARAMS, FIXED_FLAT, families=nr.SIDEWAYS, cones=(6, 7),
                   lines=(("shell", "r", "0", WALL),)),
        nr.Diagram(METRIC, "poincare_one_side", "tw", "$t$ and $w$", ("t", "w"), (-3, WALL_W, -2, 2),
                   "$w/L$", "$ct/L$", PARAMS, FIXED_POINCARE, families=nr.SIDEWAYS, cones=(5, 7)),
        nr.Diagram(METRIC, "global_one_side", "tchi", "$t$ and $\\chi$", ("t", "\\chi"), (0, R0, -1, 1),
                   "$\\chi$", "$ct/L$", PARAMS, FIXED_ONE_SIDE, families=nr.SIDEWAYS, cones=(4, 7)),
    ))
    nr.CAPTIONS[(METRIC, "global", "tr")] = [
        "The plane of $t$ and $r$ through the centre of the slices ($\\rho = 0$), each ray a null geodesic, with "
        "the wall at $r = 0$ and the least value of the warp factor at $r = \\pm r_0$ ($r_0 = L$); a ray reaches the "
        "boundary in a finite time."]
    nr.CAPTIONS[(METRIC, "horospheric", "tr")] = [
        "The plane of $t$ and $r$ ($x_1 = x_2 = x_3 = 0$), each ray a null geodesic, with the wall at $r = 0$ and "
        "the least value of the warp factor at $r = \\pm r_0$ ($r_0 = L$)."]
    nr.CAPTIONS[(METRIC, "de_sitter", "tr")] = [
        "The plane of $t$ and $r$ ($x_1 = x_2 = x_3 = 0$) above the critical tension, each ray a null geodesic, "
        "with the wall at $r = 0$ and the horizons at $r = \\pm r_0$ ($r_0 = L$), toward which the cones close."]
    nr.CAPTIONS[(METRIC, "poincare_one_side", "tw")] = [
        "The plane of $t$ and $w$ at $z = L$ ($x_1 = x_2 = 0$), every ray a null geodesic at 45°, with the wall "
        "at the right edge, $w = L\\sinh(r_0/L)$ ($r_0 = L$)."]
    nr.CAPTIONS[(METRIC, "global_one_side", "tchi")] = [
        "The plane of $t$ and $\\chi$ along $\\psi = 0$, each ray a null geodesic, from the centre of anti-de "
        "Sitter space at $\\chi = 0$ to the wall at $\\chi = r_0/L$ ($r_0 = L$)."]
    nr.CLOSED_FORMS[(METRIC, "global", "tr")] = (lambda t, r: t + Z(r), lambda t, r: t - Z(r), None)
    nr.CLOSED_FORMS[(METRIC, "horospheric", "tr")] = (lambda t, r: t + Z(r), lambda t, r: t - Z(r), None)
    nr.CLOSED_FORMS[(METRIC, "de_sitter", "tr")] = (lambda t, r: t + Z_ds(r), lambda t, r: t - Z_ds(r),
                                                    lambda t, r: np.abs(r) < 0.98)
    nr.CLOSED_FORMS[(METRIC, "poincare_one_side", "tw")] = (lambda t, w: t + w, lambda t, w: t - w, None)
    nr.CLOSED_FORMS[(METRIC, "global_one_side", "tchi")] = (lambda t, x: t + Z_chi(x), lambda t, x: t - Z_chi(x),
                                                            None)


def register_slices(sl):
    sl.FLAT[(METRIC, "horospheric", "tr")] = lambda: sl.one(METRIC, lambda m: sl.along(0.0, *m.reach("horospheric", "r")))
    sl.FLAT[(METRIC, "global", "tr")] = lambda: sl.one(METRIC, lambda m: sl.along(0.0, *m.reach("horospheric", "r")))
    # On the one-sided Poincare chart's plane z = L the moment is the whole line t = 0, w = L sinh((r_0 - r)/L)
    # for r >= 0, drawn from the box's edge to the wall; on the one-sided global chart's line psi = 0 it is
    # chi = (r_0 - r)/L for 0 <= r <= r_0, the whole width of that box.
    sl.FLAT[(METRIC, "poincare_one_side", "tw")] = lambda: sl.one(METRIC, lambda m: sl.along(0.0, -3.0, WALL_W))
    sl.FLAT[(METRIC, "global_one_side", "tchi")] = lambda: sl.one(METRIC, lambda m: sl.along(0.0, 0.0, R0))
    sl.FLAT_METRICS.add(METRIC)
    sl.HIDDEN[(METRIC, "de_sitter", "tr")] = "another spacetime than the one embedded, the wall above the critical tension"


# ---------------------------------------------------------------- embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    eb.CAPTIONS[(METRIC, "horospheric")] = [
        "The surface of $r$ and $x_3$ at $t = 0$ ($x_1 = x_2 = 0$), each circle of radius $La$, narrowing from the wall at "
        "$r = 0$ to $r = \\pm r_0$ ($r_0 = L$) and widening beyond, drawn out to $|r| = 2.22L$."]


def embedding(eb, ck, src):
    """The slice t = 0 of the horospheric chart drawn, x_1 = x_2 = 0, with x_3 rolled up with period 2 pi L,
    so that each circle has radius a. The slice lies in flat space out to |r| = r_0 + arcsinh(cosh r_0),
    where the radius changes as fast as r, and stops there on each side. The two sides meet on the wall at
    r = 0, where the slope of the profile changes sign, and each narrows to radius 1/cosh(r_0) at |r| = r_0."""
    name = "karch randall"
    fixed_at = {"t": 0, "x_1": 0, "x_2": 0}
    sl = eb.Slice(src, METRIC, "horospheric", "r", "x_3", fixed_at, {"L": "1", "r_0": "1"})
    size = 2.5
    stop = "$|r| = 2.22L$, where the radius of a circle grows as fast as $|r|$"
    near = eb.Piece("near", "sheet", sl, -REACH, 0.0, 0.0, 1,
                    (("stops", stop), ("crease", "the wall at $r = 0$, where the two sides meet")),
                    [(-R0, "r", None), (0.0, "surface", None)], size)
    near.z = near.z - float(near.z[-1])
    far = eb.Piece("far", "sheet2", sl, 0.0, REACH, 0.0, 1,
                   (("crease", "the wall at $r = 0$"), ("stops", stop)),
                   [(R0, "r2", None)], size)
    ck.add(f"{name}, the two sides meet at the wall: one point",
           float(np.max(np.abs(np.array(near.at(0.0)) - far.at(0.0)))), eb.JOIN)
    for piece in (near, far):
        ck.isometry(f"{name}, {piece.id}", piece)
        ck.radius(f"{name}, {piece.id}: rho = a", piece, lambda r: np.cosh(R0 - np.abs(r)) / math.cosh(R0), size)
    surface = eb.Surface([near, far])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(0.0), "$r = 0$")
    fig.legend("fill", "cover", "the side $r < 0$")
    fig.legend("line", "surface", "the wall")
    fig.legend("line", "r", "$r = -r_0$")
    fig.legend("line", "r2", "$r = r_0$")
    fig.legend("line", "meridian", "$x_3$ constant")
    return [eb.view("horospheric", "Anti-de Sitter Slices", "$L$", [surface], fig.done(),
                    settings="$r_0 = L$, $x_3$ rolled up with period $2\\pi L$.")]


# ---------------------------------------------------------------- conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal(cf, ck, src)
    cf.CAPTIONS[(METRIC, "global")] = [
        "The plane of $t$ and $r$ at $\\rho = 0$, a strip from $i^-$ to $i^+$ with the wall down its middle and, on "
        "each edge, the half of the boundary of anti-de Sitter space that side keeps ($r_0 = L$)."]


def _strip(cf, lo, hi, S):
    """The polygon in X and T between the lines of constant x = lo and x = hi under Minkowski's maps."""
    right = np.array(cf.xt(*cf.mink_pq(S, np.full_like(S, hi)))).T
    left = np.array(cf.xt(*cf.mink_pq(S, np.full_like(S, lo)))).T
    return [list(map(float, P)) for P in right] + [list(map(float, P)) for P in left[::-1]]


def conformal(cf, ck, src):
    """One view, in units of L, by Minkowski's maps p, q = arctan(T -+ X) of the pair (ct, Z(r)) in which
    the plane of t and r at rho = 0 of the global chart is conformally flat: the metric on it is
    a^2(-c^2dt^2 + dZ^2), and Z is finite at the boundary, so the drawing is the strip |Z| < Z_edge from
    i^- to i^+, its edges the boundary and its axis the wall. The map is checked against the published
    metric on both sides of the wall, and the Kretschmann scalar to stay at 40/L^4 everywhere."""
    PI = cf.PI
    gl = cf.Plane(src, METRIC, "global", ("t", "r"), FIXED_GLOBAL, PARAMS)

    def mapping(t, r):
        return cf.mink_pq(t, Z(r))

    future = lambda t, x: (1, 0)  # noqa: E731
    name = "karch randall"
    for side, sign in (("r < 0", -1), ("r > 0", 1)):
        ck.chart(f"{name}, global, {side}", gl, mapping, ck.uniform(-4, 4), sign * ck.uniform(0.001, 6.0), future)
    ck.limit(f"{name}: the conformal distance to the boundary is l(gd(r_0/L) + pi/2)", float(Z(60.0)), EDGE, 1e-12)
    times = ck.uniform(-3, 3, 40)
    for r in (-5.0, -1e-6, 1e-6, 0.5, 5.0):
        K = gl.kretschmann(times, np.full(40, r))
        ck.limit(f"{name}: K = 40/L^4 at r = {r:g}", float(np.max(np.abs(np.asarray(K, dtype=float) - 40.0))), 0.0, 1e-9)

    S = cf.spread(-np.inf, np.inf, 600, 10)
    v = cf.View("global", "Global Anti-de Sitter Slices", [-2.8, 2.8, -PI - 0.25, PI + 0.25], "global")
    strip = _strip(cf, -EDGE, EDGE, S)
    v.fill("region", strip)
    v.fill("cover", strip)
    cf.grid(v, "r", lambda c, s: mapping(s, c), (-R0, R0), S)
    for t0 in (-2, -1, 0, 1, 2):
        span = np.linspace(-60.0, 60.0, 2401)
        v.curve("t", *mapping(np.full_like(span, t0), span))
    for x in (-EDGE, EDGE):
        v.curve("boundary", *cf.mink_pq(S, np.full_like(S, x)))
    v.curve("surface", *mapping(S, np.zeros_like(S)))
    for point, text, anchor, dy in (((0, PI), "$i^+$", "b", -6), ((0, -PI), "$i^-$", "t", 6)):
        v.layers.append({"kind": "point", "class": "infinity", "at": [round(point[0], 4), round(point[1], 4)]})
        v.label_xt(point, text, anchor, dy=dy)
    v.legend("cover", "the two sides of the wall")
    v.legend("boundary", "the boundary")
    v.legend("surface", "the wall")
    v.legend("r", "$r = \\pm r_0$")
    v.legend("t", "$ct$ constant")
    v.set(settings="$r_0 = L$.")

    moment, = cf.slices.moments(METRIC, "horospheric")
    lo, hi = moment.reach("horospheric", "r")
    r = np.linspace(lo, hi, 601)
    v.slice(moment, [mapping(np.zeros_like(r), r)])
    return [v]


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def curvature(cv, ck, src):
    """K across the wall from the stored scalars of the horospheric chart and of the de Sitter chart at
    r_0 = L, both 40/L^4 off the wall, the curvature of anti-de Sitter space of radius L on each side.
    The Ricci scalar holds the delta on the wall, which no sampled curve can draw, so it has no panel."""
    Kh = cv.Published(src, METRIC, "horospheric", "kretschmann", ["r"], ["L", "r_0"])
    Kd = cv.Published(src, METRIC, "de_sitter", "kretschmann", ["r"], ["L", "r_0"])
    x_axis = cv.axis("$r/L$", -3.0, 3.0)
    K_scale = {"kind": "linear", "from": 0.0, "to": 50.0}
    panels = [{"id": "K", "name": "$KL^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)}]
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    height = cv.PLOT_W / 2
    curves = (cv.line_curves(ck, METRIC, "K", "K", Kh, "r", x_axis, K_scale, height, {"L": 1.0, "r_0": R0})
              + cv.line_curves(ck, METRIC, "K", "reference", Kd, "r", cv.axis("$r/L$", -0.95, 0.95), K_scale, height,
                               {"L": 1.0, "r_0": R0}))
    rs = np.linspace(-3.0, 3.0, cv.SAMPLES)
    name = "karch randall"
    ck(f"{name}: K = 40/L^4 at every sample below the critical tension", bool(np.allclose(Kh(rs, 1.0, R0), 40.0, rtol=1e-12)))
    ds = np.linspace(-0.95, 0.95, cv.SAMPLES)
    ck(f"{name}: K = 40/L^4 at every sample above it", bool(np.allclose(Kd(ds, 1.0, R0), 40.0, rtol=1e-12)))
    legend = [["line", "K", "below the critical tension"], ["line", "reference", "above it, out to the horizons"]]
    return [{
        "id": "across", "label": "Across the Wall", "kind": "line", "system": "horospheric", "x": x_axis,
        "panels": panels, "curves": curves, "marks": [], "legend": legend,
        "caption": ["The Kretschmann scalar $K$ across the wall at $r = 0$, $40/L^4$ on both sides below the "
                    "critical tension and above it, out to the horizons at $r = \\pm r_0$ ($r_0 = L$)."],
        "settings": "$|r| \\le 3L$.",
        "clip": "Linear scale.",
    }]
