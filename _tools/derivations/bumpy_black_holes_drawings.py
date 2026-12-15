"""The drawings of the bumpy black holes, Collins and Hughes's hole with a point mass at each pole at
m = 1, mu = m/10 and b = 5m/2, and Glampedakis and Babak's quasi-Kerr metric at m = 1, a = 3m/10 and
epsilon = 1/10.

Collins and Hughes's chart. The equatorial plane theta = pi/2 is fixed by theta -> pi - theta, which
exchanges the two points, and phi = 0 by phi -> -phi, so the plane of t and r there is totally geodesic.
On it D_1 = D_2 = D = sqrt(r^2 - 2mr + b^2), at least b at the horizon, and the plane's metric is
-e^(-2 mu/D)(1 - 2m/r) dt^2 + e^(2 mu ((1 + kappa (r - m))/D - kappa)) dr^2/(1 - 2m/r). The axis theta = 0
is the fixed set of the rotations in phi; on it D_1 = |r - m - b| and D_2 = r - m + b, so beside the point
mass at r = b + m, g_tt vanishes as e^(-mu/D_1) and g_rr grows as e^(mu/D_1), and the light cones narrow
to zero width there from either side. The axis between the horizon and the point is the strut, where
Collins and Hughes's gamma_1 is 2 mu m/(m^2 - b^2).

The slice t = 0 of the equatorial plane is embedded with phi round its circles: the circle at r has the
radius rho = r e^(mu/D), 2m e^(mu/b) at the throat r = 2m, and the slice runs through the throat into a
second exterior, the mirror image of the first, as Flamm's paraboloid does.

The quasi-Kerr chart. The axis theta = 0 is the fixed set of the rotations in phi, so the plane of t and r
there is totally geodesic and g_t phi vanishes on it. On the equator g_t phi is not zero, and the rays of zero
angular momentum would be lifted off the plane and checked against the published Christoffel symbols,
which keep terms through second order: at these values they miss by 1.4e-3, the third order terms in
epsilon a and a^3 the chart leaves out, so the equator is not drawn. On the axis g_rr changes sign at
r = 2.127m, and between there and the curvature singularity at r = 2m both t and r are timelike; on the
equator h_tt = g_tt - g_t phi^2/g_phi phi changes sign at r = 2.0275m. The view and the equatorial slice
start at r = 5m/2, where |epsilon F_1| is 0.057 and |epsilon F_2| 0.035.

The curvature figure draws the stored Kretschmann scalar of each chart along a line: Collins and Hughes's
on the axis, through the point mass, and the quasi-Kerr metric's on the equator, toward r = 2m, where the
term in epsilon grows as ln(r/(r - 2m)). The conformal diagram is not drawn: each metric solves the vacuum
equations only to an order in its small parameter, and no source gives the causal structure of either
beyond its chart. bumpy_black_holes.md records each choice.
"""
import math

import numpy as np

METRIC = "bumpy_black_holes"
CH_PARAMS = {"m": 1, "mu": "1/10", "b": "5/2"}
QK_PARAMS = {"m": 1, "a": "3/10", "epsilon": "1/10"}
CH_VALUES = {"m": 1.0, "mu": 0.1, "b": 2.5}
QK_VALUES = {"m": 1.0, "a": 0.3, "epsilon": 0.1}
CH_INPUT = "The hole with $m = 1$, $\\mu = m/10$, and $b = 5m/2$."
QK_INPUT = "The metric with $m = 1$, $a = 3m/10$, and $\\epsilon = 1/10$."
CH_SETTINGS = "$\\mu = m/10$, $b = 5m/2$, and $m = 1$."
QK_SETTINGS = "$a = 3m/10$, $\\epsilon = 1/10$, and $m = 1$."
CH_TOP = 8.0                        # the equatorial plane and its slice reach r = 8m
QK_INNER, QK_OUTER = 2.5, 8.5       # the quasi-Kerr plane and its slice, r from 5m/2 to 17m/2


# ---------------------------------------------------------------- the light cone diagrams

def register_null(nr):
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "point_masses", "equator", "The equatorial plane", ("t", "r"), (2, CH_TOP, -3, 3),
                   "$r/m$", "$ct/m$", CH_PARAMS, {"theta": "pi/2", "phi": "0"}, input=CH_INPUT),
        nr.Diagram(METRIC, "point_masses", "axis", "The axis", ("t", "r"), (2, 5, -1.5, 1.5),
                   "$r/m$", "$ct/m$", CH_PARAMS, {"theta": "0", "phi": "0"}, input=CH_INPUT),
        nr.Diagram(METRIC, "quasi_kerr", "axis", "The axis", ("t", "r"), (QK_INNER, QK_OUTER, -3, 3),
                   "$r/m$", "$ct/m$", QK_PARAMS, {"theta": "0", "phi": "0"}, input=QK_INPUT),
    ])
    nr.CAPTIONS[(METRIC, "point_masses", "equator")] = [
        "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$) outside the horizon $r = 2m$, equidistant "
        "from the two point masses on the axis at $r = b + m$."]
    nr.CAPTIONS[(METRIC, "point_masses", "axis")] = [
        "The plane of $t$ and $r$ on the axis ($\\theta = 0$) from the horizon $r = 2m$ past the point mass at "
        "$r = b + m$, with a strut between them. The light cones narrow to a line at the point mass from either "
        "side."]
    nr.CAPTIONS[(METRIC, "quasi_kerr", "axis")] = [
        "The plane of $t$ and $r$ on the axis ($\\theta = 0$, where the angular factor $1 - 3\\cos^2\\theta$ of "
        "the departure from Kerr's metric is $-2$), from $r = 5m/2$, outside the curvature singularity at "
        "$r = 2m$."]


def register_slices(sl):
    sl.FLAT[(METRIC, "point_masses", "equator")] = lambda: sl.one(
        METRIC, lambda m: sl.along(0.0, *m.reach("point_masses", "r")), view_id="points")
    # Neither equatorial slice meets the axis.
    sl.FLAT[(METRIC, "point_masses", "axis")] = lambda: []
    sl.FLAT[(METRIC, "quasi_kerr", "axis")] = lambda: []
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    eb.CAPTIONS[(METRIC, "points")] = [
        "The equatorial slice ($t = 0$, $\\theta = \\pi/2$), a surface of revolution in flat space through the "
        "throat $r = 2m$ into a second exterior."]
    eb.CAPTIONS[(METRIC, "spin")] = [
        "The equatorial slice ($t = 0$, $\\theta = \\pi/2$, $5m/2 \\le r \\le 17m/2$), a surface of revolution "
        "in flat space."]


def embedding(eb, ck, src):
    return [points(eb, ck, src), spin(eb, ck, src)]


def points(eb, ck, src):
    """The equatorial slice of Collins and Hughes's hole at t = 0, from the throat r = 2m to r = 8m on
    either side, with a circle at r = 3m, 4m, 6m and 8m on each sheet."""
    name = "bumpy black holes, point masses"
    m, mu, b = CH_VALUES["m"], CH_VALUES["mu"], CH_VALUES["b"]
    sl = eb.Slice(src, METRIC, "point_masses", "r", "\\phi", {"t": 0, **eb.EQUATOR}, CH_PARAMS)
    rh = sl.horizons()[0]
    ck.add(f"{name}: the horizon on the equator is at r = 2m", abs(rh - 2.0), 1e-12)

    def radius(r):
        return r * np.exp(mu / np.sqrt(r * r - 2 * m * r + b * b))
    throat = 2 * m * math.exp(mu / b)
    size = 2 * float(sl.rho_at(CH_TOP))
    rings = (3.0, 4.0, 6.0, CH_TOP)
    edge = "the surface runs on outward"
    near = eb.Piece("exterior", "sheet", sl, rh, CH_TOP, 0.0, 1,
                    (("throat", "the throat $r = 2m$, the equator of the horizon"), ("edge", edge)),
                    [(rh, "horizon", "$r = 2m$")] + [(r, "r", None) for r in rings], size)
    far = eb.Piece("other_exterior", "sheet2", sl, rh, CH_TOP, 0.0, -1,
                   (("throat", "the throat $r = 2m$"), ("edge", edge)), [(r, "r2", None) for r in rings], size)
    for piece in (near, far):
        ck.isometry(f"{name}, {piece.id} in flat space", piece)
        ck.radius(f"{name}, {piece.id}, rho = r e^(mu/D)", piece, radius, size)
    ck.join(f"{name}, the two sheets at the throat", near, rh, far, rh)
    ck.add(f"{name}: the throat has radius 2m e^(mu/b)", abs(near.at(rh)[0] - throat), 1e-6)
    surface = eb.Surface([near, far])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(rh), "$r = 2m$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *near.at(CH_TOP), "$8\\,m$")
    fig.legend("fill", "cover", "the exterior $r > 2m$ that $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, at $3$, $4$, $6$, and $8\\,m$")
    fig.legend("line", "r2", "the same radii on the other exterior")
    fig.legend("line", "horizon", f"the throat $r = 2m$, of radius ${throat:.3f}\\,m$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    return eb.view("points", "Point masses at the poles", "$m$", [surface], fig.done(), settings=CH_SETTINGS)


def spin(eb, ck, src):
    """The equatorial slice of the quasi-Kerr metric at t = 0 from r = 5m/2 to 17m/2, one sheet, with a
    circle at every second r from 7m/2."""
    name = "bumpy black holes, quasi-Kerr"
    sl = eb.Slice(src, METRIC, "quasi_kerr", "r", "\\phi", {"t": 0, **eb.EQUATOR}, QK_PARAMS)
    size = 2 * float(sl.rho_at(QK_OUTER))
    sheet = eb.Piece("equator", "sheet", sl, QK_INNER, QK_OUTER, 0.0, 1,
                     (("edge", "$r = 5m/2$"), ("edge", "$r = 17m/2$")),
                     [(r, "r", None) for r in (3.5, 5.5, 7.5, QK_OUTER)], size)
    ck.isometry(f"{name}, the equatorial slice", sheet)
    surface = eb.Surface([sheet])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *sheet.at(QK_OUTER), "$17m/2$")
    fig.legend("fill", "cover", "the equatorial slice")
    fig.legend("line", "r", "$r = 7m/2$, $11m/2$, $15m/2$, and $17m/2$")
    fig.legend("line", "meridian", "$\\phi$ constant")
    return eb.view("spin", "Quasi-Kerr", "$m$", [surface], fig.done(), settings=QK_SETTINGS)


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    # Each metric solves the vacuum equations only to an order in its small parameter, Collins and
    # Hughes's with Curzon's singularities at the two points and Glampedakis and Babak's with a curvature
    # singularity at r = 2m, and no source gives the causal structure of either beyond its chart.
    cf.NOT_DRAWN.add(METRIC)


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def power(value):
    """A power of ten as the live clips write it: 1, 10, or 10^{n}."""
    n = round(math.log10(value))
    return {0: "1", 1: "10"}.get(n, f"10^{{{n}}}")


def curvature(cv, ck, src):
    """The stored Kretschmann scalar of each chart along one line: Collins and Hughes's on the axis from
    the horizon through the point mass at r = 7m/2 to r = 8m, and the quasi-Kerr metric's on the equator
    from the singularity at r = 2m to r = 10m."""
    views = []

    published = cv.Published(src, METRIC, "point_masses", "kretschmann", ["r", "theta"], list(CH_VALUES))
    axis = cv.Held(published, {"theta": 0})
    x_axis = cv.axis("$r/m$", 2, 8)
    xs = np.linspace(2, 8, cv.SAMPLES)
    samples = axis(xs, *CH_VALUES.values())
    finite = np.isfinite(samples)
    ck(f"{METRIC} axis scalar is positive wherever it is finite on the drawn interval", np.all(samples[finite] > 0))
    ck(f"{METRIC} axis scalar grows without bound beside the point mass at r = 7m/2",
       float(axis(np.array([3.5 - 1e-3]), *CH_VALUES.values())[0]) > 1e6
       and float(axis(np.array([3.5 + 1e-3]), *CH_VALUES.values())[0]) > 1e6)
    scale = {"kind": "log", "from": 1e-4, "to": 1e2}
    panel = {"id": "K", "name": "$K m^4$", "aspect": 1.5, "scale": scale, "ticks": cv.value_ticks(scale)}
    cv.shape_checks(ck, METRIC, [panel["aspect"]])
    curves = cv.line_curves(ck, f"{METRIC} axis", "K", "K", axis, "r", x_axis, scale, cv.PLOT_W / panel["aspect"],
                            CH_VALUES)
    views.append({"id": "axis", "label": "Point masses, the axis", "kind": "line", "x": x_axis,
                  "panels": [panel], "curves": curves, "marks": [], "legend": [["line", "K", "$K$"]],
                  "caption": ["The Kretschmann scalar $K$ to first order in $\\mu$ on the axis ($\\theta = 0$), "
                              "from the horizon $r = 2m$ through the point mass at $r = b + m$, where it grows "
                              "without bound."],
                  "settings": CH_SETTINGS,
                  "clip": f"Logarithmic, ${power(scale['from'])}$ to ${power(scale['to'])}$."})

    published = cv.Published(src, METRIC, "quasi_kerr", "kretschmann", ["r", "theta"], list(QK_VALUES))
    equator = cv.Held(published, {"theta": math.pi / 2})
    x_axis = cv.axis("$r/m$", 2, 10)
    xs = np.linspace(2, 10, cv.SAMPLES)
    samples = equator(xs, *QK_VALUES.values())
    finite = np.isfinite(samples)
    ck(f"{METRIC} equatorial scalar is finite and positive on the drawn interval outside r = 2m",
       np.all(finite[1:]) and np.all(samples[1:] > 0))
    ck(f"{METRIC} equatorial scalar falls along the whole drawn interval", np.all(np.diff(samples[1:]) < 0))
    ck(f"{METRIC} equatorial scalar grows without bound toward r = 2m",
       float(equator(np.array([2 + 1e-12]), *QK_VALUES.values())[0])
       > float(equator(np.array([2 + 1e-6]), *QK_VALUES.values())[0])
       > float(equator(np.array([2 + 1e-3]), *QK_VALUES.values())[0]))
    lower = 10.0 ** math.floor(math.log10(float(np.min(samples[1:]))))
    upper = 10.0 ** math.ceil(math.log10(float(np.max(samples[1:]))))
    scale = {"kind": "log", "from": lower, "to": upper}
    panel = {"id": "K", "name": "$K m^4$", "aspect": 1.5, "scale": scale, "ticks": cv.value_ticks(scale)}
    cv.shape_checks(ck, METRIC, [panel["aspect"]])
    curves = cv.line_curves(ck, f"{METRIC} equator", "K", "K", equator, "r", x_axis, scale,
                            cv.PLOT_W / panel["aspect"], QK_VALUES)
    views.append({"id": "equator", "label": "Quasi-Kerr, the equator", "kind": "line", "x": x_axis,
                  "panels": [panel], "curves": curves, "marks": [], "legend": [["line", "K", "$K$"]],
                  "caption": ["The Kretschmann scalar $K$ through second order on the equator "
                              "($\\theta = \\pi/2$), growing without bound toward the curvature singularity at "
                              "$r = 2m$."],
                  "settings": QK_SETTINGS,
                  "clip": f"Logarithmic, ${power(lower)}$ to ${power(upper)}$."})
    return views
