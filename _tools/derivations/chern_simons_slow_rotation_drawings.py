"""The drawings of the slowly rotating black hole of dynamical Chern-Simons gravity at m = 1, a = 3m/10 and
xi = m^4/5, in both charts.

The first chart, Yunes and Pretorius's metric to first order in a. On the axis theta = 0, the fixed set of the
rotations in phi, g_t phi vanishes and the plane of t and r is totally geodesic, with Schwarzschild's metric
-(1 - 2m/r) dt^2 + dr^2/(1 - 2m/r) on it; the plane is drawn outside the horizon r = 2m, where t is a time. Off the
axis g_t phi turns every light ray in phi, and the rays of no angular momentum, lifted into the spacetime, would be
checked against Christoffel symbols cut at first order in a, which they miss at second order, so the equator is not
drawn. The slice t = 0 of the equatorial plane has the metric dr^2/(1 - 2m/r) + r^2 dphi^2, Schwarzschild's,
since g_t phi does not enter a slice of constant t; it is embedded from the horizon r = 2m to r = 8m on one sheet,
checked against z = sqrt(8m(r - 2m)).

The second chart, Yagi, Yunes and Tanaka's metric through second order in a and first in xi. The axis is again
totally geodesic, and its plane of t and r has their corrections to g_tt and g_rr, which in g_rr diverge at
r = 2m as the expansion in a does; the plane and the equatorial slice t = 0 are drawn from r = 5m/2, where the
correction to g_rr is a part in 50 of Kerr's, to 17m/2.

The conformal diagram is not drawn: each metric solves the field equations only to an order in a and in xi, and
no source gives the causal structure of either beyond its chart. The curvature figure draws the stored
Kretschmann scalar of the second chart on the axis and on the equator; the first chart's is 48m^2/r^6,
Schwarzschild's, with no term of first order in a. chern_simons_slow_rotation.md records each choice.
"""
import math

import numpy as np

METRIC = "chern_simons_slow_rotation"
PARAMS = {"m": 1, "a": "3/10", "xi": "1/5"}
VALUES = {"m": 1.0, "a": 0.3, "xi": 0.2}
INPUT = "The black hole with $m = 1$, $a = 3m/10$, and $\\xi = m^4/5$."
SETTINGS = "$a = 3m/10$, $\\xi = m^4/5$, and $m = 1$."
TOP = 8.0                       # the first chart's plane and slice reach r = 8m
INNER, OUTER = 2.5, 8.5         # the second chart's plane and slice, r from 5m/2 to 17m/2


# ---------------------------------------------------------------- the light cone diagrams

def register_null(nr):
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "slow_rotation", "axis", "The axis", ("t", "r"), (2, TOP, -3, 3),
                   "$r/m$", "$ct/m$", PARAMS, {"theta": "0", "phi": "0"}, input=INPUT),
        nr.Diagram(METRIC, "second_order", "axis", "The axis", ("t", "r"), (INNER, OUTER, -3, 3),
                   "$r/m$", "$ct/m$", PARAMS, {"theta": "0", "phi": "0"}, input=INPUT),
    ])
    nr.CAPTIONS[(METRIC, "slow_rotation", "axis")] = [
        "The plane of $t$ and $r$ on the axis ($\\theta = 0$, $\\phi = 0$) outside the horizon $r = 2m$, where "
        "$g_{t\\phi}$ vanishes and the light cones are those of Schwarzschild's black hole of the same mass."]
    nr.CAPTIONS[(METRIC, "second_order", "axis")] = [
        "The plane of $t$ and $r$ on the axis ($\\theta = 0$, $\\phi = 0$) from $r = 5m/2$, with light cones wider "
        "than those of Schwarzschild's black hole of the same mass at each $r$, by 5.7 percent at $r = 5m/2$ and "
        "under 0.1 percent at $r = 17m/2$."]


def register_slices(sl):
    # Neither equatorial slice meets the axis of either chart.
    sl.FLAT[(METRIC, "slow_rotation", "axis")] = lambda: []
    sl.FLAT[(METRIC, "second_order", "axis")] = lambda: []
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    eb.CAPTIONS[(METRIC, "slow")] = [
        "The equatorial slice ($t = 0$, $\\theta = \\pi/2$) from the horizon $r = 2m$, a surface of revolution in "
        "flat space, the slice of Schwarzschild's black hole of the same mass."]
    eb.CAPTIONS[(METRIC, "second")] = [
        "The equatorial slice ($t = 0$, $\\theta = \\pi/2$) outside $r = 5m/2$, where the expansion holds, through "
        "second order in $a$ and first order in $\\xi$, a surface of revolution in flat space."]


def embedding(eb, ck, src):
    return [slow(eb, ck, src), second(eb, ck, src)]


def slow(eb, ck, src):
    """The equatorial slice of the first chart at t = 0, from the horizon r = 2m to r = 8m, with a circle at
    r = 3m, 4m, 6m and 8m; z = sqrt(8m(r - 2m)), as for Schwarzschild's black hole of the same mass."""
    name = "chern_simons_slow_rotation, first order"
    m = VALUES["m"]
    sl = eb.Slice(src, METRIC, "slow_rotation", "r", "\\phi", {"t": 0, **eb.EQUATOR}, PARAMS)
    rh = sl.horizons()[0]
    ck.add(f"{name}: the horizon on the equator is at r = 2m", abs(rh - 2.0), 1e-12)
    size = 2 * float(sl.rho_at(TOP))
    rings = (3.0, 4.0, 6.0, TOP)
    piece = eb.Piece("exterior", "sheet", sl, rh, TOP, 0.0, 1,
                     (("edge", "the horizon $r = 2m$"), ("edge", "the surface runs on outward")),
                     [(rh, "horizon", "$r = 2m$")] + [(r, "r", None) for r in rings], size)
    ck.isometry(f"{name}, the equatorial slice in flat space", piece)
    worst = float(np.max(np.abs(piece.z - np.sqrt(8 * m * (piece.x - 2 * m)))))
    ck.add(f"{name}: z = sqrt(8m(r - 2m)), Schwarzschild's slice of the same mass", worst, 1e-6 * size)
    surface = eb.Surface([piece])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *piece.at(rh), "$r = 2m$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *piece.at(TOP), "$8\\,m$")
    fig.legend("fill", "cover", "the exterior $r > 2m$")
    fig.legend("line", "r", "$r$ constant, at $3$, $4$, $6$, and $8\\,m$")
    fig.legend("line", "horizon", "the horizon $r = 2m$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    return eb.view("slow", "First order in the spin", "$m$", [surface], fig.done(), settings=SETTINGS)


def second(eb, ck, src):
    """The equatorial slice of the second chart at t = 0 from r = 5m/2 to 17m/2, one sheet, with a circle at
    every second r from 7m/2."""
    name = "chern_simons_slow_rotation, second order"
    sl = eb.Slice(src, METRIC, "second_order", "r", "\\phi", {"t": 0, **eb.EQUATOR}, PARAMS)
    size = 2 * float(sl.rho_at(OUTER))
    sheet = eb.Piece("equator", "sheet", sl, INNER, OUTER, 0.0, 1,
                     (("edge", "$r = 5m/2$"), ("edge", "$r = 17m/2$")),
                     [(r, "r", None) for r in (3.5, 5.5, 7.5, OUTER)], size)
    ck.isometry(f"{name}, the equatorial slice", sheet)
    surface = eb.Surface([sheet])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *sheet.at(OUTER), "$17m/2$")
    fig.legend("fill", "cover", "the equatorial slice")
    fig.legend("line", "r", "$r = 7m/2$, $11m/2$, $15m/2$, and $17m/2$")
    fig.legend("line", "meridian", "$\\phi$ constant")
    return eb.view("second", "Second order in the spin", "$m$", [surface], fig.done(), settings=SETTINGS)


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    # Each metric solves the field equations only to an order in a and in xi, and no source gives the causal
    # structure of either beyond its chart.
    cf.NOT_DRAWN.add(METRIC)


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def power(value):
    """A power of ten as the live clips write it: 1, 10, or 10^{n}."""
    n = round(math.log10(value))
    return {0: "1", 1: "10"}.get(n, f"10^{{{n}}}")


PEAK = 2.24304987934        # r/m of the greatest Ricci scalar on the axis, a root of its derivative


def scalar_gradient(r, theta, m, a, xi):
    """(xi/2)(nabla theta^)^2 on Schwarzschild's metric, theta^ the scalar of the first chart's convention with
    alpha/beta = 1: the Ricci scalar the field equations give through the fifth order, since the C-tensor has no
    trace, R = beta (nabla theta)^2/(2 kappa) = (xi/2)(nabla theta^)^2."""
    import sympy as sp
    hat = sp.Rational(5, 8) * a * sp.cos(theta) / (m * r ** 2) * (1 + 2 * m / r + sp.Rational(18, 5) * m ** 2 / r ** 2)
    return xi / 2 * ((1 - 2 * m / r) * sp.diff(hat, r) ** 2 + sp.diff(hat, theta) ** 2 / r ** 2)


def curvature(cv, ck, src):
    """The stored Kretschmann and Ricci scalars of the second chart against r from r = 2m to 8m, on the axis and on
    the equator. The Ricci scalar is the scalar field's alone, beta (nabla theta)^2/(2 kappa), checked against that
    form in sixty digits; on the axis it vanishes at r = 2m, where g^rr does and the gradient along theta does, and
    is greatest at r = 2.243m whatever a and xi are; on the equator it falls outward. Both scalars are positive on
    the drawn interval and K falls outward on both lines. The first chart's K is 48m^2/r^6, Schwarzschild's, and
    its R vanishes, so it draws nothing a reader does not see in the formula."""
    import sympy as sp
    names = list(VALUES)
    values = list(VALUES.values())
    K = cv.Published(src, METRIC, "second_order", "kretschmann", ["r", "theta"], names)
    R = cv.Published(src, METRIC, "second_order", "ricci_scalar", ["r", "theta"], names)
    r_, th_, m_, a_, xi_ = sp.symbols("r theta m a xi", positive=True)
    closed = scalar_gradient(r_, th_, m_, a_, xi_)
    rng = np.random.default_rng(2012)
    worst = 0.0
    for r0, t0, a0, x0 in zip(rng.uniform(2.05, 12, 12), rng.uniform(0.05, 3.1, 12), rng.uniform(0.05, 0.4, 12),
                              rng.uniform(0.05, 1, 12)):
        exact = {r_: sp.Float(r0, 70), th_: sp.Float(t0, 70), m_: 1, a_: sp.Float(a0, 70), xi_: sp.Float(x0, 70)}
        want = sp.N(closed.subs(exact), 60)
        worst = max(worst, abs(float(R.exact([r0, t0, 1.0, a0, x0]) / want) - 1))
    ck(f"{METRIC} R = beta (nabla theta)^2/(2 kappa) = (xi/2)(nabla theta^)^2", worst < 1e-40, f"worst {worst:.1e}")
    views = []
    x_axis = cv.axis("$r/m$", 2, 8)
    within = (2.0005, 8.0)
    K_scale = {"kind": "log", "from": 1e-4, "to": 1.0}
    R_scale = {"kind": "log", "from": 1e-8, "to": 1e-3}
    panels = [{"id": "K", "name": "$K\\,m^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
              {"id": "R", "name": "$R\\,m^2$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    rs = np.linspace(*within, cv.SAMPLES)
    clips = (f"Logarithmic, ${power(K_scale['from'])}$ to ${power(K_scale['to'])}$.",
             f"Logarithmic, ${power(R_scale['from'])}$ to ${power(R_scale['to'])}$.")
    for vid, label, angle, where, ricci in (
            ("axis", "The axis", 0.0, "on the axis ($\\theta = 0$)", "zero at $r = 2m$ and greatest at $r = 2.243m$."),
            ("equator", "The equator", math.pi / 2, "on the equator ($\\theta = \\pi/2$)", "falling outward from $r = 2m$.")):
        Kl, Rl = cv.Held(K, {"theta": angle}), cv.Held(R, {"theta": angle})
        ks, rv = Kl(rs, *values), Rl(rs, *values)
        ck(f"{METRIC} {vid}: K and R are positive on the drawn interval", np.all(ks > 0) and np.all(rv > 0))
        ck(f"{METRIC} {vid}: K falls outward", np.all(np.diff(ks) < 0))
        if vid == "axis":
            at_two = abs(float(Rl.exact([2.0] + values)))
            ck(f"{METRIC} axis: R vanishes at r = 2m", at_two < 1e-40, f"{at_two:.1e}")
            top = float(rs[int(np.argmax(rv))])
            ck(f"{METRIC} axis: R is greatest at r = 2.243m", abs(top - PEAK) < 2e-3, f"at {top:.5f}")
            for spin, coupling in ((0.1, 0.05), (0.4, 1.0)):
                other = Rl(rs, 1.0, spin, coupling)
                ck(f"{METRIC} axis: the greatest R stands at 2.243m at a = {spin}, xi = {coupling}",
                   abs(float(rs[int(np.argmax(other))]) - PEAK) < 2e-3)
        else:
            ck(f"{METRIC} equator: R falls outward", np.all(np.diff(rv) < 0))
        curves = (cv.line_curves(ck, f"{METRIC} {vid}", "K", "K", Kl, "r", x_axis, K_scale, height["K"], VALUES, within)
                  + cv.line_curves(ck, f"{METRIC} {vid}", "R", "R", Rl, "r", x_axis, R_scale, height["R"], VALUES, within))
        views.append({
            "id": vid, "label": label, "kind": "line", "x": x_axis, "panels": panels, "curves": curves, "marks": [],
            "legend": [["line", "K", "$K$"], ["line", "R", "$R$"]],
            "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R = \\beta(\\nabla\\vartheta)^2/(2\\kappa)$ of the "
                        f"black hole {where}, $R$ from the scalar field alone, " + ricci],
            "ricci_sentences": [],
            "per_scalar": cv.scalar_clips(*clips),
            "settings": SETTINGS,
            "clip": (f"Logarithmic, $K$ from ${power(K_scale['from'])}$ to ${power(K_scale['to'])}$ and "
                     f"$R$ from ${power(R_scale['from'])}$ to ${power(R_scale['to'])}$."),
        })
    return views
