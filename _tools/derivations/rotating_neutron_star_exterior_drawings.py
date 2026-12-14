"""The drawings of the exterior of a rotating neutron star, all at M = 1, a = M/2, b = -M/5 and mu = M^2/4.

Those values give sigma = 3/68, d = 51/400, k^2 = 1167/6800, k = 0.4143, and a mass quadrupole
Q = -0.433 M^3, 1.73 times Kerr's -Ma^2 at the same spin, an oblate star. On the equator the field's
ergoregion lies between x = 1.32 and x = 1.94, and D has no zero there for x > 1.

Every drawing keeps to the equator, y = 0, from x = 3 to x = 12, outside the
ergosurface, where f > 0 and the circles of phi are spacelike: a light cone diagram in each chart with
the circles of phi divided out, the equatorial slice at t = 0 embedded as a surface of revolution, and
the stored Kretschmann scalar along it. The conformal diagram is not drawn: the charts end at x = 1,
inside the ergoregion, and no source gives the field's global extension.
rotating_neutron_star_exterior.md records each choice.
"""
import math

import numpy as np
import sympy as sp
import mpmath

import black_saturn as bsat
import rotating_neutron_star_exterior as ns

METRIC = ns.METRIC
K = math.sqrt(1167 / 6800)
INNER, OUTER = 3.0, 12.0                       # the drawn interval of x on the equator
PARAMS = {"M": 1, "a": "1/2", "b": "-1/5", "mu": "1/4", "sigma": "3/68", "d": "51/400", "k": "sqrt(1167/6800)"}
SETTINGS = ns.FIGURE_SETTINGS
INPUT = "The field with $M = 1$, $a = M/2$, $b = -M/5$, and $\\mu = M^2/4$."
SHORT = {"f": "f", "omega": "o", "h": "h"}
PREFIX = {"prolate_spheroidal": "nsx", "weyl": "nsw"}
PLAIN = {"prolate_spheroidal": "x,y", "weyl": "rho,z"}
FUNCTIONS = {system: {name: f"{PREFIX[system]}_{short}({PLAIN[system]})" for name, short in SHORT.items()}
             for system in ns.SYSTEMS}


def to_chart(system, x):
    """The chart's radial coordinate of the equatorial point at spheroidal x."""
    if system == "prolate_spheroidal":
        return x
    return K * math.sqrt(x * x - 1)


def declare():
    """The sourced functions and their first and second derivatives in each chart, as sympy functions
    that evaluate through the jets of rotating_neutron_star_exterior.figure_values."""
    made = {}
    for system, prefix in PREFIX.items():
        for name, short in SHORT.items():
            for order in bsat.ORDERS:
                label = prefix + "_" + short + order

                def value(u, v, system=system, name=name, order=order):
                    return ns.figure_values(u, v, system)[name][order]

                def high(self, prec):
                    digits = mpmath.libmp.prec_to_dps(prec) + 10
                    u, v = (str(sp.N(arg, digits)) for arg in self.args)
                    return sp.Float(ns.figure_values(u, v, self._ns_system, digits)[self._ns_name][self._ns_order], prec)

                body = {"nargs": 2, "is_real": True, "_ns_system": system, "_ns_name": name,
                        "_ns_order": order, "_imp_": staticmethod(value), "_eval_evalf": high}
                if len(order) < 2:
                    body["fdiff"] = lambda self, argindex=1, prefix=prefix, short=short, order=order: \
                        made[prefix + "_" + short + "".join(sorted(order + str(argindex)))](*self.args)
                made[label] = type(label, (sp.Function,), body)
    return made


# ---------------------------------------------------------------- the light cone diagrams

PLANES = {  # system -> (coordinate, fixed, box, xlabel)
    "prolate_spheroidal": ("x", {"y": "0"}, (2.5, 12.5, -5, 5), "$x$"),
    "weyl": ("\\rho", {"z": "0"}, (1.0, 5.5, -2.25, 2.25), "$\\rho/M$"),
}
CAPTIONS = {
    "prolate_spheroidal": "The equatorial plane ($y = 0$) outside the ergosurface, with the circles of $\\phi$ divided out "
                          "and light rays of zero angular momentum projected onto the plane.",
    "weyl": "The equatorial plane ($z = 0$) outside the ergosurface, with the circles of $\\phi$ divided out and "
            "light rays of zero angular momentum projected onto the plane.",
}


def register_null(nr):
    nr.DECLARED_FUNCTIONS.update(declare())
    for system, (coordinate, fixed, box, xlabel) in PLANES.items():
        nr.DIAGRAMS.append(nr.Diagram(METRIC, system, "equator", "The equator, $\\phi$ divided out", ("t", coordinate),
                                      box, xlabel, "$t/M$", PARAMS, fixed, quotient="phi",
                                      functions=FUNCTIONS[system], input=INPUT, kretschmann=False))
        nr.CAPTIONS[(METRIC, system, "equator")] = [CAPTIONS[system]]


def register_slices(sl):
    for system in ns.SYSTEMS:
        sl.FLAT[(METRIC, system, "equator")] = (
            lambda system=system: sl.one(METRIC, lambda m: sl.along(
                0.0, *(to_chart(system, x) for x in m.reach("prolate_spheroidal", "x"))), view_id="equator"))
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    eb.CAPTIONS[(METRIC, "equator")] = [
        "The equatorial slice ($t = 0$, $y = 0$, $3 \\le x \\le 12$) outside the ergosurface, a surface of revolution "
        "in flat space."]


def embedding(eb, ck, src):
    """The equator at t = 0 from x = 3 to x = 12, one sheet, with a circle at every second x from 4."""
    sl = eb.Slice(src, METRIC, "prolate_spheroidal", "x", "\\phi", {"t": 0, "y": 0}, PARAMS,
                  functions=FUNCTIONS["prolate_spheroidal"])
    size = 2 * float(sl.rho_at(OUTER))
    sheet = eb.Piece("equator", "sheet", sl, INNER, OUTER, 0.0, 1,
                     (("edge", "$x = 3$"), ("edge", "$x = 12$")),
                     [(x, "r", None) for x in (4.0, 6.0, 8.0, 10.0, OUTER)], size)
    ck.isometry("rotating neutron star exterior, the equatorial slice", sheet)
    surface = eb.Surface([sheet])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *sheet.at(OUTER), "$x = 12$")
    fig.legend("fill", "cover", "the equatorial slice")
    fig.legend("line", "r", "$x = 4$, $6$, $8$, $10$, and $12$")
    fig.legend("line", "meridian", "$\\phi$ constant")
    return [eb.view("equator", "The equator", "$M$", [surface], fig.done(), settings=SETTINGS)]


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    # The charts end at x = 1, inside the ergoregion, and no source gives the field's global
    # extension, so there is no causal compactification to draw.
    cf.NOT_DRAWN.add(METRIC)


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def curvature(cv, ck, src):
    """The stored Kretschmann scalar of the prolate chart along the equator, on the interval of the
    embedding, read with its declared functions."""
    params = {"k": K}
    published = cv.Published(src, METRIC, "prolate_spheroidal", "kretschmann", ["x", "y"], list(params),
                              functions=FUNCTIONS["prolate_spheroidal"])
    equator = cv.Held(published, {"y": 0})
    x_axis = cv.axis("$x$", INNER, OUTER)
    samples = equator(np.linspace(INNER, OUTER, cv.SAMPLES), *params.values())
    ck(f"{METRIC} equatorial scalar is finite and positive on the drawn interval",
       np.all(np.isfinite(samples)) and np.all(samples > 0))
    ck(f"{METRIC} equatorial scalar falls along the whole drawn interval", np.all(np.diff(samples) < 0))
    lower = 10.0 ** math.floor(math.log10(float(np.min(samples))))
    upper = 10.0 ** math.ceil(math.log10(float(np.max(samples))))
    scale = {"kind": "log", "from": lower, "to": upper}
    panel = {"id": "K", "name": "$K M^4$", "aspect": 1.5, "scale": scale, "ticks": cv.value_ticks(scale)}
    cv.shape_checks(ck, METRIC, [panel["aspect"]])
    curves = cv.line_curves(ck, METRIC, "K", "K", equator, "x", x_axis, scale, cv.PLOT_W / panel["aspect"], params)
    return [{"id": "equator", "label": "The equator", "kind": "line", "x": x_axis,
             "panels": [panel], "curves": curves, "marks": [], "legend": [["line", "K", "$K$"]],
             "caption": ["The Kretschmann scalar $K$ on the equator ($y = 0$) outside the ergosurface, falling from "
                         f"${samples[0]:.2f}/M^4$ at $x = {INNER:g}$."],
             "settings": SETTINGS,
             "clip": f"Logarithmic, ${power(lower)}$ to ${power(upper)}$."}]


def power(value):
    """A power of ten as the live clips write it: 1, 10, or 10^{n}."""
    n = round(math.log10(value))
    return {0: "1", 1: "10"}.get(n, f"10^{{{n}}}")
