"""The drawings of gravity's rainbow, at a probe energy with f = 1 and g = 1/2, where light moves at c g/f = c/2.

The flat member. On the plane of t and x (y = z = 0) every null ray has dx/dt = +-c g/f, so the light cones
are all alike and narrower than Minkowski's by g/f.

The Schwarzschild member. The equatorial plane theta = pi/2 is fixed by theta -> pi - theta and phi = 0 by
phi -> -phi, so the plane of t and r there is totally geodesic. On it the radial rays have
dr/dt = +-c (g/f)(1 - r_s/r), and the cones narrow toward the horizon r = r_s. The slice t = 0 of the equator
is embedded with phi round its circles: the circle at r has the radius r/g, and the radial distance is
dr/(g sqrt(1 - r_s/r)), so the surface is Flamm's paraboloid scaled by 1/g, with a throat of radius r_s/g, and
it runs through the throat into a second exterior.

The Friedmann member. A flat universe of dust: the pressure G^r_r = 0 reads f^2 (2 a a'' + a'^2) = 0 at k = 0,
with a dot for d/d(ct), so a(t) is the dust solution of every f, a = (1 + 3H_0 t/2)^(2/3) from a = 1 and
c a' = H_0. The radial rays have dr/dt = +-c g/(f a).

The curvature figure draws the stored Kretschmann scalar of the Schwarzschild member, 12 r_s^2 g^4/r^6, at
g = 1/2 beside its value at g = 1, Schwarzschild's. The flat member's scalars vanish, and the Friedmann member's
depend on a scale factor the chart leaves free.

The conformal diagram is not drawn: at each probe energy the three charts are Minkowski's, Schwarzschild's and
Friedmann's with t scaled by the constant 1/f and every length by the constant 1/g, so each conformal diagram is
the one drawn for Minkowski space, the Schwarzschild exterior and the Friedmann universe.
gravitys_rainbow.md records each choice.
"""
import math

import numpy as np

METRIC = "gravitys_rainbow"
FLAT_PARAMS = {"f": 1, "g": "1/2"}
HOLE_PARAMS = {"r_s": 1, "f": 1, "g": "1/2"}
FRIEDMANN_PARAMS = {"k": 0, "f": 1, "g": "1/2"}
HOLE_VALUES = {"r_s": 1.0, "f": 1.0, "g": 0.5}
INPUT = "A probe energy with $f = 1$ and $g = 1/2$."
HOLE_INPUT = "The hole with $r_s = 1$ at a probe energy with $f = 1$ and $g = 1/2$."
DUST = {"funcs": ["a"], "eqs": [["r", "r"]], "rates": [1.0], "params": dict(FRIEDMANN_PARAMS)}
DUST_INPUT = ("Dust at a probe energy with $f = 1$ and $g = 1/2$: $a(t)$ solved from this spacetime's own "
              "$G^r{}_r = 0$ with $k = 0$, starting from $a = 1$ and $c\\,\\dot a = H_0$ at the dashed line, "
              "with $H_0$ the Hubble rate there.")
SETTINGS = "$f = 1$, $g = 1/2$, and $r_s = 1$."
HOLE_TOP = 6.0                      # the equatorial slice reaches r = 6 r_s


# ---------------------------------------------------------------- the light cone diagrams

def register_null(nr):
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "cartesian", "tx", "$t$ and $x$", ("t", "x"), (-2, 2, -2, 2),
                   "$x$", "$ct$", FLAT_PARAMS, {"y": "0", "z": "0"}, families=nr.SIDEWAYS, input=INPUT),
        nr.Diagram(METRIC, "schwarzschild", "radial", "$t$ and $r$", ("t", "r"), (1, 7, -3, 3),
                   "$r/r_s$", "$ct/r_s$", HOLE_PARAMS, {"theta": "pi/2", "phi": "0"}, orient="ingoing",
                   input=HOLE_INPUT),
        nr.Diagram(METRIC, "friedmann", "radial", "$t$ and $r$", ("t", "r"), (0, 3, 0, 2),
                   "$r\\;[c/H_0]$", "$ct\\;[c/H_0]$", FRIEDMANN_PARAMS, {"theta": "pi/2", "phi": "0"},
                   dust=DUST, reference="$a = 1$", input=DUST_INPUT),
    ])
    nr.CAPTIONS[(METRIC, "cartesian", "tx")] = [
        "The plane of $t$ and $x$ ($y = z = 0$), with light moving at $c\\,g/f$."]
    nr.CAPTIONS[(METRIC, "schwarzschild", "radial")] = [
        "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$) outside the horizon $r = r_s$, where the light "
        "cones narrow to a line."]
    nr.CAPTIONS[(METRIC, "friedmann", "radial")] = [
        "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$) of a flat universe of dust, with light moving "
        "at $c\\,g/(fa)$ in $r$."]


def register_slices(sl):
    sl.FLAT[(METRIC, "schwarzschild", "radial")] = lambda: sl.one(
        METRIC, lambda m: sl.along(0.0, *m.reach("schwarzschild", "r")), view_id="hole")
    # The equatorial slice of the Schwarzschild member meets neither the flat member's plane nor the
    # Friedmann member's.
    sl.FLAT[(METRIC, "cartesian", "tx")] = lambda: []
    sl.FLAT[(METRIC, "friedmann", "radial")] = lambda: []
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: [hole(eb, ck, src)]
    eb.CAPTIONS[(METRIC, "hole")] = [
        "The equatorial slice ($t = 0$, $\\theta = \\pi/2$), a surface of revolution in flat space through the "
        "throat $r = r_s$, of radius $r_s/g$, into a second exterior."]


def hole(eb, ck, src):
    """The equatorial slice of the Schwarzschild member at t = 0, from the throat r = r_s to r = 6 r_s on
    either side, with a circle at r = 2, 3, 4 and 6 r_s on each sheet."""
    name = "gravity's rainbow, Schwarzschild member"
    g = HOLE_VALUES["g"]
    sl = eb.Slice(src, METRIC, "schwarzschild", "r", "\\phi", {"t": 0, **eb.EQUATOR}, HOLE_PARAMS)
    rh = sl.horizons()[0]
    ck.add(f"{name}: the horizon on the equator is at r = r_s", abs(rh - 1.0), 1e-12)

    def radius(r):
        return r / g
    throat = 1.0 / g
    size = 2 * float(sl.rho_at(HOLE_TOP))
    rings = (2.0, 3.0, 4.0, HOLE_TOP)
    edge = "the surface runs on outward"
    near = eb.Piece("exterior", "sheet", sl, rh, HOLE_TOP, 0.0, 1,
                    (("throat", "the throat $r = r_s$, the equator of the horizon"), ("edge", edge)),
                    [(rh, "horizon", "$r = r_s$")] + [(r, "r", None) for r in rings], size)
    far = eb.Piece("other_exterior", "sheet2", sl, rh, HOLE_TOP, 0.0, -1,
                   (("throat", "the throat $r = r_s$"), ("edge", edge)), [(r, "r2", None) for r in rings], size)
    for piece in (near, far):
        ck.isometry(f"{name}, {piece.id} in flat space", piece)
        ck.radius(f"{name}, {piece.id}, rho = r/g", piece, radius, size)
    ck.join(f"{name}, the two sheets at the throat", near, rh, far, rh)
    ck.add(f"{name}: the throat has radius r_s/g", abs(near.at(rh)[0] - throat), 1e-6)
    surface = eb.Surface([near, far])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(rh), "$r = r_s$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *near.at(HOLE_TOP), "$6\\,r_s$")
    fig.legend("fill", "cover", "the exterior $r > r_s$ that $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, at $2$, $3$, $4$, and $6\\,r_s$")
    fig.legend("line", "r2", "the same radii on the other exterior")
    fig.legend("line", "horizon", f"the throat $r = r_s$, of radius $r_s/g = {throat:g}\\,r_s$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    return eb.view("hole", "Schwarzschild member", "$r_s$", [surface], fig.done(), settings=SETTINGS)


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    # At each probe energy the three charts are Minkowski's, Schwarzschild's and Friedmann's with t scaled by
    # the constant 1/f and every length by the constant 1/g, so each conformal diagram is the one drawn for
    # Minkowski space, the Schwarzschild exterior and the Friedmann universe.
    cf.NOT_DRAWN.add(METRIC)


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def power(value):
    """A power of ten as the live clips write it: 1, 10, or 10^{n}."""
    n = round(math.log10(value))
    return {0: "1", 1: "10"}.get(n, f"10^{{{n}}}")


def curvature(cv, ck, src):
    """The stored Kretschmann scalar of the Schwarzschild member along r from the horizon to r = 6 r_s, at
    g = 1/2 beside its value at g = 1."""
    K = cv.Published(src, METRIC, "schwarzschild", "kretschmann", ["r"], ["r_s", "g"])
    lo, hi = 1, HOLE_TOP
    x_axis = cv.axis("$r/r_s$", lo, hi)
    xs = np.linspace(lo, hi, cv.SAMPLES)
    own, reference = K(xs, 1.0, 0.5), K(xs, 1.0, 1.0)
    ck(f"{METRIC} K is 12 r_s^2 g^4/r^6", np.allclose(own, 12 * 0.5 ** 4 / xs ** 6, rtol=1e-12))
    ck(f"{METRIC} K at g = 1/2 is g^4 = 1/16 of its value at g = 1", np.allclose(own * 16, reference, rtol=1e-12))
    ck(f"{METRIC} K falls along the whole drawn interval", np.all(np.diff(own) < 0) and np.all(np.diff(reference) < 0))
    scale = {"kind": "log", "from": 1e-6, "to": 1e2}
    ck(f"{METRIC} both curves stay inside the panel",
       float(np.min(own)) > scale["from"] and float(np.max(reference)) < scale["to"])
    panel = {"id": "K", "name": "$K r_s^4$", "aspect": 1.5, "scale": scale, "ticks": cv.value_ticks(scale)}
    cv.shape_checks(ck, METRIC, [panel["aspect"]])
    height = cv.PLOT_W / panel["aspect"]
    curves = (cv.line_curves(ck, f"{METRIC} g = 1", "K", "reference", K, "r", x_axis, scale, height,
                             {"r_s": 1.0, "g": 1.0})
              + cv.line_curves(ck, f"{METRIC} g = 1/2", "K", "K", K, "r", x_axis, scale, height,
                               {"r_s": 1.0, "g": 0.5}))
    return [{"id": "hole", "label": "Schwarzschild member", "kind": "line", "x": x_axis,
             "panels": [panel], "curves": curves, "marks": [{"class": "horizon", "x": 1.0}],
             "legend": [["line", "K", "$K$ at $g = 1/2$"], ["line", "reference", "$K$ at $g = 1$"],
                        ["line", "horizon", "the horizon $r = r_s$"]],
             "caption": ["The Kretschmann scalar $K$ of the Schwarzschild member outside the horizon $r = r_s$, "
                         "$g^4$ times its value at $g = 1$."],
             "settings": "$g = 1/2$ and $r_s = 1$.",
             "clip": f"Logarithmic, ${power(scale['from'])}$ to ${power(scale['to'])}$."}]
