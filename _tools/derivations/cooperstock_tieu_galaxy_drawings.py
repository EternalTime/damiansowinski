"""The drawings of the galaxy of Cooperstock and Tieu.

Each chart is drawn on its plane z = 0, which the reflection z -> -z fixes, with the closed forms of N and nu
written with |z|, whose derivative at z = 0 is the mean of the two sides; the Kretschmann scalar, which holds the
second derivative of |z|, a delta on the plane, is not taken on Cooperstock and Tieu's plane or the single mode's.
The plane is drawn in t and r with the circles of phi divided out: the curves are the light rays of no angular
momentum, whose shadows on t and r obey
c dt/dr = +-e^(nu/2) sqrt(r^2 - N^2)/r. Cooperstock and Tieu's chart is drawn with their Milky Way fit, in kpc;
Balasin and Grumiller's at V_0 = c/2, r_0 = 1 and R = 10 r_0, a speed far above a galaxy's, where the cones
visibly open; de Araujo and Wang's single mode at alpha = 1/2 and k = 1.

The embedding diagram is Balasin and Grumiller's tube r = 5 r_0 at t = 0, z from -12 r_0 to 12 r_0: its circles
have circumference 2 pi sqrt(25 r_0^2 - N^2), widest where N is smallest, at the plane, and the distance along it
is e^(nu/2) dz. Nearer the axis, as at r = 3 r_0, N passes r far from the plane at these values, and there the
circles of phi are closed timelike curves. The plane z = 0 itself embeds in flat space only out to about 3.3 r_0, beyond which its circles
grow faster than the distance out to them.

The curvature figure draws the stored Ricci scalar of Balasin and Grumiller's chart, 8 pi G rho/c^2, along r on
the plane z = 0 and at z = 2 r_0, z held by curvature.Held.

The conformal diagram is not drawn: on each chart's plane z = 0 the metric of the rays of no angular momentum,
-(r^2/(r^2 - N^2)) c^2dt^2 + e^nu dr^2, has both coefficients finite and positive from the axis outward, so its
conformal diagram is the half of Minkowski space's on one side of the axis.
cooperstock_tieu_galaxy.md records each choice.
"""
import math
import re

import numpy as np
import scipy.special
import sympy as sp

import cooperstock_tieu_galaxy as page


class ctg_j0(sp.Function):
    """The Bessel function J_0, with its own numbers and its derivative -J_1, for the ray tracer."""
    nargs = 1
    is_real = True

    @staticmethod
    def _imp_(x):
        return scipy.special.j0(np.asarray(x, dtype=float))

    def fdiff(self, argindex=1):
        return -ctg_j1(self.args[0])


class ctg_j1(sp.Function):
    """The Bessel function J_1, with its own numbers and its derivative J_0 - J_1/x, for the ray tracer."""
    nargs = 1
    is_real = True

    @staticmethod
    def _imp_(x):
        return scipy.special.j1(np.asarray(x, dtype=float))

    def fdiff(self, argindex=1):
        x = self.args[0]
        return ctg_j0(x) - ctg_j1(x) / x


def _tracer(text):
    """A closed form with sympy's besselj(0, .) and besselj(1, .) written as ctg_j0 and ctg_j1."""
    return re.sub(r"besselj\(([01]), ", lambda m: f"ctg_j{m.group(1)}(", text)

METRIC = page.METRIC
BG_PARAMS = {"V_0": "1/2", "r_0": 1, "R": 10}
BG_VALUES = {"V_0": 0.5, "r_0": 1.0, "R": 10.0}
MODE_PARAMS = {"alpha": "1/2", "k": 1}
TUBE = 5.0                          # the tube r = 5 r_0, outside the region N > r
TUBE_END = 12.0                     # drawn from z = -12 r_0 to 12 r_0


def _strings():
    r, z = sp.symbols("r z", real=True)
    v0, r0, big_r = sp.symbols("V_0 r_0 R", positive=True)
    bg = page.balasin_grumiller(r, z, v0, r0, big_r)
    n_mw, nu_mw = page.milky_way(r, sp.Abs(z))
    alpha, k = sp.symbols("alpha k", real=True)
    n_mode, nu_mode = page.one_mode(r, sp.Abs(z), alpha, k)
    return str(bg["N"]), str(bg["nu"]), str(n_mw), str(nu_mw), str(n_mode), str(nu_mode)


BG_N, BG_NU, MW_N, MW_NU, MODE_N, MODE_NU = _strings()
MW_FUNCTIONS = {"N": _tracer(MW_N), "nu": _tracer(MW_NU)}
BG_FUNCTIONS = {"N": BG_N, "nu": BG_NU}
MODE_FUNCTIONS = {"N": _tracer(MODE_N), "nu": _tracer(MODE_NU)}
MW_INPUT = "Cooperstock and Tieu's fit to the Milky Way, with $r$, $z$, and $N$ in kpc."
BG_INPUT = "Balasin and Grumiller's galaxy at $V_0 = c/2$, $r_0 = 1$, and $R = 10\\,r_0$, in units with $c = 1$."
MODE_INPUT = "de Araujo and Wang's mode at $\\alpha = 1/2$ and $k = 1$."
BG_SETTINGS = "$V_0 = c/2$, $r_0 = 1$, and $R = 10\\,r_0$."


# ---------------------------------------------------------------- the light cone diagrams

def register_null(nr):
    nr.DECLARED_FUNCTIONS.update({"ctg_j0": ctg_j0, "ctg_j1": ctg_j1})
    plane = {"z": "0"}
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "first_order", "plane", "$t$ and $r$ in the plane $z = 0$", ("t", "r"),
                   (0.5, 30.5, -15, 15), "$r\\;[\\mathrm{kpc}]$", "$ct\\;[\\mathrm{kpc}]$", {}, plane,
                   quotient="phi", functions=MW_FUNCTIONS, input=MW_INPUT, kretschmann=False),
        nr.Diagram(METRIC, "balasin_grumiller", "plane", "$t$ and $r$ in the plane $z = 0$", ("t", "r"),
                   (0.1, 16.1, -8, 8), "$r/r_0$", "$ct/r_0$", BG_PARAMS, plane, quotient="phi",
                   functions=BG_FUNCTIONS, input=BG_INPUT),
        nr.Diagram(METRIC, "single_mode", "plane", "$t$ and $r$ in the plane $z = 0$", ("t", "r"),
                   (0.1, 8.1, -4, 4), "$kr$", "$kct$", MODE_PARAMS, plane, quotient="phi",
                   functions=MODE_FUNCTIONS, input=MODE_INPUT, kretschmann=False),
    ])
    nr.CAPTIONS[(METRIC, "first_order", "plane")] = [
        "The plane $z = 0$ of Cooperstock and Tieu's Milky Way fit in $t$ and $r$ ($\\phi$ left out), traced "
        "along the light rays of no angular momentum."]
    nr.CAPTIONS[(METRIC, "balasin_grumiller", "plane")] = [
        "The plane $z = 0$ of Balasin and Grumiller's galaxy in $t$ and $r$ ($\\phi$ left out, $V_0 = c/2$, "
        "$R = 10\\,r_0$), traced along the light rays of no angular momentum, whose cones are wider than 45° "
        "away from the axis."]
    nr.CAPTIONS[(METRIC, "single_mode", "plane")] = [
        "The plane $z = 0$ of de Araujo and Wang's single mode in $t$ and $r$ ($\\phi$ left out, "
        "$\\alpha = 1/2$), traced along the light rays of no angular momentum."]


def register_slices(sl):
    # The tube r = 5 r_0 at t = 0 meets each plane z = 0 in one circle, a single point of the drawn plane.
    for system in page.CHARTS:
        sl.FLAT[(METRIC, system, "plane")] = lambda: []
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: [tube(eb, ck, src)]
    eb.CAPTIONS[(METRIC, "tube")] = [
        "The tube $r = 5\\,r_0$ of Balasin and Grumiller's galaxy at $t = 0$, a surface of revolution in flat "
        "space whose circles are widest at the plane $z = 0$, where $N$ is smallest."]


def n_bg(r, z, v0=0.5, r0=1.0, big_r=10.0):
    s1, s2 = np.hypot(r, z + r0), np.hypot(r, z - r0)
    S1, S2 = np.hypot(r, z + big_r), np.hypot(r, z - big_r)
    return v0 / 2 * (2 * big_r - 2 * r0 + s1 + s2 - S1 - S2)


def n_bg_rates(r, z, v0=0.5, r0=1.0, big_r=10.0):
    """N_r and N_z of Balasin and Grumiller's N, in numpy."""
    s1, s2 = np.hypot(r, z + r0), np.hypot(r, z - r0)
    S1, S2 = np.hypot(r, z + big_r), np.hypot(r, z - big_r)
    nr = v0 / 2 * r * (1 / s1 + 1 / s2 - 1 / S1 - 1 / S2)
    nz = v0 / 2 * ((z + r0) / s1 + (z - r0) / s2 - (z + big_r) / S1 - (z - big_r) / S2)
    return nr, nz


def nu_bg(r, z, v0=0.5, r0=1.0, big_r=10.0):
    """Balasin and Grumiller's nu, the closed form of the chart's description, in numpy."""
    s1, s2 = np.hypot(r, z + r0), np.hypot(r, z - r0)
    S1, S2 = np.hypot(r, z + big_r), np.hypot(r, z - big_r)
    nu0 = v0 ** 2 / 2 * np.log(4 * big_r * r0 / (big_r + r0) ** 2)
    num = 4 * s1 * s2 * S1 * S2 * (s1 * s2 + r ** 2 + z ** 2 - r0 ** 2) * (S1 * S2 + r ** 2 + z ** 2 - big_r ** 2)
    den = ((s1 * S1 + r ** 2 + (z + r0) * (z + big_r)) * (s1 * S2 + r ** 2 + (z + r0) * (z - big_r))
           * (s2 * S1 + r ** 2 + (z - r0) * (z + big_r)) * (s2 * S2 + r ** 2 + (z - r0) * (z - big_r)))
    return nu0 - v0 ** 2 / 4 * np.log(num / den)


# The tube r = 5 r_0 reads N and nu as numbers along z: N and its rate N_z, nu and its rate nu_z = -N_r N_z/r,
# the field equation, so no closed form is differentiated in sympy.
TUBE_NUMERIC = {
    "N": (lambda z: n_bg(TUBE, np.asarray(z, float)), lambda z: n_bg_rates(TUBE, np.asarray(z, float))[1]),
    "nu": (lambda z: nu_bg(TUBE, np.asarray(z, float)),
           lambda z: -np.prod(n_bg_rates(TUBE, np.asarray(z, float)), axis=0) / TUBE),
}


def tube(eb, ck, src):
    """Balasin and Grumiller's tube r = 5 r_0 at t = 0, from z = -12 r_0 to 12 r_0, with circles at the plane,
    at z = +-r_0 and at z = +-R."""
    name = "Cooperstock-Tieu galaxy, Balasin-Grumiller tube"
    sl = eb.Slice(src, METRIC, "balasin_grumiller", "z", "\\phi", {"t": 0, "r": TUBE}, BG_PARAMS,
                  numeric=TUBE_NUMERIC)
    size = 2 * TUBE_END
    marks = [(0.0, "r", "$z = 0$"), (-1.0, "r", None), (1.0, "r", None), (-10.0, "r", None), (10.0, "r", None)]
    piece = eb.Piece("tube", "sheet", sl, -TUBE_END, TUBE_END, 0.0, 1,
                     (("edge", "the tube runs on downward"), ("edge", "the tube runs on upward")), marks, size)
    ck.isometry(f"{name} in flat space", piece)
    ck.radius(f"{name}, rho = sqrt(25 r_0^2 - N^2)", piece,
              lambda zz: np.sqrt(TUBE ** 2 - n_bg(TUBE, np.asarray(zz, float)) ** 2), size)
    waist = math.sqrt(TUBE ** 2 - float(n_bg(TUBE, 0.0)) ** 2)
    ck.add(f"{name}: the circle at the plane is the widest drawn",
           float(max(math.sqrt(TUBE ** 2 - float(n_bg(TUBE, zz)) ** 2)
                     for zz in np.linspace(-TUBE_END, TUBE_END, 241)) - waist), 1e-12)
    surface = eb.Surface([piece])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *piece.at(0.0), "$z = 0$", dx=14)
    fig.legend("fill", "cover", "the tube $r = 5\\,r_0$ at $t = 0$")
    fig.legend("line", "r", f"circles at $z = 0$, of radius ${waist:.3f}\\,r_0$, at $z = \\pm r_0$, and at "
               "$z = \\pm R$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    return eb.view("tube", "Tube $r = 5\\,r_0$", "$r_0$", [surface], fig.done(), settings=BG_SETTINGS)


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    # On each chart's plane z = 0 the metric of the rays of no angular momentum, -(r^2/(r^2 - N^2)) c^2dt^2
    # + e^nu dr^2, has both coefficients finite and positive from the axis outward, so its conformal diagram
    # is the half of Minkowski space's on one side of the axis.
    cf.NOT_DRAWN.add(METRIC)


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def power(value):
    """A power of ten as the live clips write it: 1, 10, or 10^{n}."""
    n = round(math.log10(value))
    return {0: "1", 1: "10"}.get(n, f"10^{{{n}}}")


def curvature(cv, ck, src):
    """The stored Ricci scalar of Balasin and Grumiller's chart, 8 pi G rho/c^2, along r on the plane z = 0 and
    at z = 2 r_0."""
    ricci = cv.Published(src, METRIC, "balasin_grumiller", "ricci_scalar", ["r", "z"], ["V_0", "r_0", "R"],
                         functions=BG_FUNCTIONS)
    on, above = cv.Held(ricci, {"z": 0.0}), cv.Held(ricci, {"z": 2.0})
    lo, hi = 0.25, 20.0
    x_axis = cv.axis("$r/r_0$", lo, hi)
    xs = np.linspace(lo, hi, cv.SAMPLES)
    fixed = {"V_0": 0.5, "r_0": 1.0, "R": 10.0}
    v_on, v_above = on(xs, *fixed.values()), above(xs, *fixed.values())
    ck(f"{METRIC} the Ricci scalar is positive on both lines", bool(np.all(v_on > 0) and np.all(v_above > 0)))
    ck(f"{METRIC} at z = 2 r_0 the Ricci scalar grows toward the singular rod on the axis",
       bool(np.all(np.diff(v_above[xs < 1.0]) < 0)))
    scale = {"kind": "log", "from": 1e-6, "to": 1e1}
    ck(f"{METRIC} both curves stay inside the panel",
       float(min(v_on.min(), v_above.min())) > scale["from"] and float(max(v_on.max(), v_above.max())) < scale["to"])
    panel = {"id": "density", "name": "$8\\pi G\\rho\\,r_0^2/c^2$", "aspect": 1.5, "scale": scale,
             "ticks": cv.value_ticks(scale)}
    cv.shape_checks(ck, METRIC, [panel["aspect"]])
    height = cv.PLOT_W / panel["aspect"]
    curves = (cv.line_curves(ck, f"{METRIC} z = 0", "density", "R", on, "r", x_axis, scale, height, fixed)
              + cv.line_curves(ck, f"{METRIC} z = 2", "density", "reference", above, "r", x_axis, scale, height,
                               fixed))
    return [{"id": "density", "label": "Balasin-Grumiller", "kind": "line", "x": x_axis,
             "panels": [panel], "curves": curves, "marks": [],
             "legend": [["line", "R", "on the plane $z = 0$"], ["line", "reference", "at $z = 2\\,r_0$"]],
             "caption": ["The Ricci scalar $8\\pi G\\rho/c^2$ of Balasin and Grumiller's dust, with $\\rho$ its density, "
                         "along the radius on the plane $z = 0$ and at $z = 2\\,r_0$, where it grows toward the singular "
                         "rod on the axis."],
             "settings": BG_SETTINGS,
             "clip": f"Logarithmic, ${power(scale['from'])}$ to ${power(scale['to'])}$."}]
