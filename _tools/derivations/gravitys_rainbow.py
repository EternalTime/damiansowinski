"""The charts of gravity's rainbow. gravitys_rainbow.md beside this file records each chart's source and
every drawing decision.

At a fixed energy E of the probe the rainbow functions f = f(E/E_P) and g = g(E/E_P) are positive
constants, so each chart holds them as two dimensionless parameters.

    cartesian      Magueijo and Smolin, Class. Quantum Grav. 21, 1725 (2004), gr-qc/0305055, eq. (12), with
                   Kimberly, Magueijo and Medeiros, Phys. Rev. D 70, 084007 (2004), gr-qc/0303067, eqs.
                   (16)-(17): ds^2 = -c^2 dt^2/f^2 + (dx^2 + dy^2 + dz^2)/g^2, flat for every E.
    schwarzschild  Magueijo and Smolin eq. (44), in the coordinates (t~, r~) that are the same for every E,
                   written (t, r): Schwarzschild's metric with dt^2 divided by f^2 and the spatial part by
                   g^2; with T = t/f and R = r/g it is Schwarzschild's metric of radius r_s/g, their (40)-(43).
    friedmann      Magueijo and Smolin eq. (17) with the comoving metric gamma_ij of curvature k written as
                   the live frw page writes it; with T = t/f and A = a/g it is Friedmann's metric.

check holds the flat chart to a zero Riemann tensor, the Schwarzschild chart to a zero Ricci tensor, to
Schwarzschild's metric of radius r_s/g pulled back by T = t/f and R = r/g, to the horizon area 4 pi r_s^2/g^2
and the surface gravity c g/(2 f r_s) of the Killing field d/dt, and the Friedmann chart to the Einstein
tensor of Magueijo and Smolin's Friedmann equations at E, each at points in forty digits and each with a
control that fails: a lapse 1 + x^2 for the flat chart, (1 - r_s/r)^2 in g_rr for the Schwarzschild chart,
and the Friedmann equations without the factor f^2 for the Friedmann chart.
"""
import random

import sympy as sp

METRIC = "gravitys_rainbow"
CHARTS = ("cartesian", "schwarzschild", "friedmann")
NAMES = {"cartesian": "Flat Member", "schwarzschild": "Schwarzschild Member", "friedmann": "Friedmann Member"}

SPHERE = "\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"
F = "\\left(1 - \\dfrac{r_s}{r}\\right)"
REALS = "(-\\infty, \\infty)"
ANGLES = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]

SYSTEMS = {
    "cartesian": {
        "coords": ["t", "x", "y", "z"],
        "parameters": ["f", "g"],
        "domains": [f"t \\in {REALS}", f"x \\in {REALS}", f"y \\in {REALS}", f"z \\in {REALS}"],
        "line_element": "ds^2 = -\\dfrac{{c2}dt^2}{f^2} + \\dfrac{dx^2 + dy^2 + dz^2}{g^2}",
    },
    "schwarzschild": {
        "coords": ["t", "r", "\\theta", "\\phi"],
        "parameters": ["r_s", "f", "g"],
        "domains": [f"t \\in {REALS}", "r \\in (r_s, \\infty)"] + ANGLES,
        "line_element": ("ds^2 = -" + F + "\\dfrac{{c2}dt^2}{f^2} + \\dfrac{dr^2}{g^2" + F + "}"
                         " + \\dfrac{r^2}{g^2}" + SPHERE),
    },
    "friedmann": {
        "coords": ["t", "r", "\\theta", "\\phi"],
        "parameters": ["a = a(t)", "k", "f", "g"],
        "domains": [f"t \\in {REALS}", "r \\in [0, \\infty) \\;\\text{for}\\; k \\le 0",
                    "r \\in [0, 1/\\sqrt{k}) \\;\\text{for}\\; k > 0"] + ANGLES
                   + ["r = 1/\\sqrt{k} \\;\\text{(the equator of } S^3\\text{; the coordinates cover one hemisphere)}"],
        "line_element": ("ds^2 = -\\dfrac{{c2}dt^2}{f^2} + \\dfrac{a^2}{g^2}\\left(\\dfrac{dr^2}{1 - kr^2} + r^2"
                         + SPHERE + "\\right)"),
    },
}

COMMON = {"t": "T", "f": "1", "g": "1"}
DIMENSIONS = {
    (METRIC, "cartesian"): {**COMMON, "x": "L", "y": "L", "z": "L"},
    (METRIC, "schwarzschild"): {**COMMON, "r": "L", "\\theta": "1", "\\phi": "1", "r_s": "L"},
    (METRIC, "friedmann"): {**COMMON, "r": "L", "\\theta": "1", "\\phi": "1", "a": "1", "k": "1/L**2"},
}
DIGITS = 40


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def written(system, c):
    return SYSTEMS[system]["line_element"].replace("{c2}", "c^2" if c else "")


def chart_spec(system):
    """One chart: its line element, the line element its tensors are computed from, the printer's
    order of names, and the check of the chart at points."""
    import verify_metrics as vm
    chart = SYSTEMS[system]
    probe = vm.Reader(chart["coords"], chart["parameters"], ())
    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": written(system, True)},
        "chart_line_element": written(system, False),
        "check": lambda built: check(built, system),
    }
    f, g = probe.parameters["f"], probe.parameters["g"]
    if system == "cartesian":
        spec["printer"] = {"lead": [probe.c, f, g]}
    elif system == "schwarzschild":
        r, rs = probe.symbol["r"], probe.parameters["r_s"]
        spec["printer"] = {"lead": [r, rs, f, g, probe.c]}
    else:
        a, t = probe.parameters["a"], probe.symbol["t"]
        rates = [sp.Derivative(a, (t, 2)), sp.Derivative(a, t)]
        spec["printer"] = {"lead": [a, f, g, probe.parameters["k"], probe.symbol["r"]], "dotted": ["a"],
                           "collect": lambda poly, printer: _collect(poly, rates, printer)}
        spec["time"] = "t"
    return spec


def _collect(poly, rates, printer):
    import chart_printer as cp
    return cp.collect_by(poly, rates, printer)


def points(symbols, seed, count=3):
    """`count` points of rationals for the given symbols."""
    rng = random.Random(seed)
    for _ in range(count):
        yield {s: sp.Rational(rng.randint(3, 40), rng.randint(7, 19)) for s in symbols}


def _small(value):
    return abs(sp.N(value, DIGITS)) < sp.Float("1e-30")


def _ricci(g, coords):
    """The Ricci tensor R_ab = R^c_acb of a metric, by the Christoffel symbols, for the controls."""
    n = len(coords)
    ginv = g.inv()
    gamma = [[[sum(ginv[i, l] * (sp.diff(g[l, j], coords[k]) + sp.diff(g[l, k], coords[j])
                                 - sp.diff(g[j, k], coords[l])) for l in range(n)) / 2
               for k in range(n)] for j in range(n)] for i in range(n)]
    ricci = sp.zeros(n, n)
    for a in range(n):
        for b in range(n):
            ricci[a, b] = sum(sp.diff(gamma[c][a][b], coords[c]) - sp.diff(gamma[c][a][c], coords[b])
                              + sum(gamma[c][c][d] * gamma[d][a][b] - gamma[c][b][d] * gamma[d][a][c]
                                    for d in range(n)) for c in range(n))
    return ricci


def check(chart, system):
    name = f"{METRIC}/{system}"
    reader = chart.reader
    coords = chart.symbols
    f, g = reader.parameters["f"], reader.parameters["g"]
    geo = chart.geo
    if system == "cartesian":
        if any(sp.simplify(value) != 0 for row in geo.ricci_ll() for value in row):
            raise AssertionError(f"{name}: the Ricci tensor does not vanish")
        t, x = coords[0], coords[1]
        control = sp.diag(-(1 + x ** 2) / f ** 2, 1 / g ** 2, 1 / g ** 2, 1 / g ** 2)
        if all(sp.simplify(v) == 0 for v in _ricci(control, coords)):
            raise AssertionError(f"{name}: the control with lapse 1 + x^2 is flat too, so the check is empty")
    elif system == "schwarzschild":
        t, r, th, ph = coords
        rs = reader.parameters["r_s"]
        if any(sp.simplify(value) != 0 for row in geo.ricci_ll() for value in row):
            raise AssertionError(f"{name}: the Ricci tensor does not vanish")
        # Schwarzschild's metric of radius r_s/g in T = t/f, R = r/g, pulled back.
        big_t, big_r, m = sp.symbols("T R m", positive=True)
        h = 1 - m / big_r
        schw = sp.diag(-h, 1 / h, big_r ** 2, big_r ** 2 * sp.sin(th) ** 2)
        jac = sp.diag(1 / f, 1 / g, 1, 1)
        pulled = (jac.T * schw * jac).subs({big_r: r / g, m: rs / g})
        if any(sp.simplify(pulled[i, j] - geo.g[i, j]) != 0 for i in range(4) for j in range(4)):
            raise AssertionError(f"{name}: the chart is not Schwarzschild's metric of radius r_s/g pulled back")
        # The horizon's area and the surface gravity of the Killing field d/dt (t a time).
        area = sp.integrate(sp.integrate(sp.sqrt(geo.g[2, 2] * geo.g[3, 3]).subs(r, rs), (th, 0, sp.pi)),
                            (ph, 0, 2 * sp.pi))
        if sp.simplify(area - 4 * sp.pi * rs ** 2 / g ** 2) != 0:
            raise AssertionError(f"{name}: the horizon's area is not 4 pi r_s^2/g^2")
        c = sp.Symbol("c", positive=True)
        lapse2 = -geo.g[0, 0] * c ** 2
        kappa = sp.diff(lapse2, r) / (2 * sp.sqrt(sp.cancel(lapse2 * geo.g[1, 1])))
        if sp.simplify(kappa.subs(r, rs) ** 2 - (c * g / (2 * f * rs)) ** 2) != 0:
            raise AssertionError(f"{name}: the surface gravity is not c g/(2 f r_s)")
        control = sp.diag(-(1 - rs / r) / f ** 2, 1 / (g ** 2 * (1 - rs / r) ** 2), r ** 2 / g ** 2,
                          r ** 2 * sp.sin(th) ** 2 / g ** 2)
        ric = _ricci(control, coords)
        for at in points([r, rs, f, g], 17):
            at[r] = at[rs] + at[r]
            at[th] = sp.Rational(7, 10)
            if all(_small(ric[i, j].xreplace(at)) for i in range(4) for j in range(4)):
                raise AssertionError(f"{name}: the control with (1 - r_s/r)^2 in g_rr is Ricci flat too")
    else:
        t, r, th, ph = coords
        a, k = reader.parameters["a"], reader.parameters["k"]
        # The chart's time is held as ct, so a dot is d/d(ct): adot and addot below.
        ein = sp.Matrix(geo.einstein_ll())
        ginv = sp.Matrix(geo.ginv)
        mixed = ginv * ein
        adot, addot = sp.Derivative(a, t), sp.Derivative(a, (t, 2))
        h2 = f ** 2 * adot ** 2 / a ** 2 + k * g ** 2 / a ** 2
        tt = -3 * h2
        rr = -(2 * f ** 2 * addot / a + f ** 2 * adot ** 2 / a ** 2 + k * g ** 2 / a ** 2)
        wrong = -3 * (adot ** 2 / a ** 2 + k * g ** 2 / a ** 2)
        if any(sp.simplify(mixed[i, j]) != 0 for i in range(4) for j in range(4) if i != j):
            raise AssertionError(f"{name}: the Einstein tensor is not that of a perfect fluid at rest")
        if sp.simplify(mixed[0, 0] - tt) != 0:
            raise AssertionError(f"{name}: G^t_t is not -3(f^2 adot^2/a^2 + k g^2/a^2), the first Friedmann equation at E")
        for i in (1, 2, 3):
            if sp.simplify(mixed[i, i] - rr) != 0:
                raise AssertionError(f"{name}: G^i_i is not the second Friedmann equation at E")
        if sp.simplify(mixed[0, 0] - wrong) == 0:
            raise AssertionError(f"{name}: the control without f^2 agrees, so the check is empty")
