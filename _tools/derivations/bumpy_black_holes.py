"""The charts of the bumpy black holes. bumpy_black_holes.md beside this file records each chart's source
and every drawing decision.

    point_masses  Collins and Hughes, Phys. Rev. D 69, 124022 (2004), gr-qc/0402063, their (3.16) with
                  (5.13)-(5.15): Schwarzschild's hole with a point mass mu/2 on the axis at r = b + m on
                  each side, Newton's potential psi_1 of the two points and the part gamma_1 of Weyl's
                  second function linear in mu, zero at infinity. The vacuum equations hold to first
                  order in mu, which vm.ORDERS declares.
    quasi_kerr    Glampedakis and Babak, Class. Quantum Grav. 23, 4167 (2006), gr-qc/0510057, their
                  (2.13)-(2.16) with (A9)-(A10): Kerr's metric in Boyer and Lindquist's coordinates plus
                  epsilon h. The line element lowers their contravariant h^ab with Schwarzschild's metric,
                  which differs from lowering it with Kerr's by terms of order epsilon a, and the inverse is
                  their own g^ab_K + epsilon h^ab. With a counted as first order and epsilon as second, as
                  their neglect of the terms of order epsilon a and epsilon^2 asks, the vacuum equations
                  hold through second order, which vm.ORDERS declares.

check holds the first chart to a Ricci tensor zero to first order in mu, to Schwarzschild's metric at
mu = 0, and to psi_1 solving Laplace's equation in Weyl's coordinates; the second to a Ricci tensor zero
through second order, to Kerr's metric at epsilon = 0, and at a = 0 to Hartle and Thorne's exterior with
q = epsilon m^2, F_1 = -A and F_2 = A - B, at points in forty digits.
"""
import random

import sympy as sp

METRIC = "bumpy_black_holes"
CHARTS = ("point_masses", "quasi_kerr")
NAMES = {"point_masses": "Point Masses at the Poles", "quasi_kerr": "Quasi-Kerr"}

COORDS = ["t", "r", "\\theta", "\\phi"]
F = "\\left(1 - \\dfrac{2m}{r}\\right)"
FRAC = "\\dfrac{2m}{r}"
ANGLE = "\\left(1 - 3\\cos^2\\theta\\right)"
L_TEXT = "\\ln\\left(\\dfrac{r}{r - 2m}\\right)"

CH_PARAMETERS = [
    "m", "\\mu", "b",
    "\\kappa = \\dfrac{2m}{b^2 - m^2}",
    "D_1 = \\sqrt{r^2 - 2mr + b^2 + m^2\\cos^2\\theta - 2b\\left(r - m\\right)\\cos\\theta}",
    "D_2 = \\sqrt{r^2 - 2mr + b^2 + m^2\\cos^2\\theta + 2b\\left(r - m\\right)\\cos\\theta}",
]
# Collins and Hughes's -2 psi_1 and 2 gamma_1 - 2 psi_1, their (5.14) and (5.15), in D_1, D_2 and kappa.
CH_POTENTIAL = "\\mu/D_1 + \\mu/D_2"
CH_GAMMA = ("\\mu\\left(\\dfrac{1 + \\kappa\\left(r - m - b\\cos\\theta\\right)}{D_1}"
            " + \\dfrac{1 + \\kappa\\left(r - m + b\\cos\\theta\\right)}{D_2} - 2\\kappa\\right)")
QK_PARAMETERS = [
    "m", "a", "\\epsilon",
    "\\Sigma = r^2 + a^2\\cos^2\\theta",
    "\\Delta = r^2 - 2mr + a^2",
    "L = " + L_TEXT,
    "F_1 = -\\dfrac{5\\left(r - m\\right)\\left(2m^2 + 6mr - 3r^2\\right)}{8mr\\left(r - 2m\\right)}"
    " - \\dfrac{15r\\left(r - 2m\\right)}{16m^2}L",
    "F_2 = \\dfrac{5\\left(2m^2 - 3mr - 3r^2\\right)}{8mr} + \\dfrac{15\\left(r^2 - 2m^2\\right)}{16m^2}L",
]

SYSTEMS = {
    "point_masses": {
        "parameters": CH_PARAMETERS,
        "domains": ["t \\in (-\\infty, \\infty)", "r \\in (2m, \\infty)", "\\theta \\in [0, \\pi]",
                    "\\phi \\in [0, 2\\pi)",
                    "r = b + m,\\ \\theta = 0, \\pi \\;\\text{(the point masses)}",
                    "\\theta = 0, \\pi,\\ 2m < r < b + m \\;\\text{(the axis between the horizon and each point mass, with a strut)}"],
        "line_element": ("ds^2 = -e^{-" + CH_POTENTIAL.replace(" + ", " - ") + "}" + F + "{c2}dt^2 + e^{" + CH_GAMMA
                         + "}\\left(\\dfrac{dr^2}{1 - " + FRAC + "} + r^2d\\theta^2\\right) + e^{" + CH_POTENTIAL
                         + "}r^2\\sin^2\\theta\\,d\\phi^2"),
    },
    "quasi_kerr": {
        "parameters": QK_PARAMETERS,
        "domains": ["t \\in (-\\infty, \\infty)", "r \\in (2m, \\infty)", "\\theta \\in [0, \\pi]",
                    "\\phi \\in [0, 2\\pi)", "r = 2m \\;\\text{(curvature singularity)}"],
        "line_element": ("ds^2 = -\\left(1 - \\dfrac{2mr}{\\Sigma}\\right){c2}dt^2"
                         " - \\dfrac{4amr\\sin^2\\theta}{\\Sigma}{c}dt\\,d\\phi + \\dfrac{\\Sigma}{\\Delta}dr^2"
                         " + \\Sigma\\,d\\theta^2 + \\left(r^2 + a^2 + \\dfrac{2a^2mr\\sin^2\\theta}{\\Sigma}\\right)"
                         "\\sin^2\\theta\\,d\\phi^2 - \\epsilon" + ANGLE + "\\left(" + F + "F_1\\,{c2}dt^2"
                         " + \\dfrac{F_1}{1 - " + FRAC + "}dr^2 - r^2F_2\\left(d\\theta^2"
                         " + \\sin^2\\theta\\,d\\phi^2\\right)\\right)"),
    },
}

# The metric as each line element writes it, and its inverse: the exact inverse of Collins and Hughes's
# diagonal metric, and Glampedakis and Babak's own g^ab_K + epsilon h^ab, which is the inverse of the
# line element through the order the chart keeps.
COMPONENTS = {
    "point_masses": {
        "metric_components": {
            ("t", "t"): "-e^{-" + CH_POTENTIAL.replace(" + ", " - ") + "}" + F,
            ("r", "r"): "\\dfrac{e^{" + CH_GAMMA + "}}{1 - " + FRAC + "}",
            ("\\theta", "\\theta"): "r^2e^{" + CH_GAMMA + "}",
            ("\\phi", "\\phi"): "r^2\\sin^2\\theta\\,e^{" + CH_POTENTIAL + "}"},
        "inverse_metric_components": {
            ("t", "t"): "-\\dfrac{e^{" + CH_POTENTIAL + "}}{1 - " + FRAC + "}",
            ("r", "r"): F + "e^{-" + CH_GAMMA + "}",
            ("\\theta", "\\theta"): "\\dfrac{e^{-" + CH_GAMMA + "}}{r^2}",
            ("\\phi", "\\phi"): "\\dfrac{e^{-" + CH_POTENTIAL.replace(" + ", " - ") + "}}{r^2\\sin^2\\theta}"},
    },
    "quasi_kerr": {
        "metric_components": {
            ("t", "t"): "-1 + \\dfrac{2mr}{\\Sigma} - \\epsilon" + ANGLE + F + "F_1",
            ("t", "\\phi"): "-\\dfrac{2amr\\sin^2\\theta}{\\Sigma}",
            ("\\phi", "t"): "-\\dfrac{2amr\\sin^2\\theta}{\\Sigma}",
            ("r", "r"): "\\dfrac{\\Sigma}{\\Delta} - \\dfrac{\\epsilon" + ANGLE + "F_1}{1 - " + FRAC + "}",
            ("\\theta", "\\theta"): "\\Sigma + \\epsilon\\,r^2" + ANGLE + "F_2",
            ("\\phi", "\\phi"): ("\\left(r^2 + a^2 + \\dfrac{2a^2mr\\sin^2\\theta}{\\Sigma}\\right)\\sin^2\\theta"
                                 " + \\epsilon\\,r^2\\sin^2\\theta" + ANGLE + "F_2")},
        "inverse_metric_components": {
            ("t", "t"): ("-\\dfrac{\\left(r^2 + a^2\\right)^2 - a^2\\Delta\\sin^2\\theta}{\\Sigma\\Delta}"
                         " + \\dfrac{\\epsilon" + ANGLE + "F_1}{1 - " + FRAC + "}"),
            ("t", "\\phi"): "-\\dfrac{2amr}{\\Sigma\\Delta}",
            ("\\phi", "t"): "-\\dfrac{2amr}{\\Sigma\\Delta}",
            ("r", "r"): "\\dfrac{\\Delta}{\\Sigma} + \\epsilon" + ANGLE + F + "F_1",
            ("\\theta", "\\theta"): "\\dfrac{1}{\\Sigma} - \\dfrac{\\epsilon" + ANGLE + "F_2}{r^2}",
            ("\\phi", "\\phi"): ("\\dfrac{\\Delta - a^2\\sin^2\\theta}{\\Sigma\\Delta\\sin^2\\theta}"
                                 " - \\dfrac{\\epsilon" + ANGLE + "F_2}{r^2\\sin^2\\theta}")},
    },
}

COMMON = {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L"}
DIMENSIONS = {
    (METRIC, "point_masses"): {**COMMON, "\\mu": "L", "b": "L", "D_1": "L", "D_2": "L",
                               "\\kappa": "1/L"},
    (METRIC, "quasi_kerr"): {**COMMON, "a": "L", "\\epsilon": "1", "\\Sigma": "L**2", "\\Delta": "L**2",
                             "L": "1", "F_1": "1", "F_2": "1"},
}
ORDERS = {
    (METRIC, "point_masses"): ({"mu": 1}, 1),
    (METRIC, "quasi_kerr"): ({"a": 1, "epsilon": 2}, 2),
}
# Collins and Hughes's two distances are held while the tensors are built, each derivative written by
# its rate, and a value is zero once every power of D_1 and D_2 above the first is written by its square.
HELD = {(METRIC, "point_masses"): ("D_1", "D_2")}
RATES = {(METRIC, "point_masses"): {
    "D_1": {"r": "\\dfrac{r - m - b\\cos\\theta}{D_1}",
            "\\theta": "\\dfrac{\\left(b\\left(r - m\\right) - m^2\\cos\\theta\\right)\\sin\\theta}{D_1}"},
    "D_2": {"r": "\\dfrac{r - m + b\\cos\\theta}{D_2}",
            "\\theta": "-\\dfrac{\\left(b\\left(r - m\\right) + m^2\\cos\\theta\\right)\\sin\\theta}{D_2}"},
}}
SQUARED = {(METRIC, "point_masses")}
# Its values are printed through the squares, each power of D_1 and D_2 above the first in a coefficient
# written by its radicand, so the checker compares each with sympy's by their difference.
DIFFERENCED = {(METRIC, "point_masses")}
DIGITS = 40


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def reader(system):
    import verify_metrics as vm
    key = (METRIC, system)
    return vm.Reader(COORDS, SYSTEMS[system]["parameters"], (), held=HELD.get(key, ()), rates=RATES.get(key),
                     kept=ORDERS[key], squares=key in SQUARED)


def written(system, c):
    text = SYSTEMS[system]["line_element"]
    return text.replace("{c2}", "c^2" if c else "").replace("{c}", "c\\," if c else "")


def factored(e, theta):
    """A value factored with sin^2 written 1 - cos^2, so that 1 - 3 cos^2(theta) comes out as a factor,
    and (cos + 1)(cos - 1) written -sin^2."""
    s, c = sp.sin(theta), sp.cos(theta)
    e = e.replace(lambda p: p.is_Pow and p.base == s and p.exp.is_Integer and p.exp > 1,
                  lambda p: s ** (int(p.exp) % 2) * (1 - c ** 2) ** (int(p.exp) // 2))
    powers = {}
    for f in sp.Mul.make_args(sp.factor(e)):
        base, k = (f.base, f.exp) if f.is_Pow else (f, sp.Integer(1))
        powers[base] = powers.get(base, 0) + k
    k = min(powers.get(c + 1, 0), powers.get(c - 1, 0))
    if k > 0:
        powers[c + 1] -= k
        powers[c - 1] -= k
        powers[s] = powers.get(s, 0) + 2 * k
    return sp.Integer(-1) ** max(k, 0) * sp.Mul(*[base ** k for base, k in powers.items()])


def quasi_kerr_orders(a, eps, log, theta):
    """A value of the quasi-Kerr chart, a polynomial of second order with a counted first and epsilon
    second, written order by order: Schwarzschild's part, the part linear in a, the part in a^2 that
    Kerr's metric has, and the part in epsilon, which alone holds the logarithm."""
    import verify_metrics as vm

    def pretty(value):
        value = sp.sympify(value).replace(lambda e: isinstance(e, sp.log), lambda e: log)
        zeroth = value.subs({a: 0, eps: 0})
        first = sp.diff(value, a).subs({a: 0, eps: 0})
        second = sp.diff(value, a, 2).subs({a: 0, eps: 0}) / 2
        moment = sp.diff(value, eps).subs({a: 0, eps: 0})
        if vm.norm(value - zeroth - a * first - a ** 2 * second - eps * moment) != 0:
            raise AssertionError(f"{METRIC}/quasi_kerr: {value} is no polynomial of second order")
        terms = [(1, zeroth), (a, first), (a ** 2, second), (eps, moment)]
        return sp.Add(*[power * factored(part, theta) for power, part in terms if part != 0])

    return pretty


def point_mass_orders(mu, names, radicands, r, theta):
    """A value of Collins and Hughes's chart, a polynomial of first order in mu, written as
    Schwarzschild's part plus mu times the parts of the point at theta = 0, of the point at theta = pi,
    and of neither. Each term of the part of first order is taken over the common denominator on its
    own, so that it falls to the one point whose distance it holds, and each point's part is written
    by the powers of its distance, every coefficient reduced in r by the square of the distance, its
    radicand, and the higher power given the quotient; the part of the point at theta = pi is that of
    the point at theta = 0 with cos(theta) -> -cos(theta). The values so written equal the computed
    ones through the squares alone, which DIFFERENCED declares."""
    import verify_metrics as vm

    def by_powers(part, name, radicand):
        top, bottom = sp.fraction(sp.factor(sp.together(part)))
        poly = sp.Poly(sp.expand(top), name)
        coeffs = {k[0]: sp.expand(v) for k, v in zip(poly.monoms(), poly.coeffs())}
        highest = max(coeffs)
        for k in sorted(coeffs):
            if k + 2 <= highest:
                quotient, rest = sp.div(coeffs[k], radicand, r)
                coeffs[k] = rest
                coeffs[k + 2] = sp.expand(coeffs.get(k + 2, 0) + quotient)
        return sp.Add(*[factored(sp.cancel(name ** k * v / bottom), theta) for k, v in coeffs.items() if v != 0])

    def pretty(value):
        value = sp.sympify(value)
        zeroth = value.subs(mu, 0)
        first = sp.diff(value, mu).subs(mu, 0)
        if vm.norm(value - zeroth - mu * first) != 0:
            raise AssertionError(f"{METRIC}/point_masses: {value} is no polynomial of first order in mu")
        top, bottom = sp.fraction(sp.together(first))
        parts = {names[0]: 0, names[1]: 0, None: 0}
        for term in sp.Add.make_args(sp.expand(top)):
            term = sp.cancel(term / bottom)
            holds = [n for n in names if term.has(n)]
            parts[holds[0] if len(holds) == 1 else None] += term
        moment = sp.Add(*[by_powers(parts[n], n, radicand) for n, radicand in zip(names, radicands) if parts[n] != 0])
        if parts[None] != 0:
            moment += factored(sp.together(parts[None]), theta)
        terms = [(1, factored(zeroth, theta) if zeroth != 0 else 0), (mu, moment)]
        return sp.Add(*[power * part for power, part in terms if part != 0])

    return pretty


def reduced(probe, value):
    """A value with every derivative of D_1 and D_2 written by its rate, written as zero when it
    vanishes once their squares are written out."""
    import verify_metrics as vm
    # Cut to first order in mu, so that the metric and its inverse, which stand as the line element
    # writes them with their exponentials whole, compare as the polynomials the tensors are.
    written = probe.truncated(vm.norm(probe.by_rates(value)))
    if written.has(sp.exp):
        return written
    return sp.Integer(0) if probe.vanishes_by_squares(written) else written


def chart_spec(system):
    """One chart: its line element, the line element its tensors are computed from, the printer's
    order of names, and the check of the chart at points."""
    probe = reader(system)
    r, th = probe.symbol["r"], probe.symbol["\\theta"]
    m = probe.parameters["m"]
    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": COORDS, "domains": SYSTEMS[system]["domains"],
                   "parameters": SYSTEMS[system]["parameters"], "line_element": written(system, True)},
        "chart_line_element": written(system, False),
        "components": COMPONENTS[system],
        "check": lambda built: check(built, system),
    }
    if system == "quasi_kerr":
        a, eps = probe.parameters["a"], probe.parameters["epsilon"]
        log = sp.Symbol("L", positive=True)
        spec["printer"] = {"lead": [a, eps, log, r, m, sp.cos(th), sp.sin(th)], "rising": [eps, a],
                           "factors": [a, eps, log, m, r, sp.cos(th), sp.sin(th)]}
        spec["pretty"] = spec["bracketed"] = quasi_kerr_orders(a, eps, log, th)
    else:
        mu, b = probe.parameters["mu"], probe.parameters["b"]
        names = [probe.parameters["D_1"], probe.parameters["D_2"]]
        spec["printer"] = {"lead": [mu] + names + [r, m, b, sp.cos(th), sp.sin(th)], "rising": [mu]}
        radicands = [sp.expand(probe.held[n] ** 2) for n in names]
        spec["pretty"] = spec["bracketed"] = point_mass_orders(mu, names, radicands, r, th)
        spec["reduce"] = lambda value: reduced(probe, value)
    return spec


def points(symbols, seed, count=3):
    """`count` points of rationals for the given symbols, each set as the chart's domain asks."""
    rng = random.Random(seed)
    for _ in range(count):
        yield {s: sp.Rational(rng.randint(3, 40), rng.randint(7, 19)) for s in symbols}


def schwarzschild(r, th, m):
    f = 1 - 2 * m / r
    return sp.diag(-f, 1 / f, r ** 2, r ** 2 * sp.sin(th) ** 2)


def kerr(r, th, m, a):
    sigma, delta = r ** 2 + a ** 2 * sp.cos(th) ** 2, r ** 2 - 2 * m * r + a ** 2
    g = sp.zeros(4, 4)
    g[0, 0] = -(1 - 2 * m * r / sigma)
    g[0, 3] = g[3, 0] = -2 * m * a * r * sp.sin(th) ** 2 / sigma
    g[1, 1], g[2, 2] = sigma / delta, sigma
    g[3, 3] = (r ** 2 + a ** 2 + 2 * m * a ** 2 * r * sp.sin(th) ** 2 / sigma) * sp.sin(th) ** 2
    return g


def check(chart, system):
    import verify_metrics as vm
    name = f"{METRIC}/{system}"
    reader = chart.reader
    t, r, th, ph = chart.symbols
    m = reader.parameters["m"]
    zero = (lambda v: reduced(reader, v) == 0) if system == "point_masses" else (lambda v: v == 0)
    if not all(zero(value) for row in chart.geo.ricci_ll() for value in row):
        raise AssertionError(f"{name}: the Ricci tensor does not vanish to the order the chart keeps")
    g = chart.geo.g
    if system == "point_masses":
        mu, b = reader.parameters["mu"], reader.parameters["b"]
        if any(vm.norm(g[i, j].subs(mu, 0) - schwarzschild(r, th, m)[i, j]) != 0
               for i in range(4) for j in range(4)):
            raise AssertionError(f"{name}: at mu = 0 the chart is not Schwarzschild's")
        c = sp.cos(th)
        dist = [sp.sqrt(r ** 2 - 2 * m * r + b ** 2 + m ** 2 * c ** 2 + s * 2 * b * (r - m) * c) for s in (-1, 1)]
        psi = -mu / (2 * dist[0]) - mu / (2 * dist[1])
        laplace = sp.diff((r ** 2 - 2 * m * r) * sp.diff(psi, r), r) + sp.diff(sp.sin(th) * sp.diff(psi, th), th) / sp.sin(th)
        for at in points([r, th, m, b, mu], 11):
            at[m], at[b] = sp.Rational(1), sp.Rational(5, 2)
            at[r] = 2 + at[r]
            at[th] = at[th] / 3
            if abs(sp.N(laplace.xreplace(at), DIGITS)) > sp.Float("1e-30"):
                raise AssertionError(f"{name}: psi_1 does not solve Laplace's equation in Weyl's coordinates")
    else:
        a, eps = reader.parameters["a"], reader.parameters["epsilon"]
        if any(reader.truncated(g[i, j].subs(eps, 0) - kerr(r, th, m, a)[i, j]) != 0
               for i in range(4) for j in range(4)):
            raise AssertionError(f"{name}: at epsilon = 0 the chart is not Kerr's to the order it keeps")
        # Hartle and Thorne's Legendre functions of the second kind, their (A1) of 1968 as the live
        # hartle_thorne chart writes them: with q = epsilon m^2 and a = 0 their exterior is
        # Schwarzschild's plus 2 epsilon P_2 (A, A, B - A) in g_tt, g_rr and g_thetatheta.
        L = sp.log(r / (r - 2 * m))
        A = 15 * r * (r - 2 * m) / (16 * m ** 2) * L - 5 * (r - m) * (3 * r ** 2 - 6 * m * r - 2 * m ** 2) / (8 * m * r * (r - 2 * m))
        B = 5 * (3 * r ** 2 - 6 * m * r + m ** 2) / (4 * r * (r - 2 * m)) - 15 * (r - m) / (8 * m) * L
        p2 = (3 * sp.cos(th) ** 2 - 1) / 2
        f = 1 - 2 * m / r
        ht = sp.diag(-f * (1 + 2 * eps * A * p2), (1 - 2 * eps * A * p2) / f,
                     r ** 2 * (1 + 2 * eps * (B - A) * p2), r ** 2 * sp.sin(th) ** 2 * (1 + 2 * eps * (B - A) * p2))
        static = g.subs(a, 0)
        for at in points([r, th, m, eps], 13):
            at[m] = sp.Rational(1)
            at[r] = 2 + at[r]
            at[th] = at[th] / 3
            for i in range(4):
                if abs(sp.N((static[i, i] - ht[i, i]).xreplace(at), DIGITS)) > sp.Float("1e-30"):
                    raise AssertionError(f"{name}: at a = 0 the chart is not Hartle and Thorne's exterior "
                                         "with q = epsilon m^2")
