"""The chart of the slowly rotating black hole of dynamical Chern-Simons gravity: Yunes and Pretorius,
Phys. Rev. D 79, 084043 (2009), arXiv:0902.4669, their (2) to (7) for the theory, (35) for the scalar field,
(38) for the frame dragging and the metric that follows it, and (39) for the scalar's next correction, in
Boyer and Lindquist's coordinates with G = c = 1 there and the mass written here as the length m = GM/c^2:

    slow_rotation  ds^2 = -(1 - 2m/r) c^2dt^2 + dr^2/(1 - 2m/r) + r^2 dtheta^2 + r^2 sin^2(theta) dphi^2
                          - (4am/r) sin^2(theta) c dt dphi
                          + (5 xi a/(4 r^4))(1 + 12m/(7r) + 27m^2/(10r^2)) sin^2(theta) c dt dphi,
                   theta = (5/8)(alpha/beta)(a cos(theta)/(m r^2))(1 + 2m/r + 18m^2/(5r^2)),
                   xi = alpha^2/(beta kappa), kept to first order in the spin a, which vm.ORDERS declares.

The action is kappa R + (alpha/4) theta *RR - (beta/2)(nabla theta)^2 with kappa = 1/(16 pi G),
epsilon_{t r theta phi} = +sqrt(-g), *R^a_b^cd = (1/2) epsilon^cdef R^a_bef and *RR = *R^a_b^cd R^b_acd.
Its field equations are G_ab + (alpha/kappa) C_ab = T_ab/(2 kappa) with
C^ab = v_c epsilon^cde(a nabla_e R^b)_d + v_cd *R^d(ab)c, v_c = nabla_c theta, v_cd = nabla_c nabla_d theta,
T_ab = beta (v_a v_b - g_ab v^2/2), and beta Box theta = -(alpha/4) *RR.

check holds the chart at points, in forty digits or more and with no symbolic simplification: the field
equations at first order in a, beside a coupling a tenth too small, which has to fail; the whole metric's
residual, of second order in a, beside the metric with 5/8, 12/7 or 27/10 changed, whose residual is of first
order; the Pontryagin density of Kerr's metric at first order in a, 288 m^2 a cos(theta)/r^7, beside 287; the
scalar's equation, beside the scalar with 5/8 or 18/5 changed, and through first order in xi with (39), beside
(39) with 448 changed; Schwarzschild's metric at a = 0 for every coupling, beside a mass half again as large;
Kerr's metric to first order in a at xi = 0, beside the opposite spin; the frame dragging, weaker than Kerr's
for xi > 0, equal to Konno, Matsuyama and Tanda's, Prog. Theor. Phys. 122, 561 (2009), with
xi = l^2/(16 pi) and J = ma, and Lense and Thirring's far away; the horizon and the ergosurface at r = 2m;
and the scalar's dipole far away. chern_simons_slow_rotation.md beside this file records each step.
"""
import random

import mpmath
import sympy as sp

METRIC = "chern_simons_slow_rotation"
CHARTS = ("slow_rotation", "second_order")
NAMES = {"slow_rotation": "Boyer-Lindquist", "second_order": "Second Order in the Spin"}
COORDS = ["t", "r", "\\theta", "\\phi"]
# Yagi, Yunes and Tanaka's radial polynomials of (41) to (43), each a sum of powers of m/r.
SO_NAMES = [
    "\\Sigma = r^2 + a^2\\cos^2\\theta",
    "\\Delta = r^2 - 2mr + a^2",
    ("A_t = 1 + \\dfrac{m}{r} + \\dfrac{4474m^2}{4221r^2} - \\dfrac{2060m^3}{469r^3} + \\dfrac{1500m^4}{469r^4}"
     " - \\dfrac{2140m^5}{201r^5} + \\dfrac{9256m^6}{201r^6} - \\dfrac{5376m^7}{67r^7}"),
    "B_t = 1 + \\dfrac{100m}{r} + \\dfrac{194m^2}{r^2} + \\dfrac{2220m^3}{7r^3} - \\dfrac{1512m^4}{5r^4}",
    ("A_r = 1 + \\dfrac{1459m}{603r} + \\dfrac{20000m^2}{4221r^2} + \\dfrac{51580m^3}{1407r^3} - \\dfrac{7580m^4}{201r^4}"
     " - \\dfrac{22492m^5}{201r^5} - \\dfrac{40320m^6}{67r^6}"),
    ("B_r = 1 + \\dfrac{3m}{r} + \\dfrac{322m^2}{5r^2} + \\dfrac{198m^3}{5r^3} + \\dfrac{6276m^4}{175r^4}"
     " - \\dfrac{17496m^5}{25r^5}"),
    ("A_\\theta = 1 + \\dfrac{1420m}{603r} + \\dfrac{18908m^2}{4221r^2} + \\dfrac{1480m^3}{603r^3}"
     " + \\dfrac{22460m^4}{1407r^4} + \\dfrac{3848m^5}{201r^5} + \\dfrac{5376m^6}{67r^6}"),
]
PARAMETERS = {"slow_rotation": ["m", "a", "\\xi"], "second_order": ["m", "a", "\\xi"] + SO_NAMES}
DRAG = "\\dfrac{5\\xi a\\sin^2\\theta}{4r^4}\\left(1 + \\dfrac{12m}{7r} + \\dfrac{27m^2}{10r^2}\\right){c}dt\\,d\\phi"
P2 = "\\left(3\\cos^2\\theta - 1\\right)"
F = "\\left(1 - \\dfrac{2m}{r}\\right)"
LINES = {
    "slow_rotation": ("ds^2 = -" + F + "{c2}dt^2 + \\dfrac{dr^2}{1 - \\dfrac{2m}{r}}"
                      " + r^2d\\theta^2 + r^2\\sin^2\\theta\\,d\\phi^2 - \\dfrac{4am\\sin^2\\theta}{r}{c}dt\\,d\\phi + " + DRAG),
    "second_order": ("ds^2 = -\\left(1 - \\dfrac{2mr}{\\Sigma}\\right){c2}dt^2 - \\dfrac{4amr\\sin^2\\theta}{\\Sigma}{c}dt\\,d\\phi"
                     " + \\dfrac{\\Sigma}{\\Delta}dr^2 + \\Sigma\\,d\\theta^2 + \\left(r^2 + a^2"
                     " + \\dfrac{2a^2mr\\sin^2\\theta}{\\Sigma}\\right)\\sin^2\\theta\\,d\\phi^2 + " + DRAG +
                     " + \\dfrac{\\xi a^2}{m^3r^3}\\left(\\left(\\dfrac{201}{1792}A_t" + P2 + " - \\dfrac{5m^2}{384r^2}B_t\\right){c2}dt^2"
                     " + \\left(\\dfrac{201A_r" + P2 + "}{1792" + F + "} - \\dfrac{25mB_r}{384r" + F + "^2}\\right)dr^2"
                     " + \\dfrac{201}{1792}r^2A_\\theta" + P2 + "\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)\\right)"),
}
DOMAINS = {s: ["t \\in (-\\infty, \\infty)", "r \\in (2m, \\infty)", "\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]
           for s in CHARTS}
DOMAINS["slow_rotation"].append("r = 2m \\;\\text{(the horizon)}")
_DIMS = {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "a": "L", "\\xi": "L**4", "\\Sigma": "L**2",
         "\\Delta": "L**2", "A_t": "1", "B_t": "1", "A_r": "1", "B_r": "1", "A_\\theta": "1"}
DIMENSIONS = {(METRIC, s): {name.split(" = ")[0]: _DIMS[name.split(" = ")[0]] for name in COORDS + PARAMETERS[s]}
              for s in CHARTS}
# The first chart keeps the first order in a; the second counts a as second order and xi as first and keeps the
# fifth, which is a^2 and a^2 xi and drops a^3: every xi in its metric stands beside at least one power of a.
ORDERS = {(METRIC, "slow_rotation"): ({"a": 1}, 1), (METRIC, "second_order"): ({"a": 2, "xi": 1}, 5)}
KRETSCHMANN = "\\dfrac{48m^2}{r^6}"
# The second chart's A_theta is a letter with a command for its subscript, read whole as A_theta.
READ_WHOLE = {"A_\\theta"}
# The metric and inverse as the line element of the first chart writes them.
SR_DRAG = "\\dfrac{5\\xi a\\sin^2\\theta}{8r^4}\\left(1 + \\dfrac{12m}{7r} + \\dfrac{27m^2}{10r^2}\\right)"
SR_INVERSE_DRAG = ("\\dfrac{5\\xi a}{8r^5\\left(r - 2m\\right)}\\left(1 + \\dfrac{12m}{7r}"
                   " + \\dfrac{27m^2}{10r^2}\\right)")
COMPONENTS = {
    "slow_rotation": {
        "metric_components": {
            ("t", "t"): "-" + F, ("r", "r"): "\\dfrac{1}{1 - \\dfrac{2m}{r}}",
            ("t", "\\phi"): "-\\dfrac{2am\\sin^2\\theta}{r} + " + SR_DRAG,
            ("\\phi", "t"): "-\\dfrac{2am\\sin^2\\theta}{r} + " + SR_DRAG},
        "inverse_metric_components": {
            ("t", "t"): "-\\dfrac{1}{1 - \\dfrac{2m}{r}}", ("r", "r"): "1 - \\dfrac{2m}{r}",
            ("t", "\\phi"): "-\\dfrac{2am}{r^2\\left(r - 2m\\right)} + " + SR_INVERSE_DRAG,
            ("\\phi", "t"): "-\\dfrac{2am}{r^2\\left(r - 2m\\right)} + " + SR_INVERSE_DRAG,
            ("\\phi", "\\phi"): "\\dfrac{1}{r^2\\sin^2\\theta}"}},
    "second_order": {
        "metric_components": {
            ("t", "t"): ("-\\left(1 - \\dfrac{2mr}{\\Sigma}\\right) + \\dfrac{\\xi a^2}{m^3r^3}\\left(\\dfrac{201}{1792}A_t"
                         + P2 + " - \\dfrac{5m^2}{384r^2}B_t\\right)"),
            ("t", "\\phi"): "-\\dfrac{2amr\\sin^2\\theta}{\\Sigma} + " + SR_DRAG,
            ("\\phi", "t"): "-\\dfrac{2amr\\sin^2\\theta}{\\Sigma} + " + SR_DRAG,
            ("r", "r"): ("\\dfrac{\\Sigma}{\\Delta} + \\dfrac{\\xi a^2}{m^3r^3}\\left(\\dfrac{201A_r" + P2 + "}{1792" + F
                         + "} - \\dfrac{25mB_r}{384r" + F + "^2}\\right)"),
            ("\\theta", "\\theta"): "\\Sigma + \\dfrac{201\\xi a^2A_\\theta" + P2 + "}{1792m^3r}",
            ("\\phi", "\\phi"): ("\\left(r^2 + a^2 + \\dfrac{2a^2mr\\sin^2\\theta}{\\Sigma}\\right)\\sin^2\\theta"
                                 " + \\dfrac{201\\xi a^2A_\\theta" + P2 + "\\sin^2\\theta}{1792m^3r}")}},
}
# Yunes and Pretorius's coefficients: the metric's (38) and the scalar's (35).
METRIC_COEFFICIENTS = (sp.Rational(5, 8), sp.Rational(12, 7), sp.Rational(27, 10))
SCALAR_COEFFICIENTS = (sp.Rational(5, 8), sp.Integer(2), sp.Rational(18, 5))
# The scalar's next correction, their (39): -(25/448)(alpha xi a cos(theta)/(beta m^5 r^2)) times this series.
NEXT = (1, 2, sp.Rational(18, 5), sp.Rational(32, 5), sp.Rational(80, 7), sp.Rational(144, 7), sp.Rational(112, 5),
        sp.Rational(448, 25))
DIGITS = 40
TOLERANCE = sp.Float("1e-25")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def reader(system):
    import verify_metrics as vm
    return vm.Reader(COORDS, PARAMETERS[system], (), kept=ORDERS[(METRIC, system)])


def written(system, c):
    return LINES[system].replace("{c2}", "c^2" if c else "").replace("{c}", "c\\," if c else "")


def by_order(a, xi):
    """A value of the chart, a polynomial of first order in a whose part in a is linear in xi, written as
    Schwarzschild's part, the part Kerr's metric has at first order in a, and the part in a xi."""
    import verify_metrics as vm

    def pretty(value):
        value = sp.sympify(value)
        zeroth = value.subs(a, 0)
        first = sp.diff(value, a).subs(a, 0)
        kerr = first.subs(xi, 0)
        coupling = sp.diff(first, xi)
        if vm.norm(value - zeroth - a * kerr - a * xi * coupling) != 0:
            raise AssertionError(f"{METRIC}: {value} is no polynomial of first order in a, linear in xi there")
        terms = [(1, zeroth), (a, kerr), (a * xi, coupling)]
        return sp.Add(*[power * sp.factor(part) for power, part in terms if part != 0])

    return pretty


def angular(e, theta):
    """A value factored with every even power of sin(theta) written in cos(theta), so that Kerr's a^2 cos^2(theta)
    and Yagi, Yunes and Tanaka's 3 cos^2(theta) - 1 stand in cosines, and (cos + 1)(cos - 1) written back as -sin^2,
    as the bumpy black holes' quasi-Kerr chart writes its values."""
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


def by_orders(a, xi, theta):
    """A value of the second chart, a polynomial with a counted second and xi first through the fifth order, written
    as Schwarzschild's part, Kerr's parts in a and in a^2, and the parts in a xi and in a^2 xi."""
    import verify_metrics as vm

    def pretty(value):
        value = sp.sympify(value)
        parts = []
        for i, j in ((0, 0), (1, 0), (2, 0), (1, 1), (2, 1)):
            part = sp.diff(value, a, i, xi, j).subs({a: 0, xi: 0}) / sp.factorial(i)
            parts.append((a ** i * xi ** j, part))
        if vm.norm(value - sum(power * part for power, part in parts)) != 0:
            raise AssertionError(f"{METRIC}: {value} is no polynomial in a and a xi through a^2 xi")
        return sp.Add(*[power * angular(part, theta) for power, part in parts if part != 0])

    return pretty


def chart_spec(system):
    probe = reader(system)
    r, th = probe.symbol["r"], probe.symbol["\\theta"]
    m, a, xi = probe.parameters["m"], probe.parameters["a"], probe.parameters["xi"]
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": written(system, True)},
            "chart_line_element": written(system, False),
            "printer": {"lead": [a, xi, r, m, sp.cos(th), sp.sin(th)], "rising": [xi, a],
                        "factors": [a, xi, m, r, sp.cos(th), sp.sin(th)]},
            "components": COMPONENTS[system],
            "check": lambda chart: check(chart, system)}
    if system == "slow_rotation":
        spec["kretschmann"] = KRETSCHMANN
        spec["pretty"] = spec["bracketed"] = by_order(a, xi)
    else:
        spec["pretty"] = spec["bracketed"] = by_orders(a, xi, th)
    return spec


# -- the theory -------------------------------------------------------------------------------------

def scalar(r, th, m, a, alpha, beta, coefficients=SCALAR_COEFFICIENTS):
    """Yunes and Pretorius's (35), the scalar field at first order in a."""
    k, one, two = coefficients
    return k * alpha / beta * a * sp.cos(th) / (m * r ** 2) * (1 + one * m / r + two * m ** 2 / r ** 2)


def next_scalar(r, th, m, a, alpha, beta, xi, lead=sp.Rational(25, 448)):
    """Their (39), the scalar's correction of first order in xi."""
    series = sum(c * (m / r) ** k for k, c in enumerate(NEXT))
    return -lead * alpha * xi * a * sp.cos(th) / (beta * m ** 5 * r ** 2) * series


def levi_civita(root):
    """epsilon^{abcd} = -[abcd]/sqrt(-g), from epsilon_{t r theta phi} = +sqrt(-g)."""
    return lambda i, j, k, l: -sp.LeviCivita(i, j, k, l) / root


def dual_up(ginv, riemann, eps, n=4):
    """*R^{d a b c} = g^{a e} (1/2) epsilon^{b c f h} R^d_{e f h}, from R^a_{bcd}."""
    out = {}
    for d in range(n):
        for a_ in range(n):
            for b in range(n):
                for c in range(n):
                    out[(d, a_, b, c)] = sum(ginv[a_, e] * sp.Rational(1, 2) * eps(b, c, f, h) * riemann[d][e][f][h]
                                             for e in range(n) for f in range(n) for h in range(n)
                                             if len({b, c, f, h}) == 4 and ginv[a_, e] != 0 and riemann[d][e][f][h] != 0)
    return out


def pontryagin(riemann, eps, n=4):
    """*RR = *R^a_b^{cd} R^b_{acd} = (1/2) epsilon^{cdef} R^a_{bef} R^b_{acd}."""
    return sum(sp.Rational(1, 2) * eps(c, d, e, f) * riemann[a_][b][e][f] * riemann[b][a_][c][d]
               for a_ in range(n) for b in range(n) for c in range(n) for d in range(n)
               for e in range(n) for f in range(n)
               if len({c, d, e, f}) == 4 and riemann[a_][b][e][f] != 0 and riemann[b][a_][c][d] != 0)


def box(theta, g, ginv, root, X):
    n = len(X)
    return sum(sp.diff(root * sum(ginv[i, j] * sp.diff(theta, X[j]) for j in range(n)), X[i]) for i in range(n)) / root


def c_tensor_first_order(theta, g0, g0inv, gamma0, riemann0, eps, X):
    """C_ab of the scalar of first order in a on Schwarzschild's background: v_cd *R^{d(ab)c}, lowered.
    The term v_c epsilon^{cde(a} nabla_e R^{b)}_d is of second order, since the Ricci tensor vanishes at a = 0."""
    n = len(X)
    v = [sp.diff(theta, x) for x in X]
    vdd = [[sp.diff(theta, X[c], X[d]) - sum(gamma0[k][c][d] * v[k] for k in range(n)) for d in range(n)]
           for c in range(n)]
    star = dual_up(g0inv, riemann0, eps)
    up = sp.Matrix(n, n, lambda A, B: sum(vdd[c][d] * (star[(d, A, B, c)] + star[(d, B, A, c)]) / 2
                                          for c in range(n) for d in range(n)))
    return g0 * up * g0


# -- the checks ------------------------------------------------------------------------------------
#
# Each property is held at points, with no symbolic simplification, beside a control, a nearby false
# statement, which has to fail.

def _size(value, digits=DIGITS):
    return abs(complex(sp.N(value, digits)))


def _zero(value, what, tolerance=TOLERANCE, digits=DIGITS):
    size = _size(value, digits)
    if size > tolerance:
        raise AssertionError(f"{METRIC}: {what} fails, by {size}")


def _control(value, what, tolerance=TOLERANCE, digits=DIGITS):
    """A false statement that has to fail: the check beside it would pass anything if this one passed."""
    if _size(value, digits) <= tolerance:
        raise AssertionError(f"{METRIC}: the control {what} passes, so the check beside it proves nothing")


def _points(seed, chart, count=3):
    """Points outside the horizon, r = 2m + something, at an angle off the axis and off the equator, with the
    couplings alpha, beta and kappa drawn as well."""
    rng = random.Random(seed)
    t, r, th, ph = chart.symbols
    P = chart.reader.parameters
    for _ in range(count):
        m = sp.Rational(rng.randint(7, 40), 13)
        yield {P["m"]: m, P["a"]: sp.Rational(rng.randint(1, 30), 97), r: 2 * m + sp.Rational(rng.randint(1, 90), 11),
               th: sp.Rational(rng.randint(2, 38), 13), t: 0, ph: 0,
               "alpha": sp.Rational(rng.randint(3, 40), 17), "beta": sp.Rational(rng.randint(3, 40), 19),
               "kappa": sp.Rational(rng.randint(3, 40), 23)}


def _split(at, alpha, beta, kappa):
    """The chart's point and the couplings' values, with xi = alpha^2/(beta kappa)."""
    couplings = {alpha: at["alpha"], beta: at["beta"], kappa: at["kappa"]}
    return {k: v for k, v in at.items() if not isinstance(k, str)}, couplings


def check(chart, system):
    if system == "second_order":
        _second_order(chart)
        return
    alpha, beta, kappa = sp.symbols("alpha_CS beta_CS kappa_CS", positive=True)
    _field_equations(chart, alpha, beta, kappa)
    _whole_residual(chart)
    _scalar_equation(chart, alpha, beta)
    _special_cases(chart)
    _frame_dragging(chart)
    _horizon(chart)
    _dipole(chart, alpha, beta)


def _background(chart):
    """Schwarzschild's metric, its inverse, connection and Riemann tensor: the chart at a = 0."""
    a = chart.reader.parameters["a"]
    n = len(chart.symbols)
    g0 = chart.geo.g.subs(a, 0)
    g0inv = chart.geo.ginv.subs(a, 0)
    gamma = chart.geo.christoffel_ull()
    riemann = chart.geo.riemann_ulll()
    gamma0 = [[[sp.sympify(gamma[i][j][k]).subs(a, 0) for k in range(n)] for j in range(n)] for i in range(n)]
    riemann0 = [[[[sp.sympify(riemann[i][j][k][l]).subs(a, 0) for l in range(n)] for k in range(n)] for j in range(n)]
                for i in range(n)]
    return g0, g0inv, gamma0, riemann0


def _field_equations(chart, alpha, beta, kappa):
    """G_ab + (alpha/kappa) C_ab = T_ab/(2 kappa) at first order in a, from the chart's own Einstein tensor,
    with xi = alpha^2/(beta kappa); the control is xi a tenth too small."""
    t, r, th, ph = X = chart.symbols
    P = chart.reader.parameters
    m, a, xi = P["m"], P["a"], P["xi"]
    n = len(X)
    ricci = chart.geo.ricci_ll()
    for i in range(n):
        for j in range(n):
            if sp.sympify(ricci[i][j]).subs(a, 0) != 0:
                raise AssertionError(f"{METRIC}: the Ricci tensor at a = 0 is not zero in slot {i}{j}")
    g0, g0inv, gamma0, riemann0 = _background(chart)
    # -g = r^4 sin^2(theta) at a = 0, and g_t phi^2, the one term of the determinant that holds a, is of
    # second order, so sqrt(-g) = r^2 sin(theta) at first order.
    root = r ** 2 * sp.sin(th)
    eps = levi_civita(root)
    theta = scalar(r, th, m, a, alpha, beta)
    C = c_tensor_first_order(theta, g0, g0inv, gamma0, riemann0, eps, X)
    v = [sp.diff(theta, x) for x in X]
    v2 = sum(g0inv[i, j] * v[i] * v[j] for i in range(n) for j in range(n))
    T = sp.Matrix(n, n, lambda i, j: beta * (v[i] * v[j] - chart.geo.g[i, j] * v2 / 2))
    if any(T[i, j].subs(a, 0) != 0 or sp.diff(T[i, j], a).subs(a, 0) != 0 for i in range(n) for j in range(n)):
        raise AssertionError(f"{METRIC}: the scalar's stress tensor is not of second order in a")
    einstein = chart.geo.einstein_ll()
    print(f"{METRIC}: C_t phi = {sp.factor(C[0, 3])}", flush=True)
    for at in _points(91, chart):
        point, couplings = _split(at, alpha, beta, kappa)
        right = (couplings[alpha] ** 2 / (couplings[beta] * couplings[kappa]))
        for scale, test in ((1, _zero), (sp.Rational(9, 10), _control)):
            where = {**point, **couplings, xi: scale * right}
            worst = max(_size((sp.sympify(einstein[i][j]) + alpha / kappa * C[i, j]).subs(where))
                        for i in range(n) for j in range(i, n))
            test(worst, "the field equations G + (alpha/kappa) C = T/(2 kappa) at first order in a"
                 + (", with xi a tenth too small" if scale != 1 else ""))


def _exact_residual(g, theta, X, at, couplings, digits=50):
    """The largest slot of G_ab + (alpha/kappa) C_ab - T_ab/(2 kappa) for the whole metric g and scalar theta,
    every parameter given its value first, the coordinates kept until each tensor is formed, then evaluated
    at the point: no cut, no simplification."""
    alpha, beta, kappa = couplings
    n = len(X)
    pt = {x: at[x] for x in X}

    def num(e):
        return sp.N(sp.sympify(e).subs(pt), digits)

    det = g[0, 0] * g[3, 3] - g[0, 3] ** 2
    ginv = sp.zeros(n, n)
    ginv[0, 0], ginv[3, 3], ginv[0, 3] = g[3, 3] / det, g[0, 0] / det, -g[0, 3] / det
    ginv[3, 0] = ginv[0, 3]
    ginv[1, 1], ginv[2, 2] = 1 / g[1, 1], 1 / g[2, 2]
    root = sp.sqrt(-det * g[1, 1] * g[2, 2])
    dg = [[[sp.diff(g[i, j], x) for x in X] for j in range(n)] for i in range(n)]
    gamma = [[[sum(ginv[i, l] * (dg[l][j][k] + dg[l][k][j] - dg[j][k][l]) for l in range(n)) / 2 for k in range(n)]
              for j in range(n)] for i in range(n)]
    riemann = [[[[0] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(k + 1, n):
                    value = (sp.diff(gamma[i][j][l], X[k]) - sp.diff(gamma[i][j][k], X[l])
                             + sum(gamma[i][k][s] * gamma[s][j][l] - gamma[i][l][s] * gamma[s][j][k] for s in range(n)))
                    riemann[i][j][k][l], riemann[i][j][l][k] = value, -value
    ricci = [[sum(riemann[i][j][i][l] for i in range(n)) for l in range(n)] for j in range(n)]
    scalar_r = sum(ginv[j, l] * ricci[j][l] for j in range(n) for l in range(n))
    mixed = [[sum(ginv[b, s] * ricci[s][d] for s in range(n)) for d in range(n)] for b in range(n)]
    nabla = [[[num(sp.diff(mixed[b][d], X[e]) + sum(gamma[b][e][s] * mixed[s][d] - gamma[s][e][d] * mixed[b][s]
                                                     for s in range(n)))
               for e in range(n)] for d in range(n)] for b in range(n)]
    v = [sp.diff(theta, x) for x in X]
    vdd = [[num(sp.diff(theta, X[c], X[d]) - sum(gamma[k][c][d] * v[k] for k in range(n))) for d in range(n)]
           for c in range(n)]
    gn, gin, rootn = g.applyfunc(num), ginv.applyfunc(num), num(root)
    vn = [num(x) for x in v]
    rn = [[[[num(riemann[i][j][k][l]) if riemann[i][j][k][l] != 0 else 0 for l in range(n)] for k in range(n)]
           for j in range(n)] for i in range(n)]
    eps = levi_civita(rootn)
    star = dual_up(gin, rn, eps)
    up = sp.zeros(n, n)
    for A in range(n):
        for B in range(n):
            first = sum(vn[c] * (eps(c, d, e, A) * nabla[B][d][e] + eps(c, d, e, B) * nabla[A][d][e]) / 2
                        for c in range(n) for d in range(n) for e in range(n) if len({c, d, e, A}) == 4 or len({c, d, e, B}) == 4)
            second = sum(vdd[c][d] * (star[(d, A, B, c)] + star[(d, B, A, c)]) / 2 for c in range(n) for d in range(n))
            up[A, B] = first + second
    C = gn * up * gn
    v2 = sum(gin[i, j] * vn[i] * vn[j] for i in range(n) for j in range(n))
    worst = 0
    for i in range(n):
        for j in range(i, n):
            einstein = num(ricci[i][j] - g[i, j] * scalar_r / 2)
            T = beta * (vn[i] * vn[j] - gn[i, j] * v2 / 2)
            worst = max(worst, abs(einstein + alpha / kappa * C[i, j] - T / (2 * kappa)))
    return worst


def _whole_residual(chart):
    """The whole metric as printed and the scalar of (35), against the field equations with no cut: the residual
    is of second order in a, in the ratio 1 to 4 at a and 2a; each control, the metric with 5/8, 12/7 or 27/10
    changed, has a residual of first order, in the ratio 1 to 2."""
    X = t, r, th, ph = chart.symbols
    P = chart.reader.parameters
    m, a, xi = P["m"], P["a"], P["xi"]
    g = chart.geo.g
    kerr_part = g[0, 3].subs(xi, 0)
    coupling_part = g[0, 3] - kerr_part
    k, one, two = METRIC_COEFFICIENTS
    controls = {"5/8 as 5/9": kerr_part + coupling_part * sp.Rational(8, 9),
                "12/7 as 13/7": kerr_part + coupling_part + k * xi * a * sp.sin(th) ** 2 * m / (7 * r ** 5),
                "27/10 as 27/11": kerr_part + coupling_part
                + k * xi * a * sp.sin(th) ** 2 * (sp.Rational(27, 11) - two) * m ** 2 / r ** 6}
    for count, at in enumerate(_points(92, chart, 2)):
        alpha, beta, kappa = at["alpha"], at["beta"], at["kappa"]
        values = {m: at[m], xi: alpha ** 2 / (beta * kappa)}
        small = sp.Rational(1, 10 ** 10)
        cases = [("the whole metric", g[0, 3], 4)] + ([(f"the metric with {name}", value, 2)
                                                       for name, value in controls.items()] if count == 0 else [])
        for what, tphi, order in cases:
            sizes = []
            for spin in (small, 2 * small):
                whole = g.copy()
                whole[0, 3] = whole[3, 0] = tphi
                whole = whole.subs({**values, a: spin})
                theta = scalar(r, th, at[m], spin, alpha, beta)
                sizes.append(_exact_residual(whole, theta, X, at, (alpha, beta, kappa)))
            ratio = sizes[1] / sizes[0]
            if not (sizes[0] > 0 and abs(ratio - order) < sp.Float("1e-6")):
                raise AssertionError(f"{METRIC}: {what} leaves a residual that doubles by {ratio}, not {order}")
            print(f"{METRIC}: {what} leaves a residual of size {sp.N(sizes[0] / small ** (order // 2), 8)} "
                  f"a^{order // 2}", flush=True)


def _pontryagin_parts(chart, at):
    """*RR of the chart at one point, its part of zeroth order in a and its part of first order: the Riemann
    tensor is R0 + a R1, so *RR is R0 R0 plus a times the cross terms of R0 and R1, each evaluated at the point."""
    X = t, r, th, ph = chart.symbols
    a = chart.reader.parameters["a"]
    n = len(X)
    riemann = chart.geo.riemann_ulll()
    point = {k: v for k, v in at.items() if k != a}

    def num(e):
        return sp.N(sp.sympify(e).subs(point), DIGITS + 10)

    R0 = [[[[num(sp.sympify(riemann[i][j][k][l]).subs(a, 0)) for l in range(n)] for k in range(n)] for j in range(n)]
          for i in range(n)]
    R1 = [[[[num(sp.diff(sp.sympify(riemann[i][j][k][l]), a)) for l in range(n)] for k in range(n)] for j in range(n)]
          for i in range(n)]
    eps = levi_civita(num(r ** 2 * sp.sin(th)))
    terms = [(i, j, c, d, e, f) for i in range(n) for j in range(n) for c in range(n) for d in range(n)
             for e in range(n) for f in range(n) if len({c, d, e, f}) == 4]
    zeroth = sum(sp.Rational(1, 2) * eps(c, d, e, f) * R0[i][j][e][f] * R0[j][i][c][d] for i, j, c, d, e, f in terms)
    cross = sum(sp.Rational(1, 2) * eps(c, d, e, f) * (R0[i][j][e][f] * R1[j][i][c][d] + R1[i][j][e][f] * R0[j][i][c][d])
                for i, j, c, d, e, f in terms)
    return zeroth, cross


def _first_order_pontryagin(chart, at):
    """*RR of the chart at first order in a at one point."""
    zeroth, cross = _pontryagin_parts(chart, at)
    return zeroth + at[chart.reader.parameters["a"]] * cross


def _scalar_equation(chart, alpha, beta):
    """The Pontryagin density of Kerr's metric at first order in a, 288 m^2 a cos(theta)/r^7, beside 287;
    beta Box theta = -(alpha/4) *RR at xi = 0 for the scalar of (35), beside 5/8 as 5/9 and 18/5 as 17/5; and at
    xi > 0 with the correction of (39), so the scalar's equation is left wanting a term of first order in xi
    alone, which (39) supplies; the control is (39) with 448 as 449."""
    X = t, r, th, ph = chart.symbols
    P = chart.reader.parameters
    m, a, xi = P["m"], P["a"], P["xi"]
    g0, g0inv, _, _ = _background(chart)
    root = r ** 2 * sp.sin(th)
    kerr_density = 288 * m ** 2 * a * sp.cos(th) / r ** 7
    for at in _points(93, chart):
        point = {k: v for k, v in at.items() if not isinstance(k, str)}
        al, be = at["alpha"], at["beta"]
        density0 = _first_order_pontryagin(chart, {**point, xi: 0})
        _zero(density0 - kerr_density.subs(point), "*RR = 288 m^2 a cos(theta)/r^7 for Kerr's metric at first order")
        _control(density0 - (kerr_density * sp.Rational(287, 288)).subs(point), "*RR = 287 m^2 a cos(theta)/r^7")
        for coefficients, test, what in ((SCALAR_COEFFICIENTS, _zero, "the scalar of (35)"),
                                         ((sp.Rational(5, 9), 2, sp.Rational(18, 5)), _control, "the scalar with 5/9"),
                                         ((sp.Rational(5, 8), 2, sp.Rational(17, 5)), _control, "the scalar with 17/5")):
            theta = scalar(r, th, m, a, al, be, coefficients)
            residual = (be * box(theta, g0, g0inv, root, X)).subs(point) + al / 4 * density0
            test(residual, f"beta Box theta = -(alpha/4) *RR at xi = 0 for {what}")
        xi_value = al ** 2 / (be * sp.Rational(5, 7))
        density = _first_order_pontryagin(chart, {**point, xi: xi_value})
        for lead, test, what in ((sp.Rational(25, 448), _zero, "with (39)"), (sp.Rational(25, 449), _control,
                                                                              "with (39) at 25/449")):
            theta = scalar(r, th, m, a, al, be) + next_scalar(r, th, m, a, al, be, xi, lead)
            residual = (be * box(theta, g0, g0inv, root, X)).subs({**point, xi: xi_value}) + al / 4 * density
            test(residual, f"the scalar's equation through first order in xi {what}")


def _special_cases(chart):
    """At a = 0 the chart is Schwarzschild's metric for every xi, and its Pontryagin density vanishes, so a constant
    scalar solves the theory; the control is the mass half again as large. At xi = 0 it is Kerr's metric in Boyer
    and Lindquist's coordinates cut to first order in a; the control is the opposite spin."""
    X = t, r, th, ph = chart.symbols
    P = chart.reader.parameters
    m, a, xi = P["m"], P["a"], P["xi"]
    g = chart.geo.g
    n = len(X)

    def schwarzschild(mass):
        f = 1 - 2 * mass / r
        return sp.diag(-f, 1 / f, r ** 2, r ** 2 * sp.sin(th) ** 2)

    def kerr(spin):
        sigma, delta = r ** 2 + spin ** 2 * sp.cos(th) ** 2, r ** 2 - 2 * m * r + spin ** 2
        k = sp.zeros(n, n)
        k[0, 0] = -(1 - 2 * m * r / sigma)
        k[0, 3] = k[3, 0] = -2 * m * spin * r * sp.sin(th) ** 2 / sigma
        k[1, 1], k[2, 2] = sigma / delta, sigma
        k[3, 3] = (r ** 2 + spin ** 2 + 2 * m * spin ** 2 * r * sp.sin(th) ** 2 / sigma) * sp.sin(th) ** 2
        return k

    for at in _points(94, chart):
        point = {k: v for k, v in at.items() if not isinstance(k, str)}
        for x in (sp.Rational(3, 7), sp.Rational(41, 5)):
            here = {**point, a: 0, xi: x * point[m] ** 4}
            worst = max(_size((g[i, j] - schwarzschild(m)[i, j]).subs(here)) for i in range(n) for j in range(n))
            _zero(worst, "Schwarzschild's metric at a = 0")
            worst = max(_size((g[i, j] - schwarzschild(3 * m / 2)[i, j]).subs(here)) for i in range(n) for j in range(n))
            _control(worst, "Schwarzschild's metric at a = 0 with the mass half again as large")
            zeroth, cross = _pontryagin_parts(chart, here)
            _zero(zeroth, "*RR = 0 at a = 0")
            _control(cross, "*RR = 0 at first order in a")
        for spin, test in ((a, _zero), (-a, _control)):
            cut = [[chart.reader.truncated(kerr(spin)[i, j]) for j in range(n)] for i in range(n)]
            worst = max(_size((g[i, j].subs(xi, 0) - cut[i][j]).subs(point)) for i in range(n) for j in range(n))
            test(worst, "Kerr's metric to first order in a at xi = 0" + (" with the opposite spin" if spin != a else ""))


def _frame_dragging(chart):
    """omega = -g_t phi/g_phi phi at first order: Kerr's 2ma/r^3 less (5/8) xi a r^-6 (1 + 12m/(7r) + 27m^2/(10r^2)),
    so weaker than Kerr's for xi > 0, and equal to Konno, Matsuyama and Tanda's
    (2J/r^3)(1 - l^2 (70r^2 + 120mr + 189m^2)/(3584 pi m r^5)) with xi = l^2/(16 pi) and J = ma; far away it is
    Lense and Thirring's 2ma/r^3, so the angular momentum is Kerr's. Controls: a stronger dragging, 3585 for
    3584, and 2ma/r^3 at r = 2m + 1."""
    X = t, r, th, ph = chart.symbols
    P = chart.reader.parameters
    m, a, xi = P["m"], P["a"], P["xi"]
    g = chart.geo.g
    omega = chart.reader.truncated(-g[0, 3] / g[3, 3])
    kerr = 2 * m * a / r ** 3
    ell2 = 16 * sp.pi * xi

    def konno(k):
        return 2 * m * a / r ** 3 * (1 - ell2 * (70 * r ** 2 + 120 * m * r + 189 * m ** 2) / (k * sp.pi * m * r ** 5))

    for at in _points(95, chart):
        point = {k: v for k, v in at.items() if not isinstance(k, str)}
        here = {**point, xi: at["alpha"] ** 2 / (at["beta"] * at["kappa"])}
        weaker = sp.N((kerr - omega).subs(here), DIGITS)
        if not weaker > 0:
            raise AssertionError(f"{METRIC}: the frame dragging is not weaker than Kerr's for xi > 0, by {weaker}")
        if sp.N((omega - kerr).subs(here), DIGITS) > 0:
            raise AssertionError(f"{METRIC}: the control, a dragging stronger than Kerr's, passes")
        _zero((omega - konno(3584)).subs(here), "omega = Konno, Matsuyama and Tanda's with xi = l^2/(16 pi), J = ma")
        _control((omega - konno(3585)).subs(here), "Konno, Matsuyama and Tanda's omega with 3585")
        # Yagi, Yunes and Tanaka's (45): at r = 2m, omega = (a/(4m^2))(1 - (709/7168) xi/m^4) at first order in a.
        for k, test in ((709, _zero), (710, _control)):
            horizon = a / (4 * m ** 2) * (1 - sp.Rational(k, 7168) * xi / m ** 4)
            test((omega - horizon).subs({**here, r: 2 * point[m]}), f"omega at r = 2m with {k}/7168")
        far = {**here, r: 10 ** 9 * point[m]}
        _zero((omega / kerr - 1).subs(far), "omega = 2ma/r^3 far away", sp.Float("1e-20"))
        _control((omega / kerr - 1).subs({**here, r: 2 * point[m] + 1}), "omega = 2ma/r^3 near the horizon",
                 sp.Float("1e-20"))


def _horizon(chart):
    """g^rr and g_tt vanish at r = 2m at first order in a, so the horizon and the ergosurface stand where
    Schwarzschild's horizon does, as Yunes and Pretorius's Sec. IV says; the controls are r = 2m + 1/7."""
    X = t, r, th, ph = chart.symbols
    m = chart.reader.parameters["m"]
    grr = chart.reader.truncated(chart.geo.ginv[1, 1])
    gtt = chart.reader.truncated(chart.geo.g[0, 0])
    for at in _points(96, chart):
        point = {k: v for k, v in at.items() if not isinstance(k, str)}
        for value, what in ((grr, "g^rr"), (gtt, "g_tt")):
            _zero(value.subs({**point, r: 2 * point[m]}), f"{what} = 0 at r = 2m")
            _control(value.subs({**point, r: 2 * point[m] + sp.Rational(1, 7)}), f"{what} = 0 at r = 2m + 1/7")


def _dipole(chart, alpha, beta):
    """Far away r^2 theta tends to (5/8)(alpha/beta) a cos(theta)/m, a dipole; the control is 5/16."""
    X = t, r, th, ph = chart.symbols
    P = chart.reader.parameters
    m, a = P["m"], P["a"]
    theta = scalar(r, th, m, a, alpha, beta)
    for at in _points(97, chart):
        point = {k: v for k, v in at.items() if not isinstance(k, str)}
        here = {**point, alpha: at["alpha"], beta: at["beta"], r: 10 ** 12 * point[m]}
        for k, test in ((sp.Rational(5, 8), _zero), (sp.Rational(5, 16), _control)):
            dipole = k * alpha / beta * a * sp.cos(th) / m
            test((r ** 2 * theta / dipole - 1).subs(here), f"r^2 theta = ({k})(alpha/beta) a cos(theta)/m far away",
                 sp.Float("1e-10"))


# -- the second chart -------------------------------------------------------------------------------

def _orders_le(value, a, xi, highest_a):
    """The part of a value at xi = 0 through the power highest_a of a."""
    value = sp.sympify(value).subs(xi, 0)
    return sum(a ** k * sp.diff(value, a, k).subs(a, 0) / sp.factorial(k) for k in range(highest_a + 1))


def _second_order(chart):
    """Yagi, Yunes and Tanaka's metric, (40) to (44), with Kerr's metric whole and the tensors cut through second
    order in a and first in xi: the field equations, beside the metric with a coefficient changed; Kerr's metric at
    xi = 0 and the first chart through first order in a; no term of second order in a in the Pontryagin density,
    so the scalar field is unchanged at that order; the horizon of (55) and the ergosurface of (56), beside 916
    and 2837."""
    _so_field_equations(chart)
    _so_special_cases(chart)
    _so_parity(chart)
    _so_horizon(chart)


def _einstein_at(g, X, at, digits=80):
    """The Einstein tensor of the whole metric g at one point, by the Ricci tensor of fluid_gravity.ricci_at."""
    from fluid_gravity import ricci_at
    g0, R = ricci_at(g, X, at, digits)
    gi = g0 ** -1
    n = len(X)
    scalar_r = sum(gi[i, j] * R[i, j] for i in range(n) for j in range(n))
    return [[R[i, j] - g0[i, j] * scalar_r / 2 for j in range(n)] for i in range(n)]


def _so_field_equations(chart):
    """G_ab + xi C^_ab - (xi/2) T^_ab = 0 through second order in a and first in xi, where C^ and T^ are the C-tensor
    and the stress tensor of the scalar with alpha/beta = 1, theta^ = (5/8)(a cos(theta)/(m r^2))(1 + 2m/r
    + 18m^2/(5r^2)), so that (alpha/kappa) C = xi C^ and T/(2 kappa) = (xi/2) T^. C^ needs the metric only through
    first order in a and xi = 0, and T^ Schwarzschild's. The controls are the metric with 201/1792 in g_tt as
    201/1793 and 25/384 in g_rr as 25/385, each the published Einstein tensor plus the linear change on
    Schwarzschild's metric, which has to leave a residual."""
    X = t, r, th, ph = chart.symbols
    P = chart.reader.parameters
    m, a, xi = P["m"], P["a"], P["xi"]
    n = len(X)
    g, ginv = chart.geo.g, chart.geo.ginv
    gamma, riemann = chart.geo.christoffel_ull(), chart.geo.riemann_ulll()
    g1 = g.applyfunc(lambda e: _orders_le(e, a, xi, 1))
    g1inv = ginv.applyfunc(lambda e: _orders_le(e, a, xi, 1))
    g0, g0inv = g.subs(a, 0), ginv.subs(a, 0)
    gamma1 = [[[_orders_le(gamma[i][j][k], a, xi, 1) for k in range(n)] for j in range(n)] for i in range(n)]
    riemann1 = [[[[_orders_le(riemann[i][j][k][l], a, xi, 1) for l in range(n)] for k in range(n)] for j in range(n)]
                for i in range(n)]
    eps = levi_civita(r ** 2 * sp.sin(th))
    hat = scalar(r, th, m, a, 1, 1)
    v = [sp.diff(hat, x) for x in X]
    vdd = [[sp.diff(hat, X[c], X[d]) - sum(gamma1[k][c][d] * v[k] for k in range(n)) for d in range(n)] for c in range(n)]
    star = dual_up(g1inv, riemann1, eps)
    up = sp.Matrix(n, n, lambda A, B: sum(vdd[c][d] * (star[(d, A, B, c)] + star[(d, B, A, c)]) / 2
                                          for c in range(n) for d in range(n)))
    C = g1 * up * g1
    v2 = sum(g0inv[i, j] * v[i] * v[j] for i in range(n) for j in range(n))
    T = sp.Matrix(n, n, lambda i, j: v[i] * v[j] - g0[i, j] * v2 / 2)
    einstein = chart.geo.einstein_ll()
    Pc = 3 * sp.cos(th) ** 2 - 1
    u = m / r
    controls = {
        "201/1793 in g_tt": (0, 0, xi * a ** 2 / (m ** 3 * r ** 3) * (sp.Rational(201, 1793) - sp.Rational(201, 1792))
                             * Pc * (1 + u + sp.Rational(4474, 4221) * u ** 2 - sp.Rational(2060, 469) * u ** 3
                                     + sp.Rational(1500, 469) * u ** 4 - sp.Rational(2140, 201) * u ** 5
                                     + sp.Rational(9256, 201) * u ** 6 - sp.Rational(5376, 67) * u ** 7)),
        "25/385 in g_rr": (1, 1, -xi * a ** 2 / (m ** 3 * r ** 3) * (sp.Rational(25, 385) - sp.Rational(25, 384)) * u
                           / (1 - 2 * u) ** 2 * (1 + 3 * u + sp.Rational(322, 5) * u ** 2 + sp.Rational(198, 5) * u ** 3
                                                  + sp.Rational(6276, 175) * u ** 4 - sp.Rational(17496, 25) * u ** 5)),
    }
    for count, at in enumerate(_points(101, chart)):
        point = {k: vv for k, vv in at.items() if not isinstance(k, str)}
        xi_value = sp.Rational(at["alpha"].p, at["beta"].p) * point[m] ** 4
        here = {**point, xi: xi_value}
        without_a = {k: vv for k, vv in here.items() if k != a}
        worst = 0
        for i in range(n):
            for j in range(i, n):
                c_poly = sp.expand(sp.N(C[i, j].subs(without_a), DIGITS + 20))
                c_cut = sum(c_poly.coeff(a, k) * point[a] ** k for k in (1, 2))
                value = (sp.sympify(einstein[i][j]).subs(here) + xi_value * c_cut
                         - xi_value / 2 * T[i, j].subs(here))
                worst = max(worst, _size(value))
        _zero(worst, "G + xi C^ - (xi/2) T^ = 0 through second order in a and first in xi")
        if count == 0:
            schwarzschild = g0.subs({m: point[m]})
            for what, (i, j, change) in controls.items():
                bumped = schwarzschild.copy()
                eps_ = sp.Rational(1, 10 ** 30)
                bumped[i, j] += eps_ * change.subs({m: point[m], a: point[a], xi: xi_value})
                at_point = {r: point[r], th: point[th], t: 0, ph: 0}
                base = _einstein_at(schwarzschild, X, at_point)
                moved = _einstein_at(bumped, X, at_point)
                shift = max(abs(moved[k][l] - base[k][l]) / mpmath.mpf(sp.N(eps_, 40)) for k in range(n) for l in range(n))
                _control(sp.Float(shift, 30), f"the field equations with {what}")


def _so_special_cases(chart):
    """At xi = 0 the chart is Kerr's metric in Boyer and Lindquist's coordinates through second order in a, the order
    the tensors are cut at; through first order in a it is the first chart's metric. The controls are the opposite spin and the first chart with 5/9 for 5/8."""
    X = t, r, th, ph = chart.symbols
    P = chart.reader.parameters
    m, a, xi = P["m"], P["a"], P["xi"]
    g = chart.geo.g
    n = len(X)
    sigma, delta = r ** 2 + a ** 2 * sp.cos(th) ** 2, r ** 2 - 2 * m * r + a ** 2

    def kerr(spin):
        s2, d2 = r ** 2 + spin ** 2 * sp.cos(th) ** 2, r ** 2 - 2 * m * r + spin ** 2
        k = sp.zeros(n, n)
        k[0, 0] = -(1 - 2 * m * r / s2)
        k[0, 3] = k[3, 0] = -2 * m * spin * r * sp.sin(th) ** 2 / s2
        k[1, 1], k[2, 2] = s2 / d2, s2
        k[3, 3] = (r ** 2 + spin ** 2 + 2 * m * spin ** 2 * r * sp.sin(th) ** 2 / s2) * sp.sin(th) ** 2
        return k

    def first_chart(k):
        f = 1 - 2 * m / r
        drag = -2 * a * m * sp.sin(th) ** 2 / r + k * xi * a * sp.sin(th) ** 2 / r ** 4 * (1 + sp.Rational(12, 7) * m / r
                                                                                           + sp.Rational(27, 10) * m ** 2 / r ** 2)
        h = sp.diag(-f, 1 / f, r ** 2, r ** 2 * sp.sin(th) ** 2)
        h[0, 3] = h[3, 0] = drag
        return h

    for at in _points(102, chart):
        point = {k: vv for k, vv in at.items() if not isinstance(k, str)}
        for spin, test in ((a, _zero), (-a, _control)):
            worst = max(_size((g[i, j].subs(xi, 0) - chart.reader.truncated(kerr(spin)[i, j])).subs(point))
                        for i in range(n) for j in range(n))
            test(worst, "Kerr's metric at xi = 0 through second order in a" + (" with the opposite spin" if spin != a else ""))
        here = {**point, xi: sp.Rational(5, 3) * point[m] ** 4}
        for k, test in ((sp.Rational(5, 8), _zero), (sp.Rational(5, 9), _control)):
            worst = 0
            for i in range(n):
                for j in range(n):
                    value = sp.sympify(g[i, j])
                    cut = value.subs(a, 0) + a * sp.diff(value, a).subs(a, 0)
                    worst = max(worst, _size((cut - first_chart(k)[i, j]).subs(here)))
            test(worst, f"the first chart through first order in a, with {k}")


def _so_parity(chart):
    """The Pontryagin density has no term of second order in a, at xi = 0: the cross terms of the Riemann tensor's
    parts R0, R1 and R2 cancel, so the scalar field gains nothing at that order. The control is the part of first
    order, which does not vanish."""
    X = t, r, th, ph = chart.symbols
    P = chart.reader.parameters
    m, a, xi = P["m"], P["a"], P["xi"]
    n = len(X)
    riemann = chart.geo.riemann_ulll()
    for at in _points(103, chart, 2):
        point = {k: vv for k, vv in at.items() if not isinstance(k, str) and k != a}

        def part(k):
            return [[[[sp.N((sp.diff(sp.sympify(riemann[i][j][q][l]).subs(xi, 0), a, k).subs(a, 0)
                             / sp.factorial(k)).subs(point), DIGITS + 10) for l in range(n)] for q in range(n)]
                     for j in range(n)] for i in range(n)]

        R0, R1, R2 = part(0), part(1), part(2)
        eps = levi_civita(sp.N((r ** 2 * sp.sin(th)).subs(point), DIGITS + 10))
        terms = [(i, j, c, d, e, f) for i in range(n) for j in range(n) for c in range(n) for d in range(n)
                 for e in range(n) for f in range(n) if len({c, d, e, f}) == 4]

        def density(A, B):
            return sum(sp.Rational(1, 2) * eps(c, d, e, f) * A[i][j][e][f] * B[j][i][c][d] for i, j, c, d, e, f in terms)

        _zero(density(R0, R2) + density(R1, R1) + density(R2, R0), "*RR has no term in a^2")
        _control(density(R0, R1) + density(R1, R0), "*RR has no term in a")


def _so_horizon(chart):
    """Yagi, Yunes and Tanaka's (55): g_tt g_phi phi - g_t phi^2 vanishes at r_H = m + sqrt(m^2 - a^2)
    - (915/28672) xi a^2/m^5 through second order in a and first in xi; and their (56): g_tt vanishes at
    r = m + sqrt(m^2 - a^2 cos^2(theta)) - (915/28672)(xi a^2/m^5)(1 + (2836/915) sin^2(theta)). The controls
    are 916/28672 and 2837/915."""
    X = t, r, th, ph = chart.symbols
    P = chart.reader.parameters
    m, a, xi = P["m"], P["a"], P["xi"]
    g = chart.geo.g
    rng = random.Random(104)
    for _ in range(2):
        mm, angle = sp.Rational(rng.randint(7, 40), 13), sp.Rational(rng.randint(2, 38), 13)
        fixed = {m: mm, th: angle}
        spins = {a: sp.Rational(rng.randint(1, 30), 97), xi: sp.Rational(rng.randint(1, 30), 23) * mm ** 4}
        lapse = (g[0, 0] * g[3, 3] - g[0, 3] ** 2).subs(fixed)
        tt = g[0, 0].subs(fixed)
        for k, test in ((915, _zero), (916, _control)):
            horizon = mm + sp.sqrt(mm ** 2 - a ** 2) - sp.Rational(k, 28672) * xi * a ** 2 / mm ** 5
            test(chart.reader.truncated(lapse.subs(r, horizon)).subs(spins),
                 f"g_tt g_phi phi - g_t phi^2 = 0 at the horizon with {k}")
        for k, test in ((2836, _zero), (2837, _control)):
            ergo = (mm + sp.sqrt(mm ** 2 - a ** 2 * sp.cos(angle) ** 2)
                    - sp.Rational(915, 28672) * xi * a ** 2 / mm ** 5 * (1 + sp.Rational(k, 915) * sp.sin(angle) ** 2))
            test(chart.reader.truncated(tt.subs(r, ergo)).subs(spins), f"g_tt = 0 on the ergosurface with {k}/915")
