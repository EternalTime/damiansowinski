"""The charts of Lim's spike solution, Class. Quantum Grav. 25, 045014 (2008), arXiv:0710.0628, in his
coordinates (tau, x, y, z) of the timelike area gauge, his (1),

    ds^2 = L^2 (e^((lambda + tau)/2) (-e^(-2 tau) dtau^2 + dx^2) + e^(-tau) (e^P (dy + Q dz)^2 + e^(-P) dz^2)),

which is the logarithmic chart of the gowdy page with x on the whole real line, every coordinate a pure number and
the length L the scale:

    spike        his (33)-(35) as Lim, Andersson, Garfinkle, and Pretorius print them in Phys. Rev. D 79, 123526
                 (2009), arXiv:0904.1546, Appendix A, with f = w e^tau x / cosh(w tau),
                 P = 2 tau - ln cosh(w tau) - ln(1 + f^2) - ln(2 Q_0),
                 Q = -Q_0 w (e^(-2 tau) + 2 (w tanh(w tau) - 1) x^2) + Q_2,
                 lambda = 4 ln cosh(w tau) + 2 ln(1 + f^2) - (w^2 + 4) tau + lambda_2;
    bianchi_ii   the vacuum Bianchi type II solution from which it is generated, his (24)-(26),
                 P = tau - ln cosh(w tau) - ln(2 Q_0),  Q = 2 Q_0 w x + Q_1,
                 lambda = 2 ln cosh(w tau) - (w^2 + 1) tau + lambda_1.

Q_0, Q_1, Q_2, lambda_1 and lambda_2 are constants of the coordinates (Heinzle, Uggla, and Lim, Phys. Rev. D 86,
104049 (2012), their (42)), fixed here at 2 Q_0 = 1 and Q_1 = Q_2 = lambda_1 = lambda_2 = 0, and w > 0 loses nothing,
since w -> -w is y -> -y (their footnote 9). The singularity is at tau -> +infinity.

chart_check holds each chart, at points in forty digits and never symbolically, to the vacuum equations, to its
Killing vectors (d_y and d_z, and for the type II solution d_x - w z d_y, with the algebra of Bianchi type II), to
orbits of area L^2 e^(-tau) orthogonal to the plane of (tau, x), to Q varying, so that the solution is not polarised,
and to whether its Kretschmann scalar depends on x. The spike chart is held as well to the generating sequence: the
inversion, Lim's (6), applied to the type II solution gives the false spike, and the Gowdy-to-Ernst transformation,
his (7), applied to the false spike gives the chart's P and the two derivatives of its Q; and to the Kasner states the
source names along x = 0 and away from it, early and late, read from d_tau P, and to a Kretschmann scalar that grows
without bound toward the singularity. Every property is run beside a control, a nearby false statement, which has to
fail. lim_spike.md beside this file records each step.
"""
import random

import sympy as sp

METRIC = "lim_spike"
CHARTS = ("spike", "bianchi_ii")
NAMES = {"spike": "Spike Solution", "bianchi_ii": "Bianchi Type II Solution"}
COORDS = ["\\tau", "x", "y", "z"]
F_DEF = "f = \\dfrac{w\\,e^{\\tau}x}{\\cosh(w\\tau)}"
Q_DEF = "Q = -\\dfrac{w}{2}\\left(e^{-2\\tau} + 2\\left(w\\tanh(w\\tau) - 1\\right)x^2\\right)"
PARAMETERS = {"spike": ["L", "w", F_DEF, Q_DEF], "bianchi_ii": ["L", "w"]}
ONE_PLUS_F2 = "\\left(1 + f^2\\right)"
LINES = {
    "spike": ("ds^2 = L^2\\left(" + ONE_PLUS_F2 + "\\cosh^2(w\\tau)\\,e^{-(w^2 + 3)\\tau/2}\\left(-e^{-2\\tau}d\\tau^2"
              " + dx^2\\right) + \\dfrac{e^{\\tau}\\left(dy + Q\\,dz\\right)^2}{" + ONE_PLUS_F2 + "\\cosh(w\\tau)} + "
              + ONE_PLUS_F2 + "e^{-3\\tau}\\cosh(w\\tau)\\,dz^2\\right)"),
    "bianchi_ii": ("ds^2 = L^2\\left(\\cosh(w\\tau)\\,e^{-w^2\\tau/2}\\left(-e^{-2\\tau}d\\tau^2 + dx^2\\right)"
                   " + \\dfrac{\\left(dy + wx\\,dz\\right)^2}{\\cosh(w\\tau)} + e^{-2\\tau}\\cosh(w\\tau)\\,dz^2\\right)"),
}
# The spike's metric and its inverse in Lim's f and Q, which the printer would write out in tanh(w tau).
_BLOCK = "\\left(1 + f^2\\right)\\cosh(w\\tau)"
SPIKE_METRIC = {
    ("\\tau", "\\tau"): "-L^2\\left(1 + f^2\\right)e^{-(w^2 + 7)\\tau/2}\\cosh^2(w\\tau)",
    ("x", "x"): "L^2\\left(1 + f^2\\right)e^{-(w^2 + 3)\\tau/2}\\cosh^2(w\\tau)",
    ("y", "y"): "\\dfrac{L^2e^{\\tau}}{" + _BLOCK + "}",
    ("y", "z"): "\\dfrac{L^2Q\\,e^{\\tau}}{" + _BLOCK + "}",
    ("z", "y"): "\\dfrac{L^2Q\\,e^{\\tau}}{" + _BLOCK + "}",
    ("z", "z"): "L^2\\left(\\dfrac{Q^2e^{\\tau}}{" + _BLOCK + "} + \\left(1 + f^2\\right)e^{-3\\tau}\\cosh(w\\tau)\\right)"}
SPIKE_INVERSE = {
    ("\\tau", "\\tau"): "-\\dfrac{e^{(w^2 + 7)\\tau/2}}{L^2\\left(1 + f^2\\right)\\cosh^2(w\\tau)}",
    ("x", "x"): "\\dfrac{e^{(w^2 + 3)\\tau/2}}{L^2\\left(1 + f^2\\right)\\cosh^2(w\\tau)}",
    ("y", "y"): "\\dfrac{1}{L^2}\\left(\\left(1 + f^2\\right)e^{-\\tau}\\cosh(w\\tau) + \\dfrac{Q^2e^{3\\tau}}{" + _BLOCK + "}\\right)",
    ("y", "z"): "-\\dfrac{Q\\,e^{3\\tau}}{L^2" + _BLOCK + "}",
    ("z", "y"): "-\\dfrac{Q\\,e^{3\\tau}}{L^2" + _BLOCK + "}",
    ("z", "z"): "\\dfrac{e^{3\\tau}}{L^2" + _BLOCK + "}"}
# The type II solution's metric and its inverse, which the printer would write with tanh^2(w tau) - 1 in place of
# 1/cosh^2(w tau).
SEED_METRIC = {
    ("\\tau", "\\tau"): "-L^2e^{-(w^2 + 4)\\tau/2}\\cosh(w\\tau)",
    ("x", "x"): "L^2e^{-w^2\\tau/2}\\cosh(w\\tau)",
    ("y", "y"): "\\dfrac{L^2}{\\cosh(w\\tau)}",
    ("y", "z"): "\\dfrac{L^2wx}{\\cosh(w\\tau)}",
    ("z", "y"): "\\dfrac{L^2wx}{\\cosh(w\\tau)}",
    ("z", "z"): "L^2\\left(\\dfrac{w^2x^2}{\\cosh(w\\tau)} + e^{-2\\tau}\\cosh(w\\tau)\\right)"}
SEED_INVERSE = {
    ("\\tau", "\\tau"): "-\\dfrac{e^{(w^2 + 4)\\tau/2}}{L^2\\cosh(w\\tau)}",
    ("x", "x"): "\\dfrac{e^{w^2\\tau/2}}{L^2\\cosh(w\\tau)}",
    ("y", "y"): "\\dfrac{1}{L^2}\\left(\\cosh(w\\tau) + \\dfrac{w^2x^2e^{2\\tau}}{\\cosh(w\\tau)}\\right)",
    ("y", "z"): "-\\dfrac{wx\\,e^{2\\tau}}{L^2\\cosh(w\\tau)}",
    ("z", "y"): "-\\dfrac{wx\\,e^{2\\tau}}{L^2\\cosh(w\\tau)}",
    ("z", "z"): "\\dfrac{e^{2\\tau}}{L^2\\cosh(w\\tau)}"}
REALS = " \\in (-\\infty, \\infty)"
DOMAINS = {
    "spike": [c + REALS for c in COORDS] + ["x = 0 \\;\\text{(the spike)}",
                                            "\\tau \\to \\infty \\;\\text{(the singularity)}"],
    "bianchi_ii": [c + REALS for c in COORDS] + ["\\tau \\to \\infty \\;\\text{(the singularity)}"],
}
_DIMS = {"\\tau": "1", "x": "1", "y": "1", "z": "1", "L": "L", "w": "1", "f": "1", "Q": "1"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS + ["L", "w"] + (["f", "Q"] if s == "spike" else [])}
              for s in CHARTS}
DIGITS = 40
TOLERANCE = sp.Float("1e-25")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


# -- printing ---------------------------------------------------------------------------------------

_T, _C, _E, _M, _F, _FS = sp.symbols("_T _C _E _M _F _f", positive=True)


def hyperbolic(tau, x, w, spike):
    """A `pretty` that writes a value the checker hands back in exponentials of tau and w tau as Lim writes his
    functions: in tanh(w tau), a power of cosh(w tau), one exponential of tau, and, on the spike, Lim's
    f = w e^tau x / cosh(w tau) in place of x and 1 + f^2 by its name. e^(w tau) is cosh(w tau)(1 + tanh(w tau)),
    and every even power of cosh(w tau) is written out by cosh^2 = 1/(1 - tanh^2), so that between tanh(w tau),
    f, e^tau and e^(w^2 tau) no relation is left and the value factors freely; (1 - tanh)^a (1 + tanh)^a is then
    cosh^(-2a) again, and the exponentials of tau are gathered into one, e^((a w^2 + b) tau)."""

    def generators(value):
        swap = {}
        for atom in value.atoms(sp.exp):
            # A part of the exponent free of tau, as 2 ln w, is written out as the power it is.
            terms = sp.Add.make_args(sp.expand(atom.args[0]))
            free = sp.Add(*[term for term in terms if not term.has(tau)])
            rate = sp.expand(sp.Add(*[term for term in terms if term.has(tau)]) / tau)
            if rate.has(tau):
                raise ValueError(f"{METRIC}: the exponent of {atom} is not linear in tau")
            poly = sp.Poly(rate, w)
            if poly.degree() > 2:
                raise ValueError(f"{METRIC}: the exponent of {atom} is of degree {poly.degree()} in w")
            a, b, c = (poly.coeff_monomial(w ** i) for i in (2, 1, 0))
            swap[atom] = sp.exp(sp.logcombine(free, force=True)) * _M ** a * (_C * (1 + _T)) ** b * _E ** c
        value = value.xreplace(swap)
        return value.subs(x, _FS * _C / (w * _E)) if spike else value

    def even_powers_out(value):
        top, bottom = sp.fraction(sp.together(value))

        def out(p):
            return sp.expand(p).replace(
                lambda e: e.is_Pow and e.base == _C and e.exp.is_Integer and abs(e.exp) > 1,
                lambda e: _C ** (e.exp % 2) * (1 - _T ** 2) ** (-(e.exp // 2)))
        return sp.factor(sp.together(out(top) / out(bottom)))

    def pretty(value):
        u = even_powers_out(generators(sp.sympify(value).rewrite(sp.exp)))
        rest, minus, plus, f_minus, f_plus = sp.Integer(1), 0, 0, 0, 0
        for factor in sp.Mul.make_args(u):
            base, power = factor.as_base_exp()
            if spike and sp.expand(base - (1 + _FS ** 2)) == 0:
                rest *= _F ** power
            elif sp.expand(base - (1 + _T)) == 0:
                plus += power
            elif sp.expand(base - (1 - _T)) == 0:
                minus += power
            elif sp.expand(base - (_T - 1)) == 0:
                minus += power
                rest *= (-1) ** power
            elif spike and sp.expand(base - (_FS + 1)) == 0:
                f_plus += power
            elif spike and sp.expand(base - (_FS - 1)) == 0:
                f_minus += power
            elif spike and sp.expand(base - (1 - _FS)) == 0:
                f_minus += power
                rest *= (-1) ** power
            else:
                rest *= factor
        both = min(minus, plus) if minus > 0 and plus > 0 else max(minus, plus) if minus < 0 and plus < 0 else 0
        rest *= _C ** (-2 * both) * (1 - _T) ** (minus - both) * (1 + _T) ** (plus - both)
        pair = (min(f_minus, f_plus) if f_minus > 0 and f_plus > 0
                else max(f_minus, f_plus) if f_minus < 0 and f_plus < 0 else 0)
        rest *= (_FS ** 2 - 1) ** pair * (_FS - 1) ** (f_minus - pair) * (_FS + 1) ** (f_plus - pair)
        # One exponential of tau, e^((a w^2 + b) tau), its exponent factored.
        a = b = sp.Integer(0)
        kept = sp.Integer(1)
        for factor in sp.Mul.make_args(rest):
            base, power = factor.as_base_exp()
            if base == _M:
                a += power
            elif base == _E:
                b += power
            else:
                kept *= factor
        kept = kept.xreplace({_C: sp.cosh(w * tau), _T: sp.tanh(w * tau)})
        kept = kept.subs({_E: sp.exp(tau), _M: sp.exp(w ** 2 * tau)})
        if a == 0 and b == 0:
            return kept
        return kept * EXPONENTIALS[(sp.Rational(a), sp.Rational(b))][0]
    return pretty


def exponential_text(a, b):
    """e^((a w^2 + b) tau) as the line element writes its exponentials, e^{-(w^2 + 3)\\tau/2}: the exponent over one
    denominator, its sign in front of the bracket and tau after it."""
    den = sp.ilcm(sp.Rational(a).q, sp.Rational(b).q)
    A, B = int(a * den), int(b * den)
    sign = "-" if (A < 0 or (A == 0 and B < 0)) else ""
    A, B = (-A, -B) if sign else (A, B)
    over = "" if den == 1 else "/" + str(den)
    if A == 0:
        return "e^{" + sign + ("" if B == 1 else str(B)) + "\\tau" + over + "}"
    head = ("" if A == 1 else str(A)) + "w^2"
    if B == 0:
        return "e^{" + sign + head + "\\tau" + over + "}"
    return "e^{" + sign + "(" + head + (" + " if B > 0 else " - ") + str(abs(B)) + ")\\tau" + over + "}"


# Every exponential e^((a w^2 + b) tau) a value of the charts can hold, a in halves from -1 to 1 and b in halves from
# -15 to 15, as a placeholder the printer writes with its own text, so that each sits after the other factors.
EXPONENTIALS = {}
for _a in range(-2, 3):
    for _b in range(-30, 31):
        if _a or _b:
            _key = (sp.Rational(_a, 2), sp.Rational(_b, 2))
            EXPONENTIALS[_key] = (sp.Symbol(f"_X{_a + 2}_{_b + 30}", positive=True), exponential_text(*_key))


def chart_spec(system):
    import verify_metrics as vm

    probe = vm.Reader(COORDS, PARAMETERS[system], ())
    tau, x = probe.symbol["\\tau"], probe.symbol["x"]
    w = probe.parameters["w"]
    spike = system == "spike"
    L = probe.parameters["L"]
    printer = {"lead": [_FS, x, w, L], "factors": [L, w, _FS, x], "flip": False, "arguments": {w * tau: "w\\tau"}}
    printer["overrides"] = {symbol: text for symbol, text in EXPONENTIALS.values()}
    if spike:
        printer["named"] = {_F: "1 + f^2"}
        printer["overrides"][_FS] = "f"
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": LINES[system]},
            "chart_line_element": LINES[system],
            "printer": printer,
            "pretty": hyperbolic(tau, x, w, spike),
            "check": lambda chart: chart_check(chart, system)}
    spec["components"] = ({"metric_components": SPIKE_METRIC, "inverse_metric_components": SPIKE_INVERSE} if spike
                          else {"metric_components": SEED_METRIC, "inverse_metric_components": SEED_INVERSE})
    return spec


# -- the checks ------------------------------------------------------------------------------------

def _points(symbols, count, seed):
    """Rational points, tau in [-1, 3/2], x in [-3/2, 3/2], w in [3/10, 3] and L in [1/2, 2], drawn from a seeded
    generator so that every run checks the same points."""
    tau, x, w, L = symbols
    rng = random.Random(seed)
    return [{tau: sp.Rational(rng.randint(-100, 150), 100), x: sp.Rational(rng.randint(-150, 150), 100),
             w: sp.Rational(rng.randint(30, 300), 100), L: sp.Rational(rng.randint(50, 200), 100)}
            for _ in range(count)]


def _value(expr, point):
    return sp.N(sp.sympify(expr).subs(point), DIGITS)


def _vanishes(expr, points):
    entries = list(expr) if isinstance(expr, sp.MatrixBase) else [expr]
    return all(abs(_value(e, p)) < TOLERANCE for e in entries if e != 0 for p in points)


def _require(expr, points, what):
    if not _vanishes(expr, points):
        raise AssertionError(f"{METRIC}: {what} fails")


def _control(expr, points, what):
    """A false statement that has to fail: the check beside it would pass anything if this one passed."""
    if _vanishes(expr, points):
        raise AssertionError(f"{METRIC}: the control {what} passes, so the check beside it proves nothing")


def gowdy_functions(g, tau, L):
    """P, Q and lambda of Lim's (1) read off a metric of that form."""
    P = sp.log(g[2, 2] / L ** 2) + tau
    Q = g[2, 3] / g[2, 2]
    lam = 2 * sp.log(g[1, 1] / L ** 2) - tau
    return P, Q, lam


def lie(g, xi, x):
    """(L_xi g)_ab = xi^c d_c g_ab + g_cb d_a xi^c + g_ac d_b xi^c."""
    n = len(x)
    return sp.Matrix(n, n, lambda a, b: sum(xi[c] * sp.diff(g[a, b], x[c]) + g[c, b] * sp.diff(xi[c], x[a])
                                            + g[a, c] * sp.diff(xi[c], x[b]) for c in range(n)))


def bracket(u, v, x):
    return [sum(u[c] * sp.diff(v[a], x[c]) - v[c] * sp.diff(u[a], x[c]) for c in range(len(x))) for a in range(len(x))]


def _ricci(g, x):
    import verify_metrics as vm
    geo = vm.Geometry(g, x, 10 ** 6)
    ricci = geo.ricci_ll()
    return sp.Matrix(4, 4, lambda a, b: vm._at(ricci, (a, b)))


def chart_check(chart, system):
    g, X, P = chart.geo.g, chart.symbols, chart.reader.parameters
    tau, x, y, z = X
    w, L = P["w"], P["L"]
    points = _points((tau, x, w, L), 4, 2008)

    # Vacuum: every component of the Ricci tensor vanishes. The control multiplies the plane of (tau, x) by
    # e^(tau/7), lambda -> lambda + 2 tau/7, and Einstein's equations fail.
    import verify_metrics as vm
    computed = chart.geo.ricci_ll()
    _require(sp.Matrix(4, 4, lambda a, b: vm._at(computed, (a, b))), points, "R_ab = 0")
    tilted = sp.Matrix(g)
    tilted[0, 0], tilted[1, 1] = g[0, 0] * sp.exp(tau / 7), g[1, 1] * sp.exp(tau / 7)
    _control(_ricci(tilted, X), points[:2], "R_ab = 0 with lambda + 2 tau/7")

    # Two commuting Killing vectors d_y and d_z, whose orbits are orthogonal to the plane of (tau, x) and have area
    # L^2 e^(-tau) per unit of y and z, so that tau is Lim's time of the area gauge.
    if g.has(y) or g.has(z):
        raise AssertionError(f"{METRIC}: the metric depends on y or z")
    for a in (0, 1):
        for b in (2, 3):
            if g[a, b] != 0:
                raise AssertionError(f"{METRIC}: the orbits of d_y and d_z are not orthogonal to the plane of (tau, x)")
    area = g[2, 2] * g[3, 3] - g[2, 3] ** 2
    _require(area - L ** 4 * sp.exp(-2 * tau), points, "an orbit of area L^2 e^(-tau)")
    _control(area - L ** 4 * sp.exp(-tau), points, "an orbit of area L^2 e^(-tau/2)")
    _require(g[0, 0] + sp.exp(-2 * tau) * g[1, 1], points, "g_tautau = -e^(-2 tau) g_xx")
    Pf, Qf, lam = gowdy_functions(g, tau, L)
    # The twist Q varies, so that the solution is not polarised.
    _control(sp.diff(Qf, x), points, "d_x Q = 0")

    if system == "bianchi_ii":
        # The third Killing vector d_x - w z d_y, and the algebra of Bianchi type II, [xi_3, d_z] = w d_y.
        xi3 = [0, 1, -w * z, 0]
        _require(lie(g, xi3, X), points, "the Killing vector d_x - w z d_y")
        _control(lie(g, [0, 1, 0, 0], X), points, "d_x as a Killing vector")
        if [sp.expand(c) for c in bracket(xi3, [0, 0, 0, 1], X)] != [0, 0, w, 0]:
            raise AssertionError(f"{METRIC}: [d_x - w z d_y, d_z] is not w d_y")
        # Homogeneous: the Kretschmann scalar is the same at every x.
        K = chart.geo.kretschmann()
        _require(K - K.subs(x, x + 1), points, "a Kretschmann scalar independent of x")
        _require(Pf - (tau - sp.log(sp.cosh(w * tau))), points, "Lim's (24) with 2 Q_0 = 1")
        _require(Qf - w * x, points, "Lim's (25) with 2 Q_0 = 1 and Q_1 = 0")
        return

    # -- the spike --
    # The generating sequence from the type II solution, Lim's (24) and (25) with 2 Q_0 = 1 and Q_1 = 0: the
    # inversion (6) gives the false spike, Pf_hat = P + ln(Q^2 + e^(-2P)) and Qf_hat = -Q/(Q^2 + e^(-2P)); the
    # Gowdy-to-Ernst transformation (7) gives P = tau - Pf_hat, d_x Q = -e^(2 Pf_hat) d_tau Qf_hat and
    # d_tau Q = -e^(2 (Pf_hat - tau)) d_x Qf_hat.
    P2, Q2 = tau - sp.log(sp.cosh(w * tau)), w * x
    false_P = P2 + sp.log(Q2 ** 2 + sp.exp(-2 * P2))
    false_Q = -Q2 / (Q2 ** 2 + sp.exp(-2 * P2))
    _require(Pf - (tau - false_P), points, "P = tau - P of the false spike")
    _control(Pf - (tau + false_P), points, "P = tau + P of the false spike")
    dx_Q = -sp.exp(2 * false_P) * sp.diff(false_Q, tau)
    dt_Q = -sp.exp(2 * (false_P - tau)) * sp.diff(false_Q, x)
    _require(sp.diff(Qf, x) - dx_Q, points, "d_x Q from the Gowdy-to-Ernst transformation")
    _require(sp.diff(Qf, tau) - dt_Q, points, "d_tau Q from the Gowdy-to-Ernst transformation")
    _control(4 * sp.diff(Qf, x) - dx_Q, points, "d_x of 4Q from the Gowdy-to-Ernst transformation")
    # The false spike as the 2009 appendix prints it, P = -tau + ln cosh(w tau) + ln(1 + f^2).
    f = w * sp.exp(tau) * x / sp.cosh(w * tau)
    _require(false_P - (-tau + sp.log(sp.cosh(w * tau)) + sp.log(1 + f ** 2)), points, "the false spike's P")
    _control(false_P - (-tau + sp.log(sp.cosh(w * tau)) - sp.log(1 + f ** 2)), points,
             "the false spike's P with -ln(1 + f^2)")
    # lambda from the quadrature of Lim's (4) and (5).
    dP, dQ = (sp.diff(Pf, tau), sp.diff(Pf, x)), (sp.diff(Qf, tau), sp.diff(Qf, x))
    e2P = sp.exp(2 * Pf)
    _require(sp.diff(lam, tau) + dP[0] ** 2 + e2P * dQ[0] ** 2 + sp.exp(-2 * tau) * (dP[1] ** 2 + e2P * dQ[1] ** 2),
             points, "d_tau lambda by Lim's (4)")
    _require(sp.diff(lam, x) + 2 * (dP[0] * dP[1] + e2P * dQ[0] * dQ[1]), points, "d_x lambda by Lim's (5)")
    _control(sp.diff(lam, tau) + 1 + dP[0] ** 2 + e2P * dQ[0] ** 2
             + sp.exp(-2 * tau) * (dP[1] ** 2 + e2P * dQ[1] ** 2), points, "d_tau lambda by Lim's (4) less 1")

    # The Kasner states, read from d_tau P where e^(2P) (d_tau Q)^2 has fallen away: w + 2 early at every x; late,
    # 2 - w on x = 0, and away from it 2 - w for w > 1 and w for 0 < w < 1; and, far from x = 0 with w > 1, -w and
    # w in between. Each is held to within 10^-6 and beside it the neighbouring state fails.
    def state(at_w, at_tau, at_x):
        point = {w: at_w, tau: at_tau, x: at_x, L: 1}
        rate, twist = _value(dP[0], point), _value(e2P * dQ[0] ** 2, point)
        if abs(twist) > sp.Float("1e-6"):
            raise AssertionError(f"{METRIC}: e^(2P) (d_tau Q)^2 = {twist} at {point}, so no Kasner state")
        return rate

    big = sp.Integer(10) ** 20
    for at_w, at_tau, at_x, want in (
            (sp.Rational(3, 2), -40, 1, sp.Rational(7, 2)), (sp.Rational(1, 2), -40, 1, sp.Rational(5, 2)),
            (sp.Rational(3, 2), 40, 0, sp.Rational(1, 2)), (sp.Rational(1, 2), 40, 0, sp.Rational(3, 2)),
            (sp.Rational(3, 2), 200, 1, sp.Rational(1, 2)), (sp.Rational(1, 2), 200, 1, sp.Rational(1, 2)),
            (sp.Rational(1, 3), 200, 1, sp.Rational(1, 3)),
            (sp.Rational(3, 2), -10, big, -sp.Rational(3, 2)), (sp.Rational(3, 2), 20, big, sp.Rational(3, 2)),
            (sp.Rational(3, 2), 400, big, sp.Rational(1, 2))):
        rate = state(at_w, at_tau, at_x)
        if abs(rate - want) > sp.Float("1e-6"):
            raise AssertionError(f"{METRIC}: the Kasner state at w = {at_w}, tau = {at_tau}, x = {at_x} is {rate}, "
                                 f"not {want}")
    if abs(state(sp.Rational(1, 3), 200, 1) - sp.Rational(5, 3)) < sp.Float("1e-6"):
        raise AssertionError(f"{METRIC}: the control, the state 2 - w away from x = 0 for w = 1/3, passes")

    # Inhomogeneous: the Kretschmann scalar depends on x, Lim's section 5, and grows without bound toward the
    # singularity on x = 0 and away from it; the control is that it is the same at x and x + 1.
    K = chart.geo.kretschmann()
    _control(K - K.subs(x, x + 1), points, "a Kretschmann scalar independent of x")
    for at_w in (sp.Rational(3, 2), sp.Rational(1, 2)):
        for at_x in (0, 1):
            values = [abs(_value(K, {w: at_w, tau: t, x: at_x, L: 1})) for t in (10, 20, 40)]
            if not (values[0] * 10 ** 6 < values[1] and values[1] * 10 ** 6 < values[2]):
                raise AssertionError(f"{METRIC}: the Kretschmann scalar at w = {at_w}, x = {at_x} does not grow "
                                     f"toward the singularity: {values}")
