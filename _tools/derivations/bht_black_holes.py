"""The charts of the black holes, soliton, kink, and wormhole of Bergshoeff, Hohm, and Townsend's massive
gravity at its special point, m^2 = lambda. bht_black_holes.md beside this file records each chart's source
and every drawing decision.

Every chart is in the signature (-,+,+), with x^0 = ct, so the chart's t is ct and every c dt below is dt.
The source is Oliva, Tempo, and Troncoso, JHEP 2009(07) 011, arXiv 0905.1545 (OTT):

    static     OTT (24), f = r^2/l^2 + br - mu, at m^2 = lambda = -1/(2l^2), their (12)-(13).
    soliton    OTT (50), with their a written alpha and their dimensionless time written ct/l.
    kink       OTT (56), l^2 outside the bracket of dz^2 and e^{2z} dphi^2 as their (55) and the massless
               BTZ hole at a = 0 require, with their a = r_+/l of the extremal hole, r_+ = -bl^2/2,
               written -bl/2.
    wormhole   OTT (49), l^2 outside the bracket of dz^2 and rho_0^2 cosh^2 z dphi^2, as their neck of
               radius rho_0 l requires.
    de_sitter  OTT (57), f = -r^2/l^2 + br - mu, at m^2 = lambda = 1/(2l^2).
    flat       OTT (70), f = br - mu, at lambda = m^2 = 0, where the field equations times m^2 are
               K_mn = 0.

The checks hold each chart, at rational points in forty digits, to OTT's field equations (9) with K_mn their
(10), G_mn + lambda g_mn - K_mn/(2m^2) = 0, and to a vanishing Cotton tensor, their conformal flatness; each
with a control that must fail (m^2 off the special point by a tenth, and the metric function changed); and
to the Ricci scalar each convention prints."""
import sympy as sp

METRIC = "bht_black_holes"
CHARTS = ("static", "soliton", "kink", "wormhole", "de_sitter", "flat")
NAMES = {"static": "Static", "soliton": "Gravitational soliton", "kink": "Gravitational kink",
         "wormhole": "Wormhole", "de_sitter": "Positive cosmological constant", "flat": "Vanishing cosmological constant"}

F_ADS = "\\dfrac{r^2}{l^2} + br - \\mu"
F_DS = "-\\dfrac{r^2}{l^2} + br - \\mu"
F_FLAT = "br - \\mu"
XI = "\\left(1 - \\dfrac{a^2}{l^2}\\right)^{1/2}"


def _static_line(f, c2):
    return ("ds^2 = -\\left(" + f + "\\right)" + c2 + "dt^2 + \\dfrac{dr^2}{" + f + "} + r^2d\\phi^2")


SYSTEMS = {
    "static": {"coords": ["t", "r", "\\phi"], "parameters": ["l", "b", "\\mu"],
               "domains": ["t \\in (-\\infty, \\infty)", "r \\in (0, \\infty)", "\\phi \\in [0, 2\\pi)",
                           "r = r_\\pm \\;\\text{(the horizons)}"],
               "line": lambda c2, c1: _static_line(F_ADS, c2)},
    "soliton": {"coords": ["t", "\\rho", "\\phi"], "parameters": ["l", "\\alpha"],
                "domains": ["t \\in (-\\infty, \\infty)", "\\rho \\in [0, \\infty)", "\\phi \\in [0, 2\\pi)"],
                "line": lambda c2, c1: ("ds^2 = -(\\alpha + \\cosh\\rho)^2" + c2 + "dt^2"
                                        " + l^2\\left(d\\rho^2 + \\sinh^2\\rho\\,d\\phi^2\\right)")},
    "kink": {"coords": ["t", "z", "\\phi"], "parameters": ["l", "b"],
             "domains": ["t \\in (-\\infty, \\infty)", "z \\in (-\\infty, \\infty)", "\\phi \\in (-\\infty, \\infty)"],
             "line": lambda c2, c1: ("ds^2 = -\\left(e^z - \\dfrac{bl}{2}\\right)^2" + c2 + "dt^2"
                                     " + l^2\\left(dz^2 + e^{2z}d\\phi^2\\right)")},
    "wormhole": {"coords": ["t", "z", "\\phi"], "parameters": ["l", "\\rho_0"],
                 "domains": ["t \\in (-\\infty, \\infty)", "z \\in (-\\infty, \\infty)", "\\phi \\in [0, 2\\pi)",
                             "z = 0 \\;\\text{(the neck)}"],
                 "line": lambda c2, c1: ("ds^2 = -" + c2 + "dt^2"
                                         " + l^2\\left(dz^2 + \\rho_0^2\\cosh^2z\\,d\\phi^2\\right)")},
    "de_sitter": {"coords": ["t", "r", "\\phi"], "parameters": ["l", "b", "\\mu"],
                  "domains": ["t \\in (-\\infty, \\infty)", "r \\in (0, \\infty)", "\\phi \\in [0, 2\\pi)",
                              "r = r_+ \\;\\text{(the event horizon)}", "r = r_{++} \\;\\text{(the cosmological horizon)}"],
                  "line": lambda c2, c1: _static_line(F_DS, c2)},
    "flat": {"coords": ["t", "r", "\\phi"], "parameters": ["b", "\\mu"],
             "domains": ["t \\in (-\\infty, \\infty)", "r \\in (0, \\infty)", "\\phi \\in [0, 2\\pi)",
                         "r = r_+ \\;\\text{(the horizon)}"],
             "line": lambda c2, c1: _static_line(F_FLAT, c2)},
}

_T = {"t": "T", "\\phi": "1"}
DIMENSIONS = {
    (METRIC, "static"): {**_T, "r": "L", "l": "L", "b": "1/L", "\\mu": "1"},
    (METRIC, "soliton"): {**_T, "\\rho": "1", "l": "L", "\\alpha": "1"},
    (METRIC, "kink"): {**_T, "z": "1", "l": "L", "b": "1/L"},
    (METRIC, "wormhole"): {**_T, "z": "1", "l": "L", "\\rho_0": "1"},
    (METRIC, "de_sitter"): {**_T, "r": "L", "l": "L", "b": "1/L", "\\mu": "1"},
    (METRIC, "flat"): {**_T, "r": "L", "b": "1/L", "\\mu": "1"},
}

# The couplings of each chart, (lambda, m^2) in l; None for the flat chart, which solves K_mn = 0.
COUPLINGS = {"static": -1, "soliton": -1, "kink": -1, "wormhole": -1, "de_sitter": 1, "flat": None}


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


# The Ricci scalar as each convention prints it, which the printer checks against the computed one.
RICCI = {
    "static": "-\\dfrac{6}{l^2} - \\dfrac{2b}{r}",
    "de_sitter": "\\dfrac{6}{l^2} - \\dfrac{2b}{r}",
    "flat": "-\\dfrac{2b}{r}",
    "soliton": "-\\dfrac{2\\left(\\alpha + 3\\cosh\\rho\\right)}{l^2\\left(\\alpha + \\cosh\\rho\\right)}",
    "kink": "-\\dfrac{2\\left(6e^z - bl\\right)}{l^2\\left(2e^z - bl\\right)}",
    "wormhole": "-\\dfrac{2}{l^2}",
}
# The coordinate whose sinh and cosh a chart's metric holds, written back from exponentials.
HYPERBOLIC = {"soliton": "\\rho", "wormhole": "z"}
KRETSCHMANN = {
    "soliton": "\\dfrac{4\\left(\\alpha^2 + 2\\alpha\\cosh\\rho + 3\\cosh^2\\rho\\right)}{l^4\\left(\\alpha + \\cosh\\rho\\right)^2}",
}


def cosh_pretty(x):
    """A `pretty` that writes a value the checker hands back in exponentials of x as A(cosh x) + sinh x B(cosh x),
    every even power of sinh x written out by sinh^2 = cosh^2 - 1, each part cancelled and factored, and every
    (cosh x - 1)^k (cosh x + 1)^k written back as sinh^{2k} x, so that a factor alpha + cosh x of the soliton's
    g_tt stays as the line element writes it and is not multiplied by its conjugate."""
    S, C = sp.symbols("_S _C", positive=True)

    def split(p):
        poly = sp.Poly(sp.expand(p), S)
        even, odd = 0, 0
        for (k,), coeff in poly.terms():
            term = coeff * (C ** 2 - 1) ** (k // 2)
            if k % 2:
                odd += term
            else:
                even += term
        return sp.expand(even), sp.expand(odd)

    def squares(e):
        e = sp.factor(e)
        if e == 0:
            return e
        parts = sp.Mul.make_args(e)
        power = {}
        for f in parts:
            base, k = (f.base, f.exp) if f.is_Pow else (f, 1)
            if sp.expand(base - (C - 1)) == 0 or sp.expand(base - (C + 1)) == 0:
                power[sp.expand(base)] = k
        if len(power) == 2 and len(set(power.values())) == 1:
            k = next(iter(power.values()))
            e = sp.Mul(*[f for f in parts if sp.expand(f.base if f.is_Pow else f) not in power]) * S ** (2 * k)
        return e

    def pretty(value):
        v = sp.sympify(value)
        v = v.replace(lambda e: isinstance(e, sp.exp) and sp.expand(e.args[0] / x).is_Integer,
                      lambda e: (S + C) ** sp.expand(e.args[0] / x))
        v = v.subs({sp.sinh(x): S, sp.cosh(x): C})
        num, den = sp.fraction(sp.together(v))
        nA, nB = split(num)
        dA, dB = split(den)
        if dB != 0:
            nA, nB = sp.expand(nA * dA - (C ** 2 - 1) * nB * dB), sp.expand(nB * dA - nA * dB)
            dA = sp.expand(dA ** 2 - (C ** 2 - 1) * dB ** 2)
        out = squares(sp.cancel(nA / dA)) + S * squares(sp.cancel(nB / dA))
        return out.subs({S: sp.sinh(x), C: sp.cosh(x)})
    return pretty


def chart_spec(system):
    import verify_metrics as vm
    chart = SYSTEMS[system]
    probe = vm.Reader(chart["coords"], chart["parameters"], ())
    lead = [probe.parameters[name.lstrip("\\")] for name in chart["parameters"]]
    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": chart["line"]("c^2", "c")},
        "chart_line_element": chart["line"]("", ""),
        "printer": {"lead": lead},
        "check": lambda built: check(built, system),
    }
    if system in RICCI:
        spec["ricci_scalar"] = RICCI[system]
    if system in KRETSCHMANN:
        spec["kretschmann"] = KRETSCHMANN[system]
    if system in HYPERBOLIC:
        spec["pretty"] = cosh_pretty(probe.symbol[HYPERBOLIC[system]])
    return spec


# -- the field equations ------------------------------------------------------------------------------------

def _geometry(g, X):
    n = len(X)
    gi = g.inv()
    gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                 for d in range(n)) / 2 for c in range(n)] for b in range(n)] for a in range(n)]
    ric = sp.Matrix(n, n, lambda b, d: sum(sp.diff(gam[a][b][d], X[a]) - sp.diff(gam[a][b][a], X[d])
                                          + sum(gam[a][a][f] * gam[f][b][d] - gam[a][d][f] * gam[f][b][a]
                                                for f in range(n)) for a in range(n)))
    R = sum(gi[a, b] * ric[a, b] for a in range(n) for b in range(n))
    return gi, gam, ric, R


def _nabla(T, gam, X):
    """nabla_c T_ab, as D[c][a][b]."""
    n = len(X)
    return [[[sp.diff(T[a, b], X[c]) - sum(gam[e][c][a] * T[e, b] + gam[e][c][b] * T[a, e] for e in range(n))
              for b in range(n)] for a in range(n)] for c in range(n)]


def _box(T, gi, gam, X):
    """g^cd nabla_d nabla_c T_ab."""
    n = len(X)
    D = _nabla(T, gam, X)
    out = sp.zeros(n, n)
    for a in range(n):
        for b in range(n):
            out[a, b] = sum(gi[c, d] * (sp.diff(D[c][a][b], X[d])
                                        - sum(gam[e][d][c] * D[e][a][b] + gam[e][d][a] * D[c][e][b]
                                              + gam[e][d][b] * D[c][a][e] for e in range(n)))
                            for c in range(n) for d in range(n) if gi[c, d] != 0)
    return out


def field_equations(g, X):
    """(E, K_mn, Cotton, R) with E(lambda, m^2) = G_mn + lambda g_mn - K_mn/(2m^2), OTT (9)-(10), and the
    Cotton tensor C_mn = g_ma eps^abc nabla_b (R_cn - R g_cn/4)."""
    n = len(X)
    gi, gam, ric, R = _geometry(g, X)
    hess = sp.Matrix(n, n, lambda a, b: sp.diff(R, X[a], X[b]) - sum(gam[c][a][b] * sp.diff(R, X[c]) for c in range(n)))
    boxR = sum(gi[a, b] * hess[a, b] for a in range(n) for b in range(n))
    up = gi * ric * gi
    ric2 = sum(ric[a, b] * up[a, b] for a in range(n) for b in range(n))
    K = (2 * _box(ric, gi, gam, X) - (hess + g * boxR) / 2 - 8 * ric * gi * ric + sp.Rational(9, 2) * R * ric
         + g * (3 * ric2 - sp.Rational(13, 8) * R ** 2))
    S = ric - g * R / 4
    D = _nabla(S, gam, X)
    root = sp.sqrt(-g.det())
    cotton = g * sp.Matrix(n, n, lambda m, k: sum(sp.LeviCivita(m, a, b) * D[a][b][k] for a in range(n)
                                                  for b in range(n)) / root)
    return (lambda lam, m2: ric - g * R / 2 + lam * g - K / (2 * m2)), K, cotton, R


def _worst(M, at):
    return max(abs(complex(sp.N(sp.sympify(e).subs(at), 40))) for e in M)


def _fail(system, what):
    raise AssertionError(f"{METRIC}/{system}: {what}")


def _holds(system, g, X, points, scale, what):
    """The field equations at the chart's couplings and a vanishing Cotton tensor, at every point."""
    E, K, cotton, R = field_equations(g, X)
    for at in points:
        if COUPLINGS[system] is None:
            left = K
        else:
            lam = sp.Rational(COUPLINGS[system], 2) / at[scale] ** 2
            left = E(lam, lam)
        if _worst(left, at) > 1e-25:
            _fail(system, f"{what} misses the field equations at {at}")
        if _worst(cotton, at) > 1e-25:
            _fail(system, f"{what} has a Cotton tensor at {at}")
    return E, K, R


def _fails(system, g, X, points, scale, what, shift=True):
    """A control: the changed metric, or the couplings off the special point, must miss the equations."""
    E, K, cotton, R = field_equations(g, X)
    worst = 0
    for at in points:
        if COUPLINGS[system] is None:
            left = K if not shift else E(0, 1)
        else:
            lam = sp.Rational(COUPLINGS[system], 2) / at[scale] ** 2
            left = E(lam, lam * sp.Rational(11, 10)) if shift else E(lam, lam)
        worst = max(worst, _worst(left, at))
    if worst < 1e-10:
        _fail(system, f"the control {what} passes")


def check(chart, system):
    P = chart.reader.parameters
    X = list(chart.symbols)
    g = chart.geo.g
    x = X[1]
    R_ = sp.Rational
    if system in ("static", "de_sitter", "flat"):
        l, b, mu = P.get("l"), P["b"], P["mu"]
        sign = {"static": 1, "de_sitter": -1, "flat": 0}[system]
        f = sign * x ** 2 / (l ** 2 if l is not None else 1) + b * x - mu
        if sp.simplify(g[0, 0] + f) != 0 or sp.simplify(g[1, 1] - 1 / f) != 0:
            _fail(system, "the chart is not -f dt^2 + dr^2/f + r^2 dphi^2 with the convention's f")
        points = {"static": [{l: R_(3, 2), b: R_(2, 3), mu: R_(1, 3), x: R_(7, 5)},
                             {l: 1, b: R_(-1, 2), mu: R_(-1, 20), x: R_(3, 10)},
                             {l: 2, b: R_(-3, 7), mu: R_(5, 2), x: 9}],
                  "de_sitter": [{l: R_(3, 2), b: R_(2, 3), mu: R_(1, 10), x: R_(7, 5)},
                                {l: 1, b: 1, mu: R_(1, 5), x: R_(1, 2)}],
                  "flat": [{b: R_(2, 3), mu: R_(1, 3), x: R_(7, 5)}, {b: 2, mu: R_(1, 5), x: R_(1, 2)}]}[system]
        E, K, R = _holds(system, g, X, points, l, "the chart")
        _fails(system, g, X, points, l, "with m^2 off the special point by a tenth")
        bent = sp.diag(-(f - b * x + b * x ** 3), 1 / (f - b * x + b * x ** 3), x ** 2)
        _fails(system, bent, X, points, l, "with b r^3 in place of b r", shift=False)
        ricci = (6 * sign / (l ** 2 if l is not None else 1)) * (-1) - 2 * b / x
        if sp.simplify(R - ricci) != 0:
            _fail(system, f"the Ricci scalar is {sp.simplify(R)}, not the convention's {ricci}")
        if system == "static":
            # The horizons of the convention, and b and mu in them, OTT (25)-(27).
            rp = (-b * l ** 2 + l * sp.sqrt(b ** 2 * l ** 2 + 4 * mu)) / 2
            rm = (-b * l ** 2 - l * sp.sqrt(b ** 2 * l ** 2 + 4 * mu)) / 2
            if sp.simplify(f - (x - rp) * (x - rm) / l ** 2) != 0:
                _fail(system, "f is not (r - r_+)(r - r_-)/l^2")
            if sp.simplify(b + (rp + rm) / l ** 2) != 0 or sp.simplify(mu + rp * rm / l ** 2) != 0:
                _fail(system, "b and mu are not -(r_+ + r_-)/l^2 and -r_+ r_-/l^2")
        if system == "de_sitter":
            rp = (b * l ** 2 - l * sp.sqrt(b ** 2 * l ** 2 - 4 * mu)) / 2
            rpp = (b * l ** 2 + l * sp.sqrt(b ** 2 * l ** 2 - 4 * mu)) / 2
            if sp.simplify(f + (x - rp) * (x - rpp) / l ** 2) != 0:
                _fail(system, "f is not -(r - r_+)(r - r_++)/l^2, OTT (58)")
            # Equal temperatures, OTT (62): |f'| is the same at both horizons.
            if sp.simplify(sp.diff(f, x).subs(x, rp) + sp.diff(f, x).subs(x, rpp)) != 0:
                _fail(system, "the two horizons have different surface gravities")
        return
    if system == "soliton":
        l, al = P["l"], P["alpha"]
        points = [{l: R_(3, 2), al: R_(1, 2), x: R_(7, 5)}, {l: 1, al: R_(-1, 2), x: R_(3, 10)},
                  {l: 2, al: 3, x: R_(5, 2)}]
        E, K, R = _holds(system, g, X, points, l, "the chart")
        _fails(system, g, X, points, l, "with m^2 off the special point by a tenth")
        bent = sp.diag(-(al + sp.cosh(2 * x)) ** 2, l ** 2, l ** 2 * sp.sinh(x) ** 2)
        _fails(system, bent, X, points, l, "with cosh 2rho in g_tt", shift=False)
        ricci = -2 * (al + 3 * sp.cosh(x)) / (l ** 2 * (al + sp.cosh(x)))
        for at in points:
            if abs(complex(sp.N((R - ricci).subs(at), 40))) > 1e-25:
                _fail(system, "the Ricci scalar is not OTT's (51)")
        return
    if system == "kink":
        l, b = P["l"], P["b"]
        points = [{l: R_(3, 2), b: R_(-2, 3), x: R_(7, 5)}, {l: 1, b: -3, x: R_(-3, 10)}, {l: 2, b: 0, x: R_(1, 2)}]
        E, K, R = _holds(system, g, X, points, l, "the chart")
        _fails(system, g, X, points[:2], l, "with m^2 off the special point by a tenth")
        bent = sp.diag(-(sp.exp(2 * x) - b * l / 2) ** 2, l ** 2, l ** 2 * sp.exp(2 * x))
        _fails(system, bent, X, points[:2], l, "with e^{2z} in g_tt", shift=False)
        ricci = -2 * (6 * sp.exp(x) - b * l) / (l ** 2 * (2 * sp.exp(x) - b * l))
        for at in points:
            if abs(complex(sp.N((R - ricci).subs(at), 40))) > 1e-25:
                _fail(system, "the Ricci scalar is not the convention's")
        return
    if system == "wormhole":
        l, r0 = P["l"], P["rho_0"]
        points = [{l: R_(3, 2), r0: R_(1, 2), x: R_(7, 5)}, {l: 1, r0: 3, x: R_(-3, 10)}]
        E, K, R = _holds(system, g, X, points, l, "the chart")
        _fails(system, g, X, points, l, "with m^2 off the special point by a tenth")
        bent = sp.diag(-1, l ** 2, l ** 2 * r0 ** 2 * sp.cosh(x))
        _fails(system, bent, X, points, l, "with cosh z in place of cosh^2 z", shift=False)
        if sp.simplify(R + 2 / l ** 2) != 0:
            _fail(system, "the Ricci scalar is not -2/l^2")
        return
    _fail(system, "no check")

