"""Spacelike branes, and the universe that accelerates while its extra dimensions change. Every chart
is in the signature (-,+,...,+) with c = 1:

    s0_brane     Gutperle and Strominger, hep-th/0202210 (GS), eq. (5.15), the S0-brane of Einstein-Maxwell
                 theory in four dimensions with F = Q eps_2 of (5.3) on the unit hyperbolic plane;
    s0_rn        the same spacetime in the coordinates of Wang, hep-th/0403094, eq. (2.1) at M = 0 and e = Q,
                 Wang's tau and z written rho and w, with rho = Q tau/tau_0 and w = tau_0 z/Q;
    sm5_brane    GS eq. (5.26), the SM5-brane of eleven-dimensional supergravity, GS's t written sigma and
                 their t_0 written sigma_0, their (q^2/24)^(1/3) written ell^2, a length, and their x_i written
                 sqrt(ell) x_i, so that every term of the line element is a length squared, with F = q vol(H_4),
                 q = 2 sqrt(6) ell^3, and the field equation (5.19);
    tw_einstein  Townsend and Wohlfarth, hep-th/0303097 (TW), eqs. (9)-(14), times L^2, L the length their units
                 set to one, the Einstein frame of four
                 dimensions of their vacuum of 4 + n dimensions, in comoving polar coordinates, with the
                 scalar psi of Emparan and Garriga, hep-th/0304124 (EG), eqs. (2)-(4) at b = 0, sigma = -1.

The SM5-brane holds A = cosh(2 sqrt(6)(sigma - sigma_0)), a = tanh(2 sqrt(6)(sigma - sigma_0)), B = sinh(3 sigma)
and b = coth(3 sigma) as held names, whose first derivatives are declared in RATES, so every value is a
rational function of them and of the angles; TW's chart holds its scale factor S and its m(t) of (14) the
same way, with dS/dt = -(n + 2) S m/(2(n - 1)) and dm/dt = 3 - (n + 2)(m - 1)^2/n.

Each check works at points: the Einstein-Maxwell equations and Maxwell's for the S0-brane, the second
chart against the first under its map, the field equation (5.19) of eleven-dimensional supergravity and
d*F = 0 for the SM5-brane, and the scalar equations of EG's action for TW's chart, each with a control
that a wrong value fails. spacelike_branes.md beside this file derives each chart and records its source.
"""
import itertools

import mpmath
import sympy as sp

METRIC = "spacelike_branes"
CHARTS = ("s0_brane", "s0_rn", "sm5_brane", "sm5_kmp", "tw_einstein")

H4_ANGLES = ["\\chi", "\\alpha", "\\beta", "\\phi"]
COORDS = {
    "s0_brane": ["\\tau", "z", "\\chi", "\\phi"],
    "s0_rn": ["\\rho", "w", "\\chi", "\\phi"],
    "sm5_brane": ["\\sigma"] + ["x_%d" % i for i in range(1, 7)] + H4_ANGLES,
    "sm5_kmp": ["u"] + ["y_%d" % i for i in range(1, 7)] + H4_ANGLES,
    "tw_einstein": ["t", "r", "\\theta", "\\phi"],
}
ARG = "2\\sqrt{6}\\left(\\sigma - \\sigma_0\\right)"
PARAMETERS = {
    "s0_brane": ["Q", "\\tau_0"],
    "s0_rn": ["Q"],
    "sm5_brane": ["\\ell", "\\sigma_0", "A = \\cosh\\left(" + ARG + "\\right)", "a = \\tanh\\left(" + ARG + "\\right)",
                  "B = \\sinh(3\\sigma)", "b = \\coth(3\\sigma)"],
    "sm5_kmp": ["\\omega", "\\gamma",
                "f = \\cos^2\\gamma\\left(\\dfrac{u^3 - \\omega^3}{u^3 + \\omega^3}\\right)^{-2\\sqrt{6}/3} + \\sin^2\\gamma\\left(\\dfrac{u^3 - \\omega^3}{u^3 + \\omega^3}\\right)^{2\\sqrt{6}/3}",
                "h = \\cos^2\\gamma\\left(\\dfrac{u^3 - \\omega^3}{u^3 + \\omega^3}\\right)^{-2\\sqrt{6}/3} - \\sin^2\\gamma\\left(\\dfrac{u^3 - \\omega^3}{u^3 + \\omega^3}\\right)^{2\\sqrt{6}/3}"],
    "tw_einstein": ["L", "n", "\\kappa", "\\lambda = \\sqrt{3(n+2)/n}",
                    "m = 1 + \\sqrt{3n/(n+2)}\\coth(\\lambda t)",
                    "S = e^{-(n+2)t/(2(n-1))}\\left(\\dfrac{\\lambda}{(n-1)\\kappa\\sinh(-\\lambda t)}\\right)^{n/(2(n-1))}"],
}
HELD = {(METRIC, "sm5_brane"): ("A", "a", "B", "b"), (METRIC, "sm5_kmp"): ("f", "h"), (METRIC, "tw_einstein"): ("m", "S")}
RATES = {
    (METRIC, "sm5_brane"): {"A": {"\\sigma": "2\\sqrt{6}Aa"}, "a": {"\\sigma": "2\\sqrt{6}\\left(1 - a^2\\right)"},
                            "B": {"\\sigma": "3Bb"}, "b": {"\\sigma": "3\\left(1 - b^2\\right)"}},
    (METRIC, "sm5_kmp"): {"f": {"u": "-\\dfrac{4\\sqrt{6}\\,\\omega^3u^2h}{u^6 - \\omega^6}"},
                          "h": {"u": "-\\dfrac{4\\sqrt{6}\\,\\omega^3u^2f}{u^6 - \\omega^6}"}},
    (METRIC, "tw_einstein"): {"S": {"t": "-\\dfrac{(n+2)Sm}{2(n-1)}"},
                              "m": {"t": "3 - \\dfrac{(n+2)(m-1)^2}{n}"}},
}
H2 = "\\left(d\\chi^2 + \\sinh^2\\chi\\,d\\phi^2\\right)"
H4 = "\\left(d\\chi^2 + \\sinh^2\\chi\\left(d\\alpha^2 + \\sin^2\\alpha\\left(d\\beta^2 + \\sin^2\\beta\\,d\\phi^2\\right)\\right)\\right)"
X6 = "\\left(dx_1^2 + dx_2^2 + dx_3^2 + dx_4^2 + dx_5^2 + dx_6^2\\right)"
Y6 = "\\left(dy_1^2 + dy_2^2 + dy_3^2 + dy_4^2 + dy_5^2 + dy_6^2\\right)"
LINES = {
    "s0_brane": ("ds^2 = -\\dfrac{Q^2\\tau^2}{\\tau_0^2\\left(\\tau^2 - \\tau_0^2\\right)}d\\tau^2 + \\dfrac{\\tau_0^2\\left(\\tau^2 - \\tau_0^2\\right)}"
                 "{Q^2\\tau^2}dz^2 + \\dfrac{Q^2\\tau^2}{\\tau_0^2}" + H2),
    "s0_rn": "ds^2 = -\\dfrac{\\rho^2}{\\rho^2 - Q^2}d\\rho^2 + \\dfrac{\\rho^2 - Q^2}{\\rho^2}dw^2 + \\rho^2" + H2,
    "sm5_brane": ("ds^2 = \\dfrac{\\ell^2A^{2/3}}{B^{8/3}}\\left(-d\\sigma^2 + B^2" + H4 + "\\right) "
                  "+ \\dfrac{" + X6 + "}{A^{1/3}}"),
    "sm5_kmp": ("ds^2 = f^{2/3}\\left(1 - \\dfrac{\\omega^6}{u^6}\\right)^{2/3}\\left(-du^2 + u^2" + H4 + "\\right) "
                "+ \\dfrac{" + Y6 + "}{f^{1/3}}"),
    "tw_einstein": "ds^2 = L^2\\left(-S^6dt^2 + S^2\\left(dr^2 + r^2d\\theta^2 + r^2\\sin^2\\theta\\,d\\phi^2\\right)\\right)",
}
DOMAINS = {
    "s0_brane": ["\\tau \\in (\\tau_0, \\infty)", "z \\in (-\\infty, \\infty)", "\\chi \\in [0, \\infty)", "\\phi \\in [0, 2\\pi)"],
    "s0_rn": ["\\rho \\in (Q, \\infty)", "w \\in (-\\infty, \\infty)", "\\chi \\in [0, \\infty)", "\\phi \\in [0, 2\\pi)"],
    "sm5_brane": (["\\sigma \\in (0, \\infty)"] + ["x_%d \\in (-\\infty, \\infty)" % i for i in range(1, 7)]
                  + ["\\chi \\in [0, \\infty)", "\\alpha \\in [0, \\pi]", "\\beta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]),
    "sm5_kmp": (["u \\in (\\omega, \\infty)"] + ["y_%d \\in (-\\infty, \\infty)" % i for i in range(1, 7)]
                + ["\\chi \\in [0, \\infty)", "\\alpha \\in [0, \\pi]", "\\beta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]),
    "tw_einstein": ["t \\in (-\\infty, 0)", "r \\in [0, \\infty)", "\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"],
}
NAMES = {"s0_brane": "S0-Brane", "s0_rn": "Reissner-Nordstr\u00f6m", "sm5_brane": "SM5-Brane", "sm5_kmp": "Kruczenski, Myers, and Peet", "tw_einstein": "Townsend-Wohlfarth Universe"}

_LENGTHS = {"\\tau", "z", "\\rho", "w", "Q", "\\tau_0", "\\ell", "u", "\\omega", "L"} | {"x_%d" % i for i in range(1, 7)} \
    | {"y_%d" % i for i in range(1, 7)}
DIMENSIONS = {(METRIC, s): {name.split("=")[0].strip(): ("L" if name in _LENGTHS else "1")
                            for name in COORDS[s] + PARAMETERS[s]} for s in CHARTS}

DIGITS = 30
TOLERANCE = mpmath.mpf("1e-18")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


# -- printing ----------------------------------------------------------------------------------------

def chart_spec(system):
    """One chart, printed from its line element."""
    import chart_printer as cp
    import verify_metrics as vm

    key = (METRIC, system)
    probe = vm.Reader(COORDS[system], PARAMETERS[system], (), held=HELD.get(key, ()), rates=RATES.get(key))
    P, X = probe.parameters, probe.symbol
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS[system], "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": LINES[system]},
            "chart_line_element": LINES[system],
            "check": lambda chart: chart_check(chart, system)}
    if system in ("s0_brane", "s0_rn", "sm5_brane", "sm5_kmp"):
        hyper = cp.hyperbolic(X["\\chi"])
        if system in ("sm5_brane", "sm5_kmp"):
            def pretty(value):
                return hyper(vm.norm(probe.by_rates(value)))
            spec["reduce"] = lambda value: vm.norm(probe.by_rates(value))
        else:
            pretty = hyper
        spec["pretty"] = pretty
    else:
        spec["reduce"] = lambda value: vm.norm(probe.by_rates(value))
    lead = {"s0_brane": lambda: [P["Q"], X["\\tau"], P["tau_0"]], "s0_rn": lambda: [X["\\rho"], P["Q"]],
            "sm5_brane": lambda: [P["ell"], P["A"], P["B"], P["a"], P["b"]],
            "sm5_kmp": lambda: [X["u"], P["omega"], P["f"], P["h"]],
            "tw_einstein": lambda: [P["S"], P["m"], P["n"], X["r"]]}[system]()
    spec["printer"] = {"lead": lead}
    if system == "tw_einstein":
        # Every curvature value is a polynomial in m over a power of S, written by powers of m.
        spec["printer"]["collect"] = lambda poly, printer: cp.collect_by(poly, [P["m"]], printer)
    return spec


# -- checking ----------------------------------------------------------------------------------------

def _small(x, what):
    if abs(complex(x)) > TOLERANCE:
        raise AssertionError(f"{METRIC}: {what} is {x}, not zero")


def _large(x, what):
    if abs(complex(x)) < mpmath.mpf("1e-6"):
        raise AssertionError(f"{METRIC}: the control {what} passed, at {x}")


def _explicit(reader, expr):
    """The expression with every held name written out and its derivatives taken."""
    expr = sp.sympify(expr)
    if reader.held:
        for _ in range(3):
            expr = expr.subs(reader.held).doit()
    return expr


def _metric(reader, system):
    import verify_metrics as vm
    return vm.metric_from_line_element(reader, LINES[system], COORDS[system])


def _geometry(g, X):
    """The inverse metric and the Ricci tensor R_ab = d_c Gamma^c_ab - d_b Gamma^c_ac + ... of an explicit
    metric, for the field-equation checks, which work with every held name written out."""
    N = len(X)
    gi = sp.diag(*[1 / g[i, i] for i in range(N)]) if g.is_diagonal() else g.inv()
    Gam = [[[sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                 for d in range(N) if gi[a, d] != 0) / 2 for c in range(N)] for b in range(N)] for a in range(N)]
    R = sp.zeros(N, N)
    for b in range(N):
        for d in range(b, N):
            s = 0
            for a in range(N):
                s += sp.diff(Gam[a][b][d], X[a]) - sp.diff(Gam[a][b][a], X[d])
                for e in range(N):
                    s += Gam[a][a][e] * Gam[e][b][d] - Gam[a][d][e] * Gam[e][b][a]
            R[b, d] = R[d, b] = s
    return gi, R


def _num(expr, values):
    return sp.N(sp.sympify(expr).xreplace(values), DIGITS)


def _s0_check(reader, system, g, points):
    """G_ab = 2 F_ac F_b^c - g_ab F^2/2 and d_a(sqrt(-g) F^ab) = 0 with F = Q sinh(chi) dchi^dphi."""
    X = [reader.symbol[c] for c in COORDS[system]]
    Q = reader.parameters["Q"]
    gi, Ric = _geometry(g, X)
    Rs = sum(gi[a, a] * Ric[a, a] for a in range(4))

    def residual(charge):
        F = sp.zeros(4, 4)
        F[2, 3], F[3, 2] = charge * sp.sinh(X[2]), -charge * sp.sinh(X[2])
        Fup = gi * F * gi
        F2 = sum(F[a, b] * Fup[a, b] for a in range(4) for b in range(4))
        E = Ric - g * Rs / 2 - (2 * F * gi * F.T - g * F2 / 2)
        root = sp.sqrt(-g.det())
        maxwell = [sum(sp.diff(root * Fup[m, v], X[m]) for m in range(4)) for v in range(4)]
        return E, maxwell
    E, maxwell = residual(Q)
    Ebad, _ = residual(Q * sp.Rational(11, 10))
    for p in points:
        for a in range(4):
            for b in range(a, 4):
                _small(_num(E[a, b], p), f"{system}: Einstein-Maxwell in slot {a}{b}")
        for v in range(4):
            _small(_num(maxwell[v], p), f"{system}: Maxwell's equation {v}")
        _large(max(abs(_num(Ebad[a, a], p)) for a in range(4)), f"{system}: Einstein-Maxwell with 1.1 Q")


def _sm5_check(reader, g, points):
    """R_ab = F_acde F_b^cde/12 - g_ab F^2/144 and d*F = 0 with F = q vol(H_4), GS (5.19)."""
    X = [reader.symbol[c] for c in COORDS["sm5_brane"]]
    q = 2 * sp.sqrt(6) * reader.parameters["ell"] ** 3
    chi, al, be = X[7], X[8], X[9]
    gi, Ric = _geometry(g, X)
    idx = [7, 8, 9, 10]
    from sympy.combinatorics import Permutation

    def residual(flux):
        vol = flux * sp.sinh(chi) ** 3 * sp.sin(al) ** 2 * sp.sin(be)
        FF = sp.zeros(11, 11)
        for m in idx:
            s = 0
            for rest in itertools.permutations([i for i in idx if i != m]):
                s += vol ** 2 * gi[rest[0], rest[0]] * gi[rest[1], rest[1]] * gi[rest[2], rest[2]]
            FF[m, m] = s
        F2 = sum(FF[m, m] * gi[m, m] for m in idx)
        # d*F = 0: d_a(sqrt(-g) F^{a chi alpha beta}) and its permutations, F^{abcd} = vol g^aa g^bb g^cc g^dd.
        root = sp.sqrt(-g.det())
        up = vol * gi[7, 7] * gi[8, 8] * gi[9, 9] * gi[10, 10]
        maxwell = [sp.diff(root * up, X[k]) for k in idx]
        return Ric - FF / 12 + g * F2 / 144, maxwell
    E, maxwell = residual(q)
    Ebad, _ = residual(q * sp.Rational(11, 10))
    for p in points:
        for a in range(11):
            _small(_num(E[a, a], p), f"sm5_brane: the field equation in slot {a}{a}")
        for a in range(11):
            for b in range(a + 1, 11):
                if E[a, b] != 0:
                    _small(_num(E[a, b], p), f"sm5_brane: the field equation in slot {a}{b}")
        for k, value in enumerate(maxwell):
            _small(_num(value, p), f"sm5_brane: d*F along {COORDS['sm5_brane'][idx[k]]}")
        _large(max(abs(_num(Ebad[a, a], p)) for a in range(11)), "sm5_brane: the field equation with 1.1 q")


def _tw_check(reader, g, points):
    """EG's equations at b = 0, sigma = -1, with V = n(n - 1) kappa^2 exp(-(n + 2) psi) and
    psi = (2/n)(ln S - t): G_ab = n(n + 2)/2 (d_a psi d_b psi - g_ab (d psi)^2/2) - g_ab V/2 and
    n(n + 2) box psi = V'(psi); and TW's (4 + n)-dimensional vacuum read back, e^{2 psi} the factor
    of their internal metric in (9)."""
    X = [reader.symbol[c] for c in COORDS["tw_einstein"]]
    t = X[0]
    P = reader.parameters
    kappa = P["kappa"]
    gi, Ric = _geometry(g, X)
    Rs = sum(gi[a, a] * Ric[a, a] for a in range(4))
    G = Ric - g * Rs / 2
    Sx = _explicit(reader, P["S"])
    nn = reader.parameters["n"]
    for p in points:
        psi = 2 / nn * (sp.log(Sx) - t)
        for shift, control in ((0, False), (sp.Rational(1, 10), True)):
            k = nn * (nn + 2) / 2
            V = nn * (nn - 1) * kappa ** 2 * sp.exp(-(nn + 2) * (psi + shift * t)) / P["L"] ** 2
            dpsi = [sp.diff(psi, x) for x in X]
            dpsi2 = sum(gi[a, a] * dpsi[a] ** 2 for a in range(4))
            T = sp.Matrix(4, 4, lambda a, b: k * (dpsi[a] * dpsi[b] - g[a, b] * dpsi2 / 2) - g[a, b] * V / 2)
            if control:
                _large(_num(G[0, 0] - T[0, 0], p), "tw_einstein: G_tt with the potential off")
                continue
            for a in range(4):
                _small(_num(G[a, a] - T[a, a], p), f"tw_einstein: EG's Einstein equation in slot {a}{a}")
            # The scalar's equation, n(n + 2) box psi = dV/dpsi = -(n + 2) V.
            root = sp.sqrt(-g.det())
            box = sum(sp.diff(root * gi[a, a] * dpsi[a], X[a]) for a in range(4)) / root
            _small(_num(nn * (nn + 2) * box + (nn + 2) * V, p), "tw_einstein: EG's scalar equation")
        # TW (9): e^{2 psi} = e^{-6t/(n-1)} K^{2/(n-1)} and e^{-n psi} = e^{3nt/(n-1)} K^{-n/(n-1)}, K of (12).
        lam = sp.sqrt(3 * (nn + 2) / nn)
        K = lam / ((nn - 1) * kappa * sp.sinh(-lam * t))
        _small(_num(sp.exp(2 * psi) - sp.exp(-6 * t / (nn - 1)) * K ** (2 / (nn - 1)), p), "tw_einstein: e^{2 psi} against TW (9)")
        _small(_num(sp.exp(-nn * psi) - sp.exp(3 * nn * t / (nn - 1)) * K ** (-nn / (nn - 1)), p), "tw_einstein: e^{-n psi} against TW (9)")
        # TW (14): m = 1 + sqrt(3n/(n + 2)) coth(sqrt(3(n + 2)/n) t).
        m14 = 1 + sp.sqrt(3 * nn / (nn + 2)) * sp.coth(lam * t)
        _small(_num(_explicit(reader, P["m"]) - m14, p), "tw_einstein: m against TW (14)")


def _kmp_check(reader, g):
    """Kruczenski, Myers, and Peet's SM5-brane (28) is Gutperle and Strominger's (5.26), as the page writes
    it, under (omega/u)^3 = tanh(3 sigma/2), x_i = y_i/(sin 2 gamma)^(1/6), ell = omega (2 sin 2 gamma)^(1/3), so that
    q = 2 sqrt(6) ell^3 = 4 sqrt(6) omega^3 sin(2 gamma), and sigma_0 = ln(tan gamma)/(2 sqrt(6)), the change of coordinates KMP give after (28), t^{-3} = tanh(3t~/2), at omega = 1; the field
    -6 sin(gamma) cos(gamma)(k_1 - k~) omega^3 eps(H_4) of their (27), at k_1 = -k~ = sqrt(8/3), is q vol(H_4)
    up to its sign, which the field equation does not see."""
    import verify_metrics as vm
    X = [reader.symbol[c] for c in COORDS["sm5_kmp"]]
    P = reader.parameters
    om, gam = P["omega"], P["gamma"]
    u = X[0]
    gs = vm.Reader(COORDS["sm5_brane"], PARAMETERS["sm5_brane"], (), held=HELD[(METRIC, "sm5_brane")],
                   rates=RATES[(METRIC, "sm5_brane")])
    G = _explicit(gs, _metric(gs, "sm5_brane"))
    Y = [gs.symbol[c] for c in COORDS["sm5_brane"]]
    sigma = sp.Rational(2, 3) * sp.atanh(om ** 3 / u ** 3)
    scale = sp.sin(2 * gam) ** sp.Rational(-1, 6)
    image = [sigma] + [scale * y for y in X[1:7]] + X[7:]
    there = {Y[i]: image[i] for i in range(11)}
    # q = 2 sqrt(6) ell^3 in Gutperle and Strominger's chart and 4 sqrt(6) omega^3 sin(2 gamma) here.
    there[gs.parameters["ell"]] = om * (2 * sp.sin(2 * gam)) ** sp.Rational(1, 3)
    there[gs.parameters["sigma_0"]] = sp.log(sp.tan(gam)) / (2 * sp.sqrt(6))
    jac = [sp.diff(image[i], X[i]) for i in range(11)]
    points = [{u: sp.Rational(13, 10), om: 1, gam: sp.Rational(1, 2), X[7]: sp.Rational(7, 10), X[8]: 1, X[9]: sp.Rational(1, 2)},
              {u: sp.Rational(5, 2), om: sp.Rational(3, 2), gam: sp.Rational(6, 5), X[7]: 2, X[8]: sp.Rational(1, 3), X[9]: 2}]
    for p in points:
        for i in range(11):
            pulled = G[i, i].xreplace(there) * jac[i] ** 2
            _small(_num(pulled - g[i, i], p), f"sm5_kmp less the SM5-brane pulled back in slot {i}{i}")
        bad = (G[0, 0].xreplace(there) * jac[0] ** 2).xreplace({om: om * sp.Rational(11, 10)})
        _large(_num(bad - g[0, 0], p), "sm5_kmp against the SM5-brane at 1.1 omega")


def chart_check(chart, system):
    """Each chart's field equations at points, and the Reissner-Nordstrom chart against the first."""
    import verify_metrics as vm

    reader = vm.Reader(COORDS[system], PARAMETERS[system], (), held=HELD.get((METRIC, system), ()),
                       rates=RATES.get((METRIC, system)))
    X = {c: reader.symbol[c] for c in COORDS[system]}
    g = _explicit(reader, _metric(reader, system))
    P = reader.parameters
    if system == "s0_brane":
        points = [{X["\\tau"]: sp.Rational(7, 3), X["z"]: sp.Rational(3, 10), X["\\chi"]: sp.Rational(1, 2), X["\\phi"]: 1,
                   P["Q"]: sp.Rational(3, 2), P["tau_0"]: sp.Rational(5, 4)},
                  {X["\\tau"]: sp.Rational(9, 2), X["z"]: 1, X["\\chi"]: 2, X["\\phi"]: 0,
                   P["Q"]: sp.Rational(1, 3), P["tau_0"]: 2}]
        _s0_check(reader, system, g, points)
    elif system == "s0_rn":
        points = [{X["\\rho"]: sp.Rational(7, 3), X["w"]: sp.Rational(3, 10), X["\\chi"]: sp.Rational(1, 2), X["\\phi"]: 1,
                   P["Q"]: sp.Rational(3, 2)},
                  {X["\\rho"]: sp.Rational(9, 2), X["w"]: 1, X["\\chi"]: 2, X["\\phi"]: 0, P["Q"]: sp.Rational(1, 3)}]
        _s0_check(reader, system, g, points)
        # The first chart pulled back by rho = Q tau/tau_0, w = tau_0 z/Q.
        first = vm.Reader(COORDS["s0_brane"], PARAMETERS["s0_brane"], ())
        g1 = _metric(first, "s0_brane")
        Y = [first.symbol[c] for c in COORDS["s0_brane"]]
        Q1, t0 = first.parameters["Q"], first.parameters["tau_0"]
        image = [Q1 * Y[0] / t0, t0 * Y[1] / Q1, Y[2], Y[3]]
        J = sp.Matrix(4, 4, lambda i, j: sp.diff(image[i], Y[j]))
        here = {X[c]: image[i] for i, c in enumerate(COORDS["s0_rn"])}
        here[P["Q"]] = Q1
        pulled = J.T * g.xreplace(here) * J
        for p in ({Y[0]: sp.Rational(7, 3), Y[1]: sp.Rational(1, 5), Y[2]: sp.Rational(1, 2), Y[3]: 1, Q1: sp.Rational(3, 2), t0: sp.Rational(5, 4)},
                  {Y[0]: 3, Y[1]: 2, Y[2]: sp.Rational(3, 2), Y[3]: 0, Q1: sp.Rational(1, 3), t0: 2}):
            for a in range(4):
                for b in range(a, 4):
                    _small(_num(pulled[a, b] - g1[a, b], p), f"s0_rn pulled back less s0_brane in slot {a}{b}")
    elif system == "sm5_brane":
        points = [{X["\\sigma"]: sp.Rational(1, 3), P["sigma_0"]: sp.Rational(2, 5), P["ell"]: sp.Rational(3, 2),
                   X["\\chi"]: sp.Rational(7, 10), X["\\alpha"]: 1, X["\\beta"]: sp.Rational(1, 2), X["\\phi"]: 0,
                   **{X["x_%d" % i]: 0 for i in range(1, 7)}},
                  {X["\\sigma"]: sp.Rational(9, 4), P["sigma_0"]: sp.Rational(-1, 2), P["ell"]: sp.Rational(7, 10),
                   X["\\chi"]: 2, X["\\alpha"]: sp.Rational(1, 3), X["\\beta"]: 2, X["\\phi"]: 1,
                   **{X["x_%d" % i]: 1 for i in range(1, 7)}}]
        _sm5_check(reader, g, points)
    elif system == "sm5_kmp":
        _kmp_check(reader, g)
    else:
        points = [{X["t"]: sp.Rational(-1, 3), X["r"]: sp.Rational(3, 2), X["\\theta"]: sp.Rational(7, 10), X["\\phi"]: 0,
                   P["n"]: 7, P["kappa"]: sp.Rational(2, 3), P["L"]: sp.Rational(3, 2)},
                  {X["t"]: sp.Rational(-21, 10), X["r"]: sp.Rational(1, 5), X["\\theta"]: 2, X["\\phi"]: 1,
                   P["n"]: 2, P["kappa"]: sp.Rational(7, 2), P["L"]: sp.Rational(2, 5)},
                  {X["t"]: sp.Rational(-1, 20), X["r"]: 1, X["\\theta"]: 1, X["\\phi"]: 3,
                   P["n"]: 3, P["kappa"]: 1, P["L"]: 1}]
        _tw_check(reader, g, points)
