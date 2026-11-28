"""The black hole improved by the renormalisation group: Bonanno and Reuter, Phys. Rev. D 62, 043008
(2000), hep-th/0002196; Phys. Rev. D 73, 083005 (2006), hep-th/0602159; and Reuter and Tuiran,
Phys. Rev. D 83, 044041 (2011), arXiv:1009.3528.

Every chart is in the signature (-,+,+,+), with m = G_0 M/c^2 and sigma^2 = omega~ l_P^2 the square of
a length, and Newton's constant G_0 replaced by a function G of the radius:

    static                        f = 1 - 2 m r^2/D,  D = r^3 + sigma^2 (r + gamma m), the 2000 article's
                                  (4.1) and (4.4);
    eddington_finkelstein_ingoing the same in the advanced time v = ct + r_*, the 2006 article's (2.2);
    evaporating                   the same with gamma = 0 and the mass a function m(v), its (2.4);
    near_horizon                  the hole of the critical mass next to its one horizon, the 2000
                                  article's Robinson-Bertotti metric, (rb1);
    rotating                      Kerr's metric with G_0 replaced by G(r), Reuter and Tuiran's (3.1) to (3.4),
                                  with the mass function mu(r) = m G(r)/G_0;
    rotating_ingoing              the same in their advanced time and angle, (3.19) to (3.21).

The numbers are the labels of the equations in the arXiv sources.
rg_improved_black_hole.md beside this file derives every chart and records every drawing decision.
"""
import random

import sympy as sp

METRIC = "rg_improved_black_hole"
CHARTS = ("static", "eddington_finkelstein_ingoing", "evaporating", "near_horizon", "rotating", "rotating_ingoing")
NAMES = {"static": "Static Spherical", "eddington_finkelstein_ingoing": "Ingoing Eddington-Finkelstein",
         "evaporating": "Evaporating", "near_horizon": "Near the Critical Horizon",
         "rotating": "Rotating, Boyer-Lindquist", "rotating_ingoing": "Rotating, Ingoing"}
COORDS = {"static": ["t", "r", "\\theta", "\\phi"], "eddington_finkelstein_ingoing": ["v", "r", "\\theta", "\\phi"],
          "evaporating": ["v", "r", "\\theta", "\\phi"], "near_horizon": ["t", "\\rho", "\\theta", "\\phi"],
          "rotating": ["t", "r", "\\theta", "\\phi"], "rotating_ingoing": ["v", "r", "\\theta", "\\psi"]}
PARAMETERS = {"static": ["m", "\\sigma", "\\gamma"], "eddington_finkelstein_ingoing": ["m", "\\sigma", "\\gamma"],
              "evaporating": ["m = m(v)", "\\sigma"], "near_horizon": ["L", "r_c"],
              "rotating": ["\\mu = \\mu(r)", "a"], "rotating_ingoing": ["\\mu = \\mu(r)", "a"]}
SPHERE = "\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"
LAPSE = "1 - \\dfrac{2mr^2}{r^3 + \\sigma^2\\left(r + \\gamma m\\right)}"
BARE = "1 - \\dfrac{2mr}{r^2 + \\sigma^2}"
RHO = "\\left(r^2 + a^2\\cos^2\\theta\\right)"
CROSS = "\\dfrac{4\\mu ar\\sin^2\\theta}{r^2 + a^2\\cos^2\\theta}"
TURN = "\\left(r^2 + a^2 + \\dfrac{2\\mu a^2r\\sin^2\\theta}{r^2 + a^2\\cos^2\\theta}\\right)\\sin^2\\theta"
LINES = {
    "static": "ds^2 = -\\left(" + LAPSE + "\\right)<c2>dt^2 + \\dfrac{dr^2}{" + LAPSE + "} + r^2" + SPHERE,
    "eddington_finkelstein_ingoing": "ds^2 = -\\left(" + LAPSE + "\\right)dv^2 + 2\\,dv\\,dr + r^2" + SPHERE,
    "evaporating": "ds^2 = -\\left(" + BARE + "\\right)dv^2 + 2\\,dv\\,dr + r^2" + SPHERE,
    "near_horizon": "ds^2 = -\\dfrac{\\rho^2}{L^2}<c2>dt^2 + \\dfrac{L^2}{\\rho^2}d\\rho^2 + r_c^2" + SPHERE,
    "rotating": "ds^2 = -\\left(1 - \\dfrac{2\\mu r}{r^2 + a^2\\cos^2\\theta}\\right)<c2>dt^2 - " + CROSS + "<c>dt\\,d\\phi"
                " + \\dfrac{r^2 + a^2\\cos^2\\theta}{r^2 - 2\\mu r + a^2}dr^2 + " + RHO + "d\\theta^2 + " + TURN + "\\,d\\phi^2",
    "rotating_ingoing": "ds^2 = -\\left(1 - \\dfrac{2\\mu r}{r^2 + a^2\\cos^2\\theta}\\right)dv^2 + 2\\,dv\\,dr"
                        " - 2a\\sin^2\\theta\\,dr\\,d\\psi - " + CROSS + "dv\\,d\\psi"
                        " + " + RHO + "d\\theta^2 + " + TURN + "\\,d\\psi^2",
}
REALS = " \\in (-\\infty, \\infty)"
ANGLES = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]
CENTRE = "r = 0 \\;\\text{(a regular centre for}\\; \\gamma > 0 \\;\\text{and a curvature singularity at}\\; \\gamma = 0\\text{)}"
HORIZONS = ["r = r_+ \\;\\text{(the outer horizon)}", "r = r_- \\;\\text{(the inner horizon)}"]
DOMAINS = {
    "static": ["t" + REALS, "r \\in [0, \\infty)"] + ANGLES + HORIZONS + [CENTRE],
    "eddington_finkelstein_ingoing": ["v" + REALS, "r \\in [0, \\infty)"] + ANGLES + HORIZONS + [CENTRE],
    "evaporating": ["v" + REALS, "r \\in (0, \\infty)"] + ANGLES
    + ["r = m \\pm \\sqrt{m^2 - \\sigma^2} \\;\\text{(the apparent horizons)}"],
    "near_horizon": ["t" + REALS, "\\rho \\in (0, \\infty)"] + ANGLES
    + ["\\rho \\to 0 \\;\\text{(the horizon)}"],
    "rotating": ["t" + REALS, "r \\in (r_+, \\infty)"] + ANGLES
    + ["r^2 - 2\\mu r + a^2 = 0 \\;\\text{(the horizons)}"],
    "rotating_ingoing": ["v" + REALS, "r \\in (0, \\infty)", "\\theta \\in [0, \\pi]", "\\psi \\in [0, 2\\pi)"]
    + ["r^2 - 2\\mu r + a^2 = 0 \\;\\text{(the horizons)}"],
}
_DIMS = {"t": "T", "v": "L", "r": "L", "\\rho": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "m": "L", "\\sigma": "L",
         "\\gamma": "1", "L": "L", "r_c": "L", "\\mu": "L", "a": "L"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    import chart_printer as cp
    import verify_metrics as vm

    coords, parameters = COORDS[system], PARAMETERS[system]
    probe = vm.Reader(coords, parameters, ())
    P = probe.parameters
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": parameters,
                       "line_element": LINES[system].replace("<c2>", "c^2").replace("<c>", "c\\,")},
            "chart_line_element": LINES[system].replace("<c2>", "").replace("<c>", ""),
            "check": lambda chart: chart_check(chart, system)}
    if system in ("static", "eddington_finkelstein_ingoing"):
        r, m, s, g = probe.symbol["r"], P["m"], P["sigma"], P["gamma"]
        low, high = sp.Symbol("_low", positive=True), sp.Symbol("_high", positive=True)
        D = r ** 3 + s ** 2 * (r + g * m)
        import print_charts as pc
        named = [(low, sp.expand(D), "r^3 + \\sigma^2\\left(r + \\gamma m\\right)"),
                 (high, sp.expand(D - 2 * m * r ** 2), "r^3 - 2mr^2 + \\sigma^2\\left(r + \\gamma m\\right)")]
        spec["pretty"] = pc.named_factors(named)
        spec["printer"] = {"lead": [r, m, s, g], "factors": [g, m, s, r], "flip": False,
                           "named": {p: text for p, _, text in named}}
        if system == "static":
            spec["components"] = {"metric_components": {("t", "t"): "-\\left(" + LAPSE + "\\right)",
                                                        ("r", "r"): "\\left(" + LAPSE + "\\right)^{-1}"},
                                  "inverse_metric_components": {("t", "t"): "-\\left(" + LAPSE + "\\right)^{-1}",
                                                                ("r", "r"): LAPSE}}
        else:
            spec["components"] = {"metric_components": {("v", "v"): "-\\left(" + LAPSE + "\\right)"},
                                  "inverse_metric_components": {("r", "r"): LAPSE}}
        return spec
    if system == "evaporating":
        r, m, s = probe.symbol["r"], P["m"], P["sigma"]
        dm = sp.Derivative(m, probe.symbol["v"])
        import print_charts as pc
        gap, whole, top = (sp.Symbol(n, positive=True) for n in ("_gap", "_whole", "_top"))
        named = [(gap, r ** 2 - s ** 2, "r^2 - \\sigma^2"), (whole, r ** 2 + s ** 2, "r^2 + \\sigma^2"),
                 (top, r ** 2 - 2 * m * r + s ** 2, "r^2 - 2mr + \\sigma^2")]
        spec["pretty"] = pc.named_factors(named, [(r + s, r - s, gap)])

        def collect(poly, printer):
            """The rate of change of the mass set apart, each coefficient in the named factors."""
            poly = sp.expand(poly)
            rate = sp.Symbol("_rate")
            P = sp.Poly(poly.subs(dm, rate), rate)
            if P.degree() == 0 or len(P.terms()) == 1:
                return printer.sum_of(poly)
            return cp.Sum([spec["pretty"](c.as_expr() * dm ** k).as_coeff_Mul() for (k,), c in P.terms()])
        spec["printer"] = {"lead": [dm, r, m, s], "factors": [m, s, r, dm], "flip": False,
                           "named": {p: text for p, _, text in named}, "collect": collect}
        spec["components"] = {"metric_components": {("v", "v"): "-\\left(" + BARE + "\\right)"},
                              "inverse_metric_components": {("r", "r"): BARE}}
        return spec
    if system == "near_horizon":
        import print_charts as pc
        L, rc = P["L"], P["r_c"]
        gap = sp.Symbol("_gap", positive=True)
        spec["pretty"] = pc.named_factors([(gap, L ** 2 - rc ** 2, "L^2 - r_c^2")], [(L + rc, L - rc, gap)])
        spec["printer"] = {"lead": [probe.symbol["\\rho"], L, rc], "named": {gap: "L^2 - r_c^2"}}
        spec["ricci_scalar"] = "\\dfrac{2}{r_c^2} - \\dfrac{2}{L^2}"
        spec["kretschmann"] = "\\dfrac{4}{r_c^4} + \\dfrac{4}{L^4}"
        return spec
    r, theta, mu, a = probe.symbol["r"], probe.symbol["\\theta"], P["mu"], P["a"]
    rates = [sp.Derivative(mu, r), sp.Derivative(mu, (r, 2))]
    spec["printer"], spec["pretty"] = rotating_forms(r, theta, mu, a, rates)
    lapse = "-\\left(1 - \\dfrac{2\\mu r}{r^2 + a^2\\cos^2\\theta}\\right)"
    if system == "rotating":
        spec["components"] = {
            "metric_components": {("t", "t"): lapse, ("\\phi", "\\phi"): TURN},
            "inverse_metric_components": {
                ("t", "t"): "-\\dfrac{\\left(r^2 + a^2\\right)^2 - a^2\\left(r^2 - 2\\mu r + a^2\\right)\\sin^2\\theta}"
                            "{" + RHO + "\\left(r^2 - 2\\mu r + a^2\\right)}",
                ("\\phi", "\\phi"): "\\dfrac{\\left(r^2 - 2\\mu r + a^2\\cos^2\\theta\\right)\\csc^2\\theta}"
                                    "{" + RHO + "\\left(r^2 - 2\\mu r + a^2\\right)}"}}
    else:
        spec["components"] = {"metric_components": {("v", "v"): lapse, ("\\psi", "\\psi"): TURN}}
    return spec


def rotating_forms(r, theta, mu, a, rates):
    """The rotating charts' values written in r^2 + a^2 cos^2(theta), r^2 - 2 mu r + a^2 and r^2 + a^2: each
    has sin^2(theta) written in cos(theta), is factored, and each factor that is one of the sums, up to its
    sign, is printed as the line element writes it."""
    import chart_printer as cp
    import print_charts as pc
    S, C = sp.sin(theta), sp.cos(theta)
    sigma, delta, total, gap, quartic = (sp.Symbol(n, positive=True) for n in ("_Sigma", "_Delta", "_total", "_gap", "_quartic"))
    named = [(sigma, r ** 2 + a ** 2 * C ** 2, "r^2 + a^2\\cos^2\\theta"), (delta, r ** 2 - 2 * mu * r + a ** 2, "r^2 - 2\\mu r + a^2"),
             (total, r ** 2 + a ** 2, "r^2 + a^2"), (gap, r ** 2 - a ** 2 * C ** 2, "r^2 - a^2\\cos^2\\theta"),
             (quartic, (r ** 2 + a ** 2 * C ** 2) ** 2 - 16 * a ** 2 * r ** 2 * C ** 2,
              "\\left(r^2 + a^2\\cos^2\\theta\\right)^2 - 16a^2r^2\\cos^2\\theta")]
    wide = r ** 2 + a ** 2 * C ** 2
    factors = pc.named_factors(named, [(r + a * C, r - a * C, gap),
                                       (wide + 4 * a * r * C, wide - 4 * a * r * C, quartic)])

    def pretty(value):
        v = sp.sympify(value).replace(lambda e: e.is_Pow and e.base == S and e.exp.is_Integer and e.exp > 1,
                                      lambda e: S ** (int(e.exp) % 2) * (1 - C ** 2) ** (int(e.exp) // 2))
        v = factors(v)
        # 1 - cos^2 is sin^2 again wherever it stands as a factor.
        powers = {}
        rest = []
        for f in sp.Mul.make_args(v):
            base, k = (f.base, f.exp) if f.is_Pow else (f, sp.Integer(1))
            if base in (C - 1, C + 1):
                powers[base] = powers.get(base, 0) + k
            else:
                rest.append(f)
        if powers:
            p, q = powers.get(C - 1, 0), powers.get(C + 1, 0)
            if p != q:
                raise ValueError(f"{METRIC}: {value} holds a half of sine squared")
            rest.append((-1) ** p * S ** (2 * p))
        return sp.Mul(*rest)

    def collect(poly, printer):
        """A sum grouped by the mass function and its derivatives, each coefficient in the named factors."""
        e, forward, back = cp.symbolize(sp.expand(poly))
        generators = rates[::-1] + [mu]
        P = sp.Poly(e, *(forward.get(g, g) for g in generators))
        if len(P.terms()) == 1 or P.total_degree() == 0:
            return printer.sum_of(poly)
        terms = []
        for monomial, coeff in sorted(P.terms(), key=lambda mc: tuple(-k for k in mc[0])):
            c, rest = pretty(coeff.as_expr().xreplace(back)).as_coeff_Mul()
            terms.append((c, rest * sp.Mul(*[g ** k for g, k in zip(generators, monomial)])))
        return cp.Sum(terms)
    printer = {"lead": rates[::-1] + [mu, r, a, C, S], "factors": [mu, a, r] + rates + [S, C],
               "flip": False, "named": {p: text for p, _, text in named}, "collect": collect}
    return printer, pretty


# -- the checks ------------------------------------------------------------------------------------
#
# Each chart is held at points, in thirty digits and with no symbolic simplification, to the stress
# tensor its source states or to the published chart it reduces to.

def _zero(value, what, tolerance=TOLERANCE):
    size = abs(complex(sp.N(value, DIGITS)))
    if size > tolerance:
        raise AssertionError(f"{METRIC}: {what} fails, by {size}")


def _points(seed, count=5):
    rng = random.Random(seed)
    for _ in range(count):
        yield lambda low, high, d=13: sp.Rational(rng.randint(low, high), d)


def _mixed(chart):
    lower = chart.geo.einstein_ll()
    return [[sum(chart.geo.ginv[i, k] * sp.sympify(lower[k][j]) for k in range(4)) for j in range(4)] for i in range(4)]


def mass_function(m, sigma, gamma, r):
    """m G(r)/G_0, with G the running constant of the 2000 article, its (3.17)."""
    return m * r ** 3 / (r ** 3 + sigma ** 2 * (r + gamma * m))


def critical(gamma):
    """(Omega, x) = (sigma^2/m^2, r/m) of the critical mass, the 2000 article's (4.11) and (4.14a)."""
    root = sp.sqrt(gamma + 2) * sp.sqrt(9 * gamma + 2)
    omega = (9 * gamma + 2) * root / 8 - sp.Rational(27, 8) * gamma ** 2 - sp.Rational(9, 2) * gamma + sp.Rational(1, 2)
    return omega, root / 4 - sp.Rational(3, 4) * gamma + sp.Rational(1, 2)


def published(metric_id, system):
    """A live page's chart as (reader, matrix of its components, coordinate symbols)."""
    import json
    import verify_metrics as vm
    data = json.loads((vm.METRICS_DIR / f"{metric_id}.json").read_text(encoding="utf-8"))
    chart = next(c for c in data["coordinates"] if c["id"] == system)
    reader = vm.Reader(chart["coords"], [p["symbol"] for p in chart["parameters"]], ())
    values = {tuple(e["indices"]): e["value"] for e in chart["metric_components"]}
    names = chart["coords"]
    return reader, sp.Matrix(4, 4, lambda i, j: reader(values.get((names[i], names[j]), "0"))), [reader.symbol[n] for n in names]


def _static(chart, system):
    """The Einstein tensor in closed form, held to the density 2 mu'/r^2 and the transverse pressure -mu''/r; de Sitter
    space at the centre; the first correction far away, the 2000 article's (4.4a); the critical mass, its (4.11) and (4.14a);
    Hayward's metric as gamma grows at fixed gamma sigma^2; and Schwarzschild's at sigma = 0."""
    R, X = chart.reader, chart.symbols
    P = R.parameters
    r = X[1]
    m, s, g = P["m"], P["sigma"], P["gamma"]
    mixed = _mixed(chart)
    D = r ** 3 + s ** 2 * (r + g * m)
    mu = mass_function(m, s, g, r)
    f = -chart.geo.g[0, 0]
    for draw in _points(43):
        at = {m: draw(3, 30), s: draw(3, 30), g: draw(0, 70), r: draw(2, 60), X[2]: draw(2, 30, 11), X[0]: draw(1, 9), X[3]: draw(1, 9)}
        density = 2 * s ** 2 * m * (2 * r + 3 * g * m) / D ** 2
        across = 2 * s ** 2 * m * (3 * r ** 4 + 6 * g * m * r ** 3 - s ** 2 * r ** 2 - 3 * g * s ** 2 * m * r
                                   - 3 * g ** 2 * s ** 2 * m ** 2) / D ** 3
        for i in range(4):
            for j in range(4):
                want = (-density if i < 2 else across) if i == j else 0
                _zero((mixed[i][j] - want).subs(at), f"{system}: G^{i}_{j}")
        _zero((density - 2 * sp.diff(mu, r) / r ** 2).subs(at), f"{system}: the density is 2 mu'/r^2")
        _zero((across + sp.diff(mu, r, 2) / r).subs(at), f"{system}: the transverse pressure is -mu''/r")
        _zero((f - 1 + 2 * mu / r).subs(at), f"{system}: f is 1 - 2 mu/r")
        small, large = {**at, r: sp.Rational(1, 10 ** 12)}, {**at, r: sp.Integer(10) ** 12}
        if at[g] > 0:
            _zero((((1 - f) / r ** 2).subs(small) - (2 / (g * s ** 2)).subs(at)) * at[s] ** 2, f"{system}: de Sitter at the centre",
                  sp.Float("1e-8"))
        _zero((((f - 1) * r + 2 * m) * r ** 2 - 2 * m * s ** 2).subs(large), f"{system}: f far away", sp.Float("1e-6"))
    for gamma in (sp.Integer(0), sp.Rational(9, 2), sp.Rational(20, 7)):
        omega, x = critical(gamma)
        at = {m: 3, g: gamma, s: 3 * sp.sqrt(omega), r: 3 * x}
        _zero(f.subs(at), f"{system}: f at the critical mass")
        _zero(sp.diff(f, r).subs(at), f"{system}: f' at the critical mass")
    reader, matrix, (t, rh, *_rest) = published("hayward", "static")
    at = {m: sp.Rational(7, 5), s: 0, r: sp.Rational(5, 3), g: 0}
    ell, big = sp.Rational(3, 4), sp.Integer(10) ** 30
    lapse = -matrix[0, 0].subs({reader.parameters["m"]: at[m], reader.parameters["ell"]: ell, rh: at[r]})
    _zero(f.subs({**at, g: big, s: sp.sqrt(2 * ell ** 2 / big)}) - lapse, f"{system}: Hayward's metric as gamma grows")
    _zero(f.subs(at) - 1 + 2 * at[m] / at[r], f"{system}: Schwarzschild's metric at sigma = 0")


def _pulled(chart, other_line, other_coords, other_parameters, jacobian, where, seed, what):
    """The chart is `other` pulled back by dx_other = jacobian dx_chart, at points."""
    import chart_printer as cp
    other = cp.Chart(other_coords, other_parameters, other_line)
    rename = {other.reader.parameters[n]: chart.reader.parameters[n] for n in other.reader.parameters}
    rename.update(dict(zip(other.symbols, where)))
    g = sp.Matrix(other.geo.g).subs(rename, simultaneous=True)
    pulled = jacobian.T * g * jacobian
    for draw in _points(seed, 4):
        at = {x: draw(2, 30, 11) for x in chart.symbols}
        functions = {}
        for name, value in chart.reader.parameters.items():
            if value.is_Symbol:
                at[value] = draw(3, 30)
            else:
                functions[value] = draw(5, 40) + draw(2, 9) * chart.symbols[1]
        for i in range(4):
            for j in range(4):
                _zero((pulled[i, j] - chart.geo.g[i, j]).subs(functions).doit().subs(at), f"{what}, slot {i}{j}")


def _evaporating(chart):
    """The 2006 article's (2.5): G^v_v = G^r_r = -2 mu'/r^2, G^r_v = 2 d_v mu/r^2, G^theta_theta = -mu''/r with
    mu = m(v) r^2/(r^2 + sigma^2), and the apparent horizons."""
    X, P = chart.symbols, chart.reader.parameters
    v, r = X[0], X[1]
    m, s = P["m"], P["sigma"]
    mu = m * r ** 2 / (r ** 2 + s ** 2)
    mixed = _mixed(chart)
    want = sp.zeros(4, 4)
    want[0, 0] = want[1, 1] = -2 * sp.diff(mu, r) / r ** 2
    want[1, 0] = 2 * sp.diff(mu, v) / r ** 2
    want[2, 2] = want[3, 3] = -sp.diff(mu, r, 2) / r
    mass = 3 + 2 * sp.cos(v / 3)
    for draw in _points(86):
        at = {v: draw(1, 60), r: draw(2, 60), s: draw(3, 30), X[2]: draw(2, 30, 11), X[3]: draw(1, 9)}
        for i in range(4):
            for j in range(4):
                _zero((sp.sympify(mixed[i][j]) - want[i, j]).subs(m, mass).doit().subs(at), f"evaporating: G^{i}_{j}")
    edge = m + sp.sqrt(m ** 2 - s ** 2)
    for sign in (1, -1):
        edge = m + sign * sp.sqrt(m ** 2 - s ** 2)
        _zero(chart.geo.g[0, 0].subs(r, edge).subs({m: 5, s: 3}), "evaporating: the apparent horizons")


def _near_horizon(chart):
    """The static chart's f at the critical mass is (r - r_c)^2/L^2 + ..., and the two curvatures are those of
    two dimensional anti-de Sitter space and of a sphere."""
    P, rho = chart.reader.parameters, chart.symbols[1]
    mixed = _mixed(chart)
    r = sp.Symbol("r", positive=True)
    for gamma, approx in ((sp.Rational(9, 2), (sp.Float("4.484184"), sp.Float("4.674351"))), (sp.Integer(0), None)):
        omega, x = critical(gamma)
        w = sp.Rational(118, 15) / sp.pi
        sigma = sp.sqrt(w)
        m = sigma / sp.sqrt(omega)
        f = 1 - 2 * mass_function(m, sigma, gamma, r) / r
        rc = m * x
        L = sp.sqrt(2 / sp.diff(f, r, 2).subs(r, rc))
        at = {P["L"]: L, P["r_c"]: rc, chart.symbols[2]: sp.Rational(3, 4)}
        near = sp.Rational(1, 10 ** 9)
        _zero(f.subs(r, rc + near) / near ** 2 + chart.geo.g[0, 0].subs({rho: near, **at}) / near ** 2,
              "near_horizon: f next to the horizon", sp.Float("1e-7"))
        for i in range(4):
            want = -1 / rc ** 2 if i < 2 else 1 / L ** 2
            _zero(sp.sympify(mixed[i][i]).subs(at).subs(rho, 2) - want, f"near_horizon: G^{i}_{i}")
        if approx:
            _zero(rc - approx[0], "near_horizon: r_c", sp.Float("1e-6"))
            _zero(L - approx[1], "near_horizon: L", sp.Float("1e-6"))
        else:
            _zero(L / m - sp.sqrt(2), "near_horizon: L is sqrt(2) m at gamma = 0")
            _zero(rc / m - 1, "near_horizon: r_c is m at gamma = 0")


def _rotating(chart):
    """Kerr's published chart at mu = G M/c^2, the static chart's at a = 0, and the Einstein tensor's trace and its
    radial part, G^r_r = -2 r^2 mu'/Sigma^2, for the running mass function."""
    X, P = chart.symbols, chart.reader.parameters
    r, theta = X[1], X[2]
    mu, a = P["mu"], P["a"]
    mixed = _mixed(chart)
    reader, kerr, (t, rk, thk, phik) = published("kerr", "boyer_lindquist")
    Q = reader.parameters
    sigma = sp.Rational(5, 7)
    for draw in _points(83):
        values = {r: draw(4, 60), theta: draw(2, 30, 11), a: draw(2, 20), X[3]: 1, X[0]: 1}
        mass = draw(3, 30)
        there = {rk: values[r], thk: values[theta], Q["a"]: values[a], Q["M"]: mass, Q["G"]: 1, reader.c: 1}
        for i in range(4):
            for j in range(4):
                _zero(kerr[i, j].subs(there) - chart.geo.g[i, j].subs(mu, mass).subs(values), f"rotating: Kerr's metric, slot {i}{j}")
        running = mass * r ** 2 / (r ** 2 + sigma ** 2)
        big = r ** 2 + a ** 2 * sp.cos(theta) ** 2
        trace = sum(sp.sympify(mixed[i][i]) for i in range(4))
        _zero((trace + (2 * r * sp.diff(running, r, 2) + 4 * sp.diff(running, r)) / big).subs(mu, running).doit().subs(values),
              "rotating: the Ricci scalar")
        _zero((sp.sympify(mixed[1][1]) + 2 * r ** 2 * sp.diff(running, r) / big ** 2).subs(mu, running).doit().subs(values),
              "rotating: G^r_r")
        still = {**values, a: 0}
        _zero(chart.geo.g[0, 0].subs(mu, running).subs(still) + 1 - 2 * mass * r.subs(values) / (values[r] ** 2 + sigma ** 2),
              "rotating: the static chart at a = 0")


def chart_check(chart, system):
    X, P = chart.symbols, chart.reader.parameters
    if system in ("static", "eddington_finkelstein_ingoing"):
        _static(chart, system)
    if system == "eddington_finkelstein_ingoing":
        # dt = dv - dr/f in the static chart.
        J = sp.eye(4)
        J[0, 1] = -1 / (-chart.geo.g[0, 0])
        _pulled(chart, LINES["static"].replace("<c2>", ""), COORDS["static"], PARAMETERS["static"], J, X, 61, "the static chart")
    if system == "evaporating":
        _evaporating(chart)
    if system == "near_horizon":
        _near_horizon(chart)
    if system == "rotating":
        _rotating(chart)
    if system == "rotating_ingoing":
        # dt = dv - (r^2 + a^2) dr/Delta and d phi = d psi - a dr/Delta, Reuter and Tuiran's (3.19) and (3.20).
        r, a, mu = X[1], P["a"], P["mu"]
        delta = r ** 2 - 2 * mu * r + a ** 2
        J = sp.eye(4)
        J[0, 1], J[3, 1] = -(r ** 2 + a ** 2) / delta, -a / delta
        _pulled(chart, LINES["rotating"].replace("<c2>", "").replace("<c>", ""), COORDS["rotating"], PARAMETERS["rotating"],
                J, X, 62, "the rotating chart")
