"""The charts of the black rings of five dimensions: the supersymmetric ring of Elvang, Emparan, Mateos and
Reall, Phys. Rev. Lett. 93, 211302 (2004), hep-th/0407065; Emparan's dipole ring, JHEP 03 (2004) 064,
hep-th/0402149, at N = 3; and the ring whose 2-sphere spins and whose circle does not, of Figueras, JHEP 07
(2005) 039, hep-th/0505244, and of Mishima and Iguchi, Phys. Rev. D 73, 044030 (2006), hep-th/0504018.
black_rings.md beside this file records each chart's source, what each ring cost to print, the ring with two
angular momenta of Pomeransky and Sen'kov, hep-th/0612005, which did not print within an hour, and the checks.

Every chart is in the signature (-,+,+,+,+), in ring coordinates (t, x, y, psi, phi): x in [-1, 1] runs from
the outside of each ring, x = -1, to the inside, x = 1, y <= -1 labels the rings about the ring's own
circle, psi turns along the ring and phi about the axis of its 2-sphere, and infinity is x = y = -1.

    supersymmetric   Elvang, Emparan, Mateos and Reall's eqs. (1), (3)-(5), with f^-1 written H and H,
                     omega_psi and omega_phi held as names with declared rates; a solution of minimal
                     supergravity with the potential of their eq. (6).
    dipole           Emparan's eqs. (3.14)-(3.16) at N = 3, where the dilaton is constant: a solution of
                     Einstein-Maxwell theory, balanced by his eq. (3.22).
    rotating_sphere  Figueras's eqs. (2.1)-(2.2), with his lambda written nu, so that at a = 0 it is the
                     static ring, Emparan's eq. (3.1), hep-th/0402149, at lambda = nu, whose horizon is
                     y = -1/nu, term by term.
"""
import itertools

import sympy as sp

METRIC = "black_rings"
CHARTS = ("supersymmetric", "dipole", "rotating_sphere")
NAMES = {"supersymmetric": "Supersymmetric Ring, Ring Coordinates",
         "dipole": "Dipole Ring, Ring Coordinates",
         "rotating_sphere": "Rotating 2-Sphere, Ring Coordinates"}

DIMENSIONS = {
    (METRIC, "rotating_sphere"): {"t": "T", "x": "1", "y": "1", "\\psi": "1", "\\phi": "1", "R": "L", "a": "L",
                                  "\\nu": "1", "y_h": "1"},
    (METRIC, "dipole"): {"t": "T", "x": "1", "y": "1", "\\psi": "1", "\\phi": "1", "R": "L", "\\lambda": "1",
                         "\\nu": "1", "\\mu": "1", "C": "1"},
    (METRIC, "supersymmetric"): {"t": "T", "x": "1", "y": "1", "\\psi": "1", "\\phi": "1", "R": "L", "Q": "L^2",
                                 "q": "L", "H": "1", "\\omega_\\psi": "L", "\\omega_\\phi": "L"},
}

# The supersymmetric ring of Elvang, Emparan, Mateos and Reall, hep-th/0407065 eqs. (1), (3)-(6): H = 1/f and
# the two components of omega are held as names, each with the first derivatives its definition has, so that
# every value is a rational function of x, y, H, omega_psi and omega_phi.
SUSY_H = ("H = 1 + \\dfrac{Q - q^2}{2R^2}\\left(x - y\\right) - \\dfrac{q^2}{4R^2}\\left(x^2 - y^2\\right)")
SUSY_PSI = ("\\omega_\\psi = \\dfrac{3q}{2}\\left(1 + y\\right) + \\dfrac{q\\left(1 - y^2\\right)}{8R^2}"
            "\\left(3Q - q^2\\left(3 + x + y\\right)\\right)")
SUSY_PHI = ("\\omega_\\phi = -\\dfrac{q\\left(1 - x^2\\right)}{8R^2}\\left(3Q - q^2\\left(3 + x + y\\right)\\right)")
HELD = {(METRIC, "supersymmetric"): ("H", "omega_psi", "omega_phi")}
RATES = {(METRIC, "supersymmetric"): {
    "H": {"x": "\\dfrac{Q - q^2 - q^2x}{2R^2}", "y": "-\\dfrac{Q - q^2 - q^2y}{2R^2}"},
    "omega_psi": {"x": "-\\dfrac{q^3\\left(1 - y^2\\right)}{8R^2}",
                  "y": "\\dfrac{3q}{2} - \\dfrac{q}{8R^2}\\left(2y\\left(3Q - q^2\\left(3 + x + y\\right)\\right)"
                       " + q^2\\left(1 - y^2\\right)\\right)"},
    "omega_phi": {"x": "\\dfrac{q}{8R^2}\\left(2x\\left(3Q - q^2\\left(3 + x + y\\right)\\right) + q^2\\left(1 - x^2\\right)\\right)",
                  "y": "\\dfrac{q^3\\left(1 - x^2\\right)}{8R^2}"}}}


# Emparan's dipole ring, hep-th/0402149 eqs. (3.14)-(3.16), at N = 3, where alpha^2 = 4/N - 4/3 = 0: a solution of
# Einstein-Maxwell theory. C is the constant of black Saturn's ring chart, the same in lambda and nu.
C_DIPOLE = "C = \\sqrt{\\lambda\\left(\\lambda - \\nu\\right)\\dfrac{1 + \\lambda}{1 - \\lambda}}"
FX, FY = "\\left(1 + \\lambda x\\right)", "\\left(1 + \\lambda y\\right)"
GX = "\\left(1 - x^2\\right)\\left(1 + \\nu x\\right)"
GY = "\\left(1 - y^2\\right)\\left(1 + \\nu y\\right)"
HX, HY = "\\left(1 - \\mu x\\right)", "\\left(1 - \\mu y\\right)"
DIPOLE_PERIOD = " \\in \\left[0, \\dfrac{2\\pi\\left(1 + \\mu\\right)^{3/2}\\sqrt{1 - \\lambda}}{1 - \\nu}\\right)"


def _dipole(c):
    ct = "c\\,dt" if c else "dt"
    return ("ds^2 = -\\dfrac{" + FY + HX + "}{" + FX + HY + "}\\left(" + ct + " + \\dfrac{C\\,R\\left(1 + y\\right)}{1 + \\lambda y}"
            "d\\psi\\right)^2 + \\dfrac{R^2" + FX + HX + HY + "^2}{\\left(x - y\\right)^2}\\left(\\dfrac{dx^2}{" + GX + "} - \\dfrac{dy^2}{"
            + GY + "} - \\dfrac{" + GY + "}{" + FY + HY + "^3}d\\psi^2 + \\dfrac{" + GX + "}{" + FX + HX + "^3}d\\phi^2\\right)")


def _supersymmetric(c):
    ct = "c\\,dt" if c else "dt"
    return ("ds^2 = -\\dfrac{1}{H^2}\\left(" + ct + " + \\omega_\\psi\\,d\\psi + \\omega_\\phi\\,d\\phi\\right)^2"
            " + \\dfrac{HR^2}{\\left(x - y\\right)^2}\\left(\\dfrac{dx^2}{1 - x^2} + \\dfrac{dy^2}{y^2 - 1}"
            " + \\left(y^2 - 1\\right)d\\psi^2 + \\left(1 - x^2\\right)d\\phi^2\\right)")

REALS = " \\in (-\\infty, \\infty)"


def _f(s):
    """Figueras's F(lambda, s) with his lambda written nu."""
    return "\\left(1 + \\nu " + s + " + \\dfrac{a^2" + s + "^2}{R^2}\\right)"


def _h(s):
    """Figueras's H(lambda, s, the other coordinate), symmetric in x^2 y^2 beyond its first two terms."""
    return "\\left(1 + \\nu " + s + " + \\dfrac{a^2x^2y^2}{R^2}\\right)"


Y_H = "y_h = -\\dfrac{R^2}{2a^2}\\left(\\nu - \\sqrt{\\nu^2 - \\dfrac{4a^2}{R^2}}\\right)"
PERIOD = " \\in \\left[0, \\dfrac{2\\pi}{\\sqrt{1 - \\nu + a^2/R^2}}\\right)"


def _rotating_sphere(c):
    ct = "c\\,dt" if c else "dt"
    return ("ds^2 = -\\dfrac{" + _h("y") + "}{" + _h("x") + "}\\left(" + ct + " - \\dfrac{\\nu a y\\left(1 - x^2\\right)}{"
            + _h("y") + "}d\\phi\\right)^2 + \\dfrac{R^2" + _h("x") + "}{\\left(x - y\\right)^2}\\left(\\dfrac{dx^2}{\\left(1"
            " - x^2\\right)" + _f("x") + "} + \\dfrac{dy^2}{\\left(y^2 - 1\\right)" + _f("y") + "} + \\dfrac{\\left(y^2 - 1\\right)"
            + _f("x") + "}{" + _h("x") + "}d\\psi^2 + \\dfrac{\\left(1 - x^2\\right)" + _f("y") + "}{" + _h("y") + "}d\\phi^2\\right)")


# Emparan's static ring, his eq. (3.1) at lambda = nu with F(s) = 1 + nu s and G(s) = (1 - s^2)(1 + nu s),
# in the chart x^0 = ct: what the chart is at a = 0.
STATIC = ("ds^2 = -\\dfrac{1 + \\nu y}{1 + \\nu x}dt^2 + \\dfrac{R^2\\left(1 + \\nu x\\right)}{\\left(x - y\\right)^2}\\left("
          "-\\left(1 - y^2\\right)d\\psi^2 - \\dfrac{dy^2}{\\left(1 - y^2\\right)\\left(1 + \\nu y\\right)}"
          " + \\dfrac{dx^2}{\\left(1 - x^2\\right)\\left(1 + \\nu x\\right)} + \\left(1 - x^2\\right)d\\phi^2\\right)")

SYSTEMS = {
    "supersymmetric": {"coords": ["t", "x", "y", "\\psi", "\\phi"], "parameters": ["R", "Q", "q", SUSY_H, SUSY_PSI, SUSY_PHI],
                       "domains": ["t" + REALS, "x \\in [-1, 1]", "y \\in (-\\infty, -1]", "\\psi \\in [0, 2\\pi)",
                                   "\\phi \\in [0, 2\\pi)", "y \\to -\\infty \\;\\text{(the horizon, down an infinite throat)}",
                                   "x = y = -1 \\;\\text{(infinity)}"],
                       "line": _supersymmetric},
    "dipole": {"coords": ["t", "x", "y", "\\psi", "\\phi"], "parameters": ["R", "\\lambda", "\\nu", "\\mu", C_DIPOLE],
               "domains": ["t" + REALS, "x \\in [-1, 1]", "y \\in (-1/\\nu, -1]", "\\psi" + DIPOLE_PERIOD,
                           "\\phi" + DIPOLE_PERIOD, "y = -1/\\nu \\;\\text{(the horizon)}",
                           "y = -1/\\lambda \\;\\text{(the ergosurface)}", "x = y = -1 \\;\\text{(infinity)}"],
               "line": _dipole},
    "rotating_sphere": {"coords": ["t", "x", "y", "\\psi", "\\phi"], "parameters": ["R", "a", "\\nu", Y_H],
                        "domains": ["t" + REALS, "x \\in [-1, 1]", "y \\in (y_h, -1]", "\\psi" + PERIOD,
                                    "\\phi" + PERIOD, "y = y_h \\;\\text{(the horizon)}",
                                    "1 + \\nu y + \\dfrac{a^2x^2y^2}{R^2} = 0 \\;\\text{(the ergosurface, its largest root)}",
                                    "x = 1 \\;\\text{(the disc with a conical singularity)}",
                                    "x = y = -1 \\;\\text{(infinity)}"],
                        "line": _rotating_sphere},
}

PRINT = None


def register(module):
    global PRINT
    PRINT = module
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    """The chart: its line element, the same in the chart x^0 = ct, the printer's order of names, and its
    check."""
    import verify_metrics as vm
    chart = SYSTEMS[system]
    probe = vm.Reader(chart["coords"], chart["parameters"], ())
    x, y = probe.symbol["x"], probe.symbol["y"]
    P = probe.parameters
    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": chart["line"](True)},
        "chart_line_element": chart["line"](False),
        "check": lambda built: check_chart(built, system),
    }
    if system == "supersymmetric":
        key = (METRIC, system)
        held = vm.Reader(chart["coords"], chart["parameters"], (), held=HELD[key], rates=RATES[key])
        names = [held.parameters[n] for n in ("H", "omega_psi", "omega_phi")]
        lead = [y, x, *names, P["q"], P["Q"], P["R"]]
        # The held names print as the line element writes them.
        overrides = {names[1]: "\\omega_\\psi", names[2]: "\\omega_\\phi"}
        spec["printer"] = {"lead": lead, "factors": lead[::-1], "flip": False, "overrides": overrides}
        spec["reduce"] = lambda value: vm.norm(held.by_rates(value))
        # R is the ring's radius, so the Ricci scalar is printed bare.
        spec["bare_scalar"] = True
        return spec
    if system == "dipole":
        C = sp.Symbol("C", positive=True)
        spec["pretty"] = spec["bracketed"] = PRINT.black_saturn_ring_pretty(P["C"], C, P["lambda"], P["nu"])
        lead = [y, x, P["mu"], P["lambda"], P["nu"], C, P["R"]]
        spec["printer"] = {"lead": lead, "factors": [C, P["R"], P["lambda"], P["nu"], P["mu"], x, y], "flip": False}
        spec["kretschmann_text"] = dipole_scalar
        spec["bare_scalar"] = True
        return spec
    lead = [y, x, P["a"], P["nu"], P["R"]]
    spec["printer"] = {"lead": lead, "factors": lead[::-1], "flip": False}
    return spec


# Two rings, each with 2a/R < nu < 1 + a^2/R^2, and three events off the axes x = +-1 and y = -1, between
# the horizon y_h and y = -1.
DIGITS = 40
TOLERANCE = sp.Float("1e-25")
CASES = [{"R": 2, "a": sp.Rational(1, 2), "nu": sp.Rational(3, 5)},
         {"R": 1, "a": sp.Rational(1, 5), "nu": sp.Rational(9, 10)}]
POINTS = [(sp.Rational(3, 10), sp.Rational(-7, 5)), (sp.Rational(-3, 5), sp.Rational(-6, 5)),
          (sp.Rational(4, 5), sp.Rational(-11, 10))]


def _zero(value, what):
    number = complex(sp.N(value, DIGITS))
    if abs(number) > TOLERANCE:
        raise AssertionError(f"{METRIC}: {what}, off by {number}")


def dipole_scalar(chart):
    """The dipole chart's Kretschmann scalar as one sum over one denominator: its numerator, some 2,700 terms
    in x, y and the parameters, is printed expanded and the denominator factored."""
    numerator, denominator = sp.fraction(sp.together(chart.geo.kretschmann()))
    return chart.printer(sp.expand(numerator) / sp.factor(denominator))


DIPOLE_CASES = [{"R": sp.Rational(3, 2), "lambda": sp.Rational(1, 2), "nu": sp.Rational(1, 5), "mu": sp.Rational(3, 10)},
                {"R": 1, "lambda": sp.Rational(4, 5), "nu": sp.Rational(3, 5), "mu": sp.Rational(7, 10)}]
DIPOLE_POINTS = [(sp.Rational(1, 3), sp.Rational(-17, 10)), (sp.Rational(-1, 2), sp.Rational(-3, 2)),
                 (sp.Rational(3, 4), sp.Rational(-6, 5))]


def dipole_potential(chart, values):
    """Emparan's eq. (3.16) at N = 3 with his k_1 = 0, A_phi = sqrt(3) C(nu, -mu) R (1 + x)/(1 - mu x) with
    C(nu, -mu) = sqrt(mu (mu + nu)(1 - mu)/(1 + mu)), which vanishes on the axis x = -1."""
    P = chart.reader.parameters
    x = chart.symbols[1]
    mu, nu, R = (values[P[k]] for k in ("mu", "nu", "R"))
    D = sp.sqrt(mu * (mu + nu) * (1 - mu) / (1 + mu))
    return [0, 0, 0, 0, sp.sqrt(3) * D * R * (1 + x) / (1 - mu * x)]


def check_dipole(chart):
    """The dipole ring at N = 3 against Emparan's equations of his action (2.1) with the dilaton constant,
    R_ab = (1/2)(F_ac F_b^c - (1/6) g_ab F^2) and nabla_a F^ab = 0, with the potential of his eq. (3.16), at six
    events in forty digits; and at mu = 0 and lambda = nu it is Emparan's static ring, term by term."""
    import chart_printer as cp
    import verify_metrics as vm
    s = chart.symbols
    P = chart.reader.parameters
    x, y = s[1], s[2]
    ricci = chart.geo.ricci_ll()
    for case in DIPOLE_CASES:
        values = {P[k]: v for k, v in case.items()}
        g = chart.geo.g.subs(values)
        A = dipole_potential(chart, values)
        F = sp.Matrix(5, 5, lambda a, b: sp.diff(A[b], s[a]) - sp.diff(A[a], s[b]))
        ginv = g.inv(method="LU")
        root = sp.sqrt(-g.det(method="berkowitz"))
        Fup = ginv * F * ginv
        divergence = [sum(sp.diff(root * Fup[m, n], s[m]) for m in range(5)) for n in range(5)]
        for x0, y0 in DIPOLE_POINTS:
            at = {x: x0, y: y0}
            gn, ginvn, Fn = g.subs(at).evalf(DIGITS), ginv.subs(at).evalf(DIGITS), F.subs(at).evalf(DIGITS)
            F2 = sum(Fn[a, b] * (ginvn * Fn * ginvn)[a, b] for a in range(5) for b in range(5))
            FF = Fn * ginvn * Fn.T
            for a in range(5):
                for b in range(a, 5):
                    value = sp.sympify(vm._at(ricci, (a, b))).subs(values).subs(at).evalf(DIGITS)
                    _zero(value - (FF[a, b] - gn[a, b] * F2 / 6) / 2,
                          f"dipole: the Einstein-Maxwell equation fails in slot {chart.coords_tex[a]}{chart.coords_tex[b]} at {case}, {at}")
            for n in range(5):
                _zero(divergence[n].subs(at), f"dipole: Maxwell's equation fails in x^{n} at {case}, {at}")
    static = cp.Chart(chart.coords_tex, ["R", "\\nu"], STATIC)
    Q = static.reader.parameters
    at = dict(zip(static.symbols, s))
    at.update({Q["R"]: P["R"], Q["nu"]: P["nu"]})
    gs = static.geo.g.subs(at, simultaneous=True)
    for i in range(5):
        for j in range(i, 5):
            if vm.norm(chart.geo.g[i, j].subs({P["mu"]: 0}).subs(P["lambda"], P["nu"]) - gs[i, j]) != 0:
                raise AssertionError(f"{METRIC}/dipole: at mu = 0 and lambda = nu slot {i}{j} is not the static ring's")


# Supersymmetric rings with R < (Q - q^2)/(2q), free of closed timelike curves, and three events off the axes.
SUSY_CASES = [{"R": sp.Rational(1, 2), "Q": 3, "q": 1}, {"R": 1, "Q": 5, "q": sp.Rational(1, 1)},
              {"R": sp.Rational(3, 4), "Q": sp.Rational(9, 2), "q": sp.Rational(6, 5)}]
SUSY_POINTS = [(sp.Rational(1, 3), sp.Rational(-17, 10)), (sp.Rational(-1, 2), sp.Rational(-5, 2)),
               (sp.Rational(3, 4), sp.Rational(-6, 5))]
# The sign of sqrt(-g) nabla_a F^ab against (1/2 sqrt 3) eps^{bcdef} F_cd F_ef, with eps^{01234} = 1 in the
# chart's order (t, x, y, psi, phi), as the check last found it.
ORIENTATION = {}


def _explicit(chart, value):
    """A value with the held names written out and their derivatives taken."""
    value = sp.sympify(value)
    for function, definition in chart.reader.held.items():
        value = value.replace(
            lambda e, function=function: isinstance(e, sp.core.function.AppliedUndef) and e.func == function.func,
            lambda e, function=function, definition=definition:
                definition.subs(dict(zip(function.args, e.args)), simultaneous=True))
    return value.doit()


def susy_potential(chart, values):
    """Elvang, Emparan, Mateos and Reall's eq. (5), A = (sqrt 3/2)(f (dt + omega) - (q/2)((1 + x) d phi
    + (1 + y) d psi)), in the chart x^0 = ct, the held names written out, at the parameters `values`."""
    s = chart.symbols
    P = chart.reader.parameters
    x, y = s[1], s[2]
    H, wpsi, wphi = (_explicit(chart, P[n]).subs(values) for n in ("H", "omega_psi", "omega_phi"))
    q = values[P["q"]]
    k = sp.sqrt(3) / 2
    return [k / H, 0, 0, k * (wpsi / H - q * (1 + y) / 2), k * (wphi / H - q * (1 + x) / 2)]


def check_susy(chart, cases=SUSY_CASES, metric=None):
    """The supersymmetric ring against minimal supergravity, Elvang, Emparan, Mateos and Reall's action (A.1)
    of hep-th/0408120: R_ab = 2 F_ac F_b^c - (1/3) g_ab F^2, and sqrt(-g) nabla_a F^ab = (1/2 sqrt 3)
    eps^{bcdef} F_cd F_ef up to the sign the orientation fixes, the same sign at every event, at nine events
    in forty digits. `metric` replaces the chart's metric, held names written out, for a control."""
    import verify_metrics as vm
    s = chart.symbols
    P = chart.reader.parameters
    x, y = s[1], s[2]
    ricci = chart.geo.ricci_ll()
    sign = None
    for case in cases:
        values = {P[k]: v for k, v in case.items()}
        g = (metric if metric is not None else chart.geo.g.applyfunc(lambda e: _explicit(chart, e))).subs(values)
        A = susy_potential(chart, values)
        F = sp.Matrix(5, 5, lambda a, b: sp.diff(A[b], s[a]) - sp.diff(A[a], s[b]))
        ginv = g.inv(method="LU")
        root = sp.sqrt(-g.det(method="berkowitz"))
        Fup = ginv * F * ginv
        divergence = [sum(sp.diff(root * Fup[m, n], s[m]) for m in range(5)) for n in range(5)]
        for x0, y0 in SUSY_POINTS:
            at = {x: x0, y: y0}
            gn, ginvn, Fn = g.subs(at).evalf(DIGITS), ginv.subs(at).evalf(DIGITS), F.subs(at).evalf(DIGITS)
            F2 = sum(Fn[a, b] * (ginvn * Fn * ginvn)[a, b] for a in range(5) for b in range(5))
            FF = Fn * ginvn * Fn.T
            for a in range(5):
                for b in range(a, 5):
                    if metric is None:
                        value = _explicit(chart, vm._at(ricci, (a, b))).subs(values).subs(at).evalf(DIGITS)
                    else:
                        value = None
                    if value is not None:
                        _zero(value - 2 * FF[a, b] + gn[a, b] * F2 / 3,
                              f"supersymmetric: the Einstein equation fails in slot {chart.coords_tex[a]}{chart.coords_tex[b]} at {case}, {at}")
            for n in range(5):
                others = [i for i in range(5) if i != n]
                source = 0
                for perm in itertools.permutations(others):
                    order = [n, *perm]
                    parity = (-1) ** sum(1 for i in range(5) for j in range(i + 1, 5) if order[i] > order[j])
                    source += parity * Fn[perm[0], perm[1]] * Fn[perm[2], perm[3]]
                lhs = divergence[n].subs(at).evalf(DIGITS)
                if abs(complex(source)) < 1e-20:
                    _zero(lhs, f"supersymmetric: Maxwell's equation fails where the Chern-Simons source vanishes, x^{n}")
                    continue
                ratio = complex(lhs / source) * 2 * float(sp.sqrt(3))
                here = 1 if ratio.real > 0 else -1
                sign = here if sign is None else sign
                if abs(ratio - sign) > 1e-15:
                    raise AssertionError(f"{METRIC}: Maxwell's equation with the Chern-Simons term fails in x^{n} at "
                                         f"{case}, {at}: sqrt(-g) div F/(eps F F) is {ratio / (2 * float(sp.sqrt(3)))}")
    if sign is None:
        raise AssertionError(f"{METRIC}: the Chern-Simons source vanished at every event, so nothing was compared")
    ORIENTATION["supersymmetric"] = sign
    return sign


def point_ricci(g, coords, digits=DIGITS):
    """For the page's tests, the Ricci tensor R_ab of the metric g, a matrix in the five coordinates with numbers for its
    parameters and depending on x and y alone, as a function of the event (x, y): the first and second
    derivatives of g are taken exactly once, evaluated at the event, and the Christoffel symbols and their
    derivatives are put together from those numbers."""
    import mpmath as mp
    x, y = coords[1], coords[2]
    first = {x: g.diff(x), y: g.diff(y)}
    second = {(u, v): first[u].diff(v) for u in (x, y) for v in (x, y)}
    return lambda point: _ricci_from(g, first, second, x, y, point, digits, mp)


def _ricci_from(g, first, second, x, y, point, digits, mp):
    mp.mp.dps = digits + 10
    n = 5
    num = lambda e: mp.mpf(sp.N(e.subs({x: point[0], y: point[1]}), digits + 10)) if e != 0 else mp.mpf(0)  # noqa: E731
    G = mp.matrix([[num(g[a, b]) for b in range(n)] for a in range(n)])
    Gi = G ** -1
    dG = [mp.zeros(n, n) for _ in range(n)]
    ddG = [[mp.zeros(n, n) for _ in range(n)] for _ in range(n)]
    for i, u in ((1, x), (2, y)):
        dG[i] = mp.matrix([[num(first[u][a, b]) for b in range(n)] for a in range(n)])
        for j, v in ((1, x), (2, y)):
            ddG[i][j] = mp.matrix([[num(second[(u, v)][a, b]) for b in range(n)] for a in range(n)])
    L = [[[(dG[a][c, b] + dG[b][c, a] - dG[c][a, b]) / 2 for b in range(n)] for a in range(n)] for c in range(n)]
    Gam = [[[sum(Gi[d, c] * L[c][a][b] for c in range(n)) for b in range(n)] for a in range(n)] for d in range(n)]
    dL = [[[[(ddG[a][e][c, b] + ddG[b][e][c, a] - ddG[c][e][a, b]) / 2 for b in range(n)] for a in range(n)]
           for c in range(n)] for e in range(n)]
    dGi = [-(Gi * dG[e] * Gi) for e in range(n)]
    dGam = [[[[sum(dGi[e][d, c] * L[c][a][b] + Gi[d, c] * dL[e][c][a][b] for c in range(n)) for b in range(n)]
              for a in range(n)] for d in range(n)] for e in range(n)]
    return mp.matrix([[sum(dGam[c][c][a][b] - dGam[b][c][a][c] + sum(Gam[c][c][d] * Gam[d][a][b] - Gam[c][b][d] * Gam[d][a][c]
                                                                       for d in range(n)) for c in range(n))
                       for b in range(n)] for a in range(n)])


def check_chart(chart, system):
    """Each chart against its theory: the supersymmetric ring by check_susy, the dipole ring by check_dipole,
    and Figueras's ring a vacuum, every component of its Ricci tensor exactly zero; at a = 0 the static ring of
    Emparan's eq. (3.1) at lambda = nu, term by term; and its horizon y_h a zero of g^yy, the larger root of
    1 + nu y + a^2 y^2/R^2, at every event of both rings."""
    import chart_printer as cp
    import verify_metrics as vm
    if system == "supersymmetric":
        check_susy(chart)
        return
    if system == "dipole":
        check_dipole(chart)
        return
    s = chart.symbols
    P = chart.reader.parameters
    ricci = chart.geo.ricci_ll()
    for i in range(5):
        for j in range(i, 5):
            if vm.norm(vm._at(ricci, (i, j))) != 0:
                raise AssertionError(f"{METRIC}/{system}: R_{chart.coords_tex[i]}{chart.coords_tex[j]} is not zero")
    static = cp.Chart(chart.coords_tex, ["R", "\\nu"], STATIC)
    Q = static.reader.parameters
    at = dict(zip(static.symbols, s))
    at.update({Q["R"]: P["R"], Q["nu"]: P["nu"]})
    gs = static.geo.g.subs(at, simultaneous=True)
    for i in range(5):
        for j in range(i, 5):
            if vm.norm(chart.geo.g[i, j].subs(P["a"], 0) - gs[i, j]) != 0:
                raise AssertionError(f"{METRIC}/{system}: at a = 0 slot {i}{j} is not the static ring's")
    for case in CASES:
        values = {P[k]: v for k, v in case.items()}
        for x0, _ in POINTS:
            at = {**values, s[1]: x0}
            _zero(chart.geo.ginv[2, 2].subs(s[2], P["y_h"]).subs(at), f"g^yy does not vanish at y_h for {case}")
