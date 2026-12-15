"""The charts of the football: flat space of four dimensions times a sphere with a wedge cut out between
its poles, a brane of three space dimensions at each pole, of Carroll and Guica, hep-th/0302067, with the
de Sitter branes of Navarro, JCAP 0309 (2003) 004, hep-th/0302129, and the warped solution of the gauged
supergravity of six dimensions of Gibbons, Guven and Pope, Phys. Lett. B 595 (2004) 498, hep-th/0307238.
football_extra_dimensions.md beside this file records each chart's source.

Every chart is in the signature (-,+,+,+,+,+). The radius a of the sphere, the fraction alpha of a full turn
left around a brane, the cosmological constant Lambda of six dimensions, the tension sigma of a brane, the
gravitational constant G_6 of six dimensions and the deficit angle delta = 8 pi G_6 sigma/c^4 mean the same
in every chart:

    football          Carroll and Guica's eqs. (2), (8) and (24), Lambda = 1/(2a^2) and the magnetic field B
                      through the sphere with 8 pi G_6 B^2/c^4 = 1/a^2, branes at theta = 0 and theta = pi;
    conformal_plane   their eqs. (14) and (20), the same football conformal to a plane, with their r written
                      rho and their r_0 set to a, so that u = (rho/a)^alpha = tan(theta/2);
    de_sitter_branes  Navarro's eqs. (4)-(5), the branes expanding at the rate H when the flux is not tuned:
                      Lambda = 1/(2a^2) + 9H^2/(2c^2) and 8 pi G_6 B^2/c^4 = 1/a^2 - 3H^2/c^2;
    supergravity      Gibbons, Guven and Pope's eqs. (2.19)-(2.20), with their psi written phi and the deficit
                      2 pi (1 - alpha) at r = 0 of their section 3, so that F = 2 sqrt(2) alpha r/(r_1 f_1^2)
                      dr ^ dphi, the dilaton is ln(f_1/f_0) and the gauge coupling is 1/(sqrt(2) r_0).

The conformal plane is the football under u = tan(theta/2), Navarro's chart at H = 0 is the football, and
the supergravity chart at r_1 = r_0 is the football of radius r_0/2 under r = r_0 tan(theta/2).
"""
import sympy as sp
from sympy.core.function import AppliedUndef

METRIC = "football_extra_dimensions"
CHARTS = ("football", "conformal_plane", "de_sitter_branes", "supergravity", "warped")
NAMES = {"football": "Carroll and Guica, Polar Angles",
         "conformal_plane": "Carroll and Guica, Conformal Plane",
         "de_sitter_branes": "Navarro, de Sitter Branes",
         "supergravity": "Gibbons, Güven, and Pope, Warped Supergravity",
         "warped": "Mukohyama, Sendouda, Yoshiguchi, and Kinoshita, Warped Football"}

LARGE = ["t", "x", "y", "z"]
COORDS = {"football": LARGE + ["\\theta", "\\phi"], "conformal_plane": LARGE + ["\\rho", "\\phi"],
          "de_sitter_branes": LARGE + ["\\theta", "\\phi"], "supergravity": LARGE + ["r", "\\phi"],
          "warped": ["\\tau", "\\xi_1", "\\xi_2", "\\xi_3", "r", "\\chi"]}
U_PLANE = "u = \\left(\\dfrac{\\rho}{a}\\right)^\\alpha"
F_0 = "f_0 = 1 + \\dfrac{r^2}{r_0^2}"
F_1 = "f_1 = 1 + \\dfrac{r^2}{r_1^2}"
F_WARPED = "f = 1 - \\dfrac{\\Lambda r^2}{10} - \\dfrac{\\mu}{r^3} - \\dfrac{b^2}{12r^6}"
PARAMETERS = {"football": ["a", "\\alpha"], "conformal_plane": ["a", "\\alpha", U_PLANE],
              "de_sitter_branes": ["a", "\\alpha", "H"], "supergravity": ["\\alpha", "r_0", "r_1", F_0, F_1],
              "warped": ["\\Lambda", "\\mu", "b", F_WARPED]}
_DIMS = {"t": "T", "x": "L", "y": "L", "z": "L", "\\theta": "1", "\\phi": "1", "\\rho": "L", "r": "L",
         "a": "L", "\\alpha": "1", "u": "1", "H": "1/T", "r_0": "L", "r_1": "L", "f_0": "1", "f_1": "1",
         "\\tau": "1", "\\xi_1": "1", "\\xi_2": "1", "\\xi_3": "1", "\\chi": "L", "\\Lambda": "1/L^2", "\\mu": "L^3",
         "b": "L^3", "f": "1"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
# The plane holds its power of the radius as a name with its slope declared, so that every value is
# rational in u and rho, among which no relation is left for any alpha. The supergravity chart holds
# nothing: f_0 and f_1 are both quadratics in r, related by r_0^2 f_0 - r_1^2 f_1 = r_0^2 - r_1^2, so a
# value held in them would not be written one way; its values are worked in r and printed with each
# whole factor r^2 + r_0^2 written r_0^2 f_0 and r^2 + r_1^2 written r_1^2 f_1, by named_factors.
HELD = {(METRIC, "conformal_plane"): ("u",)}
RATES = {(METRIC, "conformal_plane"): {"u": {"\\rho": "\\dfrac{\\alpha u}{\\rho}"}}}

REALS = " \\in (-\\infty, \\infty)"
POLES = "\\theta = 0 \\text{ and } \\theta = \\pi \\;\\text{(the branes)}"
DOMAINS = {
    "football": [c + REALS for c in LARGE] + ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)", POLES],
    "conformal_plane": [c + REALS for c in LARGE] + ["\\rho \\in (0, \\infty)", "\\phi \\in [0, 2\\pi)",
                                                     "\\rho = 0 \\text{ and } \\rho \\to \\infty \\;\\text{(the branes)}"],
    "de_sitter_branes": [c + REALS for c in LARGE] + ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)", POLES],
    "supergravity": [c + REALS for c in LARGE] + ["r \\in (0, \\infty)", "\\phi \\in [0, 2\\pi)",
                                                  "r = 0 \\text{ and } r \\to \\infty \\;\\text{(the branes)}"],
    "warped": ["\\tau" + REALS, "\\xi_1" + REALS, "\\xi_2" + REALS, "\\xi_3" + REALS, "r \\in (r_-, r_+)",
               "\\chi \\in [0, (2\\pi - \\delta_+)/\\kappa_+)", "r = r_- \\text{ and } r = r_+ \\;\\text{(the branes)}"],
}
FLAT = "dx^2 + dy^2 + dz^2"


def line(system, c2):
    """The line element, with c2 = "c^2" as the file prints it and "" in the chart x^0 = ct."""
    if system == "football":
        return (f"ds^2 = -{c2}dt^2 + {FLAT} + a^2\\left(d\\theta^2 + \\alpha^2\\sin^2\\theta\\,d\\phi^2\\right)")
    if system == "conformal_plane":
        return (f"ds^2 = -{c2}dt^2 + {FLAT} + \\dfrac{{4\\alpha^2a^2}}{{\\rho^2\\left(u + u^{{-1}}\\right)^2}}"
                "\\left(d\\rho^2 + \\rho^2d\\phi^2\\right)")
    if system == "de_sitter_branes":
        rate = "Ht" if c2 else "Ht/c"
        return (f"ds^2 = -{c2}dt^2 + e^{{2{rate}}}\\left({FLAT}\\right)"
                " + a^2\\left(d\\theta^2 + \\alpha^2\\sin^2\\theta\\,d\\phi^2\\right)")
    if system == "warped":
        return ("ds^2 = r^2\\left(-d\\tau^2 + e^{2\\tau}\\left(d\\xi_1^2 + d\\xi_2^2 + d\\xi_3^2\\right)\\right)"
                " + \\dfrac{dr^2}{f} + f\\,d\\chi^2")
    return (f"ds^2 = \\sqrt{{\\dfrac{{f_1}}{{f_0}}}}\\left(-{c2}dt^2 + {FLAT} + \\dfrac{{dr^2}}{{f_0^2}}"
            " + \\dfrac{\\alpha^2r^2\\,d\\phi^2}{f_1^2}\\right)")


PRINT = None


def register(module):
    global PRINT
    PRINT = module
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    """One chart: its line element, the same in the chart x^0 = ct, the printer's order of names, and
    the check of the chart against its field equations."""
    import verify_metrics as vm
    coords = COORDS[system]
    key = (METRIC, system)
    probe = vm.Reader(coords, PARAMETERS[system], (), held=HELD.get(key, ()), rates=RATES.get(key))
    P = probe.parameters
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": line(system, "c^2")},
            "chart_line_element": line(system, ""),
            "check": lambda chart: check_chart(chart, system)}
    if system == "football":
        spec["printer"] = {"lead": [P["a"], P["alpha"]], "flip": False}
        spec["ricci_scalar"] = "\\dfrac{2}{a^2}"
        spec["kretschmann"] = "\\dfrac{4}{a^4}"
    elif system == "de_sitter_branes":
        spec["printer"] = {"lead": [P["a"], P["alpha"], P["H"]], "flip": False}
        spec["time"] = "t"
        spec["ricci_scalar"] = "\\dfrac{12H^2}{c^2} + \\dfrac{2}{a^2}"
        spec["kretschmann"] = "\\dfrac{24H^4}{c^4} + \\dfrac{4}{a^4}"
    elif system == "warped":
        state = {}
        r = probe.symbol["r"]
        Lam, mu, b = P["Lambda"], P["mu"], P["b"]
        spec["printer"] = {"lead": [Lam, mu, b, r], "flip": False}
        # 60 r^6 f, written f wherever it stands whole as a factor.
        whole = {60 * r ** 6 - 6 * Lam * r ** 8 - 60 * mu * r ** 3 - 5 * b ** 2: (60 * r ** 6, "f")}
        spec["pretty"] = named_factors(whole, (r,), state)
        spec["check"] = lambda chart: (state.__setitem__("printer", chart.printer), check_chart(chart, system))
    elif system == "conformal_plane":
        spec["printer"] = {"lead": [P["a"], P["alpha"], probe.symbol["\\rho"]], "flip": False}
        spec["reduce"] = lambda value: vm.norm(probe.by_rates(value))
        spec["ricci_scalar"] = "\\dfrac{2}{a^2}"
        spec["kretschmann"] = "\\dfrac{4}{a^4}"
    else:
        state = {}
        spec["printer"] = {"lead": [P["alpha"], P["r_0"], P["r_1"], probe.symbol["r"]], "flip": False}
        r, r0, r1 = probe.symbol["r"], P["r_0"], P["r_1"]
        spec["pretty"] = named_factors({r ** 2 + r0 ** 2: (r0 ** 2, "f_0"), r ** 2 + r1 ** 2: (r1 ** 2, "f_1")},
                                       (r, r0, r1), state)
        spec["check"] = lambda chart: (state.__setitem__("printer", chart.printer), check_chart(chart, system))
        spec["ricci_scalar"] = SUPERGRAVITY_R
        spec["kretschmann"] = SUPERGRAVITY_K
    return spec


# The scalars of the supergravity chart, from its curvatures in the orthonormal frame of the metric:
# k_1 for each of the six planes of the four large dimensions, k_2 for each of the four with r, k_3 for
# each of the four with phi and k_4 for the plane of r and phi, so that R = 2(6k_1 + 4k_2 + 4k_3 + k_4) and
# K = 4(6k_1^2 + 4k_2^2 + 4k_3^2 + k_4^2), each checked against the computed scalar when it is printed.
SUPERGRAVITY_R = ("\\dfrac{\\sqrt{f_0}\\left(6r_0^2r^4 + 2r_1^2r^4 + r_0^4r^2 + 14r_0^2r_1^2r^2 + r_1^4r^2"
                  " + 2r_0^4r_1^2 + 6r_0^2r_1^4\\right)}{r_0^4r_1^4f_1^{5/2}}")
SUPERGRAVITY_K = ("\\dfrac{f_0}{2r_0^8r_1^8f_1^5}\\left(3\\left(r_0^2 - r_1^2\\right)^4r^4"
                  " + 2\\left(r_0^2 - r_1^2\\right)^2\\left(2r^4 + \\left(r_0^2 - r_1^2\\right)r^2 - 2r_0^2r_1^2\\right)^2"
                  " + 8r_0^4f_0^2\\left(\\left(r_0^2 - r_1^2\\right)^2\\left(r^2 - r_1^2\\right)^2"
                  " + \\left(r_0^2r^2 - 5r_1^2r^2 - 5r_0^2r_1^2 + r_1^4\\right)^2\\right)\\right)")


def named_factors(whole, positives, state):
    """Each value factored, with every whole factor that is a constant times one of the polynomials in
    `whole` written as the name the polynomial stands for, scale times name, through placeholders the
    printer writes by name: r^2 + r_0^2 as r_0^2 f_0 in the supergravity chart, 60 r^6 f in the warped
    one. `positives` are positive on the chart, which is what lets the roots be gathered;
    `state["printer"]` is the chart's printer, which the chart's check puts there before anything is printed."""
    positive = {x: sp.Dummy(positive=True) for x in positives}
    back = {d: x for x, d in positive.items()}
    names = [(sp.expand(poly.subs(positive)), scale.subs(positive), sp.Symbol(f"FOOTBALL_{text}", positive=True), text)
             for poly, (scale, text) in whole.items()]

    def pretty(value):
        printer = state["printer"]
        out = sp.Integer(1)
        value = sp.powsimp(sp.powdenest(sp.together(sp.sympify(value).subs(positive)), force=True), force=True)
        for factor in sp.Mul.make_args(sp.factor(value)):
            base, k = factor.as_base_exp()
            for poly, scale, symbol, text in names:
                ratio = sp.cancel(base / poly)
                if base.has(*back) and ratio.is_number:
                    printer.overrides[symbol] = text
                    out *= (ratio * scale * symbol) ** k
                    break
            else:
                out *= factor
        return sp.factor(out).subs(back)

    return pretty


# -- the checks ---------------------------------------------------------------------------------------

DIGITS = 30
TOLERANCE = sp.Float("1e-20")
# Points inside every chart, the poles and the ends left out, and parameters of a football with a
# wedge cut out and of Navarro's branes below the bound H^2 < c^2/(3a^2).
ANGLES = [sp.Rational(3, 7), sp.Rational(11, 10), sp.Rational(5, 2)]
RADII = [sp.Rational(1, 3), sp.Rational(6, 5), sp.Rational(7, 2)]
CASES = {
    "football": [{"a": sp.Rational(3, 2), "alpha": sp.Rational(4, 5)}, {"a": sp.Rational(2, 5), "alpha": sp.Rational(1, 3)}],
    "conformal_plane": [{"a": sp.Rational(3, 2), "alpha": sp.Rational(4, 5)}, {"a": sp.Rational(2, 5), "alpha": sp.Rational(1, 3)}],
    "de_sitter_branes": [{"a": sp.Rational(3, 2), "alpha": sp.Rational(4, 5), "H": sp.Rational(1, 4)},
                         {"a": sp.Rational(2, 5), "alpha": sp.Rational(1, 3), "H": sp.Rational(7, 5)}],
    "supergravity": [{"alpha": sp.Rational(4, 5), "r_0": sp.Rational(3, 2), "r_1": sp.Rational(1, 2)},
                     {"alpha": sp.Rational(3, 2), "r_0": sp.Rational(2, 5), "r_1": sp.Rational(9, 4)}],
    "warped": [{"Lambda": 1, "mu": sp.Rational(1, 10), "b": sp.Rational(1, 2)},
               {"Lambda": 2, "mu": sp.Rational(1, 20), "b": sp.Rational(1, 5)}],
}
# Radii of the warped chart's events, each between the two roots of f for its case.
WARPED_RADII = [[1, 2, 3], [1, sp.Rational(3, 2), 2]]


def _explicit(chart, value):
    """A value with the held names written out."""
    value = sp.sympify(value)
    for function, definition in chart.reader.held.items():
        value = value.replace(
            lambda e, function=function: isinstance(e, AppliedUndef) and e.func == function.func,
            lambda e, function=function, definition=definition:
                definition.subs(dict(zip(function.args, e.args)), simultaneous=True))
    return value.doit()


def _zero(value, what):
    number = complex(sp.N(value, DIGITS))
    if abs(number) > TOLERANCE:
        raise AssertionError(f"{METRIC}: {what}, off by {number}")


def _nonzero(value, what):
    number = complex(sp.N(value, DIGITS))
    if abs(number) < sp.Float("1e-6"):
        raise AssertionError(f"{METRIC}: the control {what} passed, by {number}")


def _events(chart, system):
    s = chart.symbols
    P = chart.reader.parameters
    for n, case in enumerate(CASES[system]):
        # The speed of light is given a value of its own, so that a misplaced factor of c shows.
        values = {**{P[k]: v for k, v in case.items()}, chart.reader.c: 2}
        for i, angle in enumerate(ANGLES):
            inner = RADII[i] if system in ("conformal_plane", "supergravity") else angle
            if system == "warped":
                inner = WARPED_RADII[n][i]
            yield {**values, s[0]: sp.Rational(1, 3), s[1]: sp.Rational(-2, 7), s[2]: sp.Rational(5, 3),
                   s[3]: sp.Rational(1, 9), s[4]: inner, s[5]: sp.Rational(7, 4)}


def _field(chart, system):
    """The gauge field F_{mu nu} in the chart x^0 = ct, the magnetic field B of the Einstein-Maxwell
    charts written in 8 pi G_6 B^2/c^4, which is what the field equations hold."""
    s = chart.symbols
    P = {k: _explicit(chart, v) for k, v in chart.reader.parameters.items()}
    F = sp.zeros(6, 6)
    if system == "warped":
        F[4, 5] = -P["b"] / s[4] ** 4                     # A = b dchi/(3r^3), with 8 pi G_6/c^4 absorbed in it
    elif system == "supergravity":
        f1 = 1 + s[4] ** 2 / P["r_1"] ** 2
        F[4, 5] = 2 * sp.sqrt(2) * P["alpha"] * s[4] / (P["r_1"] * f1 ** 2)
    elif system == "conformal_plane":
        a, alpha, u = P["a"], P["alpha"], P["u"]
        F[4, 5] = 4 * alpha ** 2 * a ** 2 * u ** 2 / (s[4] * (1 + u ** 2) ** 2) / a   # B = 1/a in 8 pi G_6 B^2/c^4 units
    else:
        a, alpha = P["a"], P["alpha"]
        strength = 1 / a if system == "football" else sp.sqrt(1 / a ** 2 - 3 * P["H"] ** 2 / chart.reader.c ** 2)
        F[4, 5] = strength * a ** 2 * alpha * sp.sin(s[4])
    F[5, 4] = -F[4, 5]
    return F


def _lambda(chart, system):
    P = chart.reader.parameters
    if system == "de_sitter_branes":
        return 1 / (2 * P["a"] ** 2) + 9 * P["H"] ** 2 / (2 * chart.reader.c ** 2)
    if system == "warped":
        return P["Lambda"]
    return 1 / (2 * P["a"] ** 2)


def check_chart(chart, system):
    """Each chart at events inside it against its field equations, with a control that fails, and
    against the football it reduces to."""
    if system == "supergravity":
        _check_supergravity(chart)
    else:
        _check_einstein_maxwell(chart, system)
    _check_reduction(chart, system)


def _check_einstein_maxwell(chart, system):
    """G^mu_nu + Lambda delta^mu_nu = 8 pi G_6/c^4 (F^mu_alpha F_nu^alpha - F^2/4 delta^mu_nu) and
    nabla_mu F^mu^nu = 0, with 8 pi G_6/c^4 absorbed in B as _field writes it; the control halves the
    magnetic energy and has to fail."""
    s = chart.symbols
    g = chart.geo.g.applyfunc(lambda e: _explicit(chart, e))
    ginv = g.inv()
    F = _field(chart, system)
    Fup = ginv * F * ginv
    einstein = chart.geo.raise_indices(chart.geo.einstein_ll(), 2, (0,))
    Lam = _lambda(chart, system)
    root = sp.sqrt(-g.det())
    for e in _events(chart, system):
        gn, ginvn, Fn = g.subs(e).evalf(DIGITS), ginv.subs(e).evalf(DIGITS), F.subs(e).evalf(DIGITS)
        F2 = sum(Fn[i, j] * (ginvn * Fn * ginvn)[i, j] for i in range(6) for j in range(6))
        stress = Fn * ginvn * Fn.T * ginvn - sp.eye(6) * F2 / 4                 # T_mu^nu, lower first
        for i in range(6):
            for j in range(6):
                mixed = _explicit(chart, einstein[i][j]).subs(e).evalf(DIGITS)
                wanted = stress[i, j] - (Lam.subs(e) if i == j else 0)
                _zero(mixed - wanted, f"{system}: the Einstein-Maxwell equation in slot {chart.coords_tex[i]}{chart.coords_tex[j]} at {e}")
        control = _explicit(chart, einstein[0][0]).subs(e).evalf(DIGITS) - (stress[0, 0] / 2 - Lam.subs(e))
        _nonzero(control, f"{system}: half the magnetic energy at {e}")
    for nu in range(6):
        divergence = sum(sp.diff(root * Fup[mu, nu], s[mu]) for mu in range(6))
        for e in _events(chart, system):
            _zero(divergence.subs(e), f"{system}: Maxwell's equation {chart.coords_tex[nu]} at {e}")


def _check_supergravity(chart):
    """Gibbons, Guven and Pope's eq. (2.2) with H = 0 and the dilaton ln(f_1/f_0):
    R_MN = (1/4) d_M phi d_N phi + (1/2) e^{phi/2} (F_MP F_N^P - F^2 g_MN/8) + 2g^2 e^{-phi/2} g_MN,
    box phi = (1/4) e^{phi/2} F^2 - 8 g^2 e^{-phi/2} and nabla_M (e^{phi/2} F^MN) = 0, with 2g^2 = 1/r_0^2.
    The control writes the potential's term in the Einstein equation with g^2 e^{-phi/2}/2 and fails."""
    s = chart.symbols
    P = {k: _explicit(chart, v) for k, v in chart.reader.parameters.items()}
    g = chart.geo.g.applyfunc(lambda e: _explicit(chart, e))
    ginv = g.inv()
    F = _field(chart, "supergravity")
    Fup = ginv * F * ginv
    dilaton = sp.log((1 + s[4] ** 2 / P["r_1"] ** 2) / (1 + s[4] ** 2 / P["r_0"] ** 2))
    coupling2 = 1 / (2 * P["r_0"] ** 2)
    ricci = chart.geo.ricci_ll()
    root = sp.sqrt(-g.det())
    box = sum(sp.diff(root * ginv[m, n] * sp.diff(dilaton, s[n]), s[m]) for m in range(6) for n in range(6)) / root
    maxwell = [sum(sp.diff(root * sp.exp(dilaton / 2) * Fup[m, n], s[m]) for m in range(6)) for n in range(6)]
    for e in _events(chart, "supergravity"):
        gn, ginvn, Fn = g.subs(e).evalf(DIGITS), ginv.subs(e).evalf(DIGITS), F.subs(e).evalf(DIGITS)
        phi = dilaton.subs(e).evalf(DIGITS)
        dphi = [sp.diff(dilaton, x).subs(e).evalf(DIGITS) for x in s]
        F2 = sum(Fn[i, j] * (ginvn * Fn * ginvn)[i, j] for i in range(6) for j in range(6))
        FF = Fn * ginvn * Fn.T
        g2 = coupling2.subs(e)
        for M in range(6):
            for N in range(M, 6):
                value = _explicit(chart, ricci[M][N]).subs(e).evalf(DIGITS)
                matter = (dphi[M] * dphi[N] / 4 + sp.exp(phi / 2) * (FF[M, N] - F2 * gn[M, N] / 8) / 2)
                _zero(value - matter - 2 * g2 * sp.exp(-phi / 2) * gn[M, N],
                      f"supergravity: the Einstein equation of Gibbons, Guven and Pope in slot {M}{N} at {e}")
                if M == N == 0:
                    _nonzero(value - matter - g2 * sp.exp(-phi / 2) * gn[M, N] / 2,
                             f"supergravity: the potential's term with g^2 e^(-phi/2)/2 at {e}")
        _zero(box.subs(e).evalf(DIGITS) - sp.exp(phi / 2) * F2 / 4 + 8 * g2 * sp.exp(-phi / 2),
              f"supergravity: the dilaton's equation at {e}")
        for n in range(6):
            _zero(maxwell[n].subs(e), f"supergravity: Maxwell's equation {n} at {e}")


def _check_reduction(chart, system):
    """The conformal plane pulled back along u = tan(theta/2) is the football; Navarro's chart at H = 0
    is the football; the supergravity chart at r_1 = r_0, pulled back along r = r_0 tan(theta/2), is the
    football of radius r_0/2."""
    if system == "warped":
        # The football is a limit of the warped chart, reached by no value of its parameters.
        return
    if system == "football":
        P = chart.reader.parameters
        a, th = P["a"], chart.symbols[4]
        round_ = sp.diag(-1, 1, 1, 1, a ** 2, a ** 2 * sp.sin(th) ** 2)
        for i in range(6):
            if sp.simplify(chart.geo.g[i, i].subs(P["alpha"], 1) - round_[i, i]) != 0:
                raise AssertionError(f"{METRIC}: the football at alpha = 1 is not the round sphere of Cremmer and Scherk")
        return
    football = PRINT_CHART("football")
    s, P = chart.symbols, {k: _explicit(chart, v) for k, v in chart.reader.parameters.items()}
    fs, FP = football.symbols, football.reader.parameters
    g = chart.geo.g.applyfunc(lambda e: _explicit(chart, e))
    if system == "de_sitter_branes":
        at = {**dict(zip(fs, s)), FP["a"]: P["a"], FP["alpha"]: P["alpha"]}
        target = football.geo.g.subs(at, simultaneous=True)
        mine = g.subs(P["H"], 0)
        for i in range(6):
            if sp.simplify(mine[i, i] - target[i, i]) != 0:
                raise AssertionError(f"{METRIC}: Navarro's chart at H = 0 is not the football in slot {i}")
        return
    th = sp.Symbol("theta_pullback", positive=True)
    if system == "conformal_plane":
        radius = P["a"] * sp.tan(th / 2) ** (1 / P["alpha"])
        size, values = P["a"], {}
    else:
        radius = P["r_0"] * sp.tan(th / 2)
        size, values = P["r_0"] / 2, {P["r_1"]: P["r_0"]}
    image = [*s[:4], radius, s[5]]
    J = sp.Matrix(6, 6, lambda i, j: sp.diff(image[i], [*s[:4], th, s[5]][j]))
    pulled = J.T * g.subs(values).subs(s[4], radius) * J
    target = football.geo.g.subs({**dict(zip(fs[:4], s[:4])), fs[4]: th, fs[5]: s[5], FP["a"]: size,
                                  FP["alpha"]: P["alpha"]}, simultaneous=True)
    for case in CASES[system]:
        for angle in ANGLES:
            at = {**{P[k]: v for k, v in case.items()}, th: angle}
            if system == "supergravity":
                at[P["r_1"]] = case["r_0"]
            for i in range(6):
                for j in range(6):
                    _zero((pulled[i, j] - target[i, j]).subs(at),
                          f"{system}: the pull back to the football in slot {i}{j} at {at}")


def PRINT_CHART(system):
    """A chart built by the printer's own Chart, for the reductions."""
    import chart_printer as cp
    spec = chart_spec(system)
    return cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"],
                    held=HELD.get((METRIC, system), ()))
