"""The charts of the black hole that Gimon and Hashimoto set in the supersymmetric Godel universe of
minimal supergravity in five dimensions, Phys. Rev. Lett. 91, 021601 (2003), hep-th/0304181.
godel_black_hole_5d.md beside this file records each chart's source.

Every chart is in the signature (-,+,+,+,+). The rotation parameter j of the universe, an inverse length,
the mass parameter m, an area, and the rotation parameter l of the hole, a length, mean the same in every
chart:

    static    Gimon and Hashimoto's eqs. (5)-(6), the hole with no rotation of its own, in their
              coordinates (t, r, theta, psi, phi) and sigma = d phi + cos theta d psi of their eq. (4);
    rotating  their eq. (28), the hole turning with the parameter l, in the same coordinates;
    charged   Wu's eqs. (3)-(7), Phys. Rev. Lett. 100, 121301 (2008), arXiv:0709.1749, the charged
              rotating hole, with Wu's a written l and the charge parameter q, an area;
    universe  Gauntlett, Gutowski, Hull, Pakis and Reall's eqs. (3.25)-(3.28), CQG 20, 4587 (2003),
              hep-th/0209114, the empty universe m = 0 in Cartesian coordinates of flat space, with
              their gamma written j.

Wu's chart at q = 0 is the rotating chart, which at l = 0 is the static one, and the Cartesian chart is the
static one at m = 0 under Gimon and Hashimoto's eq. (2),
x_1 + i x_2 = r cos(theta/2) e^{i(psi + phi)/2}, x_3 + i x_4 = r sin(theta/2) e^{i(psi - phi)/2}.
"""
import itertools

import sympy as sp

METRIC = "godel_black_hole_5d"
CHARTS = ("static", "rotating", "charged", "universe")
NAMES = {"static": "Static Hole, Euler Angles",
         "rotating": "Rotating Hole, Euler Angles",
         "charged": "Charged Rotating Hole, Euler Angles",
         "universe": "Empty Universe, Cartesian"}

_ANGLES = {"\\theta": "1", "\\psi": "1", "\\phi": "1"}
DIMENSIONS = {
    (METRIC, "static"): {"t": "T", "r": "L", **_ANGLES, "m": "L^2", "j": "1/L"},
    (METRIC, "rotating"): {"t": "T", "r": "L", **_ANGLES, "m": "L^2", "j": "1/L", "l": "L", "V": "1"},
    (METRIC, "charged"): {"t": "T", "r": "L", **_ANGLES, "m": "L^2", "j": "1/L", "l": "L", "q": "L^2", "V": "1"},
    (METRIC, "universe"): {"t": "T", "x_1": "L", "x_2": "L", "x_3": "L", "x_4": "L", "j": "1/L"},
}
HELD = {}
RATES = {}

REALS = " \\in (-\\infty, \\infty)"
EULER = ["\\theta \\in [0, \\pi]", "\\psi \\in [0, 4\\pi)", "\\phi \\in [0, 2\\pi)"]
SIGMA = "\\left(d\\phi + \\cos\\theta\\,d\\psi\\right)"
SPHERE = "\\dfrac{r^2}{4}\\left(d\\theta^2 + d\\psi^2 + d\\phi^2 + 2\\cos\\theta\\,d\\psi\\,d\\phi\\right)"
V_ROTATING = ("V = 1 - \\dfrac{2m}{r^2} + \\dfrac{8jm\\left(l + 2jm\\right)}{r^2} + \\dfrac{2ml^2}{r^4}")
V_CHARGED = ("V = 1 - \\dfrac{2m}{r^2} + \\dfrac{8j\\left(m + q\\right)\\left(l + 2j\\left(m + 2q\\right)\\right)}{r^2}"
             " + \\dfrac{2\\left(m - q\\right)l^2 + q^2\\left(1 - 16jl - 8j^2\\left(m + 3q\\right)\\right)}{r^4}")
VLS = " \\;\\text{(the velocity of light surface)}"


def _ct(c):
    return "c\\,dt" if c else "dt"


def _ct2(c):
    return "c^2dt^2" if c else "dt^2"


def _static(c):
    return ("ds^2 = -\\left(1 - \\dfrac{2m}{r^2}\\right)" + _ct2(c) + " - 2jr^2\\," + _ct(c) + "\\," + SIGMA
            + " - j^2r^2\\left(r^2 + 2m\\right)" + SIGMA + "^2 + \\dfrac{dr^2}{1 - \\dfrac{2m\\left(1 - 8j^2m\\right)}{r^2}}"
            " + " + SPHERE)


def _rotating(c):
    return ("ds^2 = -\\left(1 - \\dfrac{2m}{r^2}\\right)" + _ct2(c) + " - 2\\left(jr^2 + \\dfrac{ml}{r^2}\\right)"
            + _ct(c) + "\\," + SIGMA + " - \\left(j^2r^2\\left(r^2 + 2m\\right) - \\dfrac{ml^2}{2r^2}\\right)" + SIGMA
            + "^2 + \\dfrac{dr^2}{V} + " + SPHERE)


def _charged(c):
    return ("ds^2 = -\\left(1 - \\dfrac{2m}{r^2} + \\dfrac{q^2}{r^4}\\right)" + _ct2(c)
            + " - 2\\left(jr^2 + 3jq + \\dfrac{\\left(2m - q\\right)l}{2r^2} - \\dfrac{q^2l}{2r^4}\\right)" + _ct(c)
            + "\\," + SIGMA + " - \\left(j^2r^2\\left(r^2 + 2m + 6q\\right) - 3jql - \\dfrac{\\left(m - q\\right)l^2}{2r^2}"
            " + \\dfrac{q^2l^2}{4r^4}\\right)" + SIGMA + "^2 + \\dfrac{dr^2}{V} + " + SPHERE)


def _universe(c):
    return ("ds^2 = -\\left(" + _ct(c) + " + 2j\\left(x_1\\,dx_2 - x_2\\,dx_1 - x_3\\,dx_4 + x_4\\,dx_3\\right)\\right)^2"
            " + dx_1^2 + dx_2^2 + dx_3^2 + dx_4^2")


SYSTEMS = {
    "static": {"coords": ["t", "r", "\\theta", "\\psi", "\\phi"], "parameters": ["m", "j"],
               "domains": ["t" + REALS, "r \\in \\left(\\sqrt{2m\\left(1 - 8j^2m\\right)}, \\infty\\right)", *EULER,
                           "r^2 = 2m\\left(1 - 8j^2m\\right) \\;\\text{(the horizon, for } 8j^2m < 1\\text{)}",
                           "r^2 = \\dfrac{1 - 8j^2m}{4j^2}" + VLS],
               "line": _static},
    "rotating": {"coords": ["t", "r", "\\theta", "\\psi", "\\phi"], "parameters": ["m", "j", "l", V_ROTATING],
                 "domains": ["t" + REALS, "r \\in (r_+, \\infty)", *EULER,
                             "r = r_\\pm \\;\\text{(the horizons)}",
                             "4j^2r^6 - \\left(1 - 8j^2m\\right)r^4 - 2ml^2 = 0" + VLS],
                 "line": _rotating},
    "charged": {"coords": ["t", "r", "\\theta", "\\psi", "\\phi"], "parameters": ["m", "j", "l", "q", V_CHARGED],
                "domains": ["t" + REALS, "r \\in (r_+, \\infty)", *EULER,
                            "r = r_+ \\;\\text{(the outer horizon, the largest zero of } V\\text{)}",
                            "g_{\\phi\\phi} = 0" + VLS],
                "line": _charged},
    "universe": {"coords": ["t", "x_1", "x_2", "x_3", "x_4"], "parameters": ["j"],
                 "domains": ["t" + REALS, "x_1" + REALS, "x_2" + REALS, "x_3" + REALS, "x_4" + REALS,
                             "x_1^2 + x_2^2 + x_3^2 + x_4^2 = \\dfrac{1}{4j^2}"
                             " \\;\\text{(the velocity of light surface of the observer at the origin)}"],
                 "line": _universe},
}

# The Kretschmann scalars by powers of 1/r^2, each checked against the computed scalar when it is printed.
# The rotating hole's is written with 1 - 8j^2m - 4jl, which is 1 - 8j^2m at l = 0, and all three are
# 2176 j^4 at m = l = q = 0, the scalar of the universe.
KRETSCHMANN = {
    "static": (
        "2176j^4 - \\dfrac{4352j^4m}{r^2} + \\dfrac{7936j^4m^2}{r^4}"
        " - \\dfrac{1152j^2m^2\\left(1 - 8j^2m\\right)}{r^6} + \\dfrac{288m^2\\left(1 - 8j^2m\\right)^2}{r^8}"
    ),
    "rotating": (
        "2176j^4 - \\dfrac{4352j^4m}{r^2} + \\dfrac{7936j^4m^2}{r^4}"
        " - \\dfrac{1152j^2m^2\\left(1 - 8j^2m - 4jl\\right)}{r^6}"
        " + \\dfrac{96m^2\\left(3\\left(1 - 8j^2m - 4jl\\right)^2 + 32j^2l^2\\right)}{r^8}"
        " - \\dfrac{1536l^2m^2\\left(1 - 8j^2m - 4jl\\right)}{r^{10}} + \\dfrac{1536l^4m^2}{r^{12}}"
    ),
    "charged": (
        "2176j^4 - \\dfrac{4352j^4\\left(m - 3q\\right)}{r^2}"
        " + \\dfrac{256j^4\\left(31m^2 - 6m\\,q + 201q^2\\right)}{r^4}"
        " + \\dfrac{32j^2\\left(288m^3\\,j^2 + 768m^2\\,q\\,j^2 + 144m^2\\,l\\,j - 36m^2 - 1112m\\,q^2\\,j^2 - 264m\\,q\\,l\\,j + 12m\\,q + 1944q^3\\,j^2 - 544q^2\\,l\\,j - 65q^2\\right)}{r^6}"
        " + \\dfrac{18432m^4\\,j^4 + 110592m^3\\,q\\,j^4 + 18432m^3\\,l\\,j^3 - 4608m^3\\,j^2 + 156160m^2\\,q^2\\,j^4 + 76800m^2\\,q\\,l\\,j^3 - 13824m^2\\,q\\,j^2 + 7680m^2\\,l^2\\,j^2 - 2304m^2\\,l\\,j + 288m^2 - 27648m\\,q^3\\,j^4 + 41984m\\,q^2\\,l\\,j^3 + 1216m\\,q^2\\,j^2 + 7680m\\,q\\,l^2\\,j^2 - 2688m\\,q\\,l\\,j + 69120q^4\\,j^4 + 13824q^3\\,l\\,j^3 - 192q^3\\,j^2 + 12992q^2\\,l^2\\,j^2 + 1536q^2\\,l\\,j}{r^8}"
        " - \\dfrac{46080m^3\\,q^2\\,j^4 - 12288m^3\\,l^2\\,j^2 + 276480m^2\\,q^3\\,j^4 + 75264m^2\\,q^2\\,l\\,j^3 - 11520m^2\\,q^2\\,j^2 - 24576m^2\\,q\\,l^2\\,j^2 - 6144m^2\\,l^3\\,j + 1536m^2\\,l^2 + 408576m\\,q^4\\,j^4 + 237312m\\,q^3\\,l\\,j^3 - 34560m\\,q^3\\,j^2 + 51776m\\,q^2\\,l^2\\,j^2 - 9408m\\,q^2\\,l\\,j + 720m\\,q^2 - 1536m\\,q\\,l^2 - 18432q^5\\,j^4 + 43776q^4\\,l\\,j^3 + 768q^4\\,j^2 + 23616q^3\\,l^2\\,j^2 - 1440q^3\\,l\\,j + 6144q^2\\,l^3\\,j + 384q^2\\,l^2}{r^{10}}"
        " + \\dfrac{32512m^2\\,q^4\\,j^4 - 21504m^2\\,q^2\\,l^2\\,j^2 + 1536m^2\\,l^4 + 195072m\\,q^5\\,j^4 + 74752m\\,q^4\\,l\\,j^3 - 8128m\\,q^4\\,j^2 - 52224m\\,q^3\\,l^2\\,j^2 - 21504m\\,q^2\\,l^3\\,j + 2688m\\,q^2\\,l^2 - 3072m\\,q\\,l^4 + 292608q^6\\,j^4 + 224256q^5\\,l\\,j^3 - 24384q^5\\,j^2 + 69760q^4\\,l^2\\,j^2 - 9344q^4\\,l\\,j + 508q^4 + 12288q^3\\,l^3\\,j - 1536q^3\\,l^2 + 1536q^2\\,l^4}{r^{12}}"
        " + \\dfrac{8q^2\\,l^2\\left(904m\\,q^2\\,j^2 - 192m\\,l^2 + 2712q^3\\,j^2 + 1400q^2\\,l\\,j - 113q^2 + 192q\\,l^2\\right)}{r^{14}}"
        " + \\dfrac{136q^4\\,l^4}{r^{16}}"
    ),
}


PRINT = None
# The sign of sqrt(-g) nabla_a F^ab against (1/2 sqrt 3) eps^{bcdef} F_cd F_ef, with eps^{01234} = 1 in the
# chart's order of coordinates, as each check last found it.
ORIENTATION = {}


def register(module):
    global PRINT
    PRINT = module
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    """One chart: its line element, the same in the chart x^0 = ct, the printer's order of names, and
    the check of the chart at points."""
    import verify_metrics as vm
    chart = SYSTEMS[system]
    probe = vm.Reader(chart["coords"], chart["parameters"], ())
    P = probe.parameters
    if system == "universe":
        xs = [probe.symbol[f"x_{i}"] for i in range(1, 5)]
        printer = {"lead": [*xs, P["j"]], "factors": [P["j"], *xs], "flip": False}
    else:
        r = probe.symbol["r"]
        letters = [P[name] for name in ("m", "q", "l", "j") if name in P]
        printer = {"lead": [r, *letters], "factors": [*letters, r], "flip": False}
    return {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": chart["line"](True)},
        "chart_line_element": chart["line"](False),
        "printer": printer,
        "check": lambda built: check_chart(built, system),
        **({"kretschmann": KRETSCHMANN[system]} if system in KRETSCHMANN else {}),
    }


# Parameters of every check, each a hole outside its horizon with r^2 above the largest zero of V at every
# event, one with the velocity of light surface between the events and one with l < 0.
CASES = {
    "static": [{"m": sp.Rational(1, 10), "j": sp.Rational(1, 2)}, {"m": sp.Rational(3, 10), "j": sp.Rational(3, 5)}],
    "rotating": [{"m": sp.Rational(1, 10), "j": sp.Rational(1, 2), "l": sp.Rational(1, 20)},
                 {"m": sp.Rational(1, 10), "j": sp.Rational(1, 2), "l": -sp.Rational(1, 5)}],
    "charged": [{"m": sp.Rational(1, 10), "j": sp.Rational(1, 2), "l": sp.Rational(1, 20), "q": sp.Rational(1, 20)},
                {"m": sp.Rational(1, 5), "j": sp.Rational(1, 3), "l": -sp.Rational(1, 10), "q": -sp.Rational(1, 25)}],
    "universe": [{"j": sp.Rational(1, 2)}, {"j": sp.Rational(3, 5)}],
}
RADII = [sp.Rational(7, 10), sp.Rational(11, 10), sp.Rational(8, 5)]
ANGLE_POINTS = [(sp.Rational(3, 5), sp.Rational(7, 5), sp.Rational(2, 5)),
                (sp.Rational(11, 10), sp.Rational(1, 3), sp.Rational(5, 2)),
                (sp.Rational(2, 7), sp.Rational(9, 4), sp.Rational(6, 5))]
CARTESIAN_POINTS = [(sp.Rational(1, 3), sp.Rational(-2, 5), sp.Rational(3, 4), sp.Rational(1, 7)),
                    (sp.Rational(-6, 5), sp.Rational(1, 2), sp.Rational(-1, 3), sp.Rational(9, 10)),
                    (sp.Rational(2, 3), sp.Rational(5, 4), sp.Rational(1, 6), sp.Rational(-3, 7))]


def potential(system, s, P):
    """The Maxwell field in the chart's own coordinates, x^0 = ct: Gimon and Hashimoto's
    A = (sqrt 3/2) j r^2 sigma for the static and the rotating hole, Wu's
    A = (sqrt 3 q/(2 r^2)) c dt + (sqrt 3/2)(j r^2 + 2jq - ql/(2r^2)) sigma for the charged one, and
    Gauntlett and coauthors' A = (sqrt 3/2) omega for the universe."""
    k = sp.sqrt(3) / 2
    if system == "universe":
        t, x1, x2, x3, x4 = s
        j = P["j"]
        return [0, -2 * k * j * x2, 2 * k * j * x1, 2 * k * j * x4, -2 * k * j * x3]
    t, r, th, ps, ph = s
    j = P["j"]
    if system == "charged":
        q, l = P["q"], P["l"]
        B = sp.sqrt(3) * q / (2 * r ** 2)
        C = k * (j * r ** 2 + 2 * j * q - q * l / (2 * r ** 2))
    else:
        B, C = 0, k * j * r ** 2
    return [B, 0, 0, C * sp.cos(th), C]


def check_chart(chart, system):
    """Each chart at points against the bosonic equations of minimal supergravity in Gimon and Hashimoto's
    eq. (1), R_ab = 2 F_ac F_b^c - (1/3) g_ab F^2, and Maxwell's equation with the Chern-Simons term,
    sqrt(-g) nabla_a F^ab = (1/2 sqrt 3) eps^{bcdef} F_cd F_ef up to the sign the orientation fixes, the same
    sign at every event. Each chart is also held to the one it reduces to: Wu's at q = 0 to the rotating
    chart, the rotating at l = 0 to the static, and the static at m = 0, pulled back along Gimon and
    Hashimoto's eq. (2), to the Cartesian chart of the universe."""
    import verify_metrics as vm
    name = f"{METRIC}/{system}"
    s = list(chart.symbols)
    g = chart.geo.g
    P = chart.reader.parameters

    def vanishes(value, what, at):
        number = complex(sp.N(sp.sympify(value).subs(at), 30))
        if abs(number) > 1e-18:
            raise AssertionError(f"{name}: {what} at {at}, off by {number}")

    def events():
        for case in CASES[system]:
            values = {P[k]: v for k, v in case.items()}
            if system == "universe":
                for point in CARTESIAN_POINTS:
                    yield {**values, s[0]: sp.Rational(1, 3), **dict(zip(s[1:], point))}
                continue
            for r0 in RADII:
                for angles in ANGLE_POINTS:
                    yield {**values, s[0]: sp.Rational(1, 3), s[1]: r0, **dict(zip(s[2:], angles))}

    for e in events():
        if system != "universe" and not sp.N(g[1, 1].subs(e)) > 0:
            raise AssertionError(f"{name}: the event {e} is not outside the horizon")

    # The chart each one reduces to.
    if system in ("charged", "rotating", "static"):
        smaller = {"charged": ("rotating", "q"), "rotating": ("static", "l"), "static": ("universe", "m")}[system]
        other = PRINT_CHART(smaller[0])
        if system == "static":
            t, r, th, ps, ph = s
            image = [t,
                     r * sp.cos(th / 2) * sp.cos((ps + ph) / 2), r * sp.cos(th / 2) * sp.sin((ps + ph) / 2),
                     r * sp.sin(th / 2) * sp.cos((ps - ph) / 2), r * sp.sin(th / 2) * sp.sin((ps - ph) / 2)]
            J = sp.Matrix(5, 5, lambda a, b: sp.diff(image[a], s[b]))
            at = dict(zip(other.symbols, image))
            at[other.reader.parameters["j"]] = P["j"]
            reduced = J.T * other.geo.g.subs(at, simultaneous=True) * J
            mine = g.subs(P["m"], 0)
        else:
            at = dict(zip(other.symbols, s))
            at.update({other.reader.parameters[k]: P[k] for k in ("m", "j", "l") if k in other.reader.parameters})
            reduced = other.geo.g.subs(at, simultaneous=True)
            mine = g.subs(P[smaller[1]], 0)
        for e in events():
            for a in range(5):
                for b in range(a, 5):
                    vanishes(mine[a, b] - reduced[a, b],
                             f"the chart at {smaller[1]} = 0 is not the {smaller[0]} chart in slot "
                             f"{chart.coords_tex[a]}{chart.coords_tex[b]}", e)

    A = potential(system, s, P)
    F = sp.Matrix(5, 5, lambda a, b: sp.diff(A[b], s[a]) - sp.diff(A[a], s[b]))
    ginv = chart.geo.ginv
    Fup = ginv * F * ginv
    ricci = chart.geo.ricci_ll()
    gamma = chart.geo.christoffel_ull()
    divergence = [sum(sp.diff(Fup[m, x], s[m]) for m in range(5))
                  + sum(vm._at(gamma, (m, m, k)) * Fup[k, x] for m in range(5) for k in range(5))
                  for x in range(5)]
    sign = None
    for e in events():
        gn = g.subs(e).evalf(30)
        Fn = F.subs(e).evalf(30)
        Fupn = Fup.subs(e).evalf(30)
        ginvn = ginv.subs(e).evalf(30)
        F2 = sum(Fn[a, b] * Fupn[a, b] for a in range(5) for b in range(5))
        FF = Fn * ginvn * Fn.T
        for a in range(5):
            for b in range(a, 5):
                value = vm._at(ricci, (a, b))
                vanishes(sp.sympify(value).subs(e).evalf(30) - 2 * FF[a, b] + gn[a, b] * F2 / 3,
                         f"the Einstein equation of minimal supergravity fails in slot {a}{b}", {})
        root = sp.sqrt(-gn.det())
        for x in range(5):
            others = [i for i in range(5) if i != x]
            source_term = 0
            for perm in itertools.permutations(others):
                order = [x, *perm]
                sgn = (-1) ** sum(1 for a in range(5) for b in range(a + 1, 5) if order[a] > order[b])
                source_term += sgn * Fn[perm[0], perm[1]] * Fn[perm[2], perm[3]]
            lhs = root * sp.sympify(divergence[x]).subs(e).evalf(30)
            if abs(complex(source_term)) < 1e-20:
                vanishes(lhs, f"Maxwell's equation fails where the Chern-Simons source vanishes, x^{x}", {})
                continue
            ratio = complex(lhs / source_term) * 2 * float(sp.sqrt(3))
            here = 1 if ratio.real > 0 else -1
            sign = here if sign is None else sign
            if abs(ratio - sign) > 1e-15:
                raise AssertionError(f"{name}: Maxwell's equation with the Chern-Simons term fails in x^{x} "
                                     f"at {e}: sqrt(-g) div F / (eps F F) is {ratio / (2 * float(sp.sqrt(3)))}")
    if sign is None:
        raise AssertionError(f"{name}: the Chern-Simons source vanished at every event, so nothing was compared")
    ORIENTATION[system] = sign


def PRINT_CHART(system):
    """A chart built by the printer's own Chart, for the reductions."""
    import chart_printer as cp
    spec = chart_spec(system)
    return cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"])
