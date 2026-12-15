"""Generalised Weyl solutions of five and six dimensions, in three charts. generalized_weyl.md beside this
file records each chart's source and every drawing decision.

Every chart keeps factors of c explicit and is a vacuum solution, R_mu_nu = 0.

    weyl    The static generalised Weyl form of five dimensions of Emparan and Reall, Phys. Rev. D 65,
            084025 (2002), hep-th/0110258, eqs. (2.18)-(2.25), as Elvang and Horowitz write it in Phys.
            Rev. D 67, 044015 (2003), hep-th/0210303, eq. (2.2):
                ds^2 = -e^{2U_1} c^2 dt^2 + e^{2U_2} dphi^2 + e^{2U_3} dpsi^2 + e^{2nu}(dr^2 + dz^2),
            with U_1 + U_2 + U_3 = ln r, so e^{2U_3} = r^2 e^{-2U_1 - 2U_2}. U_1, U_2 and nu stand free
            in every component; in a vacuum U_1 and U_2 solve Laplace's equation with axial symmetry in
            flat space of three dimensions and nu follows from Harmark's (1.6), Phys. Rev. D 70, 124002
            (2004), hep-th/0408141, written in U_1 and U_2:
                d_r nu = r (U_1r^2 + U_1r U_2r + U_2r^2 - U_1z^2 - U_1z U_2z - U_2z^2) - U_1r - U_2r,
                d_z nu = r (2 U_1r U_1z + 2 U_2r U_2z + U_1r U_2z + U_2r U_1z) - U_1z - U_2z.
            The rods and the functions named are those of Elvang and Horowitz's two black holes on a
            Kaluza-Klein bubble, eqs. (3.1)-(3.9), with their rod ends (-c, -b, b, a) written
            (a_1, a_2, a_3, a_4), as Elvang, Harmark and Obers write a sequence's ends, JHEP 0501, 003
            (2005), hep-th/0407050, sec. 5, since c is the speed of light here. Elvang and Horowitz's
            phi is a length with the period (3.9), the circumference L of the circle at infinity.
    throat  Emparan and Reall's (4.51), a black hole in the throat of a static Kaluza-Klein bubble, in
            ring coordinates (t, x, y, phi, psi), F(xi) = 1 - mu xi written out.
    six     Emparan and Reall's (4.66), a loop of black string of six dimensions in the throat of a
            static Kaluza-Klein bubble, in ring coordinates (t, x, y, chi, psi, phi).

check_chart holds the Weyl chart's stated equations to making every Ricci component vanish, at random
values of every derivative left, and Elvang and Horowitz's functions to making it vanish at three points
in forty digits; it holds each ring chart to R_mu_nu = 0 at three points in exact arithmetic.
"""
import mpmath as mp
import sympy as sp

METRIC = "generalized_weyl"
CHARTS = ("weyl", "throat", "six")
NAMES = {"weyl": "Weyl, Two Holes on a Bubble",
         "throat": "Ring Coordinates, a Hole in the Throat",
         "six": "Ring Coordinates, a String Loop, Six Dimensions"}

REALS = " \\in (-\\infty, \\infty)"
TURN = " \\in [0, 2\\pi)"

ENDS = ["a_1", "a_2", "a_3", "a_4"]
ROOTS = [f"R_{i} = \\sqrt{{r^2 + \\left(z - a_{i}\\right)^2}}" for i in range(1, 5)]
CIRCUMFERENCE_WEYL = ("L = \\dfrac{4\\pi\\left(a_3 - a_2\\right)\\left(a_4 - a_1\\right)}"
                      "{\\sqrt{\\left(a_4 - a_2\\right)\\left(a_3 - a_1\\right)}}")
FUNCTIONS = ["U_1 = U_1(r,z)", "U_2 = U_2(r,z)", "\\nu = \\nu(r,z)"]
CIRCUMFERENCE_RING = "L = \\dfrac{2\\pi\\sqrt{2\\left(1 - \\mu\\right)}}{A}"


def _weyl(c):
    c2 = "c^2" if c else ""
    return ("ds^2 = -e^{2U_1}" + c2 + "dt^2 + e^{2\\nu}\\left(dr^2 + dz^2\\right) + e^{2U_2}d\\phi^2"
            " + r^2e^{-2U_1 - 2U_2}d\\psi^2")


def _throat(c):
    c2 = "c^2" if c else ""
    return ("ds^2 = -\\dfrac{1 - \\mu x}{1 - \\mu y}" + c2 + "dt^2"
            " + \\dfrac{1 - y}{A^2\\left(x - y\\right)^3}\\left(\\dfrac{\\left(1 - y\\right)\\left(1 - \\mu y\\right)}"
            "{1 - x^2}dx^2 + \\dfrac{1 - \\mu x}{-1 - y}dy^2\\right)"
            " + \\dfrac{2\\left(1 - \\mu\\right)\\left(1 - x\\right)\\left(1 - \\mu y\\right)}"
            "{A^2\\left(1 - y\\right)\\left(1 - \\mu x\\right)}d\\phi^2"
            " + \\dfrac{2\\left(1 + x\\right)\\left(1 - y\\right)^2\\left(-1 - y\\right)\\left(1 - \\mu x\\right)"
            "\\left(1 - \\mu y\\right)}{\\left(1 + \\mu\\right)A^2\\left(x - y\\right)^4}d\\psi^2")


def _six(c):
    c2 = "c^2" if c else ""
    return ("ds^2 = -\\dfrac{1 - \\mu x}{1 - \\mu y}" + c2 + "dt^2"
            " + \\dfrac{1}{A^2\\left(x - y\\right)^2}\\left(\\dfrac{\\left(1 - y\\right)\\left(1 - \\mu y\\right)}"
            "{1 - x^2}dx^2 + \\dfrac{1 - \\mu x}{-1 - y}dy^2\\right)"
            " + \\dfrac{2\\left(1 - \\mu\\right)\\left(1 - x\\right)\\left(1 - \\mu y\\right)}"
            "{A^2\\left(1 - y\\right)\\left(1 - \\mu x\\right)}d\\chi^2"
            " + \\dfrac{2\\left(y^2 - 1\\right)\\left(1 - \\mu x\\right)}{A^2\\left(x - y\\right)^2}d\\psi^2"
            " + \\dfrac{2\\left(1 + x\\right)\\left(1 - y\\right)\\left(1 - \\mu y\\right)}"
            "{A^2\\left(x - y\\right)^2}d\\phi^2")


def _rod(where, what):
    return where + " \\;\\text{(" + what + ")}"


SYSTEMS = {
    "weyl": {
        "coords": ["t", "r", "z", "\\phi", "\\psi"],
        "parameters": ENDS + [CIRCUMFERENCE_WEYL] + ROOTS + FUNCTIONS,
        "line": _weyl,
        "domains": ["t" + REALS, "r \\in [0, \\infty)", "z" + REALS, "\\phi \\in [0, L)", "\\psi" + TURN,
                    _rod("r = 0,\\; z < a_1", "a rod of } \\psi\\text{, where its circle closes with period } 2\\pi\\text{"),
                    _rod("r = 0,\\; a_1 \\le z \\le a_2", "the horizon of one hole, a rod of } t"
                         "\\text{ of length } a_2 - a_1\\text{"),
                    _rod("r = 0,\\; a_2 < z < a_3", "the bubble, a rod of } \\phi\\text{, where its circle closes with"
                         " period } L\\text{"),
                    _rod("r = 0,\\; a_3 \\le z \\le a_4", "the horizon of the other hole, a rod of } t"
                         "\\text{ of length } a_4 - a_3\\text{"),
                    _rod("r = 0,\\; z > a_4", "a rod of } \\psi\\text{, where its circle closes with period } 2\\pi\\text{")],
    },
    "throat": {
        "coords": ["t", "x", "y", "\\phi", "\\psi"],
        "parameters": ["A", "\\mu", CIRCUMFERENCE_RING],
        "line": _throat,
        "domains": ["t" + REALS, "x \\in [-1, 1]", "y \\in (-\\infty, -1]", "\\phi" + TURN, "\\psi" + TURN,
                    _rod("y \\to -\\infty", "the horizon, a 3-sphere, a rod of } t\\text{"),
                    _rod("x = 1", "the bubble, a rod of } \\phi\\text{, where its circle closes with period } 2\\pi"
                         "\\text{"),
                    _rod("x = -1 \\;\\text{and}\\; y = -1", "two rods of } \\psi\\text{, where its circle closes with"
                         " period } 2\\pi\\text{"),
                    _rod("x = y = -1", "infinity, where the circle of } \\phi \\text{ has circumference } L\\text{")],
    },
    "six": {
        "coords": ["t", "x", "y", "\\chi", "\\psi", "\\phi"],
        "parameters": ["A", "\\mu", CIRCUMFERENCE_RING],
        "line": _six,
        "domains": ["t" + REALS, "x \\in [-1, 1]", "y \\in (-\\infty, -1]", "\\chi" + TURN, "\\psi" + TURN,
                    "\\phi" + TURN,
                    _rod("y \\to -\\infty", "the horizon, } S^3 \\times S^1\\text{ with the circle of } \\psi"
                         "\\text{, a rod of } t\\text{"),
                    _rod("x = 1", "the bubble, a rod of } \\chi\\text{, where its circle closes with period } 2\\pi"
                         "\\text{"),
                    _rod("x = -1", "a rod of } \\phi\\text{, where its circle closes with period } 2\\pi\\text{"),
                    _rod("y = -1", "a rod of } \\psi\\text{, where its circle closes with period } 2\\pi\\text{"),
                    _rod("x = y = -1", "infinity, where the circle of } \\chi \\text{ has circumference } L\\text{")],
    },
}

_WEYL_DIMS = {"t": "T", "r": "L", "z": "L", "\\phi": "L", "\\psi": "1", "a_1": "L", "a_2": "L", "a_3": "L",
              "a_4": "L", "L": "L", "R_1": "L", "R_2": "L", "R_3": "L", "R_4": "L", "U_1": "1", "U_2": "1",
              "\\nu": "1"}
_RING_DIMS = {"t": "T", "x": "1", "y": "1", "\\phi": "1", "\\psi": "1", "\\chi": "1", "A": "1/L", "\\mu": "1",
              "L": "L"}
DIMENSIONS = {(METRIC, "weyl"): _WEYL_DIMS,
              (METRIC, "throat"): {k: v for k, v in _RING_DIMS.items() if k != "\\chi"},
              (METRIC, "six"): dict(_RING_DIMS)}
HELD = {}
RATES = {}


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    """One chart: its line element, the same in the chart x^0 = ct, the printer's order of names, and
    the check of the chart at points."""
    import verify_metrics as vm
    chart = SYSTEMS[system]
    probe = vm.Reader(chart["coords"], chart["parameters"], ())
    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": chart["line"](True)},
        "chart_line_element": chart["line"](False),
        "check": lambda built: check_chart(built, system),
    }
    if system == "weyl":
        r, z = probe.symbol["r"], probe.symbol["z"]
        U1, U2, nu = (probe.parameters[n] for n in ("U_1", "U_2", "nu"))
        D = sp.Derivative
        lead = [nu, U1, U2]
        for f in (nu, U1, U2):
            lead += [D(f, r), D(f, z)]
        for f in (U1, U2, nu):
            lead += [D(f, (r, 2)), D(f, r, z), D(f, (z, 2))]
        lead.append(r)
        spec["printer"] = {"lead": lead, "factors": lead}
        spec["pretty"] = lambda value: sp.powsimp(sp.factor(sp.sympify(value)), combine="exp")
    else:
        x, y = probe.symbol["x"], probe.symbol["y"]
        A, mu = probe.parameters["A"], probe.parameters["mu"]
        spec["printer"] = {"lead": [y, x, mu, A], "factors": [A, mu, x, y], "flip": False}
    return spec


# -- the check ------------------------------------------------------------------------------------

DIGITS = 40
TOLERANCE = mp.mpf("1e-28")
# Elvang and Horowitz's a = 3, b = 1, c = 2: two holes of different size on one bubble.
ROD_ENDS = (sp.Integer(-2), sp.Integer(-1), sp.Integer(1), sp.Integer(3))
WEYL_POINTS = ((sp.Rational(7, 10), sp.Rational(3, 10)), (sp.Rational(19, 10), sp.Rational(-13, 5)),
               (sp.Rational(2, 5), sp.Rational(41, 10)))
RING_CASES = ((sp.Rational(2, 5), sp.Rational(3, 2)), (sp.Rational(4, 5), sp.Rational(1, 3)))
RING_POINTS = ((sp.Rational(3, 10), sp.Rational(-17, 10)), (sp.Rational(-4, 5), sp.Rational(-26, 5)),
               (sp.Rational(9, 10), sp.Rational(-11, 10)))


def vacuum(r, z, U1, U2, nu):
    """The vacuum equations of the Weyl chart as replacements: the second derivative along r of U_1 and
    U_2 by Laplace's equation, and both first derivatives of nu by Harmark's quadrature."""
    D = sp.Derivative
    second = {U1: -D(U1, (z, 2)) - D(U1, r) / r, U2: -D(U2, (z, 2)) - D(U2, r) / r}
    a, b, p, q = D(U1, r), D(U2, r), D(U1, z), D(U2, z)
    first = {r: r * (a ** 2 + a * b + b ** 2 - p ** 2 - p * q - q ** 2) - a - b,
             z: r * (2 * a * p + 2 * b * q + a * q + b * p) - p - q}
    return second, first


def on_shell(value, r, z, U1, U2, nu):
    """`value` where the stated equations hold: nu's derivatives by the quadrature and its derivatives,
    then every second derivative along r of U_1 and U_2 by Laplace's equation."""
    D = sp.Derivative
    second, first = vacuum(r, z, U1, U2, nu)
    value = sp.sympify(value)
    value = value.subs({D(nu, (r, 2)): sp.diff(first[r], r), D(nu, (z, 2)): sp.diff(first[z], z),
                        D(nu, r, z): sp.diff(first[r], z)})
    value = value.subs({D(nu, r): first[r], D(nu, z): first[z]})
    return value.subs({D(f, (r, 2)): s for f, s in second.items()})


def two_holes(r, z, ends=ROD_ENDS):
    """Elvang and Horowitz's (3.4)-(3.7) in the ends (a_1, a_2, a_3, a_4) = (-c, -b, b, a):
    e^{2U_1}, e^{2U_2}, e^{2U_3} and e^{2nu} as expressions in r and z."""
    R = [sp.sqrt(r ** 2 + (z - a) ** 2) for a in ends]
    m = [R[i] - (z - ends[i]) for i in range(4)]
    p = [R[i] + (z - ends[i]) for i in range(4)]

    def Y(i, j):
        return R[i] * R[j] + (z - ends[i]) * (z - ends[j]) + r ** 2
    e2U1 = m[0] * m[2] / (m[1] * m[3])
    e2U2 = m[1] / m[2]
    e2U3 = m[3] * p[0]
    e2nu = (Y(0, 3) * Y(1, 2) * m[3] / (4 * R[0] * R[1] * R[2] * R[3] * m[0])
            * sp.sqrt(Y(0, 1) * Y(2, 3) / (Y(0, 2) * Y(1, 3))))
    return e2U1, e2U2, e2U3, e2nu


def circumference(ends=ROD_ENDS):
    """Elvang and Horowitz's (3.9) in the four ends: the period of phi, the circle at infinity."""
    a1, a2, a3, a4 = ends
    return 4 * sp.pi * (a3 - a2) * (a4 - a1) / sp.sqrt((a4 - a2) * (a3 - a1))


def _number(value):
    return mp.mpmathify(sp.N(value, DIGITS))


def check_weyl(chart):
    name = f"{METRIC}/weyl"
    r, z = chart.symbols[1], chart.symbols[2]
    P = chart.reader.parameters
    U1, U2, nu = P["U_1"], P["U_2"], P["nu"]
    ricci = chart.geo.ricci_ll()
    D = sp.Derivative
    rng = __import__("random").Random(2002)
    shell = [[on_shell(ricci[i][j], r, z, U1, U2, nu) for j in range(5)] for i in range(5)]
    for trial in range(3):
        for i in range(5):
            for j in range(i, 5):
                value = shell[i][j]
                atoms = sorted(value.atoms(D), key=sp.default_sort_key)
                atoms += [f for f in (U1, U2, nu) if value.has(f)]
                numbers = {a: sp.Rational(rng.randint(-900, 900), 997) for a in atoms}
                numbers.update({r: sp.Rational(rng.randint(100, 900), 331), z: sp.Rational(rng.randint(-900, 900), 331)})
                gap = abs(_number(value.xreplace(numbers)))
                if gap > TOLERANCE:
                    raise AssertionError(f"{name}: the stated equations leave R_{chart.coords_tex[i]}"
                                         f"{chart.coords_tex[j]} at {gap}")
    e2U1, e2U2, _, e2nu = two_holes(r, z)
    closed = {U1: sp.log(e2U1) / 2, U2: sp.log(e2U2) / 2, nu: sp.log(e2nu) / 2}
    for point in WEYL_POINTS:
        at = {r: point[0], z: point[1]}
        for i in range(5):
            for j in range(i, 5):
                value = ricci[i][j]
                numbers = {}
                for atom in value.atoms(D):
                    numbers[atom] = sp.N(sp.diff(closed[atom.expr], *atom.variable_count).subs(at), DIGITS + 10)
                for f, expr in closed.items():
                    numbers[f] = sp.N(expr.subs(at), DIGITS + 10)
                numbers.update(at)
                gap = abs(_number(value.xreplace(numbers)))
                if gap > TOLERANCE:
                    raise AssertionError(f"{name}: Elvang and Horowitz's functions leave R_{chart.coords_tex[i]}"
                                         f"{chart.coords_tex[j]} at {gap} at {point}")


def check_ring(chart, system):
    name = f"{METRIC}/{system}"
    n = len(chart.symbols)
    x, y = chart.symbols[1], chart.symbols[2]
    P = chart.reader.parameters
    ricci = chart.geo.ricci_ll()
    for mu, A in RING_CASES:
        for px, py in RING_POINTS:
            at = {x: px, y: py, P["mu"]: mu, P["A"]: A, chart.reader.c: 1}
            for i in range(n):
                for j in range(i, n):
                    value = sp.sympify(ricci[i][j]).subs(at)
                    if value != 0:
                        raise AssertionError(f"{name}: R_{chart.coords_tex[i]}{chart.coords_tex[j]} = {value} "
                                             f"at mu = {mu}, A = {A}, (x, y) = {(px, py)}")


def check_chart(chart, system):
    mp.mp.dps = DIGITS
    if system == "weyl":
        check_weyl(chart)
    else:
        check_ring(chart, system)
