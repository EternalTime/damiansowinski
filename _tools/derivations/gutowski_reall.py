"""The charts of Gutowski and Reall's supersymmetric black hole of anti-de Sitter space in five
dimensions, J. High Energy Phys. 02, 006 (2004), hep-th/0401042. gutowski_reall.md beside this file
records each chart's source.

Every chart is in the signature (-,+,+,+,+) and holds the radius L of anti-de Sitter space, their ell,
and one more parameter, with their epsilon = 1:

    gutowski_reall  their eqn:metricasympads, static at infinity, with their phi' written phi;
    corotating      their eqn:fullsol, the time of the supersymmetric Killing vector;
    kahler          the same time and angles with the radius r of the Kahler base, Lucietti and Ovchinnikov's
                    eqn:GRBH, arXiv:2105.08542, with their alpha = sqrt(1 + 3 R_0^2/L^2)/2; their r is
                    2 a = 2 alpha L sinh(rho/L) in Gutowski and Reall's rho of their section 4.1;
    ingoing         their section 4.3, regular on the horizon, in the radius R of the first two charts;
    near_horizon    their eqn:sol3, the geometry next to the horizon, with phi and psi reversed;
    nil             their eqn:limit, the limit of an infinite hole, whose horizon is the group Nil.

Their epsilon = -1 is these charts with (phi, psi), or (x, y, z) in the last, reversed.
"""
import itertools

import sympy as sp

METRIC = "gutowski_reall"
CHARTS = ("gutowski_reall", "corotating", "kahler", "ingoing", "near_horizon", "nil")
NAMES = {"gutowski_reall": "Static at Infinity",
         "corotating": "Corotating",
         "kahler": "Corotating, Kähler Base",
         "ingoing": "Ingoing",
         "near_horizon": "Near Horizon",
         "nil": "Infinite Hole, Nil Horizon"}

_ANGLES = {"\\theta": "1", "\\phi": "1", "\\psi": "1"}
DIMENSIONS = {
    (METRIC, "gutowski_reall"): {"t": "T", "R": "L", **_ANGLES, "R_0": "L", "L": "L", "U": "1", "\\Lambda": "1",
                                 "\\Omega": "1/L"},
    (METRIC, "corotating"): {"t": "T", "R": "L", **_ANGLES, "R_0": "L", "L": "L", "f": "1", "U": "1",
                             "\\Lambda": "1", "\\Psi": "L"},
    (METRIC, "kahler"): {"t": "T", "r": "L", **_ANGLES, "R_0": "L", "L": "L", "f": "1", "V": "1", "\\Psi": "L"},
    (METRIC, "ingoing"): {"u": "T", "R": "L", "\\theta": "1", "\\tilde\\phi": "1", "\\psi": "1", "R_0": "L", "L": "L",
                          "f": "1", "\\Lambda": "1", "\\Psi": "L"},
    (METRIC, "near_horizon"): {"u": "T", "r": "L", **_ANGLES, "\\Delta": "1/L", "L": "L", "k": "1/L"},
    (METRIC, "nil"): {"t": "T", "S": "1", "x": "L", "y": "L", "z": "L", "L": "L"},
}
HELD = {}
RATES = {}

REALS = " \\in (-\\infty, \\infty)"
SPHERE = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 4\\pi)", "\\psi \\in [0, 2\\pi)"]
SIGMA = "\\left(d\\phi + \\cos\\theta\\,d\\psi\\right)"
TILDE = "\\left(d\\tilde\\phi + \\cos\\theta\\,d\\psi\\right)"
ROUND = "d\\theta^2 + \\sin^2\\theta\\,d\\psi^2"
NIL = "\\left(dz + \\dfrac{\\sqrt{3}}{2L}\\left(y\\,dx - x\\,dy\\right)\\right)"
F_DEF = "f = 1 - \\dfrac{R_0^2}{R^2}"
U_DEF = "U = \\left(1 - \\dfrac{R_0^2}{R^2}\\right)^2\\left(1 + \\dfrac{2R_0^2}{L^2} + \\dfrac{R^2}{L^2}\\right)"
LAMBDA_DEF = "\\Lambda = 1 + \\dfrac{R_0^6}{L^2R^4} - \\dfrac{R_0^8}{4L^2R^6}"
OMEGA_DEF = ("\\Omega = \\dfrac{2}{L\\Lambda}\\left(\\left(\\dfrac{3}{2} + \\dfrac{R_0^2}{L^2}\\right)\\dfrac{R_0^4}{R^4}"
             " - \\left(\\dfrac{1}{2} + \\dfrac{R_0^2}{4L^2}\\right)\\dfrac{R_0^6}{R^6}\\right)")
PSI_DEF = ("\\Psi = -\\dfrac{R^2}{2L}\\left(1 + \\dfrac{2R_0^2}{R^2}"
           " + \\dfrac{3R_0^4}{2R^2\\left(R^2 - R_0^2\\right)}\\right)")
KF_DEF = "f = \\dfrac{r^2}{r^2 + R_0^2}"
KV_DEF = "V = 1 + \\dfrac{r^2 + 3R_0^2}{L^2}"
KPSI_DEF = "\\Psi = -\\dfrac{r^2}{2L} - \\dfrac{3R_0^2}{2L} - \\dfrac{3R_0^4}{4L\\,r^2}"
K_DEF = "k = \\sqrt{\\Delta^2 - \\dfrac{3}{L^2}}"
HORIZON = "R = R_0 \\;\\text{(the horizon)}"


def _ct(c, name="t"):
    return f"c\\,d{name}" if c else f"d{name}"


def _ct2(c, name="t"):
    return f"c^2d{name}^2" if c else f"d{name}^2"


def _static(c):
    return ("ds^2 = -\\dfrac{U}{\\Lambda}" + _ct2(c) + " + \\dfrac{dR^2}{U} + \\dfrac{R^2}{4}\\left(" + ROUND
            + " + \\Lambda\\left(d\\phi + \\cos\\theta\\,d\\psi - \\Omega\\," + _ct(c) + "\\right)^2\\right)")


def _corotating(c):
    return ("ds^2 = -f^2" + _ct2(c) + " - 2f^2\\Psi\\," + _ct(c) + "\\," + SIGMA + " + \\dfrac{dR^2}{U}"
            " + \\dfrac{R^2}{4}\\left(" + ROUND + " + \\Lambda" + SIGMA + "^2\\right)")


def _kahler(c):
    return ("ds^2 = -f^2\\left(" + _ct(c) + " + \\Psi" + SIGMA + "\\right)^2 + \\dfrac{1}{f}\\left(\\dfrac{dr^2}{V}"
            " + \\dfrac{r^2}{4}\\left(" + ROUND + " + V" + SIGMA + "^2\\right)\\right)")


def _ingoing(c):
    return ("ds^2 = -f^2" + _ct2(c, "u") + " + \\dfrac{2}{\\sqrt{\\Lambda}}" + _ct(c, "u") + "\\,dR - 2f^2\\Psi\\,"
            + _ct(c, "u") + "\\," + TILDE + " + \\dfrac{R^2}{4}\\left(" + ROUND + " + \\Lambda" + TILDE + "^2\\right)")


def _near(c):
    return ("ds^2 = -\\Delta^2r^2" + _ct2(c, "u") + " + 2" + _ct(c, "u") + "\\,dr + \\dfrac{6\\Delta\\,r}{L\\,k^2}"
            + _ct(c, "u") + "\\," + SIGMA + " + \\dfrac{1}{k^2}\\left(" + ROUND + " + \\dfrac{\\Delta^2}{k^2}" + SIGMA
            + "^2\\right)")


def _nil(c):
    return ("ds^2 = -\\left(1 - \\dfrac{1}{S^2}\\right)^2\\left(" + _ct2(c) + " - \\dfrac{4}{\\sqrt{3}}\\left(S^2 + 2"
            " + \\dfrac{3}{2\\left(S^2 - 1\\right)}\\right)" + _ct(c) + "\\," + NIL + "\\right)"
            " + \\dfrac{L^2dS^2}{\\left(1 - S^{-2}\\right)^2\\left(S^2 + 2\\right)} + S^2\\left(dx^2 + dy^2\\right)"
            " + \\dfrac{4S^2 - 1}{3S^4}" + NIL + "^2")


SYSTEMS = {
    "gutowski_reall": {"coords": ["t", "R", "\\theta", "\\phi", "\\psi"],
                       "parameters": ["R_0", "L", U_DEF, LAMBDA_DEF, OMEGA_DEF],
                       "domains": ["t" + REALS, "R \\in (R_0, \\infty)", *SPHERE, HORIZON],
                       "line": _static},
    "corotating": {"coords": ["t", "R", "\\theta", "\\phi", "\\psi"],
                   "parameters": ["R_0", "L", F_DEF, U_DEF, LAMBDA_DEF, PSI_DEF],
                   "domains": ["t" + REALS, "R \\in (R_0, \\infty)", *SPHERE, HORIZON],
                   "line": _corotating},
    "kahler": {"coords": ["t", "r", "\\theta", "\\phi", "\\psi"],
               "parameters": ["R_0", "L", KF_DEF, KV_DEF, KPSI_DEF],
               "domains": ["t" + REALS, "r \\in (0, \\infty)", *SPHERE, "r = 0 \\;\\text{(the horizon)}"],
               "line": _kahler},
    "ingoing": {"coords": ["u", "R", "\\theta", "\\tilde\\phi", "\\psi"],
                "parameters": ["R_0", "L", F_DEF, LAMBDA_DEF, PSI_DEF],
                "domains": ["u" + REALS, "R > R_*", SPHERE[0], "\\tilde\\phi \\in [0, 4\\pi)", SPHERE[2], HORIZON,
                            "R = R_* \\;\\text{(the zero of } \\Lambda\\text{)}"],
                "line": _ingoing},
    "near_horizon": {"coords": ["u", "r", "\\theta", "\\phi", "\\psi"], "parameters": ["\\Delta", "L", K_DEF],
                     "domains": ["u" + REALS, "r" + REALS, *SPHERE, "\\Delta > \\dfrac{\\sqrt{3}}{L}",
                                 "r = 0 \\;\\text{(the horizon)}"],
                     "line": _near},
    "nil": {"coords": ["t", "S", "x", "y", "z"], "parameters": ["L"],
            "domains": ["t" + REALS, "S \\in (1, \\infty)", "x" + REALS, "y" + REALS, "z" + REALS,
                        "S = 1 \\;\\text{(the horizon)}"],
            "line": _nil},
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
    import chart_printer as cp
    import verify_metrics as vm
    chart = SYSTEMS[system]
    probe = vm.Reader(chart["coords"], chart["parameters"], ())
    s = [probe.symbol[name] for name in chart["coords"]]
    P = probe.parameters
    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": chart["line"](True)},
        "chart_line_element": chart["line"](False),
        "check": lambda built: check_chart(built, system),
    }
    if system in ("gutowski_reall", "corotating", "kahler", "ingoing"):
        spec["printer"] = {"lead": [s[1], P["R_0"], P["L"]], "factors": [P["R_0"], P["L"], s[1]], "flip": False}
    elif system == "near_horizon":
        spec["printer"] = {"lead": [P["Delta"], P["L"], s[1]], "factors": [P["Delta"], P["L"], s[1]], "flip": False}
    else:
        spec["printer"] = {"lead": [s[1], P["L"], s[2], s[3]], "factors": [P["L"], s[1], s[2], s[3]], "flip": False}
    spec["pretty"] = lambda value: cp.merge_squares(sp.factor(value))
    return spec


# Parameters and events of every check. A hole is (R_0, L); outside and inside its horizon, where Lambda > 0.
HOLES = [(sp.Rational(7, 10), sp.Rational(13, 10)), (sp.Rational(8, 5), sp.Rational(4, 5))]
OUTSIDE = [sp.Rational(21, 10), sp.Rational(29, 10)]
INSIDE = sp.Rational(9, 10)
ANGLE_POINTS = [(sp.Rational(3, 5), sp.Rational(7, 5), sp.Rational(2, 5)),
                (sp.Rational(11, 10), sp.Rational(1, 3), sp.Rational(5, 2))]


def f_of(R, R0):
    return 1 - R0 ** 2 / R ** 2


def psi_of(R, R0, L):
    return -R ** 2 / (2 * L) * (1 + 2 * R0 ** 2 / R ** 2 + 3 * R0 ** 4 / (2 * R ** 2 * (R ** 2 - R0 ** 2)))


def lambda_of(R, R0, L):
    return 1 + R0 ** 6 / (L ** 2 * R ** 4) - R0 ** 8 / (4 * L ** 2 * R ** 6)


def u_of(R, R0, L):
    return f_of(R, R0) ** 2 * (1 + 2 * R0 ** 2 / L ** 2 + R ** 2 / L ** 2)


def potential(system, s, P):
    """Gutowski and Reall's potential in the chart's own coordinates, x^0 = ct: their eqns after
    eqn:fullsol and eqn:metricasympads, eqn:limit, and for the geometry next to the horizon the
    potential of their F, -(sqrt 3/2) Delta du dr + ... with phi and psi reversed."""
    k = sp.sqrt(3) / 2
    L = P["L"]
    if system in ("gutowski_reall", "corotating", "ingoing"):
        R, th, R0 = s[1], s[2], P["R_0"]
        lapse = f_of(R, R0) - (R0 ** 4 / (2 * L ** 2 * R ** 2) if system == "gutowski_reall" else 0)
        m = R0 ** 4 / (4 * L * R ** 2)
        return [k * lapse, 0, 0, k * m, k * m * sp.cos(th)]
    if system == "kahler":
        R0, r = P["R_0"], s[1]
        f, m = r ** 2 / (r ** 2 + R0 ** 2), R0 ** 4 / (4 * L * r ** 2)
        return [k * f, 0, 0, k * f * m, k * f * m * sp.cos(s[2])]
    if system == "near_horizon":
        # F = -(sqrt 3/2) Delta du dr + (sqrt 3 sin theta/(2 L k^2)) d theta d psi with psi reversed.
        D = P["Delta"]
        m = 1 / (L * (D ** 2 - 3 / L ** 2))
        return [k * D * s[1], 0, 0, k * m, k * m * sp.cos(s[2])]
    S, x, y = s[1], s[2], s[3]
    q = k / (sp.sqrt(3) * S ** 2)
    return [k * (1 - 1 / S ** 2), 0, q * sp.sqrt(3) * y / (2 * L), -q * sp.sqrt(3) * x / (2 * L), q]


def events(system, s, P):
    """The events of a chart's check, each off the axes of its angles."""
    clock = sp.Rational(1, 3)
    if system == "nil":
        for L0 in (sp.Rational(13, 10), sp.Rational(4, 5)):
            for S0 in (sp.Rational(8, 5), sp.Rational(12, 5)):
                yield {P["L"]: L0, s[0]: clock, s[1]: S0, s[2]: sp.Rational(2, 5), s[3]: sp.Rational(-7, 10),
                       s[4]: sp.Rational(1, 5)}
        return
    if system == "near_horizon":
        for D0, L0 in ((sp.Rational(5, 2), sp.Rational(13, 10)), (sp.Rational(16, 5), sp.Rational(4, 5))):
            for r0 in (sp.Rational(1, 2), sp.Rational(-3, 4)):
                for angles in ANGLE_POINTS:
                    yield {P["Delta"]: D0, P["L"]: L0, s[0]: clock, s[1]: r0, **dict(zip(s[2:], angles))}
        return
    for R00, L0 in HOLES:
        for R1 in [*OUTSIDE, *([] if system == "kahler" else [INSIDE * R00])]:
            for angles in ANGLE_POINTS:
                yield {P["R_0"]: R00, P["L"]: L0, s[0]: clock, s[1]: R1, **dict(zip(s[2:], angles))}


def check_chart(chart, system):
    """Each chart at points against what Gutowski and Reall state.

    Every chart solves their equations of minimal gauged supergravity with the potential they give: the
    Einstein equation R_ab = 2 F_ac F_b^c - (1/3) g_ab (F^2 + 12/L^2) and Maxwell's equation with the
    Chern-Simons term, sqrt(-g) nabla_a F^ab = (1/2 sqrt 3) eps^{bcdef} F_cd F_ef up to the sign the order
    of the coordinates fixes, the same sign at every event. The check refuses if the Chern-Simons source
    vanished at every event. The corotating chart is then the static one pulled back along
    phi -> phi + 2t/L, the Kahler one the corotating one along R^2 = r^2 + R_0^2,
    and the ingoing one the corotating one along
    dt = du - sqrt(Lambda)/U dR and d phi = d phitilde - 4 f^2 Psi/(R^2 U sqrt(Lambda)) dR; the geometry
    next to the horizon is the limit of the ingoing one at R = R_0 + sqrt(Lambda(R_0)) eps r and u/eps with
    Delta^2 = 3/L^2 + 4/R_0^2, and the last chart the limit of the corotating one at S = R/R_0."""
    import verify_metrics as vm
    name = f"{METRIC}/{system}"
    s = list(chart.symbols)
    g = chart.geo.g
    P = chart.reader.parameters

    def number(value, at):
        return complex(sp.N(sp.sympify(value).subs(at), 40))

    def vanishes(value, what, at, tolerance=1e-18):
        off = number(value, at)
        if abs(off) > tolerance:
            raise AssertionError(f"{name}: {what} at {at}, off by {off}")

    A = potential(system, s, P)
    F = sp.Matrix(5, 5, lambda a, b: sp.diff(A[b], s[a]) - sp.diff(A[a], s[b]))
    ginv = chart.geo.ginv
    ricci = chart.geo.ricci_ll()
    gamma = chart.geo.christoffel_ull()
    Fup = ginv * F * ginv
    divergence = [sum(sp.diff(Fup[m, x], s[m]) for m in range(5))
                  + sum(vm._at(gamma, (m, m, k)) * Fup[k, x] for m in range(5) for k in range(5)) for x in range(5)]
    sign = None
    for e in events(system, s, P):
        gn, Fn, ginvn, Fupn = (m.subs(e).evalf(40) for m in (g, F, ginv, Fup))
        F2 = sum(Fn[a, b] * Fupn[a, b] for a in range(5) for b in range(5))
        FF = Fn * ginvn * Fn.T
        L0 = e[P["L"]]
        for a in range(5):
            for b in range(a, 5):
                vanishes(sp.sympify(vm._at(ricci, (a, b))).subs(e).evalf(40) - 2 * FF[a, b]
                         + gn[a, b] * (F2 + 12 / L0 ** 2) / 3,
                         f"the Einstein equation of minimal gauged supergravity fails in slot {a}{b}", {})
        root = sp.sqrt(-gn.det())
        for x in range(5):
            source = 0
            for perm in itertools.permutations([i for i in range(5) if i != x]):
                order = [x, *perm]
                sgn = (-1) ** sum(1 for a in range(5) for b in range(a + 1, 5) if order[a] > order[b])
                source += sgn * Fn[perm[0], perm[1]] * Fn[perm[2], perm[3]]
            lhs = root * sp.sympify(divergence[x]).subs(e).evalf(40)
            if abs(complex(source)) < 1e-20:
                vanishes(lhs, f"Maxwell's equation fails where the Chern-Simons source vanishes, x^{x}", {})
                continue
            ratio = complex(lhs / source) * 2 * float(sp.sqrt(3))
            here = 1 if ratio.real > 0 else -1
            sign = here if sign is None else sign
            if abs(ratio - sign) > 1e-14:
                raise AssertionError(f"{name}: Maxwell's equation with the Chern-Simons term fails in x^{x} at {e}: "
                                     f"sqrt(-g) div F / (eps F F) is {ratio / (2 * float(sp.sqrt(3)))}")
    if sign is None:
        raise AssertionError(f"{name}: the Chern-Simons source vanished at every event, so nothing was compared")
    ORIENTATION[system] = sign

    if system in ("corotating", "kahler", "ingoing"):
        pulled_back(chart, system, s, g, P, vanishes)
    elif system in ("near_horizon", "nil"):
        limit(system, s, g, P, number, name)


def pulled_back(chart, system, s, g, P, vanishes):
    """The chart against the one it is pulled back from, at its events."""
    source = chart_of("gutowski_reall" if system == "corotating" else "corotating")
    q = list(source.symbols)
    Q = source.reader.parameters
    L = P["L"]
    if system == "corotating":
        t, R, th, ph, ps = s
        image, extra = [t, R, th, ph + 2 * t / L, ps], {Q["R_0"]: P["R_0"], Q["L"]: L}
        J = sp.Matrix(5, 5, lambda a, b: sp.diff(image[a], s[b]))
    elif system == "kahler":
        t, r, th, ph, ps = s
        image, extra = [t, sp.sqrt(r ** 2 + P["R_0"] ** 2), th, ph, ps], {Q["R_0"]: P["R_0"], Q["L"]: L}
        J = sp.Matrix(5, 5, lambda a, b: sp.diff(image[a], s[b]))
    else:
        u, R, th, ph, ps = s
        R0 = P["R_0"]
        image, extra = [u, R, th, ph, ps], {Q["R_0"]: R0, Q["L"]: L}
        J = sp.Matrix(5, 5, lambda a, b: sp.diff(image[a], s[b]))
        root = sp.sqrt(lambda_of(R, R0, L))
        J[0, 1] = -root / u_of(R, R0, L)
        J[3, 1] = -4 * f_of(R, R0) ** 2 * psi_of(R, R0, L) / (R ** 2 * u_of(R, R0, L) * root)
    at = {**dict(zip(q, image)), **extra}
    pulled = J.T * source.geo.g.subs(at, simultaneous=True) * J
    for e in events(system, s, P):
        for a in range(5):
            for b in range(a, 5):
                vanishes(pulled[a, b] - g[a, b],
                         f"the {source.coords_tex} chart pulled back misses slot "
                         f"{chart.coords_tex[a]}{chart.coords_tex[b]}", e)


def limit(system, s, g, P, number, name):
    """The chart against the limit it is, by Richardson's extrapolation of the scaled chart to zero."""
    source = chart_of("ingoing" if system == "near_horizon" else "corotating")
    q = list(source.symbols)
    Q = source.reader.parameters
    eps = sp.Symbol("eps", positive=True)
    if system == "near_horizon":
        u, r, th, ph, ps = s
        R0 = 2 / sp.sqrt(P["Delta"] ** 2 - 3 / P["L"] ** 2)
        k = sp.sqrt(lambda_of(R0, R0, P["L"]))
        image, extra = [u / eps, R0 + k * eps * r, th, ph, ps], {Q["R_0"]: R0, Q["L"]: P["L"]}
    else:
        t, S, x, y, z = s
        L = P["L"]
        # theta = 2 sqrt(x^2 + y^2)/R_0, psi = atan2(y, x), phi + psi = 4 L z/(sqrt 3 R_0^2), R_0 = 1/eps.
        psi = sp.atan2(y, x)
        image = [t, S / eps, 2 * eps * sp.sqrt(x ** 2 + y ** 2), 4 * L * z * eps ** 2 / sp.sqrt(3) - psi, psi]
        extra = {Q["R_0"]: 1 / eps, Q["L"]: L}
    J = sp.Matrix(5, 5, lambda a, b: sp.diff(image[a], s[b]))
    pulled = J.T * source.geo.g.subs({**dict(zip(q, image)), **extra}, simultaneous=True) * J
    step = sp.Rational(1, 10 ** 4)
    for e in events(system, s, P):
        for a in range(5):
            for b in range(a, 5):
                want = number(g[a, b], e)
                v = [sp.N(pulled[a, b].subs({**e, eps: step / 2 ** n}), 60) for n in range(5)]
                while len(v) > 1:
                    order = 6 - len(v)
                    v = [(2 ** order * v[i + 1] - v[i]) / (2 ** order - 1) for i in range(len(v) - 1)]
                if abs(complex(v[0]) - want) > 1e-12 * max(1, abs(want)):
                    raise AssertionError(f"{name}: the limit misses slot {a}{b} at {e}: {complex(v[0])} for {want}")


def chart_of(system):
    """A chart built by the printer's own Chart, for the pullbacks and the limits."""
    import chart_printer as cp
    spec = chart_spec(system)
    return cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"])
