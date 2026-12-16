"""The charts of the JMaRT solitons, the smooth geometries of D1-branes, D5-branes and momentum of
Jejjala, Madden, Ross and Titchener, Phys. Rev. D 71, 124030 (2005), hep-th/0504181, and of the bubbling
geometries with three charges. jmart_soliton.md beside this file records each chart's source, every
choice of letters and every drawing decision.

Every chart keeps factors of c explicit, with t having dimensions of time, and is printed in the chart
x^0 = ct. The integers m and n are those of Jejjala and coauthors' conditions for smoothness, their
(3.19), which Gimon, Levi and Ross write as their (2.9); m = n + 1 is the supersymmetric member.

    two_charge  Jejjala and coauthors' (3.8), their (2.1) at a_2 = 0 and delta_p = 0, on six dimensions
                (t, y, r, theta, phi, psi) of type IIB supergravity on the 4-torus, with
                mu_i = M sinh^2 delta_i, so that no hyperbolic function of a parameter stands in a value;
check_chart holds the chart, lifted to ten dimensions on the 4-torus, to the equations of type IIB
supergravity in the string frame at points through fuzzball.residuals, with a control that fails.

Giusto, Mathur and Saxena's members m = n + 1, Nucl. Phys. B 701, 357 (2004), hep-th/0405017, eqs.
(4.21)-(4.24), are not a chart of the page either: with equal charges of the D1-branes and D5-branes their
metric of six dimensions did not print within an hour of processor time. gms_fields builds it with its
dilaton and 2-form at Q_p = n(n + 1)a^2, which their (4.20) asks, and _tools/test_jmart_soliton.py holds it
to the equations of type IIB supergravity.

Gimon, Levi and Ross's form of the solitons in eleven dimensions, JHEP 08 (2007) 055, 0705.1238, eqs.
(3.1), (3.5)-(3.7), (3.13), (3.17), (3.18) and (3.24)-(3.26), is not a chart of the page: its Einstein metric
of five dimensions did not print within an hour of processor time, with three charges or with equal
ones. glr_fields builds it in their adapted coordinates (t, rho, x, phi, psi), x = cos 2 theta-bar, with
their length scale c written l^2 and their rotation one-form k written omega, since c is the speed of
light and k the order of an orbifold on this page, and eleven_residuals holds it at points to

    R_MN = (1/12)(G_MPQR G_N^PQR - (1/12) g_MN G^2) and
    d_M(sqrt(-g) G^M a z z') = kappa eps^abcde F_bc F'_de, |kappa| = 1/4,

the second from the full Chern-Simons term, nabla_M G^MNPQ = +-(1/1152) eps^NPQ... G G, with
C = sum_i A_i ^ dz_{2i-1} ^ dz_{2i}; _tools/test_jmart_soliton.py runs it.
"""
import itertools

import mpmath as mp
import sympy as sp

METRIC = "jmart_soliton"
CHARTS = ("two_charge",)
NAMES = {"two_charge": "Two Charges, Six Dimensions"}

REALS = " \\in (-\\infty, \\infty)"
TURN = " \\in [0, 2\\pi)"

# -- Jejjala, Madden, Ross and Titchener with two charges ---------------------------------------

F_TWO = "f = r^2 + a^2\\sin^2\\theta"
H_TWO = ["H_1 = f + \\mu_1", "H_5 = f + \\mu_5"]
TWO_PARAMETERS = ["M", "a", "\\mu_1", "\\mu_5", F_TWO] + H_TWO


def _two_charge(c):
    ct = "c\\,dt" if c else "dt"
    return ("ds^2 = \\dfrac{1}{\\sqrt{H_1\\,H_5}}\\left(-\\left(f - M\\right)\\left(" + ct
            + " - \\dfrac{a\\sqrt{\\left(M + \\mu_1\\right)\\left(M + \\mu_5\\right)}\\cos^2\\theta}{f - M}d\\psi\\right)^2"
            " + f\\left(dy + \\dfrac{a\\sqrt{\\mu_1\\,\\mu_5}\\sin^2\\theta}{f}d\\phi\\right)^2\\right)"
            " + \\sqrt{H_1\\,H_5}\\left(\\dfrac{dr^2}{r^2 + a^2 - M} + d\\theta^2 + \\dfrac{r^2\\sin^2\\theta}{f}d\\phi^2"
            " + \\dfrac{\\left(r^2 + a^2 - M\\right)\\cos^2\\theta}{f - M}d\\psi^2\\right)")


SYSTEMS = {
    "two_charge": {"coords": ["t", "y", "r", "\\theta", "\\phi", "\\psi"], "parameters": TWO_PARAMETERS,
                   "line": _two_charge,
                   "domains": ["t" + REALS, "y \\in [0, 2\\pi R)", "r \\in [0, \\infty)", "\\theta \\in [0, \\pi/2]",
                               "\\phi" + TURN, "\\psi" + TURN,
                               "r = 0 \\;\\text{(the circle of } \\partial_y - (m/R)\\partial_\\phi \\text{ shrinks to a point)}"]},
}

_TWO_DIMS = {"t": "T", "y": "L", "r": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "M": "L^2", "a": "L",
             "\\mu_1": "L^2", "\\mu_5": "L^2", "f": "L^2", "H_1": "L^2", "H_5": "L^2"}
DIMENSIONS = {(METRIC, "two_charge"): _TWO_DIMS}
HELD = {}
RATES = {}
# The Weyl tensor of the two-charge chart took 770 s of wall time to print in its ulll position on
# 15 December 2026, past the checker's default of 120 s for one tensor.
BUDGETS = {(METRIC, "two_charge"): 1800}

PRINT = None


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
    radius = chart["coords"][2] if chart["coords"][1] == "y" else chart["coords"][1]
    lead = [probe.symbol[radius]] + [P[n] for n in ("m", "n", "ell", "Q", "M", "a", "mu_1", "mu_5", "Q_p", "eta") if n in P]
    return {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": chart["line"](True)},
        "chart_line_element": chart["line"](False),
        "printer": {"lead": lead, "factors": list(reversed(lead)), "flip": False},
        "check": lambda built: check_chart(built, system),
    }


# -- the check ------------------------------------------------------------------------------------

DIGITS = 40
TOLERANCE = mp.mpf("1e-25")
# Cases of every check of Gimon, Levi and Ross's chart, with three equal charges. A member without
# supersymmetry is built from its integers and from a_1 of Jejjala and coauthors' general family: s from
# their (2.10), j = sqrt(a_2/a_1) from (j + 1/j) = (m - n)(s + 1/s), M = a_1 a_2 nm (s^-2 - s^2)^2 by
# (2.11), tanh^3 delta = s^2, Q = M sinh delta cosh delta and l^2 = (r_+^2 - r_-^2)/4 by (3.12) with (3.2);
# l^2 is then their (3.33). The supersymmetric member m = n + 1 takes l^2 = Q/(12 n(n + 1)) by (3.29).
# Events (rho, x) lie off the axes and off the cap.
GLR_CASES = [("jmart", 3, 1, "1.3"), ("jmart", 5, 2, "0.8"), ("susy", 2, "2.1")]
GLR_EVENTS = [(sp.Rational(7, 10), sp.Rational(-2, 5)), (sp.Rational(13, 10), sp.Rational(1, 5)),
              (sp.Rational(21, 10), sp.Rational(3, 5))]


def glr_numbers(case):
    """(m, n, l, Q, E) of one case, in fifty digits."""
    mp.mp.dps = 50
    if case[0] == "susy":
        n0 = case[1]
        m0 = n0 + 1
        Q = mp.mpf(case[2])
        c = Q / (12 * n0 * m0)
        return m0, n0, mp.sqrt(c), Q, Q / (2 * c)
    _, m0, n0, a1 = case
    a1 = mp.mpf(a1)
    s2 = (m0 ** 2 + n0 ** 2 - 1 - mp.sqrt((m0 ** 2 - n0 ** 2) ** 2 - 2 * (m0 ** 2 + n0 ** 2) + 1)) / (2 * m0 * n0)
    s = mp.sqrt(s2)
    k = (m0 - n0) * (s + 1 / s)
    j = (k - mp.sqrt(k ** 2 - 4)) / 2
    a2 = j ** 2 * a1
    M = a1 * a2 * n0 * m0 * (1 / s2 - s2) ** 2
    d = mp.atanh(mp.cbrt(s2))
    Q = M * mp.sinh(d) * mp.cosh(d)
    A = M - a1 ** 2 - a2 ** 2
    c = mp.sqrt(A ** 2 - 4 * a1 ** 2 * a2 ** 2) / 4
    D = (m0 ** 2 - n0 ** 2) ** 2 - 2 * (m0 ** 2 + n0 ** 2) + 1
    E = mp.sqrt(Q ** 2 / (4 * c ** 2) + D)
    # The same E as Gimon, Levi and Ross's H = f + M sinh^2 delta asks, M cosh(2 delta)/(4 c), and the
    # same l^2 as their (3.33) for three equal charges.
    assert abs(E - M * mp.cosh(2 * d) / (4 * c)) < mp.mpf("1e-40")
    assert abs(c - Q / (4 * m0 * n0) * (s ** (-mp.mpf(2) / 3) - s ** (mp.mpf(2) / 3)) / (1 / s2 - s2)) < mp.mpf("1e-40")
    return m0, n0, mp.sqrt(c), Q, E


def glr_case(P, case):
    """The parameters of one case as numbers of forty-five digits."""
    m0, n0, l0, Q, E = glr_numbers(case)
    return {P["m"]: m0, P["n"]: n0, P["ell"]: sp.Float(str(l0), 45), P["Q"]: sp.Float(str(Q), 45),
            P["E"]: sp.Float(str(E), 45)}


def glr_fields(s, P, flip=1):
    """The metric of eleven dimensions and the potentials A_i of Gimon, Levi and Ross's (3.5)-(3.7)
    and (3.26), in the chart's own symbols s = (x^0, rho, x, phi, psi); `flip` reverses the sign of A_1
    for the control."""
    x0, rho, x, ph, ps = s
    m, n, l = P["m"], P["n"], P["ell"]
    Q = [P["Q"]] * 3
    E = [P["E"]] * 3
    Pp = 2 * rho ** 2 + 1 - (m ** 2 - n ** 2) * x
    V = Pp ** 2 - (m ** 2 - n ** 2) ** 2 + 2 * (m ** 2 + n ** 2) - 1
    H = [2 * l ** 2 * (Pp + e) for e in E]
    prod = H[0] * H[1] * H[2]
    root = sp.sqrt(Q[0] * Q[1] * Q[2])
    w_ph = n * root * (2 * rho ** 2 - (m ** 2 - n ** 2) * (1 + x)) * (1 - x) / (4 * l ** 2 * sp.sqrt(m * n) * V)
    w_ps = -m * root * (2 * rho ** 2 + (m ** 2 - n ** 2) * (1 - x)) * (1 + x) / (4 * l ** 2 * sp.sqrt(m * n) * V)
    z = list(sp.symbols("z_1:7", real=True))
    X = list(s) + z
    g = sp.zeros(11, 11)
    e0 = {0: 1, 3: w_ph, 4: w_ps}
    lapse = -4 * l ** 4 * V / prod ** sp.Rational(2, 3)
    for i, ci in e0.items():
        for j, cj in e0.items():
            g[i, j] += lapse * ci * cj
    conf = prod ** sp.Rational(1, 3)
    g[1, 1] += conf / (rho ** 2 + 1)
    g[2, 2] += conf / (4 * (1 - x ** 2))
    g[3, 4] += conf * m * n * (1 - x ** 2) / V
    g[4, 3] += conf * m * n * (1 - x ** 2) / V
    g[3, 3] += conf * (4 * rho ** 2 * (rho ** 2 + 1) - (m ** 2 - n ** 2) * (2 * rho ** 2 + 1) * (1 + x)
                       + (m ** 2 + n ** 2) * (1 + x)) * (1 - x) / (2 * V)
    g[4, 4] += conf * (4 * rho ** 2 * (rho ** 2 + 1) + (m ** 2 - n ** 2) * (2 * rho ** 2 + 1) * (1 - x)
                       + (m ** 2 + n ** 2) * (1 - x)) * (1 + x) / (2 * V)
    for i in range(3):
        g[5 + 2 * i, 5 + 2 * i] = g[6 + 2 * i, 6 + 2 * i] = conf / H[i]
    A = []
    for i in range(3):
        j, k = [p for p in range(3) if p != i]
        lift = sp.sqrt(Q[j] * Q[k] / Q[i]) * l ** 2 / sp.sqrt(m * n)
        a = [Q[i] / H[i], 0, 0,
             -lift * n * (m ** 2 - n ** 2 + 1 + E[i]) * (1 - x) / H[i],
             -lift * m * (m ** 2 - n ** 2 - 1 - E[i]) * (1 + x) / H[i]]
        A.append([(flip if i == 0 else 1) * v for v in a])
    return g, X, A


def eleven_residuals(g, X, A, at):
    """The largest residuals of the Einstein equation and of the 4-form's equation of eleven-dimensional
    supergravity at one event, for C = sum_i A_i ^ dz_{2i-1} ^ dz_{2i}, and the ratio found in the
    4-form's equation for each potential and direction where its source does not vanish."""
    import fuzzball as fz
    mp.mp.dps = DIGITS
    n = 11
    G, Gi, gamma, ricci, where = fz._curvature(g, X, [X[1], X[2]], at)
    # F_i = dA_i in five dimensions, at the event and as functions for the divergence.
    F = []
    for a in A:
        F.append([[sp.diff(a[b], X[c]) - sp.diff(a[c], X[b]) for b in range(5)] for c in range(5)])
    # F[i][c][b] = d_c A_b - d_b A_c
    Fn = [[[fz._number(F[i][c][b], at) for b in range(5)] for c in range(5)] for i in range(3)]
    G4 = {}
    for i in range(3):
        za, zb = 5 + 2 * i, 6 + 2 * i
        for c in range(5):
            for b in range(5):
                if Fn[i][c][b] == 0:
                    continue
                for perm in itertools.permutations(range(4)):
                    base = (c, b, za, zb)
                    index = tuple(base[p] for p in perm)
                    sign = sp.combinatorics.Permutation(list(perm)).signature()
                    G4[index] = sign * Fn[i][c][b]
    live = list(G4)
    GG = mp.matrix(n, n)
    for (M, p, q, r) in live:
        for (N, p2, q2, r2) in live:
            term = Gi[p, p2] * Gi[q, q2] * Gi[r, r2]
            if term != 0:
                GG[M, N] += G4[(M, p, q, r)] * G4[(N, p2, q2, r2)] * term
    G2 = sum(Gi[M, N] * GG[M, N] for M in range(n) for N in range(n))
    einstein = max(abs(ricci[M, N] - (GG[M, N] - G[M, N] * G2 / 12) / 12) for M in range(n) for N in range(n))
    # The 4-form's equation along (a, z_{2i-1}, z_{2i}): the T^6 metric is diagonal, so
    # sqrt(-g) G^{M a z z'} = sqrt(-g_5) prod_z g_zz g^zz g^z'z' F_i^{Ma}, F raised by the five-metric.
    fns = {}
    s5 = X[:5]
    g5 = g[:5, :5]
    lam = sp.lambdify([X[1], X[2]], g5.subs({k: v for k, v in at.items() if k not in (X[1], X[2])}), "mpmath")
    tor = [sp.lambdify([X[1], X[2]], g[5 + j, 5 + j].subs({k: v for k, v in at.items() if k not in (X[1], X[2])}),
                       "mpmath") for j in range(6)]
    Ff = [[[sp.lambdify([X[1], X[2]], F[i][c][b].subs({k: v for k, v in at.items() if k not in (X[1], X[2])}),
                        "mpmath") for b in range(5)] for c in range(5)] for i in range(3)]

    def density(i, a, rho, x):
        m5 = mp.matrix(lam(rho, x))
        inv = m5 ** -1
        root = mp.sqrt(-mp.det(m5))
        tz = [tor[j](rho, x) for j in range(6)]
        torus = 1
        for v in tz:
            torus *= v
        raise_z = 1 / (tz[2 * i] * tz[2 * i + 1])
        Fl = mp.matrix([[Ff[i][c][b](rho, x) for b in range(5)] for c in range(5)])
        Fup = inv * Fl * inv
        return [root * torus * raise_z * Fup[M, a] for M in range(5)]

    rho0, x0 = mp.mpf(str(sp.N(at[X[1]], DIGITS + 5))), mp.mpf(str(sp.N(at[X[2]], DIGITS + 5)))
    ratios = []
    form = 0
    for i in range(3):
        j, k = [p for p in range(3) if p != i]
        for a in range(5):
            div = (mp.diff(lambda r: density(i, a, r, x0)[1], rho0)
                   + mp.diff(lambda y: density(i, a, rho0, y)[2], x0))
            source = 0
            for b, c, d, e in itertools.permutations(range(5), 4):
                order = [a, b, c, d, e]
                if len(set(order)) < 5:
                    continue
                sgn = sp.combinatorics.Permutation(order).signature()
                source += sgn * Fn[j][b][c] * Fn[k][d][e]
            if abs(source) < mp.mpf("1e-20"):
                form = max(form, abs(div))
                continue
            ratios.append(div / source)
    return {"Einstein": einstein, "form where the source vanishes": form}, ratios


def check_chart(chart, system):
    """Each chart at points: its metric is the one its fields build, and with those fields it solves
    the equations of type IIB supergravity; with part of its 2-form reversed it does not."""
    if system == "two_charge":
        return check_two_charge(chart)
    raise ValueError(system)


# (M, a, mu_1, mu_5) and events (r, theta) of every check of the two-charge chart: M below a^2, as the
# solitons have it, two different charges, events off the axes and inside and outside the ergoregion.
TWO_CASES = [(sp.Rational(3, 4), sp.Rational(11, 10), sp.Rational(13, 10), sp.Rational(3, 5)),
             (sp.Rational(6, 5), sp.Rational(7, 5), sp.Rational(9, 10), sp.Rational(21, 10))]
TWO_EVENTS = [(sp.Rational(7, 10), sp.Rational(2, 5)), (sp.Rational(13, 10), sp.Rational(11, 10)),
              (sp.Rational(11, 5), sp.Rational(4, 5))]


def two_charge_fields(s, P, flip=1):
    """The metric of ten dimensions, the dilaton and the 3-form of Jejjala and coauthors' (2.1)-(2.5) at
    a_2 = 0 and delta_p = 0, their (3.8), in the chart's own symbols s = (x^0, y, r, theta, phi, psi),
    with mu_i = M sinh^2 delta_i; `flip` reverses the sign of the electric part of C_2 for the control."""
    import fuzzball as fz
    x0, y, r, th, ph, ps = s
    M, a, m1, m5 = P["M"], P["a"], P["mu_1"], P["mu_5"]
    f = r ** 2 + a ** 2 * sp.sin(th) ** 2
    H1, H5 = f + m1, f + m5
    h = sp.sqrt(H1 * H5)
    cc = sp.sqrt((M + m1) * (M + m5))   # M cosh(delta_1) cosh(delta_5)
    ss = sp.sqrt(m1 * m5)               # M sinh(delta_1) sinh(delta_5)
    z = list(sp.symbols("z_1:5", real=True))
    X = list(s) + z
    g = sp.zeros(10, 10)
    e0 = {0: 1, 5: -a * cc * sp.cos(th) ** 2 / (f - M)}
    e1 = {1: 1, 4: a * ss * sp.sin(th) ** 2 / f}
    for e, weight in ((e0, -(f - M) / h), (e1, f / h)):
        for i, ci in e.items():
            for j, cj in e.items():
                g[i, j] += weight * ci * cj
    g[2, 2] += h / (r ** 2 + a ** 2 - M)
    g[3, 3] += h
    g[4, 4] += h * r ** 2 * sp.sin(th) ** 2 / f
    g[5, 5] += h * (r ** 2 + a ** 2 - M) * sp.cos(th) ** 2 / (f - M)
    for i in range(6, 10):
        g[i, i] = sp.sqrt(H1 / H5)
    Q1, Q5 = sp.sqrt(m1 * (M + m1)), sp.sqrt(m5 * (M + m5))
    C = {(0, 1): -flip * Q1 / H1,
         (0, 4): flip * a * sp.sqrt((M + m1) * m5) * sp.sin(th) ** 2 / H1,
         (1, 5): a * sp.sqrt(m1 * (M + m5)) * sp.cos(th) ** 2 / H1,
         (4, 5): Q5 * (r ** 2 + m1) * sp.cos(th) ** 2 / H1}
    return g, X, sp.log(H1 / H5) / 2, fz._three_form(C, X), "RR"


def check_two_charge(chart):
    import fuzzball as fz
    name = f"{METRIC}/two_charge"
    mp.mp.dps = DIGITS
    s = list(chart.symbols)
    P = dict(chart.reader.parameters)
    for case in TWO_CASES:
        for r0, th0 in TWO_EVENTS:
            at = {s[2]: r0, s[3]: th0, P["M"]: case[0], P["a"]: case[1], P["mu_1"]: case[2], P["mu_5"]: case[3]}
            g10, X, Phi, F, coupling = two_charge_fields(s, P)
            for i in range(6):
                for j in range(i, 6):
                    gap = abs(fz._number(chart.geo.g[i, j] - g10[i, j], at))
                    if gap > TOLERANCE:
                        raise AssertionError(f"{name}: the metric misses slot {s[i]}{s[j]} by {gap} at {at}")
            for equation, value in fz.residuals(g10, X, Phi, F, at, coupling).items():
                if value > TOLERANCE:
                    raise AssertionError(f"{name}: the {equation} equation fails by {value} at {at}")
    case, (r0, th0) = TWO_CASES[0], TWO_EVENTS[0]
    at = {s[2]: r0, s[3]: th0, P["M"]: case[0], P["a"]: case[1], P["mu_1"]: case[2], P["mu_5"]: case[3]}
    if max(fz.residuals(*two_charge_fields(s, P, flip=-1)[:4], at, "RR").values()) < TOLERANCE:
        raise AssertionError(f"{name}: the control with the electric part of C_2 reversed solved the equations")

# (a, n, Q) and events (r_N, theta) of every check of Giusto, Mathur and Saxena's chart with equal charges
# of the D1-branes and D5-branes, with Q_p = n(n + 1)a^2, which their (4.20) asks of the coordinate r_N, and
# eta = Q^2/(Q^2 + 2 Q Q_p), their (4.15).
GMS_CASES = [(sp.Rational(9, 10), 1, sp.Rational(13, 10)), (sp.Rational(3, 5), 2, sp.Rational(21, 10))]
GMS_EVENTS = [(sp.Rational(7, 10), sp.Rational(2, 5)), (sp.Rational(13, 10), sp.Rational(11, 10)),
              (sp.Rational(11, 5), sp.Rational(4, 5))]


def gms_fields(s, P, flip=1):
    """The metric of ten dimensions, the dilaton and the 3-form of Giusto, Mathur and Saxena's (4.21)-(4.24)
    in the chart's own symbols s = (x^0, y, r_N, theta, phi, psi); `flip` reverses the sign of the part of
    C_2 along dt ^ dy for the control."""
    import fuzzball as fz
    x0, y, r, th, ph, ps = s
    a, n, Qp, eta = P["a"], P["n"], P["Q_p"], P["eta"]
    Q1 = Q5 = P["Q"]
    co, si = sp.cos(th) ** 2, sp.sin(th) ** 2
    f = r ** 2 - a ** 2 * eta * n * si + a ** 2 * eta * (n + 1) * co
    H1, H5 = 1 + Q1 / f, 1 + Q5 / f
    h = sp.sqrt(H1 * H5)
    q = sp.sqrt(Q1 * Q5)
    z = list(sp.symbols("z_1:5", real=True))
    X = list(s) + z
    g = sp.zeros(10, 10)

    def add(i, j, v):
        g[i, j] += v
        if i != j:
            g[j, i] += v
    add(0, 0, -1 / h + Qp / (h * f))
    add(1, 1, 1 / h + Qp / (h * f))
    add(0, 1, -Qp / (h * f))
    add(2, 2, h * f / (r ** 2 + a ** 2 * eta))
    add(3, 3, h * f)
    add(5, 5, h * (r ** 2 - n * a ** 2 * eta + (2 * n + 1) * a ** 2 * eta * Q1 * Q5 * co / (h ** 2 * f ** 2)) * co
        + a ** 2 * eta ** 2 * Qp * co ** 2 / (h * f))
    add(4, 4, h * (r ** 2 + (n + 1) * a ** 2 * eta - (2 * n + 1) * a ** 2 * eta * Q1 * Q5 * si / (h ** 2 * f ** 2)) * si
        + a ** 2 * eta ** 2 * Qp * si ** 2 / (h * f))
    add(4, 5, a ** 2 * eta ** 2 * Qp * si * co / (h * f))
    k = a * q / (h * f)
    add(0, 5, k * n * co)
    add(1, 5, -k * n * co - a * eta * q * co / (h * f))
    add(0, 4, -k * (n + 1) * si)
    add(1, 4, k * (n + 1) * si - a * eta * q * si / (h * f))
    for i in range(6, 10):
        g[i, i] = sp.sqrt(H1 / H5)
    w = a * q / (H1 * f)
    v = a * eta * Qp / (q * H1 * f)
    C = {(0, 5): -w * (n + 1) * co + v * Q1 * co, (1, 5): w * n * co + v * Q5 * co,
         (0, 4): w * n * si + v * Q1 * si, (1, 4): -w * (n + 1) * si + v * Q5 * si,
         (0, 1): -flip * Q1 / (H1 * f),
         (4, 5): Q5 * co * (r ** 2 + (n + 1) * a ** 2 * eta + Q1) / (H1 * f)}
    return g, X, sp.log(H1 / H5) / 2, fz._three_form(C, X), "RR"


def gms_at(s, P, case, event):
    a0, n0, Q0 = case
    Qp0 = n0 * (n0 + 1) * a0 ** 2
    return {s[2]: event[0], s[3]: event[1], P["a"]: a0, P["n"]: n0, P["Q"]: Q0, P["Q_p"]: Qp0,
            P["eta"]: Q0 / (Q0 + 2 * Qp0)}
