"""The fuzzball geometries of a circular profile, in the D1-D5 frame and in the frame of the fundamental
string, and the naive geometry of the D1 and D5 branes. fuzzball.md beside this file records each
chart's source and every drawing decision.

Every chart keeps factors of c explicit and is in the signature (-,+,+,+,+,+) of the six dimensions
(t, y, r, theta, phi, psi) left when the flat 4-torus is set aside, with y ~ y + 2 pi R along the circle
of radius R. Q_1 and Q_5 are the charges of the D1 and D5 branes as lengths squared and a, a length, is
the rotation parameter, the radius of the circular profile; f = r^2 + a^2 cos^2 theta, and the flat
space of four dimensions across the branes is written in the oblate coordinates

    dx.dx = f (dr^2/(r^2 + a^2) + d theta^2) + (r^2 + a^2) sin^2 theta d phi^2 + r^2 cos^2 theta d psi^2.

    d1d5_circle  Lunin and Mathur, Nucl. Phys. B 623, 342 (2002), hep-th/0109154, eqs. (2.10)-(2.11), the
                 metric of six dimensions of type IIB on the 4-torus,
                 ds^2 = (1/h)(-(c dt - A)^2 + (dy + B)^2) + h dx.dx, h = sqrt(f_1 f_5),
                 f_1 = 1 + Q_1/f, f_5 = 1 + Q_5/f, A = -a sqrt(Q_1 Q_5) sin^2 theta d phi/f,
                 B = -a sqrt(Q_1 Q_5) cos^2 theta d psi/f. The scalar of six dimensions,
                 e^{-2 Phi} sqrt(det g_T4) with g_T4 = sqrt(f_1/f_5), is constant, so the metric is the
                 Einstein metric and the string metric of six dimensions at once;
    fp_circle    Lunin and Mathur, Nucl. Phys. B 610, 49 (2001), hep-th/0105136, eq. (3.10) with their
                 alpha = beta = 1, the string metric of a fundamental string wound on the circle with a
                 circular wave on it, in the letters of the D1-D5 frame the dualities lead to: their 2A^2 is
                 Q_5, the charge of the winding, and their 2B^2 is Q_1, the charge of the momentum;
    naive_d1d5   Lunin and Mathur (2002), eq. (4.26), the D1-D5 chart at a = 0, with the round 3-sphere
                 d theta^2 + sin^2 theta d phi^2 + cos^2 theta d psi^2.

check_chart holds each chart, lifted to ten dimensions on the flat 4-torus, to the equations of type IIB
supergravity in the string frame at points, with every derivative of the metric taken exactly and the
curvature then summed in forty digits:

    D1-D5   R_MN + 2 nabla_M nabla_N Phi = (e^{2 Phi}/4)(F_MPQ F_N^PQ - g_MN F^2/6),
            R + 4 box Phi - 4 (d Phi)^2 = 0, nabla_M F^MNP = 0, with ds_10^2 = ds^2 + sqrt(f_1/f_5) dz.dz,
            e^{2 Phi} = f_1/f_5 and F = d((1/f_1)(c dt - A) ^ (dy + B)) + *_4 d f_5, the star that of dx.dx
            oriented by (r, theta, phi, psi), as in Lunin, Maldacena and Maoz, hep-th/0212210, eq. (A.2);
    FP      R_MN + 2 nabla_M nabla_N Phi - H_MPQ H_N^PQ/4 = 0, R + 4 box Phi - 4 (d Phi)^2 - H^2/12 = 0,
            nabla_M (e^{-2 Phi} H^MNP) = 0, with ds_10^2 = ds^2 + dz.dz, e^{2 Phi} = f/(f + Q_5),
            B_ty = -Q_5/(f + Q_5) and B_tphi = -B_yphi = a sqrt(Q_1 Q_5) sin^2 theta/(f + Q_5), the fields of
            Lunin and Mathur's eq. (3.10) in the same letters.
"""
import itertools

import mpmath as mp
import sympy as sp

METRIC = "fuzzball"
CHARTS = ("d1d5_circle", "fp_circle", "naive_d1d5")
NAMES = {"d1d5_circle": "Lunin-Mathur, Circular Profile",
         "fp_circle": "Fundamental String, Circular Profile",
         "naive_d1d5": "Naive D1-D5 Geometry"}

_DIMS = {"t": "T", "y": "L", "r": "L", "\\theta": "1", "\\phi": "1", "\\psi": "1", "a": "L", "Q_1": "L^2",
         "Q_5": "L^2", "f": "L^2", "h": "1"}
HELD = {}
RATES = {}

F_DEF = "f = r^2 + a^2\\cos^2\\theta"
H_DEF = "h = \\sqrt{\\left(1 + \\dfrac{Q_1}{f}\\right)\\left(1 + \\dfrac{Q_5}{f}\\right)}"
H_NAIVE = "h = \\sqrt{\\left(1 + \\dfrac{Q_1}{r^2}\\right)\\left(1 + \\dfrac{Q_5}{r^2}\\right)}"
FLAT = ("f\\left(\\dfrac{dr^2}{r^2 + a^2} + d\\theta^2\\right) + \\left(r^2 + a^2\\right)\\sin^2\\theta\\,d\\phi^2"
        " + r^2\\cos^2\\theta\\,d\\psi^2")
K = "2a\\sqrt{Q_1 Q_5}"


def _d1d5(c):
    ct, c2 = ("c\\,dt", "c^2") if c else ("dt", "")
    return ("ds^2 = -\\dfrac{1}{h}\\left(" + c2 + "dt^2 - dy^2\\right) + hf\\left(d\\theta^2"
            " + \\dfrac{dr^2}{r^2 + a^2}\\right) - \\dfrac{" + K + "}{hf}\\left(\\cos^2\\theta\\,dy\\,d\\psi"
            " + \\sin^2\\theta\\," + ct + "\\,d\\phi\\right) + h\\left(r^2 + \\dfrac{a^2Q_1 Q_5\\cos^2\\theta}{h^2f^2}"
            "\\right)\\cos^2\\theta\\,d\\psi^2 + h\\left(r^2 + a^2 - \\dfrac{a^2Q_1 Q_5\\sin^2\\theta}{h^2f^2}\\right)"
            "\\sin^2\\theta\\,d\\phi^2")


def _fp(c):
    ct, c2 = ("c\\,dt", "c^2") if c else ("dt", "")
    return ("ds^2 = -\\dfrac{f}{f + Q_5}\\left(" + c2 + "dt^2 - dy^2\\right) + \\dfrac{Q_1}{f + Q_5}\\left("
            + ct + " - dy\\right)^2 - \\dfrac{" + K + "\\sin^2\\theta}{f + Q_5}\\left(" + ct + "\\,d\\phi"
            " - dy\\,d\\phi\\right) + " + FLAT)


def _naive(c):
    c2 = "c^2" if c else ""
    return ("ds^2 = -\\dfrac{1}{h}\\left(" + c2 + "dt^2 - dy^2\\right) + h\\left(dr^2 + r^2\\left(d\\theta^2"
            " + \\sin^2\\theta\\,d\\phi^2 + \\cos^2\\theta\\,d\\psi^2\\right)\\right)")


REALS = " \\in (-\\infty, \\infty)"
TURN = " \\in [0, 2\\pi)"
CIRCLE = "y \\in [0, 2\\pi R)"
COORDS = ["t", "y", "r", "\\theta", "\\phi", "\\psi"]
SYSTEMS = {
    "d1d5_circle": {"parameters": ["a", "Q_1", "Q_5", F_DEF, H_DEF], "line": _d1d5,
                    "domains": ["t" + REALS, CIRCLE, "r \\in [0, \\infty)", "\\theta \\in [0, \\pi/2]",
                                "\\phi" + TURN, "\\psi" + TURN,
                                "r = 0,\\; \\theta = \\pi/2 \\;\\text{(the circle of the profile, smooth for }"
                                " a = \\sqrt{Q_1 Q_5}/R\\text{)}"]},
    "fp_circle": {"parameters": ["a", "Q_1", "Q_5", F_DEF], "line": _fp,
                  "domains": ["t" + REALS, CIRCLE, "r \\in [0, \\infty)", "\\theta \\in [0, \\pi/2]",
                              "\\phi" + TURN, "\\psi" + TURN,
                              "r = 0,\\; \\theta = \\pi/2 \\;\\text{(the string, a singular source)}"]},
    "naive_d1d5": {"parameters": ["Q_1", "Q_5", H_NAIVE], "line": _naive,
                   "domains": ["t" + REALS, CIRCLE, "r \\in (0, \\infty)", "\\theta \\in [0, \\pi/2]",
                               "\\phi" + TURN, "\\psi" + TURN,
                               "r = 0 \\;\\text{(a horizon of zero area)}"]},
}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS + [p.split(" = ")[0] for p in SYSTEMS[s]["parameters"]]}
              for s in CHARTS}


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    """One chart: its line element, the same in the chart x^0 = ct, the printer's order of names, and
    the check of the chart at points."""
    import verify_metrics as vm
    chart = SYSTEMS[system]
    probe = vm.Reader(COORDS, chart["parameters"], ())
    r = probe.symbol["r"]
    P = probe.parameters
    names = [P[n] for n in ("a", "Q_1", "Q_5") if n in P]
    return {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": COORDS, "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": chart["line"](True)},
        "chart_line_element": chart["line"](False),
        "printer": {"lead": [r] + names, "factors": names + [r], "flip": False},
        "check": lambda built: check_chart(built, system),
    }


# -- the check ------------------------------------------------------------------------------------

DIGITS = 40
TOLERANCE = mp.mpf("1e-30")
# Parameters (a, Q_1, Q_5) and events (r, theta) of every check: one rotation parameter below the
# smooth value sqrt(Q_1 Q_5)/R for any R, a second with Q_1 above Q_5, and events off the axes.
CASES = [(sp.Rational(4, 5), sp.Rational(13, 10), sp.Rational(9, 4)),
         (sp.Rational(3, 2), sp.Rational(17, 5), sp.Rational(7, 10))]
EVENTS = [(sp.Rational(7, 5), sp.Rational(3, 5)), (sp.Rational(1, 3), sp.Rational(6, 5)),
          (sp.Rational(5, 2), sp.Rational(1, 4))]


def _number(value, at):
    return mp.mpf(str(sp.N(sp.sympify(value).subs(at), DIGITS + 5)))


def _curvature(g, X, moving, at):
    """The metric, its inverse, the Christoffel symbols and the Ricci tensor of g at one event, for a
    metric depending only on the coordinates `moving`: the derivatives of g are taken exactly and the
    sums done in forty digits."""
    n = len(X)
    where = {X.index(v): v for v in moving}
    G = mp.matrix([[_number(g[i, j], at) for j in range(n)] for i in range(n)])
    dG = {e: [[_number(sp.diff(g[i, j], v), at) for j in range(n)] for i in range(n)] for e, v in where.items()}
    ddG = {(e, k): [[_number(sp.diff(g[i, j], v, w), at) for j in range(n)] for i in range(n)]
           for e, v in where.items() for k, w in where.items()}
    Gi = G ** -1

    def dg(e, i, j):
        return dG[e][i][j] if e in where else 0

    def dginv(e, i, j):
        if e not in where:
            return 0
        return -sum(Gi[i, p] * dG[e][p][q] * Gi[q, j] for p in range(n) for q in range(n) if dG[e][p][q] != 0)

    low = [[[(dg(b, d, c) + dg(c, d, b) - dg(d, b, c)) / 2 for c in range(n)] for b in range(n)] for d in range(n)]
    gamma = [[[sum(Gi[i, d] * low[d][b][c] for d in range(n)) for c in range(n)] for b in range(n)] for i in range(n)]

    def ddg(e, b, i, j):
        return ddG[(e, b)][i][j] if b in where else 0

    def dgamma(e, i, b, c):
        if e not in where:
            return 0
        return sum(dginv(e, i, d) * low[d][b][c]
                   + Gi[i, d] * (ddg(e, b, d, c) + ddg(e, c, d, b) - ddg(e, d, b, c)) / 2 for d in range(n))

    ricci = mp.matrix(n, n)
    for b in range(n):
        for c in range(b, n):
            value = 0
            for i in range(n):
                value += dgamma(i, i, b, c) - dgamma(c, i, b, i)
                for e in range(n):
                    value += gamma[i][i][e] * gamma[e][b][c] - gamma[i][c][e] * gamma[e][b][i]
            ricci[b, c] = ricci[c, b] = value
    return G, Gi, gamma, ricci, where


def _three_form(potential, X):
    """dC of a 2-form given by its components C_ij, i < j, as the components F_ijk, i < j < k."""
    def C(i, j):
        if i == j:
            return 0
        return potential.get((i, j), 0) if i < j else -potential.get((j, i), 0)
    return {(i, j, k): sp.diff(C(j, k), X[i]) - sp.diff(C(i, k), X[j]) + sp.diff(C(i, j), X[k])
            for i, j, k in itertools.combinations(range(len(X)), 3)}


def _antisymmetric(F):
    whole = {}
    for (i, j, k), value in F.items():
        for p in itertools.permutations(range(3)):
            index = tuple((i, j, k)[m] for m in p)
            sign = sp.combinatorics.Permutation(list(p)).signature()
            whole[index] = (sign, value)
    return whole


def residuals(g, X, Phi, F, at, coupling):
    """The largest residual of the Einstein, dilaton and form equations at one event. `coupling` is
    "RR" for the 3-form of the Ramond-Ramond sector and "NS" for the 3-form of the Neveu-Schwarz
    sector, both in the string frame."""
    n = len(X)
    G, Gi, gamma, ricci, where = _curvature(g, X, [X[2], X[3]], at)
    d1 = [_number(sp.diff(Phi, v), at) for v in X]
    hess = mp.matrix(n, n)
    for i in where:
        for j in where:
            hess[i, j] = _number(sp.diff(Phi, X[i], X[j]), at)
    for i in range(n):
        for j in range(n):
            hess[i, j] -= sum(gamma[k][i][j] * d1[k] for k in range(n))
    whole = _antisymmetric(F)
    Fn = {index: sign * _number(value, at) for index, (sign, value) in whole.items()}
    live = [index for index, value in Fn.items() if value != 0]
    FF = mp.matrix(n, n)
    for (m, p, q) in live:
        for (k, p2, q2) in live:
            FF[m, k] += Fn[(m, p, q)] * Fn[(k, p2, q2)] * Gi[p, p2] * Gi[q, q2]
    F2 = sum(Gi[m, k] * FF[m, k] for m in range(n) for k in range(n))
    scalar = sum(Gi[i, j] * ricci[i, j] for i in range(n) for j in range(n))
    box = sum(Gi[i, j] * hess[i, j] for i in range(n) for j in range(n))
    gradient = sum(Gi[i, j] * d1[i] * d1[j] for i in range(n) for j in range(n))
    if coupling == "RR":
        e2 = _number(sp.exp(2 * Phi), at)
        einstein = max(abs(ricci[i, j] + 2 * hess[i, j] - e2 / 4 * (FF[i, j] - G[i, j] * F2 / 6))
                       for i in range(n) for j in range(n))
        dilaton = abs(scalar + 4 * box - 4 * gradient)
    else:
        einstein = max(abs(ricci[i, j] + 2 * hess[i, j] - FF[i, j] / 4) for i in range(n) for j in range(n))
        dilaton = abs(scalar + 4 * box - 4 * gradient - F2 / 12)
    rates = {}
    for index, (sign, value) in whole.items():
        for e in where:
            rates[(e,) + index] = sign * _number(sp.diff(value, X[e]), at)

    def covariant(m, i, b, c):
        value = rates.get((m, i, b, c), 0)
        for l in range(n):
            value -= (gamma[l][m][i] * Fn.get((l, b, c), 0) + gamma[l][m][b] * Fn.get((i, l, c), 0)
                      + gamma[l][m][c] * Fn.get((i, b, l), 0))
        return value

    form = 0
    for b in range(n):
        for c in range(b + 1, n):
            value = sum(Gi[m, i] * (covariant(m, i, b, c) - (2 * d1[m] * Fn.get((i, b, c), 0) if coupling == "NS"
                                                              else 0))
                        for m in range(n) for i in range(n) if Gi[m, i] != 0)
            form = max(form, abs(value))
    return {"Einstein": einstein, "dilaton": dilaton, "form": form}


def fields(system, s, P):
    """The metric of ten dimensions, the dilaton and the 3-form of a chart, in the chart x^0 = ct, from
    the chart's own symbols s = (t, y, r, theta, phi, psi) and parameters P."""
    t, y, r, th, ph, ps = s
    Q1, Q5 = P["Q_1"], P["Q_5"]
    a = P.get("a", 0)
    f = r ** 2 + a ** 2 * sp.cos(th) ** 2
    z = list(sp.symbols("z_1:5", real=True))
    X = list(s) + z
    if system == "fp_circle":
        k = a * sp.sqrt(Q1 * Q5)
        g = sp.zeros(10, 10)
        g[0, 0], g[1, 1], g[0, 1] = (Q1 - f) / (f + Q5), (f + Q1) / (f + Q5), -Q1 / (f + Q5)
        g[0, 4] = -k * sp.sin(th) ** 2 / (f + Q5)
        g[1, 4] = k * sp.sin(th) ** 2 / (f + Q5)
        g[2, 2], g[3, 3] = f / (r ** 2 + a ** 2), f
        g[4, 4], g[5, 5] = (r ** 2 + a ** 2) * sp.sin(th) ** 2, r ** 2 * sp.cos(th) ** 2
        for i in range(6, 10):
            g[i, i] = 1
        g = sp.Matrix(10, 10, lambda i, j: g[min(i, j), max(i, j)])
        B = {(0, 1): -Q5 / (f + Q5), (0, 4): k * sp.sin(th) ** 2 / (f + Q5), (1, 4): -k * sp.sin(th) ** 2 / (f + Q5)}
        return g, X, sp.log(f / (f + Q5)) / 2, _three_form(B, X), "NS"
    f1, f5 = 1 + Q1 / f, 1 + Q5 / f
    h = sp.sqrt(f1 * f5)
    k = a * sp.sqrt(Q1 * Q5)
    e0 = {0: 1, 4: k * sp.sin(th) ** 2 / f}
    e1 = {1: 1, 5: -k * sp.cos(th) ** 2 / f}
    g = sp.zeros(10, 10)
    for e, sign in ((e0, -1), (e1, 1)):
        for i, ci in e.items():
            for j, cj in e.items():
                g[i, j] += sign * ci * cj / h
    g[2, 2] += h * f / (r ** 2 + a ** 2)
    g[3, 3] += h * f
    g[4, 4] += h * (r ** 2 + a ** 2) * sp.sin(th) ** 2
    g[5, 5] += h * r ** 2 * sp.cos(th) ** 2
    for i in range(6, 10):
        g[i, i] = sp.sqrt(f1 / f5)
    C = {}
    for i, ci in e0.items():
        for j, cj in e1.items():
            value = ci * cj / f1
            if i < j:
                C[(i, j)] = C.get((i, j), 0) + value
            else:
                C[(j, i)] = C.get((j, i), 0) - value
    F = _three_form(C, X)
    star = r * sp.sin(th) * sp.cos(th)
    F[(3, 4, 5)] += sp.diff(f5, r) * (r ** 2 + a ** 2) * star
    F[(2, 4, 5)] -= sp.diff(f5, th) * star
    return g, X, sp.log(f1 / f5) / 2, F, "RR"


def check_chart(chart, system):
    """Each chart at points: its metric is the one `fields` builds, and with the fields there it solves
    the equations of type IIB supergravity in the string frame."""
    name = f"{METRIC}/{system}"
    mp.mp.dps = DIGITS
    s = list(chart.symbols)
    P = dict(chart.reader.parameters)
    P = {key: value for key, value in P.items() if key in ("a", "Q_1", "Q_5")}
    g10, X, Phi, F, coupling = fields(system, s, P)
    for case in CASES:
        for r0, th0 in EVENTS:
            at = {s[2]: r0, s[3]: th0, P["Q_1"]: case[1], P["Q_5"]: case[2]}
            if "a" in P:
                at[P["a"]] = case[0]
            for i in range(6):
                for j in range(i, 6):
                    gap = abs(_number(chart.geo.g[i, j] - g10[i, j], at))
                    if gap > TOLERANCE:
                        raise AssertionError(f"{name}: the metric misses slot {s[i]}{s[j]} by {gap} at {at}")
            for equation, value in residuals(g10, X, Phi, F, at, coupling).items():
                if value > TOLERANCE:
                    raise AssertionError(f"{name}: the {equation} equation fails by {value} at {at}")
