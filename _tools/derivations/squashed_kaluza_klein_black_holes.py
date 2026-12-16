"""The charts of the squashed Kaluza-Klein black holes, the charged static black holes of five-dimensional
Einstein-Maxwell theory of Ishihara and Matsuno, Prog. Theor. Phys. 116, 417 (2006), hep-th/0510094, and the
extremal multi-black holes of Ishihara, Kimura, Matsuno and Tomizawa, Class. Quantum Grav. 23, 6919 (2006),
hep-th/0605030. squashed_kaluza_klein_black_holes.md beside this file records each chart's source, every choice
of letters and every drawing decision.

Every chart keeps factors of c explicit, with its time having dimensions of time, and is printed in the chart
x^0 = ct or x^0 = cT. Each solves G_ab = 2(F_ac F_b^c - g_ab F^2/4) and nabla_a F^ab = 0, both papers' (1)-(2),
with F = dA:

    squashed    Ishihara and Matsuno's (3)-(5), (t, r, theta, phi, psi), A = (sqrt 3/2)(r_+ r_-/r^2) c dt;
    asymptotic  their (10)-(14), (T, rho, theta, phi, psi), rho = rho_0 r^2/(r_inf^2 - r^2) and T = 2 rho_0 t/r_inf,
                A = (sqrt 3/2)(sqrt(rho_+ rho_-)/rho) c dT, their potential less a constant;
    taub_nut    Ishihara, Kimura, Matsuno and Tomizawa's (4)-(10), the extremal hole on the Taub-NUT space,
                (T, R, theta, phi, zeta), A = (sqrt 3/2) H^-1 c dT, with zeta ~ zeta + 2 pi r_inf and N = n r_inf/2.

Their two holes on the Gibbons-Hawking space of two centres, their (21)-(24), did not print within an hour of
processor time and are no chart of the page; squashed_kaluza_klein_black_holes.md, Step 5, records the run.

Ishihara and Matsuno's own harmonic form of the extremal hole, their (25)-(27), is the taub_nut chart at n = 1:
the asymptotic chart at rho_- = rho_+ with R = rho - rho_+, M = rho_+ and N = rho_0 + rho_+ is the taub_nut chart,
which check_taub_nut holds at points. Their radius R^2 = rho^2 K^2 and the functions V, K and W of their (13)
are written out in the asymptotic chart, since R is the radius of the extremal hole's chart, V its Gibbons-Hawking
function and K the Kretschmann scalar.

The Chern-Simons term of minimal supergravity leaves every chart a solution: in each, F = dA holds dT or dt in
every component, so F ^ F = 0, which check_chart confirms at points.
"""
import itertools

import mpmath as mp
import sympy as sp

METRIC = "squashed_kaluza_klein_black_holes"
CHARTS = ("squashed", "asymptotic", "taub_nut")
NAMES = {"squashed": "Squashed Spheres",
         "asymptotic": "Asymptotic Radius",
         "taub_nut": "Extremal Hole on Taub-NUT"}

REALS = " \\in (-\\infty, \\infty)"
SIGMA = "\\left(d\\psi + \\cos\\theta\\,d\\phi\\right)"
SPHERE = "\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"
EULER = ["\\theta \\in [0, \\pi)", "\\phi \\in [0, 2\\pi)", "\\psi \\in [0, 4\\pi)"]
POLAR = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)", "\\zeta \\in [0, 2\\pi r_\\infty)"]

F_DEF = "f = \\dfrac{\\left(r^2 - r_+^2\\right)\\left(r^2 - r_-^2\\right)}{r^4}"
K_DEF = ("k = \\dfrac{\\left(r_\\infty^2 - r_+^2\\right)\\left(r_\\infty^2 - r_-^2\\right)}"
         "{\\left(r_\\infty^2 - r^2\\right)^2}")
H_ONE = "H = 1 + \\dfrac{M}{R}"
V_ONE = "V = \\dfrac{R}{R + N}"


def _squashed(c):
    ct = "c^2dt^2" if c else "dt^2"
    return ("ds^2 = -f\\," + ct + " + \\dfrac{k^2}{f}dr^2 + \\dfrac{r^2}{4}\\left(k" + SPHERE + " + " + SIGMA
            + "^2\\right)")


def _asymptotic(c):
    cT = "c^2dT^2" if c else "dT^2"
    return ("ds^2 = -\\dfrac{\\left(\\rho - \\rho_+\\right)\\left(\\rho - \\rho_-\\right)}{\\rho^2}" + cT
            + " + \\dfrac{\\rho\\left(\\rho + \\rho_0\\right)}{\\left(\\rho - \\rho_+\\right)\\left(\\rho - \\rho_-\\right)}d\\rho^2"
            " + \\rho\\left(\\rho + \\rho_0\\right)" + SPHERE
            + " + \\dfrac{\\left(\\rho_0 + \\rho_+\\right)\\left(\\rho_0 + \\rho_-\\right)\\rho}{\\rho + \\rho_0}" + SIGMA + "^2")


def _taub_nut(c):
    cT = "c^2dT^2" if c else "dT^2"
    return ("ds^2 = -\\dfrac{" + cT + "}{H^2} + H\\left(\\dfrac{dR^2 + R^2" + SPHERE + "}{V}"
            " + V\\left(d\\zeta + N\\cos\\theta\\,d\\phi\\right)^2\\right)")


SYSTEMS = {
    "squashed": {"coords": ["t", "r", "\\theta", "\\phi", "\\psi"],
                 "parameters": ["r_+", "r_-", "r_\\infty", F_DEF, K_DEF], "line": _squashed,
                 "domains": ["t" + REALS, "r \\in (0, r_\\infty)", *EULER,
                             "r = r_+ \\;\\text{(the outer horizon)}", "r = r_- \\;\\text{(the inner horizon)}"]},
    "asymptotic": {"coords": ["T", "\\rho", "\\theta", "\\phi", "\\psi"],
                   "parameters": ["\\rho_0", "\\rho_+", "\\rho_-"], "line": _asymptotic,
                   "domains": ["T" + REALS, "\\rho \\in (0, \\infty)", *EULER,
                               "\\rho = \\rho_+ \\;\\text{(the outer horizon)}",
                               "\\rho = \\rho_- \\;\\text{(the inner horizon)}"]},
    "taub_nut": {"coords": ["T", "R", "\\theta", "\\phi", "\\zeta"],
                 "parameters": ["M", "N", H_ONE, V_ONE], "line": _taub_nut,
                 "domains": ["T" + REALS, "R \\in (0, \\infty)", *POLAR,
                             "R = 0 \\;\\text{(the degenerate horizon)}"]},
}

_ANGLES = {"\\theta": "1", "\\phi": "1", "\\psi": "1"}
DIMENSIONS = {
    (METRIC, "squashed"): {"t": "T", "r": "L", **_ANGLES, "r_+": "L", "r_-": "L", "r_\\infty": "L", "f": "1", "k": "1"},
    (METRIC, "asymptotic"): {"T": "T", "\\rho": "L", **_ANGLES, "\\rho_0": "L", "\\rho_+": "L", "\\rho_-": "L"},
    (METRIC, "taub_nut"): {"T": "T", "R": "L", "\\theta": "1", "\\phi": "1", "\\zeta": "L", "M": "L", "N": "L",
                           "H": "1", "V": "1"},
}
HELD = {}
RATES = {}
BUDGETS = {}
# The reader reads these spellings whole: r_\infty as r_infty, and \rho_+ and \rho_- as rho_plus and rho_minus.
READ_WHOLE = {"r_\\infty", "\\rho_+", "\\rho_-"}

PRINT = None


def register(module):
    global PRINT
    PRINT = module
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    """One chart: its line element, the same in the chart x^0 = ct or x^0 = cT, the printer's order of names,
    and the check of the chart at points."""
    import verify_metrics as vm
    chart = SYSTEMS[system]
    probe = vm.Reader(chart["coords"], chart["parameters"], ())
    P = probe.parameters
    radius = probe.symbol[chart["coords"][1]]
    names = ("r_+", "r_-", "r_infty", "rho_0", "rho_+", "rho_-", "M", "N")
    lead = [radius] + [P[n] for n in names if n in P]
    return {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": chart["line"](True)},
        "chart_line_element": chart["line"](False),
        "printer": {"lead": lead, "factors": list(reversed(lead)), "flip": False},
        "check": lambda built: check_chart(built, system),
    }


# -- the metrics and potentials, built from the sources' equations rather than read from the line elements ----

def metric(system, X, P):
    """The metric of the chart in its own coordinates X = (x^0, x^1, theta, phi, psi or zeta), x^0 = ct or cT,
    and the potential A = A_a dx^a, from the sources' equations; P maps the plain names to values or symbols."""
    x0, x, th, ph, ps = X
    g = sp.zeros(5, 5)
    if system == "squashed":
        rp, rm, ri = P["r_+"], P["r_-"], P["r_infty"]
        f = (x ** 2 - rp ** 2) * (x ** 2 - rm ** 2) / x ** 4
        k = (ri ** 2 - rp ** 2) * (ri ** 2 - rm ** 2) / (ri ** 2 - x ** 2) ** 2
        g[0, 0], g[1, 1] = -f, k ** 2 / f
        base, fibre, twist = x ** 2 * k / 4, x ** 2 / 4, sp.cos(th)
        A = [sp.sqrt(3) / 2 * rp * rm / x ** 2, 0, 0, 0, 0]
    elif system == "asymptotic":
        r0, rp, rm = P["rho_0"], P["rho_+"], P["rho_-"]
        V = (x - rp) * (x - rm) / x ** 2
        K2 = (x + r0) / x
        g[0, 0], g[1, 1] = -V, K2 / V
        base, fibre, twist = x ** 2 * K2, (r0 + rp) * (r0 + rm) / K2, sp.cos(th)
        A = [sp.sqrt(3) / 2 * sp.sqrt(rp * rm) / x, 0, 0, 0, 0]
    else:
        H = 1 + P["M"] / x
        Vinv = 1 + P["N"] / x
        omega = P["N"] * sp.cos(th)
        g[0, 0], g[1, 1] = -1 / H ** 2, H * Vinv
        base, fibre, twist = H * Vinv * x ** 2, H / Vinv, omega
        A = [sp.sqrt(3) / 2 / H, 0, 0, 0, 0]
    g[2, 2] = base
    g[3, 3] = base * sp.sin(th) ** 2 + fibre * twist ** 2
    g[4, 4] = fibre
    g[3, 4] = g[4, 3] = fibre * twist
    return g, A


# -- the field equations at a point ---------------------------------------------------------------------------

DIGITS = 40
TOLERANCE = mp.mpf("1e-25")
CONTROL = mp.mpf("1e-12")


def residuals(g, A, X, at):
    """At one event, in DIGITS digits and with no symbolic simplification: the largest component of
    R_ab - 2 F_ac F_b^c + (1/3) g_ab F^2 over the largest Ricci component, which is the trace-reversed
    Einstein-Maxwell equation of five dimensions, the largest component of nabla_a F^ab, and the largest
    component of eps^{abcde} F_bc F_de, the source a Chern-Simons term would add."""
    mp.mp.dps = DIGITS
    n = len(X)

    def ev(e):
        e = sp.sympify(e)
        return mp.mpf(0) if e == 0 else mp.mpf(str(sp.N(e.subs(at), DIGITS + 10)))

    G0 = mp.matrix(n, n)
    dG = [[[mp.mpf(0)] * n for _ in range(n)] for _ in range(n)]
    ddG = {}
    for a in range(n):
        for b in range(n):
            G0[a, b] = ev(g[a, b])
            for c in range(n):
                dG[c][a][b] = ev(sp.diff(g[a, b], X[c]))
                for d in range(c, n):
                    ddG[(c, d, a, b)] = ddG[(d, c, a, b)] = ev(sp.diff(g[a, b], X[c], X[d]))
    gi = G0 ** -1
    R = range(n)
    dgi = [[[sum(-gi[a, e] * dG[c][e][f] * gi[f, b] for e in R for f in R) for b in R] for a in R] for c in R]
    Gl = [[[(dG[c][a][b] + dG[b][a][c] - dG[a][b][c]) / 2 for c in R] for b in R] for a in R]
    dGl = [[[[(ddG[(d, c, a, b)] + ddG[(d, b, a, c)] - ddG[(d, a, b, c)]) / 2 for c in R] for b in R] for a in R]
           for d in R]
    Gu = [[[sum(gi[a, e] * Gl[e][b][c] for e in R) for c in R] for b in R] for a in R]
    dGu = [[[[sum(dgi[d][a][e] * Gl[e][b][c] + gi[a, e] * dGl[d][e][b][c] for e in R) for c in R] for b in R]
            for a in R] for d in R]
    ricci = mp.matrix(n, n)
    for b in R:
        for d in R:
            ricci[b, d] = sum(dGu[c][c][b][d] - dGu[d][c][b][c]
                              + sum(Gu[c][c][e] * Gu[e][b][d] - Gu[c][d][e] * Gu[e][b][c] for e in R) for c in R)
    dA = [[ev(sp.diff(A[b], X[a])) for b in R] for a in R]
    ddA = [[[ev(sp.diff(A[c], X[a], X[b])) for c in R] for b in R] for a in R]
    F = mp.matrix(n, n)
    for a in R:
        for b in R:
            F[a, b] = dA[a][b] - dA[b][a]
    Fu = gi * F * gi
    F2 = sum(F[a, b] * Fu[a, b] for a in R for b in R)
    scale = max(1, max(abs(ricci[a, b]) for a in R for b in R))
    einstein = max(abs(ricci[a, b] - 2 * sum(F[a, l] * F[b, m] * gi[l, m] for l in R for m in R) + G0[a, b] * F2 / 3)
                   for a in R for b in R) / scale
    dF = [[[ddA[c][a][b] - ddA[c][b][a] for b in R] for a in R] for c in R]
    maxwell = []
    for x in R:
        total = 0
        for m in R:
            total += sum(dgi[m][m][a] * F[a, b] * gi[b, x] + gi[m, a] * dF[m][a][b] * gi[b, x]
                         + gi[m, a] * F[a, b] * dgi[m][b][x] for a in R for b in R)
            total += sum(Gu[c][c][m] for c in R) * Fu[m, x]
        maxwell.append(abs(total))
    source = []
    for x in R:
        others = [i for i in R if i != x]
        total = 0
        for perm in itertools.permutations(others):
            order = [x, *perm]
            sign = (-1) ** sum(1 for a in R for b in range(a + 1, n) if order[a] > order[b])
            total += sign * F[perm[0], perm[1]] * F[perm[2], perm[3]]
        source.append(abs(total))
    return einstein, max(maxwell), max(source)


# Parameters and events of every check. The squashed chart: a hole with r_- < r_+ < r_inf at two sets, events
# outside the outer horizon, between the horizons and inside the inner one. The asymptotic chart: two sets of
# (rho_0, rho_+, rho_-), events in each region. The extremal hole: n = 1 with M < N, which is Ishihara and
# Matsuno's hole, and n = 2 with M > N. Angles off the axes.
CASES = {
    "squashed": [{"r_+": sp.Integer(1), "r_-": sp.Rational(1, 2), "r_infty": sp.Integer(3)},
                 {"r_+": sp.Rational(6, 5), "r_-": sp.Rational(9, 10), "r_infty": sp.Integer(4)}],
    "asymptotic": [{"rho_0": sp.Rational(1, 2), "rho_+": sp.Integer(2), "rho_-": sp.Integer(1)},
                   {"rho_0": sp.Rational(3, 10), "rho_+": sp.Rational(7, 5), "rho_-": sp.Rational(1, 5)}],
    "taub_nut": [{"M": sp.Rational(1, 2), "N": sp.Integer(1)}, {"M": sp.Rational(3, 2), "N": sp.Integer(1)}],
}
RADII = {"squashed": [sp.Rational(3, 4), sp.Rational(17, 10), sp.Rational(5, 2)],
         "asymptotic": [sp.Rational(1, 10), sp.Rational(3, 2), sp.Integer(7)],
         "taub_nut": [sp.Rational(1, 3), sp.Integer(2), sp.Integer(5)]}
ANGLES = [sp.Rational(7, 10), sp.Rational(23, 10)]


def events(system):
    for case in CASES[system]:
        for x in RADII[system]:
            for th in ANGLES:
                yield case, x, th


def check_chart(chart, system):
    """Each chart at points: the metric of its line element is the one its source's equations build; with
    the source's potential it solves the Einstein-Maxwell equations of five dimensions, and a Chern-Simons
    term adds nothing; with the potential's coefficient sqrt(3)/2 replaced by 1 it does not; and it is the
    chart it is related to pulled back."""
    name = f"{METRIC}/{system}"
    s = list(chart.symbols)
    P = dict(chart.reader.parameters)
    g_printed = chart.geo.g
    own = {k: v for k, v in P.items() if isinstance(v, sp.Symbol)}
    g, A = metric(system, s, own)
    failures = 0
    for case, x, th in events(system):
        at = {own[k]: v for k, v in case.items()}
        at.update({s[0]: sp.Rational(1, 3), s[1]: x, s[2]: th, s[3]: sp.Rational(2, 5), s[4]: sp.Rational(6, 5)})
        mp.mp.dps = DIGITS
        for a in range(5):
            for b in range(a, 5):
                off = sp.N((g_printed[a, b] - g[a, b]).subs(at), DIGITS)
                if abs(complex(off)) > 1e-30:
                    raise AssertionError(f"{name}: the line element misses slot {a}{b} at {at}, off by {off}")
        einstein, maxwell, source = residuals(g, A, s, at)
        if einstein > TOLERANCE or maxwell > TOLERANCE or source > TOLERANCE:
            raise AssertionError(f"{name}: the Einstein-Maxwell equations fail at {at}: "
                                 f"{einstein}, {maxwell}, {source}")
        # The control: the potential's coefficient sqrt(3)/2 replaced by 1 leaves a third of the Maxwell
        # stress unbalanced, far above the 40 digits of the check even where the field is weak.
        control, _, _ = residuals(g, [2 / sp.sqrt(3) * A[0], 0, 0, 0, 0], s, at)
        if control < CONTROL:
            failures += 1
    if failures:
        raise AssertionError(f"{name}: the control with the potential's coefficient 1 passed at {failures} events")
    if system in ("asymptotic", "taub_nut"):
        check_pullback(system, s, own)


def check_pullback(system, s, own):
    """The asymptotic chart is the squashed one pulled back along Ishihara and Matsuno's (10)-(11), with
    r_inf = 2 sqrt((rho_0 + rho_+)(rho_0 + rho_-)), r_pm^2 = r_inf^2 rho_pm/(rho_0 + rho_pm),
    r = r_inf sqrt(rho/(rho + rho_0)) and t = r_inf T/(2 rho_0); the extremal hole at M < N is the asymptotic
    chart at rho_- = rho_+ = M, rho_0 = N - M, with rho = R + M and zeta = N psi. Each holds at the events of its chart in DIGITS digits."""
    name = f"{METRIC}/{system}"
    T, x, th, ph, ps = s
    if system == "asymptotic":
        y = sp.symbols("y_0:5", real=True)
        for case in CASES[system]:
            r0, rp, rm = case["rho_0"], case["rho_+"], case["rho_-"]
            ri = 2 * sp.sqrt((r0 + rp) * (r0 + rm))
            source = {"r_+": ri * sp.sqrt(rp / (r0 + rp)), "r_-": ri * sp.sqrt(rm / (r0 + rm)), "r_infty": ri}
            g_from, _ = metric("squashed", y, source)
            image = [ri * T / (2 * r0), ri * sp.sqrt(x / (x + r0)), th, ph, ps]
            _compare(name, g_from, y, image, s, metric(system, s, case)[0], system)
    elif system == "taub_nut":
        y = sp.symbols("y_0:5", real=True)
        case = CASES[system][0]
        M, N = case["M"], case["N"]
        g_from, _ = metric("asymptotic", y, {"rho_0": N - M, "rho_+": M, "rho_-": M})
        _compare(name, g_from, y, [T, x + M, th, ph, ps / N], s, metric(system, s, case)[0], system,
                 cases=[case])


def _compare(name, g_from, y, image, s, g_to, system, cases=None):
    """g_to equals g_from pulled back along y = image(s), at the chart's events."""
    J = sp.Matrix(5, 5, lambda a, b: sp.diff(image[a], s[b]))
    pulled = J.T * g_from.subs(dict(zip(y, image)), simultaneous=True) * J
    mp.mp.dps = DIGITS
    for _, r_at, th_at in events(system):
        at = {s[1]: r_at, s[2]: th_at, s[0]: sp.Rational(1, 3)}
        off = max(abs(complex(sp.N((pulled[a, b] - g_to[a, b]).subs(at), DIGITS))) for a in range(5) for b in range(5))
        if off > 1e-30:
            raise AssertionError(f"{name}: the pullback misses by {off} at {at}")
