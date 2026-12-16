"""The charts of the black hole of Kehagias and Sfetsos, Phys. Lett. B 678, 123 (2009), arXiv:0905.0477, their (3.5),
and of Park's family, JHEP 09 (2009) 123, arXiv:0905.4480, his (8), which joins it to the black holes of Lu, Mei and
Pope, Phys. Rev. Lett. 103, 091301 (2009), arXiv:0904.1595, at lambda = 1:

    ds^2 = -f c^2 dt^2 + dr^2/f + r^2 (dtheta^2 + sin^2 theta dphi^2),  N^2 = f,
    static  f = 1 + omega r^2 - W,                W = sqrt(omega^2 r^4 + 4 omega M r),
    park    f = 1 + (omega - Lambda_W) r^2 - W,   W = sqrt(omega (omega - 2 Lambda_W) r^4 + beta r).

Both solve Horava-Lifshitz gravity with the coupling lambda of the kinetic term at 1 and detailed balance softly broken
by Kehagias and Sfetsos's mu^4 R^(3), which is Park's kappa^2 mu^2 omega R^(3)/(8(3 lambda - 1)) at lambda = 1, so
omega = 16 mu^2/kappa^2 on both charts; the static chart has Lambda_W = 0 and Park's has beta = 4 omega M there.
The charts hold the radical W as a name with its slope, vm.HELD and vm.RATES, the slope written without M or beta,

    static  dW/dr = (3 omega^2 r^4 + W^2)/(2 r W),
    park    dW/dr = (3 omega (omega - 2 Lambda_W) r^4 + W^2)/(2 r W),

so every printed value is rational in r, omega, Lambda_W and W, among which no relation is left, and M and beta stand
only in the definition of W.

chart_check holds each chart at points to the Euler-Lagrange equations of Park's reduced Lagrangian (6) at lambda = 1,
Kehagias and Sfetsos's (3.3) at Lambda_W = 0, with N = sqrt(f); the slope of W to the radical; the Einstein tensor to
that of an anisotropic fluid with radial pressure -rho, never a vacuum; the static chart to its horizons and the extremal
hole, the naked singularity below omega M^2 = 1/2, its expansion far away, Schwarzschild's published chart as
omega -> infinity, and f -> 1 with K r^3/(omega M) -> 81/4 at the centre; and Park's chart to the static one at
Lambda_W = 0 with beta = 4 omega M, to Lu, Mei and Pope's (9) at omega = 0, and to its expansion far away. Each check
stands beside a control, a nearby false statement, which has to fail.
kehagias_sfetsos.md beside this file records each step.
"""
import random

import mpmath
import sympy as sp

METRIC = "kehagias_sfetsos"
CHARTS = ("static", "park")
NAMES = {"static": "Static Spherical", "park": "Park's Family"}
COORDS = {s: ["t", "r", "\\theta", "\\phi"] for s in CHARTS}
RADICAL = {"static": "W = \\sqrt{\\omega^2 r^4 + 4\\omega M r}",
           "park": "W = \\sqrt{\\omega\\left(\\omega - 2\\Lambda_W\\right)r^4 + \\beta r}"}
PARAMETERS = {"static": ["M", "\\omega", RADICAL["static"]],
              "park": ["\\omega", "\\Lambda_W", "\\beta", RADICAL["park"]]}
LAPSE = {"static": "1 + \\omega r^2 - W", "park": "1 + \\left(\\omega - \\Lambda_W\\right)r^2 - W"}
SPHERE = " + r^2\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"
LINES = {s: "ds^2 = -\\left(" + LAPSE[s] + "\\right)<c2>dt^2 + \\dfrac{dr^2}{" + LAPSE[s] + "}" + SPHERE for s in CHARTS}
ANGLES = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]
CENTRE = "r = 0 \\;\\text{(a timelike curvature singularity)}"
DOMAINS = {"static": ["t \\in (-\\infty, \\infty)", "r \\in (0, \\infty)"] + ANGLES
           + ["r = r_+ \\;\\text{(the outer horizon, for}\\; \\omega M^2 \\geq 1/2\\text{)}",
              "r = r_- \\;\\text{(the inner horizon)}", CENTRE],
           "park": ["t \\in (-\\infty, \\infty)", "r \\in (0, \\infty)"] + ANGLES + [CENTRE]}
_DIMS = {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "M": "L", "\\omega": "1/L**2", "W": "1",
         "\\Lambda_W": "1/L**2", "\\beta": "1/L"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
HELD = {(METRIC, s): ("W",) for s in CHARTS}
RATES = {(METRIC, "static"): {"W": {"r": "\\dfrac{3\\omega^2 r^4 + W^2}{2rW}"}},
         (METRIC, "park"): {"W": {"r": "\\dfrac{3\\omega\\left(\\omega - 2\\Lambda_W\\right)r^4 + W^2}{2rW}"}}}
# The printer sets the metric function as omega r^2 - W + 1; each chart writes it as its line element does, and
# print_charts.rewritten reads every changed text back against the one it replaces.
REWRITE = {"static": [("\\omega\\,r^2 - W + 1", "1 + \\omega\\,r^2 - W")],
           "park": [("\\omega\\,r^2 - r^2\\,\\Lambda_W - W + 1", "1 + \\left(\\omega - \\Lambda_W\\right)r^2 - W")]}
# Park's Kretschmann scalar expands to 26 terms, 802 characters; written as f''^2 + 4 f'^2/r^2 + 4 (1 - f)^2/r^4, the
# squares of R^tr_tr = -f''/2, R^ttheta_ttheta = -f'/(2r) and R^thetaphi_thetaphi = (1 - f)/r^2, with a = omega - Lambda_W
# and b = omega (omega - 2 Lambda_W) kept whole, it is about 380, and the printer reads it back against the computed one.
_A, _B = "\\left(\\omega - \\Lambda_W\\right)", "\\omega\\left(\\omega - 2\\Lambda_W\\right)"
PARK_KRETSCHMANN = ("\\left(\\dfrac{W^4 + 8" + _A + "r^2W^3 - 18" + _B + "r^4W^2 + 9\\omega^2\\left(\\omega - 2\\Lambda_W\\right)^2r^8}"
                    "{4r^2W^3}\\right)^2 + \\dfrac{\\left(W^2 - 4" + _A + "r^2W + 3" + _B + "r^4\\right)^2}{r^4W^2}"
                    " + \\dfrac{4\\left(W - " + _A + "r^2\\right)^2}{r^4}")
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    import verify_metrics as vm

    coords = COORDS[system]
    probe = vm.Reader(coords, PARAMETERS[system], (), held=HELD[(METRIC, system)], rates=RATES[(METRIC, system)])
    r, P = probe.symbol["r"], probe.parameters
    W, omega = P["W"], P["omega"]
    lead = [r, W, omega] + ([P["Lambda_W"]] if system == "park" else [])
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": LINES[system].replace("<c2>", "c^2")},
            "chart_line_element": LINES[system].replace("<c2>", ""),
            "printer": {"lead": lead, "factors": [omega, r, W], "flip": False},
            "reduce": lambda value: vm.norm(probe.by_rates(value)),
            "rewrite": REWRITE[system],
            "check": lambda chart: chart_check(chart, system)}
    if system == "park":
        spec["kretschmann"] = PARK_KRETSCHMANN
    return spec


# -- the closed forms the checks hold the charts to ----------------------------------------------------

def lapse(r, omega, M):
    """Kehagias and Sfetsos's f, their (3.5), with the radical written out."""
    return 1 + omega * r ** 2 - sp.sqrt(omega ** 2 * r ** 4 + 4 * omega * M * r)


def park_lapse(r, omega, Lambda, beta):
    """Park's f, his (8)."""
    return 1 + (omega - Lambda) * r ** 2 - sp.sqrt(omega * (omega - 2 * Lambda) * r ** 4 + beta * r)


def horizons(omega, M):
    """r_- and r_+ = M (1 -+ sqrt(1 - 1/(2 omega M^2))), the roots of 2 omega r^2 - 4 omega M r + 1."""
    root = sp.sqrt(1 - 1 / (2 * omega * M ** 2))
    return M * (1 - root), M * (1 + root)


# -- the checks ------------------------------------------------------------------------------------
#
# Each chart is held at points, in thirty digits, and every property is run beside a control, a nearby false
# statement, which has to fail.

def _size(value):
    return abs(complex(sp.N(value, DIGITS)))


def _zero(value, what, tolerance=TOLERANCE):
    size = _size(value)
    if size > tolerance:
        raise AssertionError(f"{METRIC}: {what} fails, by {size}")


def _control(value, what, tolerance=TOLERANCE):
    """A false statement that has to fail: the check beside it would pass anything if this one passed."""
    if _size(value) <= tolerance:
        raise AssertionError(f"{METRIC}: the control {what} passes, so the check beside it proves nothing")


def _points(seed, count=5):
    rng = random.Random(seed)
    for _ in range(count):
        yield lambda low, high, d=13: sp.Rational(rng.randint(low, high), d)


def _names(chart, system):
    P = chart.reader.parameters
    if system == "static":
        return P["omega"], sp.Integer(0), P["M"], P["W"]
    return P["omega"], P["Lambda_W"], P["beta"], P["W"]


def _explicit(system, r, omega, Lambda, constant):
    """f with its radical written out: the static chart's constant is M, Park's is beta."""
    if system == "static":
        return lapse(r, omega, constant)
    return park_lapse(r, omega, Lambda, constant)


def _draw(system, draw):
    """A point of the parameters: omega > 0, and for Park's chart Lambda_W < 0 and beta > 0."""
    if system == "static":
        return draw(1, 60), sp.Integer(0), draw(5, 40)
    return draw(1, 60), -draw(1, 40), draw(1, 60)


def _field_equations(chart, system):
    """The Euler-Lagrange equations of Park's reduced Lagrangian (6) at lambda = 1, up to its constant factor,
        L = (N/sqrt f) ((f - 1)^2/r^2 - 2 (f - 1) f'/r - 2 (omega - Lambda_W)(1 - f - r f') - 3 Lambda_W^2 r^2),
    which is Kehagias and Sfetsos's (3.3) at lambda = 1 and Lambda_W = 0, varied by N and by f, on the chart's f with
    N = sqrt(f), at points outside the horizons. The controls are f with a term M^3/(10 r^3) added, which has to fail
    the equation of N, and N = f, which has to fail the equation of f."""
    r = chart.symbols[1]
    omega, Lambda, constant, W = _names(chart, system)
    F, N = sp.Function("F")(r), sp.Function("N")(r)
    Fp = sp.diff(F, r)
    L = N / sp.sqrt(F) * ((F - 1) ** 2 / r ** 2 - 2 * (F - 1) * Fp / r - 2 * (omega - Lambda) * (1 - F - r * Fp)
                          - 3 * Lambda ** 2 * r ** 2)
    by_N = sp.diff(L, N)
    by_F = sp.diff(L, F) - sp.diff(sp.diff(L, Fp), r)

    def on(expr, f_of, n_of):
        expr = expr.subs({sp.Derivative(F, (r, 2)): sp.diff(f_of, r, 2), sp.Derivative(N, r): sp.diff(n_of, r)})
        expr = expr.subs({sp.Derivative(F, r): sp.diff(f_of, r)})
        return expr.subs({F: f_of, N: n_of})

    f = _explicit(system, r, omega, Lambda, constant)
    for draw in _points(71):
        w, lam, c = _draw(system, draw)
        at = {omega: w, Lambda: lam, constant: c} if system == "park" else {omega: w, constant: c}
        # Outside every horizon: past 2M for the static chart, and far out on Park's, where f grows as r^2.
        x = (3 * c + draw(1, 40)) if system == "static" else (20 + draw(1, 60))
        point = {**at, r: x}
        fx = f.subs(at)
        if sp.N(fx.subs(r, x), DIGITS) <= 0:
            raise AssertionError(f"{METRIC}: {system}: the point {point} is not outside the horizons")
        _zero(on(by_N, fx, sp.sqrt(fx)).subs(point), f"{system}: the equation of N at {point}")
        _zero(on(by_F, fx, sp.sqrt(fx)).subs(point), f"{system}: the equation of f at {point}")
        wrong = fx + sp.Integer(1) / (10 * r ** 3)
        _control(on(by_N, wrong, sp.sqrt(wrong)).subs(point), f"{system}: the equation of N for f + 1/(10 r^3)")
        _control(on(by_F, fx, fx).subs(point), f"{system}: the equation of f with N = f")
    g = chart.geo.g
    printed = 1 + (omega - Lambda) * r ** 2 - W
    if vm_norm(g[0, 0] + printed) != 0 or vm_norm(g[1, 1] * printed - 1) != 0:
        raise AssertionError(f"{METRIC}: the {system} chart is not -f dt^2 + dr^2/f with f = {printed}")


def _rated(system):
    """A reader of the chart's names that writes every derivative of W by its declared slope."""
    import verify_metrics as vm
    return vm.Reader(COORDS[system], PARAMETERS[system], (), held=HELD[(METRIC, system)],
                     rates=RATES[(METRIC, system)])


def _radical(chart, system):
    """The held W is the radical of the chart, and its declared slope is the radical's derivative, written without M or
    beta; the control is the slope with 3 omega^2 r^4 replaced by omega^2 r^4."""
    r = chart.symbols[1]
    omega, Lambda, constant, W = _names(chart, system)
    held = chart.reader.held[W]
    square = omega * (omega - 2 * Lambda) * r ** 4 + (4 * omega * constant if system == "static" else constant) * r
    slope = (3 * omega * (omega - 2 * Lambda) * r ** 4 + held ** 2) / (2 * r * held)
    wrong = (omega * (omega - 2 * Lambda) * r ** 4 + held ** 2) / (2 * r * held)
    rated = _rated(system)
    rate = rated.by_rates(sp.diff(rated(LAPSE[system]), r))
    for draw in _points(73):
        w, lam, c = _draw(system, draw)
        at = {omega: w, Lambda: lam, constant: c, r: draw(1, 90)}
        _zero((held ** 2 - square).subs(at), f"{system}: W^2 is the square under the radical")
        _zero((sp.diff(held, r) - slope).subs(at), f"{system}: dW/dr = (3 omega (omega - 2 Lambda_W) r^4 + W^2)/(2rW)")
        _control((sp.diff(held, r) - wrong).subs(at), f"{system}: dW/dr with omega (omega - 2 Lambda_W) r^4")
        explicit = sp.diff(_explicit(system, r, omega, Lambda, constant), r)
        _zero((rate.subs(W, held) - explicit).subs(at), f"{system}: df/dr written by the slope of W")


def _mixed(chart):
    lower = chart.geo.einstein_ll()
    n = len(chart.symbols)
    return [[sum(chart.geo.ginv[i, k] * sp.sympify(lower[k][j]) for k in range(n)) for j in range(n)]
            for i in range(n)]


def _source(chart, system):
    """Read as Einstein's equations, G^mu_nu = 8 pi T^mu_nu with G = c = 1, the metric needs an anisotropic fluid:
    G^t_t = G^r_r = (r f' + f - 1)/r^2 = -8 pi rho with rho = m'/(4 pi r^2) and m = r (1 - f)/2, so the radial pressure
    is -rho, and G^theta_theta = G^phi_phi = f''/2 + f'/r = 8 pi p_t; the controls are the vacuum, G^t_t = 0, and
    m = r (1 - f)."""
    X = chart.symbols
    r = X[1]
    omega, Lambda, constant, W = _names(chart, system)
    held = chart.reader.held[W]
    rated = _rated(system)
    mixed = [[rated.by_rates(sp.sympify(v)) for v in row] for row in _mixed(chart)]
    f = _explicit(system, r, omega, Lambda, constant)
    mass = r * (1 - f) / 2
    rho = sp.diff(mass, r) / (4 * sp.pi * r ** 2)
    tangential = (sp.diff(f, r, 2) / 2 + sp.diff(f, r) / r) / (8 * sp.pi)
    for draw in _points(79, 3):
        w, lam, c = _draw(system, draw)
        at = {omega: w, Lambda: lam, constant: c, r: draw(1, 90)}
        at.update({x: draw(2, 30, 11) for x in X if x != r})
        on = {**at, W: held.subs(at)}
        _zero(mixed[0][0].subs(on) + 8 * sp.pi * rho.subs(at), f"{system}: G^t_t = -8 pi rho, rho = m'/(4 pi r^2)")
        _zero((mixed[1][1] - mixed[0][0]).subs(on), f"{system}: G^r_r = G^t_t, a radial pressure -rho")
        _zero(mixed[2][2].subs(on) - 8 * sp.pi * tangential.subs(at), f"{system}: G^theta_theta = f''/2 + f'/r")
        _zero((mixed[3][3] - mixed[2][2]).subs(on), f"{system}: G^phi_phi = G^theta_theta")
        for i in range(4):
            for j in range(4):
                if i != j:
                    _zero(mixed[i][j].subs(on), f"{system}: G^{i}_{j} = 0")
        _control(mixed[0][0].subs(on), f"{system}: G^t_t = 0 of a vacuum")
        _control(mixed[0][0].subs(on) + 8 * sp.pi * (sp.diff(2 * mass, r) / (4 * sp.pi * r ** 2)).subs(at),
                 f"{system}: rho with m = r(1 - f)")


def _published(metric, chart_id):
    """The g_tt of a live page's chart, as its reader reads it, and that reader."""
    import json
    import verify_metrics as vm
    data = json.loads((vm.METRICS_DIR / f"{metric}.json").read_text(encoding="utf-8"))
    published = next(c for c in data["coordinates"] if c["id"] == chart_id)
    reader = vm.Reader(published["coords"], [q["symbol"] for q in published["parameters"]], ())
    values = {tuple(e["indices"]): e["value"] for e in published["metric_components"]}
    t = published["coords"][0]
    return reader(values[(t, t)]), reader, published["coords"]


def _static(chart):
    """The horizons r_pm and the extremal hole at omega M^2 = 1/2, where f = f' = 0 at r = M; f > 0 at every radius
    below it, so the singularity is naked; the expansion far away, f = 1 - 2M/r + 2M^2/(omega r^4) - 4M^3/(omega^2 r^7)
    + ...; Schwarzschild's published chart as omega -> infinity, a limit no value of omega reaches; and at the centre
    f -> 1, so r = 0 is timelike, with K r^3/(omega M) -> 81/4, Park's (15)."""
    r = chart.symbols[1]
    omega, _, M, W = _names(chart, "static")
    f = lapse(r, omega, M)
    for draw in _points(83):
        mass = draw(5, 40)
        w = (1 + draw(1, 40)) / (2 * mass ** 2)
        inner, outer = horizons(w, mass)
        _zero(f.subs({omega: w, M: mass, r: outer}), "f(r_+) = 0")
        _zero(f.subs({omega: w, M: mass, r: inner}), "f(r_-) = 0")
        _control(f.subs({omega: w, M: mass, r: mass}), "f(M) = 0 above the extremal hole")
        _zero(f.subs({omega: 1 / (2 * mass ** 2), M: mass, r: mass}), "f(M) = 0 at omega M^2 = 1/2")
        _zero(sp.diff(f, r).subs({omega: 1 / (2 * mass ** 2), M: mass, r: mass}), "f'(M) = 0 at omega M^2 = 1/2")
        _control(sp.diff(f, r).subs({omega: w, M: mass, r: mass}), "f'(M) = 0 above the extremal hole")
    with mpmath.workdps(40):
        lapse_n = sp.lambdify((r, omega, M), f, "mpmath")
        grid = [mpmath.mpf(k) / 50 for k in range(1, 1001)]
        below = min(lapse_n(x, mpmath.mpf("0.49"), 1) for x in grid)
        above = min(lapse_n(x, mpmath.mpf("0.51"), 1) for x in grid)
    if below <= 0:
        raise AssertionError(f"{METRIC}: f has a root at omega M^2 = 0.49, below the extremal hole")
    if above >= 0:
        raise AssertionError(f"{METRIC}: the control f > 0 at omega M^2 = 0.51 passes")
    # Far away: the remainder after 1 - 2M/r + 2M^2/(omega r^4) is -4M^3/(omega^2 r^7) to within 1e-9 of itself.
    at = {omega: sp.Rational(7, 10), M: sp.Rational(13, 10)}
    for x in (10 ** 4, 10 ** 5):
        rest = (f - 1 + 2 * M / r - 2 * M ** 2 / (omega * r ** 4)).subs({**at, r: x})
        _zero(rest * x ** 7 * at[omega] ** 2 / at[M] ** 3 + 4, f"f far away at r = {x}", sp.Float("1e-6"))
        _control((f - 1 + 2 * M / r).subs({**at, r: x}) * x ** 7, f"f = 1 - 2M/r + O(r^-7) at r = {x}",
                 sp.Float(1))
    # Schwarzschild's published chart as omega -> infinity, with r_s = 2M: at omega = 10^40 the difference is of order
    # 2M^2/(omega r^4), below 1e-38.
    there_tt, reader, names = _published("schwarzschild", "spherical")
    for draw in _points(89):
        mass, radius = draw(3, 40), draw(30, 90)
        same = {reader.symbol[names[1]]: radius}
        for key in reader.parameters:
            same[reader.parameters[key]] = 2 * mass
        there = there_tt.subs(same)
        _zero(-f.subs({omega: sp.Integer(10) ** 40, M: mass, r: radius}) - there,
              "Schwarzschild's published g_tt as omega -> infinity", sp.Float("1e-30"))
        _control(-f.subs({omega: 1, M: mass, r: radius}) - there, "Schwarzschild's published g_tt at omega = 1",
                 sp.Float("1e-30"))
    # The centre, at omega = 7/10 and M = 13/10.
    _zero(f.subs({**at, r: sp.Rational(1, 10 ** 40)}) - 1, "f -> 1 at the centre", sp.Float("1e-18"))
    K = _rated("static").by_rates(chart.geo.kretschmann())
    held = chart.reader.held[W]
    for x in (sp.Rational(1, 10 ** 12), sp.Rational(1, 10 ** 16)):
        near = (K.subs(W, held) * r ** 3 / (omega * M)).subs({**at, r: x})
        _zero(near - sp.Rational(81, 4), f"K r^3/(omega M) = 81/4 at r = {x}", sp.Float("1e-4"))
        _control(near - 48, f"K r^3/(omega M) = 48 at r = {x}, Schwarzschild's 48 M^2/r^6 read as r^-3",
                 sp.Float("1e-4"))


def _park(chart):
    """Park's family is the static chart at Lambda_W = 0 with beta = 4 omega M, and Lu, Mei and Pope's (9),
    f = 1 - Lambda_W r^2 - alpha sqrt(r)/sqrt(-Lambda_W), at omega = 0 with beta = -alpha^2/Lambda_W; far away
    f = 1 + (a - b) r^2 - beta/(2 b r) + beta^2/(8 b^3 r^4) + ..., with a = omega - Lambda_W and
    b = sqrt(omega (omega - 2 Lambda_W)); and f -> 1 at the centre."""
    r = chart.symbols[1]
    omega, Lambda, beta, W = _names(chart, "park")
    f = park_lapse(r, omega, Lambda, beta)
    for draw in _points(97):
        w, mass, radius, lam, alpha = draw(1, 60), draw(5, 40), draw(1, 90), -draw(1, 40), draw(1, 40)
        _zero(f.subs({omega: w, Lambda: 0, beta: 4 * w * mass, r: radius}) - lapse(radius, w, mass),
              "Park's f at Lambda_W = 0, beta = 4 omega M, is Kehagias and Sfetsos's")
        _control(f.subs({omega: w, Lambda: 0, beta: 2 * w * mass, r: radius}) - lapse(radius, w, mass),
                 "Park's f at beta = 2 omega M is Kehagias and Sfetsos's")
        theirs = 1 - lam * radius ** 2 - alpha * sp.sqrt(radius) / sp.sqrt(-lam)
        _zero(f.subs({omega: 0, Lambda: lam, beta: -alpha ** 2 / lam, r: radius}) - theirs,
              "Park's f at omega = 0 is Lu, Mei and Pope's (9)")
        _control(f.subs({omega: 0, Lambda: lam, beta: alpha ** 2 / lam ** 2, r: radius}) - theirs,
                 "Park's f at omega = 0 with beta = alpha^2/Lambda_W^2 is Lu, Mei and Pope's (9)")
    at = {omega: sp.Rational(7, 10), Lambda: -sp.Rational(3, 10), beta: sp.Rational(11, 10)}
    a = at[omega] - at[Lambda]
    b = sp.sqrt(at[omega] * (at[omega] - 2 * at[Lambda]))
    for x in (10 ** 4, 10 ** 5):
        rest = f.subs({**at, r: x}) - (1 + (a - b) * x ** 2 - at[beta] / (2 * b * x))
        _zero(rest * x ** 4 - at[beta] ** 2 / (8 * b ** 3), f"Park's f far away at r = {x}", sp.Float("1e-6"))
        _control((f.subs({**at, r: x}) - 1 - (a - b) * x ** 2) * x ** 4, f"Park's f far away without its 1/r term",
                 sp.Float(1))
    _zero(f.subs({**at, r: sp.Rational(1, 10 ** 40)}) - 1, "Park's f -> 1 at the centre", sp.Float("1e-18"))


def vm_norm(value):
    import verify_metrics as vm
    return vm.norm(value)


def chart_check(chart, system):
    _radical(chart, system)
    _field_equations(chart, system)
    _source(chart, system)
    if system == "static":
        _static(chart)
    else:
        _park(chart)
