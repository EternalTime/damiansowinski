"""The charts of the noncommutative geometry inspired black hole of Nicolini, Smailagic and Spallucci,
Phys. Lett. B 632, 547 (2006), arXiv:gr-qc/0510112, their (2), (6) and (7), in units with G = c = 1:

    ds^2 = -f dt^2 + dr^2/f + r^2 (dvartheta^2 + sin^2 vartheta dphi^2),  f = 1 - 2m/r,
    rho = M e^{-r^2/(4 theta)}/(4 pi theta)^{3/2},
    m = (2M/sqrt(pi)) gamma(3/2, r^2/(4 theta)) = M erf(r/(2 sqrt(theta))) - (M r/sqrt(pi theta)) e^{-r^2/(4 theta)},

with its charged member and its member in five dimensions.
theta is the area of the commutator [x, y] = i theta, so the polar angle of every chart is vartheta. The source is
their anisotropic fluid, T^mu_nu = diag(-rho, p_r, p_perp, p_perp) with p_r = -rho and the tangential pressure
p_perp = -rho - (r/2) d rho/dr = -rho (1 - r^2/(4 theta)) that conservation fixes. The incomplete gamma function is
written through the error function and the Gaussian, as Batic and Dutykh, Eur. Phys. J. C 84, 622 (2024),
arXiv:2406.03353, write it in their (7). The charts hold the densities, the field and the mass function as names
with declared slopes, vm.HELD and vm.RATES, d rho/dr = -r rho/(2 theta) and dm/dr = 4 pi r^2 rho, so every printed
value is rational in r, the held names and theta:

    static                          the chart (t, r, vartheta, phi) of their (6);
    eddington_finkelstein_ingoing   the same in the advanced time v = t + r_*, dr_*/dr = 1/f, Myung, Kim and Park,
                                    JHEP 02 (2007) 012, arXiv:gr-qc/0611130, their (13);
    eddington_finkelstein_outgoing  the same in the retarded time u = t - r_*, Modesto and Nicolini, Phys. Rev. D 82,
                                    104035 (2010), arXiv:1005.5605, their (11) with the signature reversed;
    charged                         the charged hole of Ansoldi, Nicolini, Smailagic and Spallucci, Phys. Lett. B
                                    645, 261 (2007), arXiv:gr-qc/0612035, their (13), in units with
                                    G = c = 4 pi epsilon_0 = 1: the Gaussian charge rho_e of their (1), its field E of
                                    their (5), and M the mass measured far away of their (12);
    hyperspherical_five             Rizzo's hole in D = 4 + n dimensions, JHEP 09 (2006) 021, arXiv:hep-ph/0606051,
                                    his (4), (5) and (11) at n = 1, with gamma(2, x) = 1 - (1 + x) e^{-x} his F_1, in
                                    units with c = 1 and Newton's constant of five dimensions G = 1, so 8 pi G =
                                    M_*^{-3} of his (9).

chart_check holds each chart at points to Einstein's equations with its source, the static chart to the extremal
mass, the horizons, the de Sitter core, the mass far away and Schwarzschild's published chart as theta -> 0, the
null charts to being the static one pulled back, the charged chart to their (5) and (13), the extremal mass and
Reissner and Nordstrom's published chart as theta -> 0, and the chart in five dimensions to Rizzo's (11), his least
mass and Tangherlini's published chart as theta -> 0, each beside a control that has to fail.
noncommutative_black_hole.md beside this file records each step.
"""
import random

import mpmath
import sympy as sp

METRIC = "noncommutative_black_hole"
NEUTRAL = ("static", "eddington_finkelstein_ingoing", "eddington_finkelstein_outgoing")
CHARTS = NEUTRAL + ("charged", "hyperspherical_five")
NAMES = {"static": "Static Spherical", "eddington_finkelstein_ingoing": "Ingoing Eddington-Finkelstein",
         "eddington_finkelstein_outgoing": "Outgoing Eddington-Finkelstein", "charged": "Charged, Static Spherical",
         "hyperspherical_five": "Hyperspherical, Five Dimensions"}
COORDS = {"static": ["t", "r", "\\vartheta", "\\phi"], "eddington_finkelstein_ingoing": ["v", "r", "\\vartheta", "\\phi"],
          "eddington_finkelstein_outgoing": ["u", "r", "\\vartheta", "\\phi"], "charged": ["t", "r", "\\vartheta", "\\phi"],
          "hyperspherical_five": ["t", "r", "\\psi", "\\vartheta", "\\phi"]}
ERF = "\\mathrm{erf}\\left(\\dfrac{r}{2\\sqrt{\\theta}}\\right)"
GAUSS = "e^{-r^2/(4\\theta)}"
CORE = "\\left(" + ERF + " - \\dfrac{r}{\\sqrt{\\pi\\theta}}\\," + GAUSS + "\\right)"
RHO = "\\rho = \\dfrac{M " + GAUSS + "}{\\left(4\\pi\\theta\\right)^{3/2}}"
MASS = "m = M\\," + ERF + " - \\dfrac{M r}{\\sqrt{\\pi\\theta}}\\," + GAUSS
BARE = "\\left(M - \\dfrac{Q^2}{\\sqrt{8\\pi\\theta}}\\right)"
RHO_Q = "\\rho = " + BARE + "\\dfrac{" + GAUSS + "}{\\left(4\\pi\\theta\\right)^{3/2}}"
RHO_E = "\\rho_e = \\dfrac{Q " + GAUSS + "}{\\left(4\\pi\\theta\\right)^{3/2}}"
FIELD = "E = \\dfrac{Q}{r^2}" + CORE
MASS_Q = ("m = " + BARE + CORE + " + \\dfrac{Q^2}{\\sqrt{8\\pi\\theta}}\\,\\mathrm{erf}\\left(\\dfrac{r}{\\sqrt{2\\theta}}\\right)"
          " - \\dfrac{Q^2}{2r}\\," + ERF + "^2")
RHO_5 = "\\rho = \\dfrac{M " + GAUSS + "}{\\left(4\\pi\\theta\\right)^2}"
MASS_5 = "m = M\\left(1 - \\left(1 + \\dfrac{r^2}{4\\theta}\\right)" + GAUSS + "\\right)"
PARAMETERS = {**{s: ["M", "\\theta", RHO, MASS] for s in NEUTRAL},
              # E is read after m: the reader reads e^x through sympy's E, which a parameter E read before m would replace.
              "charged": ["M", "Q", "\\theta", RHO_Q, RHO_E, MASS_Q, FIELD],
              "hyperspherical_five": ["M", "\\theta", RHO_5, MASS_5]}
F = "\\left(1 - \\dfrac{2m}{r}\\right)"
F5 = "\\left(1 - \\dfrac{8m}{3\\pi r^2}\\right)"
SPHERE = " + r^2\\left(d\\vartheta^2 + \\sin^2\\vartheta\\,d\\phi^2\\right)"
SPHERE5 = " + r^2\\left(d\\psi^2 + \\sin^2\\psi\\,d\\vartheta^2 + \\sin^2\\psi\\sin^2\\vartheta\\,d\\phi^2\\right)"
STATIC = "ds^2 = -" + F + "dt^2 + \\dfrac{dr^2}{1 - \\dfrac{2m}{r}}" + SPHERE
LINES = {
    "static": STATIC,
    "eddington_finkelstein_ingoing": "ds^2 = -" + F + "dv^2 + 2\\,dv\\,dr" + SPHERE,
    "eddington_finkelstein_outgoing": "ds^2 = -" + F + "du^2 - 2\\,du\\,dr" + SPHERE,
    "charged": STATIC,
    "hyperspherical_five": "ds^2 = -" + F5 + "dt^2 + \\dfrac{dr^2}{1 - \\dfrac{8m}{3\\pi r^2}}" + SPHERE5,
}
HORIZONS = ["r = r_+ \\;\\text{(the outer horizon)}", "r = r_- \\;\\text{(the inner horizon)}"]
ANGLES = {4: ["\\vartheta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"],
          5: ["\\psi \\in [0, \\pi]", "\\vartheta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]}
DOMAINS = {s: [COORDS[s][0] + " \\in (-\\infty, \\infty)", "r \\in [0, \\infty)"] + ANGLES[len(COORDS[s])] + HORIZONS
           for s in CHARTS}
_DIMS = {"t": "L", "v": "L", "u": "L", "r": "L", "\\psi": "1", "\\vartheta": "1", "\\phi": "1", "M": "L",
         "\\theta": "L**2", "\\rho": "1/L**2", "m": "L", "Q": "L", "\\rho_e": "1/L**2", "E": "1/L"}
# In five dimensions with G = c = 1 a mass is a length squared, and the density M/theta^2 is 1/L**2 as in four.
_DIMS_5 = {**_DIMS, "M": "L**2", "m": "L**2"}
_NAMES = {**{s: ["M", "\\theta", "\\rho", "m"] for s in NEUTRAL},
          "charged": ["M", "Q", "\\theta", "\\rho", "\\rho_e", "m", "E"],
          "hyperspherical_five": ["M", "\\theta", "\\rho", "m"]}
DIMENSIONS = {(METRIC, s): {name: (_DIMS_5 if s == "hyperspherical_five" else _DIMS)[name]
                            for name in COORDS[s] + _NAMES[s]} for s in CHARTS}
HELD = {**{(METRIC, s): ("rho", "m") for s in NEUTRAL + ("hyperspherical_five",)},
        (METRIC, "charged"): ("rho", "rho_e", "m", "E")}
FALL = "-\\dfrac{r\\rho}{2\\theta}"
RATES = {**{(METRIC, s): {"rho": {"r": FALL}, "m": {"r": "4\\pi r^2\\rho"}} for s in NEUTRAL},
         (METRIC, "charged"): {"rho": {"r": FALL}, "rho_e": {"r": "-\\dfrac{r\\rho_e}{2\\theta}"},
                               "E": {"r": "4\\pi\\rho_e - \\dfrac{2E}{r}"},
                               "m": {"r": "4\\pi r^2\\rho + \\dfrac{r^2E^2}{2}"}},
         (METRIC, "hyperspherical_five"): {"rho": {"r": FALL}, "m": {"r": "2\\pi^2 r^3\\rho"}}}
# The extremal hole, by this module's own root-finding in forty digits (extremal()): M_0 and r_0 in units of
# sqrt(theta). Nicolini, Smailagic and Spallucci print M_0 = 1.9 sqrt(theta) and r_0 = 3.0 sqrt(theta), Ansoldi
# 1.9041 and 3.0225, Batic and Dutykh M_0 = 1.904119076.
M0 = "1.904119075627"
R0 = "3.022437112655"
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    import verify_metrics as vm

    coords = COORDS[system]
    probe = vm.Reader(coords, PARAMETERS[system], (), held=HELD[(METRIC, system)], rates=RATES[(METRIC, system)])
    r, P = probe.symbol["r"], probe.parameters
    M, theta, rho, m = P["M"], P["theta"], P["rho"], P["m"]
    if system == "charged":
        rho_e, E, Q = P["rho_e"], P["E"], P["Q"]
        printer = {"lead": [r, m, E, rho, rho_e, theta, Q, M], "factors": [sp.pi, m, E, rho, rho_e, theta, r]}
    else:
        printer = {"lead": [r, m, rho, theta, M], "factors": [sp.pi, m, rho, theta, r]}
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": LINES[system]},
            "chart_line_element": LINES[system],
            "printer": {**printer, "flip": False, "overrides": {sp.pi: "\\pi"}},
            "reduce": lambda value: vm.norm(probe.by_rates(value)),
            "check": lambda chart: chart_check(chart, system)}
    if system in NEUTRAL:
        spec["ricci_scalar"] = "\\dfrac{4\\pi\\rho\\left(8\\theta - r^2\\right)}{\\theta}"
        # In the frame of a static observer the Riemann tensor has three distinct components.
        spec["kretschmann"] = ("\\dfrac{16}{r^6}\\left(\\left(m - \\dfrac{\\pi r^5\\rho}{\\theta}\\right)^2"
                               " + \\left(m - 4\\pi r^3\\rho\\right)^2 + m^2\\right)")
    return spec


# -- the closed forms the checks hold the charts to ----------------------------------------------------

def mass(r, M, theta):
    """m(r) = M erf(r/(2 sqrt(theta))) - (M r/sqrt(pi theta)) e^{-r^2/(4 theta)}, written out."""
    return M * sp.erf(r / (2 * sp.sqrt(theta))) - M * r / sp.sqrt(sp.pi * theta) * sp.exp(-r ** 2 / (4 * theta))


def density(r, M, theta):
    return M * sp.exp(-r ** 2 / (4 * theta)) / (4 * sp.pi * theta) ** sp.Rational(3, 2)


def lapse(x, mu, digits=40):
    """f = 1 - 2m/r at r = x sqrt(theta) for M = mu sqrt(theta), in mpmath."""
    with mpmath.workdps(digits):
        x, mu = mpmath.mpf(x), mpmath.mpf(mu)
        return 1 - 2 * mu * (mpmath.erf(x / 2) - x / mpmath.sqrt(mpmath.pi) * mpmath.exp(-x ** 2 / 4)) / x


def extremal(digits=40):
    """M_0 and r_0 in units of sqrt(theta): f = 0 and df/dr = 0 together. With M fixed by f = 0 at r, the extremal
    hole is the least of M(r) = r/(2 g(r)), g = m/M, so r_0 solves dM/dr = 0."""
    with mpmath.workdps(digits):
        g = lambda x: mpmath.erf(x / 2) - x / mpmath.sqrt(mpmath.pi) * mpmath.exp(-x ** 2 / 4)  # noqa: E731
        mass_at = lambda x: x / (2 * g(x))  # noqa: E731
        r0 = mpmath.findroot(lambda x: mpmath.diff(mass_at, x), 3)
        return mass_at(r0), r0


def horizons(mu, digits=40):
    """The roots of f at M = mu sqrt(theta), in units of sqrt(theta), inner then outer."""
    _, r0 = extremal(digits)
    with mpmath.workdps(digits):
        inner = mpmath.findroot(lambda x: lapse(x, mu, digits), (mpmath.mpf("0.3"), r0), solver="anderson")
        outer = mpmath.findroot(lambda x: lapse(x, mu, digits), (r0, 4 * mu + 4), solver="anderson")
        return inner, outer


def charged_extremal(q, digits=40):
    """The least mass with a horizon of the charged hole at charge Q = q sqrt(theta), and the radius of its one
    horizon, in units of sqrt(theta): with M fixed by f = 0 at r, the least of M(r)."""
    with mpmath.workdps(digits):
        q = mpmath.mpf(q)
        c = q ** 2 / mpmath.sqrt(8 * mpmath.pi)

        def mass_at(x):
            g = mpmath.erf(x / 2) - x / mpmath.sqrt(mpmath.pi) * mpmath.exp(-x ** 2 / 4)
            return (x / 2 - c * mpmath.erf(x / mpmath.sqrt(2)) + q ** 2 * mpmath.erf(x / 2) ** 2 / (2 * x)) / g + c

        start = min(mpmath.linspace("0.5", 12, 116), key=mass_at)
        x0 = mpmath.findroot(lambda x: mpmath.diff(mass_at, x), start)
        return mass_at(x0), x0


def five_extremal(digits=40):
    """The least mass with a horizon in five dimensions at theta = 1, with the radius of its one horizon: M(r) =
    3 pi r^2/(8 gamma(2, r^2/4)) is least where q = r^2/4 solves Rizzo's (17) at n = 1, e^q = 1 + q + q^2."""
    with mpmath.workdps(digits):
        q0 = mpmath.findroot(lambda q: mpmath.exp(q) - 1 - q - q ** 2, 2)
        x0 = 2 * mpmath.sqrt(q0)
        return 3 * mpmath.pi * x0 ** 2 / (8 * (1 - (1 + q0) * mpmath.exp(-q0))), x0


# -- the checks ------------------------------------------------------------------------------------
#
# Each chart is held at points, in thirty digits and with no symbolic simplification, and every property is
# run beside a control, a nearby false statement, which has to fail.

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


def _mixed(chart):
    lower = chart.geo.einstein_ll()
    n = len(chart.symbols)
    return [[sum(chart.geo.ginv[i, k] * sp.sympify(lower[k][j]) for k in range(n)) for j in range(n)]
            for i in range(n)]


def _names(chart):
    P = chart.reader.parameters
    return P["M"], P["theta"], P["rho"], P["m"]


def _written(chart, value):
    """A value with every derivative of a held name written by its slopes; the held names, r and theta are then
    independent, so a value that vanishes for every point of them vanishes."""
    return chart.reader.by_rates(sp.sympify(value))


def _fluid(chart, system):
    """Einstein's equations with the chart's source, G^mu_nu = 8 pi T^mu_nu, the off-diagonal parts zero, since
    G^t_t = G^r_r. In four dimensions with no charge, Nicolini, Smailagic and Spallucci's fluid, T = diag(-rho,
    -rho, p_perp, p_perp) with p_perp = -rho (1 - r^2/(4 theta)); with the charge, that fluid of the bare mass with
    the electric force on the smeared charge in its tangential pressure, p_perp = -rho (1 - r^2/(4 theta)) - r rho_e
    E/2, beside Maxwell's stress diag(-1, -1, 1, 1) E^2/(8 pi); in five dimensions Rizzo's fluid, his (7) with
    n = 1, p_perp = -rho (1 - r^2/(6 theta)). The controls are the vacuum and a tangential pressure that has to
    fail: the isotropic p_perp = -rho, the charged fluid's without the electric force, and the four-dimensional one
    in five. The held names are drawn as numbers of their own: with the slopes written out no relation is left."""
    X = chart.symbols
    n = len(X)
    r = X[1]
    M, theta, rho, m = _names(chart)
    P = chart.reader.parameters
    mixed = [[_written(chart, v) for v in row] for row in _mixed(chart)]
    want = sp.zeros(n, n)
    if system == "hyperspherical_five":
        perp = -rho * (1 - r ** 2 / (6 * theta))
        wrong = -rho * (1 - r ** 2 / (4 * theta))
        field = 0
    elif system == "charged":
        E, rho_e = P["E"], P["rho_e"]
        perp = -rho * (1 - r ** 2 / (4 * theta)) - r * rho_e * E / 2
        wrong = -rho * (1 - r ** 2 / (4 * theta))
        field = E ** 2 / (8 * sp.pi)
    else:
        perp = -rho * (1 - r ** 2 / (4 * theta))
        wrong = -rho
        field = 0
    want[0, 0] = want[1, 1] = 8 * sp.pi * (-rho - field)
    for k in range(2, n):
        want[k, k] = 8 * sp.pi * (perp + field)
    for draw in _points(29):
        at = {rho: draw(1, 40, 97), m: draw(1, 40), theta: draw(1, 30), M: draw(1, 40), r: draw(1, 90)}
        at.update({x: draw(2, 30, 11) for x in X if x != r})
        if system == "charged":
            at.update({P["E"]: draw(1, 40, 31), P["rho_e"]: draw(1, 40, 97), P["Q"]: draw(1, 20)})
        for i in range(n):
            for j in range(n):
                _zero((mixed[i][j] - want[i, j]).xreplace(at), f"{system}: G^{i}_{j} = 8 pi T^{i}_{j} of the source")
        _control(mixed[0][0].xreplace(at), f"{system}: G^0_0 = 0 of a vacuum")
        _control((mixed[2][2] - 8 * sp.pi * (wrong + field)).xreplace(at),
                 f"{system}: G^2_2 with the tangential pressure {wrong}")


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
    """The density and mass function are the Gaussian and its integral; M_0, r_0 and the horizons by root-finding;
    the de Sitter core with Lambda = M/(sqrt(pi) theta^(3/2)) and R(0) = 4 Lambda; the mass M far away; and
    Schwarzschild's published chart as theta -> 0, each beside a control that fails."""
    X = chart.symbols
    r = X[1]
    M, theta, rho, m = _names(chart)
    rho_of, m_of = chart.reader.held[rho], chart.reader.held[m]
    for draw in _points(31):
        at = {M: draw(3, 40), theta: draw(1, 30), r: draw(1, 90)}
        _zero((rho_of - density(r, M, theta)).subs(at), "rho is M e^(-r^2/(4 theta))/(4 pi theta)^(3/2)")
        _zero((m_of - mass(r, M, theta)).subs(at), "m is the integral of 4 pi r^2 rho from the centre")
        _zero((sp.diff(m_of, r) - 4 * sp.pi * r ** 2 * rho_of).subs(at), "dm/dr = 4 pi r^2 rho")
        _control((sp.diff(m_of, r) - 4 * sp.pi * r ** 2 * rho_of / 2).subs(at), "dm/dr = 2 pi r^2 rho")
    g = chart.geo.g
    if vm_norm(g[0, 0] + 1 - 2 * m / r) != 0 or vm_norm(g[1, 1] * (1 - 2 * m / r) - 1) != 0:
        raise AssertionError(f"{METRIC}: the static chart is not -f dt^2 + dr^2/f with f = 1 - 2m/r")
    # The extremal hole: f = df/dr = 0 at r_0 for M = M_0, two horizons above it and none below.
    mu0, x0 = extremal()
    _zero(sp.Float(str(mu0), 40) - sp.Float(M0, 40), "M_0 = 1.904119075627 sqrt(theta)", sp.Float("1e-12"))
    _zero(sp.Float(str(x0), 40) - sp.Float(R0, 40), "r_0 = 3.022437112655 sqrt(theta)", sp.Float("1e-12"))
    _zero(sp.Float(str(lapse(x0, mu0)), 40), "f(r_0) = 0 at M_0", sp.Float("1e-30"))
    _control(sp.Float(str(lapse(3, mu0)), 40), "f(3 sqrt(theta)) = 0 at M_0", sp.Float("1e-12"))
    with mpmath.workdps(40):
        least = min(lapse(x, "1.8") for x in mpmath.linspace("0.5", 8, 200))
    if least <= 0:
        raise AssertionError(f"{METRIC}: f has a root at M = 1.8 sqrt(theta), below M_0")
    inner, outer = horizons(3)
    _zero(sp.Float(str(inner), 40) - sp.Float("1.6026", 40), "r_- = 1.6026 sqrt(theta) at M = 3 sqrt(theta)", sp.Float("1e-4"))
    _zero(sp.Float(str(outer), 40) - sp.Float("5.9973", 40), "r_+ = 5.9973 sqrt(theta) at M = 3 sqrt(theta)", sp.Float("1e-4"))
    # The de Sitter core and the mass far away, at theta = 1 and M = 3.
    one = {theta: 1, M: 3}
    small = sp.Rational(1, 10 ** 4)
    core = (2 * m_of / r ** 3).subs({**one, r: small})
    _zero(core - 1 / sp.sqrt(sp.pi), "1 - f = Lambda r^2/3 at the centre, Lambda = M/(sqrt(pi) theta^(3/2))",
          sp.Float("1e-6"))
    _control(core - 3 / sp.sqrt(sp.pi), "1 - f = Lambda r^2 at the centre", sp.Float("1e-6"))
    centre = 32 * sp.pi * rho_of.subs({**one, r: 0})
    _zero(centre - 4 * 3 / sp.sqrt(sp.pi), "R(0) = 4 Lambda = 4M/(sqrt(pi) theta^(3/2))")
    # Points are chosen so that e^(-r^2/(4 theta)) stays above 1e-250: a smaller one sends sympy's evaluation
    # to the precision of its exponent, millions of digits at theta = 1e-6.
    _zero((m_of - M).subs({**one, r: 40}), "m = M far away", sp.Float("1e-30"))
    # Schwarzschild's published chart as theta -> 0, where m -> M at every fixed r: at theta = 1/400 and r from 2.3 to 4.6
    # the difference is below 1e-200 and evaluates in under a second.
    there_tt, reader, names = _published("schwarzschild", "spherical")
    lapse_written = -(1 - 2 * m_of / r)
    for draw in _points(37):
        mass_value, radius = draw(3, 40), draw(30, 60)
        same = {reader.symbol[names[1]]: radius}
        for key in reader.parameters:
            same[reader.parameters[key]] = 2 * mass_value
        here = {M: mass_value, theta: sp.Rational(1, 400), r: radius}
        there = there_tt.subs(same)
        _zero(lapse_written.subs(here) - there, "Schwarzschild's published g_tt as theta -> 0", sp.Float("1e-20"))
        _control(lapse_written.subs({**here, theta: 1}) - there, "Schwarzschild's published g_tt at theta = 1",
                 sp.Float("1e-20"))


def _charged(chart):
    """Ansoldi, Nicolini, Smailagic and Spallucci's charged hole: rho_e is the Gaussian charge of their (1), E their
    field (5) through the incomplete gamma function, and 1 - 2m/r their g00 of (13), each held at points to the
    written definition, with the bare mass of their (7) as the control; the extremal mass is M_0 at Q = 0 and grows
    with Q; the core has Lambda = (M - Q^2/sqrt(8 pi theta))/(sqrt(pi) theta^(3/2)); m -> M - Q^2/(2r) far away;
    and Reissner and Nordstrom's published chart as theta -> 0."""
    X = chart.symbols
    r = X[1]
    M, theta, rho, m = _names(chart)
    P = chart.reader.parameters
    Q, E, rho_e = P["Q"], P["E"], P["rho_e"]
    held = chart.reader.held
    rho_of, m_of, E_of, rho_e_of = held[rho], held[m], held[E], held[rho_e]
    g32 = lambda x: sp.lowergamma(sp.Rational(3, 2), x)  # noqa: E731
    g12 = lambda x: sp.lowergamma(sp.Rational(1, 2), x)  # noqa: E731
    for draw in _points(47):
        at = {M: draw(3, 40), theta: draw(1, 30), r: draw(1, 90), Q: draw(1, 30)}
        R, T, q, mu = at[r], at[theta], at[Q], at[M]
        _zero(rho_e_of.subs(at) - q * sp.exp(-R ** 2 / (4 * T)) / (4 * sp.pi * T) ** sp.Rational(3, 2),
              "rho_e is Q e^(-r^2/(4 theta))/(4 pi theta)^(3/2), their (1)")
        _zero(E_of.subs(at) - 2 * q / (sp.sqrt(sp.pi) * R ** 2) * g32(R ** 2 / (4 * T)), "E is their (5)")
        F = g12(R ** 2 / (4 * T)) ** 2 - R / sp.sqrt(2 * T) * g12(R ** 2 / (2 * T))
        theirs = (1 - 4 * mu / (sp.sqrt(sp.pi) * R) * g32(R ** 2 / (4 * T))
                  + q ** 2 / (sp.pi * R ** 2) * (F + sp.sqrt(2 / T) * R * g32(R ** 2 / (4 * T))))
        _zero((1 - 2 * m_of / r).subs(at) - theirs, "1 - 2m/r is their g00 of (13)")
        bare = 1 - 4 * mu / (sp.sqrt(sp.pi) * R) * g32(R ** 2 / (4 * T)) + q ** 2 / (sp.pi * R ** 2) * F
        _control((1 - 2 * m_of / r).subs(at) - bare, "1 - 2m/r is their (6) with the bare mass M")
        _zero(rho_of.subs(at) - (mu - q ** 2 / sp.sqrt(8 * sp.pi * T)) * sp.exp(-R ** 2 / (4 * T))
              / (4 * sp.pi * T) ** sp.Rational(3, 2), "rho is the Gaussian of the bare mass M - Q^2/sqrt(8 pi theta)")
    g = chart.geo.g
    if vm_norm(g[0, 0] + 1 - 2 * m / r) != 0 or vm_norm(g[1, 1] * (1 - 2 * m / r) - 1) != 0:
        raise AssertionError(f"{METRIC}: the charged chart is not -f dt^2 + dr^2/f with f = 1 - 2m/r")
    # The extremal mass: M_0 at Q = 0, growing with Q, and two horizons above it.
    least = [charged_extremal(q)[0] for q in (0, 1, 2, 3)]
    _zero(sp.Float(str(least[0]), 40) - sp.Float(M0, 40), "the charged extremal mass is M_0 at Q = 0", sp.Float("1e-12"))
    if not least[0] < least[1] < least[2] < least[3]:
        raise AssertionError(f"{METRIC}: the extremal mass does not grow with Q: {least}")
    _control(sp.Float(str(least[1]), 40) - sp.Float(M0, 40), "the extremal mass at Q = sqrt(theta) is M_0",
             sp.Float("1e-12"))
    # The core, the mass far away and Reissner and Nordstrom as theta -> 0, at theta = 1, M = 3 and Q = 1.
    one = {theta: 1, M: 3, Q: 1}
    small = sp.Rational(1, 10 ** 4)
    core = (2 * m_of / r ** 3).subs({**one, r: small})
    Lambda = (3 - 1 / sp.sqrt(8 * sp.pi)) / sp.sqrt(sp.pi)
    _zero(core - Lambda / 3, "1 - f = Lambda r^2/3 at the centre, Lambda = (M - Q^2/sqrt(8 pi theta))/(sqrt(pi) "
          "theta^(3/2))", sp.Float("1e-6"))
    _control(core - 3 / (3 * sp.sqrt(sp.pi)), "1 - f = Lambda r^2/3 at the centre with Lambda = M/(sqrt(pi) "
             "theta^(3/2))", sp.Float("1e-6"))
    _zero((m_of - 3 + sp.Rational(1, 2 * 40)).subs({**one, r: 40}), "m = M - Q^2/(2r) far away", sp.Float("1e-30"))
    _control((m_of - 3).subs({**one, r: 40}), "m = M far away", sp.Float("1e-30"))
    _zero((E_of - 1 / r ** 2).subs({**one, r: 40}), "E = Q/r^2 far away", sp.Float("1e-30"))
    # At theta = 1/400 and r from 1.5 to 3 the arguments squared stay under 1800, and the differences under 1e-90.
    there_tt, reader, names = _published("rn_metric", "spherical")
    lapse_written = -(1 - 2 * m_of / r)
    for draw in _points(53):
        mass_value, charge, radius = draw(3, 40), draw(1, 20), draw(20, 39)
        same = {reader.symbol[names[1]]: radius, reader.parameters["r_s"]: 2 * mass_value,
                reader.parameters["r_q"]: charge}
        here = {M: mass_value, Q: charge, theta: sp.Rational(1, 400), r: radius}
        there = there_tt.subs(same)
        _zero(lapse_written.subs(here) - there, "Reissner and Nordstrom's published g_tt as theta -> 0",
              sp.Float("1e-20"))
        _control(lapse_written.subs({**here, theta: 1}) - there,
                 "Reissner and Nordstrom's published g_tt at theta = 1", sp.Float("1e-20"))


def _five(chart):
    """Rizzo's hole at n = 1: rho is his Gaussian (4), m = M gamma(2, r^2/(4 theta)) with dm/dr = 2 pi^2 r^3 rho, and
    1 - 8m/(3 pi r^2) his 1 - A of (11) with 8 pi G = 1; the least mass, at e^q = 1 + q + q^2, against his m >~ 400
    at y = n = 1; the core with Lambda = M/(2 pi theta^2); and Tangherlini's published chart as theta -> 0."""
    X = chart.symbols
    r = X[1]
    M, theta, rho, m = _names(chart)
    rho_of, m_of = chart.reader.held[rho], chart.reader.held[m]
    for draw in _points(59):
        at = {M: draw(3, 40), theta: draw(1, 30), r: draw(1, 90)}
        R, T, mu = at[r], at[theta], at[M]
        _zero(rho_of.subs(at) - mu * sp.exp(-R ** 2 / (4 * T)) / (4 * sp.pi * T) ** 2,
              "rho is M e^(-r^2/(4 theta))/(4 pi theta)^2, his (4) at n = 1")
        _zero(m_of.subs(at) - mu * sp.lowergamma(2, R ** 2 / (4 * T)), "m is M gamma(2, r^2/(4 theta))")
        _zero((sp.diff(m_of, r) - 2 * sp.pi ** 2 * r ** 3 * rho_of).subs(at), "dm/dr = 2 pi^2 r^3 rho")
        _control((sp.diff(m_of, r) - 4 * sp.pi * r ** 2 * rho_of).subs(at), "dm/dr = 4 pi r^2 rho")
        his = mu / (3 * sp.pi ** 2 * R ** 2) * 8 * sp.pi * sp.lowergamma(2, R ** 2 / (4 * T))
        _zero((8 * m_of / (3 * sp.pi * r ** 2)).subs(at) - his, "8m/(3 pi r^2) is his A of (11) with 8 pi G = 1")
        _control((2 * m_of / r ** 2).subs(at) - his, "2m/r^2 is his A of (11)")
    g = chart.geo.g
    f = 1 - 8 * m / (3 * sp.pi * r ** 2)
    if vm_norm(g[0, 0] + f) != 0 or vm_norm(g[1, 1] * f - 1) != 0:
        raise AssertionError(f"{METRIC}: the chart in five dimensions is not -f dt^2 + dr^2/f")
    # The least mass, at theta = 1: f = 0 at the radius of its one horizon, no horizon below it, and his m >~ 400
    # at y = n = 1, where M_* = (8 pi)^(-1/3) and theta = 1/M_*^2, so his m = M/M_* = 8 pi times the least M at
    # theta = 1.
    least, x0 = five_extremal()
    with mpmath.workdps(40):
        f5 = lambda x, mu: 1 - 8 * mu * (1 - (1 + x ** 2 / 4) * mpmath.exp(-x ** 2 / 4)) / (3 * mpmath.pi * x ** 2)  # noqa: E731
        _zero(sp.Float(str(f5(x0, least)), 40), "f = 0 at the least mass in five dimensions", sp.Float("1e-30"))
        below = min(f5(x, least * mpmath.mpf("0.95")) for x in mpmath.linspace("0.5", 12, 300))
        his = 8 * mpmath.pi * least
    if below <= 0:
        raise AssertionError(f"{METRIC}: f has a root in five dimensions below the least mass")
    _zero(sp.Float(str(his), 40) - 400, "Rizzo's least mass m >~ 400 at y = n = 1, to within 5", sp.Float(5))
    _control(sp.Float(str(least), 40) - 400, "the least mass at theta = 1 is his 400", sp.Float(5))
    one = {theta: 1, M: 3}
    small = sp.Rational(1, 10 ** 4)
    core = (8 * m_of / (3 * sp.pi * r ** 4)).subs({**one, r: small})
    _zero(core - 3 / (2 * sp.pi) / 6, "1 - f = Lambda r^2/6 at the centre, Lambda = M/(2 pi theta^2)", sp.Float("1e-6"))
    _control(core - 3 / (2 * sp.pi) / 3, "1 - f = Lambda r^2/3 at the centre", sp.Float("1e-6"))
    _zero((m_of - 3).subs({**one, r: 40}), "m = M far away", sp.Float("1e-30"))
    there_tt, reader, names = _published("tangherlini", "spherical")
    lapse_written = -f.subs(m, m_of)
    for draw in _points(61):
        mass_value, radius = draw(3, 40), draw(30, 60)
        same = {reader.symbol[names[1]]: radius, reader.parameters["r_h"]: sp.sqrt(8 * mass_value / (3 * sp.pi))}
        here = {M: mass_value, theta: sp.Rational(1, 400), r: radius}
        there = there_tt.subs(same)
        _zero(lapse_written.subs(here) - there, "Tangherlini's published g_tt as theta -> 0", sp.Float("1e-20"))
        _control(lapse_written.subs({**here, theta: 1}) - there, "Tangherlini's published g_tt at theta = 1",
                 sp.Float("1e-20"))


def vm_norm(value):
    import verify_metrics as vm
    return vm.norm(value)


def _pulled(chart, system):
    """The null chart is the static one pulled back along dt = dv - dr/f or dt = du + dr/f, at points."""
    import chart_printer as cp
    X = chart.symbols
    r = X[1]
    M, theta, rho, m = _names(chart)
    static = cp.Chart(COORDS["static"], PARAMETERS["static"], LINES["static"], held=HELD[(METRIC, "static")])
    rename = {static.reader.parameters[n]: chart.reader.parameters[n] for n in static.reader.parameters}
    rename.update(dict(zip(static.symbols, X)))
    g = sp.Matrix(static.geo.g).subs(rename, simultaneous=True)
    f = 1 - 2 * m / r
    sign = -1 if system == "eddington_finkelstein_ingoing" else 1
    J = sp.eye(4)
    J[0, 1] = sign / f
    pulled = J.T * g * J
    for draw in _points(41 if sign < 0 else 43, 4):
        at = {x: draw(2, 30, 11) for x in X}
        at.update({m: draw(1, 40, 17), rho: draw(1, 40, 97), theta: draw(1, 30), M: draw(3, 40)})
        for i in range(4):
            for j in range(4):
                _zero((pulled[i, j] - chart.geo.g[i, j]).xreplace(at), f"{system}: the static chart pulled back, slot {i}{j}")
        _control((-pulled[0, 1] - chart.geo.g[0, 1]).xreplace(at), f"{system}: the cross term with its sign reversed")


def chart_check(chart, system):
    _fluid(chart, system)
    if system == "static":
        _static(chart)
    elif system == "charged":
        _charged(chart)
    elif system == "hyperspherical_five":
        _five(chart)
    else:
        _pulled(chart, system)
