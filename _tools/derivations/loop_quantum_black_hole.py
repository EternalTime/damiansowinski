"""The charts of the loop quantum black hole: Modesto's semiclassical metric, Int. J. Theor. Phys. 49, 1649
(2010), arXiv:0811.2196, in the normalisation of Modesto and Premont-Schwarz, Phys. Rev. D 80, 064041 (2009),
arXiv:0905.3170, their (3) and (4), and of Alesci and Modesto, Gen. Relativ. Gravit. 46, 1656 (2014),
arXiv:1101.5792, their (2):

    ds^2 = -G c^2 dt^2 + dr^2/F + H dOmega^2,
    G = (r - r_+)(r - r_-)(r + r_star)^2/(r^4 + a_0^2),  F = (r - r_+)(r - r_-) r^4/((r + r_star)^2 (r^4 + a_0^2)),
    H = r^2 + a_0^2/r^2,  r_+ = 2m,  r_- = 2m P^2,  r_star = 2m P.

Every chart is in the signature (-,+,+,+) and is written in m, P and a_0 alone, so that each printed value is a
rational function of r and the three parameters:

    static                          the chart (t, r, theta, phi) of the 2009 article's (3);
    eddington_finkelstein_ingoing   the same in the advanced time v, dv = c dt + dr/S with
                                    S = sqrt(FG) = (r - r_+)(r - r_-) r^2/(r^4 + a_0^2), Alesci and Modesto's (10);
    eddington_finkelstein_outgoing  the same in the retarded time u, du = c dt - dr/S, their (48).

Since G/F = (1 + r_star/r)^4, the cross term of both null charts is 2(1 + 2mP/r)^2 dv dr, with the sign of the
outgoing chart reversed. The metric is effective: it solves no vacuum field equations, and its Einstein tensor
is the effective stress, which Hossenfelder, Modesto and Premont-Schwarz print in the appendix of Phys. Rev. D 81,
044036 (2010), arXiv:0912.1823, as their (19). chart_check holds each chart at points to that tensor, to the
horizons and surface gravities of Alesci and Modesto's (22), to the mass far away and the least sphere, to the
self-duality r -> a_0/r of the 2009 article, and to Schwarzschild's published chart at P = a_0 = 0, and runs
beside each a control that has to fail. loop_quantum_black_hole.md beside this file records each step.
"""
import random

import sympy as sp

METRIC = "loop_quantum_black_hole"
CHARTS = ("static", "eddington_finkelstein_ingoing", "eddington_finkelstein_outgoing")
NAMES = {"static": "Static Spherical", "eddington_finkelstein_ingoing": "Ingoing Eddington-Finkelstein",
         "eddington_finkelstein_outgoing": "Outgoing Eddington-Finkelstein"}
COORDS = {"static": ["t", "r", "\\theta", "\\phi"], "eddington_finkelstein_ingoing": ["v", "r", "\\theta", "\\phi"],
          "eddington_finkelstein_outgoing": ["u", "r", "\\theta", "\\phi"]}
PARAMETERS = ["m", "P", "a_0"]
SPHERE = "\\left(r^2 + \\dfrac{a_0^2}{r^2}\\right)\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"
LAPSE = "\\dfrac{\\left(r - 2m\\right)\\left(r - 2mP^2\\right)\\left(r + 2mP\\right)^2}{r^4 + a_0^2}"
RADIAL = "\\dfrac{\\left(r + 2mP\\right)^2\\left(r^4 + a_0^2\\right)}{r^4\\left(r - 2m\\right)\\left(r - 2mP^2\\right)}"
CROSS = "\\left(1 + \\dfrac{2mP}{r}\\right)^2"
LINES = {
    "static": "ds^2 = -" + LAPSE + "<c2>dt^2 + " + RADIAL + "dr^2 + " + SPHERE,
    "eddington_finkelstein_ingoing": "ds^2 = -" + LAPSE + "dv^2 + 2" + CROSS + "dv\\,dr + " + SPHERE,
    "eddington_finkelstein_outgoing": "ds^2 = -" + LAPSE + "du^2 - 2" + CROSS + "du\\,dr + " + SPHERE,
}
REALS = " \\in (-\\infty, \\infty)"
MARKS = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)",
         "r = r_+ \\;\\text{(the outer horizon)}", "r = r_- \\;\\text{(the inner horizon)}",
         "r = \\sqrt{a_0} \\;\\text{(the least sphere)}",
         "r \\to 0 \\;\\text{(a second flat region, at an infinite distance)}"]
DOMAINS = {s: [COORDS[s][0] + REALS, "r \\in (0, \\infty)"] + MARKS for s in CHARTS}
_DIMS = {"t": "T", "v": "L", "u": "L", "r": "L", "\\theta": "1", "\\phi": "1", "m": "L", "P": "1", "a_0": "L^2"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + PARAMETERS} for s in CHARTS}
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    import verify_metrics as vm

    coords = COORDS[system]
    probe = vm.Reader(coords, PARAMETERS, ())
    r, P = probe.symbol["r"], probe.parameters
    m, p, a0 = P["m"], P["P"], P["a_0"]
    return {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": PARAMETERS,
                       "line_element": LINES[system].replace("<c2>", "c^2")},
            "chart_line_element": LINES[system].replace("<c2>", ""),
            # A product is written as the line element writes it, the mass before the polymeric function and
            # both before the radius, 2mP^2, and a sum by falling powers of r.
            "printer": {"lead": [r, m, p, a0], "factors": [m, p, a0, r], "flip": False},
            "kretschmann_text": kretschmann_text,
            "check": lambda chart: chart_check(chart, system)}


_KRETSCHMANN = {}


def kretschmann_text(_chart):
    """The Kretschmann scalar as the sum of squares of the four distinct curvature components of the static chart,
    K = 4(R^tr_tr)^2 + 8(R^t theta_t theta)^2 + 8(R^r theta_r theta)^2 + 4(R^theta phi_theta phi)^2, each component a
    factored fraction whose numerator is grouped by the monomials in r, m and a_0 with each coefficient, a polynomial in
    P, factored, as m r^10 (P - 1)^2. The expanded scalar is 3,923 characters, this form 1,475. The same text serves the
    three charts, which share the scalar; print_charts reads it back against each chart's own."""
    if "text" not in _KRETSCHMANN:
        import chart_printer as cp
        import sympy as sp
        import verify_metrics as vm
        probe = vm.Reader(COORDS["static"], PARAMETERS, ())
        r, P = probe.symbol["r"], probe.parameters
        options = {"lead": [r, P["m"], P["P"], P["a_0"]], "factors": [P["m"], P["P"], P["a_0"], r], "flip": False,
                   "collect": lambda poly, printer: cp.collect_by(poly, [r, P["m"], P["a_0"]], printer)}
        chart = cp.Chart(COORDS["static"], PARAMETERS, LINES["static"].replace("<c2>", ""), printer_options=options)
        theta = chart.reader.symbol["\\theta"]
        low, inverse = chart.geo.riemann_llll(), chart.geo.ginv

        def component(a, b):
            value = low[a][b][a][b] if isinstance(low, list) else low[a, b, a, b]
            value = sp.factor(sp.together(sp.sympify(value) * inverse[a, a] * inverse[b, b]))
            return sp.factor(value.subs(theta, sp.pi / 2)) if value.has(theta) else value
        texts = [chart.text(component(a, b)) for a, b in ((0, 1), (0, 2), (1, 2), (2, 3))]
        _KRETSCHMANN["text"] = ("4\\left(" + texts[0] + "\\right)^2 + 8\\left(" + texts[1] + "\\right)^2 + 8\\left("
                                + texts[2] + "\\right)^2 + 4\\left(" + texts[3] + "\\right)^2")
    return _KRETSCHMANN["text"]


# -- the closed forms the checks hold the charts to ----------------------------------------------------

def functions(r, m, p, a0):
    """G, F and H of Alesci and Modesto's (2), with r_+ = 2m, r_- = 2mP^2 and r_star = 2mP."""
    rp, rm, rs = 2 * m, 2 * m * p ** 2, 2 * m * p
    G = (r - rp) * (r - rm) * (r + rs) ** 2 / (r ** 4 + a0 ** 2)
    F = (r - rp) * (r - rm) * r ** 4 / ((r + rs) ** 2 * (r ** 4 + a0 ** 2))
    H = r ** 2 + a0 ** 2 / r ** 2
    return G, F, H


def stress(r, m, p, a0):
    """The mixed Einstein tensor G^v_v = G^t_t, G^r_r and G^theta_theta = G^phi_phi, Hossenfelder, Modesto and
    Premont-Schwarz's (19), in r_+, r_- and r_star = r_*."""
    rp, rm, rs = 2 * m, 2 * m * p ** 2, 2 * m * p
    vv = r ** 2 / ((a0 ** 2 + r ** 4) ** 3 * (r + rs) ** 3) * (
        2 * a0 ** 2 * r ** 4 * (r + rs) * (6 * r ** 2 + 7 * rm * rp - 7 * r * (rm + rp) - 2 * r * rs - rs ** 2)
        - a0 ** 4 * (-rm * rp * rs + rs ** 3 + 2 * r ** 2 * (rm + rp + 2 * rs) + 3 * r * (-rm * rp + rs ** 2))
        - r ** 8 * (-rm * rp * rs + rs ** 3 + r * (rm * rp + 2 * (rm + rp) * rs + 3 * rs ** 2)))
    rr = -r ** 2 / ((a0 ** 2 + r ** 4) ** 3 * (r + rs) ** 3) * (
        2 * a0 ** 2 * r ** 4 * (r + rs) * (-rm * rp + rs ** 2 + r * (rm + rp + 2 * rs))
        + a0 ** 4 * (4 * r ** 3 - 2 * r ** 2 * (rm + rp - 2 * rs) - rm * rp * rs + rs ** 3 + r * (rm * rp + 3 * rs ** 2))
        + r ** 8 * (4 * r ** 2 * rs + 3 * rm * rp * rs + rs ** 3 + r * (rm * rp - 2 * (rm + rp) * rs + 3 * rs ** 2)))
    across = r ** 3 / ((a0 ** 2 + r ** 4) ** 3 * (r + rs) ** 4) * (
        r ** 7 * (r ** 2 * rm * rp + r * (2 * r ** 2 + 6 * rm * rp - 3 * r * (rm + rp)) * rs + (r - 2 * rm) * (r - 2 * rp) * rs ** 2)
        + 2 * a0 ** 2 * r ** 4 * (r ** 2 * (rm + rp) + (rm + rp) * rs ** 2 + r * (rm - rs) * (-rp + rs))
        + a0 ** 4 * (4 * r ** 3 - 2 * r ** 2 * (rm + rp - 3 * rs) + 2 * rm * rp * rs + r * (rm * rp - 3 * (rm + rp) * rs + rs ** 2)))
    return vv, rr, across


def surface_gravities(m, p, a0):
    """Alesci and Modesto's (22), kappa_+ and kappa_-, per unit length."""
    return (4 * m ** 3 * (1 - p ** 2) / (16 * m ** 4 + a0 ** 2),
            4 * m ** 3 * p ** 4 * (1 - p ** 2) / (16 * m ** 4 * p ** 8 + a0 ** 2))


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
    return [[sum(chart.geo.ginv[i, k] * sp.sympify(lower[k][j]) for k in range(4)) for j in range(4)]
            for i in range(4)]


def _parameters(chart):
    P = chart.reader.parameters
    return P["m"], P["P"], P["a_0"]


def _stress(chart, system):
    """The mixed Einstein tensor is Hossenfelder, Modesto and Premont-Schwarz's (19) in every chart; in the null
    charts G^v_r = (G^r_r - G^v_v)/S and G^u_r = (G^u_u - G^r_r)/S, with S = sqrt(FG), and G^r_v = G^r_u = 0. The
    control is the vacuum, G^mu_nu = 0, which has to fail."""
    X = chart.symbols
    r = X[1]
    m, p, a0 = _parameters(chart)
    mixed = _mixed(chart)
    vv, rr, across = stress(r, m, p, a0)
    G, F, _H = functions(r, m, p, a0)
    S = (r - 2 * m) * (r - 2 * m * p ** 2) * r ** 2 / (r ** 4 + a0 ** 2)
    want = sp.zeros(4, 4)
    want[0, 0], want[1, 1], want[2, 2], want[3, 3] = vv, rr, across, across
    if system == "eddington_finkelstein_ingoing":
        want[0, 1] = (rr - vv) / S
    if system == "eddington_finkelstein_outgoing":
        want[0, 1] = (vv - rr) / S
    for draw in _points(25):
        at = {m: draw(3, 40), p: draw(1, 12, 17), a0: draw(1, 20), r: draw(1, 90), X[2]: draw(2, 30, 11),
              X[0]: draw(1, 9), X[3]: draw(1, 9)}
        for i in range(4):
            for j in range(4):
                _zero((sp.sympify(mixed[i][j]) - want[i, j]).subs(at), f"{system}: G^{i}_{j} against their (19)")
        _control(sp.sympify(mixed[0][0]).subs(at), f"{system}: G^0_0 = 0 of a vacuum")
        _control(sp.sympify(mixed[2][2]).subs(at), f"{system}: G^2_2 = 0 of a vacuum")


def _static(chart):
    """The horizons r_+ = 2m and r_- = 2mP^2, Alesci and Modesto's surface gravities (22), the mass far away,
    the least sphere at r = sqrt(a_0) with area 8 pi a_0, the self-duality r -> a_0/r of the 2009 article, and
    Schwarzschild's published chart at P = a_0 = 0, each beside a control that fails."""
    X = chart.symbols
    r = X[1]
    m, p, a0 = _parameters(chart)
    g, ginv = chart.geo.g, chart.geo.ginv
    G, F, H = -g[0, 0], ginv[1, 1], g[2, 2]
    for draw in _points(52):
        at = {m: draw(3, 40), p: draw(1, 12, 17), a0: draw(1, 20), X[2]: draw(2, 30, 11)}
        for root, name in ((2 * m, "r_+ = 2m"), (2 * m * p ** 2, "r_- = 2mP^2")):
            _zero(G.subs(r, root).subs(at), f"g_tt at {name}")
            _zero(F.subs(r, root).subs(at), f"g^rr at {name}")
        _control(G.subs(r, 2 * m * p).subs(at), "g_tt = 0 at r = 2mP")
        _control(F.subs(r, 2 * m * (1 + p) ** 2).subs(at), "g^rr = 0 at the radius 2m(1 + P)^2 of the mass far away")
        kp, km = surface_gravities(m, p, a0)
        kappa = sp.sqrt(sp.diff(G, r) * sp.diff(F, r)) / 2
        _zero((kappa.subs(r, 2 * m) - kp).subs(at), "kappa_+ against Alesci and Modesto's (22)")
        _zero((kappa.subs(r, 2 * m * p ** 2) - km).subs(at), "kappa_- against Alesci and Modesto's (22)")
        _control((kappa.subs(r, 2 * m) - 1 / (4 * m)).subs(at), "kappa_+ = 1/(4m) of Schwarzschild's horizon")
        far = {**at, r: sp.Integer(10) ** 40}
        _zero(((1 - F) * r).subs(far) - (2 * m * (1 + p) ** 2).subs(at), "the mass m(1 + P)^2 in g^rr far away",
              sp.Float("1e-30"))
        _zero(((1 - G) * r).subs(far) - (2 * m * (1 - p) ** 2).subs(at), "the term 2m(1 - P)^2/r of g_tt far away",
              sp.Float("1e-30"))
        _control(((1 - F) * r).subs(far) - (2 * m).subs(at), "the mass m in g^rr far away", sp.Float("1e-30"))
        least = {**at, r: sp.sqrt(at[a0])}
        _zero(sp.diff(H, r).subs(least), "dH/dr = 0 at r = sqrt(a_0)")
        _zero((H - 2 * a0).subs(least), "H = 2 a_0 at r = sqrt(a_0)")
        _control(sp.diff(H, r).subs({**at, r: sp.Rational(11, 10) * sp.sqrt(at[a0])}), "dH/dr = 0 at r = 1.1 sqrt(a_0)")
        # Self-duality: with R = a_0/r, m' = a_0/(4 m P^2) and c dt' = (r_star^2/a_0) c dt, the metric is unchanged.
        x = draw(1, 90)
        here = {**at, r: x}
        mm = a0 / (4 * m * p ** 2)
        there = {**at, r: at[a0] / x, m: mm.subs(at)}
        scale = ((2 * m * p) ** 2 / a0).subs(at)
        _zero(G.subs(here) - G.subs(there) * scale ** 2, "self-duality of g_tt")
        _zero(F.subs(here) - F.subs(there) * x ** 4 / at[a0] ** 2, "self-duality of g_rr")
        _zero(H.subs(here) - H.subs(there), "self-duality of the spheres")
        _control(G.subs(here) - G.subs({**there, m: at[m]}) * scale ** 2, "self-duality with m' = m")
    import json
    import verify_metrics as vm
    data = json.loads((vm.METRICS_DIR / "schwarzschild.json").read_text(encoding="utf-8"))
    published = next(c for c in data["coordinates"] if c["coords"][:2] == ["t", "r"])
    reader = vm.Reader(published["coords"], [q["symbol"] for q in published["parameters"]], ())
    values = {tuple(e["indices"]): e["value"] for e in published["metric_components"]}
    names = published["coords"]
    for draw in _points(53):
        mass, radius, angle = draw(3, 40), draw(1, 90), draw(2, 30, 11)
        same = {reader.symbol[names[1]]: radius, reader.symbol[names[2]]: angle}
        for key in reader.parameters:
            same[reader.parameters[key]] = 2 * mass
        here = {m: mass, p: 0, a0: 0, r: radius, X[2]: angle}
        for i in range(4):
            there = reader(values.get((names[i], names[i]), "0")).subs(same)
            _zero(g[i, i].subs(here) - there, f"Schwarzschild's published metric at P = a_0 = 0, slot {i}{i}")
        _control(g[0, 0].subs({**here, p: sp.Rational(1, 7)}) - reader(values[(names[0], names[0])]).subs(same),
                 "Schwarzschild's published metric at P = 1/7")


def _pulled(chart, system):
    """The null chart is the static one pulled back along c dt = dv - dr/S or c dt = du + dr/S, at points."""
    import chart_printer as cp
    X = chart.symbols
    r = X[1]
    m, p, a0 = _parameters(chart)
    static = cp.Chart(COORDS["static"], PARAMETERS, LINES["static"].replace("<c2>", ""))
    rename = {static.reader.parameters[n]: chart.reader.parameters[n] for n in static.reader.parameters}
    rename.update(dict(zip(static.symbols, X)))
    g = sp.Matrix(static.geo.g).subs(rename, simultaneous=True)
    S = (r - 2 * m) * (r - 2 * m * p ** 2) * r ** 2 / (r ** 4 + a0 ** 2)
    sign = -1 if system == "eddington_finkelstein_ingoing" else 1
    J = sp.eye(4)
    J[0, 1] = sign / S
    pulled = J.T * g * J
    for draw in _points(61 if sign < 0 else 62, 4):
        at = {x: draw(2, 30, 11) for x in X}
        at.update({m: draw(3, 40), p: draw(1, 12, 17), a0: draw(1, 20)})
        for i in range(4):
            for j in range(4):
                _zero((pulled[i, j] - chart.geo.g[i, j]).subs(at), f"{system}: the static chart pulled back, slot {i}{j}")
        wrong = J.T * g * J
        wrong[0, 1] = wrong[1, 0] = wrong[0, 1] * (1 + p) ** 2
        _control((wrong[0, 1] - chart.geo.g[0, 1]).subs(at), f"{system}: the cross term with (1 + P)^2 for (1 + 2mP/r)^2")


def chart_check(chart, system):
    _stress(chart, system)
    if system == "static":
        _static(chart)
    else:
        _pulled(chart, system)
