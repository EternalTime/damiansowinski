"""The metrics that sound obeys in the condensates of Garay, Anglin, Cirac and Zoller and that long waves obey on the
shallow water of Schutzhold and Unruh, in seven charts. None solves a field equation of gravity: each follows by
algebra from a flow, its velocity v and the local speed of the waves, c_s.

    ring         Garay and coauthors, gr-qc/0002015, the display after their equation 1, with its units back in;
    ring_static  the same with the time of Barcelo and coauthors, gr-qc/0408022, equations 3.8 and 3.10;
    sink         Garay and coauthors, gr-qc/0005131, section IV A, the rise of the speed of sound on one side;
    condensate   Barcelo, Liberati and Visser, gr-qc/0011026, equation 47, for a flow along one line;
    channel      Schutzhold and Unruh, gr-qc/0205099, equation 38, as Euve and coauthors, 1806.05539, equation 1;
    tank         Schutzhold and Unruh, equation 49, with the slope of the bottom kept;
    flat_bottom  Schutzhold and Unruh, equations 44 to 48 over a flat bottom, and Richartz and coauthors, 1411.1662,
                 equation 21.

X, gamma and s are held, each with its first derivative. sound_horizons.md beside this file records each chart's
source, the flow it is computed from, the checks and every drawing decision.
"""
import random

import mpmath as mp
import sympy as sp

METRIC = "sound_horizons"
CHARTS = ("ring", "ring_static", "sink", "condensate", "channel", "tank", "flat_bottom")
NAMES = {"ring": "Ring", "ring_static": "Ring, Static Time", "sink": "Sink", "condensate": "Condensate",
         "channel": "Channel", "tank": "Tank of Constant Depth", "flat_bottom": "Flat Bottom"}
COORDS = {"ring": ["t", "\\theta"], "ring_static": ["\\tau", "\\theta"], "sink": ["t", "x"],
          "condensate": ["t", "x", "y", "z"], "channel": ["t", "x", "y"], "tank": ["t", "r", "\\phi"],
          "flat_bottom": ["t", "h", "\\phi"]}
RING_X = "X = 1 + b\\cos\\theta"
SINK_S = "s = 1 + \\dfrac{\\left(\\sigma - 1\\right)\\left(x - L\\right)}{\\epsilon}"
GAMMA = "\\gamma = \\sqrt{1 + \\dfrac{\\left(A^2 + B^2\\right)^2H^2}{c^4r^6}}"
PARAMETERS = {"ring": ["\\beta", "b", "R", RING_X], "ring_static": ["\\beta", "b", "R", RING_X],
              "sink": ["\\beta", "\\sigma", "L", "\\epsilon", SINK_S], "condensate": ["\\beta", "X = X(x)"],
              "channel": ["\\beta", "H", "h = h(x)"], "tank": ["A", "B", "H", GAMMA], "flat_bottom": ["A", "H"]}


def line(system, chart=False):
    """The line element, in the time t, or with chart = True in x^0 = ct."""
    c2, c, over = ("", "", "c") if chart else ("c^2", "c\\,", "")
    over_r = "\\dfrac{%s}{" + over + "r}"
    return {
        "ring": ("ds^2 = -\\left(X - \\dfrac{\\beta^2}{X^2}\\right)" + c2 + "dt^2 - \\dfrac{2\\beta R}{X}" + c
                 + "dt\\,d\\theta + R^2d\\theta^2"),
        "ring_static": ("ds^2 = -\\dfrac{X^3 - \\beta^2}{X^2}" + c2 + "d\\tau^2"
                        " + \\dfrac{R^2X^3}{X^3 - \\beta^2}d\\theta^2"),
        "sink": ("ds^2 = -\\left(s^2 - \\dfrac{\\beta^2}{s^4}\\right)" + c2 + "dt^2 + \\dfrac{2\\beta}{s^2}" + c
                 + "dt\\,dx + dx^2"),
        "condensate": ("ds^2 = \\sqrt{X}\\left(-\\left(X - \\dfrac{\\beta^2}{X^2}\\right)" + c2
                       + "dt^2 - \\dfrac{2\\beta}{X}" + c + "dt\\,dx + dx^2 + dy^2 + dz^2\\right)"),
        "channel": ("ds^2 = \\dfrac{h}{H}\\left(-\\left(\\dfrac{h}{H} - \\dfrac{\\beta^2H^2}{h^2}\\right)" + c2
                    + "dt^2 - \\dfrac{2\\beta H}{h}" + c + "dt\\,dx + dx^2 + dy^2\\right)"),
        "tank": ("ds^2 = -" + (c2 or "") + "dt^2 + \\gamma\\left(\\gamma\\,dr - " + over_r % "A"
                 + "dt\\right)^2 + \\gamma\\left(r\\,d\\phi - " + over_r % "B" + "dt\\right)^2"),
        "flat_bottom": ("ds^2 = \\dfrac{h}{H}\\left(-\\dfrac{3h - 2H}{H}" + c2 + "dt^2 - \\dfrac{AH\\left(3h - 2H\\right)}{"
                        + over + "h^2\\left(H - h\\right)}dt\\,dh + \\dfrac{A^2H^3\\left(3h - 2H\\right)^2}"
                        "{8c^2h^4\\left(H - h\\right)^3}dh^2 + \\dfrac{A^2H^3}{2c^2h^2\\left(H - h\\right)}d\\phi^2\\right)"),
    }[system]


REALS = " \\in (-\\infty, \\infty)"
ROUND = "\\theta \\in (-\\pi, \\pi]"
TURN = "\\phi \\in [0, 2\\pi)"
HORIZONS = "X = \\beta^{2/3} \\;\\text{(the horizons)}"
RANGE = "(1 - b)^{3/2} < \\beta < (1 + b)^{3/2}"
DOMAINS = {
    "ring": ["t" + REALS, ROUND, "b \\in [0, 1)", RANGE, HORIZONS],
    "ring_static": ["\\tau" + REALS, ROUND, "X \\neq \\beta^{2/3}", "b \\in [0, 1)", RANGE],
    "sink": ["t" + REALS, "x \\in (L, L + \\epsilon)", "\\sigma > 1", "1 < \\beta < \\sigma^3",
             "s = \\beta^{1/3} \\;\\text{(the horizon)}"],
    "condensate": ["t" + REALS, "x" + REALS, "y" + REALS, "z" + REALS, "X > 0", "X = \\beta^{2/3} \\;\\text{(the horizons)}"],
    "channel": ["t" + REALS, "x" + REALS, "y" + REALS, "h > 0", "h = \\beta^{2/3}H \\;\\text{(the horizons)}"],
    "tank": ["t" + REALS, "r \\in (0, \\infty)", TURN, "c^2r^2 = A^2\\gamma \\;\\text{(the horizon)}",
             "c^2r^2 = \\left(A^2 + B^2\\right)\\gamma \\;\\text{(the ergosurface)}"],
    "flat_bottom": ["t" + REALS, "h \\in (2H/3, H)", TURN, "h \\to 2H/3 \\;\\text{(the least distance from the drain, where the curvature is infinite)}",
                    "h \\to H \\;\\text{(infinitely far from the drain)}"],
}
_DIMS = {"ring": {"t": "T", "R": "L"}, "ring_static": {"\\tau": "T", "R": "L"},
         "sink": {"t": "T", "x": "L", "L": "L", "\\epsilon": "L"}, "condensate": {"t": "T", "x": "L", "y": "L", "z": "L"},
         "channel": {"t": "T", "x": "L", "y": "L", "H": "L", "h": "L"},
         "tank": {"t": "T", "r": "L", "A": "L**2/T", "B": "L**2/T", "H": "L"},
         "flat_bottom": {"t": "T", "h": "L", "A": "L**2/T", "H": "L"}}


def bare(name):
    return name.split(" = ")[0]


DIMENSIONS = {(METRIC, s): {bare(n): _DIMS[s].get(bare(n), "1") for n in COORDS[s] + PARAMETERS[s]} for s in CHARTS}
HELD = {(METRIC, "ring"): ("X",), (METRIC, "ring_static"): ("X",), (METRIC, "sink"): ("s",), (METRIC, "tank"): ("gamma",)}
_RATES = {"ring": {"X": {"\\theta": "-b\\sin\\theta"}}, "ring_static": {"X": {"\\theta": "-b\\sin\\theta"}},
          "sink": {"s": {"x": "\\dfrac{\\sigma - 1}{\\epsilon}"}},
          "tank": {"gamma": {"r": "-\\dfrac{3\\left(\\gamma^2 - 1\\right)}{r\\gamma}"}}}
RATES = {(METRIC, s): _RATES[s] for s in _RATES}


def reader(system):
    import verify_metrics as vm
    key = (METRIC, system)
    return vm.Reader(COORDS[system], PARAMETERS[system], (), held=HELD.get(key, ()), rates=RATES.get(key, {}))


# -- the flows ---------------------------------------------------------------------------------------

def flow(system, at):
    """The flow a chart's metric is computed from, with no use of its line element, in units of c, at the numbers of
    `at`: the speed of the waves, the components v^i of the velocity along the laboratory's coordinates, the metric of
    the laboratory's space along them, the density or the depth over its reference value, and the conformal factor."""
    if system in ("ring", "ring_static"):
        X = 1 + at["b"] * mp.cos(at["\\theta"])
        return mp.sqrt(X), [at["beta"] / (X * at["R"])], [at["R"] ** 2], X, mp.mpf(1)
    if system == "sink":
        s = 1 + (at["sigma"] - 1) * (at["x"] - at["L"]) / at["epsilon"]
        return s, [-at["beta"] / s ** 2], [mp.mpf(1)], s ** 2, mp.mpf(1)
    if system == "condensate":
        return mp.sqrt(at["X"]), [at["beta"] / at["X"], 0, 0], [mp.mpf(1)] * 3, at["X"], mp.sqrt(at["X"])
    if system == "channel":
        d = at["h"] / at["H"]
        return mp.sqrt(d), [at["beta"] / d, 0], [mp.mpf(1)] * 2, d, d
    if system == "tank":
        # The bottom lies at -F/r^2 below its height far away, F = (A^2 + B^2)/(2g) by Bernoulli's law, and g = c^2/H.
        F = (at["A"] ** 2 + at["B"] ** 2) * at["H"] / 2
        root = mp.sqrt(1 + (2 * F / at["r"] ** 3) ** 2)
        speed = 1 / mp.sqrt(root)
        return speed, [at["A"] / (at["r"] * root), at["B"] / at["r"] ** 2], [root ** 2, at["r"] ** 2], mp.mpf(1), root
    d = at["h"] / at["H"]
    # Bernoulli's law v^2 = 2g(H - h) and continuity, r h v = A H, with g = c^2/H.
    v = -mp.sqrt(2 * (1 - d))
    r = at["A"] / (d * v)
    return mp.sqrt(d), [v, 0], [mp.mpf(1), r ** 2], d, d


def laboratory(system, at):
    """The metric of a flow along (x^0, the laboratory's coordinates), from `flow` alone."""
    speed, v, space, _, factor = flow(system, at)
    n = len(v) + 1
    g = mp.zeros(n, n)
    g[0, 0] = -(speed ** 2 - sum(h * u ** 2 for h, u in zip(space, v)))
    for i, (h, u) in enumerate(zip(space, v), 1):
        g[0, i] = g[i, 0] = -h * u
        g[i, i] = h
    return g * factor


def jacobian(system, at):
    """d(the laboratory's coordinates)/d(the chart's), the identity but on two charts."""
    n = len(COORDS[system])
    J = mp.eye(n)
    if system == "ring_static":
        speed, (v,), (h,), _, _ = flow(system, at)
        J[0, 1] = -h * v / (speed ** 2 - h * v ** 2)
    if system == "flat_bottom":
        J[1, 1] = mp.diff(lambda y: radius(y, at), at["h"])
    return J


def radius(h, at):
    """The distance from the drain at which water over a flat bottom is h deep."""
    return abs(at["A"]) * at["H"] / (h * mp.sqrt(2 * (1 - h / at["H"])))


def points(system, count=5, seed=2000):
    rng = random.Random(seed)
    draw = lambda a, b: mp.mpf(rng.randint(int(a * 1000), int(b * 1000))) / 1000  # noqa: E731
    for _ in range(count):
        at = {"beta": draw(0.4, 1.6), "b": draw(0.1, 0.9), "R": draw(0.5, 2), "L": draw(0.5, 2), "epsilon": draw(0.5, 2),
              "sigma": draw(1.2, 2.5), "A": -draw(0.4, 1.5), "B": draw(-1, 1), "H": draw(0.3, 1.5), "X": draw(0.4, 1.8),
              "\\theta": draw(0.1, 6), "r": draw(0.6, 3), "y": draw(0, 1), "z": draw(0, 1), "t": draw(0, 1),
              "\\tau": draw(0, 1), "\\phi": draw(0, 6)}
        at["x"] = at["L"] + at["epsilon"] * draw(0.1, 0.9)
        at["h"] = at["H"] * draw(0.7, 0.97) if system == "flat_bottom" else draw(0.4, 1.8)
        yield at


def numbers(system, probe, at):
    """{the reader's symbols: the numbers of a point}; a function of x and its derivatives stay as they are named."""
    values = {probe.symbol[name]: at[name.replace("\\", "") if name == "beta" else name] for name in COORDS[system]}
    for name in PARAMETERS[system]:
        key = bare(name).replace("\\", "")
        if key in at and " = " not in name:
            values[probe.parameters[key]] = at[key]
    values[probe.c] = mp.mpf(1)
    if system in ("ring", "ring_static"):
        values[probe.parameters["X"]] = 1 + at["b"] * mp.cos(at["\\theta"])
    if system == "sink":
        values[probe.parameters["s"]] = 1 + (at["sigma"] - 1) * (at["x"] - at["L"]) / at["epsilon"]
    if system == "tank":
        values[probe.parameters["gamma"]] = mp.sqrt(1 + (at["A"] ** 2 + at["B"] ** 2) ** 2 * at["H"] ** 2 / at["r"] ** 6)
    if system == "condensate":
        values[probe.parameters["X"]] = at["X"]
    if system == "channel":
        values[probe.parameters["h"]] = at["h"]
    return values


def squares(value):
    """(u - v)(u + v) written back as the difference it is, for every such pair of factors."""
    if not value.is_Mul:
        return value
    items = [list(f.as_base_exp()) for f in value.args]
    for i, (one, k) in enumerate(items):
        for j in range(i):
            other, m = items[j]
            if k == m and one.is_Add and other.is_Add and len(one.args) == len(other.args) == 2:
                whole = sp.expand(one * other)
                if len(sp.Add.make_args(whole)) == 2:
                    items[j], items[i] = [whole, k], [sp.Integer(1), sp.Integer(1)]
                    break
    return sp.Mul(*[b ** k for b, k in items])


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    import chart_printer as cp
    import verify_metrics as vm
    probe = reader(system)
    s, P, c = probe.symbol, probe.parameters, probe.c
    printer = {"flip": False}
    pretty = lambda value: squares(sp.factor(value))  # noqa: E731
    by = []
    components = {}
    if system in ("ring", "ring_static"):
        X, beta, b, R, th = P["X"], P["beta"], P["b"], P["R"], s["\\theta"]
        printer |= {"lead": [X, beta, b], "factors": [beta, b, R, X]}
        by = [sp.cos(th), sp.sin(th)]
        lead = "-\\left(X - \\dfrac{\\beta^2}{X^2}\\right)" if system == "ring" else "-\\dfrac{X^3 - \\beta^2}{X^2}"
        components = {(COORDS[system][0],) * 2: lead}
    elif system == "sink":
        printer |= {"lead": [P["s"], P["beta"], P["sigma"]], "factors": [P["beta"], P["epsilon"], P["s"]]}
        components = {("t", "t"): "-\\left(s^2 - \\dfrac{\\beta^2}{s^4}\\right)"}
    elif system in ("condensate", "channel"):
        name = "X" if system == "condensate" else "h"
        f, x = P[name], s["x"]
        f1, f2 = sp.Derivative(f, x), sp.Derivative(f, (x, 2))
        printer |= {"lead": [f, f2, f1, P["beta"]] + ([P["H"]] if "H" in P else []),
                    "factors": [P["beta"]] + ([P["H"]] if "H" in P else []) + [f], "primed": [name]}
        by = [f2, f1]
    elif system == "tank":
        r, G, A, B = s["r"], P["gamma"], P["A"], P["B"]
        printer |= {"lead": [c, r, G, A, B], "factors": [A, B, G, c, r]}
        by = [c, A, B]
        components = {("t", "t"): "-\\left(1 - \\dfrac{\\left(A^2 + B^2\\right)\\gamma}{c^2\\,r^2}\\right)"}
    else:
        h, H = s["h"], P["H"]
        gap, rest = sp.Symbol("_gap", positive=True), sp.Symbol("_rest", positive=True)
        printer |= {"lead": [h, H, c, P["A"]], "factors": [P["A"], H, c, h, gap, rest],
                    "named": {gap: "H - h", rest: "3h - 2H"}}

        def pretty(value):
            out = []
            for base, k in sp.factor(value).as_powers_dict().items():
                for e, name in ((H - h, gap), (3 * h - 2 * H, rest)):
                    if sp.expand(base - e) == 0:
                        base = name
                    elif sp.expand(base + e) == 0:
                        base = name
                        out.append(sp.Integer(-1) ** k)
                out.append(base ** k)
            return sp.Mul(*out)
    if by:
        def collect(poly, pr):
            total = cp.collect_by(poly, by, pr)
            return cp.Sum([(k, squares(rest)) for k, rest in total.terms])
        printer["collect"] = collect
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS[system], "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": line(system)},
            "chart_line_element": line(system, chart=True), "printer": printer, "pretty": pretty,
            "components": {"metric_components": components}, "check": lambda chart: chart_check(chart, system, probe)}
    if (METRIC, system) in RATES:
        spec["reduce"] = lambda value: vm.norm(probe.by_rates(value))
    if system in ("ring", "ring_static"):
        inside = ("2X\\left(X^3 + 2\\beta^2\\right)\\cos\\theta"
                  " + b\\left(X^3 + 14\\beta^2\\right)\\sin^2\\theta")
        spec["ricci_scalar"] = "\\dfrac{b\\left(" + inside + "\\right)}{2R^2X^5}"
        spec["kretschmann"] = "\\dfrac{b^2\\left(" + inside + "\\right)^2}{4R^4X^{10}}"
    return spec


# -- the checks --------------------------------------------------------------------------------------

TOLERANCE = mp.mpf(10) ** -18


def near(value, wanted, what):
    if abs(value - wanted) > TOLERANCE * (1 + abs(wanted)):
        raise AssertionError(f"{METRIC}: {what} fails, {mp.nstr(value, 8)} against {mp.nstr(wanted, 8)}")


def number(value, values):
    v = sp.sympify(value).xreplace({k: sp.Float(x, 40) for k, x in values.items()})
    return mp.mpf(sp.N(v, 40))


def wave_operator(system, at):
    """sqrt(-g) g^ab over the laboratory's coordinates as the continuity equation and Bernoulli's law linearised give
    it: density/c_s^2 times -(d_t + v.grad)^2 plus density times the Laplacian, times the volume of space."""
    speed, v, space, density, _ = flow(system, at)
    n = len(v) + 1
    volume = mp.sqrt(mp.fprod(space))
    f = mp.zeros(n, n)
    u = [mp.mpf(1)] + v
    for a in range(n):
        for b in range(n):
            f[a, b] = -volume * density / speed ** 2 * u[a] * u[b]
            if a == b and a:
                f[a, b] += volume * density / space[a - 1]
    return f


def chart_check(chart, system, probe):
    """The chart against its flow, at points: the metric pulled back, the wave equation that the flow's own laws lead to
    (a line fixes no factor, so there the two agree up to one), continuity, the horizon and its surface gravity."""
    X = [chart.reader.symbol[name] for name in COORDS[system]]
    n = len(X)
    with mp.workdps(40):
        for at in points(system):
            values = numbers(system, chart.reader, at)
            g = mp.matrix(n, n)
            for i in range(n):
                for j in range(n):
                    g[i, j] = number(chart.geo.g[i, j], values)
            J = jacobian(system, at)
            pulled = J.T * laboratory(system, at) * J
            for i in range(n):
                for j in range(n):
                    near(g[i, j], pulled[i, j], f"{system}: the metric of its flow, slot {i}{j}")
            # In the laboratory's coordinates again.
            back = J ** -1
            lab = back.T * g * back
            density = mp.sqrt(-mp.det(lab))
            f, wanted = density * lab ** -1, wave_operator(system, at)
            ratio = wanted[0, 0] / f[0, 0]
            speed, v, space, rho, _ = flow(system, at)
            for a in range(n):
                for b in range(n):
                    near(f[a, b] * ratio, wanted[a, b], f"{system}: the wave equation, slot {a}{b}")
            if n > 2:
                near(ratio, 1, f"{system}: the conformal factor")
            else:
                near(ratio, rho / speed, f"{system}: the factor that a line leaves free")
            # A control, which has to fail: the flow turned around.
            turned = pulled[0, 1] * -1
            if abs(turned - g[0, 1]) < TOLERANCE and system != "ring_static":
                raise AssertionError(f"{METRIC}/{system}: the control passes")
            continuity(system, at)
        if system in SURFACE_GRAVITY:
            horizon(chart, system)


def continuity(system, at):
    """The flux density x velocity x width through a surface across the flow does not change along it, and Bernoulli's
    law holds for water."""
    along = {"ring": "\\theta", "ring_static": "\\theta", "sink": "x", "tank": "r", "flat_bottom": "h"}.get(system)
    if along is None:
        _, v, _, rho, _ = flow(system, at)
        near(rho * v[0], at["beta"], f"{system}: the flux")
        return

    def flux(y):
        _, v, space, rho, _ = flow(system, {**at, along: y})
        return rho * v[0] * mp.sqrt(mp.fprod(space))
    y = at[along]
    near(flux(y), flux(y * mp.mpf("1.01") if system != "flat_bottom" else (y + at["H"]) / 2), f"{system}: the flux")
    if system == "tank":
        def head(r):
            # v^2/2 + g(the height of the surface), with g = c^2/H and the surface at H - F/r^2.
            _, v, space, _, _ = flow(system, {**at, "r": r})
            F = (at["A"] ** 2 + at["B"] ** 2) * at["H"] / 2
            return sum(h * u ** 2 for h, u in zip(space, v)) / 2 + (at["H"] - F / r ** 2) / at["H"]
        near(head(y), head(2 * y), "tank: Bernoulli's law")
    if system == "flat_bottom":
        _, v, _, depth, _ = flow(system, at)
        near(v[0] ** 2 / 2 + depth, 1, "flat_bottom: Bernoulli's law")


def _ring_gravity(at):
    th = mp.acos((at["beta"] ** (mp.mpf(2) / 3) - 1) / at["b"])
    return {"\\theta": th}, mp.mpf(3) / 2 * at["b"] * mp.sin(th) * at["beta"] ** (-mp.mpf(1) / 3) / at["R"]


def _sink_gravity(at):
    x = at["L"] + at["epsilon"] * (at["beta"] ** (mp.mpf(1) / 3) - 1) / (at["sigma"] - 1)
    return {"x": x}, 3 * (at["sigma"] - 1) / at["epsilon"]


def _tank_gravity(at):
    k = (at["A"] ** 2 + at["B"] ** 2) * at["H"]
    root = lambda r: mp.sqrt(1 + k ** 2 / r ** 6)  # noqa: E731
    r = mp.findroot(lambda r: r ** 2 - at["A"] ** 2 * root(r), (abs(at["A"]) * mp.mpf("0.5"), 3 * abs(at["A"]) + k), solver="anderson")
    G = root(r)
    return {"r": r}, (5 * G ** 2 - 3) / (2 * G ** mp.mpf("3.5") * r)


SURFACE_GRAVITY = {"ring": _ring_gravity, "sink": _sink_gravity, "tank": _tank_gravity}


def horizon(chart, system):
    """xi^a nabla_a xi^b = kappa xi^b on the horizon, for xi = d_t, plus the angular velocity of the water there on the
    tank: kappa, in units of c, against the formula of the derivation notes."""
    gamma = chart.geo.christoffel_ull()
    n = len(COORDS[system])
    for at in points(system):
        at = {**at, "beta": {"ring": 1 + at["b"] / 2, "sink": (1 + at["sigma"]) / 2}.get(system, at["beta"])}
        place, kappa = SURFACE_GRAVITY[system](at)
        at = {**at, **place}
        values = numbers(system, chart.reader, at)
        xi = [mp.mpf(1)] + [mp.mpf(0)] * (n - 1)
        if system == "tank":
            xi[2] = at["B"] / at["r"] ** 2
        g = chart.geo.g
        near(sum(number(g[a, b], values) * xi[a] * xi[b] for a in range(n) for b in range(n)), 0, f"{system}: the horizon is null")
        for c in range(n):
            accel = sum(number(gamma[c][a][b], values) * xi[a] * xi[b] for a in range(n) for b in range(n))
            near(accel, kappa * xi[c], f"{system}: the surface gravity")
