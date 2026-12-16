"""The charts of the black universe: the regular black holes and wormholes of a phantom scalar field of
Bronnikov and Fabris, Phys. Rev. Lett. 96, 251101 (2006), arXiv:gr-qc/0511109, their (2), (7), (11) to (14),
written in the signature (-,+,+,+), with their constant c renamed k, since c is the speed of light:

    ds^2 = -A c^2 dt^2 + d rho^2/A + r^2 dOmega^2,   r^2 = rho^2 + b^2,   phi = sqrt(2) arctan(rho/b),
    A/r^2 = k/b^2 + 1/r^2 + (rho_0/b^3)(b rho/r^2 + arctan(rho/b)),
    V = -(k/b^2)(1 + 2 rho^2/r^2) - (rho_0/b^3)(3 b rho/r^2 + (1 + 2 rho^2/r^2) arctan(rho/b)).

Two charts, both in the coordinates (t, rho, theta, varphi), rho over the whole real line:

    quasiglobal          the family with b, k and rho_0 free, Bronnikov and Fabris's (11);
    asymptotically_flat  its members flat as rho -> +infinity, 2bk = -pi rho_0, written in b and the mass
                         m = rho_0/3: the black universe for m > 0, the wormhole to anti-de Sitter space for
                         m < 0, the Ellis-Bronnikov wormhole at m = 0.

The function A is held as a function of rho, with its slope declared, vm.HELD and vm.RATES: the first
integral (7), d(A/r^2)/d rho = 2(rho_0 - rho)/r^4, is dA/d rho = 2(rho(A - 1) + rho_0)/(rho^2 + b^2), so every
value is a rational function of A, rho, b and rho_0 (or m), with k only inside A. chart_check holds each chart
at points to Einstein's equations with the phantom field and its potential, beside the control of a canonical
field and of a potential with rho_0 doubled, both of which have to fail, and to the cases Bronnikov and Fabris
state: the horizons, the least sphere, the mass far away, the de Sitter and anti-de Sitter ends with
Lambda = V there, the photon sphere at rho = rho_0, the regularity of every curvature scalar, and the limits to
the Ellis-Bronnikov wormhole and to Schwarzschild's black hole. black_universe.md beside this file records each
step.
"""
import random

import sympy as sp

METRIC = "black_universe"
CHARTS = ("quasiglobal", "asymptotically_flat")
NAMES = {"quasiglobal": "Quasiglobal", "asymptotically_flat": "Asymptotically Flat"}
COORDS = ["t", "\\rho", "\\theta", "\\varphi"]
RADIUS = "\\left(\\rho^2 + b^2\\right)"
ARCTAN = "\\arctan\\left(\\dfrac{\\rho}{b}\\right)"
A_TEXT = {
    "quasiglobal": ("A = 1 + \\dfrac{k" + RADIUS + "}{b^2} + \\dfrac{\\rho_0\\,\\rho}{b^2} + \\dfrac{\\rho_0"
                    + RADIUS + "}{b^3}" + ARCTAN),
    "asymptotically_flat": ("A = 1 + \\dfrac{3m\\rho}{b^2} + \\dfrac{3m" + RADIUS + "}{b^3}\\left(" + ARCTAN
                            + " - \\dfrac{\\pi}{2}\\right)"),
}
PARAMETERS = {"quasiglobal": ["b", "k", "\\rho_0", A_TEXT["quasiglobal"]],
              "asymptotically_flat": ["b", "m", A_TEXT["asymptotically_flat"]]}
SPHERE = RADIUS + "\\left(d\\theta^2 + \\sin^2\\theta\\,d\\varphi^2\\right)"
LINE = "ds^2 = -A\\,<c2>dt^2 + \\dfrac{d\\rho^2}{A} + " + SPHERE
MARKS = ["\\theta \\in [0, \\pi]", "\\varphi \\in [0, 2\\pi)",
         "\\rho = \\rho_h \\;\\text{(the horizons, where}\\; A = 0\\text{)}",
         "\\rho = 0 \\;\\text{(the least sphere, of radius}\\; b\\text{)}"]
DOMAINS = {s: ["t \\in (-\\infty, \\infty)", "\\rho \\in (-\\infty, \\infty)"] + MARKS for s in CHARTS}
_DIMS = {"t": "T", "\\rho": "L", "\\theta": "1", "\\varphi": "1", "b": "L", "k": "1", "\\rho_0": "L", "m": "L",
         "A": "1"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
HELD = {(METRIC, s): ("A",) for s in CHARTS}
SLOPE = {"quasiglobal": "\\rho_0", "asymptotically_flat": "3m"}
RATES = {(METRIC, s): {"A": {"\\rho": "\\dfrac{2\\left(\\rho\\left(A - 1\\right) + " + SLOPE[s] + "\\right)}{\\rho^2 + b^2}"}}
         for s in CHARTS}
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def reader(system):
    import verify_metrics as vm
    return vm.Reader(COORDS, PARAMETERS[system], (), held=HELD[(METRIC, system)])


def constants(probe, system):
    """b, k and rho_0 of the chart, the flat chart's in its mass: rho_0 = 3m and k = -pi rho_0/(2b)."""
    P = probe.parameters
    b = P["b"]
    if system == "quasiglobal":
        return b, P["k"], P["rho_0"]
    m = P["m"]
    return b, -3 * sp.pi * m / (2 * b), 3 * m


def written_out(rho, b, k, rho0):
    """A of Bronnikov and Fabris's (11), r^2 times their B."""
    r2 = rho ** 2 + b ** 2
    return r2 * (k / b ** 2 + 1 / r2 + (rho0 / b ** 3) * (b * rho / r2 + sp.atan(rho / b)))


def potential(rho, b, k, rho0):
    """Bronnikov and Fabris's (12), in units of 1/length^2."""
    r2 = rho ** 2 + b ** 2
    return (-(k / b ** 2) * (1 + 2 * rho ** 2 / r2)
            - (rho0 / b ** 3) * (3 * b * rho / r2 + (1 + 2 * rho ** 2 / r2) * sp.atan(rho / b)))


def potential_of_phi(phi, b, k, rho0):
    """Bronnikov and Fabris's (14), V(phi), with psi = phi/sqrt(2)."""
    psi = phi / sp.sqrt(2)
    return (-(k / b ** 2) * (3 - 2 * sp.cos(psi) ** 2)
            - (rho0 / b ** 3) * (3 * sp.sin(psi) * sp.cos(psi) + psi * (3 - 2 * sp.cos(psi) ** 2)))


def reducer(probe, system):
    """Every derivative of the held A written by its slope, the first integral (7), and then put in canonical
    form, so that a value vanishing for A's definition is exactly zero."""
    import verify_metrics as vm
    rho = probe.symbol["\\rho"]
    A = probe.parameters["A"]
    b, _k, rho0 = constants(probe, system)
    slope = 2 * (rho * (A - 1) + rho0) / (rho ** 2 + b ** 2)
    orders = {1: slope}

    def order(n):
        if n not in orders:
            orders[n] = sp.diff(order(n - 1), rho).subs(sp.Derivative(A, rho), slope)
        return orders[n]

    def reduce(value):
        value = sp.sympify(value)
        for d in sorted(value.atoms(sp.Derivative), key=lambda d: -d.derivative_count):
            if d.expr != A:
                raise AssertionError(f"{METRIC}: {d} is no derivative of A")
            value = value.xreplace({d: order(d.derivative_count)})
        return vm.norm(value)

    return reduce


def chart_spec(system):
    probe = reader(system)
    rho, A = probe.symbol["\\rho"], probe.parameters["A"]
    names = [probe.parameters[n] for n in (("b", "k", "rho_0") if system == "quasiglobal" else ("b", "m"))]
    return {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": LINE.replace("<c2>", "c^2")},
            "chart_line_element": LINE.replace("<c2>", ""),
            # A numerator is grouped by the powers of A, each coefficient a sum by falling powers of rho.
            "printer": {"lead": [A, rho] + names, "factors": names + [A, rho], "flip": False,
                        "collect": lambda poly, printer: _collect(poly, printer, A)},
            "reduce": reducer(probe, system),
            "check": lambda chart: chart_check(chart, system)}


def _collect(poly, printer, A):
    import chart_printer as cp
    return cp.collect_by(poly, [A], printer)


# -- the checks ------------------------------------------------------------------------------------
#
# Each chart is held at points, in thirty digits and with no symbolic simplification, and every property is
# run beside a control, a nearby false statement, which has to fail.

def _size(value, digits=DIGITS):
    return abs(complex(sp.N(value, digits)))


def _zero(value, what, tolerance=TOLERANCE, digits=DIGITS):
    size = _size(value, digits)
    if size > tolerance:
        raise AssertionError(f"{METRIC}: {what} fails, by {size}")


def _control(value, what, tolerance=TOLERANCE, digits=DIGITS):
    """A false statement that has to fail: the check beside it would pass anything if this one passed."""
    if _size(value, digits) <= tolerance:
        raise AssertionError(f"{METRIC}: the control {what} passes, so the check beside it proves nothing")


def _points(seed, count=5):
    rng = random.Random(seed)
    for _ in range(count):
        yield lambda low, high, d=13: sp.Rational(rng.randint(low, high), d)


def _parameters_at(chart, system, draw, sign=None):
    """A point of the chart's parameters: b > 0, and k and rho_0 of either sign, or m of the sign asked for."""
    P = chart.reader.parameters
    if system == "quasiglobal":
        # k and rho_0 are drawn away from zero, so that every control below can fail.
        return {P["b"]: draw(3, 40), P["k"]: draw(1, 30, 17) * (2 * draw(0, 1, 1) - 1),
                P["rho_0"]: draw(1, 40) * (2 * draw(0, 1, 1) - 1)}
    m = draw(1, 40)
    return {P["b"]: draw(3, 40), P["m"]: m if sign != -1 else -m}


def _out(chart, value):
    """The value with the held A written out by its definition."""
    return sp.sympify(value).subs(chart.reader.held).doit()


def _field(chart, system):
    """Einstein's equations with the phantom field: G_mu nu = -d_mu phi d_nu phi + g_mu nu (d phi)^2/2 - g_mu nu V,
    phi = sqrt(2) arctan(rho/b), V of the (12), at points, with A written out; the controls are a canonical
    field, eps = +1, and the potential with rho_0 doubled. V(phi) of the (14) is V(rho) of the (12)."""
    X = chart.symbols
    rho = X[1]
    b, k, rho0 = constants(chart.reader, system)
    g = chart.geo.g
    einstein = chart.geo.einstein_ll()
    phi = sp.sqrt(2) * sp.atan(rho / b)
    dphi = sp.diff(phi, rho)
    square = _out(chart, chart.geo.ginv[1, 1]) * dphi ** 2

    def stress(eps, V):
        T = sp.zeros(4, 4)
        for i in range(4):
            for j in range(4):
                gij = _out(chart, g[i, j])
                T[i, j] = eps * ((dphi ** 2 if i == j == 1 else 0) - gij * square / 2) - gij * V
        return T

    V = potential(rho, b, k, rho0)
    phantom, canonical = stress(-1, V), stress(1, V)
    doubled = stress(-1, potential(rho, b, k, 2 * rho0))
    for draw in _points(31):
        at = {**_parameters_at(chart, system, draw), rho: draw(-90, 90), X[2]: draw(2, 30, 11)}
        for i in range(4):
            for j in range(4):
                G = _out(chart, einstein[i][j])
                _zero((G - phantom[i, j]).subs(at), f"{system}: G_{i}{j} against the phantom field")
        _control((_out(chart, einstein[0][0]) - canonical[0, 0]).subs(at), f"{system}: G_tt of a canonical field")
        _control((_out(chart, einstein[2][2]) - doubled[2, 2]).subs(at), f"{system}: G_theta theta with rho_0 doubled")
        _zero((potential_of_phi(phi, b, k, rho0) - V).subs(at), f"{system}: V(phi) of (14) against V(rho) of (12)")
        _control((potential_of_phi(phi, b, k, -rho0) - V).subs(at), f"{system}: V(phi) of (14) with rho_0 reversed")


def _slope(chart, system):
    """The declared slope of A is the derivative of its definition, the first integral (7); the control reverses rho_0."""
    rho = chart.symbols[1]
    b, k, rho0 = constants(chart.reader, system)
    A = written_out(rho, b, k, rho0)
    _A = _out(chart, chart.reader.parameters["A"])
    for draw in _points(32):
        at = {**_parameters_at(chart, system, draw), rho: draw(-90, 90)}
        _zero((A - _A).subs(at), f"{system}: A against Bronnikov and Fabris's (11)")
        _zero((sp.diff(A, rho) - 2 * (rho * (A - 1) + rho0) / (rho ** 2 + b ** 2)).subs(at), f"{system}: dA/drho of (7)")
        _control((sp.diff(A, rho) - 2 * (rho * (A - 1) - rho0) / (rho ** 2 + b ** 2)).subs(at),
                 f"{system}: dA/drho with rho_0 reversed")


def _regular(chart, system):
    """Every curvature scalar is regular: the Ricci and Kretschmann scalars, written in A, rho, b and rho_0,
    have no denominator but powers of rho^2 + b^2, and A is finite at every rho. The control is the same
    scalar at b = 0, whose denominator vanishes at rho = 0."""
    rho = chart.symbols[1]
    b = chart.reader.parameters["b"]
    A = chart.reader.parameters["A"]
    for name, scalar in (("Ricci", chart.geo.ricci_scalar()), ("Kretschmann", chart.geo.kretschmann())):
        _num, den = sp.fraction(sp.factor(sp.together(sp.sympify(scalar))))
        for factor, _power in sp.factor_list(den)[1]:
            if factor.has(A) or (factor.has(rho) and sp.expand(factor - rho ** 2 - b ** 2) != 0):
                raise AssertionError(f"{METRIC}: {system}: the {name} scalar has the denominator {factor}")
        _num, den = sp.fraction(sp.factor(sp.together(sp.sympify(scalar).subs(b, 0))))
        if not den.has(rho):
            raise AssertionError(f"{METRIC}: the control, the {name} scalar at b = 0 regular at rho = 0, passes")


def _quasiglobal(chart):
    """A(0) = 1 + k; the Ellis-Bronnikov wormhole's published chart at k = rho_0 = 0; the symmetric members
    rho_0 = 0, with A = 1 + k + k rho^2/b^2 and V = -3k/b^2 = Lambda at both ends; V at the ends,
    V(+-infinity) = -(6bk +- 3 pi rho_0)/(2b^3), as (13) gives; and the photon sphere, d(A/r^2)/drho = 0, at rho = rho_0."""
    X = chart.symbols
    rho = X[1]
    b, k, rho0 = constants(chart.reader, "quasiglobal")
    A = written_out(rho, b, k, rho0)
    V = potential(rho, b, k, rho0)
    for draw in _points(41):
        at = _parameters_at(chart, "quasiglobal", draw)
        _zero((A.subs(rho, 0) - 1 - k).subs(at), "A(0) = 1 + k")
        _control((A.subs(rho, 0) - 1).subs(at), "A(0) = 1")
        sym = {**at, rho0: 0, rho: draw(-90, 90)}
        _zero((A - 1 - k - k * rho ** 2 / b ** 2).subs(sym), "A = 1 + k + k rho^2/b^2 at rho_0 = 0")
        for end in (-1, 1):
            far = {**at, rho: end * sp.Integer(10) ** 40}
            _zero(V.subs({**far, rho0: 0}) + (3 * k / b ** 2).subs(at), f"V = -3k/b^2 at rho = {end} infinity, rho_0 = 0",
                  sp.Float("1e-30"))
            want = -(6 * b * k + end * 3 * sp.pi * rho0) / (2 * b ** 3)
            _zero(V.subs(far) - want.subs(at), f"V at rho = {end} infinity", sp.Float("1e-30"))
            _control(V.subs(far) + ((6 * b * k - end * 3 * sp.pi * rho0) / (2 * b ** 3)).subs(at),
                     f"V at rho = {end} infinity with the sign of rho_0 reversed", sp.Float("1e-30"))
        B = A / (rho ** 2 + b ** 2)
        _zero(sp.diff(B, rho).subs({**at, rho: at[rho0]}), "d(A/r^2)/drho = 0 at rho = rho_0")
        _control(sp.diff(B, rho).subs({**at, rho: at[rho0] + 1}), "d(A/r^2)/drho = 0 at rho = rho_0 + 1")
    import json
    import verify_metrics as vm
    data = json.loads((vm.METRICS_DIR / "ellis_bronnikov.json").read_text(encoding="utf-8"))
    published = data["coordinates"][0]
    names = published["coords"]
    other = vm.Reader(names, [q["symbol"] for q in published["parameters"]], ())
    values = {tuple(e["indices"]): e["value"] for e in published["metric_components"]}
    g = chart.geo.g
    for draw in _points(42):
        width, place, angle = draw(3, 40), draw(-90, 90), draw(2, 30, 11)
        same = {other.symbol[names[1]]: place, other.symbol[names[2]]: angle}
        for key in other.parameters:
            same[other.parameters[key]] = width
        here = {chart.reader.parameters["b"]: width, chart.reader.parameters["k"]: 0,
                chart.reader.parameters["rho_0"]: 0, rho: place, X[2]: angle}
        for i in range(4):
            there = other(values.get((names[i], names[i]), "0")).subs(same)
            _zero(_out(chart, g[i, i]).subs(here) - there, f"Ellis and Bronnikov's published metric at k = rho_0 = 0, slot {i}{i}")
        _control(_out(chart, g[0, 0]).subs({**here, chart.reader.parameters["k"]: sp.Rational(1, 7)})
                 - other(values[(names[0], names[0])]).subs(same), "Ellis and Bronnikov's published metric at k = 1/7")


def _flat(chart):
    """The members flat at rho -> +infinity: the mass m far away; de Sitter's end at rho -> -infinity for m > 0
    with Lambda = 9 pi m/b^3 = V there, anti-de Sitter's for m < 0; for m > 0 one simple horizon for every b,
    at a negative rho for 3 pi m < 2b; A(0) = 1 - 3 pi m/(2b), so the least sphere is outside, on or inside the horizon as 3 pi m is
    below, at or above 2b; beyond the horizon rho is a time; the photon sphere at rho = 3m; and Schwarzschild's
    published chart as b -> 0 at fixed m on rho > 0."""
    X = chart.symbols
    rho = X[1]
    b, k, rho0 = constants(chart.reader, "asymptotically_flat")
    P = chart.reader.parameters
    m = P["m"]
    A = written_out(rho, b, k, rho0)
    V = potential(rho, b, k, rho0)
    for sign in (1, -1):
        for draw in _points(51 if sign > 0 else 52):
            at = _parameters_at(chart, "asymptotically_flat", draw, sign)
            far = {**at, rho: sp.Integer(10) ** 40}
            # Terms near 10^41 cancel in A far away, so these are taken in 150 digits.
            _zero(((1 - A) * rho).subs(far) - 2 * at[m], "the mass m far away, A = 1 - 2m/rho", sp.Float("1e-30"), 150)
            _control(((1 - A) * rho).subs(far) - at[m], "A = 1 - m/rho far away", sp.Float("1e-30"), 150)
            _zero(V.subs(far), "V = 0 far away", sp.Float("1e-30"), 150)
            back = {**at, rho: -sp.Integer(10) ** 40}
            lam = 9 * sp.pi * at[m] / at[b] ** 3
            _zero((A / rho ** 2).subs(back) + lam / 3, "A = -Lambda rho^2/3 as rho -> -infinity", sp.Float("1e-30"), 150)
            _zero(V.subs(back) - lam, "V = Lambda = 9 pi m/b^3 as rho -> -infinity", sp.Float("1e-30"), 150)
            _control(V.subs(back) - lam / 3, "V = 3 pi m/b^3 as rho -> -infinity", sp.Float("1e-30"), 150)
            _zero(A.subs({**at, rho: 0}) - (1 - 3 * sp.pi * m / (2 * b)).subs(at), "A(0) = 1 - 3 pi m/(2b)")
            _control(A.subs({**at, rho: 0}) - (1 - 3 * sp.pi * m / b).subs(at), "A(0) = 1 - 3 pi m/b")
            B = A / (rho ** 2 + b ** 2)
            _zero(sp.diff(B, rho).subs({**at, rho: 3 * at[m]}), "the photon sphere at rho = 3m")
            _control(sp.diff(B, rho).subs({**at, rho: 2 * at[m]}), "the photon sphere at rho = 2m")
            # The horizons: B rises up to rho = rho_0 and falls after it, so A changes sign at most twice; on a grid
            # of 801 points of rho from -40b to 40b, scaled by the mass, its sign changes once for m > 0, with A' > 0,
            # at a negative rho for 3 pi m < 2b and a positive one for 3 pi m > 2b, and never for m < 0, whose A is
            # positive from end to end.
            scale = max(at[b], abs(at[m]))
            grid = [sp.Rational(i, 10) * scale for i in range(-400, 401)]
            values = [sp.N(A.subs({**at, rho: x}), DIGITS) for x in grid]
            changes = [x for x, u, w in zip(grid, values, values[1:]) if (u < 0) != (w < 0)]
            if sign > 0:
                side = sp.sign(sp.N(3 * sp.pi * at[m] - 2 * at[b], DIGITS))
                if len(changes) != 1 or sp.sign(changes[0]) != side:
                    raise AssertionError(f"{METRIC}: m > 0 has the sign changes of A at {changes}, not one on the side of "
                                         "rho = 0 that the sign of 3 pi m - 2b gives")
                h = sp.nsolve(A.subs(at), rho, changes[0], prec=DIGITS)
                if not sp.N(sp.diff(A, rho).subs({**at, rho: h}), DIGITS) > 0:
                    raise AssertionError(f"{METRIC}: the horizon of m > 0 is not simple")
                inside = {**at, rho: h - 1}
                if not (_out(chart, chart.geo.g[1, 1]).subs(inside) < 0 < _out(chart, chart.geo.g[0, 0]).subs(inside)):
                    raise AssertionError(f"{METRIC}: rho is not a time beyond the horizon")
            elif changes:
                raise AssertionError(f"{METRIC}: m < 0 has a horizon at {changes}")
    # The control of the count: the symmetric member k = -1/2 of the quasiglobal family has two horizons.
    two = written_out(rho, b, -sp.Rational(1, 2), 0).subs(b, 1)
    values = [sp.N(two.subs(rho, sp.Rational(i, 10)), DIGITS) for i in range(-400, 401)]
    if sum((u < 0) != (w < 0) for u, w in zip(values, values[1:])) != 2:
        raise AssertionError(f"{METRIC}: the control, two horizons at k = -1/2, rho_0 = 0, is not found")
    import json
    import verify_metrics as vm
    data = json.loads((vm.METRICS_DIR / "schwarzschild.json").read_text(encoding="utf-8"))
    published = next(c for c in data["coordinates"] if c["coords"][:2] == ["t", "r"])
    other = vm.Reader(published["coords"], [q["symbol"] for q in published["parameters"]], ())
    values = {tuple(e["indices"]): e["value"] for e in published["metric_components"]}
    names = published["coords"]
    tiny = sp.Rational(1, 10 ** 12)
    for draw in _points(53):
        mass, radius, angle = draw(3, 40), draw(50, 900), draw(2, 30, 11)
        same = {other.symbol[names[1]]: radius, other.symbol[names[2]]: angle}
        for key in other.parameters:
            same[other.parameters[key]] = 2 * mass
        here = {m: mass, b: tiny, rho: radius, X[2]: angle}
        for i in range(4):
            gap = _out(chart, chart.geo.g[i, i]).subs(here) - other(values.get((names[i], names[i]), "0")).subs(same)
            _zero(gap, f"Schwarzschild's published metric as b -> 0, slot {i}{i}", sp.Float("1e-15"), 80)
        _control(_out(chart, chart.geo.g[0, 0]).subs({**here, b: sp.Rational(1, 10)})
                 - other(values[(names[0], names[0])]).subs(same), "Schwarzschild's published metric at b = 1/10",
                 sp.Float("1e-15"), 80)


def chart_check(chart, system):
    _slope(chart, system)
    _field(chart, system)
    _regular(chart, system)
    if system == "quasiglobal":
        _quasiglobal(chart)
    else:
        _flat(chart)
