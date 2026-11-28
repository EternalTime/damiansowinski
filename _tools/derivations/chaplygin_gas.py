"""A Friedmann universe of one fluid, the Chaplygin gas, with p = -A c^2/rho: Kamenshchik, Moschella
and Pasquier, Phys. Lett. B 511, 265 (2001), gr-qc/0103004, and the generalised gas of their last
paragraph, p = -A c^2/rho^alpha, of Bento, Bertolami and Sen, Phys. Rev. D 66, 043507 (2002),
gr-qc/0202064.

Every chart is in the signature (-,+,+,+), with rho the mass density, A > 0 and b = B/A, where B is
the constant of integration of the conservation law d(rho a^3) = -(p/c^2) d(a^3):
    rho = A^{1/(1+alpha)} F,   F = (1 + b/a^n)^{3/n},   n = 3(1 + alpha),
    w = p/(rho c^2) = -a^n/(a^n + b),
    l^2 = 3c^2/(8 pi G A^{1/(1+alpha)}),
with l the radius of the de Sitter space of density A^{1/(1+alpha)}, so that 8 pi G rho/3 = c^2 F/l^2.
The Chaplygin gas is n = 6.

    cosmic                flat, n = 6, t the proper time of an observer at rest in the space, a(t) the
                          inverse of 6ct/l = ln((y+1)/(y-1)) - 2 arctan y + pi with y = (1 + b/a^6)^{1/4};
    scale_factor          flat, the scale factor a itself the time, c dt = l da/(a sqrt(F));
    curved_scale_factor   the same with space of curvature k at a = 1, (da/d(ct))^2 = a^2F/l^2 - k;
    scalar_field          flat, n = 6, b > 0, the time the scalar field psi whose universe is the
                          gas's, a^6 = b/sinh^2(3 psi), F = cosh(3 psi), psi < 0.

F and w of the charts in the scale factor, and a of the scalar field's, are names the charts define,
held with the slopes in RATES, so that every value is a rational function of them. The exponent n
stands for 3(1 + alpha) since the checker's canonical form reads one power a^n and not a product of
two. chaplygin_gas.md beside this file derives every chart and records every drawing decision.
"""
import random

import mpmath as mp
import sympy as sp

METRIC = "chaplygin_gas"
CHARTS = ("cosmic", "scale_factor", "curved_scale_factor", "scalar_field")
NAMES = {"cosmic": "Cosmic Time", "scale_factor": "Scale Factor Time",
         "curved_scale_factor": "Scale Factor Time, Curved", "scalar_field": "Scalar Field Time"}
FLAT = "\\left(dx^2 + dy^2 + dz^2\\right)"
CURVED = "\\left(\\dfrac{dr^2}{1 - kr^2} + r^2d\\theta^2 + r^2\\sin^2\\theta\\,d\\phi^2\\right)"
COORDS = {"cosmic": ["t", "x", "y", "z"], "scale_factor": ["a", "x", "y", "z"],
          "curved_scale_factor": ["a", "r", "\\theta", "\\phi"], "scalar_field": ["\\psi", "x", "y", "z"]}
DENSITY = "F = \\left(1 + \\dfrac{b}{a^n}\\right)^{\\frac{3}{n}}"
STATE = "w = -\\dfrac{a^n}{a^n + b}"
PARAMETERS = {
    "cosmic": ["b", "\\ell", "a = a(t)"],
    "scale_factor": ["n", "b", "\\ell", DENSITY, STATE],
    "curved_scale_factor": ["n", "b", "k", "\\ell", DENSITY, STATE],
    "scalar_field": ["b", "\\ell", "a = \\left(\\dfrac{\\sqrt{b}}{\\sinh(-3\\psi)}\\right)^{\\frac{1}{3}}"],
}
LINES = {
    "cosmic": "ds^2 = -<c2>dt^2 + a^2" + FLAT,
    "scale_factor": "ds^2 = -\\dfrac{\\ell^2}{a^2F}da^2 + a^2" + FLAT,
    "curved_scale_factor": "ds^2 = -\\dfrac{\\ell^2}{a^2F - k\\ell^2}da^2 + a^2" + CURVED,
    "scalar_field": "ds^2 = -\\dfrac{\\ell^2\\cosh(3\\psi)}{\\sinh^2(3\\psi)}d\\psi^2 + a^2" + FLAT,
}
REALS = [f"{x} \\in (-\\infty, \\infty)" for x in ("x", "y", "z")]
BANG = " \\;\\text{(the big bang)}"
DENSE = "a^n > -b"
DOMAINS = {
    "cosmic": ["t \\in (0, \\infty)"] + REALS + ["t \\to 0" + BANG],
    "scale_factor": ["a \\in (0, \\infty)"] + REALS
    + [DENSE, "a \\to 0 \\;\\text{(the big bang of a gas with}\\; b > 0 \\;\\text{and}\\; n > 0\\text{)}"],
    "curved_scale_factor": ["a \\in (0, \\infty)", "r \\in [0, \\infty) \\;\\text{for}\\; k \\le 0",
                            "r \\in [0, 1/\\sqrt{k}) \\;\\text{for}\\; k > 0",
                            "\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)", DENSE, "a^2F > k\\ell^2",
                            "r = 1/\\sqrt{k} \\;\\text{(the equator of the closed space, of which the chart covers half)}",
                            "a^2F = k\\ell^2 \\;\\text{(the least or the greatest scale factor)}"],
    "scalar_field": ["\\psi \\in (-\\infty, 0)"] + REALS + ["\\psi \\to -\\infty" + BANG],
}
_DIMS = {"t": "T", "a": "1", "\\psi": "1", "x": "L", "y": "L", "z": "L", "r": "L", "\\theta": "1", "\\phi": "1",
         "n": "1", "b": "1", "k": "1/L**2", "\\ell": "L", "F": "1", "w": "1"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
HELD = {(METRIC, "scale_factor"): ("F", "w"), (METRIC, "curved_scale_factor"): ("F", "w"),
        (METRIC, "scalar_field"): ("a",)}
_SLOPES = {"F": {"a": "-\\dfrac{3(1 + w)F}{a}"}, "w": {"a": "\\dfrac{nw(1 + w)}{a}"}}
RATES = {(METRIC, "scale_factor"): _SLOPES, (METRIC, "curved_scale_factor"): _SLOPES,
         (METRIC, "scalar_field"): {"a": {"\\psi": "-a\\coth(3\\psi)"}}}
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def in_cosh(x):
    """A `pretty` for the scalar field's chart, whose values the checker hands back in e^psi: each is written
    in S = sinh x and C = cosh x, every even power of S in a sum by S^2 = C^2 - 1, so that a value is a rational
    function of C, or S times one, and a factor C^2 - 1 is S^2 again."""
    S, C = sp.symbols("_S _C", positive=True)

    def reduced(p):
        return sp.expand(sp.reduced(sp.expand(p), [S ** 2 - C ** 2 + 1], S, C)[1])

    def pretty(value):
        v = sp.sympify(value).subs({sp.sinh(x): S, sp.cosh(x): C})
        num, den = (sp.expand(side) for side in sp.fraction(sp.together(v)))
        wave = lambda e: isinstance(e, sp.exp) and sp.expand(e.args[0] / x).is_Integer  # noqa: E731
        num, den = (reduced(side.replace(wave, lambda e: (S + C) ** sp.expand(e.args[0] / x))) for side in (num, den))
        flip = den.subs(S, -S)
        num, den = reduced(num * flip), reduced(den * flip)
        even, odd = num.subs(S, 0), sp.expand((num - num.subs(S, 0)) / S)
        if den.has(S) or (even != 0 and odd != 0):
            raise ValueError(f"{METRIC}: {value} is neither even nor odd in psi")
        powers = {f: 0 for f in (C - 1, C + 1)}
        parts = []                              # multiplied together at once, so that no number is spread over a sum
        for side, sign in zip(sp.fraction(sp.cancel((odd if odd != 0 else even) / den)), (1, -1)):
            content, factors = sp.factor_list(side)
            parts.append(content ** sign)
            for factor, m in factors:
                if factor in powers:
                    powers[factor] += sign * m
                else:
                    parts.append(factor.subs({S: sp.sinh(x), C: sp.cosh(x)}) ** (sign * m))
        if powers[C - 1] != powers[C + 1]:
            raise ValueError(f"{METRIC}: {value} holds a half of sinh squared")
        return sp.Mul(*parts, sp.sinh(x) ** (2 * powers[C - 1] + (1 if odd != 0 else 0)))
    return pretty


def in_factors(names):
    """A `pretty` that writes each sum of `names` whole, with the sign it has there."""
    def pretty(value):
        v = sp.factor(value)
        for total, name in names.items():
            for sign in (1, -1):
                v = v.replace(lambda e, sign=sign: e.is_Add and sp.expand(e - sign * total) == 0, lambda e, sign=sign: sign * name)
        return v
    return pretty


def chart_spec(system):
    import verify_metrics as vm

    coords, parameters, key = COORDS[system], PARAMETERS[system], (METRIC, system)
    probe = vm.Reader(coords, parameters, (), held=HELD.get(key, ()), rates=RATES.get(key))
    X = [probe.symbol[n] for n in coords]
    P = probe.parameters
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": parameters, "line_element": LINES[system].replace("<c2>", "c^2")},
            "chart_line_element": LINES[system].replace("<c2>", ""),
            "check": lambda chart: chart_check(chart, system)}
    if system == "cosmic":
        spec["time"] = "t"
        spec["printer"] = {"primed": ["a"], "lead": [P["a"]]}
        spec["ricci_scalar"] = "6\\left(\\dfrac{a''}{a} + \\dfrac{\\left(a'\\right)^2}{a^2}\\right)"
        spec["kretschmann"] = "12\\left(\\left(\\dfrac{a''}{a}\\right)^2 + \\dfrac{\\left(a'\\right)^4}{a^4}\\right)"
        return spec
    spec["reduce"] = lambda value: vm.norm(probe.by_rates(value))
    if system == "scalar_field":
        psi = X[0]
        spec["pretty"] = in_cosh(3 * psi)
        spec["printer"] = {"lead": [P["ell"], P["a"]], "factors": [P["ell"], P["a"]], "arguments": {3 * psi: "3\\psi"}}
        spec["rewrite"] = [("\\dfrac{" + n + "\\cosh(3\\psi)}{\\sinh(3\\psi)}", n + "\\coth(3\\psi)")
                           for n in ("", "2", "a^2")]
        cosh = "\\cosh(3\\psi)"
        spec["ricci_scalar"] = "\\dfrac{3}{\\ell^2}\\left(" + cosh + " + \\dfrac{3}{" + cosh + "}\\right)"
        spec["kretschmann"] = ("\\dfrac{3}{\\ell^4}\\left(5\\cosh^2(3\\psi) - 6 + \\dfrac{9}{\\cosh^2(3\\psi)}\\right)")
        return spec
    F, w, a, ell = P["F"], P["w"], X[0], P["ell"]
    spec["printer"] = {"lead": [ell, a, *X[1:], F, w], "factors": [ell, a, *X[1:], F], "rising": [w]}
    if system == "curved_scale_factor":
        r, k = X[1], P["k"]
        space, rate = sp.Symbol("_space", positive=True), sp.Symbol("_rate", positive=True)
        spec["printer"]["named"] = {space: "1 - kr^2", rate: "a^2F - k\\ell^2"}
        spec["pretty"] = in_factors({1 - k * r ** 2: space, a ** 2 * F - k * ell ** 2: rate})
    spec["ricci_scalar"] = "\\dfrac{3\\left(1 - 3w\\right)F}{\\ell^2}"
    spec["kretschmann"] = "\\dfrac{3F^2\\left(4 + \\left(1 + 3w\\right)^2\\right)}{\\ell^4}"
    return spec


# -- the checks ------------------------------------------------------------------------------------
#
# Each chart is held at points, in thirty digits and with no symbolic determinant, to the Einstein
# equations of the gas with the density the conservation law asks for,
#     G^0_0 = -3F/l^2,   G^i_i = 8 pi G p/c^4 = -3F^{-alpha}/l^2,   alpha = n/3 - 1,
# and everything else of G^mu_nu zero: w of the two charts in the scale factor stands in G^i_i alone, so
# this holds its definition to the equation of state. The cosmic chart's a(t) is held to its closed form
# as well, and the scalar field's chart to the scale factor chart pulled back and to the Einstein and
# wave equations of the field with the potential V.

def _zero(value, what, tolerance=TOLERANCE):
    size = abs(complex(sp.N(value, DIGITS)))
    if size > tolerance:
        raise AssertionError(f"{METRIC}: {what} fails, by {size}")


def _points(seed, count=5):
    rng = random.Random(seed)
    for _ in range(count):
        yield lambda low, high, d=13: sp.Rational(rng.randint(low, high), d)


def _out(chart, expression):
    """The value with every derivative of a held name written by its slope and every name written out."""
    held = chart.reader.held
    value = chart.reader.by_rates(expression) if chart.reader.rates else sp.sympify(expression)
    return value.subs(held).subs(held).doit() if held else value


def _mixed(chart):
    geo = chart.geo
    lower = geo.einstein_ll()
    return [[sum(geo.ginv[i, k] * sp.sympify(lower[k][j]) for k in range(4)) for j in range(4)] for i in range(4)]


def time_of(a, b, ell=1):
    """ct at the scale factor a of the flat universe of the Chaplygin gas, zero at the big bang."""
    y = (1 + b / mp.mpf(a) ** 6) ** mp.mpf("0.25")
    return ell * (mp.log((y + 1) / (y - 1)) - 2 * mp.atan(y) + mp.pi) / 6


def _gas(chart, system):
    """The Einstein equations of the gas at points, for both signs of b and of n where the chart has them."""
    R, X = chart.reader, chart.symbols
    P = R.parameters
    mixed = _mixed(chart)
    ell, b = P["ell"], P["b"]
    for k, draw in enumerate(_points(2001)):
        n = P.get("n")
        nv = sp.Integer(6) if n is None or k == 0 else draw(5, 120)
        if n is not None and k == 3:
            nv = -draw(5, 120)
        av, bv, lv = draw(7, 40), draw(2, 30), draw(5, 30)
        if n is not None and k in (2, 3):
            bv = -av ** nv * sp.Rational(2, 5)            # a phantom gas, with a^n > -b
        Fv = (1 + bv / av ** nv) ** (3 / nv)
        at = {ell: lv, b: bv, R.c: draw(5, 30)}
        at.update({x: draw(2, 20, 17) for x in X[1:]})
        if n is not None:
            at.update({n: nv, X[0]: av})
        if system == "curved_scale_factor":
            at[P["k"]] = Fv * av ** 2 / lv ** 2 * sp.Rational([-3, 0, 2, 1, -1][k], 5)
            at[X[1]] = sp.Rational(1, 50)
        if system == "scalar_field":
            psi = -draw(2, 12)
            at[X[0]] = psi
            Fv = sp.cosh(3 * psi)
        pressure = -Fv ** (1 - nv / 3)
        for i in range(4):
            for j in range(4):
                value = mixed[i][j]
                if system == "cosmic":
                    # da/d(ct) = a sqrt(F)/l with F = sqrt(1 + b/a^6), and its derivative along ct.
                    A, s = P["a"], sp.Symbol("s", positive=True)
                    rate = s * (1 + b / s ** 6) ** sp.Rational(1, 4) / ell
                    value = sp.sympify(value).subs(sp.Derivative(A, (X[0], 2)), (rate * sp.diff(rate, s)).subs(s, A))
                    value = value.subs(sp.Derivative(A, X[0]), rate.subs(s, A)).subs(A, s).subs(s, av)
                want = 0 if i != j else (-3 * Fv / lv ** 2 if i == 0 else 3 * pressure / lv ** 2)
                _zero(_out(chart, value).subs(at) - want, f"{system}: G^{i}_{j} of the gas", sp.Float("1e-20"))
        # The check can fail: dust of the same density has no pressure.
        if abs(float(pressure)) < 1e-6:
            raise AssertionError(f"{METRIC}: {system}: the point has no pressure to check")
    for name, along in RATES.get((METRIC, system), {}).items():
        for coord, rate in along.items():
            at = {X[0]: sp.Rational(-2, 5) if system == "scalar_field" else sp.Rational(6, 5), b: sp.Rational(4, 7), ell: 1}
            if "n" in P:
                at[P["n"]] = sp.Rational(22, 7)
            slope = sp.diff(R.held[P[name]], R.symbol[coord]) - _out(chart, R(rate))
            _zero(slope.subs(at), f"{system}: the slope of {name}")


def _cosmic_time():
    """The closed form of t is the proper time of a/(da/dt) and is zero at the big bang."""
    with mp.workdps(40):
        for a, b, ell in ((mp.mpf("0.7"), mp.mpf("0.4"), mp.mpf(2)), (mp.mpf("1.9"), mp.mpf(3), mp.mpf("0.6"))):
            F = mp.sqrt(1 + b / a ** 6)
            slope = mp.diff(lambda x: time_of(x, b, ell), a, h=mp.mpf(10) ** -14)
            if abs(slope - ell / (a * mp.sqrt(F))) > mp.mpf(10) ** -12:
                raise AssertionError(f"{METRIC}: cosmic: the closed form is not the integral of da/(aH)")
            # Near the big bang a^3 = (9/4) sqrt(b) (ct/l)^2, dust's, so ct = (2/3) l a^{3/2}/b^{1/4}.
            small = mp.mpf(10) ** -3
            if abs(time_of(small, b, ell) / (2 * ell * small ** 1.5 / (3 * b ** mp.mpf("0.25"))) - 1) > mp.mpf(10) ** -6:
                raise AssertionError(f"{METRIC}: cosmic: t is not zero at the big bang")


def _scalar(chart):
    """The chart is the scale factor chart at n = 6 along a(psi), and psi solves the field equations,
    G_mn = 3 d_m psi d_n psi - (3/2) g_mn ((d psi)^2 + 2V/l^2) and Box psi = V'/l^2, with
    V = (cosh(3 psi) + 1/cosh(3 psi))/2."""
    import chart_printer as cp
    R, X = chart.reader, chart.symbols
    P = R.parameters
    psi, ell, b, a = X[0], P["ell"], P["b"], P["a"]
    other = cp.Chart(COORDS["scale_factor"], PARAMETERS["scale_factor"], LINES["scale_factor"],
                     held=HELD[(METRIC, "scale_factor")])
    oP, held = other.reader.parameters, other.reader.held
    g = sp.Matrix(other.geo.g).subs(held).subs(held)
    scale = R.held[a]
    there = {oP["n"]: 6, oP["b"]: b, oP["ell"]: ell, other.symbols[0]: scale}
    V = (sp.cosh(3 * psi) + 1 / sp.cosh(3 * psi)) / 2
    mine = sp.Matrix(chart.geo.g)
    ginv = chart.geo.ginv
    einstein = chart.geo.einstein_ll()
    for draw in _points(511, 3):
        at = {psi: -draw(2, 12), b: draw(2, 30), ell: draw(5, 30), **{x: draw(2, 20, 17) for x in X[1:]}}
        J = sp.diag(sp.diff(scale, psi), 1, 1, 1)
        pulled = J * g.subs(there) * J
        for i in range(4):
            _zero((pulled[i, i] - _out(chart, mine[i, i])).subs(at), f"scalar_field: the scale factor chart, slot {i}")
        grad2 = _out(chart, ginv[0, 0])
        for i in range(4):
            for j in range(4):
                source = (3 if i == j == 0 else 0) - sp.Rational(3, 2) * _out(chart, mine[i, j]) * (grad2 + 2 * V / ell ** 2)
                _zero((_out(chart, einstein[i][j]) - source).subs(at), f"scalar_field: the field's Einstein equation {i}{j}")
        root = sp.sqrt(-_out(chart, mine[0, 0]) * _out(chart, mine[1, 1]) ** 3)
        box = sp.diff(root * grad2, psi) / root
        _zero((box - sp.diff(V, psi) / ell ** 2).subs(at), "scalar_field: the field's wave equation")


def chart_check(chart, system):
    _gas(chart, system)
    if system == "cosmic":
        _cosmic_time()
    if system == "scalar_field":
        _scalar(chart)
