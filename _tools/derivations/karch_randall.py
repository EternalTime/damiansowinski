"""The wall of Karch and Randall, JHEP 05 (2001) 008, hep-th/0011156 (KR), with three dimensions of
space in anti-de Sitter space of five dimensions and radius L, below Randall and Sundrum's tension,
itself anti-de Sitter space of four dimensions of radius l = L cosh(r_0/L), and its companion above
that tension, which is de Sitter space of four dimensions.

Every chart is in the signature (-,+,+,+,+). Off the wall each solves R_ab = -(4/L^2) g_ab, and the
wall at r = 0 puts -(8 pi G_5/c^4) sigma g_mu nu delta(r) into G_mu nu along it and nothing into G_rr:

    global      KR eqs. (30) and (31) with |r|, their dimensionless time written ct/l, the warp factor
                a = cosh((r_0 - |r|)/L)/cosh(r_0/L) over anti-de Sitter slices in global coordinates,
                ds^2 = (a^2/cos^2 rho)(-c^2dt^2 + l^2(d rho^2 + sin^2 rho dOmega^2)) + dr^2;
    horospheric DeWolfe, Freedman, Gubser and Karch, hep-th/9909134, eqs. (16), (17) and (30), the same
                warp factor over the slices in horospheric coordinates,
                ds^2 = a^2(e^{2x_3/l}(-c^2dt^2 + dx_1^2 + dx_2^2) + dx_3^2) + dr^2;
    de_sitter   KR eq. (3), the de Sitter warp factor a = sinh((r_0 - |r|)/L)/sinh(r_0/L) over de Sitter
                slices of radius L sinh(r_0/L) in flat coordinates, H = c/(L sinh(r_0/L)), with
                Kaloper's form, hep-th/9905210, ds^2 = a^2(-c^2dt^2 + b^2 dx^2) + dr^2, b = e^{Ht}, printed
                in the chart x^0 = ct with b = e^{Ht/c} there, as the moving chart of self_tuning_walls is;
    poincare_one_side
                Karch and Randall, JHEP 06 (2001) 063, hep-th/0105132, eqs. (5), (8) and (9): one side
                of the wall in the Poincare chart of anti-de Sitter space, the wall w = z sinh(r_0/L),
                their C = sinh(r_0/L), so that l^2 = L^2(1 + C^2);
    global_one_side
                KR eqs. (32) and (33): one side of the wall in global coordinates of anti-de Sitter space,
                the wall sinh(chi) cos(psi) = sinh(r_0/L), their r~ and rho~ written chi and psi.

The tension is sigma = 3c^4 tanh(r_0/L)/(4 pi G_5 L) below the critical one and 3c^4 coth(r_0/L)/(4 pi G_5 L)
above it, so that (8 pi G_5/c^4) sigma = (6/L) tanh(r_0/L) or (6/L) coth(r_0/L).

The charts that cross the wall hold the warp factor and T = tanh((r_0 - |r|)/L), or C = coth((r_0 - |r|)/L)
above the critical tension, as names of r. The two are bound, a^2(1 - T^2) = L^2/l^2 and
a^2(C^2 - 1) = L^2H^2/c^2, and every value printed here is written with that relation applied, so
that the curvature of anti-de Sitter space prints as it is; the checker writes the names out in full,
where the relation holds by itself. karch_randall.md beside this file derives every chart.
"""
import mpmath
import sympy as sp
from sympy.core.function import AppliedUndef

METRIC = "karch_randall"
CHARTS = ("global", "horospheric", "de_sitter", "poincare_one_side", "global_one_side")
NAMES = {"global": "Global Anti-de Sitter Slices", "horospheric": "Horospheric Anti-de Sitter Slices",
         "de_sitter": "De Sitter Slices", "poincare_one_side": "Poincaré, One Side",
         "global_one_side": "Global, One Side"}

A_ADS = "a = \\dfrac{\\cosh((r_0 - |r|)/L)}{\\cosh(r_0/L)}"
T_ADS = "T = \\tanh((r_0 - |r|)/L)"
A_DS = "a = \\dfrac{\\sinh((r_0 - |r|)/L)}{\\sinh(r_0/L)}"
C_DS = "C = \\coth((r_0 - |r|)/L)"
ELL = "\\ell = L\\cosh(r_0/L)"
HUBBLE = "H = \\dfrac{c}{L\\sinh(r_0/L)}"
SCALE = "b = e^{Ht}"
SCALE_CHART = "b = e^{Ht/c}"
SPHERE = "d\\theta^2 + \\sin^2\\theta\\,d\\phi^2"

COORDS = {"global": ["t", "\\rho", "\\theta", "\\phi", "r"], "horospheric": ["t", "x_1", "x_2", "x_3", "r"],
          "de_sitter": ["t", "x_1", "x_2", "x_3", "r"], "poincare_one_side": ["t", "x_1", "x_2", "w", "z"],
          "global_one_side": ["t", "\\chi", "\\psi", "\\theta", "\\phi"]}
# The parameters the file declares, the radius l and the rate H written in L and r_0.
PARAMETERS = {"global": ["L", "r_0", ELL, A_ADS, T_ADS], "horospheric": ["L", "r_0", ELL, A_ADS, T_ADS],
              "de_sitter": ["L", "r_0", HUBBLE, A_DS, C_DS, SCALE], "poincare_one_side": ["L", "r_0"],
              "global_one_side": ["L", "r_0", ELL]}
# The parameters the charts are printed in: l and H free, bound to L and r_0 by the relation alone.
CHART_PARAMETERS = {"global": ["L", "r_0", "\\ell", A_ADS, T_ADS], "horospheric": ["L", "r_0", "\\ell", A_ADS, T_ADS],
                    "de_sitter": ["L", "r_0", "H", A_DS, C_DS, SCALE_CHART], "poincare_one_side": ["L", "r_0"],
                    "global_one_side": ["L", "r_0", "\\ell"]}
HELD = {(METRIC, "global"): ("a", "T"), (METRIC, "horospheric"): ("a", "T"), (METRIC, "de_sitter"): ("a", "C", "b")}
SLOPES = {"global": {"a": {"r": "-\\dfrac{\\mathrm{sgn}(r)\\,T\\,a}{L}"}, "T": {"r": "-\\dfrac{\\mathrm{sgn}(r)\\left(1 - T^2\\right)}{L}"}},
          "de_sitter": {"a": {"r": "-\\dfrac{\\mathrm{sgn}(r)\\,C\\,a}{L}"}, "C": {"r": "\\dfrac{\\mathrm{sgn}(r)\\left(C^2 - 1\\right)}{L}"},
                        "b": {"t": "\\dfrac{H\\,b}{c}"}}}
SLOPES["horospheric"] = SLOPES["global"]


def line(system, c2, chart=False):
    """The line element of a chart, with c2 standing before dt^2."""
    if system == "global":
        return ("ds^2 = \\dfrac{a^2}{\\cos^2\\rho}\\left(-" + c2 + "dt^2 + \\ell^2\\left(d\\rho^2 + \\sin^2\\rho\\left("
                + SPHERE + "\\right)\\right)\\right) + dr^2")
    if system == "horospheric":
        return "ds^2 = a^2\\left(e^{2x_3/\\ell}\\left(-" + c2 + "dt^2 + dx_1^2 + dx_2^2\\right) + dx_3^2\\right) + dr^2"
    if system == "de_sitter":
        return "ds^2 = a^2\\left(-" + c2 + "dt^2 + b^2\\left(dx_1^2 + dx_2^2 + dx_3^2\\right)\\right) + dr^2"
    if system == "poincare_one_side":
        return "ds^2 = \\dfrac{L^2}{z^2}\\left(-" + c2 + "dt^2 + dx_1^2 + dx_2^2 + dw^2 + dz^2\\right)"
    return ("ds^2 = L^2\\left(-\\dfrac{\\cosh^2\\chi}{\\ell^2}" + c2 + "dt^2 + d\\chi^2 + \\sinh^2\\chi\\left(d\\psi^2 + "
            "\\sin^2\\psi\\left(" + SPHERE + "\\right)\\right)\\right)")


REALS = " \\in (-\\infty, \\infty)"
WALL = "r = 0 \\;\\text{(the wall)}"
DOMAINS = {
    "global": ["t" + REALS, "\\rho \\in [0, \\pi/2)", "\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)", "r" + REALS, WALL,
               "\\rho \\to \\pi/2, \\; |r| \\to \\infty \\;\\text{(the boundary)}"],
    "horospheric": ["t" + REALS, "x_1" + REALS, "x_2" + REALS, "x_3" + REALS, "r" + REALS, WALL,
                    "|r| \\to \\infty \\;\\text{(the boundary)}"],
    "de_sitter": ["t" + REALS, "x_1" + REALS, "x_2" + REALS, "x_3" + REALS, "r \\in (-r_0, r_0)", WALL,
                  "r = \\pm r_0 \\;\\text{(the horizons)}"],
    "poincare_one_side": ["t" + REALS, "x_1" + REALS, "x_2" + REALS, "z \\in (0, \\infty)",
                          "w \\in (-\\infty, z\\sinh(r_0/L)]", "w = z\\sinh(r_0/L) \\;\\text{(the wall)}",
                          "z \\to 0, \\; w < 0 \\;\\text{(the half of the boundary kept)}"],
    "global_one_side": ["t" + REALS, "\\chi \\in [0, \\infty)", "\\psi \\in [0, \\pi]", "\\theta \\in [0, \\pi]",
                        "\\phi \\in [0, 2\\pi)", "\\sinh\\chi\\cos\\psi \\le \\sinh(r_0/L)",
                        "\\sinh\\chi\\cos\\psi = \\sinh(r_0/L) \\;\\text{(the wall)}",
                        "\\chi \\to \\infty, \\; \\psi > \\pi/2 \\;\\text{(the half of the boundary kept)}"],
}
_DIMS = {"t": "T", "x_1": "L", "x_2": "L", "x_3": "L", "r": "L", "\\rho": "1", "\\theta": "1", "\\phi": "1", "w": "L",
         "z": "L", "\\chi": "1", "\\psi": "1", "L": "L", "r_0": "L", "\\ell": "L", "a": "1", "T": "1", "C": "1",
         "H": "1/T", "b": "1"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


# -- printing ----------------------------------------------------------------------------------------

def _reduce_signs(e, s):
    return e.replace(lambda q: q.is_Pow and q.base == s and q.exp.is_Integer, lambda q: s ** (int(q.exp) % 2))


def _bound(probe, system):
    """The held name that is bound to the warp factor, and its square in the warp factor."""
    P = probe.parameters
    if system == "de_sitter":
        return P["C"], 1 + P["L"] ** 2 * P["H"] ** 2 / (probe.c ** 2 * P["a"] ** 2)
    return P["T"], 1 - P["L"] ** 2 / (P["ell"] ** 2 * P["a"] ** 2)


def _relation(value, X, square):
    """A value with every power of X above the first written by X^2 = square, and X cleared from below
    the line, which makes it unique: X is of degree two over the rest."""
    def parts(p):
        p = sp.expand(p)
        if not p.has(X):
            return p, sp.Integer(0)
        coefficients = sp.Poly(p, X).all_coeffs()[::-1]
        even = sum(c * square ** (k // 2) for k, c in enumerate(coefficients) if k % 2 == 0)
        odd = sum(c * square ** (k // 2) for k, c in enumerate(coefficients) if k % 2 == 1)
        return sp.expand(even), sp.expand(odd)
    numerator, denominator = sp.fraction(sp.together(value))
    n0, n1 = parts(numerator)
    d0, d1 = parts(denominator)
    if d1 != 0:
        n0, n1 = parts(sp.expand((n0 + n1 * X) * (d0 - d1 * X)))
        d0, d1 = sp.expand(d0 ** 2 - d1 ** 2 * square), 0
    return sp.together(n0 / d0) + X * sp.together(n1 / d0)


def _held_pretty(x, s, d, then):
    """A `pretty` for a chart whose metric holds names of |x|: every value comes in the names, sgn(x)
    and the delta of x, and is printed as its part off the wall, the part even in sgn(x) plus sgn(x)
    times the odd part, each put in the form `then` gives it, plus the delta with its coefficient."""
    def pretty(value):
        v = sp.sympify(value).xreplace({sp.DiracDelta(x): d, sp.sign(x): s})
        if v.xreplace({q: sp.Dummy() for q in v.atoms(AppliedUndef)}).has(x):
            raise ValueError(f"{value} holds {x} outside a held name")
        regular = v.subs(d, 0)
        coefficient = _reduce_signs(sp.expand((v - regular) / d), s)
        numerator, denominator = (_reduce_signs(sp.expand(side), s) for side in sp.fraction(sp.together(regular)))
        if denominator.has(s):
            raise ValueError(f"{value} keeps sgn({x}) below the line")
        even, odd = numerator.subs(s, 0), sp.expand((numerator - numerator.subs(s, 0)) / s)
        out = then(even / denominator) + s * then(odd / denominator)
        if coefficient != 0:
            if coefficient.has(s):
                raise ValueError(f"{value} has a delta times a function that jumps")
            out += then(coefficient) * d
        return out
    return pretty


def chart_spec(system):
    """One of the five charts; those crossing the wall printed in their held names of r."""
    import chart_printer as cp
    import verify_metrics as vm

    coords = COORDS[system]
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": line(system, "c^2")},
            "chart_line_element": line(system, "", chart=True),
            "chart_parameters": CHART_PARAMETERS[system],
            "check": lambda chart: chart_check(chart, system)}
    probe = vm.Reader(coords, CHART_PARAMETERS[system], (), held=HELD.get((METRIC, system), ()),
                      rates=SLOPES.get(system))
    P = probe.parameters
    if system not in SLOPES:
        lead = [P["L"]] + ([P["ell"]] if "ell" in P else [])
        spec["printer"] = {"lead": lead}
        return spec
    X, square = _bound(probe, system)
    spec["reduce"] = lambda value: _relation(vm.norm(probe.by_rates(value)), X, square)
    across = probe.symbol["r"]
    _, overrides = cp.kink(across, sp.factor)
    s = next(p for p in overrides if p.name.startswith("_sgn"))
    d = next(p for p in overrides if p.name.startswith("_delta"))
    names = [P["a"], X] + ([P["b"]] if system == "de_sitter" else [])
    spec["pretty"] = spec["bracketed"] = _held_pretty(across, s, d, sp.factor)
    lead = [P["L"], P["H"] if system == "de_sitter" else P["ell"]]
    spec["printer"] = {"lead": lead + names, "last": [d], "overrides": overrides}
    spec["kretschmann_where"] = "r"
    return spec


# -- the checks ------------------------------------------------------------------------------------
#
# Each chart is checked at events in thirty digits, apart from the printed tensors: the field equations
# of anti-de Sitter space on both sides of the wall, the delta on the wall against the tension the
# convention states, and the one-sided charts as the horospheric and global charts pulled back.

VALUES = [{"L": sp.Rational(13, 10), "r_0": sp.Rational(9, 10)}, {"L": sp.Rational(1, 2), "r_0": sp.Rational(7, 5)}]
ACROSS = [sp.Rational(2, 5), sp.Rational(-7, 10)]     # r in units of r_0, inside the horizons above the critical tension
LIGHT = sp.Rational(3, 2)                              # c, so that a factor of c that is lost is caught


def _numbers(chart, value):
    """Each parameter's value at an event: L and r_0 chosen, l and H written from them."""
    P = chart.reader.parameters
    L, r0 = value["L"], value["r_0"]
    at = {P["L"]: L, P["r_0"]: r0, chart.reader.c: LIGHT}
    if "ell" in P and P["ell"].is_Symbol:
        at[P["ell"]] = L * sp.cosh(r0 / L)
    if "H" in P and P["H"].is_Symbol:
        at[P["H"]] = LIGHT / (L * sp.sinh(r0 / L))
    return at


def _explicit(chart, value):
    """A value with the held names written out, wherever they stand, on the wall too."""
    value = sp.sympify(value)
    for function, definition in chart.reader.held.items():
        value = value.replace(
            lambda e, function=function: isinstance(e, AppliedUndef) and e.func == function.func,
            lambda e, function=function, definition=definition:
                definition.subs(dict(zip(function.args, e.args)), simultaneous=True))
    return value.doit()


def _zero(value, what):
    number = complex(sp.N(value, DIGITS))
    if abs(number) > TOLERANCE:
        raise AssertionError(f"{METRIC}: {what} fails, by {number}")


def _events(chart, system, value):
    X = chart.symbols
    base = {X[0]: sp.Rational(1, 3), X[1]: sp.Rational(1, 7), X[2]: sp.Rational(-2, 9), X[3]: sp.Rational(5, 11)}
    if system in ("global", "global_one_side"):
        base.update({X[1]: sp.Rational(3, 7), X[2]: sp.Rational(5, 9), X[3]: sp.Rational(4, 11)})
    if system == "global_one_side":
        base[X[4]] = sp.Rational(2, 3)
        return [{**base, X[1]: sp.Rational(1, 5)}, {**base, X[1]: sp.Rational(9, 5), X[2]: sp.Rational(12, 7)}]
    if system == "poincare_one_side":
        return [{**base, X[4]: sp.Rational(3, 4)}, {**base, X[3]: sp.Rational(-6, 5), X[4]: sp.Rational(1, 3)}]
    return [{**base, X[4]: v * value["r_0"]} for v in ACROSS]


def _bulk(chart, system, value):
    g, ricci = chart.geo.g, sp.Matrix(chart.geo.ricci_ll())
    at = _numbers(chart, value)
    L = value["L"]
    for e in _events(chart, system, value):
        for a in range(5):
            for b in range(a, 5):
                _zero(_explicit(chart, ricci[a, b] + 4 * g[a, b] / L ** 2).subs({**at, **e}),
                      f"{system}: R + (4/L^2) g in slot {chart.coords_tex[a]}{chart.coords_tex[b]} at {e}")


def _wall(chart, system, value):
    """The delta in G_ab on the wall against -(6/L) tanh(r_0/L) g_ab, or coth above the critical
    tension, along the wall, and nothing across it."""
    import verify_metrics as vm
    D = sp.Symbol("_D")
    at = _numbers(chart, value)
    L, r0 = value["L"], value["r_0"]
    kappa_sigma = 6 / L * (sp.coth(r0 / L) if system == "de_sitter" else sp.tanh(r0 / L))
    r = chart.symbols[4]
    e = {**_events(chart, system, value)[0], r: sp.Rational(1, 10 ** 40)}
    einstein = chart.geo.einstein_ll()
    for a in range(5):
        v = _explicit(chart, vm._at(einstein, (a, a))).xreplace({sp.DiracDelta(r): D})
        on = sp.diff(v, D).subs(D, 0)
        want = -kappa_sigma * _explicit(chart, chart.geo.g[a, a]) if a < 4 else 0
        _zero((on - want).subs({**at, **e}), f"{system}: the wall's delta in G_{chart.coords_tex[a]}{chart.coords_tex[a]}")


def _other(system):
    import chart_printer as cp
    import verify_metrics as vm
    spec = chart_spec(system)
    return cp.Chart(spec["system"]["coords"], spec["chart_parameters"], spec["chart_line_element"],
                    reduce=spec.get("reduce"), held=HELD.get((METRIC, system), ()))


def _pulled_back(chart, source, image, value, events, what):
    """The source chart's metric pulled back along `image`, a map from this chart's coordinates into
    the source's, against this chart's metric, slot by slot at each event."""
    X, Y = chart.symbols, source.symbols
    J = sp.Matrix(5, 5, lambda i, j: sp.diff(image[i], X[j]))
    theirs = _explicit(source, source.geo.g).subs(dict(zip(Y, image)), simultaneous=True)
    at = {**_numbers(chart, value), **_numbers(source, value)}
    ours = _explicit(chart, chart.geo.g)
    for e in events:
        pulled = (J.T * theirs * J).subs({**at, **e})
        for a in range(5):
            for b in range(a, 5):
                _zero(pulled[a, b] - ours[a, b].subs({**at, **e}), f"{what}, slot {a}{b} at {e}")


def chart_check(chart, system):
    """Every chart against R_ab = -(4/L^2) g_ab off the wall, those crossing the wall against the delta
    on it, and:

    horospheric        as r_0 grows, the warp factor of Randall and Sundrum, e^{-|r|/L}, to twelve digits
                       at r_0 = 40L;
    poincare_one_side  the horospheric chart's side r > 0 pulled back along z = l e^{-x_3/l}/cosh((r_0 - r)/L),
                       w = l e^{-x_3/l} tanh((r_0 - r)/L), the wall w = z sinh(r_0/L) at r = 0;
    global_one_side    the global chart's side 0 < r < r_0 pulled back along KR eq. (32),
                       tan psi = coth((r_0 - r)/L) tan rho, cosh chi = cosh((r_0 - r)/L)/cos rho."""
    for value in VALUES:
        _bulk(chart, system, value)
        if system in SLOPES:
            _wall(chart, system, value)
    if system == "horospheric":
        P = chart.reader.parameters
        r = chart.symbols[4]
        L = VALUES[0]["L"]
        a = _explicit(chart, P["a"]).subs({P["L"]: L, P["r_0"]: 40 * L, r: sp.Rational(7, 10) * L})
        _zero((a - sp.exp(-sp.Rational(7, 10))) * 10 ** 10, "horospheric: the limit of Randall and Sundrum")
    elif system == "poincare_one_side":
        source = _other("horospheric")
        P = source.reader.parameters
        t, x1, x2, x3, r = source.symbols
        ell, L, r0 = P["ell"], P["L"], P["r_0"]
        v = (r0 - r) / L
        image = [t, x1, x2, ell * sp.exp(-x3 / ell) * sp.tanh(v), ell * sp.exp(-x3 / ell) / sp.cosh(v)]
        # Pulled back the other way: the source is the one-sided chart, read at the horospheric events.
        for value in VALUES:
            events = [{t: sp.Rational(1, 3), x1: sp.Rational(1, 7), x2: sp.Rational(-2, 9), x3: sp.Rational(5, 11),
                       r: f * value["r_0"]} for f in (sp.Rational(2, 5), sp.Rational(13, 5))]
            _pulled_back(source, chart, image, value, events, "poincare_one_side: the horospheric chart's side r > 0")
    elif system == "global_one_side":
        source = _other("global")
        P = source.reader.parameters
        t, rho, theta, phi, r = source.symbols
        L, r0 = P["L"], P["r_0"]
        v = (r0 - r) / L
        image = [t, sp.acosh(sp.cosh(v) / sp.cos(rho)), sp.atan(sp.tan(rho) / sp.tanh(v)), theta, phi]
        for value in VALUES:
            events = [{t: sp.Rational(1, 3), rho: sp.Rational(3, 7), theta: sp.Rational(5, 9), phi: sp.Rational(4, 11),
                       r: f * value["r_0"]} for f in (sp.Rational(2, 5), sp.Rational(4, 5))]
            _pulled_back(source, chart, image, value, events, "global_one_side: the global chart's side 0 < r < r_0")
