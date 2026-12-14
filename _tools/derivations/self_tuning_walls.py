"""The self tuning walls of Arkani-Hamed, Dimopoulos, Kaloper and Sundrum, Phys. Lett. B 480, 193
(2000), hep-th/0001197 (ADKS), and of Kachru, Schulz and Silverstein, Phys. Rev. D 62, 045021 (2000),
hep-th/0001206 (KSS): a flat wall of tension sigma(phi) in five dimensions with a massless scalar
phi in the bulk, which diverges at a naked singularity a finite proper distance from the wall on
each side.

Every chart is in the signature (-,+,+,+,+), in units with kappa = 8 pi G_5/c^4 = 2 and a canonical
scalar, T_ab = d_a phi d_b phi - g_ab((1/2)(d phi)^2 + V), so that off the wall

    R_ab = 2 d_a phi d_b phi + (4/3) V g_ab,    box phi = dV/dphi,

and the wall at n = 0, n the coordinate across it, puts -2 sigma g_mu nu delta(n)/sqrt(g_nn) into
G_mu nu along it, nothing into G_nn, and sigma'(phi) delta(n)/sqrt(g_nn) into box phi:

    proper     ADKS eq. (13) and KSS (2.37)-(2.39), ds^2 = f^{1/2}(-c^2dt^2 + dx^2) + dy^2,
               f = 1 - |y|/l, phi = phi_0 - (sqrt 6/4) ln f, sigma = (3/(4l)) e^{sqrt(8/3)(phi - phi_0)};
    conformal  Binetruy, Cline and Grojean, hep-th/0007029 (BCG), eqs. (6)-(8) and (10),
               ds^2 = u^{2/3}(-c^2dt^2 + dx^2 + dz^2), u = 1 - |z|/z_s, l = 3 z_s/4,
               phi = phi_0 - sqrt(2/3) ln u, sigma = (1/z_s) e^{sqrt(8/3)(phi - phi_0)}, their z_c written z_s;
    two_sided  KSS (2.18)-(2.26), the proper chart with the distance l_1 on the side y > 0 and l_2 on
               the side y < 0, phi = phi_0 - (sqrt 6/4) sgn(y) ln f, and on the wall
               sigma = (3/8)(1/l_1 + 1/l_2), d ln sigma/d phi = (2 sqrt 6/3)(l_2 - l_1)/(l_2 + l_1);
    moving     BCG eqs. (22)-(23), ds^2 = u^{2/3}(-c^2dt^2 + dx^2 + dz^2), u = 1 - |z|/z_s - gamma t,
               their conformal time tau written t and their h written gamma;
    negative_cosmological_constant
               Kanti, Olive and Pospelov, hep-ph/0002229 (KOP), eqs. (3.22), (3.28) and (3.29),
               ds^2 = F^{1/2}(-c^2dt^2 + dx^2) + dy^2, F = sinh(omega(l - |y|))/sinh(omega l),
               V = -3 omega^2/16, phi = phi_0 - (sqrt 6/4) ln(tanh(omega(l - |y|)/2)/tanh(omega l/2)),
               and on the wall sigma = (3 omega/4) coth(omega l), d ln sigma/d phi = sqrt(8/3)/cosh(omega l).

self_tuning_walls.md beside this file derives every chart and records every drawing decision.
"""
import sympy as sp
from sympy.core.function import AppliedUndef

METRIC = "self_tuning_walls"
CHARTS = ("proper", "conformal", "two_sided", "moving", "negative_cosmological_constant")
NAMES = {"proper": "Arkani-Hamed, Dimopoulos, Kaloper, and Sundrum, Proper Distance",
         "conformal": "Binétruy, Cline, and Grojean, Conformally Flat",
         "two_sided": "Kachru, Schulz, and Silverstein, Two Distances",
         "moving": "Binétruy, Cline, and Grojean, Moving Singularities",
         "negative_cosmological_constant": "Kanti, Olive, and Pospelov, Negative Cosmological Constant"}

ALONG = ["x_1", "x_2", "x_3"]
FLAT = "dx_1^2 + dx_2^2 + dx_3^2"
F_PROPER = "f = 1 - \\dfrac{|y|}{\\ell}"
F_TWO = "f = 1 - \\dfrac{|y| + y}{2\\ell_1} - \\dfrac{|y| - y}{2\\ell_2}"
K_TWO = "k = \\dfrac{1 + \\mathrm{sgn}(y)}{2\\ell_1} + \\dfrac{1 - \\mathrm{sgn}(y)}{2\\ell_2}"
U_STATIC = "u = 1 - \\dfrac{|z|}{z_s}"
U_MOVING = "u = 1 - \\dfrac{|z|}{z_s} - \\gamma t"
F_ADS = "F = \\dfrac{\\sinh\\left(\\omega\\left(\\ell - |y|\\right)\\right)}{\\sinh\\left(\\omega\\ell\\right)}"
C_ADS = "C = \\coth\\left(\\omega\\left(\\ell - |y|\\right)\\right)"
COORDS = {"proper": ["t"] + ALONG + ["y"], "conformal": ["t"] + ALONG + ["z"], "two_sided": ["t"] + ALONG + ["y"],
          "moving": ["t"] + ALONG + ["z"], "negative_cosmological_constant": ["t"] + ALONG + ["y"]}
PARAMETERS = {
    "proper": ["\\ell", F_PROPER],
    "conformal": ["z_s", U_STATIC],
    "two_sided": ["\\ell_1", "\\ell_2", F_TWO, K_TWO],
    "moving": ["z_s", "\\gamma", U_MOVING],
    "negative_cosmological_constant": ["\\ell", "\\omega", F_ADS, C_ADS],
}
# Each chart holds the function of the distance it is written in as a name with declared first
# derivatives, so that no root of a sum in |y| or |z| is ever formed: the checker splits such a root
# with its leading term positive, |y| - l for l - |y|, and takes the value of the delta on the wall
# on the other branch, which turns the sign of the wall. The moving chart's components are built
# in the chart x^0 = ct, where u and its rates are written in x^0/c, beside the file's own in t.
HELD = {(METRIC, "proper"): ("f",), (METRIC, "conformal"): ("u",), (METRIC, "two_sided"): ("f",),
        (METRIC, "moving"): ("u",), (METRIC, "negative_cosmological_constant"): ("F", "C")}
SLOPE_Y = "-\\dfrac{\\mathrm{sgn}(y)}{\\ell}"
SLOPE_Z = "-\\dfrac{\\mathrm{sgn}(z)}{z_s}"
SLOPE_TWO = "-\\dfrac{1 + \\mathrm{sgn}(y)}{2\\ell_1} + \\dfrac{1 - \\mathrm{sgn}(y)}{2\\ell_2}"
RATES = {(METRIC, "proper"): {"f": {"y": SLOPE_Y}},
         (METRIC, "conformal"): {"u": {"z": SLOPE_Z}},
         (METRIC, "two_sided"): {"f": {"y": SLOPE_TWO}},
         (METRIC, "moving"): {"u": {"t": "-\\gamma", "z": SLOPE_Z}},
         (METRIC, "negative_cosmological_constant"): {
             "F": {"y": "-\\omega\\,\\mathrm{sgn}(y)\\,CF"},
             "C": {"y": "\\omega\\,\\mathrm{sgn}(y)\\left(C^2 - 1\\right)"}}}
CHART_PARAMETERS = {"moving": ["z_s", "\\gamma", "u = 1 - \\dfrac{|z|}{z_s} - \\dfrac{\\gamma t}{c}"]}
CHART_RATES = {"moving": {"u": {"t": "-\\dfrac{\\gamma}{c}", "z": SLOPE_Z}}}


def line(system, c2):
    """The line element of a chart, with c2 standing before dt^2."""
    if system in ("proper", "two_sided"):
        return "ds^2 = f^{1/2}\\left(-" + c2 + "dt^2 + " + FLAT + "\\right) + dy^2"
    if system == "negative_cosmological_constant":
        return "ds^2 = F^{1/2}\\left(-" + c2 + "dt^2 + " + FLAT + "\\right) + dy^2"
    return "ds^2 = u^{2/3}\\left(-" + c2 + "dt^2 + " + FLAT + " + dz^2\\right)"


REALS = " \\in (-\\infty, \\infty)"
TIMES = ["t" + REALS] + [x + REALS for x in ALONG]
DOMAINS = {
    "proper": TIMES + ["y \\in (-\\ell, \\ell)", "y = 0 \\;\\text{(the wall)}",
                       "y = \\pm\\ell \\;\\text{(the naked singularities)}"],
    "conformal": TIMES + ["z \\in (-z_s, z_s)", "z = 0 \\;\\text{(the wall)}",
                          "z = \\pm z_s \\;\\text{(the naked singularities)}"],
    "two_sided": TIMES + ["y \\in (-\\ell_2, \\ell_1)", "y = 0 \\;\\text{(the wall)}",
                          "y = -\\ell_2, \\; y = \\ell_1 \\;\\text{(the naked singularities)}"],
    "moving": TIMES + ["u > 0", "z = 0 \\;\\text{(the wall)}", "u = 0 \\;\\text{(the naked singularities)}"],
    "negative_cosmological_constant": TIMES + ["y \\in (-\\ell, \\ell)", "y = 0 \\;\\text{(the wall)}",
                                               "y = \\pm\\ell \\;\\text{(the naked singularities)}"],
}
_DIMS = {"t": "T", "x_1": "L", "x_2": "L", "x_3": "L", "y": "L", "z": "L", "\\ell": "L", "f": "1",
         "z_s": "L", "u": "1", "\\ell_1": "L", "\\ell_2": "L", "k": "1/L", "\\gamma": "1/T", "\\omega": "1/L",
         "F": "1", "C": "1"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


# -- printing ----------------------------------------------------------------------------------------

def _reduce_signs(e, s):
    return e.replace(lambda q: q.is_Pow and q.base == s and q.exp.is_Integer, lambda q: s ** (int(q.exp) % 2))


def _held_pretty(x, s, d, then_even, then_delta):
    """A `pretty` for a chart whose metric holds a held name of |x|: every value comes in the
    name, sgn(x) and the delta of x, and is printed as its part off the wall, split into the part
    even in sgn(x) and sgn(x) times the odd part, each put in the form `then_even` gives it
    (which is handed the sign it stands with, or None for the even part), plus the delta with its
    coefficient put in the form `then_delta` gives it."""
    def parts(value):
        v = sp.sympify(value).xreplace({sp.DiracDelta(x): d, sp.sign(x): s})
        if v.xreplace({a: sp.Dummy() for a in v.atoms(AppliedUndef)}).has(x):
            raise ValueError(f"{value} holds {x} outside a held name")
        regular = v.subs(d, 0)
        return regular, sp.expand((v - regular) / d)

    def pretty(value):
        regular, coefficient = parts(value)
        numerator, denominator = (_reduce_signs(sp.expand(side), s) for side in sp.fraction(sp.together(regular)))
        if denominator.has(s):
            raise ValueError(f"{value} keeps sgn({x}) below the line")
        even, odd = numerator.subs(s, 0), sp.expand((numerator - numerator.subs(s, 0)) / s)
        out = then_even(even / denominator, None) + s * then_even(odd / denominator, s)
        if _on_wall(out, x):
            raise ValueError(f"{value} holds a name on the wall off it: {out}")
        coefficient = _reduce_signs(sp.expand(coefficient), s)
        if coefficient != 0:
            if coefficient.has(s):
                raise ValueError(f"{value} has a delta times a function that jumps")
            out += then_delta(coefficient) * d
        return out
    return pretty


def _bare_has(v, x):
    """Whether v holds x outside the held names."""
    return v.xreplace({a: sp.Dummy() for a in v.atoms(AppliedUndef)}).has(x)


def _on_wall(v, x):
    """Whether v holds a held name at a point, as the checker's reading of a delta leaves f(0)."""
    return any(not any(arg.free_symbols for arg in a.args) for a in v.atoms(AppliedUndef))


def chart_spec(system):
    """One of the five charts, its values printed in its held name of the distance."""
    import chart_printer as cp
    import verify_metrics as vm

    coords = COORDS[system]
    parameters = CHART_PARAMETERS.get(system, PARAMETERS[system])
    rates = CHART_RATES.get(system, RATES[(METRIC, system)])
    held = vm.Reader(coords, parameters, (), held=HELD[(METRIC, system)], rates=rates)
    P = held.parameters
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": line(system, "c^2")},
            "chart_line_element": line(system, ""),
            "reduce": lambda value: vm.norm(held.by_rates(value)),
            "check": lambda chart: chart_check(chart, system)}
    if system in CHART_PARAMETERS:
        spec["chart_parameters"] = CHART_PARAMETERS[system]
    across = held.symbol["y" if system in ("proper", "two_sided", "negative_cosmological_constant") else "z"]
    _, overrides = cp.kink(across, sp.factor)
    s = next(p for p in overrides if p.name.startswith("_sgn"))
    d = next(p for p in overrides if p.name.startswith("_delta"))
    names = [P[n] for n in HELD[(METRIC, system)]]
    if system == "two_sided":
        l1, l2 = P["ell_1"], P["ell_2"]
        k = sp.Symbol("_k", positive=True)
        overrides[k] = "k"

        def then_even(value, sign):
            # The part even in sgn(y) and the odd part, each read on both sides with that side's
            # distance written 1/k; a part that agrees on both sides in k is written once in k.
            plus = sp.factor(sp.together(value.subs(l1, 1 / k)))
            minus = sp.factor(sp.together(value.subs(l2, 1 / k)))
            if plus.has(l1) or plus.has(l2) or minus.has(l1) or minus.has(l2):
                return sp.factor(value)
            return plus if sp.simplify(plus - minus) == 0 else sp.factor(value)

        def two_sided_pretty(value):
            v = sp.sympify(value)
            if isinstance(v, sp.Piecewise):
                # A scalar stated off the wall, where y is not zero.
                v = next(e for e, condition in v.args if condition == sp.true)
            v = v.replace(lambda e: isinstance(e, sp.Abs) and e.args[0] == across, lambda e: across * sp.sign(across))
            v = v.xreplace({sp.DiracDelta(across): d, sp.sign(across): s})
            regular = v.subs(d, 0)
            coefficient = _reduce_signs(sp.expand((v - regular) / d), s)
            numerator, denominator = (_reduce_signs(sp.expand(side), s) for side in sp.fraction(sp.together(regular)))
            plus = sp.factor(sp.together(numerator.subs(s, 1) / denominator.subs(s, 1)))
            minus = sp.factor(sp.together(numerator.subs(s, -1) / denominator.subs(s, -1)))
            # Off the wall each side holds its own distance alone; with it written 1/k, the
            # value is G(k) + sgn(y) H(k).
            gp, gm = plus.subs(l1, 1 / k), minus.subs(l2, 1 / k)
            if gp.has(l1) or gp.has(l2) or gm.has(l1) or gm.has(l2) or _bare_has(gp, across) or _bare_has(gm, across):
                raise ValueError(f"{value} holds the other side's distance or y off the wall: {gp}, {gm}")
            out = sp.factor((gp + gm) / 2) + s * sp.factor((gp - gm) / 2)
            if coefficient != 0:
                if coefficient.has(s):
                    raise ValueError(f"{value} has a delta times a function that jumps")
                out += sp.factor(coefficient) * d
            return out
        spec["pretty"] = spec["bracketed"] = two_sided_pretty
        spec["printer"] = {"lead": [l1, l2, k] + names, "last": [d], "overrides": overrides}
        spec["kretschmann_where"] = "y"
        return spec
    pretty = _held_pretty(across, s, d, lambda value, sign: sp.factor(value), sp.factor)
    spec["pretty"] = spec["bracketed"] = pretty
    lead = [P[n] for n in {"proper": ["ell"], "conformal": ["z_s"], "moving": ["z_s", "gamma"],
                           "negative_cosmological_constant": ["omega", "ell"]}[system]]
    spec["printer"] = {"lead": lead + names, "last": [d], "overrides": overrides}
    spec["kretschmann_where"] = across.name
    return spec


# -- the checks ------------------------------------------------------------------------------------
#
# Each chart is checked at events in thirty digits, apart from the printed tensors: the field
# equations of the bulk on both sides of the wall, the delta on the wall against the tension and
# the slope of its coupling that the chart's convention states, and each chart against the one it
# reduces to or is pulled back from.

VALUES = [{"ell": sp.Rational(13, 10), "ell_1": sp.Rational(9, 10), "ell_2": sp.Rational(17, 10),
           "z_s": sp.Rational(6, 5), "gamma": sp.Rational(3, 10), "omega": sp.Rational(7, 10)},
          {"ell": sp.Rational(1, 2), "ell_1": sp.Rational(2, 1), "ell_2": sp.Rational(3, 5),
           "z_s": sp.Rational(7, 10), "gamma": sp.Rational(-1, 4), "omega": sp.Rational(9, 4)}]
ACROSS = [sp.Rational(2, 5), sp.Rational(-7, 10)]     # the coordinate across, in units of its distance
LIGHT = sp.Rational(3, 2)                              # c, so that a factor of c that is lost is caught
MOMENT = sp.Rational(1, 2)                             # t of the moving chart's events, with u > 0
ROOT6 = sp.sqrt(6)


def _explicit(chart, value):
    """A value with the held names written out, wherever they stand, on the wall too, where the
    checker's reading of a delta leaves them as f(0)."""
    value = sp.sympify(value)
    for function, definition in chart.reader.held.items():
        value = value.replace(
            lambda e, function=function: isinstance(e, AppliedUndef) and e.func == function.func,
            lambda e, function=function, definition=definition:
                definition.subs(dict(zip(function.args, e.args)), simultaneous=True))
    return value.doit()


def _matrix(chart, m):
    return sp.Matrix(m).applyfunc(lambda e: _explicit(chart, e))


def _zero(value, what):
    if abs(complex(sp.N(value, DIGITS))) > TOLERANCE:
        raise AssertionError(f"{METRIC}: {what} fails, by {complex(sp.N(value, DIGITS))}")


def _scalar(chart, system):
    """The scalar less its value on the wall, and the potential, in the chart's own symbols."""
    X, P = chart.symbols, {k: _explicit(chart, v) for k, v in chart.reader.parameters.items()}
    if system == "proper":
        return -ROOT6 / 4 * sp.log(P["f"]), 0
    if system == "two_sided":
        return -ROOT6 / 4 * sp.sign(X[4]) * sp.log(P["f"]), 0
    if system in ("conformal", "moving"):
        return -sp.sqrt(sp.Rational(2, 3)) * sp.log(P["u"]), 0
    omega, ell = P["omega"], P["ell"]
    return (-ROOT6 / 4 * sp.log(sp.tanh(omega * (ell - sp.Abs(X[4])) / 2)),
            -3 * omega ** 2 / 16)


def _tension(chart, system):
    """The tension on the wall and its derivative in the scalar there, as the convention states them,
    with the moving chart's at the time of the event."""
    P = {k: _explicit(chart, v) for k, v in chart.reader.parameters.items()}
    if system == "proper":
        sigma = 3 / (4 * P["ell"])
        return sigma, sp.sqrt(sp.Rational(8, 3)) * sigma
    if system == "two_sided":
        l1, l2 = P["ell_1"], P["ell_2"]
        sigma = sp.Rational(3, 8) * (1 / l1 + 1 / l2)
        return sigma, 2 * ROOT6 / 3 * (l2 - l1) / (l2 + l1) * sigma
    if system == "conformal":
        sigma = 1 / P["z_s"]
        return sigma, sp.sqrt(sp.Rational(8, 3)) * sigma
    if system == "moving":
        on = P["u"].subs(chart.symbols[4], 0)
        sigma = on ** sp.Rational(-4, 3) / P["z_s"]
        return sigma, sp.sqrt(sp.Rational(8, 3)) * sigma
    omega, ell = P["omega"], P["ell"]
    sigma = 3 * omega / 4 * sp.coth(omega * ell)
    return sigma, sp.sqrt(sp.Rational(8, 3)) / sp.cosh(omega * ell) * sigma


def _events(chart, system, value):
    X, P = chart.symbols, chart.reader.parameters
    at = {P[name]: v for name, v in value.items() if name in P and P[name].is_Symbol}
    at[chart.reader.c] = LIGHT
    at.update({X[1]: sp.Rational(1, 7), X[2]: sp.Rational(-2, 9), X[3]: sp.Rational(5, 11)})
    at[X[0]] = LIGHT * MOMENT
    if system == "two_sided":
        return [{**at, X[4]: v * (value["ell_1"] if v > 0 else value["ell_2"])} for v in ACROSS]
    reach = value["z_s"] * (1 - abs(value["gamma"]) * MOMENT) if system == "moving" else \
        value["z_s"] if system == "conformal" else value["ell"]
    return [{**at, X[4]: v * reach} for v in ACROSS]


def _bulk(chart, system, at, what=""):
    """The Einstein and scalar equations of the bulk at an event off the wall."""
    X = chart.symbols
    g, ginv = _matrix(chart, chart.geo.g), _matrix(chart, chart.geo.ginv)
    ricci = _matrix(chart, chart.geo.ricci_ll())
    phi, V = _scalar(chart, system)
    grad = [sp.diff(phi, x) for x in X]
    for a in range(5):
        for b in range(a, 5):
            _zero((ricci[a, b] - 2 * grad[a] * grad[b] - sp.Rational(4, 3) * V * g[a, b]).subs(at),
                  f"{system}{what}: the Einstein equation in slot {chart.coords_tex[a]}{chart.coords_tex[b]} at {at}")
    root = sp.sqrt(-g.det())
    box = sum(sp.diff(root * ginv[a, a] * grad[a], X[a]) for a in range(5)) / root
    _zero(box.subs(at), f"{system}{what}: the equation of the scalar at {at}")


def _wall(chart, system, at):
    """The delta on the wall against the tension and the slope of its coupling, taken just off it."""
    import verify_metrics as vm
    X = chart.symbols
    n = X[4]
    D = sp.Symbol("_D")
    g, ginv = _matrix(chart, chart.geo.g), _matrix(chart, chart.geo.ginv)
    einstein = chart.geo.einstein_ll()
    sigma, slope = _tension(chart, system)
    phi, _ = _scalar(chart, system)
    near = {**at, n: sp.Rational(1, 10 ** 40)}
    for a in range(5):
        value = _explicit(chart, vm._at(einstein, (a, a))).xreplace({sp.DiracDelta(n): D})
        on = sp.diff(value, D).subs(D, 0)
        want = -2 * sigma * g[a, a] / sp.sqrt(g[4, 4]) if a < 4 else 0
        _zero((on - want).subs(near), f"{system}: the wall's delta in G_{chart.coords_tex[a]}{chart.coords_tex[a]}")
    # The delta of box phi is the jump of sqrt(-g) g^nn d_n phi across the wall over sqrt(-g), read
    # on both sides rather than by differentiating sgn(n), whose square is not reduced to 1 by diff.
    root = sp.sqrt(-g.det())
    flux = root * ginv[4, 4] * sp.diff(phi, n)
    far = {**at, n: -sp.Rational(1, 10 ** 40)}
    jump = (flux.subs(near) - flux.subs(far)) / root.subs(near)
    _zero(jump - (slope / sp.sqrt(g[4, 4])).subs(near), f"{system}: the wall's delta in box phi")


def _other(system):
    import chart_printer as cp
    import verify_metrics as vm
    spec = chart_spec(system)
    return cp.Chart(spec["system"]["coords"], spec.get("chart_parameters", spec["system"]["parameters"]),
                    spec["chart_line_element"], reduce=spec["reduce"], held=vm.HELD.get((METRIC, system), ()))


def _same_metric(chart, other, names, value, what, image=None):
    """This chart's metric against another's, the other's parameters put in this chart's by `names`,
    and, with `image`, the other chart's coordinate across written as a function of this chart's on
    the side where it is positive, the metric pulled back along it."""
    X, Y = chart.symbols, other.symbols
    at = {chart.reader.parameters[name]: v for name, v in value.items()
          if name in chart.reader.parameters and chart.reader.parameters[name].is_Symbol}
    theirs = _matrix(other, other.geo.g).subs(names, simultaneous=True)
    if image is None:
        theirs = theirs.subs(dict(zip(Y, X)), simultaneous=True)
    else:
        across = image(X[4])
        J = sp.diag(1, 1, 1, 1, sp.diff(across, X[4]))
        theirs = J.T * theirs.subs(dict(zip(Y, list(X[:4]) + [across])), simultaneous=True) * J
    ours = _matrix(chart, chart.geo.g)
    for side in ACROSS:
        if image is not None and side < 0:
            continue
        e = {**at, X[0]: LIGHT * MOMENT, X[1]: sp.Rational(1, 7), X[2]: sp.Rational(-2, 9),
             X[3]: sp.Rational(5, 11), X[4]: side * sp.Rational(1, 2), chart.reader.c: LIGHT}
        for a in range(5):
            for b in range(a, 5):
                _zero((ours[a, b] - theirs[a, b]).subs(e), f"{what}, slot {a}{b}")


def chart_check(chart, system):
    """Every chart against the field equations of the bulk on both sides of the wall and against
    the delta on the wall, and:

    conformal  the proper chart pulled back along y = l(1 - u^{4/3}), l = 3 z_s/4, on the side z > 0;
    two_sided  the proper chart at l_1 = l_2 = l;
    moving     the conformal chart at gamma = 0;
    negative_cosmological_constant
               the proper chart at omega l = 10^-12, to twenty two digits;
    proper     the scalar with sqrt 6/3 in place of sqrt 6/4 fails the bulk, so the check can fail."""
    P = chart.reader.parameters
    for value in VALUES:
        for e in _events(chart, system, value):
            _bulk(chart, system, e)
        _wall(chart, system, _events(chart, system, value)[0])
    if system == "proper":
        phi = _scalar(chart, system)[0] * sp.Rational(4, 3)
        X = chart.symbols
        ricci = _matrix(chart, chart.geo.ricci_ll())
        e = _events(chart, system, VALUES[0])[0]
        gap = (ricci[4, 4] - 2 * sp.diff(phi, X[4]) ** 2).subs(e)
        if abs(complex(sp.N(gap, DIGITS))) < TOLERANCE:
            raise AssertionError(f"{METRIC}: the proper chart solves the bulk with the wrong scalar")
        return
    proper = _other("proper")
    Q = proper.reader.parameters
    if system == "conformal":
        zs = P["z_s"]
        _same_metric(chart, proper, {Q["ell"]: 3 * zs / 4}, VALUES[0],
                     "conformal: the proper chart pulled back",
                     image=lambda z: 3 * zs / 4 * (1 - (1 - z / zs) ** sp.Rational(4, 3)))
    elif system == "two_sided":
        same = {P["ell_1"]: VALUES[0]["ell"], P["ell_2"]: VALUES[0]["ell"]}
        ours = _matrix(chart, chart.geo.g).subs(same)
        theirs = _matrix(proper, proper.geo.g).subs({Q["ell"]: VALUES[0]["ell"]}).subs(dict(zip(proper.symbols, chart.symbols)))
        for side in ACROSS:
            e = {chart.symbols[4]: side * VALUES[0]["ell"]}
            for a in range(5):
                _zero((ours[a, a] - theirs[a, a]).subs(e), f"two_sided: the proper chart at l_1 = l_2, slot {a}{a}")
    elif system == "moving":
        conformal = _other("conformal")
        R = conformal.reader.parameters
        ours = _matrix(chart, chart.geo.g).subs(P["gamma"], 0)
        theirs = _matrix(conformal, conformal.geo.g).subs(dict(zip(conformal.symbols, chart.symbols)))
        for side in ACROSS:
            e = {P["z_s"]: VALUES[0]["z_s"], R["z_s"]: VALUES[0]["z_s"], chart.symbols[4]: side * VALUES[0]["z_s"],
                 chart.symbols[0]: LIGHT * MOMENT, chart.reader.c: LIGHT}
            for a in range(5):
                _zero((ours[a, a] - theirs[a, a]).subs(e), f"moving: the conformal chart at gamma = 0, slot {a}{a}")
    else:
        small = sp.Rational(1, 10 ** 12)
        ours = _matrix(chart, chart.geo.g)
        theirs = _matrix(proper, proper.geo.g).subs(dict(zip(proper.symbols, chart.symbols)))
        for side in ACROSS:
            ell = VALUES[0]["ell"]
            e = {P["ell"]: ell, Q["ell"]: ell, P["omega"]: small / ell, chart.symbols[4]: side * ell}
            for a in range(5):
                _zero((ours[a, a] - theirs[a, a]).subs(e),
                      f"negative_cosmological_constant: the proper chart as omega l falls, slot {a}{a}")
