"""Walls of scalar field with a thickness, in five dimensions: warp factors in closed form over flat
slices, ds^2 = a^2(-c^2 dt^2 + dx_1^2 + dx_2^2 + dx_3^2) + dr^2 with r the proper distance, the same in
the conformally flat coordinate z with dz = dr/a, and over slices that are de Sitter or anti-de Sitter
space. delta is the thickness of the wall and L the radius of the anti-de Sitter space far from it.

gremm            Gremm, Phys. Lett. B 478, 434 (2000), hep-th/9912060, eqs. (2.1), (2.7), (2.9) and
                 (2.10): a = (2 cosh(r/delta))^{-b}, phi = sqrt(6b) arctan tanh(r/2 delta) and
                 W = (3b/delta) sin(sqrt(2/3b) phi), with his c written 1/delta. His printed potential
                 (2.8) has the sign of its cosine reversed\\; V = W_phi^2/8 - W^2/3 is
                 (3b/8 delta^2)[(1 - 4b) + (1 + 4b) cos(sqrt(8/3b) phi)].
gremm_conformal  Gremm's (3.3) at b = 1, the warp factor 1/(4 + z^2/delta^2) in coordinates twice these\\;
                 here a^2 = 1/(1 + z^2/L^2) with L = delta, which is (4.16) of Csaki, Erlich, Hollowood
                 and Shirman, Nucl. Phys. B 581, 309 (2000), hep-th/0001033, at alpha = 3/2.
dewolfe          DeWolfe, Freedman, Gubser and Karch, Phys. Rev. D 62, 046008 (2000), hep-th/9909134,
                 eqs. (46) to (48): phi = (kappa/sqrt(beta)) tanh(beta r) up to a constant and
                 A = -(kappa^2/9 beta)(4 ln cosh(beta r) + tanh^2(beta r)), with delta = 1/beta and
                 1/L = 4 kappa^2/9.
csaki            Csaki, Erlich, Hollowood and Shirman, eq. (4.18) at alpha = 3/2 with k = 1/L and
                 mu = 1/delta: a = 1/U, U = 1 + (delta/L) ln cosh(z/delta). Their Sec. 2 makes the wall
                 from one scalar\\; phi'^2 = 3U''/(2U) in the units of gremm.
double_wall      Melfo, Pantoja and Skirzewski, Phys. Rev. D 67, 105003 (2003), gr-qc/0211081, eqs. (36)
                 to (38): a = (1 + (z/delta)^{2s})^{-1/2s} for odd s, with
                 phi = (sqrt(3(2s - 1))/s) arctan (z/delta)^s in units 8 pi G_5 = 1, kappa = 1; the page prints
                 phi/sqrt(2) and V/2, the same wall with kappa = 2.
bloch            Bazeia and Gomes, JHEP 05 (2004) 012, hep-th/0403141, eqs. (2.6), (2.7), and (2.14) to (2.18), lengths restored:
                 A = (1/9 rho)[(1 - 3 rho) tanh^2(r/delta) - 2 ln cosh(r/delta)], phi = tanh(r/delta) and
                 chi = sqrt(1/rho - 2) sech(r/delta), 0 < rho < 1/2, so L = 9 rho delta/2.
ds_slices        Wang, Phys. Rev. D 66, 024024 (2002), hep-th/0201051, eqs. (1) and (5): a = cosh^{-n}(z/delta)
                 over de Sitter slices of Hubble rate nc/delta in their own metric, 0 < n < 1, with
                 phi = sqrt(3n(1 - n)) arcsin tanh(z/delta) in units 8 pi G_5 = 1, kappa = 1; the page prints
                 phi/sqrt(2) and V/2, as for the double wall.
ads_slices       Wang's eqs. (34) and (35): a = cos^{-n}(z/delta) over anti-de Sitter slices, n > 1, with
                 phi = sqrt(3n(n - 1)) arcsinh tan(z/delta), printed as phi/sqrt(2) and V/2 too.

Every chart names its warp factor and the functions its slope and second derivative hold, so that every
printed value is rational in the names. Each chart is checked at points, in forty digits,
independently of the printed tensors: its metric against its source's warp factor, Einstein's equations
with the source's fields and potential in units kappa = 2, and in kappa = 1 too where the source prints it, the wave equation of every field, the first
order equations where the source has them, the Ricci scalar of anti-de Sitter space far from a flat wall,
and the chart it is another coordinate of or a special case of. thick_walls.md beside this file records
each chart's source and every drawing decision.
"""
import sympy as sp

METRIC = "thick_walls"
CHARTS = ("gremm", "gremm_conformal", "dewolfe", "csaki", "double_wall", "bloch", "ds_slices", "ads_slices")
NAMES = {"gremm": "Gremm, Proper Distance", "gremm_conformal": "Gremm, Conformally Flat",
         "dewolfe": "DeWolfe, Freedman, Gubser, and Karch", "csaki": "Csáki, Erlich, Hollowood, and Shirman",
         "double_wall": "Double Wall", "bloch": "Bloch Brane", "ds_slices": "De Sitter Slices",
         "ads_slices": "Anti-de Sitter Slices"}
ALONG = ["x_1", "x_2", "x_3"]
PROPER = ("gremm", "dewolfe", "bloch")
FIFTH = {system: "r" if system in PROPER else "z" for system in CHARTS}
COORDS = {system: ["t"] + ALONG + [FIFTH[system]] for system in CHARTS}


def _of(name, system, function):
    return f"{name} = {function}\\left(\\dfrac{{{FIFTH[system]}}}{{\\delta}}\\right)"


def _tanh(system):
    return _of("T", system, "\\tanh")


def _sech(system):
    return f"S = \\dfrac{{1}}{{\\cosh^2\\left(\\dfrac{{{FIFTH[system]}}}{{\\delta}}\\right)}}"


PARAMETERS = {
    "gremm": ["\\delta", "b", "a = \\left(2\\cosh\\left(\\dfrac{r}{\\delta}\\right)\\right)^{-b}", _tanh("gremm"),
              _sech("gremm")],
    "gremm_conformal": ["L"],
    "dewolfe": ["\\delta", "L",
                "a = e^{-\\frac{\\delta}{L}\\ln\\left(\\cosh\\left(\\frac{r}{\\delta}\\right)\\right)"
                " - \\frac{\\delta}{4L}\\tanh^2\\left(\\frac{r}{\\delta}\\right)}", 
                "h = \\dfrac{1}{2L}\\tanh\\left(\\dfrac{r}{\\delta}\\right)"
                "\\left(3 - \\tanh^2\\left(\\dfrac{r}{\\delta}\\right)\\right)", _sech("dewolfe")],
    "csaki": ["\\delta", "L", "U = 1 + \\dfrac{\\delta}{L}\\ln\\left(\\cosh\\left(\\dfrac{z}{\\delta}\\right)\\right)",
              _tanh("csaki"), _sech("csaki")],
    "double_wall": ["\\delta", "s", "q = \\left(\\dfrac{z}{\\delta}\\right)^{2s - 2}",
                    "a = \\left(1 + \\dfrac{q\\,z^2}{\\delta^2}\\right)^{-1/(2s)}"],
    "bloch": ["\\delta", "\\rho",
              "a = e^{\\frac{1 - 3\\rho}{9\\rho}\\tanh^2\\left(\\frac{r}{\\delta}\\right)"
              " - \\frac{2}{9\\rho}\\ln\\left(\\cosh\\left(\\frac{r}{\\delta}\\right)\\right)}", 
              "h = \\dfrac{2}{9\\rho\\,\\delta}\\tanh\\left(\\dfrac{r}{\\delta}\\right)"
              "\\left(3\\rho + \\left(1 - 3\\rho\\right)\\tanh^2\\left(\\dfrac{r}{\\delta}\\right)\\right)",
              "k = \\dfrac{2}{3\\rho\\,\\delta^2\\cosh^2\\left(\\dfrac{r}{\\delta}\\right)}"
              "\\left(1 - 2\\rho - \\dfrac{1 - 3\\rho}{\\cosh^2\\left(\\dfrac{r}{\\delta}\\right)}\\right)"],
    "ds_slices": ["\\delta", "n", "a = \\left(\\cosh\\left(\\dfrac{z}{\\delta}\\right)\\right)^{-n}", _tanh("ds_slices")],
    "ads_slices": ["\\delta", "n", "a = \\left(\\cos\\left(\\dfrac{z}{\\delta}\\right)\\right)^{-n}", _of("T", "ads_slices", "\\tan")],
}
HELD = {(METRIC, "gremm"): ("a", "T", "S"), (METRIC, "dewolfe"): ("a", "h", "S"), (METRIC, "csaki"): ("U", "T", "S"),
        (METRIC, "double_wall"): ("q", "a"), (METRIC, "bloch"): ("a", "h", "k"), (METRIC, "ds_slices"): ("a", "T"),
        (METRIC, "ads_slices"): ("a", "T")}


def _fall(system):
    return "-\\dfrac{2S}{\\delta}\\tanh\\left(\\dfrac{%s}{\\delta}\\right)" % FIFTH[system]


# The slopes of the names. S, the square of the hyperbolic secant, stands for the slope of T and of h, and its own
# slope is in no value of a tensor, so T and S, or h and S, are never asked for the relation between them; k is the slope
# of h in the Bloch brane the same way.
RATES = {
    (METRIC, "gremm"): {"a": {"r": "-\\dfrac{b\\,T\\,a}{\\delta}"}, "T": {"r": "\\dfrac{S}{\\delta}"},
                        "S": {"r": _fall("gremm")}},
    (METRIC, "dewolfe"): {"a": {"r": "-h\\,a"}, "h": {"r": "\\dfrac{3S^2}{2\\delta L}"}, "S": {"r": _fall("dewolfe")}},
    (METRIC, "csaki"): {"U": {"z": "\\dfrac{T}{L}"}, "T": {"z": "\\dfrac{S}{\\delta}"}, "S": {"z": _fall("csaki")}},
    (METRIC, "double_wall"): {"q": {"z": "\\dfrac{\\left(2s - 2\\right)q}{z}"},
                              "a": {"z": "-\\dfrac{q\\,z\\,a}{\\delta^2 + qz^2}"}},
    (METRIC, "bloch"): {"a": {"r": "-h\\,a"},
                        "h": {"r": "k"}},
    (METRIC, "ds_slices"): {"a": {"z": "-\\dfrac{n\\,T\\,a}{\\delta}"}, "T": {"z": "\\dfrac{1 - T^2}{\\delta}"}},
    (METRIC, "ads_slices"): {"a": {"z": "\\dfrac{n\\,T\\,a}{\\delta}"}, "T": {"z": "\\dfrac{1 + T^2}{\\delta}"}},
}
FLAT = "-%sdt^2 + dx_1^2 + dx_2^2 + dx_3^2"
LINES = {
    "gremm": "ds^2 = a^2\\left(" + FLAT + "\\right) + dr^2",
    "gremm_conformal": "ds^2 = \\dfrac{" + FLAT + " + dz^2}{1 + z^2/L^2}",
    "dewolfe": "ds^2 = a^2\\left(" + FLAT + "\\right) + dr^2",
    "csaki": "ds^2 = \\dfrac{" + FLAT + " + dz^2}{U^2}",
    "double_wall": "ds^2 = a^2\\left(" + FLAT + " + dz^2\\right)",
    "bloch": "ds^2 = a^2\\left(" + FLAT + "\\right) + dr^2",
    "ds_slices": "ds^2 = a^2\\left(-%sdt^2 + e^{2n%st/\\delta}\\left(dx_1^2 + dx_2^2 + dx_3^2\\right) + dz^2\\right)",
    "ads_slices": "ds^2 = a^2\\left(e^{2nx_3/\\delta}\\left(-%sdt^2 + dx_1^2 + dx_2^2\\right) + dx_3^2 + dz^2\\right)",
}
REALS = " \\in (-\\infty, \\infty)"
_WALL = " = 0 \\;\\text{(the middle of the wall)}"
_FAR = " \\to \\pm\\infty \\;\\text{(the two horizons)}"
DOMAINS = {system: [f"{FIFTH[system]}{REALS}", FIFTH[system] + _WALL, FIFTH[system] + _FAR] for system in CHARTS}
DOMAINS["gremm"].append("b > 0")
DOMAINS["double_wall"].append("s = 1, 3, 5, \\ldots")
DOMAINS["bloch"].append("0 < \\rho < \\dfrac{1}{2}")
DOMAINS["ds_slices"].append("0 < n < 1")
DOMAINS["ads_slices"] = ["z \\in \\left(-\\dfrac{\\pi\\delta}{2}, \\dfrac{\\pi\\delta}{2}\\right)", "z" + _WALL,
                         "z \\to \\pm\\dfrac{\\pi\\delta}{2} \\;\\text{(infinitely far from the wall)}", "n > 1"]
_DIMS = {"t": "T", "x_1": "L", "x_2": "L", "x_3": "L", "r": "L", "z": "L", "L": "L", "\\delta": "L", "b": "1", "s": "1",
         "n": "1", "\\rho": "1", "a": "1", "T": "1", "S": "1", "U": "1", "q": "1", "h": "1/L", "k": "1/L^2"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
DIGITS = 40
TOLERANCE = sp.Float("1e-28")


def register(module):
    _PRINT["module"] = module
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


_PRINT = {}


def line(system, published=True):
    marks = LINES[system].count("%s")
    c = ("c^2", "c")[:marks] if published else ("",) * marks
    return LINES[system] % c


def held_reader(system):
    """The chart's reader with its names held and their slopes declared, as verify_metrics reads it."""
    import verify_metrics as vm
    return vm.Reader(COORDS[system], PARAMETERS[system], (), held=HELD.get((METRIC, system), ()),
                     rates=RATES.get((METRIC, system)))


def chart_spec(system):
    """One of the eight charts, its values printed in its names."""
    import verify_metrics as vm

    module = _PRINT["module"]
    held = held_reader(system)
    P = held.parameters
    fifth = held.symbol[FIFTH[system]]
    order = [p.split(" = ")[0].lstrip("\\") for p in PARAMETERS[system]]
    lead = [P[name] for name in order if name != "delta"] + [fifth]
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS[system],
                       "domains": [x + REALS for x in ["t"] + ALONG] + DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": line(system)},
            "chart_line_element": line(system, False),
            "printer": {"lead": ([P["delta"]] if "delta" in P else []) + lead, "flip": False},
            "check": lambda chart: chart_check(chart, system)}
    named, merges = [], []
    if system == "ds_slices":
        named = [(sp.Symbol("_one"), 1 - P["T"] ** 2, "1 - T^2")]
        merges = [(1 - P["T"], 1 + P["T"], 1 - P["T"] ** 2)]
    elif system == "ads_slices":
        named = [(sp.Symbol("_one"), 1 + P["T"] ** 2, "1 + T^2")]
    if system == "double_wall":
        d, q, z = P["delta"], P["q"], fifth
        symbol = sp.Symbol("_sum")
        spec["pretty"] = module.named_factors([(symbol, d ** 2 + q * z ** 2, "\\delta^2 + qz^2")])
        spec["printer"] = {"lead": [P["s"], d, q, P["a"], z], "named": {symbol: "\\delta^2 + qz^2"}, "flip": False}
    elif system == "gremm_conformal":
        L, z = P["L"], fifth
        symbol = sp.Symbol("_sum")
        spec["pretty"] = module.named_factors([(symbol, L ** 2 + z ** 2, "L^2 + z^2")],
                                              [(L + z, L - z, L ** 2 - z ** 2), (L + 2 * z, L - 2 * z, L ** 2 - 4 * z ** 2)])
        spec["printer"] = {"lead": [L, z], "named": {symbol: "L^2 + z^2"}, "flip": False}
    else:
        spec["pretty"] = module.named_factors(named, merges)
        spec["printer"]["named"] = {placeholder: text for placeholder, _, text in named}
    if held.held:
        spec["reduce"] = lambda value: vm.norm(held.by_rates(value))
    if system == "ds_slices":
        spec["time"] = "t"
    return spec


# -- the checks ------------------------------------------------------------------------------------

def _zero(value, what):
    if abs(complex(value)) > TOLERANCE:
        raise AssertionError(f"{METRIC}: {what} fails, by {value}")


class Written:
    """A chart's values at a point in forty digits, its held names written out."""

    def __init__(self, chart, system):
        self.chart, self.system = chart, system
        self.reader = held_reader(system)

    def expression(self, value):
        value = self.reader.by_rates(sp.sympify(value)) if self.reader.rates else sp.sympify(value)
        return value.subs(self.reader.held).subs(self.reader.held).doit()

    def at(self, value, point):
        return sp.N(self.expression(value).subs(point), DIGITS)


def field_equations(written, point, fields, potential, kappa, what):
    """G_ab = kappa T_ab, T_ab = sum d_a f d_b f - g_ab(sum (grad f)^2/2 + V), and box f = dV/df of every
    field, for the potential V as an expression in the field symbols\\; fields is {symbol: the field}."""
    import verify_metrics as vm

    chart = written.chart
    x = chart.symbols
    n = len(x)
    g = sp.Matrix(n, n, lambda i, j: written.expression(chart.geo.g[i, j]))
    ginv = g.inv()
    grads = {f: [sp.diff(value, c) for c in x] for f, value in fields.items()}
    squares = sum(ginv[a, a] * d[a] ** 2 for d in grads.values() for a in range(n))
    V = potential.subs(fields)
    einstein = chart.geo.einstein_ll()
    for a in range(n):
        for b in range(a, n):
            T = sum(d[a] * d[b] for d in grads.values()) - g[a, b] * (squares / 2 + V)
            _zero(written.at(vm._at(einstein, (a, b)), point) - sp.N((kappa * T).subs(point), DIGITS),
                  f"{what}: Einstein's equation in slot {chart.coords_tex[a]}{chart.coords_tex[b]} at {point}")
    root = sp.sqrt(-g.det())
    for f, value in fields.items():
        box = sum(sp.diff(root * ginv[a, a] * grads[f][a], x[a]) for a in range(n)) / root
        _zero(sp.N((box - sp.diff(potential, f).subs(fields)).subs(point), DIGITS),
              f"{what}: the wave equation of {f} at {point}")


def first_order(written, point, A, fields, W, what):
    """The equations of DeWolfe, Freedman, Gubser, and Karch, phi' = W_phi/2 of every field and A' = -W/3,
    in units 4 pi G_5 = 1, with r the proper distance."""
    r = written.chart.symbols[-1]
    _zero(sp.N((sp.diff(A, r) + W.subs(fields) / 3).subs(point), DIGITS), f"{what}: A' = -W/3")
    for f, value in fields.items():
        _zero(sp.N((sp.diff(value, r) - sp.diff(W, f).subs(fields) / 2).subs(point), DIGITS),
              f"{what}: {f}' = W_{f}/2")


def warp(written, point, a, what):
    """The metric along the wall is the source's warp factor squared."""
    g = written.chart.geo.g
    for i in range(4):
        _zero(written.at(g[i, i], point) - sp.N(((-1 if i == 0 else 1) * a ** 2).subs(point), DIGITS),
              f"{what}: the warp factor, slot {i}{i}")


def far_away(written, values, where, radius, what, within="1e-18"):
    """The Ricci scalar far from the wall is -20/radius^2, anti-de Sitter space's."""
    value = written.at(written.chart.geo.ricci_scalar(), {**values, **where}) + sp.N((20 / radius ** 2).subs(values), DIGITS)
    if abs(value) > sp.Float(within):
        raise AssertionError(f"{METRIC}: {what}: R + 20/L^2 far from the wall is {value}")


R = sp.Rational
PLACES = (R(-13, 10), R(-2, 5), R(1, 5), R(9, 10), R(21, 10))


def chart_check(chart, system):
    written = Written(chart, system)
    P = written.reader.parameters
    x5 = chart.symbols[-1]
    CHECKS[system](written, P, x5)
    weyl = chart.geo.weyl_llll()
    if any(sp.sympify(v) != 0 for v in sp.flatten(weyl)):
        raise AssertionError(f"{METRIC}/{system}: the Weyl tensor does not vanish")


phi, chi = sp.symbols("phi chi", real=True)


def _gremm(w, P, r):
    b, d = P["b"], P["delta"]
    field = sp.sqrt(6 * b) * sp.atan(sp.tanh(r / (2 * d)))
    W = 3 * b / d * sp.sin(sp.sqrt(R(2, 3) / b) * phi)
    V = R(3, 8) * b / d ** 2 * ((1 - 4 * b) + (1 + 4 * b) * sp.cos(sp.sqrt(R(8, 3) / b) * phi))
    a = (2 * sp.cosh(r / d)) ** (-b)
    for values in ({b: R(7, 5), d: R(3, 4)}, {b: R(1, 3), d: R(2)}):
        for place in PLACES:
            at = {**values, r: place}
            warp(w, at, a, "gremm2000thick (2.9)")
            first_order(w, at, sp.log(a), {phi: field}, W, "gremm2000thick (2.6), (2.7)")
            field_equations(w, at, {phi: field}, V, 2, "gremm2000thick")
            _zero(sp.N((V - sp.diff(W, phi) ** 2 / 8 + W ** 2 / 3).subs(values).subs(phi, R(1, 3)), DIGITS),
                  "gremm2000thick: V = W_phi^2/8 - W^2/3")
        far_away(w, values, {r: 60 * values[d]}, d / b, "gremm")


def _gremm_conformal(w, P, z):
    L = P["L"]
    r = sp.Symbol("r_proper", real=True)
    for values in ({L: R(3, 2)}, {L: R(1, 2)}):
        for place in PLACES:
            at = {**values, z: place}
            # Gremm's (3.3), 1/(4 + c^2 z^2), in coordinates twice these.
            warp(w, at, 2 / sp.sqrt(4 + (2 * z / L) ** 2), "gremm2000thick (3.3)")
            _zero(w.at(w.chart.geo.g[4, 4] - 1 / (1 + z ** 2 / L ** 2), at), "gremm2000thick (3.3), slot zz")
            field = sp.sqrt(6) * sp.atan(sp.tanh(sp.asinh(z / L) / 2))
            V = R(3, 8) / L ** 2 * (-3 + 5 * sp.cos(sp.sqrt(R(8, 3)) * phi))
            field_equations(w, at, {phi: field}, V, 2, "gremm2000thick at b = 1")
            # It is the proper distance chart at b = 1 pulled back: z = L sinh(r/L), and lengths along the
            # wall half of Gremm's.
            here = {**values, r: values[L] * sp.asinh(place / values[L])}
            _zero(sp.N((L * sp.sinh(r / L)).subs(here) - place, DIGITS), "z = L sinh(r/L)")
            _zero(sp.N((4 * (2 * sp.cosh(r / L)) ** -2).subs(here) - (1 / (1 + z ** 2 / L ** 2)).subs(at), DIGITS),
                  "the proper distance chart at b = 1 pulled back")
        far_away(w, values, {z: 10 ** 12}, L, "gremm_conformal")


def _dewolfe(w, P, r):
    d, L = P["delta"], P["L"]
    # dewolfe2000 (46) to (48), with beta = 1/delta and kappa^2 = 9/(4L).
    kappa = sp.sqrt(R(9, 4) / L)
    field = kappa * sp.sqrt(d) * sp.tanh(r / d)
    W = 2 * kappa / sp.sqrt(d) * (phi - phi ** 3 / (3 * d * kappa ** 2))
    V = sp.diff(W, phi) ** 2 / 8 - W ** 2 / 3
    A = -kappa ** 2 * d / 9 * (4 * sp.log(sp.cosh(r / d)) + sp.tanh(r / d) ** 2)
    for values in ({d: R(3, 4), L: R(5, 4)}, {d: R(2), L: R(1, 2)}):
        for place in PLACES:
            at = {**values, r: place}
            warp(w, at, sp.exp(A), "dewolfe2000 (48)")
            first_order(w, at, A, {phi: field}, W, "dewolfe2000 (46), (47)")
            field_equations(w, at, {phi: field}, V, 2, "dewolfe2000")
        far_away(w, values, {r: 60 * values[d]}, L, "dewolfe")


def _csaki(w, P, z):
    d, L = P["delta"], P["L"]
    U = 1 + d / L * sp.log(sp.cosh(z / d))
    g = w.chart.geo
    import verify_metrics as vm
    for values in ({d: R(3, 4), L: R(5, 4)}, {d: R(2), L: R(1, 2)}):
        for place in PLACES:
            at = {**values, z: place}
            warp(w, at, 1 / U, "csaki2000thick (4.18) at alpha = 3/2")
            # One scalar in units 4 pi G_5 = 1: phi'^2 = 3U''/2U from the difference of the tt and zz slots,
            # and the potential from either.
            square = R(3, 2) * sp.diff(U, z, 2) / U
            if not sp.N(square.subs(at), DIGITS) > 0:
                raise AssertionError(f"{METRIC}: csaki2000thick: phi'^2 is not positive at {at}")
            A1, A2 = -sp.diff(U, z) / U, sp.diff(-sp.diff(U, z) / U, z)
            V = -U ** 2 * R(3, 4) * (A2 + 3 * A1 ** 2)
            for i in (0, 1, 4):
                sign = -1 if i == 0 else 1
                T = (square if i == 4 else 0) - sign * (square / 2 + V / U ** 2)
                _zero(w.at(vm._at(g.einstein_ll(), (i, i)), at) - sp.N((2 * T).subs(at), DIGITS),
                      f"csaki2000thick: Einstein's equation in slot {i}{i}")
            # The wave equation, times phi': (U^{-3} phi')' phi'/U^{-3} = U^{-2} V'.
            wave = sp.diff(square, z) / 2 - 3 * sp.diff(U, z) / U * square - sp.diff(V, z) / U ** 2
            _zero(sp.N(wave.subs(at), DIGITS), "csaki2000thick: the wave equation of the scalar")
        far_away(w, values, {z: 10 ** 30}, L, "csaki", within="1e-12")


def _double_wall(w, P, z):
    d, s = P["delta"], P["s"]
    for k in (1, 3, 5):
        # The source's fields at kappa = 1, and the page's at kappa = 2.
        s0 = sp.sqrt(3 * (2 * k - 1)) / sp.Integer(k)
        source = 3 / d ** 2 * (sp.sin(phi / s0) ** 2) ** (1 - R(1, k)) * (R(2 * k + 3, 2) * sp.cos(phi / s0) ** 2 - 2)
        f0 = sp.sqrt(R(3 * (2 * k - 1), 2)) / sp.Integer(k)
        field = f0 * sp.atan((z / d) ** k)
        V = 3 / d ** 2 * (sp.sin(phi / f0) ** 2) ** (1 - R(1, k)) * (R(2 * k + 3, 4) * sp.cos(phi / f0) ** 2 - 1)
        for place in PLACES:
            at = {d: R(5, 6), s: k, z: place}
            warp(w, at, (1 + (z / d) ** (2 * k)) ** R(-1, 2 * k), "melfo2003thick (36)")
            field_equations(w, at, {phi: field}, V, 2, "melfo2003thick (37), (38) at kappa = 2")
            field_equations(w, at, {phi: sp.sqrt(2) * field}, source, 1, "melfo2003thick (37), (38)")
        # Between the halves of the wall the curvature is finite, and far away it is -20/delta^2.
        far_away(w, {d: R(5, 6), s: k}, {z: 10 ** 12}, d, "double_wall")
        if k == 1:
            # At s = 1 the scalar and its potential are Gremm's at b = 1, in the conformally flat chart with L = delta.
            for place in PLACES:
                at = {d: R(5, 6), z: place, phi: place}
                _zero(sp.N((field - sp.sqrt(6) / 2 * sp.atan(z / d)).subs(at), DIGITS), "s = 1 has Gremm's scalar")
                _zero(sp.N((V - R(3, 8) / d ** 2 * (5 * sp.cos(sp.sqrt(R(8, 3)) * phi) - 3)).subs(at), DIGITS),
                      "s = 1 has Gremm's potential")
    # At s = 1 it is Gremm's wall for b = 1 in the conformally flat coordinate, with L = delta.
    at = {d: R(5, 6), s: 1, z: R(7, 10)}
    _zero(w.at(w.chart.geo.g[4, 4], at) - sp.N(1 / (1 + (R(7, 10) / R(5, 6)) ** 2), DIGITS), "s = 1 is Gremm's b = 1")


def _bloch(w, P, r):
    d, rho = P["delta"], P["rho"]
    f = sp.tanh(r / d)
    h = sp.sqrt(1 / rho - 2) / sp.cosh(r / d)
    # bazeia2004bloch (2.6), (2.7), (2.14) to (2.18): their y is r/(2 rho delta), which sets the length of their fields.
    W = 2 * (phi - phi ** 3 / 3 - rho * phi * chi ** 2)
    A = (1 / (9 * rho)) * ((1 - 3 * rho) * sp.tanh(r / d) ** 2 - 2 * sp.log(sp.cosh(r / d)))
    W = W / (2 * rho * d)
    V = (sp.diff(W, phi) ** 2 + sp.diff(W, chi) ** 2) / 8 - W ** 2 / 3
    for values in ({d: R(3, 4), rho: R(1, 5)}, {d: R(2), rho: R(2, 5)}):
        for place in PLACES:
            at = {**values, r: place}
            warp(w, at, sp.exp(A), "bazeia2004bloch (2.18)")
            first_order(w, at, A, {phi: f, chi: h}, W, "bazeia2004bloch (2.15) to (2.17)")
            field_equations(w, at, {phi: f, chi: h}, V, 2, "bazeia2004bloch")
        far_away(w, values, {r: 60 * values[d]}, 9 * rho * d / 2, "bloch")
    # At rho = 1/2 the second scalar is gone and the wall is DeWolfe and coauthors' with L = 9 delta/4.
    L = sp.Symbol("L", positive=True)
    for place in PLACES:
        here = {d: R(3, 4), L: R(27, 16), r: place}
        dfgk = -d / (4 * L) * (4 * sp.log(sp.cosh(r / d)) + sp.tanh(r / d) ** 2)
        _zero(sp.N((A.subs(rho, R(1, 2)) - dfgk).subs(here), DIGITS), "rho = 1/2 is dewolfe2000's wall")


def _ds_slices(w, P, z):
    d, n = P["delta"], P["n"]
    t = w.chart.symbols[0]
    # The source's potential at kappa = 1, and the page's fields at kappa = 2.
    s0, f0 = sp.sqrt(3 * n * (1 - n)), sp.sqrt(R(3, 2) * n * (1 - n))
    field = f0 * sp.asin(sp.tanh(z / d))
    source = R(3, 2) * (1 + 3 * n) * n / d ** 2 * sp.cos(phi / s0) ** (2 * (1 - n))
    V = R(3, 4) * (1 + 3 * n) * n / d ** 2 * sp.cos(phi / f0) ** (2 * (1 - n))
    g = w.chart.geo.g
    for values in ({d: R(5, 7), n: R(2, 5)}, {d: R(2), n: R(3, 4)}):
        for place in PLACES:
            at = {**values, z: place, t: R(1, 3)}
            a2 = sp.cosh(z / d) ** (-2 * n)
            want = [-a2] + [a2 * sp.exp(2 * n * t / d)] * 3 + [a2]
            for i in range(5):
                _zero(w.at(g[i, i], at) - sp.N(want[i].subs(at), DIGITS), f"wang2002thick (1), (5), slot {i}{i}")
            field_equations(w, at, {phi: field}, V, 2, "wang2002thick (5) at kappa = 2")
            field_equations(w, at, {phi: sp.sqrt(2) * field}, source, 1, "wang2002thick (5)")


def _ads_slices(w, P, z):
    d, n = P["delta"], P["n"]
    x3 = w.chart.symbols[3]
    s0, f0 = sp.sqrt(3 * n * (n - 1)), sp.sqrt(R(3, 2) * n * (n - 1))
    field = f0 * sp.asinh(sp.tan(z / d))
    source = -R(3, 2) * (1 + 3 * n) * n / d ** 2 * sp.cosh(phi / s0) ** (2 * (1 - n))
    V = -R(3, 4) * (1 + 3 * n) * n / d ** 2 * sp.cosh(phi / f0) ** (2 * (1 - n))
    g = w.chart.geo.g
    for values in ({d: R(5, 7), n: R(9, 5)}, {d: R(2), n: R(5, 4)}):
        for place in (R(-3, 4), R(1, 5), R(9, 10)):
            at = {**values, z: place, x3: R(1, 3)}
            a2 = sp.cos(z / d) ** (-2 * n)
            along = a2 * sp.exp(2 * n * x3 / d)
            for i, want in enumerate((-along, along, along, a2, a2)):
                _zero(w.at(g[i, i], at) - sp.N(want.subs(at), DIGITS), f"wang2002thick (34), (35), slot {i}{i}")
            field_equations(w, at, {phi: field}, V, 2, "wang2002thick (35) at kappa = 2")
            field_equations(w, at, {phi: sp.sqrt(2) * field}, source, 1, "wang2002thick (35)")


CHECKS = {"gremm": _gremm, "gremm_conformal": _gremm_conformal, "dewolfe": _dewolfe, "csaki": _csaki,
          "double_wall": _double_wall, "bloch": _bloch, "ds_slices": _ds_slices, "ads_slices": _ads_slices}
