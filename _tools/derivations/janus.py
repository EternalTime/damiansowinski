"""Janus: anti-de Sitter space sliced by anti-de Sitter space of one dimension fewer, with a massless
dilaton that changes from slice to slice. Every chart solves R_ab = -(d/L^2) g_ab + d_a phi d_b phi and
box phi = 0 in d + 1 dimensions, so that across the slices ds^2 = dr^2 + f ds^2_{AdS_d} the dilaton has
d phi/dr = gamma/(L f^{d/2}), with gamma the same pure number in every chart.

five_dimensions   Papadimitriou and Skenderis, hep-th/0407071, eqs. (4.5) to (4.10) at d = 4: u = e^{-2A} = 1/f
                  over anti-de Sitter slices of radius L in Poincare coordinates, their b = c^2 kappa^2/12
                  written gamma^2/12, so 4u^2(1 - u + gamma^2 u^4/12) = u^2(12 - 12u + gamma^2 u^4)/3, and
                  their bound (4.7), b < 27/256, is gamma < 9/8. One half of the solution, 0 < u <= u_0.
poincare          Bak, Gutperle, and Hirano, hep-th/0701108, eqs. (2.20) and (2.21), with Freedman, Nunez,
                  Schnabl, and Skenderis, hep-th/0312055, app. B, the solution of three dimensions over
                  anti-de Sitter slices of radius L in Poincare coordinates.
global            the same over global coordinates of the slices, Bak, Kim, Yi, and Yoon, 2006.11717,
                  eqs. (2.3) to (2.5), with their lambda written psi.
static_black_hole Bak, Kim, Yi, and Yoon eqs. (2.9) and (2.10): the slices written as the black hole of
                  anti-de Sitter space of two dimensions, horizon at w = 1, their L written r_0.
black_hole        Bak, Gutperle, and Hirano eq. (4.13): the slices -dtau^2 + r_0^2 cos^2 tau dtheta^2 with
                  theta periodic, tau = ct/L.

The charts of three dimensions hold the warp factor f and h = sqrt(1 - 2 gamma^2) sinh(2r/L) as names
of r, bound by h^2 = 4f^2 - 4f + 2 gamma^2, and every value printed here is written with that
relation applied. Each chart is checked at points in thirty digits, apart from the printed tensors:
the field equations with the source's dilaton and a control that fails, the slices as anti-de Sitter
space of one dimension fewer and radius L, gamma = 0 as anti-de Sitter space, the two boundary values
of the dilaton, the limit gamma^2 = 1/2 in three dimensions and the bound gamma < 9/8 in five.
janus.md beside this file records each chart's source and every drawing decision.
"""
import sympy as sp

METRIC = "janus"
CHARTS = ("five_dimensions", "poincare", "global", "static_black_hole", "black_hole")
NAMES = {"five_dimensions": "Five Dimensions", "poincare": "Poincaré Slices", "global": "Global Slices",
         "static_black_hole": "Static Black Hole", "black_hole": "Black Hole Changing in Time"}
COORDS = {"five_dimensions": ["t", "x_1", "x_2", "z", "u"], "poincare": ["t", "x", "r"],
          "global": ["t", "\\psi", "r"], "static_black_hole": ["t", "w", "r"], "black_hole": ["t", "\\theta", "r"]}
THREE = ("poincare", "global", "static_black_hole", "black_hole")

F = "f = \\dfrac{1}{2}\\left(1 + \\sqrt{1 - 2\\gamma^2}\\cosh\\left(\\dfrac{2r}{L}\\right)\\right)"
H = "h = \\sqrt{1 - 2\\gamma^2}\\sinh\\left(\\dfrac{2r}{L}\\right)"
PARAMETERS = {"five_dimensions": ["L", "\\gamma", "u_0"], "poincare": ["L", "\\gamma", F, H],
              "global": ["L", "\\gamma", F, H], "static_black_hole": ["L", "\\gamma", "r_0", F, H],
              "black_hole": ["L", "\\gamma", "r_0", F, H]}
HELD = {(METRIC, s): ("f", "h") for s in THREE}
RATES = {(METRIC, s): {"f": {"r": "\\dfrac{h}{L}"}, "h": {"r": "\\dfrac{2\\left(2f - 1\\right)}{L}"}} for s in THREE}

LINES = {
    "five_dimensions": ("ds^2 = \\dfrac{L^2}{u\\,z^2}\\left(-%sdt^2 + dx_1^2 + dx_2^2 + dz^2\\right)"
                        " + \\dfrac{3L^2du^2}{u^2\\left(12 - 12u + \\gamma^2u^4\\right)}"),
    "poincare": "ds^2 = \\dfrac{f\\,L^2}{x^2}\\left(-%sdt^2 + dx^2\\right) + dr^2",
    "global": "ds^2 = \\dfrac{f}{\\cos^2\\psi}\\left(-%sdt^2 + L^2d\\psi^2\\right) + dr^2",
    "static_black_hole": ("ds^2 = f\\left(-\\dfrac{r_0^2\\left(w^2 - 1\\right)}{L^2}%sdt^2"
                          " + \\dfrac{L^2dw^2}{w^2 - 1}\\right) + dr^2"),
    "black_hole": "ds^2 = f\\left(-%sdt^2 + r_0^2\\cos^2\\left(\\dfrac{%st}{L}\\right)d\\theta^2\\right) + dr^2",
}
REALS = " \\in (-\\infty, \\infty)"
HALVES = "r \\to \\pm\\infty \\;\\text{(the two halves of the boundary)}"
DOMAINS = {
    "five_dimensions": ["t" + REALS, "x_1" + REALS, "x_2" + REALS, "z \\in (0, \\infty)", "u \\in (0, u_0]",
                        "u \\to 0 \\;\\text{(the boundary)}", "z \\to 0 \\;\\text{(the interface)}",
                        "u = u_0 \\;\\text{(the slice where the two halves meet)}", "0 \\le \\gamma < 9/8"],
    "poincare": ["t" + REALS, "x \\in (0, \\infty)", "r" + REALS, HALVES, "x \\to 0 \\;\\text{(the interface)}",
                 "0 \\le \\gamma < 1/\\sqrt{2}"],
    "global": ["t" + REALS, "\\psi \\in (-\\pi/2, \\pi/2)", "r" + REALS, HALVES,
               "\\psi \\to \\pm\\pi/2 \\;\\text{(the two interfaces)}", "0 \\le \\gamma < 1/\\sqrt{2}"],
    "static_black_hole": ["t" + REALS, "w \\in (1, \\infty)", "r" + REALS, "w = 1 \\;\\text{(the horizon)}", HALVES,
                          "w \\to \\infty \\;\\text{(the interface)}", "0 \\le \\gamma < 1/\\sqrt{2}"],
    "black_hole": ["t \\in (-\\pi L/(2c), \\pi L/(2c))", "\\theta \\in [0, 2\\pi)", "r" + REALS,
                   "r \\to \\pm\\infty \\;\\text{(the two boundaries)}",
                   "t \\to \\pm\\pi L/(2c) \\;\\text{(where the circles of constant } t \\text{ and } r"
                   "\\text{ shrink to points)}", "0 \\le \\gamma < 1/\\sqrt{2}"],
}
_DIMS = {"t": "T", "x": "L", "x_1": "L", "x_2": "L", "z": "L", "u": "1", "\\psi": "1", "w": "1", "\\theta": "1",
         "r": "L", "L": "L", "\\gamma": "1", "u_0": "1", "r_0": "L", "f": "1", "h": "1"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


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
    return sp.factor(n0 / d0) + X * sp.factor(n1 / d0)


def chart_spec(system):
    """One of the five charts; those of three dimensions printed in their held names of r."""
    import verify_metrics as vm

    module = _PRINT["module"]
    held = held_reader(system)
    P = held.parameters
    x = [held.symbol[c] for c in COORDS[system]]
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS[system], "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": line(system)},
            "chart_line_element": line(system, False),
            "check": lambda chart: chart_check(chart, system)}
    if system == "five_dimensions":
        L, g, u = P["L"], P["gamma"], x[-1]
        symbol = sp.Symbol("_quartic")
        spec["pretty"] = module.named_factors([(symbol, 12 - 12 * u + g ** 2 * u ** 4, "12 - 12u + \\gamma^2u^4")])
        spec["printer"] = {"lead": [L, g, u, x[3]], "named": {symbol: "12 - 12u + \\gamma^2u^4"}, "flip": False}
        return spec
    f, h, g = P["f"], P["h"], P["gamma"]
    square = 4 * f ** 2 - 4 * f + 2 * g ** 2
    spec["reduce"] = lambda value: _relation(vm.norm(held.by_rates(value)), h, square)
    if system == "static_black_hole":
        w = x[1]
        spec["pretty"] = module.named_factors([], [(w - 1, w + 1, w ** 2 - 1)])
    elif system in ("global", "black_hole"):
        # Written by its sines and cosines, a tangent would print as a ratio over (sin + 1)(sin - 1).
        spec["pretty"] = lambda value: sp.factor(sp.trigsimp(value))
    else:
        spec["pretty"] = module.named_factors([])
    lead = [P["L"], g] + ([P["r_0"]] if "r_0" in P else []) + [f, h]
    spec["printer"] = {"lead": lead, "named": {}, "flip": False}
    if system == "black_hole":
        spec["time"] = "t"
    return spec


# -- the checks ------------------------------------------------------------------------------------

def _zero(value, what):
    number = complex(sp.N(value, DIGITS))
    if abs(number) > TOLERANCE:
        raise AssertionError(f"{METRIC}: {what} fails, by {number}")


class Written:
    """A chart's values at a point, its held names written out."""

    def __init__(self, chart, system):
        self.chart, self.system = chart, system
        self.reader = held_reader(system)

    def expression(self, value):
        value = self.reader.by_rates(sp.sympify(value)) if self.reader.rates else sp.sympify(value)
        return value.subs(self.reader.held).subs(self.reader.held).doit()

    def at(self, value, point):
        return sp.N(self.expression(value).subs(point), DIGITS)


def _metric(written):
    chart = written.chart
    n = len(chart.symbols)
    return sp.Matrix(n, n, lambda i, j: written.expression(chart.geo.g[i, j]))


def field_equations(written, point, grads, d, L, what):
    """R_ab + (d/L^2) g_ab - d_a phi d_b phi = 0 and box phi = 0, with grads the dilaton's gradient."""
    import verify_metrics as vm

    chart = written.chart
    x = chart.symbols
    n = len(x)
    g = _metric(written)
    ginv = g.inv()
    ricci = chart.geo.ricci_ll()
    for a in range(n):
        for b in range(a, n):
            value = written.at(vm._at(ricci, (a, b)), point) + sp.N(((d / L ** 2) * g[a, b] - grads[a] * grads[b])
                                                                    .subs(point), DIGITS)
            _zero(value, f"{what}: the field equation in slot {chart.coords_tex[a]}{chart.coords_tex[b]} at {point}")
    root = sp.sqrt(-g.det())
    box = sum(sp.diff(root * ginv[a, b] * grads[b], x[a]) for a in range(n) for b in range(n)) / root
    _zero(sp.N(box.subs(point), DIGITS), f"{what}: the wave equation of the dilaton at {point}")


def control(written, point, grads, d, L, what):
    """The same equations with the dilaton made a tenth steeper fail, so the check can fail."""
    try:
        field_equations(written, point, [sp.Rational(11, 10) * q for q in grads], d, L, what)
    except AssertionError:
        return
    raise AssertionError(f"{METRIC}: {what}: a dilaton a tenth steeper passes the field equations")


def constant_curvature(written, point, L, what):
    """R_abcd = -(g_ac g_bd - g_ad g_bc)/L^2, anti-de Sitter space of radius L."""
    import verify_metrics as vm

    chart = written.chart
    n = len(chart.symbols)
    g = _metric(written)
    riemann = chart.geo.riemann_llll()
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(n):
                for e in range(c + 1, n):
                    want = -(g[a, c] * g[b, e] - g[a, e] * g[b, c]) / L ** 2
                    _zero(written.at(vm._at(riemann, (a, b, c, e)), point) - sp.N(want.subs(point), DIGITS),
                          f"{what}: R_{a}{b}{c}{e} of anti-de Sitter space at {point}")


def slice_curvature(metric, coords, point, radius, what):
    """The Ricci scalar of a slice, -k(k-1)/radius^2 for anti-de Sitter space of k dimensions."""
    k = len(coords)
    g = sp.Matrix(metric)
    gi = g.inv()
    gam = [[[sum(gi[a, e] * (sp.diff(g[e, b], coords[c]) + sp.diff(g[e, c], coords[b]) - sp.diff(g[b, c], coords[e]))
                 for e in range(k)) / 2 for c in range(k)] for b in range(k)] for a in range(k)]
    scalar = 0
    for b in range(k):
        for c in range(k):
            ric = sum(sp.diff(gam[a][b][c], coords[a]) - sp.diff(gam[a][b][a], coords[c])
                      + sum(gam[a][a][e] * gam[e][b][c] - gam[a][c][e] * gam[e][b][a] for e in range(k))
                      for a in range(k))
            scalar += gi[b, c] * ric
    _zero(sp.N((scalar + k * (k - 1) / radius ** 2).subs(point), DIGITS), f"{what}: the slice is anti-de Sitter space")


R = sp.Rational
VALUES = ({"L": R(7, 5), "gamma": R(3, 5), "r_0": R(4, 5)}, {"L": R(1, 2), "gamma": R(1, 5), "r_0": R(9, 4)})
LIGHT = R(3, 2)


def _values(chart, value):
    P = chart.reader.parameters
    out = {P[k]: v for k, v in value.items() if k in P}
    out[chart.reader.c] = LIGHT
    return out


def _dilaton3(r, L, gamma):
    s = sp.sqrt(1 - 2 * gamma ** 2)
    tanh = sp.tanh(r / L)
    return sp.log((1 + s + sp.sqrt(2) * gamma * tanh) / (1 + s - sp.sqrt(2) * gamma * tanh)) / sp.sqrt(2)


def _three(written, system):
    chart = written.chart
    t, y, r = chart.symbols
    P = written.reader.parameters
    L, gamma = P["L"], P["gamma"]
    for value in VALUES:
        base = _values(chart, value)
        phi = _dilaton3(r, L, gamma)
        grads = [0, 0, sp.diff(phi, r)]
        first = None
        for place in (R(-6, 5), R(1, 3), R(17, 10)):
            point = {**base, t: R(1, 3) if system != "black_hole" else R(1, 5), y: R(2, 3) if system != "static_black_hole"
                     else R(9, 5), r: place * base[L]}
            field_equations(written, point, grads, 2, L, f"{system}, bak2007three (2.20), (2.21)")
            first = first or point
            # The rate of the dilaton across the slices is gamma/(L f).
            _zero(sp.N((sp.diff(phi, r) - gamma / (L * written.expression(P["f"]))).subs(point), DIGITS),
                  f"{system}: d phi/dr = gamma/(L f)")
        control(written, first, grads, 2, L, system)
        # The slices: the metric of constant r divided by f is anti-de Sitter space of two dimensions, radius L.
        g = _metric(written)
        fx = written.expression(P["f"])
        slice_metric = [[sp.simplify(g[i, j] / fx) for j in range(2)] for i in range(2)]
        slice_curvature(slice_metric, [t, y], {**first, chart.reader.c: LIGHT}, L, system)
        # Far on each side the dilaton tends to phi_0 +- arctanh(sqrt 2 gamma)/sqrt 2, bak2007three (2.22).
        far = sp.atanh(sp.sqrt(2) * gamma) / sp.sqrt(2)
        for sign in (1, -1):
            _zero(sp.limit(phi.subs(base), r, sign * sp.oo) - (sign * far).subs(base),
                  f"{system}: the boundary value of the dilaton at r -> {sign} infinity")
        # gamma = 0 is anti-de Sitter space of three dimensions with a constant dilaton.
        flat = {**first, gamma: 0}
        constant_curvature(written, flat, L, f"{system} at gamma = 0")
        _zero(sp.N(phi.subs(flat), DIGITS), f"{system}: the dilaton at gamma = 0 is constant")
        # gamma^2 -> 1/2: f -> 1/2 everywhere, the product of a line and AdS_2 of radius L/sqrt 2.
        _zero(sp.N((written.expression(P["f"]) - R(1, 2)).subs({**first, gamma: 1 / sp.sqrt(2)}), DIGITS),
              f"{system}: f = 1/2 at gamma^2 = 1/2")
        # The Ricci scalar is -6/L^2 + gamma^2/(L^2 f^2).
        _zero(written.at(chart.geo.ricci_scalar(), first) - sp.N((-6 / L ** 2 + gamma ** 2 / (L ** 2 * fx ** 2))
                                                                  .subs(first), DIGITS), f"{system}: the Ricci scalar")
    if system == "static_black_hole":
        _static_btz(written)
    if system == "black_hole":
        # The circle of the horizon at r = 0 and t = 0 has the length 2 pi r_0 at gamma = 0.
        theta = chart.symbols[1]
        at = {**_values(chart, VALUES[0]), gamma: 0, r: 0, t: 0}
        _zero(sp.N((2 * sp.pi * sp.sqrt(_metric(written)[1, 1]) - 2 * sp.pi * P["r_0"]).subs(at), DIGITS),
              "black_hole: the horizon at gamma = 0")


def _static_btz(written):
    """At gamma = 0 the static chart is the planar black hole of anti-de Sitter space of three dimensions,
    -(rho^2 - r_0^2) c^2 dt^2/L^2 + L^2 d rho^2/(rho^2 - r_0^2) + rho^2 dX^2/L^2, through bak2021 (2.12) and
    (2.13): cos mu = 1/cosh(r/L), r_0/rho = cos mu/sqrt(w^2 - sin^2 mu), sinh(r_0 X/L^2) = sin mu/sqrt(w^2 - sin^2 mu)."""
    chart = written.chart
    t, w, r = chart.symbols
    P = written.reader.parameters
    L, r0 = P["L"], P["r_0"]
    base = {**_values(chart, VALUES[0]), P["gamma"]: 0}
    mu = sp.acos(1 / sp.cosh(r / L))
    rho = r0 * sp.sqrt(w ** 2 - sp.sin(mu) ** 2) / sp.cos(mu)
    X = L ** 2 / r0 * sp.asinh(sp.sin(mu) / sp.sqrt(w ** 2 - sp.sin(mu) ** 2))
    g = _metric(written)
    for point in ({**base, t: R(1, 3), w: R(9, 5), r: R(2, 5)}, {**base, t: R(1, 3), w: R(13, 10), r: R(7, 4)}):
        J = sp.Matrix([[sp.diff(q, v) for v in (w, r)] for q in (rho, X)])
        btz = sp.diag(L ** 2 / (rho ** 2 - r0 ** 2), rho ** 2 / L ** 2)
        pulled = J.T * btz * J
        for i, j in ((0, 0), (0, 1), (1, 1)):
            _zero(sp.N((pulled[i, j] - g[1 + i, 1 + j]).subs(point), DIGITS), f"static_black_hole: the planar hole, slot {i}{j}")
        _zero(sp.N((g[0, 0] + (rho ** 2 - r0 ** 2) / L ** 2).subs(point), DIGITS), "static_black_hole: the planar hole, slot tt")


def _five(written):
    chart = written.chart
    t, x1, x2, z, u = chart.symbols
    P = written.reader.parameters
    L, gamma = P["L"], P["gamma"]
    for value in ({"L": R(7, 5), "gamma": R(4, 5)}, {"L": R(1, 2), "gamma": R(11, 10)}):
        base = _values(chart, value)
        quartic = 12 - 12 * u + gamma ** 2 * u ** 4
        # papadimitriou2004 (4.5): d phi/dr = c e^{-4A} = gamma u^2/L, and dr/du = -L/(2u sqrt(1 - u + b u^4)).
        grads = [0, 0, 0, 0, -sp.sqrt(3) * gamma * u / sp.sqrt(quartic)]
        first = None
        for place in (R(1, 5), R(3, 5), R(1)):
            point = {**base, t: R(1, 3), x1: R(1, 7), x2: R(-2, 9), z: R(5, 11), u: place}
            field_equations(written, point, grads, 4, L, "papadimitriou2004 (4.5) to (4.10)")
            first = first or point
        control(written, first, grads, 4, L, "five_dimensions")
        g = _metric(written)
        slice_metric = [[sp.simplify(g[i, j] * u) for j in range(4)] for i in range(4)]
        slice_curvature(slice_metric, [t, x1, x2, z], first, L, "five_dimensions")
        constant_curvature(written, {**first, gamma: 0}, L, "five_dimensions at gamma = 0")
        # The half ends at the smallest positive root u_0 of the quartic, which exists for gamma < 9/8.
        roots = [q for q in sp.Poly(quartic.subs(base), u).nroots(n=DIGITS) if q.is_real and q > 0]
        if not roots or min(roots) < 1:
            raise AssertionError(f"{METRIC}: five_dimensions: u_0 at {value} is {roots}")
    for bound, has in ((R(9, 8) - R(1, 1000), True), (R(9, 8) + R(1, 1000), False)):
        roots = [q for q in sp.Poly((12 - 12 * u + bound ** 2 * u ** 4), u).nroots() if q.is_real and q > 0]
        if bool(roots) != has:
            raise AssertionError(f"{METRIC}: five_dimensions: the bound gamma < 9/8, at {bound} roots {roots}")


def chart_check(chart, system):
    written = Written(chart, system)
    if system == "five_dimensions":
        _five(written)
    else:
        _three(written, system)
