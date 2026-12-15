"""Static vacuum black holes whose horizon is an Einstein space other than the round sphere, in
the line element of Gibbons and Hartnoll, hep-th/0206202 (GH), eqs. (2) and (3),

    ds^2 = -f c^2dt^2 + dr^2/f + r^2 ds~^2,    f = 1 - (r_h/r)^(D-3),

with the base ds~^2 a compact Einstein space of D - 2 dimensions whose Ricci tensor is D - 3 times
its metric, as on the unit sphere. Three bases a fetched source writes in closed form are printed:

    six            D = 6, the product of two 2-spheres of radius 1/sqrt(3): GH eq. (92), Gibbons,
                   Hartnoll and Pope, hep-th/0208031 (GHP), eq. (39) at p = 1, q = 2, and Horowitz,
                   Wang and Ye, 2206.08944, eqs. (2.4) and (D.2);
    seven_product  D = 7, a 3-sphere of radius 1/sqrt(2) times a 2-sphere of radius 1/2: GHP eq. (39)
                   at p = q = 2, the product point b = 1/2;
    seven_t11      D = 7, T^{1,1}: (1/6)(dtheta^2 + sin^2 theta dphi^2 + dalpha^2
                   + sin^2 alpha dbeta^2) + (1/9)(dpsi - cos theta dphi - cos alpha dbeta)^2,
                   psi in [0, 4 pi): Gubser and Mitra, hep-th/0108239, eqs. (10) and (15) to (17), at
                   their Lambda = 4, and GHP eqs. (78) and (80) to (83).

The angles (theta, phi) and (alpha, beta) are those of the two 2-spheres, as on the live
klebanov_witten page, with (chi, theta, phi) the 3-sphere's in seven_product and psi the fibre's angle.
Each chart has t with dimensions of time and is printed in x^0 = ct. Its check works at rational
points in forty digits: the metric against the base built here from its spheres, the Ricci tensor
against zero, the Kretschmann scalar against Tangherlini's of the same D plus |C~|^2/r^4 with
|C~|^2 = 48, 72 and 96 (Dotti and Gleiser, hep-th/0508118, eq. (10), for the Riemann tensor of the
warped product), the surface gravity against (D - 3)/(2 r_h), and, for the two products of spheres,
the slice t = const far from the hole against the published Euclidean section of Kol's cone, the
cone over the same product. einstein_base_black_holes.md beside this file records each chart.
"""

METRIC = "einstein_base_black_holes"
CHARTS = ("six", "seven_product", "seven_t11")
NAMES = {"six": "Two 2-Spheres, Six Dimensions",
         "seven_product": "3-Sphere and 2-Sphere, Seven Dimensions",
         "seven_t11": "$T^{1,1}$, Seven Dimensions"}
D_OF = {"six": 6, "seven_product": 7, "seven_t11": 7}
COORDS = {"six": ["t", "r", "\\theta", "\\phi", "\\alpha", "\\beta"],
          "seven_product": ["t", "r", "\\chi", "\\theta", "\\phi", "\\alpha", "\\beta"],
          "seven_t11": ["t", "r", "\\theta", "\\phi", "\\alpha", "\\beta", "\\psi"]}
PARAMETERS = ["r_h"]
# |C~|^2 of each base, the square of its Weyl tensor, and the Kretschmann scalar it leaves.
WEYL_SQUARED = {"six": 48, "seven_product": 72, "seven_t11": 96}
KRETSCHMANN = {"six": "\\dfrac{240r_h^6}{r^{10}} + \\dfrac{48}{r^4}",
               "seven_product": "\\dfrac{600r_h^8}{r^{12}} + \\dfrac{72}{r^4}",
               "seven_t11": "\\dfrac{600r_h^8}{r^{12}} + \\dfrac{96}{r^4}"}

_DIMS = {"t": "T", "r": "L", "r_h": "L", "\\chi": "1", "\\psi": "1",
         "\\theta": "1", "\\phi": "1", "\\alpha": "1", "\\beta": "1"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + PARAMETERS} for s in CHARTS}
HELD = {}
RATES = {}

TWO_1 = "d\\theta^2 + \\sin^2\\theta\\,d\\phi^2"
TWO_2 = "d\\alpha^2 + \\sin^2\\alpha\\,d\\beta^2"
BASE = {
    "six": "\\dfrac{r^2}{3}\\left(" + TWO_1 + " + " + TWO_2 + "\\right)",
    "seven_product": ("\\dfrac{r^2}{2}\\left(d\\chi^2 + \\sin^2\\chi\\,d\\theta^2 + \\sin^2\\chi\\sin^2\\theta\\,d\\phi^2\\right)"
                      " + \\dfrac{r^2}{4}\\left(" + TWO_2 + "\\right)"),
    "seven_t11": ("r^2\\left(\\dfrac{1}{6}\\left(" + TWO_1 + " + " + TWO_2 + "\\right) + \\dfrac{1}{9}\\left(d\\psi"
                  " - \\cos\\theta\\,d\\phi - \\cos\\alpha\\,d\\beta\\right)^2\\right)"),
}
DOMAINS = {
    "six": ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)", "\\alpha \\in [0, \\pi]", "\\beta \\in [0, 2\\pi)"],
    "seven_product": ["\\chi \\in [0, \\pi]", "\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)",
                      "\\alpha \\in [0, \\pi]", "\\beta \\in [0, 2\\pi)"],
    "seven_t11": ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)", "\\alpha \\in [0, \\pi]",
                  "\\beta \\in [0, 2\\pi)", "\\psi \\in [0, 4\\pi)"],
}
# Kol's Euclidean section the slice t = const approaches far from the hole, for the products of spheres.
KOL = {"six": "euclidean_five", "seven_product": "euclidean_six"}


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def _f(n, bare=False):
    inner = "1 - \\dfrac{r_h^%d}{r^%d}" % (n, n)
    return inner if bare else "\\left(" + inner + "\\right)"


def lines(system):
    """The line element as the page writes it, with c^2dt^2, and in the chart x^0 = ct."""
    n = D_OF[system] - 3
    rest = " + \\dfrac{dr^2}{" + _f(n, bare=True) + "} + " + BASE[system]
    return ("ds^2 = -" + _f(n) + "c^2dt^2" + rest, "ds^2 = -" + _f(n) + "dt^2" + rest)


def _whole(r, rh, n):
    """A `pretty` step that factors a value and writes the pieces of r^n - r_h^n back as that one
    factor wherever they stand to one power, as f writes it."""
    import sympy as sp
    whole = r ** n - rh ** n
    pieces = [b for b, _ in sp.factor_list(whole)[1]]

    def step(value):
        value = sp.factor(sp.sympify(value))
        if value == 0:
            return value
        bases = {}
        for f in sp.Mul.make_args(value):
            b, e = (f.base, f.exp) if f.is_Pow else (f, sp.Integer(1))
            bases[b] = bases.get(b, 0) + e
        found = [bases.get(b, bases.get(-b, 0)) for b in pieces]
        k = found[0]
        if k and all(x == k for x in found):
            sign = 1
            for b in pieces:
                if b in bases:
                    del bases[b]
                else:
                    del bases[-b]
                    sign *= (-1) ** k
            bases[whole] = bases.get(whole, 0) + k
            if sign == -1:
                bases[sp.Integer(-1)] = bases.get(sp.Integer(-1), 0) + 1
        # (sin x - a)(sin x + a) to one power is written back as sin^2 x - a^2, as T^{1,1}'s g_phiphi
        # holds sin^2 theta + 2.
        for b in [b for b in bases if b.is_Add and len(b.args) == 2]:
            if b not in bases:
                continue
            number = [a for a in b.args if a.is_Number]
            if len(number) != 1 or number[0] >= 0:
                continue
            partner = b - 2 * number[0]
            if partner in bases and bases[partner] == bases[b]:
                e = bases.pop(b)
                bases.pop(partner)
                bases[sp.expand(b * partner)] = e
        return sp.Mul(*[b ** e for b, e in bases.items()], evaluate=False)
    return step


def chart_spec(system):
    """One member: Tangherlini's f of its dimension over its base."""
    import verify_metrics as vm

    n = D_OF[system] - 3
    coords = COORDS[system]
    line, chart_line = lines(system)
    probe = vm.Reader(coords, PARAMETERS, ())
    r, rh = probe.symbol["r"], probe.parameters["r_h"]
    return {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": coords,
                   "domains": ["t \\in (-\\infty, \\infty)", "r \\in (r_h, \\infty)"] + DOMAINS[system],
                   "parameters": PARAMETERS, "line_element": line},
        "chart_line_element": chart_line,
        "printer": {"rising": [rh], "lead": [r, rh], "flip": False},
        "pretty": _whole(r, rh, n),
        "components": {"metric_components": {("t", "t"): "-" + _f(n), ("r", "r"): _f(n) + "^{-1}"},
                       "inverse_metric_components": {("t", "t"): "-" + _f(n) + "^{-1}", ("r", "r"): _f(n, bare=True)}},
        "kretschmann": KRETSCHMANN[system],
        "check": lambda chart: chart_check(chart, system),
    }


# -- checking ----------------------------------------------------------------------------------------

DIGITS = 40


def _sphere(angles, radius_squared):
    """The metric of a round sphere of the given squared radius in hyperspherical angles."""
    import sympy as sp
    entries, factor = [], sp.Integer(1)
    for a in angles:
        entries.append(radius_squared * factor)
        factor = factor * sp.sin(a) ** 2
    return entries


def expected_metric(symbols, system):
    """The chart's metric in x^0 = ct, built from its base: the spheres of the products with their
    radii, and T^{1,1} from its 1-form dpsi - cos theta dphi - cos alpha dbeta."""
    import sympy as sp
    D = D_OF[system]
    r, rh = symbols["r"], symbols["r_h"]
    f = 1 - (rh / r) ** (D - 3)
    g = sp.zeros(D, D)
    g[0, 0], g[1, 1] = -f, 1 / f
    names = COORDS[system]
    at = {name: k for k, name in enumerate(names)}
    if system == "six":
        diag = (_sphere([symbols["\\theta"], symbols["\\phi"]], r ** 2 / 3)
                + _sphere([symbols["\\alpha"], symbols["\\beta"]], r ** 2 / 3))
        for k, value in enumerate(diag):
            g[2 + k, 2 + k] = value
    elif system == "seven_product":
        diag = (_sphere([symbols["\\chi"], symbols["\\theta"], symbols["\\phi"]], r ** 2 / 2)
                + _sphere([symbols["\\alpha"], symbols["\\beta"]], r ** 2 / 4))
        for k, value in enumerate(diag):
            g[2 + k, 2 + k] = value
    else:
        t1, t2 = symbols["\\theta"], symbols["\\alpha"]
        for name, value in zip(("\\theta", "\\phi", "\\alpha", "\\beta"),
                               _sphere([t1, symbols["\\phi"]], r ** 2 / 6) + _sphere([t2, symbols["\\beta"]], r ** 2 / 6)):
            g[at[name], at[name]] = value
        form = {"\\psi": sp.Integer(1), "\\phi": -sp.cos(t1), "\\beta": -sp.cos(t2)}
        for a, ea in form.items():
            for b, eb in form.items():
                g[at[a], at[b]] += r ** 2 * ea * eb / 9
    return g


def _points(system, n=4):
    import sympy as sp
    out = []
    for k in range(n):
        rh = sp.Rational(7 + k, 10)
        point = {"r_h": rh, "r": rh + sp.Rational(3 + 2 * k, 7), "t": sp.Rational(k - 1, 3)}
        for j, name in enumerate(COORDS[system][2:]):
            point[name] = sp.Rational(2 + j + k, 5 + j)
        out.append(point)
    return out


def _value(expr, chart, point):
    import sympy as sp
    values = {chart.reader.symbol[c]: point[c] for c in chart.coords_tex}
    values[chart.reader.parameters["r_h"]] = point["r_h"]
    return sp.N(sp.sympify(expr).xreplace(values), DIGITS)


def _small(x, what, system):
    if abs(complex(x)) > 1e-30:
        raise AssertionError(f"{METRIC}/{system}: {what} is {x}, not zero")


def chart_check(chart, system):
    """The metric against its base, R_ab = 0, K against Tangherlini's plus |C~|^2/r^4, the surface
    gravity (D - 3)/(2 r_h), and far from the hole the slice against Kol's cone over the same product."""
    import sympy as sp
    import verify_metrics as vm
    D = D_OF[system]
    symbols = dict(chart.reader.symbol)
    symbols["r_h"] = chart.reader.parameters["r_h"]
    g = chart.geo.g
    expected = expected_metric(symbols, system)
    ricci = chart.geo.ricci_ll()
    r, rh = symbols["r"], symbols["r_h"]
    kretschmann = chart.geo.kretschmann()
    tangherlini = (D - 1) * (D - 2) ** 2 * (D - 3) * rh ** (2 * (D - 3)) / r ** (2 * (D - 1))
    # kappa^2 = -(1/2) (nabla_a xi_b)(nabla^a xi^b) for xi = d_t in x^0 = ct; with g_tt g_rr = -1 it is
    # (f'(r_h)/2)^2, so kappa = -g_tt'(r_h)/2 = (D - 3)/(2 r_h).
    kappa = -sp.diff(g[0, 0], r).subs(r, rh) / 2 - (D - 3) / (2 * rh)
    for point in _points(system):
        for a in range(D):
            for b in range(a, D):
                _small(_value(g[a, b] - expected[a, b], chart, point),
                       f"g less the metric built from its base in slot {chart.coords_tex[a]}{chart.coords_tex[b]}", system)
                _small(_value(vm._at(ricci, (a, b)), chart, point),
                       f"R in slot {chart.coords_tex[a]}{chart.coords_tex[b]}", system)
        _small(_value(kretschmann - tangherlini - WEYL_SQUARED[system] / r ** 4, chart, point),
               "K less Tangherlini's and |C~|^2/r^4", system)
        _small(_value(g[0, 0] * g[1, 1] + 1, chart, point), "g_tt g_rr + 1", system)
        _small(_value(kappa, chart, point), "the surface gravity less (D - 3)/(2 r_h)", system)
    if system in KOL:
        _against_kol(chart, system)


def _against_kol(chart, system):
    """Kol's Euclidean section is ds^2 = drho^2 + rho^2 (...), with the 2-sphere of chi and t written
    dchi^2 + cos^2 chi dt^2. With f = 1, rho = r and the 2-sphere's latitude and longitude it is this
    chart's slice t = const over the same product."""
    import json
    from pathlib import Path

    import sympy as sp
    import verify_metrics as vm
    path = Path(__file__).resolve().parents[2] / "MFS" / "assets" / "data" / "metrics" / "kol_cone.json"
    kol = next(c for c in json.loads(path.read_text(encoding="utf-8"))["coordinates"] if c["id"] == KOL[system])
    reader = vm.Reader(kol["coords"], [], ())
    gk = vm.metric_from_line_element(reader, kol["line_element"], kol["coords"])
    X = chart.reader.symbol
    if system == "six":
        # Kol (t, rho, chi, theta, phi): the second 2-sphere is Kol's angular sphere.
        image = {"t": X["\\phi"], "\\rho": X["r"], "\\chi": sp.pi / 2 - X["\\theta"],
                 "\\theta": X["\\alpha"], "\\phi": X["\\beta"]}
        mine = ["r", "\\theta", "\\phi", "\\alpha", "\\beta"]
    else:
        # Kol (t, rho, chi, psi, theta, phi): the 2-sphere of chi and t is this chart's second 2-sphere,
        # and Kol's 3-sphere of psi, theta and phi is this chart's of chi, theta and phi.
        image = {"t": X["\\beta"], "\\rho": X["r"], "\\chi": sp.pi / 2 - X["\\alpha"],
                 "\\psi": X["\\chi"], "\\theta": X["\\theta"], "\\phi": X["\\phi"]}
        mine = ["r", "\\chi", "\\theta", "\\phi", "\\alpha", "\\beta"]
    maps = [image[c] for c in kol["coords"]]
    J = sp.Matrix(len(maps), len(mine), lambda i, j: sp.diff(maps[i], X[mine[j]]))
    pulled = J.T * gk.xreplace({reader.symbol[c]: image[c] for c in kol["coords"]}) * J
    index = [chart.coords_tex.index(c) for c in mine]
    far = {chart.reader.parameters["r_h"]: 0}
    for point in _points(system):
        for a in range(len(mine)):
            for b in range(a, len(mine)):
                slice_ab = chart.geo.g[index[a], index[b]].xreplace(far)
                _small(_value(pulled[a, b] - slice_ab, chart, point),
                       f"the slice with f = 1 less Kol's cone in slot {mine[a]}{mine[b]}", system)
