"""The charts of the black holes of Martinez, Troncoso and Zanelli with a scalar field regular on and
outside the horizon: the de Sitter hole of hep-th/0205319, Phys. Rev. D 67, 024008 (2003), the hyperbolic
hole of hep-th/0406111, Phys. Rev. D 70, 084035 (2004), in its two frames, and the family of three
dimensions of Henneaux, Martinez, Troncoso and Zanelli, hep-th/0201170, Phys. Rev. D 65, 104007 (2002),
in its two frames. mtz_black_holes.md beside this file records each chart's source and every drawing
decision.

    de_sitter       2003, (1) to (8): ds^2 = -f c^2 dt^2 + dr^2/f + r^2 dOmega^2, f = (1 - m/r)^2 - Lambda r^2/3,
                    m = GM/c^2, with the conformally coupled field phi = sqrt(3c^4/(4 pi G)) m/(r - m) and the
                    quartic coupling alpha = -2 pi G Lambda/(9 c^4). The article's (8) is printed in units G = 1.
    hyperbolic      2004, (2.1) to (2.7): the frame of minimal coupling, r(r + 2 mu)/(r + mu)^2 times
                    -F c^2 dt^2 + dr^2/F + r^2 dsigma^2 over the hyperbolic plane, F = r^2/l^2 - (1 + mu/r)^2,
                    psi = sqrt(3c^4/(4 pi G)) artanh(mu/(r + mu)), V = -(3c^4/(4 pi G l^2)) sinh^2(sqrt(4 pi G/(3c^4)) psi).
    hyperbolic_conformal
                    2004, (A.1) to (A.4): the frame of conformal coupling, -F c^2 dt^2 + dr^2/F + r^2 dsigma^2 with
                    phi = sqrt(3c^4/(4 pi G)) mu/(r + mu), the theory of the de Sitter hole at Lambda = -3/l^2.
    three_dimensional
                    2002, (2.1), (3.1), (3.3), (3.4): -(H/(H + B))^2 F c^2 dt^2 + ((H + B)/(H + 2B))^2 dr^2/F + r^2 dvarphi^2,
                    H = (r + sqrt(r^2 + 4Br))/2, F = H^2/l^2 - (1 + nu)(3B^2/l^2 + 2B^3/(l^2 H)), with
                    psi = sqrt(c^4/(pi G)) artanh sqrt(B/(H + B)) and V of their (3.1); H is held as a name with
                    the declared slope dH/dr = (H + B)^2/(H (H + 2B)), from H^2 = r (H + B).
    three_dimensional_conformal
                    2002, (3.2) and the metric below (3.9): -Fh c^2 dt^2 + drho^2/Fh + rho^2 dvarphi^2,
                    Fh = rho^2/l^2 - (1 + nu)(3B^2/l^2 + 2B^3/(l^2 rho)), phi = sqrt(c^4 B/(pi G (rho + B))),
                    with r = rho^2/(rho + B) and g = (rho/(rho + B))^2 ghat; nu = 0 is dressed_btz.

The canonical fields here are Henneaux and coauthors' times sqrt(c^4/(pi G)), so that every chart solves
G_ab + Lambda g_ab = (8 pi G/c^4) T_ab with the stress tensor of its own Lagrangian; each check sets G and c
to numbers other than one, so a misplaced factor of either fails.
"""
import json

import sympy as sp

METRIC = "mtz_black_holes"
CHARTS = ("de_sitter", "hyperbolic", "hyperbolic_conformal", "three_dimensional", "three_dimensional_conformal")
NAMES = {"de_sitter": "de Sitter, Conformal Coupling",
         "hyperbolic": "Hyperbolic, Minimal Coupling",
         "hyperbolic_conformal": "Hyperbolic, Conformal Coupling",
         "three_dimensional": "Three Dimensions, Minimal Coupling",
         "three_dimensional_conformal": "Three Dimensions, Conformal Coupling"}
FOUR = ["t", "r", "\\theta", "\\varphi"]
COORDS = {"de_sitter": FOUR, "hyperbolic": FOUR, "hyperbolic_conformal": FOUR,
          "three_dimensional": ["t", "r", "\\varphi"],
          "three_dimensional_conformal": ["t", "\\rho", "\\varphi"]}
H_DEF = "H = \\dfrac{r + \\sqrt{r^2 + 4Br}}{2}"
F_DEF = "F = \\dfrac{H^2}{l^2} - (1 + \\nu)\\left(\\dfrac{3B^2}{l^2} + \\dfrac{2B^3}{l^2H}\\right)"
PARAMETERS = {"de_sitter": ["m", "\\Lambda"],
              "hyperbolic": ["\\mu", "l"],
              "hyperbolic_conformal": ["\\mu", "l"],
              "three_dimensional": ["l", "B", "\\nu", H_DEF, F_DEF],
              "three_dimensional_conformal": ["l", "B", "\\nu"]}
RATE_TEXTS = {"three_dimensional": {
    "H": {"r": "\\dfrac{(H + B)^2}{H(H + 2B)}"},
    "F": {"r": "\\dfrac{2(H + B)^2\\left(H^3 + (1 + \\nu)B^3\\right)}{l^2H^3(H + 2B)}"}}}
HELD = {(METRIC, "three_dimensional"): ("H", "F")}
# H^2 = r(H + B), stated in the description of H: the radius r is H^2/(H + B), so that the scalars written in H
# alone compare with the computed ones; see BOUND in verify_metrics.py.
BOUND = {(METRIC, "three_dimensional"): {"r": "\\dfrac{H^2}{H + B}"}}
RATES = {(METRIC, s): rates for s, rates in RATE_TEXTS.items()}

ALL_TIME = "t \\in (-\\infty, \\infty)"
SPHERE_ANGLES = ["\\theta \\in [0, \\pi]", "\\varphi \\in [0, 2\\pi)"]
PLANE_ANGLES = ["\\theta \\in [0, \\infty)", "\\varphi \\in [0, 2\\pi)"]
EVENT = "r = \\dfrac{l}{2}\\left(1 + \\sqrt{1 + 4\\mu/l}\\right)"
DOMAINS = {
    "de_sitter": [ALL_TIME, "r \\in (0, \\infty)"] + SPHERE_ANGLES + [
        "0 < 4m < l",
        "r = \\dfrac{l}{2}\\left(\\sqrt{1 + 4m/l} - 1\\right) \\;\\text{(the inner horizon)}",
        "r = m \\;\\text{(where the scalar field diverges)}",
        "r = \\dfrac{l}{2}\\left(1 - \\sqrt{1 - 4m/l}\\right) \\;\\text{(the event horizon)}",
        "r = \\dfrac{l}{2}\\left(1 + \\sqrt{1 - 4m/l}\\right) \\;\\text{(the cosmological horizon)}"],
    "hyperbolic": [ALL_TIME, "r \\in (0, \\infty) \\;\\text{for}\\; \\mu \\ge 0",
                   "r \\in (-2\\mu, \\infty) \\;\\text{for}\\; \\mu < 0"] + PLANE_ANGLES + [
        "\\mu \\ge -l/4", EVENT + " \\;\\text{(the horizon)}"],
    "hyperbolic_conformal": [ALL_TIME, "r \\in (0, \\infty)"] + PLANE_ANGLES + [
        "\\mu \\ge -l/4",
        "r = \\dfrac{l}{2}\\left(\\sqrt{1 - 4\\mu/l} - 1\\right) \\;\\text{(the innermost horizon, for } \\mu < 0\\text{)}",
        "r = -\\mu \\;\\text{(where the scalar field diverges, for } \\mu < 0\\text{)}",
        "r = \\dfrac{l}{2}\\left(1 - \\sqrt{1 + 4\\mu/l}\\right) \\;\\text{(the inner horizon, for } \\mu < 0\\text{)}",
        EVENT + " \\;\\text{(the event horizon)}"],
    "three_dimensional": [ALL_TIME, "r \\in (0, \\infty)", "\\varphi \\in [0, 2\\pi)", "\\nu \\ge -1,\\quad B \\ge 0",
                          "H^3 = (1 + \\nu)\\left(3B^2H + 2B^3\\right) \\;\\text{(the horizon)}"],
    "three_dimensional_conformal": [ALL_TIME, "\\rho \\in (0, \\infty)", "\\varphi \\in [0, 2\\pi)",
                                    "\\nu \\ge -1,\\quad B \\ge 0",
                                    "\\rho^3 = (1 + \\nu)\\left(3B^2\\rho + 2B^3\\right) \\;\\text{(the horizon)}"],
}
DIMENSIONS = {
    (METRIC, "de_sitter"): {"t": "T", "r": "L", "\\theta": "1", "\\varphi": "1", "m": "L", "\\Lambda": "1/L**2"},
    (METRIC, "hyperbolic"): {"t": "T", "r": "L", "\\theta": "1", "\\varphi": "1", "\\mu": "L", "l": "L"},
    (METRIC, "hyperbolic_conformal"): {"t": "T", "r": "L", "\\theta": "1", "\\varphi": "1", "\\mu": "L", "l": "L"},
    (METRIC, "three_dimensional"): {"t": "T", "r": "L", "\\varphi": "1", "l": "L", "B": "L", "\\nu": "1",
                                    "H": "L", "F": "1"},
    (METRIC, "three_dimensional_conformal"): {"t": "T", "\\rho": "L", "\\varphi": "1", "l": "L", "B": "L",
                                              "\\nu": "1"},
}

DIGITS = 40
TOLERANCE = sp.Float("1e-28")
# Newton's constant and the speed of light in the checks, numbers other than one.
G_AT, C_AT = sp.Rational(7, 5), sp.Rational(3, 2)

SPHERE = "\\left(d\\theta^2 + \\sin^2\\theta\\,d\\varphi^2\\right)"
PLANE = "\\left(d\\theta^2 + \\sinh^2\\theta\\,d\\varphi^2\\right)"
F_DS = "\\left(1 - \\dfrac{m}{r}\\right)^2 - \\dfrac{\\Lambda r^2}{3}"
F_HYP = "\\dfrac{r^2}{l^2} - \\left(1 + \\dfrac{\\mu}{r}\\right)^2"
F_3 = "\\dfrac{\\rho^2}{l^2} - (1 + \\nu)\\left(\\dfrac{3B^2}{l^2} + \\dfrac{2B^3}{l^2\\rho}\\right)"


OMEGA = "\\dfrac{r(r + 2\\mu)}{(r + \\mu)^2}"


def diagonal(f, factor, names):
    """The time and radial components of -factor f c^2 dt^2 + factor dr^2/f, and their inverses, as the
    line element writes them."""
    t, x = names
    inverse = "\\dfrac{(r + \\mu)^2}{r(r + 2\\mu)}" if factor else ""
    return {"metric_components": {(t, t): "-" + factor + "\\left(" + f + "\\right)",
                                  (x, x): factor + "\\left(" + f + "\\right)^{-1}"},
            "inverse_metric_components": {(t, t): "-" + inverse + "\\left(" + f + "\\right)^{-1}",
                                          (x, x): inverse + "\\left(" + f + "\\right)"}}


def scalar_check_three(chart, field, difference):
    """A scalar of the chart in r written in H alone, compared with the computed one at points with H and F
    written out."""
    probe = reader("three_dimensional")
    value = probe.by_rates(sp.sympify(difference)).subs(probe.held).subs(probe.held).doit()
    for point in three_points(chart, chart.symbols[1]):
        gap = sp.N(value.subs(point), DIGITS)
        if abs(complex(gap)) > TOLERANCE:
            raise AssertionError(f"{METRIC}/three_dimensional: the {field} written in H misses at {point}: {gap}")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def line(system, c2):
    """The line element of a chart, with c2 standing before dt^2."""
    if system == "de_sitter":
        return ("ds^2 = -\\left(" + F_DS + "\\right)" + c2 + "dt^2 + \\dfrac{dr^2}{" + F_DS + "} + r^2" + SPHERE)
    if system == "hyperbolic":
        return ("ds^2 = \\dfrac{r(r + 2\\mu)}{(r + \\mu)^2}\\left(-\\left(" + F_HYP + "\\right)" + c2
                + "dt^2 + \\dfrac{dr^2}{" + F_HYP + "} + r^2" + PLANE + "\\right)")
    if system == "hyperbolic_conformal":
        return ("ds^2 = -\\left(" + F_HYP + "\\right)" + c2 + "dt^2 + \\dfrac{dr^2}{" + F_HYP + "} + r^2" + PLANE)
    if system == "three_dimensional":
        return ("ds^2 = -\\left(\\dfrac{H}{H + B}\\right)^2F\\," + c2
                + "dt^2 + \\left(\\dfrac{H + B}{H + 2B}\\right)^2\\dfrac{dr^2}{F} + r^2d\\varphi^2")
    return "ds^2 = -\\left(" + F_3 + "\\right)" + c2 + "dt^2 + \\dfrac{d\\rho^2}{" + F_3 + "} + \\rho^2d\\varphi^2"


def reader(system):
    import verify_metrics as vm
    key = (METRIC, system)
    return vm.Reader(COORDS[system], PARAMETERS[system], (), held=HELD.get(key, ()), rates=RATES.get(key))


def chart_spec(system):
    """One chart: its line element with c, the same in x^0 = ct, and the check at points."""
    import chart_printer as cp
    import verify_metrics as vm
    probe = reader(system)
    P = probe.parameters
    radius = probe.symbol[COORDS[system][1]]
    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": COORDS[system], "domains": DOMAINS[system],
                   "parameters": PARAMETERS[system], "line_element": line(system, "c^2")},
        "chart_line_element": line(system, ""),
        "check": lambda chart: CHECKS[system](chart),
    }
    if system == "de_sitter":
        spec["printer"] = {"lead": [radius, P["m"], P["Lambda"]], "factors": [P["m"], radius], "flip": False}
        spec["components"] = diagonal(F_DS, "", ("t", "r"))
        spec["ricci_scalar"] = "4\\Lambda"
        spec["kretschmann"] = "\\dfrac{8\\Lambda^2}{3} + \\dfrac{8m^2\\left(6r^2 - 12mr + 7m^2\\right)}{r^8}"
    elif system == "hyperbolic":
        spec["printer"] = {"lead": [P["l"], radius, P["mu"]], "factors": [P["l"], radius, P["mu"]], "flip": False}
        spec["pretty"] = cp.hyperbolic(probe.symbol["\\theta"])
        spec["components"] = diagonal(F_HYP, OMEGA, ("t", "r"))
        spec["components"]["metric_components"].update({
            ("\\theta", "\\theta"): "\\dfrac{r^3(r + 2\\mu)}{(r + \\mu)^2}",
            ("\\varphi", "\\varphi"): "\\dfrac{r^3(r + 2\\mu)\\sinh^2\\theta}{(r + \\mu)^2}"})
        spec["components"]["inverse_metric_components"].update({
            ("\\theta", "\\theta"): "\\dfrac{(r + \\mu)^2}{r^3(r + 2\\mu)}",
            ("\\varphi", "\\varphi"): "\\dfrac{(r + \\mu)^2}{r^3(r + 2\\mu)\\sinh^2\\theta}"})
        spec["ricci_scalar"] = ("-\\dfrac{6\\mu^2(r + \\mu)^4}{r^5(r + 2\\mu)^3} - \\dfrac{6\\left(2r^4 + 12\\mu r^3 + 27\\mu^2r^2"
                                " + 30\\mu^3r + 15\\mu^4\\right)}{l^2r(r + 2\\mu)^3}")
        spec["kretschmann"] = (
            "\\dfrac{12\\mu^2(r + \\mu)^6\\left(4r^4 + 32\\mu r^3 + 101\\mu^2r^2 + 138\\mu^3r + 69\\mu^4\\right)}"
            "{r^{10}(r + 2\\mu)^6} + \\dfrac{24\\mu^2(r + \\mu)^4\\left(r^4 + 6\\mu r^3 + 9\\mu^2r^2 + 6\\mu^3r"
            " + 3\\mu^4\\right)}{l^2r^6(r + 2\\mu)^6} + \\dfrac{12\\left(2r^8 + 24\\mu r^7 + 126\\mu^2r^6 + 384\\mu^3r^5"
            " + 759\\mu^4r^4 + 1008\\mu^5r^3 + 882\\mu^6r^2 + 468\\mu^7r + 117\\mu^8\\right)}{l^4r^2(r + 2\\mu)^6}")
    elif system == "hyperbolic_conformal":
        spec["printer"] = {"lead": [P["l"], radius, P["mu"]], "factors": [P["l"], radius, P["mu"]], "flip": False}
        spec["pretty"] = cp.hyperbolic(probe.symbol["\\theta"])
        spec["components"] = diagonal(F_HYP, "", ("t", "r"))
        spec["ricci_scalar"] = "-\\dfrac{12}{l^2}"
        spec["kretschmann"] = "\\dfrac{24}{l^4} + \\dfrac{8\\mu^2\\left(6r^2 + 12\\mu r + 7\\mu^2\\right)}{r^8}"
    elif system == "three_dimensional":
        H = P["H"]
        spec["printer"] = {"lead": [H, radius, P["B"], P["l"], P["nu"]], "factors": [H, P["B"], P["l"], radius],
                           "flip": False}
        spec["reduce"] = lambda value: vm.norm(probe.by_rates(value))
        # H^2 = r(H + B) binds r to H, so the scalars, written in H alone, are compared with the computed ones
        # at points here and under the relation in verify_metrics.py.
        spec["ricci_scalar"] = ("-\\dfrac{2\\left(3H^5 + 8BH^4 + 8B^2H^3 + (1 + \\nu)B^3\\left(6H^2 + 5BH"
                                " + 2B^2\\right)\\right)}{l^2H^5}")
        spec["kretschmann"] = (
            "\\dfrac{4}{l^4H^{10}}\\left(H^6\\left(3H^4 + 16BH^3 + 40B^2H^2 + 48B^3H + 24B^4\\right)"
            " + 2(1 + \\nu)B^3H^5\\left(6H^2 + 13BH + 10B^2\\right) + (1 + \\nu)^2B^6\\left(36H^4 + 100BH^3"
            " + 115B^2H^2 + 60B^3H + 12B^4\\right)\\right)")
        spec["scalar_check"] = scalar_check_three
    else:
        spec["printer"] = {"lead": [radius, P["B"], P["l"], P["nu"]], "factors": [radius, P["B"], P["l"]],
                           "flip": False}
        spec["components"] = diagonal(F_3, "", ("t", "\\rho"))
        spec["ricci_scalar"] = "-\\dfrac{6}{l^2}"
        spec["kretschmann"] = "\\dfrac{12}{l^4} + \\dfrac{24(1 + \\nu)^2B^6}{l^4\\rho^6}"
    return spec


def published_metric(vm, metric_id, system_id):
    """A live page's chart as (reader, matrix of its metric components, its coordinates)."""
    data = json.loads((vm.METRICS_DIR / f"{metric_id}.json").read_text(encoding="utf-8"))
    chart = next(c for c in data["coordinates"] if c["id"] == system_id)
    reader = vm.Reader(chart["coords"], [p["symbol"] for p in chart["parameters"]], ())
    values = {tuple(e["indices"]): e["value"] for e in chart["metric_components"]}
    n = len(chart["coords"])
    matrix = sp.Matrix(n, n, lambda i, j: reader(values.get((chart["coords"][i], chart["coords"][j]), "0")))
    return reader, matrix, chart["coords"]


class Field:
    """The tensors of a chart a scalar field's stress tensor is built from, and a test at points."""

    def __init__(self, chart, name, values=lambda e: e):
        import verify_metrics as vm
        self.vm = vm
        self.chart = chart
        self.name = name
        self.geo, self.g, self.ginv = chart.geo, chart.geo.g, chart.geo.ginv
        self.X = list(chart.symbols)
        self.n = len(self.X)
        self.gamma = self.geo.christoffel_ull()
        self.values = values
        self.einstein = sp.Matrix(self.n, self.n, lambda a, b: vm._at(self.geo.einstein_ll(), (a, b)))

    def hessian(self, f):
        n, X = self.n, self.X
        return sp.Matrix(n, n, lambda a, b: sp.diff(f, X[a], X[b])
                         - sum(self.gamma[k][a][b] * sp.diff(f, X[k]) for k in range(n)))

    def box(self, f):
        h = self.hessian(f)
        return sum(self.ginv[a, b] * h[a, b] for a in range(self.n) for b in range(self.n))

    def gradient2(self, f):
        d = [sp.diff(f, x) for x in self.X]
        return sum(self.ginv[a, b] * d[a] * d[b] for a in range(self.n) for b in range(self.n))

    def vanishes(self, e, what, points):
        for point in points:
            value = sp.N(self.values(sp.sympify(e)).subs(point), DIGITS)
            if abs(complex(value)) > TOLERANCE:
                raise AssertionError(f"{METRIC}/{self.name}: {what} fails at {point}: {value}")

    def einstein_equations(self, lam, stress, what, points):
        for a in range(self.n):
            for b in range(a, self.n):
                self.vanishes(self.einstein[a, b] + lam * self.g[a, b] - 8 * sp.pi * G_AT / C_AT ** 4 * stress[a, b],
                              f"{what} in slot {self.chart.coords_tex[a]}{self.chart.coords_tex[b]}", points)

    def conformal_stress(self, phi, xi, potential):
        """The stress tensor of -(d phi)^2/2 - xi R phi^2/2 - U(phi)."""
        d = [sp.diff(phi, x) for x in self.X]
        grad2, h2, b2 = self.gradient2(phi), self.hessian(phi ** 2), self.box(phi ** 2)
        return sp.Matrix(self.n, self.n, lambda a, b: d[a] * d[b] - self.g[a, b] * grad2 / 2
                         + xi * (self.g[a, b] * b2 - h2[a, b] + self.einstein[a, b] * phi ** 2)
                         - self.g[a, b] * potential)

    def minimal_stress(self, psi, potential):
        d = [sp.diff(psi, x) for x in self.X]
        grad2 = self.gradient2(psi)
        return sp.Matrix(self.n, self.n, lambda a, b: d[a] * d[b] - self.g[a, b] * (grad2 / 2 + potential))

    def same_as(self, other, what, points=None, exact=True):
        for a in range(self.n):
            for b in range(self.n):
                gap = other[a, b] - self.g[a, b]
                if exact:
                    if self.vm.norm(gap) != 0:
                        raise AssertionError(f"{METRIC}/{self.name}: {what} misses slot "
                                             f"{self.chart.coords_tex[a]}{self.chart.coords_tex[b]}")
                else:
                    self.vanishes(gap, f"{what} in slot {self.chart.coords_tex[a]}{self.chart.coords_tex[b]}", points)


def check_de_sitter(chart):
    """The de Sitter chart against Martinez, Troncoso and Zanelli's (2003) field equations with the
    conformally coupled field phi = sqrt(3c^4/(4 pi G)) m/(r - m) and alpha = -2 pi G Lambda/(9 c^4); the
    scalar equation box phi = R phi/6 + 4 alpha phi^3; R = 4 Lambda, their (4) with traceless matter; the
    three horizons of their (9) to (11) for 0 < 4m < l, l = sqrt(3/Lambda); 1 - 4 pi G phi^2/(3c^4)
    vanishing at r = 2m; and the published static chart of reissner_nordstrom_de_sitter at r_s = 2m and
    r_q = m, the lukewarm hole."""
    import verify_metrics as vm
    F = Field(chart, "de_sitter")
    P = chart.reader.parameters
    m, lam = P["m"], P["Lambda"]
    r, th = F.X[1], F.X[2]
    l = sp.sqrt(3 / lam)
    points = [{m: sp.Rational(3, 10), lam: sp.Rational(3, 4), r: rr, th: sp.Rational(7, 10)}
              for rr in (sp.Rational(1, 5), sp.Rational(7, 10), sp.Rational(3, 2), sp.Integer(3))]
    points.append({m: sp.Rational(1, 9), lam: sp.Rational(1, 3), r: sp.Rational(5, 4), th: sp.Rational(2, 5)})
    phi = sp.sqrt(3 * C_AT ** 4 / (4 * sp.pi * G_AT)) * m / (r - m)
    alpha = -2 * sp.pi * G_AT * lam / (9 * C_AT ** 4)
    stress = F.conformal_stress(phi, sp.Rational(1, 6), alpha * phi ** 4)
    F.einstein_equations(lam, stress, "Einstein's equations with the conformally coupled field", points)
    ricci = F.geo.ricci_scalar()
    F.vanishes(F.box(phi) - ricci * phi / 6 - 4 * alpha * phi ** 3, "the scalar equation", points)
    F.vanishes(ricci - 4 * lam, "R = 4 Lambda", points)
    f = -F.g[0, 0]
    for root, what in ((l / 2 * (sp.sqrt(1 + 4 * m / l) - 1), "the inner horizon"),
                       (l / 2 * (1 - sp.sqrt(1 - 4 * m / l)), "the event horizon"),
                       (l / 2 * (1 + sp.sqrt(1 - 4 * m / l)), "the cosmological horizon")):
        F.vanishes(f.subs(r, root), what, points)
    F.vanishes((1 - 4 * sp.pi * G_AT * phi ** 2 / (3 * C_AT ** 4)).subs(r, 2 * m), "1 - 4 pi G phi^2/(3c^4) at r = 2m",
               points)
    for pt in points:
        inner, event, outer = (sp.N(x.subs(pt), DIGITS) for x in (l / 2 * (sp.sqrt(1 + 4 * m / l) - 1), m,
                                                                     l / 2 * (1 - sp.sqrt(1 - 4 * m / l))))
        if not inner < event < outer:
            raise AssertionError(f"{METRIC}/de_sitter: the pole r = m is not between the inner and event horizons")
    reader, hole, coords = published_metric(vm, "reissner_nordstrom_de_sitter", "static")
    swap = dict(zip((reader.symbol[x] for x in coords), F.X))
    swap.update({reader.parameters["r_s"]: 2 * m, reader.parameters["r_q"]: m, reader.parameters["Lambda"]: lam})
    F.same_as(hole.subs(swap, simultaneous=True), "reissner_nordstrom_de_sitter/static at r_s = 2m, r_q = m")


def hyperbolic_points(chart, inside):
    P = chart.reader.parameters
    mu, l = P["mu"], P["l"]
    r, th = chart.symbols[1], chart.symbols[2]
    radii = (sp.Rational(3, 10), sp.Rational(9, 10), sp.Rational(5, 2)) if inside else (sp.Rational(9, 10), sp.Rational(5, 2))
    points = [{mu: sp.Rational(2, 5), l: sp.Rational(3, 2), r: rr, th: sp.Rational(7, 10)} for rr in radii]
    points += [{mu: -sp.Rational(1, 5), l: sp.Integer(2), r: rr, th: sp.Rational(3, 5)} for rr in radii]
    return points


def check_hyperbolic(chart):
    """The frame of minimal coupling against Martinez, Troncoso and Zanelli's (2004) (2.1) to (2.7): Einstein's
    equations with Lambda = -3/l^2 and psi = sqrt(3c^4/(4 pi G)) artanh(mu/(r + mu)) in the potential
    V = -(3c^4/(4 pi G l^2)) sinh^2(k psi), k = sqrt(4 pi G/(3c^4)); box psi = V'(psi); V''(0) = -2/l^2, the
    mass above the bound of Breitenlohner and Freedman; the horizon r_+ = (l/2)(1 + sqrt(1 + 4 mu/l)); the
    temperature hbar c/(2 pi k_B l) at mu = 0; the published hyperbolic chart of topological_black_hole at
    mu = 0; and the chart as (r(r + 2 mu)/(r + mu)^2) times the frame of conformal coupling, with
    phi = sqrt(3c^4/(4 pi G)) tanh(k psi), their (A.1) and (A.2)."""
    import verify_metrics as vm
    F = Field(chart, "hyperbolic")
    P = chart.reader.parameters
    mu, l = P["mu"], P["l"]
    r, th = F.X[1], F.X[2]
    points = [p for p in hyperbolic_points(chart, True) if p[r] > max(0, -2 * p[mu])]
    k = sp.sqrt(4 * sp.pi * G_AT / (3 * C_AT ** 4))
    psi = sp.atanh(mu / (r + mu)) / k
    x = sp.Symbol("x")
    potential = -3 * C_AT ** 4 / (4 * sp.pi * G_AT * l ** 2) * sp.sinh(k * x) ** 2
    lam = -3 / l ** 2
    F.einstein_equations(lam, F.minimal_stress(psi, potential.subs(x, psi)), "Einstein's equations with minimal coupling",
                         points)
    F.vanishes(F.box(psi) - sp.diff(potential, x).subs(x, psi), "the scalar equation box psi = V'(psi)", points)
    if sp.simplify(sp.diff(potential, x, 2).subs(x, 0) + 2 / l ** 2) != 0:
        raise AssertionError(f"{METRIC}/hyperbolic: the squared mass V''(0) is not -2/l^2")
    conformal_factor = r * (r + 2 * mu) / (r + mu) ** 2
    Fx = r ** 2 / l ** 2 - (1 + mu / r) ** 2
    F.vanishes(Fx.subs(r, l / 2 * (1 + sp.sqrt(1 + 4 * mu / l))), "the horizon r_+", points)
    F.vanishes(F.g[0, 0] + conformal_factor * Fx, "g_00", points)
    # The surface gravity of -F c^2 dt^2 + dr^2/F is c^2 F'(r_+)/2; at mu = 0, r_+ = l and T = hbar c/(2 pi k_B l).
    if sp.simplify((sp.diff(Fx, r) / (4 * sp.pi)).subs(mu, 0).subs(r, l) - 1 / (2 * sp.pi * l)) != 0:
        raise AssertionError(f"{METRIC}/hyperbolic: the temperature at mu = 0 is not hbar c/(2 pi k_B l)")
    top, hole, coords = published_metric(vm, "topological_black_hole", "hyperbolic")
    swap = dict(zip((top.symbol[x] for x in coords), F.X))
    swap.update({top.parameters["mu"]: 0, top.parameters["L"]: l})
    empty = hole.subs(swap, simultaneous=True)
    for a in range(F.n):
        for b in range(F.n):
            if vm.norm(empty[a, b] - F.g[a, b].subs(mu, 0)) != 0:
                raise AssertionError(f"{METRIC}/hyperbolic: at mu = 0 the chart misses topological_black_hole/hyperbolic")
    conformal = vm.metric_from_line_element(reader("hyperbolic_conformal"),
                                            line("hyperbolic_conformal", ""), COORDS["hyperbolic_conformal"])
    conformal = conformal.subs(same_symbols(chart, "hyperbolic_conformal"), simultaneous=True)
    F.same_as(conformal_factor * conformal, "r(r + 2 mu)/(r + mu)^2 times the frame of conformal coupling")
    F.vanishes(sp.sqrt(3 * C_AT ** 4 / (4 * sp.pi * G_AT)) * sp.tanh(k * psi)
               - sp.sqrt(3 * C_AT ** 4 / (4 * sp.pi * G_AT)) * mu / (r + mu), "phi = sqrt(3c^4/(4 pi G)) tanh(k psi)",
               points)
    F.vanishes(1 / sp.cosh(k * psi) ** 2 - conformal_factor, "the conformal factor 1/cosh^2(k psi)", points)


def same_symbols(chart, system):
    """The symbols of another chart of this file renamed to the chart's own."""
    other = reader(system)
    swap = {other.symbol[x]: chart.reader.symbol[y] for x, y in zip(COORDS[system], chart.coords_tex)}
    swap.update({other.parameters[k]: chart.reader.parameters[k] for k in other.parameters if k in chart.reader.parameters})
    return swap


def check_hyperbolic_conformal(chart):
    """The frame of conformal coupling against Martinez, Troncoso and Zanelli's (2004) (A.1) to (A.4): Einstein's
    equations with Lambda = -3/l^2 and the conformally coupled phi = sqrt(3c^4/(4 pi G)) mu/(r + mu) with the
    quartic coupling alpha = -2 pi G Lambda/(9 c^4) = 2 pi G/(3 c^4 l^2) of the de Sitter hole; the scalar
    equation; R = -12/l^2; and the three horizons for -l/4 < mu < 0, with the pole r = -mu between the
    innermost and the inner."""
    F = Field(chart, "hyperbolic_conformal")
    P = chart.reader.parameters
    mu, l = P["mu"], P["l"]
    r = F.X[1]
    points = [p for p in hyperbolic_points(chart, True) if p[r] != -p[mu]]
    phi = sp.sqrt(3 * C_AT ** 4 / (4 * sp.pi * G_AT)) * mu / (r + mu)
    lam = -3 / l ** 2
    alpha = -2 * sp.pi * G_AT * lam / (9 * C_AT ** 4)
    if sp.simplify(alpha - 2 * sp.pi * G_AT / (3 * C_AT ** 4 * l ** 2)) != 0:
        raise AssertionError(f"{METRIC}/hyperbolic_conformal: alpha is not 2 pi G/(3 c^4 l^2)")
    F.einstein_equations(lam, F.conformal_stress(phi, sp.Rational(1, 6), alpha * phi ** 4),
                         "Einstein's equations with the conformally coupled field", points)
    ricci = F.geo.ricci_scalar()
    F.vanishes(F.box(phi) - ricci * phi / 6 - 4 * alpha * phi ** 3, "the scalar equation", points)
    F.vanishes(ricci + 12 / l ** 2, "R = -12/l^2", points)
    Fx = -F.g[0, 0]
    roots = (l / 2 * (sp.sqrt(1 - 4 * mu / l) - 1), l / 2 * (1 - sp.sqrt(1 + 4 * mu / l)), l / 2 * (1 + sp.sqrt(1 + 4 * mu / l)))
    negative = [p for p in points if p[mu] < 0]
    for root in roots:
        F.vanishes(Fx.subs(r, root), f"the horizon {root}", negative)
    for p in negative:
        a, pole, b, c = (sp.N(x.subs(p), DIGITS) for x in (roots[0], -mu, roots[1], roots[2]))
        if not 0 < a < pole < b < c:
            raise AssertionError(f"{METRIC}/hyperbolic_conformal: the horizons and the pole are out of order at {p}")


def three_points(chart, radius):
    P = chart.reader.parameters
    l, B, nu = P["l"], P["B"], P["nu"]
    return [{l: sp.Integer(1), B: sp.Rational(1, 3), nu: sp.Rational(1, 2), radius: sp.Rational(7, 5)},
            {l: sp.Rational(3, 2), B: sp.Rational(2, 5), nu: -sp.Rational(1, 2), radius: sp.Rational(5, 2)},
            {l: sp.Integer(2), B: sp.Integer(1), nu: sp.Integer(3), radius: sp.Integer(7)},
            {l: sp.Rational(6, 5), B: sp.Rational(1, 2), nu: sp.Integer(0), radius: sp.Rational(3, 10)}]


def check_three_dimensional(chart):
    """The frame of minimal coupling against Henneaux, Martinez, Troncoso and Zanelli's (2.1), (3.1), (3.3) and
    (3.4): Einstein's equations with psi = sqrt(c^4/(pi G)) artanh sqrt(B/(H + B)) and
    V = -(c^4/(8 pi G l^2))(cosh^6 k psi + nu sinh^6 k psi), k = sqrt(pi G/c^4), whose value at psi = 0 is the
    cosmological constant -1/l^2 times c^4/(8 pi G); box psi = V'(psi); at B = 0 the published stationary BTZ
    chart without spin and of zero mass; and the chart as (rho/(rho + B))^2 times the frame of conformal
    coupling along r = rho^2/(rho + B), where H = rho. H is written out as (r + sqrt(r^2 + 4Br))/2."""
    import verify_metrics as vm
    probe = reader("three_dimensional")
    P = chart.reader.parameters
    l, B, nu = P["l"], P["B"], P["nu"]
    r = chart.symbols[1]
    held = {f: e for f, e in probe.held.items()}

    def out(e):
        return probe.by_rates(sp.sympify(e)).subs(held).subs(held).doit()

    F = Field(chart, "three_dimensional", values=out)
    H = (r + sp.sqrt(r ** 2 + 4 * B * r)) / 2
    points = three_points(chart, r)
    k = sp.sqrt(sp.pi * G_AT / C_AT ** 4)
    psi = sp.atanh(sp.sqrt(B / (H + B))) / k
    x = sp.Symbol("x")
    potential = -C_AT ** 4 / (8 * sp.pi * G_AT * l ** 2) * (sp.cosh(k * x) ** 6 + nu * sp.sinh(k * x) ** 6)
    F.einstein_equations(0, F.minimal_stress(psi, potential.subs(x, psi)), "Einstein's equations with minimal coupling",
                         points)
    F.vanishes(F.box(psi) - sp.diff(potential, x).subs(x, psi), "the scalar equation box psi = V'(psi)", points)
    if sp.simplify(8 * sp.pi * G_AT / C_AT ** 4 * potential.subs(x, 0) + 1 / l ** 2) != 0:
        raise AssertionError(f"{METRIC}/three_dimensional: V(0) is not -c^4/(8 pi G l^2)")
    reader_btz, hole, coords = published_metric(vm, "btz", "stationary")
    swap = dict(zip((reader_btz.symbol[x] for x in coords), F.X))
    swap.update({reader_btz.parameters["ell"]: l, reader_btz.parameters["M"]: 0, reader_btz.parameters["J"]: 0})
    empty = hole.subs(swap, simultaneous=True)
    for a in range(F.n):
        for b in range(F.n):
            # sqrt(r^2) is |r|, which is r on the chart.
            if vm.norm(empty[a, b] - out(F.g[a, b]).subs(B, 0).subs(sp.Abs(r), r)) != 0:
                raise AssertionError(f"{METRIC}/three_dimensional: at B = 0 the chart misses btz/stationary")
    # Along r = rho^2/(rho + B), H = rho, and the metric is (rho/(rho + B))^2 times the conformal frame.
    rho = sp.Symbol("rho", positive=True)
    conf_reader = reader("three_dimensional_conformal")
    hat = vm.metric_from_line_element(conf_reader, line("three_dimensional_conformal", ""),
                                      COORDS["three_dimensional_conformal"])
    hat = hat.subs({conf_reader.symbol["\\rho"]: rho, conf_reader.symbol["t"]: F.X[0],
                    conf_reader.symbol["\\varphi"]: F.X[2], conf_reader.parameters["l"]: l,
                    conf_reader.parameters["B"]: B, conf_reader.parameters["nu"]: nu}, simultaneous=True)
    radius = rho ** 2 / (rho + B)
    J = sp.diag(1, sp.diff(radius, rho), 1)
    mine = sp.Matrix(F.n, F.n, lambda a, b: out(F.g[a, b])).subs(r, radius)
    pulled = J.T * mine * J
    for p in points:
        at = {l: p[l], B: p[B], nu: p[nu], rho: p[r]}
        if abs(sp.N((H.subs(r, radius) - rho).subs(at), DIGITS)) > TOLERANCE:
            raise AssertionError(f"{METRIC}/three_dimensional: H is not rho along r = rho^2/(rho + B)")
        for a in range(F.n):
            for b in range(F.n):
                gap = sp.N((pulled[a, b] - (rho / (rho + B)) ** 2 * hat[a, b]).subs(at), DIGITS)
                if abs(complex(gap)) > TOLERANCE:
                    raise AssertionError(f"{METRIC}/three_dimensional: the frame map misses slot "
                                         f"{chart.coords_tex[a]}{chart.coords_tex[b]}")


def check_three_dimensional_conformal(chart):
    """The frame of conformal coupling against Henneaux, Martinez, Troncoso and Zanelli's (3.2): Einstein's
    equations with Lambda = -1/l^2 and phi = sqrt(c^4 B/(pi G (rho + B))) with the coupling 1/8 and the
    term + nu pi^2 G^2 phi^6/(8 c^8 l^2) of the Lagrangian; the scalar equation box phi = R phi/8 - 6 lambda phi^5;
    R = -6/l^2; the horizon rho^3 = (1 + nu)(3B^2 rho + 2B^3); and at nu = 0 the published static chart of
    dressed_btz with rho for its r."""
    import verify_metrics as vm
    F = Field(chart, "three_dimensional_conformal")
    P = chart.reader.parameters
    l, B, nu = P["l"], P["B"], P["nu"]
    rho = F.X[1]
    points = three_points(chart, rho)
    phi = sp.sqrt(C_AT ** 4 * B / (sp.pi * G_AT * (rho + B)))
    sextic = nu * sp.pi ** 2 * G_AT ** 2 / (8 * C_AT ** 8 * l ** 2)
    F.einstein_equations(-1 / l ** 2, F.conformal_stress(phi, sp.Rational(1, 8), -sextic * phi ** 6),
                         "Einstein's equations with the conformally coupled field", points)
    ricci = F.geo.ricci_scalar()
    F.vanishes(F.box(phi) - ricci * phi / 8 + 6 * sextic * phi ** 5, "the scalar equation", points)
    F.vanishes(ricci + 6 / l ** 2, "R = -6/l^2", points)
    Fx = -F.g[0, 0]
    F.vanishes(Fx * l ** 2 * rho - (rho ** 3 - (1 + nu) * (3 * B ** 2 * rho + 2 * B ** 3)), "the horizon cubic", points)
    reader_mz, hole, coords = published_metric(vm, "dressed_btz", "static")
    swap = dict(zip((reader_mz.symbol[x] for x in coords), F.X))
    swap.update({reader_mz.parameters["l"]: l, reader_mz.parameters["B"]: B})
    dressed = hole.subs(swap, simultaneous=True)
    for a in range(F.n):
        for b in range(F.n):
            if vm.norm(dressed[a, b] - F.g[a, b].subs(nu, 0)) != 0:
                raise AssertionError(f"{METRIC}/three_dimensional_conformal: at nu = 0 the chart misses dressed_btz/static")


CHECKS = {"de_sitter": check_de_sitter, "hyperbolic": check_hyperbolic, "hyperbolic_conformal": check_hyperbolic_conformal,
          "three_dimensional": check_three_dimensional, "three_dimensional_conformal": check_three_dimensional_conformal}
