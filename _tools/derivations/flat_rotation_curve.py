"""The charts of the halos whose circular orbits share one speed v, as a fraction of c, at every radius:
static and spherically symmetric, with g_tt = -N^2, N = (r/r_0)^{v^2}, in the areal radius r.
flat_rotation_curve.md beside this file records each chart's source and every drawing decision.

any_halo          Nucamendi, Salgado and Sudarsky, Phys. Rev. D 63, 125016 (2001), gr-qc/0011049, eqs. (1),
                  (15) and (21): g_rr = 1/(1 - 2m/r) with m(r) free. Matos, Nunez, Guzman and Ramirez,
                  Gen. Relativ. Gravit. 34, 283 (2002), astro-ph/0005528, eq. (76), is the same g_tt.
scalar_field      Matos, Guzman and Nunez, Phys. Rev. D 62, 061301 (2000), astro-ph/0003398, eqs. (9) and
                  (15) to (17) with l = 2v^2: g_rr = (4 - l^2)/4 = 1 - v^4, Phi = sqrt(l/kappa_0) ln r and
                  V = -l/(kappa_0 (2 - l) r^2), their (14)\\; their (17) has no 1/kappa_0.
proper_distance   their (18), the same halo with the proper distance for its radius.
scalar_constant   the general solution they print after (14), g_rr = (4 - l^2)/(4 + C(4 - l^2) r^{-(l + 2)}), with
                  their C written C r_0^{2(1 + v^2)}. Its field is the one Einstein's equations fix.
perfect_fluid     Nucamendi, Salgado and Sudarsky's (31), and Matos, Nunez, Guzman and Ramirez's (58) to (60).
                  The pressure is v^2/(2 - v^2) of the density\\; the former print v^2/(4 - 2v^2).
fluid_constant    Matos, Nunez, Guzman and Ramirez's (55) to (57), A = b/(2(1 - A_0 r^{b/a})) with
                  b = 2(1 + 2v^2 - v^4) and a = 1 + v^2, and A_0 = L^{-b/a} b/2.
conformal         Dadhich, gr-qc/9605002, eqs. (3) and (4), e^U = r^{-n} with n = -v^2/(1 - v^2)\\; the
                  fluid has k^2 = 1 + 2n(n - 2), his (5).
conformally_flat  Roberts, Gen. Relativ. Gravit. 36, 2423 (2004), astro-ph/0209456, eqs. (34), (36) and (38).
averaged_pressure Sengupta, Nucl. Phys. B 1029, 117546 (2026), arXiv:2404.13118, eqs. (5) to (8) with
                  alpha = v^2 and C = r_c^{s}, s the power of r there.
newtonian         Nucamendi, Salgado and Sudarsky's (30) inside R_0, with alpha = 2v^2.

Every chart names N, and the functions whose slopes hold no new power, so that every printed value is
rational in the names. Each chart is checked at points, in forty digits, independently of the printed
tensors: the speed of its circular orbits from its Christoffel symbols, its stress against its source,
the scalar charts against R_ab = 8 pi G (d_a Phi d_b Phi + g_ab V) and the wave equation, and each chart
that is another coordinate of one before it against that one.
"""
import sympy as sp

METRIC = "flat_rotation_curve"
CHARTS = ("any_halo", "scalar_field", "proper_distance", "scalar_constant", "perfect_fluid",
          "fluid_constant", "conformal", "conformally_flat", "averaged_pressure", "newtonian")
NAMES = {"any_halo": "Any Mass Function", "scalar_field": "Scalar Field",
         "proper_distance": "Scalar Field, Proper Distance", "scalar_constant": "Scalar Field with a Constant",
         "perfect_fluid": "Perfect Fluid",
         "fluid_constant": "Perfect Fluid with a Constant", "conformal": "Conformal to the Global Monopole",
         "conformally_flat": "Conformally Flat", "averaged_pressure": "Averaged Pressure",
         "newtonian": "Newtonian Halo of Finite Radius"}
RADIUS = {system: "r" for system in CHARTS}
RADIUS["proper_distance"], RADIUS["conformal"] = "\\ell", "\\rho"
COORDS = {system: ["t", RADIUS[system], "\\theta", "\\phi"] for system in CHARTS}

N_OF_R = "N = \\left(\\dfrac{r}{r_0}\\right)^{v^2}"
FLUID = "1 + 2v^2 - v^4"
AVERAGE = "1 + 3w + 2v^2 + 2v^4"
PARAMETERS = {
    "any_halo": ["v", "r_0", "m = m(r)", N_OF_R],
    "scalar_field": ["v", "r_0", N_OF_R],
    "proper_distance": ["v", "\\ell_0", "N = \\left(\\dfrac{\\ell}{\\ell_0}\\right)^{v^2}"],
    "scalar_constant": ["v", "r_0", "C", N_OF_R,
                        "q = \\left(1 - v^4\\right)C\\left(\\dfrac{r_0}{r}\\right)^{2 + 2v^2}"],
    "perfect_fluid": ["v", "r_0", N_OF_R],
    "fluid_constant": ["v", "r_0", "L", N_OF_R,
                       "Z = \\dfrac{1}{" + FLUID + "} - \\left(\\dfrac{r}{L}\\right)^{2\\left(" + FLUID
                       + "\\right)/\\left(1 + v^2\\right)}"],
    "conformal": ["v", "k", "\\rho_0", "\\Omega = \\left(\\dfrac{\\rho}{\\rho_0}\\right)^{v^2/\\left(1 - v^2\\right)}"],
    "conformally_flat": ["v", "r_0", N_OF_R],
    "averaged_pressure": ["v", "w", "r_0", "r_c", N_OF_R,
                          "Z = \\dfrac{1 + 3w}{" + AVERAGE + "} - \\left(\\dfrac{r_c}{r}\\right)^{\\left(" + AVERAGE
                          + "\\right)/\\left(1 + 3w + v^2\\right)}"],
    "newtonian": ["v", "r_b", "N = \\left(\\dfrac{r}{r_b}\\right)^{v^2}"],
}
HELD = {(METRIC, system): ("N",) for system in CHARTS}
HELD[(METRIC, "scalar_constant")] = ("N", "q")
HELD[(METRIC, "fluid_constant")] = HELD[(METRIC, "averaged_pressure")] = ("N", "Z")
HELD[(METRIC, "conformal")] = ("Omega",)
_N_RATE = {"r": "\\dfrac{v^2N}{r}"}
RATES = {(METRIC, system): {"N": dict(_N_RATE)} for system in CHARTS}
RATES[(METRIC, "proper_distance")] = {"N": {"\\ell": "\\dfrac{v^2N}{\\ell}"}}
RATES[(METRIC, "scalar_constant")]["q"] = {"r": "-\\dfrac{2\\left(1 + v^2\\right)q}{r}"}
RATES[(METRIC, "fluid_constant")]["Z"] = {"r": "\\dfrac{2\\left(\\left(" + FLUID + "\\right)Z - 1\\right)}"
                                               "{\\left(1 + v^2\\right)r}"}
RATES[(METRIC, "averaged_pressure")]["Z"] = {"r": "\\dfrac{1 + 3w - \\left(" + AVERAGE + "\\right)Z}"
                                                  "{\\left(1 + 3w + v^2\\right)r}"}
RATES[(METRIC, "conformal")] = {"Omega": {"\\rho": "\\dfrac{v^2\\,\\Omega}{\\left(1 - v^2\\right)\\rho}"}}

# The Ricci scalar and the Kretschmann scalar of the charts whose printed sums run long, the second over the
# four curvatures of a static sphere, K = 4 R_tr^2 + 8 R_t theta^2 + 8 R_r theta^2 + 4 R_theta phi^2.
RICCI_SCALAR = {
    "any_halo": "\\dfrac{2\\left(\\left(2 + v^2\\right)r\\,\\partial_r m - v^2\\left(1 + v^2\\right)r + v^2\\left(1 + 2v^2\\right)m\\right)}{r^3}",
    "fluid_constant": "\\dfrac{2\\left(3 + 2v^2 - \\left(3 + v^2\\right)\\left(1 + 2v^2\\right)Z\\right)}{r^2\\left(1 + v^2\\right)}",
    "conformal": "\\dfrac{2\\left(k^2\\left(1 - v^2\\right)^2 - 1 - v^2 - v^4\\right)}{k^2\\,\\Omega^2\\,\\rho^2\\left(1 - v^2\\right)^2}",
    "averaged_pressure": "\\dfrac{v^2\\left(1 - 3w\\right)\\left(1 + \\left(1 + 2v^2\\right)Z\\right)}{r^2\\left(1 + 3w + v^2\\right)}",
}
KRETSCHMANN = {
    "any_halo": ("\\dfrac{4v^4\\left(r\\,\\partial_r m + \\left(1 - v^2\\right)r - \\left(3 - 2v^2\\right)m\\right)^2 + 8v^4\\left(r - 2m\\right)^2"
                 " + 8\\left(r\\,\\partial_r m - m\\right)^2 + 16m^2}{r^6}"),
    "scalar_constant": ("\\dfrac{4v^4\\left(1 - v^2 + 2q\\right)^2 + 8v^4\\left(1 + q\\right)^2 + 8\\left(1 + v^2\\right)^2q^2"
                        " + 4\\left(v^4 + q\\right)^2}{r^4\\left(1 - v^4\\right)^2}"),
    "fluid_constant": ("\\dfrac{4v^4\\left(1 - 2v^2Z\\right)^2 + 8\\left(\\left(" + FLUID + "\\right)Z - 1\\right)^2}{r^4\\left(1 + v^2\\right)^2}"
                       " + \\dfrac{8v^4Z^2 + 4\\left(1 - Z\\right)^2}{r^4}"),
    "conformal": ("\\dfrac{4\\left(\\left(k^2\\left(1 - v^2\\right)^2 - 1\\right)^2 + v^4\\left(3 - 2v^2 + v^4\\right)\\right)}"
                  "{k^4\\,\\Omega^4\\,\\rho^4\\left(1 - v^2\\right)^4}"),
    "averaged_pressure": ("\\dfrac{v^4\\left(\\left(3 + 9w + 2v^2 - 6wv^2\\right)Z - 1 - 3w\\right)^2 + 2\\left(1 + 3w - \\left("
                          + AVERAGE + "\\right)Z\\right)^2}{r^4\\left(1 + 3w + v^2\\right)^2} + \\dfrac{8v^4Z^2 + 4\\left(1 - Z\\right)^2}{r^4}"),
}
SPHERE = "\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"
LINES = {
    "any_halo": "ds^2 = -N^2{c2}dt^2 + \\dfrac{dr^2}{1 - \\dfrac{2m}{r}} + r^2" + SPHERE,
    "scalar_field": "ds^2 = -N^2{c2}dt^2 + \\left(1 - v^4\\right)dr^2 + r^2" + SPHERE,
    "proper_distance": "ds^2 = -N^2{c2}dt^2 + d\\ell^2 + \\dfrac{\\ell^2}{1 - v^4}" + SPHERE,
    "scalar_constant": "ds^2 = -N^2{c2}dt^2 + \\dfrac{1 - v^4}{1 + q}\\,dr^2 + r^2" + SPHERE,
    "perfect_fluid": "ds^2 = -N^2{c2}dt^2 + \\left(" + FLUID + "\\right)dr^2 + r^2" + SPHERE,
    "fluid_constant": "ds^2 = -N^2{c2}dt^2 + \\dfrac{dr^2}{Z} + r^2" + SPHERE,
    "conformal": "ds^2 = \\Omega^2\\left(-{c2}dt^2 + k^2d\\rho^2 + \\rho^2" + SPHERE + "\\right)",
    "conformally_flat": "ds^2 = -N^2{c2}dt^2 + \\left(1 - v^2\\right)^2dr^2 + r^2" + SPHERE,
    "averaged_pressure": "ds^2 = -N^2{c2}dt^2 + \\dfrac{dr^2}{Z} + r^2" + SPHERE,
    "newtonian": "ds^2 = -\\left(1 - 2v^2\\right)N^2{c2}dt^2 + \\dfrac{dr^2}{1 - 2v^2} + r^2" + SPHERE,
}
TIME = "t \\in (-\\infty, \\infty)"
ANGLES = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]
SPEED = "0 < v < 1"
CENTRE = " = 0 \\;\\text{(the singular centre)}"


def _domains(system, *more, radius=None):
    x = RADIUS[system]
    return [TIME, radius or x + " \\in (0, \\infty)"] + ANGLES + list(more) + [SPEED]


DOMAINS = {system: _domains(system, RADIUS[system] + CENTRE) for system in CHARTS}
DOMAINS["any_halo"] = _domains("any_halo", "2m < r")
DOMAINS["scalar_constant"] = _domains("scalar_constant", "q > -1")
DOMAINS["fluid_constant"] = _domains("fluid_constant", "Z > 0", "r" + CENTRE)
DOMAINS["averaged_pressure"] = _domains("averaged_pressure", "Z > 0", "w > -\\dfrac{1}{3}")
DOMAINS["newtonian"] = [TIME, "r \\in (0, r_b]"] + ANGLES + [
    "r" + CENTRE, "r = r_b \\;\\text{(the edge, with Schwarzschild's metric outside)}", "0 < v^2 < \\dfrac{1}{2}"]
_DIMS = {"t": "T", "r": "L", "\\ell": "L", "\\rho": "L", "\\theta": "1", "\\phi": "1", "v": "1", "w": "1", "C": "1", "k": "1", "L": "L",
         "r_0": "L", "\\ell_0": "L", "\\rho_0": "L", "r_c": "L", "r_b": "L", "m": "L", "N": "1", "q": "1", "Z": "1",
         "\\Omega": "1"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
DIGITS = 40
TOLERANCE = sp.Float("1e-28")
_PRINT = {}


def register(module):
    _PRINT["module"] = module
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def line(system, published=True):
    return LINES[system].replace("{c2}", "c^2" if published else "")


def held_reader(system):
    """The chart's reader with its names held and their slopes declared, as verify_metrics reads it."""
    import verify_metrics as vm
    return vm.Reader(COORDS[system], PARAMETERS[system], (), held=HELD[(METRIC, system)],
                     rates=RATES[(METRIC, system)])


def pretty(factored):
    """`factored` with a numerical factor set beside the factored value, so that sympy does not take
    the number through the one sum of a numerator."""
    def out(value):
        number, rest = sp.factor(value).as_coeff_Mul()
        return number * factored(rest)
    return out


def chart_spec(system):
    """One of the ten charts, its values printed in its names."""
    import verify_metrics as vm

    module = _PRINT["module"]
    held = held_reader(system)
    P = held.parameters
    v, x = P["v"], held.symbol[RADIUS[system]]
    named, merges = [], [(1 - v, 1 + v, 1 - v ** 2), (1 - v ** 2, 1 + v ** 2, 1 - v ** 4)]
    rising = [v]
    if system == "averaged_pressure":
        w = P["w"]
        named = [(sp.Symbol("_average"), 1 + 3 * w + 2 * v ** 2 + 2 * v ** 4, AVERAGE),
                 (sp.Symbol("_rate"), 1 + 3 * w + v ** 2, "1 + 3w + v^2"), (sp.Symbol("_light"), 1 - 3 * w, "1 - 3w")]
    elif system in ("perfect_fluid", "fluid_constant"):
        named = [(sp.Symbol("_fluid"), 1 + 2 * v ** 2 - v ** 4, FLUID)]
    elif system == "scalar_constant":
        named = [(sp.Symbol("_outside"), 1 + P["q"], "1 + q")]
    elif system == "conformal":
        k = P["k"]
        whole = k ** 2 * (1 - v ** 2) ** 2 - 1
        named = [(sp.Symbol("_whole"), whole, "k^2\\left(1 - v^2\\right)^2 - 1")]
        merges += [(k - 1, k + 1, k ** 2 - 1), (k - 1 - k * v ** 2, k + 1 - k * v ** 2, sp.expand(whole))]
    elif system == "conformally_flat":
        merges.append((2 - v, 2 + v, 4 - v ** 2))
    lead = [P[name] for name in ("w", "k", "N", "Omega") if name in P] + [x] + [P[name] for name in ("q", "Z") if name in P]
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS[system], "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": line(system)},
            "chart_line_element": line(system, False),
            "printer": {"lead": lead, "rising": rising, "flip": False,
                        "named": {placeholder: text for placeholder, _, text in named}},
            "pretty": pretty(module.named_factors(named, merges)),
            "reduce": lambda value: vm.norm(held.by_rates(value)),
            "check": lambda chart: chart_check(chart, system)}
    for field, texts in (("ricci_scalar", RICCI_SCALAR), ("kretschmann", KRETSCHMANN)):
        if system in texts:
            spec[field] = texts[system]
    return spec


# -- the checks ------------------------------------------------------------------------------------

def _zero(value, what, within=TOLERANCE):
    if abs(complex(value)) > within:
        raise AssertionError(f"{METRIC}: {what} fails, by {value}")


R = sp.Rational
RADII = (R(2, 7), R(4, 5), R(13, 10), R(31, 9))
SPEEDS = (R(1, 3), R(1, 2), R(5, 7))


class Written:
    """A chart's values at a point in forty digits, its held names written out."""

    def __init__(self, chart, system):
        self.chart, self.system = chart, system
        self.reader = held_reader(system)
        self.P, self.x = self.reader.parameters, chart.symbols[1]

    def expression(self, value):
        value = self.reader.by_rates(sp.sympify(value))
        return value.subs(self.reader.held).subs(self.reader.held).doit()

    def at(self, value, point):
        return sp.N(self.expression(value).subs(point), DIGITS)

    def metric(self):
        return [self.expression(self.chart.geo.g[i, i]) for i in range(4)]

    def mixed(self, tensor, point):
        """The diagonal of a tensor with its first index raised, at a point."""
        import verify_metrics as vm
        return [self.at(vm._at(tensor, (i, i)) * self.chart.geo.ginv[i, i], point) for i in range(4)]


def diagonal(w, what):
    """No component of Einstein's tensor off the diagonal."""
    import verify_metrics as vm
    G = w.chart.geo.einstein_ll()
    for a in range(4):
        for b in range(4):
            if a != b and vm.norm(sp.sympify(vm._at(G, (a, b)))) != 0:
                raise AssertionError(f"{METRIC}/{what}: a stress off the diagonal, slot {a}{b}")


def orbits(w, point, want, what):
    """The square of the speed a static observer measures for the circular orbit on the equator,
    g_phi phi Omega^2/(-g_tt) with Omega^2 = -Gamma^r_tt/Gamma^r_phi phi."""
    Gamma = w.chart.geo.christoffel_ull()
    omega2 = -w.at(Gamma[1][0][0], point) / w.at(Gamma[1][3][3], point)
    speed2 = w.at(w.chart.geo.g[3, 3], point) * omega2 / -w.at(w.chart.geo.g[0, 0], point)
    _zero(speed2 - sp.N(want, DIGITS), f"{what}: the speed of the circular orbit at {point}")


def stress(w, point, want, what):
    """G^t_t, G^r_r and the two angular slots at a point against [-rho, P_r, P_theta], 8 pi G and c written 1."""
    G = w.mixed(w.chart.geo.einstein_ll(), point)
    for value, target in zip(G, (want[0], want[1], want[2], want[2])):
        _zero(value - sp.N(target, DIGITS), f"{what}: the stress at {point}")


def constant_stress(a, v, r):
    """[-rho, P_r, P_theta] of the halo whose g_rr is the constant a, 8 pi G = c = 1."""
    return [-(a - 1) / (a * r ** 2), (1 + 2 * v ** 2 - a) / (a * r ** 2), v ** 4 / (a * r ** 2)]


def scalar_equations(w, point, slope2, potential, potential_slope, what):
    """R_ab = d_a Phi d_b Phi + g_ab V with kappa_0 = 1 and the square of the slope of Phi in the areal radius,
    and the wave equation times the slope, (1/2)(S)' ... = V'. `slope2`, `potential` and `potential_slope` are
    expressions in the radius."""
    x = w.x
    Ricci = w.chart.geo.ricci_ll()
    import verify_metrics as vm
    g = w.metric()
    for i in range(4):
        rhs = (slope2 if i == 1 else 0) + g[i] * potential
        _zero(w.at(vm._at(Ricci, (i, i)), point) - sp.N(sp.sympify(rhs).subs(point), DIGITS),
              f"{what}: R_ab = d_a Phi d_b Phi + g_ab V in slot {i}")
    # box Phi = V_Phi, times Phi': (F Phi')'Phi'/root = V' with F = root/g_rr.
    root = sp.sqrt(-g[0] * g[1] * g[2] * g[3])
    F = root / g[1]
    wave = (sp.diff(F, x) * slope2 + F * sp.diff(slope2, x) / 2) / root - potential_slope
    _zero(sp.N(wave.subs(point), DIGITS), f"{what}: the wave equation of the scalar")


def values_of(written, /, **chosen):
    """A point: the chart's parameters by name, theta on the equator."""
    out = {written.P[name]: value for name, value in chosen.items()}
    out[written.chart.symbols[2]] = sp.pi / 2
    return out


def chart_check(chart, system):
    w = Written(chart, system)
    diagonal(w, system)
    CHECKS[system](w)


def _any_halo(w):
    import verify_metrics as vm
    r, v, m = w.x, w.P["v"], w.P["m"]
    G = w.chart.geo.einstein_ll()
    slope = sp.Derivative(m, r)
    want = [-2 * slope / r ** 2, 2 * (r * v ** 2 - (1 + 2 * v ** 2) * m) / r ** 3]
    for i, target in enumerate(want):
        value = vm._at(G, (i, i)) * w.chart.geo.ginv[i, i]
        if vm.norm(w.reader.by_rates(value) - target) != 0:
            raise AssertionError(f"{METRIC}/any_halo: the stress in slot {i}")
    for speed in SPEEDS:
        for radius in RADII:
            at = values_of(w, v=speed, r_0=R(6, 5))
            for mass in (r / 7, r ** 3 / 40):
                Gamma = w.chart.geo.christoffel_ull()
                first = w.expression(Gamma[1][0][0]).subs(m, mass).doit().subs(at).subs(r, radius)
                second = w.expression(Gamma[1][3][3]).subs(m, mass).doit().subs(at).subs(r, radius)
                ratio = w.expression(w.chart.geo.g[3, 3] / -w.chart.geo.g[0, 0]).subs(at).subs(r, radius)
                _zero(sp.N(-first / second * ratio - speed ** 2, DIGITS), "any_halo: the speed of the circular orbits")


def _constant(a_of_v, what, scalar=False, extra=None):
    """A halo whose g_rr is the constant a(v) in the areal radius."""
    def check(w):
        r = w.x
        for speed in SPEEDS:
            chosen = {"v": speed, **({"r_0": R(6, 5)} if "r_0" in w.P else {}), **({"r_b": R(9, 2)} if "r_b" in w.P else {})}
            if what == "newtonian" and speed ** 2 >= R(1, 2):
                continue
            base = values_of(w, **chosen)
            a = a_of_v(speed)
            for radius in RADII:
                at = {**base, r: radius}
                _zero(w.at(w.chart.geo.g[1, 1], at) - sp.N(a, DIGITS), f"{what}: g_rr")
                _zero(w.at(w.chart.geo.g[0, 0], at) / w.at(w.chart.geo.g[0, 0], {**base, r: 1})
                      - sp.N(sp.sympify(radius) ** (2 * speed ** 2), DIGITS), f"{what}: the power of r in g_tt")
                orbits(w, at, speed ** 2, what)
                stress(w, at, constant_stress(a, speed, radius), what)
                _zero(w.at(w.chart.geo.ricci_scalar(), at) - sp.N(2 * (a - 1 - speed ** 2 - speed ** 4) / (a * radius ** 2), DIGITS),
                      f"{what}: the Ricci scalar")
                _zero(w.at(w.chart.geo.kretschmann(), at)
                      - sp.N(4 * (a ** 2 - 2 * a + speed ** 8 - 2 * speed ** 6 + 3 * speed ** 4 + 1) / (a ** 2 * radius ** 4), DIGITS),
                      f"{what}: the Kretschmann scalar")
                if scalar:
                    k = speed ** 2
                    scalar_equations(w, at, 2 * k / r ** 2, -k / ((1 - k) * r ** 2), 2 * k / ((1 - k) * r ** 3), what)
                if extra:
                    extra(w, at, speed, radius)
    return check


def _proper_distance(w):
    x = w.x
    for speed in SPEEDS:
        base = values_of(w, v=speed, ell_0=R(6, 5))
        s = sp.sqrt(1 - speed ** 4)
        for radius in RADII:
            at = {**base, x: radius}
            orbits(w, at, speed ** 2, "proper_distance")
            areal = radius / s
            stress(w, at, constant_stress(1 - speed ** 4, speed, areal), "proper_distance")
            # The scalar halo pulled back by r = ell/sqrt(1 - v^4), with r_0 = ell_0/sqrt(1 - v^4).
            for i, want in enumerate((-(radius / R(6, 5)) ** (2 * speed ** 2), 1, areal ** 2, areal ** 2)):
                _zero(w.at(w.chart.geo.g[i, i], at) - sp.N(want, DIGITS), f"proper_distance: slot {i}")
            # Their (18): the area of the sphere at ell is 4 pi ell^2/(1 - v^4).
            _zero(w.at(w.chart.geo.g[2, 2], at) * (1 - speed ** 4) - radius ** 2, "proper_distance: the area")


def _scalar_constant(w):
    r = w.x
    for speed in SPEEDS:
        k = speed ** 2
        l = 2 * k
        for constant in (R(2, 5), R(1, 30), R(-1, 60)):
            base = values_of(w, v=speed, r_0=R(6, 5), C=constant)
            theirs = constant * R(6, 5) ** (2 + 2 * k)
            for radius in RADII[1:]:
                at = {**base, r: radius}
                A = (4 - l ** 2) / (4 + theirs * (4 - l ** 2) * r ** (-(l + 2)))
                _zero(w.at(w.chart.geo.g[1, 1], at) - sp.N(A.subs(r, radius), DIGITS), "matos2000spherical: A(r)")
                orbits(w, at, k, "scalar_constant")
                Z = 1 / A
                slope2 = 2 * k / r ** 2 - sp.diff(Z, r) / (r * Z)
                q = (1 - k ** 2) * theirs * r ** (-(2 + l))
                _zero(sp.N((slope2 - 2 * (k + (1 + 2 * k) * q) / (r ** 2 * (1 + q))).subs(r, radius), DIGITS),
                      "scalar_constant: the slope of the field")
                scalar_equations(w, at, slope2, -k / ((1 - k) * r ** 2), 2 * k / ((1 - k) * r ** 3), "scalar_constant")
                rho = (theirs * (4 + 4 * l - l ** 2 - l ** 3) - l ** 2 * radius ** (2 + l)) / ((4 - l ** 2) * radius ** (4 + l))
                _zero(w.mixed(w.chart.geo.einstein_ll(), at)[0] + sp.N(rho, DIGITS), "nandi2009remarks: the density")


def _isotropic(w, at, speed, radius):
    G = w.mixed(w.chart.geo.einstein_ll(), at)
    _zero(G[1] - G[2], "perfect_fluid: one pressure")
    _zero(G[1] + sp.N(speed ** 2 / (2 - speed ** 2), DIGITS) * G[0], "perfect_fluid: the pressure over the density")


def _fluid_constant(w):
    r = w.x
    for speed in SPEEDS:
        k = speed ** 2
        base = values_of(w, v=speed, r_0=R(6, 5), L=R(9, 2))
        b, a = 2 * (1 + 2 * k - k ** 2), 1 + k
        for radius in (R(2, 7), R(4, 5), R(13, 10), R(9, 4)):
            at = {**base, r: radius}
            A0 = b / 2 * R(9, 2) ** (-b / a)
            A = b / (2 * (1 - A0 * sp.sympify(radius) ** (b / a)))
            _zero(w.at(w.chart.geo.g[1, 1], at) - sp.N(A, DIGITS), "matos2002geometric (55)")
            d = ((2 + a) * A - a - b) / (a * radius ** 2 * A)
            p = (1 + 2 * k - A) / (radius ** 2 * A)
            orbits(w, at, k, "fluid_constant")
            stress(w, at, [-d, p, p], "matos2002geometric (56), (57)")


def _conformal(w):
    x = w.x
    for speed in SPEEDS:
        k = speed ** 2
        n = -k / (1 - k)
        for K in (sp.sqrt(1 + 2 * n * (n - 2)), sp.Integer(1), R(7, 5)):
            base = values_of(w, v=speed, k=K, rho_0=R(6, 5))
            for radius in RADII:
                at = {**base, x: radius}
                U = (sp.sympify(radius) / R(6, 5)) ** (-n)
                for i, want in enumerate((-U ** 2, K ** 2 * U ** 2, radius ** 2 * U ** 2, radius ** 2 * U ** 2)):
                    _zero(w.at(w.chart.geo.g[i, i], at) - sp.N(want, DIGITS), f"dadhich1997isothermal (3), (4), slot {i}")
                orbits(w, at, k, "conformal")
                areal = radius * U
                stress(w, at, constant_stress(K ** 2 * (1 - k) ** 2, speed, areal), "conformal")
                if K == 1:
                    import verify_metrics as vm
                    for index in vm._indices(4, 4):
                        value = vm._at(w.chart.geo.weyl_llll(), index)
                        if sp.sympify(value) != 0:
                            _zero(w.at(value, at), "roberts2004galactic: the Weyl tensor at K = 1")
            # 1 + 2n(n - 2) is the fluid's g_rr over (1 - v^2)^2, his (5).
            _zero(sp.N((1 + 2 * n * (n - 2)) * (1 - k) ** 2 - (1 + 2 * k - k ** 2), DIGITS), "dadhich1997isothermal (5)")


def _weyl_zero(w, at, speed, radius):
    import verify_metrics as vm
    if any(sp.sympify(value) != 0 for value in sp.flatten(w.chart.geo.weyl_llll())):
        raise AssertionError(f"{METRIC}/conformally_flat: the Weyl tensor does not vanish")


def _averaged(w):
    r = w.x
    for speed in SPEEDS:
        k = speed ** 2
        for average in (R(0), R(1, 3), k / 3, R(-1, 5)):
            top, bottom, rate = 1 + 3 * average, 1 + 3 * average + 2 * k * (1 + k), 1 + 3 * average + k
            for core in (R(1, 50), R(1, 9)):
                base = values_of(w, v=speed, w=average, r_0=R(6, 5), r_c=core)
                for radius in RADII:
                    at = {**base, r: radius}
                    s = bottom / rate
                    Z = top / bottom - core ** s * sp.sympify(radius) ** (-s)
                    _zero(w.at(w.chart.geo.ginv[1, 1], at) - sp.N(Z, DIGITS), "sengupta2026exact (8)")
                    orbits(w, at, k, "averaged_pressure")
                    G = w.mixed(w.chart.geo.einstein_ll(), at)
                    _zero(G[1] + 2 * G[2] + sp.N(3 * average, DIGITS) * G[0], "sengupta2026exact (6)")


def _joined(w, at, speed, radius):
    """g_tt and g_rr at the edge are Schwarzschild's of r_s = 2v^2 r_b."""
    edge = {**at, w.x: at[w.P["r_b"]]}
    f = 1 - 2 * speed ** 2
    _zero(w.at(w.chart.geo.g[0, 0], edge) + sp.N(f, DIGITS), "newtonian: g_tt at the edge")
    _zero(w.at(w.chart.geo.g[1, 1], edge) - sp.N(1 / f, DIGITS), "newtonian: g_rr at the edge")


CHECKS = {"any_halo": _any_halo, "scalar_field": _constant(lambda v: 1 - v ** 4, "scalar_field", scalar=True),
          "proper_distance": _proper_distance, "scalar_constant": _scalar_constant,
          "perfect_fluid": _constant(lambda v: 1 + 2 * v ** 2 - v ** 4, "perfect_fluid", extra=_isotropic),
          "fluid_constant": _fluid_constant, "conformal": _conformal,
          "conformally_flat": _constant(lambda v: (1 - v ** 2) ** 2, "conformally_flat", extra=_weyl_zero),
          "averaged_pressure": _averaged,
          "newtonian": _constant(lambda v: 1 / (1 - 2 * v ** 2), "newtonian", extra=_joined)}
