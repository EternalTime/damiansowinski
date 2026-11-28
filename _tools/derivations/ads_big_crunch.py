"""The big crunch in anti-de Sitter space in closed form: gravity and one scalar field Phi with the
potential V = -(3/kappa^2 L^2) cosh(sqrt(2/3) kappa Phi), kappa^2 = 8 pi G/c^4, in seven charts of one
solution with one parameter z_0 > 0, and h = tanh(kappa Phi/sqrt 6):

    global          Kumar and Vaganov, J. High Energy Phys. 02 (2016) 026, arXiv:1510.03281, (4.23), with
                    their tau written ct/L and their g_0 = e^{-z_0};
    outside         Kumar and Vaganov, J. High Energy Phys. 02 (2016) 065, arXiv:1512.07184, (4.1) to (4.3),
                    outside the light cone, with their time of the de Sitter slices written tau;
    open            the first paper's (2.13) with the instanton's factor, their sigma-hat written eta;
    open_conformal  the second paper's (4.4) and (4.5), inside the light cone;
    null            the first paper's (4.20) and (4.21), with the 2-sphere of (4.8);
    half_space      de Haro, Papadimitriou, and Petkou, Phys. Rev. Lett. 98, 231601 (2007),
                    hep-th/0611315, (2) and (11), continued to real time;
    instanton       the first paper's (4.3) in the second paper's z, Riemannian.

The metric is (1 - h^2) times anti-de Sitter space of radius L in every one of them, and in z or w it is
the difference of two such factors, A^2 - B^2 with A = coth z and B = coth(z + z_0), or B^2 - A^2 with
A = tanh w and B = tanh(w + z_0). Those three charts hold A and B, whose slopes are 1 - A^2 and 1 - B^2;
the other four name h and print every value in it.

Each chart is checked at points, in forty digits: the Einstein equations
R_ab = kappa^2 d_a Phi d_b Phi + kappa^2 V g_ab and the wave equation box Phi = V'(Phi), a control with
Hertog and Horowitz's potential, which has to fail, and, for every chart after the first, the first
pulled back, or its continuation for the instanton. ads_big_crunch.md beside this file records each
chart's source and every drawing decision.
"""
import sympy as sp

METRIC = "ads_big_crunch"
CHARTS = ("global", "outside", "open", "open_conformal", "null", "half_space", "instanton")
NAMES = {"global": "Global", "outside": "Outside the Light Cone", "open": "Open Universe",
         "open_conformal": "Open Universe, Conformal Time", "null": "Null", "half_space": "Half Space",
         "instanton": "Instanton"}
ANGLES = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]
S2 = "\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"
REALS = " \\in (-\\infty, \\infty)"
COORDS = {"global": ["t", "\\psi", "\\theta", "\\phi"], "outside": ["\\tau", "z", "\\theta", "\\phi"],
          "open": ["\\eta", "\\chi", "\\theta", "\\phi"], "open_conformal": ["w", "\\chi", "\\theta", "\\phi"],
          "null": ["U", "V", "\\theta", "\\phi"], "half_space": ["t", "x", "y", "\\zeta"],
          "instanton": ["z", "\\psi", "\\theta", "\\phi"]}
A_B = {"outside": ["A = \\coth z", "B = \\coth\\left(z + z_0\\right)"],
       "open_conformal": ["A = \\tanh w", "B = \\tanh\\left(w + z_0\\right)"],
       "instanton": ["A = \\coth z", "B = \\coth\\left(z + z_0\\right)"]}
H_DEF = {"global": "h = \\dfrac{\\cos\\psi}{\\cosh z_0\\cos\\psi + \\sinh z_0\\cos(%st/L)}",
         "open": "h = \\dfrac{1}{\\cosh z_0 + \\sinh z_0\\cos\\eta}",
         "null": "h = \\dfrac{g_0\\left(1 + UV\\right)}{1 + g_0^2UV}",
         "half_space": ("h = \\dfrac{2b\\zeta}{\\left(\\zeta + a\\right)^2 - b^2 + x^2 + y^2"
                        " - %st^2}")}
PARAMETERS = {"global": ["z_0", "L"], "outside": ["z_0", "L"], "open": ["z_0", "L"], "open_conformal": ["z_0", "L"],
              "null": ["g_0", "L"], "half_space": ["a", "b", "L"], "instanton": ["z_0", "L"]}
POSITIVE = "z_0 \\in (0, \\infty)"
DOMAINS = {
    "global": ["ct/L \\in (-\\pi, \\pi)", "\\psi \\in [0, \\pi/2)"] + ANGLES
    + [POSITIVE, "\\cos(ct/L) > -\\tanh(z_0/2)\\cos\\psi", "\\psi = \\pi/2 \\;\\text{(the boundary)}",
       "c|t| = L\\psi \\;\\text{(the light cone)}",
       "\\cos(ct/L) = -\\tanh(z_0/2)\\cos\\psi \\;\\text{(the crunch for } t > 0 \\text{, the big bang for } t < 0\\text{)}"],
    "outside": ["\\tau" + REALS, "z \\in (0, \\infty)"] + ANGLES
    + [POSITIVE, "z = 0 \\;\\text{(the boundary)}", "z \\to \\infty \\;\\text{(the light cone)}"],
    "open": ["\\eta \\in (0, \\arccos(-\\tanh(z_0/2)))", "\\chi \\in [0, \\infty)"] + ANGLES
    + [POSITIVE, "\\eta = 0 \\;\\text{(the light cone)}", "\\eta = \\arccos(-\\tanh(z_0/2)) \\;\\text{(the crunch)}"],
    "open_conformal": ["w \\in (-z_0/2, \\infty)", "\\chi \\in [0, \\infty)"] + ANGLES
    + [POSITIVE, "w \\to \\infty \\;\\text{(the light cone)}", "w = -z_0/2 \\;\\text{(the crunch)}"],
    "null": ["UV \\in (-1, 1/g_0)", "V \\ge U"] + ANGLES
    + ["g_0 \\in (0, 1)", "UV = -1 \\;\\text{(the boundary)}", "UV = 0 \\;\\text{(the light cone)}",
       "UV = 1/g_0 \\;\\text{(the crunch for } V > 0 \\text{, the big bang for } V < 0\\text{)}"],
    "half_space": ["t" + REALS, "x" + REALS, "y" + REALS, "\\zeta \\in (0, \\infty)", "a > b > 0",
                   "c^2t^2 < (\\zeta + a - b)^2 + x^2 + y^2 + 2b(a - b)", "\\zeta = 0 \\;\\text{(the boundary)}",
                   "c^2t^2 = (\\zeta + a - b)^2 + x^2 + y^2 + 2b(a - b) \\;\\text{(the crunch for } t > 0"
                   " \\text{, the big bang for } t < 0\\text{)}"],
    "instanton": ["z \\in (0, \\infty)", "\\psi \\in [0, \\pi]"] + ANGLES
    + [POSITIVE, "z = 0 \\;\\text{(the boundary)}", "z \\to \\infty \\;\\text{(the centre)}"],
}
_DIMS = {"t": "T", "L": "L", "x": "L", "y": "L", "\\zeta": "L", "a": "L", "b": "L"}


def parameters(system, c="c"):
    """The parameters of a chart as its page declares them, or with c = "" in the chart x^0 = ct."""
    names = list(PARAMETERS[system])
    if system in A_B:
        return names + A_B[system]
    c2 = {"global": c, "half_space": c + "^2" if c else ""}.get(system)
    return names + [H_DEF[system] % c2 if c2 is not None else H_DEF[system]]


DIMENSIONS = {(METRIC, s): {name.split(" = ")[0]: _DIMS.get(name.split(" = ")[0], "1")
                            for name in COORDS[s] + parameters(s)} for s in CHARTS}
# A and B are held with their slopes, which are in themselves alone. The name h is held with none, since
# the curvature keeps its form only through the relation of h with the coordinates: the tensors are built
# with h and its derivatives standing, and each comparison writes them out. The global chart's h is held
# only as it prints: metric_tags.py takes a held name at a point, where this one holds the sine and cosine
# of a multiple of its time beside the hyperbolic functions of z_0 and was stopped unfinished, and with h
# written out the same facts took 214 seconds on 2026-11-28, with --chart-seconds 560.
PRINTED_HELD = {(METRIC, s): ("A", "B") if s in A_B else ("h",) for s in CHARTS}
HELD = {key: names for key, names in PRINTED_HELD.items() if key != (METRIC, "global")}
RATES = {(METRIC, s): {"A": {COORDS[s][0 if s != "outside" else 1]: "1 - A^2"},
                       "B": {COORDS[s][0 if s != "outside" else 1]: "1 - B^2"}} for s in A_B}


# Comparing the half space's Kretschmann scalar, a rational function of t, x, y, zeta, a, and b once h is written
# out, with the one computed takes about two minutes.
BUDGETS = {(METRIC, "half_space"): 600}


def line(system, c2=""):
    """The line element, with c2 standing before dt^2."""
    if system == "global":
        return ("ds^2 = \\dfrac{1 - h^2}{\\cos^2\\psi}\\left(-" + c2 + "dt^2 + L^2\\left(d\\psi^2 + \\sin^2\\psi"
                + S2 + "\\right)\\right)")
    if system == "outside":
        return ("ds^2 = L^2\\left(A^2 - B^2\\right)\\left(-d\\tau^2 + dz^2 + \\cosh^2\\tau" + S2 + "\\right)")
    if system == "open":
        return ("ds^2 = L^2\\left(1 - h^2\\right)\\left(-d\\eta^2 + \\sin^2\\eta\\left(d\\chi^2 + \\sinh^2\\chi" + S2
                + "\\right)\\right)")
    if system == "open_conformal":
        return ("ds^2 = L^2\\left(B^2 - A^2\\right)\\left(-dw^2 + d\\chi^2 + \\sinh^2\\chi" + S2 + "\\right)")
    if system == "null":
        return ("ds^2 = \\dfrac{L^2\\left(1 - h^2\\right)}{\\left(1 + UV\\right)^2}\\left(-4\\,dU\\,dV"
                " + \\left(V - U\\right)^2" + S2 + "\\right)")
    if system == "half_space":
        return ("ds^2 = \\dfrac{L^2\\left(1 - h^2\\right)}{\\zeta^2}\\left(-" + c2 + "dt^2 + dx^2 + dy^2"
                " + d\\zeta^2\\right)")
    return ("ds^2 = L^2\\left(A^2 - B^2\\right)\\left(dz^2 + d\\psi^2 + \\sin^2\\psi" + S2 + "\\right)")


def reader(system, c="c"):
    import verify_metrics as vm
    key = (METRIC, system)
    return vm.Reader(COORDS[system], parameters(system, c), (), held=PRINTED_HELD[key], rates=RATES.get(key))


# -- the printed forms ------------------------------------------------------------------------------

h, p, q, C, S, m, D, G, g0, P = sp.symbols("_h _p _q _C _S _m _D _G _g _P", positive=True)


def _quotient(value, *relations):
    """The value as one quotient, its numerator and denominator taken modulo each relation in turn, given
    as (polynomial, generator), monic in the square of its generator."""
    n, d = sp.fraction(sp.together(value))
    for relation, s in relations:
        n, d = (sp.rem(sp.expand(e), relation, s) if e.has(s) else e for e in (n, d))
    return n / d


def _rational(value, relation, s):
    """The quotient modulo a relation monic in s^2, its denominator cleared of s by its conjugate."""
    n, d = sp.fraction(sp.together(_quotient(value, (relation, s))))
    n, d = sp.expand(n), sp.expand(d)
    d1 = sp.Poly(d, s).coeff_monomial(s) if d.has(s) else 0
    if d1 != 0:
        conjugate = sp.expand(d - 2 * d1 * s)
        n, d = (sp.rem(sp.expand(e * conjugate), relation, s) for e in (n, d))
    return sp.cancel(n / d)


def _in_hyperbolic(value, names):
    """The value with every exponential and hyperbolic function written in (cosh x, sinh x) = names[x]; an
    exponent may be a sum of whole multiples of several of them."""
    def split(e):
        out, rest = sp.Integer(1), sp.expand(e.args[0])
        for x, (cosh, sinh) in names.items():
            k = rest.coeff(x)
            if not k.is_Integer:
                return e
            out, rest = out * (cosh + sinh) ** k, sp.expand(rest - k * x)
        return out * sp.exp(rest)

    value = sp.sympify(value).replace(lambda e: isinstance(e, sp.exp), split)
    for x, (cosh, sinh) in names.items():
        value = value.xreplace({sp.cosh(x): cosh, sp.sinh(x): sinh, sp.tanh(x): sinh / cosh, sp.coth(x): cosh / sinh})
    return value


def _in_trigonometric(value, x, cosine, sine):
    """The value with every trigonometric function of x written in its cosine and its sine."""
    return value.xreplace({sp.cos(x): cosine, sp.sin(x): sine, sp.tan(x): sine / cosine, sp.cot(x): cosine / sine,
                           sp.sec(x): 1 / cosine, sp.csc(x): 1 / sine})


ONE_LESS = sp.Symbol("one_minus_h_squared")
ONE_UV = sp.Symbol("one_plus_UV")
GAP = sp.Symbol("V_minus_U")
FACTOR = sp.Symbol("conformal_factor")
PAIRS = ((h, 1, lambda k: (-1) ** k * ONE_LESS ** k), (C, 1, lambda k: S ** (2 * k)))


def whole(value):
    """A factored value with (h - 1)^k (h + 1)^k written as a power of 1 - h^2, which the line element has,
    and (cosh z_0 - 1)^k (cosh z_0 + 1)^k as a power of sinh z_0."""
    value = sp.factor(value)
    for x, one, as_one in PAIRS:
        powers = value.as_powers_dict()
        k = powers.get(x - one, 0)
        if k and powers.get(x + one, 0) == k:
            value = as_one(k) * sp.Mul(*[b ** e for b, e in powers.items() if b not in (x - one, x + one)])
    return value


class Forms:
    """The values of a chart that names h, as rational functions of h and a few generators of its own.

    `slopes` are the first derivatives of h in the chart's coordinates and h itself. `generators` writes a
    value in the generators, `normal` leaves no relation among them, so that a value that vanishes is
    exactly zero, and `spellings` are the forms the printed one, the shortest, is chosen from.
    """

    def __init__(self, system):
        self.probe = reader(system, "")
        self.h = self.probe.parameters["h"]
        self.x = [self.probe.symbol[name] for name in COORDS[system]]
        self.c = self.probe.c

    def written(self, value):
        """The value in the generators, with every derivative of h written by its slopes."""
        value = sp.sympify(value)
        while True:
            derivatives = value.atoms(sp.Derivative)
            if not derivatives:
                return self.generators(value.subs(self.h, h))
            out = {}
            for d in derivatives:
                (x, order), *rest = d.variable_count
                out[d] = sp.Derivative(self.slopes[x], (x, order - 1), *rest).doit()
            value = value.xreplace(out)

    def reduce(self, value):
        value = sp.sympify(value)
        if value.is_number:
            return value
        timed = value.has(self.c)
        return self.back(sp.factor(self.normal(self.written(value))), timed).subs(h, self.h)

    def pretty(self, value):
        value = sp.sympify(value)
        if value.is_number:
            return value
        out = min((whole(f) for f in self.spellings(self.normal(self.written(value)))),
                  key=lambda e: (sp.count_ops(e), str(e)))
        return self.back(out, True).subs(h, self.h)


def in_slopes(probe, angles, sign):
    """The `pretty` of a chart that holds A and B: each value in them and in the hyperbolic functions of its
    angles, as Godel's cylindrical chart is printed, with the conformal factor sign (A^2 - B^2) whole."""
    import chart_printer as cp
    A, B = probe.parameters["A"], probe.parameters["B"]
    a, b = sp.symbols("_A _B", positive=True)
    along = [cp.hyperbolic(x) for x in angles]

    def pretty(value):
        value = sp.sympify(value).subs({A: a, B: b})
        for x, one in zip(angles, along):
            value = one(value) if value.has(x) else value
        powers = sp.factor(value).as_powers_dict()
        k, n = powers.get(a - b, 0), powers.get(a + b, 0)
        if k * n > 0:
            k = min(k, n, key=abs)
            powers = {base: e - (k if base in (a - b, a + b) else 0) for base, e in powers.items()}
            value = sp.Mul(*[base ** e for base, e in powers.items()]) * sign ** k * FACTOR ** k
        else:
            value = sp.Mul(*[base ** e for base, e in powers.items()])
        return value.subs({a: A, b: B})
    return pretty


class Global(Forms):
    """sinh z_0 cos(ct/L) = cos(psi)(1/h - cosh z_0) and m = sinh z_0 sin(ct/L)."""

    def __init__(self):
        super().__init__("global")
        t, psi = self.x[:2]
        self.z0, self.L = self.probe.parameters["z_0"], self.probe.parameters["L"]
        self.psi, self.t = psi, t
        self.slopes = {t: sp.sinh(self.z0) * sp.sin(t / self.L) * self.h ** 2 / (self.L * sp.cos(psi)),
                       psi: -sp.sin(psi) / sp.cos(psi) * self.h * (1 - sp.cosh(self.z0) * self.h)}
        self.integral = m ** 2 - (C ** 2 - 1) + p ** 2 * (1 / h - C) ** 2

    def generators(self, value):
        value = _in_hyperbolic(value, {self.z0: (C, S)})
        value = _in_trigonometric(value, self.psi, p, q)
        for arg in (self.t / self.L, self.c * self.t / self.L):
            value = _in_trigonometric(value, arg, p * (1 / h - C) / S, m / S)
        return value

    def normal(self, value):
        value = _rational(value, S ** 2 - C ** 2 + 1, S) if value.has(S) else value
        value = _rational(value, sp.expand(q ** 2 + p ** 2 - 1), q) if value.has(q) else value
        return _quotient(value, (sp.expand(self.integral), m)) if value.has(m) else value

    def spellings(self, value):
        """The value with the sin^2(psi) that is the scale of the spheres taken out, and the rest with the
        squares of cos(psi) above its line as they are, in sin(psi), or in m by
        m^2 = sinh^2 z_0 - cos^2(psi)(1/h - cosh z_0)^2."""
        powers = sp.factor(value).as_powers_dict()
        k, scale = powers.get(p - 1, 0), sp.Integer(1)
        if k and powers.get(p + 1, 0) == k:
            powers = {base: e for base, e in powers.items() if base not in (p - 1, p + 1)}
            scale = (-1) ** k * q ** (2 * k)
        scale *= p ** powers.get(p, 0)
        n, d = sp.fraction(sp.Mul(*[base ** e for base, e in powers.items() if base != p]))
        n = sp.expand(n)
        return [scale * n / d, scale * sp.factor(n.subs(p ** 2, 1 - q ** 2)) / d,
                scale * sp.factor(n.subs(p ** 2, (C ** 2 - 1 - m ** 2) * h ** 2 / (1 - C * h) ** 2)) / d]

    def back(self, value, timed):
        arg = (self.c if timed else 1) * self.t / self.L
        return value.subs({p: sp.cos(self.psi), q: sp.sin(self.psi), C: sp.cosh(self.z0),
                           m: sp.sinh(self.z0) * sp.sin(arg)})


class Open(Forms):
    """sinh z_0 cos(eta) = 1/h - cosh z_0 and m = sinh z_0 sin(eta), m^2 = -(1 - 2h cosh z_0 + h^2)/h^2."""

    def __init__(self):
        super().__init__("open")
        self.eta, self.chi = self.x[:2]
        self.z0 = self.probe.parameters["z_0"]
        self.slopes = {self.eta: sp.sinh(self.z0) * sp.sin(self.eta) * self.h ** 2}
        self.integral = m ** 2 + (1 - 2 * h * C + h ** 2) / h ** 2

    def generators(self, value):
        value = _in_hyperbolic(value, {self.z0: (C, S), self.chi: (G, D)})
        return _in_trigonometric(value, self.eta, (1 / h - C) / S, q)

    def normal(self, value):
        value = _rational(value, sp.expand(G ** 2 - 1 - D ** 2), G) if value.has(G) else value
        value = value.subs(q, m / S)
        value = _rational(value, S ** 2 - C ** 2 + 1, S)
        return sp.factor(_rational(value, sp.expand(self.integral), m)) if value.has(m) else value

    def spellings(self, value):
        # The power of sin(eta) that is the scale of the slices stands apart, and the rest is a function
        # of eta through h and m = sinh z_0 sin(eta).
        out = []
        square = -(1 - 2 * h * C + h ** 2) / (h ** 2 * (C ** 2 - 1))
        relations = ((S ** 2 - C ** 2 + 1, S), (self.integral, m))
        odd = _quotient(value * S * m / (square * (C ** 2 - 1)), *relations)
        for k in range(-4, 5):
            y = sp.factor(odd * square ** (-(k - 1) / sp.Integer(2)) if k % 2 else value * square ** (-k / sp.Integer(2)))
            if not y.has(S):
                out.append(y * q ** k)
        return out

    def back(self, value, timed):
        value = value.replace(lambda e: e.is_Add and sp.expand(e - D ** 2 - 1) == 0, lambda e: G ** 2)
        return value.subs({q: sp.sin(self.eta), C: sp.cosh(self.z0), S: sp.sinh(self.z0),
                           m: sp.sinh(self.z0) * sp.sin(self.eta), D: sp.sinh(self.chi), G: sp.cosh(self.chi)})


class Null(Forms):
    """UV = (h - g_0)/(g_0(1 - g_0 h)) and P = 1 + UV = h(1 - g_0^2)/(g_0(1 - g_0 h))."""

    def __init__(self):
        super().__init__("null")
        self.U, self.V = self.x[:2]
        self.g = self.probe.parameters["g_0"]
        g = self.g
        self.slopes = {self.U: self.V * g * (1 - g * self.h) ** 2 / (1 - g ** 2),
                       self.V: self.U * g * (1 - g * self.h) ** 2 / (1 - g ** 2)}
        self.UV = (h - g) / (g * (1 - g * h))
        self.gap = self.V ** 2 * g * (1 - g * h) - (h - g)

    def generators(self, value):
        return value

    def normal(self, value):
        return sp.factor(sp.together(value).subs(self.U, self.UV / self.V))

    def spellings(self, value):
        """The value with its power of V - U taken out, then a power of 1 + UV, and the rest in h and one of
        U and V."""
        U, V, g = self.U, self.V, self.g
        k = value.as_powers_dict().get(self.gap, 0) or value.as_powers_dict().get(sp.expand(self.gap), 0)
        if not k:
            for base, e in value.as_powers_dict().items():
                if sp.expand(base - self.gap) == 0 or sp.expand(base + self.gap) == 0:
                    k = e
        rest = sp.factor(value / (self.gap / (g * (1 - g * h) * V)) ** k)
        out = []
        for j in range(-4, 5):
            y = sp.factor(rest * (h * (1 - g ** 2) / (g * (1 - g * h))) ** (-j))
            for z in (y, sp.factor(y.subs(V, self.UV / U))):
                out.append(P ** j * GAP ** k * z)
        return out

    def back(self, value, timed):
        return value.subs(P, ONE_UV)


class HalfSpace(Forms):
    """c^2t^2 = (zeta + a)^2 - b^2 + x^2 + y^2 - 2 b zeta/h."""

    def __init__(self):
        super().__init__("half_space")
        t, x, y, z = self.x
        a, b = self.probe.parameters["a"], self.probe.parameters["b"]
        H = self.h
        self.a, self.b = a, b
        self.slopes = {t: t * H ** 2 / (b * z), x: -x * H ** 2 / (b * z), y: -y * H ** 2 / (b * z),
                       z: H / z * (1 - H * (z + a) / b)}
        self.T = sp.Symbol("_T", positive=True)
        self.square = (z + a) ** 2 - b ** 2 + x ** 2 + y ** 2 - 2 * b * z / h

    def generators(self, value):
        return value.subs(self.c * self.x[0], self.T).subs(self.x[0], self.T / self.c if value.has(self.c) else self.T)

    def normal(self, value):
        return sp.factor(_quotient(value, (sp.expand(self.T ** 2 - self.square), self.T)))

    def spellings(self, value):
        """The value, and the value with the squares of x or of y above its line written in ct."""
        n, d = sp.fraction(value)
        n = sp.expand(n)
        out = [value]
        for s in self.x[1:3]:
            out.append(sp.factor(n.subs(s ** 2, sp.expand(s ** 2 + self.T ** 2 - self.square))) / d)
        return out

    def back(self, value, timed):
        return value.subs(self.T, (self.c if timed else 1) * self.x[0])


FORMS = {"global": Global, "open": Open, "null": Null, "half_space": HalfSpace}


# -- the charts -------------------------------------------------------------------------------------

def register(module):
    module.vm.HELD[(METRIC, "global")] = PRINTED_HELD[(METRIC, "global")]
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    """One chart: its line element with c, the same in x^0 = ct, the forms its values print in, and its check."""
    import verify_metrics as vm
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS[system], "domains": DOMAINS[system],
                       "parameters": parameters(system), "line_element": line(system, "c^2")},
            "chart_line_element": line(system)}
    if system in A_B:
        probe = reader(system)
        sign = -1 if system == "open_conformal" else 1
        spec["printer"] = {"lead": [probe.parameters["A"], probe.parameters["B"]], "flip": False,
                           "named": {FACTOR: "A^2 - B^2" if sign > 0 else "B^2 - A^2"}}
        spec["reduce"] = lambda value: vm.norm(probe.by_rates(value))
        spec["pretty"] = in_slopes(probe, {"outside": [probe.symbol.get("\\tau")],
                                           "open_conformal": [probe.symbol.get("\\chi")], "instanton": []}[system], sign)
    else:
        forms = FORMS[system]()
        P_ = forms.probe.parameters
        spec["printer"] = {"lead": [], "rising": [forms.h], "flip": False,
                           "factors": [P_[name] for name in ("L", "g_0", "a", "b") if name in P_],
                           "named": {ONE_LESS: "1 - h^2", ONE_UV: "1 + UV", GAP: "V - U"}}
        spec["reduce"] = forms.reduce
        spec["pretty"] = forms.pretty
    if system in ("global", "half_space"):
        spec["time"] = "t"
    if system == "global":
        spec["printer"]["arguments"] = {forms.c * forms.t / forms.L: "ct/L"}
    if system in SCALARS:
        spec["ricci_scalar"], spec["kretschmann"] = SCALARS[system]
    spec["rewrite"] = REWRITE
    spec["check"] = lambda chart: chart_check(chart, system)
    return spec


REWRITE = [("\\dfrac{\\sinh\\tau}{\\cosh\\tau}", "\\tanh\\tau"),
           ("\\dfrac{\\cosh\\chi}{\\sinh\\chi}", "\\coth\\chi")]


def scalars(e, over=""):
    """The Ricci and Kretschmann scalars of a chart that names h, with e the text of 1 - 2h cosh z_0 + h^2:
    R = 6u - 12v and K = 12((2u - v)^2 + (u + v)^2) with u = h^2 e/(1 - h^2)^3 and v = (1 + h^2)/(1 - h^2),
    each over L^2, the squares of the gradient of artanh h and cosh(2 artanh h)."""
    u = "\\dfrac{%sh^2" + e + "}{\\left(1 - h^2\\right)^3}"
    v = "\\dfrac{1 + h^2}{1 - h^2}"
    return ("\\dfrac{6}{L^2}\\left(" + u % "" + " - \\dfrac{2\\left(1 + h^2\\right)}{1 - h^2}\\right)",
            "\\dfrac{12}{L^4}\\left(\\left(" + u % "2" + " - " + v + "\\right)^2 + \\left(" + u % "" + " + " + v
            + "\\right)^2\\right)")


def scalars_of_slopes(sign, over):
    """The same of a chart that holds A and B, with u = sign Q/(A^2 - B^2)_over and v = P/(...) where
    Q = (A^2 - 1)(B^2 - 1)/(A + B)^2 and P = A^2 + B^2 - 2 up to the sign of the chart's conformal factor."""
    first, second = (("A^2 - 1", "B^2 - 1") if sign > 0 else ("1 - A^2", "1 - B^2"))
    Q = "\\dfrac{%s\\left(" + first + "\\right)\\left(" + second + "\\right)}{\\left(A + B\\right)^2}"
    P_ = "A^2 + B^2 - 2" if sign > 0 else "2 - A^2 - B^2"
    square = "\\left(" + over + "\\right)"
    plus, minus = (" - ", " + ") if sign > 0 else (" + ", " - ")
    if sign > 0:
        R = ("\\dfrac{6}{L^2" + square + "}\\left(" + Q % "" + " - 2\\left(" + P_ + "\\right)\\right)")
        K = ("\\dfrac{12}{L^4" + square + "^2}\\left(\\left(" + Q % "2" + " - \\left(" + P_ + "\\right)\\right)^2"
             " + \\left(" + Q % "" + " + " + P_ + "\\right)^2\\right)")
    else:
        R = ("-\\dfrac{6}{L^2" + square + "}\\left(" + Q % "" + " + 2\\left(" + P_ + "\\right)\\right)")
        K = ("\\dfrac{12}{L^4" + square + "^2}\\left(\\left(" + Q % "2" + " + " + P_ + "\\right)^2"
             " + \\left(" + P_ + " - " + Q % "" + "\\right)^2\\right)")
    return R, K


HYPERBOLIC = "\\left(1 - 2h\\cosh z_0 + h^2\\right)"
SCALARS = {
    "global": scalars(HYPERBOLIC), "open": scalars(HYPERBOLIC),
    "null": scalars("\\left(1 - g_0\\,h\\right)\\left(1 - h/g_0\\right)"),
    "half_space": scalars("\\left(1 - 2ah/b + h^2\\right)"),
    "outside": scalars_of_slopes(1, "A^2 - B^2"), "instanton": scalars_of_slopes(1, "A^2 - B^2"),
    "open_conformal": scalars_of_slopes(-1, "B^2 - A^2"),
}


# -- the checks -------------------------------------------------------------------------------------

DIGITS = 40
TOLERANCE = sp.Float("1e-24")
Z0 = (sp.Rational(3, 10), sp.Integer(1), sp.Rational(9, 4))
RADIUS = sp.Rational(13, 10)
TURN = (sp.Rational(7, 10), sp.Rational(2, 5))


def field(system, x, P):
    """h = tanh(kappa Phi/sqrt 6) in the chart's coordinates, with x^0 = ct."""
    if system in ("outside", "instanton"):
        z = x[1] if system == "outside" else x[0]
        return sp.sinh(z) / sp.sinh(z + P["z_0"])
    if system == "open_conformal":
        return sp.cosh(x[0]) / sp.cosh(x[0] + P["z_0"])
    probe = reader(system, "")
    return probe.held[probe.parameters["h"]]


def events(system, x, P):
    """Parameters and events of a chart's check, off its axes, on both sides of the light cone where the
    chart has both, and past the moment of largest expansion where it reaches that."""
    th = dict(zip(x[2:], TURN))
    for z0 in Z0:
        common = {P["L"]: RADIUS}
        if system in ("global", "outside", "open", "open_conformal", "instanton"):
            common[P["z_0"]] = z0
        if system == "global":
            crunch = sp.acos(-sp.tanh(z0 / 2))
            for T, psi in ((sp.Rational(3, 10), sp.Rational(6, 5)), (sp.Rational(11, 10), sp.Rational(2, 5)),
                           (sp.N(crunch, DIGITS) - sp.Rational(1, 20), sp.Rational(1, 50))):
                yield {**common, x[0]: T * RADIUS, x[1]: psi, **th}
        elif system == "outside":
            for tau, z in ((sp.Rational(-2, 5), sp.Rational(1, 4)), (sp.Rational(6, 5), sp.Rational(3, 2))):
                yield {**common, x[0]: tau, x[1]: z, **th}
        elif system == "instanton":
            for z, psi in ((sp.Rational(1, 4), sp.Rational(6, 5)), (sp.Rational(3, 2), sp.Rational(1, 3))):
                yield {**common, x[0]: z, x[1]: psi, **th}
        elif system == "open":
            end = sp.N(sp.acos(-sp.tanh(z0 / 2)), DIGITS)
            for part in (sp.Rational(1, 4), sp.Rational(19, 20)):
                yield {**common, x[0]: part * end, x[1]: sp.Rational(3, 5), **th}
        elif system == "open_conformal":
            for w in (sp.Rational(6, 5), sp.Rational(1, 20) - z0 / 2):
                yield {**common, x[0]: w, x[1]: sp.Rational(3, 5), **th}
        elif system == "null":
            g = sp.N(sp.exp(-z0), DIGITS)
            for U, V in ((sp.Rational(-3, 10), sp.Rational(3, 5)), (sp.Rational(2, 5), sp.Rational(4, 5)),
                         (sp.Rational(1, 2), sp.Rational(19, 10) / g)):
                yield {**common, P["g_0"]: g, x[0]: U, x[1]: V, **th}
        else:
            b = sp.Rational(4, 5)
            a = sp.N(b * sp.cosh(z0), DIGITS)
            for t, zeta in ((sp.Rational(1, 2), sp.Rational(3, 10)), (sp.Rational(7, 5), sp.Rational(6, 5))):
                yield {**common, P["a"]: a, P["b"]: b, x[0]: t, x[1]: sp.Rational(2, 5), x[2]: sp.Rational(-7, 10),
                       x[3]: zeta}


def null_pair(system, x, P):
    """Kumar and Vaganov's U and V in each chart of two coordinates and a sphere: U = tan((T - psi)/2) and
    V = tan((T + psi)/2) with T = ct/L, U = -e^{-tau - z} and V = e^{tau - z} outside the light cone, and
    U = tan(eta/2) e^{-chi} and V = tan(eta/2) e^chi inside it, where tan(eta/2) = e^{-w}."""
    if system == "global":
        T = x[0] / P["L"]
        return sp.tan((T - x[1]) / 2), sp.tan((T + x[1]) / 2)
    if system == "outside":
        return -sp.exp(-x[0] - x[1]), sp.exp(x[0] - x[1])
    if system == "open":
        return sp.tan(x[0] / 2) * sp.exp(-x[1]), sp.tan(x[0] / 2) * sp.exp(x[1])
    if system == "open_conformal":
        return sp.exp(-x[0] - x[1]), sp.exp(-x[0] + x[1])
    return x[0], x[1]


def hyperboloid(system, x, P):
    """The point of the unit hyperboloid -X_0^2 - X_4^2 + X_1^2 + X_2^2 + X_3^2 = -1, anti-de Sitter space,
    that an event of a chart is, as (X_0, X_4, X_1, X_2, X_3), with the hyperbolic 4-space
    -X_0^2 + X_4^2 + X_1^2 + X_2^2 + X_3^2 = -1 for the instanton: h = 1/(cosh z_0 + X_0 sinh z_0) in all of
    them."""
    if system == "half_space":
        t, x1, y, zeta = x
        ell = sp.sqrt(P["a"] ** 2 - P["b"] ** 2)
        square = zeta ** 2 + x1 ** 2 + y ** 2 - t ** 2
        return ((square + ell ** 2) / (2 * ell * zeta), t / zeta, x1 / zeta, y / zeta,
                (square - ell ** 2) / (2 * ell * zeta))
    th, ph = x[2:]
    sphere = (sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th))
    if system == "instanton":
        z, psi = x[:2]
        return (sp.coth(z), sp.cos(psi) / sp.sinh(z), *(sp.sin(psi) * e / sp.sinh(z) for e in sphere))
    U, V = null_pair(system, x, P)
    return ((1 - U * V) / (1 + U * V), (U + V) / (1 + U * V), *((V - U) * e / (1 + U * V) for e in sphere))


def chart_check(chart, system):
    """The chart at points in forty digits: Einstein's equations R_ab = kappa^2 d_a Phi d_b Phi + kappa^2 V g_ab
    and the wave equation with the sources' potential, a control with Hertog and Horowitz's, which must fail,
    and the metric as L^2(1 - h^2) times the one that the hyperboloid of anti-de Sitter space induces, with
    1/h = cosh z_0 + X_0 sinh z_0, so that every chart is the same solution."""
    import verify_metrics as vm
    name = f"{METRIC}/{system}"
    x = list(chart.symbols)
    n = 4
    P = chart.reader.parameters
    L = P["L"]
    held = reader(system, "").held

    def at(value, e):
        return sp.N(sp.sympify(value).subs(held).doit().subs(e), DIGITS)

    def vanishes(value, scale, what, e):
        if sp.Abs(value) > TOLERANCE * max(1, sp.Abs(scale)):
            raise AssertionError(f"{name}: {what} fails at {e}: {value} beside {scale}")

    H = field(system, x, P)
    s = sp.atanh(H)
    ds = [sp.diff(s, c) for c in x]
    g, ginv, ricci, gamma = chart.geo.g, chart.geo.ginv, chart.geo.ricci_ll(), chart.geo.christoffel_ull()
    cosh2, sinh2 = (1 + H ** 2) / (1 - H ** 2), 2 * H / (1 - H ** 2)
    control = (-2 - sp.cosh(sp.sqrt(2) * sp.sqrt(6) * s)) / L ** 2
    X = hyperboloid(system, x, P)
    signature = (-1, 1 if system == "instanton" else -1, 1, 1, 1)
    J = [[sp.diff(X_A, c) for c in x] for X_A in X]
    failed = 0
    for e in events(system, x, P):
        dsn = [at(v, e) for v in ds]
        V, other, Hn = at(-3 * cosh2 / L ** 2, e), at(control, e), at(H, e)
        Jn = [[at(v, e) for v in row] for row in J]
        if system in ("global", "outside", "open", "open_conformal", "instanton"):
            cosh0, sinh0 = at(sp.cosh(P["z_0"]), e), at(sp.sinh(P["z_0"]), e)
        elif system == "null":
            cosh0, sinh0 = at((1 + P["g_0"] ** 2) / (2 * P["g_0"]), e), at((1 - P["g_0"] ** 2) / (2 * P["g_0"]), e)
        else:
            cosh0, sinh0 = at(P["a"] / P["b"], e), at(sp.sqrt(P["a"] ** 2 - P["b"] ** 2) / P["b"], e)
        vanishes(1 / Hn - cosh0 - sinh0 * at(X[0], e), 1 / Hn, "1/h = cosh z_0 + X_0 sinh z_0", e)
        worst = 0
        for a in range(n):
            for b in range(a, n):
                metric = at(g[a, b], e)
                R = at(vm._at(ricci, (a, b)), e)
                vanishes(R - 6 * dsn[a] * dsn[b] - V * metric, R, f"Einstein's equation in slot {a}{b}", e)
                worst = max(worst, sp.Abs(R - 6 * dsn[a] * dsn[b] - other * metric))
                induced = sum(k * Jn[A][a] * Jn[A][b] for A, k in enumerate(signature))
                vanishes(metric - RADIUS ** 2 * (1 - Hn ** 2) * induced, metric,
                         f"L^2(1 - h^2) times the hyperboloid's metric in slot {a}{b}", e)
        failed += bool(worst > 1e-3)
        box = sum(at(ginv[a, b], e) * (at(sp.diff(s, x[a], x[b]), e)
                                       - sum(at(vm._at(gamma, (k, a, b)), e) * dsn[k] for k in range(n)))
                  for a in range(n) for b in range(n))
        vanishes(box + at(sinh2, e) / RADIUS ** 2, box, "the wave equation", e)
    if not failed:
        raise AssertionError(f"{name}: the control with Hertog and Horowitz's potential holds as well")
