"""Garfinkle's self similar collapse of a massless scalar field in three dimensions, and the null solutions of
Clement and Fabbri, in seven charts. All solve R_ab = 4 pi phi_a phi_b and box phi = 0 with the cosmological
constant zero, n a whole number and beta^2 = (2n - 1)/(8 pi n):

    garfinkle          Garfinkle, gr-qc/0008023, equation 3 with the function of his equation 19\\;
    scaling            his equations 13 and 14, his R written rho\\;
    double_null        his equation 20\\;
    regular_null       his equation 21, in units of a length ell, regular on the light cone w = 0\\;
    garfinkle_gundlach Garfinkle and Gundlach, gr-qc/0205107, equation 9, the whole continuation\\;
    time_radius        their section III, inside the light cone\\;
    null_solution      Clement and Fabbri, gr-qc/0101073 equations 3.4 and 3.7, gr-qc/0109002 equations 4.1 to 4.3.

Every chart but the last is one metric for each n. With q = sqrt(1 + 2r/u) = x^n, and sigma and tau the roots of
the two null coordinates, every value is a rational function of the names and of f, a power of a ratio of them, whose
slopes are f times a ratio of them too: f is held, with those slopes. `Forms` writes a value in the names, in which
no relation is left, and each chart is checked at points in exact rational numbers, with f any number, and, with f
its own, against the fifth chart pulled back. critical_collapse_3d.md beside this file records each chart's source,
the checks and every drawing decision.
"""
import random

import mpmath as mp
import sympy as sp

METRIC = "critical_collapse_3d"
CHARTS = ("garfinkle", "scaling", "double_null", "regular_null", "garfinkle_gundlach", "time_radius", "null_solution")
NAMES = {"garfinkle": "Garfinkle", "scaling": "Scaling", "double_null": "Double Null", "regular_null": "Regular Null",
         "garfinkle_gundlach": "Garfinkle-Gundlach", "time_radius": "Time and Radius", "null_solution": "Clément-Fabbri"}
COORDS = {"garfinkle": ["u", "r", "\\theta"], "scaling": ["T", "\\rho", "\\theta"], "double_null": ["u", "v", "\\theta"],
          "regular_null": ["u", "w", "\\theta"], "garfinkle_gundlach": ["T", "x", "\\theta"],
          "time_radius": ["t", "r", "\\theta"], "null_solution": ["U", "V", "\\theta"]}
POWER = "^{2 - 1/n}"
RATIO = "f = \\left(\\dfrac{\\left(\\sigma + \\tau\\right)^2}{4\\sigma\\tau}\\right)" + POWER
Q_RATIO = "f = \\left(\\dfrac{\\left(1 + q\\right)^2}{4q}\\right)" + POWER


def parameters(system, c="c"):
    """The parameters of a chart as its page declares them, or with c = "" in the chart x^0 = ct."""
    return {
        "garfinkle": ["n", "q = \\sqrt{1 + \\dfrac{2r}{u}}", Q_RATIO],
        "scaling": ["n", "\\ell", "q = \\sqrt{1 - 2\\rho}", Q_RATIO],
        "double_null": ["n", "\\sigma = \\sqrt{-u}", "\\tau = \\sqrt{v}", RATIO],
        "regular_null": ["n", "\\ell", "\\sigma = \\sqrt{-\\dfrac{u}{\\ell}}",
                         "f = \\left(\\dfrac{\\left(\\sigma + w^n\\right)^2}{4\\sigma}\\right)" + POWER],
        "garfinkle_gundlach": ["n", "\\ell", "f = \\left(\\dfrac{1 + x^n}{2}\\right)^{4 - 2/n}"],
        "time_radius": ["n", f"\\sigma = \\sqrt{{r - {c}t}}", f"\\tau = \\sqrt{{-{c}t - r}}", RATIO],
        "null_solution": ["p", "\\ell", "h = \\left(-\\dfrac{U}{\\ell}\\right)^p"],
    }[system]


def line(system, c2=""):
    """The line element, with c2 standing before dt^2."""
    return {
        "garfinkle": "ds^2 = -f\\,du^2 - 2f\\,du\\,dr + r^2d\\theta^2",
        "scaling": "ds^2 = \\ell^2e^{-2T}\\left(-\\left(1 - 2\\rho\\right)f\\,dT^2 - 2f\\,dT\\,d\\rho + \\rho^2d\\theta^2\\right)",
        "double_null": "ds^2 = f\\,du\\,dv + \\dfrac{\\left(u + v\\right)^2}{4}d\\theta^2",
        "regular_null": "ds^2 = 2n\\ell f\\,du\\,dw + \\dfrac{\\left(u + \\ell w^{2n}\\right)^2}{4}d\\theta^2",
        "garfinkle_gundlach": ("ds^2 = \\ell^2e^{-2T}\\left(f\\left(2n\\,dx - x\\,dT\\right)dT"
                               " + \\dfrac{\\left(1 - x^{2n}\\right)^2}{4}d\\theta^2\\right)"),
        "time_radius": "ds^2 = f\\left(-" + c2 + "dt^2 + dr^2\\right) + r^2d\\theta^2",
        "null_solution": "ds^2 = -dU\\,dV + \\ell^2h^2d\\theta^2",
    }[system]


CIRCLE = "\\theta \\in [0, 2\\pi)"
CONE = " \\;\\text{(the light cone, an apparent horizon)}"
CENTRE = " \\;\\text{(the centre)}"
SINGULAR = " \\;\\text{(the singularity)}"
NO_LENGTH = " \\;\\text{(circles of no length)}"
DOMAINS = {
    "garfinkle": ["u \\in (-\\infty, 0)", "r \\in [0, -u/2)", CIRCLE, "r = 0" + CENTRE, "r = -u/2" + CONE, "u = 0" + SINGULAR],
    "scaling": ["T \\in (-\\infty, \\infty)", "\\rho \\in [0, 1/2)", CIRCLE, "\\rho = 0" + CENTRE, "\\rho = 1/2" + CONE,
                "T \\to \\infty" + SINGULAR],
    "double_null": ["u \\in (-\\infty, 0)", "v \\in (0, -u]", CIRCLE, "v = -u" + CENTRE, "v = 0" + CONE, "u = 0" + SINGULAR],
    "regular_null": ["u \\in (-\\infty, 0)", "w \\in (-\\sigma^{1/n}, \\sigma^{1/n}]", CIRCLE, "w = \\sigma^{1/n}" + CENTRE,
                     "w = 0" + CONE, "w = -\\sigma^{1/n}" + NO_LENGTH, "u = 0" + SINGULAR],
    "garfinkle_gundlach": ["T \\in (-\\infty, \\infty)", "x \\in (-1, 1]", CIRCLE, "x = 1" + CENTRE, "x = 0" + CONE,
                           "x = -1" + NO_LENGTH, "T \\to \\infty" + SINGULAR],
    "time_radius": ["t \\in (-\\infty, 0)", "r \\in [0, -ct)", CIRCLE, "r = 0" + CENTRE, "r = -ct" + CONE,
                    "t = 0,\\; r = 0" + SINGULAR],
    "null_solution": ["U \\in (-\\infty, 0)", "V \\in (-\\infty, \\infty)", CIRCLE, "p \\in (0, 1)", "U = 0" + SINGULAR],
}
_DIMS = {"garfinkle": {"u": "L", "r": "L"}, "scaling": {"\\ell": "L"},
         "double_null": {"u": "L", "v": "L", "\\sigma": "L**(1/2)", "\\tau": "L**(1/2)"},
         "regular_null": {"u": "L", "\\ell": "L"}, "garfinkle_gundlach": {"\\ell": "L"},
         "time_radius": {"t": "T", "r": "L", "\\sigma": "L**(1/2)", "\\tau": "L**(1/2)"},
         "null_solution": {"U": "L", "V": "L", "\\ell": "L"}}
DIMENSIONS = {(METRIC, s): {name.split(" = ")[0]: _DIMS[s].get(name.split(" = ")[0], "1")
                            for name in COORDS[s] + parameters(s)} for s in CHARTS}
HELD = {(METRIC, s): ("h",) if s == "null_solution" else ("f",) for s in CHARTS}
E_F = "\\left(2n - 1\\right)"


def rates(system, c="c"):
    """The slopes of f, each f times a ratio of the chart's names, and of the null solution's h."""
    front = "\\dfrac{" + E_F
    if system == "null_solution":
        return {"h": {"U": "\\dfrac{ph}{U}"}}
    return {"f": {
        "garfinkle": {"u": "-" + front + "\\left(1 - q\\right)^2f}{2nuq^2}",
                      "r": "-" + front + "\\left(1 - q\\right)f}{nuq^2\\left(1 + q\\right)}"},
        "scaling": {"\\rho": front + "\\left(1 - q\\right)f}{nq^2\\left(1 + q\\right)}"},
        "double_null": {"u": "-" + front + "\\left(\\sigma - \\tau\\right)f}{2n\\sigma^2\\left(\\sigma + \\tau\\right)}",
                        "v": "-" + front + "\\left(\\sigma - \\tau\\right)f}{2n\\tau^2\\left(\\sigma + \\tau\\right)}"},
        "regular_null": {"u": "-" + front + "\\left(\\sigma - w^n\\right)f}{2n\\ell\\sigma^2\\left(\\sigma + w^n\\right)}",
                         "w": "\\dfrac{2" + E_F + "w^{n - 1}f}{\\sigma + w^n}"},
        "garfinkle_gundlach": {"x": "\\dfrac{2" + E_F + "x^{n - 1}f}{1 + x^n}"},
        "time_radius": {"t": front + c + "\\left(\\sigma - \\tau\\right)^2f}{2n\\sigma^2\\tau^2}",
                        "r": front + "\\left(\\sigma - \\tau\\right)\\left(\\sigma^2 + \\tau^2\\right)f}"
                             "{2n\\sigma^2\\tau^2\\left(\\sigma + \\tau\\right)}"},
    }[system]}


RATES = {(METRIC, s): rates(s) for s in CHARTS}


def reader(system, c="c"):
    import verify_metrics as vm
    return vm.Reader(COORDS[system], parameters(system, c), (), held=HELD[(METRIC, system)], rates=rates(system, c))


# -- the printed forms ------------------------------------------------------------------------------

q, sig, tau, X = sp.symbols("_q _sigma _tau _X", positive=True)
# Whole sums, written as the line elements write them.
ONE_LESS, GAP = sp.Symbol("one_less"), sp.Symbol("gap")


def power_text(letter, a, b):
    """The text of letter^(a + bn), with a + bn of positive leading sign."""
    head = "" if b == 0 else ("n" if b == 1 else f"{b}n")
    tail = "" if a == 0 else (f" + {a}" if a > 0 else f" - {-a}")
    exponent = (head + tail) if head else str(a)
    return letter if exponent == "1" else f"{letter}^{{{exponent}}}" if len(exponent) > 1 else f"{letter}^{exponent}"


class Forms:
    """The values of a chart as rational functions of its names, in which no relation is left."""

    def __init__(self, system, probe):
        self.system, self.probe = system, probe
        self.sym = probe.symbol
        self.f = probe.parameters.get("f")
        self.n = probe.parameters.get("n")
        self.ell = probe.parameters.get("ell")
        s = self.sym
        # {coordinate: its value in the names}, and {what a root stands over: the root}.
        if system == "garfinkle":
            self.into = {s["r"]: s["u"] * (q ** 2 - 1) / 2}
        elif system == "scaling":
            self.into = {s["\\rho"]: (1 - q ** 2) / 2}
        elif system == "double_null":
            self.into = {s["u"]: -sig ** 2, s["v"]: tau ** 2}
        elif system == "regular_null":
            self.into = {s["u"]: -self.ell * sig ** 2}
        elif system == "time_radius":
            self.into = {s["t"]: -(sig ** 2 + tau ** 2) / 2, s["r"]: (sig ** 2 - tau ** 2) / 2}
        else:
            self.into = {}
        self.power = {"regular_null": s.get("w"), "garfinkle_gundlach": s.get("x")}.get(system)
        # The sums the chart's values are products of, each with the symbol it is printed by and its text.
        texts = [(2 * self.n - 1, "2n - 1")] if self.n is not None else []
        if system in ("garfinkle", "scaling"):
            texts += [(1 - q, "1 - q"), (1 + q, "1 + q"), (1 + q ** 2, "1 + q^2")]
        elif system in ("double_null", "time_radius"):
            texts += [(sig - tau, "@s - @t"), (sig + tau, "@s + @t"), (sig ** 2 + tau ** 2, "@s^2 + @t^2")]
        elif system == "regular_null":
            texts += [(sig - X, "@s - w^n"), (sig + X, "@s + w^n"), (sig ** 2 + X ** 2, "@s^2 + w^{2n}")]
        elif system == "null_solution":
            texts += [(1 - probe.parameters["p"], "1 - p")]
        elif system == "garfinkle_gundlach":
            texts += [(1 - X, "1 - x^n"), (1 + X, "1 + x^n"), (1 + X ** 2, "1 + x^{2n}")]
        self.sums = {e: sp.Symbol(f"_sum{i}") for i, (e, _) in enumerate(texts)}
        self.named = {self.sums[e]: t.replace("@s", "\\sigma").replace("@t", "\\tau") for e, t in texts}
        self.named.update({"double_null": {GAP: "u + v"}, "regular_null": {GAP: "u + \\ell w^{2n}"},
                           "garfinkle_gundlach": {ONE_LESS: "1 - x^{2n}"}}.get(system, {}))

    def root(self, base):
        """The square root of an irreducible factor of a radicand, on the branch the canonical form takes: it writes
        the root of minus a factor as i times the root of the factor, so that root is -i times the name."""
        inside = sp.factor(base.subs(self.into))
        for square, value in ((q ** 2, q), (sig ** 2, sig), (tau ** 2, tau)):
            ratio = sp.cancel(inside / square)
            if not ratio.has(q, sig, tau):
                if ratio.could_extract_minus_sign():
                    return -sp.I * sp.sqrt(-ratio) * value
                return sp.sqrt(ratio) * value
        return sp.sqrt(base)

    def __call__(self, value):
        """The value in the names: f is the symbol _f, x^n the symbol _X, and each root its name."""
        v = self.probe.by_rates(sp.sympify(value))
        if self.f is not None:
            v = v.xreplace({self.f: F})
        if self.power is not None:
            z = self.power
            v = v.replace(lambda e: e.func is sp.Pow and e.base == z and not e.exp.is_number, self.split)
        if self.into:
            v = v.replace(lambda e: e.is_Pow and e.exp.is_Rational and e.exp.q == 2, lambda e: self.root(e.base) ** (2 * e.exp))
            v = v.subs(self.into)
        v = sp.cancel(sp.together(sp.expand(v) if v.has(sp.I) else v))
        if v.has(sp.I):
            raise ValueError(f"{METRIC}/{self.system}: {value} holds a root of minus one")
        return v

    def split(self, e):
        exponent = sp.expand(e.exp)
        b = exponent.coeff(self.n)
        return X ** b * self.power ** (exponent - b * self.n)

    def pretty(self, value):
        s = self.sym
        v = sp.factor(self(value))
        powers, out = {}, []
        for base, k in v.as_powers_dict().items():
            # A difference that leads with its negative term is minus the one the chart names.
            if -base in self.sums:
                base, flip = -base, sp.Integer(-1) ** k
                out.append(flip)
            powers[base] = powers.get(base, 0) + k

        def pair(low, high, whole):
            """low^a high^b, their product the whole: whole^min and what is left over."""
            a, b = powers.get(low, 0), powers.get(high, 0)
            k = min(a, b) if a > 0 and b > 0 else max(a, b) if a < 0 and b < 0 else 0
            if k:
                out.append(whole ** k)
                powers[low], powers[high] = a - k, b - k

        def squares(name, square):
            """The even powers of a root, written in what it is the root of."""
            k = powers.get(name, 0)
            half = int(abs(k) // 2) * (1 if k > 0 else -1)
            if half:
                powers[name] = k - 2 * half
                out.append(square ** half)

        if self.system == "garfinkle":
            pair(1 - q, 1 + q, -2 * s["r"] / s["u"])
        elif self.system == "scaling":
            pair(1 - q, 1 + q, 2 * s["\\rho"])
        elif self.system == "double_null":
            pair(sig - tau, sig + tau, -GAP)
            squares(sig, -s["u"])
            squares(tau, s["v"])
        elif self.system == "time_radius":
            pair(sig - tau, sig + tau, 2 * s["r"])
        elif self.system == "regular_null":
            pair(sig - X, sig + X, -GAP / self.ell)
            squares(sig, -s["u"] / self.ell)
        elif self.system == "garfinkle_gundlach":
            pair(1 - X, 1 + X, ONE_LESS)
        if self.power is not None:
            a, b = powers.pop(self.power, 0), powers.pop(X, 0)
            lead = b if b != 0 else a
            if lead != 0:
                sign = 1 if lead > 0 else -1
                out.append(sp.Symbol(power_text(sp.latex(self.power), sign * a, sign * b)) ** sign)
        out += [self.sums.get(base, base) ** k for base, k in powers.items()]
        return sp.Mul(*out)


F = sp.Symbol("_f", positive=True)


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    import verify_metrics as vm

    probe = reader(system, "")
    forms = Forms(system, probe)
    s, P = probe.symbol, probe.parameters
    overrides = {q: "q", sig: "\\sigma", tau: "\\tau", X: ("w" if system == "regular_null" else "x") + "^n", F: "f", sp.pi: "\\pi"}
    lead = {"garfinkle": [P.get("n"), q, s.get("u"), s.get("r")], "scaling": [P.get("n"), q], "time_radius": [P.get("n"), sig, tau],
            "double_null": [P.get("n"), sig, tau], "regular_null": [P.get("n"), sig, X], "garfinkle_gundlach": [P.get("n"), X],
            "null_solution": [P.get("p")]}[system]
    factors = [P.get("n"), P.get("ell"), P.get("p"), probe.c] + [s[k] for k in COORDS[system][:2]] + [q, sig, tau, X]
    rising = {"garfinkle": [q], "scaling": [q], "garfinkle_gundlach": [X]}.get(system, [])
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS[system], "domains": DOMAINS[system],
                       "parameters": parameters(system), "line_element": line(system, "c^2")},
            "chart_line_element": line(system),
            "printer": {"lead": [x for x in lead if x is not None], "factors": [x for x in factors if x is not None],
                        "overrides": overrides, "named": forms.named, "rising": rising, "flip": False},
            "check": lambda chart: chart_check(chart, system, probe, forms)}
    spec["pretty"] = forms.pretty
    if system == "time_radius":
        # Every value is written in r, sigma and tau, so that no time stands in one.
        spec["chart_parameters"] = parameters(system, "")
    spec["reduce"] = lambda value: vm.norm(probe.by_rates(value))
    return spec


# -- the checks --------------------------------------------------------------------------------------

def field(system, probe):
    """The gradient of psi, the field over beta (over sqrt(p(1 - p)/(4 pi)) on the null solution), and the
    homothetic vector, each in the chart's coordinates."""
    s, P = probe.symbol, probe.parameters
    if system == "garfinkle":
        u, r, k = s["u"], s["r"], P["q"]
        return [-1 / (u * k), -2 / (u * k * (1 + k)), 0], [u, r, 0]
    if system == "scaling":
        k = P["q"]
        return [1, 2 / (k * (1 + k)), 0], [-1, 0, 0]
    if system == "double_null":
        a, b = P["sigma"], P["tau"]
        return [1 / (a * (a + b)), -1 / (b * (a + b)), 0], [s["u"], s["v"], 0]
    if system == "regular_null":
        a, w, n = P["sigma"], s["w"], P["n"]
        return ([1 / (P["ell"] * a * (a + w ** n)), -2 * n * w ** (n - 1) / (a + w ** n), 0],
                [s["u"], w / (2 * n), 0])
    if system == "garfinkle_gundlach":
        x, n = s["x"], P["n"]
        return [1, -2 * n * x ** (n - 1) / (1 + x ** n), 0], [-1, 0, 0]
    if system == "time_radius":
        a, b = P["sigma"], P["tau"]
        return [1 / (a * b), (a - b) / (a * b * (a + b)), 0], [s["t"], s["r"], 0]
    U, p = s["U"], P["p"]
    return [1 / U, 0, 0], [U / p, (2 - 1 / p) * s["V"], 0]


def square(system, P):
    """4 pi times the square of the factor psi is multiplied by."""
    return P["p"] * (1 - P["p"]) if system == "null_solution" else (2 * P["n"] - 1) / (2 * P["n"])


def _zero(value, what):
    if value != 0:
        raise AssertionError(f"{METRIC}: {what} fails, by {value}")


def points(system, probe, forms, count=4, seed=2001):
    """Points as rational numbers for every name a value of the chart is written in, f among them."""
    rng = random.Random(seed)
    for _ in range(count):
        at = {X: sp.Rational(rng.randint(2, 40), 43), q: sp.Rational(rng.randint(2, 40), 43),
              sig: sp.Rational(rng.randint(50, 90), 47), tau: sp.Rational(rng.randint(3, 40), 41),
              F: sp.Rational(rng.randint(30, 90), 53)}
        for name in COORDS[system]:
            at[probe.symbol[name]] = sp.Rational(rng.randint(5, 60), 61) * (-1 if name in ("u", "t", "U") else 1)
        for name in ("n", "ell", "p"):
            if name in probe.parameters:
                at[probe.parameters[name]] = sp.Rational(rng.randint(7, 40), 43 if name == "p" else 6)
        yield at


def chart_check(chart, system, probe, forms):
    s, P = probe.symbol, probe.parameters
    X3 = [s[name] for name in COORDS[system]]
    grad, xi = [list(map(sp.sympify, v)) for v in field(system, probe)]
    gamma, ricci, ginv = chart.geo.christoffel_ull(), chart.geo.ricci_ll(), chart.geo.ginv
    g = chart.geo.g
    exact = lambda value, at: sp.expand(forms(value).xreplace(at))  # noqa: E731
    for at in points(system, probe, forms):
        psi = [exact(v, at) for v in grad]
        second = [[exact(sp.diff(grad[a], X3[c]), at) for c in range(3)] for a in range(3)]
        G = [[[exact(gamma[c][a][b], at) for b in range(3)] for a in range(3)] for c in range(3)]
        up = [[exact(ginv[a, b], at) for b in range(3)] for a in range(3)]
        k = exact(square(system, P), at)
        for a in range(3):
            for b in range(3):
                _zero(exact(ricci[a][b], at) - k * psi[a] * psi[b], f"{system}: R_ab = 4 pi phi_a phi_b")
                _zero(second[a][b] - second[b][a], f"{system}: the gradient of the field is a gradient")
        wave = sum(up[a][b] * (second[a][b] - sum(G[c][a][b] * psi[c] for c in range(3))) for a in range(3) for b in range(3))
        _zero(sp.expand(wave), f"{system}: the wave equation")
        scalar, kretschmann = exact(chart.geo.ricci_scalar(), at), exact(chart.geo.kretschmann(), at)
        _zero(sp.expand(kretschmann - 3 * scalar ** 2), f"{system}: K = 3R^2")
        if system == "null_solution":
            _zero(scalar, f"{system}: no curvature scalar")
        # The homothetic vector stretches the metric at the rate 2, and the field by a constant.
        for a in range(3):
            for b in range(3):
                lie = sum(xi[c] * sp.diff(g[a, b], X3[c]) + g[c, b] * sp.diff(xi[c], X3[a]) + g[a, c] * sp.diff(xi[c], X3[b])
                          for c in range(3))
                _zero(exact(lie - 2 * g[a, b], at), f"{system}: the homothetic vector")
        # A control, which has to fail: the Ricci tensor with the square of the field doubled.
        if exact(ricci[0][0], at) - 2 * k * psi[0] ** 2 == 0:
            raise AssertionError(f"{METRIC}/{system}: the control passes")
        if system == "garfinkle_gundlach":
            # (grad r)^2 of r = ell e^{-T}(1 - x^{2n})/2 is x^{2n - 1}/f: it is one at the regular centre x = 1, and it
            # changes sign at the light cone x = 0, where the circles of r stop growing along both families of rays.
            T, x, n = s["T"], s["x"], P["n"]
            r = P["ell"] * sp.exp(-T) * (1 - x ** (2 * n)) / 2
            slope = sum(ginv[a, b] * sp.diff(r, X3[a]) * sp.diff(r, X3[b]) for a in range(3) for b in range(3))
            _zero(exact(slope - x ** (2 * n - 1) / P["f"], at), f"{system}: the square of the slope of r")
            # R = -(2(2n - 1)/n) x^{n - 1} e^{2T}/(ell^2 (1 + x^n)^2 f), so with f written out R goes as x^{n - 1}
            # (1 + x^n)^{2/n - 6}: infinite at x = -1 for odd n and finite there for even n.
            want = -2 * (2 * n - 1) * x ** (n - 1) * sp.exp(2 * T) / (n * P["ell"] ** 2 * (1 + x ** n) ** 2 * P["f"])
            _zero(sp.expand(scalar - exact(want, at)), f"{system}: the Ricci scalar")
    if system != "garfinkle_gundlach" and system != "null_solution":
        pulled_back(system)


def definition(system, at):
    """The chart's metric at a point from its own line element, f its own power, in mpmath; `at` holds the chart's
    coordinates, n and ell."""
    n, e = at["n"], 2 - 1 / mp.mpf(at["n"])
    if system == "garfinkle":
        u, r = at["u"], at["r"]
        k = mp.sqrt(1 + 2 * r / u)
        f = ((1 + k) ** 2 / (4 * k)) ** e
        return mp.matrix([[-f, -f, 0], [-f, 0, 0], [0, 0, r ** 2]])
    if system == "scaling":
        T, rho, ell = at["T"], at["\\rho"], at["ell"]
        k = mp.sqrt(1 - 2 * rho)
        f = ((1 + k) ** 2 / (4 * k)) ** e
        return ell ** 2 * mp.exp(-2 * T) * mp.matrix([[-(1 - 2 * rho) * f, -f, 0], [-f, 0, 0], [0, 0, rho ** 2]])
    if system == "double_null":
        u, v = at["u"], at["v"]
        f = ((mp.sqrt(-u) + mp.sqrt(v)) ** 4 / (-16 * u * v)) ** (e / 2)
        return mp.matrix([[0, f / 2, 0], [f / 2, 0, 0], [0, 0, (u + v) ** 2 / 4]])
    if system == "regular_null":
        u, w, ell = at["u"], at["w"], at["ell"]
        a = mp.sqrt(-u / ell)
        f = ((a + w ** n) ** 2 / (4 * a)) ** e
        return mp.matrix([[0, n * ell * f, 0], [n * ell * f, 0, 0], [0, 0, (u + ell * w ** (2 * n)) ** 2 / 4]])
    if system == "garfinkle_gundlach":
        T, x, ell = at["T"], at["x"], at["ell"]
        f = ((1 + x ** n) / 2) ** (2 * e)
        return ell ** 2 * mp.exp(-2 * T) * mp.matrix([[-x * f, n * f, 0], [n * f, 0, 0], [0, 0, (1 - x ** (2 * n)) ** 2 / 4]])
    t, r = at["t"], at["r"]
    f = ((mp.sqrt(r - t) + mp.sqrt(-t - r)) ** 4 / (16 * (t ** 2 - r ** 2))) ** (e / 2)
    return mp.matrix([[-f, 0, 0], [0, f, 0], [0, 0, r ** 2]])


def to_first(system, at):
    """The coordinates (T, x) of Garfinkle and Gundlach at a point of another chart."""
    n, ell = at["n"], at["ell"]
    root = lambda z: mp.sign(z) * abs(z) ** (mp.mpf(1) / (2 * n))  # noqa: E731
    if system == "garfinkle":
        return -mp.log(-at["u"] / ell), root(1 + 2 * at["r"] / at["u"])
    if system == "scaling":
        return at["T"], root(1 - 2 * at["\\rho"])
    if system == "double_null":
        return -mp.log(-at["u"] / ell), root(-at["v"] / at["u"])
    if system == "regular_null":
        a = mp.sqrt(-at["u"] / ell)
        return -mp.log(-at["u"] / ell), at["w"] / a ** (mp.mpf(1) / n)
    u, v = at["t"] - at["r"], -at["t"] - at["r"]
    return -mp.log(-u / ell), root(-v / u)


SAMPLES = {"garfinkle": ("u", "r"), "scaling": ("T", "\\rho"), "double_null": ("u", "v"), "regular_null": ("u", "w"),
           "time_radius": ("t", "r")}


def pulled_back(system):
    """The chart's own line element against the Garfinkle-Gundlach chart carried along the map, n = 1 to 5."""
    rng = random.Random(44007)
    with mp.workdps(40):
        for n in (1, 2, 3, 4, 5):
            for _ in range(3):
                z = [mp.mpf(rng.randint(30, 90)) / 37, mp.mpf(rng.randint(5, 35)) / 100]
                values = {"garfinkle": (-z[0], z[1] * z[0]), "scaling": (z[0] - 1, z[1]), "double_null": (-z[0], z[1] * z[0]),
                          "regular_null": (-z[0], (z[1] if rng.random() < 0.5 else -z[1])), "time_radius": (-z[0], z[1] * z[0])}[system]
                at = {"n": n, "ell": mp.mpf(13) / 10, **dict(zip(SAMPLES[system], values))}
                first = dict(zip(("T", "x"), to_first(system, at)))
                whole = definition("garfinkle_gundlach", {"n": n, "ell": at["ell"], **first})
                J = mp.eye(3)
                for j, name in enumerate(SAMPLES[system]):
                    def along(y, i, name=name):
                        return to_first(system, {**at, name: y})[i]
                    for i in range(2):
                        J[i, j] = mp.diff(lambda y: along(y, i), at[name])
                difference = J.T * whole * J - definition(system, at)
                if max(abs(difference[i, j]) for i in range(3) for j in range(3)) > mp.mpf(10) ** -15:
                    raise AssertionError(f"{METRIC}/{system}: not the Garfinkle-Gundlach chart pulled back at n = {n}")
