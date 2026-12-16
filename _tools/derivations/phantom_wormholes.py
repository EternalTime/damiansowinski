"""The charts of the wormholes of phantom energy: static, spherically symmetric wormholes threaded by a fluid
whose radial pressure is p_r = w rho c^2 with w < -1, its tangential pressure p_t fixed by Einstein's equations,

    ds^2 = -e^{2 Phi} c^2 dt^2 + dr^2/(1 - b/r) + r^2 dOmega^2,

with the redshift function Phi and the shape function b of Morris and Thorne. Every chart is in the signature
(-,+,+,+) and covers one side of the throat r = r_0:

    power_law         Kuhfittig's family, Acta Phys. Polon. B 47, 1263 (2016), arXiv:1408.4686, his (12) to (16):
                      e^{2 Phi} = (r/r_1)^l and 1 - b/r = ((w + 1)/(w + 1 + l))(1 - (r_0/r)^n), n = (w + 1 + l)/w.
                      Kuhfittig writes his normalising length b_0 and Zaslavskii writes r_1; one letter, r_1, here.
                      At l = 0 it is Lobo's wormhole of constant redshift function, Phys. Rev. D 71, 084011 (2005),
                      arXiv:gr-qc/0502099, his b = r_0 (r/r_0)^(-1/w); at l = -1 it is Zaslavskii's,
                      Phys. Rev. D 72, 061303 (2005), arXiv:gr-qc/0508057, with p_t = -(1 + w) rho c^2/4.
    constant_density  Sushkov's first model, Phys. Rev. D 71, 043520 (2005), arXiv:gr-qc/0502084, his (17) to
                      (21): rho = rho_0 = 1/(8 pi kappa r_0^2) for r_0 <= r <= a, kappa = -w, so that
                      1 - b/r = (r - r_0)(r - r_-)(r_+ - r)/(3 kappa r_0^2 r), r_- = -r_0 - r_+, and
                      e^{2 Phi} = C Psi(r/r_0). Sushkov writes his junction radius r_1; it is a here, the letter
                      Lobo gives his, since r_1 is Kuhfittig's length on this page. The chart is written in r_0
                      and q = r_+/r_0, Sushkov's x_+, with w = -(1 + q + q^2)/3, so that no square root appears.
                      The checker reads a power factor by factor, each normalised by sympy to a positive leading
                      term in the generator that sorts first, and of single letters only p, q, x, y and z sort
                      before r, so q r_0 - r keeps its sign where r_+ - r or a Greek ratio times r_0 less r would not.
    finite_mass       Lobo, Parsaei and Riazi, Phys. Rev. D 87, 084030 (2013), arXiv:1212.5806, their b and U
                      with their a = 1/w: b = r_0 + (r_0/w)(r_0/r - 1), e^{2 Phi} = (1 + r_0/(w r))^(1 - w).

chart_check holds each chart at points, in thirty digits and with no symbolic simplification, to Einstein's
equations with p_r = w rho c^2, to its closed forms in the sources, to its throat and its far region, and runs
beside each a control that has to fail. phantom_wormholes.md beside this file records each step, and the
isotropic example of Lobo's Sec. III B, which fails the radial field equation, is drawn nowhere.
"""
import random

import sympy as sp

METRIC = "phantom_wormholes"
CHARTS = ("power_law", "constant_density", "finite_mass")
NAMES = {"power_law": "Kuhfittig's Power Law Family", "constant_density": "Sushkov's Constant Density Region",
         "finite_mass": "Lobo, Parsaei, and Riazi's Finite Mass Wormhole"}
COORDS = ["t", "r", "\\theta", "\\phi"]
SPHERE = "r^2\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"
ANGLES = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]
N_DEFINED = "n = \\dfrac{w + 1 + l}{w}"
W_DEFINED = "w = -\\dfrac{1 + q + q^2}{3}"
PSI_DEFINED = ("\\Psi = \\dfrac{r_0}{r}\\left(q - \\dfrac{r}{r_0}\\right)^{-3w(1 + q)/(1 + 2q)}"
               "\\left(1 + q + \\dfrac{r}{r_0}\\right)^{-3wq/(1 + 2q)}")
PARAMETERS = {"power_law": ["w", "l", "r_0", "r_1", N_DEFINED],
              "constant_density": ["r_0", "q", "a", "C", W_DEFINED, PSI_DEFINED],
              "finite_mass": ["w", "r_0"]}
LINES = {
    "power_law": ("ds^2 = -\\left(\\dfrac{r}{r_1}\\right)^{l}<c2>dt^2 + \\dfrac{\\left(w + 1 + l\\right)dr^2}"
                  "{\\left(w + 1\\right)\\left(1 - \\left(\\dfrac{r_0}{r}\\right)^{n}\\right)} + " + SPHERE),
    "constant_density": ("ds^2 = -C\\Psi\\,<c2>dt^2 + \\dfrac{\\left(1 + q + q^2\\right)r_0^2r\\,dr^2}"
                         "{\\left(r - r_0\\right)\\left(r + r_0 + q r_0\\right)\\left(q r_0 - r\\right)} + " + SPHERE),
    "finite_mass": ("ds^2 = -\\left(1 + \\dfrac{r_0}{wr}\\right)^{1 - w}<c2>dt^2 + \\dfrac{wr^2\\,dr^2}"
                    "{\\left(r - r_0\\right)\\left(wr + r_0\\right)} + " + SPHERE),
}
DOMAINS = {
    "power_law": ["t \\in (-\\infty, \\infty)", "r \\in [r_0, \\infty)"] + ANGLES
                 + ["w < -1", "l \\neq -(1 + w)", "r = r_0 \\;\\text{(the throat)}"],
    "constant_density": ["t \\in (-\\infty, \\infty)", "r \\in [r_0, a]"] + ANGLES
                        + ["q > 1", "r_0 < a < q r_0", "r = r_0 \\;\\text{(the throat)}",
                           "r = a \\;\\text{(the join to Schwarzschild's exterior)}"],
    "finite_mass": ["t \\in (-\\infty, \\infty)", "r \\in [r_0, \\infty)"] + ANGLES
                   + ["w < -1", "r = r_0 \\;\\text{(the throat)}"],
}
_DIMS = {"t": "T", "r": "L", "\\theta": "1", "\\phi": "1", "w": "1", "l": "1", "r_0": "L", "r_1": "L", "n": "1",
         "q": "1", "a": "L", "C": "1", "\\Psi": "1"}
DIMENSIONS = {(METRIC, s): {name.split("=")[0].strip(): _DIMS[name.split("=")[0].strip()]
                            for name in COORDS + PARAMETERS[s]} for s in CHARTS}
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def _reader(system):
    import verify_metrics as vm
    return vm.Reader(COORDS, PARAMETERS[system], ())


def chart_spec(system):
    probe = _reader(system)
    r = probe.symbol["r"]
    P = probe.parameters
    if system == "power_law":
        w, l, r0, r1 = P["w"], P["l"], P["r_0"], P["r_1"]
        printer = {"lead": [r, w, l, r0, r1], "factors": [w, l, r0, r1, r], "flip": False}
        pretty = _power_law_pretty(w, l)
    elif system == "constant_density":
        r0, q, C = P["r_0"], P["q"], P["C"]
        printer = {"lead": [r, r0, q, C], "factors": [C, q, r0, r], "flip": False,
                   "overrides": {_PSI: "\\Psi"}}
        pretty = _constant_density_pretty(probe)
    else:
        w, r0 = P["w"], P["r_0"]
        printer = {"lead": [r, w, r0], "factors": [w, r0, r], "flip": False,
                   "named": {_U: "1 + \\dfrac{r_0}{wr}"}}
        pretty = _finite_mass_pretty(r, w, r0)
    return {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": LINES[system].replace("<c2>", "c^2")},
            "chart_line_element": LINES[system].replace("<c2>", ""),
            "printer": printer,
            "pretty": pretty,
            "check": lambda chart: chart_check(chart, system)}


# -- printing ----------------------------------------------------------------------------------------
#
# The charts hold powers with exponents in w and l. Each value is printed with one name for each such power:
# n for the exponent of the shape function of the power law family, Sushkov's Psi for his redshift factor, and
# the bracket 1 + r_0/(w r), which is positive on the chart, for the redshift factor of Lobo, Parsaei and Riazi.

_N = sp.Symbol("n", real=True)
_PSI = sp.Symbol("PhantomPsi", positive=True)
_U = sp.Symbol("PhantomU", positive=True)


def _symbolic(e):
    return not sp.sympify(e).is_number


def _power_law_pretty(w, l):
    def exponent(e):
        """An exponent with (l + 1)/w in it written through n = (w + 1 + l)/w."""
        e = sp.expand(e)
        over = sum((t for t in sp.Add.make_args(e) if t.has(w) and sp.fraction(sp.together(t))[1].has(w)),
                   sp.Integer(0))
        m = sp.cancel(over * w / (l + 1))
        if over != 0 and m.is_Integer:
            return m * _N - m + sp.expand(e - over)
        return e

    def pretty(value):
        value = sp.factor(sp.sympify(value))
        value = sp.powsimp(sp.expand_power_base(value, force=True), combine="exp", deep=True)
        value = value.replace(lambda x: x.is_Pow and _symbolic(x.exp), lambda x: x.base ** exponent(x.exp))
        return sp.factor(value)
    return pretty


def _psi(probe):
    """Sushkov's Psi as powers of the factors the checker reads it in, each positive on the chart:
    Psi = r_0^(1 - first - second) r^(-1) (q r_0 - r)^first (r + r_0 + q r_0)^second."""
    r, P = probe.symbol["r"], probe.parameters
    r0, q = P["r_0"], P["q"]
    w = -(1 + q + q ** 2) / 3
    first, second = -3 * w * (1 + q) / (1 + 2 * q), -3 * w * q / (1 + 2 * q)
    return {sp.expand(q * r0 - r): first, sp.expand(r + r0 + q * r0): second, r0: 1 - first - second, r: -1}


def _constant_density_pretty(probe):
    psi = _psi(probe)
    lead = next(iter(psi))
    q = probe.parameters["q"]

    def pretty(value):
        value = sp.factor(sp.sympify(value))
        exponents, others = {}, sp.Integer(1)
        for f in sp.Mul.make_args(value):
            base, e = (f.base, f.exp) if f.is_Pow else (f, sp.Integer(1))
            if base.is_Symbol or base.is_Add:
                key = sp.expand(base)
                exponents[key] = exponents.get(key, 0) + e
            else:
                others *= f
        if not any(_symbolic(e) for e in exponents.values()):
            return value
        # The exponent of q r_0 - r is k times Sushkov's plus a whole number, so k is the ratio of their rates in q.
        k = sp.cancel(sp.diff(exponents.get(lead, 0), q) / sp.diff(psi[lead], q))
        if not k.is_Integer:
            raise ValueError(f"{METRIC}: no whole power of Sushkov's Psi in {value}")
        for base in set(exponents) | set(psi):
            left = sp.cancel(exponents.get(base, 0) - k * psi.get(base, 0))
            if not left.is_Integer:
                raise ValueError(f"{METRIC}: Psi^{k} leaves {base}^{left} in {value}")
            others *= base ** left
        return sp.factor(others) * _PSI ** k
    return pretty


def _finite_mass_pretty(r, w, r0):
    def pretty(value):
        value = sp.factor(sp.sympify(value))
        if not any(f.is_Pow and _symbolic(f.exp) for f in sp.Mul.make_args(value)):
            return value
        k, out = sp.Integer(0), sp.Integer(1)
        for f in sp.Mul.make_args(value):
            base, e = (f.base, f.exp) if f.is_Pow else (f, sp.Integer(1))
            if sp.expand(base - (w * r + r0)) == 0:
                k += e
            else:
                out *= f
        # (w r + r_0)^k = (1 + r_0/(w r))^k (w r)^k, and w r is negative on the chart, so the integer powers of
        # w and r that remain are taken out of (w r)^k after the symbolic part has cancelled.
        rest = sp.powsimp(sp.expand_power_base(out * r ** k * w ** k, force=True), combine="exp")
        rest = sp.factor(rest)
        if any(g.is_Pow and _symbolic(g.exp) for g in sp.preorder_traversal(rest)):
            raise ValueError(f"{METRIC}: (1 + r_0/(wr))^{k} leaves {rest}")
        return rest * _U ** k
    return pretty


# -- the checks --------------------------------------------------------------------------------------
#
# Each chart is held at points, in thirty digits, and every property is run beside a control, a nearby false
# statement, which has to fail. Einstein's equations with c and G restored read G^t_t = -8 pi G rho/c^2,
# G^r_r = 8 pi G p_r/c^4 and G^theta_theta = 8 pi G p_t/c^4, so p_r = w rho c^2 is G^r_r = -w G^t_t, and the
# energy density read from the chart is G^t_t = -b'/r^2.

def _size(value):
    return abs(complex(sp.N(value, DIGITS)))


def _zero(value, what, tolerance=TOLERANCE):
    size = _size(value)
    if size > tolerance:
        raise AssertionError(f"{METRIC}: {what} fails, by {size}")


def _control(value, what, tolerance=TOLERANCE):
    """A false statement that has to fail: the check beside it would pass anything if this one passed."""
    if _size(value) <= tolerance:
        raise AssertionError(f"{METRIC}: the control {what} passes, so the check beside it proves nothing")


def _mixed(chart):
    lower = chart.geo.einstein_ll()
    return [[sum(chart.geo.ginv[i, k] * sp.sympify(lower[k][j]) for k in range(4)) for j in range(4)]
            for i in range(4)]


def _fraction(rng, low, high, d=13):
    return sp.Rational(rng.randint(low, high), d)


def _fluid(chart, at, b, what):
    """The mixed Einstein tensor of the chart at a point: diagonal, G^t_t = -b'/r^2, G^r_r = -w G^t_t, and
    G^phi_phi = G^theta_theta; returns G^t_t and G^theta_theta there."""
    X = chart.symbols
    r = X[1]
    mixed = _mixed(chart)
    values = [[sp.sympify(mixed[i][j]).subs(at) for j in range(4)] for i in range(4)]
    for i in range(4):
        for j in range(4):
            if i != j:
                _zero(values[i][j], f"{what}: G^{i}_{j} = 0")
    _zero(values[0][0] + sp.diff(b, r).subs(at) / at[r] ** 2, f"{what}: G^t_t = -b'/r^2")
    _zero(values[3][3] - values[2][2], f"{what}: G^phi_phi = G^theta_theta")
    return values


def _power_law(chart):
    P = chart.reader.parameters
    X = chart.symbols
    r = X[1]
    w, l, r0, r1 = P["w"], P["l"], P["r_0"], P["r_1"]
    n = (w + 1 + l) / w
    b = r * (1 - (w + 1) / (w + 1 + l) * (1 - (r0 / r) ** n))
    rng = random.Random(41)
    for _ in range(5):
        at = {w: -1 - _fraction(rng, 1, 40), l: _fraction(rng, -30, 30, 11), r0: _fraction(rng, 2, 40),
              r1: _fraction(rng, 2, 40), X[2]: _fraction(rng, 2, 30, 11), X[0]: _fraction(rng, 1, 9)}
        at[r] = at[r0] * (1 + _fraction(rng, 1, 60))
        G = _fluid(chart, at, b, "power law")
        _zero(G[1][1] + at[w] * G[0][0], "power law: p_r = w rho c^2")
        _control(G[1][1] + (at[w] + sp.Rational(1, 7)) * G[0][0], "power law: p_r = (w + 1/7) rho c^2")
        # Kuhfittig's shape function, his (14), and the throat with its flare out, b'(r_0) = -1/w.
        kuhfittig = (l / (w + 1 + l) * r + (w + 1) / (w + 1 + l) * r0 ** ((w + 1 + l) / w) * r ** ((-1 - l) / w))
        _zero((r * (1 - 1 / chart.geo.g[1, 1]) - kuhfittig).subs(at), "power law: Kuhfittig's (14)")
        _zero((1 / chart.geo.g[1, 1]).subs({**at, r: at[r0]}), "power law: g^rr = 0 at the throat")
        _zero(sp.diff(b, r).subs({**at, r: at[r0]}) + 1 / at[w], "power law: b'(r_0) = -1/w")
        _control(sp.diff(b, r).subs({**at, r: at[r0]}) - 1, "power law: b'(r_0) = 1, a throat with no flare")
    # Lobo's member l = 0: b = r_0 (r/r_0)^(-1/w), p_t = -(1 + w) rho c^2/2, and flat far away; Zaslavskii's
    # member l = -1: e^{2 Phi} = r_1/r, p_t = -(1 + w) rho c^2/4.
    for seed in (43, 44, 45):
        rng = random.Random(seed)
        at = {w: -1 - _fraction(rng, 1, 40), r0: _fraction(rng, 2, 40), r1: _fraction(rng, 2, 40),
              X[2]: _fraction(rng, 2, 30, 11), X[0]: _fraction(rng, 1, 9)}
        at[r] = at[r0] * (1 + _fraction(rng, 1, 60))
        lobo = {**at, l: 0}
        G = _fluid(chart, lobo, b, "Lobo's member")
        _zero((r * (1 - 1 / chart.geo.g[1, 1]) - r0 * (r / r0) ** (-1 / w)).subs(lobo), "Lobo's b at l = 0")
        _zero(chart.geo.g[0, 0].subs(lobo) + 1, "Lobo's constant redshift function at l = 0")
        _zero(G[2][2] - (1 + lobo[w]) / 2 * G[0][0], "Lobo's p_t = -(1 + w) rho c^2/2")
        _control(G[2][2] - (1 + lobo[w]) / 4 * G[0][0], "Lobo's p_t = -(1 + w) rho c^2/4")
        # b/r = (r_0/r)^n with n = (w + 1)/w, at least 1/14 at these points, so the far point is far indeed.
        far = {**lobo, r: sp.Integer(10) ** 4000}
        _zero(chart.geo.g[1, 1].subs(far) - 1, "Lobo's member flat far away, g_rr -> 1", sp.Float("1e-12"))
        zas = {**at, l: -1}
        G = _fluid(chart, zas, b, "Zaslavskii's member")
        _zero(chart.geo.g[0, 0].subs(zas) + zas[r1] / zas[r], "Zaslavskii's e^{2 Phi} = r_1/r at l = -1")
        _zero(G[2][2] - (1 + zas[w]) / 4 * G[0][0], "Zaslavskii's p_t = -(1 + w) rho c^2/4")
        _control(G[2][2] - (1 + zas[w]) / 2 * G[0][0], "Zaslavskii's p_t = -(1 + w) rho c^2/2")
        zfar = {**zas, r: sp.Integer(10) ** 4000}
        _control(chart.geo.g[1, 1].subs(zfar) - 1, "Zaslavskii's member flat far away, g_rr -> 1", sp.Float("1e-12"))


def _constant_density(chart):
    P = chart.reader.parameters
    X = chart.symbols
    r = X[1]
    r0, q, a, C = P["r_0"], P["q"], P["a"], P["C"]
    rp = q * r0
    w = -(1 + q + q ** 2) / 3
    kappa = -w
    # Sushkov's (18): b_I = r_0 + (r - r_0)(r^2 + r r_0 + r_0^2)/(3 kappa r_0^2), and r_+ his root (19).
    b = r0 + (r - r0) * (r ** 2 + r * r0 + r0 ** 2) / (3 * kappa * r0 ** 2)
    rng = random.Random(47)
    for _ in range(5):
        at = {r0: _fraction(rng, 2, 40), C: _fraction(rng, 1, 30, 7), X[2]: _fraction(rng, 2, 30, 11),
              X[0]: _fraction(rng, 1, 9)}
        at[q] = 1 + _fraction(rng, 1, 40)
        at[r] = at[r0] + (at[q] - 1) * at[r0] * _fraction(rng, 1, 12)
        at[a] = at[r0] + (at[q] - 1) * at[r0] * sp.Rational(12, 13)
        G = _fluid(chart, at, b, "constant density")
        wat = w.subs(at)
        _zero(G[1][1] + wat * G[0][0], "constant density: p_r = w rho c^2")
        _control(G[1][1] + (wat + sp.Rational(1, 7)) * G[0][0], "constant density: p_r = (w + 1/7) rho c^2")
        # His (16): rho_0 = 1/(8 pi kappa r_0^2), so G^t_t = -1/(kappa r_0^2), and his radial pressure at the
        # throat (12), p_0 = -1/(8 pi r_0^2), so G^r_r = -1/r_0^2 everywhere in the region.
        _zero(G[0][0] + 1 / (kappa.subs(at) * at[r0] ** 2), "constant density: Sushkov's rho_0, his (16)")
        _zero(G[1][1] + 1 / at[r0] ** 2, "constant density: Sushkov's p_0, his (12)")
        _control(G[0][0] + 1 / at[r0] ** 2, "constant density: rho_0 = 1/(8 pi r_0^2), a density with no phantom")
        # His (18) in his factored form, his r_+ of (19) from w, and the flare out b'(r_0) = -1/w.
        rm = -r0 - rp
        _zero((b - (r - (r - r0) * (r - rm) * (rp - r) / (3 * kappa * r0 ** 2))).subs(at), "Sushkov's (18)")
        _zero((rp - r0 / 2 * (sp.sqrt(12 * kappa - 3) - 1)).subs(at), "Sushkov's r_+, his (19)")
        _zero((r * (1 - 1 / chart.geo.g[1, 1]) - b).subs(at), "constant density: g_rr = 1/(1 - b_I/r)")
        _zero(sp.diff(b, r).subs({**at, r: at[r0]}) + 1 / wat, "constant density: b'(r_0) = -1/w")
        _zero((1 / chart.geo.g[1, 1]).subs({**at, r: rp.subs(at)}), "constant density: g^rr = 0 at r = r_+")
        _control((1 / chart.geo.g[1, 1]).subs({**at, r: at[a]}), "constant density: g^rr = 0 at r = a")
        # His (20), (21): e^{2 f} = C Psi(r/r_0) with x_pm = r_pm/r_0 and his exponents 3 kappa x_mp/(1 + 2 x_mp).
        x, xp, xm = at[r] / at[r0], at[q], rm.subs(at) / at[r0]
        k = kappa.subs(at)
        sushkov = (x ** -1 * (xp - x) ** (3 * k * xm / (1 + 2 * xm)) * (x - xm) ** (3 * k * xp / (1 + 2 * xp)))
        _zero(chart.geo.g[0, 0].subs(at) + at[C] * sushkov, "constant density: Sushkov's (20), (21)")
        _control(chart.geo.g[0, 0].subs(at) + at[C] * sushkov * x, "constant density: (20) with Psi times x")
        # The join: C fixed so that -g_tt(a) = 1 - b(a)/a, Schwarzschild's 1 - 2GM/(c^2 a) with 2GM/c^2 = b(a).
        join = {**at, r: at[a]}
        fixed = ((1 - b / r) / (-chart.geo.g[0, 0] / C)).subs(join)
        _zero((-chart.geo.g[0, 0] - (1 - b / r)).subs({**join, C: fixed}), "constant density: the join at r = a")
        _control((-chart.geo.g[0, 0] - (1 - b / r)).subs({**join, C: 1}), "constant density: the join with C = 1")
        _zero(((r - b) * chart.geo.g[1, 1] - r).subs(join), "constant density: g_rr = 1/(1 - 2GM/(c^2 a)) at a")


def _finite_mass(chart):
    P = chart.reader.parameters
    X = chart.symbols
    r = X[1]
    w, r0 = P["w"], P["r_0"]
    b = r0 + r0 / w * (r0 / r - 1)
    rng = random.Random(53)
    for _ in range(5):
        at = {w: -1 - _fraction(rng, 1, 40), r0: _fraction(rng, 2, 40), X[2]: _fraction(rng, 2, 30, 11),
              X[0]: _fraction(rng, 1, 9)}
        at[r] = at[r0] * (1 + _fraction(rng, 1, 60))
        G = _fluid(chart, at, b, "finite mass")
        _zero(G[1][1] + at[w] * G[0][0], "finite mass: p_r = w rho c^2")
        _control(G[1][1] + (at[w] + sp.Rational(1, 7)) * G[0][0], "finite mass: p_r = (w + 1/7) rho c^2")
        # Their U with a = 1/w, (1 + a r_0/r)^(1 - 1/a), and their b.
        aa = 1 / at[w]
        _zero(chart.geo.g[0, 0].subs(at) + (1 + aa * at[r0] / at[r]) ** (1 - 1 / aa), "finite mass: their U")
        _control(chart.geo.g[0, 0].subs(at) + (1 + aa * at[r0] / at[r]) ** (1 + 1 / aa), "finite mass: U^(1 + w)")
        _zero((r * (1 - 1 / chart.geo.g[1, 1]) - b).subs(at), "finite mass: their b")
        _zero((1 / chart.geo.g[1, 1]).subs({**at, r: at[r0]}), "finite mass: g^rr = 0 at the throat")
        _zero(sp.diff(b, r).subs({**at, r: at[r0]}) + 1 / at[w], "finite mass: b'(r_0) = -1/w")
        # Flat far away with 2GM/c^2 = r_0(1 - 1/w) in both g_tt and g_rr.
        far = {**at, r: sp.Integer(10) ** 40}
        mass = at[r0] * (1 - 1 / at[w])
        _zero(((1 + chart.geo.g[0, 0]) * r).subs(far) - mass, "finite mass: 2GM/c^2 in g_tt far away",
              sp.Float("1e-30"))
        _zero(((1 - 1 / chart.geo.g[1, 1]) * r).subs(far) - mass, "finite mass: 2GM/c^2 in g_rr far away",
              sp.Float("1e-30"))
        _control(((1 - 1 / chart.geo.g[1, 1]) * r).subs(far) - at[r0], "finite mass: 2GM/c^2 = r_0 far away",
                 sp.Float("1e-30"))


def chart_check(chart, system):
    {"power_law": _power_law, "constant_density": _constant_density, "finite_mass": _finite_mass}[system](chart)
