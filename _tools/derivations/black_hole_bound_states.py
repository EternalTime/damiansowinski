"""Bound states of black holes: Denef, JHEP 08 (2000) 050, hep-th/0005049\\; and Bates and Denef, JHEP 11 (2011) 127,
hep-th/0304094, whose equation numbers are used throughout.

Every chart is in the signature (-,+,+,+), with lengths in Planck lengths and the metric

    ds^2 = -(c dt + omega)^2/Sigma + Sigma dx.dx,

Bates and Denef's (3.4) with e^(-2U) = Sigma. Their theory is the diagonal six-torus, one complex scalar field tau = b + i a and
charges (u, q, p, v) of the D0, D2, D4 and D6 branes, with Sigma^2 the quartic (4.10) of the harmonic functions (4.12):

    cylindrical  two centres on the axis, Sigma and omega free functions of rho and z\\;
    spherical    the same in spherical coordinates about the midpoint, their (4.19) to (4.21)\\;
    single_hole  one hole of the charges u and p, section 4.2's D0-D4 hole.

black_hole_bound_states.md beside this file derives every chart, says which equations of the preprint are misprinted, and
records every drawing decision.
"""
import sympy as sp

METRIC = "black_hole_bound_states"
CHARTS = ("cylindrical", "spherical", "single_hole")
NAMES = {"cylindrical": "Cylindrical", "spherical": "Spherical, about the Midpoint", "single_hole": "Single Hole"}
COORDS = {"cylindrical": ["t", "\\rho", "\\phi", "z"], "spherical": ["t", "r", "\\theta", "\\phi"],
          "single_hole": ["t", "r", "\\theta", "\\phi"]}
PARAMETERS = {"cylindrical": ["\\Sigma = \\Sigma(\\rho,z)", "\\omega = \\omega(\\rho,z)"],
              "spherical": ["\\Sigma = \\Sigma(r,\\theta)", "\\omega = \\omega(r,\\theta)"],
              "single_hole": ["r_u", "r_p", "H_u = 1 + \\dfrac{r_u}{r}", "H_p = 1 + \\dfrac{r_p}{r}"]}
SPHERE = "\\left(dr^2 + r^2d\\theta^2 + r^2\\sin^2\\theta\\,d\\phi^2\\right)"
LINES = {
    "cylindrical": "ds^2 = -\\dfrac{\\left(<c>dt + \\omega\\,d\\phi\\right)^2}{\\Sigma}"
                   " + \\Sigma\\left(d\\rho^2 + \\rho^2d\\phi^2 + dz^2\\right)",
    "spherical": "ds^2 = -\\dfrac{\\left(<c>dt + \\omega\\,d\\phi\\right)^2}{\\Sigma} + \\Sigma" + SPHERE,
    "single_hole": "ds^2 = -\\dfrac{<c2>dt^2}{\\sqrt{H_u\\,H_p^3}} + \\sqrt{H_u\\,H_p^3}" + SPHERE,
}
REALS = " \\in (-\\infty, \\infty)"
DOMAINS = {
    "cylindrical": ["t" + REALS, "\\rho \\in [0, \\infty)", "\\phi \\in [0, 2\\pi)", "z" + REALS,
                    "\\rho = 0,\\; z = \\pm l \\;\\text{(the horizons)}"],
    "spherical": ["t" + REALS, "r \\in [0, \\infty)", "\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)",
                  "r = l,\\; \\theta = 0, \\pi \\;\\text{(the horizons)}"],
    "single_hole": ["t" + REALS, "r \\in (0, \\infty)", "\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)",
                    "r = 0 \\;\\text{(the horizon)}"],
}
_DIMS = {"t": "T", "\\rho": "L", "r": "L", "\\theta": "1", "\\phi": "1", "z": "L", "\\Sigma": "1", "\\omega": "L",
         "r_u": "L", "r_p": "L", "H_u": "1", "H_p": "1"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
HELD = {(METRIC, "single_hole"): ("H_u", "H_p")}
RATES = {(METRIC, "single_hole"): {name: {"r": "-\\dfrac{%s - 1}{r}" % name} for name in ("H_u", "H_p")}}
DIGITS = 30
TOLERANCE = sp.Float("1e-16")


# -- the solution -----------------------------------------------------------------------------------
#
# G = c = 1 and the Planck length the unit. Centre 1 is at z = -l and centre 2 at z = +l.

GAMMA_1, GAMMA_2 = (4, 0, 1, 0), (0, 1, 0, 4)          # (u, q, p, v)\\; the preprint prints (0, 4, 0, 1) for the second
TAU = (1, sp.Rational(1, 4))                           # b and a far away


def product(A, B):
    """Dirac's product <A, B> of two charges, the form of section 2.2's period vector (1, 3 tau, -3 tau^2, -tau^3)."""
    return A[0] * B[3] - 3 * A[1] * B[2] + 3 * A[2] * B[1] - A[3] * B[0]


def quartic(Q):
    """(4.10), the square of Sigma."""
    u, q, p, v = Q
    return 3 * p ** 2 * q ** 2 + 4 * p ** 3 * u + 4 * q ** 3 * v + 6 * u * q * p * v - u ** 2 * v ** 2


def period(Q, tau):
    """u + 3 q tau - 3 p tau^2 - v tau^3, the central charge before normalisation."""
    return Q[0] + 3 * Q[1] * tau - 3 * Q[2] * tau ** 2 - Q[3] * tau ** 3


class Pair:
    """Two centres with every number exact in sympy: `c` the constants of (4.14), `kappa` the product, `l` half the
    separation of (3.10), `mass` the modulus of the central charge and `masses` those of the two holes."""

    def __init__(self, first=GAMMA_1, second=GAMMA_2, tau=TAU):
        b, a = (sp.Rational(x) for x in tau)
        self.gammas, self.tau = (first, second), (b, a)
        t = b + sp.I * a
        total = [x + y for x, y in zip(first, second)]
        X = [sp.expand(period(Q, t)) for Q in (first, second, total)]
        norm = 1 / sp.sqrt(8 * a ** 3)
        size = [sp.sqrt(sp.expand(x * sp.conjugate(x))) for x in X]
        self.masses, self.mass = [norm * s for s in size[:2]], norm * size[2]
        turn = sp.conjugate(X[2]) / size[2]
        powers = [t ** 3, -t ** 2, -t, sp.Integer(1)]
        self.c = [sp.radsimp(2 * norm * sp.im(sp.expand(turn * x))) for x in powers]
        self.kappa = product(first, second)
        self.l = sp.radsimp(self.kappa / (4 * norm * sp.im(sp.expand(turn * X[0]))))

    def harmonic(self, r1, r2):
        """(4.12) and (4.13), the four harmonic functions."""
        return [x / r1 + y / r2 - c for x, y, c in zip(*self.gammas, self.c)]

    def radii(self, rho, z):
        return sp.sqrt(rho ** 2 + (z + self.l) ** 2), sp.sqrt(rho ** 2 + (z - self.l) ** 2)

    def sigma(self, rho, z):
        return sp.sqrt(quartic(self.harmonic(*self.radii(rho, z))))

    def omega(self, rho, z):
        """(4.21)."""
        r1, r2 = self.radii(rho, z)
        l = self.l
        return self.kappa / (2 * l) * ((l ** 2 - rho ** 2 - z ** 2) / (r1 * r2) + 1 - (z + l) / r1 + (z - l) / r2)


# -- the field equations ----------------------------------------------------------------------------

class Numeric:
    """The pair in mpmath, with the metric, the scalar field and the four Maxwell fields of Denef's (3.5) and (3.8): the Ricci
    tensor the fields ask for."""

    def __init__(self, pair):
        import mpmath as mp
        self.mp, self.pair = mp, pair
        self.l = mp.mpf(sp.N(pair.l, 60))
        self.c = [mp.mpf(sp.N(x, 60)) for x in pair.c]

    def radii(self, rho, z):
        mp = self.mp
        return mp.sqrt(rho ** 2 + (z + self.l) ** 2), mp.sqrt(rho ** 2 + (z - self.l) ** 2)

    def harmonic(self, rho, z):
        r1, r2 = self.radii(rho, z)
        g1, g2 = self.pair.gammas
        return [x / r1 + y / r2 - c for x, y, c in zip(g1, g2, self.c)]

    def sigma(self, rho, z):
        return self.mp.sqrt(quartic(self.harmonic(rho, z)))

    def omega(self, rho, z):
        r1, r2 = self.radii(rho, z)
        l = self.l
        return self.pair.kappa / (2 * l) * ((l ** 2 - rho ** 2 - z ** 2) / (r1 * r2) + 1 - (z + l) / r1 + (z - l) / r2)

    def scalar(self, rho, z):
        """(4.11)."""
        u, q, p, v = self.harmonic(rho, z)
        return (p * q - u * v + 1j * self.sigma(rho, z)) / (2 * (p ** 2 + q * v))

    def _periods(self, tau):
        mp = self.mp
        a = tau.imag
        norm = 1 / mp.sqrt(8 * a ** 3)
        Z = [norm * x for x in (mp.mpc(1), 3 * tau, -3 * tau ** 2, -tau ** 3)]
        d = (mp.mpc(0), mp.mpc(3), -6 * tau, -3 * tau ** 2)
        D = [norm * (y + 3j / (2 * a) * x / norm) for x, y in zip(Z, d)]
        return Z, D

    def potential(self, A, m, rho, z):
        """The A-th field's component along t (m = 0) or phi (m = 2)."""
        mp = self.mp
        Z, _ = self._periods(self.scalar(rho, z))
        turn = mp.expjpi(-mp.arg(sum(h * x for h, x in zip(self.harmonic(rho, z), Z))) / mp.pi)
        omega = [turn * x for x in (-Z[3], Z[2] / 3, -Z[1] / 3, Z[0])]
        time = 2 / mp.sqrt(self.sigma(rho, z)) * omega[A].real
        if m == 0:
            return time
        r1, r2 = self.radii(rho, z)
        g1, g2 = self.pair.gammas
        return time * self.omega(rho, z) + (z + self.l) / r1 * g1[A] + (z - self.l) / r2 * g2[A]

    def metric(self, rho, z):
        mp = self.mp
        S, w = self.sigma(rho, z), self.omega(rho, z)
        g = mp.matrix(4, 4)
        g[0, 0], g[0, 2], g[2, 0] = -1 / S, -w / S, -w / S
        g[2, 2], g[1, 1], g[3, 3] = S * rho ** 2 - w ** 2 / S, S, S
        return g

    def ricci(self, rho, z):
        """1/2 M_AB F^A_mr F^B_n^r + 3/(2 a^2) Re(d_m tau d_n conj tau), the sources of Einstein's equations."""
        mp, R = self.mp, range(4)
        g = self.metric(rho, z)
        gi = mp.inverse(g)
        tau = self.scalar(rho, z)
        Z, D = self._periods(tau)
        M = [[2 * (Z[A] * mp.conj(Z[B]) + 4 * tau.imag ** 2 / 3 * D[A] * mp.conj(D[B])).real for B in R] for A in R]
        F = [[[mp.mpf(0)] * 4 for _ in R] for _ in R]
        dt = {1: mp.diff(lambda x: self.scalar(x, z), rho), 3: mp.diff(lambda y: self.scalar(rho, y), z)}
        for A in R:
            for m in (0, 2):
                for k in (1, 3):
                    v = mp.diff(lambda x: self.potential(A, m, x, z), rho) if k == 1 else mp.diff(lambda y: self.potential(A, m, rho, y), z)
                    F[A][k][m], F[A][m][k] = v, -v
        out = mp.matrix(4, 4)
        for m in R:
            for n in R:
                v = sum(M[A][B] * F[A][m][r] * F[B][n][s] * gi[r, s] for A in R for B in R for r in R for s in R
                        if F[A][m][r] and F[B][n][s] and M[A][B]) / 2
                if m in dt and n in dt:
                    v += mp.mpf(3) / (2 * tau.imag ** 2) * (dt[m] * mp.conj(dt[n])).real
                out[m, n] = v
        return out


# -- the charts ---------------------------------------------------------------------------------------

def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    import chart_printer as cp
    import verify_metrics as vm

    key = (METRIC, system)
    coords, parameters = COORDS[system], PARAMETERS[system]
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": parameters,
                       "line_element": LINES[system].replace("<c2>", "c^2").replace("<c>", "c\\,")},
            "chart_line_element": LINES[system].replace("<c2>", "").replace("<c>", ""),
            "check": lambda chart: chart_check(chart, system)}
    probe = vm.Reader(coords, parameters, (), held=vm.HELD.get(key, ()), rates=vm.RATES.get(key))
    if system == "single_hole":
        r = probe.symbol["r"]
        H = [probe.parameters["H_u"], probe.parameters["H_p"]]
        spec["printer"] = {"lead": H + [r], "factors": [r] + H, "flip": False}
        spec["reduce"] = lambda value: vm.norm(probe.by_rates(value))
        return spec
    S = probe.parameters["Sigma"] if "Sigma" in probe.parameters else probe.parameters["\\Sigma"]
    spec["printer"] = {"lead": [S], "flip": False, "collect": lambda poly, printer: cp.collect_by(poly, [S], printer)}
    return spec


# -- the checks ---------------------------------------------------------------------------------------

def _zero(value, what, tolerance=TOLERANCE):
    size = abs(complex(sp.N(value, DIGITS)))
    if size > tolerance:
        raise AssertionError(f"{METRIC}: {what} fails, by {size}")


def _numbers(expression, functions, at, derivatives=None):
    """`expression` at a point, with each free function and its derivatives replaced by numbers."""
    import mpmath as mp
    swaps = {}
    for d in expression.atoms(sp.Derivative):
        swaps[d] = sp.Float(derivatives(d), 40)
    out = expression.xreplace(swaps)
    for f, value in functions.items():
        out = out.xreplace({f: sp.Float(value, 40)})
    return out.subs(at)


def _on_the_pair(chart, system):
    """The chart's Einstein tensor with Sigma and omega those of the example, at three points, is the stress of the fields."""
    import mpmath as mp
    mp.mp.dps = 34
    pair = Pair()
    num = Numeric(pair)
    P, X = chart.reader.parameters, chart.symbols
    S, w = P.get("\\Sigma", P.get("Sigma")), P.get("\\omega", P.get("omega"))
    lower = chart.geo.einstein_ll()
    ginv = chart.geo.ginv
    if system == "cylindrical":
        def place(a, b):
            return a, b
    else:
        def place(a, b):
            return a * mp.sin(b), a * mp.cos(b)
    x, y = (X[1], X[3]) if system == "cylindrical" else (X[1], X[2])
    for a, b in ((mp.mpf("1.3"), mp.mpf("0.7")), (mp.mpf("0.6"), mp.mpf("2.5")), (mp.mpf("4.1"), mp.mpf("1.1"))):
        def number(d):
            f = num.sigma if d.expr == S else num.omega
            order = {x: 0, y: 0}
            for var, k in d.variable_count:
                order[var] += int(k)
            return mp.diff(lambda i, j: f(*place(i, j)), (a, b), (order[x], order[y]))
        at = {x: sp.Float(a, 40), y: sp.Float(b, 40)}
        functions = {S: num.sigma(*place(a, b)), w: num.omega(*place(a, b))}
        rho, z = place(a, b)
        ric = num.ricci(rho, z)
        g = sp.Matrix(4, 4, lambda i, j: _numbers(sp.sympify(chart.geo.g[i, j]), functions, at, number))
        gi = g.inv()
        # the stress in this chart's coordinates
        if system == "cylindrical":
            J = sp.eye(4)
        else:
            J = sp.Matrix([[1, 0, 0, 0], [0, sp.sin(b), a * sp.cos(b), 0], [0, 0, 0, 1], [0, sp.cos(b), -a * sp.sin(b), 0]])
        want = J.T * sp.Matrix(4, 4, lambda i, j: sp.Float(ric[i, j], 40)) * J
        trace = sum(gi[i, j] * want[j, i] for i in range(4) for j in range(4))
        for i in range(4):
            for j in range(4):
                got = _numbers(sp.sympify(lower[i][j]), functions, at, number)
                _zero(got - (want[i, j] - trace * g[i, j] / 2), f"{system}: G_{i}{j} is the fields' stress")


def chart_check(chart, system):
    X, P = chart.symbols, chart.reader.parameters
    if system in ("cylindrical", "spherical"):
        _on_the_pair(chart, system)
        return
    # One hole: the published chart of string_bh_three_four_charges at three equal charges, and the cylindrical chart with no omega.
    import rg_improved_black_hole as rg
    reader, matrix, (t, rr, th, ph) = rg.published("string_bh_three_four_charges", "four_extreme")
    Q = reader.parameters
    r, theta = X[1], X[2]
    for k in (sp.Rational(3, 2), sp.Rational(5, 7), sp.Integer(4)):
        ru, rp, at_r, at_th = sp.Rational(5, 3), sp.Rational(7, 4), k, sp.Rational(3, 4)
        there = {Q["r_1"]: ru, Q["r_2"]: rp, Q["r_3"]: rp, Q["r_4"]: rp, rr: at_r, th: at_th}
        for name, value in Q.items():
            if name.startswith("H_"):
                there[value] = 1 + (ru if name == "H_1" else rp) / at_r
        here = {P["r_u"]: ru, P["r_p"]: rp, r: at_r, theta: at_th, P["H_u"]: 1 + ru / at_r, P["H_p"]: 1 + rp / at_r}
        for i in range(4):
            for j in range(4):
                _zero(matrix[i, j].subs(there) - chart.geo.g[i, j].subs(here), f"single_hole: the four charge hole, slot {i}{j}")
    # Bates and Denef's D0-D4 hole: Sigma = 2 sqrt(p^3 u), p = p/r + 1/sqrt(2a), u = u/r + sqrt(a^3/2).
    for a, up, pp, at_r in ((sp.Rational(3, 2), 2, 5, sp.Rational(7, 3)), (sp.Rational(1, 4), 4, 1, sp.Rational(2, 5))):
        u, p = up / at_r + sp.sqrt(a ** 3 / 2), pp / at_r + 1 / sp.sqrt(2 * a)
        ru, rp = up * sp.sqrt(2 / a ** 3), pp * sp.sqrt(2 * a)
        _zero(sp.N(2 * sp.sqrt(p ** 3 * u) - sp.sqrt((1 + ru / at_r) * (1 + rp / at_r) ** 3), 40), "single_hole: Sigma = 2 sqrt(p^3 u)")
