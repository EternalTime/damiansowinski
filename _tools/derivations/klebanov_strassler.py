"""The warped throats of Klebanov and Strassler, hep-th/0007191, and of Klebanov and Tseytlin, hep-th/0002159.

Both are metrics of ten dimensions in the signature (-,+,...,+), h^{-1/2} times flat space of four plus h^{1/2}
times a Ricci flat space of six, and both solve the equations of type IIB supergravity with a constant dilaton,
    R_mn = (g_s^2/96) F5_m.... F5_n.... + (1/4)(H3_m.. H3_n.. + g_s^2 F3_m.. F3_n..) - (g_mn/48)(H3^2 + g_s^2 F3^2),
with the fluxes of `smooth_fluxes` and `singular_fluxes` below.

    deformed              Klebanov and Strassler's equations 53, 54 and 71, the six dimensions the deformed conifold,
                          written in angles by Minasian and Tsimpis, hep-th/9911042, equations 4.15 and 4.35;
    klebanov_tseytlin     Klebanov and Tseytlin's equations 6.10 and 6.11 with b_0 = 0, the cone over T^{1,1};
    klebanov_tseytlin_u   the same throat in the coordinate u of their section 5, with u_s = 0 and lengths in units of L.

The angles are those of klebanov_witten.py, (theta, phi, alpha, beta, psi) for (theta_1, phi_1, theta_2, phi_2, psi).
Klebanov and Strassler's K(tau) is written kappa, since K is the Kretschmann scalar, and their epsilon^{2/3} is
the length ell. The warp factor of the smooth throat is an integral, so the chart holds it as a function h(tau) and
no component assumes it; `warp` below is the integral. klebanov_strassler.md beside this file derives every chart
and records every drawing decision.
"""
import itertools
import random

import mpmath as mp
import sympy as sp

METRIC = "klebanov_strassler"
CHARTS = ("deformed", "klebanov_tseytlin", "klebanov_tseytlin_u")
NAMES = {"deformed": "Deformed Conifold", "klebanov_tseytlin": "Klebanov-Tseytlin",
         "klebanov_tseytlin_u": "Klebanov-Tseytlin, Coordinate $u$"}
ANGLES = ["\\theta", "\\phi", "\\alpha", "\\beta", "\\psi"]
COORDS = {"deformed": ["t", "x", "y", "z", "\\tau"] + ANGLES,
          "klebanov_tseytlin": ["t", "x", "y", "z", "r"] + ANGLES,
          "klebanov_tseytlin_u": ["t", "x", "y", "z", "u"] + ANGLES}
KAPPA = "\\kappa = \\dfrac{\\left(\\sinh(2\\tau) - 2\\tau\\right)^{1/3}}{2^{1/3}\\sinh\\tau}"
PARAMETERS = {"deformed": ["\\ell", "h = h(\\tau)", KAPPA],
              "klebanov_tseytlin": ["L", "r_s", "w = \\ln\\dfrac{r}{r_s}"],
              "klebanov_tseytlin_u": ["L", "r_s", "w = \\left(\\dfrac{5u}{3}\\right)^{3/5}"]}
FLAT = "\\left(-<c2>dt^2 + dx^2 + dy^2 + dz^2\\right)"
FIBRE = "\\left(d\\psi + \\cos\\theta\\,d\\phi + \\cos\\alpha\\,d\\beta\\right)^2"
SPHERES = "d\\theta^2 + \\sin^2\\theta\\,d\\phi^2 + d\\alpha^2 + \\sin^2\\alpha\\,d\\beta^2"
BASE = "\\dfrac{1}{9}" + FIBRE + " + \\dfrac{1}{6}\\left(" + SPHERES + "\\right)"
LINES = {
    "deformed": "ds^2 = h^{-1/2}" + FLAT + " + \\dfrac{\\ell^2h^{1/2}\\kappa}{2}\\left(\\dfrac{1}{3\\kappa^3}"
                "\\left(d\\tau^2 + " + FIBRE + "\\right) + \\dfrac{\\cosh\\tau}{2}\\left(" + SPHERES + "\\right)"
                " + \\cos\\psi\\left(d\\theta\\,d\\alpha - \\sin\\theta\\sin\\alpha\\,d\\phi\\,d\\beta\\right)"
                " + \\sin\\psi\\left(\\sin\\theta\\,d\\phi\\,d\\alpha + \\sin\\alpha\\,d\\theta\\,d\\beta\\right)\\right)",
    "klebanov_tseytlin": "ds^2 = \\dfrac{r^2}{L^2w^{1/2}}" + FLAT + " + L^2w^{1/2}\\left(\\dfrac{dr^2}{r^2} + " + BASE + "\\right)",
    "klebanov_tseytlin_u": "ds^2 = \\dfrac{r_s^2e^{2w}}{L^2w^{1/2}}" + FLAT
                           + " + L^2\\left(\\dfrac{du^2}{w^{5/6}} + w^{1/2}\\left(" + BASE + "\\right)\\right)",
}
REALS = [f"{x} \\in (-\\infty, \\infty)" for x in ("t", "x", "y", "z")]
TURNS = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)", "\\alpha \\in [0, \\pi]", "\\beta \\in [0, 2\\pi)", "\\psi \\in [0, 4\\pi)"]
SINGULAR = " \\;\\text{(the singularity)}"
DOMAINS = {
    "deformed": REALS + ["\\tau \\in [0, \\infty)"] + TURNS + ["\\tau = 0 \\;\\text{(the tip, a 3-sphere)}"],
    "klebanov_tseytlin": REALS + ["r \\in (r_s, \\infty)"] + TURNS + ["r \\to r_s" + SINGULAR],
    "klebanov_tseytlin_u": REALS + ["u \\in (0, \\infty)"] + TURNS + ["u \\to 0" + SINGULAR],
}
_DIMS = {"t": "T", "x": "L", "y": "L", "z": "L", "\\tau": "1", "r": "L", "u": "1", "\\ell": "L", "h": "1",
         "\\kappa": "1", "L": "L", "r_s": "L", "w": "1", **{a: "1" for a in ANGLES}}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + [p.split(" = ")[0] for p in PARAMETERS[s]]}
              for s in CHARTS}
HELD = {(METRIC, "deformed"): ("kappa",), (METRIC, "klebanov_tseytlin"): ("w",), (METRIC, "klebanov_tseytlin_u"): ("w",)}
RATES = {(METRIC, "deformed"): {"kappa": {"\\tau": "\\dfrac{2}{3\\kappa^2\\sinh\\tau} - \\kappa\\coth\\tau"}},
         (METRIC, "klebanov_tseytlin"): {"w": {"r": "\\dfrac{1}{r}"}},
         (METRIC, "klebanov_tseytlin_u"): {"w": {"u": "w^{-2/3}"}}}
DIGITS = 30


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


# -- the printing of the smooth chart ----------------------------------------------------------------
#
# The checker hands a value back in e^tau. Each is written in S = sinh tau and C = cosh tau, S^2 = C^2 - 1 taking
# every even power of S, with the trigonometric squares and the slopes of h written whichever way prints shortest:
# h' and h'' as they stand or as S h' and S^2 h''.

def in_hyperbolic(reader):
    tau, kappa = reader.symbol["\\tau"], reader.parameters["kappa"]
    h = reader.parameters["h"]
    angles = [reader.symbol[a] for a in ("\\theta", "\\alpha", "\\psi")]
    S, C, H, k = sp.symbols("_S _C _H _k", positive=True)
    D1, D2, E1, E2 = sp.symbols("_D1 _D2 _E1 _E2", positive=True)
    pair = {a: sp.symbols(f"_s{a} _c{a}") for a in angles}
    slopes = {sp.Derivative(h, tau): D1, sp.Derivative(h, (tau, 2)): D2}
    back = {S: sp.sinh(tau), C: sp.cosh(tau), H: sp.sqrt(h), k: kappa, **{v: key for key, v in slopes.items()}}
    for a, (s, c) in pair.items():
        back.update({s: sp.sin(a), c: sp.cos(a)})

    def reduced(p, choice=(1, 1, 1)):
        p = sp.expand(p)
        if p.has(S):
            p = sp.expand(sp.reduced(p, [S ** 2 - C ** 2 + 1], S, C)[1])
        for a, keep_sine in zip(angles, choice):
            s, c = pair[a]
            if p.has(s) or p.has(c):
                relation, order = (c ** 2 - 1 + s ** 2, (c, s)) if keep_sine else (s ** 2 - 1 + c ** 2, (s, c))
                p = sp.expand(sp.reduced(p, [relation], *order)[1])
        return p

    def attempt(value, lift):
        v = value.subs(slopes).subs(h, H ** 2).subs(kappa, k)
        if lift:
            v = v.subs({D1: E1 / S, D2: E2 / S ** 2})
        for a, (s, c) in pair.items():
            v = v.subs({sp.sin(a): s, sp.cos(a): c})
        wave = lambda e: isinstance(e, sp.exp) and sp.expand(e.args[0] / tau).is_Integer  # noqa: E731
        num, den = (side.replace(wave, lambda e: (S + C) ** sp.expand(e.args[0] / tau)) for side in sp.fraction(sp.together(v)))
        num, den = (reduced(side) for side in sp.fraction(sp.together(num / den)))
        if den.has(S):
            flip = den.subs(S, -S)
            num, den = reduced(num * flip), reduced(den * flip)
        even, odd = num.subs(S, 0), sp.expand((num - num.subs(S, 0)) / S)
        if even != 0 and odd != 0:
            return None
        whole = [sp.factor(sp.cancel(reduced(odd if odd != 0 else even, choice) / den))
                 for choice in itertools.product((1, 0), repeat=3)]
        best = min(whole, key=lambda f: len(str(f)))
        powers, parts = {C - 1: 0, C + 1: 0}, []
        for f in sp.Mul.make_args(best):
            base, m = (f.base, f.exp) if f.is_Pow else (f, 1)
            if base in powers:
                powers[base] += m
            else:
                # A common power of S among the terms of a sum joins the factors in front.
                base = sp.expand(base.subs({E1: S * D1, E2: S ** 2 * D2}))
                if base.is_Add:
                    common = min(t.as_powers_dict().get(S, 0) for t in base.args)
                    parts.append(S ** (common * m))
                    base = sp.expand(base / S ** common)
                parts.append(base ** m)
        if powers[C - 1] != powers[C + 1]:
            raise ValueError(f"{METRIC}: {value} holds a half of sinh squared")
        out = sp.Mul(*parts, S ** (2 * powers[C + 1] + (1 if odd != 0 else 0)))
        return len(str(out)), out.subs(back)

    def pretty(value):
        value = sp.sympify(value)
        tries = [attempt(value, lift) for lift in ((False, True) if value.has(sp.Derivative) else (False,))]
        return min((t for t in tries if t), key=lambda t: t[0])[1]
    return pretty


def chart_spec(system):
    import verify_metrics as vm

    coords, parameters, key = COORDS[system], PARAMETERS[system], (METRIC, system)
    probe = vm.Reader(coords, parameters, (), held=HELD[key], rates=RATES[key])
    P = probe.parameters
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": parameters, "line_element": LINES[system].replace("<c2>", "c^2")},
            "chart_line_element": LINES[system].replace("<c2>", ""),
            "reduce": lambda value: vm.norm(probe.by_rates(value)),
            "check": lambda chart: chart_check(chart, system, probe)}
    if system == "deformed":
        tau = probe.symbol["\\tau"]
        cosh = sp.cosh(tau)
        spec["pretty"] = in_hyperbolic(probe)
        spec["kretschmann"] = (
            "\\dfrac{64\\left(108\\kappa^{12}\\cosh^2\\tau + 27\\kappa^{12} - 90\\kappa^9\\cosh\\tau"
            " + 42\\kappa^6\\cosh^2\\tau - 12\\kappa^6 - 80\\kappa^3\\cosh\\tau + 40\\right)}{3\\ell^4h\\kappa^8\\sinh^4\\tau}"
            " + \\dfrac{\\left(h'\\right)^2\\left(144\\kappa^6\\cosh^2\\tau + 72\\kappa^6 - 192\\kappa^3\\cosh\\tau + 112\\right)}"
            "{\\ell^4h^3\\kappa^2\\sinh^2\\tau}"
            " + \\dfrac{24\\kappa h'h''\\left(5 - 6\\kappa^3\\cosh\\tau\\right)}{\\ell^4h^3\\sinh\\tau}"
            " + \\dfrac{81\\kappa^4\\left(h''\\right)^2}{\\ell^4h^3}"
            " + \\dfrac{24\\kappa\\left(h'\\right)^3\\left(9\\kappa^3\\cosh\\tau - 5\\right)}{\\ell^4h^4\\sinh\\tau}"
            " - \\dfrac{198\\kappa^4\\left(h'\\right)^2h''}{\\ell^4h^4} + \\dfrac{585\\kappa^4\\left(h'\\right)^4}{4\\ell^4h^5}")
        spec["printer"] = {"primed": ["h"], "lead": [P["ell"], P["h"], P["kappa"], cosh],
                           "factors": [P["ell"], P["h"], P["kappa"]]}
        return spec
    first = probe.symbol[coords[4]]
    lead = [first, P["r_s"], P["L"]] if system == "klebanov_tseytlin" else [P["r_s"], P["L"]]
    spec["printer"] = {"lead": lead + [P["w"]], "factors": lead + [P["w"]]}
    spec["ricci_scalar"] = "\\dfrac{2}{L^2w^{3/2}}"
    return spec


# -- the solutions -----------------------------------------------------------------------------------

def integral(tau):
    """Klebanov and Strassler's I(tau), equation 90: the warp factor is 2^{2/3} (g_s M alpha')^2 epsilon^{-8/3} I."""
    f = lambda x: (x * mp.coth(x) - 1) / mp.sinh(x) ** 2 * (mp.sinh(2 * x) - 2 * x) ** (mp.mpf(1) / 3)  # noqa: E731
    return mp.quad(f, [tau, tau + 1, tau + 4, tau + 12, tau + 60])


def integrand(tau):
    """-dI/dtau."""
    return (tau * mp.coth(tau) - 1) / mp.sinh(tau) ** 2 * (mp.sinh(2 * tau) - 2 * tau) ** (mp.mpf(1) / 3)


def frame(point):
    """The one-forms g^1, ..., g^5 of Klebanov and Strassler's equation 4 on the ten coordinate differentials, at a point."""
    theta, _, alpha, _, psi = point[5:]
    e = lambda i: sp.Matrix([1 if j == i else 0 for j in range(10)])  # noqa: E731
    one, two = -sp.sin(theta) * e(6), e(5)
    three = sp.cos(psi) * sp.sin(alpha) * e(8) - sp.sin(psi) * e(7)
    four = sp.sin(psi) * sp.sin(alpha) * e(8) + sp.cos(psi) * e(7)
    five = e(9) + sp.cos(theta) * e(6) + sp.cos(alpha) * e(8)
    r2 = sp.sqrt(2)
    return [(one - three) / r2, (two - four) / r2, (one + three) / r2, (two + four) / r2, five]


def _wedge(*forms):
    """The antisymmetric tensor of a wedge of one-forms, as an array."""
    import numpy as np
    out = 0
    for p in itertools.permutations(range(len(forms))):
        sign = (-1) ** sum(p[j] > p[i] for i in range(len(p)) for j in range(i))
        term = forms[p[0]]
        for i in p[1:]:
            term = np.multiply.outer(term, forms[i])
        out = out + sign * term
    return out


def smooth_fluxes(G, tau, kappa, h):
    """The 3-forms, and the two halves of the 5-form, of Herzog, Klebanov and Ouyang, hep-th/0205100, equations 103 to
    108, at g_s = 1, M alpha' = 2 and epsilon = 1, with G the one-forms g^1, ..., g^5 and 1, dtau the array of dtau."""
    import numpy as np
    G1, G2, G3, G4, G5 = G
    X = np.eye(10)
    dT = X[4]
    u = mp.mpf(tau)
    F = lambda q: (mp.sinh(q) - q) / (2 * mp.sinh(q))  # noqa: E731
    f = lambda q: (q * mp.coth(q) - 1) / (2 * mp.sinh(q)) * (mp.cosh(q) - 1)  # noqa: E731
    k = lambda q: (q * mp.coth(q) - 1) / (2 * mp.sinh(q)) * (mp.cosh(q) + 1)  # noqa: E731
    slope = lambda g: float(mp.diff(g, u))  # noqa: E731
    Fv, fv, kv = (float(g(u)) for g in (F, f, k))
    F3 = (1 - Fv) * _wedge(G5, G3, G4) + Fv * _wedge(G5, G1, G2) + slope(F) * (_wedge(dT, G1, G3) + _wedge(dT, G2, G4))
    H3 = (slope(f) * _wedge(dT, G1, G2) + slope(k) * _wedge(dT, G3, G4)
          + (kv - fv) / 2 * (_wedge(G5, G1, G3) + _wedge(G5, G2, G4)))
    ell = fv * (1 - Fv) + kv * Fv
    F5 = ell * _wedge(G1, G2, G3, G4, G5) + 16 * ell / (kappa ** 2 * h ** 2 * float(mp.sinh(u)) ** 2) * _wedge(*X[:5])
    return F3, H3, F5


def singular_fluxes(G, r, L, w):
    """Klebanov and Tseytlin's fluxes as Herzog, Klebanov and Ouyang write them, equations 39 to 42 and 52, at g_s = 1 and
    M alpha' = m with L^2 = 9m/(2 sqrt 2), the 5-form the one of h = L^4 w/r^4: d(1/h) ^ dx^0 ^ ... ^ dx^3 and its dual."""
    import numpy as np
    G1, G2, G3, G4, G5 = G
    X = np.eye(10)
    m = 2 * np.sqrt(2) * L ** 2 / 9
    F3 = m / 2 * (_wedge(G5, G1, G2) + _wedge(G5, G3, G4)) / 2
    H3 = 3 * m / (2 * r) * (_wedge(X[4], G1, G2) + _wedge(X[4], G3, G4)) / 2
    h = L ** 4 * w / r ** 4
    slope = L ** 4 * (1 - 4 * w) / r ** 5
    # F5 = d(1/h) ^ dx^0 ^ ... ^ dx^3 and its dual, which is r^5 h' times the volume form of T^{1,1}, g^1 ... g^5 / 108.
    F5 = -slope / h ** 2 * _wedge(X[4], *X[:4]) + r ** 5 * slope / 108 * _wedge(G1, G2, G3, G4, G5)
    return F3, H3, F5


def einstein_residual(g, ricci, fluxes):
    """The largest departure of R_mn from the stress of the fluxes, and the squares H^2, F^2 and F.H, at g_s = 1."""
    import numpy as np
    F3, H3, F5 = fluxes
    up = np.linalg.inv(g)

    def square(A, B):
        p = A.ndim
        raised = B
        for i in range(1, p):
            raised = np.moveaxis(np.tensordot(up, raised, axes=(1, i)), 0, i)
        return np.tensordot(A, raised, axes=(list(range(1, p)), list(range(1, p))))

    FF, HH, FH, five = square(F3, F3), square(H3, H3), square(F3, H3), square(F5, F5)
    trace = lambda A: float(np.einsum("ab,ab", up, A))  # noqa: E731
    want = five / 96 + (HH + FF) / 4 - g * (trace(HH) + trace(FF)) / 48
    return float(abs(ricci - want).max() / abs(ricci).max()), trace(HH), trace(FF), trace(FH)


# -- the checks --------------------------------------------------------------------------------------

def _near(value, what, tolerance=1e-10):
    if abs(value) > tolerance:
        raise AssertionError(f"{METRIC}: {what} fails, by {abs(value)}")


def _points(count, seed=2000):
    rng = random.Random(seed)
    for _ in range(count):
        yield lambda low, high, d=13: sp.Rational(rng.randint(low, high), d)


def _floats(matrix, at, probe):
    import numpy as np
    n = 10
    return np.array([[float(sp.N(probe.by_rates(sp.sympify(matrix[i][j])).xreplace(at), DIGITS)) for j in range(n)]
                     for i in range(n)])


def chart_check(chart, system, probe):
    """The chart's geometry is built with its names' slopes written out after every product, and held at points."""
    import numpy as np
    import verify_metrics as vm

    chart.geo = vm.Geometry(chart.geo.g, chart.symbols, 10 ** 6, settle=lambda e: vm.norm(probe.by_rates(e)))
    P, X = probe.parameters, chart.symbols
    ricci = chart.geo.ricci_ll()
    g = [[chart.geo.g[i, j] for j in range(10)] for i in range(10)]
    for k, draw in enumerate(_points(3)):
        point = {X[i]: draw(4, 30, 17) for i in range(10)}
        angles = [point[X[i]] for i in range(10)]
        G = [np.array([float(v) for v in form]) for form in frame(angles)]
        if system == "deformed":
            tau = draw(5, 30)
            point[X[4]] = tau
            # M alpha' = 2, epsilon = 1, g_s = 1: h = 4 2^{2/3} I.
            scale = 4 * 2 ** (mp.mpf(2) / 3)
            t = mp.mpf(tau.p) / tau.q
            warp = [scale * integral(t), -scale * integrand(t), -scale * mp.diff(integrand, t)]
            warp = [sp.Float(v, DIGITS) for v in warp]
            kappa = sp.N(probe.held[P["kappa"]].subs(X[4], tau), DIGITS)
            at = {**point, P["ell"]: sp.Integer(1), P["kappa"]: kappa, probe.c: sp.Integer(1)}
            h = P["h"]
            at.update({sp.Derivative(h, (X[4], 2)): warp[2], sp.Derivative(h, X[4]): warp[1], h: warp[0]})
            gv, rv = _floats(g, at, probe), _floats(ricci, at, probe)
            K, H = float(kappa), float(warp[0])
            six = K / 2 * ((np.outer(np.eye(10)[4], np.eye(10)[4]) + np.outer(G[4], G[4])) / (3 * K ** 3)
                           + np.cosh(float(tau) / 2) ** 2 * (np.outer(G[2], G[2]) + np.outer(G[3], G[3]))
                           + np.sinh(float(tau) / 2) ** 2 * (np.outer(G[0], G[0]) + np.outer(G[1], G[1])))
            whole = np.diag([-1, 1, 1, 1] + [0] * 6) / np.sqrt(H) + np.sqrt(H) * six
            _near(abs(gv - whole).max(), "deformed: the metric of Klebanov and Strassler's one-forms")
            flat = {**at, sp.Derivative(h, (X[4], 2)): sp.Integer(0), sp.Derivative(h, X[4]): sp.Integer(0)}
            _near(abs(_floats(ricci, flat, probe)).max(), "deformed: the six dimensions are Ricci flat")
            fluxes = smooth_fluxes(G, t, K, H)
            # The check can fail: the Ricci tensor of the warped space is not zero.
            if abs(rv).max() < 1e-3:
                raise AssertionError(f"{METRIC}: deformed: the point has no curvature to check")
            slope = sp.diff(probe.held[P["kappa"]], X[4]) - probe(RATES[(METRIC, system)]["kappa"]["\\tau"]).subs(
                P["kappa"], probe.held[P["kappa"]])
            _near(abs(complex(sp.N(slope.subs(X[4], tau), DIGITS))), "deformed: the slope of kappa", 1e-20)
        else:
            w, L, rs = draw(5, 30), draw(9, 30), draw(9, 30)
            r = rs * sp.exp(w)
            first = r if system == "klebanov_tseytlin" else sp.Rational(3, 5) * w ** sp.Rational(5, 3)
            at = {**point, X[4]: first, P["w"]: w, P["L"]: L, P["r_s"]: rs, probe.c: sp.Integer(1)}
            gv, rv = _floats(g, at, probe), _floats(ricci, at, probe)
            # dr = r dw, and along u dw = w^{-2/3} du, so the u chart is the r chart pulled back.
            J = np.eye(10)
            J[4, 4] = 1 if system == "klebanov_tseytlin" else float(r * w ** sp.Rational(-2, 3))
            rf, Lf, wf = float(r), float(L), float(w)
            h = Lf ** 4 * wf / rf ** 4
            base = np.outer(G[4], G[4]) / 9 + sum(np.outer(v, v) for v in G[:4]) / 6
            whole = np.diag([-1, 1, 1, 1] + [0] * 6) / np.sqrt(h) + np.sqrt(h) * (
                np.outer(np.eye(10)[4], np.eye(10)[4]) + rf ** 2 * base)
            _near(abs(gv - J @ whole @ J).max() / abs(gv).max(), f"{system}: the metric of Klebanov and Tseytlin")
            fluxes = tuple(_pull(A, J) for A in singular_fluxes(G, rf, Lf, wf))
            scalar = float(sp.N(probe.by_rates(chart.geo.ricci_scalar()).xreplace(at), DIGITS))
            _near(scalar - 2 / (Lf ** 2 * wf ** 1.5), f"{system}: Klebanov and Tseytlin's equation 6.13")
            slope = sp.diff(probe.held[P["w"]], X[4]) - probe(RATES[(METRIC, system)]["w"][COORDS[system][4]]).subs(
                P["w"], probe.held[P["w"]])
            _near(abs(complex(sp.N(slope.subs({X[4]: first, P["r_s"]: rs}), DIGITS))), f"{system}: the slope of w", 1e-20)
        residual, H2, F2, FH = einstein_residual(gv, rv, fluxes)
        _near(residual, f"{system}: the Einstein equations of type IIB supergravity", 1e-9)
        _near((H2 - F2) / F2, f"{system}: H^2 = g_s^2 F^2, which a constant dilaton asks for", 1e-9)
        _near(FH / F2, f"{system}: F.H = 0, which a constant axion asks for", 1e-9)


def _pull(A, J):
    """A form's components along the chart's coordinates, with J diagonal."""
    import numpy as np
    for axis in range(A.ndim):
        A = np.moveaxis(np.tensordot(J, A, axes=(0, axis)), 0, axis)
    return A
