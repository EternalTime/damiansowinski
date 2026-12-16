"""The charts of the fluid/gravity correspondence: the black brane of anti-de Sitter space of five dimensions
in the ingoing coordinates of Bhattacharyya, Hubeny, Minwalla and Rangamani, JHEP 02 (2008) 045,
arXiv:0712.2456, their (2.1) to (2.5), (4.20), (4.22) to (4.24), with the radius L of anti-de Sitter space
restored as an overall factor (they set L = 1) and every coordinate a pure number in units of L:

    moving_brane  ds^2/L^2 = -2 u_mu dx^mu dr - r^2 f(br) u_mu u_nu dx^mu dx^nu + r^2 P_mu nu dx^mu dx^nu,
                  f(r) = 1 - 1/r^4, P = eta + u u, for the brane moving along x with the rapidity zeta,
                  u^mu = (cosh zeta, sinh zeta, 0, 0), their gamma(1, beta) with beta = tanh zeta:
                  ds^2/L^2 = 2 dr (cosh zeta dv - sinh zeta dx) - r^2 dv^2 + r^2 dx_i^2
                             + (cosh zeta dv - sinh zeta dx)^2/(b^4 r^2),
                  an exact solution of R_MN = -(4/L^2) g_MN;
    shear_flow    their first order metric (4.24) for the shear flow u^mu = (1, a y, 0, 0) of constant b,
                  to first order in a: (4.24) has, beside the terms of the moving brane, 2 r^2 b F(br) sigma dx dx,
                  sigma_xy = a/2, and nothing from the expansion or the acceleration of the flow, both zero;
                  F of (4.20) is held as a function of r with its slope declared, vm.HELD and vm.RATES.

chart_check holds each chart at points, in thirty digits or more and with no symbolic simplification. The moving
brane: Einstein's equations exactly, beside a brane with f = 1 - 1/(br)^3, which has to fail; the horizon at
r = 1/b and its temperature T = 1/(pi b) from the surface gravity of u^mu d_mu; the map from the brane at rest,
(2.5), a Lorentz boost of (v, x), pulled back to the chart; anti-de Sitter space of five dimensions at T = 0
(1/b = 0), maximally symmetric; and the uncharged flat member of the STU black holes as published, through
ct = L(v - r_*), dr_*/dr = 1/(r^2 f(br)), which is the brane at rest. The shear flow: Einstein's equations at
first order in a, beside the metric without its F term, which has to fail; the residual of the whole metric of
second order in a; the constraint equations, which hold at first order for an expanding flow obeying the
conservation of the fluid's stress tensor, (4.23), and fail for the same flow with b changing at a rate (4.23)
forbids; F of (4.20) against its integral and its expansion far away, -1/(4 b^4 r^4) after 1/(br), which gives the
shear viscosity eta = 1/(16 pi G b^3) and, with the entropy density s = 1/(4 G b^3) of the horizon,
eta/s = 1/(4 pi); and the horizon at r = 1/b to first order. Each runs beside a control, a nearby false
statement, which has to fail. fluid_gravity.md beside this file records each step.
"""
import random

import mpmath
import sympy as sp

METRIC = "fluid_gravity"
CHARTS = ("moving_brane", "shear_flow")
NAMES = {"moving_brane": "Moving Black Brane", "shear_flow": "Shear Flow"}
COORDS = ["v", "r", "x", "y", "z"]
F_TEXT = ("F = \\dfrac{1}{4}\\left(\\ln\\left(\\dfrac{\\left(1 + br\\right)^2\\left(1 + b^2r^2\\right)}{b^4r^4}\\right)"
          " - 2\\arctan\\left(br\\right) + \\pi\\right)")
PARAMETERS = {"moving_brane": ["b", "\\zeta", "L"], "shear_flow": ["b", "a", "L", F_TEXT]}
LINES = {
    "moving_brane": ("ds^2 = L^2\\left(2\\,dr\\left(\\cosh\\zeta\\,dv - \\sinh\\zeta\\,dx\\right) - r^2dv^2"
                     " + r^2\\left(dx^2 + dy^2 + dz^2\\right) + \\dfrac{\\left(\\cosh\\zeta\\,dv - \\sinh\\zeta\\,dx\\right)^2}"
                     "{b^4r^2}\\right)"),
    "shear_flow": ("ds^2 = L^2\\left(2\\,dv\\,dr - \\left(r^2 - \\dfrac{1}{b^4r^2}\\right)dv^2 + r^2\\left(dx^2 + dy^2"
                   " + dz^2\\right) - 2ay\\,dx\\,dr - \\dfrac{2ay}{b^4r^2}\\,dv\\,dx + 2abr^2F\\,dx\\,dy\\right)"),
}
MARKS = ["r = 1/b \\;\\text{(the horizon)}", "r = 0 \\;\\text{(the singularity)}"]
DOMAINS = {s: ["v \\in (-\\infty, \\infty)", "r \\in (0, \\infty)", "x \\in (-\\infty, \\infty)",
               "y \\in (-\\infty, \\infty)", "z \\in (-\\infty, \\infty)"] + MARKS for s in CHARTS}
_DIMS = {"v": "1", "r": "1", "x": "1", "y": "1", "z": "1", "b": "1", "\\zeta": "1", "a": "1", "L": "L", "F": "1"}
DIMENSIONS = {(METRIC, s): {name.split(" = ")[0]: _DIMS[name.split(" = ")[0]] for name in COORDS + PARAMETERS[s]}
              for s in CHARTS}
HELD = {(METRIC, "shear_flow"): ("F",)}
SLOPE = "-\\dfrac{b^2r^2 + br + 1}{r\\left(br + 1\\right)\\left(b^2r^2 + 1\\right)}"
RATES = {(METRIC, "shear_flow"): {"F": {"r": SLOPE}}}
ORDERS = {(METRIC, "shear_flow"): ({"a": 1}, 1)}
KRETSCHMANN = "\\dfrac{8}{L^4}\\left(5 + \\dfrac{9}{b^8r^8}\\right)"
DIGITS = 40
TOLERANCE = sp.Float("1e-25")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def reader(system):
    import verify_metrics as vm
    key = (METRIC, system)
    return vm.Reader(COORDS, PARAMETERS[system], (), held=HELD.get(key, ()), rates=RATES.get(key),
                     kept=ORDERS.get(key))


def reduced(probe, value):
    """A value of the shear flow with every derivative of F written by its slope, cut to first order in a."""
    import verify_metrics as vm
    return probe.truncated(vm.norm(probe.by_rates(value)))


def chart_spec(system):
    probe = reader(system)
    r = probe.symbol["r"]
    b, L = probe.parameters["b"], probe.parameters["L"]
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": LINES[system]},
            "chart_line_element": LINES[system],
            "ricci_scalar": "-\\dfrac{20}{L^2}",
            "kretschmann": KRETSCHMANN,
            "check": lambda chart: chart_check(chart, system)}
    if system == "moving_brane":
        import chart_printer as cp
        zeta = probe.parameters["zeta"]
        spec["printer"] = {"lead": [L, r, b], "factors": [L, b, r], "flip": False}
        # The boost is printed in cosh zeta and sinh zeta, which the geometry hands back as exponentials.
        spec["pretty"] = cp.hyperbolic(zeta)
    else:
        a, F, y = probe.parameters["a"], probe.parameters["F"], probe.symbol["y"]
        spec["printer"] = {"lead": [L, a, F, y, r, b], "factors": [L, a, F, y, b, r], "flip": False,
                           "rising": [a]}
        spec["reduce"] = lambda value: reduced(probe, value)
    return spec


# -- the checks ------------------------------------------------------------------------------------
#
# Each property is held at points, with no symbolic simplification, beside a control, a nearby false
# statement, which has to fail.

def _size(value, digits=DIGITS):
    return abs(complex(sp.N(value, digits)))


def _zero(value, what, tolerance=TOLERANCE, digits=DIGITS):
    size = _size(value, digits)
    if size > tolerance:
        raise AssertionError(f"{METRIC}: {what} fails, by {size}")


def _control(value, what, tolerance=TOLERANCE, digits=DIGITS):
    """A false statement that has to fail: the check beside it would pass anything if this one passed."""
    if _size(value, digits) <= tolerance:
        raise AssertionError(f"{METRIC}: the control {what} passes, so the check beside it proves nothing")


def _draws(seed, count=4):
    rng = random.Random(seed)
    for _ in range(count):
        yield lambda low, high, d=13: sp.Rational(rng.randint(low, high), d)


def _out(chart, value):
    """The value with a held name written out by its definition."""
    return sp.sympify(value).subs(chart.reader.held).doit()


def ricci_at(g, X, at, digits=60):
    """The Ricci tensor R_jk = d_i Gamma^i_jk - d_k Gamma^i_ji + Gamma^i_ip Gamma^p_jk - Gamma^i_kp Gamma^p_ji
    of the metric g(X) at one point, from its first and second derivatives taken by sympy and evaluated there,
    every product then taken in `digits` digits: no symbolic inverse and no simplification."""
    n = len(X)
    mpmath.mp.dps = digits

    def num(e):
        return mpmath.mpf(sp.N(sp.sympify(e).subs(at), digits))

    g0 = mpmath.matrix(n, n)
    dg = [[[0] * n for _ in range(n)] for _ in range(n)]
    ddg = [[[[0] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            e = g[i, j]
            g0[i, j] = num(e)
            for k in range(n):
                d = sp.diff(e, X[k])
                dg[k][i][j] = num(d) if d != 0 else mpmath.mpf(0)
                for m in range(k, n):
                    dd = sp.diff(d, X[m]) if d != 0 else 0
                    ddg[k][m][i][j] = ddg[m][k][i][j] = num(dd) if dd != 0 else mpmath.mpf(0)
    gi = g0 ** -1
    dgi = [[[-sum(gi[i, p] * dg[k][p][q] * gi[q, j] for p in range(n) for q in range(n)) for j in range(n)]
            for i in range(n)] for k in range(n)]

    def low(k, l, j, m=None):
        # Gamma_ljk = (d_j g_lk + d_k g_lj - d_l g_jk)/2, and its derivative along m.
        if m is None:
            return (dg[j][l][k] + dg[k][l][j] - dg[l][j][k]) / 2
        return (ddg[m][j][l][k] + ddg[m][k][l][j] - ddg[m][l][j][k]) / 2

    G = [[[sum(gi[i, l] * low(k, l, j) for l in range(n)) for k in range(n)] for j in range(n)] for i in range(n)]

    def dG(m, i, j, k):
        return sum(dgi[m][i][l] * low(k, l, j) + gi[i, l] * low(k, l, j, m) for l in range(n))

    R = mpmath.matrix(n, n)
    for j in range(n):
        for k in range(n):
            R[j, k] = (sum(dG(i, i, j, k) - dG(k, i, j, i) for i in range(n))
                       + sum(G[i][i][p] * G[p][j][k] - G[i][k][p] * G[p][j][i] for i in range(n) for p in range(n)))
    return g0, R


def _einstein_residual(g, X, at, L, digits=60):
    """The largest slot of R_MN + (4/L^2) g_MN at one point."""
    g0, R = ricci_at(g, X, at, digits)
    ell = mpmath.mpf(sp.N(sp.sympify(L).subs(at), digits))
    return max(abs(R[i, j] + 4 * g0[i, j] / ell ** 2) for i in range(len(X)) for j in range(len(X)))


def brane(X, b, zeta, L, power=4):
    """The moving brane of (2.2), boosted along x with the rapidity zeta; power = 3 is the control
    f = 1 - 1/(br)^3."""
    v, r, x, y, z = X
    ch, sh = sp.cosh(zeta), sp.sinh(zeta)
    w = [ch, 0, -sh, 0, 0]
    g = sp.zeros(5, 5)
    g[0, 1] = g[1, 0] = ch
    g[1, 2] = g[2, 1] = -sh
    g[0, 0], g[2, 2], g[3, 3], g[4, 4] = -r ** 2, r ** 2, r ** 2, r ** 2
    for i in range(5):
        for j in range(5):
            g[i, j] += w[i] * w[j] / (b ** power * r ** (power - 2))
    return L ** 2 * g


def F_of(r, b):
    """F(br) of (4.20)."""
    s = b * r
    return (sp.log((1 + s) ** 2 * (1 + s ** 2) / s ** 4) - 2 * sp.atan(s) + sp.pi) / 4


def first_order(X, L, db=(0, 0, 0, 0), dbeta=None, shear=True):
    """(4.22) about x^mu = 0 with b(0) = 1 and beta_i(0) = 0, for constant gradients db_mu = d_mu b and
    dbeta[i][mu] = d_mu beta_i, i = x, y, z and mu = v, x, y, z; shear = False leaves out the F term."""
    v, r, x, y, z = X
    dbeta = dbeta or [[0] * 4 for _ in range(3)]
    xs = [v, x, y, z]
    space = [x, y, z]
    f = 1 - 1 / r ** 4
    g = sp.zeros(5, 5)
    g[0, 1] = g[1, 0] = 1
    g[0, 0] = -r ** 2 * f - 4 * sum(xs[m] * db[m] for m in range(4)) / r ** 2
    for i in range(3):
        g[2 + i, 2 + i] = r ** 2
        lin = sum(xs[m] * dbeta[i][m] for m in range(4))
        g[1, 2 + i] = g[2 + i, 1] = -lin
        g[0, 2 + i] = g[2 + i, 0] = -lin * r ** 2 * (1 - f) + r * dbeta[i][0]
    div = sum(dbeta[i][1 + i] for i in range(3))
    g[0, 0] += sp.Rational(2, 3) * r * div
    if shear:
        F = F_of(r, 1)
        for i in range(3):
            for j in range(3):
                sigma = (dbeta[i][1 + j] + dbeta[j][1 + i]) / 2 - (div / 3 if i == j else 0)
                g[2 + i, 2 + j] += 2 * r ** 2 * F * sigma
    return L ** 2 * g


def _moving_brane(chart):
    X = chart.symbols
    v, r, x, y, z = X
    P = chart.reader.parameters
    b, beta, L = P["b"], P["zeta"], P["L"]
    g = chart.geo.g
    ginv = chart.geo.ginv
    ricci = chart.geo.ricci_ll()
    riemann = chart.geo.riemann_llll()
    for draw in _draws(71):
        pars = {b: draw(5, 40), beta: draw(-25, 25), L: draw(5, 40)}
        at = {**pars, v: draw(-40, 40), r: draw(2, 60), x: draw(-40, 40), y: draw(-40, 40), z: draw(-40, 40)}
        # Einstein's equations, exactly, from the published chart; the control is the brane with f = 1 - 1/(br)^3.
        for i in range(5):
            for j in range(i, 5):
                _zero(_out(chart, ricci[i][j] + 4 * g[i, j] / L ** 2).subs(at), f"moving_brane: R_{i}{j} + (4/L^2) g_{i}{j}")
        _zero(_einstein_residual(brane(X, b, beta, L), X, at, L), "moving_brane: the metric of (2.2) by hand")
        _control(_einstein_residual(brane(X, b, beta, L, 3), X, at, L), "moving_brane: the brane with f = 1 - 1/(br)^3")
        # The metric as (2.2) writes it.
        for i in range(5):
            for j in range(5):
                _zero((_out(chart, g[i, j]) - brane(X, b, beta, L)[i, j]).subs(at), f"moving_brane: g_{i}{j} of (2.2)")
        # The horizon: g^rr = r^2 f(br)/L^2 vanishes at r = 1/b, so the surface is null there.
        on = {**at, r: 1 / pars[b]}
        _zero(_out(chart, ginv[1, 1]).subs(on), "moving_brane: g^rr = 0 at r = 1/b")
        _zero(_out(chart, ginv[1, 1]).subs(at) - ((r ** 2 - 1 / (b ** 4 * r ** 2)) / L ** 2).subs(at),
              "moving_brane: g^rr = r^2 f(br)/L^2")
        _control(_out(chart, ginv[1, 1]).subs({**at, r: 1 / pars[b] + sp.Rational(1, 7)}), "moving_brane: g^rr = 0 at r = 1/b + 1/7")
        # The temperature: k = u^mu d_mu generates the horizon, k^nu nabla_nu k^mu = kappa k^mu there, and
        # T = kappa/(2 pi) = 1/(pi b) in units of hbar c/(k_B L); the control is T = 1/(2 pi b).
        k = [sp.cosh(beta), 0, sp.sinh(beta), 0, 0]
        christoffel = chart.geo.christoffel_ull()
        acc = [sum(_out(chart, christoffel[m][n][l]) * k[n] * k[l] for n in range(5) for l in range(5)) for m in range(5)]
        kappa = (acc[0] / k[0]).subs(on)
        _zero(acc[2].subs(on) - kappa * k[2].subs(on), "moving_brane: k is a geodesic generator of the horizon")
        _zero(kappa / (2 * sp.pi) - 1 / (sp.pi * pars[b]), "moving_brane: T = 1/(pi b)")
        _control(kappa / (2 * sp.pi) - 1 / (2 * sp.pi * pars[b]), "moving_brane: T = 1/(2 pi b)")
        # The singularity at r = 0: the Kretschmann scalar grows as 72/(L^4 b^8 r^8).
        K = _out(chart, chart.geo.kretschmann())
        _zero(K.subs(at) - (8 / L ** 4 * (5 + 9 / (b ** 8 * r ** 8))).subs(at), "moving_brane: K = 8(5 + 9/(br)^8)/L^4")
        # T = 0, 1/b = 0: anti-de Sitter space of five dimensions, R_abcd = -(g_ac g_bd - g_ad g_bc)/L^2 in every
        # slot; the control is the brane at b = 2.
        w = sp.Symbol("w", positive=True)
        cold = lambda e: sp.cancel(sp.together(sp.sympify(e).subs(b, 1 / w))).subs(w, 0)
        gg = sp.Matrix(5, 5, lambda i, j: cold(_out(chart, g[i, j])))
        for p, q, s, t in ((0, 1, 0, 1), (0, 2, 1, 2), (2, 3, 2, 3), (0, 3, 0, 3), (1, 2, 1, 2), (0, 1, 1, 2)):
            want = -(gg[p, s] * gg[q, t] - gg[p, t] * gg[q, s]) / L ** 2
            _zero((cold(_out(chart, riemann[p][q][s][t])) - want).subs(at), f"moving_brane: maximal symmetry at T = 0, R_{p}{q}{s}{t}")
            hot = {**at, b: 2}
            if (p, q, s, t) == (0, 1, 0, 1):
                _control((_out(chart, riemann[p][q][s][t]) + (_out(chart, g[p, s] * g[q, t] - g[p, t] * g[q, s]) / L ** 2)).subs(hot),
                         "moving_brane: maximal symmetry at b = 2")
    _stress_zeroth(chart)
    _boost(chart)
    _stu(chart)


def _boost(chart):
    """The brane at rest, (2.5), L^2(2 dV dr - r^2 f(br) dV^2 + r^2 dX^2 + r^2 dy^2 + r^2 dz^2), pulled back through
    the boost V = v cosh zeta - x sinh zeta, X = x cosh zeta - v sinh zeta of the boundary coordinates, is the moving
    brane; the control is the boost with zeta reversed."""
    X = chart.symbols
    v, r, x, y, z = X
    P = chart.reader.parameters
    b, beta, L = P["b"], P["zeta"], P["L"]
    rest = brane(X, b, 0, L)
    print(f"{METRIC}: moving_brane is the brane at rest (2.5) under V = v cosh(zeta) - x sinh(zeta), "
          "X = x cosh(zeta) - v sinh(zeta)", flush=True)
    for sign, check in ((1, _zero), (-1, _control)):
        ch, sh = sp.cosh(beta), sign * sp.sinh(beta)
        to = {v: ch * v - sh * x, x: ch * x - sh * v}
        J = sp.Matrix(5, 5, lambda i, j: sp.diff(to.get(X[i], X[i]), X[j]))
        pulled = J.T * rest.subs(to, simultaneous=True) * J
        for draw in _draws(72, 3):
            at = {b: draw(5, 40), beta: draw(1, 12), L: draw(5, 40), v: draw(-40, 40), r: draw(2, 60),
                  x: draw(-40, 40), y: draw(-40, 40), z: draw(-40, 40)}
            worst = max(_size((pulled[i, j] - _out(chart, chart.geo.g[i, j])).subs(at)) for i in range(5) for j in range(5))
            check(worst, f"moving_brane: the boost of (2.5){' with zeta reversed' if sign < 0 else ''}")


def _stu(chart):
    """The flat chart of the STU black holes as published, with q_1 = q_2 = q_3 = 0 and mu = L^2/b^4, pulled back
    through x^0 = ct = L(v - r_*), dr_*/dr = 1/(r^2 f(br)), its radius L r and its lengths L x, L y, L z, is the
    moving brane at zeta = 0; the control is mu = 2L^2/b^4."""
    import json
    import verify_metrics as vm
    X = chart.symbols
    v, r, x, y, z = X
    P = chart.reader.parameters
    b, beta, L = P["b"], P["zeta"], P["L"]
    data = json.loads((vm.METRICS_DIR / "stu_black_holes.json").read_text(encoding="utf-8"))
    published = next(c for c in data["coordinates"] if c["id"] == "flat")
    names = published["coords"]
    other = vm.Reader(names, [q["symbol"] for q in published["parameters"]], ())
    values = {tuple(e["indices"]): e["value"] for e in published["metric_components"]}
    stu = sp.Matrix(5, 5, lambda i, j: other(values.get((names[i], names[j]), "0")))
    S = [other.symbol[n] for n in names]
    f = 1 - 1 / (b * r) ** 4
    J = sp.diag(L, L, L, L, L)
    J[0, 1] = -L / (r ** 2 * f)
    here = sp.Matrix(5, 5, lambda i, j: _out(chart, chart.geo.g[i, j]))
    for draw in _draws(73, 3):
        at = {b: draw(5, 40), L: draw(5, 40), beta: 0, v: draw(-40, 40), r: draw(2, 60), x: draw(-40, 40),
              y: draw(-40, 40), z: draw(-40, 40)}
        for scale, check in ((1, _zero), (2, _control)):
            same = {S[1]: (L * r).subs(at), other.parameters["L"]: at[L], other.parameters["mu"]: scale * (L ** 2 / b ** 4).subs(at)}
            for q in ("q_1", "q_2", "q_3"):
                same[other.parameters[q]] = 0
            pulled = (J.T * stu.subs(same) * J).subs(at)
            worst = max(_size(pulled[i, j] - here[i, j].subs(at)) for i in range(5) for j in range(5))
            check(worst, f"moving_brane: the flat STU chart at zero charge{' with mu doubled' if scale == 2 else ''}")


def _shear_flow(chart):
    X = chart.symbols
    v, r, x, y, z = X
    P = chart.reader.parameters
    b, a, L, F = P["b"], P["a"], P["L"], P["F"]
    g = chart.geo.g
    ricci = chart.geo.ricci_ll()
    for draw in _draws(81):
        at = {b: draw(5, 40), a: draw(-12, 12), L: draw(5, 40), v: draw(-40, 40), r: draw(2, 60),
              x: draw(-40, 40), y: draw(-40, 40), z: draw(-40, 40)}
        # Einstein's equations at first order in a, the tensors cut there as the chart is.
        for i in range(5):
            for j in range(i, 5):
                _zero(_out(chart, reduced(chart.reader, ricci[i][j] + 4 * g[i, j] / L ** 2)).subs(at),
                      f"shear_flow: R_{i}{j} + (4/L^2) g_{i}{j} at first order in a")
        # The slope of F, the first derivative of (4.20).
        _zero((sp.diff(F_of(r, b), r) - chart.reader(SLOPE)).subs(at), "shear_flow: dF/dr")
        _control((sp.diff(F_of(r, b), r) + chart.reader(SLOPE)).subs(at), "shear_flow: dF/dr with its sign reversed")
        # The horizon at r = 1/b to first order: g^rr vanishes there to that order.
        ginv = chart.geo.ginv
        rr = chart.reader.truncated(_out(chart, ginv[1, 1]))
        _zero(rr.subs({**at, r: 1 / at[b]}), "shear_flow: g^rr = 0 at r = 1/b to first order")
        _control(rr.subs({**at, r: 1 / at[b] + sp.Rational(1, 7)}), "shear_flow: g^rr = 0 at r = 1/b + 1/7")
    _whole_residual(chart)
    _constraints(chart)
    _viscosity(chart)


def _whole_residual(chart):
    """The whole metric, F written out, against Einstein's equations with no cut: the residual is of second order
    in a, R + (4/L^2) g at a and 2a in the ratio 1 to 4; the control, the metric without its F term, has a residual
    of first order, in the ratio 1 to 2."""
    X = chart.symbols
    v, r, x, y, z = X
    P = chart.reader.parameters
    b, a, L = P["b"], P["a"], P["L"]
    g = sp.Matrix(5, 5, lambda i, j: _out(chart, chart.geo.g[i, j]))
    bare = g.copy()
    bare[2, 3] = bare[3, 2] = 0
    for draw in _draws(82, 2):
        at = {b: draw(5, 40), L: draw(5, 40), v: draw(-40, 40), r: draw(2, 60), x: draw(-40, 40),
              y: draw(-40, 40), z: draw(-40, 40)}
        small = sp.Rational(1, 10 ** 8)
        one = _einstein_residual(g, X, {**at, a: small}, L)
        two = _einstein_residual(g, X, {**at, a: 2 * small}, L)
        ratio = two / one
        if not (one > 0 and abs(ratio - 4) < mpmath.mpf("1e-6")):
            raise AssertionError(f"{METRIC}: shear_flow: the residual of the whole metric doubles by {ratio}, not 4")
        print(f"{METRIC}: shear_flow: the whole metric leaves R + (4/L^2) g of size {mpmath.nstr(one / small ** 2, 8)} a^2",
              flush=True)
        one = _einstein_residual(bare, X, {**at, a: small}, L)
        two = _einstein_residual(bare, X, {**at, a: 2 * small}, L)
        if abs(two / one - 2) > mpmath.mpf("1e-6"):
            raise AssertionError(f"{METRIC}: the control, the metric without its F term, has a residual of order "
                                 f"{two / one}, not first order")


def _constraints(chart):
    """(4.22) about the origin at b = 1 for an expanding flow, beta_x = 3 eps x and b = 1 + eps v, which obeys (4.23),
    d_v b = d_i beta_i/3 and d_i b = d_v beta_i: Einstein's equations hold at first order in eps at the origin and
    nearby. The control is b = 1 + eps v with the fluid at rest, d_v b = eps against d_i beta_i/3 = 0, whose residual
    is of first order: the equations that fail are the constraints, which are the conservation of the fluid's
    stress tensor."""
    X = chart.symbols
    v, r, x, y, z = X
    L = chart.reader.parameters["L"]
    eps = sp.Symbol("epsilon")
    flows = {"expanding": first_order(X, L, (eps, 0, 0, 0), [[0, 3 * eps, 0, 0], [0] * 4, [0] * 4]),
             "control": first_order(X, L, (eps, 0, 0, 0))}
    for draw in _draws(83, 2):
        for place in ("origin", "nearby"):
            at = {L: draw(5, 40), r: draw(2, 60), v: 0, x: 0, y: 0, z: 0}
            if place == "nearby":
                at.update({v: draw(-5, 5), x: draw(-5, 5), y: draw(-5, 5), z: draw(-5, 5)})
            small = sp.Rational(1, 10 ** 10)
            kept = _einstein_residual(flows["expanding"], X, {**at, eps: small}, L) / small
            if kept > mpmath.mpf("1e-6"):
                raise AssertionError(f"{METRIC}: (4.22) for the expanding flow obeying (4.23) leaves a residual of "
                                     f"first order, {kept} eps, at the {place}")
            broken = _einstein_residual(flows["control"], X, {**at, eps: small}, L) / small
            if broken < mpmath.mpf("1e-3"):
                raise AssertionError(f"{METRIC}: the control, b = 1 + eps v at rest, leaves no residual of first order")


def _viscosity(chart):
    """F of (4.20): the integral from br to infinity of (x^2 + x + 1)/(x(x + 1)(x^2 + 1)), at points by quadrature;
    far away F(s) = 1/s - 1/(4s^4) + O(s^-5), s = br, so g_xy = L^2 a (r - 1/(4 b^3 r^2) + ...). The coefficient of
    1/r^2, times 4/(16 pi G) as for any metric of anti-de Sitter space of five dimensions, gives T_xy = -a/(16 pi G b^3)
    in units of L, which is the viscous -2 eta sigma_xy = -eta a with eta = 1/(16 pi G b^3); the horizon's area per
    unit of x y z, 1/b^3, gives s = 1/(4 G b^3), and eta/s = 1/(4 pi). The controls are the integral from 1, the
    coefficient -1/2 and eta/s = 1/(2 pi)."""
    r = chart.symbols[1]
    b = chart.reader.parameters["b"]
    mpmath.mp.dps = DIGITS

    def integrand(s):
        return (s ** 2 + s + 1) / (s * (s + 1) * (s ** 2 + 1))

    for draw in _draws(84, 3):
        bb, rr = draw(5, 40), draw(2, 60)
        integral = mpmath.quad(integrand, [mpmath.mpf(bb * rr), mpmath.inf])
        _zero(sp.Float(integral, DIGITS) - F_of(r, b).subs({r: rr, b: bb}), "shear_flow: F of (4.20) against its integral",
              sp.Float("1e-30"))
        wrong = mpmath.quad(integrand, [1, mpmath.inf])
        _control(sp.Float(wrong, DIGITS) - F_of(r, b).subs({r: rr, b: bb}), "shear_flow: F from 1", sp.Float("1e-30"))
    # s^4 (F(s) - 1/s) at s = 10^6 and 10^7, in 90 digits, against -1/4 with an error of order 1/s.
    for big in (10 ** 6, 10 ** 7):
        tail = sp.N((F_of(r, 1) - 1 / r).subs(r, big) * sp.Integer(big) ** 4, 90)
        _zero(tail + sp.Rational(1, 4), f"shear_flow: s^4 (F(s) - 1/s) = -1/4 at s = {big}", sp.Float(10.0 / big))
        _control(tail + sp.Rational(1, 2), f"shear_flow: s^4 (F(s) - 1/s) = -1/2 at s = {big}", sp.Float(10.0 / big))
    G = sp.Symbol("G", positive=True)
    coefficient = b * (-sp.Rational(1, 4) / b ** 4)  # of 1/r^2 in g_xy/(L^2 a) = b r^2 F(br)
    eta = -4 * coefficient / (16 * sp.pi * G)
    s = (1 / b) ** 3 / (4 * G)
    for bb in (sp.Rational(7, 5), sp.Rational(31, 9)):
        _zero((eta - 1 / (16 * sp.pi * G * b ** 3)).subs({b: bb, G: 1}), "shear_flow: eta = 1/(16 pi G b^3)")
        _zero((eta / s - 1 / (4 * sp.pi)).subs({b: bb, G: 1}), "shear_flow: eta/s = 1/(4 pi)")
        _control((eta / s - 1 / (2 * sp.pi)).subs({b: bb, G: 1}), "shear_flow: eta/s = 1/(2 pi)")
    print(f"{METRIC}: shear_flow: eta = {eta}, s = {s}, eta/s = {sp.simplify(eta / s)}", flush=True)


def _stress_zeroth(chart):
    """The stress tensor of the brane at rest, read in the coordinates of Fefferman and Graham: with
    r^2 = 1/z^2 + z^2/(4 b^4), dr^2/(r^2 f(br)) = dz^2/z^2, and r^2 = 1/z^2 + z^2/(4b^4), -r^2 f(br) = -1/z^2 + 3z^2/(4b^4)
    + O(z^6), so T_mu nu = 4 g_(4)mu nu/(16 pi G) = diag(3, 1, 1, 1)/(16 pi G b^4) = (eta + 4 u u)/(16 pi G b^4) at
    u = (1, 0, 0, 0): a perfect fluid with energy density three times its pressure, traceless, with the pressure
    p = pi^4 T^4/(16 pi G) and the entropy density (e + p)/T = 1/(4 G b^3) of the horizon's area. The moving brane is
    the boost of this one, so its stress tensor is (eta + 4 u u)/(16 pi G b^4), traceless for every zeta. The
    controls are r^2 = 1/z^2 + z^2/(2 b^4) and a trace with the energy density p."""
    b = chart.reader.parameters["b"]
    z = sp.Symbol("z_FG", positive=True)
    G = sp.Symbol("G", positive=True)
    for draw in _draws(74, 3):
        bb, zz = draw(5, 40), draw(1, 30, 97)
        for k, check in ((4, _zero), (2, _control)):
            rz = sp.sqrt(1 / z ** 2 + z ** 2 / (k * bb ** 4))
            f = 1 - 1 / (bb * rz) ** 4
            check((sp.diff(rz, z) ** 2 / (rz ** 2 * f) - 1 / z ** 2).subs(z, zz),
                  f"moving_brane: r^2 = 1/z^2 + z^2/({k} b^4) makes dr^2/(r^2 f) = dz^2/z^2")
    r2 = 1 / z ** 2 + z ** 2 / (4 * b ** 4)
    tt = sp.series(-(r2 - 1 / (b ** 4 * r2)), z, 0, 6).removeO()
    xx = sp.series(r2, z, 0, 6).removeO()
    g4 = [tt.coeff(z, 2), xx.coeff(z, 2)]
    T = [4 * c / (16 * sp.pi * G) for c in g4]
    eta = sp.diag(-1, 1, 1, 1)
    print(f"{METRIC}: moving_brane: at rest T_vv = {T[0]}, T_xx = {T[1]}", flush=True)
    for bb in (sp.Rational(7, 5), sp.Rational(31, 9)):
        at = {b: bb, G: 1}
        p = 1 / (16 * sp.pi * G * b ** 4)
        _zero((T[0] - 3 * p).subs(at), "moving_brane: the energy density 3p at rest")
        _zero((T[1] - p).subs(at), "moving_brane: the pressure p at rest")
        _zero((-T[0] + 3 * T[1]).subs(at), "moving_brane: eta^mu nu T_mu nu = 0 at rest")
        _control((-T[1] + 3 * T[1]).subs(at), "moving_brane: the trace with the energy density p")
        temperature = 1 / (sp.pi * b)
        _zero((p - sp.pi ** 4 * temperature ** 4 / (16 * sp.pi * G)).subs(at), "moving_brane: p = pi^4 T^4/(16 pi G)")
        _zero(((T[0] + T[1]) / temperature - 1 / (4 * G * b ** 3)).subs(at), "moving_brane: s = (e + p)/T = 1/(4 G b^3)")
        for zeta in (sp.Rational(3, 7), -sp.Rational(5, 9)):
            gamma, beta = sp.cosh(zeta), sp.tanh(zeta)
            u = sp.Matrix([-gamma, gamma * beta, 0, 0])
            moving = (eta + 4 * u * u.T) * p
            _zero(sum(eta[m, m] * moving[m, m] for m in range(4)).subs(at), "moving_brane: the trace for the moving brane")
            boost = sp.Matrix([[gamma, -gamma * beta, 0, 0], [-gamma * beta, gamma, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
            rest = sp.diag(T[0], T[1], T[1], T[1])
            worst = max(_size((boost.T * rest * boost - moving)[i, j].subs(at)) for i in range(4) for j in range(4))
            _zero(worst, "moving_brane: the boosted stress tensor is (eta + 4 u u) p")


def chart_check(chart, system):
    if system == "moving_brane":
        _moving_brane(chart)
    else:
        _shear_flow(chart)
