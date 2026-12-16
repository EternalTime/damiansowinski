"""The charts of two colliding bubbles that no other page prints, in the collision coordinates of the sources.
colliding_bubbles.md beside this file records each step.

The collision leaves the symmetry SO(2,1), and each vacuum region is a piece of a vacuum with hyperbolic planes
dH_2^2 = drho^2 + sinh^2 rho dphi^2 in place of spheres. The region of zero vacuum energy is the live A II chart
inside its cone (ab_metrics/a2_cone, with b = t_0) and the region of negative vacuum energy the live hyperbolic
chart of topological_black_hole (with mu = 2GM and L = l), so this page prints the region of positive vacuum
energy, which no live page has, in two charts, in units with c = 1 in which every coordinate but the angles is a
length:

    positive_vacuum   Chang, Kleban, and Levi, JCAP 04 (2008) 034, arXiv:0712.2261, their (2.1)-(2.3),
                      ds^2 = -dt^2/g + g dx^2 + t^2 dH_2^2,   g = 1 + t^2/l^2 - t_0/t,
                      de Sitter space in the collision slicing at t_0 = 0, by their embedding (2.4) with l
                      restored;
    radiation         Kleban, Class. Quantum Grav. 28 (2011) 204008, arXiv:1107.2593, his (8),
                      ds^2 = (1 + t^2/l^2 - m(w)/t) dw^2 - 2 dw dt + t^2 dH_2^2,
                      with his H = 1/l and his m(w) free; with m constant it is the first chart in
                      x = w - int dt/g.

chart_check holds the first chart to R_ab = (3/l^2) g_ab, to the three Killing vectors of H_2 and the
translation in x, to de Sitter space through the embedding at t_0 = 0, to one horizon for t_0 > 0 and to a
timelike singularity at t = 0; it holds the second chart to G_ab + (3/l^2) g_ab = (m'(w)/t^2) delta_a^w delta_b^w,
the stress of radiation falling along w = constant, and at constant m to the first chart pulled back. Every
property is run beside a control, a nearby false statement, which has to fail.
"""
import random

import sympy as sp

METRIC = "colliding_bubbles"
CHARTS = ("positive_vacuum", "radiation")
NAMES = {"positive_vacuum": "Positive Vacuum Energy", "radiation": "Positive Vacuum Energy, Ingoing Radiation"}
COORDS = {"positive_vacuum": ["t", "x", "\\rho", "\\phi"], "radiation": ["w", "t", "\\rho", "\\phi"]}
PARAMETERS = {"positive_vacuum": ["\\ell", "t_0"], "radiation": ["\\ell", "m = m(w)"]}
PLANE = " + t^2\\left(d\\rho^2 + \\sinh^2\\rho\\,d\\phi^2\\right)"
G_T = "1 + \\dfrac{t^2}{\\ell^2} - \\dfrac{t_0}{t}"
G_W = "1 + \\dfrac{t^2}{\\ell^2} - \\dfrac{m}{t}"
LINES = {
    "positive_vacuum": "ds^2 = -\\dfrac{dt^2}{" + G_T + "} + \\left(" + G_T + "\\right)dx^2" + PLANE,
    "radiation": "ds^2 = \\left(" + G_W + "\\right)dw^2 - 2\\,dw\\,dt" + PLANE,
}
ANGLES = ["\\rho \\in [0, \\infty)", "\\phi \\in [0, 2\\pi)"]
DOMAINS = {
    "positive_vacuum": ["t \\in (0, \\infty)", "x \\in (-\\infty, \\infty)"] + ANGLES
    + ["t = t_h \\;\\text{(the horizon, for } t_0 > 0 \\text{)}"],
    "radiation": ["w \\in (-\\infty, \\infty)", "t \\in (0, \\infty)"] + ANGLES
    + ["1 + \\dfrac{t^2}{\\ell^2} = \\dfrac{m}{t} \\;\\text{(the apparent horizon)}"],
}
DIMENSIONS = {
    (METRIC, "positive_vacuum"): {"t": "L", "x": "L", "\\rho": "1", "\\phi": "1", "\\ell": "L", "t_0": "L"},
    (METRIC, "radiation"): {"w": "L", "t": "L", "\\rho": "1", "\\phi": "1", "\\ell": "L", "m": "L"},
}
RICCI_SCALAR = "\\dfrac{12}{\\ell^2}"
KRETSCHMANN = {"positive_vacuum": "\\dfrac{24}{\\ell^4} + \\dfrac{12t_0^2}{t^6}",
               "radiation": "\\dfrac{24}{\\ell^4} + \\dfrac{12m^2}{t^6}"}


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    import chart_printer as cp
    import verify_metrics as vm

    coords = COORDS[system]
    probe = vm.Reader(coords, PARAMETERS[system], ())
    t, rho, ell = probe.symbol["t"], probe.symbol["\\rho"], probe.parameters["ell"]
    if system == "positive_vacuum":
        t0 = probe.parameters["t_0"]
        printer = {"lead": [t, ell, t0], "factors": [ell, t, t0], "flip": False}
    else:
        m = probe.parameters["m"]
        rate = sp.Derivative(m, probe.symbol["w"])
        printer = {"primed": ["m"], "lead": [rate, t, ell, m], "factors": [m, ell, t, rate], "flip": False,
                   "collect": lambda poly, pr: cp.collect_by(poly, [rate], pr)}
    return {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": PARAMETERS[system], "line_element": LINES[system]},
            "chart_line_element": LINES[system],
            "printer": printer,
            "pretty": cp.hyperbolic(rho),
            "ricci_scalar": RICCI_SCALAR,
            "kretschmann": KRETSCHMANN[system],
            "check": lambda chart: chart_check(chart, system)}


# -- the checks ------------------------------------------------------------------------------------

def _zero(value):
    import verify_metrics as vm
    if isinstance(value, sp.MatrixBase):
        return all(_zero(entry) for entry in value)
    return vm.norm(sp.sympify(value).rewrite(sp.exp)) == 0


def _require(value, what):
    if not _zero(value):
        raise AssertionError(f"{METRIC}: {what} fails")


def _control(value, what):
    """A false statement that has to fail: the check beside it would pass anything if this one passed."""
    if _zero(value):
        raise AssertionError(f"{METRIC}: the control {what} passes, so the check beside it proves nothing")


def lie(g, xi, x):
    """(L_xi g)_ab = xi^c d_c g_ab + g_cb d_a xi^c + g_ac d_b xi^c."""
    n = len(x)
    return sp.Matrix(n, n, lambda a, b: sum(xi[c] * sp.diff(g[a, b], x[c]) + g[c, b] * sp.diff(xi[c], x[a])
                                            + g[a, c] * sp.diff(xi[c], x[b]) for c in range(n)))


def plane_killing(rho, phi, n, at):
    """The three Killing vectors of the hyperbolic plane, the rotation d_phi and the two boosts, as vectors on a
    chart of n coordinates whose rho and phi stand in places at = (i, j)."""
    i, j = at
    out = []
    for parts in ((0, 1), (sp.cos(phi), -sp.cosh(rho) / sp.sinh(rho) * sp.sin(phi)),
                  (sp.sin(phi), sp.cosh(rho) / sp.sinh(rho) * sp.cos(phi))):
        xi = [0] * n
        xi[i], xi[j] = parts
        out.append(xi)
    return out


def embedding(t, x, rho, phi, ell):
    """De Sitter space as the hyperboloid -X_0^2 + X_1^2 + ... + X_4^2 = l^2 in five-dimensional Minkowski space,
    Chang, Kleban, and Levi's (2.4) with l restored."""
    r = sp.sqrt(ell ** 2 + t ** 2)
    return [t * sp.cosh(rho), r * sp.sin(x / ell), r * sp.cos(x / ell), t * sp.sinh(rho) * sp.sin(phi),
            t * sp.sinh(rho) * sp.cos(phi)]


def pullback(X, x):
    J = sp.Matrix(len(X), len(x), lambda A, a: sp.diff(X[A], x[a]))
    eta = sp.diag(-1, *([1] * (len(X) - 1)))
    return J.T * eta * J


def lapse(t, ell, t0):
    return 1 + t ** 2 / ell ** 2 - t0 / t


def chart_check(chart, system):
    g, x, P = chart.geo.g, chart.symbols, chart.reader.parameters
    ell = P["ell"]
    n = len(x)
    rho, phi = x[2], x[3]
    lam = 3 / ell ** 2
    einstein = chart.geo.einstein_ll()
    import verify_metrics as vm
    E = sp.Matrix(n, n, lambda a, b: vm._at(einstein, (a, b)) + lam * g[a, b])

    # The hyperbolic symmetry, SO(2,1) acting on the planes of constant (t, x) or (w, t).
    for k, xi in enumerate(plane_killing(rho, phi, n, (2, 3))):
        _require(lie(g, xi, x), f"Killing vector {k} of the hyperbolic plane")
    _control(lie(g, [0, 0, sp.cos(phi), sp.sin(phi)], x), "d_rho cos(phi) + d_phi sin(phi) as a Killing vector")

    if system == "positive_vacuum":
        t, xx = x[0], x[1]
        t0 = P["t_0"]
        # Einstein's equations with Lambda = 3/l^2 and no matter.
        _require(E, "G + (3/l^2) g = 0")
        _control(sp.Matrix(n, n, lambda a, b: vm._at(einstein, (a, b)) - lam * g[a, b]), "G - (3/l^2) g = 0")
        # The translation in x is a fourth Killing vector.
        _require(lie(g, [0, 1, 0, 0], x), "the translation in x")
        _control(lie(g, [1, 0, 0, 0], x), "d_t as a Killing vector")
        # t_0 = 0 is de Sitter space: the embedding lies on the hyperboloid and pulls the flat metric back to the
        # chart; with x not divided by l the pull back fails.
        X = embedding(t, xx, rho, phi, ell)
        _require(-X[0] ** 2 + sum(c ** 2 for c in X[1:]) - ell ** 2, "the embedding lies on the hyperboloid")
        _require(pullback(X, x) - g.subs(t0, 0), "de Sitter space at t_0 = 0 through the embedding")
        wrong = [X[0], sp.sqrt(ell ** 2 + t ** 2) * sp.sin(xx), sp.sqrt(ell ** 2 + t ** 2) * sp.cos(xx)] + X[3:]
        _control(pullback(wrong, x) - g.subs(t0, 0), "the embedding with x not divided by l")
        _control(pullback(X, x) - g.subs(t0, 1), "de Sitter space at t_0 = 1")
        # The metric function is 1 + t^2/l^2 - t_0/t, rising in t for t_0 > 0: one horizon, inside which t is a
        # space coordinate, so that t = 0 is a timelike surface, and the Kretschmann scalar grows as t_0^2/t^6.
        f = lapse(t, ell, t0)
        _require(g[1, 1] - f, "g_xx = 1 + t^2/l^2 - t_0/t")
        rise = sp.diff(f, t)
        _require(rise - (2 * t / ell ** 2 + t0 / t ** 2), "dg/dt = 2t/l^2 + t_0/t^2")
        at = {ell: 3, t0: 2}
        th = sp.nsolve(f.subs(at), t, 1.5)
        roots = [r for r in sp.Poly(sp.expand(t * ell ** 2 * f).subs(at), t).nroots() if abs(sp.im(r)) < 1e-20
                 and sp.re(r) > 0]
        if len(roots) != 1 or abs(roots[0] - th) > 1e-20:
            raise AssertionError(f"{METRIC}: the horizon is not the one positive root of g")
        inverse_tt = chart.geo.ginv[0, 0]
        _require(inverse_tt - (-f), "g^tt = -g")
        near = inverse_tt.subs({**at, t: sp.Rational(1, 100)})
        if not near > 0:
            raise AssertionError(f"{METRIC}: t is not a space coordinate near t = 0 for t_0 > 0")
        if not inverse_tt.subs({ell: 3, t0: -2, t: sp.Rational(1, 100)}) < 0:
            raise AssertionError(f"{METRIC}: the control t_0 < 0 keeps t a space coordinate near t = 0")
        return

    w, t = x[0], x[1]
    m = P["m"]
    flux = sp.diff(m, w) / t ** 2
    want = sp.zeros(n, n)
    want[0, 0] = flux
    _require(E - want, "G + (3/l^2) g = (m'(w)/t^2) dw dw")
    wrong = sp.zeros(n, n)
    wrong[0, 0] = -flux
    _control(E - wrong, "G + (3/l^2) g = -(m'(w)/t^2) dw dw")
    # The radiation moves along w = constant: dw is null.
    _require(chart.geo.ginv[0, 0], "g^ww = 0, so that the rays of constant w are null")
    # With m constant the chart is the first chart in x = w - int dt/g, dx = dw - dt/g.
    import chart_printer as cp
    spec = chart_spec("positive_vacuum")
    first = cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"])
    T, X, R, F = first.symbols
    mass = sp.Symbol("mass", positive=True)
    old = first.geo.g.subs({T: t, R: rho, F: phi, first.reader.parameters["ell"]: ell,
                            first.reader.parameters["t_0"]: mass}, simultaneous=True)
    f = lapse(t, ell, mass)
    J = sp.Matrix([[0, 1, 0, 0], [1, -1 / f, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
    still = g.subs(m, mass).doit()
    _require(J.T * old * J - still, "with m constant the first chart pulled back by dx = dw - dt/g")
    J[1, 1] = 1 / f
    _control(J.T * old * J - still, "the pull back by dx = dw + dt/g")
