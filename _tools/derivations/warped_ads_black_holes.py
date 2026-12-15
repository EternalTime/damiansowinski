"""The charts of the black holes of warped anti-de Sitter space. warped_ads_black_holes.md beside this file
records each chart's source and every drawing decision.

Every chart is in the signature (-,+,+), with x^0 = ct, so the chart's t is ct and every c dt below is dt.

    schwarzschild      Anninos, Li, Padi, Song and Strominger, JHEP 2009(03) 130, arXiv 0807.3040, their (4.1),
                       with their t equal to ct/ell; parameters nu, ell, r_+, r_-.
    bouchareb_clement  Bouchareb and Clement, CQG 24 (2007) 5581, arXiv 0706.0263, their (4.1), as Anninos and
                       coauthors write it in nu and ell, their (C.1)-(C.2), with T = ct/ell; parameters nu, ell,
                       rho_0 and omega (their Omega).
    self_dual          Chen and Ning, PRD 82 (2010) 124027, arXiv 1005.4175, their (7), with tau = ct/ell.
    null_warped        Anninos and coauthors (6.14) as Chen and Xu print it, JHEP 2009(11) 091, arXiv 0908.0057,
                       their (84), and Chen, Ning and Xu, arXiv 0911.0167, their (5.1), with t = ct/ell and their
                       alpha written a; nu = 1.
    godel              Banados, Barnich, Compere and Gomberoff, PRD 73 (2006) 044006, hep-th/0512105, their (31)
                       with the gauge field (34), written in the warp nu and length ell of the same geometry,
                       alpha = nu/ell and l^2 = 2 ell^2/(3 - nu^2) (Compere and Detournay, arXiv 0808.1911, their
                       (13)), their mass parameter nu written M, and G and c restored.

The checks hold each chart, at rational parameters and with its coordinates symbolic, to its field equations
with the orientation its convention states (topologically massive gravity G - g/ell^2 + (ell/(3 nu)) C = 0 with
C_mn = eps_m^ab nabla_a (R_bn - R g_bn/4), or Einstein-Maxwell-Chern-Simons theory for godel), with a control that
fails; to the curvature scalars of the live vuorio_warped_ads page at Omega = nu/ell and m^2 = (nu^2 + 3)/ell^2;
to its horizons and its band of closed timelike circles; and bouchareb_clement to schwarzschild through Anninos
and coauthors' (C.5)-(C.9)."""
import random

import sympy as sp

METRIC = "warped_ads_black_holes"
CHARTS = ("schwarzschild", "bouchareb_clement", "self_dual", "null_warped", "godel")
NAMES = {"schwarzschild": "Schwarzschild Coordinates", "bouchareb_clement": "Bouchareb-Clément", "self_dual": "Self dual",
         "null_warped": "Null warped", "godel": "Gödel black hole"}
REALS = " \\in (-\\infty, \\infty)"
S = "\\sqrt{(\\nu^2 + 3)r_+r_-}"

SYSTEMS = {
    "schwarzschild": {
        "coords": ["t", "r", "\\theta"],
        "parameters": ["\\nu", "\\ell", "r_+", "r_-"],
        "line_element": ("ds^2 = c^2dt^2 + \\ell\\left(2\\nu r - " + S + "\\right)c\\,dt\\,d\\theta"
                         " + \\dfrac{\\ell^2r}{4}\\left(3(\\nu^2 - 1)r + (\\nu^2 + 3)(r_+ + r_-) - 4\\nu" + S
                         + "\\right)d\\theta^2 + \\dfrac{\\ell^2\\,dr^2}{(\\nu^2 + 3)(r - r_+)(r - r_-)}")},
    "bouchareb_clement": {
        "coords": ["t", "\\rho", "\\phi"],
        "parameters": ["\\nu", "\\ell", "\\rho_0", "\\omega"],
        "line_element": ("ds^2 = \\dfrac{3(\\nu^2 - 1)}{4\\nu^2}c^2dt^2"
                         " - \\dfrac{\\ell\\left(4\\nu^2\\rho + 3(\\nu^2 - 1)\\omega\\right)}{2\\nu^2}c\\,dt\\,d\\phi"
                         " + \\ell^2\\left(\\rho^2 + 2\\omega\\rho + \\dfrac{3(\\nu^2 - 1)\\omega^2}{4\\nu^2}"
                         " + \\dfrac{(\\nu^2 + 3)\\rho_0^2}{3(\\nu^2 - 1)}\\right)d\\phi^2"
                         " + \\dfrac{\\ell^2\\,d\\rho^2}{(\\nu^2 + 3)(\\rho^2 - \\rho_0^2)}")},
    "self_dual": {
        "coords": ["t", "x", "\\phi"],
        "parameters": ["\\nu", "\\ell", "x_+", "x_-", "\\alpha"],
        "line_element": ("ds^2 = \\dfrac{1}{\\nu^2 + 3}\\left(-(x - x_+)(x - x_-)c^2dt^2"
                         " + \\dfrac{\\ell^2\\,dx^2}{(x - x_+)(x - x_-)} + \\dfrac{4\\nu^2}{\\nu^2 + 3}"
                         "\\left(\\alpha\\ell\\,d\\phi + \\left(x - \\dfrac{x_+ + x_-}{2}\\right)c\\,dt\\right)^2\\right)")},
    "null_warped": {
        "coords": ["t", "r", "\\theta"],
        "parameters": ["\\ell", "a"],
        "line_element": ("ds^2 = -2\\ell r\\,c\\,dt\\,d\\theta + \\ell^2\\left(r^2 + r + a^2\\right)d\\theta^2"
                         " + \\dfrac{\\ell^2\\,dr^2}{4r^2}")},
    "godel": {
        "coords": ["t", "r", "\\phi"],
        "parameters": ["\\nu", "\\ell", "G", "M", "J"],
        "line_element": ("ds^2 = c^2dt^2 - \\dfrac{4\\nu r}{\\ell}c\\,dt\\,d\\phi"
                         " + \\left(\\dfrac{8GMr}{c^2} - \\dfrac{3(1 - \\nu^2)r^2}{\\ell^2} - \\dfrac{4GJ\\ell}{\\nu c^3}\\right)d\\phi^2"
                         " + \\dfrac{dr^2}{\\dfrac{(\\nu^2 + 3)r^2}{\\ell^2} - \\dfrac{8GMr}{c^2} + \\dfrac{4GJ\\ell}{\\nu c^3}}")},
}

_COMMON = {"t": "T", "\\nu": "1", "\\ell": "L"}
DIMENSIONS = {
    (METRIC, "schwarzschild"): {**_COMMON, "r": "1", "\\theta": "1", "r_+": "1", "r_-": "1"},
    (METRIC, "bouchareb_clement"): {**_COMMON, "\\rho": "1", "\\phi": "1", "\\rho_0": "1", "\\omega": "1"},
    (METRIC, "self_dual"): {**_COMMON, "x": "1", "\\phi": "1", "x_+": "1", "x_-": "1", "\\alpha": "1"},
    (METRIC, "null_warped"): {"t": "T", "\\ell": "L", "r": "1", "\\theta": "1", "a": "1"},
    (METRIC, "godel"): {**_COMMON, "r": "L**2", "\\phi": "1", "G": "L**2/(M*T**2)", "M": "M", "J": "M*L**2/T"},
}


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_line(system):
    """The line element in the chart x^0 = ct, every c dt written dt."""
    return SYSTEMS[system]["line_element"].replace("c^2dt^2", "dt^2").replace("c\\,dt", "dt")


def domains(system):
    """The chart's domains as the metric file writes them, so the file stays the one place they are kept."""
    import json
    import verify_metrics as vm
    metric = json.loads((vm.METRICS_DIR / f"{METRIC}.json").read_text(encoding="utf-8"))
    return next(c["domains"] for c in metric["coordinates"] if c["id"] == system)


def chart_spec(system):
    import verify_metrics as vm
    chart = SYSTEMS[system]
    probe = vm.Reader(chart["coords"], chart["parameters"], ())
    lead = [probe.parameters[name.lstrip("\\")] for name in chart["parameters"]
            if name.lstrip("\\") in probe.parameters]
    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": domains(system),
                   "parameters": chart["parameters"], "line_element": chart["line_element"]},
        "chart_line_element": chart_line(system),
        "printer": {"lead": lead},
        "check": lambda built: check(built, system),
    }
    if system != "null_warped":
        # The scalar is the same constant on every chart of the warped holes, written as one factor.
        spec["kretschmann"] = "\\dfrac{12\\left(2\\nu^4 - 4\\nu^2 + 3\\right)}{\\ell^4}"
    return spec


# -- the checks ------------------------------------------------------------------------------------------

def _curvature(g, X):
    n = len(X)
    gi = g.inv()
    gam = [[[sp.together(sum(gi[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                             for d in range(n)) / 2) for c in range(n)] for b in range(n)] for a in range(n)]
    ric = sp.zeros(n, n)
    for b in range(n):
        for d in range(n):
            ric[b, d] = sp.simplify(sum(sp.diff(gam[a][b][d], X[a]) - sp.diff(gam[a][b][a], X[d])
                                        + sum(gam[a][a][f] * gam[f][b][d] - gam[a][d][f] * gam[f][b][a] for f in range(n))
                                        for a in range(n)))
    R = sp.simplify(sum(gi[a, b] * ric[a, b] for a in range(n) for b in range(n)))
    return gam, ric, R


def _cotton_ll(g, X, gam, ric, R, sign):
    """C_mn = g_ma eps^abc nabla_b S_cn, S = Ricci - R g/4, eps^{012} = sign/sqrt(-g) in the chart's order."""
    n = len(X)
    Sm = ric - g * R / 4
    D = [[[sp.diff(Sm[a, b], X[c]) - sum(gam[e][c][a] * Sm[e, b] + gam[e][c][b] * Sm[a, e] for e in range(n))
           for b in range(n)] for a in range(n)] for c in range(n)]
    root = sp.sqrt(sp.factor(sp.simplify(-g.det())))
    up = sp.Matrix(n, n, lambda m, nn: sum(sign * sp.LeviCivita(m, a, b) / root * D[a][b][nn]
                                           for a in range(n) for b in range(n)))
    return g * up


def _tmg(g, X, nu, ell, sign):
    gam, ric, R = _curvature(g, X)
    cotton = _cotton_ll(g, X, gam, ric, R, sign)
    return sp.simplify(ric - g * R / 2 - g / ell ** 2 + ell / (3 * nu) * cotton), ric, R


def _vuorio_scalars(nu, ell):
    """R, R_a^b R_b^a and R_a^b R_b^c R_c^a of the live vuorio_warped_ads page at Omega = nu/ell, m^2 = (nu^2 + 3)/ell^2."""
    return (-6 / ell ** 2, 6 * (nu ** 4 - 2 * nu ** 2 + 3) / ell ** 4,
            -6 * (nu ** 6 + 3 * nu ** 4 - 9 * nu ** 2 + 9) / ell ** 6)


def _scalars(g, ric, R):
    mixed = sp.simplify(g.inv() * ric)
    return (sp.simplify(R), sp.simplify((mixed * mixed).trace()), sp.simplify((mixed * mixed * mixed).trace()))


# Orientation each convention states, as the sign of eps^{012} in the chart's own order of coordinates.
ORIENTATION = {"schwarzschild": -1, "bouchareb_clement": 1, "self_dual": 1, "null_warped": 1}
# Rational parameter values, one with nu^2 < 1 where the chart covers it.
POINTS = {
    "schwarzschild": [(sp.Rational(3, 2), 2, 4, 1), (sp.Rational(5, 4), sp.Rational(1, 3), 9, 4), (sp.Rational(1, 2), 1, 4, 1)],
    "bouchareb_clement": [(sp.Rational(3, 2), 2, 1, 3), (2, sp.Rational(1, 2), 2, sp.Rational(-1, 2))],
    "self_dual": [(sp.Rational(3, 2), 2, 1, -1, sp.Rational(1, 2)), (2, sp.Rational(1, 3), 5, 2, 3)],
    "null_warped": [(2, sp.Rational(1, 3)), (sp.Rational(1, 2), sp.Rational(1, 5))],
    "godel": [(sp.Rational(1, 2), 2, sp.Rational(1, 3), sp.Rational(1, 5)), (sp.Rational(4, 5), sp.Rational(1, 2), 2, sp.Rational(-1, 7))],
}


def _fail(system, what):
    raise AssertionError(f"{METRIC}/{system}: {what}")


def check(chart, system):
    names = SYSTEMS[system]["parameters"]
    par = [chart.reader.parameters[n.lstrip("\\")] for n in names]
    X = list(chart.symbols)
    c = chart.reader.c
    for values in POINTS[system]:
        values = tuple(sp.sympify(v) for v in values)
        if system == "godel":
            nu_, ell_, GM, GJ = values
            at = {par[0]: nu_, par[1]: ell_, par[2]: 1, par[3]: GM, par[4]: GJ, c: 1}
        else:
            at = dict(zip(par, values))
            nu_ = sp.Integer(1) if system == "null_warped" else values[0]
            ell_ = values[0] if system == "null_warped" else values[1]
        g = chart.geo.g.subs(at)
        if system == "godel":
            _check_godel(g, X, nu_, ell_, system)
            gam, ric, R = _curvature(g, X)
        else:
            left, ric, R = _tmg(g, X, nu_, ell_, ORIENTATION[system])
            if left != sp.zeros(3, 3):
                _fail(system, f"topologically massive gravity fails at {values}")
            control, _, _ = _tmg(g, X, nu_ * sp.Rational(11, 10), ell_, ORIENTATION[system])
            if control == sp.zeros(3, 3):
                _fail(system, "the control with nu off by a tenth passes")
            wrong, _, _ = _tmg(g, X, nu_, ell_, -ORIENTATION[system])
            if wrong == sp.zeros(3, 3) and nu_ != 1:
                _fail(system, "the opposite orientation passes too")
        for a, b in zip(_scalars(g, ric, R), _vuorio_scalars(nu_, ell_)):
            if sp.simplify(a - b) != 0:
                _fail(system, f"a curvature scalar differs from the warped anti-de Sitter value at {values}")
    {"schwarzschild": _check_schwarzschild, "bouchareb_clement": _check_bouchareb_clement,
     "self_dual": _check_self_dual, "null_warped": _check_null, "godel": lambda ch: None}[system](chart)


def _check_godel(g, X, nu, ell, system):
    """Einstein-Maxwell-Chern-Simons with A = sqrt(6(1 - nu^2)) r/ell dphi plus a constant:
    G - (3 - nu^2) g/(2 ell^2) = F_ma F_n^a/2 - g F^2/8 and nabla_n F^{mn} = (nu/ell) eps^{mnr} F_nr, eps^{t r phi} = 1/sqrt(-g)."""
    n = 3
    gam, ric, R = _curvature(g, X)
    A = [0, 0, sp.sqrt(6 * (1 - nu ** 2)) * X[1] / ell + sp.Rational(3, 7)]
    F = sp.Matrix(n, n, lambda a, b: sp.diff(A[b], X[a]) - sp.diff(A[a], X[b]))
    gi = g.inv()
    Fup = sp.simplify(gi * F * gi)
    F2 = sp.simplify(sum(F[a, b] * Fup[a, b] for a in range(n) for b in range(n)))
    for il2, ok in (((3 - nu ** 2) / (2 * ell ** 2), True), (1 / ell ** 2, False)):
        einstein = sp.simplify(ric - g * R / 2 - g * il2 - F * gi * F.T / 2 + g * F2 / 8)
        if (einstein == sp.zeros(3, 3)) != ok:
            _fail(system, "the Einstein equation with the gauge field " + ("fails" if ok else "passes its control"))
    root = sp.sqrt(sp.factor(sp.simplify(-g.det())))
    for coupling, ok in ((nu / ell, True), (nu / ell * sp.Rational(11, 10), False)):
        maxwell = [sp.simplify(sum(sp.diff(root * Fup[b, a], X[b]) for b in range(n))
                               + coupling * sum(sp.LeviCivita(a, b, d) * F[b, d] for b in range(n) for d in range(n)))
                   for a in range(n)]
        if all(m == 0 for m in maxwell) != ok:
            _fail(system, "the Maxwell-Chern-Simons equation " + ("fails" if ok else "passes its control"))
    if g[0, 0] != 1:
        _fail(system, "d_t is not a unit spacelike vector")


def _check_schwarzschild(chart):
    """d_t spacelike everywhere, g^rr = 0 on r = r_+-, g_thth = (3(nu^2 - 1)/4) ell^2 r (r - r0), and for nu^2 > 1
    the band of closed timelike circles between 0 and r0 lying at or below r_-, at random holes."""
    nu, ell, rp, rm = (chart.reader.parameters[n] for n in ("nu", "ell", "r_+", "r_-"))
    t, r, th = chart.symbols
    g = chart.geo.g
    if g[0, 0] != 1:
        _fail("schwarzschild", "d_t is not a unit spacelike vector")
    for h in (rp, rm):
        if sp.simplify((1 / g[1, 1]).subs(r, h)) != 0:
            _fail("schwarzschild", "g^rr does not vanish on a horizon")
    s = chart.reader(S)
    r0 = (4 * nu * s - (nu ** 2 + 3) * (rp + rm)) / (3 * (nu ** 2 - 1))
    import verify_metrics as vm
    if vm.norm(g[2, 2] - 3 * (nu ** 2 - 1) * ell ** 2 * r * (r - r0) / 4) != 0:
        _fail("schwarzschild", "g_thth is not 3(nu^2 - 1) ell^2 r (r - r0)/4")
    rng = random.Random(2008)
    for _ in range(200):
        v = 1 + 3 * rng.random()
        minus = 5 * rng.random()
        plus = minus + 5 * rng.random()
        top = float(r0.subs({nu: v, rp: plus, rm: minus}))
        if top > minus + 1e-12:
            _fail("schwarzschild", f"the closed timelike circles reach past r_- at nu = {v}, r_+ = {plus}, r_- = {minus}")


def _check_bouchareb_clement(chart):
    """Anninos and coauthors' (C.5)-(C.9) carry the schwarzschild chart onto this one, compared at random points
    in forty digits: t_S = sqrt(3(nu^2 - 1))/(2 nu) t, theta = -2 phi/sqrt(3(nu^2 - 1)), r = rho + (r_+ + r_-)/2,
    rho_0 = (r_+ - r_-)/2, omega = 2 nu^2/(3(nu^2 - 1)) (r_+ + r_- - sqrt((nu^2 + 3) r_+ r_-)/nu)."""
    import chart_printer as cp
    source = SYSTEMS["schwarzschild"]
    schw = cp.Chart(source["coords"], source["parameters"], chart_line("schwarzschild"), {}, None)
    nu, ell, rho0, om = (chart.reader.parameters[n] for n in ("nu", "ell", "rho_0", "omega"))
    t, rho, phi = chart.symbols
    nS, lS, rp, rm = (schw.reader.parameters[n] for n in ("nu", "ell", "r_+", "r_-"))
    tS, rS, thS = schw.symbols
    rng = random.Random(1972)
    for _ in range(4):
        v = sp.Rational(rng.randint(110, 300), 100)
        L = sp.Rational(rng.randint(50, 200), 100)
        minus = sp.Rational(rng.randint(10, 200), 100)
        plus = minus + sp.Rational(rng.randint(10, 300), 100)
        image = [sp.sqrt(3 * (v ** 2 - 1)) / (2 * v) * t, rho + (plus + minus) / 2, -2 * phi / sp.sqrt(3 * (v ** 2 - 1))]
        J = sp.Matrix(3, 3, lambda i, j: sp.diff(image[i], (t, rho, phi)[j]))
        gS = schw.geo.g.subs({nS: v, lS: L, rp: plus, rm: minus}).subs(dict(zip((tS, rS, thS), image)), simultaneous=True)
        pulled = J.T * gS * J
        here = chart.geo.g.subs({nu: v, ell: L, rho0: (plus - minus) / 2,
                                 om: 2 * v ** 2 / (3 * (v ** 2 - 1)) * (plus + minus - sp.sqrt((v ** 2 + 3) * plus * minus) / v)})
        for _ in range(3):
            point = {t: sp.Rational(rng.randint(-99, 99), 10), rho: sp.Rational(rng.randint(-99, 99), 10),
                     phi: sp.Rational(rng.randint(0, 62), 10)}
            for i in range(3):
                for j in range(3):
                    off = sp.N((pulled[i, j] - here[i, j]).subs(point), 40)
                    if abs(off) > sp.Float("1e-30"):
                        _fail("bouchareb_clement", f"the schwarzschild chart pulled back misses slot {i}{j} by {off}")
    # The band of closed timelike circles sits inside the inner horizon rho = -rho_0 whenever it exists.
    for _ in range(200):
        v = 1 + 3 * rng.random()
        r0 = 0.1 + 5 * rng.random()
        w = -2 * v * r0 / (3 * (v ** 2 - 1)) ** 0.5 + 10 * rng.random()
        disc = (v ** 2 + 3) / (4 * v ** 2) * (w ** 2 - 4 * v ** 2 * r0 ** 2 / (3 * (v ** 2 - 1)))
        if disc > 0 and -w + disc ** 0.5 > -r0 + 1e-12:
            _fail("bouchareb_clement", f"closed timelike circles outside the inner horizon at nu = {v}, rho_0 = {r0}, omega = {w}")


def _check_self_dual(chart):
    """g^xx = 0 on x = x_+-, g_phiphi = 4 nu^2 alpha^2 ell^2/(nu^2 + 3)^2, and d_t spacelike everywhere for nu^2 > 1."""
    nu, ell, xp, xm, al = (chart.reader.parameters[n] for n in ("nu", "ell", "x_+", "x_-", "alpha"))
    t, x, phi = chart.symbols
    g = chart.geo.g
    for h in (xp, xm):
        if sp.simplify((1 / g[1, 1]).subs(x, h)) != 0:
            _fail("self_dual", "g^xx does not vanish on a Killing horizon")
    if sp.simplify(g[2, 2] - 4 * nu ** 2 * al ** 2 * ell ** 2 / (nu ** 2 + 3) ** 2) != 0:
        _fail("self_dual", "the circles of constant t and x do not have length 4 pi nu alpha ell/(nu^2 + 3)")
    half = (xp - xm) / 2
    h = x - (xp + xm) / 2
    if sp.simplify((nu ** 2 + 3) * g[0, 0] - ((4 * nu ** 2 / (nu ** 2 + 3) - 1) * h ** 2 + half ** 2)) != 0:
        _fail("self_dual", "g_tt is not ((k - 1) h^2 + (x_+ - x_-)^2/4)/(nu^2 + 3) with k = 4nu^2/(nu^2 + 3)")


def _check_null(chart):
    """g^rr = 0 on r = 0, d_t null, and for 0 < a < 1/2 both roots of r^2 + r + a^2 negative."""
    ell, a = (chart.reader.parameters[n] for n in ("ell", "a"))
    t, r, th = chart.symbols
    g = chart.geo.g
    if g[0, 0] != 0 or sp.simplify((1 / g[1, 1]).subs(r, 0)) != 0:
        _fail("null_warped", "d_t is not null or r = 0 is not a horizon")
    for value in (sp.Rational(1, 10), sp.Rational(1, 4), sp.Rational(49, 100)):
        roots = sp.solve(r ** 2 + r + value ** 2, r)
        if not all(root.is_real and root < 0 for root in roots):
            _fail("null_warped", f"a root of r^2 + r + a^2 is not negative at a = {value}")
