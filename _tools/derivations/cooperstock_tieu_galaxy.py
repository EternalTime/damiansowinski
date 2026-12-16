"""The charts of the galaxy of Cooperstock and Tieu. cooperstock_tieu_galaxy.md beside this file records
each chart's source and every drawing decision.

Every chart is van Stockum's class of stationary axisymmetric dust in comoving coordinates (t, r, phi, z),
ds^2 = -(c dt - N dphi)^2 + r^2 dphi^2 + e^nu (dr^2 + dz^2), whose dust is at rest exactly when
N_rr - N_r/r + N_zz = 0, r nu_z + N_r N_z = 0 and 2 r nu_r + N_r^2 - N_z^2 = 0, with density
8 pi G rho/c^2 = e^-nu (N_r^2 + N_z^2)/r^2.

    first_order        Cooperstock and Tieu, arXiv:astro-ph/0507619 (2005), their (1)-(12) and Table 1, and
                       Int. J. Mod. Phys. A 22, 2293 (2007), their appendix with the factor r in N: N of
                       first order and nu of second, which is first order in G, N the sum of ten modes
                       -r C_n k_n e^(-k_n|z|) J_1(k_n r) of their Milky Way fit. vm.ORDERS declares the order.
    balasin_grumiller  Balasin and Grumiller, Int. J. Mod. Phys. D 17, 475 (2008), astro-ph/0602519, their
                       (24)-(26): N a sum of distances to the points z = +-r_0 and z = +-R of the axis, with
                       nu = nu_0 - (1/2) sum_ij c_i c_j ln(rho_i rho_j + (z - z_i)(z - z_j) + r^2) solving the
                       exact equations, nu_0 chosen so that the axis between z = -r_0 and z = r_0 is regular.
    single_mode        de Araujo and Wang, Gen. Relativ. Gravit. 32, 1971 (2000), gr-qc/0004082: one mode
                       N = alpha r e^(-k|z|) J_1(kr) with nu = -(alpha^2 k r/2) e^(-2k|z|) J_0(kr) J_1(kr),
                       an exact solution, here with the wave number k kept.

check holds the first chart's Einstein tensor, cut to second order, to dust at rest with Cooperstock and
Tieu's density for their Milky Way fit, and the other two charts' Einstein tensors to dust at rest exactly,
at points in thirty digits, each with the control nu = 0, which fails.
"""
import mpmath
import sympy as sp

METRIC = "cooperstock_tieu_galaxy"
CHARTS = ("first_order", "balasin_grumiller", "single_mode")
NAMES = {"first_order": "Milky Way Fit to First Order", "balasin_grumiller": "Balasin-Grumiller",
         "single_mode": "Single Bessel Mode"}

COORDS = ["t", "r", "\\phi", "z"]
LINE = "ds^2 = -\\left({c}dt - N\\,d\\phi\\right)^2 + r^2d\\phi^2 + e^{\\nu}\\left(dr^2 + dz^2\\right)"
FUNCTIONS = ["N = N(r,z)", "\\nu = \\nu(r,z)"]
REGION = ["t \\in (-\\infty, \\infty)", "r \\in [0, \\infty)", "\\phi \\in [0, 2\\pi)", "z \\in (-\\infty, \\infty)"]

# Cooperstock and Tieu's Table 1 for the Milky Way: k_n in kpc^-1 and -C_n k_n, with r, z and N in kpc.
MILKY_WAY = [
    ("0.06870930165", "0.0012636497740"), ("0.15771651740", "0.0004520156256"),
    ("0.24724936890", "0.0001785404942"), ("0.33690098400", "0.0002946610499"),
    ("0.42659764880", "0.0000103378815"), ("0.51631611340", "0.0002127633340"),
    ("0.60604676080", "-0.0000221015927"), ("0.69578490080", "0.0001346275993"),
    ("0.78552797510", "-0.0000123824930"), ("0.87527447050", "0.0000666973093"),
]

BG_DISTANCES = ["s_1 = \\sqrt{r^2 + \\left(z + r_0\\right)^2}", "s_2 = \\sqrt{r^2 + \\left(z - r_0\\right)^2}",
                "S_1 = \\sqrt{r^2 + \\left(z + R\\right)^2}", "S_2 = \\sqrt{r^2 + \\left(z - R\\right)^2}"]
BG_N = "\\dfrac{V_0}{2c}\\left(2R - 2r_0 + s_1 + s_2 - S_1 - S_2\\right)"

A = ("\\left(\\dfrac{1}{s_1} + \\dfrac{1}{s_2} - \\dfrac{1}{S_1} - \\dfrac{1}{S_2}\\right)")
B = ("\\left(\\dfrac{z + r_0}{s_1} + \\dfrac{z - r_0}{s_2} - \\dfrac{z + R}{S_1} - \\dfrac{z - R}{S_2}\\right)")
BG_NU0 = "\\nu_0 = \\dfrac{V_0^2}{2c^2}\\ln\\dfrac{4Rr_0}{\\left(R + r_0\\right)^2}"
BG_NU = ("\\nu = \\nu_0 - \\dfrac{V_0^2}{4c^2}\\ln\\dfrac{4s_1\\,s_2\\,S_1\\,S_2\\left(s_1\\,s_2 + r^2 + z^2 - r_0^2\\right)"
         "\\left(S_1\\,S_2 + r^2 + z^2 - R^2\\right)}{\\left(s_1\\,S_1 + r^2 + \\left(z + r_0\\right)\\left(z + R\\right)\\right)"
         "\\left(s_1\\,S_2 + r^2 + \\left(z + r_0\\right)\\left(z - R\\right)\\right)"
         "\\left(s_2\\,S_1 + r^2 + \\left(z - r_0\\right)\\left(z + R\\right)\\right)"
         "\\left(s_2\\,S_2 + r^2 + \\left(z - r_0\\right)\\left(z - R\\right)\\right)}")

SYSTEMS = {
    "first_order": {
        "parameters": FUNCTIONS,
        "domains": REGION + ["z = 0 \\;\\text{(a layer, where } \\partial_zN \\text{ jumps)}"],
    },
    "balasin_grumiller": {
        "parameters": ["V_0", "r_0", "R"] + BG_DISTANCES + FUNCTIONS,
        "domains": REGION + ["r = 0,\\ r_0 < |z| < R \\;\\text{(singular rods)}"],
    },
    "single_mode": {
        "parameters": FUNCTIONS + ["\\alpha", "k"],
        "domains": REGION + ["z = 0 \\;\\text{(a layer, where } \\partial_zN \\text{ jumps)}"],
    },
}

# The metric as the line element writes it, e^nu uncut, and its exact inverse.
COMPONENTS = {
    "metric_components": {("t", "t"): "-1", ("t", "\\phi"): "N", ("\\phi", "t"): "N",
                          ("r", "r"): "e^{\\nu}", ("z", "z"): "e^{\\nu}", ("\\phi", "\\phi"): "r^2 - N^2"},
    "inverse_metric_components": {("t", "t"): "-1 + \\dfrac{N^2}{r^2}", ("t", "\\phi"): "\\dfrac{N}{r^2}",
                                  ("\\phi", "t"): "\\dfrac{N}{r^2}", ("r", "r"): "e^{-\\nu}", ("z", "z"): "e^{-\\nu}",
                                  ("\\phi", "\\phi"): "\\dfrac{1}{r^2}"},
}

COMMON = {"t": "T", "r": "L", "\\phi": "1", "z": "L", "N": "L", "\\nu": "1"}
DIMENSIONS = {
    (METRIC, "first_order"): dict(COMMON),
    (METRIC, "balasin_grumiller"): {**COMMON, "V_0": "L/T", "r_0": "L", "R": "L", "s_1": "L", "s_2": "L",
                                    "S_1": "L", "S_2": "L", "\\nu_0": "1"},
    (METRIC, "single_mode"): {**COMMON, "\\alpha": "1", "k": "1/L"},
}
ORDERS = {(METRIC, "first_order"): ({"N": 1, "nu": 2}, 2, None)}
# Every chart holds N and nu as declared functions of r and z; each chart's parameters give their closed forms,
# which check writes in at points.
HELD, RATES, SQUARED, DIFFERENCED = {}, {}, set(), set()
DIGITS = 30


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in SYSTEMS]


def reader(system):
    import verify_metrics as vm
    key = (METRIC, system)
    return vm.Reader(COORDS, SYSTEMS[system]["parameters"], (), held=HELD.get(key, ()), rates=RATES.get(key),
                     kept=ORDERS.get(key), squares=key in SQUARED)


def written(c):
    return LINE.replace("{c}", "c\\," if c else "")


def chart_spec(system):
    """One chart: its line element, the line element its tensors are computed from, the printer's order of
    names, and the check of the chart at points."""
    probe = reader(system)
    r, z = probe.symbol["r"], probe.symbol["z"]
    n, nu = probe.parameters["N"], probe.parameters["nu"]
    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": COORDS, "domains": SYSTEMS[system]["domains"],
                   "parameters": SYSTEMS[system]["parameters"], "line_element": written(True)},
        "chart_line_element": written(False),
            "components": COMPONENTS,
        "check": lambda built: check(built, system),
        # R is Balasin and Grumiller's outer radius, so no chart of the page names the Ricci scalar R.
        "bare_scalar": True,
    }
    spec["printer"] = {"lead": [n, nu, r, z]}
    if system == "balasin_grumiller":
        names = [probe.parameters[s] for s in ("s_1", "s_2", "S_1", "S_2")]
        spec["printer"] = {"lead": [n, nu] + names + [r, z, probe.parameters["V_0"], probe.parameters["r_0"],
                                                       probe.parameters["R"]]}
    if system == "first_order":
        spec["printer"]["rising"] = [n, nu]
    return spec


def milky_way(r, z):
    """Cooperstock and Tieu's N for the Milky Way above the plane and its nu, both in kpc, as sympy."""
    modes = [(sp.Float(k, DIGITS), -sp.Float(t, DIGITS)) for k, t in MILKY_WAY]
    n = sum(-a * r * sp.exp(-k * z) * sp.besselj(1, k * r) for k, a in modes)
    nu = sum(-am * an * km * kn * r * sp.exp(-(km + kn) * z)
             * (sp.besselj(0, km * r) * sp.besselj(1, kn * r) + sp.besselj(0, kn * r) * sp.besselj(1, km * r))
             / (2 * (km + kn)) for km, am in modes for kn, an in modes)
    return n, nu


def one_mode(r, z, alpha, k):
    """de Araujo and Wang's mode above the plane and its exact nu."""
    n = alpha * r * sp.exp(-k * z) * sp.besselj(1, k * r)
    nu = -(alpha ** 2 * k * r / 2) * sp.exp(-2 * k * z) * sp.besselj(0, k * r) * sp.besselj(1, k * r)
    return n, nu


def _value(expr, at):
    return sp.N(expr.xreplace(at), DIGITS)


def dust_residuals(einstein, n_expr, nu_expr, funcs, coords, exact):
    """The Einstein tensor less dust at rest, G_ab - kappa rho u_a u_b with u_a = (-1, 0, N, 0), as
    expressions in r and z once N and nu are written out."""
    n_f, nu_f = funcs
    t, r, ph, z = coords
    written_out = {n_f: n_expr, nu_f: nu_expr}
    nr, nz = sp.diff(n_expr, r), sp.diff(n_expr, z)
    kappa_rho = (nr ** 2 + nz ** 2) / r ** 2 * (sp.exp(-nu_expr) if exact else 1)
    u = [-1, 0, n_expr, 0]
    out = []
    for i in range(4):
        for j in range(i, 4):
            g = sp.sympify(einstein[i][j]).subs(written_out).doit()
            dust = kappa_rho * u[i] * u[j]
            if not exact:
                # First order in G keeps kappa rho alone, of second order in N, in G_tt.
                dust = kappa_rho if (i, j) == (0, 0) else 0
            out.append(((i, j), g - dust))
    return out, kappa_rho


def balasin_grumiller(r, z, v, r0, big_r):
    """Balasin and Grumiller's N and nu written out, with v = V_0/c."""
    v, r0, big_r = sp.sympify(v), sp.sympify(r0), sp.sympify(big_r)
    s1, s2 = sp.sqrt(r ** 2 + (z + r0) ** 2), sp.sqrt(r ** 2 + (z - r0) ** 2)
    S1, S2 = sp.sqrt(r ** 2 + (z + big_r) ** 2), sp.sqrt(r ** 2 + (z - big_r) ** 2)
    n = v / 2 * (2 * big_r - 2 * r0 + s1 + s2 - S1 - S2)
    nu0 = v ** 2 / 2 * sp.log(4 * r0 * big_r / (big_r + r0) ** 2)
    num = (4 * s1 * s2 * S1 * S2 * (s1 * s2 + r ** 2 + z ** 2 - r0 ** 2) * (S1 * S2 + r ** 2 + z ** 2 - big_r ** 2))
    den = ((s1 * S1 + r ** 2 + (z + r0) * (z + big_r)) * (s1 * S2 + r ** 2 + (z + r0) * (z - big_r))
           * (s2 * S1 + r ** 2 + (z - r0) * (z + big_r)) * (s2 * S2 + r ** 2 + (z - r0) * (z - big_r)))
    nu = nu0 - v ** 2 / 4 * sp.log(num / den)
    return {"s_1": s1, "s_2": s2, "S_1": S1, "S_2": S2, "N": n, "nu": nu}


def check_balasin_grumiller(chart):
    name = f"{METRIC}/balasin_grumiller"
    reader_ = chart.reader
    t, r, ph, z = chart.symbols
    p = reader_.parameters
    c = reader_.c
    einstein = chart.geo.einstein_ll()
    for v0, r0, big_r, rr, zz in [(sp.Rational(1, 3), 1, 9, sp.Rational(7, 10), sp.Rational(3, 10)),
                                  (sp.Rational(1, 5), 2, 11, sp.Rational(5), sp.Rational(-22, 10)),
                                  (sp.Rational(1, 4), 1, 30, sp.Rational(40), sp.Rational(4))]:
        explicit = balasin_grumiller(r, z, v0, r0, big_r)
        n_x = explicit["N"]
        nr, nz = sp.diff(n_x, r), sp.diff(n_x, z)
        kappa_rho = sp.exp(-explicit["nu"]) * (nr ** 2 + nz ** 2) / r ** 2
        at = {r: rr, z: zz}
        params = {p["V_0"]: v0, c: 1, p["r_0"]: r0, p["R"]: big_r, r: rr, z: zz}
        u = [-1, 0, _value(n_x, at), 0]
        scale = abs(_value(kappa_rho, at))
        bare = abs(_value((nr ** 2 + nz ** 2) / r ** 2, at))
        for i in range(4):
            for j in range(i, 4):
                g = sp.N(sp.sympify(einstein[i][j]).subs({p["N"]: n_x, p["nu"]: explicit["nu"]}).doit()
                         .xreplace(params), DIGITS)
                if abs(g - scale * u[i] * u[j]) > scale * sp.Float("1e-18"):
                    raise AssertionError(f"{name}: G_{COORDS[i]}{COORDS[j]} is not dust at rest at {at}")
        g = sp.N(sp.sympify(einstein[0][0]).subs({p["N"]: n_x, p["nu"]: explicit["nu"]}).doit().xreplace(params),
                 DIGITS)
        if abs(g - bare) <= scale * sp.Float("1e-12"):
            raise AssertionError(f"{name}: the control without e^-nu in the density agrees, so the check is empty")


def check(chart, system):
    name = f"{METRIC}/{system}"
    if system == "balasin_grumiller":
        return check_balasin_grumiller(chart)
    reader_ = chart.reader
    coords = chart.symbols
    t, r, ph, z = coords
    funcs = (reader_.parameters["N"], reader_.parameters["nu"])
    einstein = chart.geo.einstein_ll()
    if system == "first_order":
        n_expr, nu_expr = milky_way(r, z)
        points = [{r: sp.Rational(8), z: sp.Rational(3, 10)}, {r: sp.Rational(3), z: sp.Rational(6, 5)},
                  {r: sp.Rational(15), z: sp.Rational(1, 20)}]
        exact = False
    else:
        alpha, k = reader_.parameters["alpha"], reader_.parameters["k"]
        n_expr, nu_expr = one_mode(r, z, alpha, k)
        points = [{r: sp.Rational(7, 10), z: sp.Rational(3, 10), alpha: sp.Rational(3, 5), k: sp.Rational(4, 3)},
                  {r: sp.Rational(23, 10), z: sp.Rational(11, 10), alpha: sp.Rational(-2, 7), k: sp.Rational(5, 2)}]
        exact = True
    residuals, kappa_rho = dust_residuals(einstein, n_expr, nu_expr, funcs, coords, exact)
    for at in points:
        scale = abs(_value(kappa_rho, at))
        for (i, j), res in residuals:
            if abs(_value(res, at)) > scale * sp.Float("1e-18"):
                raise AssertionError(f"{name}: G_{COORDS[i]}{COORDS[j]} is not dust at rest at {at}")
    control, _ = dust_residuals(einstein, n_expr, 0 * r, funcs, coords, exact)
    at = points[0]
    scale = abs(_value(kappa_rho, at))
    if all(abs(_value(res, at)) <= scale * sp.Float("1e-6") for _, res in control):
        raise AssertionError(f"{name}: the control nu = 0 is dust at rest too, so the check is empty")
