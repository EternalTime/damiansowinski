"""The charts of the spacetimes whose curvature invariants all vanish. vsi_spacetimes.md beside this
file records each chart's source and every drawing decision.

Every chart is in the signature (-,+,+,+), with 2 du dv for the plane of the rays.

    canonical_recurrent  Coley, Fuster, Hervik and Pelavas, CQG 23 (2006) 7431, hep-th/0611019, their (8),
                         (20), (21) in four dimensions with epsilon = 0: W_1 = 0, and W_2, H_1 = H^(1) and
                         H_0 = H^(0) free functions of u, x and y; the same as Pravda, Pravdova, Coley and
                         Milson, CQG 19 (2002) 6213, gr-qc/0209024, their (49) and Table 2 with v -> -v and
                         zeta = (x + iy)/sqrt 2.
    canonical_general    the same with epsilon = 1: W_1 = -2v/x and H = v^2/(2x^2) + vH_1 + H_0, x > 0.
    petrov               Petrov's vacuum of type III in the coordinates of Hervik, Pravda and Pravdova,
                         CQG 31 (2014) 215005, arXiv 1311.0234, their (61), times l^2 so that the
                         coordinates are pure numbers; the founding article's (A.40) with v -> -v.
    fuster_van_holten    Fuster and van Holten, PRD 72 (2005) 024011, gr-qc/0505159, their (1), (10a)-(10c),
                         (13) and (14) with f = 0 and g real, turned to (-,+,+,+) by u -> -u, with
                         z = (x + iy)/sqrt 2 and z + zbar measured in units of l inside the logarithm.

Every chart is held at rational points in thirty digits, with test functions that are no special case,
to: the vector d_v null, geodesic, and free of expansion, shear and twist; every component of the
Riemann tensor of boost weight zero or more in the frame of d_v zero, which with the last is the
founding article's Theorem 1; a component of boost weight -1 of the Weyl tensor that is not zero, so
type III; R = 0 and K = 0; and the field equations each source states.
"""
import sympy as sp

METRIC = "vsi_spacetimes"
CHARTS = ("canonical_recurrent", "canonical_general", "petrov", "fuster_van_holten")
NAMES = {"canonical_recurrent": "Canonical, $\\epsilon = 0$",
         "canonical_general": "Canonical, $\\epsilon = 1$",
         "petrov": "Petrov",
         "fuster_van_holten": "Fuster-van Holten"}

REALS = " \\in (-\\infty, \\infty)"
ENVELOPE = "x = 0 \\;\\text{(the envelope of the wave fronts)}"
FREE = ["W_2 = W_2(u,x,y)", "H_1 = H_1(u,x,y)", "H_0 = H_0(u,x,y)"]
LOG = "\\ln\\left(\\dfrac{\\sqrt{2}\\,x}{\\ell}\\right)"

SYSTEMS = {
    "canonical_recurrent": {
        "coords": ["u", "v", "x", "y"],
        "parameters": FREE + ["H = vH_1 + H_0"],
        "domains": ["u" + REALS, "v" + REALS, "x" + REALS, "y" + REALS],
        "line_element": "ds^2 = 2\\,du\\left(dv + H\\,du + W_2\\,dy\\right) + dx^2 + dy^2",
        "chart": "ds^2 = 2\\,du\\,dv + 2\\left(vH_1 + H_0\\right)du^2 + 2W_2\\,du\\,dy + dx^2 + dy^2"},
    "canonical_general": {
        "coords": ["u", "v", "x", "y"],
        "parameters": FREE + ["W_1 = -\\dfrac{2v}{x}", "H = \\dfrac{v^2}{2x^2} + vH_1 + H_0"],
        "domains": ["u" + REALS, "v" + REALS, "x \\in (0, \\infty)", "y" + REALS, ENVELOPE],
        "line_element": "ds^2 = 2\\,du\\left(dv + H\\,du + W_1\\,dx + W_2\\,dy\\right) + dx^2 + dy^2",
        "chart": ("ds^2 = 2\\,du\\,dv + \\left(\\dfrac{v^2}{x^2} + 2vH_1 + 2H_0\\right)du^2"
                  " - \\dfrac{4v}{x}du\\,dx + 2W_2\\,du\\,dy + dx^2 + dy^2")},
    "petrov": {
        "coords": ["u", "v", "x", "y"],
        "parameters": ["\\ell"],
        "domains": ["u" + REALS, "v" + REALS, "x" + REALS, "y" + REALS],
        "line_element": ("ds^2 = \\ell^2\\left(2\\,du\\,dv - x\\left(v + e^x\\right)du^2"
                         " + e^x\\left(dx^2 + e^{-2u}dy^2\\right)\\right)")},
    "fuster_van_holten": {
        "coords": ["u", "v", "x", "y"],
        "parameters": ["g = g(u)", "\\sigma = \\sigma(u)", "\\ell"],
        "domains": ["u" + REALS, "v" + REALS, "x \\in (0, \\infty)", "y" + REALS, ENVELOPE],
        "line_element": ("ds^2 = 2\\,du\\,dv + 2\\left(gx - \\dfrac{2v}{x}\\right)du\\,dx - 2gy\\,du\\,dy"
                         " + \\left(\\dfrac{v^2}{x^2} - 2gv + g^2\\left(x^2 + y^2\\right)"
                         " - 4\\sigma x^2\\left(" + LOG + " - 1\\right)\\right)du^2 + dx^2 + dy^2")},
}

_LENGTHS = {"u": "L", "v": "L", "x": "L", "y": "L"}
_FREE_DIMENSIONS = {"W_2": "1", "H_1": "1/L", "H_0": "1", "H": "1"}
DIMENSIONS = {
    (METRIC, "canonical_recurrent"): {**_LENGTHS, **_FREE_DIMENSIONS},
    (METRIC, "canonical_general"): {**_LENGTHS, **_FREE_DIMENSIONS, "W_1": "1"},
    (METRIC, "petrov"): {"u": "1", "v": "1", "x": "1", "y": "1", "\\ell": "L"},
    (METRIC, "fuster_van_holten"): {**_LENGTHS, "g": "1/L", "\\sigma": "1/L^2", "\\ell": "L"},
}
HELD = {}
RATES = {}
DIGITS = 30
TOLERANCE = sp.Float("1e-20")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def reader(system):
    import verify_metrics as vm
    chart = SYSTEMS[system]
    return vm.Reader(chart["coords"], chart["parameters"], ())


def chart_spec(system):
    """One chart: its line element, the line element its tensors are computed from, the printer's
    order of names, and the check of the chart at points."""
    chart = SYSTEMS[system]
    probe = reader(system)
    coords = [probe.symbol[c] for c in chart["coords"]]
    functions = [f for name, (f, _) in probe.functions.items() if f not in probe.held]
    constants = [v for name, v in probe.parameters.items()
                 if isinstance(v, sp.Symbol) and v not in coords]
    lead = functions + constants + coords
    return {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": chart["line_element"]},
        "chart_line_element": chart.get("chart", chart["line_element"]),
        # A coordinate stands before a function in a product, vH_1 as the line element writes it.
        "printer": {"lead": lead, "factors": coords + constants + functions, "flip": False},
        "check": lambda built: check(built, system),
    }


# Rational points (u, v, x, y), with x > 0 for the charts that stop at the envelope x = 0.
POINTS = [(sp.Rational(3, 10), sp.Rational(-7, 5), sp.Rational(6, 5), sp.Rational(2, 5)),
          (sp.Rational(-11, 10), sp.Rational(9, 10), sp.Rational(1, 2), sp.Rational(-13, 10)),
          (sp.Rational(7, 4), sp.Rational(2, 3), sp.Rational(17, 10), sp.Rational(1, 4))]


def test_functions(u, x, y):
    """Smooth functions that are no special case: no symmetry, every derivative the tensors reach alive."""
    return {"W_2": (3 * x - y) / 5 + u * x * y / 7 + sp.sin(u + x) / 3,
            "H_1": (x ** 2 - y) / 4 + sp.cos(u) / 5 + u * x * y / 9,
            "H_0": (x ** 3 - 3 * x * y ** 2) / 6 + u ** 2 * y / 3 + sp.sin(x * y) / 2,
            "g": sp.Rational(1, 2) + u / 5 + sp.sin(u) / 7,
            "sigma": sp.Rational(3, 4) + sp.cos(u) / 4}


def frame(g, coords):
    """The null frame of d_v: l = d_v, n with n.n = 0 and n.l = -1, and the unit vectors along x and y
    made orthogonal to both; each a column of components."""
    l = sp.Matrix([0, 1, 0, 0])
    e2 = sp.Matrix([0, 0, 1, 0])
    e3 = sp.Matrix([0, 0, 0, 1])
    # n = -(d_u + a d_v + b d_x + c d_y) with b, c making n orthogonal to e2, e3 in the chart's own
    # transverse metric, and a making n null.
    gxx, gxy, gyy = g[2, 2], g[2, 3], g[3, 3]
    gux, guy = g[0, 2], g[0, 3]
    det = gxx * gyy - gxy ** 2
    b = -(gyy * gux - gxy * guy) / det
    c = -(gxx * guy - gxy * gux) / det
    t = sp.Matrix([1, 0, b, c])
    a = -(t.T * g * t)[0, 0] / (2 * g[0, 1])
    n = -(t + a * l)
    return l, n, e2, e3


def check(chart, system):
    """The chart at points, as the module's docstring lists."""
    import verify_metrics as vm
    name = f"{METRIC}/{system}"
    geo, g = chart.geo, chart.geo.g
    X = list(chart.symbols)
    u, v, x, y = X
    P = chart.reader.parameters

    tests = test_functions(u, x, y)
    put_names = {}
    for key, value in tests.items():
        if key in P and isinstance(P[key], sp.core.function.AppliedUndef):
            put_names[P[key]] = value
    if "ell" in P:
        put_names[P["ell"]] = sp.Rational(7, 3)

    def put(e):
        e = sp.sympify(e)
        if put_names:
            e = e.subs(put_names).doit()
        return e

    def value(e, at):
        return sp.N(put(e).subs(at), DIGITS)

    def vanishes(e, what, points):
        for at in points:
            number = complex(value(e, at))
            if abs(number) > TOLERANCE:
                raise AssertionError(f"{name}: {what} at {at}: {number}")

    def alive(e, what, points):
        if all(abs(complex(value(e, at))) < 1e-6 for at in points):
            raise AssertionError(f"{name}: {what} vanishes at every point")

    points = [dict(zip(X, p)) for p in POINTS]
    R = geo.riemann_llll()
    W = geo.weyl_llll()
    ricci = geo.ricci_ll()
    gamma = geo.christoffel_ull()

    # The rays d_v: null, geodesic, and with no expansion, shear or twist. With l_a = g_av = delta_a^u,
    # nabla_a l_b = -Gamma^u_ab, so the rays are geodesic where Gamma^u_vb = 0 and free of expansion,
    # shear and twist where Gamma^u_ij = 0 on the front.
    for b in range(1, 4):
        vanishes(g[1, b], f"g_v{b} = 0: d_v null and l_a = g_va along du", points)
    for b in range(4):
        vanishes(vm._at(gamma, (0, 1, b)), f"Gamma^u_v{b} = 0, the rays geodesic", points)
    for i in (2, 3):
        for j in (2, 3):
            vanishes(vm._at(gamma, (0, i, j)), f"Gamma^u_{i}{j} = 0, no expansion, shear or twist", points)

    # The frame of d_v and the components of each boost weight.
    l, n, e2, e3 = frame(g, X)
    vanishes((l.T * g * n)[0, 0] + g[0, 1], "n.l = -g_uv", points)
    vanishes((n.T * g * n)[0, 0], "n.n = 0", points)
    for e in (e2, e3):
        vanishes((e.T * g * n)[0, 0], "n orthogonal to the front", points)
    vectors = {"l": l, "n": n, "2": e2, "3": e3}
    weight = {"l": 1, "n": -1, "2": 0, "3": 0}

    def component(T, names):
        total = 0
        cols = [vectors[k] for k in names]
        for a in range(4):
            if cols[0][a] == 0:
                continue
            for b in range(4):
                if cols[1][b] == 0:
                    continue
                for c in range(4):
                    if cols[2][c] == 0:
                        continue
                    for d in range(4):
                        if cols[3][d] == 0:
                            continue
                        entry = vm._at(T, (a, b, c, d))
                        if entry != 0:
                            total += cols[0][a] * cols[1][b] * cols[2][c] * cols[3][d] * entry
        return total

    from itertools import product
    labels = list(vectors)
    seen = set()
    minus_one = []
    for names in product(labels, repeat=4):
        if names[0] == names[1] or names[2] == names[3]:
            continue
        key = (frozenset([names[0], names[1]]), frozenset([names[2], names[3]]))
        boost = sum(weight[k] for k in names)
        if key in seen:
            continue
        seen.add(key)
        if boost >= 0:
            vanishes(component(R, names), f"the Riemann component {''.join(names)} of boost weight {boost}", points)
        elif boost == -1:
            minus_one.append(names)

    # The Ricci tensor and the source each chart states.
    if system == "petrov":
        for a in range(4):
            for b in range(4):
                vanishes(vm._at(ricci, (a, b)), f"R_{a}{b} = 0, a vacuum", points)
    elif system == "fuster_van_holten":
        g_, s_ = P["g"], P["sigma"]
        want = 2 * (s_ - g_ ** 2)
        for a in range(4):
            for b in range(4):
                vanishes(vm._at(ricci, (a, b)) - (want if (a, b) == (0, 0) else 0),
                         f"R_ab = 2(sigma - g^2) du du alone, slot {a}{b}", points)
        theirs = fuster_van_holten_metric(u, v, x, y, P["g"], P["sigma"], P["ell"])
        for a in range(4):
            for b in range(a, 4):
                vanishes(g[a, b] - theirs[a, b], f"Fuster and van Holten's (1), (10), (14) at f = 0, slot {a}{b}",
                         points)
    else:
        # Every component of the Ricci tensor carries a lower index u: R_ab l^b = 0, the Ricci tensor null.
        for a in range(4):
            for b in range(4):
                if a != 0 and b != 0 or 1 in (a, b):
                    vanishes(vm._at(ricci, (a, b)), f"R_{a}{b} = 0", points)

    # A component of boost weight -1 of the Weyl tensor that does not vanish: type III. At g = 0
    # Fuster and van Holten's chart is of type N.
    weyl_minus_one = sum(component(W, names) ** 2 for names in minus_one)
    alive(weyl_minus_one, "every Weyl component of boost weight -1", points)
    if system == "fuster_van_holten":
        at_zero = {P["g"]: 0}
        for names in minus_one:
            e = sp.sympify(component(W, names)).subs(at_zero).doit()
            vanishes(e, "a Weyl component of boost weight -1 at g = 0, type N", points)
    vanishes(geo.ricci_scalar(), "R = 0", points)
    vanishes(geo.kretschmann(), "K = 0", points)


def fuster_van_holten_metric(u, v, x, y, g, sigma, ell):
    """Fuster and van Holten's metric (1) with P = 1, (10b), (10c), W^0 = gz and H^0 from (14) at f = 0,
    as a matrix in (u, v, x, y), with their u = -u, z = (x + iy)/sqrt 2, g real and z + zbar in units of ell:
    ds^2 = -2dU(dv + W dz + Wbar dzbar + H dU) + 2 dz dzbar."""
    U = sp.Symbol("U", real=True)
    z = (x + sp.I * y) / sp.sqrt(2)
    zb = (x - sp.I * y) / sp.sqrt(2)
    s = z + zb
    gU = g.subs(u, -U)
    sU = sigma.subs(u, -U)
    W0 = gU * z
    W = W0 - 2 * v / s
    Wb = gU * zb - 2 * v / s
    H0 = -gU * gU * z * zb + sU * s ** 2 * (sp.log(s / ell) - 1)
    H = H0 + (W0 + gU * zb) * v / s - v ** 2 / s ** 2
    X = [U, v, x, y]
    dz = [sp.diff(z, c) for c in X]
    dzb = [sp.diff(zb, c) for c in X]
    dU = [1, 0, 0, 0]
    dv = [0, 1, 0, 0]
    m = sp.zeros(4, 4)
    for a in range(4):
        for b in range(4):
            m[a, b] = (-(dU[a] * (dv[b] + W * dz[b] + Wb * dzb[b] + H * dU[b])
                         + dU[b] * (dv[a] + W * dz[a] + Wb * dzb[a] + H * dU[a]))
                       + (dz[a] * dzb[b] + dz[b] * dzb[a]))
    J = sp.diag(-1, 1, 1, 1)
    pulled = (J.T * m * J).subs(U, -u)
    return pulled.applyfunc(lambda e: sp.simplify(sp.expand(e)))
