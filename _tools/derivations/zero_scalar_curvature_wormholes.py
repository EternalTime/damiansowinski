"""The charts of the two families of static, spherically symmetric spacetimes with vanishing scalar curvature
that each keep half of Schwarzschild's metric. zero_scalar_curvature_wormholes.md beside this file records
each chart's source and every drawing decision.

The family with Schwarzschild's space, Dadhich, Kar, Mukherjee and Visser, gr-qc/0109069, Phys. Rev. D 65,
064004 (2002), their (12) with m = r_s/2:

    ds^2 = -(kappa + lambda sqrt(1 - r_s/r))^2 c^2 dt^2 + dr^2/(1 - r_s/r) + r^2 dOmega^2.

    space_areal     their (12), on the side of the throat r = r_s where sqrt(-g_tt) tends to kappa + lambda; the
                    other side is the same chart with lambda -> -lambda (their p. 4 on the two roots).
    space_isotropic their (15), r = rho (1 + r_s/(4 rho))^2, both sides in one chart, the throat at rho = r_s/4.
    space_throat    Casadio, Fabbri and Mazzacurati, gr-qc/0111072, Phys. Rev. D 65, 084040 (2002), their (24)
                    with kappa = eta/(1 + eta) and lambda = 1/(1 + eta): r = r_s + x^2, both sides.
    space_compact   Bronnikov and Kim, gr-qc/0212112, Phys. Rev. D 67, 064027 (2003), their (29) with 2m = r_s,
                    kappa = 1 - b and lambda = b: r = r_s/(1 - v^2), v = sqrt(1 - r_s/r) on the first side.

The family with Schwarzschild's g_tt, Casadio, Fabbri and Mazzacurati's case I, their (8) with
r_0 = (3 r_s/4)(1 + eta), and Bronnikov and Kim's (16) with 2m = r_s:

    lapse_areal     ds^2 = -(1 - r_s/r) c^2 dt^2 + (1 - 3r_s/(4r)) dr^2/((1 - r_s/r)(1 - r_0/r)) + r^2 dOmega^2.
    lapse_throat    their (18) and Bronnikov and Kim's (17): r = r_0 + y^2, both sides.

Every chart is held, at rational points in forty digits, to R = 0, which on a brane is all the vacuum equations
G_ab = -E_ab with a traceless projected Weyl tensor E_ab ask of a metric; to the stress of the worker's own
computation in maths.md (no energy density in the first family, and the densities and pressures of
Bronnikov and Kim's (18) in the second); to the Kretschmann scalar at the throat or the horizon; to the first
chart of its family pulled back, on each side; and at kappa = 0 or r_0 = 3r_s/4 to the published charts of
schwarzschild and einstein_rosen_bridge.
"""
import json

import sympy as sp

METRIC = "zero_scalar_curvature_wormholes"
CHARTS = ("space_areal", "space_isotropic", "space_throat", "space_compact", "lapse_areal", "lapse_throat")
SPACE = ("space_areal", "space_isotropic", "space_throat", "space_compact")
NAMES = {"space_areal": "Schwarzschild's Space, Areal Radius",
         "space_isotropic": "Schwarzschild's Space, Isotropic",
         "space_throat": "Schwarzschild's Space, Through the Throat",
         "space_compact": "Schwarzschild's Space, Compact",
         "lapse_areal": "Schwarzschild's $g_{tt}$, Areal Radius",
         "lapse_throat": "Schwarzschild's $g_{tt}$, Through the Throat"}
RADIAL = {"space_areal": "r", "space_isotropic": "\\rho", "space_throat": "x", "space_compact": "v",
          "lapse_areal": "r", "lapse_throat": "y"}
COORDS = {s: ["t", RADIAL[s], "\\theta", "\\phi"] for s in CHARTS}
AREAL = {"space_isotropic": "r = \\rho\\left(1 + \\dfrac{r_s}{4\\rho}\\right)^2",
         "space_throat": "r = x^2 + r_s",
         "space_compact": "r = \\dfrac{r_s}{1 - v^2}",
         "lapse_throat": "r = y^2 + r_0"}
PARAMETERS = {s: (["r_s", "\\kappa", "\\lambda"] if s in SPACE else ["r_s", "r_0"])
              + ([AREAL[s]] if s in AREAL else []) for s in CHARTS}
SPHERE = "\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"
ANGLES = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]
TIME = "t \\in (-\\infty, \\infty)"
NAKED = "\\;\\text{(a naked singularity, for } 0 < |\\kappa| < |\\lambda|\\text{)}"
DOMAINS = {
    "space_areal": [TIME, "r \\in [r_s, \\infty)"] + ANGLES
    + ["r = r_s \\;\\text{(the throat, for } \\kappa \\neq 0\\text{; the horizon, for } \\kappa = 0\\text{)}",
       "r = \\dfrac{\\lambda^2r_s}{\\lambda^2 - \\kappa^2} \\;\\text{(a naked singularity, for } "
       "-1 < \\kappa/\\lambda < 0\\text{)}"],
    "space_isotropic": [TIME, "\\rho \\in (0, \\infty)"] + ANGLES
    + ["\\rho = r_s/4 \\;\\text{(the throat)}", "\\rho \\to 0 \\;\\text{(the far end of the other side)}",
       "\\rho = \\dfrac{r_s\\left(\\lambda - \\kappa\\right)}{4\\left(\\lambda + \\kappa\\right)}" + NAKED],
    "space_throat": [TIME, "x \\in (-\\infty, \\infty)"] + ANGLES
    + ["x = 0 \\;\\text{(the throat)}", "\\kappa\\sqrt{x^2 + r_s} + \\lambda x = 0" + NAKED],
    "space_compact": [TIME, "v \\in (-1, 1)"] + ANGLES
    + ["v = 0 \\;\\text{(the throat)}", "v \\to \\pm 1 \\;\\text{(the two far ends)}",
       "v = -\\kappa/\\lambda" + NAKED],
    "lapse_areal": [TIME, "r \\in [r_0, \\infty)"] + ANGLES
    + ["r_0 \\ge 3r_s/4",
       "r = r_s \\;\\text{(the horizon, for } r_0 < r_s\\text{)}",
       "r = r_0 \\;\\text{(the throat, for } r_0 > r_s\\text{; the smallest sphere, inside the horizon, for } "
       "3r_s/4 < r_0 < r_s\\text{)}"],
    "lapse_throat": [TIME, "y \\in (-\\infty, \\infty)"] + ANGLES
    + ["r_0 > 3r_s/4",
       "y = 0 \\;\\text{(the throat, for } r_0 > r_s\\text{)}",
       "y = \\pm\\sqrt{r_s - r_0} \\;\\text{(the horizons, for } r_0 < r_s\\text{)}",
       "y = 0 \\;\\text{(the double horizon, for } r_0 = r_s\\text{)}"],
}
_ANGLE_DIMENSIONS = {"t": "T", "\\theta": "1", "\\phi": "1", "r_s": "L"}
DIMENSIONS = {
    (METRIC, "space_areal"): {**_ANGLE_DIMENSIONS, "r": "L", "\\kappa": "1", "\\lambda": "1"},
    (METRIC, "space_isotropic"): {**_ANGLE_DIMENSIONS, "\\rho": "L", "r": "L", "\\kappa": "1", "\\lambda": "1"},
    (METRIC, "space_throat"): {**_ANGLE_DIMENSIONS, "x": "L**(1/2)", "r": "L", "\\kappa": "1", "\\lambda": "1"},
    (METRIC, "space_compact"): {**_ANGLE_DIMENSIONS, "v": "1", "r": "L", "\\kappa": "1", "\\lambda": "1"},
    (METRIC, "lapse_areal"): {**_ANGLE_DIMENSIONS, "r": "L", "r_0": "L"},
    (METRIC, "lapse_throat"): {**_ANGLE_DIMENSIONS, "y": "L**(1/2)", "r": "L", "r_0": "L"},
}
HELD = {}
RATES = {}
DIGITS = 40
TOLERANCE = sp.Float("1e-25")
THETA = sp.Rational(7, 10)


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def line(system, c2):
    """The line element of a chart, with c2 standing before dt^2."""
    if system == "space_areal":
        return ("ds^2 = -\\left(\\kappa + \\lambda\\sqrt{1 - \\dfrac{r_s}{r}}\\right)^2" + c2 + "dt^2"
                " + \\dfrac{dr^2}{1 - \\dfrac{r_s}{r}} + r^2" + SPHERE)
    if system == "space_isotropic":
        return ("ds^2 = -\\left(\\kappa + \\lambda\\,\\dfrac{4\\rho - r_s}{4\\rho + r_s}\\right)^2" + c2 + "dt^2"
                " + \\left(1 + \\dfrac{r_s}{4\\rho}\\right)^4\\left(d\\rho^2 + \\rho^2" + SPHERE + "\\right)")
    if system == "space_throat":
        return ("ds^2 = -\\left(\\kappa + \\dfrac{\\lambda x}{\\sqrt{x^2 + r_s}}\\right)^2" + c2 + "dt^2"
                " + 4\\left(x^2 + r_s\\right)dx^2 + \\left(x^2 + r_s\\right)^2" + SPHERE)
    if system == "space_compact":
        return ("ds^2 = -\\left(\\kappa + \\lambda v\\right)^2" + c2 + "dt^2"
                " + \\dfrac{4r_s^2\\,dv^2}{\\left(1 - v^2\\right)^4} + \\dfrac{r_s^2}{\\left(1 - v^2\\right)^2}" + SPHERE)
    if system == "lapse_areal":
        return ("ds^2 = -\\left(1 - \\dfrac{r_s}{r}\\right)" + c2 + "dt^2"
                " + \\dfrac{\\left(1 - \\dfrac{3r_s}{4r}\\right)dr^2}{\\left(1 - \\dfrac{r_s}{r}\\right)"
                "\\left(1 - \\dfrac{r_0}{r}\\right)} + r^2" + SPHERE)
    return ("ds^2 = -\\dfrac{y^2 + r_0 - r_s}{y^2 + r_0}" + c2 + "dt^2"
            " + \\dfrac{\\left(y^2 + r_0\\right)\\left(4y^2 + 4r_0 - 3r_s\\right)}{y^2 + r_0 - r_s}dy^2"
            " + \\left(y^2 + r_0\\right)^2" + SPHERE)


# The Kretschmann scalar of the first family, (6 r_s^2/r^6)(1 + lambda^2 v^2/N^2) with v = sqrt(1 - r_s/r) and
# N = kappa + lambda v, written in each chart's own radius; maths.md derives it.
KRETSCHMANN = {
    "space_areal": ("\\dfrac{6r_s^2}{r^6}\\left(1 + \\dfrac{\\lambda^2\\left(r - r_s\\right)}"
                    "{\\left(\\kappa\\sqrt{r} + \\lambda\\sqrt{r - r_s}\\right)^2}\\right)"),
    "space_isotropic": ("\\dfrac{6r_s^2}{r^6}\\left(1 + \\dfrac{\\lambda^2\\left(4\\rho - r_s\\right)^2}"
                        "{\\left(4\\left(\\kappa + \\lambda\\right)\\rho + \\left(\\kappa - \\lambda\\right)r_s\\right)^2}"
                        "\\right)"),
    "space_throat": ("\\dfrac{6r_s^2}{r^6}\\left(1 + \\dfrac{\\lambda^2x^2}"
                     "{\\left(\\kappa\\sqrt{x^2 + r_s} + \\lambda x\\right)^2}\\right)"),
    "space_compact": ("\\dfrac{6r_s^2}{r^6}\\left(1 + \\dfrac{\\lambda^2v^2}{\\left(\\kappa + \\lambda v\\right)^2}"
                      "\\right)"),
}
# The second family's scalar with its numerator grouped by powers of r_0, three pieces where the expanded
# numerator has twelve terms, on both of its charts, the throat chart in its areal radius r = y^2 + r_0.
LAPSE_KRETSCHMANN = ("\\dfrac{64r_0^2\\left(24r^4 - 88r^3r_s + 150r^2r_s^2 - 108r\\,r_s^3 + 27r_s^4\\right)"
                     " + 192r\\,r_0\\,r_s\\left(4r^3 - 28r^2r_s + 30r\\,r_s^2 - 9r_s^3\\right)"
                     " + 24r^2r_s^2\\left(68r^2 - 84r\\,r_s + 27r_s^2\\right)}{r^6\\left(4r - 3r_s\\right)^4}")
KRETSCHMANN.update({"lapse_areal": LAPSE_KRETSCHMANN, "lapse_throat": LAPSE_KRETSCHMANN})


def reader(system):
    import verify_metrics as vm
    key = (METRIC, system)
    return vm.Reader(COORDS[system], PARAMETERS[system], (), held=HELD.get(key, ()), rates=RATES.get(key))


def chart_spec(system):
    """One chart: its line element with c, the same in x^0 = ct, how its values are grouped, and the check."""
    probe = reader(system)
    X = probe.symbol[RADIAL[system]]
    P = probe.parameters
    rs = P["r_s"]
    wholes, named = [], {}
    if system in SPACE:
        kappa, lam = P["kappa"], P["lambda"]
        lead = [kappa, lam, X, rs]
        # The factors that recur in the first family are written whole: (kappa^2 - lambda^2) r + lambda^2 r_s,
        # the product of the lapses of the two sides times r, and its likes in the other radii.
        whole = {"space_areal": ((kappa ** 2 - lam ** 2) * X + lam ** 2 * rs,
                                 "\\left(\\kappa^2 - \\lambda^2\\right)r + \\lambda^2r_s"),
                 "space_throat": ((kappa ** 2 - lam ** 2) * X ** 2 + kappa ** 2 * rs,
                                  "\\left(\\kappa^2 - \\lambda^2\\right)x^2 + \\kappa^2r_s"),
                 "space_isotropic": (4 * (kappa + lam) * X + (kappa - lam) * rs,
                                     "4\\left(\\kappa + \\lambda\\right)\\rho + \\left(\\kappa - \\lambda\\right)r_s")}
        if system in whole:
            placeholder = sp.Symbol("ZSCw")
            poly, text = whole[system]
            wholes.append((placeholder, poly))
            named[placeholder] = text
    else:
        # The second family's sums are ordered as its line element writes them, y^2 + r_0 - r_s, and the
        # constant 4r_0 - 3r_s, which vanishes for Schwarzschild's metric, is written whole with its sign outside.
        r0 = P["r_0"]
        lead = [X, r0, rs]
        placeholder = sp.Symbol("ZSCq")
        wholes.append((placeholder, 4 * r0 - 3 * rs))
        named[placeholder] = "4r_0 - 3r_s"
    # The compact chart writes (1 + v)(1 - v) as 1 - v^2, as its line element does.
    square = sp.Symbol("ZSCv") if system == "space_compact" else None
    if square is not None:
        named[square] = "1 - v^2"

    def pretty(value):
        out = sp.Integer(1)
        powers = {}
        for factor in sp.Mul.make_args(sp.factor(value)):
            base, k = (factor.base, factor.exp) if factor.is_Pow else (factor, sp.Integer(1))
            if base.is_Add:
                for placeholder, poly in wholes:
                    if sp.expand(base - poly) == 0:
                        base = placeholder
                    elif sp.expand(base + poly) == 0 and k.is_Integer:
                        base, out = placeholder, out * (-1) ** k
            if square is not None and base.is_Add and k.is_Integer:
                if sp.expand(base - (1 + X)) == 0:
                    powers["up"] = powers.get("up", 0) + k
                    continue
                for sign in (1, -1):
                    if sp.expand(base - sign * (1 - X)) == 0:
                        powers["down"] = powers.get("down", 0) + k
                        out *= sign ** k
                        break
                else:
                    out *= base ** k
                    continue
                continue
            out *= base ** k
        if powers:
            up, down = powers.get("up", 0), powers.get("down", 0)
            both = min(up, down) if up > 0 else max(up, down) if up < 0 and down < 0 else 0
            if up * down <= 0:
                both = 0
            out *= square ** both * (1 + X) ** (up - both) * (1 - X) ** (down - both)
        return out

    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": COORDS[system], "domains": DOMAINS[system],
                   "parameters": PARAMETERS[system], "line_element": line(system, "c^2")},
        "chart_line_element": line(system, ""),
        "printer": {"lead": lead, "factors": lead, "flip": False, "named": named},
        "pretty": pretty,
        "check": lambda chart: check(chart, system),
    }
    if system in KRETSCHMANN:
        spec["kretschmann"] = KRETSCHMANN[system]
    return spec


def published_metric(vm, metric_id, system_id):
    """A live page's chart as (reader, matrix of its metric components, its coordinates)."""
    data = json.loads((vm.METRICS_DIR / f"{metric_id}.json").read_text(encoding="utf-8"))
    chart = next(c for c in data["coordinates"] if c["id"] == system_id)
    read = vm.Reader(chart["coords"], [p["symbol"] for p in chart["parameters"]], ())
    values = {tuple(e["indices"]): e["value"] for e in chart["metric_components"]}
    n = len(chart["coords"])
    matrix = sp.Matrix(n, n, lambda i, j: read(values.get((chart["coords"][i], chart["coords"][j]), "0")))
    return read, matrix, chart["coords"]


# Points (r_s, kappa, lambda) of the first family: wormholes with either sign of lambda, a wormhole with kappa < 0,
# and a member with a naked singularity on the far side, checked where its lapse does not vanish.
SPACE_POINTS = [(sp.Integer(1), sp.Rational(7, 5), -sp.Rational(3, 10)),
                (sp.Integer(2), sp.Rational(3, 2), sp.Rational(1, 2)),
                (sp.Rational(3, 2), -sp.Integer(2), sp.Integer(1)),
                (sp.Rational(1, 2), sp.Rational(1, 4), sp.Integer(1))]
# Points (r_s, r_0) of the second family: a wormhole, a regular black hole and a member near r_0 = 3r_s/4.
LAPSE_POINTS = [(sp.Integer(1), sp.Rational(3, 2)), (sp.Integer(2), sp.Rational(9, 5)),
                (sp.Rational(1, 2), sp.Rational(2, 5))]


def areal_of(system, X, rs, r0=None):
    """The areal radius r and, for the first family, v = sqrt(1 - r_s/r) with its sign, in a chart's radius."""
    if system == "space_areal":
        return X, sp.sqrt(1 - rs / X)
    if system == "space_isotropic":
        return (4 * X + rs) ** 2 / (16 * X), (4 * X - rs) / (4 * X + rs)
    if system == "space_throat":
        return X ** 2 + rs, X / sp.sqrt(X ** 2 + rs)
    if system == "space_compact":
        return rs / (1 - X ** 2), X
    if system == "lapse_areal":
        return X, None
    return X ** 2 + r0, None


def check(chart, system):
    """The chart at rational points in forty digits, as the module's docstring lists."""
    import verify_metrics as vm
    geo, g = chart.geo, chart.geo.g
    X = list(chart.symbols)
    x = X[1]
    P = chart.reader.parameters
    rs = P["r_s"]
    name = f"{METRIC}/{system}"
    G = geo.raise_indices(geo.einstein_ll(), 2, (0,))

    def vanishes(e, what, points):
        for subs in points:
            value = sp.N(sp.sympify(e).subs(subs).subs(X[2], THETA), DIGITS)
            if abs(complex(value)) > TOLERANCE:
                raise AssertionError(f"{name}: {what} fails at {subs}: {value}")

    R, K = geo.ricci_scalar(), geo.kretschmann()
    if system in SPACE:
        kappa, lam = P["kappa"], P["lambda"]
        r, v = areal_of(system, x, rs)
        N = kappa + lam * v
        # Coordinate values on both sides of the throat, away from the naked singularity of the last point.
        sides = {"space_areal": [sp.Rational(13, 7), sp.Rational(11, 3)],
                 "space_isotropic": [sp.Rational(3, 5), sp.Rational(1, 9), sp.Rational(17, 10)],
                 "space_throat": [sp.Rational(4, 5), -sp.Rational(1, 3), sp.Rational(9, 4)],
                 "space_compact": [sp.Rational(3, 5), -sp.Rational(1, 4), sp.Rational(9, 10)]}[system]
        points = [{rs: a, kappa: k, lam: l, x: s * (a if system in ("space_areal", "space_isotropic") else 1)}
                  for a, k, l in SPACE_POINTS for s in sides]
        points = [p for p in points if abs(sp.N(N.subs(p))) > 0.05]
        vanishes(R, "R = 0", points)
        vanishes(vm._at(G, (0, 0)), "G^t_t = 0, no energy density", points)
        vanishes(vm._at(G, (1, 1)) + kappa * rs / (r ** 3 * N), "G^r_r = -kappa r_s/(r^3 N)", points)
        vanishes(vm._at(G, (2, 2)) - kappa * rs / (2 * r ** 3 * N), "G^theta_theta = kappa r_s/(2 r^3 N)", points)
        vanishes(K - 6 * rs ** 2 / r ** 6 * (1 + lam ** 2 * v ** 2 / N ** 2), "K = (6r_s^2/r^6)(1 + lambda^2 v^2/N^2)",
                 points)
        quarter = sp.Rational(1, 4) if system == "space_isotropic" else 0
        if system != "space_areal":
            at_throat = [{rs: a, kappa: k, lam: l, x: quarter * a} for a, k, l in SPACE_POINTS]
            vanishes(K - 6 / rs ** 4, "K = 6/r_s^4 at the throat", at_throat)
            vanishes(sp.diff(r, x), "the throat as the least sphere", at_throat)
        else:
            # Far out on this side, -g_tt/(kappa + lambda)^2 = 1 - 2M/r with 2M = lambda r_s/(kappa + lambda).
            for a, k, l in SPACE_POINTS[:3]:
                far = sp.Integer(10) ** 24
                got = sp.N(((g[0, 0] / (k + l) ** 2 + 1) * x).subs({rs: a, kappa: k, lam: l, x: far}), DIGITS)
                want = sp.N(l * a / (k + l), DIGITS)
                if abs(got - want) > sp.Float("1e-18"):
                    raise AssertionError(f"{name}: the mass far out is {got}, not lambda r_s/(kappa + lambda) = {want}")
            # At kappa = 0 and lambda = 1, the published spherical chart of schwarzschild.
            compare_published(vm, chart, "schwarzschild", "spherical", {kappa: 0, lam: 1}, {"r_s": rs}, name,
                              [{rs: a, x: a * s} for a, _, _ in SPACE_POINTS for s in (sp.Rational(13, 7), 3)])
            return
        # The first chart of the family pulled back on the side v > 0, and with lambda -> -lambda on the side v < 0.
        first = reader("space_areal")
        first_g = vm.metric_from_line_element(first, line("space_areal", ""), COORDS["space_areal"])
        swap = {first.parameters["r_s"]: rs, first.parameters["kappa"]: kappa, first.symbol["t"]: X[0],
                first.symbol["\\theta"]: X[2], first.symbol["\\phi"]: X[3]}
        J = sp.diag(1, sp.diff(r, x), 1, 1)
        for p in points:
            side = 1 if sp.N(v.subs(p)) > 0 else -1
            mine = first_g.subs(swap, simultaneous=True).subs(first.parameters["lambda"], side * lam)
            pulled = J.T * mine.subs(first.symbol["r"], r) * J
            for a in range(4):
                for c in range(4):
                    vanishes(pulled[a, c] - g[a, c], f"the first chart pulled back, slot {a}{c}", [p])
        # At kappa = 0 and lambda = 1, the published isotropic and bridge charts of einstein_rosen_bridge.
        if system in ("space_isotropic", "space_throat"):
            other = {"space_isotropic": "isotropic", "space_throat": "bridge"}[system]
            compare_published(vm, chart, "einstein_rosen_bridge", other, {kappa: 0, lam: 1}, {"r_s": rs}, name,
                              [{rs: a, x: s * (a if system == "space_isotropic" else 1)}
                               for a, _, _ in SPACE_POINTS for s in sides])
        return

    r0 = P["r_0"]
    r, _ = areal_of(system, x, rs, r0)
    sides = {"lapse_areal": [sp.Rational(11, 10), sp.Rational(5, 4), sp.Rational(7, 2)], "lapse_throat": [sp.Rational(1, 3), -sp.Rational(6, 5),
                                                                                    sp.Rational(5, 2)]}[system]
    points = [{rs: a, r0: b, x: (b * s if system == "lapse_areal" else s)} for a, b in LAPSE_POINTS for s in sides]
    points = [p for p in points if abs(sp.N((r - rs).subs(p))) > 0.05]
    vanishes(R, "R = 0", points)
    w = 4 * r - 3 * rs
    q = 4 * r0 - 3 * rs
    vanishes(vm._at(G, (0, 0)) + rs * q / (r ** 2 * w ** 2), "G^t_t = -r_s(4r_0 - 3r_s)/(r^2(4r - 3r_s)^2)", points)
    vanishes(vm._at(G, (1, 1)) + q / (r ** 2 * w), "G^r_r = -(4r_0 - 3r_s)/(r^2(4r - 3r_s))", points)
    vanishes(vm._at(G, (2, 2)) - (2 * r - rs) * q / (r ** 2 * w ** 2),
             "G^theta_theta = (2r - r_s)(4r_0 - 3r_s)/(r^2(4r - 3r_s)^2)", points)
    if system == "lapse_areal":
        # The Kretschmann scalar on the horizon, and the surface gravity sqrt(1 - r_0/r_s)/r_s there.
        horizon = [{rs: a, r0: b, x: a} for a, b in LAPSE_POINTS]
        vanishes(K - 8 * (40 * r0 ** 2 - 72 * r0 * rs + 33 * rs ** 2) / rs ** 6, "K on r = r_s", horizon)
        f, h = -g[0, 0], g[1, 1]
        for a, b in LAPSE_POINTS:
            if b >= a:
                continue
            near = {rs: a, r0: b, x: a * (1 + sp.Rational(1, 10) ** 30)}
            got = sp.N((sp.diff(f, x) ** 2 / (4 * f * h)).subs(near), DIGITS)
            if abs(got - (1 - sp.Rational(b) / a) / a ** 2) > sp.Float("1e-20"):
                raise AssertionError(f"{name}: the surface gravity squared is {got} at r_0 = {b}, r_s = {a}")
        compare_published(vm, chart, "schwarzschild", "spherical", {r0: sp.Rational(3, 4) * rs}, {"r_s": rs}, name,
                          [{rs: a, x: a * s} for a, _ in LAPSE_POINTS for s in (sp.Rational(5, 4), 3)])
        return
    # The areal chart of the family pulled back on either side; the chart is even in y.
    first = reader("lapse_areal")
    first_g = vm.metric_from_line_element(first, line("lapse_areal", ""), COORDS["lapse_areal"])
    swap = {first.parameters["r_s"]: rs, first.parameters["r_0"]: r0, first.symbol["t"]: X[0],
            first.symbol["\\theta"]: X[2], first.symbol["\\phi"]: X[3]}
    J = sp.diag(1, sp.diff(r, x), 1, 1)
    pulled = J.T * first_g.subs(swap, simultaneous=True).subs(first.symbol["r"], r) * J
    for a in range(4):
        for c in range(4):
            vanishes(pulled[a, c] - g[a, c], f"the areal chart pulled back, slot {a}{c}", points)
    vanishes(sp.diff(r, x), "the throat as the least sphere", [{rs: a, r0: b, x: 0} for a, b in LAPSE_POINTS])


def compare_published(vm, chart, metric_id, system_id, at, names, name, points):
    """The chart at the parameter values `at` against a live page's chart in the same coordinates, at points."""
    read, other, coords = published_metric(vm, metric_id, system_id)
    swap = dict(zip((read.symbol[c] for c in coords), chart.symbols))
    swap.update({read.parameters[n]: value for n, value in names.items()})
    other = other.subs(swap, simultaneous=True)
    mine = chart.geo.g.subs(at)
    for subs in points:
        for a in range(4):
            for c in range(4):
                gap = sp.N((mine[a, c] - other[a, c]).subs(subs).subs(chart.symbols[2], THETA), DIGITS)
                if abs(complex(gap)) > TOLERANCE:
                    raise AssertionError(f"{name}: at {at} the chart misses {metric_id}/{system_id} in slot {a}{c}")
