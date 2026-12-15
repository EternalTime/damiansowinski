"""Bubbles of nothing made from black holes by continuing their time to a circle chi and an angle of
their sphere to a time. Every chart is in the signature (-,+,...,+), every coordinate and parameter
is a pure number or a length, and no factor of c appears:

    witten      Witten's coordinates, Dowker, Gauntlett, Gibbons and Horowitz, hep-th/9507143 (DGGH),
                eq. (3.26), and Aharony, Fabinger, Horowitz and Silverstein, hep-th/0204158 (AFHS),
                eq. (2.3) at D = 5, with DGGH's mu written r_0^2 and x^5 written chi;
    static      DGGH eq. (3.25), the same spacetime in the static coordinates of the de Sitter space of
                three dimensions that the slices of constant r and chi are;
    kerr        AFHS eq. (3.1), Kerr's black hole with t = i chi, theta - pi/2 = i tau and a = i beta;
    kerr_milne  AFHS eq. (3.7), the same in t = sinh(tau);
    kerr_five   DGGH eq. (3.24), Kerr's black hole of five dimensions with one rotation, continued in
                its time, its rotation parameter and the angle psi = i t, with mu = r_0^2 and alpha = beta;
    ads_five    Balasubramanian and Ross, hep-th/0205290, eq. (2), with their l written L;
    ads_four    Birmingham and Rinaldi, hep-th/0205246, eq. (3) at d = 4 and k = 1, with 2M = r_0.

Each check works at points: the Ricci tensor against R_ab = 0 or R_ab = -((D - 1)/L^2) g_ab, the
period of chi against 4 pi/f'(r_b) where g_chi chi = 1/g_rr = f, the Kerr bubbles' Killing vector
d_chi + Omega d_phi against vanishing at r = r_b with surface gravity 1/R, and the charts that cover
one spacetime against each other under their maps. black_hole_bubbles.md beside this file derives
each chart and records its source.
"""
import random

import mpmath
import sympy as sp

METRIC = "black_hole_bubbles"
CHARTS = ("witten", "static", "kerr", "kerr_milne", "kerr_five", "ads_five", "ads_four")
NAMES = {"witten": "Witten", "static": "Static", "kerr": "Kerr", "kerr_milne": "Kerr, Milne Time",
         "kerr_five": "Kerr, Five Dimensions", "ads_five": "Anti-de Sitter, Five Dimensions",
         "ads_four": "Anti-de Sitter, Four Dimensions"}

REALS = " \\in (-\\infty, \\infty)"
BUBBLE_R0 = "r = r_0 \\;\\text{(the bubble)}"
BUBBLE = "r = r_b \\;\\text{(the bubble)}"
BOOST = "\\theta \\to \\pi/2 \\;\\text{(the horizon of the boost)}"
SPHERE = ["\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"]

COORDS = {"witten": ["\\tau", "r", "\\theta", "\\phi", "\\chi"], "static": ["t", "r", "\\theta", "\\phi", "\\chi"],
          "kerr": ["\\tau", "r", "\\phi", "\\chi"], "kerr_milne": ["t", "r", "\\phi", "\\chi"],
          "kerr_five": ["t", "r", "\\theta", "\\phi", "\\chi"], "ads_five": ["\\tau", "r", "\\theta", "\\phi", "\\chi"],
          "ads_four": ["\\tau", "r", "\\phi", "\\chi"]}
PARAMETERS = {"witten": ["r_0"], "static": ["r_0"], "kerr": ["r_0", "\\beta", "r_b"],
              "kerr_milne": ["r_0", "\\beta", "r_b"], "kerr_five": ["r_0", "\\beta", "r_b"],
              "ads_five": ["r_0", "L", "r_b"], "ads_four": ["r_0", "L", "r_b"]}
DOMAINS = {
    "witten": ["\\tau" + REALS, "r \\in [r_0, \\infty)"] + SPHERE + ["\\chi \\in [0, 2\\pi r_0)", BUBBLE_R0],
    "static": ["t" + REALS, "r \\in [r_0, \\infty)", "\\theta \\in [0, \\pi/2)", "\\phi \\in [0, 2\\pi)",
               "\\chi \\in [0, 2\\pi r_0)", BUBBLE_R0, BOOST],
    "kerr": ["\\tau" + REALS, "r \\in [r_b, \\infty)", "\\phi \\in [0, 2\\pi)", "\\chi \\in [0, 2\\pi R)", BUBBLE],
    "kerr_milne": ["t" + REALS, "r \\in [r_b, \\infty)", "\\phi \\in [0, 2\\pi)", "\\chi \\in [0, 2\\pi R)", BUBBLE],
    "kerr_five": ["t" + REALS, "r \\in [r_b, \\infty)", "\\theta \\in [0, \\pi/2)", "\\phi \\in [0, 2\\pi)",
                  "\\chi \\in [0, 2\\pi R)", BUBBLE, BOOST],
    "ads_five": ["\\tau" + REALS, "r \\in [r_b, \\infty)"] + SPHERE + ["\\chi \\in [0, 2\\pi L^2r_b/(2r_b^2 + L^2))", BUBBLE],
    "ads_four": ["\\tau" + REALS, "r \\in [r_b, \\infty)", "\\phi \\in [0, 2\\pi)",
                 "\\chi \\in [0, 4\\pi L^2r_b/(3r_b^2 + L^2))", BUBBLE],
}
LINES = {
    "witten": ("ds^2 = \\left(1 - \\dfrac{r_0^2}{r^2}\\right)d\\chi^2 + \\dfrac{dr^2}{1 - r_0^2/r^2} + r^2\\left(-d\\tau^2 "
               "+ \\cosh^2\\tau\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)\\right)"),
    "static": ("ds^2 = \\left(1 - \\dfrac{r_0^2}{r^2}\\right)d\\chi^2 + \\dfrac{dr^2}{1 - r_0^2/r^2} + r^2\\left(-\\cos^2\\theta\\,dt^2 "
               "+ d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"),
    "kerr": ("ds^2 = -\\left(r^2 + \\beta^2\\sinh^2\\tau\\right)d\\tau^2 + d\\chi^2 + \\left(r^2 - \\beta^2\\right)\\cosh^2\\tau\\,d\\phi^2 "
             "- \\dfrac{r_0\\,r}{r^2 + \\beta^2\\sinh^2\\tau}\\left(d\\chi + \\beta\\cosh^2\\tau\\,d\\phi\\right)^2 "
             "+ \\dfrac{r^2 + \\beta^2\\sinh^2\\tau}{r^2 - \\beta^2 - r_0\\,r}dr^2"),
    "kerr_milne": ("ds^2 = -\\dfrac{r^2 + \\beta^2t^2}{1 + t^2}dt^2 + d\\chi^2 + \\left(r^2 - \\beta^2\\right)\\left(1 + t^2\\right)d\\phi^2 "
                   "- \\dfrac{r_0\\,r}{r^2 + \\beta^2t^2}\\left(d\\chi + \\beta\\left(1 + t^2\\right)d\\phi\\right)^2 "
                   "+ \\dfrac{r^2 + \\beta^2t^2}{r^2 - \\beta^2 - r_0\\,r}dr^2"),
    "kerr_five": ("ds^2 = d\\chi^2 + \\left(r^2 - \\beta^2\\right)\\sin^2\\theta\\,d\\phi^2 - \\dfrac{r_0^2}{r^2 - \\beta^2\\cos^2\\theta}"
                  "\\left(d\\chi + \\beta\\sin^2\\theta\\,d\\phi\\right)^2 + \\left(r^2 - \\beta^2\\cos^2\\theta\\right)"
                  "\\left(\\dfrac{dr^2}{r^2 - \\beta^2 - r_0^2} + d\\theta^2\\right) - r^2\\cos^2\\theta\\,dt^2"),
    "ads_five": ("ds^2 = \\left(1 + \\dfrac{r^2}{L^2} - \\dfrac{r_0^2}{r^2}\\right)d\\chi^2 + \\dfrac{dr^2}{1 + r^2/L^2 - r_0^2/r^2} "
                 "+ r^2\\left(-d\\tau^2 + \\cosh^2\\tau\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)\\right)"),
    "ads_four": ("ds^2 = \\left(1 + \\dfrac{r^2}{L^2} - \\dfrac{r_0}{r}\\right)d\\chi^2 + \\dfrac{dr^2}{1 + r^2/L^2 - r_0/r} "
                 "+ r^2\\left(-d\\tau^2 + \\cosh^2\\tau\\,d\\phi^2\\right)"),
}
# The numerators each chart keeps whole, as its line element writes them.
WHOLE = {"witten": ["r^2 - r_0^2"], "static": ["r^2 - r_0^2"], "kerr_five": ["r^2 - \\beta^2\\cos^2\\theta"],
         "ads_five": [], "ads_four": [], "kerr": [], "kerr_milne": []}
HYPERBOLIC = {"witten": "\\tau", "kerr": "\\tau", "ads_five": "\\tau", "ads_four": "\\tau"}

_DIMS = {"\\tau": "1", "t": "1", "r": "L", "\\theta": "1", "\\phi": "1", "\\chi": "L",
         "r_0": "L", "\\beta": "L", "r_b": "L", "L": "L"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + PARAMETERS[s]} for s in CHARTS}

DIGITS = 30
TOLERANCE = mpmath.mpf("1e-20")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


# -- printing ----------------------------------------------------------------------------------------

def _whole(polys):
    """A `pretty` step that writes each polynomial in `polys` back as one factor wherever sympy split it
    into pieces that stand to one power, as the line element writes r^2 - r_0^2 whole."""
    sets = [[b for b, _ in sp.factor_list(p)[1]] for p in polys]

    def step(value):
        powers = sp.Mul.make_args(value)
        bases = {}
        for f in powers:
            b, e = (f.base, f.exp) if f.is_Pow else (f, sp.Integer(1))
            bases[b] = bases.get(b, 0) + e
        for whole, pieces in zip(polys, sets):
            if len(pieces) < 2:
                continue
            found = [bases.get(b, bases.get(-b, 0)) for b in pieces]
            n = found[0]
            if n and all(k == n for k in found):
                sign = 1
                for b in pieces:
                    if b in bases:
                        del bases[b]
                    else:
                        del bases[-b]
                        sign *= (-1) ** n
                bases[whole] = bases.get(whole, 0) + n
                bases[sp.Integer(-1)] = bases.get(sp.Integer(-1), 0) + (0 if sign == 1 else 1)
        return sp.Mul(*[b ** e for b, e in bases.items()], evaluate=False)
    return step


def _cosine(theta):
    """A `pretty` step for a chart whose metric holds sin(theta) and cos(theta): every even power of
    sin(theta) is written in cos(theta), at most one sin(theta) is left in each part of a value, the value
    is factored, (cos(theta) - 1)^n (cos(theta) + 1)^n is written back as (-1)^n sin^(2n)(theta), so that
    r^2 - beta^2 cos^2(theta) prints as the line element writes it, and every other sum is written in
    whichever of sin^2 and cos^2 leaves it fewer terms."""
    s, k = sp.symbols("_s _k")
    relation = [s ** 2 + k ** 2 - 1]

    def reduce(p):
        return sp.expand(sp.reduced(sp.expand(p), relation, s, k)[1])

    def step(value):
        x = sp.sympify(value).xreplace({sp.cot(theta): k / s, sp.tan(theta): s / k}).xreplace({sp.sin(theta): s, sp.cos(theta): k})
        num, den = (reduce(q) for q in sp.fraction(sp.together(x)))
        out = sp.factor(sp.cancel(num / den))
        bases = {}
        for f in sp.Mul.make_args(out):
            b, e = (f.base, f.exp) if f.is_Pow else (f, sp.Integer(1))
            bases[b] = bases.get(b, 0) + e
        low, high = k - 1, k + 1
        if low in bases and high in bases and bases[low] == bases[high]:
            n = bases.pop(low)
            bases.pop(high)
            bases[s] = bases.get(s, 0) + 2 * n
            bases[sp.Integer(-1)] = bases.get(sp.Integer(-1), 0) + n
        # A sum is written in whichever of sin^2 and cos^2 leaves it fewer terms, the cosine where they tie.
        for b in [b for b in bases if b.is_Add]:
            sine = sp.expand(b.replace(lambda p: p.is_Pow and p.base == k and p.exp.is_Integer and p.exp > 1,
                                       lambda p: k ** (int(p.exp) % 2) * (1 - s ** 2) ** (int(p.exp) // 2)))
            if len(sp.Add.make_args(sine)) < len(sp.Add.make_args(b)):
                bases[sine] = bases.get(sine, 0) + bases.pop(b)
        out = sp.Mul(*[b ** e for b, e in bases.items()])
        return out.xreplace({s: sp.sin(theta), k: sp.cos(theta)})
    return step


def chart_spec(system):
    """One chart of the bubbles, printed from its line element."""
    import chart_printer as cp
    import verify_metrics as vm

    coords, parameters = COORDS[system], PARAMETERS[system]
    probe = vm.Reader(coords, parameters, ())
    P, X = probe.parameters, probe.symbol
    polys = [probe(text) for text in WHOLE[system]]
    keep = _whole(polys)
    if system in HYPERBOLIC:
        hyper = cp.hyperbolic(X[HYPERBOLIC[system]])

        def pretty(value):
            return keep(hyper(value))
    elif system == "kerr_five":
        cosine = _cosine(X["\\theta"])

        def pretty(value):
            return keep(cosine(value))
    else:
        def pretty(value):
            return keep(sp.factor(value))
    lead = [X["r"], P["r_0"]] + [P[k] for k in ("beta", "L") if k in P]
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": parameters, "line_element": LINES[system]},
            "chart_line_element": LINES[system],
            "printer": {"lead": lead, "flip": False},
            "pretty": pretty,
            "check": lambda chart: chart_check(chart, system)}
    return spec


# -- checking ----------------------------------------------------------------------------------------

def _points(system, n=3, seed=7):
    """Points inside each chart's domain, with its parameters, as exact rationals."""
    rng = random.Random(seed + CHARTS.index(system))
    out = []
    for _ in range(n):
        r0 = sp.Rational(rng.randint(8, 15), 10)
        beta = sp.Rational(rng.randint(2, 9), 10)
        L = sp.Rational(rng.randint(15, 30), 10)
        out.append({"r_0": r0, "beta": beta, "L": L,
                    "\\tau": sp.Rational(rng.randint(-12, 12), 10), "t": sp.Rational(rng.randint(-9, 9), 10),
                    "r": sp.Rational(rng.randint(30, 45), 10), "\\theta": sp.Rational(rng.randint(2, 13), 10),
                    "\\phi": sp.Rational(rng.randint(0, 60), 10), "\\chi": sp.Rational(rng.randint(0, 9), 10)})
    return out


def _at(expr, reader, coords, point):
    values = {reader.symbol[c]: point[c] for c in coords}
    values.update({reader.parameters[k]: point[k] for k in ("r_0", "beta", "L") if k in reader.parameters})
    return sp.N(sp.sympify(expr).xreplace(values), DIGITS)


def _small(x, what):
    if abs(complex(x)) > TOLERANCE:
        raise AssertionError(f"black_hole_bubbles: {what} is {x}, not zero")


def _bubble_radius(system, point):
    r0, beta, L = point["r_0"], point["beta"], point["L"]
    if system in ("kerr", "kerr_milne"):
        return (r0 + sp.sqrt(r0 ** 2 + 4 * beta ** 2)) / 2
    if system == "kerr_five":
        return sp.sqrt(r0 ** 2 + beta ** 2)
    if system == "ads_five":
        return sp.sqrt(L ** 2 / 2 * (sp.sqrt(1 + 4 * r0 ** 2 / L ** 2) - 1))
    if system == "ads_four":
        r = sp.Symbol("r", positive=True)
        roots = [x for x in sp.Poly(r ** 3 + L ** 2 * r - r0 * L ** 2, r).nroots(n=DIGITS) if x.is_real]
        return roots[0]
    return r0


def chart_check(chart, system):
    """The chart's field equations, the period of its circle, the Kerr bubbles' identification, and
    the chart against the others of its spacetime, each at points."""
    reader, coords, g = chart.reader, chart.coords_tex, chart.geo.g
    d = len(coords)
    points = _points(system)
    ricci = chart.geo.ricci_ll()
    import verify_metrics as vm
    for point in points:
        L = point["L"]
        for a in range(d):
            for b in range(a, d):
                value = vm._at(ricci, (a, b))
                if system.startswith("ads"):
                    value = value + (d - 1) * g[a, b] / reader.parameters["L"] ** 2
                _small(_at(value, reader, coords, point), f"R + ((d - 1)/L^2) g in slot {coords[a]}{coords[b]}"
                       if system.startswith("ads") else f"R in slot {coords[a]}{coords[b]}")
    r = reader.symbol["r"]
    i_r, i_chi = coords.index("r"), coords.index("\\chi")
    for point in points:
        rb = _bubble_radius(system, point)
        if system in ("witten", "static", "ads_five", "ads_four"):
            # g_chi chi = 1/g_rr = f, and the cigar of r and chi closes smoothly at f(r_b) = 0 when chi has
            # period 4 pi/f'(r_b).
            f = g[i_chi, i_chi]
            _small(_at(f * g[i_r, i_r] - 1, reader, coords, point), "g_chi chi g_rr - 1")
            _small(_at(f.subs(r, rb), reader, coords, point), "f at the bubble")
            period = 4 * sp.pi / sp.diff(f, r).subs(r, rb)
            L = point["L"]
            stated = {"witten": 2 * sp.pi * point["r_0"], "static": 2 * sp.pi * point["r_0"],
                      "ads_five": 2 * sp.pi * L ** 2 * rb / (2 * rb ** 2 + L ** 2),
                      "ads_four": 4 * sp.pi * L ** 2 * rb / (3 * rb ** 2 + L ** 2)}[system]
            _small(_at(period - stated, reader, coords, point), "the period of chi less the one stated")
        else:
            # The Killing vector xi = d_chi + Omega d_phi vanishes at r_b, and near it xi.xi = rho^2/R^2 with
            # rho the proper distance from the bubble, so chi closes along xi with period 2 pi R.
            r0, beta = point["r_0"], point["beta"]
            if system == "kerr_five":
                R, Omega = r0 ** 2 / rb, beta / r0 ** 2
            else:
                R, Omega = 2 * r0 * rb / sp.sqrt(r0 ** 2 + 4 * beta ** 2), beta / (r0 * rb)
            i_phi = coords.index("\\phi")
            norm = g[i_chi, i_chi] + 2 * Omega * g[i_chi, i_phi] + Omega ** 2 * g[i_phi, i_phi]
            _small(_at(norm.subs(r, rb), reader, coords, point), "xi.xi at the bubble")
            # Near r_b: xi.xi = N'(r_b)(r - r_b) and g_rr = A/(r - r_b), so rho^2 = 4 A (r - r_b).
            Nprime = sp.diff(norm, r).subs(r, rb)
            top, bottom = sp.fraction(sp.together(g[i_r, i_r]))
            A = (top / sp.diff(bottom, r)).subs(r, rb)
            _small(_at(Nprime / (4 * A) - 1 / R ** 2, reader, coords, point), "the surface gravity less 1/R")
    _against_others(chart, system, points)


def _metric_of(system):
    import verify_metrics as vm
    reader = vm.Reader(COORDS[system], PARAMETERS[system], ())
    g = vm.metric_from_line_element(reader, LINES[system], COORDS[system])
    return reader, g


def _against_others(chart, system, points):
    """The static chart is Witten's pulled back by the map between the global and the static coordinates
    of de Sitter space of three dimensions; the Milne chart is the Kerr chart at t = sinh(tau); and the
    Kerr bubble of five dimensions at beta = 0 is the static chart."""
    reader, coords, g = chart.reader, chart.coords_tex, chart.geo.g
    if system == "static":
        other, gw = _metric_of("witten")
        t, th = reader.symbol["t"], reader.symbol["\\theta"]
        image = {"\\tau": sp.asinh(sp.cos(th) * sp.sinh(t)), "r": reader.symbol["r"],
                 "\\theta": sp.atan2(sp.sin(th), sp.cos(th) * sp.cosh(t)), "\\phi": reader.symbol["\\phi"],
                 "\\chi": reader.symbol["\\chi"]}
    elif system == "kerr_milne":
        other, gw = _metric_of("kerr")
        t = reader.symbol["t"]
        image = {"\\tau": sp.asinh(t), "r": reader.symbol["r"], "\\phi": reader.symbol["\\phi"],
                 "\\chi": reader.symbol["\\chi"]}
    elif system == "kerr_five":
        other, gw = _metric_of("static")
        for point in points:
            at_zero = dict(point, beta=0)
            for a in range(5):
                for b in range(a, 5):
                    mine = _at(g[a, b], reader, coords, at_zero)
                    theirs = _at(gw[a, b], other, COORDS["static"], at_zero)
                    _small(mine - theirs, f"the Kerr bubble of five dimensions at beta = 0 less the static chart "
                                          f"in slot {coords[a]}{coords[b]}")
        return
    else:
        return
    ocoords = COORDS["witten" if system == "static" else "kerr"]
    maps = [image[c] for c in ocoords]
    J = sp.Matrix(len(ocoords), len(coords), lambda i, j: sp.diff(maps[i], reader.symbol[coords[j]]))
    there = {other.symbol[c]: image[c] for c in ocoords}
    there.update({other.parameters[k]: reader.parameters[k] for k in other.parameters if k in reader.parameters})
    pulled = J.T * gw.xreplace(there) * J
    for point in points:
        for a in range(len(coords)):
            for b in range(a, len(coords)):
                _small(_at(pulled[a, b] - g[a, b], reader, coords, point),
                       f"the {system} chart less its map's pull back in slot {coords[a]}{coords[b]}")
