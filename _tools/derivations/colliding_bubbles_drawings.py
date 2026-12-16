"""The drawings of the region of positive vacuum energy of two colliding bubbles, in Chang, Kleban, and Levi's chart,
JCAP 04 (2008) 034, arXiv:0712.2261, their (2.1)-(2.3), g = 1 + t^2/l^2 - t_0/t, and Kleban's chart of radiation,
Class. Quantum Grav. 28 (2011) 204008, arXiv:1107.2593, his (8).

Every drawing is at l = 1 and t_0 = 2l, where g(t) = (t - l)(t^2 + l t + 2 l^2)/(l^2 t) has the one positive root
t_h = l, the horizon. Outside it t is a time and x a space coordinate; inside it, between the horizon and the timelike
singularity t = 0, x is the time. The rays of a plane of t and x are oriented by the family toward larger t, which
is the future outside the horizon, where the hyperbolic planes grow, and agrees with it across the horizon. The chart
of radiation is drawn with the declared shell m(w) = l(1 + tanh(4w/l)), de Sitter space before it and t_0 = 2l
after it. colliding_bubbles.md beside this file records every choice.
"""
METRIC = "colliding_bubbles"
PLANE_FIXED = {"rho": "0", "phi": "0"}
REGION = {"ell": 1, "t_0": 2}
SHELL = "1 + tanh(4*w)"
INPUT = ("Radiation falling along $w = 0$ with $m = \\ell\\left(1 + \\tanh(4w/\\ell)\\right)$, de Sitter space "
         "before it and $m = 2\\ell$ after it.")


# ---------------------------------------------------------------- the spacetime diagrams

def register_null(nr):
    up = ((1, 0), (0, 1))
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, "positive_vacuum", "region", "$t$ and $x$", ("x", "t"), (-1.5, 1.5, 0, 3), "$x/\\ell$",
                   "$t/\\ell$", REGION, PLANE_FIXED, to_display=up, orient="outgoing", families=nr.SIDEWAYS),
        nr.Diagram(METRIC, "radiation", "shell", "a shell of radiation", ("w", "t"), (-1.5, 1.5, 0, 3), "$w/\\ell$",
                   "$t/\\ell$", {"ell": 1}, PLANE_FIXED, to_display=up, orient="outgoing", functions={"m": SHELL},
                   families=("along the radiation, $w$ constant", "across the radiation"),
                   input=INPUT, singular_runs=True),
    ))
    nr.CAPTIONS.update({
        (METRIC, "positive_vacuum", "region"): [
            "The plane of $t$ and $x$ ($\\rho = 0$, $\\phi = 0$, $t_0 = 2\\ell$), the light cones narrowing to a line "
            "at the horizon $t_h = \\ell$, outside which $t$ is the time and the hyperbolic planes grow, and inside "
            "which $x$ is the time, down to the timelike singularity $t = 0$."],
        (METRIC, "radiation", "shell"): [
            "The plane of $w$ and $t$ ($\\rho = 0$, $\\phi = 0$), the radiation falling along the vertical lines of "
            "constant $w$, with de Sitter space before it and the region of $t_0 = 2\\ell$ after it, whose horizon "
            "lies on $t = \\ell$."],
    })


# ---------------------------------------------------------------- the curvature figure

REACH = 3
K_SCALE = {"kind": "log", "from": 10, "to": 1e6}
R_SCALE = {"kind": "log", "from": 1, "to": 100}


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: [curvature(cv, ck, src)]
    cv.RICCI_BESIDE.update({(METRIC, "region"): ""})


def curvature(cv, ck, src):
    """Both published scalars of the region of positive vacuum energy against t at l = 1 and t_0 = 2l, with the same
    chart's at t_0 = 0, de Sitter space, beside the Kretschmann scalar. K = 24/l^4 + 12 t_0^2/t^6 falls from the
    singularity at t = 0 toward de Sitter's 24/l^4, and R = 12/l^2 everywhere. The chart of radiation publishes the
    same scalars with m in place of t_0, which _tools/test_colliding_bubbles.py holds."""
    import numpy as np
    name, system = METRIC, "positive_vacuum"
    params = {"\\ell": 1.0, "t_0": 2.0}
    names, values = list(params), list(params.values())
    where = f"{name} region"
    x_axis = cv.axis("$t/\\ell$", 0, REACH)
    panels = [{"id": "K", "name": "$K\\,\\ell^4$", "aspect": 2, "scale": K_SCALE, "ticks": cv.value_ticks(K_SCALE)},
              {"id": "R", "name": "$R\\,\\ell^2$", "aspect": 2, "scale": R_SCALE, "ticks": cv.value_ticks(R_SCALE)}]
    cv.shape_checks(ck, where, [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    K = cv.nr_published(src, name, system, "kretschmann", ["t"], names)
    R = cv.nr_published(src, name, system, "ricci_scalar", ["t"], names)
    gtt = cv.nr_published(src, name, system, "inverse_metric_components", ["t"], names, ("t", "t"))
    fine = np.linspace(1e-2, REACH, 40000)
    marks = [{"class": "horizon", "x": x} for x in cv.zeros(ck, f"{where} horizon", gtt, 1e-9, REACH, values)]
    ck(f"{where} its one horizon, t_h = l", len(marks) == 1 and abs(marks[0]["x"] - 1) < 1e-8, f"{marks}")
    k = K(fine, *values)
    ck(f"{where} K falls from the singularity toward de Sitter's 24/l^4",
       bool(np.all(np.diff(k) < 0)) and bool(np.all(k > 24)) and abs(float(k[-1]) - 24 - 12 * 4 / REACH ** 6) < 1e-9)
    r = R(fine, *values)
    ck(f"{where} R = 12/l^2 everywhere", bool(np.allclose(r, 12, rtol=0, atol=1e-12)))
    curves = (cv.line_curves(ck, f"{where} de Sitter", "K", "reference", K, "t", x_axis, K_SCALE, height["K"],
                             {"\\ell": 1.0, "t_0": 0.0})
              + cv.line_curves(ck, where, "K", "K", K, "t", x_axis, K_SCALE, height["K"], params)
              + cv.line_curves(ck, where, "R", "R", R, "t", x_axis, R_SCALE, height["R"], params))
    # K grows as 12 t_0^2/t^6 toward t = 0 and leaves its panel, 10^6/l^4, at t = (4.8e-5)^(1/6) l = 0.1906 l.
    up, down = cv.beyond(K, x_axis, K_SCALE, values)
    ck(f"{where} K leaves its panel only near the singularity", len(up) == 1 and up[0][0] == 0.0 and up[0][1] < 0.191
       and not down, f"{up} {down}")
    up, down = cv.beyond(R, x_axis, R_SCALE, values)
    ck(f"{where} R stays in its panel", not up and not down, f"{up} {down}")
    return {
        "id": "region", "label": "$t_0 = 2\\ell$", "kind": "line", "x": x_axis, "panels": panels,
        "curves": curves, "marks": marks,
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "reference", "de Sitter space"],
                   ["line", "horizon", "horizon"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the region of positive vacuum energy "
                    "against $t$ ($t_0 = 2\\ell$), beside de Sitter space's ($t_0 = 0$), $K$ growing as "
                    "$12t_0^2/t^6$ toward the singularity $t = 0$ and $R = 12/\\ell^2$ everywhere."],
        "ricci_sentences": [],
        "settings": "$t_0 = 2\\ell$.", "clip": "Log.",
        "per_scalar": cv.scalar_clips("Log.", "Log."),
    }


# ---------------------------------------------------------------- the embedding diagram

MOMENT = {"t": 2, "x": 0}
LABEL = "$t = 2\\ell$, $x = 0$"
TOP = 1.5


def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: plane_views(eb, ck, src)
    eb.CAPTIONS.update({
        (METRIC, "plane"): [
            "The hyperbolic plane of $\\rho$ and $\\phi$ at $t = 2\\ell$, $x = 0$ ($t_0 = 2\\ell$) in three "
            "dimensional Minkowski space, every distance along it the metric distance: one sheet of the hyperboloid "
            "$(Z + t)^2 - X^2 - Y^2 = t^2$, nearing the light cone, dashed."],
    })


def plane_views(eb, ck, src):
    """The plane of rho and phi at t = 2l, x = 0 of the chart of positive vacuum energy, at l = 1 and t_0 = 2l, whose
    metric is t^2 (d rho^2 + sinh^2 rho d phi^2), the hyperbolic plane of curvature -1/t^2. Its circles grow faster
    than the distance out to them, which is checked, so it is drawn in three dimensional Minkowski space,
    dX^2 + dY^2 - dZ^2, as the sheet Z = t (cosh rho - 1), rho_cyl = t sinh rho, to rho = 1.5."""
    import math

    import numpy as np
    t = float(MOMENT["t"])
    sl = eb.Slice(src, METRIC, "positive_vacuum", "\\rho", "\\phi", MOMENT, REGION, space="minkowski")
    flat = eb.Slice(src, METRIC, "positive_vacuum", "\\rho", "\\phi", MOMENT, REGION)
    ck.stops(f"{METRIC}, the hyperbolic plane in flat space", flat, np.linspace(1e-3, 6, 400))
    size = 2 * t * math.sinh(TOP)
    sheet = eb.Piece("sheet", "sheet", sl, 0.0, TOP, 0.0, 1,
                     (("axis", "the point $\\rho = 0$"),
                      ("edge", "the sheet runs on toward the light cone, to $\\rho \\to \\infty$")),
                     [(rho, "r", None) for rho in (0.5, 1.0, TOP)], size)
    cone = eb.FormPiece("cone", sl, np.linspace(0.0, TOP, 81), lambda r: t * np.sinh(r), lambda r: t * np.sinh(r) - t,
                        (("apex", "the apex of the light cone, a distance $t$ below the point $\\rho = 0$"),
                         ("edge", "the cone runs on")), size)
    ck.isometry(f"{METRIC}, the hyperbolic plane", sheet)
    ck.form(f"{METRIC}, the hyperboloid Z = t cosh(rho) - t", sheet, lambda r: t * np.cosh(r) - t, size)
    ck.radius(f"{METRIC}, rho_cyl = t sinh(rho)", sheet, lambda r: t * np.sinh(r), size)
    ck.add(f"{METRIC}, from rho = 0 to rho = 1.5 is 1.5 t", abs(sl.proper(0.0, TOP) - t * TOP), 1e-9)
    surface = eb.Surface([sheet, cone])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *sheet.at(1.0), "$\\rho = 1$")
    eb.ring_label(fig, [0, 0, 0], *sheet.at(TOP), "$1.5$")
    fig.legend("fill", "cover", "the plane")
    fig.legend("line", "r", "$\\rho$ constant, at $0.5$, $1$, and $1.5$")
    fig.legend("line", "reference", "the light cone")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    return [eb.view("plane", "A hyperbolic plane", "$\\ell$", [surface], fig.done(),
                    settings="$\\ell = 1$, $t_0 = 2\\ell$.",
                    stops=["At every $\\rho > 0$ the circles grow faster than the distance out to them, "
                           "$g_{\\rho\\rho} < (\\partial_\\rho\\sqrt{g_{\\phi\\phi}})^2$, which no surface of "
                           "revolution in flat space allows."])]


# ---------------------------------------------------------------- the moments on the other drawings

def register_slices(sl):
    def marks():
        """The embedded plane meets the plane of t and x, at rho = 0, in the one point t = 2l, x = 0."""
        m, = sl.moments(METRIC, "plane")
        return [sl.Mark(m, points=[(float(MOMENT["x"]), float(MOMENT["t"]))], label=LABEL)]
    sl.FLAT.update({
        (METRIC, "positive_vacuum", "region"): marks,
        # The chart of radiation is drawn with a declared shell, whose x is fixed only up to a constant along w.
        (METRIC, "radiation", "shell"): lambda: [],
    })
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the conformal diagram
#
# At l = 1 and t_0 = 2, g = (t - 1)(t^2 + t + 2)/t, and the tortoise coordinate t_* = int dt/g is, in partial fractions,
#
#     t_* = (1/4) ln|t - 1| - (1/8) ln(t^2 + t + 2) + (5/(4 sqrt 7)) arctan((2t + 1)/sqrt 7),
#
# with kappa = g'(1)/2 = 2 at the horizon. W(t) = (t - 1)(t^2 + t + 2)^(-1/2) exp((5/sqrt 7) arctan((2t + 1)/sqrt 7))/S,
# which is e^(4 t_*)/S with the sign of t - 1, is analytic through t = 1, and S = |W(0)| S puts the singularity on
# W = -1. Kruskal's U and V, with UV = W(t), are null: U = -A e^(-2x), V = A e^(2x) with A = sqrt(-W) in the static
# region t < 1, where x is the time, and U = B e^(-2x), V = B e^(2x) with B = sqrt(W) beyond the horizon, where t is.
# p = arctan U and q = arctan V draw it as A II's diagram (conformal.ab_metrics) is drawn: tan(q - p) =
# (V - U)/(1 + UV) puts the singularity UV = -1 on the straight lines X = +-pi/2, and infinity t -> oo is the spacelike
# curve UV = W(oo) = e^(5 pi/(2 sqrt 7))/S, which reaches T = 2 arctan sqrt W(oo) = 2.609 on the axis: Chang, Kleban,
# and Levi's Fig. 2, its infinities curved as their footnote 2 says.

ROOT7 = 7 ** 0.5
KAPPA = 2.0


def _arc(t):
    import numpy as np
    return (5 / ROOT7) * np.arctan((2 * np.asarray(t, dtype=float) + 1) / ROOT7)


def _log_s():
    import math
    return (5 / ROOT7) * math.atan(1 / ROOT7) - 0.5 * math.log(2)


def log_w(t):
    """ln|W(t)|."""
    import numpy as np
    t = np.asarray(t, dtype=float)
    with np.errstate(divide="ignore"):
        return np.log(np.abs(t - 1)) - 0.5 * np.log(t * t + t + 2) + _arc(t) - _log_s()


def w_infinity():
    import math
    return math.exp(5 * math.pi / (2 * ROOT7) - _log_s())


def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(cf, ck, src)
    cf.CAPTIONS.update({(METRIC, "region"): [
        "The region of positive vacuum energy, maximally extended, each point in the diagram a "
        "hyperbolic plane: static regions inside the horizon ending on the timelike singularity $t = 0$, and regions "
        "above and below, where $t$ is the time, ending on spacelike infinity."]})


def conformal_views(cf, ck, src):
    """The maximal extension of the chart of positive vacuum energy at l = 1 and t_0 = 2l, by the map above, checked
    against the published metric in each of its four regions, with the singularity on X = +-pi/2, the horizon at the
    bifurcation point, infinity on the curve UV = W(oo), and the Kretschmann scalar divergent at t = 0 and finite at
    the horizon."""
    import numpy as np
    PI, HALF = cf.PI, cf.HALF
    plane = cf.Plane(src, METRIC, "positive_vacuum", ("t", "x"), {"rho": "1", "phi": "0"}, REGION)

    def side(t, x, sign=1):
        ln_a = 0.5 * log_w(t)
        x = np.asarray(x, dtype=float)
        return -sign * cf.atan_exp(ln_a - KAPPA * x), sign * cf.atan_exp(ln_a + KAPPA * x)

    def beyond(t, x, sign=1):
        ln_b = 0.5 * log_w(t)
        x = np.asarray(x, dtype=float)
        return sign * cf.atan_exp(ln_b - KAPPA * x), sign * cf.atan_exp(ln_b + KAPPA * x)

    ck.chart("Colliding bubbles, the static region on the right", plane, side, ck.uniform(0.01, 0.999),
             ck.uniform(-6, 6), lambda t, x: (0, 1))
    ck.chart("Colliding bubbles, the static region on the left", plane, lambda t, x: side(t, x, -1),
             ck.uniform(0.01, 0.999), ck.uniform(-6, 6), lambda t, x: (0, -1))
    ck.chart("Colliding bubbles, the future region", plane, beyond, ck.uniform(1.001, 30), ck.uniform(-6, 6),
             lambda t, x: (1, 0))
    ck.chart("Colliding bubbles, the past region", plane, lambda t, x: beyond(t, x, -1), ck.uniform(1.001, 30),
             ck.uniform(-6, 6), lambda t, x: (-1, 0))
    tt = np.array([0.3, 0.6, 0.9, 1.1, 2.0, 5.0])
    d = 1e-6
    g = (tt - 1) * (tt * tt + tt + 2) / tt
    ck.limit("Colliding bubbles: d ln|W|/dt = 2 kappa/g, so UV = W is Kruskal's product",
             (log_w(tt + d) - log_w(tt - d)) / (2 * d) * g, [2 * KAPPA] * len(tt), 1e-6)
    p, q = side(np.full(3, 1e-12), np.array([-2.0, 0.0, 2.0]))
    ck.limit("Colliding bubbles: t -> 0 in the right hand static region lands on X = pi/2", q - p, [HALF] * 3)
    p, q = beyond(np.array([1e9]), np.array([0.0]))
    top = 2 * float(np.arctan(np.sqrt(w_infinity())))
    ck.limit("Colliding bubbles: t -> infinity at x = 0 lands on T = 2 arctan sqrt W(oo)", cf.point(p[0], q[0]),
             [0, top], 1e-4)
    p, q = side(np.array([1 - 1e-12]), np.array([0.5]))
    ck.limit("Colliding bubbles: t -> t_h at fixed x lands on the bifurcation point", cf.point(p[0], q[0]), [0, 0],
             1e-4)
    K = plane.kretschmann
    ck.diverges("Colliding bubbles: the Kretschmann scalar diverges at t = 0", K(1e-2, 0), K(1e-3, 0))
    ck.finite("Colliding bubbles: the Kretschmann scalar is finite on the horizon",
              K(np.array([1.0 - 1e-9, 1.0 + 1e-9]), np.zeros(2)))

    winf = w_infinity()
    U = np.exp(np.linspace(-14, 14, 600)) * np.sqrt(winf)
    up = cf.xt(np.arctan(U), np.arctan(winf / U))
    future = np.column_stack(up)
    past = future * np.array([1, -1])
    box = [-HALF - 0.75, HALF + 0.75, -top - 0.25, top + 0.25]
    outline = ([[-HALF, -HALF], [-HALF, HALF]] + [list(pt) for pt in future[::-1]]
               + [[HALF, HALF], [HALF, -HALF]] + [list(pt) for pt in past])
    right = [[0, 0], [HALF, HALF], [HALF, -HALF]]
    above = [[0, 0], [HALF, HALF]] + [list(pt) for pt in future] + [[-HALF, HALF]]
    v = cf.View("region", "Positive vacuum energy", box, "positive_vacuum")
    v.fill("region", outline)
    v.fill("cover", right)
    v.fill("cover", above)
    xs = cf.spread(-np.inf, np.inf, 500, 9)
    for sign in (1, -1):
        for t in (0.25, 0.5, 0.75, 0.9):
            v.curve("t", *side(np.full_like(xs, t), xs, sign))
        for t in (1.1, 1.5, 2.0, 3.0):
            v.curve("t", *beyond(np.full_like(xs, t), xs, sign))
    ts = np.concatenate([np.exp(np.linspace(-14, -1e-3, 200)), 1 - np.exp(np.linspace(-1e-3, -14, 200))])
    tb = 1 + np.exp(np.linspace(-14, 6, 400))
    for x in (-2, -1, 0, 1, 2):
        v.curve("r", *side(ts, np.full_like(ts, x)))
        v.curve("r", *beyond(tb, np.full_like(tb, x)))
    v.line("scri", [future.tolist(), past.tolist()])
    v.line("horizon", [[[-HALF, -HALF], [HALF, HALF]], [[HALF, -HALF], [-HALF, HALF]]])
    v.line("singular", [[[HALF, -HALF], [HALF, HALF]], [[-HALF, -HALF], [-HALF, HALF]]], zig=True)
    for sx in (1, -1):
        v.label_xt([sx * HALF, 0], "$t = 0$", "l" if sx > 0 else "r", dx=8 * sx)
        v.label_xt([sx * 0.95, 0], "static", cls="region")
    v.label_xt([0, top], "$t \\to \\infty$", "b", dy=-6)
    v.label_xt([0, -top], "$t \\to \\infty$", "t", dy=6)
    v.label_xt([-Q4(cf), Q4(cf)], "$t = t_h$", "tr", "small", dx=-6, dy=2)
    v.label_xt([0, 1.6], "expanding", cls="region")
    v.label_xt([0, -1.6], "contracting", cls="region")
    v.legend("cover", "the regions $t$ and $x$ cover")
    v.legend("t", "$t$ constant")
    v.legend("r", "$x$ constant")
    v.legend("horizon", "the horizon $t = t_h$")
    v.legend("singular", "the singularity $t = 0$")
    v.legend("scri", "infinity")
    v.set(settings="$t_0 = 2\\ell$.")
    moment, = cf.slices.moments(METRIC, "plane")
    mp, mq = beyond(np.array([float(MOMENT["t"])]), np.array([float(MOMENT["x"])]))
    v.slice(moment, points=[(float(mp[0]), float(mq[0]))], label=LABEL)
    return [v]


def Q4(cf):
    return cf.Q4
