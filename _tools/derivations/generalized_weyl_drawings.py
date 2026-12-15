"""The drawings of the generalised Weyl solutions: Elvang and Horowitz's two black holes on a Kaluza-Klein
bubble in Weyl's chart, Emparan and Reall's black hole in the throat of a static bubble in ring
coordinates, and their loop of black string of six dimensions.

The two holes are drawn at the rod ends (a_1, a_2, a_3, a_4) = (-2, -1, 1, 3) in units of a_3, Elvang and
Horowitz's a = 3, b = 1, c = 2, two holes of different size, where the circle at infinity has the
circumference L = 20 pi a_3/sqrt(3). On the bubble, r = 0 and a_2 < z < a_3, the radicals R_i of their
(3.4)-(3.7) become |z - a_i|, and to leading order in r

    e^{2U_1} = (z - a_2)(a_3 - z)/((z - a_1)(a_4 - z)) = (z + 1)(1 - z)/((z + 2)(3 - z)),
    e^{2nu}  = (a_4 - a_1)^2 (a_3 - a_2)^2/((a_3 - a_1)(a_4 - a_2)(z - a_2)(a_3 - z)) = 25/(3(z + 1)(1 - z)),
    e^{2U_2} = r^2/(4(z - a_2)(a_3 - z)),

so the circle of psi there has the radius r e^{-U_1 - U_2} = 2 sqrt((a_4 - z)(z - a_1)) and the bubble the
metric 4(a_4 - z)(z - a_1) dpsi^2 + e^{2nu} dz^2 of Elvang and Horowitz's (3.13), a tube of length
5 pi/sqrt(3) a_3 = L/4 between the horizons z = a_2 and z = a_3. Its tortoise coordinate,
dz_*/dz = e^{nu - U_1} = 5 sqrt(Q/3)/(1 - z^2) with Q = (z + 2)(3 - z), is

    z_* = (5/sqrt(3)) (arcsin((2z - 1)/5) + (sqrt(6)/2) ln|(13 - z + 2 sqrt(6 Q))/(z - 1)|
                       - ln|(3z + 11 + 4 sqrt(Q))/(z + 1)|),

which runs from -infinity at z = a_2 to +infinity at z = a_3.

The hole in the throat and the string loop are drawn at mu = 1/2 in units of 1/A. On the bubble x = 1 of the
hole in the throat, g_tt = -(1 - mu)/(1 - mu y) and g_yy = (1 - mu)/(A^2 (1 - y)^2 (-1 - y)), so the rays
run at dy/d(ct) = A (1 - y) sqrt((-1 - y)/(1 - mu y)), and with u = sqrt(-1 - y) the tortoise coordinate,
zero at the tip y = -1, is A y_* = -sqrt(2) arsinh(u/sqrt(3)) - arctan(u/(sqrt(2) sqrt(2 - y))) at mu = 1/2.
The circle of psi there has the radius sqrt(2 (-1 - y)(2 - y)/3)/(A (1 - y)), closing at the tip and
tending to sqrt(2/3)/A at the horizon y -> -infinity. generalized_weyl.md beside this file is the derivation.
"""
import math

import numpy as np

METRIC = "generalized_weyl"
WEYL = {"a_1": -2, "a_2": -1, "a_3": 1, "a_4": 3}
RING = {"A": 1, "mu": "1/2"}
BUBBLE = {"U_1": "log((z + 1)*(1 - z)/((z + 2)*(3 - z)))/2",
          "U_2": "log(r**2/(4*(z + 1)*(1 - z)))/2",
          "nu": "log(25/(3*(z + 1)*(1 - z)))/2"}
BUBBLE_INPUT = ("Elvang and Horowitz's functions on the bubble, $r = 0$ and $a_2 < z < a_3$: "
                "$e^{2U_1} = (z - a_2)(a_3 - z)/((z - a_1)(a_4 - z))$, "
                "$e^{2\\nu} = 25a_3^2/(3(z - a_2)(a_3 - z))$, and $e^{2U_2} = r^2/(4(z - a_2)(a_3 - z))$ "
                "to leading order in $r$.")
SETTINGS_WEYL = "$a_1 = -2a_3$, $a_2 = -a_3$, and $a_4 = 3a_3$, so $L = 20\\pi a_3/\\sqrt{3}$."
SETTINGS_RING = "$\\mu = 1/2$."
LENGTH = 5 * math.pi / math.sqrt(3)


def zstar(z):
    """z_* on the bubble in units of a_3, from -infinity at z = -1 to +infinity at z = 1."""
    z = np.asarray(z, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        q = np.sqrt(np.maximum((z + 2) * (3 - z), 0.0))
        value = (np.arcsin(np.clip((2 * z - 1) / 5, -1, 1))
                 + math.sqrt(6) / 2 * np.log(np.abs((13 - z + 2 * math.sqrt(6) * q) / (z - 1)))
                 - np.log(np.abs((3 * z + 11 + 4 * q) / (z + 1))))
    return 5 / math.sqrt(3) * value


def ystar(y):
    """A y_* on the bubble x = 1 of the hole in the throat at mu = 1/2, zero at the tip y = -1."""
    y = np.asarray(y, dtype=float)
    u = np.sqrt(np.maximum(-1 - y, 0.0))
    return -math.sqrt(2) * np.arcsinh(u / math.sqrt(3)) - np.arctan(u / (math.sqrt(2) * np.sqrt(2 - y)))


# ---------------------------------------------------------------- the spacetime diagrams

def register_null(nr):
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "weyl", "bubble", "the bubble", ("t", "z"), (-1, 1, -2, 2), "$z/a_3$", "$ct/a_3$",
                   WEYL, {"r": "0", "phi": "0", "psi": "0"}, functions=BUBBLE, input=BUBBLE_INPUT,
                   where="(z + 1)*(1 - z)", kretschmann=False),
        nr.Diagram(METRIC, "throat", "bubble", "the bubble", ("t", "y"), (-4, -1, -1.5, 1.5), "$y$", "$Act$",
                   RING, {"x": "1", "phi": "0", "psi": "0"}),
        nr.Diagram(METRIC, "six", "axis", "the axis", ("t", "y"), (-4, -1, -1.5, 1.5), "$y$", "$Act$",
                   RING, {"x": "-1", "chi": "0", "psi": "0", "phi": "0"}),
    ])
    nr.CAPTIONS.update({
        (METRIC, "weyl", "bubble"): [
            "The bubble between the two holes ($r = 0$, $\\phi = 0$, $\\psi = 0$) drawn in $t$ and $z$, its null "
            "geodesics running at $dz/d(ct) = \\pm e^{U_1 - \\nu}$. The cones close at both ends, the horizons "
            "$z = a_2$ and $z = a_3$, a proper distance $L/4$ apart, which a ray reaches only as "
            "$t \\to \\pm\\infty$."],
        (METRIC, "throat", "bubble"): [
            "The bubble of the hole in the throat ($x = 1$, $\\phi = 0$, $\\psi = 0$) drawn in $t$ and $y$, its null "
            "geodesics running at $dy/d(ct) = \\pm A(1 - y)\\sqrt{(-1 - y)/(1 - \\mu y)}$. At the right edge, "
            "$y = -1$, the circle of $\\psi$ closes too, and a ray reaches the horizon, $y \\to -\\infty$, only as "
            "$t \\to \\pm\\infty$."],
        (METRIC, "six", "axis"): [
            "The axis $x = -1$ of the string loop ($\\chi = 0$, $\\psi = 0$, $\\phi = 0$) drawn in $t$ and $y$, its "
            "null geodesics running at $dy/d(ct) = \\pm A(-1 - y)^{3/2}/\\sqrt{1 - \\mu y}$, so that a ray reaches "
            "infinity, $y = -1$, and the horizon, $y \\to -\\infty$, only as $t \\to \\pm\\infty$."],
    })


# ---------------------------------------------------------------- slices: the moment t = 0

def slice_marks(slices, view, system, coordinate):
    """The moment t = 0 of an embedding view along its coordinate on the spacetime diagram of its chart."""
    m = slices.moments(METRIC, view)[0]
    lo, hi = m.reach(system, coordinate)
    return [slices.Mark(m, slices.along(0.0, lo, hi))]


def register_slices(sl):
    sl.FLAT[(METRIC, "weyl", "bubble")] = lambda: slice_marks(sl, "bubble", "weyl", "z")
    sl.FLAT[(METRIC, "throat", "bubble")] = lambda: slice_marks(sl, "throat", "throat", "y")
    # The string loop is another spacetime than the two members embedded, so no moment lies on its axis.
    sl.FLAT[(METRIC, "six", "axis")] = lambda: []
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagrams

def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(em, ck, src)
    em.CAPTIONS.update({
        (METRIC, "bubble"): [
            "The bubble between the two holes at one moment of $t$, the surface of $z$ and $\\psi$ ($r = 0$, "
            "$\\phi = 0$), a tube of length $L/4$ ending on the two horizons."],
        (METRIC, "throat"): [
            "The bubble of the hole in the throat at one moment of $t$, the surface of $y$ and $\\psi$ ($x = 1$, "
            "$\\phi = 0$), closing smoothly at its tip $y = -1$ and widening toward the horizon, drawn to "
            "$y = -400$."]})


def embedding_views(em, ck, src):
    from scipy.integrate import quad
    views = []
    sl = em.Slice(src, METRIC, "weyl", "z", "\\psi", {"t": 0, "r": 0, "phi": 0}, WEYL, functions=BUBBLE)
    size = 10.0
    name = "generalized_weyl, the bubble between the holes"
    marks = [(z, "r", None) for z in (-0.5, 0.0, 0.5)] + [(-1.0, "horizon", None), (1.0, "horizon", None)]
    tube = em.Piece("bubble", "sheet", sl, -1.0, 1.0, 0.0, 1,
                    (("throat", "the circle $z = a_2$, where the slice crosses the horizon of one hole"),
                     ("throat", "the circle $z = a_3$, where the slice crosses the horizon of the other hole")),
                    marks, size)
    ck.isometry(name, tube)
    ck.radius(f"{name}, the circle radius 2 sqrt((a_4 - z)(z - a_1))", tube,
              lambda z: 2 * np.sqrt((3 - np.asarray(z, dtype=float)) * (np.asarray(z, dtype=float) + 2)), size)
    length = quad(lambda z: float(np.sqrt(sl.gxx_at(z))), -1.0, 1.0, limit=200)[0]
    ck.add(f"{name}: the bubble is L/4 = 5 pi a_3/sqrt(3) long, Elvang and Horowitz's (3.14)",
           abs(length - LENGTH), 1e-7)
    ck.add(f"{name}: the horizon of one hole meets the bubble on a circle of radius 4 a_3",
           abs(float(tube.at(-1.0)[0]) - 4.0), 1e-6)
    ck.add(f"{name}: the horizon of the other meets it on a circle of radius 2 sqrt(6) a_3",
           abs(float(tube.at(1.0)[0]) - 2 * math.sqrt(6)), 1e-6)
    surface = em.Surface([tube])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *tube.at(-1.0), "$z = a_2$")
    em.ring_label(fig, [0, 0, 0], *tube.at(1.0), "$z = a_3$")
    fig.legend("fill", "cover", "the bubble at one moment of $t$")
    fig.legend("line", "r", "$z$ constant, at $-a_3/2$, $0$, and $a_3/2$")
    fig.legend("line", "horizon", "the two horizons")
    fig.legend("line", "meridian", "$\\psi$ constant, every $15°$")
    views.append(em.view("bubble", "The bubble between the holes", "$a_3$", [surface], fig.done(),
                         settings=SETTINGS_WEYL, input=BUBBLE_INPUT))

    st = em.Slice(src, METRIC, "throat", "y", "\\psi", {"t": 0, "x": 1, "phi": 0}, RING)
    size, far = 2.0, -400.0
    name = "generalized_weyl, the bubble of the hole in the throat"
    cap = em.Piece("throat", "sheet", st, far, -1.0, 0.0, 1,
                   (("edge", "the surface runs on toward the horizon, $y \\to -\\infty$"),
                    ("axis", "the tip $y = -1$, where the circle of $\\psi$ closes to a point")),
                   [(y, "r", None) for y in (far, -100.0, -20.0, -5.0, -2.0)], size)
    ck.isometry(name, cap)

    def radius(y):
        y = np.asarray(y, dtype=float)
        return np.sqrt(2 * (-1 - y) * (2 - y) / 3) / (1 - y)
    ck.radius(f"{name}, the circle radius sqrt(2(-1 - y)(2 - y)/3)/(1 - y)", cap, radius, size)
    tip = st.slope(-1.0, "-")
    ck.add(f"{name}: the circle closes smoothly at the tip, drho/ds = 1", float(abs(np.hypot(*tip) - 1)), 1e-6)
    ck.add(f"{name}: toward the horizon the circle tends to the radius sqrt(2/3)/A",
           abs(float(st.rho_at(-1e9)) - math.sqrt(2 / 3)), 1e-4)
    surface = em.Surface([cap])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *cap.at(far), "$y = -400$")
    em.ring_label(fig, [0, 0, 0], *cap.at(-2.0), "$y = -2$")
    fig.legend("fill", "cover", "the bubble $x = 1$ at one moment of $t$")
    fig.legend("line", "r", "$y$ constant, at $-2$, $-5$, $-20$, $-100$, and $-400$")
    fig.legend("line", "meridian", "$\\psi$ constant, every $15°$")
    views.append(em.view("throat", "The bubble of the hole in the throat", "$1/A$", [surface], fig.done(),
                         settings=SETTINGS_RING))
    return views


# ---------------------------------------------------------------- the conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(cf, ck, src)
    cf.CAPTIONS.update({
        (METRIC, "bubble"): [
            "The bubble between the two holes, $p, q = \\arctan\\left((ct \\mp z_*)/a_3\\right)$ with "
            "$dz_*/dz = e^{\\nu - U_1}$, a diamond with the horizon $z = a_2$ on its left edges and $z = a_3$ on its "
            "right."],
        (METRIC, "throat"): [
            "The bubble $x = 1$, $p, q = \\arctan\\left(A(ct \\mp y_*)\\right)$ with "
            "$dy_*/dy = \\sqrt{1 - \\mu y}/\\left(A(1 - y)\\sqrt{-1 - y}\\right)$ and $y_* = 0$ at the tip, a triangle "
            "with the tip on its right edge and the horizon on its left edges."]})


def conformal_views(cf, ck, src):
    views = []
    t = cf.spread(-np.inf, np.inf, 500, 10)

    def Eb(tt, z):
        zs = zstar(z)
        tt = np.asarray(tt, dtype=float)
        return np.arctan(tt - zs), np.arctan(tt + zs)

    def Et(tt, y):
        ys = ystar(y)
        tt = np.asarray(tt, dtype=float)
        return np.arctan(tt - ys), np.arctan(tt + ys)

    bubble = cf.Plane(src, METRIC, "weyl", ("t", "z"), {"r": "0", "phi": "0", "psi": "0"}, WEYL, functions=BUBBLE)
    ck.chart(f"{METRIC} weyl, the bubble", bubble, Eb, ck.uniform(-20, 20, 400), ck.uniform(-0.999, 0.999, 400),
             lambda tt, x: (1, 0))
    pp, qq = Eb(np.array([-6.0, 0.0, 6.0]), np.full(3, -1.0))
    ck.limit(f"{METRIC}: z -> a_2 lands on the left edges, q - p = -pi", qq - pp, [-cf.PI] * 3, 1e-4)
    pp, qq = Eb(np.array([-6.0, 0.0, 6.0]), np.full(3, 1.0))
    ck.limit(f"{METRIC}: z -> a_3 lands on the right edges, q - p = pi", qq - pp, [cf.PI] * 3, 1e-4)
    box = [-cf.PI - 0.25, cf.PI + 0.25, -cf.PI - 0.25, cf.PI + 0.25]
    v = cf.View("bubble", "The bubble between the holes", box, "weyl")
    v.fill("region", cf.DIAMOND)
    v.fill("cover", cf.DIAMOND)
    cf.grid(v, "r", lambda z, tt: Eb(tt, z), (-0.5, 0.0, 0.5), t)
    zs = np.linspace(-1.0, 1.0, 801)[1:-1]
    for tt in (-3.0, -1.0, 0.0, 1.0, 3.0):
        v.curve("t", *Eb(np.full_like(zs, tt), zs))
    v.line("horizon", [[[0, -cf.PI], [-cf.PI, 0]], [[-cf.PI, 0], [0, cf.PI]],
                       [[0, -cf.PI], [cf.PI, 0]], [[cf.PI, 0], [0, cf.PI]]])
    v.label_xt([-cf.HALF, cf.HALF], "$z = a_2$", "br", "small", dx=-5, dy=-1)
    v.label_xt([cf.HALF, cf.HALF], "$z = a_3$", "bl", "small", dx=5, dy=-1)
    v.legend("cover", "the bubble, which $t$ and $z$ cover")
    v.legend("r", "$z$ constant, at $-a_3/2$, $0$, and $a_3/2$")
    v.legend("t", "$ct$ constant")
    v.legend("horizon", "the horizons $z = a_2$ and $z = a_3$")
    moment = cf.slices.moments(METRIC, "bubble")[0]
    lo, hi = moment.reach("weyl", "z")
    zz = np.linspace(lo, hi, 401)
    v.slice(moment, [Eb(np.zeros_like(zz), zz)])
    v.set(settings=SETTINGS_WEYL, restriction="The bubble $r = 0$ between $z = a_2$ and $z = a_3$, with $\\phi$ and $\\psi$ fixed.",
          input=BUBBLE_INPUT)
    views.append(v)

    throat = cf.Plane(src, METRIC, "throat", ("t", "y"), {"x": "1", "phi": "0", "psi": "0"}, RING)
    ck.chart(f"{METRIC} throat, the bubble", throat, Et, ck.uniform(-20, 20, 400), ck.uniform(-60.0, -1.001, 400),
             lambda tt, x: (1, 0))
    # y_* falls only as a logarithm of y, -488 at y = -10^300, so the edge is reached within 2/488.
    pp, qq = Et(np.array([-6.0, 0.0, 6.0]), np.full(3, -1e300))
    ck.limit(f"{METRIC}: y -> -infinity runs to the left edges, q - p = -pi", qq - pp, [-cf.PI] * 3, 5e-3)
    pp, qq = Et(np.array([-6.0, 0.0, 6.0]), np.full(3, -1.0))
    ck.limit(f"{METRIC}: the tip y = -1 is the right edge, q - p = 0", qq - pp, [0.0] * 3, 1e-12)
    ck.finite(f"{METRIC}: the Kretschmann scalar is finite at the tip and toward the horizon",
              throat.kretschmann(np.zeros(3), np.array([-1.0, -1e3, -1e6])))
    left = [[0, -cf.PI], [-cf.PI, 0], [0, cf.PI]]
    box = [-cf.PI - 0.35, 0.35, -cf.PI - 0.25, cf.PI + 0.25]
    v = cf.View("throat", "The bubble of the hole in the throat", box, "throat")
    v.fill("region", left)
    v.fill("cover", left)
    cf.grid(v, "r", lambda y, tt: Et(tt, y), (-20.0, -5.0, -2.0, -1.2), t)
    ys = -np.geomspace(1.0, 1e9, 900)[1:]
    for tt in (-3.0, -1.0, 0.0, 1.0, 3.0):
        v.curve("t", *Et(np.full_like(ys, tt), ys))
    v.line("horizon", [[[0, -cf.PI], [-cf.PI, 0]], [[-cf.PI, 0], [0, cf.PI]]])
    v.line("centre", [[[0, -cf.PI], [0, cf.PI]]])
    v.label_xt([0, 0], "$y = -1$", "l", "small", dx=5)
    v.legend("cover", "the bubble, which $t$ and $y$ cover")
    v.legend("r", "$y$ constant, at $-1.2$, $-2$, $-5$, and $-20$")
    v.legend("t", "$Act$ constant")
    v.legend("centre", "the tip $y = -1$")
    v.legend("horizon", "the horizon $y \\to -\\infty$")
    moment = cf.slices.moments(METRIC, "throat")[0]
    lo, hi = moment.reach("throat", "y")
    yy = -np.geomspace(-hi, -lo, 401)
    v.slice(moment, [Et(np.zeros_like(yy), yy)])
    v.set(settings=SETTINGS_RING, restriction="The bubble $x = 1$, with $\\phi$ and $\\psi$ fixed.")
    views.append(v)
    return views


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(cv, ck, src)


def curvature_views(cv, ck, src):
    """K of the hole in the throat against y on its bubble x = 1 and on the axis outside it x = -1, from
    the stored scalar of the ring chart at mu = 1/2 and A = 1, where the Ricci scalar vanishes. K is finite
    on the whole bubble, from its tip y = -1 to the horizon, and falls to zero along the axis toward
    infinity, x = y = -1."""
    K = cv.nr_published(src, METRIC, "throat", "kretschmann", ["y", "x"], ["A", "mu"])
    R = cv.nr_published(src, METRIC, "throat", "ricci_scalar", ["y", "x"], ["A", "mu"])
    params = {"A": 1.0, "mu": 0.5}
    values = [1.0, 0.5]
    x_y = cv.axis("$y$", -20, -1)
    scale = {"kind": "linear", "from": 0.0, "to": 125.0}
    panels = [{"id": "bubble", "name": "$K(1, y)/A^4$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)},
              {"id": "axis", "name": "$K(-1, y)/A^4$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}]
    cv.shape_checks(ck, f"{METRIC} line", [p["aspect"] for p in panels])
    height = cv.PLOT_W / 2
    on_bubble, on_axis = cv.Held(K, {"x": 1.0}), cv.Held(K, {"x": -1.0})
    curves = (cv.line_curves(ck, f"{METRIC} bubble", "bubble", "K", on_bubble, "y", x_y, scale, height, params)
              + cv.line_curves(ck, f"{METRIC} axis", "axis", "K", on_axis, "y", x_y, scale, height, params))
    ys = np.linspace(-20.0, -1.0, 191)
    ck(f"{METRIC} R vanishes on the bubble and on the axis",
       all(abs(float(R.exact([yv, xv] + values))) < 1e-40 for yv in ys[::19] for xv in (1.0, -1.0)))
    ck(f"{METRIC} K is finite and positive at every y drawn on the bubble",
       bool(np.all(np.isfinite(on_bubble(ys, *values)) & (on_bubble(ys, *values) > 0))))
    tip = float(on_bubble.exact([-1.0] + values))
    horizon = float(on_bubble.exact([-1e12] + values))
    far = float(on_axis.exact([-1.0 - 1e-6] + values))
    ck(f"{METRIC} K falls to zero along the axis toward infinity", 0 <= far < 1e-20, f"{far}")
    ck(f"{METRIC} both curves stay inside their panels",
       not any(cv.beyond(on_bubble, x_y, scale, values)) and not any(cv.beyond(on_axis, x_y, scale, values)),
       f"{cv.beyond(on_bubble, x_y, scale, values)} {cv.beyond(on_axis, x_y, scale, values)}")
    return [{
        "id": "bubble_and_axis", "label": "the bubble $x = 1$ and the axis $x = -1$", "kind": "line", "x": x_y,
        "panels": panels, "curves": curves, "marks": [],
        "legend": [["line", "K", "$K$, the Kretschmann scalar"]],
        "caption": [
            "The Kretschmann scalar $K$ of the hole in the throat against $y$ on the bubble, $x = 1$, and on the axis "
            f"outside it, $x = -1$: ${cv.tex_number(tip)}A^4$ at the tip of the bubble, tending to "
            f"${cv.tex_number(horizon)}A^4$ at the horizon, and falling to zero along the axis toward infinity."],
        "settings": SETTINGS_RING,
        "clip": "Linear, $0$ to $125A^4$.",
    }]
