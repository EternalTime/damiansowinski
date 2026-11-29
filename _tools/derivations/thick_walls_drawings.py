"""The drawings of the thick walls, in units of the thickness delta of each, every coordinate along the wall
held at 0 but the one an embedding rolls up.

Every chart's plane of t and the coordinate across the wall is drawn as a spacetime diagram: Gremm's wall at
b = 1, DeWolfe, Freedman, Gubser, and Karch's and Csaki, Erlich, Hollowood, and Shirman's at L = delta, the
double wall at s = 3, the Bloch brane at rho = 1/5, Wang's de Sitter wall at n = 1/2 and his anti-de Sitter
wall at n = 2.

The flat walls are conformal to flat space as they stand, so Gremm's plane of t and r, with
z = int dr/a = 2 delta sinh(r/delta), is Minkowski's plane and its conformal diagram the whole diamond, with
p, q = arctan((ct -+ z)/2 delta). Each of the four edges is a Killing horizon: light reaches it at a finite
affine parameter, since int a^2 dz converges.

Wang's de Sitter wall at n = 1/2 is conformal to Minkowski space too. With de Sitter slices of radius
delta/n = 2 delta and rho = e^{z/2 delta}, dz^2 + (2 delta)^2 dS_4 = (2 delta)^2 (d rho^2 + rho^2 dS_4)/rho^2 is
(2 delta)^2/rho^2 times flat space of five dimensions outside the light cone of a point, where
rho^2 = X.X, and a^2 = 1/cosh(z/delta) = 2 rho^2/(1 + rho^4), so the metric is
8 delta^2/(1 + (X.X)^2) times flat space, finite and smooth across the cone X.X = 0. Here U = X^0 - R and
V = X^0 + R, on the plane x_i = 0 of the flat slicing, are U = -e^{(z - ct)/2 delta} and
V = e^{(z + ct)/2 delta}, and p = arctan U, q = arctan V bring the whole into the half strip 0 < X < pi of the
Einstein static universe, where the metric is 2 (2 delta)^2/(cos^2 p cos^2 q + sin^2 p sin^2 q) times it, smooth
but at the points where a pair of edges meets at X = pi/2 and T = pi/2 + k pi, infinitely far off. It is
2 pi periodic, and it maps onto itself under T -> T + pi, X -> pi - X, so beyond each horizon a region
without a wall leads on to another wall.

The anti-de Sitter slices have no conformal diagram: the plane of t and z at constant x_3 of that chart bends,
so light sent along it leaves it. Their plane of t and z is drawn as a spacetime diagram with its cones.

The embedding diagrams draw the surface of the coordinate across the wall and x_1 at t = 0 with a strip along
x_1 rolled up. Its circles have the radius a times that of the strip, and the surface lies in flat space
where |d rho/dr| <= 1: everywhere for the flat walls drawn and for the de Sitter wall, whose surface closes
to a point at a finite distance at each horizon, and for the anti-de Sitter wall at n = 2, with the strip
of width pi delta, out to |z| = pi delta/4. The curvature figure is the stored Kretschmann and Ricci scalars of
each wall across it. thick_walls.md records each choice.
"""
import math

import numpy as np

METRIC = "thick_walls"
ALONG = {"x_1": "0", "x_2": "0", "x_3": "0"}
# system -> the parameters its drawings take, with delta = 1, and how the figure states them.
PARAMS = {"gremm": {"delta": "1", "b": "1"}, "gremm_conformal": {"L": "1"}, "dewolfe": {"delta": "1", "L": "1"},
          "csaki": {"delta": "1", "L": "1"}, "double_wall": {"delta": "1", "s": "3"},
          "bloch": {"delta": "1", "rho": "1/5"}, "ds_slices": {"delta": "1", "n": "1/2"},
          "ads_slices": {"delta": "1", "n": "2"}}
SETTINGS = {"gremm": "$\\delta = 1$, $b = 1$.", "gremm_conformal": "$L = 1$.", "dewolfe": "$\\delta = L = 1$.",
            "csaki": "$\\delta = L = 1$.", "double_wall": "$\\delta = 1$, $s = 3$.",
            "bloch": "$\\delta = 1$, $\\rho = 1/5$.", "ds_slices": "$\\delta = 1$, $n = 1/2$.",
            "ads_slices": "$\\delta = 1$, $n = 2$."}
# Which wall, as an embedding view, each chart's drawings show.
WALLS = ("gremm", "dewolfe", "csaki", "double_wall", "bloch", "ds_slices", "ads_slices")
LABELS = {"gremm": "Gremm", "dewolfe": "DeWolfe and coauthors", "csaki": "Csáki and coauthors", "double_wall": "Double wall",
          "bloch": "Bloch brane", "ds_slices": "De Sitter slices", "ads_slices": "Anti-de Sitter slices"}
FIFTH = {"gremm": "r", "gremm_conformal": "z", "dewolfe": "r", "csaki": "z", "double_wall": "z", "bloch": "r",
         "ds_slices": "z", "ads_slices": "z"}


# ---------------------------------------------------------------- spacetime diagrams

CAPTIONS = {
    "gremm": "The plane of $t$ and $r$ ($x_1 = x_2 = x_3 = 0$) of Gremm's wall ($b = 1$), each point in the diagram "
             "a single event, with the cones widest in the middle of the wall, where light moves at "
             "$dr/dt = c/2$, and closing toward the horizons $r \\to \\pm\\infty$.",
    "gremm_conformal": "The plane of $t$ and $z$ ($x_1 = x_2 = x_3 = 0$) of Gremm's wall for $b = 1$, each point in "
                       "the diagram a single event, with every light ray at 45°.",
    "dewolfe": "The plane of $t$ and $r$ ($x_1 = x_2 = x_3 = 0$) of DeWolfe, Freedman, Gubser, and Karch's wall "
               "($L = \\delta$), each point in the diagram a single event, with the cones closing toward the "
               "horizons $r \\to \\pm\\infty$ as $e^{-|r|/L}$.",
    "csaki": "The plane of $t$ and $z$ ($x_1 = x_2 = x_3 = 0$) of Csáki, Erlich, Hollowood, and Shirman's wall "
             "($L = \\delta$), each point in the diagram a single event, with every light ray at 45°.",
    "double_wall": "The plane of $t$ and $z$ ($x_1 = x_2 = x_3 = 0$) of the double wall ($s = 3$), each point in the "
                   "diagram a single event, with every light ray at 45° and the energy density greatest "
                   "at $z = \\pm0.86\\delta$.",
    "bloch": "The plane of $t$ and $r$ ($x_1 = x_2 = x_3 = 0$) of the Bloch brane ($\\rho = 1/5$), each point in the "
             "diagram a single event, with the cones closing toward the horizons $r \\to \\pm\\infty$ as $e^{-|r|/L}$, "
             "$L = 9\\delta/10$.",
    "ds_slices": "The plane of $t$ and $z$ ($x_1 = x_2 = x_3 = 0$) of Wang's de Sitter wall ($n = 1/2$), each point in "
                 "the diagram a single event, with every light ray at 45° and the horizons at "
                 "$z \\to \\pm\\infty$ a finite distance from the wall.",
    "ads_slices": "The plane of $t$ and $z$ ($x_1 = x_2 = x_3 = 0$) of Wang's anti-de Sitter wall ($n = 2$), each point "
                  "in the diagram a single event, with every null line at 45° and $z = \\pm\\pi\\delta/2$ "
                  "infinitely far from the wall.",
}
BOXES = {"gremm": (-2.5, 2.5, -3, 3), "gremm_conformal": (-3, 3, -3, 3), "dewolfe": (-2.5, 2.5, -3, 3),
         "csaki": (-3, 3, -3, 3), "double_wall": (-3, 3, -3, 3), "bloch": (-2.5, 2.5, -3, 3),
         "ds_slices": (-3, 3, -3, 3), "ads_slices": (-math.pi / 2, math.pi / 2, -math.pi / 2, math.pi / 2)}


def register_null(nr):
    for system, box in BOXES.items():
        x, unit = FIFTH[system], "L" if system == "gremm_conformal" else "\\delta"
        nr.DIAGRAMS.append(nr.Diagram(METRIC, system, "t" + x, f"$t$ and ${x}$", ("t", x), box, f"${x}/{unit}$",
                                      f"$ct/{unit}$", PARAMS[system], ALONG, families=nr.SIDEWAYS, cones=(7, 7)))
        nr.CAPTIONS[(METRIC, system, "t" + x)] = [CAPTIONS[system]]


def register_slices(sl):
    def along(reach_system, scale, change):
        return lambda m: sl.along(0.0, *(change(v * scale) for v in m.reach(reach_system, FIFTH[reach_system])))

    for system in BOXES:
        wall = "gremm" if system == "gremm_conformal" else system
        reach = "gremm_conformal" if wall == "gremm" else wall
        change = math.asinh if system == "gremm" else (lambda v: v)
        sl.FLAT[(METRIC, system, "t" + FIFTH[system])] = (
            lambda reach=reach, scale=0.5 if wall == "ads_slices" else 1.0, change=change, wall=wall:
            sl.one(METRIC, along(reach, scale, change), view_id=wall))
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- embedding diagrams

# view -> the chart it is cut from, its parameters, how far out it reaches and its marked circles, the unit of
# length, and the radius of its circles.
def _gremm_rho(z):
    return 1 / np.sqrt(1 + np.asarray(z, dtype=float) ** 2)


def _dewolfe_rho(r):
    r = np.asarray(r, dtype=float)
    return np.exp(-0.25 * (4 * np.log(np.cosh(r)) + np.tanh(r) ** 2))


def _csaki_rho(z):
    return 1 / (1 + np.log(np.cosh(np.asarray(z, dtype=float))))


def _double_rho(z):
    return (1 + np.asarray(z, dtype=float) ** 6) ** (-1 / 6)


def _bloch_rho(r):
    r = np.asarray(r, dtype=float)
    return np.exp((5 / 9) * (0.4 * np.tanh(r) ** 2 - 2 * np.log(np.cosh(r))))


def _ds_rho(z):
    return np.cosh(np.asarray(z, dtype=float)) ** -0.5


def _ads_rho(z):
    return np.cos(np.asarray(z, dtype=float) / 2) ** -2


ADS_TOP = math.pi / 2                       # |z| = pi delta/4 at delta = 2, where d rho/dr = 1
EMBEDDED = {
    "gremm": ("gremm_conformal", {"L": 1}, 3.0, (1.0, 2.0), "$\\delta$", _gremm_rho),
    "dewolfe": ("dewolfe", {"delta": 1, "L": 1}, 1.9, (0.5, 1.0), "$\\delta$", _dewolfe_rho),
    "csaki": ("csaki", {"delta": 1, "L": 1}, 4.0, (1.0, 2.0), "$\\delta$", _csaki_rho),
    "double_wall": ("double_wall", {"delta": 1, "s": 3}, 3.0, (1.0, 2.0), "$\\delta$", _double_rho),
    "bloch": ("bloch", {"delta": 1, "rho": "1/5"}, 1.9, (0.5, 1.0), "$\\delta$", _bloch_rho),
    "ds_slices": ("ds_slices", {"delta": 1, "n": "1/2"}, 12.0, (1.0, 3.0), "$\\delta$", _ds_rho),
    "ads_slices": ("ads_slices", {"delta": 2, "n": 2}, ADS_TOP, (math.pi / 4, ADS_TOP), "$\\delta/2$", _ads_rho),
}
MARK_TEXT = {"gremm": ("$z = \\delta$", "$2\\delta$"), "dewolfe": ("$r = \\delta/2$", "$\\delta$"),
             "csaki": ("$z = \\delta$", "$2\\delta$"), "double_wall": ("$z = \\delta$", "$2\\delta$"),
             "bloch": ("$r = \\delta/2$", "$\\delta$"), "ds_slices": ("$z = \\delta$", "$3\\delta$"),
             "ads_slices": ("$z = \\pi\\delta/8$", "$\\pi\\delta/4$")}
MARK_LEGEND = {"gremm": "$z$ constant, at 0, $\\pm\\delta$, and $\\pm2\\delta$",
               "dewolfe": "$r$ constant, at 0, $\\pm\\delta/2$, and $\\pm\\delta$",
               "csaki": "$z$ constant, at 0, $\\pm\\delta$, and $\\pm2\\delta$",
               "double_wall": "$z$ constant, at 0, $\\pm\\delta$, and $\\pm2\\delta$",
               "bloch": "$r$ constant, at 0, $\\pm\\delta/2$, and $\\pm\\delta$",
               "ds_slices": "$z$ constant, at 0, $\\pm\\delta$, and $\\pm3\\delta$",
               "ads_slices": "$z$ constant, at 0, $\\pm\\pi\\delta/8$, and $\\pm\\pi\\delta/4$"}
EMBEDDING_CAPTIONS = {
    "gremm": "The surface of $z$ and $x_1$ at $t = 0$ of Gremm's wall for $b = 1$ in flat space, widest in the middle "
             "of the wall and narrowing toward the horizons on both sides.",
    "dewolfe": "The surface of $r$ and $x_1$ at $t = 0$ of DeWolfe, Freedman, Gubser, and Karch's wall ($L = \\delta$) "
               "in flat space, narrowing toward the horizons as $e^{-|r|/L}$.",
    "csaki": "The surface of $z$ and $x_1$ at $t = 0$ of Csáki, Erlich, Hollowood, and Shirman's wall ($L = \\delta$) in "
             "flat space, narrowing toward the horizons on both sides.",
    "double_wall": "The surface of $z$ and $x_1$ at $t = 0$ of the double wall ($s = 3$) in flat space, nearly a cylinder "
                   "between the two peaks of the energy density and narrowing beyond them.",
    "bloch": "The surface of $r$ and $x_1$ at $t = 0$ of the Bloch brane ($\\rho = 1/5$) in flat space, narrowing toward "
             "the horizons on both sides.",
    "ds_slices": "The surface of $z$ and $x_1$ at $t = 0$ of Wang's de Sitter wall ($n = 1/2$) in flat space, closing as "
                 "a cone to a point at each horizon, a finite distance from the wall.",
    "ads_slices": "The surface of $z$ and $x_1$ at $t = 0$, $x_3 = 0$, of Wang's anti-de Sitter wall ($n = 2$) in flat "
                  "space, narrowest in the middle of the wall and widening on both sides.",
}


def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    for wall, caption in EMBEDDING_CAPTIONS.items():
        eb.CAPTIONS[(METRIC, wall)] = [caption]


def embedding(eb, ck, src):
    """The surface of each wall at t = 0, x_2 = x_3 = 0, in flat space, a strip along x_1 rolled up."""
    views = []
    for wall in WALLS:
        system, params, top, marks, unit, rho = EMBEDDED[wall]
        x = FIFTH[system]
        sl = eb.Slice(src, METRIC, system, x, "x_1", {"t": 0, "x_2": 0, "x_3": 0}, params)
        size = 2.2 * float(max(rho(0.0), rho(top)))
        far = {"ds_slices": "the surface runs on to the horizon $z \\to %s\\infty$, where its circles shrink to a point",
               "ads_slices": None}.get(wall, "the surface runs on toward the horizon $" + x + " \\to %s\\infty$")
        if wall == "ads_slices":
            ends = ((("stops", "beyond $|z| = \\pi\\delta/4$ the circles grow faster than the distance out to them"),) * 2)
            ck.stops(f"{wall}: beyond |z| = pi delta/4", sl, np.concatenate([np.linspace(-3.0, -ADS_TOP - 1e-3, 60),
                                                                             np.linspace(ADS_TOP + 1e-3, 3.0, 60)]))
        else:
            ends = (("edge", far % "-"), ("edge", far % ""))
        values = [-m for m in reversed(marks)] + [0.0] + list(marks)
        sheet = eb.Piece("sheet", "sheet", sl, -top, top, 0.0, 1, ends, [(v, "r", None) for v in values], size)
        sheet.z = sheet.z - 0.5 * float(sheet.z[-1] + sheet.z[0])
        ck.isometry(f"{wall}, the sheet", sheet)
        ck.radius(f"{wall}: the circles have the radius a of the warp factor", sheet, rho, size)
        # Flat space holds the surface because its circles change more slowly than the distance along it.
        xs = np.linspace(-top * 0.999, top * 0.999, 801)
        step = 1e-6
        slope = (rho(xs + step) - rho(xs - step)) / (2 * step)
        stretch = rho(xs) if system not in ("dewolfe", "bloch") else np.ones_like(xs)
        ck.add(f"{wall}: |d rho/dr| is at most 1 out to the edge", float(np.sum(np.abs(slope / stretch) > 1 + 1e-6)), 1e-12)
        surface = eb.Surface([sheet])
        fig = eb.figure_of([surface], {"sheet": "cover"}, size)
        for value, text in zip(marks, MARK_TEXT[wall]):
            eb.ring_label(fig, [0, 0, 0], *sheet.at(value), text)
        eb.ring_label(fig, [0, 0, 0], *sheet.at(0.0), "$" + x + " = 0$", side=-1, dx=-8)
        fig.legend("fill", "cover", f"the surface of ${x}$ and $x_1$")
        fig.legend("line", "r", MARK_LEGEND[wall])
        fig.legend("line", "meridian", "$x_1$ constant, every $\\pi\\delta/%d$" % (24 if wall == "ads_slices" else 12))
        strip = "\\pi\\delta" if wall == "ads_slices" else "2\\pi\\delta"
        settings = SETTINGS[wall].rstrip(".") + f", the strip $0 \\le x_1 < {strip}$ rolled up."
        if wall == "ads_slices":
            settings = settings.replace("$\\delta = 1$, ", "")
        views.append(eb.view(wall, LABELS[wall], unit, [surface], fig.done(), settings=settings,
                             stops=["Beyond $|z| = \\pi\\delta/4$ the circles grow faster than the distance out to them, "
                                    "so no surface of revolution in flat space has this geometry."]
                             if wall == "ads_slices" else None))
    return views


# ---------------------------------------------------------------- conformal diagrams

def flat_pq(t, r):
    """Gremm's wall at b = 1, delta = 1: z = 2 sinh r and p, q = arctan((ct -+ z)/2)."""
    z = 2 * np.sinh(np.asarray(r, dtype=float))
    t = np.asarray(t, dtype=float)
    return np.arctan((t - z) / 2), np.arctan((t + z) / 2)


def ds_pq(t, z):
    """Wang's de Sitter wall at n = 1/2, delta = 1: U = -e^{(z - ct)/2}, V = e^{(z + ct)/2}."""
    t, z = np.asarray(t, dtype=float), np.asarray(z, dtype=float)
    return np.arctan(-np.exp((z - t) / 2)), np.arctan(np.exp((z + t) / 2))


def ds_factor(p, q):
    """The metric over the Einstein static universe's -dT^2 + dX^2 + ... with T = p + q, X = q - p, at delta = 1."""
    return 2.0 / ((np.cos(p) * np.cos(q)) ** 2 + (np.sin(p) * np.sin(q)) ** 2)


def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal(cf, ck, src)
    cf.CAPTIONS[(METRIC, "gremm")] = [
        "Gremm's wall ($b = 1$), each point in the diagram a flat space of three dimensions, mapped by "
        "$z = 2\\delta\\sinh(r/\\delta)$ onto Minkowski's diamond. Light reaches its four edges, the horizons, at a "
        "finite affine parameter."]
    cf.CAPTIONS[(METRIC, "ds_slices")] = [
        "Wang's de Sitter wall ($n = 1/2$) and its continuation, each point in the diagram a 3-sphere, conformal to "
        "a strip of the Einstein static universe. Beyond each horizon lies a region without a wall, and beyond it "
        "another wall."]


def conformal(cf, ck, src):
    HALF, PI = cf.HALF, cf.PI
    views = []

    # Gremm's wall, the whole of Minkowski's diamond.
    plane = cf.Plane(src, METRIC, "gremm", ("t", "r"), ALONG, {"delta": 1, "b": 1})
    name = "Gremm's wall"
    ck.chart(name, plane, flat_pq, ck.uniform(-6, 6), ck.uniform(-4, 4), lambda t, r: (1, 0))
    t = np.array([1e4, 1e6])
    p, q = flat_pq(t, np.arcsinh(t / 2))
    ck.limit(f"{name}: light from the wall reaches the edge q = pi/2", q, [HALF, HALF], 1e-3)
    ck.limit(f"{name}: light from the wall keeps p = 0", p, [0.0, 0.0], 1e-9)
    ck.finite(f"{name}: the Kretschmann scalar is finite toward the horizons",
              plane.kretschmann(np.zeros(4), np.array([-30.0, -5.0, 5.0, 30.0])))
    # The affine parameter along light is int a^2 dz = int a dr, which converges.
    r = np.linspace(0, 40, 400001)
    ck.limit(f"{name}: the affine parameter int a dr out to the horizon is pi delta/4",
             [float(np.sum((1 / (2 * np.cosh(r)))[1:] * np.diff(r)))], [PI / 4], 1e-3)
    v = cf.View("gremm", "Flat wall", [-PI - 0.3, PI + 0.3, -PI - 0.3, PI + 0.3], "gremm")
    diamond = [[0, -PI], [PI, 0], [0, PI], [-PI, 0]]
    v.fill("region", diamond)
    v.fill("cover", diamond)
    tt = cf.S_ALL
    for k in (-2.0, -1.0, 0.0, 1.0, 2.0):
        v.curve("r", *flat_pq(tt, np.full_like(tt, k)))
    rr = np.arcsinh(cf.S_ALL / 2)
    for k in (-4.0, -2.0, 0.0, 2.0, 4.0):
        v.curve("t", *flat_pq(np.full_like(rr, k), rr))
    v.line("horizon", [diamond + diamond[:1]])
    v.label_xt([0, PI], "$i^+$", "b", dy=-4)
    v.label_xt([0, -PI], "$i^-$", "t", dy=4)
    v.label_xt([PI, 0], "$i^0$", "l", dx=6)
    v.label_xt([-PI, 0], "$i^0$", "r", dx=-6)
    v.legend("cover", "the plane of $t$ and $r$")
    v.legend("r", "$r$ constant, at 0, $\\pm\\delta$, and $\\pm2\\delta$")
    v.legend("t", "$ct$ constant, every $2\\delta$")
    v.legend("horizon", "the horizons $r \\to \\pm\\infty$")
    moment = cf.slices.moments(METRIC, "gremm")[0]
    lo, hi = moment.reach("gremm_conformal", "z")
    r = np.arcsinh(np.linspace(lo, hi, 400))
    v.slice(moment, [flat_pq(0 * r, r)])
    v.set(settings=SETTINGS["gremm"])
    views.append(v)

    # Wang's de Sitter wall and its continuation, the half strip of the Einstein static universe.
    plane = cf.Plane(src, METRIC, "ds_slices", ("t", "z"), ALONG, {"delta": 1, "n": "1/2"})
    name = "Wang's de Sitter wall"
    ck.chart(name, plane, ds_pq, ck.uniform(-6, 6), ck.uniform(-6, 6), lambda t, z: (1, 0))
    # The factor over the Einstein static universe is a^2 (-dt^2 + dz^2)/(-4 dp dq), and it is smooth past the edges.
    ts, zs = np.meshgrid(np.linspace(-4, 4, 17), np.linspace(-4, 4, 17))
    p, q = ds_pq(ts, zs)
    U, V = np.tan(p), np.tan(q)
    dp, dq = U / (2 * (1 + U ** 2)), V / (2 * (1 + V ** 2))      # dp/d(z - t), dq/d(z + t)
    ck.limit(f"{name}: the metric over the Einstein static universe is 2/(cos^2p cos^2q + sin^2p sin^2q)",
             (1 / np.cosh(zs) / (-4 * dp * dq) / ds_factor(p, q)).ravel(), np.ones(ts.size), 1e-9)
    edge = np.linspace(-HALF + 0.05, HALF - 0.05, 101)
    ck.finite(f"{name}: that factor is finite across the horizons", ds_factor(np.zeros(101), edge))
    ck.finite(f"{name}: that factor is finite across null infinity", ds_factor(np.full(99, HALF), np.linspace(0.05, HALF, 99)))
    ck.limit(f"{name}: T -> T + pi, X -> pi - X leaves the metric alone",
             (ds_factor(p + PI, q) / ds_factor(q, p)).ravel(), np.ones(ts.size), 1e-9)
    ck.finite(f"{name}: the Kretschmann scalar is finite toward the horizons",
              plane.kretschmann(np.zeros(4), np.array([-20.0, -5.0, 5.0, 20.0])))
    T0, T1 = -PI, PI
    v = cf.View("ds_slices", "De Sitter wall", [-0.35, PI + 0.35, T0 - 0.1, T1 + 0.1], "ds_slices")
    v.fill("region", [[0, T0], [PI, T0], [PI, T1], [0, T1]])
    v.fill("cover", [[0, 0], [HALF, -HALF], [PI, 0], [HALF, HALF]])
    grid = cf.S_ALL
    for k in (-2.0, 0.0, 2.0):
        v.curve("r", *ds_pq(grid, np.full_like(grid, k)))
    for k in (-2.0, 0.0, 2.0):
        v.curve("t", *ds_pq(np.full_like(grid, k), grid))
    for shift in (-PI, PI):
        lines = []
        for k in (-2.0, 0.0, 2.0):
            p, q = ds_pq(grid, np.full_like(grid, k))
            X, T = q - p, p + q + shift
            keep = (T >= T0) & (T <= T1)
            lines.append([[float(a), float(b)] for a, b in zip(X[keep], T[keep])])
        v.line("r", lines)
    v.line("horizon", [[[0, 0], [HALF, HALF], [PI, 0], [HALF, -HALF], [0, 0]],
                       [[0, PI], [HALF, HALF], [PI, PI]], [[0, -PI], [HALF, -HALF], [PI, -PI]]])
    v.line("centre", [[[0, T0], [0, T1]], [[PI, T0], [PI, T1]]])
    v.label_xt([HALF, HALF], "$i^+$", "l", dx=10)
    v.label_xt([HALF, -HALF], "$i^-$", "l", dx=10)
    v.set(fade={"top": 0.5, "bottom": 0.5})
    v.legend("cover", "the region $t$ and $z$ cover")
    v.legend("r", "$z$ constant, at 0 and $\\pm2\\delta$, on each wall")
    v.legend("t", "$ct$ constant, every $2\\delta$")
    v.legend("horizon", "the horizons")
    v.legend("centre", "where the 3-spheres shrink to points")
    moment = cf.slices.moments(METRIC, "ds_slices")[0]
    lo, hi = moment.reach("ds_slices", "z")
    z = np.linspace(lo, hi, 400)
    v.slice(moment, [ds_pq(0 * z, z)])
    v.set(settings=SETTINGS["ds_slices"])
    views.append(v)
    return views


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


# wall -> its window, the scales of K and of R, and the values of K and R in the middle and far away.
CURVES = {
    "gremm": ("gremm", 4.0, (0, 50), (-25, 15), (16, 8), (40, -20)),
    "dewolfe": ("dewolfe", 4.0, (0, 50), (-25, 15), (36, 12), (40, -20)),
    "csaki": ("csaki", 4.0, (0, 50), (-25, 15), (16, 8), (40, -20)),
    "double_wall": ("double_wall", 4.0, (0, 50), (-25, 15), (0, 0), (40, -20)),
    "bloch": ("bloch", 4.0, (0, 70), (-30, 10), (64 / 9, 16 / 3), (40 / 0.9 ** 4, -20 / 0.81)),
    "ds_slices": ("ds_slices", 4.0, (0, 6), (0, 8), (5.5, 7), (0, 0)),
    "ads_slices": ("ads_slices", math.pi / 2, (0, 500), (-70, 10), (448, -64), (0, 0)),
}
CURVE_CAPTIONS = {
    "gremm": ("Gremm's wall ($b = 1$)", "The Kretschmann scalar is $16/\\delta^4$ in the middle and tends to anti-de Sitter's $40/\\delta^4$.",
              "The Ricci scalar is $8/\\delta^2$ in the middle and tends to $-20/\\delta^2$."),
    "dewolfe": ("DeWolfe, Freedman, Gubser, and Karch's wall ($L = \\delta$)",
                "The Kretschmann scalar is $36/\\delta^4$ in the middle and tends to anti-de Sitter's $40/\\delta^4$.",
                "The Ricci scalar is $12/\\delta^2$ in the middle and tends to $-20/\\delta^2$."),
    "csaki": ("Csáki, Erlich, Hollowood, and Shirman's wall ($L = \\delta$)",
              "The Kretschmann scalar is $16/\\delta^4$ in the middle and tends to anti-de Sitter's $40/\\delta^4$.",
              "The Ricci scalar is $8/\\delta^2$ in the middle and tends to $-20/\\delta^2$."),
    "double_wall": ("the double wall ($s = 3$)",
                    "The Kretschmann scalar vanishes in the middle, peaks in each half, and tends to anti-de Sitter's $40/\\delta^4$.",
                    "The Ricci scalar vanishes in the middle, peaks in each half, and tends to $-20/\\delta^2$."),
    "bloch": ("the Bloch brane ($\\rho = 1/5$)", "The Kretschmann scalar tends to anti-de Sitter's $40/L^4$, $L = 9\\delta/10$.",
              "The Ricci scalar tends to $-20/L^2$."),
    "ds_slices": ("Wang's de Sitter wall ($n = 1/2$)", "The Kretschmann scalar is $11/(2\\delta^4)$ in the middle and vanishes at the horizons.",
                  "The Ricci scalar is $7/\\delta^2$ in the middle and vanishes at the horizons."),
    "ads_slices": ("Wang's anti-de Sitter wall ($n = 2$)", "The Kretschmann scalar is $448/\\delta^4$ in the middle and vanishes far from the wall.",
                   "The Ricci scalar is $-64/\\delta^2$ in the middle and vanishes far from the wall."),
}


def curvature(cv, ck, src):
    """K and the Ricci scalar from the stored scalars of each wall across it: finite everywhere, and far from a
    flat wall anti-de Sitter's K = 40/L^4 and R = -20/L^2."""
    views = []
    for wall, (system, reach, Ks, Rs, middle, far) in CURVES.items():
        x = FIFTH[system]
        params = {name: float(eval(value)) for name, value in PARAMS[system].items()}
        names = list(params)
        Kp = cv.Published(src, METRIC, system, "kretschmann", [x], names)
        Rp = cv.Published(src, METRIC, system, "ricci_scalar", [x], names)
        x_axis = cv.axis(f"${x}/\\delta$", -reach, reach)
        K_scale = {"kind": "linear", "from": Ks[0], "to": Ks[1]}
        R_scale = {"kind": "linear", "from": Rs[0], "to": Rs[1]}
        panels = [{"id": "K", "name": "$K\\,\\delta^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
                  {"id": "R", "name": "$\\mathcal{R}\\,\\delta^2$", "aspect": 2, "scale": R_scale,
                   "ticks": cv.value_ticks(R_scale)}]
        cv.shape_checks(ck, f"{METRIC} {wall}", [p["aspect"] for p in panels])
        height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
        curves = (cv.line_curves(ck, f"{METRIC} {wall}", "K", "K", Kp, x, x_axis, K_scale, height["K"], params)
                  + cv.line_curves(ck, f"{METRIC} {wall}", "R", "R", Rp, x, x_axis, R_scale, height["R"], params))
        values = list(params.values())
        near = 1e-6
        out = {"ads_slices": reach - 1e-6, "ds_slices": 40.0, "double_wall": 1e4}.get(wall, 30.0)
        for what, f, i in (("K", Kp, 0), ("R", Rp, 1)):
            ck(f"{wall}: {what} in the middle of the wall", abs(float(f(np.array([near]), *values)[0]) - middle[i]) < 1e-3,
               f"{float(f(np.array([near]), *values)[0])}")
            ck(f"{wall}: {what} far from the wall", abs(float(f(np.array([out]), *values)[0]) - far[i]) < 1e-3,
               f"{float(f(np.array([out]), *values)[0])}")
            xs = np.linspace(1e-3, reach * 0.999, 400)
            ck(f"{wall}: {what} is the same on both sides",
               float(np.max(np.abs(f(xs, *values) - f(-xs, *values)))) < 1e-8)
        title, K_text, R_text = CURVE_CAPTIONS[wall]
        views.append({
            "id": wall, "label": LABELS[wall], "kind": "line", "system": system, "x": x_axis,
            "panels": panels, "curves": curves, "marks": [],
            "legend": [["line", "K", "$K$"], ["line", "R", "$\\mathcal{R}$"]],
            "caption": [f"The Kretschmann scalar $K$ and the Ricci scalar $\\mathcal{{R}}$ of {title} against ${x}$, finite "
                        f"everywhere. {K_text} {R_text}"],
            "ricci_sentences": [[0, 2]],
            "per_scalar": cv.scalar_clips("A linear scale.", "A linear scale."),
            "settings": SETTINGS[system],
            "clip": "Linear scales.",
        })
    return views
