"""The drawings of the sound horizons, each from the published metric of its chart, in units of c.

The ring is drawn at b = 1/2 and beta = 1, so that X = 1 on its two horizons, at theta = pi/2 and -pi/2; the sink at
L = epsilon, sigma = 2 and beta = 27/8, with its horizon in the middle of the rise; the condensate with the density
X = 1 - tanh(x/l)/2 and beta = 1, one black hole horizon; the channel with the depth h/H = 1 - exp(-x^2/l^2)/2 and
beta = 3/5, a black hole horizon and then a white hole horizon; the tank at A = -1, B = sqrt 3 and H = 1/8 in units of
|A|/c, the flow of the draining bathtub's drawings with a depth; the flat bottom in units of H and |A|/c.

On every plane the two families of rays are dx/dt = v + c_s, downstream, and v - c_s, upstream, with c_s and v the
speeds along the plane's own coordinate. `Line` holds the downstream label t - int dx/(v + c_s) and the upstream label
t + int dx/(c_s - v), whose poles at the horizons are written as logarithms; minus the upstream label exponentiated
with the surface gravity is analytic across a black hole horizon, and its reciprocal across a white hole horizon.
sound_horizons.md beside this file records each choice.
"""
import math

import numpy as np

METRIC = "sound_horizons"
RING = {"beta": 1, "b": "1/2", "R": 1}
SINK = {"beta": "27/8", "sigma": 2, "L": 1, "epsilon": 1}
CONDENSATE = {"beta": 1}
CONDENSATE_X = "1 - tanh(x)/2"
CHANNEL = {"beta": "3/5", "H": 1}
CHANNEL_H = "1 - exp(-x**2)/2"
TANK = {"A": -1, "B": "sqrt(3)", "H": "1/8"}
FLAT = {"A": -1, "H": 1}
HALF, PI = math.pi / 2, math.pi

RING_SETTINGS = "$\\beta = 1$, $b = 1/2$, in units of $R$."
SINK_SETTINGS = "$\\beta = 27/8$, $\\sigma = 2$, $\\epsilon = L$, in units of $L$."
CONDENSATE_INPUT = "$X = 1 - \\tanh(x/\\ell)/2$, with $\\ell$ any length."
CHANNEL_INPUT = "$h/H = 1 - e^{-x^2/\\ell^2}/2$, with $\\ell$ any length."
TANK_SETTINGS = "$A < 0$, $B = \\sqrt{3}\\,|A|$, $H = |A|/(8c)$, in units of $|A|/c$."


# ---------------------------------------------------------------- the two labels of a flow along a line

class Line:
    """The labels of the two families of rays of a flow with the speed c_s(x) of the waves and the velocity v(x) > 0,
    on the samples `x`, at its horizons `at`, [(x_i, sign)], sign -1 for a black hole horizon and 1 for a white hole
    horizon, all of one surface gravity. `pole(x, x_i)` is a function with a simple pole of residue one at x_i and `log`
    its antiderivative. The regular part of the upstream integrand is bridged across each horizon by a spline."""

    def __init__(self, x, speed, flow, at, kappa, pole=None, log=None, origin=0.0):
        from scipy.interpolate import CubicSpline
        self.at, self.kappa = at, kappa
        self.pole = pole or (lambda x, a: 1 / (x - a))
        self.log = log or (lambda x, a: np.log(np.abs(x - a)))
        c, v = speed(x), flow(x)
        away = np.ones_like(x, dtype=bool)
        for a, _ in at:
            away &= np.abs(x - a) > 1.5e-3
        with np.errstate(all="ignore"):
            regular = 1 / (c - v) - sum(s / kappa * self.pole(x, a) for a, s in at)
        self.up_regular = CubicSpline(x[away], regular[away]).antiderivative()
        self.down_regular = CubicSpline(x, 1 / (c + v)).antiderivative()
        self.up0, self.down0 = self.up_regular(origin), self.down_regular(origin)

    def down(self, t, x):
        return np.asarray(t, dtype=float) - (self.down_regular(x) - self.down0)

    def smooth(self, x):
        return self.up_regular(x) - self.up0

    def up(self, t, x):
        return np.asarray(t, dtype=float) + self.smooth(x) + sum(s / self.kappa * self.log(x, a) for a, s in self.at)

    def shift(self, x):
        """int v dx/(c_s^2 - v^2), which the time of the laboratory lags the static time by."""
        logs = sum(s / self.kappa * self.log(x, a) for a, s in self.at)
        return (self.smooth(x) + logs - (self.down_regular(x) - self.down0)) / 2


def _half(x, a):
    return np.sin((np.asarray(x, dtype=float) - a) / 2)


KAPPA_RING = 0.75


def ring_line():
    x = np.linspace(-PI - 0.8, 2 * PI + 0.3, 60001)
    X = lambda q: 1 + np.cos(q) / 2  # noqa: E731
    return Line(x, lambda q: np.sqrt(X(q)), lambda q: 1 / X(q), [(HALF, -1), (-HALF, 1)], KAPPA_RING,
                lambda q, a: np.cos((q - a) / 2) / _half(q, a) / 2,
                lambda q, a: np.log(np.abs(_half(q, a))))


KAPPA_CONDENSATE = 0.75


def condensate_line():
    x = np.linspace(-40, 40, 200001)
    X = lambda q: 1 - np.tanh(q) / 2  # noqa: E731
    return Line(x, lambda q: np.sqrt(X(q)), lambda q: 1 / X(q), [(0.0, -1)], KAPPA_CONDENSATE, origin=-1.0)


CHANNEL_AT = math.sqrt(-math.log(2 * (1 - 0.6 ** (2 / 3))))       # h/H = beta^(2/3)
CHANNEL_S = 0.6 ** (2 / 3)
# (c_s - v)' = h'(1/(2 sqrt h) + beta/h^2) with h' = 2x(1 - h) at the second horizon.
KAPPA_CHANNEL = 2 * CHANNEL_AT * (1 - CHANNEL_S) * (0.5 / math.sqrt(CHANNEL_S) + 0.6 / CHANNEL_S ** 2)


def channel_line():
    x = np.linspace(-40, 40, 200001)
    s = lambda q: 1 - np.exp(-q * q) / 2  # noqa: E731
    return Line(x, lambda q: np.sqrt(s(q)), lambda q: 0.6 / s(q), [(-CHANNEL_AT, -1), (CHANNEL_AT, 1)], KAPPA_CHANNEL)


def tank_gamma(r):
    return np.sqrt(1 + 0.25 / np.asarray(r, dtype=float) ** 6)


def _tank_circle(k):
    from scipy.optimize import brentq
    return brentq(lambda r: r * r - k * float(tank_gamma(r)), 0.5, 4, xtol=1e-15)


TANK_HORIZON = _tank_circle(1)                                    # c^2r^2 = A^2 gamma
TANK_ERGO = _tank_circle(4)                                       # c^2r^2 = (A^2 + B^2) gamma
_G = float(tank_gamma(TANK_HORIZON))
KAPPA_TANK = (5 * _G ** 2 - 3) / (2 * _G ** 3.5 * TANK_HORIZON)
TANK_THROAT = (0.5 / math.sqrt(2)) ** (1 / 3)


def tank_line():
    """The tank's rays of zero angular momentum, gamma dr/dt = A/r +- 1/sqrt(gamma), as a flow along y = -r: waves at
    gamma^(-3/2) past water at 1/(gamma r)."""
    r = np.concatenate([np.geomspace(0.02, 1.0, 120001)[:-1], np.linspace(1.0, 40, 160001)])
    y = -r[::-1]
    return Line(y, lambda y: tank_gamma(y) ** -1.5, lambda y: 1 / (tank_gamma(y) * -y), [(-TANK_HORIZON, -1)], KAPPA_TANK,
                origin=-2.0)


# The sink: ds = dx in the rise, where s = x at L = epsilon = 1, with uniform flow on either side of it.
BETA_SINK = 27 / 8
KAPPA_SINK = 3.0


def sink_speed(x):
    return np.clip(np.asarray(x, dtype=float), 1.0, 2.0)


def sink_down(t, x):
    """t + int dx/(c_s + |v|), constant along the rays that run in with the flow."""
    x = np.asarray(x, dtype=float)
    s = sink_speed(x)
    return (np.asarray(t, dtype=float) + np.log((s ** 3 + BETA_SINK) / (1 + BETA_SINK)) / 3
            + np.minimum(x - 1, 0) / (1 + BETA_SINK) + np.maximum(x - 2, 0) / (2 + BETA_SINK / 4))


def sink_up(t, x):
    """(sign, w): the sign of c_s - |v| and t - int dx/(c_s - |v|), constant along the rays that run out against the flow."""
    x = np.asarray(x, dtype=float)
    s = sink_speed(x)
    w = (np.asarray(t, dtype=float) - np.log(np.abs(s ** 3 - BETA_SINK)) / 3
         - np.minimum(x - 1, 0) / (1 - BETA_SINK) - np.maximum(x - 2, 0) / (2 - BETA_SINK / 4))
    return np.sign(s ** 3 - BETA_SINK), w


_FLAT = {}


def flat_star():
    """(out, in): int dr/(c_s - |v|) and int dr/(c_s + |v|) from the circle h = 2H/3 out, against h, at |A| = H = c = 1."""
    if not _FLAT:
        from scipy.interpolate import CubicSpline
        # h = 2/3 + (1/3)(1 - (1 - y)^4), so that the far field, where r grows as (1 - h)^(-1/2), is spread out.
        y = np.linspace(0, 0.9995, 200001)
        h, dh = flat_depth(y), (4 / 3) * (1 - y) ** 3
        # dr/dh = (3h - 2)/(2 sqrt 2 h^2 (1 - h)^(3/2)), and (3h - 2)/(sqrt h - sqrt(2(1 - h))) = sqrt h + sqrt(2(1 - h)).
        front = dh / (2 * math.sqrt(2) * h ** 2 * (1 - h) ** 1.5)
        sum_ = np.sqrt(h) + np.sqrt(2 * (1 - h))
        _FLAT["out"] = CubicSpline(y, front * sum_).antiderivative()
        _FLAT["in"] = CubicSpline(y, front * (3 * h - 2) / sum_).antiderivative()
    return _FLAT


def flat_labels(t, h):
    """(outgoing, ingoing) labels t - int and t + int at the depth h."""
    f = flat_star()
    y = 1 - (3 * (1 - np.asarray(h, dtype=float))) ** 0.25
    return np.asarray(t, dtype=float) - f["out"](y), np.asarray(t, dtype=float) + f["in"](y)


def flat_depth(y):
    return 2 / 3 + (1 / 3) * (1 - (1 - np.asarray(y, dtype=float)) ** 4)


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    ergo = "the ergosurface"
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "ring", "ring", "$t$ and $\\theta$", ("t", "\\theta"), (-PI, PI, -PI, PI), "$\\theta$", "$ct/R$",
                   RING, families=nr.SIDEWAYS, periodic=("\\theta",)),
        nr.Diagram(METRIC, "ring_static", "ring", "$\\tau$ and $\\theta$", ("\\tau", "\\theta"), (-PI, PI, -PI, PI), "$\\theta$",
                   "$c\\tau/R$", RING, families=nr.SIDEWAYS, orient="outgoing", tau="tau", periodic=("\\theta",)),
        nr.Diagram(METRIC, "sink", "rise", "$t$ and $x$", ("t", "x"), (1, 2, -0.5, 0.5), "$x/L$", "$ct/L$", SINK),
        nr.Diagram(METRIC, "condensate", "step", "$t$ and $x$", ("t", "x"), (-3, 3, -3, 3), "$x/\\ell$", "$ct/\\ell$", CONDENSATE,
                   {"y": "0", "z": "0"}, families=nr.SIDEWAYS, functions={"X": CONDENSATE_X}, input=CONDENSATE_INPUT),
        nr.Diagram(METRIC, "channel", "hollow", "$t$ and $x$", ("t", "x"), (-3, 3, -3, 3), "$x/\\ell$", "$ct/\\ell$", CHANNEL,
                   {"y": "0"}, families=nr.SIDEWAYS, functions={"h": CHANNEL_H}, input=CHANNEL_INPUT),
        nr.Diagram(METRIC, "tank", "drain", "$t$ and $r$", ("t", "r"), (0, 4, -2, 2), "$c\\,r/|A|$", "$c^2t/|A|$", TANK,
                   quotient="phi", mark_gtt=ergo, cone=nr.BTZ_CONE),
        nr.Diagram(METRIC, "flat_bottom", "drain", "$t$ and $h$", ("t", "h"), (2, 3, -0.5, 0.5), "$3h/H$", "$c^2t/8|A|$", FLAT,
                   {"phi": "0"}, to_display=((0, 3), (0.125, 0))),
    ])
    nr.CAPTIONS.update({
        (METRIC, "ring", "ring"): [
            "The ring ($b = 1/2$, $\\beta = 1$) with the flow to the right, and $\\theta = \\pi$ and $-\\pi$ one line. Between the black hole "
            "horizon $\\theta = \\pi/2$ and the white hole horizon $\\theta = -\\pi/2$, by way of $\\theta = \\pi$, both families of sound "
            "move with the flow."],
        (METRIC, "ring_static", "ring"): [
            "The ring ($b = 1/2$, $\\beta = 1$) in the static time, infinite at the horizons $\\theta = \\pm\\pi/2$, with "
            "$\\theta = \\pi$ and $-\\pi$ one line. Between the horizons, where the flow is slow, $\\tau$ is a time, and in the fast part "
            "$\\theta$ is."],
        (METRIC, "sink", "rise"): [
            "The rise of the speed of sound ($\\beta = 27/8$, $\\sigma = 2$, $\\epsilon = L$) on one side of a sink, each point in the "
            "diagram a point of the condensate, with the flow to the left and the horizon $x = 3L/2$ in the middle."],
        (METRIC, "condensate", "step"): [
            "The plane of $t$ and $x$ ($y = z = 0$, $\\beta = 1$) of a condensate that thins and speeds up to the right, with the "
            "black hole horizon $X = 1$ at $x = 0$."],
        (METRIC, "channel", "hollow"): [
            "The plane of $t$ and $x$ ($y = 0$, $\\beta = 3/5$) of water that grows shallow and fast between a black hole horizon on "
            "the left and a white hole horizon on the right, $h = \\beta^{2/3}H$ at both."],
        (METRIC, "tank", "drain"): [
            "The plane of $t$ and $r$ of a drain ($B = \\sqrt{3}\\,|A|$, $H = |A|/(8c)$) with $\\phi$ divided out, the rays of zero angular "
            "momentum, with the horizon $c^2r^2 = A^2\\gamma$ and the ergosurface."],
        (METRIC, "flat_bottom", "drain"): [
            "The plane of $t$ and $h$ of water running straight to a drain over a flat bottom ($A < 0$), from the circle $h = 2H/3$, "
            "where the water reaches the speed of the waves, out to $h = H$, infinitely far."],
    })
    ring, condensate, channel, tank = ring_line(), condensate_line(), channel_line(), tank_line()

    def away(*places):
        return lambda t, x: np.all([np.abs(x - p) > 0.05 for p in places], axis=0)
    nr.CLOSED_FORMS.update({
        (METRIC, "ring", "ring"): (ring.up, ring.down, away(HALF, -HALF)),
        (METRIC, "ring_static", "ring"): (lambda t, x: ring.up(t - ring.shift(x), x), lambda t, x: ring.down(t - ring.shift(x), x),
                                          away(HALF, -HALF)),
        (METRIC, "sink", "rise"): (sink_down, lambda t, x: sink_up(t, x)[1], away(1.5)),
        (METRIC, "condensate", "step"): (condensate.up, condensate.down, away(0.0)),
        (METRIC, "channel", "hollow"): (channel.up, channel.down, away(CHANNEL_AT, -CHANNEL_AT)),
        (METRIC, "tank", "drain"): (lambda t, r: tank.down(t, -np.asarray(r)), lambda t, r: tank.up(t, -np.asarray(r)),
                                    away(TANK_HORIZON, 0.0)),
        (METRIC, "flat_bottom", "drain"): (lambda t, h: flat_labels(t, h)[1], lambda t, h: flat_labels(t, h)[0], None),
    })


# ---------------------------------------------------------------- slices of the embedding's moments

def register_slices(sl):
    sl.FLAT[(METRIC, "ring", "ring")] = lambda: ring_marks(sl, False)
    sl.FLAT[(METRIC, "ring_static", "ring")] = lambda: ring_marks(sl, True)
    sl.FLAT[(METRIC, "tank", "drain")] = lambda: [sl.Mark(m, sl.along(0.0, *m.reach("tank", "r"))) for m in sl.moments(METRIC, "tank")]
    # Four other flows, which hold no moment of the ring or of the tank.
    for system, view in (("sink", "rise"), ("condensate", "step"), ("channel", "hollow"), ("flat_bottom", "drain")):
        sl.FLAT[(METRIC, system, view)] = lambda: []
    sl.FLAT_METRICS.add(METRIC)


def ring_moment():
    """The moment tau = 0 of the slow part, (t, theta) from the one horizon to the other, crowding toward both."""
    theta = np.concatenate([-HALF + np.geomspace(1e-9, HALF, 1500), (HALF - np.geomspace(1e-9, HALF, 1500))[::-1][1:]])
    return -ring_line().shift(theta), theta


def ring_marks(sl, static):
    m, = sl.moments(METRIC, "ring")
    if static:
        return [sl.Mark(m, sl.along(0.0, *m.reach("ring_static", "\\theta")))]
    return [sl.Mark(m, [np.column_stack(ring_moment())])]


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "ring")] = [
        "The slow part of the ring with the static time $\\tau$ continued to an angle of period "
        "$2\\pi/\\kappa$, for the surface gravity $\\kappa = 3c/(4R)$ of both horizons, a closed surface smooth at both."]
    em.CAPTIONS[(METRIC, "tank")] = [
        "The moment $t = 0$ of the tank, with the metric $\\gamma^3dr^2 + \\gamma r^2d\\phi^2$, flat far from the drain, its shortest circle "
        "inside the horizon."]


def embedding_views(ck, src, em):
    name = "sound horizons"
    # The ring: the Euclidean section of its slow part, swept by tau = -i phi/kappa.
    sl = em.Slice(src, METRIC, "ring_static", "\\theta", "\\tau", {}, RING, {"X": "1 + b*cos(theta)"}, swept={"tau": "-4*I*tau/3"})
    size = 2.2
    cap = em.Piece("ring", "sheet", sl, -HALF, HALF, 0.0, 1,
                   (("axis", "the white hole horizon $\\theta = -\\pi/2$, where the circle closes to a point"),
                    ("axis", "the black hole horizon $\\theta = \\pi/2$, where the circle closes to a point")),
                   [(-PI / 4, "r", None), (0.0, "r", "$\\theta = 0$"), (PI / 4, "r", None)], size)
    ck.isometry(f"{name}, the ring", cap)
    ck.radius(f"{name}, the circle of imaginary time", cap,
              lambda q: np.sqrt(np.maximum(1 + np.cos(q) / 2 - (1 + np.cos(q) / 2) ** -2.0, 0)) / KAPPA_RING, size)
    ends = np.array([-HALF + 1e-6, HALF - 1e-6])
    ck.add(f"{name}: the surface closes smoothly at both horizons, drho/ds = 1 and -1",
           float(np.max(np.abs(sl._drho(ends) / np.sqrt(sl.gxx_at(ends)) - np.array([1.0, -1.0])))), 1e-5)
    q = np.linspace(-HALF + 1e-3, HALF - 1e-3, 2001)
    X = 1 + np.cos(q) / 2
    ck.add(f"{name}: |drho/ds| = b|sin theta|(1 + 2 beta^2/X^3)/(2 kappa sqrt X) is at most one",
           max(0.0, float(np.max(0.5 * np.abs(np.sin(q)) * (1 + 2 / X ** 3) / (2 * KAPPA_RING * np.sqrt(X)))) - 1), 1e-9)
    surface = em.Surface([cap])
    fig = em.figure_of([surface], {"sheet": "cover"}, size, meridians=12)
    em.ring_label(fig, [0, 0, 0], *cap.at(0.0), "$\\theta = 0$", dx=10)
    fig.legend("fill", "cover", "the slow part of the ring, with imaginary time around it")
    fig.legend("line", "r", "$\\theta = 0$ and $\\pm\\pi/4$")
    fig.legend("line", "meridian", "$\\tau$ constant, every twelfth of its period")
    views = [em.view("ring", "The ring", "$R$", [surface], fig.done(), settings=RING_SETTINGS)]

    # The tank: the moment t = 0, gamma^3 dr^2 + gamma r^2 dphi^2.
    sl = em.Slice(src, METRIC, "tank", "r", "\\phi", {"t": 0}, TANK)
    lo, hi = 0.4, 3.0
    size = 2 * hi
    sheet = em.Piece("tank", "sheet", sl, lo, hi, 0.0, 1,
                     (("edge", "the surface runs on toward the drain, widening, infinitely far"),
                      ("edge", "the surface runs on, flattening, to $r \\to \\infty$")),
                     [(TANK_THROAT, "throat", None), (TANK_HORIZON, "horizon", None), (TANK_ERGO, "ergo", None), (hi, "r", "$r = 3|A|/c$")],
                     size)
    ck.isometry(f"{name}, the tank", sheet)
    ck.radius(f"{name}, the circle of length 2 pi r sqrt(gamma)", sheet, lambda r: r * np.sqrt(tank_gamma(r)), size)
    r = np.linspace(0.2, 6, 4001)
    G = tank_gamma(r)
    ck.add(f"{name}: z'^2 = gamma^3 - (3 - gamma^2)^2/(4 gamma^3) is positive",
           max(0.0, -float(np.min(G ** 3 - (3 - G ** 2) ** 2 / (4 * G ** 3)))), 1e-12)
    ck.add(f"{name}: the shortest circle is at gamma^2 = 3", abs(float(tank_gamma(TANK_THROAT)) ** 2 - 3), 1e-12)
    surface = em.Surface([sheet])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *sheet.at(hi), "$3|A|/c$")
    fig.legend("fill", "cover", "the moment $t = 0$")
    fig.legend("line", "throat", "the shortest circle, $\\gamma^2 = 3$")
    fig.legend("line", "horizon", "the horizon $c^2r^2 = A^2\\gamma$")
    fig.legend("line", "ergo", "the ergosurface $c^2r^2 = (A^2 + B^2)\\gamma$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    views.append(em.view("tank", "The tank", "$|A|/c$", [surface], fig.done(), settings=TANK_SETTINGS))
    return views


# ---------------------------------------------------------------- the conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    cf.CAPTIONS.update({
        (METRIC, "ring"): [
            "One turn of the ring, with sound at 45° and the flow to the right. The two edges drawn as the white hole horizon are one line, and "
            "the diagram closes into a cylinder."],
        (METRIC, "ring_static"): [
            "One turn of the ring, with sound at 45°, in the static time $\\tau$, infinite at both horizons. The two edges drawn as the white "
            "hole horizon are one line."],
        (METRIC, "sink"): [
            "One side of the sink, with sound at 45° and uniform flow on both sides of the shaded rise."],
        (METRIC, "condensate"): [
            "A condensate that thins to the right on the plane $y = z = 0$, with sound at 45°, from slow flow on the left through a black hole "
            "horizon to fast flow on the right."],
        (METRIC, "channel"): [
            "A channel with a hollow in its depth on the plane $y = 0$, with long waves at 45°: slow water, fast water between a black hole "
            "horizon and a white hole horizon, and slow water again."],
        (METRIC, "tank"): [
            "The tank with $\\phi$ divided out, each point in the diagram a circle, with the rays of zero angular momentum at 45°."],
        (METRIC, "flat_bottom"): [
            "Water running straight to a drain over a flat bottom, each point in the diagram a circle, with radial rays at 45°."],
    })


def _atan(u):
    return np.arctan(np.asarray(u, dtype=float))


def conformal_views(ck, src, cf):
    name = "sound horizons"
    ring, condensate, channel, tank = ring_line(), condensate_line(), channel_line(), tank_line()
    moment_ring, = cf.slices.moments(METRIC, "ring")
    moment_tank, = cf.slices.moments(METRIC, "tank")

    def gd(u, k):
        return 2 * cf.atan_exp(k * np.asarray(u, dtype=float)) - HALF

    def exp_up(line, t, x):
        with np.errstate(over="ignore", invalid="ignore"):
            return np.exp(-line.kappa * (np.asarray(t, dtype=float) + line.smooth(x)))

    def at_ring(t, x):
        x = np.asarray(x, dtype=float)
        return _atan(ring.down(t, x) / 2), np.arctan2(exp_up(ring, t, x) * _half(x, HALF), _half(x, -HALF))

    def at_ring_static(t, x):
        return at_ring(np.asarray(t, dtype=float) - ring.shift(x), x)

    def at_condensate(t, x):
        x = np.asarray(x, dtype=float)
        return gd(condensate.down(t, x), condensate.kappa), _atan(exp_up(condensate, t, x) * x)

    def at_channel(t, x):
        x = np.asarray(x, dtype=float)
        return (gd(channel.down(t, x), channel.kappa),
                np.arctan2(exp_up(channel, t, x) * (x + CHANNEL_AT), CHANNEL_AT - x))

    def drain(down, sign, up, k, scale):
        """The drain's map, its exterior on the right: q from the rays that run in, p from those that run out."""
        with np.errstate(over="ignore"):
            return _atan(-sign * np.exp(-k * up)), cf.atan_exp(k * (down + scale))

    sign0, up0 = sink_up(0.0, 0.0)
    sink_scale = float(up0 - sink_down(0.0, 0.0))

    def at_sink(t, x):
        sign, w = sink_up(t, x)
        return drain(sink_down(t, x), sign, w, KAPPA_SINK, sink_scale)

    def tank_up(t, r):
        y = -np.asarray(r, dtype=float)
        return tank.up(t, y)

    # At r -> 0 the two labels differ by a constant, int 2 c_s dx/(v^2 - c_s^2) over the fast part, which they near as r^(3/2).
    deep = 0.02
    grow = [float(tank_up(0.0, d) - tank.down(0.0, -d)) for d in (4 * deep, 2 * deep, deep)]
    tank_scale = grow[2] + (grow[2] - grow[1]) / (2 ** 1.5 - 1)

    def at_tank(t, r):
        r = np.asarray(r, dtype=float)
        return drain(tank.down(t, -r), np.sign(r - TANK_HORIZON), tank_up(t, r), KAPPA_TANK, tank_scale)

    def at_flat(t, h):
        out, back = flat_labels(t, h)
        return _atan(out / 2), _atan(back / 2)

    planes = {
        "ring": cf.Plane(src, METRIC, "ring", ("t", "\\theta"), params=RING),
        "ring_static": cf.Plane(src, METRIC, "ring_static", ("\\tau", "\\theta"), params=RING),
        "sink": cf.Plane(src, METRIC, "sink", ("t", "x"), params=SINK),
        "condensate": cf.Plane(src, METRIC, "condensate", ("t", "x"), {"y": "0", "z": "0"}, CONDENSATE, {"X": CONDENSATE_X}),
        "channel": cf.Plane(src, METRIC, "channel", ("t", "x"), {"y": "0"}, CHANNEL, {"h": CHANNEL_H}),
        "tank": cf.Plane(src, METRIC, "tank", ("t", "r"), params=TANK, quotient="phi"),
        "flat_bottom": cf.Plane(src, METRIC, "flat_bottom", ("t", "h"), {"phi": "0"}, FLAT)}
    flow = lambda c, v: (lambda t, x: (1, v(x)))  # noqa: E731
    X_ring = lambda q: 1 + np.cos(q) / 2  # noqa: E731

    def away(x, *places):
        return x[np.all([np.abs(x - p) > 0.02 for p in places], axis=0)]
    q = away(ck.uniform(-1.5, 4.6, 400), HALF)
    ck.chart(f"{name}, the ring", planes["ring"], at_ring, ck.uniform(-3, 3, q.size), q, lambda t, x: (1, 1 / X_ring(x)))
    q = away(ck.uniform(-1.5, 4.6, 400), HALF, -HALF)
    slow = np.abs(q) < HALF
    ck.chart(f"{name}, the ring in static time", planes["ring_static"], at_ring_static, ck.uniform(-3, 3, q.size), q,
             lambda t, x: (np.where(slow, 1.0, 0.0), np.where(slow, 0.0, 1.0)))
    x = ck.uniform(1.02, 1.98, 300)
    ck.chart(f"{name}, the sink", planes["sink"], at_sink, ck.uniform(-0.6, 0.6, 300), x, lambda t, x: (1, -BETA_SINK / x ** 2))
    x = ck.uniform(-4, 4, 300)
    ck.chart(f"{name}, the condensate", planes["condensate"], at_condensate, ck.uniform(-3, 3, 300), x,
             lambda t, x: (1, 1 / (1 - np.tanh(x) / 2)))
    x = away(ck.uniform(-3, 3, 400), CHANNEL_AT, -CHANNEL_AT)
    ck.chart(f"{name}, the channel", planes["channel"], at_channel, ck.uniform(-3, 3, x.size), x,
             lambda t, x: (1, 0.6 / (1 - np.exp(-x * x) / 2)))
    r = away(ck.uniform(0.5, 5, 400), TANK_HORIZON)
    ck.chart(f"{name}, the tank", planes["tank"], at_tank, ck.uniform(-3, 3, r.size), r, lambda t, r: (1, -1 / (r * tank_gamma(r))))
    h = ck.uniform(0.68, 0.97, 300)
    ck.chart(f"{name}, the flat bottom", planes["flat_bottom"], at_flat, ck.uniform(-8, 8, 300), h,
             lambda t, h: (1, -np.sqrt(2 * (1 - h)) * 2 * math.sqrt(2) * h ** 2 * (1 - h) ** 1.5 / (3 * h - 2)))
    # The limits that the captions and the edges state.
    p, qq = at_ring(np.array([-1.0, 0.0, 1.0]), np.full(3, HALF))
    ck.limit(f"{name}: the ring's black hole horizon is q = 0", qq, [0] * 3, 1e-9)
    p, qq = at_ring(np.array([-1.0, 0.0, 1.0]), np.full(3, 3 * HALF - 1e-9))
    ck.limit(f"{name}: the ring's white hole horizon is q = pi/2", qq, [HALF] * 3, 1e-6)
    turn = np.array([-2.0, 0.0, 2.0])
    ck.limit(f"{name}: the down label grows by one amount around the ring", np.diff(ring.down(turn, 3 * HALF) - ring.down(turn, -HALF)), [0, 0], 1e-9)
    p, qq = at_sink(np.array([-0.3, 0.0, 0.3]), np.zeros(3))
    ck.limit(f"{name}: the beam is T = pi/2", p + qq, [HALF] * 3, 1e-9)
    p, qq = at_tank(np.array([4.0, 8.0, 12.0]), np.full(3, deep))
    ck.limit(f"{name}: the far end r -> 0 of the tank is T = pi/2", np.tan(p) * np.tan(qq), [1.0] * 3, 4e-3)
    ck.limit(f"{name}: the labels differ by a constant at r -> 0, up to r^(3/2)", (grow[2] - grow[1]) / (grow[1] - grow[0]), 2 ** -1.5, 2e-2)
    ck.finite(f"{name}: the Kretschmann scalar is finite on the tank's horizon",
              planes["tank"].kretschmann(np.zeros(3), np.array([TANK_HORIZON - 1e-3, TANK_HORIZON, TANK_HORIZON + 1e-3])))
    ck.limit(f"{name}: the Kretschmann scalar vanishes toward r = 0", planes["tank"].kretschmann(np.zeros(1), np.array([1e-3])), [0.0], 1e-6)
    ck.diverges(f"{name}: the Kretschmann scalar diverges at h = 2H/3", planes["flat_bottom"].kretschmann(0.0, 2 / 3 + 1e-3),
                planes["flat_bottom"].kretschmann(0.0, 2 / 3 + 1e-4))
    p, qq = at_flat(np.array([-3.0, 0.0, 3.0]), np.full(3, 2 / 3 + 1e-12))
    ck.limit(f"{name}: the circles h = 2H/3 are X = 0", qq - p, [0] * 3, 1e-5)

    t_all = cf.spread(-np.inf, np.inf, 900, 9)
    views = []
    # The ring.
    box = [-PI - 0.45, PI + 0.45, -PI - 0.45, PI + 0.45]
    whole = [[0, -PI], [PI, 0], [0, PI], [-PI, 0]]
    for system, chart in (("ring", at_ring), ("ring_static", at_ring_static)):
        v = cf.View(system, "The ring", box, system)
        v.fill("region", whole)
        v.fill("cover", whole)
        for a in (-1.2, -0.6, 0.0, 0.6, 1.2, HALF + 0.4, HALF + 1.0, PI, 3 * HALF - 1.0, 3 * HALF - 0.4):
            v.curve("r", *at_ring(t_all, np.full_like(t_all, a)))
        parts = ([np.concatenate([-HALF + np.geomspace(1e-9, HALF, 500), HALF - np.geomspace(1e-9, HALF, 500)[::-1]]),
                  np.concatenate([HALF + np.geomspace(1e-9, HALF, 500), 3 * HALF - np.geomspace(1e-9, HALF, 500)[::-1]])])
        if system == "ring":
            parts = [np.concatenate([parts[0], [HALF], parts[1]])]
        for a in parts:
            for tt in (-4, -2, -1, 0, 1, 2, 4):
                v.curve("t", *chart(np.full_like(a, float(tt)), a))
        v.line("horizon", [[[HALF, -HALF], [-HALF, HALF]]])
        v.line("event", [[[0, -PI], [-PI, 0]], [[PI, 0], [0, PI]]])
        v.line("chartedge", [[[0, -PI], [PI, 0]], [[-PI, 0], [0, PI]]])
        v.label_xt([-HALF, -0.5], "slow", cls="region")
        v.label_xt([HALF, 0.5], "fast", cls="region")
        v.legend("horizon", "the black hole horizon $\\theta = \\pi/2$")
        v.legend("event", "the white hole horizon $\\theta = -\\pi/2$, one line drawn twice")
        v.legend("chartedge", "$t \\to \\pm\\infty$")
        v.legend("cover", "one turn of the ring")
        v.legend("r", "$\\theta$ constant")
        v.legend("t", ("$t$" if system == "ring" else "$\\tau$") + " constant")
        tt, a = ring_moment()
        v.slice(moment_ring, [at_ring(tt, a)], label="$\\tau = 0$")
        v.set(settings=RING_SETTINGS)
        views.append(v)

    # The drains: the sink and the tank.
    outside = [[0, 0], [HALF, -HALF], [PI, 0], [HALF, HALF], [-HALF, HALF]]
    for system, chart, inner, far in (("sink", at_sink, 0.0, np.inf), ("tank", at_tank, 0.0, np.inf)):
        v = cf.View(system, "The sink" if system == "sink" else "The tank", [-HALF - 0.4, PI + 0.5, -HALF - 0.4, HALF + 0.4], system)
        v.fill("region", outside)
        if system == "sink":
            out, back = chart(t_all, np.full_like(t_all, 2.0)), chart(t_all[::-1], np.full_like(t_all, 1.0))
            v.fill("cover", [cf.point(a, b) for a, b in zip(np.concatenate([out[0], back[0]])[::6], np.concatenate([out[1], back[1]])[::6])])
            for a in (1.0, 1.25, 1.4, 1.6, 1.75, 2.0):
                v.curve("r", *chart(t_all, np.full_like(t_all, a)))
            radii = np.linspace(1.0, 2.0, 801)
            times = (-0.6, -0.3, 0.0, 0.3, 0.6)
        else:
            v.fill("cover", outside)
            for a in (0.5, 0.75, 0.95, 1.15, 1.5, 2.0, 3.0):
                v.curve("r", *chart(t_all, np.full_like(t_all, a)))
            radii = np.concatenate([np.geomspace(0.06, 1.0, 400), np.geomspace(1.0, 39.0, 500)[1:]])
            times = (-4, -2, -1, 0, 1, 2, 4)
        for tt in times:
            v.curve("t", *chart(np.full_like(radii, float(tt)), radii))
        v.line("scri", [[[PI, 0], [HALF, HALF]], [[PI, 0], [HALF, -HALF]]])
        v.line("horizon", [[[0, 0], [HALF, HALF]]])
        v.line("chartedge", [[[HALF, -HALF], [-HALF, HALF]]])
        v.line("surface" if system == "sink" else "boundary", [[[-HALF, HALF], [HALF, HALF]]])
        v.label_xt([0, HALF], "$x = 0$" if system == "sink" else "$r \\to 0$", "b", dy=-8)
        v.label_xt([3 * PI / 4, PI / 4], "$\\mathscr{I}^+$", "bl", dx=4, dy=-4)
        v.label_xt([3 * PI / 4, -PI / 4], "$\\mathscr{I}^-$", "tl", dx=4, dy=4)
        v.legend("horizon", "the horizon " + ("$x = 3L/2$" if system == "sink" else "$c^2r^2 = A^2\\gamma$"))
        v.legend("chartedge", "$t \\to -\\infty$")
        if system == "sink":
            v.legend("surface", "the beam that removes the atoms, $x = 0$")
        else:
            v.legend("boundary", "$r \\to 0$, infinitely far")
        v.legend("scri", "null infinity $\\mathscr{I}^\\pm$")
        v.legend("cover", "the rise, $L < x < 2L$" if system == "sink" else "the region of $t$ and $r$")
        v.legend("r", "$x$ constant" if system == "sink" else "$r$ constant")
        v.legend("t", "$t$ constant")
        if system == "tank":
            lo, hi = moment_tank.reach("tank", "r")
            rr = np.linspace(lo, hi, 1200)
            v.slice(moment_tank, [chart(0 * rr, rr)])
        v.set(settings=SINK_SETTINGS if system == "sink" else TANK_SETTINGS)
        views.append(v)

    # The condensate that thins and the channel with a hollow.
    far = np.concatenate([-np.geomspace(1e-6, 39, 500)[::-1], np.geomspace(1e-6, 39, 500)])
    v = cf.View("condensate", "One horizon", box, "condensate")
    v.fill("region", whole)
    v.fill("cover", whole)
    for a in (-3.0, -1.5, -0.6, -0.2, 0.2, 0.6, 1.5, 3.0):
        v.curve("r", *at_condensate(t_all, np.full_like(t_all, a)))
    for tt in (-6, -3, -1, 0, 1, 3, 6):
        v.curve("t", *at_condensate(np.full_like(far, float(tt)), far))
    v.line("horizon", [[[HALF, -HALF], [-HALF, HALF]]])
    v.line("scri", [[[0, -PI], [-PI, 0], [0, PI], [PI, 0]]])
    v.line("chartedge", [[[0, -PI], [PI, 0]]])
    v.label_xt([-HALF, -0.5], "slow", cls="region")
    v.label_xt([HALF, 0.5], "fast", cls="region")
    v.legend("horizon", "the black hole horizon $x = 0$")
    v.legend("chartedge", "$t \\to -\\infty$")
    v.legend("scri", "null infinity")
    v.legend("cover", "the region that $t$ and $x$ cover")
    v.legend("r", "$x$ constant")
    v.legend("t", "$t$ constant")
    v.set(settings="$\\beta = 1$, in units of $\\ell$.", input=CONDENSATE_INPUT)
    views.append(v)

    v = cf.View("channel", "Two horizons", [-PI - 0.45, 3 * HALF + 0.45, -PI - 0.45, 3 * HALF + 0.45], "channel")
    all_ = [[0, -PI], [3 * HALF, HALF], [HALF, 3 * HALF], [-PI, 0]]
    v.fill("region", all_)
    v.fill("cover", all_)
    for a in (-2.0, -1.2, -0.9, -0.55, -0.25, 0.25, 0.55, 0.9, 1.2, 2.0):
        v.curve("r", *at_channel(t_all, np.full_like(t_all, a)))
    line = np.concatenate([-CHANNEL_AT - np.geomspace(1e-6, 38, 400)[::-1], -CHANNEL_AT + np.geomspace(1e-6, CHANNEL_AT, 200),
                           CHANNEL_AT - np.geomspace(1e-6, CHANNEL_AT, 200)[::-1], CHANNEL_AT + np.geomspace(1e-6, 38, 400)])
    for tt in (-6, -3, -1, 0, 1, 3, 6):
        v.curve("t", *at_channel(np.full_like(line, float(tt)), line))
    v.line("horizon", [[[HALF, -HALF], [-HALF, HALF]]])
    v.line("event", [[[PI, 0], [0, PI]]])
    v.line("scri", [[[0, -PI], [-PI, 0], [-HALF, HALF]], [[PI, 0], [3 * HALF, HALF], [HALF, 3 * HALF]]])
    v.line("chartedge", [[[0, -PI], [PI, 0]], [[-HALF, HALF], [HALF, 3 * HALF]]])
    v.label_xt([-HALF, -0.5], "slow", cls="region")
    v.label_xt([0, HALF], "fast", cls="region")
    v.label_xt([1.9, 1.2], "slow", cls="region")
    v.legend("horizon", "the black hole horizon")
    v.legend("event", "the white hole horizon")
    v.legend("chartedge", "$t \\to \\pm\\infty$")
    v.legend("scri", "null infinity")
    v.legend("cover", "the region that $t$ and $x$ cover")
    v.legend("r", "$x$ constant")
    v.legend("t", "$t$ constant")
    v.set(settings="$\\beta = 3/5$, in units of $\\ell$.", input=CHANNEL_INPUT)
    views.append(v)

    # The flat bottom.
    v = cf.View("flat_bottom", "Flat bottom", [-0.75, PI + 0.5, -PI - 0.4, PI + 0.4], "flat_bottom")
    half = [[0, -PI], [PI, 0], [0, PI]]
    v.fill("region", half)
    v.fill("cover", half)
    for h in (0.72, 0.8, 0.88, 0.94, 0.975):
        v.curve("r", *at_flat(t_all, np.full_like(t_all, h)))
    h = flat_depth(np.linspace(1e-6, 0.9994, 900))
    for tt in (-12, -6, -3, 0, 3, 6, 12):
        v.curve("t", *at_flat(np.full_like(h, float(tt)), h))
    v.line("scri", [[[0, -PI], [PI, 0], [0, PI]]])
    v.line("singular", [[[0, -PI], [0, PI]]], zig=True)
    v.label_xt([0, 1.0], "$h = 2H/3$", "r", "small", dx=-10)
    v.label_xt([HALF, HALF], "$\\mathscr{I}^+$", "bl", dx=4, dy=-4)
    v.label_xt([HALF, -HALF], "$\\mathscr{I}^-$", "tl", dx=4, dy=4)
    v.legend("singular", "the circles $h = 2H/3$, where the curvature is infinite")
    v.legend("scri", "null infinity $\\mathscr{I}^\\pm$")
    v.legend("cover", "the region that $t$ and $h$ cover")
    v.legend("r", "$h$ constant")
    v.legend("t", "$t$ constant")
    v.set(settings="$A < 0$, in units of $|A|/c$ and $H$.")
    views.append(v)
    order = {"ring": 0, "ring_static": 1, "sink": 2, "condensate": 3, "channel": 4, "tank": 5, "flat_bottom": 6}
    return sorted(views, key=lambda v: order[v.d["id"]])


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


# The stored scalars of each chart against its own coordinate. On a line K = R^2, so the Kretschmann scalar of the ring and
# of the sink has the zeros of R.
LINEAR = lambda lo, hi: {"kind": "linear", "from": lo, "to": hi}  # noqa: E731
LOG = lambda lo, hi: {"kind": "log", "from": lo, "to": hi}  # noqa: E731
RING_TEXT = ["The Kretschmann scalar $K$ and the Ricci scalar $R^\\mu{}_\\mu$ of the ring against $\\theta$, with the horizons at "
             "$\\pm\\pi/2$ marked. In two dimensions $K$ is the square of the Ricci scalar.",
             "The Ricci scalar is $-17/R^2$ where the flow is fastest, $\\theta = \\pm\\pi$, and positive for $|\\theta| < 2.56$."]
CURVES = {                                       # system: (coordinate, parameters, functions, unit, axis, within, K, R, marks, ...)
    "ring": ("\\theta", {"beta": 1.0, "b": 0.5, "R": 1.0}, None, "R", ("$\\theta$", -PI, PI), (-PI, PI),
             LINEAR(0.0, 300.0), LINEAR(-20.0, 5.0), (-HALF, HALF), RING_TEXT, RING_SETTINGS, "Linear scales."),
    "ring_static": ("\\theta", {"beta": 1.0, "b": 0.5, "R": 1.0}, None, "R", ("$\\theta$", -PI, PI), (-PI, PI),
                    LINEAR(0.0, 300.0), LINEAR(-20.0, 5.0), (-HALF, HALF), RING_TEXT, RING_SETTINGS, "Linear scales."),
    "sink": ("x", {"beta": 27 / 8, "sigma": 2.0, "L": 1.0, "epsilon": 1.0}, None, "L", ("$x/L$", 1.0, 2.0), (1.0, 2.0),
             LOG(1.0, 1e5), LOG(1.0, 1e3), (1.5,),
             ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the sink, in the rise of the speed of sound ($\\beta = 27/8$, $\\sigma = 2$, "
              "$\\epsilon = L$) against $x$, with the horizon marked. In two dimensions $K = R^2$.",
              "The Ricci scalar is $24\\beta^2/(L^2s^8)$, greatest at the fast end."], SINK_SETTINGS, "Logarithmic scales."),
    "condensate": ("x", {"beta": 1.0}, {"X": CONDENSATE_X}, "\\ell", ("$x/\\ell$", -4.0, 4.0), (-4.0, 4.0),
                   LINEAR(0.0, 12.0), LINEAR(-2.0, 1.5), (0.0,),
                   ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the condensate that thins to the right ($\\beta = 1$) against "
                    "$x$, with the horizon marked. Both vanish far from the step.",
                    "The Ricci scalar is positive at the horizon and negative in the fast part past $x = 0.39\\,\\ell$."],
                   "$\\beta = 1$, in units of $\\ell$.", "Linear scales."),
    "channel": ("x", {"beta": 0.6, "H": 1.0}, {"h": CHANNEL_H}, "\\ell", ("$x/\\ell$", -3.0, 3.0), (-3.0, 3.0),
                LINEAR(0.0, 450.0), LINEAR(-15.0, 5.0), (-CHANNEL_AT, CHANNEL_AT),
                ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the channel with a hollow in its depth ($\\beta = 3/5$) against "
                 "$x$, with the two horizons marked.",
                 "The Ricci scalar is $-12/\\ell^2$ where the water is shallowest, $x = 0$, and positive at both horizons."],
                "$\\beta = 3/5$, in units of $\\ell$.", "Linear scales."),
    "tank": ("r", {"A": -1.0, "B": math.sqrt(3), "H": 0.125}, None, "(|A|/c)", ("$c\\,r/|A|$", 0.0, 4.0), (0.05, 4.0),
             LOG(1e-3, 1e4), LOG(1e-2, 1e2), (TANK_HORIZON,),
             ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the tank against $r$, with the horizon marked. "
              "Both are finite at every $r$ and vanish at the drain.",
              "The Ricci scalar is greatest near the shortest circle of the moment $t = 0$, inside the horizon."],
             TANK_SETTINGS, "Logarithmic scales, cut near the drain."),
    "flat_bottom": ("h", {"A": -1.0, "H": 1.0}, None, "(|A|/c)", ("$h/H$", 2 / 3, 1.0), (2 / 3 + 1e-3, 0.999),
                    LOG(1e-6, 1e8), LOG(1e-4, 1e4), (),
                    ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of water running straight to a drain over a flat bottom ($A < 0$) "
                     "against its depth $h$. Both grow without bound toward $h = 2H/3$.",
                     "The Ricci scalar is positive at every depth and vanishes as $h \\to H$, infinitely far from the drain."],
                    "$A < 0$, in units of $|A|/c$ and $H$.", "Logarithmic scales, cut near $2H/3$ and $H$."),
}


def curvature_views(ck, src, cv):
    name = METRIC
    views = []
    for system, (coordinate, params, functions, unit, (label, lo, hi), within, K_scale, R_scale, marks, caption, settings, clip) in CURVES.items():
        K, R = (cv.nr_published(src, METRIC, system, field, [coordinate.replace("\\", "")], list(params), functions=functions)
                for field in ("kretschmann", "ricci_scalar"))
        ricci = "R^\\mu{}_\\mu" if system.startswith("ring") else "R"
        panels = [{"id": "K", "name": f"$K\\,{unit}^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
                  {"id": "R", "name": f"${ricci}\\,{unit}^2$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]
        cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
        height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
        x_axis = cv.axis(label, lo, hi)
        curves = (cv.line_curves(ck, f"{name} {system}", "K", "K", K, coordinate, x_axis, K_scale, height["K"], params, list(within))
                  + cv.line_curves(ck, f"{name} {system}", "R", "R", R, coordinate, x_axis, R_scale, height["R"], params, list(within)))
        legend = [["line", "K", "$K$"], ["line", "R", f"${ricci}$"]]
        if marks:
            legend.append(["line", "horizon", "the horizon" if len(marks) == 1 else "the horizons"])
        views.append({"id": system, "label": {"ring": "The ring", "ring_static": "The ring"}.get(system, "Curvature"), "kind": "line",
                      "system": system, "x": x_axis, "panels": panels, "curves": curves,
                      "marks": [{"class": "horizon", "x": x} for x in marks], "legend": legend, "caption": caption,
                      "ricci_sentences": [[1, 0]],
                      "per_scalar": cv.scalar_clips(*(scale_words(s) for s in (K_scale, R_scale))),
                      "settings": settings, "clip": clip, **({"input": {"condensate": CONDENSATE_INPUT, "channel": CHANNEL_INPUT}[system]}
                                                            if functions else {})})
        values = list(params.values())
        grid = np.linspace(*within, 4001)
        k, r = K(grid, *values), R(grid, *values)
        if system in ("ring", "ring_static", "sink"):
            ck(f"{name} {system}: K = R^2", bool(np.allclose(k, r * r, rtol=1e-10, atol=1e-12)))
        if system == "ring":
            at = grid[1:][(r[:-1] < 0) != (r[1:] < 0)]
            ck(f"{name} ring: R = -17 at theta = pi and changes sign at theta = 2.56 and -2.56", abs(float(R(np.array([PI]), *values)[0]) + 17) < 1e-10
               and at.size == 2 and bool(np.allclose(np.abs(at), 2.56, atol=5e-3)))
        if system == "condensate":
            at = grid[1:][(r[:-1] > 0) & (r[1:] <= 0)]
            ck(f"{name} condensate: R is positive at the horizon and changes sign once, at 0.39", at.size == 1 and abs(at[0] - 0.39) < 5e-3 and
               float(R(np.array([0.0]), *values)[0]) > 0)
        if system == "channel":
            ck(f"{name} channel: R = -12 at x = 0 and positive at both horizons", abs(float(R(np.array([0.0]), *values)[0]) + 12) < 1e-10 and
               bool(np.all(R(np.array([-CHANNEL_AT, CHANNEL_AT]), *values) > 0)))
        if system == "tank":
            ck(f"{name} tank: R is positive, greatest inside the horizon within a hundredth of the shortest circle, and vanishes at the drain",
               bool(np.all(r > 0)) and abs(grid[np.argmax(r)] - TANK_THROAT) < 1e-2 and float(R(np.array([1e-3]), *values)[0]) < 1e-4)
        if system == "flat_bottom":
            ck(f"{name} flat bottom: R is positive and grows as (3h - 2H)^-3", bool(np.all(r > 0)) and
               abs(math.log10(float(R(np.array([2 / 3 + 1e-5]), *values)[0] / R(np.array([2 / 3 + 1e-4]), *values)[0])) - 3) < 1e-2)
        if system == "sink":
            ck(f"{name} sink: R = 24 beta^2/s^8", bool(np.allclose(r, 24 * BETA_SINK ** 2 / grid ** 8, rtol=1e-12)))
    return views


def scale_words(scale):
    def power(v):
        k = math.log10(v)
        return f"10^{{{round(k)}}}" if abs(k - round(k)) < 1e-9 and v not in (1.0, 10.0) else f"{v:g}"
    if scale["kind"] == "log":
        return f"Logarithmic, ${power(scale['from'])}$ to ${power(scale['to'])}$."
    return f"Linear, ${scale['from']:g}$ to ${scale['to']:g}$."
