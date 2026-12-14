"""The drawings of the self tuning walls, in units of the proper distance l from the wall to each
naked singularity of the symmetric wall.

The symmetric wall is drawn at l = 1, so f = 1 - |y| on -1 < y < 1, and its conformally flat chart at
the same member, z_s = 4/3. On the plane of t and y the rays keep ct -+ Z(y), with
Z(y) = int_0^y f^{-1/4} dy = sgn(y)(4/3)(1 - f^{3/4}), which is z of the conformally flat chart.
The two distances are drawn at l_1 = 1 and l_2 = 2, where Z(y) is (4 l_1/3)(1 - f^{3/4}) for y > 0 and
-(4 l_2/3)(1 - f^{3/4}) for y < 0. The moving singularities are drawn at z_s = 4/3 and gamma = 3c/8,
so that they close on the wall at speed c/2 and meet it at ct = 8/3; the plane of t and z is
conformally flat, so its rays keep ct -+ z. The wall with a negative cosmological constant is drawn
at l = 1 and omega = 2, and its rays keep ct -+ Z(y) with Z(y) = int_0^y F^{-1/4} dy, a quadrature.

The slice t = 0 of the proper chart is embedded with x_1 rolled up with period 2 pi l, so that each
circle has radius f^{1/4}; the circles shrink faster than the distance across them once
f < 4^{-4/3}, so the surface is drawn out to |y| = 1 - 4^{-4/3} = 0.843. self_tuning_walls.md beside
this file records each choice.
"""
import math

import numpy as np
from scipy import integrate

METRIC = "self_tuning_walls"
ZS = 4 / 3                                  # z_s for l = 1
GAMMA = 3 / 8                               # gamma in units of c/l
L1, L2 = 1.0, 2.0                           # the two distances drawn
OMEGA = 2.0                                 # omega in units of 1/l
REACH = 1 - 4 ** (-4 / 3)                   # |y| out to which the slice embeds in flat space
FIXED = {"x_1": "0", "x_2": "0", "x_3": "0"}
PROPER_PARAMS = {"ell": "1"}
CONFORMAL_PARAMS = {"z_s": "4/3"}
TWO_PARAMS = {"ell_1": "1", "ell_2": "2"}
MOVING_PARAMS = {"z_s": "4/3", "gamma": "3/8"}
ADS_PARAMS = {"ell": "1", "omega": "2"}
WALL = "the wall"


def Z(y):
    """The conformal distance from the symmetric wall, int_0^y f^{-1/4} dy, odd in y."""
    y = np.asarray(y, dtype=float)
    return np.sign(y) * (4 / 3) * (1 - (1 - np.abs(y)) ** 0.75)


def Z_two(y):
    """The conformal distance from the wall of the two distances l_1 = 1 and l_2 = 2."""
    y = np.asarray(y, dtype=float)
    f = np.where(y > 0, 1 - y / L1, 1 + y / L2)
    return np.where(y > 0, 4 * L1 / 3, -4 * L2 / 3) * (1 - f ** 0.75)


def _ads_integrand(s):
    return (math.sinh(OMEGA) / math.sinh(OMEGA * (1 - s))) ** 0.25


def _ads_distance(y):
    """int_0^|y| F^{-1/4} ds at l = 1, omega = 2, with s = 1 - w^4 near the singularity, where the
    integrand grows as (1 - s)^{-1/4}, so that the quadrature meets no infinity."""
    a = abs(float(y))
    if a <= 0.5:
        return integrate.quad(_ads_integrand, 0.0, a, epsabs=1e-13, epsrel=1e-13)[0]
    head = integrate.quad(_ads_integrand, 0.0, 0.5, epsabs=1e-13, epsrel=1e-13)[0]
    lo, hi = (1 - a) ** 0.25, 0.5 ** 0.25
    tail = integrate.quad(lambda w: _ads_integrand(1 - w ** 4) * 4 * w ** 3, lo, hi, epsabs=1e-13, epsrel=1e-13)[0]
    return head + tail


_GRID = np.linspace(0.0, 1.0, 4001)
_TABLE = np.array([_ads_distance(y) for y in _GRID])
ZA_EDGE = float(_TABLE[-1])                 # Z at the singularity, finite


def Z_ads(y):
    """The conformal distance from the wall with a negative cosmological constant, odd in y: a
    quadrature on a table in |y| and cubic interpolation between its points, exact at each one."""
    y = np.asarray(y, dtype=float)
    a = np.clip(np.abs(y), 0.0, 1.0)
    from scipy.interpolate import CubicSpline
    global _SPLINE
    try:
        spline = _SPLINE
    except NameError:
        spline = _SPLINE = CubicSpline(_GRID, _TABLE)
    return np.sign(y) * spline(a)


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, "proper", "ty", "$t$ and $y$", ("t", "y"), (-1, 1, -1, 1),
                   "$y/\\ell$", "$ct/\\ell$", PROPER_PARAMS, FIXED, families=nr.SIDEWAYS, cones=(6, 7),
                   lines=(("shell", "r", "0", WALL),)),
        nr.Diagram(METRIC, "conformal", "tz", "$t$ and $z$", ("t", "z"), (-ZS, ZS, -ZS, ZS),
                   "$z/\\ell$", "$ct/\\ell$", CONFORMAL_PARAMS, FIXED, families=nr.SIDEWAYS, cones=(6, 7),
                   lines=(("shell", "r", "0", WALL),)),
        nr.Diagram(METRIC, "two_sided", "ty", "$t$ and $y$", ("t", "y"), (-L2, L1, -1.5, 1.5),
                   "$y/\\ell_1$", "$ct/\\ell_1$", TWO_PARAMS, FIXED, families=nr.SIDEWAYS, cones=(6, 7),
                   lines=(("shell", "r", "0", WALL),)),
        nr.Diagram(METRIC, "moving", "tz", "$t$ and $z$", ("t", "z"), (-1.6, 1.6, -0.6, 2.8),
                   "$z/\\ell$", "$ct/\\ell$", MOVING_PARAMS, FIXED, families=nr.SIDEWAYS, cones=(6, 7),
                   lines=(("shell", "r", "0", WALL),)),
        nr.Diagram(METRIC, "negative_cosmological_constant", "ty", "$t$ and $y$", ("t", "y"), (-1, 1, -1, 1),
                   "$y/\\ell$", "$ct/\\ell$", ADS_PARAMS, FIXED, families=nr.SIDEWAYS, cones=(6, 7),
                   lines=(("shell", "r", "0", WALL),)),
    ))
    nr.CAPTIONS[(METRIC, "proper", "ty")] = [
        "The plane of $t$ and $y$ ($x_1 = x_2 = x_3 = 0$), each ray a null geodesic, with the wall at $y = 0$ and "
        "the naked singularities at $y = \\pm\\ell$, toward which the cones narrow as $f^{1/4}$."]
    nr.CAPTIONS[(METRIC, "conformal", "tz")] = [
        "The plane of $t$ and $z$ ($x_1 = x_2 = x_3 = 0$), conformal to the plane of $t$ and $z$ of Minkowski "
        "space, every ray a null geodesic at 45°, between the naked singularities at $z = \\pm z_s$."]
    nr.CAPTIONS[(METRIC, "two_sided", "ty")] = [
        "The plane of $t$ and $y$ ($x_1 = x_2 = x_3 = 0$), each ray a null geodesic, with the wall at $y = 0$ and "
        "the naked singularities at $y = \\ell_1$ and $y = -\\ell_2$ ($\\ell_2 = 2\\ell_1$)."]
    nr.CAPTIONS[(METRIC, "moving", "tz")] = [
        "The plane of $t$ and $z$ ($x_1 = x_2 = x_3 = 0$), every ray a null geodesic at 45°, with the naked "
        "singularities closing on the wall at half the speed of light ($\\gamma = c/(2z_s)$) and meeting it at "
        "$ct = 2z_s$."]
    nr.CAPTIONS[(METRIC, "negative_cosmological_constant", "ty")] = [
        "The plane of $t$ and $y$ ($x_1 = x_2 = x_3 = 0$), each ray a null geodesic, with the wall at $y = 0$ and "
        "the naked singularities at $y = \\pm\\ell$, toward which the cones narrow as $F^{1/4}$ ($\\omega = 2/\\ell$)."]
    nr.CLOSED_FORMS[(METRIC, "proper", "ty")] = (lambda t, y: t + Z(y), lambda t, y: t - Z(y),
                                                 lambda t, y: np.abs(y) < 0.98)
    nr.CLOSED_FORMS[(METRIC, "conformal", "tz")] = (lambda t, z: t + z, lambda t, z: t - z, None)
    nr.CLOSED_FORMS[(METRIC, "two_sided", "ty")] = (lambda t, y: t + Z_two(y), lambda t, y: t - Z_two(y),
                                                    lambda t, y: (y < 0.98 * L1) & (y > -0.98 * L2))
    nr.CLOSED_FORMS[(METRIC, "moving", "tz")] = (lambda t, z: t + z, lambda t, z: t - z, None)
    nr.CLOSED_FORMS[(METRIC, "negative_cosmological_constant", "ty")] = (
        lambda t, y: t + Z_ads(y), lambda t, y: t - Z_ads(y), lambda t, y: np.abs(y) < 0.98)


def register_slices(sl):
    sl.FLAT[(METRIC, "proper", "ty")] = lambda: sl.one(METRIC, lambda m: sl.along(0.0, *m.reach("proper", "y")))
    sl.FLAT[(METRIC, "conformal", "tz")] = lambda: sl.one(METRIC, lambda m: sl.along(0.0, -ZS, ZS))
    sl.FLAT_METRICS.add(METRIC)
    sl.HIDDEN[(METRIC, "two_sided", "ty")] = "another spacetime than the one embedded, the wall with two distances"
    sl.HIDDEN[(METRIC, "moving", "tz")] = "another spacetime than the one embedded, the singularities moving"
    sl.HIDDEN[(METRIC, "negative_cosmological_constant", "ty")] = (
        "another spacetime than the one embedded, the wall with a negative cosmological constant")


# ---------------------------------------------------------------- embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    eb.CAPTIONS[(METRIC, "proper")] = [
        "The surface of $y$ and $x_1$ at $t = 0$ ($x_2 = x_3 = 0$), each circle of radius $\\ell f^{1/4}$, widest on "
        "the wall at $y = 0$ and drawn out to $|y| = 0.84\\ell$."]


def embedding(eb, ck, src):
    """The slice t = 0 of the proper chart drawn, x_2 = x_3 = 0, with x_1 rolled up with period 2 pi l,
    so that each circle has radius f^{1/4}. Across a circle the distance is dy and the radius falls by
    f^{-3/4} dy/4, so the slice lies in flat space where f^{-3/4}/4 <= 1, out to |y| = 1 - 4^{-4/3}, and
    stops there on each side. The two sides meet on the wall at y = 0, where the slope of the profile
    changes sign."""
    name = "self tuning walls"
    fixed_at = {"t": 0, "x_2": 0, "x_3": 0}
    sl = eb.Slice(src, METRIC, "proper", "y", "x_1", fixed_at, PROPER_PARAMS)
    size = 2.5
    stop = "$|y| = 0.84\\ell$, where the radius of a circle falls as fast as $|y|$ grows"
    near = eb.Piece("near", "sheet", sl, -REACH, 0.0, 0.0, 1,
                    (("stops", stop), ("crease", "the wall at $y = 0$, where the two sides meet")),
                    [(-0.5, "r", None), (0.0, "surface", None)], size)
    near.z = near.z - float(near.z[-1])
    far = eb.Piece("far", "sheet2", sl, 0.0, REACH, 0.0, 1,
                   (("crease", "the wall at $y = 0$"), ("stops", stop)),
                   [(0.5, "r2", None)], size)
    ck.add(f"{name}, the two sides meet at the wall: one point",
           float(np.max(np.abs(np.array(near.at(0.0)) - far.at(0.0)))), eb.JOIN)
    for piece in (near, far):
        ck.isometry(f"{name}, {piece.id}", piece)
        ck.radius(f"{name}, {piece.id}: rho = f^(1/4)", piece, lambda y: (1 - abs(y)) ** 0.25, size)
    surface = eb.Surface([near, far])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(0.0), "$y = 0$")
    fig.legend("fill", "cover", "the side $y < 0$")
    fig.legend("line", "surface", "the wall")
    fig.legend("line", "r", "$y = -\\ell/2$")
    fig.legend("line", "r2", "$y = \\ell/2$")
    fig.legend("line", "meridian", "$x_1$ constant")
    return [eb.view("proper", "Symmetric Wall", "$\\ell$", [surface], fig.done(),
                    settings="$x_1$ rolled up with period $2\\pi\\ell$.")]


# ---------------------------------------------------------------- conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal(cf, ck, src)
    cf.CAPTIONS[(METRIC, "proper")] = [
        "The plane of $t$ and $y$ ($x_1 = x_2 = x_3 = 0$), each point a flat 3-space, a strip from $i^-$ to $i^+$ "
        "with the wall down its middle and a timelike naked singularity on each edge."]
    cf.CAPTIONS[(METRIC, "conformal")] = [
        "The plane of $t$ and $z$ ($x_1 = x_2 = x_3 = 0$), each point a flat 3-space, a strip from $i^-$ to $i^+$ "
        "with the wall down its middle and the naked singularities at $z = \\pm z_s$."]
    cf.CAPTIONS[(METRIC, "two_sided")] = [
        "The plane of $t$ and $y$ ($x_1 = x_2 = x_3 = 0$), each point a flat 3-space, a strip from $i^-$ to $i^+$ "
        "with the wall off its middle, twice as far from the singularity at $y = -\\ell_2$ as from the one at "
        "$y = \\ell_1$."]
    cf.CAPTIONS[(METRIC, "moving")] = [
        "The plane of $t$ and $z$ ($x_1 = x_2 = x_3 = 0$), each point a flat 3-space, between the two naked "
        "singularities, which leave $i^-$ and meet on the wall at $ct = 2z_s$."]
    cf.CAPTIONS[(METRIC, "negative_cosmological_constant")] = [
        "The plane of $t$ and $y$ ($x_1 = x_2 = x_3 = 0$), each point a flat 3-space, a strip from $i^-$ to $i^+$ "
        "with the wall down its middle and a timelike naked singularity on each edge."]


def _strip(cf, lo, hi, S):
    """The polygon in X and T between the lines of constant x = lo and x = hi under Minkowski's maps,
    over the times S."""
    right = np.array(cf.xt(*cf.mink_pq(S, np.full_like(S, hi)))).T
    left = np.array(cf.xt(*cf.mink_pq(S, np.full_like(S, lo)))).T
    return [list(map(float, P)) for P in right] + [list(map(float, P)) for P in left[::-1]]


def conformal(cf, ck, src):
    """Five views, in units of l, each by Minkowski's maps p, q = arctan(T -+ X) of a pair in which the
    plane is conformally flat. On the plane of t and y of the symmetric wall the metric is
    f^{1/2}(-c^2dt^2 + dZ^2), Z = sgn(y)(4/3)(1 - f^{3/4}) finite at the singularities, so the drawing is
    the strip |Z| < 4/3 from i^- to i^+, its edges the singularities and its axis the wall; the
    conformally flat chart is the same strip with Z = z. The two distances fill the strip
    -8/3 < Z < 4/3, and the wall with a negative cosmological constant the strip |Z| < Z(1), a
    quadrature. The moving singularities are the lines |z| = z_s - gamma z_s ct/c, timelike at speed
    c/2, so the plane between them runs from i^- to the event where they meet on the wall. Every map is
    checked against the published metric, the Kretschmann scalar to diverge at each singularity and
    to stay finite on the wall."""
    PI = cf.PI
    pr = cf.Plane(src, METRIC, "proper", ("t", "y"), FIXED, PROPER_PARAMS)
    co = cf.Plane(src, METRIC, "conformal", ("t", "z"), FIXED, CONFORMAL_PARAMS)
    tw = cf.Plane(src, METRIC, "two_sided", ("t", "y"), FIXED, TWO_PARAMS)
    mo = cf.Plane(src, METRIC, "moving", ("t", "z"), FIXED, MOVING_PARAMS)
    ad = cf.Plane(src, METRIC, "negative_cosmological_constant", ("t", "y"), FIXED, ADS_PARAMS)

    def proper(t, y):
        return cf.mink_pq(t, Z(y))

    def flat(t, z):
        return cf.mink_pq(t, z)

    def two(t, y):
        return cf.mink_pq(t, Z_two(y))

    def ads(t, y):
        return cf.mink_pq(t, Z_ads(y))

    future = lambda t, x: (1, 0)  # noqa: E731
    name = "self tuning walls"
    for side, sign in (("y < 0", -1), ("y > 0", 1)):
        ck.chart(f"{name}, proper, {side}", pr, proper, ck.uniform(-4, 4), sign * ck.uniform(0.001, 0.999), future)
        ck.chart(f"{name}, conformal, {side}", co, flat, ck.uniform(-4, 4), sign * ck.uniform(0.001, ZS - 0.001),
                 future)
        ck.chart(f"{name}, negative cosmological constant, {side}", ad, ads, ck.uniform(-4, 4),
                 sign * ck.uniform(0.001, 0.999), future)
    ck.chart(f"{name}, two distances, y > 0", tw, two, ck.uniform(-4, 4), ck.uniform(0.001, L1 - 0.001), future)
    ck.chart(f"{name}, two distances, y < 0", tw, two, ck.uniform(-4, 4), -ck.uniform(0.001, L2 - 0.001), future)
    times = ck.uniform(-0.5, 2.0, 40)
    lanes = ck.uniform(0.05, 0.95, 40)
    ck.chart(f"{name}, moving, z > 0", mo, flat, times, lanes * ZS * (1 - GAMMA * times), future)
    ck.chart(f"{name}, moving, z < 0", mo, flat, times, -lanes * ZS * (1 - GAMMA * times), future)
    ck.limit(f"{name}: the conformal distance to the singularity is 4l/3", float(Z(1.0)), ZS, 1e-12)
    times = ck.uniform(-3, 3, 40)
    for plane, label, edges in ((pr, "proper", (-1.0, 1.0)), (tw, "two distances", (-L2, L1)),
                                (ad, "negative cosmological constant", (-1.0, 1.0))):
        ck.finite(f"{name}: the curvature is finite beside the wall, {label}",
                  np.concatenate([plane.kretschmann(times, np.full(40, y)) for y in (-1e-6, 1e-6)]))
        for edge in edges:
            ck.diverges(f"{name}: the {label} wall is singular at y = {edge:g}",
                        plane.kretschmann(times, np.full(40, edge * 0.99)),
                        plane.kretschmann(times, np.full(40, edge * 0.9999)))
    ck.diverges(f"{name}: the conformally flat chart is singular at z = z_s",
                co.kretschmann(times, np.full(40, ZS * 0.99)), co.kretschmann(times, np.full(40, ZS * 0.9999)))
    at = ck.uniform(-0.5, 2.0, 40)
    ck.diverges(f"{name}: the moving chart is singular where u = 0",
                mo.kretschmann(at, 0.99 * ZS * (1 - GAMMA * at)), mo.kretschmann(at, 0.9999 * ZS * (1 - GAMMA * at)))

    S = cf.spread(-np.inf, np.inf, 600, 10)
    labels = (((0, PI), "$i^+$", "b", -6), ((0, -PI), "$i^-$", "t", 6))

    def ends(v, which=labels):
        for point, text, anchor, dy in which:
            v.layers.append({"kind": "point", "class": "infinity", "at": [round(point[0], 4), round(point[1], 4)]})
            v.label_xt(point, text, anchor, dy=dy)

    def strip_view(vid, label, mapping, lo, hi, zlo, zhi, grid, legend_r, settings):
        """The strip between the singularities at lo and hi, whose conformal distances are zlo and zhi."""
        v = cf.View(vid, label, [-2.6, 2.6, -PI - 0.25, PI + 0.25], vid)
        strip = _strip(cf, zlo, zhi, S)
        v.fill("region", strip)
        v.fill("cover", strip)
        cf.grid(v, "r", lambda c, s: mapping(s, c), grid, S)
        for t0 in (-2, -1, 0, 1, 2):
            span = np.linspace(lo, hi, 801)[1:-1]
            v.curve("t", *mapping(np.full_like(span, t0), span))
        for x in (zlo, zhi):
            v.curve("singular", *flat(S, np.full_like(S, x)))
        v.curve("surface", *mapping(S, np.zeros_like(S)))
        ends(v)
        v.legend("cover", "the two sides of the wall")
        v.legend("singular", "the naked singularities")
        v.legend("surface", "the wall")
        v.legend("r", legend_r)
        v.legend("t", "$ct$ constant")
        if settings:
            v.set(settings=settings)
        return v

    views = [
        strip_view("proper", "Symmetric Wall", proper, -1.0, 1.0, -ZS, ZS, (-0.5, 0.5),
                   "$y = \\pm\\ell/2$", None),
        strip_view("conformal", "Conformally Flat", flat, -ZS, ZS, -ZS, ZS, (-ZS / 2, ZS / 2),
                   "$z = \\pm 2\\ell/3$", "$z_s = 4\\ell/3$."),
        strip_view("two_sided", "Two Distances", two, -L2, L1, -4 * L2 / 3, 4 * L1 / 3, (-L2 / 2, L1 / 2),
                   "$y = -\\ell_2/2$ and $y = \\ell_1/2$", "$\\ell_2 = 2\\ell_1$."),
    ]

    # The moving singularities: the plane between the lines |z| = z_s(1 - gamma t), from i^- to their meeting.
    v = cf.View("moving", "Moving Singularities", [-2.6, 2.6, -PI - 0.25, PI + 0.25], "moving")
    meet = 1 / GAMMA
    T = cf.spread(-np.inf, meet, 600, 10)
    right = np.array(cf.xt(*flat(T, ZS * (1 - GAMMA * T)))).T
    left = np.array(cf.xt(*flat(T, -ZS * (1 - GAMMA * T)))).T
    wedge = [list(map(float, P)) for P in right] + [list(map(float, P)) for P in left[::-1]]
    v.fill("region", wedge)
    v.fill("cover", wedge)
    for frac in (-0.5, 0.5):
        v.curve("r", *flat(T, frac * ZS * (1 - GAMMA * T)))
    for t0 in (-2, -1, 0, 1, 2):
        half = ZS * (1 - GAMMA * t0)
        span = np.linspace(-half, half, 801)[1:-1]
        v.curve("t", *flat(np.full_like(span, t0), span))
    v.curve("singular", *flat(T, ZS * (1 - GAMMA * T)))
    v.curve("singular", *flat(T, -ZS * (1 - GAMMA * T)))
    v.curve("surface", *flat(T, np.zeros_like(T)))
    ends(v, labels[1:])
    v.legend("cover", "the two sides of the wall")
    v.legend("singular", "the naked singularities")
    v.legend("surface", "the wall")
    v.legend("r", "halfway to a singularity")
    v.legend("t", "$ct$ constant")
    v.set(settings="$\\gamma = c/(2z_s)$.")
    views.append(v)

    views.append(strip_view("negative_cosmological_constant", "Negative Cosmological Constant", ads, -1.0, 1.0,
                            -ZA_EDGE, ZA_EDGE, (-0.5, 0.5), "$y = \\pm\\ell/2$", "$\\omega = 2/\\ell$."))

    moment, = cf.slices.moments(METRIC, "proper")
    lo, hi = moment.reach("proper", "y")
    y = np.linspace(lo, hi, 601)
    views[0].slice(moment, [proper(np.zeros_like(y), y)])
    z = np.linspace(-ZS, ZS, 601)
    views[1].slice(moment, [flat(np.zeros_like(z), z)])
    return views


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def curvature(cv, ck, src):
    """K across the wall from the stored scalars of the proper chart at l = 1, K = 21/(32 f^4) off the
    wall, which grows without bound at both singularities, and of the wall with a negative cosmological
    constant at l = 1 and omega = 2, K = omega^4(21 C^4 - 48 C^2 + 32)/32. The Ricci scalar of every
    chart holds the delta on the wall, which no sampled curve can draw, so it has no panel."""
    Kp = cv.Published(src, METRIC, "proper", "kretschmann", ["y"], ["ell"])
    Ka = cv.Published(src, METRIC, "negative_cosmological_constant", "kretschmann", ["y"], ["ell", "omega"])
    x_axis = cv.axis("$y/\\ell$", -0.95, 0.95)
    K_scale = {"kind": "log", "from": 1e-1, "to": 1e6}
    panels = [{"id": "K", "name": "$K\\,\\ell^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)}]
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    height = cv.PLOT_W / 2
    curves = (cv.line_curves(ck, METRIC, "K", "K", Kp, "y", x_axis, K_scale, height, {"ell": 1.0})
              + cv.line_curves(ck, METRIC, "K", "reference", Ka, "y", x_axis, K_scale, height,
                               {"ell": 1.0, "omega": OMEGA}))
    ys = np.linspace(-0.95, 0.95, cv.SAMPLES)
    name = "self tuning walls"
    K = Kp(ys, 1.0)
    ck(f"{name}: K = 21/(32 f^4) at every sample", bool(np.allclose(K, 21 / (32 * (1 - np.abs(ys)) ** 4), rtol=1e-12)))
    ck(f"{name}: K is even in y and least on the wall", bool(np.allclose(K, K[::-1], rtol=1e-12))
       and abs(float(Kp(np.array([1e-12]), 1.0)[0]) - 21 / 32) < 1e-9)
    C = 1 / np.tanh(OMEGA * (1 - np.abs(ys)))
    ck(f"{name}: the negative cosmological constant's K is omega^4(21C^4 - 48C^2 + 32)/32",
       bool(np.allclose(Ka(ys, 1.0, OMEGA), OMEGA ** 4 * (21 * C ** 4 - 48 * C ** 2 + 32) / 32, rtol=1e-10)))
    legend = [["line", "K", "$\\omega = 0$"], ["line", "reference", "$\\omega = 2/\\ell$"]]
    return [{
        "id": "across", "label": "Across the Wall", "kind": "line", "system": "proper", "x": x_axis,
        "panels": panels, "curves": curves, "marks": [], "legend": legend,
        "caption": ["The Kretschmann scalar $K$ across the wall at $y = 0$, with no cosmological constant and "
                    "with a negative one ($\\omega = 2/\\ell$), growing as $(\\ell - |y|)^{-4}$ toward both naked "
                    "singularities."],
        "settings": "$|y| \\le 0.95\\ell$.",
        "clip": "$K$ logarithmic.",
    }]
