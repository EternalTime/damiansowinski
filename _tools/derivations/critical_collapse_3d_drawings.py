"""The drawings of Garfinkle's critical collapse in three dimensions, every one of his metric at n = 4, the member
that agrees with the simulated collapse inside the light cone, in units of ell, and of the null solution of Clement
and Fabbri at p = 8/15, the exponent that joins it to n = 4.

With v the second null coordinate, v = ell w^{2n} inside the light cone, the circles have the radius -(u + v)/2, so
X = -(u + y)/2 and T = (u - y)/2 with y = sign(w) ell |w|^{2n} put the centre on X = 0, the light cone on T = -X, and
the circles of no length on T = 0: the whole continuation is one quadrant of a flat plane, which the conformal
diagram draws. The embedding diagram is the moment t = const inside the light cone, whose circles have the radius r
and whose profile climbs at z'^2 = f - 1, with f >= 1 since (sigma + tau)^2 >= 4 sigma tau, and f infinite at the
light cone, where the profile is vertical and finite. critical_collapse_3d.md beside this file records each choice.
"""
import math

import numpy as np

METRIC = "critical_collapse_3d"
N = 4
E = 2 - 1 / N                                    # the exponent of f
P = {"n": N}
PL = {"n": N, "ell": 1}
NULL_P = {"p": "8/15", "ell": 1}
ANGLE = {"theta": "0"}
SETTINGS = "$n = 4$, in units of $\\ell$."
MOMENTS = (-2.0, -1.5, -1.0, -0.5)
STEP = 0.05


def f_of(t, r):
    """f at the time t and the radius r inside the light cone, ell = c = 1."""
    a, b = np.sqrt(r - t), np.sqrt(-t - r)
    return ((a + b) ** 2 / (4 * a * b)) ** E


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    cone, apex, none = "the light cone, an apparent horizon", (("mark", ("0", "0"), "the singularity"),), "circles of no length"
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "garfinkle", "radial", "$u$ and $r$", ("u", "r"), (0, 2.8, -3, 0.2), "$r/\\ell$", "$(u + r)/\\ell$",
                   P, ANGLE, to_display=((0, 1), (1, 1)), tau="u + r", where="-u/2 - r", curves=(("event", "-u/2", cone),),
                   points=apex),
        nr.Diagram(METRIC, "scaling", "radial", "$T$ and $\\rho$", ("T", "\\rho"), (0, 1.2, -1.1, 0.9), "$2\\rho$",
                   "$T + \\rho$", PL, ANGLE, to_display=((0, 2), (1, 1)), tau="T + rho", where="1/2 - rho",
                   lines=(("event", "r", "1/2", cone),)),
        nr.Diagram(METRIC, "double_null", "radial", "$u$ and $v$", ("u", "v"), (0, 2.8, -3, 0.2), "$-(u + v)/2\\ell$",
                   "$(u - v)/2\\ell$", P, ANGLE, to_display=((-0.5, -0.5), (0.5, -0.5)), tau="u - v", where="v",
                   lines=(("event", "r", "0", cone, ("-10", "0")),), points=apex),
        nr.Diagram(METRIC, "regular_null", "radial", "$u$ and $w$", ("u", "w"), (-0.6, 2.4, -2.5, 0.7), "$-(u/\\ell + w)/2$",
                   "$(u/\\ell - w)/2$", PL, ANGLE, to_display=((-0.5, -0.5), (0.5, -0.5)), tau="u - w",
                   where="-u - w**8", lines=(("event", "r", "0", cone, ("-10", "0")),),
                   curves=(("surface", "-(-u)**Rational(1, 8)", none, "signed"),), points=apex),
        nr.Diagram(METRIC, "garfinkle_gundlach", "radial", "$T$ and $x$", ("T", "x"), (-1.15, 1.15, -2, 1.2), "$-x$", "$T - x$",
                   PL, ANGLE, to_display=((0, -1), (1, -1)), tau="T - x", lines=(("surface", "r", "-1", none),)),
        nr.Diagram(METRIC, "time_radius", "radial", "$t$ and $r$", ("t", "r"), (0, 1.6, -3, 0.2), "$r/\\ell$", "$ct/\\ell$",
                   P, ANGLE, mirror=True, where="-t - r", curves=(("event", "-t", cone),), points=apex),
        nr.Diagram(METRIC, "null_solution", "plane", "$U$ and $V$", ("U", "V"), (-1.5, 1.5, -1.5, 1.5), "$(V - U)/2\\ell$",
                   "$(U + V)/2\\ell$", NULL_P, ANGLE, to_display=nr.NULL_TO_TR, tau="U + V",
                   lines=(("surface", "x0", "0", "the singularity $U = 0$"),)),
    ])
    circle = "each point in the diagram a circle"
    nr.CAPTIONS.update({
        (METRIC, "garfinkle", "radial"): [
            "The plane of $u$ and $r$ ($\\theta = 0$, $n = 4$) inside the light cone $r = -u/2$, " + circle + ", with the centre on "
            "the left and $u$ constant on each outgoing ray."],
        (METRIC, "scaling", "radial"): [
            "The plane of $T$ and $\\rho$ ($\\theta = 0$, $n = 4$) inside the light cone $\\rho = 1/2$, " + circle + ". A step of one "
            "in $T$ at fixed $\\rho$ shrinks every length by the factor $e$."],
        (METRIC, "double_null", "radial"): [
            "The plane of $u$ and $v$ ($\\theta = 0$, $n = 4$) inside the light cone $v = 0$, " + circle + ", with the centre "
            "$v = -u$ on the left and light at 45°."],
        (METRIC, "regular_null", "radial"): [
            "The plane of $u$ and $w$ ($\\theta = 0$, $n = 4$), " + circle + ", from the centre $w = \\sigma^{1/4}$ through the light "
            "cone $w = 0$ to the circles of no length at $w = -\\sigma^{1/4}$, with light at 45°."],
        (METRIC, "garfinkle_gundlach", "radial"): [
            "The plane of $T$ and $x$ ($\\theta = 0$, $n = 4$), " + circle + ", from the centre $x = 1$ through the light cone "
            "$x = 0$ to the circles of no length at $x = -1$. Every circle beyond the light cone is trapped."],
        (METRIC, "time_radius", "radial"): [
            "The plane of $t$ and $r$ through the centre ($\\theta = 0$ and $\\pi$, $n = 4$), inside the light cone $r = -ct$ of the "
            "singularity, with light at 45°."],
        (METRIC, "null_solution", "plane"): [
            "The plane of $U$ and $V$ ($\\theta = 0$, $p = 8/15$), " + circle + " with a length that depends on $U$ alone and is "
            "zero at $U = 0$, with light at 45°."],
    })
    nr.CLOSED_FORMS.update({
        (METRIC, "garfinkle", "radial"): (lambda u, r: u + 2 * r, lambda u, r: u, None),
        (METRIC, "scaling", "radial"): (lambda T, rho: np.exp(-T) * (1 - 2 * rho), lambda T, rho: T, None),
        (METRIC, "double_null", "radial"): (lambda u, v: v, lambda u, v: u, None),
        (METRIC, "regular_null", "radial"): (lambda u, w: w, lambda u, w: u, None),
        (METRIC, "garfinkle_gundlach", "radial"): (lambda T, x: x * np.exp(-T / (2 * N)), lambda T, x: T, None),
        (METRIC, "time_radius", "radial"): (lambda t, r: t + r, lambda t, r: t - r, None),
        (METRIC, "null_solution", "plane"): (lambda U, V: V, lambda U, V: U, None),
    })


# ---------------------------------------------------------------- slices of the embedding's moments

def register_slices(sl):
    for system in ("garfinkle", "scaling", "double_null", "regular_null", "garfinkle_gundlach", "time_radius"):
        sl.FLAT[(METRIC, system, "radial")] = lambda system=system: slice_marks(sl, system)
    # The null solution is another spacetime, which holds no moment of the collapse.
    sl.FLAT[(METRIC, "null_solution", "plane")] = lambda: []
    sl.FLAT_METRICS.add(METRIC)


def moment_curve(system, time, r):
    """The moment t = time at the radii r, in the plane of a chart: u = t - r, v = -t - r, and q = x^4 = sqrt(-v/u)."""
    u, v = time - r, -time - r
    if system == "garfinkle":
        return u, r
    if system == "scaling":
        return -np.log(-u), -r / u
    if system == "double_null":
        return u, v
    if system == "regular_null":
        return u, v ** (1 / (2 * N))
    return -np.log(-u), (-v / u) ** (1 / (2 * N))


def slice_marks(sl, system):
    marks = []
    for m in sl.moments(METRIC, "moment"):
        far = m.reach("time_radius", "r")[1]
        if system == "time_radius":
            lines = sl.across(m.time, 0.0, far)
        else:
            lines = [np.column_stack(moment_curve(system, m.time, np.linspace(0.0, far, 2001)))]
        marks.append(sl.Mark(m, lines))
    return marks


# ---------------------------------------------------------------- the embedding diagram

RIM = 0.9999                                      # r/(-ct) of the last circle drawn
RINGS = (0.25, 0.5, 0.75)


def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "moment")] = [
        "The moment $t$ inside the light cone ($n = 4$), a cap level at the centre, steeper toward the light cone $r = -ct$, and "
        "vertical on it. Every moment is the same cap at its own size, $-ct$, until the cap vanishes in the singularity at $t = 0$."]


def embedding_views(ck, src, em):
    name = "critical collapse"
    size = 2 * max(-t for t in MOMENTS)

    def moment(t):
        s = -t
        one = em.Slice(src, METRIC, "time_radius", "r", "\\theta", {"t": repr(t)}, P)
        piece = em.Piece("cap", "sheet", one, 0.0, RIM * s, 0.0, 1,
                         (("axis", "the centre $r = 0$"), ("edge", "the cap ends on the light cone $r = -ct$, where it is vertical")),
                         [(k * s, "r", None) for k in RINGS], size)
        where = f"{name}, ct = {t:.2f}"
        ck.isometry(where, piece)
        ck.radius(f"{where}, the circle of length 2 pi r", piece, lambda x: x, size)
        ck.add(f"{where}: the cap is the first one scaled", abs(piece.z[-1] / s / height(RIM) - 1), 1e-6)
        return em.Surface([piece], label=f"$ct = {t:.2f}$", time=t)

    times, keys = em.movie_values(list(MOMENTS), STEP)
    frames = [moment(round(t, 10)) for t in times]
    r = np.linspace(0.0, 0.9999, 20001)
    ck.add(f"{name}: f is one at the centre and grows with r at every moment",
           abs(float(f_of(-1.0, 0.0)) - 1) + float(max(0.0, np.max(-np.diff(f_of(-1.0, r))))), 1e-12)
    ck.add(f"{name}: the cap past the last circle is under a hundredth of its height", float(height(1.0) / height(RIM) - 1.01 > 0), 0.0)
    fig = em.movie_figure(frames, {"sheet": "cover"}, size, meridians=12)
    fig.legend("fill", "cover", "the moment, out to the light cone")
    fig.legend("line", "r", "$r/(-ct) = 1/4$, $1/2$, and $3/4$")
    fig.legend("line", "meridian", "$\\theta$ constant, every $30°$")
    return [em.view("moment", "The moment", "$\\ell$", [frames[i] for i in keys], fig.done(),
                    movie=em.movie(frames, "$ct$", times), settings=SETTINGS)]


def height(top):
    """The height of the cap of t = -1 out to r = top, from z'^2 = f - 1 in the variable 1 - r = y^(16/9), in which the
    integrand is bounded at the light cone."""
    import mpmath as mp
    k = mp.mpf(16) / 9

    def integrand(y):
        b = mp.sqrt(y ** k)                       # the root of 1 - r, and a that of 1 + r
        a = mp.sqrt(2 - y ** k)
        # sqrt(f - 1) dr with f = ((a + b)^2/(4ab))^(7/4): b^(7/4) is taken out of f.
        inside = ((a + b) ** 2 / (4 * a)) ** mp.mpf(E) - b ** mp.mpf(E)
        return mp.sqrt(inside) * b ** (-mp.mpf(E) / 2) * k * y ** (k - 1)

    low = (1 - mp.mpf(top)) ** (1 / k)
    return float(mp.quad(integrand, [low if low > 0 else mp.mpf(10) ** -30, 0.2, 0.6, 1]))


# ---------------------------------------------------------------- the conformal diagrams

INSIDE = ("garfinkle", "scaling", "double_null", "time_radius")
WHOLE = ("regular_null", "garfinkle_gundlach")
HALF = math.pi / 2


def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    circle = "each point in the diagram a circle, with light at 45°"
    for system in INSIDE:
        cf.CAPTIONS[(METRIC, system)] = [
            "Garfinkle's metric ($n = 4$) with the inside of the light cone shaded, " + circle + ". The centre and the light cone "
            "end at the singularity."]
    for system in WHOLE:
        cf.CAPTIONS[(METRIC, system)] = [
            "Garfinkle's metric ($n = 4$) through the light cone, " + circle + ". Beyond the light cone every circle is trapped and "
            "shrinks to no length along the spacelike line at the top."]
    cf.CAPTIONS[(METRIC, "null_solution")] = [
        "The metric of Clément and Fabbri ($p = 8/15$), " + circle + " and a length that depends on $U$ alone. The singularity "
        "is the light ray $U = 0$, where the circles have no length."]


def conformal_views(ck, src, cf):
    name = "critical collapse"
    planes = {system: cf.Plane(src, METRIC, system, pair, ANGLE, PL if system in ("scaling", "regular_null", "garfinkle_gundlach") else P)
              for system, pair in (("garfinkle", ("u", "r")), ("scaling", ("T", "\\rho")), ("double_null", ("u", "v")),
                                   ("regular_null", ("u", "w")), ("garfinkle_gundlach", ("T", "x")), ("time_radius", ("t", "r")))}
    planes["null_solution"] = cf.Plane(src, METRIC, "null_solution", ("U", "V"), ANGLE, NULL_P)

    def power(w):
        """sign(w) |w|^{2n}, the coordinate y over ell."""
        w = np.asarray(w, dtype=float)
        return np.sign(w) * np.abs(w) ** (2 * N)

    def at(u, y):
        return np.arctan(np.asarray(u, dtype=float)), np.arctan(-np.asarray(y, dtype=float))

    maps = {"garfinkle": lambda u, r: at(u, -np.asarray(u) - 2 * np.asarray(r)),
            "scaling": lambda T, rho: at(-np.exp(-np.asarray(T, dtype=float)), np.exp(-np.asarray(T, dtype=float)) * (1 - 2 * np.asarray(rho))),
            "double_null": at,
            "regular_null": lambda u, w: at(u, power(w)),
            "garfinkle_gundlach": lambda T, x: at(-np.exp(-np.asarray(T, dtype=float)), power(x) * np.exp(-np.asarray(T, dtype=float))),
            "time_radius": lambda t, r: at(np.asarray(t) - np.asarray(r), -np.asarray(t) - np.asarray(r)),
            "null_solution": lambda U, V: (np.arctan(np.asarray(U, dtype=float)), np.arctan(np.asarray(V, dtype=float)))}
    u = -ck.uniform(0.1, 6, 300)
    part = ck.uniform(0.02, 0.98, 300)
    T = ck.uniform(-2, 2, 300)
    side = ck.uniform(-0.97, 0.97, 300)
    samples = {"garfinkle": (u, -u / 2 * part, (1, 0)), "scaling": (T, part / 2, (1, 0)), "double_null": (u, -u * part, (1, -1)),
               "regular_null": (u, side * (-u) ** (1 / (2 * N)), (1, -1)), "garfinkle_gundlach": (T, side, (1, -1)),
               "time_radius": (u, -u * part, (1, 0)), "null_solution": (u, ck.uniform(-5, 5, 300), (1, 1))}
    for system, (a, b, way) in samples.items():
        ck.chart(f"{name}, the {system} chart", planes[system], maps[system], a, b, lambda t, x, way=way: way)
    ck.limit(f"{name}: the centre x = 1 is X = 0", np.subtract(*maps["garfinkle_gundlach"](np.array([-1.0, 0.0, 1.0]), np.ones(3))[::-1]),
             [0.0] * 3, 1e-12)
    ck.limit(f"{name}: the light cone x = 0 is T = -X", maps["garfinkle_gundlach"](np.array([-1.0, 0.0, 1.0]), np.zeros(3))[1], [0.0] * 3, 1e-12)
    ck.limit(f"{name}: the circles of no length, x = -1, are T = 0",
             np.add(*maps["garfinkle_gundlach"](np.array([-1.0, 0.0, 1.0]), -np.ones(3))), [0.0] * 3, 1e-12)
    gg = planes["garfinkle_gundlach"]
    ck.diverges(f"{name}: the Kretschmann scalar diverges at the singularity T -> infinity",
                gg.kretschmann(np.full(5, 8.0), np.array([-0.9, -0.5, 0.3, 0.6, 1.0])),
                gg.kretschmann(np.full(5, 12.0), np.array([-0.9, -0.5, 0.3, 0.6, 1.0])))
    ck.finite(f"{name}: the Kretschmann scalar is finite on the circles of no length",
              gg.kretschmann(np.linspace(-1, 1, 5), np.full(5, -1 + 1e-9)))

    corner, past, right, rim = [0, 0], [0, -math.pi], [math.pi, 0], [HALF, -HALF]
    box = [-0.75, math.pi + 0.45, -math.pi - 0.55, 0.65]
    moments = cf.slices.moments(METRIC, "moment")
    views = []
    for system in INSIDE + WHOLE:
        inside = system in INSIDE
        v = cf.View(system, "Inside the light cone" if inside else "Through the light cone", box, system)
        v.fill("region", [corner, past, right])
        v.fill("cover", [corner, past, rim] if inside else [corner, past, right])
        far = cf.spread(-np.inf, 0.0, 700, 14)
        if system in ("garfinkle", "time_radius"):
            for r in (0.25, 0.75, 2.0):
                top = -2 * r if system == "garfinkle" else -r
                v.curve("r", *maps[system](top + far, np.full_like(far, r)))
        elif system == "scaling":
            for rho in (0.15, 0.3, 0.42):
                T_ = cf.spread(-np.inf, np.inf, 900, 14)
                v.curve("r", *maps[system](T_, np.full_like(T_, rho)))
        elif system == "garfinkle_gundlach":
            for x in (-0.95, -0.85, 0.85, 0.95):
                T_ = cf.spread(-np.inf, np.inf, 900, 14)
                v.curve("r", *maps[system](T_, np.full_like(T_, x)))
        else:
            for y in (0.3, 1.0, 3.0) if inside else (-3.0, -1.0, -0.3, 0.3, 1.0, 3.0):
                q = math.atan(-y)
                v.segment("r", (-HALF, q), (-abs(q), q))
        if system == "time_radius":
            for t in (-0.25, -4.0):
                r = np.linspace(0.0, -t, 400)
                v.curve("t", *maps[system](np.full_like(r, t), r))
        else:
            for a in (0.3, 1.0, 3.0):
                p = -math.atan(a)
                v.segment("t", (p, p), (p, 0.0 if inside else -p))
        v.line("scri", [[past, right]])
        v.line("centre", [[past, corner]])
        v.line("event", [[corner, rim]])
        if not inside:
            v.line("surface", [[corner, right]])
        v.point("mark", (0.0, 0.0))
        v.label_xt([0, -1.9], "$r = 0$", "r", "small", dx=-6)
        v.label_xt([HALF + 0.75, -HALF + 0.75], "$u \\to -\\infty$", "l", "small", dx=8, dy=8)
        words = {"garfinkle": ("$r$ constant", "$u$ constant"), "scaling": ("$\\rho$ constant", "$T$ constant"),
                 "double_null": ("$v$ constant", "$u$ constant"), "time_radius": ("$r$ constant", "$t$ constant"),
                 "regular_null": ("$w$ constant", "$u$ constant"), "garfinkle_gundlach": ("$x$ constant", "$T$ constant")}[system]
        v.legend("cover", "inside the light cone" if inside else "the region the chart covers")
        v.legend("r", words[0])
        v.legend("t", words[1])
        v.legend("event", "the light cone, an apparent horizon")
        v.legend("centre", "the centre")
        v.legend("scri", "past null infinity")
        if not inside:
            v.legend("surface", "circles of no length")
        v.legend("mark", "the singularity")
        for m in moments:
            r = np.linspace(0.0, m.reach("time_radius", "r")[1], 400)
            v.slice(m, [maps["time_radius"](np.full_like(r, m.time), r)])
        v.set(settings=SETTINGS)
        views.append(v)

    ends = [[0, -math.pi], [math.pi, 0], [HALF, HALF], [-HALF, -HALF]]
    v = cf.View("null_solution", "The null solution", [-HALF - 0.6, math.pi + 0.5, -math.pi - 0.5, HALF + 0.6], "null_solution")
    v.fill("region", ends)
    v.fill("cover", ends)
    for a in (-2.0, -0.7, 0.0, 0.7, 2.0):
        v.segment("r", (-HALF, math.atan(a)), (0.0, math.atan(a)))
    for a in (0.2, 0.7, 2.0):
        v.segment("t", (-math.atan(a), -HALF), (-math.atan(a), HALF))
    v.line("scri", [[ends[3], ends[0], ends[1], ends[2]]])
    v.line("singular", [[ends[3], ends[2]]], zig=True)
    v.label_xt([0.1, 0.1], "$U = 0$", "r", "small", dx=-14, dy=-10)
    v.legend("cover", "the region the chart covers")
    v.legend("r", "$V$ constant")
    v.legend("t", "$U$ constant")
    v.legend("scri", "null infinity")
    v.legend("singular", "the singularity")
    v.set(settings="$p = 8/15$, in units of $\\ell$.")
    views.append(v)
    return views


# ---------------------------------------------------------------- the curvature figure
#
# The stored scalars of each of Garfinkle's charts, against its own second coordinate at one value of its first. With
# X = x^n, R = -(2(2n - 1)/n) x^{n - 1}/((1 + X)^2 f) at T = 0 and ell = 1, so |R| is greatest inside the light cone
# where (n - 1)(1 + X) = (6n - 2)X, X = (n - 1)/(5n - 1), and 3/19 at n = 4.

PEAK = 3 / 19
CURVES = {                                       # system: (coordinate, other, its value, axis, from, to, K to, R from, R to)
    "garfinkle": ("r", "u", -1.0, "$r/\\ell$", 0.0, 0.5, 60.0, -5.0, 0.0),
    "scaling": ("\\rho", "T", 0.0, "$\\rho$", 0.0, 0.5, 60.0, -5.0, 0.0),
    "double_null": ("v", "u", -1.0, "$v/\\ell$", 0.0, 1.0, 60.0, -5.0, 0.0),
    "regular_null": ("w", "u", -1.0, "$w$", -1.0, 1.0, 60.0, -5.0, 5.0),
    "garfinkle_gundlach": ("x", "T", 0.0, "$x$", -1.0, 1.0, 60.0, -5.0, 5.0),
    "time_radius": ("r", "t", -1.0, "$r/\\ell$", 0.0, 1.0, 5.0, -1.5, 0.0),
}
WORDS = {
    "garfinkle": ("$r$ ($u = -\\ell$), from the centre to the light cone $r = \\ell/2$", "vanishes on the light cone"),
    "scaling": ("$\\rho$ ($T = 0$), from the centre to the light cone $\\rho = 1/2$", "vanishes on the light cone"),
    "double_null": ("$v$ ($u = -\\ell$), from the light cone $v = 0$ to the centre $v = \\ell$", "vanishes on the light cone"),
    "regular_null": ("$w$ ($u = -\\ell$), from the circles of no length $w = -1$ to the centre $w = 1$",
                     "vanishes on the light cone $w = 0$"),
    "garfinkle_gundlach": ("$x$ ($T = 0$), from the circles of no length $x = -1$ to the centre $x = 1$",
                           "vanishes on the light cone $x = 0$ and is finite at both ends"),
    "time_radius": ("$r$ ($ct = -\\ell$), from the centre to the light cone $r = \\ell$", "vanishes on the light cone"),
}


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    name = METRIC
    views = []

    def held(system, n):
        coordinate, other, value, *_ = CURVES[system]
        params = {"n": float(n), "\\ell": 1.0} if system in ("scaling", "regular_null", "garfinkle_gundlach") else {"n": float(n)}
        both = [cv.nr_published(src, METRIC, system, field, [coordinate.replace("\\", ""), other], list(params))
                for field in ("kretschmann", "ricci_scalar")]
        return [cv.Held(one, {other: value}) for one in both], params, coordinate

    def figure(vid, label, system, n, x_axis, K_scale, R_scale, within, caption, clips, clip, settings):
        (K, R), params, coordinate = held(system, n)
        panels = [{"id": "K", "name": "$K\\,\\ell^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
                  {"id": "R", "name": "$R\\,\\ell^2$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]
        cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
        height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
        curves = (cv.line_curves(ck, METRIC, "K", "K", K, coordinate, x_axis, K_scale, height["K"], params, within)
                  + cv.line_curves(ck, METRIC, "R", "R", R, coordinate, x_axis, R_scale, height["R"], params, within))
        views.append({"id": vid, "label": label, "kind": "line", "system": system, "x": x_axis, "panels": panels, "curves": curves,
                      "marks": [], "legend": [["line", "K", "$K$"], ["line", "R", "$R$"]], "caption": caption,
                      "ricci_sentences": [[1, 0]], "per_scalar": cv.scalar_clips(*clips), "settings": settings, "clip": clip})
        return K, R, list(params.values())

    linear = lambda lo, hi: {"kind": "linear", "from": lo, "to": hi}  # noqa: E731
    for system, (_, _, value, axis, lo, hi, k_top, r_low, r_top) in CURVES.items():
        against, zero = WORDS[system]
        # The stored scalars are 0/0 where a root of theirs is zero, on the light cone itself and, for the chart in t, where
        # tau is: the curves stop beside it.
        within = [lo + (1e-9 if system == "double_null" else 0.0), hi - (1e-9 if system in ("garfinkle", "scaling", "time_radius") else 0.0)]
        if system in ("regular_null", "garfinkle_gundlach"):
            within = [lo, hi]
        K, R, values = figure(
            system, "$n = 4$", system, N, cv.axis(axis, lo, hi), linear(0.0, k_top), linear(r_low, r_top), within,
            ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of Garfinkle's metric ($n = 4$) against " + against
             + ". The Kretschmann scalar is $K = 3R^2$, and it " + zero + ".",
             "The Ricci scalar is negative inside the light cone" + (" and positive beyond it." if lo < 0 else ".")],
            (f"Linear, $0$ to ${k_top:g}$.", f"Linear, ${r_low:g}$ to ${r_top:g}$."), "Linear scales.", SETTINGS)
        grid = np.linspace(within[0], within[1], 2001)
        ck(f"{name} {system}: K = 3R^2", bool(np.allclose(K(grid, *values), 3 * R(grid, *values) ** 2, rtol=1e-12, atol=1e-300)))
        ck(f"{name} {system}: both curves stay inside their panels",
           bool(np.all(K(grid, *values) <= k_top) and np.all(R(grid, *values) >= r_low) and np.all(R(grid, *values) <= r_top)))
        inside = grid[1:-1][grid[1:-1] > 0]
        ck(f"{name} {system}: R is negative inside the light cone", bool(np.all(R(inside, *values) < 0)))
    (K, R), params, _ = held("garfinkle_gundlach", N)
    values = list(params.values())
    x = np.linspace(-1.0, -1e-3, 2001)
    ck(f"{name}: at n = 4 R is positive beyond the light cone and 7/8 at x = -1, and -7/8 at the centre",
       bool(np.all(R(x, *values) > 0)) and np.allclose(R(np.array([-1.0, 1.0]), *values), [7 / 8, -7 / 8], rtol=1e-12))
    fine = np.linspace(1e-3, 1.0, 400001)
    ck(f"{name}: |R| is greatest inside the light cone where x^4 = 3/19",
       abs(float(fine[np.argmin(R(fine, *values))]) ** N - PEAK) < 1e-5)
    # The same event read in every chart: T = 0 at x, and the moment t = -1 at the same q.
    at = 0.7
    q = at ** N
    one = float(R(np.array([at]), *values)[0])
    r = (1 - q * q) / 2
    for system, where in (("garfinkle", r), ("scaling", r), ("double_null", q * q), ("regular_null", at),
                          ("time_radius", (1 - q * q) / (1 + q * q))):
        (_, Rs), more, _ = held(system, N)
        scale = 1.0 if system != "time_radius" else (1 + where) ** 2
        ck(f"{name} {system}: R is the same at the same event",
           abs(float(Rs(np.array([where]), *more.values())[0]) * scale / one - 1) < 1e-12)

    # The member n = 3, whose curvature is infinite at x = -1.
    K, R, values = figure(
        "odd", "$n = 3$", "garfinkle_gundlach", 3, cv.axis("$x$", -1.0, 1.0), {"kind": "log", "from": 1e-2, "to": 1e8},
        {"kind": "symlog", "linear": 0.1, "from": -1e4, "to": 0.0}, [-1 + 1e-9, 1.0],
        ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of Garfinkle's metric ($n = 3$) against $x$ ($T = 0$). The Kretschmann "
         "scalar vanishes at the light cone $x = 0$ and grows without bound toward $x = -1$.",
         "The Ricci scalar is negative on both sides of the cone and falls without bound toward $x = -1$."],
        ("Logarithmic, $10^{-2}$ to $10^8$.", "Signed logarithmic, $-10^4$ to $0$."),
        "Logarithmic $K$, signed logarithmic $R$, cut near $x = 0$, $-1$.", "$n = 3$, in units of $\\ell$.")
    near = np.array([-1 + 1e-4, -1 + 1e-5])
    ratio = R(near, *values)
    ck(f"{name}: at n = 3 R grows as (1 + x)^(-16/3) toward x = -1", abs(math.log10(ratio[1] / ratio[0]) - 16 / 3) < 2e-3)
    grid = np.linspace(-0.999, 1.0, 2001)
    ck(f"{name}: at n = 3 R is negative but on the light cone", bool(np.all(R(grid[np.abs(grid) > 1e-6], *values) < 0)))
    return views
