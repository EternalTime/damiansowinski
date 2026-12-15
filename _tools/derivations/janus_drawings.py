"""The drawings of Janus, in units of the radius L of anti-de Sitter space, the solution of three
dimensions at gamma = 3/5, so that sqrt(1 - 2 gamma^2) = 0.529 and the warp factor is
f = (1 + 0.529 cosh(2r/L))/2, and the solution of five dimensions at gamma = 1, whose half ends at
u_0 = 1.141, the smallest positive root of 12 - 12u + u^4.

On the plane of t and r of the black hole changing in time (theta = 0) and of the global chart (psi = 0)
the metric is f(-c^2dt^2) + dr^2 = f L^2(-d tau^2 + d mu^2), tau = ct/L and d mu = dr/(L sqrt f), so the
rays keep ct/L -+ mu(r), and mu runs between -mu_0 and mu_0 = K(k^2)/kappa_+ = 1.965, bak2021 (2.7).
The black hole lives for -pi/2 < tau < pi/2, so its conformal diagram is the rectangle |mu| < mu_0,
|tau| < pi/2, wider than it is tall (bak2007time sec. 2); the global chart's is the strip |mu| < mu_0 under
Minkowski's maps of (tau, mu).

On the plane of t and x of the Poincare chart at r = 0, and of t and psi of the global chart at r = 0,
the metric is f(0) times that of anti-de Sitter space of two dimensions, the rays at 45 degrees in
(ct, x) and (ct/L, psi). On the plane of t and w of the static black hole at r = 0 the rays keep
ct/L -+ (1/2) ln((w - 1)/(w + 1)) at r_0 = L. Every such plane at r = 0 is totally geodesic, since
h = 0 there. On the plane of t and u of the five dimensional chart at z = L the curves are null curves
which Gamma^z_tt turns out of the plane.

The slice t = 0 of the black hole changing in time is embedded with theta round its circles: each circle
has radius r_0 sqrt f, least at r = 0, and across a circle the radius changes by r_0 h/(2L sqrt f) dr,
which reaches 1 at |r| = 1.177 L at r_0 = L, so the surface is drawn out to there. janus.md beside this
file records each choice.
"""
import math

import numpy as np
from scipy import integrate

METRIC = "janus"
GAMMA = 0.6
S = math.sqrt(1 - 2 * GAMMA ** 2)
GAMMA5 = 1.0
U0 = float(min(r.real for r in np.roots([1, 0, 0, -12, 12]) if abs(r.imag) < 1e-12 and r.real > 0))
PARAMS = {"L": "1", "gamma": "3/5", "r_0": "1"}
PARAMS3 = {"L": "1", "gamma": "3/5"}
PARAMS5 = {"L": "1", "gamma": "1", "u_0": repr(U0)}


def f(r):
    return (1 + S * np.cosh(2 * np.asarray(r, dtype=float))) / 2


def _integrand(y):
    return 1 / math.sqrt((1 + S * math.cosh(2 * y)) / 2)


# Beyond r = 12 L, f = S e^{2r}/4 to a part in 10^20, so mu_0 - mu(r) = (2/sqrt S) e^{-r} there.
MU0 = integrate.quad(_integrand, 0.0, 12.0, epsabs=1e-13, epsrel=1e-12)[0] + 2 / math.sqrt(S) * math.exp(-12.0)
REACH = float(__import__("scipy.optimize", fromlist=["brentq"]).brentq(
    lambda r: S * math.sinh(2 * r) / (2 * math.sqrt((1 + S * math.cosh(2 * r)) / 2)) - 1, 0.1, 3.0))
_TABLE = {}


def _table():
    """mu(r) on a fine table from the middle to r = 12 L, by quadrature, built on first use."""
    if not _TABLE:
        R = np.linspace(0.0, 12.0, 6001)
        M = np.concatenate([[0.0], np.cumsum([integrate.quad(_integrand, a, b, epsabs=1e-15)[0]
                                              for a, b in zip(R[:-1], R[1:])])])
        from scipy.interpolate import CubicSpline
        # mu is odd, so mu'' = 0 in the middle, and its slope at the far end is 1/sqrt(f).
        _TABLE["spline"] = CubicSpline(R, M, bc_type=((2, 0.0), (1, _integrand(12.0))))
    return _TABLE["spline"]


def mu(r):
    """The conformal distance from the middle, odd in r: the table within 12 L, the tail beyond."""
    spline = _table()
    r = np.asarray(r, dtype=float)
    a = np.abs(r)
    inside = spline(np.minimum(a, 12.0))
    tail = MU0 - 2 / math.sqrt(S) * np.exp(-np.maximum(a, 12.0))
    return np.sign(r) * np.where(a <= 12.0, inside, tail)


def mu_exact(r):
    return math.copysign(integrate.quad(_integrand, 0.0, min(abs(r), 12.0), epsabs=1e-14)[0]
                         + (2 / math.sqrt(S) * (math.exp(-12.0) - math.exp(-abs(r))) if abs(r) > 12.0 else 0.0), r)


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, "five_dimensions", "tu", "$t$ and $u$", ("t", "u"), (0, U0, -0.6, 0.6),
                   "$u$", "$ct/L$", PARAMS5, {"x_1": "0", "x_2": "0", "z": "1"}, families=nr.SIDEWAYS, cones=(5, 7),
                   lines=(("shell", "u", repr(U0), "the slice $u = u_0$, where the two halves meet"),)),
        nr.Diagram(METRIC, "poincare", "tx", "$t$ and $x$", ("t", "x"), (0, 3, -1.5, 1.5),
                   "$x/L$", "$ct/L$", PARAMS3, {"r": "0"}, families=nr.SIDEWAYS, cones=(6, 7)),
        nr.Diagram(METRIC, "global", "tr", "$t$ and $r$", ("t", "r"), (-3, 3, -3, 3),
                   "$r/L$", "$ct/L$", PARAMS3, {"psi": "0"}, families=nr.SIDEWAYS, cones=(6, 7)),
        nr.Diagram(METRIC, "static_black_hole", "tw", "$t$ and $w$", ("t", "w"), (1, 4, -1.5, 1.5),
                   "$w$", "$ct/L$", PARAMS, {"r": "0"}, families=nr.SIDEWAYS, cones=(6, 7)),
        nr.Diagram(METRIC, "black_hole", "tr", "$t$ and $r$", ("t", "r"), (-2.5, 2.5, -math.pi / 2, math.pi / 2),
                   "$r/L$", "$ct/L$", PARAMS, {"theta": "0"}, families=nr.SIDEWAYS, cones=(6, 7)),
    ))
    nr.CAPTIONS[(METRIC, "five_dimensions", "tu")] = [
        "The plane of $t$ and $u$ ($x_1 = x_2 = 0$, $z = L$), each curve null within the plane and not a geodesic "
        "($\\Gamma^z{}_{tt} \\neq 0$), from the boundary at $u = 0$ to the slice $u = u_0$ where the two halves meet "
        "($\\gamma = 1$, $u_0 = 1.141$)."]
    nr.CAPTIONS[(METRIC, "poincare", "tx")] = [
        "The plane of $t$ and $x$ in the middle of the solution of three dimensions ($r = 0$), each ray a null "
        "geodesic at 45°, which reaches the interface at $x = 0$ in a finite time ($\\gamma = 3/5$)."]
    nr.CAPTIONS[(METRIC, "global", "tr")] = [
        "The plane of $t$ and $r$ ($\\psi = 0$), each ray a null geodesic, crossing from one half of the boundary "
        "at $r \\to -\\infty$ to the other at $r \\to \\infty$ in the time $3.93L/c$ "
        "($\\gamma = 3/5$)."]
    nr.CAPTIONS[(METRIC, "static_black_hole", "tw")] = [
        "The plane of $t$ and $w$ in the middle of the static black hole ($r = 0$), each ray a null geodesic, the "
        "cones narrowing toward the horizon at $w = 1$ ($\\gamma = 3/5$, $r_0 = L$)."]
    nr.CAPTIONS[(METRIC, "black_hole", "tr")] = [
        "The plane of $t$ and $r$ of the black hole changing in time ($\\theta = 0$), each ray a null geodesic, "
        "between its two boundaries at $r \\to \\pm\\infty$, from $ct = -\\pi L/2$ to $ct = \\pi L/2$, where the "
        "circles of $\\theta$ shrink to points ($\\gamma = 3/5$, $r_0 = L$)."]
    nr.CLOSED_FORMS[(METRIC, "global", "tr")] = (lambda t, r: t + mu(r), lambda t, r: t - mu(r), None)
    nr.CLOSED_FORMS[(METRIC, "black_hole", "tr")] = (lambda t, r: t + mu(r), lambda t, r: t - mu(r), None)
    nr.CLOSED_FORMS[(METRIC, "poincare", "tx")] = (lambda t, x: t + x, lambda t, x: t - x, None)
    nr.CLOSED_FORMS[(METRIC, "static_black_hole", "tw")] = (
        lambda t, w: t + 0.5 * np.log((w - 1) / (w + 1)), lambda t, w: t - 0.5 * np.log((w - 1) / (w + 1)), None)


def register_slices(sl):
    sl.FLAT[(METRIC, "black_hole", "tr")] = lambda: sl.one(METRIC, lambda m: sl.along(0.0, *m.reach("black_hole", "r")))
    sl.FLAT_METRICS.add(METRIC)
    other = "another spacetime than the black hole changing in time, whose slice is embedded"
    for system, view in (("five_dimensions", "tu"), ("poincare", "tx"), ("global", "tr"), ("static_black_hole", "tw")):
        sl.HIDDEN[(METRIC, system, view)] = other


# ---------------------------------------------------------------- embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    eb.CAPTIONS[(METRIC, "black_hole")] = [
        "The surface of $r$ and $\\theta$ at $t = 0$ of the black hole changing in time, each circle of radius "
        "$r_0\\sqrt{f}$, narrowest at $r = 0$ and widening toward the two boundaries, drawn out to $|r| = 1.18L$ "
        "($\\gamma = 3/5$, $r_0 = L$)."]


def embedding(eb, ck, src):
    """The slice t = 0 of the black hole changing in time, theta round its circles of radius r_0 sqrt f. The
    slice lies in flat space out to |r| = 1.177 L, where the radius changes as fast as r, and stops there on
    each side; its narrowest circle, of radius sqrt((1 + S)/2) r_0 = 0.874 r_0, is at r = 0."""
    name = "janus"
    sl = eb.Slice(src, METRIC, "black_hole", "r", "\\theta", {"t": 0}, PARAMS)
    size = 2.0
    stop = "$|r| = 1.18L$, where the radius of a circle grows as fast as $|r|$"
    near = eb.Piece("near", "sheet", sl, -REACH, 0.0, 0.0, 1, (("stops", stop), ("throat", "the narrowest circle, $r = 0$")),
                    [(0.0, "surface", None)], size)
    near.z = near.z - float(near.z[-1])
    far = eb.Piece("far", "sheet2", sl, 0.0, REACH, 0.0, 1, (("throat", "the narrowest circle, $r = 0$"), ("stops", stop)),
                   [], size)
    ck.add(f"{name}, the two sides meet at r = 0: one point",
           float(np.max(np.abs(np.array(near.at(0.0)) - far.at(0.0)))), eb.JOIN)
    for piece in (near, far):
        ck.isometry(f"{name}, {piece.id}", piece)
        ck.radius(f"{name}, {piece.id}: rho = r_0 sqrt f", piece, lambda r: np.sqrt(f(r)), size)
    surface = eb.Surface([near, far])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(0.0), "$r = 0$")
    fig.legend("fill", "cover", "the side $r < 0$")
    fig.legend("line", "surface", "the narrowest circle")
    fig.legend("line", "meridian", "$\\theta$ constant")
    return [eb.view("black_hole", "Black Hole Changing in Time", "$L$", [surface], fig.done(),
                    settings="$\\gamma = 3/5$, $r_0 = L$.")]


# ---------------------------------------------------------------- conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal(cf, ck, src)
    cf.CAPTIONS[(METRIC, "global")] = [
        "The plane of $t$ and $r$ ($\\psi = 0$), a strip from $i^-$ to $i^+$ bounded by the two halves of the boundary "
        "at $r \\to \\pm\\infty$ ($\\gamma = 3/5$)."]
    cf.CAPTIONS[(METRIC, "black_hole")] = [
        "The plane of $t$ and $r$ ($\\theta = 0$), a rectangle $3.93$ wide and $\\pi$ tall, bounded by the two "
        "boundaries at $r \\to \\pm\\infty$ and by the times $ct = \\pm\\pi L/2$ where the circles of $\\theta$ "
        "shrink to points ($\\gamma = 3/5$, $r_0 = L$)."]


def _pq(T, X):
    T, X = np.asarray(T, dtype=float), np.asarray(X, dtype=float)
    return (T - X) / 2, (T + X) / 2


def conformal(cf, ck, src):
    """Two views, in units of L. The plane of t and r of both charts has the metric f L^2(-d tau^2 + d mu^2),
    tau = ct/L, d mu = dr/(L sqrt f): the global chart's is the strip |mu| < mu_0 under Minkowski's maps
    p, q = arctan(tau -+ mu), from i^- to i^+, and the black hole's is the rectangle |mu| < mu_0,
    |tau| < pi/2, drawn with X = mu and T = tau. Each map is checked against the published metric, mu_0
    against its closed form K(k^2)/kappa_+, and the Kretschmann scalar to stay finite everywhere and tend to
    12/L^4 at the boundaries."""
    import mpmath

    PI = cf.PI
    gl = cf.Plane(src, METRIC, "global", ("t", "r"), {"psi": "0"}, PARAMS3)
    bh = cf.Plane(src, METRIC, "black_hole", ("t", "r"), {"theta": "0"}, PARAMS)
    name = "janus"
    future = lambda t, x: (1, 0)  # noqa: E731
    for side, sign in (("r < 0", -1), ("r > 0", 1)):
        ck.chart(f"{name}, global, {side}", gl, lambda t, r: cf.mink_pq(t, mu(r)), ck.uniform(-4, 4),
                 sign * ck.uniform(0.001, 8.0), future)
        ck.chart(f"{name}, black hole, {side}", bh, lambda t, r: _pq(t, mu(r)), ck.uniform(-1.55, 1.55),
                 sign * ck.uniform(0.001, 8.0), future)
    kp, km = mpmath.sqrt((1 + S) / 2), mpmath.sqrt((1 - S) / 2)
    ck.limit(f"{name}: mu_0 = K(k^2)/kappa_+", MU0, float(mpmath.ellipk((km / kp) ** 2) / kp), 1e-10)
    ck.limit(f"{name}: the table of mu against quadrature", [float(mu(r)) for r in (0.3, 2.0, 7.7, -5.1)],
             [mu_exact(r) for r in (0.3, 2.0, 7.7, -5.1)], 1e-9)
    ck.limit(f"{name}: mu_0 > pi/2", float(MU0 > math.pi / 2), 1.0, 0.5)
    times = ck.uniform(-1.5, 1.5, 40)
    for r in (-30.0, 30.0):
        K = bh.kretschmann(times, np.full(40, r))
        ck.limit(f"{name}: K tends to 12/L^4 at r = {r:g}", float(np.max(np.abs(np.asarray(K, dtype=float) - 12.0))), 0.0, 1e-9)
    K0 = float(np.asarray(bh.kretschmann(np.zeros(1), np.zeros(1)), dtype=float)[0])
    f0 = (1 + S) / 2
    ck.limit(f"{name}: K at r = 0", K0, (3 * GAMMA ** 4 - 4 * GAMMA ** 2 * f0 ** 2 + 12 * f0 ** 4) / f0 ** 4, 1e-9)

    views = []
    # The global chart: the strip.
    Ssp = cf.spread(-np.inf, np.inf, 600, 10)
    v = cf.View("global", "Global Slices", [-2.6, 2.6, -PI - 0.25, PI + 0.25], "global")
    right = np.array(cf.xt(*cf.mink_pq(Ssp, np.full_like(Ssp, MU0)))).T
    left = np.array(cf.xt(*cf.mink_pq(Ssp, np.full_like(Ssp, -MU0)))).T
    strip = [list(map(float, P)) for P in right] + [list(map(float, P)) for P in left[::-1]]
    v.fill("region", strip)
    v.fill("cover", strip)
    for r0 in (-1.0, 1.0):
        v.curve("r", *cf.mink_pq(Ssp, np.full_like(Ssp, mu(r0))))
    for t0 in (-2, -1, 0, 1, 2):
        span = np.linspace(-40.0, 40.0, 2401)
        v.curve("t", *cf.mink_pq(np.full_like(span, t0), mu(span)))
    for x in (-MU0, MU0):
        v.curve("boundary", *cf.mink_pq(Ssp, np.full_like(Ssp, x)))
    v.curve("surface", *cf.mink_pq(Ssp, np.zeros_like(Ssp)))
    for point, text, anchor, dy in (((0, PI), "$i^+$", "b", -6), ((0, -PI), "$i^-$", "t", 6)):
        v.layers.append({"kind": "point", "class": "infinity", "at": [round(point[0], 4), round(point[1], 4)]})
        v.label_xt(point, text, anchor, dy=dy)
    v.legend("cover", "the solution of three dimensions")
    v.legend("boundary", "the two halves of the boundary")
    v.legend("surface", "$r = 0$")
    v.legend("r", "$r = \\pm L$")
    v.legend("t", "$ct$ constant")
    v.set(settings="$\\gamma = 3/5$.")
    views.append(v)

    # The black hole: the rectangle.
    w = cf.View("black_hole", "Black Hole Changing in Time", [-MU0 - 0.3, MU0 + 0.3, -PI / 2 - 0.3, PI / 2 + 0.3],
                "black_hole")
    box = [[-MU0, -PI / 2], [MU0, -PI / 2], [MU0, PI / 2], [-MU0, PI / 2]]
    w.fill("region", box)
    w.fill("cover", box)
    taus = np.linspace(-PI / 2, PI / 2, 401)
    for r0 in (-1.0, 1.0):
        w.curve("r", *_pq(taus, np.full_like(taus, float(mu(r0)))))
    for t0 in (-1.0, -0.5, 0.0, 0.5, 1.0):
        span = np.linspace(-40.0, 40.0, 2401)
        w.curve("t", *_pq(np.full_like(span, t0), mu(span)))
    for x in (-MU0, MU0):
        w.curve("boundary", *_pq(taus, np.full_like(taus, x)))
    xs = np.linspace(-MU0, MU0, 401)
    for T0 in (-PI / 2, PI / 2):
        w.curve("singular", *_pq(np.full_like(xs, T0), xs))
    w.curve("surface", *_pq(taus, np.zeros_like(taus)))
    w.legend("cover", "the black hole")
    w.legend("boundary", "the two boundaries")
    w.legend("singular", "$ct = \\pm\\pi L/2$")
    w.legend("surface", "$r = 0$")
    w.legend("r", "$r = \\pm L$")
    w.legend("t", "$ct$ constant")
    w.set(settings="$\\gamma = 3/5$, $r_0 = L$.")
    moment, = cf.slices.moments(METRIC, "black_hole")
    lo, hi = moment.reach("black_hole", "r")
    r = np.linspace(lo, hi, 601)
    w.slice(moment, [_pq(np.zeros_like(r), mu(r))])
    views.append(w)
    return views


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def curvature(cv, ck, src):
    """K and the Ricci scalar from the stored scalars: across the slices of the black hole changing in time at
    gamma = 3/5, where K = (3 gamma^4 - 4 gamma^2 f^2 + 12 f^4)/(L^4 f^4) and R = (gamma^2 - 6 f^2)/(L^2 f^2) dip
    in the middle and tend to anti-de Sitter's 12/L^4 and -6/L^2; and across one half of the solution of five
    dimensions at gamma = 1, where both tend to anti-de Sitter's 40/L^4 and -20/L^2 at the boundary u = 0."""
    views = []
    f0 = (1 + S) / 2
    p3 = {"L": 1.0, "gamma": GAMMA}
    Kp = cv.Published(src, METRIC, "black_hole", "kretschmann", ["r"], list(p3))
    Rp = cv.Published(src, METRIC, "black_hole", "ricci_scalar", ["r"], list(p3))
    x_axis = cv.axis("$r/L$", -3.0, 3.0)
    K_scale = {"kind": "linear", "from": 10.0, "to": 12.5}
    R_scale = {"kind": "linear", "from": -6.25, "to": -5.0}
    panels = [{"id": "K", "name": "$KL^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
              {"id": "R", "name": "$RL^2$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]
    cv.shape_checks(ck, f"{METRIC} three", [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    curves = (cv.line_curves(ck, f"{METRIC} three", "K", "K", Kp, "r", x_axis, K_scale, height["K"], p3)
              + cv.line_curves(ck, f"{METRIC} three", "R", "R", Rp, "r", x_axis, R_scale, height["R"], p3))
    values = list(p3.values())
    K_mid = (3 * GAMMA ** 4 - 4 * GAMMA ** 2 * f0 ** 2 + 12 * f0 ** 4) / f0 ** 4
    R_mid = (GAMMA ** 2 - 6 * f0 ** 2) / f0 ** 2
    for what, fn, middle, far in (("K", Kp, K_mid, 12.0), ("R", Rp, R_mid, -6.0)):
        ck(f"janus three: {what} in the middle", abs(float(fn(np.array([0.0]), *values)[0]) - middle) < 1e-9)
        ck(f"janus three: {what} far away", abs(float(fn(np.array([30.0]), *values)[0]) - far) < 1e-9)
        xs = np.linspace(1e-3, 3.0, 400)
        ck(f"janus three: {what} is the same on both sides", float(np.max(np.abs(fn(xs, *values) - fn(-xs, *values)))) < 1e-9)
    views.append({
        "id": "three", "label": "Three Dimensions", "kind": "line", "system": "black_hole", "x": x_axis,
        "panels": panels, "curves": curves, "marks": [],
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"]],
        "caption": [f"The Kretschmann scalar $K$ and the Ricci scalar $R$ of the solution of three dimensions "
                    f"against $r$, finite everywhere. The Kretschmann scalar is ${K_mid:.2f}/L^4$ in the middle and tends to "
                    f"anti-de Sitter's $12/L^4$. The Ricci scalar is ${R_mid:.2f}/L^2$ in the middle and tends to $-6/L^2$."],
        "ricci_sentences": [[0, 2]],
        "per_scalar": cv.scalar_clips("A linear scale.", "A linear scale."),
        "settings": "$\\gamma = 3/5$.",
        "clip": "Linear scales.",
    })

    p5 = {"L": 1.0, "gamma": GAMMA5, "u_0": U0}
    K5 = cv.Published(src, METRIC, "five_dimensions", "kretschmann", ["u"], list(p5))
    R5 = cv.Published(src, METRIC, "five_dimensions", "ricci_scalar", ["u"], list(p5))
    u_axis = cv.axis("$u$", 0.0, U0)
    K5_scale = {"kind": "linear", "from": 35.0, "to": 42.5}
    R5_scale = {"kind": "linear", "from": -20.5, "to": -17.5}
    panels5 = [{"id": "K", "name": "$KL^4$", "aspect": 2, "scale": K5_scale, "ticks": cv.value_ticks(K5_scale)},
               {"id": "R", "name": "$RL^2$", "aspect": 2, "scale": R5_scale, "ticks": cv.value_ticks(R5_scale)}]
    cv.shape_checks(ck, f"{METRIC} five", [p["aspect"] for p in panels5])
    height5 = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels5}
    curves5 = (cv.line_curves(ck, f"{METRIC} five", "K", "K", K5, "u", u_axis, K5_scale, height5["K"], p5)
               + cv.line_curves(ck, f"{METRIC} five", "R", "R", R5, "u", u_axis, R5_scale, height5["R"], p5))
    v5 = list(p5.values())
    K_end = (7 * U0 ** 8 - 24 * U0 ** 4 + 240) / 6
    R_end = U0 ** 4 - 20
    for what, fn, start, end in (("K", K5, 40.0, K_end), ("R", R5, -20.0, R_end)):
        ck(f"janus five: {what} at the boundary", abs(float(fn(np.array([1e-9]), *v5)[0]) - start) < 1e-6)
        ck(f"janus five: {what} where the halves meet", abs(float(fn(np.array([U0]), *v5)[0]) - end) < 1e-9)
    views.append({
        "id": "five", "label": "Five Dimensions", "kind": "line", "system": "five_dimensions", "x": u_axis,
        "panels": panels5, "curves": curves5, "marks": [],
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"]],
        "caption": [f"The Kretschmann scalar $K$ and the Ricci scalar $R$ of one half of the solution of "
                    f"five dimensions against $u$, from the boundary at $u = 0$ to the slice $u_0 = {U0:.3f}$ where the two "
                    f"halves meet. The Kretschmann scalar falls from anti-de Sitter's $40/L^4$ to ${K_end:.1f}/L^4$. The "
                    f"Ricci scalar rises from $-20/L^2$ to ${R_end:.1f}/L^2$."],
        "ricci_sentences": [[0, 2]],
        "per_scalar": cv.scalar_clips("A linear scale.", "A linear scale."),
        "settings": "$\\gamma = 1$.",
        "clip": "Linear scales.",
    })
    return views
