"""The drawings of the singular homogeneous plane waves, in units of a length L, any length, with c = 1.

The member drawn in the Brinkmann and Rosen charts is the Penrose limit of Schwarzschild's singularity,
omega_1^2 = 6/25 across the orbit and omega_2^2 = -6/25 within it (Blau, Borunda, O'Loughlin and
Papadopoulos), whose Rosen exponents are p_1 = 2/5 and p_2 = -1/5, and whose free particles move as
x'' = -(6/25) x/u^2 and y'' = (6/25) y/u^2 along u, an affine parameter on every geodesic since no
Gamma^u is published. A particle at rest at u = L on x = y = L therefore runs, with t = cu/L, as

    x = L (3t^(2/5) - 2t^(3/5)),    y = L (t^(6/5) + 6t^(-1/5))/7,

so toward the singularity u = 0 the ring of such particles is squeezed to nothing along x and stretched
without bound along y. The turning chart is drawn at Blau and O'Loughlin's vacuum member
omega_1^2 = -1, omega_2^2 = 1, Omega = 1, and the conformally flat chart at n = 2, the isotropic member
omega^2 = 6/25 that is the Penrose limit of a flat universe of dust; both are other spacetimes than the
one whose ring is drawn, so its moments lie on neither.

    spacetime diagrams  the plane of u and v (or of u and V, or of w and V) through x = L, y = 0 of each
                        chart, drawn with (v - cu)/2 across and (cu + v)/2 up;
    embedding diagram   the flat wave front with the ring of free particles, as its world tube and as a
                        movie, from cu = 0.05L to 1.5L;
    conformal diagram   the axis x = y = 0 of the Brinkmann chart, where the metric is -2c du dv for every
                        member, by p = arctan(v/L) and q = arctan(cu/L): the half u > 0 of the plane of
                        flat space, bounded by the null line u = 0.

No curvature figure is drawn: both stored scalars, R and K, are zero in every chart, while the
curvature itself grows as 1/u^2. singular_plane_waves.md beside this file records each decision.
"""
import math

import numpy as np

METRIC = "singular_plane_waves"
SCHWARZSCHILD = {"omega_1": "sqrt(6)/5", "omega_2": "sqrt(6)*I/5"}
ROSEN = {"p_1": "2/5", "p_2": "-1/5", "T": "1"}
VACUUM = {"omega_1": "I", "omega_2": "1", "Omega": "1"}
DUST = {"n": "2", "T": "1"}
REST = 1.0                                  # the wave front cu = L on which the ring is at rest
KEYS = [0.05, 0.3, 0.6, 0.9, 1.2, 1.5]      # the moments of the flat view, in cu/L
TOP = 2.0                                   # the radius of the drawn wave front, in L
LIFT = 2.0                                  # the height of the tube for each L of cu


def ring_x(t):
    """x/L of the particle at rest on x = L at cu = L, at t = cu/L."""
    t = np.asarray(t, dtype=float)
    return 3 * t ** 0.4 - 2 * t ** 0.6


def ring_y(t):
    """y/L of the particle at rest on y = L at cu = L, at t = cu/L."""
    t = np.asarray(t, dtype=float)
    return (t ** 1.2 + 6 * t ** -0.2) / 7


def rosen_V(t):
    """The Rosen V of the event x = L at t = cu/L on the wave front v = 0, at T = L/c and X = L, Y = 0:
    x = (u/T)^(2/5) X, so V = v - p_1 x^2/(2cu) = -t^(-1/5)/5."""
    return -t ** -0.2 / 5


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    common = dict(to_display=nr.NULL_TO_TR, families=nr.SIDEWAYS)
    edge = lambda name: (("event", "x0", "0", f"the null singularity ${name} = 0$"),)
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "brinkmann", "front", "$x = L$, $y = 0$", ("u", "v"), (-1.5, 1.5, -0.5, 2.5),
                   "$(v - cu)/2L$", "$(cu + v)/2L$", dict(SCHWARZSCHILD), {"x": "1", "y": "0"},
                   tau="v - 1/u", lines=edge("u"), **common),
        nr.Diagram(METRIC, "rosen", "front", "$X = L$, $Y = 0$", ("u", "V"), (-1.5, 1.5, -0.5, 2.5),
                   "$(V - cu)/2L$", "$(cu + V)/2L$", dict(ROSEN), {"X": "1", "Y": "0"},
                   tau="u + V", lines=edge("u"), **common),
        nr.Diagram(METRIC, "turning", "front", "$\\xi = L$, $\\eta = 0$", ("u", "v"), (-1.5, 1.5, -0.5, 2.5),
                   "$(v - cu)/2L$", "$(cu + v)/2L$", dict(VACUUM), {"xi": "1", "eta": "0"},
                   tau="u + v", lines=edge("u"), **common),
        nr.Diagram(METRIC, "conformally_flat", "front", "$X = L$, $Y = 0$", ("w", "V"), (-1.5, 1.5, -0.5, 2.5),
                   "$(V - cw)/2L$", "$(cw + V)/2L$", dict(DUST), {"X": "1", "Y": "0"},
                   tau="w + V", lines=edge("w"), **common),
    ])
    nr.CAPTIONS.update({
        (METRIC, "brinkmann", "front"): [
            "The plane of $u$ and $v$ ($x = L$, $y = 0$, with $L$ any length) of the member of Schwarzschild's singularity. Rays moving "
            "right are at constant $u$; null curves moving left obey $dv/d(cu) = -3L^2/(25c^2u^2)$ and reach $v = \\infty$ at the singularity $u = 0$."],
        (METRIC, "rosen", "front"): [
            "The plane of $u$ and $V$ ($X = L$, $Y = 0$, with $L$ any length) of the member of Schwarzschild's singularity. The metric "
            "there is $-2c\\,du\\,dV$, so light moves at constant $u$ or constant $V$, and every curve drawn "
            "is a null geodesic, up to the singularity $u = 0$."],
        (METRIC, "turning", "front"): [
            "The plane of $u$ and $v$ ($\\xi = L$, $\\eta = 0$, with $L$ any length) of the vacuum member $\\omega_1^2 = -1$, "
            "$\\omega_2^2 = 1$, and $\\Omega = 1$. Rays moving right are at constant $u$; null curves moving left obey "
            "$dv/d(cu) = L^2/(c^2u^2)$ and reach $v = -\\infty$ at $u = 0$."],
        (METRIC, "conformally_flat", "front"): [
            "The plane of $w$ and $V$ ($X = L$, $Y = 0$, with $L$ any length) of the isotropic member $n = 2$, $\\omega^2 = 6/25$, with "
            "$cT = L$. The metric there is $(w/T)^4$ times $-2c\\,dw\\,dV$, so light moves at constant $w$ or constant $V$, as in "
            "flat space, up to the singularity $w = 0$."],
    })


def register_slices(sl):
    # Each moment of the ring is the wave front u = t on v = 0, which meets the plane of the Brinkmann
    # chart's view in the event (t, 0) and the plane of the Rosen chart's in (t, -t^(-1/5)/5).
    sl.FLAT[(METRIC, "brinkmann", "front")] = lambda: [sl.Mark(m, points=[(m.time, 0.0)]) for m in sl.moments(METRIC)]
    sl.FLAT[(METRIC, "rosen", "front")] = lambda: [sl.Mark(m, points=[(m.time, rosen_V(m.time))])
                                                   for m in sl.moments(METRIC)]
    sl.FLAT_METRICS.add(METRIC)
    other = ("{}, another spacetime than the member of Schwarzschild's singularity whose ring the embedding "
             "diagram draws, so none of its wave fronts lies on this plane")
    sl.HIDDEN[(METRIC, "turning", "front")] = other.format("Blau and O'Loughlin's vacuum member")
    sl.HIDDEN[(METRIC, "conformally_flat", "front")] = other.format("the isotropic member n = 2")


# ---------------------------------------------------------------- embedding diagram

def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "tube")] = [
        "The world tube of a ring of free particles at rest on $x^2 + y^2 = L^2$ at $cu = L$: toward "
        "$u = 0$ it narrows along $x$ as $3t^{2/5} - 2t^{3/5}$ and widens along $y$ as "
        "$(t^{6/5} + 6t^{-1/5})/7$, with $t = cu/L$."]
    em.CAPTIONS[(METRIC, "ring")] = [
        "The flat wave front from $cu = 0.05L$ to $1.5L$ with a ring of free particles at rest on "
        "$x^2 + y^2 = L^2$ at $cu = L$. Toward $u = 0$ the ring is squeezed along $x$ and stretched "
        "along $y$, both without bound."]


def embedding_views(ck, src, em):
    """The wave front at six values of u of the Brinkmann chart, a surface of constant u and v with the
    metric dx^2 + dy^2, flat, and on it 360 free particles at rest at cu = L on x^2 + y^2 = L^2, each run
    with the published Christoffel symbols both ways from there: x'' = -Gamma^x_uu and y'' = -Gamma^y_uu,
    the only published Gamma^x and Gamma^y on a geodesic with u affine. Each particle is checked against
    the closed forms ring_x and ring_y, which the run never uses."""
    from scipy.integrate import solve_ivp
    gamma, R = em.published_christoffel(src, METRIC, "brinkmann")
    ck.exact(f"{METRIC}: no published Gamma^u, so u is an affine parameter", not any(ix[0] == "u" for ix in gamma))
    ck.exact(f"{METRIC}: the only published Gamma^x and Gamma^y are Gamma^x_uu and Gamma^y_uu",
             {ix for ix in gamma if ix[0] in ("x", "y")} == {("x", "u", "u"), ("y", "u", "u")})
    import sympy as sp
    names = {R._plain(n): s for n, s in R.symbol.items()}
    values = {R.parameters["omega_1"]: sp.sqrt(6) / 5, R.parameters["omega_2"]: sp.I * sp.sqrt(6) / 5}
    args = (names["u"], names["x"], names["y"])
    g1 = sp.lambdify(args, sp.simplify(gamma[("x", "u", "u")].subs(values)), "numpy")
    g2 = sp.lambdify(args, sp.simplify(gamma[("y", "u", "u")].subs(values)), "numpy")
    alpha = np.linspace(0, 2 * math.pi, 361)[:-1]
    n = len(alpha)

    def rhs(u, w):
        x, y = w[:n], w[n:2 * n]
        return np.concatenate([w[2 * n:3 * n], w[3 * n:], -g1(u, x, y) * np.ones(n), -g2(u, x, y) * np.ones(n)])
    start = np.concatenate([np.cos(alpha), np.sin(alpha), np.zeros(2 * n)])
    late = solve_ivp(rhs, (REST, 1.6), start, rtol=1e-12, atol=1e-13, dense_output=True, max_step=0.005)
    early = solve_ivp(rhs, (REST, 0.04), start, rtol=1e-12, atol=1e-13, dense_output=True, max_step=0.002)

    def state(u):
        u = np.atleast_1d(np.asarray(u, dtype=float))
        out = np.empty((4 * n, u.size))
        a, b = u >= REST, u < REST
        if a.any():
            out[:, a] = late.sol(u[a])
        if b.any():
            out[:, b] = early.sol(u[b])
        return out

    us = np.linspace(0.05, 1.5, 59)
    worst = max(float(np.max(np.abs(np.column_stack([state(u)[:n, 0], state(u)[n:2 * n, 0]])
                                    - np.column_stack([ring_x(u) * np.cos(alpha), ring_y(u) * np.sin(alpha)]))))
                for u in us)
    ck.add(f"{METRIC}: the ring is the ellipse of semi-axes 3t^(2/5) - 2t^(3/5) and (t^(6/5) + 6t^(-1/5))/7", worst, 1e-8)
    ck.add(f"{METRIC}: toward u = 0 the ring is squeezed along x and stretched along y",
           float(ring_x(1e-6) + 1 / ring_y(1e-6)), 0.25)
    frames_u, keys = em.movie_values(KEYS, 0.025)
    frames = []
    for u in [round(u, 9) for u in frames_u]:
        sl = em.FlatPlane(src, METRIC, "brinkmann", "x", "y", {"u": repr(u), "v": 0}, params=dict(SCHWARZSCHILD))
        where = f"{METRIC}, cu = {u:g}L"
        plane = em.disc(sl, "plane", TOP, "the axis of the wave", "the wave front runs on, flat, to infinity", [],
                        2 * TOP)
        ck.isometry(where, plane)
        w = state(u)[:, 0]
        cx, cy = np.append(w[:n], w[0]), np.append(w[n:2 * n], w[n])
        ring, dots = em.particles(ck, where, sl, plane, cx, cy)
        label = "$cu = L$" if u == 1 else f"$cu = {u:g}L$"
        frames.append(em.Surface([plane], label=label, time=u, curves=[ring], dots=dots))
    surfaces = [frames[i] for i in keys]

    def rows(u):
        w = state(u)
        return np.abs(w[0]), np.abs(w[n + 90])

    def on_row(u, a, b):
        w = state(u)[:, 0]
        return float(np.max(np.abs(np.column_stack([w[:n], w[n:2 * n]])
                                   - np.column_stack([a * np.cos(alpha), b * np.sin(alpha)]))))
    tube = em.stack(ck, METRIC, surfaces, rows, LIFT, on_row, 2 * TOP, "the tube runs on after $cu = 1.5L$")
    tube_fig = em.stack_figure(tube, 2 * TOP, "$cu/L$", [
        ("fill", "cover", "the ring at each $u$"),
        ("line", "particles", "the ring at six moments"),
        ("line", "worldline", "twelve world lines"),
        ("line", "axis", "the axis")])
    fig, played = em.ring_movie(frames, 2 * TOP, "$cu/L$")
    fig.legend("fill", "cover", "the wave front, flat")
    fig.legend("line", "particles", "the ring, twelve particles marked")
    fig.legend("line", "meridian", "lines from the axis every $30°$")
    settings = "$\\omega_1^2 = 6/25$, $\\omega_2^2 = -6/25$, the member of Schwarzschild's singularity, with $L$ any length."
    return [em.view("tube", "The ring's world tube", "$L$", [tube], tube_fig, settings=settings,
                    height="$cu/L$, a height of $2L$ for each $L$ of $cu$"),
            em.view("ring", "A ring of particles", "$L$", surfaces, fig.done(), movie=played, settings=settings)]


# ---------------------------------------------------------------- conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    cf.CAPTIONS[(METRIC, "brinkmann")] = [
        "The axis $x = y = 0$ of the Brinkmann chart, where the metric is $-2c\\,du\\,dv$ for every member, by "
        "$p = \\arctan(v/L)$ and $q = \\arctan(cu/L)$, with $L$ any length: the half $u > 0$ of the plane of flat space, bounded "
        "below by the null singularity $u = 0$."]


def conformal_views(ck, src, cf):
    """The axis plane x = y = 0 of the Brinkmann chart, where every Christoffel symbol that would turn
    a geodesic off it vanishes and the metric is -2c du dv, checked on the published metric: in
    p = arctan(v/L) and q = arctan(cu/L) it is -2 dp dq/(cos^2 p cos^2 q), so the half u > 0 is the
    square 0 < q < pi/2, -pi/2 < p < pi/2 of the drawing's null coordinates, with the singularity on
    q = 0. Each moment of the ring, the wave front u = t on v = 0, meets the axis in the event
    p = 0, q = arctan(t)."""
    PI, HALF = cf.PI, cf.HALF
    name = METRIC
    plane = cf.Plane(src, METRIC, "brinkmann", ("u", "v"), {"x": "0", "y": "0"}, dict(SCHWARZSCHILD))

    def pq(u, v):
        return np.arctan(np.asarray(v, dtype=float)), np.arctan(np.asarray(u, dtype=float))

    ck.chart(f"{name}, the axis plane", plane, pq, ck.uniform(0.01, 8), ck.uniform(-20, 20), lambda u, v: (1, 1))
    u, v = ck.uniform(0.01, 8), ck.uniform(-20, 20)
    g00, g01, g11, *_ = plane.metric(u, v)
    ck.limit(f"{name}: the metric on the axis is -2c du dv", np.concatenate([g00, g11, g01 + 1]), 0, 1e-12)
    box = [-HALF - 0.2, PI + 0.2, -HALF - 0.2, PI + 0.2]
    v_ = cf.View("brinkmann", "The Axis Plane", box, "brinkmann")
    half = [cf.point(-HALF, 0), cf.point(HALF, 0), cf.point(HALF, HALF), cf.point(-HALF, HALF)]
    v_.fill("region", half)
    v_.fill("cover", half)
    s = cf.spread(-np.inf, np.inf, 400, 8)
    for cu in (0.25, 0.5, 1.0, 2.0, 4.0):
        v_.curve("t", np.arctan(s), np.full_like(s, math.atan(cu)))
    for vv in (-4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0):
        v_.curve("r", np.full_like(s, math.atan(vv)), np.arctan(np.abs(s)))
    v_.segment("singular", (-HALF, 0.0), (HALF, 0.0), zig=True)
    v_.line("boundary", [[cf.point(HALF, 0.0), cf.point(HALF, HALF), cf.point(-HALF, HALF), cf.point(-HALF, 0.0)]])
    v_.label(( 0.0, 0.0), "$u = 0$", "tr", dx=-6, dy=4)
    v_.label((HALF, HALF), "$u, v \\to \\infty$", "b", dy=-6)
    v_.label((HALF, 0.25), "$v \\to \\infty$", "br", dx=-4)
    v_.label((-HALF, 0.25), "$v \\to -\\infty$", "bl", dx=4)
    v_.legend("cover", "the half $u > 0$ of the axis plane")
    v_.legend("t", "$cu$ constant")
    v_.legend("r", "$v$ constant")
    v_.legend("singular", "the null singularity $u = 0$, where the tidal forces diverge")
    v_.legend("boundary", "$u$ or $v$ infinite")
    for m in cf.slices.moments(METRIC):
        v_.slice(m, points=[(0.0, math.atan(m.time))])
    return [v_]
