"""The drawings of the fluid/gravity correspondence, each of the moving black brane at rest, zeta = 0, at b = 1
and L = 1, where every coordinate is a pure number in units of L and the horizon is r = 1/b = 1.

At rest the brane's chart is the black brane of Bhattacharyya, Hubeny, Minwalla, and Rangamani's (2.5),
ds^2 = L^2 (2 dv dr - r^2 f dv^2 + r^2 (dx^2 + dy^2 + dz^2)), f = 1 - 1/(b^4 r^4), so the plane of v and r
(x = y = z = 0) has g^rr = r^2 f = (r^4 - 1)/r^2 at b = 1 and the tortoise coordinate

    r_* = int dr/(r^2 f) = (1/4) ln|(r - 1)/(r + 1)| + (1/2) arctan r,

which vanishes at r = 0 and tends to pi/4 on the conformal boundary. The static time of the brane at rest is
t = v - r_*, and its moment t = 0, v = r_*, is the moment every drawing marks:

    spacetime diagram   the plane of v and r against v - r, whose ingoing rays are v constant and whose
                        outgoing rays are v - 2 r_* constant, closed forms;
    embedding diagram   the surface swept through every r by the circle x^2 + y^2 = 1 of the plane z = 0 at
                        the moment v = r_*: rotation of the plane of x and y about the origin is an isometry of
                        the brane at rest, so the circle closes in the spacetime itself, and its circumference
                        is 2 pi r L. The slice has dl^2 = dr^2/(r^2 f) + r^2 dphi^2, with a throat at the
                        horizon r = 1 joining two exteriors, level where r^4 - r^2 - 1 = 0, r = 1.2720, and
                        drawn on in three dimensional Minkowski space beyond, as the black string of the
                        topological black holes is, to r = 3;
    conformal diagram   the tower of the planar black hole of anti-de Sitter space, Kruskal's
                        UV = (1 - r)/(1 + r) exp(2 arctan r), 1 on the singularity r = 0 and -e^pi on the
                        boundary, the ingoing chart covering the exterior and the black hole;
    curvature figure    the stored K = 8(5 + 9/(b^8 r^8))/L^4 against r; the stored Ricci scalar is -20/L^2.

The shear flow is not drawn: at the small a its chart holds, its plane of v and r is the brane's to the eye.
fluid_gravity.md beside this file records every choice.
"""
import math

import numpy as np

METRIC = "fluid_gravity"
SYSTEM = "moving_brane"
VIEW = "brane"
PARAMS = {"b": "1", "zeta": "0", "L": "1"}
PLANE = {"x": "0", "y": "0", "z": "0"}
LABEL = "$v = r_*$"
SETTINGS = "$b = 1$, $\\zeta = 0$, $L = 1$."
RSTAR = "$r_* = \\frac{1}{4}\\ln|(r - 1)/(r + 1)| + \\frac{1}{2}\\arctan r$"
MOMENT_SETTINGS = f"$b = 1$, $\\zeta = 0$, $L = 1$, {RSTAR}."
EMBED_SETTINGS = f"$b = 1$, {RSTAR}."            # the view's label says the brane is at rest, and its unit is L
LEVEL = math.sqrt((1 + math.sqrt(5)) / 2)       # r^4 - r^2 - 1 = 0, where the embedded surface lies level
TOP = 3.0                                        # the embedded surface is drawn out to r = 3


def rstar(r):
    """The tortoise coordinate of the brane at rest at b = 1, (1/4) ln|(r - 1)/(r + 1)| + (1/2) arctan r."""
    r = np.asarray(r, dtype=float)
    with np.errstate(divide="ignore"):
        return 0.25 * np.log(np.abs((r - 1) / (r + 1))) + 0.5 * np.arctan(r)


# ---------------------------------------------------------------- the spacetime diagram

def register_null(nr):
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, SYSTEM, "finkelstein", "against $v - r$", ("v", "r"), (0, 3, -3, 0), "$r$", "$v - r$",
        PARAMS, PLANE, to_display=nr.FINKELSTEIN_IN, orient="ingoing"))
    nr.CAPTIONS[(METRIC, SYSTEM, "finkelstein")] = [
        "The plane of $v$ and $r$ ($x = y = z = 0$) of the brane at rest, with the ingoing rays at 45°, the outgoing "
        f"rays $v - 2r_*$ constant, {RSTAR}, vertical at the horizon $r = 1/b$, and every future cone inside it "
        "pointing to the singularity $r = 0$."]
    nr.CLOSED_FORMS[(METRIC, SYSTEM, "finkelstein")] = (
        lambda v, r: v, lambda v, r: v - 2 * rstar(r), lambda v, r: np.abs(r - 1) > 0.05)


# ---------------------------------------------------------------- the moment on the other drawings

def register_slices(sl):
    def marks():
        m, = sl.moments(METRIC, VIEW)
        lo, hi = m.reach(SYSTEM, "r")
        r = sl.near(lo, hi)
        return [sl.Mark(m, [np.column_stack([rstar(r), r])], label=LABEL)]
    sl.FLAT[(METRIC, SYSTEM, "finkelstein")] = marks
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding_views(eb, ck, src)
    eb.CAPTIONS[(METRIC, VIEW)] = [
        "The circle $x^2 + y^2 = 1$, $z = 0$, swept through every $r$ at the moment $v = r_*$, with a throat at "
        "the horizon joining two exteriors."]


def embedding_views(eb, ck, src):
    """The moment v = r_* at b = 1 on the surface of r and the circle x = cos(phi), y = sin(phi) of the plane z = 0,
    pulled back from the published metric of the chart: g_rr = 2 r_*' - r^2 f r_*'^2 = 1/(r^2 f) and
    g_phiphi = r^2, so the circles grow as r and the surface rises at dz/dr = sqrt(1/(r^2 f) - 1). It runs
    through the bifurcation surface r = 1, its throat, into the second exterior and lies level where
    r^2 f = 1, r^4 - r^2 - 1 = 0. Beyond it every circle grows faster than the distance out to it, which is
    checked, and the slice is drawn on in three dimensional Minkowski space at dZ/dr = sqrt(1 - 1/(r^2 f));
    between the horizon and the level circle no surface of Minkowski space carries it, which is checked too.
    Each exterior is a piece in flat space and a piece in Minkowski space started where the first ends, and
    they meet in one circle with one tangent."""
    import sympy as sp
    name = "moving black brane at rest"
    numbers = {"b": 1, "zeta": 0, "L": 1}
    along = {"v": "log((r - 1)/(r + 1))/4 + atan(r)/2"}
    swept = {"x": "cos(x)", "y": "sin(x)"}

    def cut(space):
        return eb.Slice(src, METRIC, SYSTEM, "r", "x", {"z": 0}, numbers, along=along, swept=swept, space=space)
    sl, msl = cut("flat"), cut("minkowski")
    rh = sl.horizons()[0]
    exact_level = sp.sqrt((1 + sp.sqrt(5)) / 2)
    level = float(exact_level)
    sl.known = msl.known = {level: exact_level}
    size = 2 * TOP
    ck.add(f"{name}: the horizon is r = 1/b = 1", abs(rh - 1.0), 1e-12)
    ck.add(f"{name}: g_rr on the slice is 1/(r^2 f) = r^2/(r^4 - 1)",
           float(np.max(np.abs(sl._gxx(np.array([1.1, 1.5, 2.0, 3.0])) - np.array([1.1, 1.5, 2.0, 3.0]) ** 2
                               / (np.array([1.1, 1.5, 2.0, 3.0]) ** 4 - 1)))), 1e-12)
    ck.add(f"{name}: r^4 - r^2 - 1 vanishes at 1.2720", abs(level ** 4 - level ** 2 - 1) + abs(level - 1.2720196495), 1e-9)
    ck.add(f"{name}: the surface lies level where r^2 f = 1", abs(float(sl.defect_at(np.array([level]))[0])), 1e-12)
    ck.stops(f"{name} beyond r = 1.2720 in flat space", sl, np.linspace(level, 40, 402)[1:])
    inward = np.linspace(rh, level, 402)[1:-1]
    ck.add(f"{name}: between the horizon and r = 1.2720 no surface in Minkowski space carries the slice, "
           "(drho/dr)^2 - g_rr < 0", float(max(0.0, np.max(-msl.defect_at(inward)))), 0.0)
    if not np.all(msl.defect_at(inward) > 0):
        ck.items[-1]["ok"] = False

    join = ("at $r = 1.27$ the surface lies level, in flat space nearer the horizon and in Minkowski "
            "space beyond")
    edge = "the sheet nears a light cone as $r \\to \\infty$"
    near = eb.Piece("exterior", "sheet", sl, rh, level, 0.0, 1,
                    (("throat", "the throat $r = 1/b$, where the other exterior begins"), ("join", join)),
                    [(rh, "horizon", "$r = 1/b$"), (1.1, "r", None), (level, "space", None)], size)
    out = eb.Piece("exterior_minkowski", "sheet", msl, level, TOP, near.at(level)[1], 1, (("join", join), ("edge", edge)),
                   [(2.0, "r", None), (TOP, "r", None)], size)
    far = eb.Piece("other_exterior", "sheet2", sl, rh, level, 0.0, -1,
                   (("throat", "the throat $r = 1/b$"), ("join", join)),
                   [(1.1, "r2", None), (level, "space", None)], size)
    far_out = eb.Piece("other_exterior_minkowski", "sheet2", msl, level, TOP, far.at(level)[1], -1,
                       (("join", join), ("edge", edge)), [(2.0, "r2", None), (TOP, "r2", None)], size)
    for p in (near, out, far, far_out):
        space = "in Minkowski space" if p.sl.lorentz else "in flat space"
        ck.isometry(f"{name}, {p.id} {space}", p)
        ck.radius(f"{name}, {p.id}, rho = r {space}", p, lambda r: r, size)
    ck.join(f"{name}: the two sheets at the throat", near, rh, far, rh)
    for a, b in ((near, out), (far, far_out)):
        ck.join(f"{name}: {a.id} in flat space and {b.id} in Minkowski space at r = 1.2720", a, level, b, level)
        pa, pb = a.data()["points"][-1], b.data()["points"][0]
        ck.add(f"{name}: {a.id} and {b.id} as written, one point at r = 1.2720",
               max(abs(pa[0] - pb[0]), abs(pa[1] - pb[1]), abs(pa[2] - pb[2])), 10.0 ** -min(a.decimals, b.decimals))
    surface = eb.Surface([near, out, far, far_out])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], rh, 0.0, "$r = 1/b$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *near.at(level), "$1.27$")
    eb.ring_label(fig, [0, 0, 0], *out.at(TOP), "$3$")
    fig.legend("fill", "cover", "the exterior $r > 1/b$")
    fig.legend("line", "r", "$r$ constant, at $1.1$, $2$, and $3$")
    fig.legend("line", "r2", "the other exterior")
    fig.legend("line", "horizon", "the throat $r = 1/b$")
    fig.legend("line", "space", "the level circle $r = 1.27$, with Minkowski space beyond")
    fig.legend("line", "meridian", "the angle constant, every $15°$")
    return [eb.view(VIEW, "The brane at rest", "$L$", [surface], fig.done(), settings=EMBED_SETTINGS)]


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(cf, ck, src)
    cf.CAPTIONS[(METRIC, SYSTEM)] = [
        "The plane of $v$ and $r$ of the brane at rest, each point in the diagram a flat 3-space."]


def brane_tower(cf):
    """The Tower of the brane at rest as AdSHoleTower takes Schwarzschild-anti-de Sitter's, for the f = r^2 - 1/r^2
    of b = 1, whose numerator r^4 - 1 has the one positive root r = 1, the root -1 and the pair +-i:

        r_* = Re sum_i A_i ln(1 - r/r_i),      A_i = 1/f'(r_i) = 1/4, -1/4, -i/4, i/4,

    which vanishes at r = 0, tends to R = pi/4 as r -> infinity, and has dr_*/dr = 1/f, all checked in sympy
    on construction, and Kruskal's UV = (1 - r) exp(2k Re sum_{r_i != 1} A_i ln(1 - r/r_i)) = (1 - r)/(1 + r)
    exp(2 arctan r) with k = f'(1)/2 = 2, so B = exp(2kR) = e^pi."""
    import sympy as sp

    class BraneTower(cf.AdSHoleTower):
        def __init__(self, f, r):
            self.f_sym = sp.simplify(f)
            poles = sp.roots(sp.Poly(sp.numer(sp.together(self.f_sym)), r), multiple=True)
            self.roots = [x for x in poles if x.is_positive]
            assert len(self.roots) == 1 and len(poles) == 4, f"f has the roots {poles}"
            self.A = [sp.simplify(sp.limit((r - ri) / self.f_sym, r, ri)) for ri in poles]
            rest = sp.simplify(sp.apart(sp.together(1 / self.f_sym), r, full=True).doit()
                               - sum(Ai / (r - ri) for Ai, ri in zip(self.A, poles)))
            assert rest == 0, f"1/f is not a sum of simple poles: the remainder is {rest}"
            assert sp.simplify(sum(self.A)) == 0, "the residues of 1/f do not sum to zero"
            r_star = sum(Ai * sp.log(1 - r / ri) for Ai, ri in zip(self.A, poles))
            assert sp.simplify(sp.diff(r_star, r) - 1 / self.f_sym) == 0, "dr*/dr is not 1/f"
            fp = sp.diff(self.f_sym, r)
            self.kappa = [sp.simplify(fp.subs(r, self.roots[0]) / 2)]
            self.kp = float(self.kappa[0])
            self.rf = [float(self.roots[0])]
            self.poles = [complex(x) for x in poles]
            self.Ap = [complex(a) for a in self.A]
            self.far = float(sum(A * np.log(-1 / ri) for A, ri in zip(self.Ap, self.poles)).real)
            self.B = float(np.exp(2 * self.kp * self.far))

        def UV(self, r):
            """Kruskal's UV = (1 - r/r_h) exp(2k(r* - ln|1 - r/r_h|/2k)), one formula for every r > 0."""
            r = np.asarray(r, dtype=float)
            h = self.rf[0]
            rest = sum(A * np.log(1 - r / ri) for A, ri in zip(self.Ap, self.poles) if abs(ri - h) > 1e-12).real
            return (1 - r / h) * np.exp(2 * self.kp * rest)

    return BraneTower


def conformal_views(cf, ck, src):
    """The maximal extension of the brane at rest, at b = 1 and L = 1: the tower of brane_tower, drawn as
    Schwarzschild-anti-de Sitter's is. With p = arctan U and q = arctan V, r = 0 lies on T = +-pi/2 and the
    boundary on tan p tan q = -B, which reaches X = 2 arctan sqrt(B) = 2.732 on T = 0. The ingoing chart's
    V = exp(k v), U = UV(r)/V is one formula for every r > 0 and covers the exterior and the black hole; a
    light ray leaving the boundary at t = 0 has V = sqrt(B) and meets r = 0 at X = 2 arctan sqrt(B) - pi/2 =
    1.161, on its own side of the axis. The plane is checked against the published metric and inverse at
    random points, and every limit below against its closed form."""
    HALF, Q4 = cf.HALF, cf.Q4
    name = "moving black brane at rest"
    pl = cf.Plane(src, METRIC, SYSTEM, ("v", "r"), PLANE, PARAMS)
    T = brane_tower(cf)(pl.gi[1, 1], pl.x1)
    k, R, B = T.kp, T.far, T.B
    ck.limit(f"{name}: the horizon is the positive root of the published g^rr, at r = 1/b", T.rf, [1.0], 1e-12)
    ck.limit(f"{name}: the surface gravity is 2/b, so T = 1/(pi b)", [k, k / (2 * np.pi)], [2.0, 1 / np.pi], 1e-12)

    def ingoing(w, r):
        w, r = np.asarray(w, dtype=float), np.asarray(r, dtype=float)
        return np.arctan(T.UV(r) * np.exp(-k * w)), cf.atan_exp(k * w)
    ck.chart(f"{name}, the ingoing chart", pl, ingoing, ck.uniform(-4, 4), ck.uniform(0.01, 40),
             lambda w, r: (np.ones_like(r), -(60 + 1 / np.asarray(r, dtype=float) ** 2)))

    rr = np.linspace(0.05, 5, 50)
    ck.limit(f"{name}: UV is (1 - r)/(1 + r) exp(2 arctan r)", T.UV(rr), (1 - rr) / (1 + rr) * np.exp(2 * np.arctan(rr)), 1e-12)
    for cell, sel in (("I", rr > 1.001), ("II", rr < 0.999)):
        pp, qq = T.pq(cell, 0.3 + 0 * rr[sel], rr[sel])
        ck.limit(f"{name}, {cell}: tan p tan q is Kruskal's UV", np.tan(pp) * np.tan(qq), T.UV(rr[sel]), 1e-8)
    ck.limit(f"{name}: r* is (1/4) ln|(r - 1)/(r + 1)| + (1/2) arctan r", T.rstar(rr[rr != 1]), rstar(rr[rr != 1]), 1e-12)
    ck.limit(f"{name}: r* vanishes at r = 0", T.rstar(np.array([0.0, 1e-9])), [0, 0], 1e-8)
    ck.limit(f"{name}: r* tends to R = pi/4 as r -> infinity", [float(T.rstar(np.array([1e9]))[0]), R],
             [np.pi / 4, np.pi / 4], 1e-8)
    ck.limit(f"{name}: B = exp(2kR) = e^pi", B, np.exp(np.pi), 1e-9)
    p, q = T.pq("II", np.array([-1.0, 0, 1]), np.full(3, 1e-9))
    ck.limit(f"{name}: r -> 0 in the black hole lands on T = pi/2", p + q, [HALF] * 3)
    p, q = T.pq("I", np.array([-0.5, 0, 0.5]), np.full(3, 1e9))
    ck.limit(f"{name}: r -> infinity lands on the boundary tan p tan q = -B", np.tan(p) * np.tan(q), [-B] * 3, 1e-6)
    ck.limit(f"{name}: the boundary crosses T = 0 at X = 2 arctan sqrt(B)", (q - p)[1], 2 * np.arctan(np.sqrt(B)), 1e-8)
    p, q = T.pq("I", np.array([0.5]), np.array([1 + 1e-12]))
    ck.limit(f"{name}: r -> 1/b at fixed t lands on the bifurcation surface", cf.point(p[0], q[0]), [0, 0], 1e-4)
    ck.limit(f"{name}: the ingoing and static coordinates put one event at one point",
             ingoing(0.4 + T.rstar(3.0), 3.0), T.pq("I", 0.4, 3.0), 1e-12)
    p, q = ingoing(np.array([R]), np.array([1e-12]))
    ray = 2 * np.arctan(np.sqrt(B)) - HALF
    ck.limit(f"{name}: the ray leaving the boundary at t = 0 meets r = 0 at X = 2 arctan sqrt(B) - pi/2, "
             "on its own side", [(q - p)[0], (p + q)[0]], [ray, HALF], 1e-9)
    ck.limit(f"{name}: that X is 1.161", ray, 1.161, 1e-3)
    K = pl.kretschmann
    ck.diverges(f"{name}: the Kretschmann scalar diverges at r = 0", K(0, 1e-2), K(0, 1e-3))
    ck.finite(f"{name}: the Kretschmann scalar is finite at r = 1/b", K(np.zeros(3), np.array([0.999, 1, 1.001])))

    reach = 2 * np.arctan(np.sqrt(B))
    box = [-reach - 0.3, reach + 0.3, -HALF - 0.25, HALF + 0.25]
    bp, bq = T.boundary()
    right = [cf.point(a, b) for a, b in zip(bp, bq)]
    left = [[-x, t_] for x, t_ in right[::-1]]
    named = min(right, key=lambda at: abs(at[1] - 1.2))
    R_OUT, R_IN = (1.25, 1.5, 2, 4), (0.5,)
    t = cf.spread(-np.inf, np.inf, 500, 6)
    v = cf.View(SYSTEM, "Brane at rest", box, SYSTEM)
    v.fill("region", right + left)
    v.fill("cover", [[0, 0]] + right + [[-HALF, HALF]])
    for r in R_OUT + R_IN:
        v.curve("r", *ingoing(t, np.full_like(t, r)))
    rr = cf.spread(0, np.inf, 600, 14)
    for w in (-0.4, 0, 0.4, 0.8, 1.2):
        v.curve("null", *ingoing(np.full_like(rr, w), rr))
    v.curve("boundary", bp, bq)
    v.curve("boundary", -bq, -bp)
    v.line("horizon", [[[-HALF, -HALF], [HALF, HALF]], [[HALF, -HALF], [-HALF, HALF]]])
    v.line("singular", [[[-HALF, HALF], [HALF, HALF]], [[-HALF, -HALF], [HALF, -HALF]]], zig=True)
    v.label_xt([0, HALF], "$r = 0$", "b", dy=-8)
    v.label_xt([0, -HALF], "$r = 0$", "t", dy=8)
    v.label_xt(named, "$r \\to \\infty$", "l", "small", dx=6)
    v.label_xt([-named[0], named[1]], "$r \\to \\infty$", "r", "small", dx=-6)
    v.label_xt([-Q4, Q4], "$1/b$", "tr", "small", dx=-6, dy=2)
    v.label_xt([1.6, -0.6], "exterior", cls="region")
    v.label_xt([-1.6, -0.6], "exterior", cls="region")
    v.label_xt([0, 1.15], "black hole", cls="region")
    v.label_xt([0, -1.15], "white hole", cls="region")
    v.legend("cover", "the region $v$ and $r$ cover")
    v.legend("r", "$r$ constant, at " + cf.listed(R_IN + R_OUT))
    v.legend("null", "$v$ constant, an ingoing light ray")
    v.legend("horizon", "the horizon $r = 1/b$")
    v.legend("boundary", "the conformal boundary $r \\to \\infty$, timelike")
    v.legend("singular", "the singularity $r = 0$")
    v.set(settings=MOMENT_SETTINGS)
    moment, = cf.slices.moments(METRIC, VIEW, label=LABEL)
    lo, hi = moment.reach(SYSTEM, "r")
    v.slice(moment, [cf.through_bifurcation(T, ("I'", "I"), hi, lo)])
    return [v]


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def curvature(cv, ck, src):
    """K against r from the stored scalar of the moving brane at b = 1 and L = 1, which depends on neither zeta
    nor the coordinates but r: K = 8(5 + 9/(b^8 r^8))/L^4, finite, 112/L^4, at the horizon r = 1/b, growing
    without bound toward the singularity r = 0, and falling to 40/L^4, the value of anti-de Sitter space of five
    dimensions, toward the boundary. The stored Ricci scalar is the constant -20/L^2, which is checked and not
    drawn. Every sample is held in sixty digits to the stored scalar and inside its scale."""
    params = {"b": 1.0, "L": 1.0}
    K = cv.Published(src, METRIC, SYSTEM, "kretschmann", ["r"], list(params))
    R = cv.Published(src, METRIC, SYSTEM, "ricci_scalar", ["r"], list(params))
    lo, hi = 0.3, 4.0
    x_axis = cv.axis("$r$", lo, hi)
    scale = {"kind": "log", "from": 1e1, "to": 1e7}
    aspect = 2
    panels = [{"id": "K", "name": "$K\\,L^4$", "aspect": aspect, "scale": scale, "ticks": cv.value_ticks(scale)}]
    cv.shape_checks(ck, METRIC, [aspect])
    vals = list(params.values())
    name = "moving black brane at rest"
    rs = np.linspace(lo, hi, cv.SAMPLES)
    sampled = K(rs, *vals)
    ck(f"{name}: R is -20/L^2", abs(float(R.exact([1.7] + vals)) + 20) < 1e-12)
    ck(f"{name}: K is 112/L^4 at the horizon r = 1/b", abs(float(K.exact([1.0] + vals)) - 112) < 1e-12)
    ck(f"{name}: K is 8(5 + 9/r^8) at b = L = 1",
       float(np.max(np.abs(sampled - 8 * (5 + 9 / rs ** 8)) / sampled)) < 1e-12)
    ck(f"{name}: K falls outward", bool(np.all(np.diff(sampled) < 0)))
    ck(f"{name}: K grows without bound toward r = 0",
       float(K.exact([1e-3] + vals)) > 1e6 * float(K.exact([1e-1] + vals)) > 0)
    ck(f"{name}: far out K tends to 40/L^4", abs(float(K.exact([1e4] + vals)) - 40) < 1e-9)
    up, down = cv.beyond(K, x_axis, scale, vals)
    ck(f"{name}: K stays inside its panel", not up and not down)
    curves = cv.line_curves(ck, METRIC, "K", "K", K, "r", x_axis, scale, cv.PLOT_W / aspect, params)
    return [{
        "id": "radial", "system": SYSTEM, "label": "Along $r$", "kind": "line", "x": x_axis, "panels": panels,
        "curves": curves, "marks": [{"class": "horizon", "x": 1.0}],
        "legend": [["line", "K", "$K$, the Kretschmann scalar"], ["line", "horizon", "the horizon $r = 1/b$"]],
        "caption": ["The Kretschmann scalar of the brane at rest ($b = 1$) against $r$, $112/L^4$ at the horizon "
                    "$r = 1/b$, diverging toward the singularity $r = 0$ and falling to $40/L^4$ toward the "
                    "boundary."],
        "settings": SETTINGS,
        "clip": "We draw $K\\,L^4$ on a logarithmic scale from $10$ to $10^7$; every value drawn lies within it.",
    }]
