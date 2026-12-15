"""The drawings of the black holes of Martinez, Troncoso and Zanelli. mtz_black_holes.md beside this file
records every choice.

The de Sitter hole is drawn at m = 1, the unit of its lengths, and Lambda = 27/(256 m^2), so l = 16m/3 and

    f = (1 - m/r)^2 - Lambda r^2/3 = 0  at  r_- = (4 sqrt 7 - 8)m/3 = 0.861m,  r_+ = 4m/3,  r_c = 4m,

and at the negative root -(4 sqrt 7 + 8)m/3; it is the lukewarm Reissner-Nordstrom-de Sitter hole that
reissner_nordstrom_de_sitter draws, with r_s = 2m. The hyperbolic hole is drawn at l = 1 and mu = 2l, where
F = r^2/l^2 - (1 + mu/r)^2 = (r - 2l)(r + l)(r^2 + lr + 2l^2)/(l^2 r^2) has the one horizon r_+ = 2l, in
both frames: the two metrics differ by the factor r(r + 2mu)/(r + mu)^2, positive for r > 0, so they share
one tortoise coordinate and one conformal diagram. The family of three dimensions is drawn at l = 1,
B = l/2 and nu = 1, where Fh = (rho^3 - 3rho/2 - 1/2)/(l^2 rho) = (rho + 1)(rho^2 - rho - 1/2)/(l^2 rho)
has the one horizon rho_+ = (1 + sqrt 3)l/2, which is r_+ = rho_+^2/(rho_+ + B) = l in the frame of
minimal coupling; there H = rho, the two frames share the tortoise coordinate int drho/Fh, and the
metrics differ by (rho/(rho + B))^2, positive for rho > 0.

The embedding diagram draws the moment t = 0 of the de Sitter hole between its event and cosmological
horizons, as Kottler's is drawn, and the moment t = 0 of the family of three dimensions in the frame of
conformal coupling through both exteriors, as the dressed hole's is drawn. The curvature figure is each
chart's stored Kretschmann scalar against its radius.
"""
import math

import numpy as np

METRIC = "mtz_black_holes"
DS, HYP, HYPC, THREE, THREEC = ("de_sitter", "hyperbolic", "hyperbolic_conformal", "three_dimensional",
                                "three_dimensional_conformal")
P_DS = {"m": 1, "Lambda": "27/256"}
P_HYP = {"mu": 2, "l": 1}
P_3 = {"l": 1, "B": "1/2", "nu": 1}
FIX4 = {"theta": "pi/2", "varphi": "0"}
FIX_HYP = {"theta": "1", "varphi": "0"}
FIX3 = {"varphi": "0"}
M, LAM = 1.0, 27 / 256
L_DS = math.sqrt(3 / LAM)                         # 16/3
RM, RP, RC = (4 * math.sqrt(7) - 8) / 3, 4 / 3, 4.0
MU, L = 2.0, 1.0
RH = 2.0                                          # the horizon of the hyperbolic hole
B, NU = 0.5, 1.0
RHO_P = (1 + math.sqrt(3)) / 2                    # the horizon of the family of three dimensions, in rho
TOP3 = 3.0
S_DS = "$m = 1$ and $\\Lambda = 27/(256m^2)$, so $r_+ = 4m/3$ and $r_c = 4m$."
S_HYP = "$l = 1$ and $\\mu = 2l$, so $r_+ = 2l$."
S_3 = "$l = 1$, $B = l/2$, and $\\nu = 1$, so $\\rho_+ = (1 + \\sqrt{3})l/2$ and $r_+ = l$."


def f_ds(r):
    r = np.asarray(r, dtype=float)
    return (1 - M / r) ** 2 - LAM * r ** 2 / 3


def F_hyp(r):
    r = np.asarray(r, dtype=float)
    return r ** 2 / L ** 2 - (1 + MU / r) ** 2


def F_3(rho):
    rho = np.asarray(rho, dtype=float)
    return rho ** 2 / L ** 2 - (1 + NU) * (3 * B ** 2 / L ** 2 + 2 * B ** 3 / (L ** 2 * rho))


def H_of(r):
    r = np.asarray(r, dtype=float)
    return (r + np.sqrt(r * r + 4 * B * r)) / 2


def bisect(f, lo, hi, n=200):
    a, b = lo, hi
    for _ in range(n):
        m = 0.5 * (a + b)
        if (f(a) < 0) == (f(m) < 0):
            a = m
        else:
            b = m
    return 0.5 * (a + b)


LEVEL3 = bisect(lambda x: float(F_3(x)) - 1.0, RHO_P + 1e-9, TOP3)   # Fh = 1, where the slice lies level


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, DS, "radial", "$t$ and $r$", ("t", "r"), (0, 5, -2.5, 2.5), "$r/m$", "$ct/m$", P_DS, FIX4,
        orient="split", split=2.0, areal=True))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, HYP, "radial", "$t$ and $r$", ("t", "r"), (0, 4, -2, 2), "$r/l$", "$ct/l$", P_HYP, FIX_HYP,
        orient="ingoing"))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, HYPC, "radial", "$t$ and $r$", ("t", "r"), (0, 4, -2, 2), "$r/l$", "$ct/l$", P_HYP, FIX_HYP,
        orient="ingoing"))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, THREE, "radial", "$t$ and $r$", ("t", "r"), (0, 3, -1.5, 1.5), "$r/l$", "$ct/l$", P_3, FIX3,
        orient="ingoing"))
    nr.DIAGRAMS.append(nr.Diagram(
        METRIC, THREEC, "radial", "$t$ and $\\rho$", ("t", "\\rho"), (0, 3, -1.5, 1.5), "$\\rho/l$", "$ct/l$",
        P_3, FIX3, orient="ingoing"))
    nr.CAPTIONS[(METRIC, DS, "radial")] = [
        "The plane of $t$ and $r$ ($\\theta = \\pi/2$) of the de Sitter hole ($\\Lambda = 27/(256m^2)$), each point a "
        "2-sphere. The cones close at the inner horizon $r = 0.861m$, the event horizon $r = 4m/3$, and the cosmological "
        "horizon $r = 4m$, and the scalar field diverges at $r = m$."]
    nr.CAPTIONS[(METRIC, HYP, "radial")] = [
        "The plane of $t$ and $r$ of the hyperbolic hole with minimal coupling ($\\mu = 2l$), the same at every point "
        "of the hyperbolic plane. The cones close at the horizon $r = 2l$, and inside it every cone points to the "
        "singularity $r = 0$."]
    nr.CAPTIONS[(METRIC, HYPC, "radial")] = [
        "The plane of $t$ and $r$ of the hyperbolic hole with conformal coupling ($\\mu = 2l$), the same at every point "
        "of the hyperbolic plane. The cones close at the horizon $r = 2l$, and inside it every cone points to the "
        "singularity $r = 0$."]
    nr.CAPTIONS[(METRIC, THREE, "radial")] = [
        "The plane of $t$ and $r$ ($\\varphi = 0$) of the member $\\nu = 1$ with minimal coupling ($B = l/2$), each "
        "point a circle. The cones close at the horizon $r = l$, and inside it every cone points to the singularity "
        "$r = 0$."]
    nr.CAPTIONS[(METRIC, THREEC, "radial")] = [
        "The plane of $t$ and $\\rho$ ($\\varphi = 0$) of the member $\\nu = 1$ with conformal coupling ($B = l/2$), "
        "each point a circle. The cones close at the horizon $\\rho = (1 + \\sqrt{3})l/2$, and inside it every cone "
        "points to the singularity $\\rho = 0$."]


HIDDEN = {
    (METRIC, HYP, "radial"): "the hyperbolic hole, whose moments are not embedded",
    (METRIC, HYPC, "radial"): "the hyperbolic hole, whose moments are not embedded",
    (METRIC, THREE, "radial"): "the frame of minimal coupling, another metric than the frame of conformal coupling embedded",
}


def slice_table(slices):
    """The moment t = 0 of each embedding view on the spacetime diagram of its own chart."""
    def de_sitter():
        return slices.one(METRIC, lambda m: slices.along(0.0, *m.reach(DS, "r")), view_id="de_sitter")

    def three():
        return slices.one(METRIC, lambda m: slices.along(0.0, *m.reach(THREEC, "\\rho")), view_id="three")
    return {(METRIC, DS, "radial"): de_sitter, (METRIC, THREEC, "radial"): three}


# ---------------------------------------------------------------- embedding diagram

def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "de_sitter")] = [
        "The moment $t = 0$ of the de Sitter hole ($\\theta = \\pi/2$) from the throat $r_+$ to the widest circle "
        "$r_c$, and on into the next static region."]
    em.CAPTIONS[(METRIC, "three")] = [
        f"The moment $t = 0$ of the member $\\nu = 1$ through both exteriors, in Euclidean space to "
        f"$\\rho = {LEVEL3:.2f}\\,l$ and in Minkowski space beyond."]


def embedding_views(ck, src, em):
    import sympy as sp
    views = []
    # The de Sitter hole, as Kottler's slice: dz/dr = sqrt(1/f - 1) is real from r_+ to r_c, where f < 1, and
    # diverges at both ends.
    name = "de Sitter hole"
    sl = em.Slice(src, METRIC, DS, "r", "\\varphi", {"t": 0, **em.EQUATOR}, P_DS)
    roots = sorted(sl.horizons())
    ck.add(f"{name}: the horizons are r_- = (4 sqrt 7 - 8)/3, r_+ = 4/3 and r_c = 4",
           abs(roots[-3] - RM) + abs(roots[-2] - RP) + abs(roots[-1] - RC), 1e-10)
    rr = np.linspace(RP, RC, 2002)[1:-1]
    ck.add(f"{name}: f < 1 between the horizons, so the slice lies in Euclidean space",
           float(max(0.0, np.max(f_ds(rr)) - 1 + 1e-9)), 0.0)
    size = 2 * RC
    radii = (2.0, 2.5, 3.0, 3.5)
    near = em.Piece("static", "sheet", sl, RP, RC, 0.0, 1,
                    (("throat", "the throat $r = r_+$, the bifurcation sphere of the event horizon, where the slice "
                                "runs on into another static region"),
                     ("join", "the widest circle $r = r_c$, the bifurcation sphere of the cosmological horizon, where "
                              "the slice runs on into the next static region")),
                    [(RP, "horizon", "$r = r_+$")] + [(r, "r", None) for r in radii] + [(RC, "horizon", "$r = r_c$")],
                    size)
    far = em.Piece("next", "sheet2", sl, RP, RC, 2 * near.z[-1], -1,
                   (("throat", "the throat $r = r_+$ of the next event horizon"), ("join", "the widest circle $r = r_c$")),
                   [(RP, "horizon", None)] + [(r, "r2", None) for r in radii], size)
    for p in (near, far):
        ck.isometry(f"{name}, the {p.id} region", p)
        ck.radius(f"{name}, the {p.id} region, rho = r", p, lambda r: r, size)
    ck.join(f"{name}, the two static regions at r_c", near, RC, far, RC)
    surface = em.Surface([near, far])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *near.at(RP), "$r = r_+$", dx=10)
    em.ring_label(fig, [0, 0, 0], *near.at(RC), "$r = r_c$", dx=10)
    fig.legend("fill", "cover", "the region $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, at $2$, $2.5$, $3$, and $3.5\\,m$")
    fig.legend("line", "r2", "the same, the next static region")
    fig.legend("line", "horizon", "$r_+$ and $r_c$")
    fig.legend("line", "meridian", "$\\varphi$ constant, every $15°$")
    views.append(em.view("de_sitter", "de Sitter hole", "$m$", [surface], fig.done(), settings=S_DS))

    # The family of three dimensions in the frame of conformal coupling, as the dressed hole is drawn: in flat
    # space from the bifurcation circle to the level circle Fh = 1, and in Minkowski space beyond it.
    name = "three dimensions"
    sl = em.Slice(src, METRIC, THREEC, "\\rho", "\\varphi", {"t": 0}, P_3)
    msl = em.Slice(src, METRIC, THREEC, "\\rho", "\\varphi", {"t": 0}, P_3, space="minkowski")
    x = sp.Symbol("x")
    exact = sp.CRootOf(2 * x ** 3 - 5 * x - 1, 2)
    ck.add(f"{name}: the level circle Fh = 1 is the largest root of 2rho^3 - 5rho - 1", abs(float(exact) - LEVEL3), 1e-12)
    sl.known = msl.known = {LEVEL3: exact}
    rp = max(sl.horizons())
    ck.add(f"{name}: the horizon is rho_+ = (1 + sqrt 3)/2", abs(rp - RHO_P), 1e-12)
    ck.add(f"{name}: the surface lies level where Fh = 1", abs(float(sl.defect_at(np.array([LEVEL3]))[0])), 1e-9)
    ck.stops(f"{name}, beyond Fh = 1 in flat space", sl, np.linspace(LEVEL3, 40, 402)[1:])
    inward = np.linspace(rp, LEVEL3, 402)[1:-1]
    ck.add(f"{name}: between rho_+ and Fh = 1 no surface in Minkowski space carries the slice",
           float(max(0.0, np.max(-msl.defect_at(inward)))), 0.0)
    if not np.all(msl.defect_at(inward) > 0):
        ck.items[-1]["ok"] = False
    size = 2 * TOP3
    join = ("where $g_{\\rho\\rho} = 1$ the surface lies level, in Euclidean space nearer the horizon and in "
            "Minkowski space beyond")
    edge = "the sheet runs on toward a light cone, to $\\rho \\to \\infty$"
    near = em.Piece("exterior", "sheet", sl, rp, LEVEL3, 0.0, 1,
                    (("throat", "the throat $\\rho = \\rho_+$, the bifurcation circle, where the other exterior begins"),
                     ("join", join)),
                    [(rp, "horizon", "$\\rho = \\rho_+$"), (1.6, "r", None), (LEVEL3, "space", None)], size)
    out = em.Piece("exterior_minkowski", "sheet", msl, LEVEL3, TOP3, near.at(LEVEL3)[1], 1, (("join", join), ("edge", edge)),
                   [(2.4, "r", None), (TOP3, "r", None)], size)
    far = em.Piece("other_exterior", "sheet2", sl, rp, LEVEL3, 0.0, -1,
                   (("throat", "the throat $\\rho = \\rho_+$"), ("join", join)),
                   [(1.6, "r2", None), (LEVEL3, "space", None)], size)
    far_out = em.Piece("other_exterior_minkowski", "sheet2", msl, LEVEL3, TOP3, far.at(LEVEL3)[1], -1,
                       (("join", join), ("edge", edge)), [(2.4, "r2", None), (TOP3, "r2", None)], size)
    for p in (near, out, far, far_out):
        space = "in Minkowski space" if p.sl.lorentz else "in flat space"
        ck.isometry(f"{name}, {p.id} {space}", p)
        ck.radius(f"{name}, {p.id}, radius = rho {space}", p, lambda r: r, size)
    ck.join(f"{name}, the two sheets at the throat", near, rp, far, rp)
    for a, b in ((near, out), (far, far_out)):
        ck.join(f"{name}, {a.id} in flat space and {b.id} in Minkowski space where Fh = 1", a, LEVEL3, b, LEVEL3)
    surface = em.Surface([near, out, far, far_out])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], rp, 0.0, "$\\rho = \\rho_+$", dx=14)
    em.ring_label(fig, [0, 0, 0], *out.at(TOP3), "$3l$")
    fig.legend("fill", "cover", "the region $t$ and $\\rho$ cover")
    fig.legend("line", "r", "$\\rho$ constant")
    fig.legend("line", "r2", "the same, the other exterior")
    fig.legend("line", "horizon", "the throat $\\rho_+$")
    fig.legend("line", "space", "$g_{\\rho\\rho} = 1$")
    fig.legend("line", "meridian", "$\\varphi$ constant, every $15°$")
    views.append(em.view("three", "Three dimensions", "$l$", [surface], fig.done(),
                         settings=S_3 + " Beyond $g_{\\rho\\rho} = 1$, $dX^2 + dY^2 - dZ^2$."))
    return views


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


CURVES = (
    # chart, view id, label, radius, its symbol, unit, params, lo, hi, scale, horizon, caption, R in words
    (DS, "de_sitter", "de Sitter hole", "r", "$r/m$", "m", P_DS, 0.5, 5.0, (1e-2, 1e4), RP,
     "The Kretschmann scalar $K$ of the de Sitter hole ($\\Lambda = 27/(256m^2)$) against $r$, finite on its three "
     "horizons and at $r = m$, where the scalar field diverges, and growing without bound toward $r = 0$. The Ricci "
     "scalar is $4\\Lambda$ at every point."),
    (HYP, "hyperbolic", "Hyperbolic, minimal coupling", "r", "$r/l$", "l", P_HYP, 1.0, 6.0, (10.0, 1e4), RH,
     "The Kretschmann scalar $K$ of the hyperbolic hole with minimal coupling ($\\mu = 2l$) against $r$, finite on the "
     "horizon $r = 2l$ and growing without bound toward the singularity $r = 0$."),
    (HYPC, "hyperbolic_conformal", "Hyperbolic, conformal coupling", "r", "$r/l$", "l", P_HYP, 1.0, 6.0, (10.0, 1e4), RH,
     "The Kretschmann scalar $K$ of the hyperbolic hole with conformal coupling ($\\mu = 2l$) against $r$, falling to "
     "$24/l^4$ far away. The Ricci scalar is $-12/l^2$ at every point."),
    (THREEC, "three_dimensional_conformal", "Three dimensions, conformal coupling", "rho", "$\\rho/l$", "l", P_3,
     0.25, 3.0, (10.0, 1e4), RHO_P,
     "The Kretschmann scalar $K$ of the member $\\nu = 1$ with conformal coupling ($B = l/2$) against $\\rho$, finite "
     "on the horizon and falling to $12/l^4$ far away. The Ricci scalar is $-6/l^2$ at every point."),
)


def curvature_views(ck, src, cv):
    """Each chart's stored Kretschmann scalar against its radius, read from the metric file and never
    recomputed, with checks against the scalars of mtz_black_holes.py's grouped forms at points."""
    views = []
    cv.shape_checks(ck, METRIC, [2 for _ in CURVES])
    for chart, vid, label, radius, xlabel, unit, params, lo, hi, (a, b), horizon, caption in CURVES:
        xaxis = cv.axis(xlabel, lo, hi)
        scale = {"kind": "log", "from": a, "to": b}
        sym = "K\\," + unit + "^4"
        panels = [{"id": "K", "name": "$" + sym + "$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}]
        K = cv.nr_published(src, METRIC, chart, "kretschmann", [radius], list(params))
        values = np.array([float(v) for v in [params[p] if not isinstance(params[p], str) else eval(params[p])
                                              for p in params]])
        xs = np.linspace(lo, hi, 400)
        ys = K(xs, *values)
        ck(f"{METRIC} {vid}: K lies within its scale", bool(np.all(ys > a) and np.all(ys < b)))
        curves = cv.line_curves(ck, METRIC, "K", "K", K, radius, xaxis, scale, cv.PLOT_W / 2,
                                {p: float(v) for p, v in zip(params, values)})
        views.append({"id": vid, "label": label, "kind": "line", "system": chart, "x": xaxis, "panels": panels,
                      "curves": curves, "marks": [{"class": "horizon", "x": horizon}],
                      "legend": [["line", "K", "$K$"], ["line", "horizon", "the event horizon"]],
                      "caption": [caption],
                      "settings": {DS: S_DS, HYP: S_HYP, HYPC: S_HYP, THREEC: S_3}[chart],
                      "clip": "Logarithmic scale."})
    return views


# ---------------------------------------------------------------- conformal diagram

def one_horizon_tower(cf):
    """conformal.AdSHoleTower for any 1/f that is a sum of simple poles with one positive root, as the
    hyperbolic hole's quartic and the family of three dimensions' cubic are, Kruskal's UV written with
    every other pole."""
    import sympy as sp

    class OneHorizon(cf.AdSHoleTower):
        def __init__(self, f, r):
            self.f_sym = sp.simplify(f)
            poles = sp.roots(sp.Poly(sp.numer(sp.together(self.f_sym)), r), multiple=True)
            self.roots = [x for x in poles if x.is_positive]
            assert len(self.roots) == 1, f"f has the roots {poles}"
            self.A = [sp.simplify(sp.limit((r - ri) / self.f_sym, r, ri)) for ri in poles]
            rest = sp.simplify(sp.apart(sp.together(1 / self.f_sym), r, full=True).doit()
                               - sum(Ai / (r - ri) for Ai, ri in zip(self.A, poles)))
            assert rest == 0, f"1/f is not a sum of simple poles: the remainder is {rest}"
            assert sp.simplify(sum(self.A)) == 0, "the residues of 1/f do not sum to zero"
            rstar = sum(Ai * sp.log(1 - r / ri) for Ai, ri in zip(self.A, poles))
            assert sp.simplify(sp.diff(rstar, r) - 1 / self.f_sym) == 0, "dr*/dr is not 1/f"
            fp = sp.diff(self.f_sym, r)
            self.kappa = [sp.simplify(fp.subs(r, self.roots[0]) / 2)]
            self.kp = float(self.kappa[0])
            self.rf = [float(self.roots[0])]
            self.poles = [complex(x) for x in poles]
            self.Ap = [complex(a) for a in self.A]
            self.far = float(sum(A * np.log(-1 / ri) for A, ri in zip(self.Ap, self.poles)).real)
            self.B = float(np.exp(2 * self.kp * self.far))

        def UV(self, r):
            r = np.asarray(r, dtype=float)
            h = self.rf[0]
            rest = sum(A * np.log(1 - r / ri + 0j) for A, ri in zip(self.Ap, self.poles) if abs(ri - h) > 1e-12).real
            return (1 - r / h) * np.exp(2 * self.kp * rest)
    return OneHorizon


def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    ads = ("each point {}, with a timelike boundary {} and a spacelike singularity {}.")
    cf.CAPTIONS[(METRIC, DS)] = [
        "The de Sitter hole ($\\Lambda = 27/(256m^2)$) maximally extended, each point a 2-sphere, the diagram of the "
        "lukewarm Reissner-Nordström-de Sitter hole, with the pole $r = m$ of the scalar field in each black and white hole."]
    cf.CAPTIONS[(METRIC, HYPC)] = [
        "The hyperbolic hole with conformal coupling ($\\mu = 2l$) maximally extended, "
        + ads.format("a hyperbolic plane", "$r \\to \\infty$", "$r = 0$")]
    cf.CAPTIONS[(METRIC, HYP)] = [
        "The hyperbolic hole with minimal coupling ($\\mu = 2l$), the diagram of conformal coupling, "
        + ads.format("a hyperbolic plane", "$r \\to \\infty$", "$r = 0$")]
    cf.CAPTIONS[(METRIC, THREEC)] = [
        "The member $\\nu = 1$ with conformal coupling ($B = l/2$) maximally extended, "
        + ads.format("a circle", "$\\rho \\to \\infty$", "$\\rho = 0$")]
    cf.CAPTIONS[(METRIC, THREE)] = [
        "The member $\\nu = 1$ with minimal coupling ($B = l/2$), the diagram of conformal coupling, "
        + ads.format("a circle", "$r \\to \\infty$", "$r = 0$")]


HIDDEN_CONFORMAL = {
    (METRIC, HYP): "the hyperbolic hole, whose moments are not embedded",
    (METRIC, HYPC): "the hyperbolic hole, whose moments are not embedded",
    (METRIC, THREE): "the frame of minimal coupling, another metric than the frame of conformal coupling embedded",
}


def ads_views(ck, src, cf, name, chart, other, coord, params, fixed, unit, settings, horizon_text, radius_of=None):
    """The conformal views of a hole with one horizon in anti-de Sitter space, drawn as Schwarzschild-anti-de
    Sitter's is: the chart of conformal coupling and the chart of minimal coupling, whose metric is the first
    times a positive factor and whose radius is radius_of(r) in the first's. Each map is checked against its
    own chart's published metric."""
    import sympy as sp
    HALF, point = cf.HALF, cf.point
    plane = cf.Plane(src, METRIC, chart, ("t", coord), fixed, params)
    assert plane.g[0, 1] == 0 and sp.simplify(plane.g[0, 0] * plane.g[1, 1] + 1) == 0
    T = one_horizon_tower(cf)(plane.gi[1, 1], plane.x1)
    k, B = T.kp, T.B
    rh = T.rf[0]
    ck.limit(f"{name}: the horizon is the positive root of the published g^rr", T.rf, [RH if chart == HYPC else RHO_P], 1e-12)
    for cell, (lo, hi), future in (("I", (rh * 1.0005, 40), (1, 0)), ("II", (0.01, rh * 0.9995), (0, -1)),
                                   ("IV", (0.01, rh * 0.9995), (0, 1)), ("I'", (rh * 1.0005, 40), (-1, 0))):
        ck.chart(f"{name} {chart}, {cell}", plane, lambda t, r, c=cell: T.pq(c, t, r),
                 ck.uniform(-4, 4), ck.uniform(lo, hi), lambda t, r, d=future: d)
    radius = radius_of or (lambda r: r)
    minimal = cf.Plane(src, METRIC, other, ("t", "r"), fixed, params)
    inner = float(sp.nsimplify(rh)) if radius_of is None else rh ** 2 / (rh + B_PARAM)
    for cell, (lo, hi), future in (("I", (inner * 1.0005, 40), (1, 0)), ("II", (0.01, inner * 0.9995), (0, -1))):
        ck.chart(f"{name} {other}, {cell}", minimal, lambda t, r, c=cell: T.pq(c, t, radius(r)),
                 ck.uniform(-4, 4), ck.uniform(lo, hi), lambda t, r, d=future: d)
    rr = np.array([0.05, 0.4, rh * 0.8, rh * 1.3, 3.0, 9.0])
    sel = rr > rh
    pp, qq = T.pq("I", 0.3 + 0 * rr[sel], rr[sel])
    ck.limit(f"{name}: tan p tan q is Kruskal's UV outside", np.tan(pp) * np.tan(qq), T.UV(rr[sel]), 1e-8)
    pp, qq = T.pq("II", 0.3 + 0 * rr[~sel], rr[~sel])
    ck.limit(f"{name}: tan p tan q is Kruskal's UV inside", np.tan(pp) * np.tan(qq), T.UV(rr[~sel]), 1e-8)
    p, q = T.pq("II", np.array([-1.0, 0, 1]), np.full(3, 1e-9))
    ck.limit(f"{name}: the singularity lands on T = pi/2", p + q, [HALF] * 3, 1e-6)
    p, q = T.pq("I", np.array([-0.5, 0, 0.5]), np.full(3, 1e9))
    ck.limit(f"{name}: the conformal boundary lands on tan p tan q = -B", np.tan(p) * np.tan(q), [-B] * 3, 1e-6)
    p, q = T.pq("I", np.array([0.5]), np.array([rh * (1 + 1e-12)]))
    ck.limit(f"{name}: the horizon at fixed t lands on the bifurcation surface", point(p[0], q[0]), [0, 0], 1e-4)
    K = plane.kretschmann
    ck.diverges(f"{name}: the Kretschmann scalar diverges at the singularity", K(0, 1e-2), K(0, 1e-3))
    ck.finite(f"{name}: the Kretschmann scalar is finite on the horizon", K(np.zeros(3), np.array([0.999, 1, 1.001]) * rh))

    reach = 2 * np.arctan(np.sqrt(B))
    box = [-reach - 0.3, reach + 0.3, -HALF - 0.25, HALF + 0.25]
    bp, bq = T.boundary()
    right = [point(a, b) for a, b in zip(bp, bq)]
    left = [[-x, t_] for x, t_ in right[::-1]]
    named = min(right, key=lambda at: abs(at[1] - 1.2))
    zero, far = ("$\\rho = 0$", "$\\rho \\to \\infty$") if coord == "\\rho" else ("$r = 0$", "$r \\to \\infty$")
    views = []
    t = cf.spread(-np.inf, np.inf, 500, 6)
    R_OUT = tuple(round(rh * x, 3) for x in (1.25, 1.6, 2.5, 4.0))
    conformal_symbol = "$\\rho$" if coord == "\\rho" else "$r$"
    for vid, label, mapper, words, rvals, fl, symbol, horizon in (
            (chart, "Conformal coupling", lambda c, tt, x: T.pq(c, tt, x), zero, R_OUT, far, conformal_symbol,
             horizon_text[0]),
            (other, "Minimal coupling", lambda c, tt, x: T.pq(c, tt, radius(x)), "$r = 0$",
             tuple(round(x * (inner / rh), 3) for x in R_OUT), "$r \\to \\infty$", "$r$", horizon_text[1])):
        v = cf.View(vid, label, box, vid)
        v.fill("region", right + left)
        v.fill("cover", [[0, 0]] + right)
        for r0 in rvals:
            v.curve("r", *mapper("I", t, np.full_like(t, r0)))
        rr = cf.spread(rvals[0] / 1.25, np.inf, 500, 14)
        for tt in (-0.8, -0.4, 0, 0.4, 0.8):
            v.curve("t", *mapper("I", np.full_like(rr, tt), rr))
        v.curve("boundary", bp, bq)
        v.curve("boundary", -bq, -bp)
        v.line("horizon", [[[-HALF, -HALF], [HALF, HALF]], [[HALF, -HALF], [-HALF, HALF]]])
        v.line("singular", [[[-HALF, HALF], [HALF, HALF]], [[-HALF, -HALF], [HALF, -HALF]]], zig=True)
        v.label_xt([0, HALF], words, "b", dy=-8)
        v.label_xt([0, -HALF], words, "t", dy=8)
        v.label_xt(named, fl, "l", "small", dx=6)
        v.label_xt([-named[0], named[1]], fl, "r", "small", dx=-6)
        v.label_xt([0, 1.15], "black hole", cls="region")
        v.label_xt([0, -1.15], "white hole", cls="region")
        v.legend("horizon", horizon)
        v.legend("boundary", "the conformal boundary")
        v.legend("singular", "the singularity")
        v.legend("cover", "the region the static chart covers")
        v.legend("r", symbol + " constant")
        v.legend("t", "$ct$ constant")
        v.set(settings=settings)
        views.append(v)
    return T, views


B_PARAM = B


def conformal_views(ck, src, cf):
    views = []
    # The de Sitter hole through Kottler's map of the lukewarm Reissner-Nordstrom-de Sitter hole.
    views.append(de_sitter_view(ck, src, cf))
    _, hv = ads_views(ck, src, cf, "hyperbolic hole", HYPC, HYP, "r", P_HYP, FIX_HYP, "$l$", S_HYP,
                      ("the horizon $r_+ = 2l$", "the horizon $r_+ = 2l$"))
    T3, tv = ads_views(ck, src, cf, "three dimensions", THREEC, THREE, "\\rho", P_3, FIX3, "$l$", S_3,
                       ("the horizon $\\rho_+$", "the horizon $r_+ = l$"), radius_of=H_of)
    moment, = cf.slices.moments(METRIC, "three")
    lo, hi = moment.reach(THREEC, "\\rho")
    tv[0].slice(moment, [cf.through_bifurcation(T3, ("I'", "I"), hi, lo)])
    return views + hv + tv


def de_sitter_view(ck, src, cf):
    """Kottler's map of conformal.ChargedKottler on the de Sitter chart, which reads its horizons from the
    published g^rr; the static view of reissner_nordstrom_de_sitter, with the pole r = m of the scalar field
    drawn in each black and white hole."""
    HALF, PI, point = cf.HALF, cf.PI, cf.point
    H = HALF
    name = "de Sitter hole"
    st = cf.Plane(src, METRIC, DS, ("t", "r"), FIX4, P_DS)
    K = cf.ChargedKottler(st)
    ck.limit(f"{name}: the horizons are the roots of the published g^rr", [K.rm, K.rp, K.rc], [RM, RP, RC], 1e-12)
    ck.limit(f"{name}: the event and cosmological horizons share one surface gravity", [K.kp], [K.kc], 1e-12)
    for cell, (lo, hi), future in (("S", (RP * 1.001, RC * 0.999), (1, 0)), ("B", (RM * 1.001, RP * 0.999), (0, -1)),
                                   ("W", (RM * 1.001, RP * 0.999), (0, 1)), ("C+", (RC * 1.001, 60), (0, 1)),
                                   ("Ib", (0.01, RM * 0.999), (1, 0))):
        ck.chart(f"{name} static, {cell}", st, lambda t, r, c=cell: K.pq(c, t, r),
                 ck.uniform(-15, 15), ck.uniform(lo, hi), lambda t, r, f=future: f)
    for t0 in (-3.0, 0.0, 3.0):
        ck.limit(f"{name}: r -> r_+ at t = {t0:g} lands on the bifurcation sphere",
                 point(*K.pq("S", t0, RP * (1 + 1e-13))), [0, 0], 1e-4)
    ck.diverges(f"{name}: the Kretschmann scalar diverges at r = 0", st.kretschmann(0, 1e-2), st.kretschmann(0, 1e-3))
    ck.finite(f"{name}: the Kretschmann scalar is finite at the horizons and at r = m",
              st.kretschmann(np.zeros(4), np.array([RM, M, RP, RC])))
    scri, past_scri = K.infinity(1), K.infinity(-1)
    sing = {c: K.singularity(c) for c in ("Ib", "Ia", "Ib-", "Ia-")}

    def region(cell):
        if cell == "C+":
            return [(-H, H), (-H, PI)] + list(zip(*scri))[::-1] + [(0, H)]
        if cell == "C-":
            return [(-H, H), (-PI, H)] + list(zip(*past_scri)) + [(-H, 0)]
        if cell in sing:
            corner = {"Ib": (H, H), "Ia": (H, H), "Ib-": (-H, -H), "Ia-": (-H, -H)}[cell]
            curve = list(zip(*sing[cell]))
            return [curve[-1], corner, curve[0]] + curve
        p0, q0 = {"S": (-H, 0), "S'": (0, -H), "S''": (-PI, H), "B": (0, 0), "W": (-H, -H)}[cell]
        return [(p0, q0), (p0 + H, q0), (p0 + H, q0 + H), (p0, q0 + H)]
    box = [-PI - 0.3, 2 * PI + 0.3, -3 * HALF - 0.3, 3 * HALF + 0.3]
    v = cf.View(DS, "Static", box, DS)
    for cell in ["S'", "B", "W", "S", "C+", "C-", "S''", "Ib", "Ia", "Ib-", "Ia-"]:
        v.fill("region", [point(*pq) for pq in region(cell)])
    v.fill("cover", [point(*pq) for pq in region("S")])
    t_all = cf.spread(-np.inf, np.inf, 500, 9)
    R_S = (1.6, 2.0, 2.5, 3.0, 3.5)
    for r0 in R_S:
        v.curve("r", *K.pq("S", t_all, np.full_like(t_all, r0)))
    rr = cf.spread(RP, RC, 600, 16)
    for tt in (-16, -8, -4, 0, 4, 8, 16):
        v.curve("t", *K.pq("S", np.full_like(rr, tt), rr))
    for cell in ("B", "W"):
        v.curve("mark", *K.pq(cell, t_all, np.full_like(t_all, M)))
    v.line("horizon", [[point(0, -H), point(0, H)], [point(-H, 0), point(H, 0)]])
    v.line("horizon", [[point(-H, 0), point(-H, PI)], [point(-PI, H), point(0, H)]])
    v.line("horizon", [[point(H, -H), point(H, 0)], [point(0, -H), point(H, -H)]])
    v.line("horizon", [[point(-PI, H), point(-PI, PI)], [point(-PI, PI), point(-H, PI)]])
    v.line("horizon", [[point(0, H), point(PI, H)], [point(H, 0), point(H, PI)]])
    v.line("horizon", [[point(0, -H), point(-PI, -H)], [point(-H, 0), point(-H, -PI)]])
    for cell in sing:
        v.curve("singular", *sing[cell], zig=True, tol=0.004)
    v.curve("scri", *scri, tol=0.004)
    v.curve("scri", *past_scri, tol=0.004)
    v.label_xt([0, H], "black hole", cls="region")
    v.label_xt([0, -H], "white hole", cls="region")
    v.label_xt([PI, 1.2], "expanding", cls="region")
    v.label_xt([PI, -1.2], "contracting", cls="region")
    for cx in (-H, H, 3 * H):
        v.label_xt([cx, -0.45], "static", cls="region")
    v.label_xt([PI, 1.62], "$\\mathscr{I}^+$", "b", dy=-3)
    v.label_xt([PI, -1.62], "$\\mathscr{I}^-$", "t", dy=3)
    for cx, anchor, dx in ((H, "l", 6), (-H, "r", -6)):
        v.label_xt([cx, PI], "$r = 0$", anchor, dx=dx)
        v.label_xt([cx, -PI], "$r = 0$", anchor, dx=dx)
    v.label_xt([cf.Q4, cf.Q4], "$r_+$", "tr", "small", dx=-5, dy=1)
    v.label_xt([PI - cf.Q4, cf.Q4], "$r_c$", "tl", "small", dx=5, dy=1)
    v.label_xt([cf.Q4, PI - cf.Q4], "$r_-$", "bl", "small", dx=5, dy=-1)
    v.legend("horizon", "the horizons $r_- = 0.861m$, $r_+$, and $r_c$")
    v.legend("singular", "$r = 0$, timelike")
    v.legend("scri", "$\\mathscr{I}^\\pm$, spacelike")
    v.legend("mark", "$r = m$, the pole of the field")
    v.legend("cover", "the region $t$ and $r$ cover")
    v.legend("r", "$r$ constant")
    v.legend("t", "$ct$ constant")
    v.set(settings=S_DS)
    moment, = cf.slices.moments(METRIC, "de_sitter")
    lo, hi = moment.reach(DS, "r")
    rr = np.linspace(lo, hi, 9)[1:-1]
    a, b = K.pq("S", 0 * rr, rr), K.pq("S''", 0 * rr, rr[::-1])
    v.slice(moment, [(np.concatenate([[0], a[0], [-H], b[0], [-PI]]), np.concatenate([[0], a[1], [H], b[1], [PI]]))])
    return v
