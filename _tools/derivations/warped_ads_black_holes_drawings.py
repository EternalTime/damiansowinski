"""The drawings of the black holes of warped anti-de Sitter space.

Every chart has d_t spacelike or null everywhere outside its horizons, so no plane of t and the radius at a fixed
angle holds a light cone there; each chart is drawn on its plane of t and the radius with the angle divided out,
h_ab = g_ab - g_a.g_b./g_.., its null curves the projections of null geodesics of zero angular momentum, as
the BTZ page draws its rotating hole:

    schwarzschild      nu = 3/2, l = 1, r_+ = 7, r_- = 3, where sqrt((nu^2 + 3) r_+ r_-) = 21/2 is rational, from
                       r = 2.9, outside the band 0 < r < r0 = 2.8 of closed timelike circles, since the circles must
                       be spacelike to be divided out;
    bouchareb_clement  nu = 3/2, l = 1, rho_0 = 1, omega = 1, below 2 nu rho_0/sqrt(3(nu^2 - 1)), so no circle
                       of phi is timelike;
    self_dual          nu = 3/2, l = 1, x_+ = 1, x_- = -1, alpha = 1;
    null_warped        l = 1, a = 1/3, the horizon r = 0 on the left edge;
    godel              nu = 1/2, l = 1, G = 1, M = 1/2, J = 1/8 with c = 1, horizons at r = (4 -+ sqrt 3)/6.5
                       inside the normal region 0.30 < r < 1.48, beyond which the circles of phi are closed
                       timelike curves, the window kept inside it.

warped_ads_black_holes.md beside this file records each decision.
"""

import numpy as np
import sympy as sp

METRIC = "warped_ads_black_holes"
CTC = "the circles of the angle are closed timelike curves"


def register_null(nr):
    common = dict(orient="ingoing", cone=nr.BTZ_CONE)
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "schwarzschild", "hole", "$\\nu = 3/2$, $r_+ = 7$, $r_- = 3$", ("t", "r"), (2.9, 8, -2.55, 2.55),
                   "$r$", "$ct/\\ell$", {"nu": "3/2", "ell": 1, "r_+": 7, "r_-": 3}, quotient="theta", **common),
        nr.Diagram(METRIC, "bouchareb_clement", "hole", "$\\nu = 3/2$, $\\rho_0 = 1$, $\\omega = 1$", ("t", "\\rho"),
                   (-2, 2, -2, 2), "$\\rho$", "$ct/\\ell$", {"nu": "3/2", "ell": 1, "rho_0": 1, "omega": 1},
                   quotient="phi", **common),
        nr.Diagram(METRIC, "self_dual", "hole", "$\\nu = 3/2$, $x_\\pm = \\pm 1$", ("t", "x"), (-2, 2, -2, 2),
                   "$x$", "$ct/\\ell$", {"nu": "3/2", "ell": 1, "x_+": 1, "x_-": -1, "alpha": 1}, quotient="phi",
                   **common),
        nr.Diagram(METRIC, "null_warped", "hole", "$a = 1/3$", ("t", "r"), (0, 3, -1.5, 1.5),
                   "$r$", "$ct/\\ell$", {"ell": 1, "a": "1/3"}, quotient="theta", **common),
        nr.Diagram(METRIC, "godel", "hole", "$\\nu = 1/2$, $M = 1/2$, $J = 1/8$", ("t", "r"), (0.32, 1.44, -0.56, 0.56),
                   "$r/\\ell^2$", "$ct/\\ell$", {"nu": "1/2", "ell": 1, "G": 1, "M": "1/2", "J": "1/8"},
                   quotient="phi", **common),
    ])
    nr.CAPTIONS.update({
        (METRIC, "schwarzschild", "hole"): [
            "The plane of $t$ and $r$ of the hole ($\\nu = 3/2$, $r_+ = 7$, $r_- = 3$) with $\\theta$ "
            "divided out, its null curves the projections of null geodesics of zero angular momentum, from "
            "$r = 2.9$, outside the band $0 < r < 2.8$ of closed timelike circles. The cones narrow to a line at "
            "both horizons."],
        (METRIC, "bouchareb_clement", "hole"): [
            "The plane of $t$ and $\\rho$ of the hole ($\\nu = 3/2$, $\\rho_0 = 1$, $\\omega = 1$) "
            "with $\\phi$ divided out, its null curves the projections of null geodesics of zero angular momentum. "
            "The cones narrow to a line at the horizons $\\rho = \\pm 1$, and every circle of $\\phi$ is spacelike."],
        (METRIC, "self_dual", "hole"): [
            "The plane of $t$ and $x$ of the self dual solution ($\\nu = 3/2$, $x_\\pm = \\pm 1$, $\\alpha = 1$, "
            "$\\ell = 1$) with $\\phi$ divided out, its null curves the projections of null geodesics of zero "
            "angular momentum. The cones narrow to a line at both Killing horizons."],
        (METRIC, "null_warped", "hole"): [
            "The plane of $t$ and $r$ of the null warped hole ($a = 1/3$, $\\ell = 1$) with $\\theta$ divided out, "
            "its null curves the projections of null geodesics of zero angular momentum. The cones narrow to a "
            "line at the horizon $r = 0$."],
        (METRIC, "godel", "hole"): [
            "The plane of $t$ and $r$ of the Gödel black hole ($G = c = \\ell = 1$) with $\\phi$ divided out, its "
            "null curves the projections of null geodesics of zero angular momentum, inside $0.30 < r < 1.48$, "
            "beyond which the circles of $\\phi$ are closed timelike curves."],
    })


# ---------------------------------------------------------------- slices of the embedded moment

def register_slices(sl):
    # The moment t = 0 of the hole of the schwarzschild view is the line t = 0 across that view, from the
    # throat r_+ out to where the embedding stops; every other view draws another hole.
    sl.FLAT[(METRIC, "schwarzschild", "hole")] = lambda: sl.one(
        METRIC, lambda m: sl.along(0.0, *m.reach("schwarzschild", "r")), label="$t = 0$")
    sl.FLAT_METRICS.add(METRIC)
    for system, what in (("bouchareb_clement", "the hole of Bouchareb and Clément's chart"),
                         ("self_dual", "the self dual solution"), ("null_warped", "the null warped hole"),
                         ("godel", "the Gödel black hole")):
        sl.HIDDEN[(METRIC, system, "hole")] = f"{what}, another spacetime than the hole whose moment is embedded"


# ---------------------------------------------------------------- embedding diagram

NU, RP, RM = 1.5, 7.0, 3.0
# Past r = 7.33 the sheet runs so close to its light cone, dZ/drho above 0.92, that the stored digits no
# longer hold the distances along it, so it stops there, as the BTZ black hole's stops at dZ/dr = 0.94.
TOP = 7.33


def rho(r):
    """The radius of the circle of theta at r on the moment t = 0, sqrt(g_thth) at nu = 3/2, l = 1, r_+ = 7,
    r_- = 3: g_thth = (15/16) r (r - 14/5)."""
    r = np.asarray(r, dtype=float)
    return np.sqrt(15 * r * (r - 2.8) / 16)


def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    eb.CAPTIONS[(METRIC, "throat")] = [
        "The moment $t = 0$ of the hole through both exteriors, joined at the bifurcation circle $r = r_+$, in "
        "flat space out to the level circle and in Minkowski space ($dX^2 + dY^2 - dZ^2$) beyond it."]


def embedding(eb, ck, src):
    """The moment t = 0 of the hole at nu = 3/2, l = 1, r_+ = 7, r_- = 3, through both exteriors as one
    surface, in the manner of the BTZ black hole's: g_rr = 1/(21(r - 7)(r - 3)/4) and g_thth = rho(r)^2, so
    in flat space dz/dr = sqrt(g_rr - rho'^2), vertical at the bifurcation circle r_+ = 3, its throat, and level
    where g_rr = rho'^2, a root of a polynomial with rational coefficients, found exactly; beyond it rho'^2 > g_rr, which is checked, and the slice goes on in
    three dimensional Minkowski space at dZ/dr = sqrt(rho'^2 - g_rr), to r = 7.33, before it runs too close to
    its light cone. Each exterior is a piece in flat space from the throat to the level circle and a piece in
    Minkowski space from there to r = 7.33; they meet in one circle with one tangent, which is checked."""
    name = "warped anti-de Sitter hole"
    params = {"nu": "3/2", "ell": 1, "r_+": 7, "r_-": 3}
    sl = eb.Slice(src, METRIC, "schwarzschild", "r", "\\theta", {"t": 0}, params)
    msl = eb.Slice(src, METRIC, "schwarzschild", "r", "\\theta", {"t": 0}, params, space="minkowski")
    rp = sl.horizons()[0]
    ck.add(f"{name}: the throat is the outer horizon r_+ = 7", abs(rp - RP), 1e-12)
    lo, hi = RP + 1e-6, TOP
    f = lambda r: float(sl.defect_at(np.array([r]))[0])
    flo, fhi = f(lo), f(hi)
    ck.add(f"{name}: the flat embedding holds at the throat and fails by r = 7.33, so a level circle lies between",
           0.0 if flo * fhi < 0 else 1.0, 0.0)
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) * flo > 0:
            lo, flo = mid, f(mid)
        else:
            hi = mid
    # The level circle exactly, the real root of the numerator of the defect in (r_+, 7.33), so that the joins
    # take their limits at the root itself.
    numerator = sp.Poly(sp.numer(sp.together(sl.defect)), sl.x)
    root = next(x for x in numerator.real_roots() if lo - 1e-6 < float(x) < hi + 1e-6)
    level = float(root)
    sl.known = msl.known = {level: root}
    ck.add(f"{name}: the surface lies level at r = {level:.6f}", abs(f(level)), 1e-9)
    ck.stops(f"{name}, beyond the level circle in flat space", sl, np.linspace(level, 40, 402)[1:])
    inward = np.linspace(rp, level, 402)[1:-1]
    ck.add(f"{name}: between r_+ and the level circle no surface in Minkowski space carries the slice",
           float(max(0.0, np.max(-msl.defect_at(inward)))), 0.0)
    if not np.all(msl.defect_at(inward) > 0):
        ck.items[-1]["ok"] = False
    size = 2 * float(rho(TOP))
    join = "where the surface lies level, in flat space nearer the horizon and in Minkowski space beyond"
    edge = "the sheet runs on toward a light cone, to $r \\to \\infty$"
    near = eb.Piece("exterior", "sheet", sl, rp, level, 0.0, 1,
                    (("throat", "the throat $r = r_+$, the bifurcation circle, where the other exterior begins"),
                     ("join", join)),
                    [(rp, "horizon", "$r = r_+$"), (level, "space", None)], size)
    # The pieces in Minkowski space are short beside the drawing, so knots keep their chords short in the metric.
    knots = tuple(np.linspace(level, TOP, 60)[1:-1])
    out = eb.Piece("exterior_minkowski", "sheet", msl, level, TOP, near.at(level)[1], 1, (("join", join), ("edge", edge)),
                   [(7.15, "r", None), (TOP, "r", None)], size, knots=knots)
    far = eb.Piece("other_exterior", "sheet2", sl, rp, level, 0.0, -1, (("throat", "the throat $r = r_+$"), ("join", join)),
                   [(level, "space", None)], size)
    far_out = eb.Piece("other_exterior_minkowski", "sheet2", msl, level, TOP, far.at(level)[1], -1,
                       (("join", join), ("edge", edge)), [(7.15, "r2", None), (TOP, "r2", None)], size,
                       knots=knots)
    for p in (near, out, far, far_out):
        space = "in Minkowski space" if p.sl.lorentz else "in flat space"
        ck.isometry(f"{name}, {p.id} {space}", p)
        ck.radius(f"{name}, {p.id}, rho = sqrt(g_thth) {space}", p, rho, size)
    ck.join(f"{name}, the two sheets at the throat", near, rp, far, rp)
    for a, b in ((near, out), (far, far_out)):
        ck.join(f"{name}, {a.id} in flat space and {b.id} in Minkowski space at the level circle", a, level, b, level)
    surface = eb.Surface([near, out, far, far_out])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(rp), "$r = r_+$", dx=14)
    fig.legend("fill", "cover", "the exterior $r > r_+$")
    fig.legend("line", "r", "$r = 7.15$ and $7.33$")
    fig.legend("line", "r2", "the same on the other exterior")
    fig.legend("line", "horizon", "the throat $r = r_+$")
    fig.legend("line", "space", f"the level circle $r = {level:.3f}$")
    fig.legend("line", "meridian", "$\\theta$ constant, every $15°$")
    return [eb.view("throat", "Through the throat", "$\\ell$", [surface], fig.done(),
                    settings="$\\ell = 1$, $\\nu = 3/2$, $r_+ = 7$, $r_- = 3$.")]


# ---------------------------------------------------------------- conformal diagram

def register_conformal(cf):
    # The holes' causal structure lives on the quotient by the circles of theta, -N^2 dt^2 + l^4 dr^2/(4R^2 N^2),
    # whose product g_tt g_rr is not -1, so no Tower of conformal.py draws it; Jugeau, Moutsopoulos and Ritter
    # draw its Carter-Penrose diagrams (warped_ads_black_holes.md).
    cf.NOT_DRAWN.add(METRIC)
