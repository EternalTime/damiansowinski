"""The drawings of the JMaRT solitons.

The two-charge chart is drawn at its smooth member m = 2, n = 0: mu_1 = mu_5 = 1, the unit of every area,
a = 1, M = 3/4 = a^2 (1 - 1/m^2), and R = sqrt(mu_1 mu_5/(a^2 - M)) = 2, so the circle of
d_y - (m/R) d_phi = d_y - d_phi closes smoothly at r = 0. On the plane theta = pi/2, where the circle of psi
shrinks, g_ty = g_tphi = g_tpsi = 0, and the plane of t and r, y, phi and psi held fixed, has the metric
-(f - M) c^2dt^2/h + h dr^2/(f - M) with f = r^2 + 1 and h = r^2 + 2; its null geodesics with no momentum
along y, phi and psi keep to it, since every component is even in theta about pi/2. Its tortoise
coordinate is r_* = r + (7/2) arctan(2r), finite at r = 0, the centre of the cap, through which a ray
passes to the far side, as on the fuzzball geometry's axis. The plane theta = pi/2 lies outside the
ergoregion f < M, which reaches the axis theta = 0 for r < sqrt(M).

The embedding diagram is the surface of r and the circle of d_y - d_phi at t = 0 on theta = pi/2, swept
by psi with y = 2 psi and phi = -2 psi; at theta = pi/2 psi itself moves nothing. Its circles have the
radius 2r sqrt(r^2/h + h)/sqrt(f) and shrink smoothly to a point at r = 0, where they grow exactly as fast
as the distance out to them; everywhere beyond, the orbit winding twice round phi, they grow faster, so
the surface is drawn in three dimensional Minkowski space, dX^2 + dY^2 - dZ^2. jmart_soliton.md beside this file is the
derivation.
"""
import math

import numpy as np

METRIC = "jmart_soliton"
PARAMS = {"M": "3/4", "a": 1, "mu_1": 1, "mu_5": 1}
PLANE = {"y": "0", "theta": "pi/2", "phi": "0", "psi": "0"}
UNIT = "a"
SETTINGS = "$\\mu_1 = \\mu_5 = a^2$ and $M = 3a^2/4$, so $m = 2$ and $R = 2a$."


def rstar(r):
    """r_* = r + (7/2) arctan(2r) of the plane theta = pi/2, zero at r = 0."""
    r = np.asarray(r, dtype=float)
    return r + 3.5 * np.arctan(2 * r)


def circle_radius(r):
    """The radius of the circle of d_y - d_phi on theta = pi/2, R |d_y - d_phi| = 2r sqrt(r^2/h + h)/sqrt(f),
    with f = r^2 + 1, h = r^2 + 2."""
    r = np.asarray(r, dtype=float)
    f, h = r ** 2 + 1, r ** 2 + 2
    return 2 * r * np.sqrt(r ** 2 / h + h) / np.sqrt(f)


def register_null(nr):
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "two_charge", "radial", "$t$ and $r$", ("t", "r"), (0, 3, -1.5, 1.5),
                   f"$r/{UNIT}$", f"$ct/{UNIT}$", PARAMS, PLANE),
    ])
    nr.CAPTIONS.update({
        (METRIC, "two_charge", "radial"): [
            "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $y = \\phi = \\psi = 0$) of the member $m = 2$, $n = 0$. "
            "The light cones narrow in the cap and widen again past it, and the rays pass through its centre $r = 0$."],
    })


# ---------------------------------------------------------------- slices: the moment t = 0

def slice_marks(slices, system):
    """The moment t = 0 of the embedding along r on the spacetime diagram of the two-charge chart."""
    m = slices.moments(METRIC, "cap")[0]
    lo, hi = m.reach(system, "r")
    return [slices.Mark(m, slices.along(0.0, lo, hi))]


def register_slices(sl):
    sl.FLAT[(METRIC, "two_charge", "radial")] = lambda: slice_marks(sl, "two_charge")
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(em, ck, src)
    em.CAPTIONS.update({
        (METRIC, "cap"): [
            "The surface of $r$ and the circle of $\\partial_y - (m/R)\\partial_\\phi$ at $\\theta = \\pi/2$ and one "
            "moment of $t$, in three dimensional Minkowski space ($dX^2 + dY^2 - dZ^2$), each circle shrinking "
            "smoothly to a point at the centre of the cap $r = 0$."]})


def embedding_views(em, ck, src):
    top, size = 4.0, 4.4
    radii = (0.25, 0.5, 1.0, 2.0)
    fixed = {"t": 0, "theta": "pi/2"}
    sl = em.Slice(src, METRIC, "two_charge", "r", "\\psi", dict(fixed), PARAMS, swept={"y": "2*psi", "phi": "-2*psi"},
                  space="minkowski")
    name = "jmart_soliton, the cap"
    cap = em.Piece("cap", "sheet", sl, 0.0, top, 0.0, 1,
                   (("axis", "the centre of the cap $r = 0$, where the circle shrinks to a point"),
                    ("edge", "the surface runs on to $r \\to \\infty$, a cylinder of radius $R$")),
                   [(r, "r", None) for r in radii] + [(top, "r", None)], size)
    ck.isometry(name, cap)
    ck.radius(f"{name}, the circle radius 2r sqrt(r^2/h + h)/sqrt(f)", cap, circle_radius, size)
    tip = sl.slope(0.0, "+")
    ck.add(f"{name}: the circle closes smoothly at r = 0, drho/ds = 1", float(np.hypot(tip[0] - 1, tip[1])), 1e-9)
    surface = em.Surface([cap])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *cap.at(1.0), f"$r = {UNIT}$")
    em.ring_label(fig, [0, 0, 0], *cap.at(top), f"$4{UNIT}$")
    fig.legend("fill", "cover", "the surface")
    fig.legend("line", "r", f"$r$ constant, at $0.25$, $0.5$, $1$, $2$, and $4{UNIT}$")
    fig.legend("line", "meridian", "the circle's angle constant")
    return [em.view("cap", "The cap", f"${UNIT}$", [surface], fig.done(), settings=SETTINGS)]


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(cf, ck, src)
    cf.CAPTIONS.update({
        (METRIC, "cap"): [
            "The plane of $t$ and $r$ on $\\theta = \\pi/2$, "
            "$p, q = \\arctan\\left((ct \\mp r_*)/a\\right)$ with "
            "$r_* = r + 7a\\arctan(2r/a)/2$, a triangle bounded by the centre $r = 0$ "
            "of the cap and by null infinity."]})


def conformal_views(cf, ck, src):
    tri_box = [-0.35, cf.PI + 0.35, -cf.PI - 0.25, cf.PI + 0.25]
    t = cf.spread(-np.inf, np.inf, 500, 10)

    def E(tt, x):
        rs = rstar(x)
        tt = np.asarray(tt, dtype=float)
        return np.arctan(tt - rs), np.arctan(tt + rs)

    plane = cf.Plane(src, METRIC, "two_charge", ("t", "r"), PLANE, PARAMS)
    ck.chart(f"{METRIC} two_charge, the plane theta = pi/2", plane, E, ck.uniform(-20, 20, 400),
             ck.uniform(0.0, 40, 400), lambda tt, x: (1, 0))
    ck.finite(f"{METRIC}: the Kretschmann scalar is finite at the centre of the cap",
              plane.kretschmann(np.zeros(3), np.array([1e-6, 1e-4, 1e-2])))
    v = cf.View("cap", "The member $m = 2$", tri_box, "two_charge")
    v.fill("region", cf.TRIANGLE)
    v.fill("cover", cf.TRIANGLE)
    cf.grid(v, "r", lambda r, tt: E(tt, r), (0.25, 0.5, 1.0, 2.0), t)
    xs = cf.spread(0.0, np.inf, 600, 16)
    for tt in (-3.0, -1.0, 0.0, 1.0, 3.0):
        v.curve("t", *E(np.full_like(xs, tt), xs))
    cf.triangle_edges(v)
    v.legend("cover", "the plane $\\theta = \\pi/2$")
    v.legend("r", f"$r$ constant, at $0.25$, $0.5$, $1$, and $2{UNIT}$")
    v.legend("t", "$ct$ constant")
    v.legend("centre", "$r = 0$, the centre of the cap")
    moment = cf.slices.moments(METRIC, "cap")[0]
    lo, hi = moment.reach("two_charge", "r")
    rr = np.linspace(lo, hi, 400)
    v.slice(moment, [E(np.zeros_like(rr), rr)])
    v.set(settings=SETTINGS, restriction="The plane $\\theta = \\pi/2$, $y$, $\\phi$, and $\\psi$ fixed.")
    return [v]


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(cv, ck, src)


def curvature_views(cv, ck, src):
    """K of the member m = 2, n = 0 against r on the axis theta = 0, through the ergoregion f < M, and on
    the plane theta = pi/2, from the stored scalar of the two-charge chart at mu_1 = mu_5 = 1, a = 1 and
    M = 3/4. On the axis K falls from 210 at r = 0 and keeps one sign; on the plane it changes sign twice,
    so both panels are signed. Its Ricci scalar vanishes for mu_1 = mu_5, where the dilaton is constant."""
    from scipy.optimize import brentq
    Ks = cv.nr_published(src, METRIC, "two_charge", "kretschmann", ["r", "theta"], ["M", "a", "mu_1", "mu_5"])
    Rs = cv.nr_published(src, METRIC, "two_charge", "ricci_scalar", ["r", "theta"], ["M", "a", "mu_1", "mu_5"])
    values = [0.75, 1.0, 1.0, 1.0]
    params = {"M": 0.75, "a": 1.0, "mu_1": 1.0, "mu_5": 1.0}
    x_r = cv.axis(f"$r/{UNIT}$", 0, 3)
    scale = {"kind": "symlog", "from": -1, "to": 1e3, "linear": 1e-2}
    panels = [{"id": "axis", "name": "$K(r, 0)\\,a^4$", "aspect": 2, "scale": scale,
               "ticks": cv.value_ticks(scale)},
              {"id": "plane", "name": "$K(r, \\pi/2)\\,a^4$", "aspect": 2, "scale": scale,
               "ticks": cv.value_ticks(scale)}]
    cv.shape_checks(ck, f"{METRIC} line", [p["aspect"] for p in panels])
    height = cv.PLOT_W / 2
    on_axis, in_plane = cv.Held(Ks, {"\\theta": 0.0}), cv.Held(Ks, {"\\theta": math.pi / 2})
    curves = (cv.line_curves(ck, f"{METRIC} axis", "axis", "K", on_axis, "r", x_r, scale, height, params)
              + cv.line_curves(ck, f"{METRIC} plane", "plane", "K", in_plane, "r", x_r, scale, height, params))
    rs = np.linspace(0.0, 3.0, 301)
    ck(f"{METRIC} R vanishes for mu_1 = mu_5 on the axis and in the plane",
       all(abs(float(Rs.exact([r, th] + values))) < 1e-30 for r in rs[1::30] for th in (0.0, math.pi / 2)))
    axis_values, plane_values = on_axis(rs[1:], *values), in_plane(rs, *values)
    ck(f"{METRIC} K is finite at every r drawn, positive on the axis",
       bool(np.all(np.isfinite(axis_values)) and np.all(axis_values > 0) and np.all(np.isfinite(plane_values))))
    crossings = [i for i in range(len(rs) - 1) if plane_values[i] * plane_values[i + 1] < 0]
    ck(f"{METRIC} K changes sign twice on the plane", len(crossings) == 2, f"{crossings}")
    zeros = [brentq(lambda r: float(in_plane.exact([r] + values)), rs[i], rs[i + 1], xtol=1e-12) for i in crossings]
    on_axis_centre = float(on_axis.exact([1e-9] + values))
    in_plane_centre = float(in_plane.exact([0.0] + values))
    ck(f"{METRIC} both curves stay inside their panels",
       not any(cv.beyond(on_axis, x_r, scale, values)) and not any(cv.beyond(in_plane, x_r, scale, values)),
       f"{cv.beyond(on_axis, x_r, scale, values)} {cv.beyond(in_plane, x_r, scale, values)}")
    return [{
        "id": "directions", "label": "the axis and the plane $\\theta = \\pi/2$", "kind": "line", "x": x_r,
        "panels": panels, "curves": curves, "marks": [],
        "legend": [["line", "K", "$K$, the Kretschmann scalar"]],
        "caption": [
            "The Kretschmann scalar $K$ against $r$ on the axis $\\theta = 0$, through the ergoregion "
            "$r < \\sqrt{M}$, and on the plane $\\theta = \\pi/2$: "
            f"${cv.tex_number(on_axis_centre)}/a^4$ and ${cv.tex_number(in_plane_centre)}/a^4$ at $r = 0$, "
            f"negative on the plane for ${zeros[0]:.2f}a < r < {zeros[1]:.2f}a$."],
        "settings": SETTINGS,
        "clip": "Signed logarithmic, $-1$ to $10^3$, linear within $10^{-2}$.",
    }]
