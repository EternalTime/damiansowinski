"""The drawings of the football shaped extra dimensions.

Every drawing of the football takes a = 1, the unit of every length, and alpha = 1/2, so that half the sphere
is cut away, the deficit at each brane is delta = pi, and each pole is the tip of a cone of half angle 30
degrees. Navarro's branes expand at H = c/(2a), inside the bound H^2 < c^2/(3a^2). The supergravity chart
takes r_0 = 1, the unit there, alpha = 1/2 and r_1 = 2r_0, so that (1 - delta_0/2 pi)(1 - delta_inf/2 pi) =
alpha^2 r_1^2/r_0^2 = 1, Gibbons, Guven and Pope's eq. (3.11) for a field of the least charge: the brane at
r = 0 has delta_0 = pi and the one at infinity delta_inf = -2 pi. The warped chart takes Lambda = 1, the unit
of every inverse area, mu = 1/10 and b = 1/2, for which f has the roots r_- = 0.5921 and r_+ = 3.1572.

Each spacetime diagram draws the plane of the time and the one coordinate that runs from brane to brane, with
the other coordinates fixed. The embedding diagram is the football itself, the surface of theta and phi at one
event of the four large dimensions, a surface of revolution of radius a alpha sin(theta) at the height
a times the integral of sqrt(1 - alpha^2 cos^2) from 0 to theta. The conformal diagram is the plane of t and x of
the football chart, the diamond of Minkowski space, since the four large dimensions are Minkowski space. The
curvature figure draws K and R of the supergravity chart against r, where they change from brane to brane;
on the football both are constants, 4/a^4 and 2/a^2. football_extra_dimensions.md beside this file is the
derivation.
"""
import math

import numpy as np
from scipy.special import ellipeinc

METRIC = "football_extra_dimensions"
ALPHA = 0.5
FOOTBALL = {"a": 1, "alpha": "1/2"}
NAVARRO = {"a": 1, "alpha": "1/2", "H": "1/2"}
SUPERGRAVITY = {"alpha": "1/2", "r_0": 1, "r_1": 2}
WARPED = {"Lambda": 1, "mu": "1/10", "b": "1/2"}
R_MINUS, R_PLUS = 0.5921, 3.1572
LARGE_ORIGIN = {"x": "0", "y": "0", "z": "0", "phi": "0"}
SETTINGS = "$a = 1$, the unit of every length, and $\\alpha = 1/2$."
SETTINGS_NAVARRO = "$a = 1$, the unit of every length, $\\alpha = 1/2$, and $H = c/(2a)$."
SETTINGS_SUPERGRAVITY = "$r_0 = 1$, the unit of every length, $\\alpha = 1/2$, and $r_1 = 2r_0$."
SETTINGS_WARPED = "$\\Lambda = 1$, so that $1/\\sqrt{\\Lambda}$ is the unit of every length, $\\mu = 1/10$, and $b = 1/2$."
OTHER = ("{} are another solution than the football with flat branes whose moment is embedded.")
HIDDEN = {"de_sitter_branes": OTHER.format("Navarro's de Sitter branes"),
          "supergravity": OTHER.format("The warped solutions of the supergravity"),
          "warped": OTHER.format("The warped footballs of Einstein-Maxwell theory")}
VIEWS = {"football": "meridian", "conformal_plane": "radial", "de_sitter_branes": "tx", "supergravity": "radial",
         "warped": "radial"}


def register_null(nr):
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "football", "meridian", "$t$ and $\\theta$", ("t", "\\theta"),
                   (0, math.pi, -math.pi / 2, math.pi / 2), "$\\theta$", "$ct/a$", FOOTBALL, LARGE_ORIGIN,
                   families=nr.SIDEWAYS),
        nr.Diagram(METRIC, "conformal_plane", "radial", "$t$ and $\\rho$", ("t", "\\rho"), (0, 4, -2, 2),
                   "$\\rho/a$", "$ct/a$", FOOTBALL, LARGE_ORIGIN, families=nr.SIDEWAYS),
        nr.Diagram(METRIC, "de_sitter_branes", "tx", "$t$ and $x$", ("t", "x"), (-2, 2, -2, 2),
                   "$x/a$", "$ct/a$", NAVARRO, {"y": "0", "z": "0", "theta": "pi/2", "phi": "0"},
                   families=nr.SIDEWAYS),
        nr.Diagram(METRIC, "supergravity", "radial", "$t$ and $r$", ("t", "r"), (0, 3, -1.5, 1.5),
                   "$r/r_0$", "$ct/r_0$", SUPERGRAVITY, LARGE_ORIGIN, families=nr.SIDEWAYS),
        nr.Diagram(METRIC, "warped", "radial", "$\\tau$ and $r$", ("\\tau", "r"), (R_MINUS, R_PLUS, -1.3, 1.3),
                   "$r\\sqrt{\\Lambda}$", "$\\tau$", WARPED, {"xi_1": "0", "xi_2": "0", "xi_3": "0", "chi": "0"},
                   tau="tau", families=nr.SIDEWAYS),
    ])
    nr.CAPTIONS.update({
        (METRIC, "football", "meridian"): [
            "The plane of $t$ and $\\theta$ ($x = y = z = 0$, $\\phi = 0$), one meridian of the football from the "
            "brane at $\\theta = 0$ to the brane at $\\theta = \\pi$, $-c^2dt^2 + a^2d\\theta^2$. The rays are at 45°, "
            "with $ct \\pm a\\theta$ constant along them."],
        (METRIC, "conformal_plane", "radial"): [
            "One meridian of the football in Carroll and Guica's $\\rho$ ($x = y = z = 0$, $\\phi = 0$), with the branes at "
            "$\\rho = 0$ and $\\rho \\to \\infty$. The cones narrow toward $\\rho = 0$, where the conformal factor "
            "grows as $a/\\rho$ at $\\alpha = 1/2$."],
        (METRIC, "de_sitter_branes", "tx"): [
            "The plane of $t$ and $x$ of Navarro's branes ($y = z = 0$, $\\theta = \\pi/2$, $\\phi = 0$), "
            "$-c^2dt^2 + e^{2Ht}dx^2$. The cones narrow as the large dimensions expand, the same at every point of "
            "the football."],
        (METRIC, "supergravity", "radial"): [
            "The plane of $t$ and $r$ of the warped supergravity solution ($x = y = z = 0$, $\\phi = 0$), from the "
            "brane at $r = 0$ toward the brane at $r \\to \\infty$. Along the rays $dr/d(ct) = \\pm f_0$, so the cones "
            "widen as $r$ grows."],
        (METRIC, "warped", "radial"): [
            "The plane of $\\tau$ and $r$ of the warped football ($\\xi_1 = \\xi_2 = \\xi_3 = 0$, $\\chi = 0$), from "
            "the brane at $r_-$ to the brane at $r_+$, the two roots of $f$. The cones narrow to a line at both branes, "
            "where $dr/d\\tau = \\pm r\\sqrt{f}$ vanishes."],
    })


def register_slices(sl):
    sl.FLAT[(METRIC, "football", "meridian")] = lambda: slice_marks(sl, "football", "\\theta")
    sl.FLAT[(METRIC, "conformal_plane", "radial")] = lambda: slice_marks(sl, "conformal_plane", "\\rho")
    sl.FLAT_METRICS.add(METRIC)
    for system, reason in HIDDEN.items():
        sl.HIDDEN[(METRIC, system, VIEWS[system])] = reason


def slice_marks(slices, system, coordinate):
    """The moment t = 0 of the embedding on the meridian of each chart of the football: t = 0 from brane to
    brane, theta from 0 to pi, or rho over its whole line, rho = a tan(theta/2)^(1/alpha)."""
    m, = slices.moments(METRIC, "football")
    if system == "football":
        lo, hi = m.reach("football", "\\theta")
        return [slices.Mark(m, slices.along(0.0, lo, hi))]
    return [slices.Mark(m, slices.along(0.0, 0.0, slices.BIG))]


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    cf.CAPTIONS[(METRIC, "football")] = [
        "The plane of $t$ and $x$ ($y = z = 0$), each point a flat plane of $y$ and $z$ times the football, brought "
        "into the full diamond by $p, q = \\arctan((ct \\mp x)/a)$. The four large dimensions are Minkowski space "
        "for any tension of the branes."]


def conformal_views(ck, src, cf):
    """The plane of t and x of the football chart at a = 1, the full diamond, as Cremmer and Scherk's plane of
    t and x is. The football of the embedding stands at the one event t = x = 0."""
    fixed = {"y": "0", "z": "0", "theta": "pi/2", "phi": "0"}
    pl = cf.Plane(src, METRIC, "football", ("t", "x"), fixed, FOOTBALL)
    ck.chart("Football, the plane of t and x", pl, cf.mink_pq, ck.uniform(-20, 20), ck.uniform(-20, 20),
             lambda t, x: (1, 0))
    PI = math.pi
    p, q = cf.mink_pq(np.array([0.0, 0.0]), np.array([1e12, -1e12]))
    ck.limit("Football: x -> +-infinity at fixed t lands on the two corners i^0", q - p, [PI, -PI], 1e-9)
    p, q = cf.mink_pq(np.array([1e12, -1e12]), np.array([0.0, 0.0]))
    ck.limit("Football: t -> +-infinity at fixed x lands on i^+ and i^-", p + q, [PI, -PI], 1e-9)
    ck.finite("Football: the curvature is the same everywhere",
              pl.kretschmann(ck.uniform(-5, 5, 50), ck.uniform(-5, 5, 50)))
    ball, = cf.slices.moments(METRIC, "football")
    v = cf.View("football", "Carroll and Guica, Polar Angles", [-PI - 0.35, PI + 0.35, -PI - 0.25, PI + 0.25],
                "football")
    v.fill("region", cf.DIAMOND)
    v.fill("cover", cf.DIAMOND)
    cf.grid(v, "r", lambda x, t: cf.mink_pq(t, x), (-4, -2, -1, 0, 1, 2, 4), cf.S_ALL)
    cf.grid(v, "t", cf.mink_pq, (-4, -2, -1, 0, 1, 2, 4), cf.S_ALL)
    cf.diamond_edges(v)
    v.legend("cover", "the whole plane, which $t$ and $x$ cover")
    v.legend("r", "$x$ constant, at $0$, $\\pm a$, $\\pm 2a$, and $\\pm 4a$")
    v.legend("t", "$ct$ constant, at the same values")
    v.slice(ball, points=[cf.mink_pq(0.0, 0.0)], label="$t = 0$, $x = 0$")
    return [v]


# ---------------------------------------------------------------- the embedding diagram
#
# The football at a = 1 and alpha = 1/2: a^2(d theta^2 + alpha^2 sin^2 theta d phi^2) is the surface of revolution
# of radius a alpha sin(theta) at the height z(theta) = a E(theta), E(theta) the integral of
# sqrt(1 - alpha^2 cos^2 u) from 0 to theta, which is ellipeinc(pi/2, alpha^2) - ellipeinc(pi/2 - theta, alpha^2).
# Each pole is the tip of a cone whose half angle has the sine alpha, 30 degrees here.


def football_height(theta, alpha=ALPHA):
    theta = np.asarray(theta, dtype=float)
    return ellipeinc(math.pi / 2, alpha ** 2) - ellipeinc(math.pi / 2 - theta, alpha ** 2)


def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "football")] = [
        "The football at one event of the four large dimensions, "
        "$a^2(d\\theta^2 + \\alpha^2\\sin^2\\theta\\,d\\phi^2)$, with a brane at each pole, the tip of a cone "
        "of deficit angle $\\delta = 2\\pi(1 - \\alpha)$."]


def embedding_views(ck, src, em):
    sl = em.Slice(src, METRIC, "football", "\\theta", "\\phi", {"t": 0, "x": 0, "y": 0, "z": 0}, FOOTBALL)
    name = "The football"
    size = 3.0
    rings = (math.pi / 6, math.pi / 3, math.pi / 2, 2 * math.pi / 3, 5 * math.pi / 6)
    ball = em.Piece("football", "sheet", sl, 0.0, math.pi, 0.0, 1,
                    (("axis", "the brane at the pole $\\theta = 0$"), ("axis", "the brane at the pole $\\theta = \\pi$")),
                    [(t, "r", None) for t in rings], size)
    ck.isometry(f"{name}, the surface of theta and phi", ball)
    ck.form(f"{name}, the height a E(theta)", ball, football_height, size)
    ck.radius(f"{name}, the radius a alpha sin(theta)", ball, lambda t: ALPHA * np.sin(t), size)
    surface = em.Surface([ball])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *ball.at(math.pi / 2), "$\\theta = \\pi/2$")
    fig.legend("fill", "cover", "the football, but for its poles")
    fig.legend("line", "r", "$\\theta$ constant, every $\\pi/6$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    return [em.view("football", "The football", "$a$", [surface], fig.done(), settings=SETTINGS)]


# ---------------------------------------------------------------- the curvature figure
#
# The published Kretschmann and Ricci scalars of the supergravity chart against r, at r_0 = 1 and r_1 = 2, from the
# brane at r = 0 out toward the brane at infinity. At r = 0 they are those of a sphere's cap of the warped metric,
# and far out both fall off.

X_LO, X_HI = 0.0, 6.0


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    r0, r1 = 1.0, 2.0
    params = {"r_0": r0, "r_1": r1}
    values = [r0, r1]
    K = cv.nr_published(src, METRIC, "supergravity", "kretschmann", ["r"], ["r_0", "r_1"])
    R = cv.nr_published(src, METRIC, "supergravity", "ricci_scalar", ["r"], ["r_0", "r_1"])
    rs = np.linspace(X_LO, X_HI, cv.SAMPLES)
    k, rr = K(rs, *values), R(rs, *values)
    ck(f"{METRIC} K and R are positive on the range drawn", bool(np.all(k > 0) and np.all(rr > 0)))
    ck(f"{METRIC} at r_1 = r_0 the scalars are the football's of radius r_0/2, K = 64/r_0^4 and R = 8/r_0^2",
       np.allclose(K(rs, 1.0, 1.0), 64.0, rtol=1e-10) and np.allclose(R(rs, 1.0, 1.0), 8.0, rtol=1e-10))
    x_axis = cv.axis("$r/r_0$", X_LO, X_HI)
    lo_k, hi_k = 10 ** math.floor(math.log10(k.min())), 10 ** math.ceil(math.log10(k.max()))
    lo_r, hi_r = 10 ** math.floor(math.log10(rr.min())), 10 ** math.ceil(math.log10(rr.max()))
    K_scale = {"kind": "log", "from": lo_k, "to": hi_k}
    R_scale = {"kind": "log", "from": lo_r, "to": hi_r}
    panels = [{"id": "K", "name": "$K\\,r_0^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
              {"id": "R", "name": "$R\\,r_0^2$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    curves = (cv.line_curves(ck, METRIC, "K", "K", K, "r", x_axis, K_scale, height["K"], params)
              + cv.line_curves(ck, METRIC, "R", "R", R, "r", x_axis, R_scale, height["R"], params))
    ck(f"{METRIC} both curves stay inside their panels",
       not any(cv.beyond(K, x_axis, K_scale, values)) and not any(cv.beyond(R, x_axis, R_scale, values)))
    clip_k = f"Logarithmic, ${_tex(lo_k)}$ to ${_tex(hi_k)}$."
    clip_r = f"Logarithmic, ${_tex(lo_r)}$ to ${_tex(hi_r)}$."
    return [{
        "id": "radial", "label": "against $r$", "kind": "line", "x": x_axis, "panels": panels,
        "curves": curves, "marks": [],
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"]],
        "caption": [
            "The Kretschmann scalar $K$ and the Ricci scalar $R$ of the warped supergravity solution against $r$ "
            "($r_1 = 2r_0$), from the brane at $r = 0$ toward the brane at $r \\to \\infty$."],
        "ricci_sentences": [],
        "per_scalar": cv.scalar_clips(clip_k, clip_r),
        "settings": SETTINGS_SUPERGRAVITY,
        "clip": f"$K$ logarithmic, ${_tex(lo_k)}$ to ${_tex(hi_k)}$; $R$ logarithmic, ${_tex(lo_r)}$ to ${_tex(hi_r)}$.",
    }]


def _tex(value):
    exponent = round(math.log10(value))
    return "1" if exponent == 0 else ("10" if exponent == 1 else f"10^{{{exponent}}}")
