"""The drawings of the bubbles of nothing, every length in units of r_0, at beta = r_0 for the Kerr bubbles
and L = r_0 for the bubbles of anti-de Sitter space.

On the plane of the time and r at fixed angles and chi, each chart's metric is a function of r times
-dtau^2 + dr^2/F(r), so the rays keep tau -+ Z(r), with Z the integral of dr/sqrt(F) from the bubble:

    witten, static (theta = 0)   F = r^2 - r_0^2,              Z = arccosh(r/r_0);
    kerr                         F = r^2 - beta^2 - r_0 r,     Z = arccosh((2r - r_0)/sqrt(r_0^2 + 4 beta^2));
    kerr_milne                   the same Z, with asinh(t) for tau;
    kerr_five (theta = 0)        F = r^2(r^2 - r_b^2)/(r^2 - beta^2), traced by the script;
    ads_five                     F = r^4/L^2 + r^2 - r_0^2, traced, finite at the boundary;
    ads_four                     F = r^4/L^2 + r^2 - r_0 r, traced, finite at the boundary.

The rays with no momentum along phi and chi stay on these planes, since phi and chi are Killing
coordinates and nothing couples them to the time or r.

The conformal diagram is the plane of tau and r of Witten's chart (theta = pi/2, phi = 0). With
sigma = arccosh(r/r_0) the plane is r^2(-dtau^2 + dsigma^2), and T = rho sinh(tau), X = rho cosh(tau)
with rho = r + sqrt(r^2 - r_0^2) = r_0 e^sigma carry it onto the region X^2 - T^2 >= r_0^2, X > 0 of
Minkowski's plane, with -dT^2 + dX^2 = rho^2(-dtau^2 + dsigma^2) and rho/r -> 2 far away, so the conformal
factor stays finite toward infinity: the bubble is the hyperbola X^2 - T^2 = r_0^2 and meets past and
future null infinity, as Horowitz and Maeda state.

The embedding diagram is the cigar of r and chi at tau = 0 (theta = pi/2, phi = 0): its circles have
the radius r_0 sqrt(1 - r_0^2/r^2), and dz/dr = sqrt(r^4 + r^2 r_0^2 + r_0^4)/r^2. The cigar is the same
at every tau, since nothing in the plane of r and chi depends on tau, so it is one surface and no
movie. black_hole_bubbles.md beside this file records each choice.
"""
import math

import numpy as np

METRIC = "black_hole_bubbles"
R0 = 1.0
BETA = 1.0
RB_KERR = (R0 + math.sqrt(R0 ** 2 + 4 * BETA ** 2)) / 2      # (1 + sqrt 5)/2
RB_FIVE = math.sqrt(R0 ** 2 + BETA ** 2)                      # sqrt 2
RB_ADS5 = math.sqrt((math.sqrt(5.0) - 1) / 2)                 # L = r_0
RB_ADS4 = 0.6823278038280193                                  # the real root of r^3 + r - 1
TOP = 4.0                                                     # the cigar is drawn out to r = 4 r_0

P_WITTEN = {"r_0": "1"}
P_KERR = {"r_0": "1", "beta": "1", "r_b": "(1 + sqrt(5))/2"}
P_FIVE = {"r_0": "1", "beta": "1", "r_b": "sqrt(2)"}
P_ADS5 = {"r_0": "1", "L": "1", "r_b": "sqrt((sqrt(5) - 1)/2)"}
P_ADS4 = {"r_0": "1", "L": "1", "r_b": "0.6823278038280193"}
EQUATOR = {"theta": "pi/2", "phi": "0", "chi": "0"}
AXIS = {"theta": "0", "phi": "0", "chi": "0"}
FLAT_PLANE = {"phi": "0", "chi": "0"}
BUBBLE = "the bubble"


def Z_witten(r):
    return np.arccosh(np.maximum(np.asarray(r, dtype=float) / R0, 1.0))


def Z_kerr(r):
    return np.arccosh(np.maximum((2 * np.asarray(r, dtype=float) - R0) / math.sqrt(R0 ** 2 + 4 * BETA ** 2), 1.0))


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    rows = (
        ("witten", ("\\tau", "r"), (R0, R0 + 3, -1.5, 1.5), "$\\tau$", P_WITTEN, EQUATOR, "tau", R0),
        ("static", ("t", "r"), (R0, R0 + 3, -1.5, 1.5), "$t$", P_WITTEN, AXIS, "t", R0),
        ("kerr", ("\\tau", "r"), (RB_KERR, RB_KERR + 3, -1.5, 1.5), "$\\tau$", P_KERR, FLAT_PLANE, "tau", RB_KERR),
        ("kerr_milne", ("t", "r"), (RB_KERR, RB_KERR + 3, -1.5, 1.5), "$t$", P_KERR, FLAT_PLANE, "t", RB_KERR),
        ("kerr_five", ("t", "r"), (RB_FIVE, RB_FIVE + 3, -1.5, 1.5), "$t$", P_FIVE, AXIS, "t", RB_FIVE),
        ("ads_five", ("\\tau", "r"), (RB_ADS5, RB_ADS5 + 3, -1.5, 1.5), "$\\tau$", P_ADS5, EQUATOR, "tau", RB_ADS5),
        ("ads_four", ("\\tau", "r"), (RB_ADS4, RB_ADS4 + 3, -1.5, 1.5), "$\\tau$", P_ADS4, FLAT_PLANE, "tau", RB_ADS4),
    )
    for system, plane, box, ylabel, params, fixed, tau, edge in rows:
        nr.DIAGRAMS.append(nr.Diagram(METRIC, system, "radial", "$" + ("\\tau" if tau == "tau" else "t") + "$ and $r$",
                                      plane, box, "$r/r_0$", ylabel, params, fixed, tau=tau,
                                      lines=(("shell", "r", repr(edge), BUBBLE),)))
    nr.CAPTIONS[(METRIC, "witten", "radial")] = [
        "The plane of $\\tau$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$, $\\chi = 0$), each ray a null geodesic, from the "
        "bubble at $r = r_0$, where the circle $\\chi$ closes, outward; along every ray $\\tau \\mp \\mathrm{arcosh}(r/r_0)$ is constant."]
    nr.CAPTIONS[(METRIC, "static", "radial")] = [
        "The plane of $t$ and $r$ on the axis $\\theta = 0$ ($\\phi = 0$, $\\chi = 0$), each ray a null geodesic, from the "
        "bubble at $r = r_0$ outward; along every ray $t \\mp \\mathrm{arcosh}(r/r_0)$ is constant, as in Witten's coordinates."]
    nr.CAPTIONS[(METRIC, "kerr", "radial")] = [
        "The plane of $\\tau$ and $r$ ($\\phi = 0$, $\\chi = 0$) of the Kerr bubble ($\\beta = r_0$), each ray a null "
        "geodesic, from the bubble at $r = r_b = (1 + \\sqrt{5})r_0/2$ outward."]
    nr.CAPTIONS[(METRIC, "kerr_milne", "radial")] = [
        "The plane of $t$ and $r$ ($\\phi = 0$, $\\chi = 0$) of the Kerr bubble ($\\beta = r_0$) in the time "
        "$t = \\sinh\\tau$, each ray a null geodesic, from the bubble at $r = r_b = (1 + \\sqrt{5})r_0/2$ outward."]
    nr.CAPTIONS[(METRIC, "kerr_five", "radial")] = [
        "The plane of $t$ and $r$ on the axis $\\theta = 0$ ($\\phi = 0$, $\\chi = 0$) of the Kerr bubble of five "
        "dimensions ($\\beta = r_0$), each ray a null geodesic, from the bubble at $r = r_b = \\sqrt{2}\\,r_0$ outward."]
    nr.CAPTIONS[(METRIC, "ads_five", "radial")] = [
        "The plane of $\\tau$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$, $\\chi = 0$) of the bubble of anti-de Sitter "
        "space of five dimensions ($L = r_0$), each ray a null geodesic, from the bubble at $r = r_b = 0.786\\,r_0$; "
        "a ray reaches the boundary in a finite $\\tau$."]
    nr.CAPTIONS[(METRIC, "ads_four", "radial")] = [
        "The plane of $\\tau$ and $r$ ($\\phi = 0$, $\\chi = 0$) of the bubble of anti-de Sitter space of four "
        "dimensions ($L = r_0$), each ray a null geodesic, from the bubble at $r = r_b = 0.682\\,r_0$; a ray reaches "
        "the boundary in a finite $\\tau$."]
    # Beside the bubble dZ/dr grows as 1/sqrt(r - r_b) and each ray turns vertical, so the comparison
    # leaves out the sliver within r_0/50 of it, where the tracing step and not the ray sets the drift.
    near_witten = lambda t, r: r > R0 + 0.02  # noqa: E731
    near_kerr = lambda t, r: r > RB_KERR + 0.02  # noqa: E731
    nr.CLOSED_FORMS[(METRIC, "witten", "radial")] = (lambda t, r: t + Z_witten(r), lambda t, r: t - Z_witten(r),
                                                     near_witten)
    nr.CLOSED_FORMS[(METRIC, "static", "radial")] = (lambda t, r: t + Z_witten(r), lambda t, r: t - Z_witten(r),
                                                     near_witten)
    nr.CLOSED_FORMS[(METRIC, "kerr", "radial")] = (lambda t, r: t + Z_kerr(r), lambda t, r: t - Z_kerr(r), near_kerr)
    nr.CLOSED_FORMS[(METRIC, "kerr_milne", "radial")] = (lambda t, r: np.arcsinh(t) + Z_kerr(r),
                                                         lambda t, r: np.arcsinh(t) - Z_kerr(r), near_kerr)


def register_slices(sl):
    sl.FLAT[(METRIC, "witten", "radial")] = lambda: sl.one(METRIC, lambda m: sl.along(0.0, *m.reach("witten", "r")))
    # On the axis theta = 0 of the static chart, t = 0 is Witten's tau = 0, at the same r.
    sl.FLAT[(METRIC, "static", "radial")] = lambda: sl.one(METRIC, lambda m: sl.along(0.0, *m.reach("witten", "r")))
    sl.FLAT_METRICS.add(METRIC)
    for system, what in (("kerr", "the Kerr bubble"), ("kerr_milne", "the Kerr bubble"),
                         ("kerr_five", "the Kerr bubble of five dimensions"),
                         ("ads_five", "the bubble of anti-de Sitter space of five dimensions"),
                         ("ads_four", "the bubble of anti-de Sitter space of four dimensions")):
        sl.HIDDEN[(METRIC, system, "radial")] = f"{what}, another spacetime than Witten's bubble, whose moment is embedded"


# ---------------------------------------------------------------- embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    eb.CAPTIONS[(METRIC, "cigar")] = [
        "The cigar of $r$ and $\\chi$ at $\\tau = 0$ ($\\theta = \\pi/2$, $\\phi = 0$), the circle $\\chi$ of radius "
        "$r_0\\sqrt{1 - r_0^2/r^2}$ closing smoothly on the bubble and widening toward a cylinder of radius $r_0$; "
        "the same surface at every $\\tau$."]


def embedding(eb, ck, src):
    """The cigar of r and chi at tau = 0, theta = pi/2, phi = 0, in units of r_0, with chi of period 2 pi r_0.
    Its circles have the radius R = sqrt(1 - 1/r^2), and g_rr - (dR/dr)^2 = (r^4 + r^2 + 1)/r^4, which the
    slice is written in so that the two parts that each diverge on the bubble cancel before they are
    evaluated; along the surface dR/ds = 1/r^3, 1 on the bubble, where the cigar is as smooth as the origin
    of a plane, and falling from there, so flat space carries all of it."""
    import sympy as sp
    from scipy.integrate import quad
    name = "bubbles of nothing"
    sl = eb.Slice(src, METRIC, "witten", "r", "\\chi", {"tau": 0, "theta": "pi/2", "phi": 0}, {"r_0": 1},
                  rewrite=lambda e, x: sp.factor(sp.cancel(e)))

    def radius(r):
        return np.sqrt(1 - 1 / np.asarray(r, dtype=float) ** 2)

    def slope(r):
        return 1 / np.asarray(r, dtype=float) ** 3

    def height(r):
        return np.array([quad(lambda u: math.sqrt(u ** 4 + u ** 2 + 1) / u ** 2, 1.0, v, epsabs=1e-12, epsrel=1e-12,
                              limit=200)[0] for v in np.atleast_1d(r)])
    size = max(2 * float(radius(TOP)), float(height(TOP)[0]))
    cigar = eb.Piece("cigar", "sheet", sl, R0, TOP, 0.0, 1,
                     (("axis", "the bubble $r = r_0$, where the circle $\\chi$ shrinks to a point"),
                      ("edge", "the surface runs on to $r \\to \\infty$, a cylinder of radius $r_0$")),
                     [(x, "r", None) for x in (1.5, 2.0, 3.0)] + [(TOP, "r", "$r = 4r_0$")], size)
    ck.isometry(f"{name}, the cigar", cigar)
    ck.radius(f"{name}, the cigar: its circles have the radius r_0 sqrt(1 - r_0^2/r^2)", cigar, radius, size)
    ck.form(f"{name}, the cigar: the quadrature of its height", cigar, height, size)
    rs = np.linspace(1.0, 40.0, 801)
    h = 1e-6
    ck.add(f"{name}, the cigar: dR/ds is 1 on the bubble", abs(float(slope(1.0)) - 1), 1e-14)
    ck.add(f"{name}, the cigar: dR/ds falls from the bubble on, so flat space carries the surface",
           float(max(np.max(np.diff(slope(rs))), 0.0)), 0.0)
    ck.add(f"{name}, the cigar: dR/ds is the slope of R against the proper distance",
           float(np.max(np.abs((radius(rs[1:] + h) - radius(rs[1:] - h)) / (2 * h) * np.sqrt(1 - 1 / rs[1:] ** 2)
                               - slope(rs[1:])))), 1e-6)
    ck.add(f"{name}, the cigar: far away its circles have the radius r_0", abs(float(radius(1e9)) - 1), 1e-12)
    surface = eb.Surface([cigar])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *cigar.at(2.0), "$r = 2r_0$")
    eb.ring_label(fig, [0, 0, 0], *cigar.at(TOP), "$r = 4r_0$")
    fig.legend("fill", "cover", "the surface of $r$ and $\\chi$")
    fig.legend("line", "r", "$r$ constant")
    fig.legend("line", "meridian", "$\\chi$ constant")
    return [eb.view("cigar", "The Circle $\\chi$", "$r_0$", [surface], fig.done(),
                    settings="$r_0 = 1$, $\\chi$ of period $2\\pi r_0$.")]


# ---------------------------------------------------------------- conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal(cf, ck, src)
    cf.CAPTIONS[(METRIC, "witten")] = [
        "The plane of $\\tau$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$, $\\chi = 0$) of Witten's bubble, the region "
        "outside the hyperbola $X^2 - T^2 = r_0^2$ of Minkowski's plane: the bubble extends from past null infinity to "
        "future null infinity, and every line of constant $r$ meets it there."]


def conformal(cf, ck, src):
    """One view of Witten's plane of tau and r, through T = rho sinh(tau), X = rho cosh(tau) with
    rho = r + sqrt(r^2 - r_0^2), which carries -r^2 dtau^2 + dr^2/(1 - r_0^2/r^2) = r^2(-dtau^2 + dsigma^2),
    sigma = arccosh(r/r_0), onto (r^2/rho^2)(-dT^2 + dX^2), and then by Minkowski's maps p, q =
    arctan(T -+ X). The bubble rho = r_0 is the line X = q - p = pi/2. The map is checked conformal
    against the published metric, and the Kretschmann scalar to be 72 r_0^4/r^8."""
    PI = cf.PI
    plane = cf.Plane(src, METRIC, "witten", ("\\tau", "r"), EQUATOR, P_WITTEN)

    def rho(r):
        r = np.asarray(r, dtype=float)
        return r + np.sqrt(np.maximum(r * r - R0 * R0, 0.0))

    def mapping(t, r):
        t = np.asarray(t, dtype=float)
        return cf.mink_pq(rho(r) * np.sinh(t), rho(r) * np.cosh(t))

    future = lambda t, r: (1, 0)  # noqa: E731
    name = "bubbles of nothing"
    ck.chart(f"{name}, witten", plane, mapping, ck.uniform(-3, 3), ck.uniform(1.0001, 8.0), future)
    taus = ck.uniform(-3, 3, 40)
    for r in (1.0001, 1.5, 3.0):
        K = plane.kretschmann(taus, np.full(40, r))
        ck.limit(f"{name}: K = 72 r_0^4/r^8 at r = {r:g}",
                 float(np.max(np.abs(np.asarray(K, dtype=float) - 72.0 / r ** 8))), 0.0, 1e-9)
    p, q = mapping(np.linspace(-6, 6, 25), np.full(25, R0))
    ck.limit(f"{name}: the bubble is the line X = pi/2", float(np.max(np.abs(q - p - PI / 2))), 0.0, 1e-12)

    S = cf.spread(-np.inf, np.inf, 600, 8)
    v = cf.View("witten", "Witten's Bubble", [PI / 2 - 0.3, PI + 0.3, -PI / 2 - 0.3, PI / 2 + 0.3], "witten")
    ts = np.linspace(-8, 8, 161)
    X, T = cf.xt(*mapping(ts, np.full_like(ts, R0)))
    edge = [[float(x), float(t)] for x, t in zip(X, T)]
    region = [[PI / 2, -PI / 2]] + edge + [[PI / 2, PI / 2], [PI, 0.0]]
    v.fill("region", region)
    v.fill("cover", region)
    radii = np.linspace(1.0, 60.0, 4001)
    for r0 in (1.5, 2.0, 4.0):
        v.curve("r", *mapping(S, np.full_like(S, r0)))
    for t0 in (-2, -1, 0, 1, 2):
        v.curve("t", *mapping(np.full_like(radii, t0), radii))
    v.curve("surface", *mapping(S, np.full_like(S, R0)))
    v.line("scri", [[[PI / 2, PI / 2], [PI, 0.0]], [[PI / 2, -PI / 2], [PI, 0.0]]])
    v.layers.append({"kind": "point", "class": "infinity", "at": [round(PI, 4), 0.0]})
    v.label_xt((PI, 0.0), "$i^0$", "l", dx=6)
    v.label_xt((3 * PI / 4, PI / 4), "$\\mathscr{I}^+$", "bl", dx=4, dy=-4)
    v.label_xt((3 * PI / 4, -PI / 4), "$\\mathscr{I}^-$", "tl", dx=4, dy=4)
    v.legend("cover", "the plane of $\\tau$ and $r$")
    v.legend("surface", "the bubble $r = r_0$")
    v.legend("scri", "null infinity")
    v.legend("r", "$r = 1.5$, $2$, and $4\\,r_0$")
    v.legend("t", "$\\tau$ constant")
    v.set(settings="$r_0 = 1$.")

    moment, = cf.slices.moments(METRIC, "cigar")
    lo, hi = moment.reach("witten", "r")
    r = np.linspace(lo, hi, 601)
    v.slice(moment, [mapping(np.zeros_like(r), r)])
    return [v]


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def curvature(cv, ck, src):
    """K against r from the stored scalars: Witten's bubble, 72 r_0^4/r^8, largest on the bubble, and the
    bubble of anti-de Sitter space of five dimensions at L = r_0, (40 r^8 + 72 r_0^4 L^4)/(r^8 L^4), which
    falls from the bubble to 40/L^4, the curvature of anti-de Sitter space of radius L. Each Ricci scalar
    is a constant, 0 and -20/L^2, and has no panel."""
    name = "bubbles of nothing"
    Kw = cv.Published(src, METRIC, "witten", "kretschmann", ["r"], ["r_0"])
    Ka = cv.Published(src, METRIC, "ads_five", "kretschmann", ["r"], ["r_0", "L"])
    views = []
    x_axis = cv.axis("$r/r_0$", 1.0, 5.0)
    K_scale = {"kind": "log", "from": 1e-4, "to": 100.0}
    panels = [{"id": "K", "name": "$K\\,r_0^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)}]
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    curves = cv.line_curves(ck, METRIC, "K", "K", Kw, "r", x_axis, K_scale, cv.PLOT_W / 2, {"r_0": R0})
    rs = np.linspace(1.0, 5.0, cv.SAMPLES)
    ck(f"{name}: K = 72 r_0^4/r^8 at every sample", bool(np.allclose(Kw(rs, R0), 72.0 / rs ** 8, rtol=1e-12)))
    ck(f"{name}: K falls from 72/r_0^4 on the bubble", bool(abs(float(Kw(np.array([1.0]), R0)[0]) - 72.0) < 1e-12)
       and bool(np.all(np.diff(Kw(rs, R0)) < 0)))
    views.append({
        "id": "witten", "label": "Witten's Bubble", "kind": "line", "system": "witten", "x": x_axis,
        "panels": panels, "curves": curves, "marks": [], "legend": [["line", "K", "$K$"]],
        "caption": ["The Kretschmann scalar $K = 72r_0^4/r^8$ of Witten's bubble against $r$, largest on the bubble "
                    "at $r = r_0$, where it is $72/r_0^4$, and falling as $r^{-8}$ away from it."],
        "settings": "$r_0 \\le r \\le 5r_0$.",
        "clip": "Logarithmic, $10^{-4}$ to $10^{2}$.",
    })
    x_axis = cv.axis("$r/L$", RB_ADS5, 5.0)
    K_scale = {"kind": "linear", "from": 0.0, "to": 600.0}
    panels = [{"id": "K", "name": "$K\\,L^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)}]
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    curves = cv.line_curves(ck, METRIC, "K", "K", Ka, "r", x_axis, K_scale, cv.PLOT_W / 2, {"r_0": R0, "L": 1.0})
    rs = np.linspace(RB_ADS5, 5.0, cv.SAMPLES)
    ck(f"{name}: anti-de Sitter, K = (40 r^8 + 72 r_0^4 L^4)/(r^8 L^4) at every sample",
       bool(np.allclose(Ka(rs, R0, 1.0), 40.0 + 72.0 / rs ** 8, rtol=1e-12)))
    ck(f"{name}: anti-de Sitter, K falls toward 40/L^4", bool(np.all(np.diff(Ka(rs, R0, 1.0)) < 0))
       and bool(abs(float(Ka(np.array([1e3]), R0, 1.0)[0]) - 40.0) < 1e-9))
    views.append({
        "id": "ads_five", "label": "Anti-de Sitter, Five Dimensions", "kind": "line", "system": "ads_five",
        "x": x_axis, "panels": panels, "curves": curves, "marks": [], "legend": [["line", "K", "$K$"]],
        "caption": ["The Kretschmann scalar $K$ of the bubble of anti-de Sitter space of five dimensions against $r$ "
                    "($L = r_0$), largest on the bubble at $r = r_b = 0.786\\,L$ and falling toward $40/L^4$, the "
                    "value in anti-de Sitter space."],
        "settings": "$r_0 = L$, $r_b \\le r \\le 5L$.",
        "clip": "Linear scale.",
    })
    return views
