"""The drawings of the spacelike branes, at Q = tau_0 = 1 for the S0-brane, ell = 1 and sigma_0 = 0 for
Gutperle and Strominger's SM5-brane, omega = 1 and gamma = pi/4 for Kruczenski, Myers, and Peet's, which
is the same SM5-brane, and n = 7, kappa = 1 for Townsend and Wohlfarth's universe.

On the plane of the time and chi at the origin of everything else, each S0 and SM5 chart is a function
of the time times -dT^2 + B(T)^2 dchi^2, so the rays are at constant chi -+ Z(T), Z the integral of dT/B:

    s0_brane (z = 0, phi = 0)          R^2(-dtau^2/(tau^2 - tau_0^2) + dchi^2),   Z = arccosh(tau/tau_0);
    s0_rn (w = 0, phi = 0)             rho^2(-drho^2/(rho^2 - Q^2) + dchi^2),    Z = arccosh(rho/Q);
    sm5_brane (x_i = 0, angles fixed)  ell^2 A^{2/3} B^{-8/3}(-dsigma^2 + B^2 dchi^2), Z = ln tanh(3 sigma/2)/3;
    sm5_kmp (y_i = 0, angles fixed)    f^{2/3}(1 - omega^6/u^6)^{2/3}(-du^2 + u^2 dchi^2), Z = ln u.

The rays with no momentum along the other coordinates stay on these planes: chi is the distance from the
origin of a hyperbolic space, every coordinate along the brane is a Killing coordinate, and the angles of
the hyperbolic space sit at the poles or the equators of their spheres. Townsend and Wohlfarth's plane of
t and r at theta = pi/2 has dr/dt = S^2 along a radial ray, traced by the script.

The conformal diagram is the S0-brane's plane of tau and chi: T = arccosh(tau/tau_0), X = chi maps it
onto the quarter T >= 0, X >= 0 of Minkowski's plane, -dtau^2/(tau^2 - tau_0^2) + dchi^2 = -dT^2 + dX^2, and
Minkowski's maps p, q = arctan(T -+ X) close it. The embedding diagram is the hyperbolic plane of chi and
phi at tau = 2 tau_0, of radius R = Q tau/tau_0 = 2, whose circles grow faster than the distance out to them,
so it is drawn in Minkowski space as one sheet of a hyperboloid. spacelike_branes.md beside this file
records each choice.
"""
import math

import numpy as np

METRIC = "spacelike_branes"
TAU_M = 2.0                                  # the moment embedded, tau = 2 tau_0
RADIUS = 2.0                                 # its radius Q tau/tau_0
CHI_TOP = 1.5                                # the hyperbolic plane is drawn out to chi = 1.5
P_S0 = {"Q": "1", "tau_0": "1"}
P_RN = {"Q": "1"}
P_SM5 = {"ell": "1", "sigma_0": "0"}
P_KMP = {"omega": "1", "gamma": "pi/4"}
P_TW = {"L": "1", "n": "7", "kappa": "1"}
ANGLES = {"alpha": "pi/2", "beta": "pi/2", "phi": "0"}


def _arccosh(x):
    return np.arccosh(np.maximum(np.asarray(x, dtype=float), 1.0))


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    rows = (
        ("s0_brane", ("\\tau", "\\chi"), (0.0, 3.0, 1.0, 4.0), "$\\tau/\\tau_0$", P_S0, {"z": "0", "phi": "0"}, "tau"),
        ("s0_rn", ("\\rho", "\\chi"), (0.0, 3.0, 1.0, 4.0), "$\\rho/Q$", P_RN, {"w": "0", "phi": "0"}, "rho"),
        ("sm5_brane", ("\\sigma", "\\chi"), (0.0, 3.0, 0.1, 2.1), "$\\sigma$", P_SM5,
         {**{"x_%d" % i: "0" for i in range(1, 7)}, **ANGLES}, "sigma"),
        ("sm5_kmp", ("u", "\\chi"), (0.0, 2.0, 1.0, 3.0), "$u/\\omega$", P_KMP,
         {**{"y_%d" % i: "0" for i in range(1, 7)}, **ANGLES}, "u"),
    )
    for system, plane, box, ylabel, params, fixed, tau in rows:
        nr.DIAGRAMS.append(nr.Diagram(METRIC, system, "radial", "$" + plane[0] + "$ and $\\chi$", plane, box,
                                      "$\\chi$", ylabel, params, fixed, tau=tau))
    nr.DIAGRAMS.append(nr.Diagram(METRIC, "tw_einstein", "radial", "$t$ and $r$", ("t", "r"), (0.0, 1.4, -1.5, -0.05),
                                  "$r$", "$t$", P_TW, {"theta": "pi/2", "phi": "0"}, tau="t", mirror=True,
                                  families=("ingoing", "outgoing")))
    nr.CAPTIONS[(METRIC, "s0_brane", "radial")] = [
        "The plane of $\\tau$ and $\\chi$ of the S0-brane ($z = 0$, $\\phi = 0$, $Q = \\tau_0$), each ray a null "
        "geodesic, above the brane at $\\tau = \\tau_0$, where $g_{zz}$ vanishes; along every ray "
        "$\\chi \\mp \\mathrm{arcosh}(\\tau/\\tau_0)$ is constant."]
    nr.CAPTIONS[(METRIC, "s0_rn", "radial")] = [
        "The plane of $\\rho$ and $\\chi$ of the S0-brane ($w = 0$, $\\phi = 0$), each ray a null geodesic, above "
        "$\\rho = Q$, where $g_{ww}$ vanishes; along every ray $\\chi \\mp \\mathrm{arcosh}(\\rho/Q)$ is constant."]
    nr.CAPTIONS[(METRIC, "sm5_brane", "radial")] = [
        "The plane of $\\sigma$ and $\\chi$ of the SM5-brane ($x_i = 0$, $\\alpha = \\beta = \\pi/2$, $\\phi = 0$, "
        "$\\ell = 1$, $\\sigma_0 = 0$), each ray a null geodesic; along every ray "
        "$\\chi \\mp \\tfrac{1}{3}\\ln\\tanh(3\\sigma/2)$ is constant."]
    nr.CAPTIONS[(METRIC, "sm5_kmp", "radial")] = [
        "The plane of $u$ and $\\chi$ of the SM5-brane ($y_i = 0$, $\\alpha = \\beta = \\pi/2$, $\\phi = 0$, "
        "$\\omega = 1$, $\\gamma = \\pi/4$), each ray a null geodesic; along every ray "
        "$\\chi \\mp \\ln(u/\\omega)$ is constant."]
    nr.CAPTIONS[(METRIC, "tw_einstein", "radial")] = [
        "Radial null geodesics on the plane of $t$ and $r$ ($\\theta = \\pi/2$, $n = 7$, $\\kappa = 1$), with "
        "$dr/dt = \\pm S^2$, which grows toward $t = 0$."]
    # Beside the brane, and beside sigma = 0, dZ grows without bound and each ray turns flat, so the
    # comparison leaves out the sliver next to that edge, where the tracing step and not the ray sets the drift.
    nr.CLOSED_FORMS[(METRIC, "s0_brane", "radial")] = (lambda t, x: x + _arccosh(t), lambda t, x: x - _arccosh(t),
                                                       lambda t, x: t > 1.02)
    nr.CLOSED_FORMS[(METRIC, "s0_rn", "radial")] = (lambda t, x: x + _arccosh(t), lambda t, x: x - _arccosh(t),
                                                    lambda t, x: t > 1.02)
    z_sm5 = lambda t: np.log(np.tanh(1.5 * np.asarray(t, dtype=float))) / 3  # noqa: E731
    nr.CLOSED_FORMS[(METRIC, "sm5_brane", "radial")] = (lambda t, x: x + z_sm5(t), lambda t, x: x - z_sm5(t),
                                                        lambda t, x: t > 0.12)
    nr.CLOSED_FORMS[(METRIC, "sm5_kmp", "radial")] = (lambda t, x: x + np.log(t), lambda t, x: x - np.log(t),
                                                      lambda t, x: t > 1.02)


def register_slices(sl):
    # The moment tau = 2 tau_0 of the S0-brane is the line tau = 2 tau_0 across its plane of tau and chi, and
    # rho = Q tau/tau_0 = 2Q across the Reissner-Nordstrom chart's, at the same chi.
    sl.FLAT[(METRIC, "s0_brane", "radial")] = lambda: sl.one(METRIC, lambda m: sl.along(TAU_M, *m.reach("s0_brane", "\\chi")),
                                                         label="$\\tau = 2\\tau_0$")
    sl.FLAT[(METRIC, "s0_rn", "radial")] = lambda: sl.one(METRIC, lambda m: sl.along(TAU_M, *m.reach("s0_brane", "\\chi")),
                                                      label="$\\rho = 2Q$")
    sl.FLAT_METRICS.add(METRIC)
    for system, what in (("sm5_brane", "the SM5-brane"), ("sm5_kmp", "the SM5-brane"),
                         ("tw_einstein", "Townsend and Wohlfarth's universe")):
        sl.HIDDEN[(METRIC, system, "radial")] = f"{what}, another spacetime than the S0-brane, whose moment is embedded"


# ---------------------------------------------------------------- embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    eb.CAPTIONS[(METRIC, "hyperbolic")] = [
        "The hyperbolic plane of $\\chi$ and $\\phi$ of the S0-brane at $\\tau = 2\\tau_0$ ($z = 0$, $Q = \\tau_0$), "
        "of radius $Q\\tau/\\tau_0 = 2Q$, one sheet of a hyperboloid in Minkowski space, its circles of radius "
        "$2Q\\sinh\\chi$."]


def embedding(eb, ck, src):
    """The hyperbolic plane of chi and phi at tau = 2, z = 0, in units of Q = tau_0 = 1: its circles have the
    radius R sinh(chi) with R = 2, and they grow faster than the distance R dchi out to them, so the slice
    climbs in Minkowski space at dZ/dchi = sqrt((R cosh chi)^2 - R^2) = R sinh chi, to Z = R(cosh chi - 1),
    the sheet T^2 - X^2 - Y^2 = R^2 of a hyperboloid."""
    import sympy as sp
    name = "spacelike branes"
    sl = eb.Slice(src, METRIC, "s0_brane", "\\chi", "\\phi", {"tau": TAU_M, "z": 0}, {"Q": 1, "tau_0": 1},
                  rewrite=lambda e, x: sp.simplify(e), space="minkowski")

    def radius(chi):
        return RADIUS * np.sinh(np.asarray(chi, dtype=float))

    def height(chi):
        return RADIUS * (np.cosh(np.asarray(chi, dtype=float)) - 1)
    size = max(2 * float(radius(CHI_TOP)), float(height(CHI_TOP)))
    plane = eb.Piece("plane", "sheet", sl, 0.0, CHI_TOP, 0.0, 1,
                     (("axis", "the point $\\chi = 0$ of the hyperbolic plane"),
                      ("edge", "the plane runs on to $\\chi \\to \\infty$")),
                     [(x, "r", None) for x in (0.5, 1.0)] + [(CHI_TOP, "r", "$\\chi = 1.5$")], size)
    ck.isometry(f"{name}, the hyperbolic plane", plane)
    ck.radius(f"{name}, the hyperbolic plane: its circles have the radius 2 sinh(chi)", plane, radius, size)
    ck.form(f"{name}, the hyperbolic plane: its height in Minkowski space is 2(cosh(chi) - 1)", plane, height, size)
    chis = np.linspace(0.0, 3.0, 400)
    # d(R sinh chi)/ds = cosh chi against the proper distance s = R chi, at least 1 everywhere.
    ck.add(f"{name}, the hyperbolic plane: every circle grows at least as fast as the distance out to it",
           float(max(0.0, np.max(1.0 - np.cosh(chis)))), 0.0)
    surface = eb.Surface([plane])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *plane.at(1.0), "$\\chi = 1$")
    eb.ring_label(fig, [0, 0, 0], *plane.at(CHI_TOP), "$\\chi = 1.5$")
    fig.legend("fill", "cover", "the hyperbolic plane of $\\chi$ and $\\phi$")
    fig.legend("line", "r", "$\\chi$ constant")
    fig.legend("line", "meridian", "$\\phi$ constant")
    return [eb.view("hyperbolic", "The Hyperbolic Plane", "$Q$", [surface], fig.done(),
                    settings="$Q = \\tau_0 = 1$, $\\tau = 2\\tau_0$, $z = 0$.")]


# ---------------------------------------------------------------- conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal(cf, ck, src)
    cf.CAPTIONS[(METRIC, "s0_brane")] = [
        "The plane of $\\tau$ and $\\chi$ of the S0-brane ($z = 0$, $\\phi = 0$), conformal to the quarter "
        "$T \\ge 0$, $X \\ge 0$ of Minkowski's plane through $T = \\mathrm{arcosh}(\\tau/\\tau_0)$ and $X = \\chi$, "
        "with the brane at $\\tau = \\tau_0$ its lower edge."]


def conformal(cf, ck, src):
    """One view of the S0-brane's plane of tau and chi through T = arccosh(tau/tau_0), X = chi, which maps
    -A dtau^2 + R^2 dchi^2 = R^2(-dtau^2/(tau^2 - tau_0^2) + dchi^2) onto R^2(-dT^2 + dX^2), and then by
    Minkowski's maps p, q = arctan(T -+ X). The brane tau = tau_0 is the line T = 0. The map is checked
    conformal against the published metric, and the Kretschmann scalar to be 56 tau_0^8/(Q^4 tau^8)."""
    PI = cf.PI
    plane = cf.Plane(src, METRIC, "s0_brane", ("\\tau", "\\chi"), {"z": "0", "phi": "0"}, P_S0)

    def mapping(tau, chi):
        return cf.mink_pq(_arccosh(tau), np.asarray(chi, dtype=float))

    future = lambda t, r: (1, 0)  # noqa: E731
    name = "spacelike branes"
    ck.chart(f"{name}, s0_brane", plane, mapping, ck.uniform(1.0001, 8.0), ck.uniform(0.0, 4.0), future)
    chis = ck.uniform(0.0, 3.0, 40)
    for tau in (1.0001, 1.5, 3.0):
        K = plane.kretschmann(np.full(40, tau), chis)
        ck.limit(f"{name}: K = 56 tau_0^8/(Q^4 tau^8) at tau = {tau:g}",
                 float(np.max(np.abs(np.asarray(K, dtype=float) - 56.0 / tau ** 8))), 0.0, 1e-9)
    p, q = mapping(np.full(25, 1.0), np.linspace(0, 6, 25))
    ck.limit(f"{name}: the brane is the line T = 0", float(np.max(np.abs(q + p))), 0.0, 1e-12)

    S = cf.spread(0.0, np.inf, 600, 8)
    v = cf.View("s0_brane", "S0-Brane", [-0.3, PI + 0.3, -0.3, PI + 0.3], "s0_brane")
    region = [[0.0, 0.0], [PI, 0.0], [0.0, PI]]
    v.fill("region", region)
    v.fill("cover", region)
    taus = 1.0 + np.concatenate([np.geomspace(1e-9, 1.0, 400), 1.0 + np.geomspace(1e-3, 1e5, 2000)])
    for chi0 in (0.5, 1.0, 2.0):
        v.curve("r", *mapping(taus, np.full_like(taus, chi0)))
    for tau0 in (1.5, 2.0, 4.0):
        v.curve("t", *mapping(np.full_like(S, tau0), S))
    v.line("surface", [[[0.0, 0.0], [PI, 0.0]]])
    v.line("scri", [[[PI, 0.0], [0.0, PI]]])
    v.layers.append({"kind": "point", "class": "infinity", "at": [round(PI, 4), 0.0]})
    v.layers.append({"kind": "point", "class": "infinity", "at": [0.0, round(PI, 4)]})
    v.label_xt((PI, 0.0), "$i^0$", "l", dx=6)
    v.label_xt((0.0, PI), "$i^+$", "b", dy=-6)
    v.label_xt((PI / 2, PI / 2), "$\\mathscr{I}^+$", "bl", dx=4, dy=-4)
    v.legend("cover", "the plane of $\\tau$ and $\\chi$")
    v.legend("surface", "the brane $\\tau = \\tau_0$")
    v.legend("scri", "null infinity")
    v.legend("r", "$\\chi = 0.5$, $1$, and $2$")
    v.legend("t", "$\\tau = 1.5$, $2$, and $4\\,\\tau_0$")
    v.set(settings="$Q = \\tau_0 = 1$.")

    moment, = cf.slices.moments(METRIC, "hyperbolic")
    lo, hi = moment.reach("s0_brane", "\\chi")
    chi = np.linspace(lo, hi, 601)
    v.slice(moment, [mapping(np.full_like(chi, TAU_M), chi)], label="$\\tau = 2\\tau_0$")
    return [v]


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def curvature(cv, ck, src):
    """K against tau for the S0-brane from the stored scalar, 56 tau_0^8/(Q^4 tau^8), largest at the brane and
    falling as tau^-8; and K against t for Townsend and Wohlfarth's universe at n = 7, kappa = 1, from the
    stored scalar in S and m, each written out from its definition."""
    name = "spacelike branes"
    views = []
    Ks = cv.Published(src, METRIC, "s0_brane", "kretschmann", ["tau"], ["Q", "tau_0"])
    x_axis = cv.axis("$\\tau/\\tau_0$", 1.0, 4.0)
    K_scale = {"kind": "log", "from": 1e-4, "to": 100.0}
    panels = [{"id": "K", "name": "$K\\,Q^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)}]
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    curves = cv.line_curves(ck, METRIC, "K", "K", Ks, "tau", x_axis, K_scale, cv.PLOT_W / 2, {"Q": 1.0, "tau_0": 1.0})
    ts = np.linspace(1.0, 4.0, cv.SAMPLES)
    ck(f"{name}: K = 56/tau^8 at every sample", bool(np.allclose(Ks(ts, 1.0, 1.0), 56.0 / ts ** 8, rtol=1e-12)))
    views.append({
        "id": "s0_brane", "label": "S0-Brane", "kind": "line", "system": "s0_brane", "x": x_axis,
        "panels": panels, "curves": curves, "marks": [], "legend": [["line", "K", "$K$"]],
        "caption": ["The Kretschmann scalar $K = 56\\tau_0^8/(Q^4\\tau^8)$ of the S0-brane against $\\tau$ "
                    "($Q = \\tau_0$), $56/Q^4$ at the brane $\\tau = \\tau_0$ and falling as $\\tau^{-8}$."],
        "settings": "$Q = \\tau_0$, $\\tau_0 \\le \\tau \\le 4\\tau_0$.",
        "clip": "Logarithmic, $10^{-4}$ to $10^{2}$.",
    })
    Kt = cv.Published(src, METRIC, "tw_einstein", "kretschmann", ["t"], ["L", "n", "kappa"])
    x_axis = cv.axis("$t$", -1.5, -0.05)
    tt = np.linspace(-1.5, -0.05, cv.SAMPLES)
    values = np.asarray(Kt(tt, 1.0, 7.0, 1.0), dtype=float)
    K_scale = {"kind": "log", "from": 10.0, "to": 1e5}
    ck(f"{name}: Townsend and Wohlfarth, K lies inside its scale", bool(np.all(values > 10.0) and np.all(values < 1e5)))
    panels = [{"id": "K", "name": "$K\\,L^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)}]
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    curves = cv.line_curves(ck, METRIC, "K", "K", Kt, "t", x_axis, K_scale, cv.PLOT_W / 2, {"L": 1.0, "n": 7.0, "kappa": 1.0})
    views.append({
        "id": "tw_einstein", "label": "Townsend-Wohlfarth Universe", "kind": "line", "system": "tw_einstein", "x": x_axis,
        "panels": panels, "curves": curves, "marks": [], "legend": [["line", "K", "$K$"]],
        "caption": ["The Kretschmann scalar $K$ of Townsend and Wohlfarth's universe in the Einstein frame against "
                    "$t$ ($n = 7$, $\\kappa = 1$), largest toward the beginning as $t \\to -\\infty$."],
        "settings": "$L = 1$, $n = 7$, $\\kappa = 1$, $-1.5 \\le t \\le -0.05$.",
        "clip": "Logarithmic, $10$ to $10^{5}$.",
    })
    return views
