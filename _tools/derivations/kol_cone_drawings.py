"""The drawings of Kol's double cone: the plane of t and rho through chi = 0 of each Lorentzian
section, the cone of rho and phi at t = 0 in five and in six dimensions, and the Kretschmann
scalar against rho. kol_cone.md records why each is drawn and why the rest are not.

The cone has no length of its own, so every drawing takes any length ell as the unit of rho. On
chi = 0, theta = pi/2 (and psi = pi/2 in six dimensions) the reflections chi -> -chi and
theta -> pi - theta fix the plane of t and rho, so its null curves are null geodesics: with
g = drho^2 - rho^2 dt^2/(D - 2) there, rho = rho_0 e^(+-t/sqrt(D - 2)), and t +- sqrt(D - 2) ln rho
is constant along each family. The moment t = 0 is the line t = 0 on that plane, and the surface
of rho and phi at t = 0 has g_rhorho = 1 and g_phiphi = rho^2/(D - 2) in five dimensions and
rho^2/2 in six, a cone whose circles have radius rho/sqrt(3) or rho/sqrt(2) and whose height
climbs as z = sqrt(2/3) rho or rho/sqrt(2). K = 48/rho^4 in five dimensions and 72/rho^4 in six,
in each section, and the Ricci scalar vanishes in every chart.
"""
import math

import numpy as np

METRIC = "kol_cone"
EUCLIDEAN = ("euclidean_five", "euclidean_six")
LORENTZIAN = {"lorentzian_five": ("five", 5), "lorentzian_six": ("six", 6)}
FIXED = {"lorentzian_five": {"chi": "0", "theta": "pi/2", "phi": "0"},
         "lorentzian_six": {"chi": "0", "psi": "pi/2", "theta": "pi/2", "phi": "0"}}
NOT_DRAWN = {system: "Riemannian section of the cone: no null direction and no light cone in any chart."
             for system in EUCLIDEAN}
TOP = 3.0          # rho/ell out to 3 on every drawing
SIZE = 6.0


def register_null(nr):
    """The plane of t and rho at chi = 0 of each Lorentzian section, rho in units of any length."""
    nr.NOT_DRAWN.update({(METRIC, system): reason for system, reason in NOT_DRAWN.items()})
    for system, (_, D) in LORENTZIAN.items():
        key = (METRIC, system, "radial")
        nr.DIAGRAMS.append(nr.Diagram(
            METRIC, system, "radial", "$t$ and $\\rho$", ("t", "\\rho"), (0, TOP, -1.5, 1.5),
            "$\\rho/\\ell$", "$t$", {}, dict(FIXED[system])))
        root = math.sqrt(D - 2)
        held = "$\\chi = 0$, $\\theta = \\pi/2$, $\\phi = 0$" if D == 5 else \
            "$\\chi = 0$, $\\psi = \\theta = \\pi/2$, $\\phi = 0$"
        rate = "\\sqrt{3}" if D == 5 else "2"
        nr.CAPTIONS[key] = [
            "The plane of $t$ and $\\rho$ (" + held + "), with $\\rho$ in units of any length $\\ell$. "
            "Its null geodesics $\\rho \\propto e^{\\pm t/" + rate + "}$ reach the tip $\\rho = 0$ only as "
            "$t \\to \\mp\\infty$, and the horizon $\\chi = \\pm\\pi/2$ lies off the plane and meets it at the tip."]
        nr.CLOSED_FORMS[key] = (lambda t, r, k=root: t + k * np.log(r), lambda t, r, k=root: t - k * np.log(r),
                                lambda t, r: r > 0.01)


def register_slices(sl):
    for system, (view_id, _) in LORENTZIAN.items():
        sl.FLAT[(METRIC, system, "radial")] = (
            lambda system=system, view_id=view_id: sl.one(
                METRIC, lambda m: sl.along(0.0, *m.reach(system, "\\rho")), view_id=view_id))
    sl.FLAT_METRICS.add(METRIC)


def embedding(ck, src, eb):
    """The cone of rho and phi at t = 0 through chi = 0 in each Lorentzian section, apex at the tip."""
    views = []
    for system, (view_id, D) in LORENTZIAN.items():
        fixed = {"t": 0, **{k: v for k, v in FIXED[system].items() if k != "phi"}}
        sl = eb.Slice(src, METRIC, system, "\\rho", "\\phi", fixed, {})
        fold = 1 / math.sqrt(3) if D == 5 else 1 / math.sqrt(2)
        climb = math.sqrt(1 - fold ** 2)
        apex = eb.Piece("cone", "sheet", sl, 0.0, TOP, 0.0, 1,
                        (("apex", "the tip $\\rho = 0$, where the Kretschmann scalar diverges"),
                         ("edge", "the cone runs on to $\\rho \\to \\infty$")),
                        [(1.0, "r", None), (2.0, "r", None), (TOP, "r", None)], SIZE)
        ck.isometry(f"Kol's cone, {D} dimensions", apex)
        ck.radius(f"Kol's cone, {D} dimensions, circles of radius rho/sqrt(D - 2) or rho/sqrt(2)", apex,
                  lambda r, f=fold: f * r, SIZE)
        ck.form(f"Kol's cone, {D} dimensions, height z = sqrt(1 - fold^2) rho", apex,
                lambda r, k=climb: k * r, SIZE)
        surface = eb.Surface([apex])
        fig = eb.figure_of([surface], {"sheet": "cover"}, SIZE, eb.Camera(-90, 20))
        eb.ring_label(fig, [0, 0, 0], *apex.at(1.0), "$\\rho = \\ell$", side=-1, clear=True)
        eb.ring_label(fig, [0, 0, 0], *apex.at(TOP), "$3\\ell$", side=-1)
        radius = "\\rho/\\sqrt{3}" if D == 5 else "\\rho/\\sqrt{2}"
        fig.legend("fill", "cover", f"the cone of $\\rho$ and $\\phi$, circles of radius ${radius}$")
        fig.legend("line", "r", "$\\rho$ constant, at $\\ell$, $2\\ell$, and $3\\ell$")
        fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
        label = "Five dimensions" if D == 5 else "Six dimensions"
        views.append(eb.view(view_id, label, "$\\ell$", [surface], fig.done(), system=system,
                             settings="Any length $\\ell$ as the unit of $\\rho$."))
    return views


def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(ck, src, eb)
    eb.CAPTIONS[(METRIC, "five")] = [
        "The surface of $\\rho$ and $\\phi$ at $t = 0$ ($\\chi = 0$, $\\theta = \\pi/2$), a cone whose circles "
        "have radius $\\rho/\\sqrt{3}$, the radius of both spheres, with its apex at the tip."]
    eb.CAPTIONS[(METRIC, "six")] = [
        "The surface of $\\rho$ and $\\phi$ at $t = 0$ ($\\chi = 0$, $\\psi = \\theta = \\pi/2$), a cone whose "
        "circles have radius $\\rho/\\sqrt{2}$, the radius of the 3-sphere, with its apex at the tip."]


def register_conformal(cf):
    cf.NOT_DRAWN.add(METRIC)


def curvature(ck, src, cv):
    """K against rho/ell in five and six dimensions, from the stored scalars of the Lorentzian
    charts, with the Euclidean charts' K and every chart's vanishing Ricci scalar checked."""
    K5 = cv.Published(src, METRIC, "lorentzian_five", "kretschmann", ["rho"], [])
    K6 = cv.Published(src, METRIC, "lorentzian_six", "kretschmann", ["rho"], [])
    for system in (*EUCLIDEAN, *LORENTZIAN):
        ck(f"{METRIC} the {system} chart's Ricci scalar vanishes",
           cv.Published(src, METRIC, system, "ricci_scalar", ["rho"], []).expr == 0)
    rhos = (0.1, 1.0, 2.5)
    for system, K, k in (("euclidean_five", K5, 48), ("euclidean_six", K6, 72)):
        mirror = cv.Published(src, METRIC, system, "kretschmann", ["rho"], [])
        ck(f"{METRIC} K is {k}/rho^4 in both sections of {system}",
           all(abs(float(K.exact([r])) * r ** 4 / k - 1) < 1e-12 and abs(float(mirror.exact([r])) * r ** 4 / k - 1)
               < 1e-12 for r in rhos))
    x_axis = cv.axis("$\\rho/\\ell$", 0, TOP)
    scale = {"kind": "log", "from": 1e-1, "to": 1e5}
    panel = {"id": "K", "name": "$K\\,\\ell^4$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}
    cv.shape_checks(ck, f"{METRIC} line", [panel["aspect"]])
    curves = (cv.line_curves(ck, f"{METRIC} five", "K", "K", K5, "rho", x_axis, scale, cv.PLOT_W / 2, {})
              + cv.line_curves(ck, f"{METRIC} six", "K", "reference", K6, "rho", x_axis, scale, cv.PLOT_W / 2, {}))
    cuts = []
    for K, k in ((K5, 48), (K6, 72)):
        up, down = cv.beyond(K, x_axis, scale, [])
        edge = (k / scale["to"]) ** 0.25
        ck(f"{METRIC} K = {k}/rho^4 leaves the top of its panel inside rho = {edge:.4f} ell and nowhere else",
           not down and len(up) == 1 and up[0][0] == 0 and abs(up[0][1] - edge) < TOP / 100, f"{up} {down}")
        cuts.append(edge)
    ck(f"{METRIC} the cuts are about 0.15 ell and 0.16 ell", abs(cuts[0] - 0.148) < 0.001 and abs(cuts[1] - 0.164) < 0.001,
       f"{cuts}")
    return [{"id": "radial", "label": "the distance $\\rho$ from the tip", "kind": "line", "x": x_axis,
             "panels": [panel], "curves": curves, "marks": [],
             "legend": [["line", "K", "$K = 48/\\rho^4$, five dimensions"],
                        ["line", "reference", "$K = 72/\\rho^4$, six dimensions"]],
             "caption": ["The Kretschmann scalar $K$ against the distance $\\rho$ from the tip, the same in the "
                         "Euclidean and the Lorentzian section; the Ricci scalar vanishes."],
             "settings": "Any length $\\ell$ as the unit of $\\rho$.",
             "clip": "Logarithmic, $10^{-1}$ to $10^5$, cut within $0.15\\ell$ and $0.16\\ell$ of the tip."}]


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(ck, src, cv)
