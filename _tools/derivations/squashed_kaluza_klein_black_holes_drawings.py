"""The drawings of the squashed Kaluza-Klein black holes.

The squashed chart and the asymptotic chart are drawn at one member, in units of the circle's radius at
infinity, r_inf = 1: r_+ = 3/4 and r_- = 9/16, so that k = 25/16 on the outer horizon and 16/25 on the inner
one, k_0 = k(0) = 1225/4096, and the asymptotic chart's rho_0 = (r_inf/2) sqrt(k_0) = 35/128,
rho_+ = rho_0 r_+^2/(r_inf^2 - r_+^2) = 45/128 and rho_- = 81/640, with T = sqrt(k_0) t = 35t/64 and
rho = rho_0 r^2/(r_inf^2 - r^2). On the plane of t and r at fixed angles the metric is -f c^2dt^2 + (k^2/f)dr^2,
so the tortoise coordinate has dr_*/dr = k/f = 1225 r^4/((r^2 - 1)^2 (16r^2 - 9)(256r^2 - 81)), in partial
fractions

    r_* = (75/56) ln|(4r - 3)/(4r + 3)| - (81/350) ln|(16r - 9)/(16r + 9)| - (787/700) ln((1 - r)/(1 + r))
          + r/(2(1 - r^2)),

zero at r = 0, with the residues 1/(2 kappa_+) = 75/56 and -1/(2 kappa_-) = -81/350 at the horizons,
kappa_+ = 28/75 and kappa_- = 175/81, kappa_-/kappa_+ = 625/108. As r -> r_inf, r_* -> infinity as
1/(4(r_inf - r)): r_inf is spatial and null infinity of the plane, and the conformal diagram is the tower of
Reissner and Nordstrom with each exterior ending on null infinity at r_inf, each point a squashed 3-sphere.

The embedding diagram is the Hopf fibre over the pole theta = 0 at t = 0: there sigma_3 = d psi + d phi, and
the slice sweeps psi = phi, which takes d psi + d phi once round the fibre's period 4 pi as phi runs once
round, so the circle at r has the radius r and the profile rises at sqrt(k^2/f - 1), real for every
r_+ < r < r_inf since k > 1 > f there. Its height grows toward r_inf as sqrt(k_0) r_inf^2/(4(r_inf - r)), as
the asymptotic chart's rho does, while the circle tends to the radius r_inf of the circle at infinity. The slice runs through the outer bifurcation surface into a
second exterior.

The extremal hole on the Taub-NUT space is drawn at n = 1, N = r_inf/2 and M = r_inf/2.
squashed_kaluza_klein_black_holes.md beside this file is the derivation.
"""
import math

import numpy as np
from scipy.integrate import quad

METRIC = "squashed_kaluza_klein_black_holes"
RP, RM, RINF = 0.75, 0.5625, 1.0
SQUASHED = {"r_+": "3/4", "r_-": "9/16", "r_infty": 1}
ASYMPTOTIC = {"rho_0": "35/128", "rho_+": "45/128", "rho_-": "81/640"}
RHO0, RHO_P, RHO_M = 35 / 128, 45 / 128, 81 / 640
SQRT_K0 = 35 / 64
TAUB_NUT = {"M": "1/2", "N": "1/2"}
PLANE = {"theta": "pi/2", "phi": "0", "psi": "0"}
GH_PLANE = {"theta": "pi/2", "phi": "0", "zeta": "0"}
KAPPA = (28 / 75, 175 / 81)
RESIDUES = (75 / 56, -81 / 350)
TOP = 0.95                                       # the embedding is drawn out to r = 0.95 r_inf
UNIT = "r_\\infty"
UNIT_SETTINGS = "$r_\\infty = 1$, the unit of every length."
ASYMPTOTIC_SETTINGS = "$r_\\infty = 1$, the unit of every length, and $\\rho_0 = 35r_\\infty/128$."


def rstar(r):
    """The tortoise coordinate above, in units of r_inf, zero at r = 0."""
    r = np.asarray(r, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return (RESIDUES[0] * np.log(np.abs((4 * r - 3) / (4 * r + 3)))
                + RESIDUES[1] * np.log(np.abs((16 * r - 9) / (16 * r + 9)))
                - (787 / 700) * np.log((1 - r) / (1 + r)) + r / (2 * (1 - r * r)))


def k_of(r):
    r = np.asarray(r, dtype=float)
    return (1225 / 4096) / (1 - r * r) ** 2


def f_of(r):
    r = np.asarray(r, dtype=float)
    return (r * r - RP * RP) * (r * r - RM * RM) / r ** 4


def r_of_rho(rho):
    """The squashed chart's r at the asymptotic chart's rho, r = r_inf sqrt(rho/(rho + rho_0))."""
    rho = np.asarray(rho, dtype=float)
    return np.sqrt(rho / (rho + RHO0))


def rho_of_r(r):
    r = np.asarray(r, dtype=float)
    return RHO0 * r * r / (1 - r * r)


def away(gap=0.02):
    return lambda x, r: np.all([np.abs(r - z) > gap for z in (RP, RM)], axis=0) & (r > 1e-3) & (r < RINF - 1e-3)


def away_rho(gap=0.02):
    return lambda x, rho: np.all([np.abs(rho - z) > gap for z in (RHO_P, RHO_M)], axis=0) & (rho > 1e-3)


# ---------------------------------------------------------------- the spacetime diagrams

def register_null(nr):
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, "squashed", "radial", "$t$ and $r$", ("t", "r"), (0, 1, -0.5, 0.5),
                   f"$r/{UNIT}$", f"$ct/{UNIT}$", SQUASHED, PLANE, orient="ingoing"),
        nr.Diagram(METRIC, "asymptotic", "radial", "$T$ and $\\rho$", ("T", "\\rho"), (0, 1, -0.5, 0.5),
                   f"$\\rho/{UNIT}$", f"$cT/{UNIT}$", ASYMPTOTIC, PLANE, orient="ingoing"),
        nr.Diagram(METRIC, "taub_nut", "radial", "$T$ and $R$", ("T", "R"), (0, 2, -1, 1),
                   f"$R/{UNIT}$", f"$cT/{UNIT}$", TAUB_NUT, GH_PLANE, tau="T"),
    ))
    nr.CAPTIONS.update({
        (METRIC, "squashed", "radial"): [
            "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\phi = \\psi = 0$; $r_+ = 3r_\\infty/4$, "
            "$r_- = 9r_\\infty/16$), the light cones narrowing to a line at both horizons and again toward "
            "spatial infinity $r \\to r_\\infty$."],
        (METRIC, "asymptotic", "radial"): [
            "The plane of $T$ and $\\rho$ ($\\theta = \\pi/2$, $\\phi = \\psi = 0$; $\\rho_0 = 35r_\\infty/128$), the "
            "light cones narrowing to a line at the horizons $\\rho_+ = 45r_\\infty/128$ and "
            "$\\rho_- = 81r_\\infty/640$ and widening to those of flat spacetime far away."],
        (METRIC, "taub_nut", "radial"): [
            "The plane of $T$ and $R$ ($\\theta = \\pi/2$, $\\phi = \\zeta = 0$; $M = N = r_\\infty/2$) of the "
            "extremal hole, the light cones narrowing to a line toward its degenerate horizon $R = 0$."],
    })
    nr.CLOSED_FORMS.update({
        (METRIC, "squashed", "radial"): (lambda t, r: t + rstar(r), lambda t, r: t - rstar(r), away()),
        (METRIC, "asymptotic", "radial"): (lambda T, rho: T + SQRT_K0 * rstar(r_of_rho(rho)),
                                           lambda T, rho: T - SQRT_K0 * rstar(r_of_rho(rho)), away_rho()),
    })


# ---------------------------------------------------------------- the moment t = 0 on the other drawings

def slice_marks(sl, system):
    """The moment t = 0 outside r_+ along r in the squashed chart, and along rho = rho_0 r^2/(r_inf^2 - r^2)
    at T = 0 in the asymptotic chart."""
    m, = sl.moments(METRIC, "outside")
    lo, hi = m.reach("squashed", "r")
    if system == "asymptotic":
        lo, hi = float(rho_of_r(lo)), float(rho_of_r(hi))
    return [sl.Mark(m, sl.along(0.0, lo, hi))]


def register_slices(sl):
    sl.FLAT.update({
        (METRIC, "squashed", "radial"): lambda: slice_marks(sl, "squashed"),
        (METRIC, "asymptotic", "radial"): lambda: slice_marks(sl, "asymptotic"),
        (METRIC, "taub_nut", "radial"): lambda: [],
    })
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding_views(eb, ck, src)
    eb.CAPTIONS.update({
        (METRIC, "outside"): [
            "The circle of the fifth dimension over the pole $\\theta = 0$ at one moment of $t$ "
            "($r_+ = 3r_\\infty/4$, $r_- = 9r_\\infty/16$), of radius $r$ from the throat $r_+$ toward $r_\\infty$."],
    })


def height(r):
    """The rise of the profile from the throat r_+ to r, the integral of sqrt(k^2/f - 1), taken in
    s = sqrt(r - r_+), in which the integrand stays finite at the throat."""
    def integrand(s):
        x = RP + s * s
        scaled = k_of(x) ** 2 * x ** 4 / ((x + RP) * (x * x - RM * RM))
        return 2 * math.sqrt(scaled - s * s)
    return np.array([quad(integrand, 0.0, math.sqrt(x - RP), epsabs=1e-13, epsrel=1e-12, limit=400)[0]
                     for x in np.atleast_1d(r)])


def embedding_views(eb, ck, src):
    name = "Squashed Kaluza-Klein hole"
    sl = eb.Slice(src, METRIC, "squashed", "r", "\\phi", {"t": 0, "theta": 0}, SQUASHED, swept={"psi": "phi"})
    found = [z for z in sl.horizons() if 0 < z < RINF]
    ck.add(f"{name}: the horizons are at 3/4 and 9/16 of r_inf",
           abs(found[0] - RP) + abs(found[1] - RM) + abs(len(found) - 2), 1e-12)
    ck.stops(f"{name}, between the horizons", sl, np.linspace(RM, RP, 402)[1:-1])
    radii, size = (0.8, 0.85, 0.9), 2 * TOP
    marks = [(RP, "horizon", "$r = r_+$")] + [(r, "r", None) for r in radii] + [(TOP, "r", None)]
    near = eb.Piece("exterior", "sheet", sl, RP, TOP, 0.0, 1,
                    (("throat", "the throat $r = r_+$, the bifurcation surface of the outer horizon, where the "
                                "other exterior begins"),
                     ("edge", "the surface continues toward $r \\to r_\\infty$, a cylinder of radius $r_\\infty$")),
                    marks, size)
    far = eb.Piece("other_exterior", "sheet2", sl, RP, TOP, 0.0, -1,
                   (("throat", "the throat $r = r_+$"),
                    ("edge", "the surface continues toward $r \\to r_\\infty$, a cylinder of radius $r_\\infty$")),
                   [(r, "r2", None) for r in radii] + [(TOP, "r2", None)], size)
    for p in (near, far):
        ck.isometry(f"{name}, {p.id}", p)
        ck.radius(f"{name}, {p.id}, the circle of radius r", p, lambda r: np.asarray(r, dtype=float), size)
    ck.join(f"{name}, the two sheets at the throat", near, RP, far, RP)
    ck.form(f"{name}, against the quadrature of sqrt(k^2/f - 1)", near, height, size)
    rise = height(np.array([0.999, 0.9999]))
    tail = (rise[1] - rise[0]) / (1 / 1e-4 - 1 / 1e-3)
    ck.add(f"{name}: the height grows toward r_inf as sqrt(k_0) r_inf^2/(4 (r_inf - r)) = 35/(256 (r_inf - r)), "
           "as the asymptotic chart's rho does, along the cylinder of radius r_inf", abs(tail / (35 / 256) - 1), 0.01)
    outside = eb.Surface([near, far])
    fig = eb.figure_of([outside], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(RP), "$r = r_+$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *near.at(TOP), f"$0.95\\,{UNIT}$")
    fig.legend("fill", "cover", "the exterior $t$ and $r$ cover")
    fig.legend("line", "r", f"$r$ constant, $0.8$ to $0.95\\,{UNIT}$")
    fig.legend("line", "r2", "the same radii on the other exterior")
    fig.legend("line", "horizon", "the throat $r = r_+$")
    fig.legend("line", "meridian", "$\\phi = \\psi$ constant, every $15°$")
    between = ("Between the horizons, $r_- < r < r_+$, $g_{rr} < 0$: $r$ is a time there, and a slice of "
               "constant $t$ is no moment of space.")
    return [eb.view("outside", "Outside $r_+$", f"${UNIT}$", [outside], fig.done(), settings=UNIT_SETTINGS,
                    stops=[between])]


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(cf, ck, src)
    text = ("The maximal extension ($r_+ = 3r_\\infty/4$, $r_- = 9r_\\infty/16$), each point in the diagram a squashed 3-sphere, "
            "the Reissner-Nordström sequence of regions with null infinity at $r \\to r_\\infty$.")
    far = ("The maximal extension ($\\rho_+ = 45r_\\infty/128$, $\\rho_- = 81r_\\infty/640$), each point in the diagram a squashed "
           "3-sphere, the Reissner-Nordström sequence of regions with null infinity at $\\rho \\to \\infty$.")
    cf.CAPTIONS.update({(METRIC, "squashed"): [text], (METRIC, "asymptotic"): [far]})


def make_tower(cf, pl):
    """The tower of the two horizons, whose tortoise coordinate is the closed form above, checked against the
    published metric of the squashed chart: (dr_*/dr)^2 = -g_rr/g_tt, the roots of g^rr, and the residues
    1/(2 kappa) at each root, kappa = sqrt(-g_tt' (g^rr)')/2."""
    sp = cf.sp
    r = pl.x1
    exact = (sp.Rational(75, 56) * sp.log((4 * r - 3) / (4 * r + 3)) - sp.Rational(81, 350) * sp.log((16 * r - 9) / (16 * r + 9))
             - sp.Rational(787, 700) * sp.log((1 - r) / (1 + r)) + r / (2 * (1 - r ** 2)))
    slope = sp.cancel(sp.together(sp.diff(exact, r)))
    assert sp.cancel(slope ** 2 + pl.g[1, 1] / pl.g[0, 0]) == 0, "dr*/dr is not sqrt(-g_rr/g_tt)"
    assert slope.subs(r, sp.Rational(9, 10)) > 0, "r_* does not grow outward outside r_+"
    G, F = -pl.g[0, 0], pl.gi[1, 1]
    for root, kappa, residue in ((sp.Rational(3, 4), sp.Rational(28, 75), sp.Rational(75, 56)),
                                 (sp.Rational(9, 16), sp.Rational(175, 81), -sp.Rational(81, 350))):
        assert sp.simplify(F.subs(r, root)) == 0 and sp.simplify(G.subs(r, root)) == 0, f"g^rr and g_tt at {root}"
        assert sp.simplify(sp.sqrt(sp.diff(G, r) * sp.diff(F, r)).subs(r, root) / 2 - kappa) == 0, f"kappa at {root}"
        assert sp.cancel((r - root) * slope).subs(r, root) == residue, f"the residue at {root}"
        assert abs(residue) == 1 / (2 * kappa), "a residue is not 1/2k"

    class Tower(cf.Tower):
        def __init__(self):
            self.roots = [sp.Rational(3, 4), sp.Rational(9, 16)]
            self.A = [sp.Rational(75, 56), -sp.Rational(81, 350)]
            self.kappa = [sp.Rational(28, 75), sp.Rational(175, 81)]
            self.kp = float(self.kappa[0])
            self.Af = [float(a) for a in self.A]
            self.rf = [float(x) for x in self.roots]

        def rstar(self, x):
            return rstar(x)
    return Tower()


def conformal_views(cf, ck, src):
    """Reissner and Nordstrom's tower, the exteriors ending at r_inf, where r_* -> infinity, and each region
    inside r_- on the timelike singularity r = 0, where r_*(0) = 0 puts it on the vertical line X = pi/2. The
    squashed chart's t and r cover the exterior I, the black hole II and the region III inside r_-, each checked
    against the published metric, and the asymptotic chart's T and rho the same three regions through
    t = T/sqrt(k_0) and r = r_inf sqrt(rho/(rho + rho_0)), checked against its own."""
    name = "Squashed Kaluza-Klein hole"
    HALF, PI = cf.HALF, cf.PI
    pl = cf.Plane(src, METRIC, "squashed", ("t", "r"), PLANE, SQUASHED)
    assert pl.g[0, 1] == 0
    T = make_tower(cf, pl)
    rp, rm = T.rf
    span = 15
    # Inside r_- the squashed chart's g_rr = k^2/f vanishes as r^4 toward r = 0, so its two null directions there
    # differ by less than the check resolves; its cell III is sampled from r = r_inf/20, the asymptotic chart's,
    # whose g_rhorho vanishes only as rho, from rho = 10^-3.
    for c, lo, hi, future in (("I", rp + 1e-3, RINF - 1e-3, (1, 0)), ("II", rm + 1e-3, rp - 1e-3, (0, -1)),
                              ("III", 0.05, rm - 1e-3, (-1, 0))):
        ck.chart(f"{name} squashed, cell {c}", pl, lambda t, r, c=c: T.pq(c, t, r), ck.uniform(-span, span),
                 ck.uniform(lo, hi), lambda t, r, future=future: future)
    pa = cf.Plane(src, METRIC, "asymptotic", ("T", "\\rho"), PLANE, ASYMPTOTIC)
    assert pa.g[0, 1] == 0
    for c, lo, hi, future in (("I", RHO_P + 1e-3, 40, (1, 0)), ("II", RHO_M + 1e-3, RHO_P - 1e-3, (0, -1)),
                              ("III", 1e-3, RHO_M - 1e-3, (-1, 0))):
        ck.chart(f"{name} asymptotic, cell {c}", pa,
                 lambda tt, rho, c=c: T.pq(c, np.asarray(tt, dtype=float) / SQRT_K0, r_of_rho(rho)),
                 ck.uniform(-span, span), ck.uniform(lo, hi), lambda tt, rho, future=future: future)
    p, q = T.pq("III", np.array([-6.0, 0, 6]), np.full(3, 1e-12))
    ck.limit(f"{name}: r -> 0 lands on the vertical line X = pi/2", q - p, [HALF] * 3, 1e-9)
    p, q = T.pq("I", np.array([0.0]), np.array([RINF - 1e-12]))
    ck.limit(f"{name}: r -> r_inf at t = 0 lands on i0, (X, T) = (pi, 0)", cf.point(p[0], q[0]), [PI, 0], 1e-3)
    ck.limit(f"{name}: r_* grows toward r_inf as 1/(4(r_inf - r))",
             (T.rstar(np.array([1 - 1e-7])) * 4e-7), [1.0], 1e-5)
    ck.diverges(f"{name}: the Kretschmann scalar diverges at r = 0", pl.kretschmann(0, 1e-2), pl.kretschmann(0, 1e-3))
    ck.finite(f"{name}: the Kretschmann scalar is finite at the outer horizon", pl.kretschmann(np.zeros(1), np.array([rp])))
    ck.limit(f"{name}: the Kretschmann scalar is finite at the inner horizon, 31161 r_inf^-4",
             pl.kretschmann(np.zeros(1), np.array([rm])) / 31161.4, [1.0], 1e-5)

    D = cf.TowerDrawing(T, True, 0.0)
    D.r_range = lambda cell: {"out": (rp, RINF), "mid": (rm, rp), "in": (0.0, rm)}[cf.CELL_RANGE[cell]]
    box = [-PI - 0.45, PI + 0.45, -PI - 0.1, 3 * PI + 0.1]
    times = [c / T.kp for c in (-1.6, -0.6, 0, 0.6, 1.6)]
    rI = cf.nice_all(cf.even_radii(T, "I", 4, rp, RINF), [rp, RINF])
    rII = cf.nice_all(cf.even_radii(T, "II", 4, rm, rp), [rm, rp])
    rIII = cf.nice_all(cf.even_radii(T, "III", 3, 0, rm, xmax=HALF), [0, rm])
    grids = {"I": (rI, times), "II": (rII, times), "IV": (rII, times), "III": (rIII, times)}
    outside = cf.slices.moments(METRIC, "outside")[0]
    line = cf.through_bifurcation(T, ("I'", "I"), *outside.reach("squashed", "r")[::-1])
    views = []
    for vid, label, system, settings in (("squashed", "Squashed Spheres", "squashed", UNIT_SETTINGS),
                                         ("asymptotic", "Asymptotic Radius", "asymptotic", ASYMPTOTIC_SETTINGS)):
        v = cf.View(vid, label, box, system)
        D.draw(v, grids, cover=[("I", False), ("II", False), ("III", False)])
        if vid == "squashed":
            D.labels(v)
        else:
            # The asymptotic chart's own names for the horizons and the singularity, rho_pm and rho = 0.
            D.labels(v, inner="$\\rho < \\rho_-$")
            names = {"$r_+$": "$\\rho_+$", "$r_-$": "$\\rho_-$", "$r = 0$": "$\\rho = 0$"}
            for item in v.labels:
                item["text"] = names.get(item["text"], item["text"])
        v.set(fade={"top": 0.9, "bottom": 0.9})
        if vid == "squashed":
            v.legend("cover", "the regions $t$ and $r$ cover")
            v.legend("r", "$r$ constant")
            v.legend("t", "$t$ constant")
        else:
            v.legend("cover", "the regions $T$ and $\\rho$ cover")
            v.legend("r", "$\\rho$ constant")
            v.legend("t", "$T$ constant")
        x = "r" if vid == "squashed" else "\\rho"
        v.legend("horizon", f"the horizons ${x}_+$ and ${x}_-$")
        v.legend("singular", f"${x} = 0$, a timelike singularity")
        v.legend("scri", "null infinity $\\mathscr{I}^\\pm$")
        v.slice(outside, [line])
        v.set(settings=settings)
        views.append(v)
    return views


# ---------------------------------------------------------------- the curvature figure

K_SCALE = {"kind": "log", "from": 1e-4, "to": 1e8}
R_SCALE = {"kind": "symlog", "from": -1e3, "to": 0, "linear": 1e-6}


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: [curvature(cv, ck, src)]


def curvature(cv, ck, src):
    """Both published scalars of the squashed chart against r at r_+ = 3/4, r_- = 9/16 and r_inf = 1. K is
    positive everywhere, grows as r^-12 toward the singularity r = 0 and falls to zero as (r_inf - r)^6 toward
    spatial infinity; R = F^2/3 = -2 r_+^2 r_-^2/(r^6 k^2) is negative everywhere and falls to zero as
    (r_inf - r)^4. The asymptotic chart publishes the same scalars at the same event."""
    where = f"{METRIC} hole"
    params = {"r_+": RP, "r_-": RM, "r_infty": RINF}
    names, values = list(params), list(params.values())
    x_axis = cv.axis(f"$r/{UNIT}$", 0, 1)
    panels = [{"id": f, "name": f"${f}\\,r_\\infty^{n}$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}
              for f, n, scale in (("K", 4, K_SCALE), ("R", 2, R_SCALE))]
    cv.shape_checks(ck, where, [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    K = cv.nr_published(src, METRIC, "squashed", "kretschmann", ["r"], names)
    R = cv.nr_published(src, METRIC, "squashed", "ricci_scalar", ["r"], names)
    grr = cv.nr_published(src, METRIC, "squashed", "inverse_metric_components", ["r"], names, ("r", "r"))
    KA = cv.nr_published(src, METRIC, "asymptotic", "kretschmann", ["rho"], ["rho_0", "rho_+", "rho_-"])
    RA = cv.nr_published(src, METRIC, "asymptotic", "ricci_scalar", ["rho"], ["rho_0", "rho_+", "rho_-"])
    rs = np.linspace(0.05, 0.99, 95)
    ck(f"{where} the asymptotic chart publishes the squashed chart's K and R at the same event",
       np.allclose(KA(rho_of_r(rs), RHO0, RHO_P, RHO_M), K(rs, *values), rtol=1e-9, atol=0)
       and np.allclose(RA(rho_of_r(rs), RHO0, RHO_P, RHO_M), R(rs, *values), rtol=1e-9, atol=0))
    marks = [{"class": "horizon", "x": x} for x in cv.zeros(ck, f"{where} horizons", grr, 1e-3, 1 - 1e-3, values)]
    ck(f"{where} its two horizons, r_- = 9/16 and r_+ = 3/4 of r_inf",
       len(marks) == 2 and all(abs(m["x"] - x) < 1e-9 for m, x in zip(marks, (RM, RP))), f"{marks}")
    fine = np.linspace(1e-3, 1 - 1e-3, 40000)
    ck(f"{where} K is positive and R negative at every r drawn",
       bool(np.all(K(fine, *values) > 0) and np.all(R(fine, *values) < 0)))
    k_out, k_in = float(K.exact([RP, *values])), float(K.exact([RM, *values]))
    ck(f"{where} K is 51.8 on the outer horizon and 3.12e4 on the inner one",
       abs(k_out / 51.82 - 1) < 2e-4 and abs(k_in / 31161 - 1) < 2e-4, f"{k_out} {k_in}")
    ck(f"{where} R is -512/625 on the outer horizon", abs(float(R.exact([RP, *values])) + 512 / 625) < 1e-12)
    ck(f"{where} R is -2 r_+^2 r_-^2/(r^6 k^2) at every r drawn",
       np.allclose(R(fine, *values), -2 * RP ** 2 * RM ** 2 / (fine ** 6 * k_of(fine) ** 2), rtol=1e-9, atol=0))
    near = [float(K.exact([x, *values])) * x ** 12 for x in (1e-3, 1e-4)]
    ck(f"{where} K grows as r^-12 toward r = 0", abs(near[0] / near[1] - 1) < 1e-2, f"{near}")
    tail = [float(K.exact([1 - d, *values])) / d ** 6 for d in (1e-3, 1e-4)]
    ck(f"{where} K falls to zero as (r_inf - r)^6", abs(tail[0] / tail[1] - 1) < 1e-2, f"{tail}")
    curves = (cv.line_curves(ck, where, "K", "K", K, "r", x_axis, K_SCALE, height["K"], params)
              + cv.line_curves(ck, where, "R", "R", R, "r", x_axis, R_SCALE, height["R"], params))
    up, down = cv.beyond(K, x_axis, K_SCALE, values)
    ck(f"{where} K leaves its panel above toward r = 0 and below toward r_inf",
       len(up) == 1 and up[0][0] <= 1e-3 and len(down) == 1 and down[0][1] >= 1 - 1e-3, f"{up} {down}")
    up, down = cv.beyond(R, x_axis, R_SCALE, values)
    ck(f"{where} R leaves its panel only below, toward r = 0, where it is infinite",
       all(a == b == 0.0 for a, b in up) and len(down) == 1 and down[0][0] <= 1e-3, f"{up} {down}")
    return {
        "id": "hole", "label": "$r_+ = 3r_\\infty/4$, $r_- = 9r_\\infty/16$", "kind": "line", "x": x_axis,
        "panels": panels, "curves": curves, "marks": marks,
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "horizon", "horizon"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the hole ($r_+ = 3r_\\infty/4$, "
                    "$r_- = 9r_\\infty/16$) against $r$, with $K = 51.8/r_\\infty^4$ and $R = -512/(625r_\\infty^2)$ on "
                    "the outer horizon, $K$ growing as $r^{-12}$ toward $r = 0$ and tending to zero as $r \\to r_\\infty$."],
        "ricci_sentences": [],
        "settings": UNIT_SETTINGS, "clip": "Log; signed log, linear within $10^{-6}$.",
        "per_scalar": cv.scalar_clips("Log.", "Signed log, linear within $10^{-6}$."),
    }
