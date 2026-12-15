"""The drawings of the black holes whose horizon is an Einstein space, in units of r_h, r_h = 1.

On the plane of t and r at fixed angles every chart's metric is -f c^2 dt^2 + dr^2/f with
f = 1 - (r_h/r)^(D-3), Tangherlini's of the same D, and Gamma^a_tt, Gamma^a_tr and Gamma^a_rr vanish
for every angle a, so its radial null curves are null geodesics, ct -+ r_* constant with dr_*/dr = 1/f and r_*(0) = 0:

    D = 6:  r_* = r + ln|r - 1|/3 - ln(r^2 + r + 1)/6 - (arctan((2r + 1)/sqrt 3) - pi/6)/sqrt 3,
    D = 7:  r_* = r + ln|(r - 1)/(r + 1)|/4 - arctan(r)/2,

with surface gravities 3/2 and 2. Each conformal diagram is Kruskal and Szekeres's square of its plane,
the singularity r = 0 on T = +-pi/2 since r_*(0) = 0. The slice t = 0 on the circle of phi at
theta = pi/2 (with chi = pi/2 in seven_product) has g_rr = 1/f and circles of radius a r, with a^2 = 1/3,
1/2 and 1/6, so dz/dr = sqrt(1/f - a^2): vertical at the throat r = r_h, and far out sqrt(1 - a^2), a cone
of slope dz/drho = sqrt(1 - a^2)/a against the radius rho = a r of its circles, sqrt 2, 1 and sqrt 5, the
slice of the cone over the base. The curvature figures read the stored Kretschmann
scalars, each beside Tangherlini's of six dimensions or beside the other base of seven.
"""
import math

import numpy as np

METRIC = "einstein_base_black_holes"
CHARTS = ("six", "seven_product", "seven_t11")
D_OF = {"six": 6, "seven_product": 7, "seven_t11": 7}
PARAMS = {"r_h": 1}
SETTINGS = "$r_h = 1$, the unit of every length."
FIXED = {"six": {"theta": "pi/2", "phi": "0", "alpha": "pi/2", "beta": "0"},
         "seven_product": {"chi": "pi/2", "theta": "pi/2", "phi": "0", "alpha": "pi/2", "beta": "0"},
         "seven_t11": {"theta": "pi/2", "phi": "0", "alpha": "pi/2", "beta": "0", "psi": "0"}}
HELD_TEX = {"six": "$\\theta = \\alpha = \\pi/2$, $\\phi = \\beta = 0$",
            "seven_product": "$\\chi = \\theta = \\alpha = \\pi/2$, $\\phi = \\beta = 0$",
            "seven_t11": "$\\theta = \\alpha = \\pi/2$, $\\phi = \\beta = \\psi = 0$"}
SLICE_TEX = {"six": "$\\theta = \\alpha = \\pi/2$, $\\beta = 0$",
             "seven_product": "$\\chi = \\theta = \\alpha = \\pi/2$, $\\beta = 0$",
             "seven_t11": "$\\theta = \\alpha = \\pi/2$, $\\beta = \\psi = 0$"}
WHAT = {"six": "the hole on two 2-spheres", "seven_product": "the hole on a 3-sphere and a 2-sphere",
        "seven_t11": "the hole on $T^{1,1}$"}
LABEL = {"six": "Two 2-Spheres", "seven_product": "3-Sphere and 2-Sphere", "seven_t11": "$T^{1,1}$"}
# The squared radius of the circle of phi at theta = pi/2 over r^2, and its TeX.
FOLD = {"six": 1 / 3, "seven_product": 1 / 2, "seven_t11": 1 / 6}
FOLD_TEX = {"six": "r/\\sqrt{3}", "seven_product": "r/\\sqrt{2}", "seven_t11": "r/\\sqrt{6}"}
# The slope dz/drho of the cone the slice nears far out, against the radius rho = a r of its circles.
SLOPE_TEX = {"six": "\\sqrt{2}", "seven_product": "1", "seven_t11": "\\sqrt{5}"}
SLOPE = {"six": math.sqrt(2), "seven_product": 1.0, "seven_t11": math.sqrt(5)}
TOP = {"six": 4.0, "seven_product": 4.0, "seven_t11": 3.0}


def rstar(r, D):
    """The tortoise coordinate at r_h = 1, zero at r = 0."""
    r = np.asarray(r, dtype=float)
    with np.errstate(divide="ignore"):
        if D == 6:
            return (r + np.log(np.abs(r - 1)) / 3 - np.log(r * r + r + 1) / 6
                    - (np.arctan((2 * r + 1) / np.sqrt(3)) - math.pi / 6) / np.sqrt(3))
        return r + np.log(np.abs((r - 1) / (r + 1))) / 4 - np.arctan(r) / 2


def height(r, system):
    """z(r) = int_1^r sqrt(x^n/(x^n - 1) - a^2) dx of the slice t = 0, by quadrature; the integrand
    falls as 1/sqrt(x - 1) at the throat, which the substitution x = 1 + s^2 takes out."""
    from scipy.integrate import quad
    n, a2 = D_OF[system] - 3, FOLD[system]

    def integrand(s):
        # 2 s sqrt(x^n/(x^n - 1) - a^2) with x^n - 1 = s^2 (1 + x + ... + x^(n-1)), written without the
        # cancelling s, so that it is finite and smooth at the throat s = 0.
        x = 1 + s * s
        return 2 * math.sqrt(x ** n / sum(x ** k for k in range(n)) - a2 * s * s)
    out = []
    for x in np.atleast_1d(np.asarray(r, dtype=float)):
        out.append(quad(integrand, 0, math.sqrt(max(x - 1, 0.0)), epsabs=1e-12, epsrel=1e-12, limit=200)[0])
    return np.array(out)


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    for system in CHARTS:
        key = (METRIC, system, "radial")
        nr.DIAGRAMS.append(nr.Diagram(
            METRIC, system, "radial", "$t$ and $r$", ("t", "r"), (0, 6, -3, 3), "$r/r_h$", "$ct/r_h$",
            dict(PARAMS), dict(FIXED[system]), orient="ingoing"))
        D = D_OF[system]
        n = D - 3
        nr.CAPTIONS[key] = [
            "The plane of $t$ and $r$ (" + HELD_TEX[system] + ") of " + WHAT[system] + ", with "
            f"Tangherlini's $g_{{tt}} = -(1 - r_h^{n}/r^{n})$; the cones narrow toward the vertical at the horizon "
            "$r = r_h$."]
        nr.CLOSED_FORMS[key] = (lambda t, r, D=D: t + rstar(r, D), lambda t, r, D=D: t - rstar(r, D),
                                lambda t, r: np.abs(r - 1) > 0.05)


def register_slices(sl):
    for system in CHARTS:
        sl.FLAT[(METRIC, system, "radial")] = (
            lambda system=system: sl.one(METRIC, lambda m: sl.along(0.0, *m.reach(system, "r")), view_id=system))
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- embedding diagrams

def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    for system in CHARTS:
        em.CAPTIONS[(METRIC, system)] = [
            "The plane of $r$ and $\\phi$ (" + SLICE_TEX[system] + ") at $t = 0$, circles of radius "
            f"${FOLD_TEX[system]}$, through the throat $r = r_h$ into a second exterior; far out a cone of slope "
            f"${SLOPE_TEX[system]}$, the cone over the base."]


def embedding_views(ck, src, em):
    """The slice t = 0 on the circle of phi of each chart, the exterior and the other exterior joined at
    the throat r = r_h, each checked to be an isometry, to have circles of radius a r and the height of
    the quadrature in `height`, and far out to climb at dz/dr = sqrt(1 - a^2), the slope dz/drho = sqrt(1 - a^2)/a
    of the cone over the base against the radius rho = a r of its circles."""
    views = []
    for system in CHARTS:
        fixed = {k: v for k, v in FIXED[system].items() if k != "phi"}
        sl = em.Slice(src, METRIC, system, "r", "\\phi", {"t": 0, **fixed}, dict(PARAMS))
        rh = sl.horizons()[0]
        name = f"{METRIC} {system}"
        ck.add(f"{name}: the horizon is r_h", abs(rh - 1), 1e-12)
        top = TOP[system]
        radii = [r for r in (1.5, 2.0, 2.5, 3.0, 3.5) if r < top]
        size = 2 * top
        end = "the surface runs on to $r \\to \\infty$"
        top_label = f"$r = {top:g}\\,r_h$"
        near = em.Piece("exterior", "sheet", sl, rh, top, 0.0, 1,
                        (("throat", "the throat $r = r_h$, the bifurcation surface, where the other exterior begins"),
                         ("edge", end)),
                        [(rh, "horizon", "$r = r_h$")] + [(r, "r", None) for r in radii] + [(top, "r", top_label)],
                        size)
        far = em.Piece("other_exterior", "sheet2", sl, rh, top, 0.0, -1,
                       (("throat", "the throat $r = r_h$"), ("edge", end)),
                       [(r, "r2", None) for r in radii] + [(top, "r2", None)], size)
        a = math.sqrt(FOLD[system])
        for p in (near, far):
            ck.isometry(f"{name}, {p.id}", p)
            ck.radius(f"{name}, {p.id}, circles of radius a r", p, lambda r, a=a: a * r, size)
            ck.form(f"{name}, {p.id}, the height by quadrature", p,
                    lambda r, s=p.sense, system=system: s * height(r, system), size)
        ck.join(f"{name}, the two sheets at the throat", near, rh, far, rh)
        # Far out dz/dr tends to sqrt(1 - a^2), the cone over the base.
        r1, r2 = top - 0.2, top
        slope = (height(r2, system)[0] - height(r1, system)[0]) / (r2 - r1)
        ck.add(f"{name}: far out dz/dr nears sqrt(1 - a^2)", abs(slope - math.sqrt(1 - a * a)), 0.06)
        ck.add(f"{name}: the cone's slope sqrt(1 - a^2)/a is the caption's", abs(math.sqrt(1 - a * a) / a - SLOPE[system]),
               1e-12)
        surface = em.Surface([near, far])
        fig = em.figure_of([surface], {"sheet": "cover"}, size)
        em.ring_label(fig, [0, 0, 0], *near.at(rh), "$r = r_h$", dx=14)
        em.ring_label(fig, [0, 0, 0], *near.at(top), f"${top:g}\\,r_h$")
        fig.legend("fill", "cover", "the exterior $r > r_h$")
        fig.legend("line", "r", "$r$ constant, every $0.5\\,r_h$")
        fig.legend("line", "r2", "the same, other exterior")
        fig.legend("line", "horizon", "the throat $r = r_h$")
        fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
        views.append(em.view(system, LABEL[system], "$r_h$", [surface], fig.done(), system=system,
                             settings=SETTINGS))
    return views


# ---------------------------------------------------------------- conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    base = {"six": "two 2-spheres of radius $r/\\sqrt{3}$",
            "seven_product": "a 3-sphere of radius $r/\\sqrt{2}$ times a 2-sphere of radius $r/2$",
            "seven_t11": "a copy of $T^{1,1}$ scaled by $r$"}
    for system in CHARTS:
        dims = "six" if D_OF[system] == 6 else "seven"
        cf.CAPTIONS[(METRIC, system)] = [
            f"{WHAT[system][0].upper() + WHAT[system][1:]} in $t$ and $r$, maximally extended, each point {base[system]}, "
            f"with the regions of Tangherlini's hole of {dims} dimensions."]


def conformal_views(ck, src, cf):
    """Kruskal and Szekeres's square of each chart's plane of t and r, by p = arctan U, q = arctan V with
    U = -exp(-k u), V = exp(k v), u, v = ct -+ r_*, the tower of `rstar`, k = (D - 3)/2r_h; each map is
    checked against the published metric in all four regions, the surface gravities against 3/2 and 2,
    r = 0 against T = pi/2 and the Kretschmann scalar against diverging there and finite on the horizon."""
    import sympy as sp

    class Seven(cf.Tower):
        """The tower of f = 1 - 1/r^4, roots +-1 and +-i: r_* = r + ln|(r - 1)/(r + 1)|/4 - arctan(r)/2,
        r_*(0) = 0, and k = f'(1)/2 = 2, both checked in sympy."""

        def __init__(self, f, r):
            self.f_sym = sp.simplify(f)
            assert sp.simplify(self.f_sym - (1 - 1 / r ** 4)) == 0, "f is not 1 - 1/r^4"
            x = sp.Symbol("x", positive=True)
            star = x + 1 + sp.log(x / (x + 2)) / 4 - sp.atan(x + 1) / 2
            assert sp.simplify(sp.diff(star, x) - 1 / self.f_sym.subs(r, x + 1)) == 0, "dr*/dr is not 1/f"
            self.kp = float(sp.diff(self.f_sym, r).subs(r, 1) / 2)
            assert self.kp == 2.0

        def rstar(self, r):
            return rstar(r, 7)

    PI, HALF, Q4 = cf.PI, cf.HALF, cf.Q4
    box = [-PI - 0.25, PI + 0.25, -HALF - 0.25, HALF + 0.25]
    hexagon = [[PI, 0], [HALF, HALF], [-HALF, HALF], [-PI, 0], [-HALF, -HALF], [HALF, -HALF]]
    exterior = [[0, 0], [HALF, -HALF], [PI, 0], [HALF, HALF]]
    R_OUT, TS = (1.05, 1.25, 1.5, 2, 3), (-4, -2, -1, 0, 1, 2, 4)
    t = cf.spread(-np.inf, np.inf, 500, 9)
    views = []
    for system in CHARTS:
        name = f"{METRIC} {system}"
        plane = cf.Plane(src, METRIC, system, ("t", "r"), dict(FIXED[system]), dict(PARAMS))
        assert plane.g[0, 1] == 0 and sp.simplify(plane.g[0, 0] * plane.g[1, 1] + 1) == 0
        T = cf.TangherliniSix(-plane.g[0, 0], plane.x1) if D_OF[system] == 6 else Seven(-plane.g[0, 0], plane.x1)
        ck.limit(f"{name}: the surface gravity is (D - 3)/2r_h", [T.kp], [(D_OF[system] - 3) / 2], 1e-12)
        for cell, region, lo, hi, future in (("I", "exterior", 1.001, 8, (1, 0)), ("II", "black hole", 0.01, 0.999, (0, -1)),
                                             ("IV", "white hole", 0.01, 0.999, (0, 1)),
                                             ("I'", "other exterior", 1.001, 8, (-1, 0))):
            ck.chart(f"{name}, {region}", plane, lambda t, r, T=T, cell=cell: T.pq(cell, t, r),
                     ck.uniform(-6, 6), ck.uniform(lo, hi), lambda t, r, future=future: future)
        p, q = T.pq("II", np.array([-5.0, 0, 5]), np.full(3, 1e-9))
        ck.limit(f"{name}: r -> 0 in the black hole lands on T = pi/2", p + q, [HALF] * 3)
        p, q = T.pq("I", np.array([0.0]), np.array([1e8]))
        ck.limit(f"{name}: r -> infinity at t = 0 lands on i0, (X, T) = (pi, 0)", cf.point(p[0], q[0]), [PI, 0], 1e-3)
        p, q = T.pq("I", np.array([1.5 / T.kp]), np.array([1 + 1e-12]))
        ck.limit(f"{name}: r -> r_h at fixed t lands on the bifurcation surface", cf.point(p[0], q[0]), [0, 0], 1e-4)
        K = plane.kretschmann
        ck.diverges(f"{name}: the Kretschmann scalar diverges at r = 0", K(0, 1e-2), K(0, 1e-3))
        ck.finite(f"{name}: the Kretschmann scalar is finite at r = r_h", K(np.zeros(3), np.array([0.999, 1, 1.001])))

        m = cf.slices.moments(METRIC, system)[0]
        lo, hi = m.reach(system, "r")
        ends = np.linspace(lo, hi, 2)
        left, right = T.pq("I'", 0 * ends, ends[::-1]), T.pq("I", 0 * ends, ends)
        mark = (m, [(np.concatenate([left[0], right[0]]), np.concatenate([left[1], right[1]]))])

        v = cf.View(system, LABEL[system], box, system)
        v.fill("region", hexagon)
        v.fill("cover", exterior)
        for r in R_OUT:
            v.curve("r", *T.pq("I", t, np.full_like(t, r)))
        out = cf.spread(1, np.inf, 500, 14)
        for tt in TS:
            v.curve("t", *T.pq("I", np.full_like(out, tt), out))
        v.line("scri", [[[PI, 0], [HALF, HALF]], [[PI, 0], [HALF, -HALF]],
                        [[-PI, 0], [-HALF, HALF]], [[-PI, 0], [-HALF, -HALF]]])
        v.line("horizon", [[[-HALF, -HALF], [HALF, HALF]], [[HALF, -HALF], [-HALF, HALF]]])
        v.line("singular", [[[-HALF, HALF], [HALF, HALF]], [[-HALF, -HALF], [HALF, -HALF]]], zig=True)
        for at in ((PI, 0), (-PI, 0), (HALF, HALF), (HALF, -HALF), (-HALF, HALF), (-HALF, -HALF)):
            v.layers.append({"kind": "point", "class": "infinity", "at": cf.rounded(at)})
        v.label_xt([PI, 0], "$i^0$", "l", dx=6)
        v.label_xt([-PI, 0], "$i^0$", "r", dx=-6)
        for sx in (1, -1):
            v.label_xt([sx * HALF, HALF], "$i^+$", "b", dy=-6)
            v.label_xt([sx * HALF, -HALF], "$i^-$", "t", dy=6)
            v.label_xt([sx * 3 * Q4, Q4], "$\\mathscr{I}^+$", "bl" if sx > 0 else "br", dx=4 * sx, dy=-4)
            v.label_xt([sx * 3 * Q4, -Q4], "$\\mathscr{I}^-$", "tl" if sx > 0 else "tr", dx=4 * sx, dy=4)
        v.label_xt([0, HALF], "$r = 0$", "b", dy=-8)
        v.label_xt([0, -HALF], "$r = 0$", "t", dy=8)
        v.label_xt([-Q4, Q4], "$r = r_h$", "tr", "small", dx=-6, dy=2)
        v.label_xt([HALF, -0.95], "exterior", cls="region")
        v.label_xt([-HALF, 0], "exterior", cls="region")
        v.label_xt([0, 1.15], "black hole", cls="region")
        v.label_xt([0, -1.15], "white hole", cls="region")
        v.legend("horizon", "the horizon $r = r_h$")
        v.legend("singular", "$r = 0$, where the Kretschmann scalar diverges")
        v.legend("scri", "null infinity $\\mathscr{I}^\\pm$")
        # r = 2r_h lies beside i0 once the surface gravity is 3/2r_h or more, so nearer radii are named.
        named = ((1.25, "$1.25\\,r_h$"), (1.5, "$1.5\\,r_h$")) if D_OF[system] == 6 else \
            ((1.05, "$1.05\\,r_h$"), (1.25, "$1.25\\,r_h$"))
        for r, text in named:
            cf.label_on(v, T.pq("I", 0.0, r), text)
        v.legend("cover", "the region that $t$ and $r > r_h$ cover")
        v.legend("r", "$r$ constant")
        v.legend("t", "$ct$ constant, in units of $r_h$")
        v.slice(*mark)
        views.append(v)
    return views


# ---------------------------------------------------------------- curvature figures

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    """The stored Kretschmann scalars against r, never recomputed: the hole on two 2-spheres beside
    Tangherlini's of six dimensions with the same horizon, read from tangherlini.json, and the two holes of
    seven dimensions together. Each pair is checked to differ by the Weyl tensors' |C~|^2/r^4 at points, and
    every stored Ricci scalar to vanish."""
    figures = []
    lo, hi = 0.5, 5.0
    x_axis = cv.axis("$r/r_h$", lo, hi)
    K = {s: cv.Published(src, METRIC, s, "kretschmann", ["r"], ["r_h"]) for s in CHARTS}
    for s in CHARTS:
        Ric = cv.Published(src, METRIC, s, "ricci_scalar", ["r"], ["r_h"])
        ck(f"{METRIC} {s}: the Ricci scalar vanishes", Ric.expr == 0)
    K_t = cv.Published(src, "tangherlini", "spherical_six", "kretschmann", ["r"], ["r_h"])
    for r in (0.7, 1.0, 2.0, 4.0):
        ck(f"{METRIC} six less Tangherlini's of six dimensions is 48/r^4 at r = {r}",
           abs((float(K["six"].exact([r, 1.0])) - float(K_t.exact([r, 1.0]))) * r ** 4 / 48 - 1) < 1e-10)
        ck(f"{METRIC} T11 less the product of spheres is 24/r^4 at r = {r}",
           abs((float(K["seven_t11"].exact([r, 1.0])) - float(K["seven_product"].exact([r, 1.0]))) * r ** 4 / 24 - 1)
           < 1e-10)
    for s, value in (("six", 288), ("seven_product", 672), ("seven_t11", 696)):
        ck(f"{METRIC} {s}: K = {value}/r_h^4 on the horizon", abs(float(K[s].exact([1.0, 1.0])) - value) < 1e-20)

    def figure(fid, label, first, second, scale, legend, caption):
        panel = {"id": "K", "name": "$K\\,r_h^4$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}
        cv.shape_checks(ck, f"{METRIC} {fid}", [panel["aspect"]])
        for which, Kx in (("first", first), ("second", second)):
            values = Kx(np.linspace(lo, hi, cv.SAMPLES), 1.0)
            ck(f"{METRIC} {fid} the {which} curve lies within its scale",
               bool(np.all(values > scale["from"]) and np.all(values < scale["to"])))
        curves = (cv.line_curves(ck, f"{METRIC} {fid}", "K", "K", first, "r", x_axis, scale, cv.PLOT_W / 2, PARAMS)
                  + cv.line_curves(ck, f"{METRIC} {fid} reference", "K", "reference", second, "r", x_axis, scale,
                                   cv.PLOT_W / 2, PARAMS))
        figures.append({
            "id": fid, "label": label, "kind": "line", "x": x_axis, "panels": [panel], "curves": curves,
            "marks": [{"class": "front", "x": 1.0}],
            "legend": [["line", "K", legend[0]], ["line", "reference", legend[1]],
                       ["line", "front", "the horizon $r = r_h$"]],
            "caption": [caption], "settings": SETTINGS, "clip": "Logarithmic, none clipped."})

    figure("six", "Six dimensions", K["six"], K_t, {"kind": "log", "from": 1e-5, "to": 1e6},
           ("$K = 240r_h^6/r^{10} + 48/r^4$, two 2-spheres", "$K = 240r_h^6/r^{10}$, Tangherlini's"),
           "The Kretschmann scalar $K$ against $r$ of the hole on two 2-spheres and of Tangherlini's hole with the "
           "same horizon. The two differ by $48/r^4$, from the Weyl tensor of the base. The Ricci scalar is zero.")
    figure("seven", "Seven dimensions", K["seven_t11"], K["seven_product"], {"kind": "log", "from": 1e-2, "to": 1e7},
           ("$K = 600r_h^8/r^{12} + 96/r^4$, $T^{1,1}$", "$K = 600r_h^8/r^{12} + 72/r^4$, 3-sphere and 2-sphere"),
           "The Kretschmann scalar $K$ against $r$ of the holes on $T^{1,1}$ and on a 3-sphere and a 2-sphere, which "
           "share Tangherlini's $600r_h^8/r^{12}$ and differ far out by the Weyl tensors of their bases. The Ricci "
           "scalar is zero.")
    return figures
