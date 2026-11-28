"""The drawings of the throats of Klebanov and Strassler and of Klebanov and Tseytlin.

The smooth throat is drawn at ell = 1 and g_s M alpha' = ell^2, where h = 2^{2/3} I(tau) with I Klebanov and
Strassler's integral, and the singular one at L = r_s = 1. On a plane of t and the radius each metric is
h^{-1/2}(-c^2dt^2 + dzeta^2), with zeta the integral of h^{1/2} ell/(sqrt 6 kappa) dtau from the tip, which
tends to 3.00272 g_s M alpha'/ell at the boundary, and of sqrt(w) e^{-w} (L^2/r_s) dw from the singularity,
w = ln(r/r_s), which tends to (sqrt(pi)/2) L^2/r_s: both planes are conformal to a strip as they stand, the left
edge of one the regular tip and of the other a timelike singularity.

The embedding diagrams draw, at t = 0, the great circle of the 3-sphere that psi runs round, of radius
h^{1/4} ell 2/(sqrt 6 kappa), along which the surface runs on through the tip to the antipodal point of the 2-sphere;
a great circle of the 2-sphere that shrinks, theta = alpha = pi/2, psi = pi, beta = -phi, of radius
h^{1/4} ell kappa^{1/2} sinh(tau/2); and the circle of psi of the singular throat, of radius (2/3) L w^{1/4}, which
grows more slowly than the distance along it where w > 1/6. klebanov_strassler.md beside this file records each
choice.
"""
import functools
import math

import numpy as np

METRIC = "klebanov_strassler"
SMOOTH, KT, KU = "deformed", "klebanov_tseytlin", "klebanov_tseytlin_u"
BRANE = {"x": "0", "y": "0", "z": "0"}
POINT = {"theta": "pi/2", "phi": "0", "alpha": "pi/2", "beta": "0", "psi": "0"}
FIXED = {**BRANE, **POINT}
SCALE = 2 ** (2 / 3)                        # h/I at g_s M alpha' = ell^2
UNIT = {"ell": 1}
SINGULAR = {"L": 1, "r_s": 1}
SETTINGS = "$\\ell = 1$, $g_sM\\alpha' = \\ell^2$."
KT_SETTINGS = "$L = r_s = 1$."
NODES = 4801                                # the table of I and zeta runs to tau = 120 in steps of 1/40
REACH = 120.0


# ---------------------------------------------------------------- the warp factor

def _ratio_a(x):
    """(x coth x - 1)/x^2, even in x, its series by the Bernoulli numbers near 0."""
    x = np.abs(np.asarray(x, dtype=float))
    series = (1 / 3, -1 / 45, 2 / 945, -1 / 4725, 2 / 93555, -1382 / 638512875, 4 / 18243225, -3617 / 162820783125)
    small = sum(c * x ** (2 * n) for n, c in enumerate(series))
    with np.errstate(all="ignore"):
        large = (x / np.tanh(x) - 1) / x ** 2
    return np.where(x < 0.25, small, large)


def _ratio_b(x):
    """(sinh 2x - 2x)/(4x^3/3), even in x."""
    x = np.abs(np.asarray(x, dtype=float))
    small = sum(6 * (2 * x) ** (2 * n) / math.factorial(2 * n + 3) for n in range(9))
    with np.errstate(all="ignore"):
        large = (np.sinh(2 * x) - 2 * x) / (4 * x ** 3 / 3)
    return np.where(x < 0.5, small, large)


def _sinhc(x):
    """sinh(x)/x, even in x."""
    x = np.abs(np.asarray(x, dtype=float))
    with np.errstate(all="ignore"):
        return np.where(x < 1e-4, 1 + x ** 2 / 6, np.sinh(x) / np.where(x == 0, 1, x))


def kappa_of(tau):
    """Klebanov and Strassler's K(tau)."""
    return np.cbrt(2 * _ratio_b(tau) / 3) / _sinhc(tau)


def kappa_slope(tau):
    """dK/dtau, by the series of its logarithm near the tip, where 1/tau cancels."""
    x = np.asarray(tau, dtype=float)
    small = sum(24 * n * (2 * x) ** (2 * n - 1) / math.factorial(2 * n + 3) for n in range(1, 9)) / _ratio_b(x)
    with np.errstate(all="ignore"):
        large = (2 * np.cosh(2 * x) - 2) / (np.sinh(2 * x) - 2 * x) - 3 / x
    return kappa_of(x) * (np.where(np.abs(x) < 0.5, small, large) / 3 - x * _ratio_a(x))


def drop_of(tau):
    """(x coth x - 1)(sinh 2x - 2x)^{1/3}/sinh^2 x, the integrand of I, odd in x."""
    tau = np.asarray(tau, dtype=float)
    return tau * np.cbrt(4 * _ratio_b(tau) / 3) * _ratio_a(tau) / _sinhc(tau) ** 2


_GAUSS = np.polynomial.legendre.leggauss(12)


def _cells(f, a, b):
    """The integral of f over each interval [a, b]."""
    x, w = _GAUSS
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    mid, half = (a + b) / 2, (b - a) / 2
    return half * sum(wi * f(mid + half * xi) for xi, wi in zip(x, w))


@functools.lru_cache(maxsize=None)
def _integral_table():
    nodes = np.linspace(0.0, REACH, NODES)
    cells = _cells(drop_of, nodes[:-1], nodes[1:])
    # Beyond the table the integrand is 2^{2/3} 2 (x - 1) e^{-4x/3} to every digit of a double.
    end = 4 * 2 ** (-1 / 3) * (0.75 * (REACH - 1) + 9 / 16) * math.exp(-4 * REACH / 3)
    return nodes, end + np.concatenate([np.cumsum(cells[::-1])[::-1], [0.0]])


def integral_of(tau):
    """I(tau), even in tau."""
    nodes, table = _integral_table()
    tau = np.abs(np.asarray(tau, dtype=float))
    k = np.clip((tau / (REACH / (NODES - 1))).astype(int), 0, NODES - 2)
    inside = table[k + 1] + _cells(drop_of, tau, nodes[k + 1])
    return np.where(tau > REACH, np.nan, inside)


def warp_of(tau):
    """The warp factor h at g_s M alpha' = ell^2."""
    return SCALE * integral_of(tau)


def _slowness(tau):
    """d zeta/d tau."""
    return np.sqrt(warp_of(tau)) / (math.sqrt(6) * kappa_of(tau))


@functools.lru_cache(maxsize=None)
def _optical_table():
    nodes = np.linspace(0.0, REACH, NODES)
    cells = _cells(_slowness, nodes[:-1], nodes[1:])
    out = np.concatenate([[0.0], np.cumsum(cells)])
    return nodes, out


def crossing():
    """zeta at the boundary, 3.00272 ell: the table's end and the tail beyond it, which falls as sqrt(tau) e^{-tau/3}."""
    nodes, table = _optical_table()
    tail = 3 * float(_slowness(REACH))
    return float(table[-1] + tail)


def zeta_of(tau):
    """c times the time light takes from the tip to tau, odd in tau."""
    nodes, table = _optical_table()
    sign = np.sign(tau)
    tau = np.abs(np.asarray(tau, dtype=float))
    tau = np.minimum(tau, REACH)
    k = np.clip((tau / (REACH / (NODES - 1))).astype(int), 0, NODES - 2)
    return sign * (table[k] + _cells(_slowness, nodes[k], tau))


def singular_zeta(w):
    """c times the time light takes from the singularity to ln(r/r_s) = w, at L = r_s = 1."""
    from scipy.special import gammainc
    return math.sqrt(math.pi) / 2 * gammainc(1.5, np.asarray(w, dtype=float))


def w_of_u(u):
    return (5 * np.asarray(u, dtype=float) / 3) ** 0.6


def u_of_r(r):
    return 0.6 * math.log(r) ** (5 / 3)


def declared_functions():
    import mpmath as mp
    import sympy as sp

    def quietly(f):
        return staticmethod(lambda x: f(np.asarray(x, dtype=float)))

    third = sp.Rational(1, 3)

    def at(x, prec, f):
        """f at the number x stands for, to `prec` bits, or None."""
        x = x.evalf(prec)
        if not x.is_Float:
            return None
        with mp.workprec(prec + 80):
            return sp.Float._new(f(mp.mpf(x._mpf_))._mpf_, prec)

    def drop(x):
        return (x * mp.coth(x) - 1) / mp.sinh(x) ** 2 * (mp.sinh(2 * x) - 2 * x) ** (mp.mpf(1) / 3)

    class ks_kappa(sp.Function):
        """Klebanov and Strassler's K(tau)."""
        nargs = 1
        is_real = True
        is_positive = True
        _imp_ = quietly(kappa_of)

        def fdiff(self, argindex=1):
            return ks_dkappa(self.args[0])

        def _eval_evalf(self, prec):
            return at(self.args[0], prec, lambda x: (mp.sinh(2 * x) - 2 * x) ** (mp.mpf(1) / 3) / (2 ** (mp.mpf(1) / 3) * mp.sinh(x)))

    class ks_dkappa(sp.Function):
        """Its slope."""
        nargs = 1
        is_real = True
        _imp_ = quietly(kappa_slope)

    class ks_h(sp.Function):
        """The warp factor at g_s M alpha' = ell^2."""
        nargs = 1
        is_real = True
        is_positive = True
        _imp_ = quietly(warp_of)

        def fdiff(self, argindex=1):
            return -2 ** (2 * third) * ks_drop(self.args[0])

        def _eval_evalf(self, prec):
            return at(self.args[0], prec, lambda x: 2 ** (mp.mpf(2) / 3) * mp.quad(drop, [x + k for k in PIECES]))

    class ks_drop(sp.Function):
        """The integrand of the warp factor, less its slope over 2^{2/3}."""
        nargs = 1
        is_real = True
        _imp_ = quietly(drop_of)

        def fdiff(self, argindex=1):
            x = sp.Symbol("_x", positive=True)
            f = (x * sp.coth(x) - 1) / sp.sinh(x) ** 2 * (sp.sinh(2 * x) - 2 * x) ** third
            return sp.diff(f, x).subs(x, self.args[0])

        def _eval_evalf(self, prec):
            return at(self.args[0], prec, drop)
    return {f.__name__: f for f in (ks_kappa, ks_dkappa, ks_h, ks_drop)}


PIECES = (0, 1, 2, 4, 8, 16, 32, 64, 160)   # the stretches the integral is taken over in many digits
FUNCTIONS = {"h": "ks_h(tau)"}
SURFACE = {"h": "ks_h(tau)", "kappa": "ks_kappa(tau)"}


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    nr.DECLARED_FUNCTIONS.update(declared_functions())
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, SMOOTH, "through", "through the tip", ("t", "\\tau"), (0, 4, -4, 4), "$s$", "$ct/\\ell$",
                   UNIT, FIXED, mirror=True, families=nr.SIDEWAYS, cones=(5, 9), functions=FUNCTIONS,
                   input="$g_sM\\alpha' = \\ell^2$."),
        nr.Diagram(METRIC, KT, "radial", "$t$ and $r$", ("t", "r"), (1, 3, -1, 1), "$r/r_s$", "$ctr_s/L^2$",
                   SINGULAR, FIXED, families=nr.SIDEWAYS, cones=(6, 7)),
        nr.Diagram(METRIC, KU, "tu", "$t$ and $u$", ("t", "u"), (0, 2, -1, 1), "$u$", "$ctr_s/L^2$",
                   SINGULAR, FIXED, families=nr.SIDEWAYS, cones=(6, 7), singular_zero="u"),
    ))
    nr.CAPTIONS[(METRIC, SMOOTH, "through")] = [
        "The plane of $t$ and $s = \\pm\\tau$ through the tip ($x = y = z = 0$), each point in the diagram a single event, its "
        "halves at opposite points of the 2-sphere shrinking at $s = 0$, the "
        "cones $d\\tau/d(ct) = \\pm\\sqrt{6}\\kappa/(\\ell h^{1/2})$."]
    nr.CAPTIONS[(METRIC, KT, "radial")] = [
        "The plane of $t$ and $r$ ($x = y = z = 0$), each point in the diagram a single event, the edges of the cones "
        "$dr/d(ct) = \\pm r^2/(L^2w^{1/2})$, flat at the singularity $r = r_s$."]
    nr.CAPTIONS[(METRIC, KU, "tu")] = [
        "The plane of $t$ and $u$ ($x = y = z = 0$), each point in the diagram a single event, the edges of the cones "
        "$du/d(ct) = \\pm r_sw^{1/6}e^w/L^2$, upright at the singularity $u = 0$."]
    nr.CLOSED_FORMS[(METRIC, SMOOTH, "through")] = (lambda t, s: t + zeta_of(s), lambda t, s: t - zeta_of(s), None)
    nr.CLOSED_FORMS[(METRIC, KT, "radial")] = (
        lambda t, r: 2 * (t + singular_zeta(np.log(r))), lambda t, r: 2 * (t - singular_zeta(np.log(r))), lambda t, r: r > 1.02)
    nr.CLOSED_FORMS[(METRIC, KU, "tu")] = (
        lambda t, u: t + singular_zeta(w_of_u(u)), lambda t, u: t - singular_zeta(w_of_u(u)), lambda t, u: u > 0.02)


# ---------------------------------------------------------------- the moments on the other drawings

def register_slices(sl):
    """Each surface at t = 0 lies on the plane of t and its radius: both surfaces of the smooth throat on the plane
    through the tip, which the surface through the 3-sphere crosses and the surface of the 2-sphere meets at the tip."""
    sl.FLAT[(METRIC, SMOOTH, "through")] = lambda: [
        sl.Mark(m, sl.across(0.0, 0.0, m.reach(SMOOTH, "\\tau")[1]))
        for m in sl.moments(METRIC) if m.view["id"] in ("three_sphere", "two_sphere")]
    sl.FLAT[(METRIC, KT, "radial")] = lambda: sl.one(METRIC, lambda m: sl.along(0.0, *m.reach(KT, "r")), view_id="singular")
    sl.FLAT[(METRIC, KU, "tu")] = lambda: sl.one(
        METRIC, lambda m: sl.along(0.0, *(u_of_r(r) for r in m.reach(KT, "r"))), view_id="singular")
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- embedding diagrams

TOP = 4.0                                   # how far up the smooth throat the surfaces run, tau
CIRCLES = (1.0, 2.0, 3.0, TOP)
KT_LO, KT_TOP = math.exp(1 / 6), 10.0       # the stretch of the singular throat drawn, r/r_s
KT_CIRCLES = (1.5, 2.0, 4.0, 7.0, KT_TOP)


def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    eb.CAPTIONS[(METRIC, "three_sphere")] = [
        "The surface of $\\tau$ and $\\psi$ at $t = 0$ ($x = y = z = \\phi = \\beta = 0$), $\\psi$ once round, its narrowest circle a "
        "great circle of the 3-sphere at the tip (radius $0.966\\,\\ell$), the opposite points of the 2-sphere beyond it."]
    eb.CAPTIONS[(METRIC, "two_sphere")] = [
        "The surface of $\\tau$ and $\\phi$ at $t = 0$ ($x = y = z = 0$, $\\theta = \\alpha = \\pi/2$, $\\psi = \\pi$, $\\beta = -\\phi$), "
        "its circles great circles of the 2-sphere that shrinks smoothly to a point at the tip."]
    eb.CAPTIONS[(METRIC, "singular")] = [
        "The surface of $r$ and $\\psi$ at $t = 0$ ($x = y = z = \\phi = \\beta = 0$, $\\theta = \\alpha = \\pi/2$) of the singular "
        "throat, $\\psi$ once round, its circles of radius $\\frac{2}{3}Lw^{1/4}$ shrinking toward the singularity."]


def ring_radius(tau):
    """The radius of the circle of psi, at ell = 1."""
    return 2 * warp_of(tau) ** 0.25 / (math.sqrt(6) * kappa_of(tau))


def cap_radius(tau):
    """The radius of the great circle of the shrinking 2-sphere, at ell = 1."""
    return warp_of(tau) ** 0.25 * np.sqrt(kappa_of(tau)) * np.sinh(np.asarray(tau, dtype=float) / 2)


def half_arguments(e, tau):
    """A component of the cap with cosh tau - 1 and sinh tau written in tau/2 and the square of sinh(tau/2) cancelled."""
    import sympy as sp

    s, c = sp.symbols("_s _c", positive=True)
    e = e.subs({sp.cosh(tau): 1 + 2 * s ** 2, sp.sinh(tau): 2 * s * c})
    e = sp.factor(sp.cancel(sp.together(e)))
    return e.subs({s: sp.sinh(tau / 2), c: sp.cosh(tau / 2)})


def embedding(eb, ck, src):
    views = []

    # The great circle of the 3-sphere, on both sides of the tip.
    round_three = eb.Slice(src, METRIC, SMOOTH, "\\tau", "\\psi",
                           {"t": 0, **BRANE, **{k: v for k, v in POINT.items() if k != "psi"}}, UNIT, SURFACE,
                           swept={"psi": "2*psi"})
    size = 2 * float(ring_radius(TOP))
    ends = (("join", "the tip, where the circle is a great circle of the 3-sphere and the two sides join"),
            ("edge", "the surface runs on up the throat"))
    near = eb.Piece("near", "sheet", round_three, 0.0, TOP, 0.0, 1, ends,
                    [(0.0, "throat", "$\\tau = 0$")] + [(v, "r", None) for v in CIRCLES], size)
    far = eb.Piece("far", "sheet2", round_three, 0.0, TOP, 0.0, -1,
                   (("join", "the tip"), ("edge", "the surface runs on up the throat at the opposite points of the 2-sphere")),
                   [(v, "r2", None) for v in CIRCLES], size)
    for piece in (near, far):
        ck.isometry(f"the circle of psi, {piece.id} side", piece)
        ck.radius(f"the circle of psi, {piece.id} side: 2 h^(1/4) ell/(sqrt 6 kappa)", piece, ring_radius, size)
    ck.add("the circle of psi: the two sides meet at the tip at one circle", abs(near.rho[0] - far.rho[0]) + abs(near.z[0] - far.z[0]), 1e-12)
    edge = 1e-4
    ck.add("the circle of psi: and with one tangent, its radius stationary there",
           abs(float(ring_radius(edge)) - float(ring_radius(0.0))) / (float(ring_radius(0.0)) / 2 * edge), 1e-4)
    ck.add("the circle of psi at the tip has the radius sqrt(0.933) ell of the 3-sphere", abs(near.rho[0] ** 2 - 0.932660), 1e-5)
    ck.add("the circle of psi: its radius grows up the throat, so the circle at the tip is the narrowest",
           float(np.sum(np.diff(ring_radius(np.linspace(0.0, TOP, 400))) <= 0)), 0.0)
    surface = eb.Surface([near, far])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(0.0), "$\\tau = 0$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *near.at(2.0), "$\\tau = 2$")
    fig.legend("fill", "cover", "$\\theta = \\alpha = \\pi/2$")
    fig.legend("line", "r", "$\\tau$ constant, at $1$, $2$, $3$, and $4$")
    fig.legend("line", "r2", "the same beyond the tip")
    fig.legend("line", "throat", "a great circle of the 3-sphere")
    fig.legend("line", "meridian", "$\\psi$ constant")
    views.append(eb.view("three_sphere", "The 3-sphere at the tip", "$\\ell$", [surface], fig.done(), settings=SETTINGS))

    # A great circle of the 2-sphere that shrinks.
    round_two = eb.Slice(src, METRIC, SMOOTH, "\\tau", "\\phi",
                         {"t": 0, **BRANE, "theta": "pi/2", "alpha": "pi/2", "psi": "pi"}, UNIT, SURFACE,
                         swept={"beta": "-phi"}, rewrite=half_arguments)
    size = 2 * float(cap_radius(TOP))
    cap = eb.Piece("cap", "sheet", round_two, 0.0, TOP, 0.0, 1,
                   (("axis", "the tip, where the 2-sphere has shrunk to a point"),
                    ("edge", "the surface runs on up the throat")), [(v, "r", None) for v in CIRCLES], size)
    ck.isometry("the shrinking 2-sphere", cap)
    ck.radius("the shrinking 2-sphere: h^(1/4) ell kappa^(1/2) sinh(tau/2)", cap, cap_radius, size)
    surface = eb.Surface([cap])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *cap.at(1.0), "$\\tau = 1$")
    eb.ring_label(fig, [0, 0, 0], *cap.at(3.0), "$\\tau = 3$")
    fig.legend("fill", "cover", "$t = 0$, $\\theta = \\alpha = \\pi/2$, $\\psi = \\pi$")
    fig.legend("line", "r", "$\\tau$ constant, at $1$, $2$, $3$, and $4$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    views.append(eb.view("two_sphere", "The 2-sphere that shrinks", "$\\ell$", [surface], fig.done(), settings=SETTINGS))

    # The circle of psi of the singular throat.
    name = "the singular throat"
    ring = eb.Slice(src, METRIC, KT, "r", "\\psi",
                    {"t": 0, **BRANE, **{k: v for k, v in POINT.items() if k != "psi"}}, SINGULAR, {"w": "log(r/r_s)"},
                    swept={"psi": "2*psi"})
    size = 2 * float(2 / 3 * math.log(KT_TOP) ** 0.25)
    sheet = eb.Piece("sheet", "sheet", ring, KT_LO, KT_TOP, 0.0, 1,
                     (("stops", "$r = e^{1/6}r_s$, where the circles grow as fast as the distance along the throat, and faster "
                                "toward the singularity"),
                      ("edge", "the surface runs on up the throat")), [(KT_LO, "r", None)] + [(r, "r", None) for r in KT_CIRCLES], size,
                     digits=1e-10)
    ck.isometry(name, sheet)
    ck.radius(f"{name}: (2/3) L w^(1/4)", sheet, lambda r: 2 / 3 * np.log(r) ** 0.25, size)
    surface = eb.Surface([sheet])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *sheet.at(2.0), "$r = 2\\,r_s$")
    eb.ring_label(fig, [0, 0, 0], *sheet.at(KT_TOP), "$10\\,r_s$")
    fig.legend("fill", "cover", "$t = 0$, $\\theta = \\alpha = \\pi/2$")
    fig.legend("line", "r", "$r$ constant, at $1.18$, $1.5$, $2$, $4$, $7$, and $10\\,r_s$")
    fig.legend("line", "meridian", "$\\psi$ constant")
    views.append(eb.view("singular", "The singular throat", "$L$", [surface], fig.done(), settings=KT_SETTINGS))
    return views


# ---------------------------------------------------------------- conformal diagrams

def smooth_pq(t, tau):
    k = math.pi / 2 / crossing()
    X, T = k * zeta_of(tau), k * np.asarray(t, dtype=float)
    return (T - X) / 2, (T + X) / 2


def singular_pq(t, r):
    k = math.sqrt(math.pi)                  # (pi/2)/(sqrt(pi)/2)
    X, T = k * singular_zeta(np.log(np.asarray(r, dtype=float))), k * np.asarray(t, dtype=float)
    return (T - X) / 2, (T + X) / 2


def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal(cf, ck, src)
    cf.CAPTIONS[(METRIC, SMOOTH)] = [
        "The plane of $t$ and $\\tau$ ($x = y = z = 0$), each point in the diagram a single event, a strip from the tip to the "
        "timelike boundary that light crosses in the time $3.003\\,g_sM\\alpha'/(\\ell c)$."]
    cf.CAPTIONS[(METRIC, KT)] = [
        "The plane of $t$ and $r$ ($x = y = z = 0$) of the singular throat, each point in the diagram a single event, a strip "
        "from the timelike singularity to the timelike boundary that light crosses in the time $\\sqrt{\\pi}L^2/(2r_sc)$."]


def tip_scalar(cf, plane, tau):
    """The published Kretschmann scalar of the smooth throat at tau, in thirty digits; the plane's own way writes it in
    closed form first, which does not finish with the integral in it."""
    import sympy as sp

    reader = plane.reader
    x = reader.symbol["\\tau"]
    plane.sources.note(METRIC, SMOOTH, ["kretschmann"])
    K = reader(cf.nr.strip_lhs(plane.entry["kretschmann"])).subs(reader.held)
    K = K.subs(reader.parameters["h"], cf.nr.DECLARED_FUNCTIONS["ks_h"](x)).doit().subs({reader.parameters["ell"]: 1, reader.c: 1})
    return float(K.subs(x, sp.Rational(str(tau))).evalf(30))


def conformal(cf, ck, src):
    HALF = cf.HALF
    T0, T1 = -HALF - 0.1, HALF + 0.1
    views = []

    def strip(vid, label, values, pq, legend, left, moments, settings, unit):
        v = cf.View(vid, label, [-0.3, HALF + 0.3, T0, T1], vid)
        v.fill("region", [[0, T0], [HALF, T0], [HALF, T1], [0, T1]])
        v.fill("cover", [[0, T0], [HALF, T0], [HALF, T1], [0, T1]])
        for value in values:
            p, q = pq(0.0, value)
            X = float(q - p)
            v.line("r", [[[X, T0], [X, T1]]])
        for k in (-1.0, -0.5, 0.0, 0.5, 1.0):
            v.line("t", [[[0, k * HALF], [HALF, k * HALF]]])
        v.line("null", [[[HALF, -HALF], [0, 0]], [[0, 0], [HALF, HALF]]])
        v.line("boundary", [[[HALF, T0], [HALF, T1]]])
        v.line(left[0], [[[0, T0], [0, T1]]], **left[1])
        v.set(fade={"top": 0.7, "bottom": 0.7})
        v.legend("cover", legend[0])
        v.legend("r", legend[1])
        v.legend("t", f"$ct$ constant, every {unit}")
        v.legend("null", "a radial light ray")
        v.legend("boundary", legend[2])
        v.legend(left[0], left[2])
        for moment, reach in moments:
            at = np.linspace(*reach, 400)
            v.slice(moment, [pq(0 * at, at)])
        v.set(settings=settings)
        views.append(v)

    # The smooth throat, the strip 0 < X < pi/2.
    name = "the smooth throat"
    plane = cf.Plane(src, METRIC, SMOOTH, ("t", "\\tau"), FIXED, UNIT, FUNCTIONS)
    ck.chart(name, plane, smooth_pq, ck.uniform(-6, 6), ck.uniform(0.05, 20), lambda t, tau: (1, 0))
    ck.limit(f"{name}: light crosses in 3.00272 g_s M alpha'/ell", crossing(), 3.00272, 1e-5)
    p, q = smooth_pq(np.array([-1.0, 0.0, 1.0]), np.full(3, 110.0))
    ck.limit(f"{name}: tau -> infinity lands on the boundary X = pi/2", q - p, [HALF] * 3, 1e-9)
    p, q = smooth_pq(np.array([-1.0, 0.0, 1.0]), np.zeros(3))
    ck.limit(f"{name}: the tip lands on X = 0", q - p, [0.0] * 3, 1e-12)
    ck.finite(f"{name}: the tip is a regular point", np.array([tip_scalar(cf, plane, tau) for tau in (0.2, 0.1, 0.05)]))
    both = [(m, (0.0, m.reach(SMOOTH, "\\tau")[1])) for m in cf.slices.moments(METRIC)
            if m.view["id"] in ("three_sphere", "two_sphere")]
    strip(SMOOTH, "Smooth throat", (0.5, 1.0, 2.0, 4.0, 8.0), smooth_pq,
          ("the plane of $t$ and $\\tau$", "$\\tau$ constant, at $1/2$, $1$, $2$, $4$, and $8$",
           "the boundary $\\tau \\to \\infty$"),
          ("centre", {}, "the tip, a regular point"), both, SETTINGS, "$1.501\\,\\ell$")

    # The singular throat, the strip 0 < X < pi/2.
    name = "the singular throat"
    plane = cf.Plane(src, METRIC, KT, ("t", "r"), FIXED, SINGULAR)
    ck.chart(name, plane, singular_pq, ck.uniform(-6, 6), 1 + ck.uniform(1e-3, 12), lambda t, r: (1, 0))
    p, q = singular_pq(np.array([-1.0, 0.0, 1.0]), np.full(3, 1e30))
    ck.limit(f"{name}: r -> infinity lands on the boundary X = pi/2", q - p, [HALF] * 3, 1e-9)
    p, q = singular_pq(np.array([-1.0, 0.0, 1.0]), np.full(3, 1 + 1e-12))
    ck.limit(f"{name}: r -> r_s lands on the singularity X = 0", q - p, [0.0] * 3, 1e-9)
    ck.diverges(f"{name}: the Kretschmann scalar diverges at r = r_s", plane.kretschmann(0, 1 + 1e-4),
                plane.kretschmann(0, 1 + 1e-5))
    ck.finite(f"{name}: the Kretschmann scalar is finite toward the boundary",
              plane.kretschmann(np.zeros(3), np.array([2.0, 10.0, 1e6])))
    (moment,) = cf.slices.moments(METRIC, "singular")
    strip(KT, "Singular throat", (1.1, 1.25, 1.5, 2.0, 4.0), singular_pq,
          ("the plane of $t$ and $r$", "$r$ constant, at $1.1$, $1.25$, $1.5$, $2$, and $4\\,r_s$",
           "the boundary $r \\to \\infty$"),
          ("singular", {"zig": True}, "the singularity $r = r_s$"), [(moment, moment.reach(KT, "r"))], KT_SETTINGS,
          "$0.443\\,L^2/r_s$")
    return views


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def stored(cv, src, system, field, names, coordinate, functions=None):
    """A stored scalar, evaluated in forty digits, since near the tip the smooth throat's is a difference of large
    terms and its warp factor is the integral."""
    import mpmath as mp
    import sympy as sp

    out = cv.Published(src, METRIC, system, field, [coordinate], names, functions=functions)

    def drop(x):
        return (x * mp.coth(x) - 1) / mp.sinh(x) ** 2 * (mp.sinh(2 * x) - 2 * x) ** (mp.mpf(1) / 3)

    @functools.lru_cache(maxsize=None)
    def warp(x):
        return 2 ** (mp.mpf(2) / 3) * mp.quad(drop, [x + k for k in PIECES])
    exact = sp.lambdify(out.coords + out.params, out.expr, [{"ks_h": warp, "ks_drop": drop}, "mpmath"], cse=True)

    def f(x, *params):
        with mp.workdps(40):
            values = [float(exact(mp.mpf(float(v)), *(mp.mpf(float(p)) for p in params))) for v in np.atleast_1d(x)]
        return np.array(values).reshape(np.shape(x))
    if functions:
        out.f = f
    return out


L_UNIT = math.sqrt(9 / (2 * math.sqrt(2)))  # L at g_s M alpha' = 1


def curvature(cv, ck, src):
    """The stored scalars of the smooth throat against tau, in units of g_s M alpha', beside the stored scalars of the singular
    throat at the radius r of the same tau far up the throat, r = r_s e^w with w = (tau - 1/4)/3, where the two warp
    factors agree: Herzog, Klebanov and Ouyang's r^2 = (3/2^{5/3}) ell^2 e^{2 tau/3} and the same L."""
    lo, hi = 0.0, 8.0
    x_axis = cv.axis("$\\tau$", lo, hi)
    K_scale = {"kind": "log", "from": 1, "to": 1e4}
    R_scale = {"kind": "log", "from": 0.1, "to": 100}
    panels = [{"id": "K", "name": "$K\\,(g_sM\\alpha')^2$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
              {"id": "R", "name": "$R\\,g_sM\\alpha'$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    curves = []
    first = 0.02
    singular = {"L": L_UNIT, "r_s": 1.0}
    for panel, field, scale in (("K", "kretschmann", K_scale), ("R", "ricci_scalar", R_scale)):
        smooth = stored(cv, src, SMOOTH, field, ["ell"], "tau", FUNCTIONS)
        curves += cv.line_curves(ck, f"{METRIC} smooth", panel, panel, smooth, "tau", x_axis, scale, height[panel],
                                 {"ell": 1.0}, within=(first, hi))
        # The singular throat's, read at its own r and drawn at tau = 3 ln(r/r_s) + 1/4.
        other = cv.Published(src, METRIC, KT, field, ["r"], ["L", "r_s"])
        taus = np.linspace(0.3, hi, cv.SAMPLES)
        rs = np.exp((taus - 0.25) / 3)
        values = other(rs, *singular.values())
        p0, p1 = cv.span(scale)
        X = cv.PLOT_W * (taus - lo) / (hi - lo)
        Y = height[panel] * (1 - (cv.position(scale, values) - p0) / (p1 - p0))
        inside = np.flatnonzero(Y >= -0.25 * height[panel])
        keep = inside[0] + cv.thinned(X[inside], Y[inside], cv.TOLERANCE)
        entry = cv.curve_entry(panel, "reference", other, "r", singular, [[float(taus[k]), float(values[k])] for k in keep])
        entry["horizontal"] = {"expression": "3*log(r/r_s) + 1/4", "values": [float(rs[k]) for k in keep]}
        cv.agrees(ck, f"{METRIC} singular {panel}", other, [[float(rs[k]), *singular.values()] for k in keep[::8]],
                  [float(values[k]) for k in keep[::8]])
        curves.append(entry)
        at = np.array([first, 1.0, 4.0, 7.0, 8.0])
        near = smooth(at, 1.0)
        far = other(np.exp((at - 0.25) / 3), *singular.values())
        ck(f"{METRIC} {field} of the smooth throat is finite at the tip and falls up the throat",
           bool(np.all(np.isfinite(near)) and np.all(np.diff(near) < 0)))
        ck(f"{METRIC} {field} of the two throats agree to a part in 10^3 from tau = 7",
           bool(np.all(abs(near[3:] / far[3:] - 1) < 1e-3)))
    marks = [{"class": "singular", "x": 0.25}]
    return [{
        "id": "throats", "label": "The throats", "kind": "line", "x": x_axis, "panels": panels, "curves": curves,
        "marks": marks,
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "reference", "the singular throat"],
                   ["line", "singular", "its singularity $r = r_s$"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the smooth throat against $\\tau$, finite at the tip, "
                    "beside the singular throat at $r = r_se^{(\\tau - 1/4)/3}$. Far up the throat the Kretschmann scalar "
                    "approaches the singular throat's. The Ricci scalar is positive and falls up the throat."],
        "ricci_sentences": [[0, 2]],
        "per_scalar": cv.scalar_clips("A logarithmic scale from $1$ to $10^4$.", "A logarithmic scale from $0.1$ to $100$."),
        "settings": "$\\ell^2 = g_sM\\alpha' = 1$, $L^2 = 9g_sM\\alpha'/(2\\sqrt{2})$.",
        "clip": "$K$ and $R$ logarithmic."}]
