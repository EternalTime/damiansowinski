"""The drawings of the universe of the Chaplygin gas, in units of l, the radius of the de Sitter space of
density sqrt(A), all of them at n = 6.

The flat universe is drawn at b = 1, where 8 pi G rho/3 = c^2F/l^2 with F = sqrt(1 + 1/a^6). Its conformal
time, the integral of l da/(a^2 sqrt(F)) from the big bang, is
    eta(a)/l = eta_end - (1/a) 2F1(1/4, 1/6; 7/6; -1/a^6),   eta_end = B(1/12, 1/6)/6 = 2.9425,
and its proper time is the closed form time_of of chaplygin_gas.py, so a(t) is that inverted.

The closed universe is drawn at k = 1/l^2 and b = 1/5, less than its value 2/(3 sqrt 3) at rest. With
x = a^2 the rate is (da/d(ct))^2 = a^2F - 1 = (x - x_1)(x - x_2)(x + x_1 + x_2)/(x (sqrt(x^2 + b/x) + 1)), the
two positive roots x_1 = a_1^2 and x_2 = a_2^2 of x^3 - x + b, so one universe recollapses from a_1 = 0.4573
and another bounces at a_2 = 0.9375. The substitutions a = a_1 sin^2(s) and a = a_2/cos(s) take the root of
the rate out of both integrals, d tau = da/(a sqrt(a^2F - 1)) and d(ct) = a d tau, whose integrands in s are
smooth. chaplygin_gas.md beside this file records each choice.
"""
import functools
import math

import numpy as np

METRIC = "chaplygin_gas"
FLAT = {"n": 6, "b": 1, "ell": 1}
FLAT6 = {"b": 1, "ell": 1}                  # the charts of n = 6 alone
CLOSED_B = 0.2
CLOSED = {"n": 6, "b": "1/5", "k": 1, "ell": 1}
OPENING = {"n": 6, "b": 1, "k": 0, "ell": 1}        # the flat universe in the curved chart's spherical coordinates
EQUATOR = {"theta": "pi/2", "phi": "0"}
LINE = {"y": "0", "z": "0"}
TURN_A = 2 ** (-1 / 6)                      # a^6 = b/2, where the expansion starts to accelerate
TURN_PSI = -math.acosh(math.sqrt(3)) / 3
BIG = 1e6


# ---------------------------------------------------------------- the flat universe, b = 1

def eta_end():
    from scipy import special
    return float(special.beta(1 / 12, 1 / 6) / 6)


def ahead_of(a):
    """The conformal time from the scale factor a to the infinite future."""
    from scipy import special
    a = np.asarray(a, dtype=float)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        out = special.hyp2f1(0.25, 1 / 6, 7 / 6, -a ** -6.0) / a
        # Near the bang the integral is 2 sqrt(a) from a = 0, (1 + a^6)^(-1/4) expanded under it.
        small = eta_end() - 2 * np.sqrt(np.maximum(a, 0)) * (1 - a ** 6 / 52)
    return np.where(a < 0.05, small, out)


def eta_of(a):
    """The conformal time from the big bang to the scale factor a."""
    return eta_end() - ahead_of(a)


def time_of(a):
    """The proper time ct from the big bang to the scale factor a, as chaplygin_gas.time_of has it."""
    a = np.asarray(a, dtype=float)
    with np.errstate(divide="ignore", over="ignore"):
        y = (1 + a ** -6.0) ** 0.25
        # (y + 1)/(y - 1) without the cancellation far out, and dust's law near the bang.
        out = (np.log((y + 1) * (y + 1) * (y * y + 1) * a ** 6) - 2 * np.arctan(y) + math.pi) / 6
        small = (2 / 3) * a ** 1.5 * (1 - a ** 6 / 20)
    return np.where(a < 0.05, small, out)


def scale_of(t):
    """The scale factor at the proper time ct, time_of inverted: ten Newton steps in ln a from dust's law
    before a = 1 and from the exponential one after it."""
    t = np.asarray(t, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        u = np.where(t < 0.6, np.log(np.maximum(1.5 * t, 1e-300)) / 1.5, t - (math.log(8) + math.pi / 2) / 6)
        for _ in range(10):
            a = np.exp(u)
            u = u - (time_of(a) - t) * (1 + a ** -6.0) ** 0.25
        return np.where(t > 0, np.exp(u), 0.0)


def psi_of(a):
    """The scalar field at the scale factor a, a^6 = 1/sinh^2(3 psi) with psi < 0."""
    return -np.arcsinh(np.asarray(a, dtype=float) ** -3.0) / 3


def a_of_psi(psi):
    return np.sinh(-3 * np.asarray(psi, dtype=float)) ** (-1 / 3)


# ---------------------------------------------------------------- the closed universe, b = 1/5

@functools.lru_cache(maxsize=None)
def turns():
    """x_1 and x_2, the squares of the greatest and the least scale factor."""
    from scipy.optimize import brentq
    f = lambda x: x ** 3 - x + CLOSED_B  # noqa: E731
    middle = 3 ** -0.5
    return brentq(f, 0.0, middle, xtol=1e-16, rtol=1e-15), brentq(f, middle, 2.0, xtol=1e-16, rtol=1e-15)


@functools.lru_cache(maxsize=None)
def closed_table(which):
    """(s, tau, t) of the expanding half, tau and ct zero at the turn, and s as each substitution has it."""
    from scipy.interpolate import CubicHermiteSpline
    x1, x2 = turns()
    root = lambda x: np.sqrt(x * x + CLOSED_B / x)  # noqa: E731

    def rate(s):
        if which == "recollapse":
            a = math.sqrt(x1) * np.sin(s) ** 2
            x = a * a
            # sqrt(root + 1) sin(s) is finite at s = 0, where root grows as 1/a.
            top = np.sqrt(np.sqrt(x ** 3 + CLOSED_B) / math.sqrt(x1) + np.sin(s) ** 2)
            dtau = 2 * top / np.sqrt((1 + np.sin(s) ** 2) * (x2 - x) * (x + x1 + x2))
        else:
            a = math.sqrt(x2) / np.cos(s)
            x = a * a
            dtau = np.sqrt(x * (root(x) + 1) / ((x - x1) * (x + x1 + x2))) / math.sqrt(x2)
        return a, dtau
    end = math.pi / 2 if which == "recollapse" else math.pi / 2 - 1e-6
    nodes = np.linspace(0, end, 6001)
    g, w = np.polynomial.legendre.leggauss(8)
    h = nodes[1] - nodes[0]
    pts = nodes[:-1, None] + h * (g + 1) / 2
    a, dtau = rate(pts)
    tau = np.concatenate([[0], np.cumsum((dtau * w).sum(axis=1) * h / 2)])
    t = np.concatenate([[0], np.cumsum((a * dtau * w).sum(axis=1) * h / 2)])
    with np.errstate(divide="ignore", invalid="ignore"):
        a_n, d_n = rate(nodes)
    d_n[0] = rate(np.array([1e-9]))[1][0]
    rates_t = a_n * d_n
    if which == "recollapse":
        tau, t = tau - tau[-1], t - t[-1]           # the turn is at s = pi/2
    return nodes, CubicHermiteSpline(nodes, tau, d_n), CubicHermiteSpline(nodes, t, rates_t), tau, t


def _s_of(which, a):
    x1, x2 = turns()
    a = np.asarray(a, dtype=float)
    if which == "recollapse":
        return np.arcsin(np.sqrt(np.clip(a / math.sqrt(x1), 0, 1)))
    return np.arccos(np.clip(math.sqrt(x2) / a, 0, 1))


def closed_tau(which, a):
    """The conformal time at the scale factor a of the expanding half, zero at the turn."""
    return closed_table(which)[1](_s_of(which, a))


def closed_time(which, a):
    return closed_table(which)[2](_s_of(which, a))


def closed_scale(which, t):
    """The scale factor at the proper time ct from the turn, on either half."""
    from scipy.optimize import brentq
    x1, x2 = turns()
    nodes, _, spline, _, _ = closed_table(which)
    target = -abs(t) if which == "recollapse" else abs(t)
    if target == 0:
        return math.sqrt(x1 if which == "recollapse" else x2)
    s = brentq(lambda v: float(spline(v)) - target, nodes[0], nodes[-1], xtol=1e-15)
    return math.sqrt(x1) * math.sin(s) ** 2 if which == "recollapse" else math.sqrt(x2) / math.cos(s)


def closed_span(which):
    """Half of the conformal time of the whole universe."""
    tau = closed_table(which)[3]
    return float(-tau[0] if which == "recollapse" else tau[-1] + 1e-6 / math.sqrt(turns()[1]))


# ---------------------------------------------------------------- spacetime diagrams

ONSET = "the start of the acceleration, $a^6 = b/2$"
RESTS = "the greatest and the least scale factor, $a^2F = k\\ell^2$"
PAST = "particle horizon of the observer at $x = 0$"
EVENT = "event horizon of the observer at $x = 0$"


def declared_functions():
    import sympy as sp

    class cg_a(sp.Function):
        """The scale factor of the flat universe of the Chaplygin gas at b = 1 and the proper time ct/l."""
        nargs = 1
        is_real = True
        _imp_ = staticmethod(scale_of)

        def fdiff(self, argindex=1):
            a = cg_a(self.args[0])
            return a * (1 + a ** -6) ** sp.Rational(1, 4)

    class cg_eta(sp.Function):
        """The conformal time from its big bang to its scale factor a."""
        nargs = 1
        is_real = True
        _imp_ = staticmethod(eta_of)

        def fdiff(self, argindex=1):
            a = self.args[0]
            return a ** -2 * (1 + a ** -6) ** sp.Rational(-1, 4)

    class cg_ahead(sp.Function):
        """The conformal time from its scale factor a to its infinite future."""
        nargs = 1
        is_real = True
        _imp_ = staticmethod(ahead_of)

        def fdiff(self, argindex=1):
            a = self.args[0]
            return -a ** -2 * (1 + a ** -6) ** sp.Rational(-1, 4)
    return {"cg_a": cg_a, "cg_eta": cg_eta, "cg_ahead": cg_ahead}


def _horizons(a):
    return (("past", f"cg_eta({a})", PAST, "signed"), ("past", f"-cg_eta({a})", None, "signed"),
            ("event", f"cg_ahead({a})", EVENT, "signed"), ("event", f"-cg_ahead({a})", None, "signed"))


def register_null(nr):
    nr.DECLARED_FUNCTIONS.update(declared_functions())
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, "cosmic", "tx", "$t$ and $x$", ("t", "x"), (-1.6, 1.6, 0, 2.4), "$x/\\ell$", "$ct/\\ell$",
                   FLAT6, LINE, families=nr.SIDEWAYS, functions={"a": "cg_a(t)"}, cones=(6, 7), step=0.001,
                   lines=(("shell", "x0", repr(float(time_of(TURN_A))), ONSET),), curves=_horizons("cg_a(t)"),
                   input="$a(t)$ of the flat universe of the Chaplygin gas, $n = 6$."),
        nr.Diagram(METRIC, "scale_factor", "ax", "$a$ and $x$", ("a", "x"), (-1.6, 1.6, 0, 2.6), "$x/\\ell$", "$a$",
                   FLAT, LINE, tau="a", families=nr.SIDEWAYS, cones=(6, 7), step=0.001,
                   lines=(("shell", "x0", repr(TURN_A), ONSET),), curves=_horizons("a")),
        nr.Diagram(METRIC, "curved_scale_factor", "through", "through the observer", ("a", "r"), (0, 1, 0, 1.6),
                   "$x/\\ell$", "$a$", CLOSED, EQUATOR, tau="a", mirror=True, families=nr.SIDEWAYS, cones=(6, 8),
                   where="a**2*F - k*ell**2", step=0.001,
                   lines=tuple(("shell", "x0", repr(math.sqrt(x)), text) for x, text in zip(turns(), (RESTS, None)))),
        nr.Diagram(METRIC, "scalar_field", "psix", "$\\psi$ and $x$", ("\\psi", "x"), (-1.2, 1.2, -1.6, 0), "$x/\\ell$",
                   "$\\psi$", FLAT6, LINE, tau="psi", families=nr.SIDEWAYS, cones=(6, 7),
                   where="-psi", where_is_infinity=True,
                   lines=(("shell", "x0", repr(TURN_PSI), ONSET),), curves=_horizons("sinh(-3*psi)**(-Rational(1,3))")),
    ))
    nr.CAPTIONS[(METRIC, "cosmic", "tx")] = [
        "The plane of the proper time $t$ and $x$ ($y = z = 0$), each vertical line a comoving observer, the edges of the "
        "cones $dx/dt = \\pm c/a$, flat at the big bang, $t = 0$, and narrower as space expands."]
    nr.CAPTIONS[(METRIC, "scale_factor", "ax")] = [
        "The plane of the scale factor $a$ and $x$ ($y = z = 0$), each vertical line a comoving observer, the edges of the "
        "cones $dx/da = \\pm\\ell/(a^2\\sqrt{F})$, flat at the big bang, $a = 0$."]
    nr.CAPTIONS[(METRIC, "curved_scale_factor", "through")] = [
        "The plane of $a$ and $x = \\pm r$ through a comoving observer of two closed universes as they expand, below the "
        "hatched band one that recollapses at $a = 0.457$, and above the band one that bounces at $a = 0.937$, each at "
        "$t = 0$."]
    nr.CAPTIONS[(METRIC, "scalar_field", "psix")] = [
        "The plane of the scalar field $\\psi$ and $x$ ($y = z = 0$), each vertical line a comoving observer, the big bang "
        "at $\\psi \\to -\\infty$ and the infinite future at $\\psi = 0$."]
    nr.CLOSED_FORMS[(METRIC, "cosmic", "tx")] = (lambda t, x: eta_of(scale_of(t)) + x, lambda t, x: eta_of(scale_of(t)) - x,
                                                 lambda t, x: t > 0.02)
    nr.CLOSED_FORMS[(METRIC, "scale_factor", "ax")] = (lambda a, x: eta_of(a) + x, lambda a, x: eta_of(a) - x,
                                                       lambda a, x: a > 0.05)
    nr.CLOSED_FORMS[(METRIC, "scalar_field", "psix")] = (lambda p, x: eta_of(a_of_psi(p)) + x,
                                                         lambda p, x: eta_of(a_of_psi(p)) - x, lambda p, x: p < -0.02)

    # Each is measured off the edges of the drawing where the ray's slope is infinite and integrable, the bang, where
    # dx/dt and dx/da are, the infinite future of the scalar field's plane, where dx/dpsi is, the two
    # turns, where dr/da is, and the equator r = l, where g^rr vanishes.
    def tau(a):
        a = np.asarray(a, dtype=float)
        return np.where(a < 0.7, closed_tau("recollapse", np.minimum(a, 0.7)), closed_tau("bounce", np.maximum(a, 0.7)))
    nr.CLOSED_FORMS[(METRIC, "curved_scale_factor", "through")] = (
        lambda a, r: tau(a) + np.arcsin(np.clip(r, -1, 1)), lambda a, r: tau(a) - np.arcsin(np.clip(r, -1, 1)),
        lambda a, r: (np.abs(r) < 0.99) & (a > 0.02) & np.all([np.abs(a - math.sqrt(x)) > 0.015 for x in turns()], axis=0))


# ---------------------------------------------------------------- the moments on the other drawings

def register_slices(sl):
    """Each moment of the flat universe is a line of constant time on its three planes, and each moment of a
    closed universe as it expands a line of constant a across the curved chart's plane; the chart holds no
    moment of a contracting universe and no moment of the turn, where a is stationary."""
    sl.FLAT[(METRIC, "cosmic", "tx")] = lambda: sl.one(METRIC, lambda m: sl.across(m.time, 0.0, BIG), view_id="flat")
    sl.FLAT[(METRIC, "scale_factor", "ax")] = lambda: sl.one(
        METRIC, lambda m: sl.across(float(scale_of(m.time)), 0.0, BIG), view_id="flat")
    sl.FLAT[(METRIC, "scalar_field", "psix")] = lambda: sl.one(
        METRIC, lambda m: sl.across(float(psi_of(scale_of(m.time))), 0.0, BIG), view_id="flat")
    sl.FLAT[(METRIC, "curved_scale_factor", "through")] = lambda: [
        sl.Mark(m, sl.along(closed_scale(m.view["id"], m.time), 0.0, 1.0))
        for m in sl.moments(METRIC) if expands(m.view["id"], m.time)]
    sl.FLAT_METRICS.add(METRIC)


def expands(view, t):
    return (view == "recollapse" and t < 0) or (view == "bounce" and t > 0)


# ---------------------------------------------------------------- embedding diagram

FLAT_KEYS = (0.1, 0.45, 0.8, 1.15, 1.5)     # ct/l from the big bang
KEYS = {"recollapse": (-0.6, -0.3, 0.0, 0.3, 0.6), "bounce": (-1.0, -0.5, 0.0, 0.5, 1.0)}   # ct/l from the turn
STEPS = {"recollapse": 0.025, "bounce": 0.05}
RING = 1.0                                  # the ring's comoving radius, in l
TOP = 3.0                                   # the disc's proper radius, in l


def _number(t):
    return f"{round(t, 6) + 0.0:g}"


def _label(t):
    """The moment ct = t in units of l."""
    value = {0.0: "0", 1.0: "\\ell", -1.0: "-\\ell"}.get(round(t, 6) + 0.0, _number(t) + "\\,\\ell")
    return f"$ct = {value}$"


def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: flat_view(eb, ck, src) + [closed_view(eb, ck, src, v) for v in ("recollapse", "bounce")]
    eb.CAPTIONS[(METRIC, "flat")] = [
        "A ring of free particles on the plane $z = 0$ of the flat universe ($\\ell/10 \\le ct \\le 3\\ell/2$), its radius "
        "$a\\ell$ growing more and more slowly until $ct = 0.549\\,\\ell$ and then faster and faster."]
    eb.CAPTIONS[(METRIC, "recollapse")] = [
        "The equator ($\\theta = \\pi/2$) of a closed universe of the gas, a sphere of radius $a\\ell$, as it expands to its "
        "greatest radius, $0.457\\,\\ell$ at $t = 0$, and contracts."]
    eb.CAPTIONS[(METRIC, "bounce")] = [
        "The equator ($\\theta = \\pi/2$) of a closed universe of the gas, a sphere of radius $a\\ell$, as it contracts to its "
        "least radius, $0.937\\,\\ell$ at $t = 0$, and expands."]


def flat_view(eb, ck, src):
    """The plane z = 0 of the cosmic chart at b = l = 1, from ct = 0.1 to 1.5, a frame every 0.025. Each moment is
    flat, a^2 (dx^2 + dy^2) with a the inverse of the closed form of t, and a ring of free particles at rest in the
    chart on x^2 + y^2 = 1, which the published Christoffel symbols keep at rest, is the circle of proper radius a.
    Beside it is the event horizon of the observer at the centre, of proper radius a times the conformal time left,
    which tends to l, and which the ring passes where that time is 1."""
    from scipy.optimize import brentq
    eb.at_rest(ck, src, METRIC, "cosmic")
    times, at = eb.movie_values(list(FLAT_KEYS), 0.025)
    alpha = np.linspace(0, 2 * math.pi, 361)
    size = 2 * TOP
    onset, crossing = float(time_of(TURN_A)), float(time_of(brentq(lambda a: float(ahead_of(a)) - RING, 0.3, 3)))
    ck.add("Chaplygin gas: the onset of the acceleration is ct = 0.549 l as the caption says", abs(onset - 0.5485), 5e-4)
    frames, radii, horizons = [], [], []
    for t in times:
        a, ahead = float(scale_of(t)), float(ahead_of(scale_of(t)))
        where = f"Chaplygin gas, flat, ct = {_number(t)}"
        sl = eb.FlatPlane(src, METRIC, "cosmic", "x", "y", {"t": repr(round(t, 9)), "z": 0}, FLAT6, {"a": repr(a)})
        ck.add(f"{where}: the plane is a^2(dx^2 + dy^2)", float(np.max(np.abs(sl.scale - a))), 1e-12)
        ck.add(f"{where}: t is the closed form's", abs(float(time_of(a)) - t), 1e-12)
        plane = eb.disc(sl, "plane", TOP, "the centre of the ring", "the plane continues, flat, to infinity",
                        [(ahead, "horizon", None)], size)
        ck.isometry(where, plane)
        ring, dots = eb.particles(ck, where, sl, plane, RING * np.cos(alpha), RING * np.sin(alpha))
        radius = np.hypot(ring.points[:, 0], ring.points[:, 1])
        ck.add(f"{where}: the ring is the circle of proper radius a", float(np.max(np.abs(radius - a * RING))), 1e-12)
        rho, _ = plane.at(ahead)
        ck.add(f"{where}: the event horizon's proper radius", abs(float(rho) - a * ahead), 1e-12)
        radii.append(float(radius[0]))
        horizons.append(float(rho))
        frames.append(eb.Surface([plane], label=_label(t), time=round(t, 9), curves=[ring], dots=dots))
    growth = np.diff(radii, 2)
    slow = np.array([t < onset for t in times[1:-1]])
    near = np.abs(np.array(times[1:-1]) - onset) < 0.03
    ck.exact("Chaplygin gas: the ring's growth slows before the onset and quickens after it",
             bool(np.all((growth < 0)[slow & ~near]) and np.all((growth > 0)[~slow & ~near])))
    ck.exact("Chaplygin gas: the ring lies inside the event horizon before the crossing and outside it after",
             all((r < h) == (t < crossing) for r, h, t in zip(radii, horizons, times)))
    ck.exact("Chaplygin gas: the event horizon's radius grows toward l", bool(np.all(np.diff(horizons) > 0) and horizons[-1] < 1))
    fig, played = eb.ring_movie(frames, size, "$ct/\\ell$")
    fig.legend("fill", "cover", "the plane $z = 0$ at each moment, flat")
    fig.legend("line", "particles", "free particles at rest in the chart, twelve marked")
    fig.legend("line", "horizon", "the event horizon of the observer at the centre")
    fig.legend("line", "meridian", "radii, every $30°$")
    return [eb.view("flat", "The flat universe", "$\\ell$", [frames[i] for i in at], fig.done(), movie=played,
                    settings="$n = 6$, $b = 1$, $\\ell = 1$.")]


def closed_view(eb, ck, src, which):
    """The equator of a closed universe of the gas at k = 1/l^2 and b = 1/5, in units of l: at the scale factor a
    the curved chart has g_rr = a^2/(1 - r^2) and g_phiphi = a^2 r^2, a sphere of radius a, its near half r = sin chi
    and the same again beyond the equator. a(t) is the rate (da/d(ct))^2 = a^2F - 1 integrated from the turn, where
    that rate vanishes, which is checked at each frame against the published g_aa and by a second difference."""
    import sympy as sp
    x1, x2 = turns()
    b = sp.Rational(1, 5)
    ck.exact("Chaplygin gas: b is below 2/(3 sqrt 3), so x^3 - x + b has two positive roots", bool(b < 2 / (3 * sp.sqrt(3))))
    for x, text in ((x1, "0.457"), (x2, "0.937")):
        ck.add(f"Chaplygin gas, closed: x^3 - x + b vanishes at a = {text}", abs(x ** 3 - x + float(b)), 1e-15)
        ck.add(f"Chaplygin gas, closed: the turn is at a = {text} as the caption says", abs(math.sqrt(x) - float(text)), 5e-4)
    times, at = eb.movie_values(list(KEYS[which]), STEPS[which])
    radii = [closed_scale(which, t) for t in times]
    size = 2.4 * max(radii)
    h = 1e-4
    for t, a in zip(times, radii):
        rate = (closed_scale(which, t + h) - closed_scale(which, t - h)) / (2 * h)
        want = a * a * math.sqrt(1 + float(b) / a ** 6) - 1
        ck.add(f"Chaplygin gas, {which}, ct = {_number(t)}: (da/d(ct))^2 = a^2F - 1", abs(rate * rate - max(want, 0.0)), 1e-6)
    name = {"recollapse": "recollapsing", "bounce": "bouncing"}[which]

    def moment(t, a):
        sl = eb.Slice(src, METRIC, "curved_scale_factor", "r", "\\phi", {"a": repr(a), **eb.EQUATOR}, CLOSED)
        near = eb.Piece("near", "sheet", sl, 0.0, 1.0, -a, 1,
                        (("axis", "the comoving observer at $r = 0$"), ("join", "the equator $r = \\ell$, where the far half begins")),
                        [(0.5, "r", None), (math.sqrt(3) / 2, "r", None), (1.0, "chartedge", None)], size)
        far = eb.Piece("far", "sheet2", sl, 0.0, 1.0, a, -1,
                       (("axis", "the observer's antipode"), ("join", "the equator")),
                       [(0.5, "r2", None), (math.sqrt(3) / 2, "r2", None)], size)
        where = f"Chaplygin gas, {name}, ct = {_number(t)}"
        ck.isometry(f"{where}, near half", near)
        ck.isometry(f"{where}, far half", far)
        ck.join(f"{where}, the halves meet at the equator", near, 1.0, far, 1.0)
        ck.form(f"{where}, the sphere z = -a sqrt(1 - r^2)", near,
                lambda r, a=a: -a * np.sqrt(np.maximum(1 - r * r, 0)), size)
        ck.radius(f"{where}, the sphere rho = a r", near, lambda r, a=a: a * r, size)
        return eb.Surface([near, far], label=_label(t), time=round(t, 9) + 0.0)

    frames = [moment(t, a) for t, a in zip(times, radii)]
    fig = eb.movie_figure(frames, {"sheet": "cover"}, size, meridians=12)
    fig.legend("fill", "cover", "the half $r \\le \\ell$ the chart covers")
    fig.legend("line", "r", "$r = \\ell/2$ and $\\sqrt{3}\\,\\ell/2$")
    fig.legend("line", "r2", "the same circles of the far half")
    fig.legend("line", "chartedge", "the equator, $r = \\ell$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $30°$")
    return eb.view(which, f"A {name} closed universe", "$\\ell$", [frames[i] for i in at], fig.done(),
                   movie=eb.movie(frames, "$ct/\\ell$", [f.time for f in frames]),
                   settings="$n = 6$, $b = 1/5$, $k = 1/\\ell^2$, $\\ell = 1$.")


# ---------------------------------------------------------------- conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: flat_conformal(cf, ck, src) + closed_conformal(cf, ck, src)
    cf.CAPTIONS[(METRIC, "spherical")] = [
        "The flat universe, each point a 2-sphere, from the big bang to future infinity over the conformal time "
        "$2.942\\,\\ell$."]
    for vid, clock in (("scale_factor", "the scale factor $a$"), ("cosmic", "the proper time $t$"),
                       ("scalar_field", "the scalar field $\\psi$")):
        cf.CAPTIONS[(METRIC, vid)] = [
            f"The plane of {clock} and $x$ ($y = z = 0$) of the flat universe, from the big bang to future infinity."]
    cf.CAPTIONS[(METRIC, "recollapse")] = [
        "A closed universe that recollapses, each point a 2-sphere, over the conformal time $6.483$, longer than "
        "the $2\\pi$ of a light ray once round the space."]
    cf.CAPTIONS[(METRIC, "bounce")] = [
        "A closed universe that bounces, each point a 2-sphere, over the conformal time $3.573$, longer than the "
        "$\\pi$ of a light ray from $\\chi = 0$ to $\\chi = \\pi$."]


def flat_conformal(cf, ck, src):
    """The flat universe at b = 1, a^2(-d eta^2 + dl^2) with eta = eta_of(a) from 0 at the big bang to eta_end, so
    p, q = arctan(eta -+ r) bring it into the upper half of Minkowski's triangle, below the curve eta = eta_end,
    future infinity, which ends at i^0. The curved chart at k = 0 is its spherical chart. The published Kretschmann
    scalar is checked to diverge toward the big bang and to tend to de Sitter's 24 at future infinity."""
    PI = cf.PI
    end = eta_end()
    sph = cf.Plane(src, METRIC, "curved_scale_factor", ("a", "r"), cf.EQUATOR, OPENING)
    car = cf.Plane(src, METRIC, "scale_factor", ("a", "x"), LINE, FLAT)
    cos = cf.Plane(src, METRIC, "cosmic", ("t", "x"), LINE, FLAT6, functions={"a": "cg_a(t)"})
    sca = cf.Plane(src, METRIC, "scalar_field", ("\\psi", "x"), LINE, FLAT6)
    on_a = lambda a, x: cf.mink_pq(eta_of(a), x)  # noqa: E731
    on_t = lambda t, x: cf.mink_pq(eta_of(scale_of(t)), x)  # noqa: E731
    on_psi = lambda p, x: cf.mink_pq(eta_of(a_of_psi(p)), x)  # noqa: E731
    future = lambda u, x: (1, 0)  # noqa: E731
    ck.chart("Chaplygin gas, spherical", sph, on_a, ck.uniform(0.05, 6), ck.uniform(0.01, 6), future)
    ck.chart("Chaplygin gas, scale factor", car, on_a, ck.uniform(0.05, 6), ck.uniform(-6, 6), future)
    ck.chart("Chaplygin gas, cosmic time", cos, on_t, ck.uniform(0.02, 4), ck.uniform(-6, 6), future)
    ck.chart("Chaplygin gas, scalar field", sca, on_psi, ck.uniform(-2.5, -0.01), ck.uniform(-6, 6), future)
    a = ck.uniform(0.05, 6, 200)
    ck.limit("Chaplygin gas: a(t) inverts the closed form of t", scale_of(time_of(a)), a, 1e-10)
    ck.limit("Chaplygin gas: a^6 sinh^2(3 psi) = 1", a ** 6 * np.sinh(3 * psi_of(a)) ** 2, np.ones(200), 1e-10)
    ck.limit("Chaplygin gas: eta runs from 0 to 2.942468", [float(eta_of(1e-12)), float(eta_of(1e12))], [0, 2.94246819817], 1e-5)
    K = sph.kretschmann
    one = np.ones(1)
    ck.diverges("Chaplygin gas: K toward the big bang", K(0.01 * one, one), K(0.001 * one, one))
    ck.limit("Chaplygin gas: K tends to de Sitter's 24", K(100 * one, one), [24.0], 1e-6)
    views = []
    rr = cf.spread(0, np.inf, 600, 10)
    xx = cf.spread(-np.inf, np.inf, 1200, 10)
    top = 2 * math.atan(end)
    for vid, label, system, fmap, clocks, turn, text, half in (
            ("spherical", "Scale Factor, Spherical", "curved_scale_factor", on_a, (0.25, 0.5, 2, 4), TURN_A,
             "$a = 1/4$, $1/2$, $2$, and $4$", True),
            ("scale_factor", "Scale Factor", "scale_factor", on_a, (0.25, 0.5, 2, 4), TURN_A,
             "$a = 1/4$, $1/2$, $2$, and $4$", False),
            ("cosmic", "Cosmic Time", "cosmic", on_t, (0.1, 0.25, 1, 2), float(time_of(TURN_A)),
             "$ct/\\ell = 0.1$, $0.25$, $1$, and $2$", False),
            ("scalar_field", "Scalar Field", "scalar_field", on_psi, (-1.2, -0.8, -0.2, -0.05), TURN_PSI,
             "$\\psi = -1.2$, $-0.8$, $-0.2$, and $-0.05$", False)):
        box = [-0.35, PI + 0.35, -0.35, top + 0.35] if half else [-PI - 0.35, PI + 0.35, -0.6, top + 0.6]
        v = cf.View(vid, label, box, system)
        span = rr if half else xx
        p, q = cf.mink_pq(np.full_like(span, end), span)
        edge = np.column_stack([q - p, p + q])
        shape = [list(map(float, e)) for e in edge]
        shape = ([[0, 0]] + shape + [[PI, 0]]) if half else [[-PI, 0]] + shape + [[PI, 0]]
        v.fill("region", shape)
        v.fill("cover", shape)
        v.line("singular", [[[0 if half else -PI, 0], [PI, 0]]], zig=True)
        v.curve("scri", p, q)
        if half:
            v.line("centre", [[[0, 0], [0, top]]])
            v.label_xt([0, top / 2], "$r = 0$", "r", dx=-6)
            v.legend("centre", "$r = 0$")
        comoving = (0.5, 1, 2, 4) if half else (-4, -2, -1, 1, 2, 4)
        along = {"curved_scale_factor": np.geomspace(1e-6, 1e6, 600), "scale_factor": np.geomspace(1e-6, 1e6, 600),
                 "cosmic": np.geomspace(1e-9, 25, 600), "scalar_field": -np.geomspace(1e-6, 12, 600)[::-1]}[system]
        cf.grid(v, "r", lambda r, s, fmap=fmap: fmap(s, r), comoving, along)
        cf.grid(v, "t", fmap, clocks, span)
        cf.grid(v, "surface", fmap, (turn,), span)
        # The horizons of the observer at the middle: eta = |x| and eta_end - eta = |x|.
        half_turn = math.atan(end)
        for side in (1,) if half else (1, -1):
            v.line("past", [[[0, 0], [side * math.atan(2 * end), math.atan(2 * end)]]])
            v.line("horizon", [[[0, top], [side * 2 * half_turn, 0]]])
        ends = (PI,) if half else (PI, -PI)
        for X in ends:
            v.layers.append({"kind": "point", "class": "infinity", "at": [round(X, 4), 0.0]})
            v.label_xt([X, 0], "$i^0$", "l" if X > 0 else "r", dx=6 if X > 0 else -6)
        v.label_xt([0.6, float(np.interp(0.6, edge[:, 0], edge[:, 1]))], "$\\mathscr{I}^+$", "bl", dx=4, dy=-3)
        v.legend("scri", "future infinity $\\mathscr{I}^+$")
        v.legend("singular", "the big bang")
        v.legend("r", "comoving observers")
        v.legend("t", text)
        v.legend("surface", "the start of the acceleration, $a^6 = b/2$")
        v.legend("past", "particle horizon of $" + ("r" if half else "x") + " = 0$")
        v.legend("horizon", "event horizon of $" + ("r" if half else "x") + " = 0$")
        for m in cf.slices.moments(METRIC, "flat"):
            v.slice(m, [cf.mink_pq(np.full_like(span, float(eta_of(scale_of(m.time)))), span)])
        v.set(settings="$n = 6$, $b = 1$, " + ("$k = 0$, " if half else "") + "$\\ell = 1$, $p, q = \\arctan(\\eta \\mp "
              + ("r" if half else "x") + ")$, $\\eta = \\int c\\,dt/a$.")
        views.append(v)
    return views


def closed_conformal(cf, ck, src):
    """The closed universes at k = 1/l^2 and b = 1/5, a^2(-d tau^2 + dchi^2 + sin^2 chi dOmega^2) with r = sin chi,
    a^2 times the Einstein static universe, so p, q = (tau -+ chi)/2 draw the strip X = chi, T = tau. One universe
    runs over |tau| < 3.2416 between its singularities, the other over |tau| < 1.7866 between its infinities, where
    an affine length, the integral of a^2 d tau, diverges as a does. The chart covers the expanding half of each, out
    to the equator. The published Kretschmann scalar is checked to diverge toward a = 0 and to tend to 24 far out."""
    PI, HALF = cf.PI, cf.HALF
    plane = cf.Plane(src, METRIC, "curved_scale_factor", ("a", "r"), cf.EQUATOR, CLOSED)
    x1, x2 = turns()
    views = []
    K, one = plane.kretschmann, np.ones(1)
    ck.diverges("Chaplygin gas, closed: K toward a = 0", K(0.01 * one, 0.1 * one), K(0.001 * one, 0.1 * one))
    ck.limit("Chaplygin gas, closed: K tends to de Sitter's 24", K(100 * one, 0.1 * one), [24.0], 1e-6)
    for vid, label, lo, hi, grid, text, turn in (
            ("recollapse", "Closed, Recollapsing", 0.01, math.sqrt(x1) - 1e-4, (0.2, 0.4), "$a = 0.2$ and $0.4$",
             "the greatest radius, $0.457\\,\\ell$"),
            ("bounce", "Closed, Bouncing", math.sqrt(x2) + 1e-4, 6, (1.2, 2.0), "$a = 1.2$ and $2$",
             "the least radius, $0.937\\,\\ell$")):
        def fmap(a, r, vid=vid):
            tau, chi = closed_tau(vid, a), np.arcsin(np.asarray(r, dtype=float))
            return (tau - chi) / 2, (tau + chi) / 2
        ck.chart(f"Chaplygin gas, {vid}", plane, fmap, ck.uniform(lo, hi), ck.uniform(0.001, 0.999), lambda a, r: (1, 0))
        end = closed_span(vid)
        ck.limit(f"Chaplygin gas, {vid}: the conformal time of the caption", [2 * end], [6.483 if vid == "recollapse" else 3.573], 5e-4)
        rect = [[0, -end], [PI, -end], [PI, end], [0, end]]
        cover = [[0, -end], [HALF, -end], [HALF, 0], [0, 0]] if vid == "recollapse" else [[0, 0], [HALF, 0], [HALF, end], [0, end]]
        v = cf.View(vid, label, [-0.45, PI + 0.45, -end - 0.35, end + 0.35], "curved_scale_factor")
        v.fill("region", rect)
        v.fill("cover", cover)
        edges = [[[0, end], [PI, end]], [[0, -end], [PI, -end]]]
        if vid == "recollapse":
            v.line("singular", edges, zig=True)
            v.legend("singular", "the big bang and the big crunch")
        else:
            v.line("scri", edges)
            v.label_xt([HALF, end], "$\\mathscr{I}^+$", "b", dy=-5)
            v.label_xt([HALF, -end], "$\\mathscr{I}^-$", "t", dy=5)
            v.legend("scri", "past and future infinity")
        v.line("centre", [[[0, -end], [0, end]], [[PI, -end], [PI, end]]])
        v.line("surface", [[[0, 0], [PI, 0]]])
        v.line("t", [[[0, s * T], [PI, s * T]] for T in (abs(float(closed_tau(vid, a))) for a in grid) for s in (1, -1)])
        v.label_xt([0, -0.5 * end], "$\\chi = 0$", "r", "coord", dx=-6)
        v.label_xt([PI, -0.5 * end], "$\\chi = \\pi$", "l", "coord", dx=6)
        v.legend("cover", "covered by the chart, expanding")
        v.legend("t", text)
        v.legend("surface", turn)
        v.legend("centre", "an observer and the antipode")
        for m in cf.slices.moments(METRIC, vid):
            T = float(closed_tau(vid, closed_scale(vid, m.time)))
            T = abs(T) * (1 if m.time > 0 else -1)
            v.slice(m, xt=[[[0, T], [PI, T]]])
        v.set(settings="$n = 6$, $b = 1/5$, $k = 1/\\ell^2$, $\\ell = 1$, $X = \\chi$, $\\chi = \\arcsin r$, $T = \\int c\\,dt/a$.")
        views.append(v)
    return views


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def curvature(cv, ck, src):
    """Both scalars of the scale factor chart at n = 6, b = l = 1, against a from 1/4 to 4: R = 3(F + 3/F) and
    K = 3(5F^2 - 6 + 9/F^2) with F = sqrt(1 + 1/a^6), which depend on a alone, so a line plot shows their whole
    variation. R is least, 6 sqrt 3, at F = sqrt 3, which is a^6 = 1/2, where the expansion starts to accelerate,
    and K is least, 3(6 sqrt 5 - 6), at F^2 = 3/sqrt 5; both diverge toward the big bang, K as 15/a^6 and R as
    3/a^3, and tend to de Sitter's 24 and 12."""
    name = METRIC
    params = {"n": 6.0, "b": 1.0, "ell": 1.0}
    x_axis = cv.axis("$a$", 0.25, 4)
    scales = {"K": {"kind": "log", "from": 10.0, "to": 1e5}, "R": {"kind": "log", "from": 5.0, "to": 500.0}}
    scales["R"] = {"kind": "log", "from": 1.0, "to": 1e3}
    panels = [{"id": f, "name": f"${f}\\ell^{p}$", "aspect": 2, "scale": scales[f], "ticks": cv.value_ticks(scales[f])}
              for f, p in (("K", 4), ("R", 2))]
    cv.shape_checks(ck, name, [p["aspect"] for p in panels])
    K = cv.Published(src, name, "scale_factor", "kretschmann", ["a"], list(params))
    R = cv.Published(src, name, "scale_factor", "ricci_scalar", ["a"], list(params))
    a = np.linspace(0.25, 4, cv.SAMPLES)
    F = np.sqrt(1 + a ** -6)
    k, r = K(a, 6.0, 1.0, 1.0), R(a, 6.0, 1.0, 1.0)
    ck(f"{name} R is 3(F + 3/F)", np.allclose(r, 3 * (F + 3 / F), rtol=1e-12))
    ck(f"{name} K is 3(5F^2 - 6 + 9/F^2)", np.allclose(k, 3 * (5 * F ** 2 - 6 + 9 / F ** 2), rtol=1e-12))
    ck(f"{name} R is least at a^6 = 1/2, where it is 6 sqrt 3",
       abs(a[np.argmin(r)] - TURN_A) < 2 * (a[1] - a[0]) and abs(float(R(TURN_A, 6.0, 1.0, 1.0)) - 6 * math.sqrt(3)) < 1e-12)
    low = (3 / math.sqrt(5) - 1) ** (-1 / 6)
    ck(f"{name} K is least at F^2 = 3/sqrt 5, where it is 18(sqrt 5 - 1)",
       abs(a[np.argmin(k)] - low) < 2 * (a[1] - a[0]) and abs(float(K(low, 6.0, 1.0, 1.0)) - 18 * (math.sqrt(5) - 1)) < 1e-11)
    ck(f"{name} K goes as 15/a^6 and R as 3/a^3 toward the big bang",
       abs(float(K(1e-3, 6.0, 1.0, 1.0)) * 1e-18 / 15 - 1) < 1e-6 and abs(float(R(1e-3, 6.0, 1.0, 1.0)) * 1e-9 / 3 - 1) < 1e-6)
    ck(f"{name} R and K tend to de Sitter's 12 and 24 far out",
       abs(float(R(1e3, 6.0, 1.0, 1.0)) - 12) < 1e-9 and abs(float(K(1e3, 6.0, 1.0, 1.0)) - 24) < 1e-9)
    ck(f"{name} both scalars stay within their axes",
       np.min(k) > scales["K"]["from"] and np.max(k) < scales["K"]["to"] and np.min(r) > scales["R"]["from"]
       and np.max(r) < scales["R"]["to"], f"K {np.min(k):.4g} to {np.max(k):.4g}, R {np.min(r):.4g} to {np.max(r):.4g}")
    curves = (cv.line_curves(ck, name, "K", "K", K, "a", x_axis, scales["K"], cv.PLOT_W / 2, params)
              + cv.line_curves(ck, name, "R", "R", R, "a", x_axis, scales["R"], cv.PLOT_W / 2, params))
    return [{
        "id": "flat", "label": "flat universe", "kind": "line", "x": x_axis, "panels": panels, "curves": curves, "marks": [],
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the flat universe of the Chaplygin gas against the "
                    "scale factor, both infinite at the big bang and tending to de Sitter space's $24/\\ell^4$ and "
                    "$12/\\ell^2$; $R$ is least, $6\\sqrt{3}/\\ell^2$, at $a^6 = b/2$, when the expansion starts to accelerate."],
        "ricci_sentences": [],
        "settings": "$n = 6$, $b = 1$, $\\ell = 1$.", "clip": "Log scales.",
        "per_scalar": cv.scalar_clips("Log scale.", "Log scale."),
    }]
