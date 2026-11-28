"""The drawings of the big crunch in anti-de Sitter space, every one at z_0 = 1.

The metric is (1 - h^2) times that of anti-de Sitter space of radius L, with

    1/h = cosh z_0 + X_0 sinh z_0,   X_0 = cos(ct/L)/cos(psi) = (1 - UV)/(1 + UV),

so light moves as it does in anti-de Sitter space, at 45 degrees in the global t and psi, the moments of
the open universe are the surfaces X_0 = cos(eta), and the crunch h = 1 is X_0 = -tanh(z_0/2), the curve
cos(ct/L) = -tanh(z_0/2) cos(psi). It meets the boundary psi = pi/2 at ct/L = pi/2 and the centre at
arccos(-tanh(z_0/2)), 2.05 at z_0 = 1.

The conformal diagram is the global strip itself, X = psi and T = ct/L. The embedding diagram draws the
moment t = 0, whose circles have the radius rho = L sqrt(1 - h^2) tan(psi), and the moments of the open
universe, hyperbolic planes of radius a = L sqrt(1 - h^2) sin(eta). On the first, in the proper distance
s, d rho/ds = (A^2 + AB + B^2 - 1)/(A + B) in the A and B of the chart outside the light cone, which is 1
at the centre, where A = B = 1, and above 1 out of it, since
A^2 + AB + B^2 - 1 - A - B = A(A - 1) + B(B - 1) + (AB - 1) > 0. So both are drawn in three dimensional
Minkowski space. ads_big_crunch.md beside this file records each choice.
"""
import math

import numpy as np

METRIC = "ads_big_crunch"
Z0 = 1.0
COSH, SINH, TH = math.cosh(Z0), math.sinh(Z0), math.tanh(Z0 / 2)
G0 = math.exp(-Z0)
ETA_C = math.acos(-TH)
HALF = math.pi / 2
P = {"z_0": 1, "L": 1}
NULL_P = {"g_0": "exp(-1)", "L": 1}
HALF_P = {"a": "cosh(1)", "b": 1, "L": 1}
ELL = SINH                                       # sqrt(a^2 - b^2) of the half space at b = 1
EQUATOR = {"theta": "pi/2", "phi": "0"}
SETTINGS = "$z_0 = 1$."
LIGHT = "the light cone of the centre at $t = 0$"
INSTANTON = "Positive definite: no nonzero null tangent or causal boundary."


def h_of(X0):
    """h = 1/(cosh z_0 + X_0 sinh z_0)."""
    return 1 / (COSH + np.asarray(X0, dtype=float) * SINH)


def scale_factor(eta):
    """The scale factor a/L = sqrt(1 - h^2) sin(eta) of the open universe."""
    eta = np.asarray(eta, dtype=float)
    return np.sqrt(np.maximum(1 - h_of(np.cos(eta)) ** 2, 0.0)) * np.sin(eta)


def circle_radius(psi):
    """The radius of the circle at psi on the moment t = 0, L = 1."""
    psi = np.asarray(psi, dtype=float)
    return np.sqrt(1 - h_of(1 / np.cos(psi)) ** 2) * np.tan(psi)


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    nr.NOT_DRAWN[(METRIC, "instanton")] = INSTANTON
    glob = "cos(t) + tanh(Rational(1, 2))*cos(psi)"
    opened = "cos(eta) + tanh(Rational(1, 2))"
    nulls = "(1 + U*V)*(1 - exp(-1)*U*V)"
    half = "(zeta + cosh(1) - 1)**2 + 2*(cosh(1) - 1) - t**2"
    cone = (("event", {"x0": "0", "r": "0"}, "both", LIGHT),)
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "global", "through", "through the centre", ("t", "\\psi"), (0, HALF, -2.2, 2.2),
                   "$\\psi$", "$ct/L$", P, EQUATOR, mirror=True, families=nr.SIDEWAYS, cones=(4, 9),
                   where=glob, singular_zero=glob, marked=cone),
        nr.Diagram(METRIC, "outside", "radial", "$\\tau$ and $z$", ("\\tau", "z"), (0, 2, -1, 1), "$z$", "$\\tau$",
                   P, EQUATOR, tau="tau", where="z", where_is_infinity=True),
        nr.Diagram(METRIC, "open", "radial", "$\\eta$ and $\\chi$", ("\\eta", "\\chi"), (0, 2.25, 0, 2.25), "$\\chi$",
                   "$\\eta$", P, EQUATOR, tau="eta", where=opened, singular_zero=opened),
        nr.Diagram(METRIC, "open_conformal", "radial", "$w$ and $\\chi$", ("w", "\\chi"), (0, 3, -2.6, 0.8),
                   "$\\chi$", "$-w$", P, EQUATOR, to_display=((0, 1), (-1, 0)), tau="-w",
                   where="w + Rational(1, 2)", singular_zero="w + Rational(1, 2)"),
        nr.Diagram(METRIC, "null", "plane", "$U$ and $V$", ("U", "V"), (0, 2.4, -2.1, 2.1), "$(V - U)/2$",
                   "$(U + V)/2$", NULL_P, EQUATOR, to_display=nr.NULL_TO_TR, tau="U + V", families=nr.SIDEWAYS,
                   where=nulls, singular_zero="1 - exp(-1)*U*V", marked=cone),
        nr.Diagram(METRIC, "half_space", "radial", "$t$ and $\\zeta$", ("t", "\\zeta"), (0, 3, -2.5, 2.5),
                   "$\\zeta/b$", "$ct/b$", HALF_P, {"x": "0", "y": "0"}, families=nr.SIDEWAYS,
                   where=half, singular_zero=half, marked=(("event", {"x0": "0", "r": "sinh(1)"}, "both", LIGHT),)),
    ])
    sphere = "each point in the diagram a 2-sphere"
    nr.CAPTIONS.update({
        (METRIC, "global", "through"): [
            "The plane of $t$ and $\\psi$ ($\\theta = \\pi/2$, $\\phi = 0$, $z_0 = 1$) through the centre, " + sphere
            + ", between the big bang and the crunch. The crunch meets the boundary $\\psi = \\pi/2$ at "
            "$ct = \\pi L/2$ and the centre at $ct = 2.05\\,L$."],
        (METRIC, "outside", "radial"): [
            "The plane of $\\tau$ and $z$ ($\\theta = \\pi/2$, $\\phi = 0$, $z_0 = 1$) outside the light cone, " + sphere
            + ". The boundary is $z = 0$, and the light cone lies at $z \\to \\infty$."],
        (METRIC, "open", "radial"): [
            "The plane of $\\eta$ and $\\chi$ ($\\theta = \\pi/2$, $\\phi = 0$, $z_0 = 1$) of the open universe, " + sphere
            + ", from the light cone $\\eta = 0$ to the crunch at $\\eta = 2.05$."],
        (METRIC, "open_conformal", "radial"): [
            "The plane of $w$ and $\\chi$ ($\\theta = \\pi/2$, $\\phi = 0$, $z_0 = 1$) of the open universe, " + sphere
            + ", with $-w$ upward. The crunch is $w = -1/2$."],
        (METRIC, "null", "plane"): [
            "The plane of $U$ and $V$ ($\\theta = \\pi/2$, $\\phi = 0$, $g_0 = 1/e$), " + sphere + ", with the centre "
            "$U = V$ on the left. The boundary is $UV = -1$, and the crunch and the big bang are $UV = e$."],
        (METRIC, "half_space", "radial"): [
            "The plane of $t$ and $\\zeta$ ($x = y = 0$, $z_0 = 1$). The boundary is $\\zeta = 0$, where the crunch arrives at "
            "$ct = 1.18\\,b$."],
    })
    nr.CLOSED_FORMS.update({
        (METRIC, "global", "through"): (lambda t, r: t + r, lambda t, r: t - r, None),
        (METRIC, "outside", "radial"): (lambda t, r: t + r, lambda t, r: t - r, None),
        (METRIC, "open", "radial"): (lambda t, r: np.log(np.tan(t / 2)) + r, lambda t, r: np.log(np.tan(t / 2)) - r, None),
        (METRIC, "open_conformal", "radial"): (lambda t, r: r - t, lambda t, r: r + t, None),
        (METRIC, "null", "plane"): (lambda u, v: v, lambda u, v: u, None),
        (METRIC, "half_space", "radial"): (lambda t, r: t + r, lambda t, r: t - r, None),
    })


# ---------------------------------------------------------------- slices of the embedding's moments

def null_pair(eta, chi):
    """U and V inside the light cone."""
    return math.tan(eta / 2) * np.exp(-chi), math.tan(eta / 2) * np.exp(chi)


def register_slices(sl):
    for key in (("global", "through"), ("outside", "radial"), ("open", "radial"), ("open_conformal", "radial"),
                ("null", "plane"), ("half_space", "radial")):
        sl.FLAT[(METRIC, *key)] = lambda system=key[0]: slice_marks(sl, system)
    sl.FLAT_METRICS.add(METRIC)


def slice_marks(sl, system):
    """The moment t = 0 and the moments of the open universe on the plane of each chart: t = 0 along the same psi,
    along tau = 0 at z = artanh(cos psi), since sinh z tan psi = 1, along U = -V, and along t = 0 of the half
    space, on both sides of its centre at zeta = sqrt(a^2 - b^2); and eta constant where X_0 = cos(eta)."""
    rest, = sl.moments(METRIC, "rest")
    top = rest.reach("global", "\\psi")[1]
    marks = []
    if system == "global":
        marks.append(sl.Mark(rest, sl.across(0.0, 0.0, top)))
    elif system == "outside":
        marks.append(sl.Mark(rest, [np.column_stack([[0.0, 0.0], [math.asinh(1 / math.tan(top)), 1e3]])]))
    elif system == "null":
        V = math.tan(top / 2)
        marks.append(sl.Mark(rest, [np.column_stack([[0.0, -V], [0.0, V]])]))
    elif system == "half_space":
        # X_3 = +- tan(psi) and X_0 = 1/cos(psi) at t = 0, with zeta = ell/(X_0 - X_3).
        ends = [ELL / (1 / math.cos(top) + s * math.tan(top)) for s in (1, -1)]
        marks.append(sl.Mark(rest, [np.column_stack([[0.0, 0.0], ends])]))
    if system == "outside":
        return marks
    for m in sl.moments(METRIC, "universe"):
        eta, far = m.time, m.reach("open", "\\chi")[1]
        chi = np.linspace(0.0, far, 401)
        if system == "open":
            lines = sl.along(eta, 0.0, far)
        elif system == "open_conformal":
            lines = sl.along(-math.log(math.tan(eta / 2)), 0.0, far)
        elif system == "null":
            U, V = null_pair(eta, chi)
            lines = [np.column_stack([U, V])]
        elif system == "global":
            U, V = null_pair(eta, chi)
            one = np.column_stack([np.arctan(V) + np.arctan(U), np.arctan(V) - np.arctan(U)])
            lines = [np.vstack([one[::-1] * [1, -1], one[1:]])]
        else:
            both = np.concatenate([-chi[::-1], chi[1:]])
            zeta = ELL / (math.cos(eta) - math.sin(eta) * np.sinh(both))
            time = zeta * math.sin(eta) * np.cosh(both)
            keep = zeta > 0
            lines = [np.column_stack([time[keep], zeta[keep]])]
        marks.append(sl.Mark(m, lines))
    return marks


# ---------------------------------------------------------------- the embedding diagrams

REST_TOP = 1.2
UNIVERSE_KEYS = (0.2, 0.8, 1.4, 2.0)
UNIVERSE_STEP = 0.05
UNIVERSE_TOP = 2.5


def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "rest")] = [
        "The equator ($\\theta = \\pi/2$) of the moment $t = 0$, at rest, in Minkowski space, out to $\\psi = 1.2$. It is level "
        "at the centre and nears a light cone toward the boundary."]
    em.CAPTIONS[(METRIC, "universe")] = [
        "The equator ($\\theta = \\pi/2$) of the open universe from $\\eta = 0.2$ to $2$, just before the crunch at "
        "$\\eta = 2.05$, each moment a hyperbolic plane of radius $a$ in Minkowski space. The radius is greatest, "
        "$a = 0.81\\,L$, at $\\eta = 1.32$."]


def chart_h(nr, system, where):
    """The chart's own h at z_0 = L = c = 1 and the given values of its coordinates."""
    _, _, reader = nr.load(METRIC, system)
    value = reader.held[reader.parameters["h"]]
    plain = {reader._plain(n): s for n, s in reader.symbol.items()}
    at = {plain[k]: v for k, v in where.items()}
    at.update({reader.parameters["z_0"]: 1, reader.parameters["L"]: 1, reader.c: 1})
    return float(value.subs(at))


def embedding_views(ck, src, em):
    at = {"t": 0, "theta": "pi/2"}
    name = "AdS big crunch, the moment t = 0"
    # z_0 = 1 in floating point, so that no hyperbolic function of 1 is left for sympy to simplify; h on the open
    # universe's slices is told in numbers, and checked against the chart's own.
    told = {**P, "z_0": "1.0"}
    sl = em.Slice(src, METRIC, "global", "\\psi", "\\phi", at, told, space="minkowski")
    flat = em.Slice(src, METRIC, "global", "\\psi", "\\phi", at, told)
    for eta in (0.2, 1.4, 2.0):
        ck.add(f"AdS big crunch: h of the open universe at eta = {eta}",
               abs(chart_h(em.nr, "open", {"eta": eta}) - float(h_of(math.cos(eta)))), 1e-12)
    size = 2 * float(circle_radius(REST_TOP))
    rings = (0.3, 0.6, 0.9)
    sheet = em.Piece("sheet", "sheet", sl, 0.0, REST_TOP, 0.0, 1,
                     (("axis", "the centre $\\psi = 0$"), ("edge", "the sheet runs on toward a light cone, to $\\psi \\to \\pi/2$")),
                     [(x, "r", None) for x in rings] + [(REST_TOP, "r", None)], size)
    ck.isometry(name, sheet)
    ck.radius(f"{name}, rho = L sqrt(1 - h^2) tan psi", sheet, circle_radius, size)
    ck.stops(f"{name}, in flat space", flat, np.linspace(1e-3, 1.5, 400))
    psi = np.linspace(0.05, 1.5, 200)
    z = np.arcsinh(1 / np.tan(psi))
    A, B = 1 / np.tanh(z), 1 / np.tanh(z + Z0)
    step = 1e-6
    slope = (circle_radius(psi + step) - circle_radius(psi - step)) / (2 * step) * np.cos(psi) / np.sqrt(
        1 - h_of(1 / np.cos(psi)) ** 2)
    ck.add(f"{name}: d rho/ds = (A^2 + AB + B^2 - 1)/(A + B)",
           float(np.max(np.abs(slope / ((A * A + A * B + B * B - 1) / (A + B)) - 1))), 1e-7)
    ck.add(f"{name}: every circle grows faster than the distance out to it", float(max(0.0, np.max(1 - slope))), 0.0)
    surface = em.Surface([sheet])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *sheet.at(REST_TOP), "$\\psi = 1.2$")
    fig.legend("fill", "cover", "the moment $t = 0$")
    fig.legend("line", "r", "$\\psi$ constant, every $0.3$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    lengths = "Every length is measured with $dX^2 + dY^2 - dZ^2$."
    views = [em.view("rest", "The moment at rest", "$L$", [surface], fig.done(), settings=SETTINGS + " " + lengths,
                     stops=["Every circle grows faster than the distance out to it, so no surface of revolution in flat "
                            "space has this geometry; one in Minkowski space does."])]

    size = 2 * UNIVERSE_TOP
    chis = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0)

    def moment(eta):
        a = float(scale_factor(eta))
        fixed_at = {"eta": repr(eta), "theta": "pi/2"}
        told = {"h": repr(float(h_of(math.cos(eta))))}
        one = em.Slice(src, METRIC, "open", "\\chi", "\\phi", fixed_at, P, functions=told, space="minkowski")
        hi = math.asinh(UNIVERSE_TOP / a)
        piece = em.Piece("sheet", "sheet", one, 0.0, hi, a, 1,
                         (("axis", "the comoving world line $\\chi = 0$"),
                          ("edge", "the sheet runs on, to $\\chi \\to \\infty$")),
                         [(x, "r", None) for x in chis if x < hi], size)
        where = f"AdS big crunch, the open universe at eta = {eta:.2f}"
        ck.stops(f"{where}, in flat space", em.Slice(src, METRIC, "open", "\\chi", "\\phi", fixed_at, P, functions=told),
                 np.linspace(1e-3, 20, 200))
        ck.isometry(f"{where}, the sheet", piece)
        ck.form(f"{where}, the hyperboloid Z = a cosh chi", piece, lambda x: a * np.cosh(x), size)
        ck.radius(f"{where}, rho = a sinh chi", piece, lambda x: a * np.sinh(x), size)
        return em.Surface([piece], label=f"$\\eta = {eta:.2f}$", time=eta)

    times, keys = em.movie_values(list(UNIVERSE_KEYS), UNIVERSE_STEP)
    frames = [moment(t) for t in times]
    fig = em.movie_figure(frames, {"sheet": "cover"}, size, meridians=12)
    fig.legend("fill", "cover", "the equator of the moment")
    fig.legend("line", "r", "$\\chi$ constant, every $1/2$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $30°$")
    fine = np.linspace(0.01, ETA_C - 1e-9, 400001)
    a = scale_factor(fine)
    ck.add("AdS big crunch: the open universe is widest, a = 0.81 L, at eta = 1.32",
           max(abs(round(float(a.max()), 2) - 0.81), abs(round(float(fine[a.argmax()]), 2) - 1.32)), 1e-9)
    ck.add("AdS big crunch: the scale factor vanishes at the crunch, eta = 2.05",
           max(float(scale_factor(ETA_C)), abs(round(ETA_C, 2) - 2.05)), 1e-7)
    views.append(em.view("universe", "The open universe", "$L$", [frames[i] for i in keys], fig.done(),
                         movie=em.movie(frames, "$\\eta$", times, turns=False), settings=SETTINGS + " " + lengths,
                         stops=["Every circle grows faster than the distance out to it, so no surface of revolution in flat "
                                "space has this geometry; one in Minkowski space does."]))
    return views


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    sphere = "each point in the diagram a 2-sphere"
    cf.CAPTIONS[(METRIC, "whole")] = [
        "The spacetime from the big bang to the crunch, " + sphere + ", with light at 45°. The crunch runs from the "
        "boundary at $ct = \\pi L/2$ to the centre at $ct = 2.05\\,L$."]
    cf.CAPTIONS[(METRIC, "outside")] = [
        "The region outside the light cone of the centre, " + sphere + ", with the de Sitter spaces of constant $z$."]
    for view in ("open", "open_conformal"):
        cf.CAPTIONS[(METRIC, view)] = [
            "The open universe inside the future light cone of the centre, " + sphere + ", from the light cone to the crunch."]


def conformal_views(ck, src, cf):
    name = "AdS big crunch"

    class Plane(cf.Plane):
        """A plane whose values are left as they stand once h, A, and B are written out: simplifying them with
        cosh(1) and sinh(1) among them runs for minutes and changes no digit that matters here."""

        def prep(self, expr, limit=True):
            return expr.subs(self.reader.held).doit().subs(self.subs).subs(self.fixed)

    glob = Plane(src, METRIC, "global", ("t", "\\psi"), EQUATOR, P)
    outside = Plane(src, METRIC, "outside", ("\\tau", "z"), EQUATOR, P)
    opened = Plane(src, METRIC, "open", ("\\eta", "\\chi"), EQUATOR, P)
    conformal = Plane(src, METRIC, "open_conformal", ("w", "\\chi"), EQUATOR, P)
    null = Plane(src, METRIC, "null", ("U", "V"), EQUATOR, NULL_P)

    def G(t, psi):
        t, psi = np.asarray(t, dtype=float), np.asarray(psi, dtype=float)
        return (t - psi) / 2, (t + psi) / 2

    def E(tau, z):
        tau, z = np.asarray(tau, dtype=float), np.asarray(z, dtype=float)
        return -np.arctan(np.exp(-tau - z)), np.arctan(np.exp(tau - z))

    def O(eta, chi):
        k = np.tan(np.asarray(eta, dtype=float) / 2)
        chi = np.asarray(chi, dtype=float)
        return np.arctan(k * np.exp(-chi)), np.arctan(k * np.exp(chi))

    def W(w, chi):
        w, chi = np.asarray(w, dtype=float), np.asarray(chi, dtype=float)
        return np.arctan(np.exp(-w - chi)), np.arctan(np.exp(-w + chi))

    def N(U, V):
        return np.arctan(np.asarray(U, dtype=float)), np.arctan(np.asarray(V, dtype=float))

    psi = ck.uniform(0.01, 1.5, 300)
    end = np.arccos(-TH * np.cos(psi))
    ck.chart(f"{name}, the global chart", glob, G, end * ck.uniform(-0.98, 0.98, 300), psi, lambda t, x: (1, 0))
    ck.chart(f"{name}, outside the light cone", outside, E, ck.uniform(-4, 4, 300), ck.uniform(0.05, 4, 300), lambda t, x: (1, 0))
    ck.chart(f"{name}, the open universe", opened, O, ck.uniform(0.05, ETA_C - 0.02, 300), ck.uniform(0.01, 4, 300),
             lambda t, x: (1, 0))
    ck.chart(f"{name}, the open universe in conformal time", conformal, W, ck.uniform(-0.48, 4, 300),
             ck.uniform(0.01, 4, 300), lambda t, x: (-1, 0))
    U = ck.uniform(-0.9, 0.9, 300)
    V = U + ck.uniform(0.02, 0.9, 300)
    ck.chart(f"{name}, the null chart", null, N, U, V, lambda u, v: (1, 1))
    ck.limit(f"{name}: z -> 0 lands on the boundary X = pi/2",
             np.subtract(*E(np.array([-2.0, 0.0, 2.0]), np.full(3, 1e-12))[::-1]), [HALF] * 3, 1e-9)
    ck.limit(f"{name}: the crunch w = -z_0/2 is the curve cos T = -tanh(z_0/2) cos X",
             [math.cos(sum(W(-Z0 / 2, c))) + TH * math.cos(W(-Z0 / 2, c)[1] - W(-Z0 / 2, c)[0]) for c in (0.0, 0.7, 2.0)],
             [0.0] * 3, 1e-12)
    ck.diverges(f"{name}: the Kretschmann scalar diverges at the crunch",
                opened.kretschmann(ETA_C - 1e-2, 1.0), opened.kretschmann(ETA_C - 1e-3, 1.0))
    ck.finite(f"{name}: the Kretschmann scalar is finite at the light cone",
              opened.kretschmann(np.full(5, 1e-6), np.linspace(0.1, 2, 5)))

    X = np.linspace(0.0, HALF, 401)
    top = np.arccos(-TH * np.cos(X))
    crunch = np.column_stack([X, top]).tolist()
    bang = np.column_stack([X, -top]).tolist()
    region = crunch + bang[::-1]
    diamond = [[0, 0], [HALF, HALF], [HALF, -HALF]]
    future = [[0, 0], [HALF, HALF]] + crunch[::-1]
    box = [-0.75, HALF + 0.75, -2.45, 2.45]
    rest, = cf.slices.moments(METRIC, "rest")
    reach = rest.reach("global", "\\psi")[1]
    moments = cf.slices.moments(METRIC, "universe")
    views = []
    for vid, label, system, cover, words in (
            ("whole", "The whole spacetime", None, region, "the spacetime"),
            ("outside", "Outside the light cone", "outside", diamond, "the region $\\tau$ and $z$ cover"),
            ("open", "The open universe", "open", future, "the open universe, which $\\eta$ and $\\chi$ cover"),
            ("open_conformal", "The open universe", "open_conformal", future, "the open universe, which $w$ and $\\chi$ cover")):
        v = cf.View(vid, label, box, system) if system else cf.View(vid, label, box)
        v.fill("region", region)
        v.fill("cover", cover)
        if vid == "whole":
            for s in (0.4, 0.8, 1.2):
                stop = math.acos(-TH * math.cos(s))
                v.curve("r", *G(np.linspace(-stop, stop, 200), np.full(200, s)))
            for s in (-1.8, -1.2, -0.6, 0.0, 0.6, 1.2, 1.8):
                start = 0.0 if abs(s) <= HALF else math.acos(-math.cos(s) / TH)
                across = np.linspace(0.0, HALF if abs(s) <= HALF else start, 200)
                v.curve("t", *G(np.full(200, s), across))
        elif vid == "outside":
            tau = cf.spread(-np.inf, np.inf, 500, 12)
            for z in (0.25, 0.5, 1.0, 2.0):
                v.curve("r", *E(tau, np.full_like(tau, z)))
            z = cf.spread(0.0, np.inf, 500, 12)
            for s in (-1.5, -0.7, 0.0, 0.7, 1.5):
                v.curve("t", *E(np.full_like(z, s), z))
        else:
            chi = np.linspace(0.0, 14.0, 900)
            etas = ((0.5, 1.0, 1.5, 1.85) if vid == "open"
                    else tuple(2 * math.atan(math.exp(-w)) for w in (2.0, 1.0, 0.5, 0.0, -0.25)))
            for eta in etas:
                v.curve("t", *O(np.full_like(chi, eta), chi))
            eta = np.linspace(1e-6, ETA_C, 600)
            for c in (0.5, 1.0, 2.0):
                v.curve("r", *O(eta, np.full_like(eta, c)))
        v.line("event", [[[0, 0], [HALF, HALF]], [[0, 0], [HALF, -HALF]]])
        v.line("centre", [[[0, -ETA_C], [0, ETA_C]]])
        v.line("boundary", [[[HALF, -HALF], [HALF, HALF]]])
        v.line("singular", [crunch, bang], zig=True)
        v.label_xt([0, -0.9], "$\\psi = 0$", "r", "small", dx=-6)
        v.label_xt([HALF, -0.7], "$\\psi = \\pi/2$", "l", "small", dx=6)
        v.label_xt([0.35, ETA_C + 0.06], "the crunch", "b", "small", dy=-8)
        v.label_xt([0.35, -ETA_C - 0.06], "the big bang", "t", "small", dy=8)
        v.legend("cover", words)
        if vid == "whole":
            v.legend("r", "$\\psi$ constant")
            v.legend("t", "$t$ constant")
        elif vid == "outside":
            v.legend("r", "$z$ constant")
            v.legend("t", "$\\tau$ constant")
        else:
            v.legend("r", "$\\chi$ constant")
            v.legend("t", "$\\eta$ constant" if vid == "open" else "$w$ constant")
        v.legend("event", "the light cone of the centre")
        v.legend("centre", "the centre")
        v.legend("boundary", "the boundary")
        v.legend("singular", "the crunch and the big bang")
        along = np.linspace(0.0, reach, 200)
        v.slice(rest, [G(np.zeros_like(along), along)])
        for m in moments:
            chi = np.linspace(0.0, m.reach("open", "\\chi")[1], 400)
            v.slice(m, [O(np.full_like(chi, m.time), chi)])
        v.set(settings=SETTINGS)
        views.append(v)
    return views


# ---------------------------------------------------------------- the curvature figure
#
# The stored scalars of the open universe against eta, from the light cone to the crunch, and of the chart
# outside the light cone against z. With v = coth(z_0) on the light cone, K = 24 v^2/L^4 and R = -12 v/L^2
# there; toward the boundary K = 24/L^4 and R = -12/L^2, anti-de Sitter space's.

CONE_K, CONE_R = 24 / math.tanh(Z0) ** 2, -12 / math.tanh(Z0)


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    params = {"z_0": 1.0, "L": 1.0}
    names, values = list(params), list(params.values())
    name = "AdS big crunch"

    def published(system, coordinate):
        return (cv.Published(src, METRIC, system, "kretschmann", [coordinate], names),
                cv.Published(src, METRIC, system, "ricci_scalar", [coordinate], names))

    def panels(K_scale, R_scale):
        return [{"id": "K", "name": "$K\\,L^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
                {"id": "R", "name": "$R\\,L^2$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]

    views = []
    Ko, Ro = published("open", "eta")
    x_axis = cv.axis("$\\eta$", 0.0, 2.1)
    K_scale = {"kind": "log", "from": 1e1, "to": 1e8}
    R_scale = {"kind": "symlog", "linear": 1.0, "from": -1e5, "to": 0.0}
    drawn = panels(K_scale, R_scale)
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in drawn])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in drawn}
    within = [0.0, ETA_C]
    curves = (cv.line_curves(ck, METRIC, "K", "K", Ko, "eta", x_axis, K_scale, height["K"], params, within)
              + cv.line_curves(ck, METRIC, "R", "R", Ro, "eta", x_axis, R_scale, height["R"], params, within))
    near = np.array([1e-4])
    ck(f"{name}: on the light cone K = 24 coth^2 z_0/L^4 and R = -12 coth z_0/L^2",
       abs(float(Ko(near, *values)[0]) / CONE_K - 1) < 1e-6 and abs(float(Ro(near, *values)[0]) / CONE_R - 1) < 1e-6)
    eta = np.linspace(0.01, ETA_C - 1e-4, 2000)
    ck(f"{name}: K grows and R falls from the light cone to the crunch",
       bool(np.all(np.diff(Ko(eta, *values)) > 0) and np.all(np.diff(Ro(eta, *values)) < 0)))
    # With the scale factor a ~ s^(1/3) at the proper time s before the crunch, R s^2 -> -2/3 and K s^4 -> 20/27:
    # the curvature of a universe of p = rho c^2, checked through s from the numbers.
    gap = 1e-5
    s = 2 / 3 * math.sqrt(2 * SINH * math.sin(ETA_C)) * gap ** 1.5
    ck(f"{name}: K s^4 tends to 20/27 and R s^2 to -2/3 at the crunch",
       abs(float(Ko(np.array([ETA_C - gap]), *values)[0]) * s ** 4 * 27 / 20 - 1) < 1e-3
       and abs(float(Ro(np.array([ETA_C - gap]), *values)[0]) * s ** 2 * 3 / 2 + 1) < 1e-3)
    views.append({
        "id": "open", "label": "The open universe", "kind": "line", "system": "open", "x": x_axis, "panels": drawn,
        "curves": curves, "marks": [], "legend": [["line", "K", "$K$"], ["line", "R", "$R$"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the open universe ($z_0 = 1$) against $\\eta$. "
                    "The Kretschmann scalar grows without bound from $41.4/L^4$ on the light cone to the crunch at $\\eta = 2.05$.",
                    "The Ricci scalar falls without bound from $-15.8/L^2$."],
        "ricci_sentences": [[1, 0]],
        "per_scalar": cv.scalar_clips("Logarithmic, $10$ to $10^8$.", "Signed logarithmic, $-10^5$ to $0$."),
        "settings": SETTINGS, "clip": "Logarithmic $K$ and signed logarithmic $R$."})

    Kz, Rz = published("outside", "z")
    x_axis = cv.axis("$z$", 0.0, 3.0)
    beside = [1e-3, 3.0]                      # from beside the boundary z = 0, where coth z has no value
    K_scale = {"kind": "linear", "from": 0.0, "to": 50.0}
    R_scale = {"kind": "linear", "from": -20.0, "to": 0.0}
    drawn = panels(K_scale, R_scale)
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in drawn}
    curves = (cv.line_curves(ck, METRIC, "K", "K", Kz, "z", x_axis, K_scale, height["K"], params, beside)
              + cv.line_curves(ck, METRIC, "R", "R", Rz, "z", x_axis, R_scale, height["R"], params, beside))
    ends = np.array([1e-3, 12.0])
    ck(f"{name}: outside the light cone K runs from 24/L^4 at the boundary to the light cone's value, R from -12/L^2",
       bool(np.allclose(Kz(ends, *values), [24, CONE_K], rtol=1e-4) and np.allclose(Rz(ends, *values), [-12, CONE_R], rtol=1e-4)))
    ck(f"{name}: both curves stay inside their panels",
       not any(cv.beyond(Kz, x_axis, K_scale, values, beside)) and not any(cv.beyond(Rz, x_axis, R_scale, values, beside)))
    views.append({
        "id": "outside", "label": "Outside the light cone", "kind": "line", "system": "outside", "x": x_axis,
        "panels": drawn, "curves": curves, "marks": [], "legend": [["line", "K", "$K$"], ["line", "R", "$R$"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the region outside the light cone ($z_0 = 1$) "
                    "against $z$. The Kretschmann scalar runs from $24/L^4$ at the boundary $z = 0$ to $41.4/L^4$ on the light cone.",
                    "The Ricci scalar runs from $-12/L^2$ to $-15.8/L^2$."],
        "ricci_sentences": [[1, 0]],
        "per_scalar": cv.scalar_clips("Linear, $0$ to $50$.", "Linear, $-20$ to $0$."),
        "settings": SETTINGS, "clip": "Linear scales."})
    return views
