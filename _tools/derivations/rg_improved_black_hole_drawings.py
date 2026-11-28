"""The drawings of the Bonanno-Reuter black hole.

The static hole is drawn at gamma = 9/2 and sigma = 7m/20, where r^3 - 2m r^2 + sigma^2 (r + gamma m) =
(r - 7m/4)(r - 7m/10)(r + 9m/20), the one value of sigma^2/m^2 with three rational roots of small
denominator, at 1.29 times the critical mass. The evaporating hole is drawn at gamma = 0 in units of
sigma, with the mass

    m(v) = sigma (1 + 1/sqrt(1 + (v/6 sigma)^2)) for v > 0 and 2 sigma before,

which falls toward the critical mass sigma as the inverse of v, as the 2006 article's does. The throat is
the near horizon chart at gamma = 9/2, r_c = 0.959 L. The rotating hole is drawn at mu = m r^2/(r^2 +
sigma^2) with a = 10m/17 and sigma = 3 sqrt(2) m/17, where (r^2 + a^2)(r^2 + sigma^2) - 2mr^3 =
(r - 30m/17)(r - 6m/17)(r^2 + 2mr/17 + 10m^2/289), on its axis and its equator. rg_improved_black_hole.md beside
this file records every choice.
"""
import math

import numpy as np
from scipy.integrate import quad, solve_ivp

METRIC = "rg_improved_black_hole"
EQUATOR = {"theta": "pi/2", "phi": "0"}
AXIS = {"theta": "0", "phi": "0"}
HOLE = {"m": 1, "sigma": "7/20", "gamma": "9/2"}
ROOTS = (7 / 4, 7 / 10, -9 / 20)
RESIDUES = (175 / 66, -56 / 69, 81 / 506)             # 1/f'(r_i)
KAPPA = (33 / 175, 69 / 112)                          # |f'(r_i)|/2 of r_+ and r_-
MASS = "1 + 1/sqrt(1 + (Max(v, 0)/6)**2)"
MASS_INPUT = ("$m(v) = \\sigma + \\sigma/\\sqrt{1 + (v/6\\sigma)^2}$ for $v > 0$ and $2\\sigma$ before.")
A, S2 = 10 / 17, 18 / 289                             # the rotating hole's a and sigma^2 in units of m
SPIN = {"a": "10/17"}
RUNNING = {"mu": "r**2/(r**2 + 18/289)"}
SPIN_INPUT = "$\\mu = mr^2/(r^2 + \\sigma^2)$ with $m = 1$ and $\\sigma = 3\\sqrt{2}m/17$."
THROAT = 0.959317                                     # r_c/L at gamma = 9/2
SPIN_HORIZONS = (30 / 17, 6 / 17)
SPIN_ROOTS = np.array([*SPIN_HORIZONS, (-1 + 3j) / 17, (-1 - 3j) / 17])  # of (r^2 + a^2)(r^2 + sigma^2) - 2 r^3
ERGO = 1 + math.sqrt(1 - S2)                          # r = 2 mu on the equator


def rstar(r):
    """The static hole's tortoise coordinate, vanishing at r = 0, where 1/f = 1 + 2r^2/((r - 7/4)(r - 7/10)(r + 9/20))."""
    r = np.asarray(r, dtype=float)
    return r + sum(c * np.log(np.abs(1 - r / x)) for c, x in zip(RESIDUES, ROOTS))


def spin_rstar(r):
    """The rotating hole's on its axis, vanishing at r = 0, where dr_*/dr = (r^2 + a^2)/Delta = 1 + 2 r^3/P with
    P = (r^2 + a^2)(r^2 + sigma^2) - 2 r^3, four simple roots, two of them complex."""
    r = np.asarray(r, dtype=float)
    out = r.astype(complex)
    for z in SPIN_ROOTS:
        c = 2 * z ** 3 / np.prod([z - w for w in SPIN_ROOTS if w != z])
        out = out + c * (np.log(np.abs(1 - r / z.real)) if abs(z.imag) < 1e-9 else np.log(1 - r / z))
    return out.real


def mass(v):
    return 1 + 1 / np.sqrt(1 + (np.maximum(np.asarray(v, dtype=float), 0) / 6) ** 2)


def apparent(v, sign=1):
    """The apparent horizons r = m +- sqrt(m^2 - sigma^2), in units of sigma."""
    m = mass(v)
    return m + sign * np.sqrt(m ** 2 - 1)


_EVENT = {}


def event_horizon(v):
    """The last outgoing ray to escape, dr/dv = f/2, followed back from the outer apparent horizon at v = 4000
    sigma, where the two are a thousandth of sigma apart; the rays beside it run together backward in v."""
    if not _EVENT:
        sol = solve_ivp(lambda w, y: [(1 - 2 * float(mass(w)) * y[0] / (y[0] ** 2 + 1)) / 2], [4000.0, -80.0],
                        [float(apparent(4000.0))], method="DOP853", rtol=1e-11, atol=1e-12, dense_output=True)
        _EVENT["r"] = sol.sol
    return _EVENT["r"](np.asarray(v, dtype=float))[0]


def away(roots, gap=0.05):
    return lambda x, r: np.all([np.abs(r - z) > gap for z in roots], axis=0)


# ---------------------------------------------------------------- the spacetime diagrams

def register_null(nr):
    both = away(ROOTS[:2])
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, "static", "radial", "$t$ and $r$", ("t", "r"), (0, 4, -2, 2), "$r/m$", "$ct/m$", HOLE, EQUATOR,
                   orient="ingoing", areal=True),
        nr.Diagram(METRIC, "eddington_finkelstein_ingoing", "finkelstein", "against $v - r$", ("v", "r"), (0, 4, -2, 2),
                   "$r/m$", "$(v - r)/m$", HOLE, EQUATOR, to_display=nr.FINKELSTEIN_IN, tau="v - r", areal=True),
        nr.Diagram(METRIC, "evaporating", "history", "evaporating", ("v", "r"), (0, 7, -3, 10.5), "$r/\\sigma$",
                   "$(v - r)/\\sigma$", {"sigma": 1}, EQUATOR, to_display=nr.FINKELSTEIN_IN, tau="v - r", areal=True,
                   functions={"m": MASS}, input=MASS_INPUT, cones=(8, 14),
                   lines=(("shell", "x0", "0", "$v = 0$, where the mass begins to fall"),),
                   marked=(("event", {"x0": "12", "r": repr(float(event_horizon(12.0)))}, 1, "the event horizon"),)),
        nr.Diagram(METRIC, "near_horizon", "radial", "$t$ and $\\rho$", ("t", "\\rho"), (0, 4, -2, 2), "$\\rho/L$", "$ct/L$",
                   {"L": 1, "r_c": repr(THROAT)}, EQUATOR),
        nr.Diagram(METRIC, "rotating", "radial", "$t$ and $r$ on the axis", ("t", "r"), (0, 4, -2, 2), "$r/m$", "$ct/m$",
                   SPIN, AXIS, orient="ingoing", functions=RUNNING, input=SPIN_INPUT),
        nr.Diagram(METRIC, "rotating_ingoing", "finkelstein", "$v$ and $r$ on the axis", ("v", "r"), (0, 4, -2, 2), "$r/m$",
                   "$(v - r)/m$", SPIN, {"theta": "0", "psi": "0"}, to_display=nr.FINKELSTEIN_IN, tau="v - r",
                   functions=RUNNING, input=SPIN_INPUT),
    ))
    plane = "($\\theta = \\pi/2$, $\\phi = 0$)"
    nr.CAPTIONS.update({
        (METRIC, "static", "radial"): [
            f"The plane of $t$ and $r$ {plane} at 1.29 times the critical mass, the light cones closing on the "
            "horizons $r_+ = 7m/4$ and $r_- = 7m/10$ and standing at 45° at the regular centre. Between the horizons the future "
            "is the ingoing chart's."],
        (METRIC, "eddington_finkelstein_ingoing", "finkelstein"): [
            f"The plane of $v$ and $r$ {plane} at 1.29 times the critical mass, the ingoing rays at 45° and the outgoing "
            "ones upright on the horizons $r_+ = 7m/4$ and $r_- = 7m/10$. Between them both edges of every future cone point to smaller $r$."],
        (METRIC, "evaporating", "history"): [
            f"The plane of $v$ and $r$ {plane} of a hole whose mass falls from $2\\sigma$ toward the critical mass $\\sigma$ "
            "($\\gamma = 0$), the ingoing rays at 45°, with the event horizon inside the outer apparent horizon."],
        (METRIC, "near_horizon", "radial"): [
            f"The plane of $t$ and $\\rho$ {plane} of the hole of the critical mass next to its horizon, a wedge of two "
            "dimensional anti-de Sitter space, the light cones closing on the horizon $\\rho = 0$."],
        (METRIC, "rotating", "radial"): [
            "The plane of $t$ and $r$ on the axis ($\\theta = 0$) of a rotating hole ($a = 10m/17$, $\\sigma = 0.25m$), the light "
            "cones closing on the horizons $r_+ = 1.76m$ and $r_- = 0.35m$ (Kerr's are $1.81m$ and $0.19m$)."],
        (METRIC, "rotating_ingoing", "finkelstein"): [
            "The plane of $v$ and $r$ on the axis ($\\theta = 0$) of the same rotating hole, the ingoing rays at 45° and the "
            "outgoing ones upright on the horizons $r_+ = 1.76m$ and $r_- = 0.35m$."],
    })
    nr.CLOSED_FORMS.update({
        (METRIC, "static", "radial"): (lambda t, r: t + rstar(r), lambda t, r: t - rstar(r), both),
        (METRIC, "eddington_finkelstein_ingoing", "finkelstein"): (lambda v, r: v, lambda v, r: v - 2 * rstar(r), both),
        (METRIC, "near_horizon", "radial"): (lambda t, r: t - 1 / r, lambda t, r: t + 1 / r, lambda t, r: r > 0.05),
        (METRIC, "rotating", "radial"): (lambda t, r: t + spin_rstar(r), lambda t, r: t - spin_rstar(r), away(SPIN_HORIZONS)),
        (METRIC, "rotating_ingoing", "finkelstein"): (lambda v, r: v, lambda v, r: v - 2 * spin_rstar(r), away(SPIN_HORIZONS)),
    })


# ---------------------------------------------------------------- the embedding diagrams

SETTINGS = "$m = 1$, $\\gamma = 9/2$, $\\sigma = 7m/20$."
EVAPORATION_TIMES = [round(-2 + 3 * k / 10, 1) for k in range(41)]
EVAPORATION_SHOWN = (0, 10, 20, 30, 40)
EVAPORATION_TOP = 6.0


def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: (static_views(eb, ck, src) + [evaporating_view(eb, ck, src), throat_view(eb, ck, src),
                                                                     rotating_view(eb, ck, src)])
    eb.CAPTIONS.update({
        (METRIC, "outside"): [
            "The equator ($\\theta = \\pi/2$) at one moment of $t$ outside the outer horizon, joining a second exterior at "
            "the throat $r_+ = 7m/4$ (Schwarzschild's is $2m$)."],
        (METRIC, "inside"): [
            "The equator ($\\theta = \\pi/2$) at one moment of $t$ inside the inner horizon, a closed surface through two "
            "centres, spherical about each with the radius $0.525m$, its widest circle $r_- = 7m/10$."],
        (METRIC, "evaporating"): [
            "The equator ($\\theta = \\pi/2$) of the evaporating hole on slices of constant $v - r$, a well that grows "
            "shallower as the mass falls from $2\\sigma$ toward $\\sigma$. The two apparent horizons approach "
            "$r = \\sigma$."],
        (METRIC, "throat"): [
            "The equator ($\\theta = \\pi/2$) at one moment of $t$ next to the horizon of the hole of the critical mass, a "
            "cylinder of radius $r_c = 0.959L$ without end both ways."],
        (METRIC, "rotating"): [
            "The equator at one moment of $t$ outside the outer horizon of a rotating hole, joining a second "
            "exterior at the throat $r_+ = 1.76m$."],
    })


def static_views(eb, ck, src):
    """The static hole outside r_+ = 7/4 and inside r_- = 7/10, drawn as Hayward's is: f lies between 0 and 1 wherever
    a slice of constant t is a moment of space, so flat space holds it, dz/dr = sqrt(1/f - 1)."""
    name = "Bonanno-Reuter"
    sl = eb.Slice(src, METRIC, "static", "r", "\\phi", {"t": 0, **eb.EQUATOR}, HOLE)
    rp, rm, negative = sl.horizons()
    ck.add(f"{name}: the horizons are at 7m/4 and 7m/10, and the third root at -9m/20",
           abs(rp - 7 / 4) + abs(rm - 7 / 10) + abs(negative + 9 / 20), 1e-12)
    ck.stops(f"{name}, between the horizons", sl, np.linspace(rm, rp, 402)[1:-1])
    top, radii = 6.0, (2.0, 3.0, 4.0, 5.0)
    size = 2 * top
    near, far = eb.two_sheets(ck, f"{name} outside", sl, rp, top, radii, size, [(rp, "horizon", "$r = r_+$")],
                              (" of the outer horizon", ""))
    for p in (near, far):
        ck.radius(f"{name} outside, {p.id}, rho = r", p, lambda r: r, size)
    outside = eb.Surface([near, far])
    fig = eb.figure_of([outside], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], rp, 0.0, "$r = r_+$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *near.at(3.0), "$3\\,m$")
    eb.ring_label(fig, [0, 0, 0], *near.at(top), "$6\\,m$")
    fig.legend("fill", "cover", "the exterior $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, $2m$ to $6m$")
    fig.legend("line", "r2", "the same radii on the other exterior")
    fig.legend("line", "horizon", "the throat $r = r_+$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    between = "Between the horizons $r$ is a time, and a slice of constant $t$ is no moment of space."
    views = [eb.view("outside", "Outside $r_+$", "$m$", [outside], fig.done(), settings=SETTINGS, stops=[between])]

    size = 2 * rm
    lo = eb.Piece("inside", "sheet", sl, 0.0, rm, 0.0, 1,
                  (("axis", "the centre $r = 0$"), ("join", "the inner horizon $r = r_-$, the widest circle")),
                  [(0.25, "r", None), (0.5, "r", None), (rm, "horizon", "$r = r_-$")], size)
    lo.z = lo.z - lo.z[-1]
    hi = eb.Piece("other_inside", "sheet2", sl, 0.0, rm, -lo.z[0], -1,
                  (("axis", "the centre of the other region inside $r_-$"), ("join", "the inner horizon $r = r_-$")),
                  [(0.25, "r2", None), (0.5, "r2", None)], size)
    for p in (lo, hi):
        ck.isometry(f"{name} inside, {p.id}", p)
        ck.radius(f"{name} inside, {p.id}, rho = r", p, lambda r: r, size)
    ck.join(f"{name} inside, the two sides at r-", lo, rm, hi, rm)
    # At the centre the surface is the sphere of radius l with l^2 = gamma sigma^2/2.
    core = 0.35 * math.sqrt(9 / 4)
    small = np.array([p for p in lo.data()["points"] if 0 < p[0] <= 0.04])
    ck.add(f"{name} inside: at the centre the surface is the sphere of radius sigma sqrt(gamma/2)",
           float(np.max(np.abs((small[:, 2] - lo.data()["points"][0][2]) - small[:, 0] ** 2 / (2 * core)))), 2e-5)
    inside = eb.Surface([lo, hi])
    fig = eb.figure_of([inside], {"sheet": "cover"}, size, eb.Camera(-90, 22))
    eb.ring_label(fig, [0, 0, 0], rm, 0.0, "$r = r_-$", dx=10)
    fig.legend("fill", "cover", "the region $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, $m/4$ and $m/2$")
    fig.legend("line", "r2", "the same radii in the other region")
    fig.legend("line", "horizon", "the widest circle $r = r_-$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    views.append(eb.view("inside", "Inside $r_-$", "$m$", [inside], fig.done(), settings=SETTINGS, stops=[between]))
    return views


def evaporating_view(eb, ck, src):
    """The evaporating hole on slices of constant v - r = T, on which the published metric pulls back, with v = T + r,
    to (2 - f) dr^2 + r^2 dphi^2 = (1 + 2mr/(r^2 + sigma^2)) dr^2 + r^2 dphi^2, so dz/dr = sqrt(2mr/(r^2 + sigma^2))
    with m taken at v = T + r. Each moment is checked against an independent quadrature of that slope, and the circles
    of the apparent horizons are the zeros of the published g^rr on it."""
    top, size = EVAPORATION_TOP, 2 * EVAPORATION_TOP

    def slope(r, T):
        return math.sqrt(2 * float(mass(T + r)) * r / (r * r + 1))

    def zero(r, T):
        return r * r + 1 - 2 * float(mass(T + r)) * r

    def moment(T):
        where = f"Bonanno-Reuter evaporating, v - r = {T:g}"
        sl = eb.Slice(src, METRIC, "evaporating", "r", "\\phi", {"theta": "pi/2"}, {"sigma": 1}, {"m": MASS},
                      along={"v": f"{T!r} + r"})
        marks = [(r, "r", None) for r in (2.0, 4.0, top)]
        grid = np.linspace(1e-3, top, 2400)
        vals = [zero(r, T) for r in grid]
        found = []
        for a, b, fa, fb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
            if fa * fb < 0:
                for _ in range(80):
                    mid = 0.5 * (a + b)
                    a, b = (mid, b) if zero(mid, T) * fa > 0 else (a, mid)
                found.append(0.5 * (a + b))
                marks.append((found[-1], "horizon", None))
        ck.exact(f"{where}, two apparent horizons", len(found) == 2)
        whole = eb.Piece("whole", "sheet", sl, 0.0, top, 0.0, 1,
                         (("apex", "the centre $r = 0$, where the curvature scalar diverges"), ("edge", "the surface runs on to $r \\to \\infty$")), marks, size,
                         digits=1e-10)
        whole.z = whole.z - whole.z[-1]
        knot = min(max(-T, 0.0), top)

        def height(r, T=T, knot=knot):
            out = []
            for x in np.atleast_1d(r):
                cuts = [knot] if x < knot < top else None
                out.append(-quad(slope, x, top, args=(T,), points=cuts, epsabs=1e-12, epsrel=1e-12, limit=400)[0])
            return np.array(out)
        ck.form(f"{where}, against the quadrature of sqrt(2 m r/(r^2 + sigma^2))", whole, height, size)
        ck.isometry(f"{where}, whole", whole)
        return eb.Surface([whole], label=f"$v - r = {T:g}\\,\\sigma$", time=T)

    frames = [moment(T) for T in EVAPORATION_TIMES]
    fig = eb.movie_figure(frames, {"sheet": "cover"}, size)
    fig.legend("fill", "cover", "the slice of constant $v - r$")
    fig.legend("line", "r", "$r$ constant, $2\\sigma$, $4\\sigma$ and $6\\sigma$")
    fig.legend("line", "horizon", "the apparent horizons")
    fig.legend("line", "meridian", "$\\phi$ constant, every $30°$")
    return eb.view("evaporating", "Evaporating", "$\\sigma$", [frames[k] for k in EVAPORATION_SHOWN], fig.done(),
                   system="evaporating", movie=eb.movie(frames, "$v - r$", EVAPORATION_TIMES), settings="$\\sigma = 1$.",
                   input=MASS_INPUT)


def throat_view(eb, ck, src):
    """The throat of the hole of the critical mass, (L/rho)^2 drho^2 + r_c^2 dphi^2: the cylinder of radius r_c at the
    height z = L ln(rho/L)."""
    name = "Bonanno-Reuter throat"
    sl = eb.Slice(src, METRIC, "near_horizon", "\\rho", "\\phi", {"t": 0, **eb.EQUATOR}, {"L": 1, "r_c": repr(THROAT)})
    size = 2.0
    tube = eb.Piece("cylinder", "sheet", sl, math.exp(-1), math.exp(1), -1.0, 1,
                    (("edge", "the cylinder runs on without end toward $\\rho \\to 0$"),
                     ("edge", "the cylinder runs on without end toward $\\rho \\to \\infty$")),
                    [(math.exp(k / 2), "r", None) for k in (-2, -1, 0, 1, 2)], size)
    ck.isometry(f"{name}", tube)
    ck.form(f"{name}, the cylinder z = L ln(rho/L)", tube, np.log, size)
    ck.radius(f"{name}, the cylinder of radius r_c", tube, lambda r: THROAT * np.ones_like(r), size)
    throat = eb.Surface([tube])
    fig = eb.figure_of([throat], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *tube.at(1.0), "$\\rho = L$")
    eb.ring_label(fig, [0, 0, 0], *tube.at(math.exp(1)), "$eL$")
    eb.ring_label(fig, [0, 0, 0], *tube.at(math.exp(-1)), "$L/e$")
    fig.legend("fill", "cover", "the equator at one moment")
    fig.legend("line", "r", "$\\rho$ constant, a step $L/2$ apart")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    return eb.view("throat", "The throat", "$L$", [throat], fig.done(), settings="$L = 1$, $r_c = 0.959L$.")


def rotating_view(eb, ck, src):
    """The equator of the rotating hole at one moment of t outside r_+, as Kerr's is drawn: rho = sqrt(g_phiphi), the
    two sheets through the bifurcation sphere, and the ergosurface, where g_tt = 0 on the equator."""
    name = "Bonanno-Reuter rotating"
    sl = eb.Slice(src, METRIC, "rotating", "r", "\\phi", {"t": 0, **eb.EQUATOR}, SPIN, RUNNING)
    rp = sl.horizons()[0]
    ck.add(f"{name}: r_+ is the largest root of r^2 - 2 mu r + a^2", abs(rp - SPIN_HORIZONS[0]), 1e-10)
    ck.add(f"{name}: the ergosurface is at r^2 + sigma^2 = 2mr", abs(ERGO ** 2 + S2 - 2 * ERGO), 1e-12)
    top, radii = 6.0, (2.5, 3.0, 4.0, 5.0)
    size = 2 * float(sl.rho_at(top))
    near, far = eb.two_sheets(ck, name, sl, rp, top, radii, size, [(rp, "horizon", "$r = r_+$"), (ERGO, "ergo", None)])
    surface = eb.Surface([near, far])
    fig = eb.figure_of([surface], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(rp), "$r = r_+$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *near.at(ERGO), "$r_E$")
    eb.ring_label(fig, [0, 0, 0], *near.at(top), "$6\\,m$")
    fig.legend("fill", "cover", "the exterior $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, $2.5m$ to $6m$")
    fig.legend("line", "r2", "the same radii on the other exterior")
    fig.legend("line", "horizon", "the throat $r = r_+$")
    fig.legend("line", "ergo", "the ergosurface, $r_E = 1.97m$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    return eb.view("rotating", "Rotating, the equator", "$m$", [surface], fig.done(), system="rotating",
                   settings="$a = 10m/17$.", input=SPIN_INPUT)


# ---------------------------------------------------------------- the moments on the other drawings

def static_marks(sl, ingoing=False):
    out = []
    for view_id in ("outside", "inside"):
        m, = sl.moments(METRIC, view_id)
        lo, hi = m.reach("static", "r")
        if not ingoing:
            out.append(sl.Mark(m, sl.along(0.0, lo, hi)))
            continue
        r = sl.near(lo, hi) if view_id == "outside" else (lo + hi) - sl.near(lo, hi)[::-1]
        out.append(sl.Mark(m, [np.column_stack([rstar(r), r])]))
    return out


def spin_marks(sl, ingoing=False):
    m, = sl.moments(METRIC, "rotating")
    lo, hi = m.reach("rotating", "r")
    if not ingoing:
        return [sl.Mark(m, sl.along(0.0, lo, hi))]
    r = sl.near(lo, hi)
    return [sl.Mark(m, [np.column_stack([spin_rstar(r), r])])]


def register_slices(sl):
    sl.FLAT.update({
        (METRIC, "static", "radial"): lambda: static_marks(sl),
        (METRIC, "eddington_finkelstein_ingoing", "finkelstein"): lambda: static_marks(sl, True),
        (METRIC, "evaporating", "history"): lambda: sl.one(
            METRIC, lambda m: [[(m.time + r, r) for r in m.reach("evaporating", "r")]], view_id="evaporating"),
        (METRIC, "near_horizon", "radial"): lambda: sl.one(
            METRIC, lambda m: sl.along(0.0, *m.reach("near_horizon", "\\rho")), view_id="throat"),
        (METRIC, "rotating", "radial"): lambda: spin_marks(sl),
        (METRIC, "rotating_ingoing", "finkelstein"): lambda: spin_marks(sl, True),
    })
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: tower_views(cf, ck, src) + [throat_conformal(cf, ck, src)]
    cf.CAPTIONS.update({
        (METRIC, "static"): [
            "The maximal extension at 1.29 times the critical mass, each point in the diagram a 2-sphere of radius $r$, its "
            "chain of regions Reissner and Nordström's, with a regular centre on the lines $X = \\pm\\pi/2$."],
        (METRIC, "ingoing"): [
            "The maximal extension at 1.29 times the critical mass, each point in the diagram a 2-sphere of radius $r$. An "
            "ingoing light ray crosses both horizons and reaches the centre."],
        (METRIC, "near_horizon"): [
            "Two dimensional anti-de Sitter space as a strip, each point in the diagram a 2-sphere of radius $r_c$, with the "
            "wedge $t$ and $\\rho$ cover next to the horizon of the hole of the critical mass."],
    })


def tower_views(cf, ck, src):
    """The static hole's tower of regions, Hayward's with these roots: 1/f is 1 plus three simple poles, so it is a Tower
    of the three roots, whose tortoise coordinate vanishes at r = 0, and the regular centre u = -v lies on the vertical
    lines X = +-pi/2. The static chart covers an exterior, the black hole and one inner region, and the ingoing chart the
    exterior, the black hole and the other inner region, each checked against its own published metric in each cell."""
    name = "Bonanno-Reuter"
    HALF, PI, Q4 = cf.HALF, cf.PI, cf.Q4
    pl = cf.Plane(src, METRIC, "static", ("t", "r"), cf.EQUATOR, HOLE)
    assert pl.g[0, 1] == 0 and cf.sp.simplify(pl.g[0, 0] * pl.g[1, 1] + 1) == 0
    roots = sorted(cf.sp.solve(cf.sp.numer(cf.sp.together(pl.gi[1, 1])), pl.x1), reverse=True)
    T = cf.Tower(-pl.g[0, 0], pl.x1, roots)
    rp, rm, negative = T.rf
    ck.limit(f"{name}: the roots of the published g^rr are 7m/4, 7m/10 and -9m/20", T.rf, list(ROOTS), 1e-12)
    ck.limit(f"{name}: the surface gravities are 33/175 and 69/112", [float(k) for k in T.kappa[:2]], list(KAPPA), 1e-12)

    def cell(c, k=0):
        return lambda t, r: tuple(x + k * PI for x in T.pq(c, t, r))
    span = 15
    for c, lo, hi, future in (("I", rp + 1e-3, 40, (1, 0)), ("II", rm + 1e-3, rp - 1e-3, (0, -1)),
                              ("III", 1e-3, rm - 1e-3, (-1, 0)), ("III'", 1e-3, rm - 1e-3, (-1, 0)),
                              ("IV", rm + 1e-3, rp - 1e-3, (0, 1)), ("I'", rp + 1e-3, 40, (-1, 0))):
        ck.chart(f"{name} static, cell {c}", pl, cell(c), ck.uniform(-span, span), ck.uniform(lo, hi),
                 lambda t, r, future=future: future)
    for c in ("III", "III'"):
        ck.chart(f"{name} static, cell {c} a period down", pl, cell(c, -1), ck.uniform(-span, span),
                 ck.uniform(1e-3, rm - 1e-3), lambda t, r: (-1, 0))
    p, q = T.pq("III", np.array([-6.0, 0.0, 6.0]), np.zeros(3))
    ck.limit(f"{name}: r = 0 lies on the vertical line X = pi/2", q - p, [HALF] * 3, 1e-12)
    centre = 96 / (4.5 ** 2 * 0.35 ** 4)
    ck.limit(f"{name}: the Kretschmann scalar at the centre is 96/(gamma^2 sigma^4)", pl.kretschmann(0.0, 1e-8), [centre], 1e-3)
    ck.finite(f"{name}: the Kretschmann scalar is finite at both horizons", pl.kretschmann(np.zeros(2), np.array([rp, rm])))

    def ingoing(w, r):
        w, r = np.broadcast_arrays(np.asarray(w, dtype=float), np.asarray(r, dtype=float))
        rs = T.rstar(r)
        p, q = np.empty(w.shape), np.empty(w.shape)
        for mask, c, t in ((r > rp, "I", w - rs), ((r < rp) & (r > rm), "II", w - rs), (r < rm, "III'", rs - w)):
            if mask.any():
                p[mask], q[mask] = T.pq(c, t[mask], r[mask])
        return p, q
    plane = cf.Plane(src, METRIC, "eddington_finkelstein_ingoing", ("v", "r"), cf.EQUATOR, HOLE)
    for part, lo, hi in (("outside r+", rp + 1e-3, 40), ("between the horizons", rm + 1e-3, rp - 1e-3), ("inside r-", 1e-3, rm - 1e-3)):
        ck.chart(f"{name} ingoing, {part}", plane, ingoing, ck.uniform(-span, span), ck.uniform(lo, hi), lambda w, r: (1, -60))
    w = np.array([-3.0, 0.0, 2.5])
    # Across r_- each ray's own coordinate closes on its limit as (r - r_-)^(k+/k-), the power 0.306, so the two
    # sides are compared 1e-14 from the horizon.
    for root, text, off, tol in ((rp, "r+", 1e-9, 1e-6), (rm, "r-", 1e-14, 2e-3)):
        ck.limit(f"{name} ingoing: the map is continuous across {text}",
                 ingoing(w, np.full(3, root + off)), ingoing(w, np.full(3, root - off)), tol)
    ck.limit(f"{name}: an ingoing ray keeps q = arctan e^(k v) through all three cells",
             ingoing(np.full(3, 0.7), np.array([3.0, 1.2, 0.4]))[1], [float(np.arctan(np.exp(T.kp * 0.7)))] * 3, 1e-12)
    ck.limit(f"{name}: the tower's tortoise coordinate is the one the moments take",
             T.rstar(np.array([0.3, 1.2, 3.0])), rstar(np.array([0.3, 1.2, 3.0])), 1e-12)

    box = [-PI - 0.45, PI + 0.45, -2 * PI - 0.1, 2 * PI + 0.1]
    T0, T1 = box[2], box[3]
    polygons = dict(cf.CELL_POLYGON)
    polygons["III"] = [(0, HALF), (HALF, HALF), (HALF, PI)]
    polygons["III'"] = [(HALF, 0), (HALF, HALF), (PI, HALF)]
    cells = [("I", 0), ("I'", 0), ("II", 0), ("IV", 0), ("III", 0), ("III'", 0), ("III", -1), ("III'", -1),
             ("IV", 1), ("II", -1), ("I", 1), ("I'", 1), ("I", -1), ("I'", -1)]

    def polygon(c, k):
        return cf.clip_polygon([cf.point(pp + k * PI, qq + k * PI) for pp, qq in polygons[c]], T0, T1)

    def clipped(p, q):
        X, Tm = cf.xt(p, q)
        bad = (Tm < T0) | (Tm > T1)
        return np.where(bad, np.nan, p), np.where(bad, np.nan, q)

    def segment(v, cls, a, b, k):
        """The straight line between two corners of a cell k periods up, cut to the box."""
        (xa, ta), (xb, tb) = cf.point(a[0] + k * PI, a[1] + k * PI), cf.point(b[0] + k * PI, b[1] + k * PI)
        if ta > tb:
            (xa, ta), (xb, tb) = (xb, tb), (xa, ta)
        lo, hi = max(ta, T0), min(tb, T1)
        if lo >= hi and ta != tb:
            return
        if ta != tb:
            xa, xb = (xa + (xb - xa) * (lo - ta) / (tb - ta), xa + (xb - xa) * (hi - ta) / (tb - ta))
            ta, tb = lo, hi
        v.line(cls, [[[xa, ta], [xb, tb]]])

    def edges(v):
        for c, k in cells:
            if c == "I":
                for cls, a, b in (("scri", (-HALF, 0), (-HALF, HALF)), ("scri", (-HALF, HALF), (0, HALF)),
                                  ("horizon", (0, 0), (0, HALF)), ("horizon", (-HALF, 0), (0, 0))):
                    segment(v, cls, a, b, k)
            elif c == "I'":
                for cls, a, b in (("scri", (0, -HALF), (HALF, -HALF)), ("scri", (HALF, -HALF), (HALF, 0)),
                                  ("horizon", (0, 0), (HALF, 0)), ("horizon", (0, -HALF), (0, 0))):
                    segment(v, cls, a, b, k)
            elif c in ("II", "IV"):
                sign = 1 if c == "II" else -1
                for a, b in (((0, 0), (HALF, 0)), ((HALF, 0), (HALF, HALF)), ((HALF, HALF), (0, HALF)), ((0, HALF), (0, 0))):
                    segment(v, "horizon", (sign * a[0], sign * a[1]), (sign * b[0], sign * b[1]), k)
            elif c == "III":
                segment(v, "centre", (0, HALF), (HALF, PI), k)
            else:
                segment(v, "centre", (HALF, 0), (PI, HALF), k)

    times = [c / T.kp for c in (-1.6, -0.6, 0, 0.6, 1.6)]
    rI = cf.nice_all(cf.even_radii(T, "I", 4, rp, np.inf), [rp])
    rII = cf.nice_all(cf.even_radii(T, "II", 4, rm, rp), [rm, rp])
    rIII = cf.nice_all(cf.even_radii(T, "III", 3, 0, rm, xmax=HALF), [0, rm])
    radii = {"I": rI, "I'": rI, "II": rII, "IV": rII, "III": rIII, "III'": rIII}
    ranges = {"I": (rp, np.inf), "I'": (rp, np.inf), "II": (rm, rp), "IV": (rm, rp), "III": (0, rm), "III'": (0, rm)}
    tt = cf.spread(-np.inf, np.inf, 500, 10)

    def labels(v):
        for sx in (1, -1):
            v.layers.append({"kind": "point", "class": "infinity", "at": [round(sx * PI, 4), 0.0]})
            v.label_xt([sx * PI, 0], "$i^0$", "l" if sx > 0 else "r", dx=6 * sx)
            for dT, text, anchor, dy in ((HALF, "$i^+$", "b", -2), (-HALF, "$i^-$", "t", 2)):
                v.layers.append({"kind": "point", "class": "infinity", "at": [round(sx * HALF, 4), round(dT, 4)]})
                v.label_xt([sx * HALF, dT], text, anchor + ("l" if sx > 0 else "r"), dx=5 * sx, dy=dy)
            v.label_xt([sx * 3 * Q4, Q4], "$\\mathscr{I}^+$", "bl" if sx > 0 else "br", dx=4 * sx, dy=-3)
            v.label_xt([sx * 3 * Q4, -Q4], "$\\mathscr{I}^-$", "tl" if sx > 0 else "tr", dx=4 * sx, dy=3)
            v.label_xt([sx * HALF, 0.3], "exterior", cls="region")
            for up in (1, -1):
                v.label_xt([sx * HALF, up * (PI + 0.7)], "$r = 0$", "l" if sx > 0 else "r", dx=8 * sx)
                v.label_xt([sx * 0.9, up * (PI + 0.2)], "$r < r_-$", cls="region")
        v.label_xt([0, HALF + 0.1], "black hole", cls="region")
        v.label_xt([0, -HALF - 0.1], "white hole", cls="region")
        v.label_xt([Q4, Q4], "$r_+$", "tl", "small", dx=5, dy=1)
        v.label_xt([Q4, 3 * Q4], "$r_-$", "bl", "small", dx=5, dy=-1)

    outside, inside = cf.slices.moments(METRIC, "outside")[0], cf.slices.moments(METRIC, "inside")[0]
    out_line = cf.through_bifurcation(T, ("I'", "I"), *outside.reach("static", "r")[::-1])
    in_line = cf.through_bifurcation(T, ("III'", "III"), *inside.reach("static", "r"))

    views = []
    for vid, label, system, cover in (
            ("static", "Static Spherical", "static", (("I", 0), ("II", 0), ("III", 0))),
            ("ingoing", "Ingoing Eddington-Finkelstein", "eddington_finkelstein_ingoing", (("I", 0), ("II", 0), ("III'", 0)))):
        v = cf.View(vid, label, box, system)
        for c, k in cells:
            v.fill("region", polygon(c, k))
        for c, k in cover:
            v.fill("cover", polygon(c, k))
        for c, k in cells:
            for r in radii[c]:
                v.curve("r", *clipped(*cell(c, k)(tt, np.full_like(tt, r))))
        if vid == "static":
            for c, k in cells:
                rr = cf.spread(*ranges[c], 600, 16)
                for t0 in times:
                    v.curve("t", *clipped(*cell(c, k)(np.full_like(rr, t0), rr)))
            v.legend("cover", "the regions $t$ and $r$ cover")
            v.legend("t", "$t$ constant")
        else:
            for r0 in (0.0, rm, rp):
                rr = cf.spread(r0, rm if r0 == 0.0 else rp if r0 == rm else np.inf, 400, 14)
                for w in (-12, -8, -4, 0, 4, 8, 12):
                    v.curve("null", *ingoing(np.full_like(rr, w), rr))
            v.legend("cover", "the regions $v$ and $r$ cover")
            v.legend("null", "$v$ constant, an ingoing ray")
        edges(v)
        labels(v)
        v.set(fade={"top": 0.9, "bottom": 0.9})
        v.legend("r", "$r$ constant")
        v.legend("horizon", "the horizons $r_+$ and $r_-$")
        v.legend("centre", "$r = 0$, a regular centre")
        v.legend("scri", "null infinity $\\mathscr{I}^\\pm$")
        v.set(settings="$m = 1$, $\\gamma = 9/2$, $\\sigma = 7m/20$.")
        v.slice(outside, [out_line])
        v.slice(inside, [in_line])
        views.append(v)
    return views


def throat_conformal(cf, ck, src):
    """The throat is a strip of two dimensional anti-de Sitter space of radius L = 1 and spheres of radius r_c: the
    chart is the wedge of its Poincare coordinate z = L^2/rho, as Bertotti and Robinson's static throat is."""
    PI, HALF = cf.PI, cf.HALF
    pl = cf.Plane(src, METRIC, "near_horizon", ("t", "\\rho"), cf.EQUATOR, {"L": 1, "r_c": repr(THROAT)})
    ck.chart("Bonanno-Reuter throat", pl, lambda t, r: cf.poincare_pq(t, 1 / np.asarray(r, dtype=float)),
             ck.uniform(-10, 10), ck.uniform(0.01, 20), lambda t, r: (1, 0))
    ck.limit("Bonanno-Reuter throat: the Kretschmann scalar is 4/L^4 + 4/r_c^4 everywhere",
             pl.kretschmann(ck.uniform(-5, 5, 50), ck.uniform(1e-3, 50, 50)), [4 + 4 / THROAT ** 4] * 50, 1e-9)
    T0, T1 = -1.1 * PI, 1.1 * PI
    v = cf.View("near_horizon", "Near the critical horizon", [-HALF - 0.55, HALF + 0.55, T0, T1], "near_horizon")
    cf.strip(v, True, T0, T1)
    v.fill("cover", [[-HALF, 0], [HALF, -PI], [HALF, PI]])
    for c in (0.25, 0.5, 1, 2, 4):
        v.curve("r", *cf.poincare_pq(cf.S_ALL, np.full_like(cf.S_ALL, 1.0 / c)))
    cf.grid(v, "t", cf.poincare_pq, (-4, -2, -1, 0, 1, 2, 4), cf.S_POS)
    v.line("chartedge", [[[-HALF, 0], [HALF, PI]], [[-HALF, 0], [HALF, -PI]]])
    cf.label_on(v, cf.poincare_pq(0, 1.0), "$\\rho = L$")
    v.legend("cover", "the wedge $t$ and $\\rho$ cover")
    v.legend("r", "$\\rho$ constant, $L/4$ to $4L$")
    v.legend("t", "$ct$ constant")
    v.legend("chartedge", "the horizon $\\rho = 0$")
    v.legend("boundary", "the conformal boundary")
    v.set(fade={"top": 0.7, "bottom": 0.7}, settings="$L = 1$, $r_c = 0.959L$.")
    throat = cf.slices.moments(METRIC, "throat")[0]
    c = np.linspace(*throat.reach("near_horizon", "\\rho"), 2)
    v.slice(throat, [cf.poincare_pq(0 * c, 1.0 / c)])
    return v


# ---------------------------------------------------------------- the curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: [curvature(cv, ck, src, *which) for which in (
        ("hole", "$\\gamma = 9/2$", 4.5), ("nearest", "$\\gamma = 0$", 0.0))]
    cv.RICCI_BESIDE.update({(METRIC, view): "Schwarzschild's $R = 0$" for view in ("hole", "nearest")})


CURVATURE_REACH = 4
CURVATURE_SCALES = {"hole": ({"kind": "log", "from": 1e-2, "to": 1e3}, {"kind": "symlog", "from": -1, "to": 1e2, "linear": 1e-3}),
                    "nearest": ({"kind": "log", "from": 1e-2, "to": 1e6}, {"kind": "symlog", "from": -1, "to": 1e4, "linear": 1e-3})}


def curvature(cv, ck, src, view_id, label, gamma):
    """Both published scalars of the static hole against r at sigma = 7m/20, beside Schwarzschild's of the same mass, at
    gamma = 9/2, where they are finite at the centre, 96/(gamma^2 sigma^4) and 24/(gamma sigma^2), and at gamma = 0, where
    they grow as 32 m^2/(sigma^4 r^2) and 12 m/(sigma^2 r). The other charts of the plane publish the same scalars."""
    name, sigma = METRIC, 0.35
    params = {"m": 1.0, "\\sigma": sigma, "\\gamma": gamma}
    names, values = list(params), list(params.values())
    where = f"{name} {view_id}"
    x_axis = cv.axis("$r/m$", 0, CURVATURE_REACH)
    K_scale, R_scale = CURVATURE_SCALES[view_id]
    panels = [{"id": f, "name": f"${f}\\,m^{n}$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}
              for f, n, scale in (("K", 4, K_scale), ("R", 2, R_scale))]
    cv.shape_checks(ck, where, [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    K = cv.nr_published(src, name, "static", "kretschmann", ["r"], names)
    R = cv.nr_published(src, name, "static", "ricci_scalar", ["r"], names)
    grr = cv.nr_published(src, name, "static", "inverse_metric_components", ["r"], names, ("r", "r"))
    K_s = cv.nr_published(src, "schwarzschild", "spherical", "kretschmann", ["r"], ["r_s"])
    R_s = cv.nr_published(src, "schwarzschild", "spherical", "ricci_scalar", ["r"], ["r_s"])
    out = np.linspace(0, CURVATURE_REACH, cv.SAMPLES)[1:]
    for field, fn in (("kretschmann", K), ("ricci_scalar", R)):
        other = cv.nr_published(src, name, "eddington_finkelstein_ingoing", field, ["r"], names)
        ck(f"{where} the ingoing chart publishes the static chart's {field}",
           np.allclose(other(out, *values), fn(out, *values), rtol=1e-13, atol=0))
        if gamma == 0:
            other = cv.nr_published(src, name, "evaporating", field, ["v", "r"], ["\\sigma"], functions={"m": "1"})
            ck(f"{where} the evaporating chart publishes the static chart's {field} at m = 1",
               np.allclose(other(0.0, out, sigma), fn(out, *values), rtol=1e-10, atol=0))
    marks = [{"class": "horizon", "x": x} for x in cv.zeros(ck, f"{where} horizons", grr, 1e-9, CURVATURE_REACH, values)]
    want = (7 / 10, 7 / 4) if gamma else (1 - math.sqrt(1 - sigma ** 2), 1 + math.sqrt(1 - sigma ** 2))
    ck(f"{where} its two horizons", len(marks) == 2 and all(abs(m["x"] - x) < 1e-9 for m, x in zip(marks, want)), f"{marks}")
    if gamma:
        K0, R0 = 96 / (gamma * sigma ** 2) ** 2, 24 / (gamma * sigma ** 2)
        ck(f"{where} K and R at the centre", abs(float(K.exact([0, *values])) / K0 - 1) < 1e-12
           and abs(float(R.exact([0, *values])) / R0 - 1) < 1e-12, f"{K0} {R0}")
        ck(f"{where} K lies below Schwarzschild's at every r drawn", np.all(K(out, *values) < K_s(out, 2.0)))
    else:
        small = 1e-7
        ck(f"{where} K grows as 32 m^2/(sigma^4 r^2) and R as 12 m/(sigma^2 r)",
           abs(float(K.exact([small, *values])) * small ** 2 * sigma ** 4 / 32 - 1) < 1e-5
           and abs(float(R.exact([small, *values])) * small * sigma ** 2 / 12 - 1) < 1e-5)
    signs = cv.zeros(ck, f"{where} R", R, 1e-9, CURVATURE_REACH, values)
    ck(f"{where} R changes sign once, between the horizons", len(signs) == 1 and want[0] < signs[0] < want[1], f"{signs}")
    ck(f"{where} K approaches Schwarzschild's and R falls off as -4 m sigma^2/r^5",
       abs(float(K.exact([1e4, *values])) * 1e24 / 48 - 1) < 1e-3
       and abs(float(R.exact([1e4, *values])) * 1e20 / (-4 * sigma ** 2) - 1) < 2e-3)
    curves = (cv.line_curves(ck, f"{where} Schwarzschild", "K", "reference", K_s, "r", x_axis, K_scale, height["K"], {"r_s": 2})
              + cv.line_curves(ck, f"{where} Schwarzschild", "R", "reference", R_s, "r", x_axis, R_scale, height["R"], {"r_s": 2})
              + cv.line_curves(ck, where, "K", "K", K, "r", x_axis, K_scale, height["K"], params)
              + cv.line_curves(ck, where, "R", "R", R, "r", x_axis, R_scale, height["R"], params))
    for field, fn, scale in (("K", K, K_scale), ("R", R, R_scale)):
        up, down = cv.beyond(fn, x_axis, scale, values)
        ck(f"{where} {field} leaves its panel only at the centre of the hole of gamma = 0",
           not down and (not up if gamma else len(up) == 1 and up[0][0] == 0), f"{up} {down}")
    text = ("The Kretschmann scalar is $96/(\\gamma^2\\sigma^4)$ at the centre. The Ricci scalar is "
            "$24/(\\gamma\\sigma^2)$ at the centre." if gamma else
            "The Kretschmann scalar grows as $32m^2/(\\sigma^4r^2)$ toward the centre. The Ricci scalar grows as "
            "$12m/(\\sigma^2r)$ toward the centre.")
    return {
        "id": view_id, "label": label, "kind": "line", "x": x_axis, "panels": panels, "curves": curves, "marks": marks,
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "reference", "Schwarzschild"],
                   ["line", "horizon", "horizon"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the static hole against $r$ (" + label + "), beside "
                    "Schwarzschild's of the same mass. " + text],
        "ricci_sentences": [[0, 2]],
        "settings": "$m = 1$, $\\sigma = 7m/20$.", "clip": "Log; signed log.",
        "per_scalar": cv.scalar_clips("Log.", "Signed log.", reference="Schwarzschild's $R = 0$"),
    }
