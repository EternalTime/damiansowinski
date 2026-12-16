"""The drawings of the loop quantum black hole, Modesto's metric in the normalisation of Modesto and
Premont-Schwarz, arXiv:0905.3170 eq. (3).

Every drawing is at m = 1, P = 1/2 and a_0 = 1/16, so that the outer horizon is r_+ = 2m, the inner horizon
r_- = 2mP^2 = m/2, the least sphere r = sqrt(a_0) = m/4 lies inside r_-, and 2mP = m. The tortoise coordinate,
dr_*/dr = sqrt(g_rr/(-g_tt)) = (r^4 + a_0^2)/(r^2(r - r_+)(r - r_-)), is in partial fractions

    dr_*/dr = 1 + 4097/(1536 (r - 2)) - 17/(96 (r - 1/2)) + 5/(512 r) + 1/(256 r^2),
    r_*     = r + (4097/1536) ln|r/2 - 1| - (17/96) ln|2r - 1| + (5/512) ln r - 1/(256 r),

with the residues 1/(2 kappa_+) and -1/(2 kappa_-) at the horizons, kappa_+ = 768/4097 and kappa_- = 48/17,
Alesci and Modesto's (22). As r -> 0, r_* -> -infinity: r -> 0 is the spatial infinity of a second flat region,
which Modesto, arXiv:0811.2196 Fig. 10, and Alesci and Modesto, arXiv:1101.5792 Fig. 1, draw as an asymptotic
region of Reissner and Nordstrom's tower. loop_quantum_black_hole.md beside this file records every choice.
"""
import math

import numpy as np
from scipy.integrate import quad

METRIC = "loop_quantum_black_hole"
EQUATOR = {"theta": "pi/2", "phi": "0"}
HOLE = {"m": 1, "P": "1/2", "a_0": "1/16"}
A0 = 1 / 16
RP, RM, LEAST = 2.0, 0.5, 0.25
KAPPA = (768 / 4097, 48 / 17)
RESIDUES = (4097 / 1536, -17 / 96)                     # 1/(2 kappa_+) and -1/(2 kappa_-)
LOG, POLE = 5 / 512, 1 / 256
SETTINGS = "$m = 1$, $P = 1/2$, $a_0 = m^2/16$."
LOW = 1 / 48                                          # where the inside view stops, rho = 3.00 m
PLANE = "($\\theta = \\pi/2$, $\\phi = 0$)"


def rstar(r):
    """The tortoise coordinate above, in units of m."""
    r = np.asarray(r, dtype=float)
    with np.errstate(divide="ignore"):
        return (r + RESIDUES[0] * np.log(np.abs(r / RP - 1)) + RESIDUES[1] * np.log(np.abs(r / RM - 1))
                + LOG * np.log(r) - POLE / r)


def rho(r):
    """The radius sqrt(g_phiphi) = sqrt(r^2 + a_0^2/r^2) of the circle of coordinate radius r on the equator."""
    r = np.asarray(r, dtype=float)
    return np.sqrt(r * r + A0 * A0 / (r * r))


def slope2(r):
    """g_rr - (drho/dr)^2 on the equator of a slice of constant t, the square of dz/dr."""
    F = (r - RP) * (r - RM) * r ** 4 / ((r + 1) ** 2 * (r ** 4 + A0 * A0))
    d = (r - A0 * A0 / r ** 3) / math.sqrt(r * r + A0 * A0 / (r * r))
    return 1 / F - d * d


def away(gap=0.05):
    return lambda x, r: np.all([np.abs(r - z) > gap for z in (RP, RM)], axis=0) & (r > 1e-3)


# ---------------------------------------------------------------- the spacetime diagrams

def register_null(nr):
    nr.DIAGRAMS.extend((
        nr.Diagram(METRIC, "static", "radial", "$t$ and $r$", ("t", "r"), (0, 4, -2, 2), "$r/m$", "$ct/m$", HOLE, EQUATOR,
                   orient="ingoing", areal=True),
        nr.Diagram(METRIC, "eddington_finkelstein_ingoing", "finkelstein", "against $v - r$", ("v", "r"), (0, 4, -2, 2),
                   "$r/m$", "$(v - r)/m$", HOLE, EQUATOR, to_display=nr.FINKELSTEIN_IN, orient="ingoing", tau="v - r",
                   areal=True, step=0.001),
        nr.Diagram(METRIC, "eddington_finkelstein_outgoing", "finkelstein", "against $u + r$", ("u", "r"), (0, 4, -2, 2),
                   "$r/m$", "$(u + r)/m$", HOLE, EQUATOR, to_display=nr.FINKELSTEIN_OUT, orient="outgoing",
                   tau="u + r", areal=True, step=0.001),
    ))
    nr.CAPTIONS.update({
        (METRIC, "static", "radial"): [
            f"The plane of $t$ and $r$ {PLANE} at $P = 1/2$ and $a_0 = m^2/16$, the light cones narrowing to a line at the "
            "horizons $r_+ = 2m$ and $r_- = m/2$, with the throat $r = \\sqrt{a_0} = m/4$ inside $r_-$ and the second flat region "
            "beyond it as $r \\to 0$."],
        (METRIC, "eddington_finkelstein_ingoing", "finkelstein"): [
            f"The plane of $v$ and $r$ {PLANE} at $P = 1/2$ and $a_0 = m^2/16$, the ingoing rays at constant $v$ and the "
            "outgoing ones upright on the horizons $r_+ = 2m$ and $r_- = m/2$. Between them both edges of every future cone "
            "point to smaller $r$."],
        (METRIC, "eddington_finkelstein_outgoing", "finkelstein"): [
            f"The plane of $u$ and $r$ {PLANE} at $P = 1/2$ and $a_0 = m^2/16$, the outgoing rays at constant $u$ and the "
            "ingoing ones upright on the horizons $r_+ = 2m$ and $r_- = m/2$. Between them both edges of every future cone "
            "point to larger $r$, in the white hole."],
    })
    nr.CLOSED_FORMS.update({
        (METRIC, "static", "radial"): (lambda t, r: t + rstar(r), lambda t, r: t - rstar(r), away()),
        (METRIC, "eddington_finkelstein_ingoing", "finkelstein"): (lambda v, r: v, lambda v, r: v - 2 * rstar(r), away()),
        (METRIC, "eddington_finkelstein_outgoing", "finkelstein"): (lambda u, r: u + 2 * rstar(r), lambda u, r: u, away()),
    })


# ---------------------------------------------------------------- the embedding diagrams

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: static_views(eb, ck, src)
    eb.CAPTIONS.update({
        (METRIC, "outside"): [
            "The equator ($\\theta = \\pi/2$) at one moment of $t$ outside the outer horizon, joining a second exterior at "
            "the throat $r_+ = 2m$ ($P = 1/2$, $a_0 = m^2/16$)."],
        (METRIC, "inside"): [
            "The equator ($\\theta = \\pi/2$) at one moment of $t$ inside $r_-$, from the widest circle $r_-$ "
            "through a throat at $r = \\sqrt{a_0}$ on each side into a flat region as $r \\to 0$."],
    })


def _height(lo, hi):
    """The rise of the profile from the horizon lo to r = hi, by an independent quadrature of sqrt(g_rr - rho'^2) in
    s = sqrt|r - lo|, in which the integrand stays finite at the horizon."""
    sign = 1.0 if hi > lo else -1.0
    other = RM if lo == RP else RP

    def integrand(s):
        # s^2 g_rr with the factor r - lo = sign s^2 cancelled, so that the horizon end is no 0/0.
        r = lo + sign * s * s
        scaled = sign * (r + 1) ** 2 * (r ** 4 + A0 * A0) / ((r - other) * r ** 4)
        d = (r - A0 * A0 / r ** 3) / math.sqrt(r * r + A0 * A0 / (r * r))
        return 2 * math.sqrt(scaled - s * s * d * d)
    return quad(integrand, 0.0, math.sqrt(abs(hi - lo)), epsabs=1e-13, epsrel=1e-12, limit=400)[0]


def static_views(eb, ck, src):
    """The slice t = 0 outside r_+, through the outer bifurcation sphere into a second exterior, and inside r_-,
    through the inner bifurcation sphere, the widest circle, into the second region inside r_-, each side narrowing to
    a throat at r = sqrt(a_0) and opening into a flat region as r -> 0. g_rr - (drho/dr)^2 is positive on both (its
    least value 0.12 outside r_+ and 6.99 inside r_-), so flat space holds each; between the horizons g_rr < 0 and
    a slice of constant t is no moment of space."""
    name = "Loop quantum black hole"
    sl = eb.Slice(src, METRIC, "static", "r", "\\phi", {"t": 0, **eb.EQUATOR}, HOLE)
    found = sl.horizons()
    ck.add(f"{name}: the horizons are at 2m and m/2", abs(found[0] - RP) + abs(found[1] - RM), 1e-12)
    ck.stops(f"{name}, between the horizons", sl, np.linspace(RM, RP, 402)[1:-1])
    top, radii = 6.0, (3.0, 4.0, 5.0)
    size = 2 * top
    near, far = eb.two_sheets(ck, f"{name} outside", sl, RP, top, radii, size, [(RP, "horizon", "$r = r_+$")],
                              (" of the outer horizon", ""))
    for p in (near, far):
        ck.radius(f"{name} outside, {p.id}, rho = sqrt(r^2 + a_0^2/r^2)", p, rho, size)
    ck.form(f"{name} outside, against the quadrature of sqrt(g_rr - rho'^2)", near,
            lambda r: np.array([_height(RP, x) for x in np.atleast_1d(r)]), size)
    outside = eb.Surface([near, far])
    fig = eb.figure_of([outside], {"sheet": "cover"}, size)
    eb.ring_label(fig, [0, 0, 0], *near.at(RP), "$r = r_+$", dx=14)
    eb.ring_label(fig, [0, 0, 0], *near.at(4.0), "$4\\,m$")
    eb.ring_label(fig, [0, 0, 0], *near.at(top), "$6\\,m$")
    fig.legend("fill", "cover", "the exterior $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, $3m$ to $6m$")
    fig.legend("line", "r2", "the same radii on the other exterior")
    fig.legend("line", "horizon", "the throat $r = r_+$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    between = "Between the horizons $r$ is a time, and a slice of constant $t$ is no moment of space."
    views = [eb.view("outside", "Outside $r_+$", "$m$", [outside], fig.done(), settings=SETTINGS, stops=[between])]

    size = 2 * float(rho(LOW))
    marks = [(LOW, "r", None), (0.05, "r", None), (0.1, "r", None), (LEAST, "throat", "$r = \\sqrt{a_0}$"),
             (RM, "horizon", "$r = r_-$")]
    ends = (("edge", "the surface runs on into a flat region as $r \\to 0$"),
            ("join", "the inner horizon $r = r_-$, the widest circle"))
    lo = eb.Piece("inside", "sheet", sl, LOW, RM, 0.0, 1, ends, marks, size)
    lo.z = lo.z - lo.z[-1]
    hi = eb.Piece("other_inside", "sheet2", sl, LOW, RM, -lo.z[0], -1,
                  (("edge", "the surface runs on into the flat region of the other side as $r \\to 0$"),
                   ("join", "the inner horizon $r = r_-$")),
                  [(LOW, "r2", None), (0.05, "r2", None), (0.1, "r2", None), (LEAST, "throat", None)], size)
    for p in (lo, hi):
        ck.isometry(f"{name} inside, {p.id}", p)
        ck.radius(f"{name} inside, {p.id}, rho = sqrt(r^2 + a_0^2/r^2)", p, rho, size)
    ck.join(f"{name} inside, the two sides at r-", lo, RM, hi, RM)
    ck.form(f"{name} inside, against the quadrature of sqrt(g_rr - rho'^2)", lo,
            lambda r: np.array([-_height(RM, x) for x in np.atleast_1d(r)]), size)
    throat = lo.at(LEAST)[0]
    ck.add(f"{name} inside: the throat r = sqrt(a_0) is the smallest circle, of radius sqrt(2 a_0)",
           abs(throat - math.sqrt(2 * A0)) + max(0.0, throat - float(np.min(lo.rho))), 1e-9)
    inside = eb.Surface([lo, hi])
    fig = eb.figure_of([inside], {"sheet": "cover"}, size, eb.Camera(-90, 22))
    eb.ring_label(fig, [0, 0, 0], *lo.at(RM), "$r = r_-$", dx=10)
    eb.ring_label(fig, [0, 0, 0], *lo.at(LEAST), "$r = \\sqrt{a_0}$", dx=10)
    eb.ring_label(fig, [0, 0, 0], *lo.at(LOW), "$m/48$")
    fig.legend("fill", "cover", "the region $t$ and $r$ cover")
    fig.legend("line", "r", "$r$ constant, $m/48$, $m/20$, $m/10$")
    fig.legend("line", "r2", "the same radii in the other region")
    fig.legend("line", "throat", "the throats $r = \\sqrt{a_0}$")
    fig.legend("line", "horizon", "the widest circle $r = r_-$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    views.append(eb.view("inside", "Inside $r_-$", "$m$", [inside], fig.done(), settings=SETTINGS, stops=[between]))
    return views


# ---------------------------------------------------------------- the moments on the other drawings

def register_slices(sl):
    def marks(sign=0):
        """The moment t = 0 outside r_+ and inside r_-: along r in the static chart (sign 0), and in the ingoing (1)
        or outgoing (-1) chart as v = r_* or u = -r_*, each part crowding toward its horizon."""
        out = []
        for view_id in ("outside", "inside"):
            m, = sl.moments(METRIC, view_id)
            lo, hi = m.reach("static", "r")
            if not sign:
                out.append(sl.Mark(m, sl.along(0.0, lo, hi)))
                continue
            r = sl.near(lo, hi) if view_id == "outside" else (lo + hi) - sl.near(lo, hi)[::-1]
            out.append(sl.Mark(m, [np.column_stack([sign * rstar(r), r])]))
        return out
    sl.FLAT.update({
        (METRIC, "static", "radial"): lambda: marks(),
        (METRIC, "eddington_finkelstein_ingoing", "finkelstein"): lambda: marks(1),
        (METRIC, "eddington_finkelstein_outgoing", "finkelstein"): lambda: marks(-1),
    })
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: tower_views(cf, ck, src)
    text = ("The maximal extension, each point a 2-sphere, the Reissner-Nordström sequence of regions with a second flat "
            "region inside each inner horizon, $r \\to 0$ at its spatial infinity $i^0$.")
    cf.CAPTIONS.update({(METRIC, "static"): [text], (METRIC, "ingoing"): [text], (METRIC, "outgoing"): [text]})


def make_tower(cf, pl):
    """A tower of the two horizons whose tortoise coordinate is the closed form above, checked against the published
    metric: (dr_*/dr)^2 F G = 1, the roots of g^rr, and kappa = sqrt(G' F')/2 at each root."""
    sp = cf.sp
    r = pl.x1
    G, F = -pl.g[0, 0], pl.gi[1, 1]
    half = sp.Rational(1, 2)
    exact = (r + sp.Rational(4097, 1536) * sp.log(r / 2 - 1) - sp.Rational(17, 96) * sp.log(2 * r - 1)
             + sp.Rational(5, 512) * sp.log(r) - sp.Rational(1, 256) / r)
    assert sp.simplify(sp.diff(exact, r) ** 2 * F * G - 1) == 0, "dr*/dr is not 1/sqrt(FG)"
    assert sp.diff(exact, r).subs(r, 3) > 0, "r_* does not grow outward outside r_+"
    for root, kappa in ((2, sp.Rational(768, 4097)), (half, sp.Rational(48, 17))):
        assert F.subs(r, root) == 0 and G.subs(r, root) == 0, f"g^rr and g_tt do not vanish at {root}"
        assert sp.simplify(sp.sqrt(sp.diff(G, r) * sp.diff(F, r)).subs(r, root) / 2 - kappa) == 0, f"kappa at {root}"

    class Tower(cf.Tower):
        def __init__(self):
            self.roots = [sp.Integer(2), half]
            self.A = [sp.Rational(4097, 1536), -sp.Rational(17, 96)]
            self.kappa = [sp.Rational(768, 4097), sp.Rational(48, 17)]
            for Ai, ki in zip(self.A, self.kappa):
                assert abs(Ai) == 1 / (2 * ki), "a residue is not 1/2k"
            self.kp = float(self.kappa[0])
            self.Af = [float(a) for a in self.A]
            self.rf = [float(x) for x in self.roots]

        def rstar(self, x):
            return rstar(x)
    return Tower()


def tower_views(cf, ck, src):
    """Reissner and Nordstrom's tower with each inner cell a whole diamond: inside r_-, r_* -> -infinity as r -> 0, so
    r -> 0 is the spatial infinity i^0 of a second flat region, at the far corner (p, q) = (0, pi) of III, with null
    infinity on its two outer edges. Cells as in Hayward's drawing, conformal.hayward: the static chart covers the
    exterior I, the black hole II and the inner region III; the ingoing chart I, II and the inner region III' on the
    other side, where the cell's own time is r_* - v; the outgoing chart I, the white hole IV and the inner region
    below it, where the cell's own time is -u - r_*. Each is checked against its own published metric in each cell
    and to be continuous across both horizons."""
    name = "Loop quantum black hole"
    HALF, PI, Q4 = cf.HALF, cf.PI, cf.Q4
    pl = cf.Plane(src, METRIC, "static", ("t", "r"), cf.EQUATOR, HOLE)
    assert pl.g[0, 1] == 0
    T = make_tower(cf, pl)
    rp, rm = T.rf
    ck.limit(f"{name}: the surface gravities are 768/4097 and 48/17", [float(k) for k in T.kappa], list(KAPPA), 1e-12)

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
    p, q = T.pq("III", np.array([-6.0, 0.0, 6.0]), np.full(3, 1e-9))
    ck.limit(f"{name}: r -> 0 is the corner (p, q) = (0, pi) of III, the second region's spatial infinity",
             np.concatenate([p, q]), [0.0] * 3 + [PI] * 3, 1e-9)
    ck.finite(f"{name}: the Kretschmann scalar is finite at both horizons and at the throat",
              pl.kretschmann(np.zeros(3), np.array([rp, rm, LEAST])))
    ck.limit(f"{name}: the Kretschmann scalar falls to zero toward r = 0", pl.kretschmann(0.0, 1e-3), [0.0], 1e-9)

    def ingoing(w, r):
        w, r = np.broadcast_arrays(np.asarray(w, dtype=float), np.asarray(r, dtype=float))
        rs = T.rstar(r)
        p, q = np.empty(w.shape), np.empty(w.shape)
        for mask, c, t in ((r > rp, "I", w - rs), ((r < rp) & (r > rm), "II", w - rs), (r < rm, "III'", rs - w)):
            if mask.any():
                p[mask], q[mask] = T.pq(c, t[mask], r[mask])
        return p, q

    def outgoing(w, r):
        w, r = np.broadcast_arrays(np.asarray(w, dtype=float), np.asarray(r, dtype=float))
        rs = T.rstar(r)
        p, q = np.empty(w.shape), np.empty(w.shape)
        for mask, c, t, k in ((r > rp, "I", w + rs, 0), ((r < rp) & (r > rm), "IV", w + rs, 0),
                              (r < rm, "III'", -w - rs, -1)):
            if mask.any():
                p[mask], q[mask] = cell(c, k)(t[mask], r[mask])
        return p, q
    planes = {"ingoing": cf.Plane(src, METRIC, "eddington_finkelstein_ingoing", ("v", "r"), cf.EQUATOR, HOLE),
              "outgoing": cf.Plane(src, METRIC, "eddington_finkelstein_outgoing", ("u", "r"), cf.EQUATOR, HOLE)}
    for way, fmap, future in (("ingoing", ingoing, (1, -60)), ("outgoing", outgoing, (1, 60))):
        for part, lo, hi in (("outside r+", rp + 1e-3, 40), ("between the horizons", rm + 1e-3, rp - 1e-3),
                             ("inside r-", 1e-3, rm - 1e-3)):
            ck.chart(f"{name} {way}, {part}", planes[way], fmap, ck.uniform(-span, span), ck.uniform(lo, hi),
                     lambda w, r, future=future: future)
    w = np.array([-3.0, 0.0, 2.5])
    power = T.kp / float(T.kappa[1])
    for way, fmap, index, edge in (("ingoing", ingoing, 0, HALF), ("outgoing", outgoing, 1, -HALF)):
        ck.limit(f"{name} {way}: the map is continuous across r+",
                 fmap(w, np.full(3, rp + 1e-9)), fmap(w, np.full(3, rp - 1e-9)), 1e-6)
        # Across r_- the map is continuous and no more: on either side the coordinate that changes along the
        # ray closes on the same edge of the cell, its distance d from it having tan d proportional to
        # |r - r_-|^(kappa_+/kappa_-), the power 0.066, too slowly to compare the two sides at any distance a float
        # can hold, so each side is held to that law: ln tan d against ln|r - r_-| has the slope kappa_+/kappa_-.
        for side, text in ((1, "above"), (-1, "below")):
            # Powers of two, so that r_- +- d is the float it says, as 1/2 + 10^-13 is not.
            logs = [np.log(np.tan(np.abs(fmap(w, np.full(3, rm + side * d))[index] - edge))) for d in (2.0 ** -27, 2.0 ** -43)]
            ck.limit(f"{name} {way}: {text} r-, the map closes on the edge of its cell as (r - r_-)^(k+/k-)",
                     (logs[0] - logs[1]) / (16 * math.log(2)), [power] * 3, 1e-9)
    ck.limit(f"{name}: an ingoing ray keeps q = arctan e^(k v) through all three cells",
             ingoing(np.full(3, 0.7), np.array([3.0, 1.2, 0.3]))[1], [float(np.arctan(np.exp(T.kp * 0.7)))] * 3, 1e-12)
    ck.limit(f"{name}: an outgoing ray keeps p = -arctan e^(-k u) through all three cells",
             outgoing(np.full(3, 0.7), np.array([3.0, 1.2, 0.3]))[0], [-float(np.arctan(np.exp(-T.kp * 0.7)))] * 3, 1e-12)
    ck.limit(f"{name}: the ingoing and static coordinates put one event at one point",
             ingoing(2.0 + T.rstar(3.0), 3.0), T.pq("I", 2.0, 3.0), 1e-12)
    ck.limit(f"{name}: the outgoing and static coordinates put one event at one point",
             outgoing(2.0 - T.rstar(3.0), 3.0), T.pq("I", 2.0, 3.0), 1e-12)

    box = [-PI - 0.45, PI + 0.45, -2 * PI - 0.1, 2 * PI + 0.1]
    T0, T1 = box[2], box[3]
    polygons = dict(cf.CELL_POLYGON)
    CELLS = [("I", 0), ("I'", 0), ("II", 0), ("IV", 0), ("III", 0), ("III'", 0), ("III", -1), ("III'", -1),
             ("IV", 1), ("II", -1), ("I", 1), ("I'", 1), ("I", -1), ("I'", -1)]

    def polygon(c, k):
        return cf.clip_polygon([cf.point(pp + k * PI, qq + k * PI) for pp, qq in polygons[c]], T0, T1)

    def clipped(p, q):
        X, Tm = cf.xt(p, q)
        bad = (Tm < T0) | (Tm > T1)
        return np.where(bad, np.nan, p), np.where(bad, np.nan, q)

    def segment(v, cls, a, b, k):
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
        for c, k in CELLS:
            if c == "I":
                segment(v, "scri", (-HALF, 0), (-HALF, HALF), k)
                segment(v, "scri", (-HALF, HALF), (0, HALF), k)
                segment(v, "horizon", (0, 0), (0, HALF), k)
                segment(v, "horizon", (-HALF, 0), (0, 0), k)
            elif c == "I'":
                segment(v, "scri", (0, -HALF), (HALF, -HALF), k)
                segment(v, "scri", (HALF, -HALF), (HALF, 0), k)
                segment(v, "horizon", (0, 0), (HALF, 0), k)
                segment(v, "horizon", (0, -HALF), (0, 0), k)
            elif c in ("II", "IV"):
                sign = 1 if c == "II" else -1
                for a, b in (((0, 0), (HALF, 0)), ((HALF, 0), (HALF, HALF)), ((HALF, HALF), (0, HALF)), ((0, HALF), (0, 0))):
                    segment(v, "horizon", (sign * a[0], sign * a[1]), (sign * b[0], sign * b[1]), k)
            elif c == "III":
                segment(v, "scri", (0, HALF), (0, PI), k)
                segment(v, "scri", (0, PI), (HALF, PI), k)
            else:
                segment(v, "scri", (HALF, 0), (PI, 0), k)
                segment(v, "scri", (PI, 0), (PI, HALF), k)

    times = [c / T.kp for c in (-1.6, -0.6, 0, 0.6, 1.6)]
    rI = cf.nice_all(cf.even_radii(T, "I", 4, rp, np.inf), [rp])
    rII = cf.nice_all(cf.even_radii(T, "II", 4, rm, rp), [rm, rp])
    rIII = cf.nice_all(cf.even_radii(T, "III", 3, 0, rm, xmax=PI), [0, rm])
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
                v.layers.append({"kind": "point", "class": "infinity", "at": [round(sx * PI, 4), round(up * PI, 4)]})
                v.label_xt([sx * PI, up * PI], "$r \\to 0$", "l" if sx > 0 else "r", dx=6 * sx)
                v.label_xt([sx * HALF, up * PI + 0.3], "$r < r_-$", cls="region")
        v.label_xt([0, HALF + 0.1], "black hole", cls="region")
        v.label_xt([0, -HALF - 0.1], "white hole", cls="region")
        v.label_xt([Q4, Q4], "$r_+$", "tl", "small", dx=5, dy=1)
        v.label_xt([Q4, 3 * Q4], "$r_-$", "bl", "small", dx=5, dy=-1)

    outside, inside = cf.slices.moments(METRIC, "outside")[0], cf.slices.moments(METRIC, "inside")[0]

    def through(cells, k, far, near):
        p, q = cf.through_bifurcation(T, cells, far, near)
        return p + k * PI, q + k * PI
    out_line = through(("I'", "I"), 0, *outside.reach("static", "r")[::-1])
    in_reach = inside.reach("static", "r")

    views = []
    for vid, label, system, cover, k_inside in (
            ("static", "Static Spherical", "static", (("I", 0), ("II", 0), ("III", 0)), 0),
            ("ingoing", "Ingoing Eddington-Finkelstein", "eddington_finkelstein_ingoing",
             (("I", 0), ("II", 0), ("III'", 0)), 0),
            ("outgoing", "Outgoing Eddington-Finkelstein", "eddington_finkelstein_outgoing",
             (("I", 0), ("IV", 0), ("III'", -1)), -1)):
        v = cf.View(vid, label, box, system)
        for c, k in CELLS:
            v.fill("region", polygon(c, k))
        for c, k in cover:
            v.fill("cover", polygon(c, k))
        for c, k in CELLS:
            for r in radii[c]:
                v.curve("r", *clipped(*cell(c, k)(tt, np.full_like(tt, r))))
        if vid == "static":
            for c, k in CELLS:
                rr = cf.spread(*ranges[c], 600, 16)
                for t0 in times:
                    v.curve("t", *clipped(*cell(c, k)(np.full_like(rr, t0), rr)))
            v.legend("cover", "the regions $t$ and $r$ cover")
            v.legend("t", "$t$ constant")
        else:
            fmap, coordinate, kind = (ingoing, "v", "an ingoing") if vid == "ingoing" else (outgoing, "u", "an outgoing")
            for r0 in (0.0, rm, rp):
                rr = cf.spread(r0, rm if r0 == 0.0 else rp if r0 == rm else np.inf, 400, 14)
                for w in (-12, -8, -4, 0, 4, 8, 12):
                    v.curve("null", *clipped(*fmap(np.full_like(rr, w), rr)))
            v.legend("cover", f"the regions ${coordinate}$ and $r$ cover")
            v.legend("null", f"${coordinate}$ constant, {kind} light ray")
        edges(v)
        labels(v)
        v.set(fade={"top": 0.9, "bottom": 0.9})
        v.legend("r", "$r$ constant")
        v.legend("horizon", "the horizons $r_+ = 2m$ and $r_- = m/2$")
        v.legend("scri", "null infinity $\\mathscr{I}^\\pm$ of every flat region")
        v.set(settings=SETTINGS)
        v.slice(outside, [out_line])
        v.slice(inside, [through(("III'", "III"), k_inside, *in_reach)])
        views.append(v)
    return views


# ---------------------------------------------------------------- the curvature figure

CURVATURE_REACH = 4
K_SCALE = {"kind": "log", "from": 1e-4, "to": 1e4}
R_SCALE = {"kind": "symlog", "from": -10, "to": 10, "linear": 1e-2}


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: [curvature(cv, ck, src)]
    cv.RICCI_BESIDE.update({(METRIC, "hole"): "Schwarzschild's $R = 0$"})


def curvature(cv, ck, src):
    """Both published scalars of the static hole against r at m = 1, P = 1/2 and a_0 = 1/16, beside Schwarzschild's
    with r_s = 2m, whose horizon is the outer one. The Kretschmann scalar is finite everywhere, greatest near the
    least sphere r = sqrt(a_0), and falls to zero toward the second flat region at r -> 0. The other charts publish
    the same scalars."""
    name = METRIC
    params = {"m": 1.0, "P": 0.5, "a_0": A0}
    names, values = list(params), list(params.values())
    where = f"{name} hole"
    x_axis = cv.axis("$r/m$", 0, CURVATURE_REACH)
    panels = [{"id": f, "name": f"${f}\\,m^{n}$", "aspect": 2, "scale": scale, "ticks": cv.value_ticks(scale)}
              for f, n, scale in (("K", 4, K_SCALE), ("R", 2, R_SCALE))]
    cv.shape_checks(ck, where, [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    K = cv.nr_published(src, name, "static", "kretschmann", ["r"], names)
    R = cv.nr_published(src, name, "static", "ricci_scalar", ["r"], names)
    grr = cv.nr_published(src, name, "static", "inverse_metric_components", ["r"], names, ("r", "r"))
    K_s = cv.nr_published(src, "schwarzschild", "spherical", "kretschmann", ["r"], ["r_s"])
    R_s = cv.nr_published(src, "schwarzschild", "spherical", "ricci_scalar", ["r"], ["r_s"])
    out = np.linspace(0, CURVATURE_REACH, cv.SAMPLES)[1:]
    for system in ("eddington_finkelstein_ingoing", "eddington_finkelstein_outgoing"):
        for field, fn in (("kretschmann", K), ("ricci_scalar", R)):
            other = cv.nr_published(src, name, system, field, ["r"], names)
            ck(f"{where} the {system} chart publishes the static chart's {field}",
               np.allclose(other(out, *values), fn(out, *values), rtol=1e-12, atol=0))
    marks = [{"class": "horizon", "x": x} for x in cv.zeros(ck, f"{where} horizons", grr, 1e-9, CURVATURE_REACH, values)]
    ck(f"{where} its two horizons, r_- = m/2 and r_+ = 2m",
       len(marks) == 2 and all(abs(m["x"] - x) < 1e-9 for m, x in zip(marks, (RM, RP))), f"{marks}")
    fine = np.linspace(1e-3, CURVATURE_REACH, 40000)
    k = K(fine, *values)
    top = float(fine[int(np.argmax(k))])
    ck(f"{where} K is greatest, 487 m^-4, at r = 0.217 m, near the least sphere sqrt(a_0) = m/4",
       abs(top - 0.2168) < 2e-3 and abs(float(np.max(k)) / 487.1 - 1) < 1e-3, f"{top} {np.max(k)}")
    ck(f"{where} K falls to zero toward r = 0", float(K.exact([1e-3, *values])) < 1e-10)
    signs = cv.zeros(ck, f"{where} R", R, 1e-9, CURVATURE_REACH, values)
    ck(f"{where} R changes sign at r = 0.096 m and 0.281 m",
       len(signs) == 2 and abs(signs[0] - 0.0964) < 1e-3 and abs(signs[1] - 0.2813) < 1e-3, f"{signs}")
    curves = (cv.line_curves(ck, f"{where} Schwarzschild", "K", "reference", K_s, "r", x_axis, K_SCALE, height["K"], {"r_s": 2})
              + cv.line_curves(ck, f"{where} Schwarzschild", "R", "reference", R_s, "r", x_axis, R_SCALE, height["R"], {"r_s": 2})
              + cv.line_curves(ck, where, "K", "K", K, "r", x_axis, K_SCALE, height["K"], params)
              + cv.line_curves(ck, where, "R", "R", R, "r", x_axis, R_SCALE, height["R"], params))
    up, down = cv.beyond(K, x_axis, K_SCALE, values)
    ck(f"{where} K leaves its panel only below, toward the second flat region at r -> 0",
       not up and len(down) == 1 and down[0][0] <= 1e-3 and down[0][1] < 0.02, f"{up} {down}")
    up, down = cv.beyond(R, x_axis, R_SCALE, values)
    ck(f"{where} R stays in its panel", not up and not down, f"{up} {down}")
    return {
        "id": "hole", "label": "$P = 1/2$, $a_0 = m^2/16$", "kind": "line", "x": x_axis, "panels": panels,
        "curves": curves, "marks": marks,
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "reference", "Schwarzschild"],
                   ["line", "horizon", "horizon"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the static hole against $r$, beside "
                    "Schwarzschild's with $r_s = 2m$. The Kretschmann scalar is greatest, "
                    "$487/m^4$, at $r = 0.87\\sqrt{a_0}$, and falls to zero toward the second flat region at $r \\to 0$. "
                    "The Ricci scalar changes sign at $r = 0.096m$ and $r = 0.281m$."],
        "ricci_sentences": [[0, 2]],
        "settings": SETTINGS, "clip": "Log; signed log.",
        "per_scalar": cv.scalar_clips("Log.", "Signed log.", reference="Schwarzschild's $R = 0$"),
    }
