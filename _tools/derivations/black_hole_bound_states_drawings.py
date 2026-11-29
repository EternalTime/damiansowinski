"""The drawings of the bound states of black holes.

Two pairs are drawn, both of Bates and Denef's charges (4, 0, 1, 0) at z = -l and (0, 1, 0, 4) at z = +l. The first is their own
example, tau = 1 + i/4 far away, with l = 38 sqrt(1853)/761 = 2.1495 Planck lengths: the axis, its conformal diagram, the plane
z = 0 of the embedding diagram and the curvature figure are its. The second has tau = (24 + 7i)/25, of modulus 1, where the
exchange of the two holes is a symmetry: c_u = c_v and c_q = c_p, so Sigma and omega are even in z, the midplane is totally
geodesic for the motions of no angular momentum, and l = 19 sqrt(7)/17 = 2.9570. The single hole is the first alone,
(4, 0, 1, 0) at tau = i/2, with r_u = 16 and r_p = 1. black_hole_bound_states.md beside this file records each choice.
"""
import functools
import math

import numpy as np
import sympy as sp

import black_hole_bound_states as bs

METRIC = bs.METRIC
EVEN_TAU = (sp.Rational(24, 25), sp.Rational(7, 25))
EXAMPLE, EVEN = bs.Pair(), bs.Pair(tau=EVEN_TAU)
L1, L2 = float(sp.N(EXAMPLE.l, 20)), float(sp.N(EVEN.l, 20))
C1 = [float(sp.N(x, 20)) for x in EXAMPLE.c]
C2 = [float(sp.N(x, 20)) for x in EVEN.c]
HOLES = ("$(4, 0, 1, 0)$ at $z = -l$ and $(0, 1, 0, 4)$ at $z = l$, with $\\tau = {tau}$ far away, so that "
         "$l = {l}\\,\\ell_P$.")
EXAMPLE_INPUT = HOLES.format(tau="1 + i/4", l="2.15")
EVEN_INPUT = HOLES.format(tau="(24 + 7i)/25", l="2.96")
RU, RP = 16, 1
ONE = {"r_u": RU, "r_p": RP}
ONE_SETTINGS = "$r_u = 16\\,\\ell_P$ and $r_p = \\ell_P$."
EQUATOR = {"theta": "pi/2", "phi": "0"}
AXIS = {"rho": "0", "phi": "0"}


def functions(pair, spherical=False):
    """Sigma and omega as the drawing programs read them, in the plain names of the chart's coordinates."""
    if spherical:
        r, theta = sp.symbols("r theta")
        rho, z = r * sp.sin(theta), r * sp.cos(theta)
    else:
        rho, z = sp.symbols("rho z")
    return {"Sigma": str(pair.sigma(rho, z)), "omega": str(pair.omega(rho, z))}


def on_the_plane(c, l, letter):
    """Sigma and omega on the plane midway between the holes, where both are at the distance s = sqrt(rho^2 + l^2) and (4.21) is
    omega = -kappa rho^2/(s^2 (s + l)), with no difference left to lose digits."""
    s = f"sqrt({letter}**2 + {l * l!r})"
    Q = [f"({x + y}/{s} - ({k!r}))" for x, y, k in zip(bs.GAMMA_1, bs.GAMMA_2, c)]
    return {"Sigma": f"sqrt(3*{Q[2]}**2*{Q[1]}**2 + 4*{Q[2]}**3*{Q[0]} + 4*{Q[1]}**3*{Q[3]} + 6*{Q[0]}*{Q[1]}*{Q[2]}*{Q[3]}"
                     f" - {Q[0]}**2*{Q[3]}**2)",
            "omega": f"-19*{letter}**2/(({letter}**2 + {l * l!r})*({s} + {l!r}))"}


def on_the_axis(c, l):
    """Sigma on the axis, where omega falls as rho^2 and its terms in the published metric vanish."""
    Q = [f"({x}/Abs(z + {l!r}) + {y}/Abs(z - {l!r}) - ({k!r}))" for x, y, k in zip(bs.GAMMA_1, bs.GAMMA_2, c)]
    return {"Sigma": f"sqrt(3*{Q[2]}**2*{Q[1]}**2 + 4*{Q[2]}**3*{Q[0]} + 4*{Q[1]}**3*{Q[3]} + 6*{Q[0]}*{Q[1]}*{Q[2]}*{Q[3]}"
                     f" - {Q[0]}**2*{Q[3]}**2)", "omega": "0*rho"}


# ---------------------------------------------------------------- the numbers

def sigma(rho, z, c=C1, l=L1):
    r1, r2 = np.sqrt(rho ** 2 + (z + l) ** 2), np.sqrt(rho ** 2 + (z - l) ** 2)
    Q = [x / r1 + y / r2 - k for x, y, k in zip(bs.GAMMA_1, bs.GAMMA_2, c)]
    return np.sqrt(bs.quartic(Q))


def omega(rho, z, l=L1):
    r1, r2 = np.sqrt(rho ** 2 + (z + l) ** 2), np.sqrt(rho ** 2 + (z - l) ** 2)
    return 19 / (2 * l) * ((l ** 2 - rho ** 2 - z ** 2) / (r1 * r2) + 1 - (z + l) / r1 + (z - l) / r2)


@functools.lru_cache(maxsize=None)
def _quad(kind, x):
    """The integral of the speed's inverse: along the axis from the middle of the stretch x lies in, across the even pair's
    midplane from the axis, and about the single hole from r = 1."""
    from scipy.integrate import quad
    if kind == "axis":
        start = -2 * L1 if x < -L1 else 2 * L1 if x > L1 else 0.0
        f = lambda z: float(sigma(0.0, z))
    elif kind == "midplane":
        start, f = 0.0, lambda r: math.sqrt(max(float(sigma(r, 0.0, C2, L2)) ** 2 - (float(omega(r, 0.0, L2)) / r) ** 2, 0.0)) if r > 1e-9 else float(sigma(0.0, 0.0, C2, L2))
    else:
        start, f = 1.0, lambda r: math.sqrt((1 + RU / r) * (1 + RP / r) ** 3)
    return quad(f, start, x, epsabs=1e-12, epsrel=1e-12, limit=400)[0]


def star(kind):
    return np.vectorize(lambda x: _quad(kind, float(x)), otypes=[float])


# ---------------------------------------------------------------- spacetime diagrams

def register_null(nr):
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "cylindrical", "axis", "the axis", ("t", "z"), (-12, 12, -12, 12), "$z/\\ell_P$", "$ct/\\ell_P$",
                   {}, AXIS, families=nr.SIDEWAYS, kretschmann=False, orient="vector", functions=functions(EXAMPLE),
                   input=EXAMPLE_INPUT,
                   lines=(("grr", "r", str(EXAMPLE.l), None), ("grr", "r", str(-EXAMPLE.l), None))),
        nr.Diagram(METRIC, "spherical", "midplane", "the midplane", ("t", "r"), (0, 12, -6, 6), "$r/\\ell_P$", "$ct/\\ell_P$",
                   {}, {"theta": "pi/2"}, functions=functions(EVEN, True), input=EVEN_INPUT, quotient="phi",
                   kretschmann=False, cone=nr.BTZ_CONE),
        nr.Diagram(METRIC, "single_hole", "radial", "$t$ and $r$", ("t", "r"), (0, 8, -4, 4), "$r/\\ell_P$", "$ct/\\ell_P$",
                   ONE, EQUATOR, areal=True),
    ])
    nr.CAPTIONS.update({
        (METRIC, "cylindrical", "axis"): [
            "The axis ($\\rho = 0$) through both holes, where $\\omega = 0$ and light moves at $dz/dt = \\pm c/\\Sigma$. The cones "
            "close at the horizons $z = \\pm l$, and $\\Sigma = 20.8$ midway between them."],
        (METRIC, "spherical", "midplane"): [
            "The plane midway between the holes ($\\theta = \\pi/2$), each point in the diagram a circle about the axis. The rays "
            "have no angular momentum and turn about the axis at $d\\phi/dt = c\\,\\omega/(\\Sigma^2r^2 - \\omega^2)$."],
        (METRIC, "single_hole", "radial"): [
            "One hole of charges $u_1 = 4$ and $p_1 = 1$ ($\\theta = \\pi/2$), each point in the diagram a 2-sphere. The cones close "
            "at the horizon $r = 0$, a sphere of radius $2\\,\\ell_P$."],
    })
    axis, plane, hole = star("axis"), star("midplane"), star("hole")
    nr.CLOSED_FORMS.update({
        (METRIC, "cylindrical", "axis"): (lambda t, z: t + axis(z), lambda t, z: t - axis(z),
                                          lambda t, z: np.abs(np.abs(z) - L1) > 0.05),
        (METRIC, "spherical", "midplane"): (lambda t, r: t + plane(r), lambda t, r: t - plane(r), None),
        (METRIC, "single_hole", "radial"): (lambda t, r: t + hole(r), lambda t, r: t - hole(r), lambda t, r: r > 0.05),
    })


# ---------------------------------------------------------------- the embedding diagrams

TOP = 10.0
THROAT_LO, HOLE_TOP = 1 / 20, 8.0


def circle(rho, z, c=C1, l=L1):
    """The circumference radius of the circle about the axis."""
    S = sigma(rho, z, c, l)
    return np.sqrt(S * rho ** 2 - omega(rho, z, l) ** 2 / S)


def hole_radius(r):
    return ((r + RU) * (r + RP) ** 3) ** 0.25


def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "two_holes")] = [
        "The plane $z = 0$ midway between the holes at one moment of $t$, in flat space, out to $\\rho = 10\\,\\ell_P$. The circle of "
        "coordinate radius $\\rho$ has the circumference $2\\pi\\sqrt{\\Sigma\\rho^2 - \\omega^2/\\Sigma}$."]
    em.CAPTIONS[(METRIC, "midplane")] = [
        "The plane midway between the holes ($\\theta = \\pi/2$) at one moment of $t$, in flat space, out to $r = 10\\,\\ell_P$, each "
        "circle of circumference $2\\pi\\sqrt{\\Sigma r^2 - \\omega^2/\\Sigma}$. The exchange of the two holes is a symmetry."]
    em.CAPTIONS[(METRIC, "one_hole")] = [
        "The equator ($\\theta = \\pi/2$) of the hole $(4, 0, 1, 0)$ alone at one moment of $t$, in flat space. Its circles close on "
        "the radius $2\\,\\ell_P$ down an infinitely long throat."]


def embedding_views(ck, src, em):
    views = []
    # The two planes between the holes.
    rings = (2.0, 4.0, 6.0, 8.0)
    for view_id, label, system, coordinate, at, table, told, c, l, letter in (
            ("two_holes", "Between the holes", "cylindrical", "\\rho", {"t": 0, "z": 0}, on_the_plane(C1, L1, "rho"), EXAMPLE_INPUT,
             C1, L1, "\\rho"),
            ("midplane", "The midplane", "spherical", "r", {"t": 0, "theta": "pi/2"}, on_the_plane(C2, L2, "r"), EVEN_INPUT,
             C2, L2, "r")):
        sl = em.Slice(src, METRIC, system, coordinate, "\\phi", at, functions=table)
        size = 2 * float(sl.rho_at(TOP))
        plane = em.Piece(view_id, "sheet", sl, 0.0, TOP, 0.0, 1,
                         (("axis", "the axis, midway between the holes"), ("edge", f"the surface runs on to ${letter} \\to \\infty$")),
                         [(r, "r", None) for r in rings] + [(TOP, "r", None)], size)
        name = f"Black hole bound states, {label}"
        ck.isometry(name, plane)
        ck.radius(f"{name}: the radius is sqrt(Sigma rho^2 - omega^2/Sigma)", plane, lambda r: circle(r, 0.0, c, l), size)
        one = em.Surface([plane])
        fig = em.figure_of([one], {"sheet": "cover"}, size)
        em.ring_label(fig, [0, 0, 0], *plane.at(4.0), f"${letter} = 4\\,\\ell_P$")
        em.ring_label(fig, [0, 0, 0], *plane.at(TOP), "$10\\,\\ell_P$")
        fig.legend("fill", "cover", f"the plane at one moment, which $t$, ${letter}$, and $\\phi$ cover")
        fig.legend("line", "r", f"${letter}$ constant, every $2\\,\\ell_P$")
        fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
        views.append(em.view(view_id, label, "$\\ell_P$", [one], fig.done(), system=system, input=told))

    sl = em.Slice(src, METRIC, "single_hole", "r", "\\phi", {"t": 0, "theta": "pi/2"}, ONE)
    size = 2 * float(sl.rho_at(HOLE_TOP))
    marks = (0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 6.0)
    throat = em.Piece("one_hole", "sheet", sl, THROAT_LO, HOLE_TOP, 0.0, 1,
                      (("edge", "the throat runs on without end toward the horizon $r = 0$, its circles closing on the radius "
                                "$2\\,\\ell_P$"),
                       ("edge", "the surface runs on to $r \\to \\infty$")),
                      [(THROAT_LO, "r", None)] + [(r, "r", None) for r in marks] + [(HOLE_TOP, "r", None)], size)
    ck.isometry("Black hole bound states, one hole", throat)
    ck.radius("Black hole bound states, one hole: the radius is ((r + r_u)(r + r_p)^3)^(1/4)", throat, hole_radius, size)
    ck.add("Black hole bound states, one hole: the horizon's radius is 2", abs(float(hole_radius(0.0)) - 2.0), 1e-12)
    one = em.Surface([throat])
    fig = em.figure_of([one], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *throat.at(THROAT_LO), "$r = \\ell_P/20$")
    em.ring_label(fig, [0, 0, 0], *throat.at(2.0), "$r = 2\\,\\ell_P$")
    em.ring_label(fig, [0, 0, 0], *throat.at(HOLE_TOP), "$8\\,\\ell_P$")
    fig.legend("fill", "cover", "the equator at one moment, which $t$ and $r > 0$ cover")
    fig.legend("line", "r", "$r$ constant, from $\\ell_P/20$ to $8\\,\\ell_P$")
    fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
    views.append(em.view("one_hole", "One hole", "$\\ell_P$", [one], fig.done(), system="single_hole", settings=ONE_SETTINGS))
    return views


# ---------------------------------------------------------------- the conformal diagram

ELL = 40.0


def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(ck, src, cf)
    cf.CAPTIONS[(METRIC, "between")] = [
        "The axis between the two holes ($\\rho = 0$, $-l < z < l$), each point in the diagram a single event."]
    cf.CAPTIONS[(METRIC, "beyond")] = [
        "The axis beyond the second hole ($\\rho = 0$, $z > l$), each point in the diagram a single event."]


def conformal_views(ck, src, cf):
    name = "Black hole bound states"
    plane = cf.Plane(src, METRIC, "cylindrical", ("t", "z"), {"phi": "0"}, {}, functions=on_the_axis(C1, L1), axis=("rho", 0))
    axis = star("axis")
    through = lambda t, z: cf.mink_pq(t, axis(z), ELL)
    box = [-cf.PI - 0.35, cf.PI + 0.35, -cf.PI - 0.25, cf.PI + 0.25]
    near = L1 - 1e-3
    ck.chart(f"{name}, the axis between the holes", plane, through, ck.uniform(-60, 60, 400), ck.uniform(-near, near, 400),
             lambda t, z: (1, 0))
    ck.chart(f"{name}, the axis beyond the second hole", plane, through, ck.uniform(-60, 60, 400), ck.uniform(L1 + 0.05, 30, 400),
             lambda t, z: (1, 0))
    ck.limit(f"{name}: Sigma diverges at each horizon and r_* with it",
             [1 / float(sigma(0.0, L1 - 1e-7)), 1 / float(sigma(0.0, L1 + 1e-7)), 1 / float(sigma(0.0, -L1 + 1e-7))], [0.0] * 3, 1e-4)
    views = []
    S = cf.S_ALL
    for view_id, label, marks, words in (
            ("between", "Between the holes", (-2.0, -1.5, 0.0, 1.5, 2.0), "$z$ constant, at $0$, $\\pm 1.5$, and $\\pm 2\\,\\ell_P$"),
            ("beyond", "Beyond a hole", (2.4, 3.0, 4.0, 8.0, 16.0), "$z$ constant, at $2.4$, $3$, $4$, $8$, and $16\\,\\ell_P$")):
        v = cf.View(view_id, label, box, "cylindrical")
        v.fill("region", cf.DIAMOND)
        v.fill("cover", cf.DIAMOND)
        for z in marks:
            v.curve("r", *through(S * 1.0, np.full_like(S, z)))
        cf.label_on(v, through(0, marks[2] if view_id == "beyond" else 0.0), "$z = 4\\,\\ell_P$" if view_id == "beyond" else "$z = 0$")
        for t in (-80, -40, -20, 0, 20, 40, 80):
            zs = (np.linspace(-near, near, 401) if view_id == "between" else L1 + np.geomspace(1e-3, 300, 401))
            v.curve("t", *through(np.full_like(zs, float(t)), zs))
        if view_id == "between":
            v.line("horizon", [[[cf.PI, 0], [0, cf.PI]], [[0, cf.PI], [-cf.PI, 0]], [[-cf.PI, 0], [0, -cf.PI]], [[0, -cf.PI], [cf.PI, 0]]])
            v.label_xt([cf.HALF, cf.HALF], "$z = l$", "bl", dx=5, dy=-3)
            v.label_xt([-cf.HALF, cf.HALF], "$z = -l$", "br", dx=-5, dy=-3)
            v.legend("horizon", "the horizons, $z = -l$ on the left and $z = l$ on the right")
        else:
            v.line("horizon", [[[0, cf.PI], [-cf.PI, 0]], [[-cf.PI, 0], [0, -cf.PI]]])
            v.line("scri", [[[cf.PI, 0], [0, cf.PI]], [[0, -cf.PI], [cf.PI, 0]]])
            v.label_xt([-cf.HALF, cf.HALF], "$z = l$", "br", dx=-5, dy=-3)
            v.label_xt([cf.HALF, cf.HALF], "$\\mathscr{I}^+$", "bl", dx=5, dy=-3)
            v.label_xt([cf.HALF, -cf.HALF], "$\\mathscr{I}^-$", "tl", dx=5, dy=3)
            for at, text, anchor, dx, dy in (((cf.PI, 0), "$i^0$", "l", 6, 0), ((0, cf.PI), "$i^+$", "b", 0, -6),
                                             ((0, -cf.PI), "$i^-$", "t", 0, 6)):
                v.layers.append({"kind": "point", "class": "infinity", "at": [round(at[0], 4), round(at[1], 4)]})
                v.label_xt(at, text, anchor, dx=dx, dy=dy)
            v.legend("horizon", "the horizon $z = l$ of the second hole")
            v.legend("scri", "null infinity $\\mathscr{I}^\\pm$")
        v.legend("cover", "the stretch of the axis, which $t$ and $z$ cover")
        v.legend("r", words)
        v.legend("t", "$ct$ constant, at $0$, $\\pm 20$, $\\pm 40$, and $\\pm 80\\,\\ell_P$")
        v.set(restriction="The axis $\\rho = 0$ only, a totally geodesic line.", input=EXAMPLE_INPUT)
        if view_id == "between":
            moment = cf.slices.moments(METRIC, "two_holes")[0]
            v.slice(moment, [], points=[through(0.0, 0.0)])
        views.append(v)
    return views


# ---------------------------------------------------------------- slices of the embedding's moments

def register_slices(sl):
    sl.FLAT[(METRIC, "cylindrical", "axis")] = lambda: [sl.Mark(sl.moments(METRIC, "two_holes")[0], points=[(0.0, 0.0)])]
    sl.FLAT[(METRIC, "spherical", "midplane")] = lambda: sl.one(
        METRIC, lambda m: sl.along(0.0, *m.reach("spherical", "r")), view_id="midplane")
    sl.FLAT[(METRIC, "single_hole", "radial")] = lambda: sl.one(
        METRIC, lambda m: sl.along(0.0, *m.reach("single_hole", "r")), view_id="one_hole")
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the curvature figure

BOX = ((0.0, 6.0), (-6.0, 6.0))
CELLS = (100, 200)


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    name = "black hole bound states"
    (r0, r1), (z0, z1) = BOX
    pair = functions(EXAMPLE)

    class Published(cv.Published):
        """The published scalar, whose sixty digits are taken by mpmath: the two functions written out leave it some seventy
        thousand operations long, on which sympy's own evaluation takes ten seconds a point."""

        def exact(self, values, digits=60):
            import mpmath
            if not hasattr(self, "many"):
                self.many = sp.lambdify(self.coords + self.params, self.expr, "mpmath", cse=True)
            with mpmath.workdps(digits + 10):
                return self.many(*(mpmath.mpf(float(v)) for v in values))

    K = Published(src, METRIC, "cylindrical", "kretschmann", ["rho", "z"], [], functions=pair)
    R = Published(src, METRIC, "cylindrical", "ricci_scalar", ["rho", "z"], [], functions=pair)
    rng = np.random.default_rng(38)
    x_axis, y_axis = cv.axis("$\\rho/\\ell_P$", r0, r1), cv.axis("$z/\\ell_P$", z0, z1)
    cv.shape_checks(ck, f"{name} map", [(x_axis["to"] - x_axis["from"]) / (y_axis["to"] - y_axis["from"])])
    # Toward each horizon, a sphere of radius 2, K tends to that of AdS_2 x S^2, 8/2^4, and R to 0, from every direction.
    near = [[1e-7 * math.sin(a), s * L1 + 1e-7 * math.cos(a)] for a in (0.3, 1.2, 2.0, 2.8) for s in (1, -1)]
    ck(f"{name}: K tends to 1/2 and R to 0 toward each horizon from every direction",
       all(abs(float(K.exact(p)) - 0.5) < 1e-5 and abs(float(R.exact(p))) < 1e-5 for p in near),
       f"{[float(K.exact(p)) for p in near[:2]]}")
    middle = [1e-3, 0.0]
    K0, R0 = float(K.exact(middle)), float(R.exact(middle))
    views = []
    for view_id, label, fn, scalar, letter, scale, words in (
            ("kretschmann", "The Kretschmann scalar", K, "kretschmann", "K\\,\\ell_P^4", {"kind": "log", "from": 1e-5, "to": 1e0},
             ["The Kretschmann scalar $K$ of the pair over the half plane of $\\rho$ and $z$, the same at every $t$ and $\\phi$. It is finite "
              f"everywhere, $1/(2\\ell_P^4)$ at each horizon and ${cv.tex_number(K0)}/\\ell_P^4$ midway between them."]),
            ("ricci", "The Ricci scalar", R, "ricci_scalar", "R\\,\\ell_P^2", {"kind": "log", "from": 1e-5, "to": 1e-1},
             ["The Ricci scalar $R$ of the pair over the half plane of $\\rho$ and $z$, positive wherever the scalar field varies. It "
              "vanishes at each horizon."])):
        xs, ys, values = cv.cells(fn, x_axis, y_axis, *CELLS, [])
        ck(f"{name} {view_id}: finite and positive at every cell", bool(np.all(np.isfinite(values)) and np.all(values > 0)),
           f"from {np.min(values):.4e} to {np.max(values):.4e}")
        ck(f"{name} {view_id}: inside its colours or clipped as the clip says", bool(np.max(values) < scale["to"]),
           f"{np.min(values):.4e} {np.max(values):.4e}")
        picks = sorted({(int(i), int(j)) for i, j in zip(rng.integers(0, CELLS[0], 40), rng.integers(0, CELLS[1], 40))}
                       | {(0, 0), (CELLS[0] - 1, 0), (0, CELLS[1] - 1), (CELLS[0] - 1, CELLS[1] - 1)})
        cv.agrees(ck, f"{name} {view_id} map", fn, [[xs[i], ys[j]] for i, j in picks], [values[j, i] for i, j in picks])
        low, high = float(np.min(values)), float(np.max(values))
        below = bool(low < scale["from"])
        views.append({
            "id": view_id, "label": label, "kind": "map", "x": x_axis, "y": y_axis,
            "colour": {"name": f"${letter}$", "scale": scale, "ticks": cv.value_ticks(scale)},
            "map": {"metric": METRIC, "system": "cylindrical", "scalar": scalar, "x": "\\rho", "y": "z", "params": {},
                    "functions": dict(pair), "nx": CELLS[0], "ny": CELLS[1],
                    "cells": [[cv.rounded(v) for v in row] for row in values]},
            "marks": [], "legend": [], "caption": words, "input": EXAMPLE_INPUT,
            "settings": "Lengths in $\\ell_P$.",
            "clip": f"Logarithmic, $10^{{{round(math.log10(scale['from']))}}}$ to $10^{{{round(math.log10(scale['to']))}}}$"
                    + (", with lower values in its darkest colour." if below else ".")})

    Kh = cv.Published(src, METRIC, "single_hole", "kretschmann", ["r"], ["r_u", "r_p"])
    Rh = cv.Published(src, METRIC, "single_hole", "ricci_scalar", ["r"], ["r_u", "r_p"])
    params = {"r_u": float(RU), "r_p": float(RP)}
    numbers = list(params.values())
    x_axis = cv.axis("$r/\\ell_P$", 0.0, 6.0)
    K_scale, R_scale = {"kind": "log", "from": 1e-4, "to": 1e0}, {"kind": "linear", "from": 0.0, "to": 0.008}
    panels = [{"id": "K", "name": "$K\\,\\ell_P^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
              {"id": "R", "name": "$R\\,\\ell_P^2$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]
    cv.shape_checks(ck, f"{name} line", [p["aspect"] for p in panels])
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    within = [1e-3, 6.0]
    curves = (cv.line_curves(ck, f"{name} one hole", "K", "K", Kh, "r", x_axis, K_scale, height["K"], params, within)
              + cv.line_curves(ck, f"{name} one hole", "R", "R", Rh, "r", x_axis, R_scale, height["R"], params, within))
    start = np.array([1e-9])
    ck(f"{name}: one hole has K = 1/2 and R = 0 at its horizon",
       abs(float(Kh(start, *numbers)[0]) - 0.5) < 1e-6 and abs(float(Rh(start, *numbers)[0])) < 1e-6)
    rr = np.linspace(1e-3, 6, 60001)
    peak = float(np.max(Rh(rr, *numbers)))
    at = float(rr[int(np.argmax(Rh(rr, *numbers)))])
    ck(f"{name}: one hole's curves stay inside their panels", not any(cv.beyond(Kh, x_axis, K_scale, numbers, within))
       and not any(cv.beyond(Rh, x_axis, R_scale, numbers, within)), f"R peaks at {peak:.5f}, r = {at:.4f}")
    views.append({
        "id": "one_hole", "label": "One hole", "kind": "line", "system": "single_hole", "x": x_axis, "panels": panels,
        "curves": curves, "marks": [], "legend": [["line", "K", "$K$"], ["line", "R", "$R$"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the hole $(4, 0, 1, 0)$ alone against $r$, with the horizon "
                    "at $r = 0$, where $K = 1/(2\\ell_P^4)$.",
                    f"The Ricci scalar vanishes there and is greatest, ${peak:.4f}/\\ell_P^2$, at $r = {at:.2f}\\,\\ell_P$."],
        "ricci_sentences": [[1, 0]],
        "per_scalar": cv.scalar_clips("Logarithmic, $10^{-4}$ to $1$.", "Linear, $0$ to $0.008$."),
        "settings": ONE_SETTINGS, "clip": "Logarithmic $K$ and linear $R$."})
    return views
