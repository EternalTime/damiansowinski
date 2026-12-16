"""The drawings of Lim's spike solution, Class. Quantum Grav. 25 (2008) 045014, arXiv:0710.0628, in the timelike area
gauge of Lim's (1), the spike (33)-(35) as Lim, Andersson, Garfinkle, and Pretorius print it in Phys. Rev. D 79 (2009)
123526, Appendix A, and the vacuum Bianchi type II solution (24)-(26) it is generated from.

Every drawing is at L = 1 and w = 3/2, where the spike forms and smooths out again. The singularity is reached as
tau -> infinity, so tau grows toward the past. Both charts carry the plane of tau and x at y = z = 0 with the metric
L^2 e^((lambda + tau)/2) (-e^(-2 tau) dtau^2 + dx^2), which t = e^(-tau) makes conformal to -dt^2 + dx^2 on t > 0, the
upper half of Minkowski's plane; nothing in the metric depends on y or z and nothing joins them to tau or x, so the
plane is totally geodesic. lim_spike.md beside this file records every choice.
"""
METRIC = "lim_spike"
SYSTEMS = ("spike", "bianchi_ii")
PLANE_FIXED = {"y": "0", "z": "0"}
PARAMS = {"L": 1, "w": "3/2"}
W = 1.5


# ---------------------------------------------------------------- the spacetime diagrams

def register_null(nr):
    import numpy as np
    up = ((0, 1), (-1, 0))
    for system in SYSTEMS:
        nr.DIAGRAMS.append(nr.Diagram(METRIC, system, "plane", "$\\tau$ and $x$", ("\\tau", "x"), (-3, 3, -4, 2),
                                      "$x$", "$-\\tau$", PARAMS, PLANE_FIXED, to_display=up, tau="-tau",
                                      families=nr.SIDEWAYS))
        # A ray keeps e^(-tau) + x or e^(-tau) - x, since dx/dtau = -+e^(-tau) on it.
        nr.CLOSED_FORMS[(METRIC, system, "plane")] = (lambda tau, x: np.exp(-tau) + x,
                                                     lambda tau, x: np.exp(-tau) - x, None)
    nr.CAPTIONS.update({
        (METRIC, "spike", "plane"): [
            "The plane of $\\tau$ and $x$ of the spike solution, drawn against $-\\tau$ ($y = z = 0$, $w = 3/2$), its "
            "null geodesics $x \\pm e^{-\\tau} = $ const, the light cones narrowing toward the singularity $\\tau \\to \\infty$, "
            "the spike on $x = 0$."],
        (METRIC, "bianchi_ii", "plane"): [
            "The plane of $\\tau$ and $x$ of the vacuum Bianchi type II solution, drawn against $-\\tau$ ($y = z = 0$, "
            "$w = 3/2$), its null geodesics $x \\pm e^{-\\tau} = $ const."],
    })


# ---------------------------------------------------------------- the moments on the spacetime diagram

def register_slices(sl):
    def marks():
        """Each embedded moment, the plane of y and z on the spike x = 0 at one tau, meets the plane of tau and x,
        at y = z = 0, in the one point (tau, 0)."""
        return [sl.Mark(m, points=[(m.time, 0.0)]) for m in sl.moments(METRIC)]
    sl.FLAT[(METRIC, "spike", "plane")] = marks
    sl.FLAT_METRICS.add(METRIC)
    hidden = ("the vacuum Bianchi type II solution the spike is generated from, another spacetime than the spike "
              "whose moments are embedded")
    sl.HIDDEN.update({(METRIC, "bianchi_ii", "plane"): hidden, (METRIC, "bianchi_ii"): hidden})


# ---------------------------------------------------------------- the conformal diagrams

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(cf, ck, src)
    cf.CAPTIONS.update({
        (METRIC, "spike"): [
            "The plane of $\\tau$ and $x$ of the spike solution in the upper half of Minkowski's diamond ($y = z = 0$, "
            "$p, q = \\arctan(e^{-\\tau} \\mp x)$), its singularity $\\tau \\to \\infty$ spacelike along the bottom."],
        (METRIC, "bianchi_ii"): [
            "The plane of $\\tau$ and $x$ of the vacuum Bianchi type II solution in the upper half of Minkowski's "
            "diamond ($y = z = 0$, $p, q = \\arctan(e^{-\\tau} \\mp x)$), its singularity $\\tau \\to \\infty$ spacelike "
            "along the bottom."],
    })


def kretschmann(cf, src, system):
    """The published Kretschmann scalar of a chart as a function of tau and x, at L = 1 and w = 3/2, read as the
    reader writes it, f and Q written out and nothing simplified: Plane.kretschmann simplifies the spike's whole
    scalar in tanh, cosh and exponentials, which sympy does not finish."""
    import sympy as sp
    _, entry, R = cf.nr.load(METRIC, system)
    src.note(METRIC, system, ["kretschmann"])
    K = R(cf.nr.strip_lhs(entry["kretschmann"])).subs({R.parameters["L"]: 1, R.parameters["w"]: sp.Rational(3, 2)})
    return sp.lambdify((R.symbol["\\tau"], R.symbol["x"]), K, "numpy")


def conformal_views(cf, ck, src):
    """Both planes of tau and x at L = 1 and w = 3/2, by p, q = arctan(e^-tau -+ x), checked against the published
    metric with tau growing toward the past, with the singularity tau -> infinity on T = 0 and the published
    Kretschmann scalar divergent there. Along a ray toward tau -> -infinity the factor e^((lambda + tau)/2) grows
    as t^((w + 2)^2/2 - 1/2)/4 on the spike and as t^(w + w^2/2)/2 on the type II solution, which is checked, so
    the affine parameter, its integral in t, grows without bound and the far edges are null infinity."""
    import numpy as np
    PI, HALF = cf.PI, cf.HALF

    def fmap(tau, x):
        return cf.mink_pq(np.exp(-np.asarray(tau, dtype=float)), x)
    growth = {"spike": ((W + 2) ** 2 - 1) / 2, "bianchi_ii": W + W * W / 2}
    names = {"spike": "Lim's spike", "bianchi_ii": "Lim's Bianchi type II solution"}
    box = [-PI - 0.35, PI + 0.35, -0.3, PI + 0.3]
    region = [[-PI, 0], [PI, 0], [0, PI]]
    moments = cf.slices.moments(METRIC)
    views = []
    for system in SYSTEMS:
        name = names[system]
        plane = cf.Plane(src, METRIC, system, ("\\tau", "x"), dict(PLANE_FIXED), PARAMS)
        ck.chart(name, plane, fmap, ck.uniform(-3, 4), ck.uniform(-5, 5), lambda tau, x: (-1, 0))
        K = kretschmann(cf, src, system)
        xs = ck.uniform(-2, 2, 50)
        # t = 1e-3 and 1e-4: K grows as e^(3.25 tau) toward the singularity on every x.
        ck.diverges(f"{name}: tau -> infinity is a curvature singularity",
                    K(np.full(50, 3 * np.log(10)), xs), K(np.full(50, 4 * np.log(10)), xs))
        p, q = fmap(np.full(50, 60.0), xs)
        ck.limit(f"{name}: tau -> infinity lands on T = 0 at X = 2 arctan(x)", np.concatenate([p + q, q - p]),
                 np.concatenate([np.zeros(50), 2 * np.arctan(xs)]), 1e-12)
        g00, _, g11, _, _, _ = plane.metric(np.array([-8.0, -12.0]), np.zeros(2), None)
        rate = float(np.log(g11[1] / g11[0]) / 4)
        ck.limit(f"{name}: g_xx grows as t^{growth[system]:g} as tau -> -infinity", rate, growth[system], 1e-6)
        v = cf.View(system, {"spike": "The spike", "bianchi_ii": "The Bianchi type II solution"}[system], box, system)
        v.fill("region", region)
        v.fill("cover", region)
        cf.grid(v, "r", lambda c, s: cf.mink_pq(s, c), (-4, -2, 0, 2, 4), cf.S_POS)
        cf.grid(v, "t", fmap, (2, 1, 0, -1, -2), cf.S_ALL)
        v.line("scri", [[[PI, 0], [0, PI]], [[0, PI], [-PI, 0]]])
        v.line("singular", [[[-PI, 0], [PI, 0]]], zig=True)
        for at, text, anchor, dx, dy in (((PI, 0), "$i^0$", "l", 6, 0), ((-PI, 0), "$i^0$", "r", -6, 0),
                                         ((0, PI), "$i^+$", "b", 0, -6)):
            v.layers.append({"kind": "point", "class": "infinity", "at": [round(at[0], 4), round(at[1], 4)]})
            v.label_xt(at, text, anchor, dx=dx, dy=dy)
        for sx in (1, -1):
            v.label_xt([sx * HALF, HALF], "$\\mathscr{I}^+$", "bl" if sx > 0 else "br", dx=5 * sx, dy=-3)
        v.label_xt([1.2, 0], "$\\tau \\to \\infty$", "t", dy=8)
        v.legend("cover", "the whole spacetime")
        v.legend("r", "$x$ constant, every $2$")
        v.legend("t", "$\\tau$ constant, every $1$")
        v.legend("scri", "null infinity $\\mathscr{I}^+$")
        v.legend("singular", "the singularity $\\tau \\to \\infty$")
        v.set(restriction="The plane $y = z = 0$ only, each point a single event.",
              settings="$L = 1$, $w = 3/2$; the same for every $w$.")
        if system == "spike":
            for m in moments:
                v.slice(m, points=[fmap(m.time, 0.0)])
        views.append(v)
    return views


# ---------------------------------------------------------------- the embedding diagram

NAMED = (-0.5, 0.0, 1.0, 2.0)     # the moments of the flat view, values of tau on the spike x = 0
STEP = 0.05                       # the movie's frames, one every 0.05 of tau
TOP = 3.0                         # the radius of the drawn disc, past the ring's longest reach, 2.8 at tau = -0.5


def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: ring_views(eb, ck, src)
    eb.CAPTIONS.update({
        (METRIC, "ring"): [
            "A ring of free particles at rest on the spike ($x = 0$, $y^2 + z^2 = 1$, $\\tau$ from $-0.5$ to $2$)"
            ", of area $\\pi e^{-\\tau}L^2$: a long ellipse that shrinks and turns as the ring approaches the Kasner "
            "state $2 - w$."],
    })


def ring_views(eb, ck, src):
    """The plane of y and z on the spike x = 0 of the spike chart, at the four events tau = -0.5, 0, 1 and 2, at
    L = 1 and w = 3/2: each flat, its metric e^(P - tau)(dy + Q dz)^2 + e^(-P - tau) dz^2 of constant coefficients,
    with Q = -(w/2) e^(-2 tau) on x = 0, so with a cross term. The ring of free particles at rest on y^2 + z^2 = 1
    stays at rest: the published Christoffel symbols have no Gamma^y_tautau or Gamma^z_tautau, and Gamma^x_tautau
    vanishes on x = 0, where x -> -x is a symmetry. Each moment is drawn through the frame that parallel transport
    carries along the world line of the ring's centre, dE_ia/dtau = E_ib Gamma^b_{tau a} with the published symbols
    on x = 0, from the coframe of the line element at tau = 0, dy - (3/4) dz and dz. E^T E is checked to be the
    published metric at every moment, by FlatPlane, and the ring's area to be pi e^(-tau)."""
    import math

    import numpy as np
    import sympy as sp
    from scipy.integrate import solve_ivp
    gamma, R = eb.published_christoffel(src, METRIC, "spike")
    tau, x = R.symbol["\\tau"], R.symbol["x"]
    at = {R.parameters["L"]: 1, R.parameters["w"]: sp.Rational(3, 2)}
    ck.exact("Lim's spike: no published Gamma^y_tautau or Gamma^z_tautau",
             not any(ix[0] in ("y", "z") and ix[1:] == ("\\tau", "\\tau") for ix in gamma))
    x_tt = gamma.get(("x", "\\tau", "\\tau"), sp.Integer(0))
    ck.exact("Lim's spike: Gamma^x_tautau vanishes on x = 0", sp.simplify(sp.sympify(x_tt).subs(x, 0)) == 0)
    turn = sp.Matrix(2, 2, lambda b, a: gamma.get((("y", "z")[b], "\\tau", ("y", "z")[a]), sp.Integer(0)))
    turn = sp.lambdify(tau, turn.subs(x, 0).subs(at), "numpy")

    def rate(s, E):
        return (E.reshape(2, 2) @ np.asarray(turn(s), dtype=float)).ravel()
    start = np.array([[1.0, -0.75], [0.0, 1.0]])
    ahead = solve_ivp(rate, (0.0, NAMED[-1] + 0.1), start.ravel(), dense_output=True, rtol=1e-12, atol=1e-14)
    behind = solve_ivp(rate, (0.0, NAMED[0] - 0.1), start.ravel(), dense_output=True, rtol=1e-12, atol=1e-14)

    def frame(s):
        s = float(s)
        return (ahead if s >= 0 else behind).sol(s).reshape(2, 2)

    def moment(s):
        return f"$\\tau = {s:g}$", s, {"tau": repr(s), "x": 0}, None
    moments, keys = eb.ring_moments(NAMED, STEP, lambda k: moment(NAMED[k]), moment)
    times = [s for _, s, _, _ in moments]
    frames = eb.ring_sequence(ck, src, "Lim's spike", METRIC, "spike", moments, TOP, PARAMS, axes=("y", "z"),
                              frame=frame)
    surfaces = [frames[i] for i in keys]
    reach = []
    for s, t in zip(frames, times):
        ring = s.curves[0].points[:360, :2]
        area = 0.5 * abs(float(np.sum(ring[:, 0] * np.roll(ring[:, 1], -1) - ring[:, 1] * np.roll(ring[:, 0], -1))))
        # The polygon through 360 points of an ellipse has sin(1 degree)/(1 degree) of its area.
        ck.add(f"Lim's spike, tau = {t:g}: the ring's area is pi e^(-tau)",
               abs(area / (math.sin(math.radians(1)) / math.radians(1)) - math.pi * math.exp(-t)), 1e-9)
        reach.append(float(np.max(np.hypot(ring[:, 0], ring[:, 1]))))
    ck.add("Lim's spike: the ring's longest reach stays inside the disc", max(0.0, max(reach) - 0.95 * TOP), 1e-12)
    longest = [float(np.linalg.svd(frame(t))[1][0]) for t in times]
    ck.add("Lim's spike: the ring's longest axis shrinks at every frame toward the singularity",
           max(0.0, max(b - a for a, b in zip(longest, longest[1:]))), 0.0)

    def heading(t):
        u = np.linalg.svd(frame(t))[0][:, 0]
        return math.degrees(math.atan2(u[1], u[0])) % 180
    turned = (heading(NAMED[0]) - heading(1.0)) % 180
    ck.add("Lim's spike: the ring's long axis turns through 71.5 degrees from tau = -0.5 to tau = 1",
           abs(turned - 71.5), 0.5)
    fig, played = eb.ring_movie(frames, 2 * TOP, "$\\tau$")
    fig.legend("fill", "cover", "the plane of $y$ and $z$")
    fig.legend("line", "particles", "the ring, twelve particles marked")
    fig.legend("line", "meridian", "lines from the centre, every $30°$")
    settings = "$L = 1$, $w = 3/2$, in a frame parallel transported along the ring's centre."
    return [eb.view("ring", "A ring of particles", "$L$", surfaces, fig.done(), movie=played, settings=settings)]


# ---------------------------------------------------------------- the curvature figure

BOX = ((-3, 3), (-2, 4))          # x, and tau from -2 to 4, the box of the spacetime diagram
CELLS = (120, 120)                # each a twentieth of a unit of x and of tau
K_SCALE = {"kind": "symlog", "from": -1e7, "to": 1e7, "linear": 1e-4}   # the colours of K L^4


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: [curvature(cv, ck, src)]


def curvature(cv, ck, src):
    """The spike's Kretschmann scalar over the plane of x and tau, at L = 1 and w = 3/2, the same at every y and z.
    The spike is a vacuum and the published Ricci scalar vanishes, so the figure is K alone: a map over |x| <= 3
    and -2 <= tau <= 4, the box of the spacetime diagram, in 120 cells across and 120 up, coloured on a signed
    logarithmic scale, linear within 10^-4 of zero, from -10^7 to 10^7 in units of 1/L^4, tau growing up the map
    toward the singularity.

    What the caption states is checked here, in sixty digits where floating point would lose it: the published
    Ricci scalar vanishes; K is the same at x and -x; far from the singularity every worldline nears the Kasner
    state w + 2 and K falls as e^((3 + (w + 2)^2) tau), measured at tau = -20 on x = 0, 1 and 10; toward it every
    worldline nears the state 2 - w and K grows as e^((3 + (2 - w)^2) tau), measured at tau = 40, the rates of the
    logarithmic chart of the Gowdy page, 3 + v^2 with v the Kasner state; K is positive on the spike x = 0
    throughout and greatest there at tau = 4; K takes both signs in the box; and the greatest and least values
    the clip gives, on a grid twice as fine as the map's."""
    import math

    import numpy as np
    L = 1.0
    (x0, x1), (t0, t1) = BOX
    x_axis, y_axis = cv.axis("$x$", x0, x1), cv.axis("$\\tau$", t0, t1)
    cv.shape_checks(ck, METRIC, [(x_axis["to"] - x_axis["from"]) / (y_axis["to"] - y_axis["from"])])
    scale = dict(K_SCALE)

    def read(field):
        return cv.nr_published(src, METRIC, "spike", field, ["x", "tau"], ["L", "w"])
    K, ricci = read("kretschmann"), read("ricci_scalar")
    rng = np.random.default_rng(2008)
    points = list(zip(rng.uniform(x0, x1, 12), rng.uniform(t0, t1, 12)))
    worst = max(abs(float(ricci.exact([xx, tt, L, W]))) for xx, tt in points)
    ck(f"{METRIC} the published Ricci scalar vanishes, in sixty digits", worst < 1e-40, f"worst {worst:.1e}")

    nx, ny = CELLS
    xs, ys, values = cv.cells(K, x_axis, y_axis, nx, ny, [L, W])
    ck(f"{METRIC} K is finite at every cell", np.all(np.isfinite(values)),
       f"from {np.min(values):.4e} to {np.max(values):.4e}")
    picks = sorted({(int(i), int(j)) for i, j in zip(rng.integers(0, nx, 40), rng.integers(0, ny, 40))}
                   | {(0, 0), (nx - 1, ny - 1), (nx // 2, ny - 1), (0, ny - 1)})
    cv.agrees(ck, f"{METRIC} map", K, [[xs[i], ys[j], L, W] for i, j in picks], [values[j, i] for i, j in picks])
    worst = max(abs(float(K.exact([xx, tt, L, W]) - K.exact([-xx, tt, L, W])) / float(K.exact([xx, tt, L, W])))
                for xx, tt in points)
    ck(f"{METRIC} K is the same at x and -x, in sixty digits", worst < 1e-40, f"worst {worst:.1e}")
    # In doubles the terms of K cancel near its zeros, to some 10^-9 of the largest value in a row.
    ck(f"{METRIC} the map is the same at x and -x",
       bool(np.all(np.abs(values - values[:, ::-1]) <= 1e-9 * np.max(np.abs(values), axis=1, keepdims=True))))

    def slope(xx, tt, step=1e-3):
        up, down = K.exact([xx, tt + step, L, W]), K.exact([xx, tt - step, L, W])
        return (math.log(abs(float(up))) - math.log(abs(float(down)))) / (2 * step)
    early, late = 3 + (W + 2) ** 2, 3 + (2 - W) ** 2
    rates = [slope(xx, -20.0) for xx in (0.0, 1.0, 10.0)]
    ck(f"{METRIC} K falls as e^((3 + (w + 2)^2) tau) far from the singularity, on every worldline",
       all(abs(r - early) < 1e-6 for r in rates), f"{rates} against {early}")
    rates = [slope(xx, 40.0) for xx in (0.0, 1.0, 10.0)]
    ck(f"{METRIC} K grows as e^((3 + (2 - w)^2) tau) toward the singularity, on every worldline",
       all(abs(r - late) < 1e-6 for r in rates), f"{rates} against {late}")

    fx, fy, fine = cv.cells(K, x_axis, y_axis, 2 * nx, 2 * ny, [L, W])
    spike = K(np.zeros_like(fy), fy, L, W)
    ck(f"{METRIC} K is positive on the spike x = 0 throughout", bool(np.all(spike > 0))
       and not cv.zeros(ck, f"{METRIC} K on x = 0", lambda tt, *p: K(np.zeros_like(np.asarray(tt, dtype=float)),
                                                                     tt, L, W), t0, t1, []))
    ck(f"{METRIC} K takes both signs in the box", bool(np.any(fine < 0)) and bool(np.any(fine > 0)))
    greatest = float(K.exact([0.0, float(t1), L, W]))
    ck(f"{METRIC} K is greatest at tau = 4 on x = 0", float(np.max(fine)) <= greatest * (1 + 1e-12),
       f"{greatest:.6e}")
    # The least value lies on the top edge, tau = 4, found there by the golden section.
    least_x = cv.golden(lambda xx: float(K(xx, float(t1), L, W)), 2.0, 3.0)
    least = float(K.exact([least_x, float(t1), L, W]))
    k = np.unravel_index(np.argmin(fine), fine.shape)
    ck(f"{METRIC} K is least at tau = 4 near x = +-{least_x:.2f}", float(np.min(fine)) >= least
       and k[0] == len(fy) - 1 and abs(abs(float(fx[k[1]])) - least_x) < (x1 - x0) / nx, f"{least:.6e}")
    ck(f"{METRIC} K stays inside its colours", scale["from"] < least and greatest < scale["to"])
    return {
        "id": "plane", "label": "the plane of $x$ and $\\tau$", "kind": "map", "x": x_axis, "y": y_axis,
        "colour": {"name": "$K\\,L^4$", "scale": scale, "ticks": cv.every_second(scale)},
        "map": {"metric": METRIC, "system": "spike", "scalar": "kretschmann", "x": "x", "y": "\\tau",
                "params": {"L": L, "w": W}, "nx": nx, "ny": ny,
                "cells": [[cv.rounded(v) for v in row] for row in values]},
        "marks": [],
        "legend": [],
        "caption": [
            "The Kretschmann scalar $K$ over $x$ and $\\tau$ ($w = 3/2$), even in $x$: vanishing as "
            "$e^{15.25\\tau}$ for $\\tau \\to -\\infty$ and growing as $e^{3.25\\tau}$ toward the singularity, of both "
            "signs beside the spike, positive on it."],
        "settings": "$L = 1$.",
        "clip": ("Signed logarithmic, linear within $10^{-4}$: greatest, "
                 f"${cv.tex_number(greatest)}/L^4$, on $x = 0$ at $\\tau = 4$, least, "
                 f"${cv.tex_number(least)}/L^4$, near $x = \\pm{least_x:.2f}$ there."),
    }
