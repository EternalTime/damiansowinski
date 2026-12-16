"""The drawings of the invisibility cloak, flat spacetime in the coordinates of the spherical cloak of Pendry,
Schurig and Smith, Science 312, 1780 (2006), and of the cylindrical cloak of Cummer and coauthors, Phys. Rev. E
74, 036621 (2006), each with the inner radius a and the outer radius b.

Every drawing is at a = 1 and b = 2a, the radii of Greenleaf, Lassas, and Uhlmann's example, Math. Res. Lett. 10,
685 (2003), so b/(b - a) = 2. In either chart the point at distance R = 2(r - a) from the centre (or the axis) of
flat space is at the radius r of physical space:

    spacetime diagrams  the plane of t and r (theta = pi/2, phi = 0) and of t and rho (phi = 0, z = 0), whose
                        radial light rays are ct -+ 2r constant, closed forms;
    embedding diagram   the equator (the plane z = 0) at t = 0, a flat disc of radius b whose centre is the whole
                        circle r = a of the equator (the circle rho = a);
    conformal diagram   Minkowski's triangle of the plane of t and R, with p, q = arctan(ct -+ R), the chart
                        covering the strip 0 < R < b, whose edge R = 0 is the sphere r = a (the circle rho = a).

No curvature figure: both charts are flat, every curvature scalar zero. invisibility_cloak.md beside this file
records every choice.
"""
import numpy as np

METRIC = "invisibility_cloak"
SYSTEMS = ("spherical_cloak", "cylindrical_cloak")
A_, B_ = 1.0, 2.0
K_ = B_ / (B_ - A_)
PARAMS = {"a": 1, "b": 2}
RADIUS = {"spherical_cloak": "r", "cylindrical_cloak": "\\rho"}
FIXED = {"spherical_cloak": {"theta": "pi/2", "phi": "0"}, "cylindrical_cloak": {"phi": "0", "z": "0"}}
WHERE = {"spherical_cloak": "($\\theta = \\pi/2$, $\\phi = 0$)", "cylindrical_cloak": "($\\phi = 0$, $z = 0$)"}
SHAPE = {"spherical_cloak": "spherical", "cylindrical_cloak": "cylindrical"}
VIEW = {"spherical_cloak": "equator", "cylindrical_cloak": "plane"}
SETTINGS = "$a = 1$, $b = 2a$."


def flat_radius(r):
    """The distance from the centre (the axis) of flat space of the point at the radius r of physical space."""
    return K_ * (np.asarray(r, dtype=float) - A_)


# ---------------------------------------------------------------- the spacetime diagrams

def register_null(nr):
    for system in SYSTEMS:
        x = RADIUS[system]
        nr.DIAGRAMS.append(nr.Diagram(
            METRIC, system, "radial", f"$t$ and ${x}$", ("t", x), (0.8, 2.2, -0.7, 0.7),
            f"${x}/a$", "$ct/a$", PARAMS, FIXED[system]))
        nr.CAPTIONS[(METRIC, system, "radial")] = [
            f"The plane of $t$ and ${x}$ {WHERE[system]} across the shell of the {SHAPE[system]} cloak ($b = 2a$), "
            f"each radial light ray of slope $c\\,dt/d{x} = \\pm b/(b - a) = \\pm 2$."]
        nr.CLOSED_FORMS[(METRIC, system, "radial")] = (
            lambda t, r: t + K_ * r, lambda t, r: t - K_ * r, lambda t, r: (r > A_) & (r < B_))


# ---------------------------------------------------------------- the moment on the other drawings

def register_slices(sl):
    for system in SYSTEMS:
        def marks(system=system):
            m, = sl.moments(METRIC, VIEW[system])
            lo, hi = m.reach(system, RADIUS[system])
            return [sl.Mark(m, sl.along(0.0, lo, hi))]
        sl.FLAT[(METRIC, system, "radial")] = marks
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding_views(eb, ck, src)
    eb.CAPTIONS[(METRIC, "equator")] = [
        "The equator ($\\theta = \\pi/2$) of the spherical cloak ($b = 2a$) at one moment of $t$, a flat disc of "
        "radius $b$ whose centre is the whole circle $r = a$."]
    eb.CAPTIONS[(METRIC, "plane")] = [
        "The plane $z = 0$ of the cylindrical cloak ($b = 2a$) at one moment of $t$, a flat disc of radius $b$ whose "
        "centre is the whole circle $\\rho = a$."]


def embedding_views(eb, ck, src):
    """The slice t = 0 of each chart, theta = pi/2 or z = 0: g_rr = (b/(b - a))^2 and g_phiphi = (b/(b - a))^2 (r - a)^2,
    so the circumference radius is 2(r - a) at a = 1, b = 2, every circle r = constant has circumference 2 pi 2(r - a),
    and the surface is the flat disc of radius b, with r = a its centre."""
    views = []
    for system in SYSTEMS:
        x = RADIUS[system]
        fixed = {"t": 0, "theta": "pi/2"} if system == "spherical_cloak" else {"t": 0, "z": 0}
        name = f"Invisibility cloak, {SHAPE[system]}"
        sl = eb.Slice(src, METRIC, system, x, "\\phi", fixed, PARAMS)
        ck.plane(f"{name}, the slice t = 0", sl, np.linspace(A_ + 1e-3, B_ - 1e-3, 400))
        size = 2 * float(flat_radius(B_))
        centre = ("the circle $r = a$, a single point" if system == "spherical_cloak"
                  else "the circle $\\rho = a$, a single point")
        disc = eb.Piece("disc", "sheet", sl, A_, B_, 0.0, 1,
                        (("axis", centre), ("edge", f"the outer surface of the cloak ${x} = b$")),
                        [(v, "r", None) for v in (1.25, 1.5, 1.75, B_)], size)
        ck.isometry(f"{name}, the disc", disc)
        ck.radius(f"{name}, the disc of circumference radius 2({x} - a)", disc, flat_radius, size)
        ck.form(f"{name}, the disc z = 0", disc, np.zeros_like, size)
        surface = eb.Surface([disc])
        fig = eb.figure_of([surface], {"sheet": "cover"}, size, eb.FLAT_CAMERA)
        eb.ring_label(fig, [0, 0, 0], *disc.at(1.25), f"${x} = 1.25a$")
        eb.ring_label(fig, [0, 0, 0], *disc.at(B_), "$2a$")
        fig.legend("fill", "cover", f"the disc, which $t$ and ${x}$ cover")
        fig.legend("line", "r", f"${x}$ constant, at $1.25a$, $1.5a$, $1.75a$, and $2a$")
        fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
        label = "The equator" if system == "spherical_cloak" else "The plane $z = 0$"
        views.append(eb.view(VIEW[system], label, "$a$", [surface], fig.done(), settings=SETTINGS))
    return views


# ---------------------------------------------------------------- the conformal diagram

def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal_views(cf, ck, src)
    cf.CAPTIONS[(METRIC, "spherical_cloak")] = [
        "The shell of the spherical cloak ($b = 2a$) in the conformal diagram of Minkowski space, each point in the diagram a 2-sphere, "
        "the sphere $r = a$ on the centre line."]
    cf.CAPTIONS[(METRIC, "cylindrical_cloak")] = [
        "The shell of the cylindrical cloak ($b = 2a$) on the plane $\\phi = 0$, $z = 0$, in the conformal diagram of Minkowski "
        "space, the circle $\\rho = a$ on the axis."]


def conformal_views(cf, ck, src):
    """Minkowski's triangle of the plane of t and R, R = 2(r - a) the distance from the centre of flat space, with
    p, q = arctan(ct -+ R): the chart covers the strip 0 < R < b, between the centre line X = 0, the image of the
    sphere r = a (the circle rho = a), and the curve R = b, which runs from i- to i+. Each chart is checked against
    its own published metric on the strip."""
    PI = cf.PI
    box = [-0.35, PI + 0.35, -PI - 0.25, PI + 0.25]
    t = cf.S_ALL

    def pq(t, r):
        return cf.mink_pq(t, flat_radius(r))

    edge_p, edge_q = pq(t, np.full_like(t, B_))
    strip = [[0.0, -PI]] + [cf.rounded(cf.point(p, q)) for p, q in zip(edge_p, edge_q)] + [[0.0, PI]]
    views = []
    for system in SYSTEMS:
        x = RADIUS[system]
        name = f"Invisibility cloak, {SHAPE[system]}"
        plane = cf.Plane(src, METRIC, system, ("t", x), FIXED[system], PARAMS)
        ck.chart(name, plane, pq, ck.uniform(-20, 20), ck.uniform(A_ + 1e-3, B_ - 1e-3), lambda t, r: (1, 0))
        p, q = pq(np.array([-3.0, 0.0, 3.0]), np.full(3, A_))
        ck.limit(f"{name}: {x} = a lands on the centre line X = 0", q - p, [0.0] * 3, 1e-12)
        p, q = pq(np.array([0.0]), np.array([B_]))
        ck.limit(f"{name}: {x} = b at t = 0 lands at X = 2 arctan(b)", [q[0] - p[0]], [2 * np.arctan(B_)], 1e-12)
        v = cf.View(system, "Spherical cloak" if system == "spherical_cloak" else "Cylindrical cloak", box, system)
        v.fill("region", cf.TRIANGLE)
        v.fill("cover", strip)
        rs = np.linspace(A_, B_, 300)
        for r0 in (1.25, 1.5, 1.75, B_):
            v.curve("r", *pq(t, np.full_like(t, r0)))
        for t0 in (-2, -1, 0, 1, 2):
            v.curve("t", *pq(np.full_like(rs, t0), rs))
        cf.triangle_edges(v, f"${x} = a$")
        cf.label_on(v, pq(0, B_), f"${x} = b$")
        v.legend("cover", f"the shell, which $t$ and ${x}$ cover")
        v.legend("r", f"${x}$ constant, at $1.25a$, $1.5a$, $1.75a$, and $2a$")
        v.legend("t", "$ct$ constant, in units of $a$")
        middle = "centre" if system == "spherical_cloak" else "axis"
        v.legend("centre", f"the {middle} of flat space, the image of ${x} = a$")
        v.set(settings=SETTINGS)
        if system == "cylindrical_cloak":
            v.set(restriction="The plane $\\phi = 0$, $z = 0$ only, each point in the diagram a single event.")
        moment, = cf.slices.moments(METRIC, VIEW[system])
        lo, hi = moment.reach(system, x)
        along = np.linspace(lo, hi, 2)
        v.slice(moment, [pq(0 * along, along)])
        views.append(v)
    return views
