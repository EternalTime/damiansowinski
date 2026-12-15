"""The drawings of the black hole that Gimon and Hashimoto set in the supersymmetric Godel universe of five
dimensions.

Every drawing takes m = 1, the unit of every area, and j = 1/8 in units of 1/sqrt(m), so 8j^2m = 1/8. The
static hole's horizon is then r_H = sqrt(2m(1 - 8j^2m)) = sqrt(7/4) = 1.3229 sqrt(m) and its velocity of
light surface r_v = sqrt((1 - 8j^2m)/(4j^2)) = sqrt(14) = 3.7417 sqrt(m). The rotating hole is drawn at
l = -4jm = -sqrt(m)/2, where its horizon does not rotate, with horizons r_+ = sqrt(2) and r_- = 1/2 in units
of sqrt(m), and the charged hole at the same m, j and l with q = m/4.

The plane of t and r of each hole is drawn with the circles of phi, the fibre of sigma = d phi + cos theta
d psi, divided out, as the planes of BMPV's and of Gutowski and Reall's holes are: the quotient metric is
-(g_tt - g_tphi^2/g_phiphi) c^2dt^2 + g_rr dr^2, whose null curves are the projections of the null geodesics
with no angular momentum about phi, and which is Lorentzian only where g_phiphi > 0, inside the velocity
of light surface; every plane is drawn inside it.

The conformal diagram is not drawn. The empty universe has a closed timelike curve through every event, so
the future of every event is the whole universe, as for Godel's universe, and the hole's spacetime has no
region far from it where a boundary could be added: outside the velocity of light surface the circles of
phi are closed timelike curves. The Cartesian chart of the universe has no spacetime diagram: its plane
of t and x_1 through the origin has the flat metric -c^2dt^2 + dx_1^2, and every null geodesic launched
in it off the origin turns out of it into x_2. godel_black_hole_5d.md beside this file is the derivation.
"""
import math

import numpy as np

METRIC = "godel_black_hole_5d"
PARAMS = {"m": 1, "j": "1/8"}
ROTATING = {"m": 1, "j": "1/8", "l": "-1/2"}
CHARGED = {"m": 1, "j": "1/8", "l": "-1/2", "q": "1/4"}
M, J = 1.0, 0.125
R_H = math.sqrt(2 * M * (1 - 8 * J * J * M))
R_V = math.sqrt((1 - 8 * J * J * M) / (4 * J * J))
CONE = "future cone of no angular momentum"
SETTINGS = "$m = 1$, the unit of every area, and $j = 1/(8\\sqrt{m})$."
SETTINGS_ROTATING = "$m = 1$, $j = 1/(8\\sqrt{m})$, and $l = -4jm$, where the horizon does not rotate."
SETTINGS_CHARGED = "$m = 1$, $j = 1/(8\\sqrt{m})$, $l = -4jm$, and $q = m/4$."
AT = {"theta": "pi/2", "psi": "0"}
HIDDEN_REASON = ("The rotating and charged holes are other members of the family than the static hole whose "
                 "moment is embedded.")


def register_null(nr):
    # The Cartesian chart of the universe draws no plane: the plane of t and x_1 through the origin is flat,
    # and its null geodesics leave it (godel_black_hole_5d.md).
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "static", "radial", "$t$ and $r$", ("t", "r"), (0.3, 3.6, -1.65, 1.65),
                   "$r/\\sqrt{m}$", "$ct/\\sqrt{m}$", PARAMS, AT, orient="ingoing", quotient="phi", cone=CONE),
        nr.Diagram(METRIC, "rotating", "radial", "$t$ and $r$", ("t", "r"), (0.6, 3.6, -1.5, 1.5),
                   "$r/\\sqrt{m}$", "$ct/\\sqrt{m}$", ROTATING, AT, orient="ingoing", quotient="phi", cone=CONE),
        nr.Diagram(METRIC, "charged", "radial", "$t$ and $r$", ("t", "r"), (0.3, 3.4, -1.55, 1.55),
                   "$r/\\sqrt{m}$", "$ct/\\sqrt{m}$", CHARGED, AT, orient="ingoing", quotient="phi", cone=CONE),
    ])
    shadow = "Its null curves are the projections of the null geodesics with no angular momentum."
    plane = "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\psi = 0$) with the circles of $\\phi$ divided out. " + shadow
    nr.CAPTIONS.update({
        (METRIC, "static", "radial"): [
            plane + " The cones narrow to a line at the horizon $r^2 = 2m(1 - 8j^2m)$."],
        (METRIC, "rotating", "radial"): [
            plane + " The cones narrow to a line at the horizons $r = \\sqrt{2m}$ and $r = \\sqrt{m}/2$."],
        (METRIC, "charged", "radial"): [
            plane + " The cones narrow to a line at the two zeros of $V$."],
    })


def register_slices(sl):
    sl.FLAT[(METRIC, "static", "radial")] = lambda: slice_marks(sl)
    sl.FLAT_METRICS.add(METRIC)
    for system in ("rotating", "charged"):
        sl.HIDDEN[(METRIC, system, "radial")] = HIDDEN_REASON


def slice_marks(slices):
    """The moment t = 0 of the embedding, read in the static chart, on its own spacetime diagram: t = 0 along
    the same r."""
    m, = slices.moments(METRIC, "equator")
    lo, hi = m.reach("static", "r")
    return [slices.Mark(m, slices.along(0.0, lo, hi))]


# ---------------------------------------------------------------- the embedding diagram
#
# The moment t = 0 of the static chart on the equator theta = pi/2 at phi = 0: there sigma = d phi, so the
# plane of r and psi has the metric dr^2/V + (r^2/4) d psi^2 with V = 1 - r_H^2/r^2, and psi runs over 4 pi
# at fixed phi, Gimon and Hashimoto's eq. (2), so the slice sweeps psi = 2 psi' with psi' once round: each
# circle has the radius r, and z = r_H arcosh(r/r_H), the catenoid of Tangherlini's hole of five dimensions
# with the horizon r_H. The slice runs through the bifurcation surface into the other exterior.

TOP = 3.5
RADII = (1.75, 2.0, 2.5, 3.0)


def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "equator")] = [
        "The plane of $r$ and $\\psi$ on the equator $\\theta = \\pi/2$ at one moment of $t$, each circle of "
        "radius $r$. Its throat, the horizon, joins two exteriors."]


def embedding_views(ck, src, em):
    sl = em.Slice(src, METRIC, "static", "r", "\\psi", {"t": 0, "theta": "pi/2", "phi": 0}, PARAMS,
                  swept={"psi": "2*psi"})
    name = "Gimon-Hashimoto black hole, the equator"
    rh = sl.horizons()[0]
    ck.add(f"{name}: the horizon is sqrt(2m(1 - 8j^2m))", abs(rh - R_H), 1e-12)
    size = 2 * TOP
    end = "the surface runs on to $r \\to \\infty$"
    near = em.Piece("exterior", "sheet", sl, rh, TOP, 0.0, 1,
                    (("throat", "the throat $r^2 = 2m(1 - 8j^2m)$, where the other exterior begins"), ("edge", end)),
                    [(rh, "horizon", None)] + [(r, "r", None) for r in RADII] + [(TOP, "r", None)], size)
    far = em.Piece("other_exterior", "sheet2", sl, rh, TOP, 0.0, -1,
                   (("throat", "the throat $r^2 = 2m(1 - 8j^2m)$"), ("edge", end)),
                   [(r, "r2", None) for r in RADII] + [(TOP, "r2", None)], size)
    for p in (near, far):
        ck.isometry(f"{name}, {p.id}", p)
        ck.form(f"{name}, {p.id}, z = r_H arcosh(r/r_H)", p,
                lambda r, s=p.sense: s * rh * np.arccosh(np.maximum(np.asarray(r, dtype=float) / rh, 1.0)), size)
        ck.radius(f"{name}, {p.id}, rho = r", p, lambda r: np.asarray(r, dtype=float), size)
    ck.join(f"{name}, the two sheets at the throat", near, rh, far, rh)
    surface = em.Surface([near, far])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], rh, 0.0, "$r = 1.32\\sqrt{m}$", dx=14)
    em.ring_label(fig, [0, 0, 0], *near.at(TOP), "$3.5\\sqrt{m}$")
    fig.legend("fill", "cover", "one moment of $t$")
    fig.legend("line", "r", "$r$ constant, $1.75$ to $3.5\\sqrt{m}$")
    fig.legend("line", "r2", "the same radii on the other exterior")
    fig.legend("line", "horizon", "the horizon")
    fig.legend("line", "meridian", "$\\psi$ constant, every $30°$")
    return [em.view("equator", "The equator", "$\\sqrt{m}$", [surface], fig.done(), settings=SETTINGS)]


# ---------------------------------------------------------------- the curvature figure
#
# The published Kretschmann and Ricci scalars of the static chart against r, from inside the horizon to past
# the velocity of light surface. R = 16j^2(r^2 - m)/r^2 changes sign at r = sqrt(m), inside the horizon, and
# both scalars tend to the universe's, K = 2176 j^4 and R = 16 j^2, far away; at the drawing's j they are
# 0.53125/m^2 and 0.25/m.

X_LO, X_HI = 0.5, 4.0


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    params = {"m": M, "j": J}
    values = [M, J]
    K = cv.nr_published(src, METRIC, "static", "kretschmann", ["r"], ["m", "j"])
    R = cv.nr_published(src, METRIC, "static", "ricci_scalar", ["r"], ["m", "j"])
    x_axis = cv.axis("$r/\\sqrt{m}$", X_LO, X_HI)
    K_scale = {"kind": "log", "from": 1e-1, "to": 1e5}
    R_scale = {"kind": "symlog", "from": -1.0, "to": 1.0, "linear": 1e-3}
    panels = [{"id": "K", "name": "$K\\,m^2$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
              {"id": "R", "name": "$R\\,m$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]
    height = {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}
    cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
    curves = (cv.line_curves(ck, METRIC, "K", "K", K, "r", x_axis, K_scale, height["K"], params)
              + cv.line_curves(ck, METRIC, "R", "R", R, "r", x_axis, R_scale, height["R"], params))
    rs = np.linspace(X_LO, X_HI, cv.SAMPLES)
    ck(f"{METRIC} R is 16j^2(r^2 - m)/r^2 on the range drawn",
       np.allclose(R(rs, *values), 16 * J ** 2 * (rs ** 2 - M) / rs ** 2, rtol=1e-10, atol=1e-14))
    ck(f"{METRIC} K is positive on the range drawn", bool(np.all(K(rs, *values) > 0)))
    far = np.array([1e3])
    ck(f"{METRIC} far away K is 2176 j^4 and R is 16 j^2, the universe's",
       abs(float(K(far, *values)[0]) - 2176 * J ** 4) < 1e-5 and abs(float(R(far, *values)[0]) - 16 * J ** 2) < 1e-5)
    ck(f"{METRIC} both curves stay inside their panels",
       not any(cv.beyond(K, x_axis, K_scale, values)) and not any(cv.beyond(R, x_axis, R_scale, values)))
    return [{
        "id": "radial", "label": "against $r$", "kind": "line", "x": x_axis, "panels": panels,
        "curves": curves, "marks": [{"class": "horizon", "x": R_H}],
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "horizon", "the horizon"]],
        "caption": [
            "The Kretschmann scalar $K$ and the Ricci scalar $R$ of the static chart against $r$ ($8j^2m = 1/8$). "
            "Far away $K$ tends to the universe's $2176j^4$.",
            "The Ricci scalar is $R = 16j^2(r^2 - m)/r^2$, which vanishes at $r = \\sqrt{m}$, inside the horizon."],
        "ricci_sentences": [[1, 0]],
        "per_scalar": cv.scalar_clips("Logarithmic, $10^{-1}$ to $10^5$.",
                                      "Signed logarithmic, linear within $10^{-3}$ of zero, $-1$ to $1$."),
        "settings": SETTINGS,
        "clip": "$K$ logarithmic, $10^{-1}$ to $10^5$; $R$ signed logarithmic, $-1$ to $1$, linear within $10^{-3}$.",
    }]
