"""The drawings of the halos whose circular orbits share one speed, all at v = 1/2, in units of the length that
sets the rate of the time, r_0, or of the halo's edge r_b, the fluid's length L or the averaged pressure's
length r_c.

With g_rr = a and N = (r/r_0)^{1/4} a radial ray moves at dr/d(ct) = N/sqrt(a), so the cones close on the centre,
and the tortoise coordinate is r_* = (4/3) sqrt(a) r_0^{1/4} r^{3/4}, zero at the centre and without bound far away:
the plane of t and r_* is the half r_* > 0 of Minkowski's and its conformal diagram his triangle, with a timelike
singular centre. The halo that ends at r_b, where r_* = (8/3) r_b^{1/4} r^{3/4} inside, joins Schwarzschild's
exterior of r_s = r_b/2.

The perfect fluid with a constant has Z = 16/23 - (r/L)^{23/10}, zero at r_m = (16/23)^{10/23} L,
the equator of a space whose two halves are mirror images, each with a singular centre a finite r_* away, so
its conformal diagram is a strip between two timelike singular lines.

The embedding diagrams draw the equatorial plane at one t. A halo with g_rr = a constant is a cone, of slope
sqrt(a - 1) in flat space where a > 1 and sqrt(1 - a) in Minkowski space where a < 1, as it is for the scalar field,
whose slope is v^2, and for the conformally flat halo. flat_rotation_curve.md records each choice.
"""
import math

import numpy as np

METRIC = "flat_rotation_curve"
EQUATOR = {"theta": "pi/2", "phi": "0"}
HALF = {"v": "1/2", "r_0": "1"}
PARAMS = {"any_halo": HALF, "scalar_field": HALF, "proper_distance": {"v": "1/2", "ell_0": "1"},
          "scalar_constant": {**HALF, "C": "1"}, "perfect_fluid": HALF,
          "fluid_constant": {**HALF, "L": "1"}, "conformal": {"v": "1/2", "k": "sqrt(23)/3", "rho_0": "1"},
          "conformally_flat": HALF, "averaged_pressure": {**HALF, "w": "1/3", "r_c": "1"},
          "newtonian": {"v": "1/2", "r_b": "1"}}
MASS_FUNCTION = {"m": "r/6"}                     # no pressure along the radius: m = v^2 r/(1 + 2v^2)
SETTINGS = {"any_halo": "$v = 1/2$, $r_0 = 1$.", "scalar_field": "$v = 1/2$, $r_0 = 1$.",
            "scalar_constant": "$v = 1/2$, $C = 1$, $r_0 = 1$.",
            "perfect_fluid": "$v = 1/2$, $r_0 = 1$.", "fluid_constant": "$v = 1/2$, $r_0 = L = 1$.",
            "conformally_flat": "$v = 1/2$, $r_0 = 1$.", "averaged_pressure": "$v = 1/2$, $w = 1/3$, $r_0 = r_c = 1$.",
            "newtonian": "$v = 1/2$, $r_b = 1$."}
# g_rr of each halo with a constant one, at v = 1/2.
CONSTANT = {"scalar_field": 15 / 16, "perfect_fluid": 23 / 16, "any_halo": 3 / 2, "conformally_flat": 9 / 16, "newtonian": 2.0}
EQUATOR_OF_FLUID = (16 / 23) ** (10 / 23)        # Z = 0 of the perfect fluid with a constant, L = 1
SMALLEST = (21 / 16) ** (6 / 7)                  # Z = 0 of the averaged pressure, r_c = 1


# ---------------------------------------------------------------- spacetime diagrams

PLANE = "The plane of $t$ and $r$ ($\\theta = \\pi/2$, $\\phi = 0$) of "
SPHERE = ", each point in the diagram a 2-sphere of area $4\\pi r^2$"
BOX = (0, 3, -1.5, 1.5)
# system -> (box, horizontal axis, vertical axis, caption)
PLANES = {
    "any_halo": (BOX, "$r/r_0$", "$ct/r_0$",
                 PLANE + "the halo with no pressure along the radius ($v = 1/2$, $m = r/6$)" + SPHERE
                 + ", with the cones closing on the singular centre."),
    "scalar_field": (BOX, "$r/r_0$", "$ct/r_0$",
                     PLANE + "the scalar field halo ($v = 1/2$)" + SPHERE + ", with light from $r$ reaching the singular "
                     "centre in the time $ct = \\sqrt{5/3}\\,r_0^{1/4}r^{3/4}$."),
    "proper_distance": (BOX, "$\\ell/\\ell_0$", "$ct/\\ell_0$",
                        "The plane of $t$ and $\\ell$ ($\\theta = \\pi/2$, $\\phi = 0$) of the scalar field halo "
                        "($v = 1/2$), each point in the diagram a 2-sphere of area $64\\pi\\ell^2/15$, with light at "
                        "$d\\ell/dt = \\pm c(\\ell/\\ell_0)^{1/4}$."),
    "scalar_constant": (BOX, "$r/r_0$", "$ct/r_0$",
                        PLANE + "the scalar field halo with a constant ($v = 1/2$, $C = 1$)" + SPHERE
                        + ", with the cones opening toward the singular centre."),
    "perfect_fluid": (BOX, "$r/r_0$", "$ct/r_0$",
                      PLANE + "the perfect fluid halo ($v = 1/2$)" + SPHERE + ", with the cones closing on the "
                      "singular centre."),
    "fluid_constant": ((0, EQUATOR_OF_FLUID, -EQUATOR_OF_FLUID / 2, EQUATOR_OF_FLUID / 2), "$r/L$", "$ct/L$",
                       PLANE + "the perfect fluid with a constant ($v = 1/2$, $r_0 = L$)" + SPHERE
                       + ", with the cones closing on the singular centre and at the largest sphere, $r = 0.854L$."),
    "conformal": (BOX, "$\\rho/\\rho_0$", "$ct/\\rho_0$",
                  "The plane of $t$ and $\\rho$ ($\\theta = \\pi/2$, $\\phi = 0$) of the perfect fluid halo ($v = 1/2$, "
                  "$k = \\sqrt{23}/3$), each point in the diagram a 2-sphere of area $4\\pi\\Omega^2\\rho^2$, with light at "
                  "$d\\rho/dt = \\pm c/k$."),
    "conformally_flat": (BOX, "$r/r_0$", "$ct/r_0$",
                         PLANE + "the conformally flat halo ($v = 1/2$)" + SPHERE + ", with the cones closing on the "
                         "singular centre."),
    "averaged_pressure": ((SMALLEST, SMALLEST + 4, -2, 2), "$r/r_c$", "$ct/r_c$",
                          PLANE + "the halo with an averaged pressure ($v = 1/2$, $w = 1/3$, $r_0 = r_c$)" + SPHERE
                          + ", with the cones closing at the smallest sphere, $r = 1.26r_c$."),
    "newtonian": ((0, 1, -0.5, 0.5), "$r/r_b$", "$ct/r_b$",
                  PLANE + "the halo that ends at $r_b$ ($v = 1/2$)" + SPHERE + ", with light from $r_b$ reaching the "
                  "singular centre in the time $ct = 8r_b/3$."),
}


def register_null(nr):
    for system, (box, xlabel, ylabel, caption) in PLANES.items():
        x = {"proper_distance": "\\ell", "conformal": "\\rho"}.get(system, "r")
        extra = {"functions": MASS_FUNCTION, "input": "$m = r/6$, the mass function of no pressure along the radius at "
                 "$v = 1/2$"} if system == "any_halo" else {}
        nr.DIAGRAMS.append(nr.Diagram(METRIC, system, "radial", f"$t$ and ${x}$", ("t", x), box, xlabel, ylabel,
                                      PARAMS[system], EQUATOR, areal=system not in ("proper_distance", "conformal"),
                                      **extra))
        nr.CAPTIONS[(METRIC, system, "radial")] = [caption]


# ---------------------------------------------------------------- the moments on the diagrams

# system -> (embedding view, the chart its surface is cut from, r on it -> this chart's radius)
MOMENTS = {"any_halo": ("cluster", "any_halo", None), "scalar_field": ("scalar", "scalar_field", None),
           "proper_distance": ("scalar", "scalar_field", None), "scalar_constant": ("constant", "scalar_constant", None),
           "perfect_fluid": ("fluid", "perfect_fluid", None),
           "fluid_constant": ("closed", "fluid_constant", None), "conformal": ("fluid", "perfect_fluid", lambda r: r ** 0.75),
           "conformally_flat": ("flat", "conformally_flat", None),
           "averaged_pressure": ("averaged", "averaged_pressure", None), "newtonian": ("joined", "newtonian", None)}


def register_slices(sl):
    for system, (view, chart, change) in MOMENTS.items():
        sl.FLAT[(METRIC, system, "radial")] = (
            lambda view=view, chart=chart, change=change or (lambda r: r):
            sl.one(METRIC, lambda m: sl.along(0.0, *(change(r) for r in m.reach(chart, "r"))), view_id=view))
    sl.FLAT_METRICS.add(METRIC)


# ---------------------------------------------------------------- embedding diagrams

EMBEDDING_CAPTIONS = {
    "scalar": "The equatorial plane ($\\theta = \\pi/2$) of the scalar field halo at one $t$ ($v = 1/2$) in Minkowski space, "
              "a cone of slope $dZ/dr = v^2 = 1/4$ on which a circle of radius $\\ell$ is $2\\pi\\ell/\\sqrt{1 - v^4}$ long.",
    "fluid": "The equatorial plane ($\\theta = \\pi/2$) of the perfect fluid halo at one $t$ ($v = 1/2$) in flat space, a cone "
             "of slope $dz/dr = \\sqrt{7}/4$.",
    "cluster": "The equatorial plane ($\\theta = \\pi/2$) of the halo with no pressure along the radius at one $t$ ($v = 1/2$) "
               "in flat space, a cone of slope $dz/dr = \\sqrt{2}/2$.",
    "flat": "The equatorial plane ($\\theta = \\pi/2$) of the conformally flat halo at one $t$ ($v = 1/2$) in Minkowski space, "
            "a cone of slope $dZ/dr = \\sqrt{7}/4$.",
    "constant": "The equatorial plane ($\\theta = \\pi/2$) of the scalar field halo with a constant at one $t$ ($v = 1/2$, "
                "$C = 1$) in Minkowski space, approaching a light cone toward the singular centre.",
    "closed": "The equatorial plane ($\\theta = \\pi/2$) of the perfect fluid with a constant at one $t$ ($v = 1/2$, "
              "$r_0 = L$) in flat space, two mirror halves that meet at the largest circle, each with a singular centre.",
    "averaged": "The equatorial plane ($\\theta = \\pi/2$) of the halo with an averaged pressure at one $t$ ($v = 1/2$, "
                "$w = 1/3$, $r_0 = r_c$) in flat space, from the smallest circle, $r = 1.26r_c$, out toward a cone.",
    "joined": "The equatorial plane ($\\theta = \\pi/2$) of the halo that ends at $r_b$ at one $t$ ($v = 1/2$) in flat space, "
              "a cone of slope 1 joined to Flamm's paraboloid of $r_s = r_b/2$.",
}
LABELS = {"scalar": "Scalar field", "fluid": "Perfect fluid", "cluster": "No radial pressure", "flat": "Conformally flat",
          "constant": "Scalar field with a constant",
          "closed": "Perfect fluid with a constant", "averaged": "Averaged pressure", "joined": "Halo and exterior"}
MINKOWSKI = " Lengths are measured with $dX^2 + dY^2 - dZ^2$."


def register_embedding(eb):
    eb.DRAWN[METRIC] = lambda ck, src: embedding(eb, ck, src)
    for view, caption in EMBEDDING_CAPTIONS.items():
        eb.CAPTIONS[(METRIC, view)] = [caption]


def embedding(eb, ck, src):
    """The equatorial plane of each halo at t = 0: four cones, the scalar field with a constant, the perfect fluid's
    closed space, the averaged pressure's, and the halo joined to its exterior."""
    views = []
    at = {"t": 0, **eb.EQUATOR}
    centre = "the singular centre $r = 0$"

    def cut(system, space="flat", functions=None):
        return eb.Slice(src, METRIC, system, "r", "\\phi", at, PARAMS[system], functions=functions, space=space)

    def finish(view, pieces, fills, size, rings, legends, unit, settings, stops=None):
        surface = eb.Surface(pieces)
        fig = eb.figure_of([surface], fills, size)
        for (rho, z), text, side in rings:
            eb.ring_label(fig, [0, 0, 0], rho, z, text, side=side)
        for kind, cls, text in legends:
            fig.legend(kind, cls, text)
        fig.legend("line", "meridian", "$\\phi$ constant, every $15°$")
        views.append(eb.view(view, LABELS[view], unit, [surface], fig.done(), settings=settings, stops=stops))

    # The cones.
    top, size = 3.0, 6.0
    for view, system in (("scalar", "scalar_field"), ("fluid", "perfect_fluid"), ("cluster", "any_halo"),
                         ("flat", "conformally_flat")):
        a = CONSTANT[system]
        sl = cut(system, "minkowski" if a < 1 else "flat", MASS_FUNCTION if system == "any_halo" else None)
        cone = eb.Piece("cone", "sheet", sl, 0.0, top, 0.0, 1,
                        (("apex", centre), ("edge", "the cone runs on to $r \\to \\infty$")),
                        [(r, "r", None) for r in (1.0, 2.0)] + [(top, "r", None)], size)
        slope = math.sqrt(abs(a - 1))
        ck.isometry(f"{view}, the cone", cone)
        ck.form(f"{view}, the cone climbs at sqrt(|g_rr - 1|)", cone, lambda r, slope=slope: slope * r, size)
        ck.radius(f"{view}, the cone rho = r", cone, lambda r: r, size)
        finish(view, [cone], {"sheet": "cover"}, size,
               [(cone.at(1.0), "$r = r_0$", -1), (cone.at(top), "$3r_0$", -1)],
               [("fill", "cover", "the equatorial plane"), ("line", "r", "$r$ constant, at $r_0$, $2r_0$, and $3r_0$")],
               "$r_0$", SETTINGS[system] + (MINKOWSKI if a < 1 else "")
               + (" $m = r/6$." if system == "any_halo" else ""))

    # The scalar field with a constant: g_rr = (15/16)/(1 + (15/16) r^{-5/2}) < 1, so Minkowski space carries it.
    sl = cut("scalar_constant", "minkowski")
    lo = 0.5
    sheet = eb.Piece("sheet", "sheet", sl, lo, top, 0.0, 1,
                     (("edge", "the surface runs on to the singular centre, toward a light cone"),
                      ("edge", "the surface runs on to $r \\to \\infty$, toward the cone of slope $1/4$")),
                     [(r, "r", None) for r in (1.0, 2.0)] + [(top, "r", None)], size,
                     knots=tuple(np.linspace(lo, 1.5, 161)))

    def steep(r):
        return np.sqrt(1 - (15 / 16) / (1 + (15 / 16) * np.asarray(r, dtype=float) ** -2.5))

    def climb(r):
        grid = np.linspace(lo, top, 400001)
        rise = np.concatenate([[0.0], np.cumsum(0.5 * (steep(grid)[1:] + steep(grid)[:-1]) * np.diff(grid))])
        return np.interp(r, grid, rise)
    ck.isometry("constant, the sheet", sheet)
    ck.form("constant, the sheet climbs at sqrt(1 - g_rr)", sheet, climb, size)
    ck.radius("constant, the sheet rho = r", sheet, lambda r: r, size)
    finish("constant", [sheet], {"sheet": "cover"}, size,
           [(sheet.at(1.0), "$r = r_0$", -1), (sheet.at(top), "$3r_0$", -1)],
           [("fill", "cover", "the equatorial plane, $r \\ge r_0/2$"),
            ("line", "r", "$r$ constant, at $r_0$, $2r_0$, and $3r_0$")],
           "$r_0$", SETTINGS["scalar_constant"] + MINKOWSKI)

    # The perfect fluid with a constant: Z = 16/23 - r^{23/10} vanishes at the largest circle.
    sl = cut("fluid_constant")
    widest = sl.horizon_between(0.8, 0.9)
    ck.add("closed: the largest circle is r = (16/23)^(10/23) L", abs(widest - EQUATOR_OF_FLUID), 1e-12)
    size = 2 * widest
    marks = (0.25, 0.5, 0.75)
    lower = eb.Piece("half", "sheet", sl, 0.0, widest, 0.0, 1,
                     (("apex", centre), ("join", "the largest circle, $r = 0.854L$, where the mirror half begins")),
                     [(r, "r", None) for r in marks] + [(widest, "surface", None)], size)
    height = lower.at(widest)[1]
    upper = eb.Piece("mirror_half", "sheet2", sl, 0.0, widest, 2 * height, -1,
                     (("apex", "the singular centre of the mirror half"), ("join", "the largest circle, $r = 0.854L$")),
                     [(r, "r2", None) for r in marks], size)
    for piece in (lower, upper):
        ck.isometry(f"closed, {piece.id}", piece)
        ck.radius(f"closed, {piece.id}, rho = r", piece, lambda r: r, size)
    ck.join("closed, the two halves at the largest circle", lower, widest, upper, widest)
    finish("closed", [lower, upper], {"sheet": "cover", "sheet2": "cover"}, size,
           [(lower.at(widest), "$r = 0.854L$", 1), (lower.at(0.5), "$L/2$", -1)],
           [("fill", "cover", "the equatorial plane, both halves"),
            ("line", "r", "$r$ constant, at $L/4$, $L/2$, and $3L/4$"),
            ("line", "r2", "the same radii on the mirror half"),
            ("line", "surface", "the largest circle, where $Z = 0$")],
           "$L$", SETTINGS["fluid_constant"])

    # The averaged pressure: Z = 16/21 - (1/r)^{7/6} vanishes at the smallest circle.
    sl = cut("averaged_pressure")
    least = sl.horizon_between(1.2, 1.3)
    ck.add("averaged: the smallest circle is r = (21/16)^(6/7) r_c", abs(least - SMALLEST), 1e-12)
    top, size = SMALLEST + 4, 2 * (SMALLEST + 4)
    sheet = eb.Piece("sheet", "sheet", sl, least, top, 0.0, 1,
                     (("throat", "the smallest circle, $r = 1.26r_c$, where the chart ends"),
                      ("edge", "the surface runs on to $r \\to \\infty$, toward a cone of slope $0.56$")),
                     [(least, "surface", None)] + [(r, "r", None) for r in (2.0, 3.0, 4.0, 5.0)], size)
    ck.isometry("averaged, the sheet", sheet)
    ck.radius("averaged, the sheet rho = r", sheet, lambda r: r, size)
    finish("averaged", [sheet], {"sheet": "cover"}, size,
           [(sheet.at(least), "$r = 1.26r_c$", -1), (sheet.at(3.0), "$3r_c$", 1), (sheet.at(5.0), "$5r_c$", 1)],
           [("fill", "cover", "the equatorial plane"), ("line", "r", "$r$ constant, from $2r_c$ to $5r_c$"),
            ("line", "surface", "the smallest circle, where $Z = 0$")],
           "$r_c$", SETTINGS["averaged_pressure"])

    # The halo that ends at r_b, joined to Schwarzschild's exterior of r_s = r_b/2.
    inner = cut("newtonian")
    outer = eb.Slice(src, "schwarzschild", "spherical", "r", "\\phi", at, {"r_s": "1/2"})
    top, size = 2.5, 5.0
    halo = eb.Piece("halo", "star", inner, 0.0, 1.0, 0.0, 1,
                    (("apex", centre), ("join", "the edge of the halo, $r = r_b$")),
                    [(0.5, "r", None), (1.0, "surface", "$r = r_b$")], size)
    beyond = eb.Piece("exterior", "sheet", outer, 1.0, top, halo.at(1.0)[1], 1,
                      (("join", "the edge of the halo, $r = r_b$"), ("edge", "the paraboloid runs on to $r \\to \\infty$")),
                      [(r, "r", None) for r in (1.5, 2.0)] + [(top, "r", None)], size)
    for piece in (halo, beyond):
        ck.isometry(f"joined, {piece.id}", piece)
        ck.radius(f"joined, {piece.id}, rho = r", piece, lambda r: r, size)
    ck.form("joined, the halo's cone z = r", halo, lambda r: r, size)
    ck.form("joined, the exterior is Flamm's", beyond, lambda r: 1 + np.sqrt(2 * (r - 0.5)) - 1, size)
    ck.join("joined, the halo meets the exterior at r_b", halo, 1.0, beyond, 1.0)
    finish("joined", [halo, beyond], {"star": "star", "sheet": "cover"}, size,
           [(halo.at(1.0), "$r = r_b$", 1), (beyond.at(top), "$2.5r_b$", 1)],
           [("fill", "star", "the halo, $r \\le r_b$"), ("fill", "cover", "the exterior, Flamm's paraboloid"),
            ("line", "r", "$r$ constant, at $0.5r_b$, $1.5r_b$, $2r_b$, and $2.5r_b$"),
            ("line", "surface", "the edge of the halo, $r = r_b$")],
           "$r_b$", SETTINGS["newtonian"] + " Outside, $r_s = r_b/2$.")
    order = list(LABELS)
    return sorted(views, key=lambda v: order.index(v["id"]))


# ---------------------------------------------------------------- conformal diagrams

def halo_rstar(r, a=15 / 16):
    """r_* of a halo whose g_rr is the constant a, at v = 1/2 and r_0 = 1."""
    return 4 / 3 * math.sqrt(a) * np.asarray(r, dtype=float) ** 0.75


def joined_rstar(r):
    """r_* of the halo that ends at r_b = 1, and of Schwarzschild's exterior of r_s = 1/2, continuous at r_b."""
    r = np.asarray(r, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        outside = 8 / 3 + (r - 1) + 0.5 * np.log(np.abs(2 * r - 1))
    return np.where(r <= 1, 8 / 3 * np.abs(r) ** 0.75, outside)


def closed_table():
    """r and r_* of the perfect fluid with a constant at v = 1/2 and r_0 = L = 1, from the centre to the largest
    sphere: r = r_m (1 - s^2)^{4/3}, in which dr_*/ds is finite at both ends."""
    s = np.linspace(0.0, 1.0, 400001)
    base = 1 - s ** 2
    r = EQUATOR_OF_FLUID * base ** (4 / 3)
    # dr = -(8/3) r_m s (1 - s^2)^{1/3} ds, N = r^{1/4}, and Z = (16/23)(1 - (1 - s^2)^{46/15}).
    with np.errstate(invalid="ignore", divide="ignore"):
        root = np.sqrt((1 - base ** (46 / 15)) / s ** 2)
    root[0] = math.sqrt(46 / 15)
    integrand = 8 / 3 * EQUATOR_OF_FLUID ** 0.75 / (math.sqrt(16 / 23) * root)
    rise = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(s))])
    return r[::-1], (rise[-1] - rise)[::-1]


def closed_rstar(r, table=[]):
    if not table:
        table.append(closed_table())
    return np.interp(r, *table[0])


def register_conformal(cf):
    cf.DRAWN[METRIC] = lambda ck, src: conformal(cf, ck, src)
    cf.CAPTIONS[(METRIC, "halo")] = [
        "The scalar field halo ($v = 1/2$), each point in the diagram a 2-sphere, with a timelike singular centre. "
        "The plane is conformal to half of Minkowski's for every halo whose $g_{rr}$ is constant."]
    cf.CAPTIONS[(METRIC, "joined")] = [
        "The halo that ends at $r_b$ ($v = 1/2$) and Schwarzschild's exterior, each point in the diagram a 2-sphere, "
        "with a timelike singular centre."]
    cf.CAPTIONS[(METRIC, "closed")] = [
        "The perfect fluid with a constant ($v = 1/2$, $r_0 = L$) and its mirror half, each point in the diagram a "
        "2-sphere, with the largest sphere midway between two timelike singular centres."]


def conformal(cf, ck, src):
    HALF_PI, PI = cf.HALF, cf.PI
    views = []
    triangle = [[0, -PI], [PI, 0], [0, PI]]
    box = [-0.35, PI + 0.35, -PI - 0.25, PI + 0.25]

    def infinity(v):
        for spot, text, anchor, dx, dy in (([PI, 0], "$i^0$", "l", 6, 0), ([0, PI], "$i^+$", "b", 0, -6),
                                           ([0, -PI], "$i^-$", "t", 0, 6)):
            v.layers.append({"kind": "point", "class": "infinity", "at": cf.rounded(spot)})
            v.label_xt(spot, text, anchor, dx=dx, dy=dy)

    def centre(name, plane, chart):
        K = plane.kretschmann
        ck.diverges(f"{name}: the Kretschmann scalar diverges at the centre", K(0, 1e-2), K(0, 1e-3))
        p, q = chart(np.array([-3.0, 0.0, 3.0]), np.full(3, 1e-12))
        ck.limit(f"{name}: r -> 0 lands on the line X = 0", q - p, [0, 0, 0], 1e-5)

    # The scalar field halo.
    plane = cf.Plane(src, METRIC, "scalar_field", ("t", "r"), cf.EQUATOR, {"v": "1/2", "r_0": 1})

    def halo(t, r):
        return cf.mink_pq(t, halo_rstar(r))
    ck.chart("the scalar field halo", plane, halo, ck.uniform(-15, 15), ck.uniform(0.01, 20), lambda t, r: (1, 0))
    centre("the scalar field halo", plane, halo)
    for system, a in CONSTANT.items():
        if system in ("any_halo", "newtonian"):
            continue
        other = cf.Plane(src, METRIC, system, ("t", "r"), cf.EQUATOR, {"v": "1/2", "r_0": 1})
        ck.chart(f"{system} by the same map", other, lambda t, r, a=a: cf.mink_pq(t, halo_rstar(r, a)),
                 ck.uniform(-15, 15), ck.uniform(0.01, 20), lambda t, r: (1, 0))
    v = cf.View("halo", "Halo", box, "scalar_field")
    v.fill("region", triangle)
    v.fill("cover", triangle)
    for r in (0.25, 1.0, 2.0, 4.0):
        v.curve("r", *halo(cf.S_ALL, np.full_like(cf.S_ALL, r)))
    rr = np.concatenate([[0.0], np.exp(np.linspace(-12, 14, 400))])
    for t in (-6, -3, -1.5, 0, 1.5, 3, 6):
        v.curve("t", *halo(np.full_like(rr, t), rr))
    v.line("singular", [[[0, -PI], [0, PI]]], zig=True)
    v.line("scri", [[[0, PI], [PI, 0]], [[PI, 0], [0, -PI]]])
    infinity(v)
    v.label_xt([0, 0.25], "$r = 0$", "r", dx=-6)
    cf.label_on(v, halo(0, 1.0), "$r = r_0$")
    cf.label_on(v, halo(0, 4.0), "$4r_0$")
    v.legend("cover", "the region $t$ and $r$ cover")
    v.legend("r", "$r$ constant, at $r_0/4$, $r_0$, $2r_0$, and $4r_0$")
    v.legend("t", "$t$ constant")
    v.legend("singular", "the singular centre $r = 0$")
    v.legend("scri", "$r \\to \\infty$ along light rays")
    moment = cf.slices.moments(METRIC, "scalar")[0]
    lo, hi = moment.reach("scalar_field", "r")
    r = np.concatenate([[lo], np.geomspace(1e-9, hi, 200)])
    v.slice(moment, [halo(0 * r, r)])
    v.set(settings=SETTINGS["scalar_field"])
    views.append(v)

    # The halo that ends at r_b and Schwarzschild's exterior.
    inner = cf.Plane(src, METRIC, "newtonian", ("t", "r"), cf.EQUATOR, {"v": "1/2", "r_b": 1})
    outer = cf.Plane(src, "schwarzschild", "spherical", ("t", "r"), cf.EQUATOR, {"r_s": "1/2"})
    for slot in (0, 1):
        ck.limit(f"joined: g in slot {slot} is continuous at r_b", [float(inner.g[slot, slot].subs(inner.x1, 1))],
                 [float(outer.g[slot, slot].subs(outer.x1, 1))], 1e-12)

    def joined(t, r):
        return cf.mink_pq(t, joined_rstar(r))
    ck.chart("the halo that ends at r_b", inner, joined, ck.uniform(-10, 10), ck.uniform(0.005, 0.995), lambda t, r: (1, 0))
    ck.chart("its exterior", outer, joined, ck.uniform(-10, 10), ck.uniform(1.005, 15), lambda t, r: (1, 0))
    centre("the halo that ends at r_b", inner, joined)
    v = cf.View("joined", "Halo and exterior", box, "newtonian")
    v.fill("region", triangle)
    ps, qs = cf.mink_pq(cf.S_ALL, joined_rstar(1.0))
    v.fill("cover", [[0, -PI]] + [cf.point(a, b) for a, b in zip(ps, qs)] + [[0, PI]])
    for r in (0.1, 0.5):
        v.curve("r", *joined(cf.S_ALL, np.full_like(cf.S_ALL, r)))
    for r in (2.0, 4.0):
        v.curve("r2", *joined(cf.S_ALL, np.full_like(cf.S_ALL, r)))
    rr = np.concatenate([np.linspace(0, 1, 80)[:-1] ** 2, 1 + np.exp(np.linspace(-6, 8, 200)) - np.exp(-6)])
    for t in (-12, -6, -3, 0, 3, 6, 12):
        v.curve("t", *joined(np.full_like(rr, t), rr))
    v.curve("surface", ps, qs)
    v.line("singular", [[[0, -PI], [0, PI]]], zig=True)
    v.line("scri", [[[0, PI], [PI, 0]], [[PI, 0], [0, -PI]]])
    infinity(v)
    v.label_xt([HALF_PI, HALF_PI], "$\\mathscr{I}^+$", "bl", dx=5, dy=-3)
    v.label_xt([HALF_PI, -HALF_PI], "$\\mathscr{I}^-$", "tl", dx=5, dy=3)
    v.label_xt([0, 0.25], "$r = 0$", "r", dx=-6)
    cf.label_on(v, joined(0, 1.0), "$r = r_b$")
    v.legend("cover", "the halo, $r \\le r_b$")
    v.legend("r", "$r = r_b/10$ and $r_b/2$")
    v.legend("r2", "$r = 2r_b$ and $4r_b$")
    v.legend("t", "$t$ constant")
    v.legend("surface", "the edge of the halo, $r = r_b$")
    v.legend("singular", "the singular centre $r = 0$")
    v.legend("scri", "null infinity $\\mathscr{I}^\\pm$")
    moment = cf.slices.moments(METRIC, "joined")[0]
    lo, hi = moment.reach("newtonian", "r")[0], moment.reach("spherical", "r")[1]
    r = np.concatenate([[lo], np.geomspace(1e-9, 1, 200), np.linspace(1, hi, 100)[1:]])
    v.slice(moment, [joined(0 * r, r)])
    v.set(settings=SETTINGS["newtonian"] + " Outside, $r_s = r_b/2$.")
    views.append(v)

    # The perfect fluid with a constant and its mirror half, a strip of T = ct and X = r_* in units of L.
    plane = cf.Plane(src, METRIC, "fluid_constant", ("t", "r"), cf.EQUATOR, {"v": "1/2", "r_0": 1, "L": 1})
    width = float(closed_rstar(EQUATOR_OF_FLUID))

    def strip(t, r):
        x = closed_rstar(np.asarray(r, dtype=float))
        t = np.asarray(t, dtype=float)
        return (t - x) / 2, (t + x) / 2

    def mirror(t, r):
        x = 2 * width - closed_rstar(np.asarray(r, dtype=float))
        t = np.asarray(t, dtype=float)
        return (t - x) / 2, (t + x) / 2
    ck.chart("the perfect fluid with a constant", plane, strip, ck.uniform(-3, 3), ck.uniform(0.02, 0.84), lambda t, r: (1, 0))
    ck.chart("its mirror half", plane, mirror, ck.uniform(-3, 3), ck.uniform(0.02, 0.84), lambda t, r: (1, 0))
    centre("the perfect fluid with a constant", plane, strip)
    tall = 1.2 * width
    v = cf.View("closed", "Perfect fluid with a constant", [-0.25, 2 * width + 0.25, -tall, tall], "fluid_constant")
    v.fill("region", [[0, -tall], [2 * width, -tall], [2 * width, tall], [0, tall]])
    v.fill("cover", [[0, -tall], [width, -tall], [width, tall], [0, tall]])
    grid = np.linspace(-tall, tall, 41)
    for r in (0.25, 0.5, 0.75):
        v.curve("r", *strip(grid, np.full_like(grid, r)))
        v.curve("r2", *mirror(grid, np.full_like(grid, r)))
    rr = np.linspace(0, EQUATOR_OF_FLUID, 400)
    for k in (-1.0, 0.0, 1.0):
        v.curve("t", *strip(np.full_like(rr, k), rr))
        v.curve("t", *mirror(np.full_like(rr, k), rr))
    v.line("surface", [[[width, -tall], [width, tall]]])
    v.line("singular", [[[0, -tall], [0, tall]], [[2 * width, -tall], [2 * width, tall]]], zig=True)
    v.set(fade={"top": 0.3, "bottom": 0.3})
    v.label_xt([0, 0.15], "$r = 0$", "r", dx=-6)
    v.label_xt([2 * width, 0.15], "$r = 0$", "l", dx=6)
    v.legend("cover", "the half $t$ and $r$ cover")
    v.legend("r", "$r$ constant, at $L/4$, $L/2$, and $3L/4$")
    v.legend("r2", "the same radii on the mirror half")
    v.legend("t", "$ct$ constant, every $L$")
    v.legend("surface", "the largest sphere, $r = 0.854L$")
    v.legend("singular", "the singular centres")
    moment = cf.slices.moments(METRIC, "closed")[0]
    lo, hi = moment.reach("fluid_constant", "r")
    r = np.linspace(lo, hi, 300)
    here, there = strip(0 * r, r), mirror(0 * r, r[::-1])
    v.slice(moment, [(np.concatenate([here[0], there[0]]), np.concatenate([here[1], there[1]]))])
    v.set(settings=SETTINGS["fluid_constant"])
    views.append(v)
    return views


# ---------------------------------------------------------------- curvature figure

def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature(cv, ck, src)


def curvature(cv, ck, src):
    """K and the Ricci scalar against r, from the stored scalars, at v = 1/2: the scalar field halo, K = 56/(75 r^4)
    and R = -4/(5 r^2), beside the perfect fluid, 360/(529 r^4) and 4/(23 r^2); the halo that ends at r_b,
    297/(256 r^4) and 11/(16 r^2), and Schwarzschild's K = 3 r_b^2/r^6 outside."""
    views = []

    def published(system, field, params, metric=METRIC):
        return cv.Published(src, metric, system, field, ["r"], list(params))

    def panels_of(K_scale, R_scale, unit):
        panels = [{"id": "K", "name": f"$K\\,{unit}^4$", "aspect": 2, "scale": K_scale, "ticks": cv.value_ticks(K_scale)},
                  {"id": "R", "name": f"$R\\,{unit}^2$", "aspect": 2, "scale": R_scale, "ticks": cv.value_ticks(R_scale)}]
        cv.shape_checks(ck, METRIC, [p["aspect"] for p in panels])
        return panels, {p["id"]: cv.PLOT_W / p["aspect"] for p in panels}

    half = {"v": 0.5, "r_0": 1.0}
    both = ("kretschmann", "ricci_scalar")

    # The scalar field halo beside the perfect fluid.
    x_axis = cv.axis("$r/r_0$", 0.1, 3)
    scales = ({"kind": "log", "from": 1e-3, "to": 1e4}, {"kind": "symlog", "from": -1e2, "to": 1e2, "linear": 1e-2})
    panels, height = panels_of(*scales, "r_0")
    curves = []
    for system, reference, constants in (("scalar_field", False, (56 / 75, -4 / 5)),
                                         ("perfect_fluid", True, (360 / 529, 4 / 23))):
        for panel, field, scale, power, constant in zip(("K", "R"), both, scales, (4, 2), constants):
            f = published(system, field, half)
            rs = np.linspace(0.1, 3, 400)
            ck(f"{system}: {panel} r^{power} at v = 1/2", bool(np.allclose(f(rs, 0.5, 1.0) * rs ** power, constant, rtol=1e-12)))
            curves += cv.line_curves(ck, f"{METRIC} {system} {panel}", panel, "reference" if reference else panel, f, "r",
                                     x_axis, scale, height[panel], half)
    views.append({
        "id": "scalar", "label": "Scalar field", "kind": "line", "x": x_axis, "panels": panels, "curves": curves, "marks": [],
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "reference", "the perfect fluid halo"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the scalar field halo against $r$ ($v = 1/2$), "
                    "beside the perfect fluid halo's. The Kretschmann scalar is $56/(75r^4)$. "
                    "The Ricci scalar is $-4/(5r^2)$."],
        "ricci_sentences": [[0, 2]],
        "per_scalar": cv.scalar_clips("A logarithmic scale from $10^{-3}$ to $10^4$.",
                                      "A signed logarithmic scale from $-10^2$ to $10^2$, linear within $10^{-2}$."),
        "settings": SETTINGS["scalar_field"],
        "clip": "$K$ logarithmic, $10^{-3}$ to $10^4$; $R$ signed logarithmic, $-10^2$ to $10^2$, linear within $10^{-2}$.",
    })

    # The halo that ends at r_b and Schwarzschild's exterior.
    x_axis = cv.axis("$r/r_b$", 0.1, 3)
    scales = ({"kind": "log", "from": 1e-3, "to": 1e5}, {"kind": "log", "from": 1e-1, "to": 1e2})
    panels, height = panels_of(*scales, "r_b")
    edge = {"v": 0.5, "r_b": 1.0}
    curves = []
    for panel, field, scale, power, constant in zip(("K", "R"), both, scales, (4, 2), (297 / 256, 11 / 16)):
        f = published("newtonian", field, edge)
        rs = np.linspace(0.1, 1, 400)
        ck(f"newtonian: {panel} r^{power} at v = 1/2", bool(np.allclose(f(rs, 0.5, 1.0) * rs ** power, constant, rtol=1e-12)))
        curves += cv.line_curves(ck, f"{METRIC} newtonian {panel}", panel, panel, f, "r", x_axis, scale, height[panel],
                                 edge, (0.1, 1.0))
    vacuum = published("spherical", "kretschmann", {"r_s": 0.5}, "schwarzschild")
    ck("Schwarzschild's K at the edge is 3/r_b^4", abs(float(vacuum(np.array([1.0]), 0.5)[0]) - 3) < 1e-12)
    for cls, span in (("K", (1.0, 3.0)), ("reference", (0.5, 1.0))):
        curves += cv.line_curves(ck, f"{METRIC} exterior {cls}", "K", cls, vacuum, "r", x_axis, scales[0], height["K"],
                                 {"r_s": 0.5}, span)
    views.append({
        "id": "joined", "label": "Halo and exterior", "kind": "line", "x": x_axis, "panels": panels, "curves": curves,
        "marks": [{"class": "front", "x": 1.0}],
        "legend": [["line", "K", "$K$"], ["line", "R", "$R$"], ["line", "reference", "Schwarzschild's $K$"],
                   ["line", "front", "the edge"]],
        "caption": ["The Kretschmann scalar $K$ and the Ricci scalar $R$ of the halo that ends at $r_b$ against $r$ "
                    "($v = 1/2$). The Kretschmann scalar jumps at the edge from $297/(256r_b^4)$ to $3/r_b^4$. "
                    "The Ricci scalar is $11/(16r^2)$ in the halo and zero outside."],
        "ricci_sentences": [[0, 2]],
        "per_scalar": cv.scalar_clips("A logarithmic scale from $10^{-3}$ to $10^5$.",
                                      "A logarithmic scale from $10^{-1}$ to $10^2$."),
        "settings": SETTINGS["newtonian"] + " Outside, $r_s = r_b/2$.",
        "clip": "$K$ logarithmic, $10^{-3}$ to $10^5$; $R$ logarithmic, $10^{-1}$ to $10^2$.",
    })
    return views
