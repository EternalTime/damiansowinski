"""The drawings of the black ring whose 2-sphere spins, Figueras's chart, hep-th/0505244.

Every drawing takes R = 1, the unit of every length, a = R/5 and nu = 1/2, so 2a/R = 2/5 < nu < 1 + a^2/R^2
and 1 + nu y + a^2 y^2/R^2 = (y + 5/2)(y + 10)/25: the horizon is y_h = -5/2 and the inner root y = -10.
On the axis x = -1 and x = 1 the ergosurface meets the horizon, and on x = 0 it is y = -1/nu = -2. The axes
x = -1 and y = -1 close smoothly with the period 2 pi/sqrt(1 - nu + a^2/R^2) = 2 pi sqrt(50/27) of psi and phi.

The spacetime diagram is the plane of the ring outside it, x = -1 at psi = phi = 0: x = -1 is the axis of
phi and psi = 0 a plane of the reflection psi -> -psi, under which the metric does not change, so the plane
is totally geodesic and its null geodesics stay in it, and there g_t phi = 0. The plane x = 1 is the disc
with the conical singularity and is not drawn; the equator x = 0 is no plane of symmetry, so null geodesics
launched in it leave it.

The conformal diagram is not drawn. Figueras extends the chart through the outer horizon only, his
section 2.2, and no source gives the ring's maximal extension; its curvature singularity, H(x, y) = 0,
depends on x, so the causal structure of the whole spacetime lies in no single plane.

The embedding diagram is the equator of the 2-sphere at t = 0, x = 0, phi = 0: the surface of y and psi,
whose circles have the radius R sqrt(50/27) sqrt(1 - 1/y^2) once psi is measured by its period, from the
throat at the horizon to the axis y = -1 of psi, where it closes smoothly with the period of (2.5). There
g_yy - (d rho/dy)^2 = R^2 (1/F(y) - (50/27)/y^2)/(y^2 (y^2 - 1)), with F(y) = 1 + nu y + a^2 y^2/R^2, which
is positive between the horizon and y = -1 and vanishes on the axis, so the surface embeds everywhere. On
the axis x = -1 the program would take g_xx, infinite there, before the tangent removes it, so the plane of
the ring is drawn as a spacetime diagram and not embedded. black_rings.md beside this file is the derivation.
"""
import math

import numpy as np

METRIC = "black_rings"
SYSTEM = "rotating_sphere"
PARAMS = {"R": 1, "a": "1/5", "nu": "1/2"}
R, A, NU = 1.0, 0.2, 0.5
Y_H = -2.5
F_AXIS = 1 - NU + A * A / R ** 2            # 27/50, the period of psi is 2 pi/sqrt of it
SETTINGS = "$R = 1$, the unit of every length, $a = R/5$, and $\\nu = 1/2$, so the horizon is $y = -5/2$."
OUTSIDE = {"x": "-1", "psi": "0", "phi": "0"}


# The dipole ring and the supersymmetric ring are drawn on the same plane, x = -1 at phi = 0, where each of them
# turns along psi alone, with the circles of psi divided out: the rays are the projections of the null geodesics with
# no angular momentum along psi. The dipole ring is balanced at nu = 1/2, mu = 1/7 and lambda = 61/67, the
# condition of its convention, with its horizon at y = -2 and its ergosurface at y = -67/61; the supersymmetric
# ring has R = 1, Q = 5 R^2 and q = R, inside the bound R < (Q - q^2)/(2q) that frees it of closed timelike
# curves, and its horizon lies down the throat at y -> -infinity. Its published g^tt, written in the held names,
# is 0/0 on the axis x = -1, where the factor 1 - x^2 of omega_phi stands inside the name, so its cones are
# oriented by d_t, timelike everywhere since g_tt = -1/H^2.
CONE = "future cone of no angular momentum"
ROTATING = {"x": "-1", "phi": "0"}
DIPOLE = {"R": 1, "lambda": "61/67", "nu": "1/2", "mu": "1/7"}
SUSY = {"R": 1, "Q": 5, "q": 1}
HIDDEN_REASON = ("another member of the family than the ring whose 2-sphere spins, whose equator is embedded")


def register_null(nr):
    nr.DIAGRAMS.append(
        nr.Diagram(METRIC, SYSTEM, "outside", "outside the ring", ("t", "y"), (-2.5, -1, -0.75, 0.75),
                   "$y$", "$ct/R$", PARAMS, OUTSIDE, tau="t"))
    nr.CAPTIONS[(METRIC, SYSTEM, "outside")] = [
        "The plane of the ring outside it ($x = -1$, $\\psi = \\phi = 0$), in $t$ and $y$. The cones narrow to a line at "
        "the horizon, $y = -5/2$, which the ergosurface touches on this axis, and $y = -1$ is infinity."]
    nr.DIAGRAMS += [
        nr.Diagram(METRIC, "dipole", "outside", "outside the ring", ("t", "y"), (-2, -1, -0.5, 0.5),
                   "$y$", "$ct/R$", DIPOLE, ROTATING, quotient="psi", mark_gtt="the ergosurface", cone=CONE, tau="t"),
        nr.Diagram(METRIC, "supersymmetric", "outside", "outside the ring", ("t", "y"), (-6, -1, -2.5, 2.5),
                   "$y$", "$ct/R$", SUSY, ROTATING, quotient="psi", cone=CONE, orient="vector"),
    ]
    # On its axis x = -1 the supersymmetric ring drags the frames around phi, so Gamma^phi_ty is finite there,
    # where d_phi is the zero vector: the check drops that part of the rays' acceleration for this view alone.
    nr.SHRUNK_AXES.add((METRIC, "supersymmetric", "outside"))
    nr.CAPTIONS[(METRIC, "dipole", "outside")] = [
        "The plane of the ring outside it ($x = -1$, $\\phi = 0$), in $t$ and $y$ with $\\psi$ divided out. The cones "
        "narrow to a line at the horizon, $y = -2$, the ergosurface is $y = -67/61$, and $y = -1$ is infinity."]
    nr.CAPTIONS[(METRIC, "supersymmetric", "outside")] = [
        "The plane of the ring outside it ($x = -1$, $\\phi = 0$), in $t$ and $y$ with $\\psi$ divided out. The cones "
        "narrow toward the horizon, down the throat at $y \\to -\\infty$, and $y = -1$ is infinity."]

def register_slices(sl):
    sl.FLAT[(METRIC, SYSTEM, "outside")] = lambda: slice_marks(sl)
    sl.FLAT_METRICS.add(METRIC)
    for system in ("dipole", "supersymmetric"):
        sl.HIDDEN[(METRIC, system, "outside")] = HIDDEN_REASON


def slice_marks(slices):
    """The moment t = 0 of the embedding, on the plane of the ring outside it: t = 0 along the same y."""
    m, = slices.moments(METRIC, "equator")
    lo, hi = m.reach(SYSTEM, "y")
    return [slices.Mark(m, slices.along(0.0, lo, hi))]


def register_conformal(cf):
    cf.NOT_DRAWN.add(METRIC)


# ---------------------------------------------------------------- the embedding diagram

RADII = (-2.0, -1.5, -1.2)
SWEPT = 50.0 / 27.0                      # 1/F(-1): psi = sqrt(50/27) times the drawn angle


def register_embedding(em):
    em.DRAWN[METRIC] = lambda ck, src: embedding_views(ck, src, em)
    em.CAPTIONS[(METRIC, "equator")] = [
        "The equator of the 2-sphere at one moment ($x = 0$, $\\phi = 0$), from the horizon to the axis "
        "$y = -1$ of $\\psi$, where its circles shrink to a point. Its throat, the horizon, joins two copies."]


def embedding_views(ck, src, em):
    sl = em.Slice(src, METRIC, SYSTEM, "y", "\\psi", {"t": 0, "x": 0, "phi": 0}, PARAMS,
                  swept={"psi": "psi*sqrt(50/27)"})
    name = "Black rings, the equator of the 2-sphere"
    # The zeros of 1/g_yy are 1, 0, -1 (the axis of psi), -5/2 (the horizon) and -10; the horizon is the
    # one between -10 and -1.
    yh = next(h for h in sl.horizons() if -10 < h < -1)
    ck.add(f"{name}: the horizon is y = -5/2", abs(yh - Y_H), 1e-12)
    ck.add(f"{name}: psi has the period 2 pi sqrt(50/27)", abs(1 / F_AXIS - SWEPT), 1e-15)

    def F(y):
        return 1 + NU * y + A * A * y * y / R ** 2

    def rho(y):
        y = np.asarray(y, dtype=float)
        return R * np.sqrt(SWEPT * (1 - 1 / (y * y)))

    def spare(y):
        y = np.asarray(y, dtype=float)
        return R ** 2 / (y * y * (y * y - 1)) * (1 / F(y) - SWEPT / (y * y))

    # Compared away from the two ends, where g_yy and (drho/dy)^2 both diverge and their difference cancels.
    inner = np.linspace(Y_H + 1e-3, -1.01, 2001)
    ck.add(f"{name}: g_yy - (drho/dy)^2 is the closed form", float(np.max(np.abs(
        (sl.gxx_at(inner) - sl._drho(inner) ** 2) / spare(inner) - 1))), 1e-8)
    ys = np.linspace(Y_H + 1e-6, -1 - 1e-6, 2001)
    ck.add(f"{name}: the surface embeds from the horizon to the axis, g_yy - (drho/dy)^2 > 0",
           max(0.0, -float(np.min(spare(ys)))), 0.0)
    size = 2 * 1.5 * R
    axis = ("axis", "the axis $y = -1$ of $\\psi$, where the circles shrink to a point")
    near = em.Piece("exterior", "sheet", sl, yh, -1.0, 0.0, 1,
                    (("throat", "the throat $y = -5/2$, the horizon, where the other copy begins"), axis),
                    [(yh, "horizon", None)] + [(y, "r", None) for y in RADII], size)
    far = em.Piece("other_exterior", "sheet2", sl, yh, -1.0, 0.0, -1,
                   (("throat", "the throat $y = -5/2$"), axis), [(y, "r2", None) for y in RADII], size)
    for p in (near, far):
        ck.isometry(f"{name}, {p.id}", p)
        ck.radius(f"{name}, {p.id}, rho = R sqrt(50/27) sqrt(1 - 1/y^2)", p, rho, size)
    ck.join(f"{name}, the two copies at the throat", near, yh, far, yh)
    ck.add(f"{name}: the throat has the radius sqrt(14/9) R", abs(float(rho(yh)) - math.sqrt(14 / 9)), 1e-9)
    ck.add(f"{name}: the slice stands vertical at the throat", abs(float(sl.slope(yh, "+")[0])), 1e-6)
    # d rho/ds = |d rho/dy|/sqrt(g_yy) tends to 1 on the axis, where the period of psi is the one that closes it.
    close = np.array([-1 - 1e-6, -1 - 1e-8])
    tip = np.abs(sl._drho(close)) / np.sqrt(sl.gxx_at(close))
    ck.add(f"{name}: the surface closes smoothly on the axis, drho/ds -> 1", float(np.max(np.abs(tip - 1))), 1e-5)
    surface = em.Surface([near, far])
    fig = em.figure_of([surface], {"sheet": "cover"}, size)
    em.ring_label(fig, [0, 0, 0], *near.at(yh), "$y = -5/2$", dx=14)
    fig.legend("fill", "cover", "one moment of $t$")
    fig.legend("line", "r", "$y = -2$, $-3/2$, $-6/5$")
    fig.legend("line", "r2", "the same $y$ on the other copy")
    fig.legend("line", "horizon", "the horizon")
    fig.legend("line", "meridian", "$\\psi$ every $30°$ of its period")
    return [em.view("equator", "The equator of the 2-sphere", "$R$", [surface], fig.done(), settings=SETTINGS)]


# ---------------------------------------------------------------- the curvature figure
#
# The published Kretschmann scalar of the chart over the box of y from the horizon to infinity and x from
# the outside of the ring to its inside; the ring is a vacuum and publishes R = 0, so the figure is K alone.
# A second view is the supersymmetric ring's published Kretschmann scalar, at the ring of its spacetime
# diagram, R = 1, Q = 5 R^2 and q = R, over y from -5 to infinity and x from -1 to 1: positive throughout, and
# down the throat it tends to 76/q^4, 75.99998 at y = -10^8 here and the same for two other rings.

CELLS = (150, 200)
SCALE = {"kind": "symlog", "from": -1e3, "to": 1e3, "linear": 1e-2}


def register_curvature(cv):
    cv.DRAWN[METRIC] = lambda ck, src: curvature_views(ck, src, cv)


def curvature_views(ck, src, cv):
    params = {"R": R, "a": A, "nu": NU}
    values = [R, A, NU]
    K = cv.nr_published(src, METRIC, SYSTEM, "kretschmann", ["y", "x"], ["R", "a", "\\nu"])
    x_axis, y_axis = cv.axis("$y$", Y_H, -1.0), cv.axis("$x$", -1.0, 1.0)
    cv.shape_checks(ck, METRIC, [(x_axis["to"] - x_axis["from"]) / (y_axis["to"] - y_axis["from"])])
    nx, ny = CELLS
    xs, ys, cells = cv.cells(K, x_axis, y_axis, nx, ny, values)
    ck(f"{METRIC} K is finite at every cell", bool(np.all(np.isfinite(cells))),
       f"from {np.min(cells):.3e} to {np.max(cells):.3e}")
    ck(f"{METRIC} K stays inside its colours", bool(np.all(np.abs(cells) < SCALE["to"])), f"{np.max(np.abs(cells)):.1f}")
    rng = np.random.default_rng(2005)
    picks = sorted({(int(i), int(j)) for i, j in zip(rng.integers(0, nx, 40), rng.integers(0, ny, 40))})
    cv.agrees(ck, f"{METRIC} map", K, [[xs[i], ys[j], *values] for i, j in picks], [cells[j, i] for i, j in picks])

    def at(y, x):
        return float(K.exact([y, x, *values]))

    near = Y_H + 1e-9
    ck(f"{METRIC} K is negative at the horizon's poles", at(near, -1.0) < 0 and at(near, 1.0) < 0,
       f"{at(near, -1.0):.3f}, {at(near, 1.0):.3f}")
    ck(f"{METRIC} K is positive at the horizon's middle", at(near, 0.0) > 0, f"{at(near, 0.0):.3f}")
    ck(f"{METRIC} K falls to zero toward infinity", abs(at(-1.0 - 1e-6, -1.0 + 1e-6)) < 1e-6)
    rows = [[cv.rounded(v) for v in row] for row in cells]
    return [rings_view(cv, x_axis, y_axis, params, nx, ny, rows), supersymmetric_view(ck, src, cv)]


def rings_view(cv, x_axis, y_axis, params, nx, ny, rows):
    return {
        "id": "rings", "label": "$y$ and $x$", "kind": "map", "x": x_axis, "y": y_axis,
        "colour": {"name": "$K\\,R^4$", "scale": SCALE, "ticks": cv.value_ticks(SCALE)},
        "map": {"metric": METRIC, "system": SYSTEM, "scalar": "kretschmann", "x": "y", "y": "x",
                "params": params, "nx": nx, "ny": ny, "cells": rows},
        "marks": [],
        "legend": [],
        "caption": [
            "The Kretschmann scalar $K$ over $y$, from the horizon to infinity, and $x$, from outside the ring to "
            "inside it. $K$ is negative near the horizon's poles, $x = \\pm 1$, positive at its middle, and "
            "tends to zero at infinity, $x = y = -1$."],
        "settings": SETTINGS,
        "clip": "$K\\,R^4$ signed logarithmic, $-10^3$ to $10^3$, linear within $10^{-2}$.",
    }


SUSY_VALUES = {"R": 1.0, "Q": 5.0, "q": 1.0}
SUSY_CELLS = (200, 100)
SUSY_SCALE = {"kind": "log", "from": 1e-5, "to": 1e1}
SUSY_SETTINGS = "$R = 1$, the unit of every length, $Q = 5R^2$, and $q = R$."


def supersymmetric_view(ck, src, cv):
    """The supersymmetric ring's published Kretschmann scalar over y from -5 to infinity and x from -1 to 1."""
    values = list(SUSY_VALUES.values())
    K = cv.nr_published(src, METRIC, "supersymmetric", "kretschmann", ["y", "x"], ["R", "Q", "q"])
    x_axis, y_axis = cv.axis("$y$", -5.0, -1.0), cv.axis("$x$", -1.0, 1.0)
    where = f"{METRIC} supersymmetric"
    cv.shape_checks(ck, where, [(x_axis["to"] - x_axis["from"]) / (y_axis["to"] - y_axis["from"])])
    nx, ny = SUSY_CELLS
    xs, ys, cells = cv.cells(K, x_axis, y_axis, nx, ny, values)
    ck(f"{where} K is finite and positive at every cell", bool(np.all(np.isfinite(cells)) and np.all(cells > 0)),
       f"from {np.min(cells):.3e} to {np.max(cells):.3e}")
    ck(f"{where} K stays inside its colours",
       bool(np.min(cells) > SUSY_SCALE["from"] and np.max(cells) < SUSY_SCALE["to"]), f"{np.min(cells):.2e} to {np.max(cells):.3f}")
    rng = np.random.default_rng(2004)
    picks = sorted({(int(i), int(j)) for i, j in zip(rng.integers(0, nx, 40), rng.integers(0, ny, 40))})
    cv.agrees(ck, f"{where} map", K, [[xs[i], ys[j], *values] for i, j in picks], [cells[j, i] for i, j in picks])

    def at(y, x):
        return float(K.exact([y, x, *values]))

    ck(f"{where} K tends to 76/q^4 down the throat", abs(at(-1e8, 0.3) / 76 - 1) < 1e-6, f"{at(-1e8, 0.3):.6f}")
    ck(f"{where} K falls to zero toward infinity", abs(at(-1.0 - 1e-6, -1.0 + 1e-6)) < 1e-4)
    return {
        "id": "supersymmetric", "label": "the supersymmetric ring", "kind": "map", "x": x_axis, "y": y_axis,
        "colour": {"name": "$K\\,R^4$", "scale": SUSY_SCALE, "ticks": cv.value_ticks(SUSY_SCALE)},
        "map": {"metric": METRIC, "system": "supersymmetric", "scalar": "kretschmann", "x": "y", "y": "x",
                "params": dict(SUSY_VALUES), "nx": nx, "ny": ny, "cells": [[cv.rounded(v) for v in row] for row in cells]},
        "marks": [],
        "legend": [],
        "caption": [
            "The Kretschmann scalar $K$ of the supersymmetric ring over $y$, from $-5$ to infinity, and $x$, from "
            "outside the ring to inside it. $K$ is positive throughout, rises toward $76/q^4$ down the throat to the "
            "horizon, $y \\to -\\infty$, and tends to zero at infinity, $x = y = -1$."],
        "settings": SUSY_SETTINGS,
        "clip": "$K\\,R^4$ logarithmic, $10^{-5}$ to $10$.",
    }
