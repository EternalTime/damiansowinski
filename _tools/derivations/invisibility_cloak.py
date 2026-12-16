"""The charts of the invisibility cloak: flat spacetime in the coordinates of the spherical cloak of Pendry,
Schurig and Smith, Science 312, 1780 (2006), their (6) and (7), and of the cylindrical cloak of Cummer, Popa,
Schurig, Smith and Pendry, Phys. Rev. E 74, 036621 (2006), their (1) and (2), both written as metrics by
Leonhardt and Philbin, New J. Phys. 8, 247 (2006), their (5), (8) and (11), and by Schurig, Pendry and Smith,
Opt. Express 14, 9794 (2006), their (21) and (23):

    spherical    ds^2 = -c^2 dt^2 + [b/(b - a)]^2 (dr^2 + (r - a)^2 dOmega^2),          a < r < b,
    cylindrical  ds^2 = -c^2 dt^2 + [b/(b - a)]^2 (drho^2 + (rho - a)^2 dphi^2) + dz^2,   a < rho < b.

Each is flat space pulled back through the map that takes a point at distance b(r - a)/(b - a) from the centre
(or the axis) of flat space to the radius r (or rho) of physical space, singular at r = a (rho = a), the image of
the centre (the axis). Light moves along the null geodesics of either metric in a medium whose permittivity and
permeability both equal -sqrt(-g) g^ij/g_00 in Cartesian coordinates of physical space, Leonhardt and Philbin's
(5); the rule is unchanged under g -> -g, so it holds in the signature (-,+,+,+).

chart_check holds each chart at points, in thirty digits and with no symbolic simplification, to: every Riemann
component vanishing; the pullback of flat space through the map; the medium of the rule against the published
tensors; the line elements at a = 0 (Minkowski space) and at a = 1, b = 2 (Greenleaf, Lassas and Uhlmann, Math.
Res. Lett. 10, 685 (2003)); and the images of straight lines of flat space solving the geodesic equations. Each
property runs beside a control, a nearby false statement, which has to fail. invisibility_cloak.md beside this
file records each step.
"""
import random

import sympy as sp

METRIC = "invisibility_cloak"
CHARTS = ("spherical_cloak", "cylindrical_cloak")
NAMES = {"spherical_cloak": "Spherical Cloak", "cylindrical_cloak": "Cylindrical Cloak"}
COORDS = {"spherical_cloak": ["t", "r", "\\theta", "\\phi"], "cylindrical_cloak": ["t", "\\rho", "\\phi", "z"]}
PARAMETERS = ["a", "b"]
SCALE = "\\left(\\dfrac{b}{b - a}\\right)^2"
LINES = {
    "spherical_cloak": ("ds^2 = -<c2>dt^2 + " + SCALE + "\\left(dr^2 + (r - a)^2\\left(d\\theta^2 + \\sin^2\\theta\\,"
                        "d\\phi^2\\right)\\right)"),
    "cylindrical_cloak": ("ds^2 = -<c2>dt^2 + " + SCALE + "\\left(d\\rho^2 + (\\rho - a)^2\\,d\\phi^2\\right) + dz^2"),
}
DOMAINS = {
    "spherical_cloak": ["t \\in (-\\infty, \\infty)", "r \\in (a, b)", "\\theta \\in [0, \\pi]", "\\phi \\in [0, 2\\pi)"],
    "cylindrical_cloak": ["t \\in (-\\infty, \\infty)", "\\rho \\in (a, b)", "\\phi \\in [0, 2\\pi)",
                          "z \\in (-\\infty, \\infty)"],
}
_DIMS = {"t": "T", "r": "L", "\\rho": "L", "z": "L", "\\theta": "1", "\\phi": "1", "a": "L", "b": "L"}
DIMENSIONS = {(METRIC, s): {name: _DIMS[name] for name in COORDS[s] + PARAMETERS} for s in CHARTS}
DIGITS = 30
TOLERANCE = sp.Float("1e-22")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def chart_spec(system):
    import verify_metrics as vm
    probe = vm.Reader(COORDS[system], PARAMETERS, ())
    radius = probe.symbol[COORDS[system][1]]
    return {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": COORDS[system], "domains": DOMAINS[system],
                       "parameters": PARAMETERS, "line_element": LINES[system].replace("<c2>", "c^2")},
            "chart_line_element": LINES[system].replace("<c2>", ""),
            "printer": {"lead": [radius, probe.parameters["b"], probe.parameters["a"]]},
            "check": lambda chart: chart_check(chart, system)}


# -- the checks ------------------------------------------------------------------------------------

def _size(value, digits=DIGITS):
    return abs(complex(sp.N(value, digits)))


def _zero(value, what, tolerance=TOLERANCE):
    size = _size(value)
    if size > tolerance:
        raise AssertionError(f"{METRIC}: {what} fails, by {size}")


def _control(value, what, tolerance=TOLERANCE):
    """A false statement that has to fail: the check beside it would pass anything if this one passed."""
    if _size(value) <= tolerance:
        raise AssertionError(f"{METRIC}: the control {what} passes, so the check beside it proves nothing")


def _points(seed, count=5):
    """Points with 0 < a < r < b, angles inside (0, pi), and z of either sign, as exact rationals."""
    rng = random.Random(seed)
    for _ in range(count):
        a = sp.Rational(rng.randint(5, 40), 13)
        b = a + sp.Rational(rng.randint(5, 40), 11)
        r = a + (b - a) * sp.Rational(rng.randint(1, 98), 99)
        yield {"a": a, "b": b, "r": r, "theta": sp.Rational(rng.randint(3, 37), 13),
               "phi": sp.Rational(rng.randint(1, 80), 13), "z": sp.Rational(rng.randint(-90, 90), 7)}


def _at(chart, system, p):
    X = chart.symbols
    P = chart.reader.parameters
    at = {P["a"]: p["a"], P["b"]: p["b"], X[1]: p["r"]}
    if system == "spherical_cloak":
        at.update({X[2]: p["theta"], X[3]: p["phi"]})
    else:
        at.update({X[2]: p["phi"], X[3]: p["z"]})
    return at


def _flat_space(chart, system, scale=True):
    """Cartesian coordinates of flat space as functions of the chart's spatial coordinates: the point at distance
    b(r - a)/(b - a) from the centre (the axis), or at distance r - a for the control with no scale."""
    X = chart.symbols
    P = chart.reader.parameters
    a, b = P["a"], P["b"]
    k = b / (b - a) if scale else 1
    far = k * (X[1] - a)
    if system == "spherical_cloak":
        return sp.Matrix([far * sp.sin(X[2]) * sp.cos(X[3]), far * sp.sin(X[2]) * sp.sin(X[3]), far * sp.cos(X[2])])
    return sp.Matrix([far * sp.cos(X[2]), far * sp.sin(X[2]), X[3]])


def _physical_space(chart, system):
    """Cartesian coordinates of physical space: r (or rho) is the distance from the centre (or the axis)."""
    X = chart.symbols
    if system == "spherical_cloak":
        return sp.Matrix([X[1] * sp.sin(X[2]) * sp.cos(X[3]), X[1] * sp.sin(X[2]) * sp.sin(X[3]), X[1] * sp.cos(X[2])])
    return sp.Matrix([X[1] * sp.cos(X[2]), X[1] * sp.sin(X[2]), X[3]])


def _flatness(chart, system):
    """Every Riemann component vanishes at points; the control, the spherical line element with the scale left
    off its angular part, or the cylindrical one with (rho - a)^4 in place of (rho - a)^2, has a Riemann component
    that does not. The cylindrical line element with the scale left off d phi^2 is a cone, flat as well, so it can
    be no control."""
    import verify_metrics as vm
    riemann = chart.geo.riemann_llll()
    n = len(chart.symbols)
    for p in _points(61):
        at = _at(chart, system, p)
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    for m in range(n):
                        _zero(sp.sympify(riemann[i][j][k][m]).subs(at), f"{system}: R_{i}{j}{k}{m} = 0")
    X = chart.symbols
    P = chart.reader.parameters
    a, b = P["a"], P["b"]
    k = b / (b - a)
    if system == "spherical_cloak":
        control = sp.diag(-1, k ** 2, (X[1] - a) ** 2, (X[1] - a) ** 2 * sp.sin(X[2]) ** 2)
    else:
        control = sp.diag(-1, k ** 2, k ** 2 * (X[1] - a) ** 4, 1)
    other = vm.Geometry(control, X, 10 ** 6, None).riemann_llll()
    p = next(_points(62))
    at = _at(chart, system, p)
    _control(sum(abs(sp.N(sp.sympify(other[i][j][k][m]).subs(at), DIGITS))
                 for i in range(n) for j in range(n) for k in range(n) for m in range(n)),
             f"{system}: a flat metric with the angular part changed")


def _pullback(chart, system):
    """The spatial metric is the flat metric of Cartesian space pulled back through the map, J^T J; g_tt = -1 in
    the chart x^0 = ct; the control map, with no scale b/(b - a), fails."""
    X = chart.symbols
    space = X[1:]
    g = chart.geo.g
    for scale, check in ((True, _zero), (False, _control)):
        J = _flat_space(chart, system, scale).jacobian(space)
        pulled = J.T * J
        for p in _points(63):
            at = _at(chart, system, p)
            if scale:
                _zero(sp.sympify(g[0, 0]).subs(at) + 1, f"{system}: g_tt = -1")
                for i in range(4):
                    for j in range(4):
                        if (i == 0) != (j == 0):
                            _zero(sp.sympify(g[i, j]).subs(at), f"{system}: g_{i}{j} = 0")
            gap = sum(abs(sp.N((sp.sympify(g[i + 1, j + 1]) - pulled[i, j]).subs(at), DIGITS))
                      for i in range(3) for j in range(3))
            check(gap, f"{system}: the pullback of flat space" + ("" if scale else " through a map with no scale"))


def _medium(chart, system):
    """Leonhardt and Philbin's (5): eps^ij = mu^ij = -sqrt(-g) g^ij/g_00 in Cartesian coordinates x^i of physical
    space. With E = dx/d(chart), g^ij there is E g^-1 E^T and sqrt(-g) is sqrt(-g_chart)/det E. Spherical: the
    tensor of Schurig, Pendry and Smith's (21), b/(b - a) [delta^ij - (2ar - a^2) x^i x^j/r^4], its radial value
    [b/(b - a)](r - a)^2/r^2 and tangential value b/(b - a) of Pendry, Schurig and Smith's (7), and its determinant,
    their (23), [b/(b - a)]^3 ((r - a)/r)^2. Cylindrical: Cummer and coauthors' (1) and (2), (rho - a)/rho radially,
    rho/(rho - a) around the axis and [b/(b - a)]^2 (rho - a)/rho along it, Leonhardt and Philbin's (11). The
    control is the rule without its density factor sqrt(-g)."""
    X = chart.symbols
    P = chart.reader.parameters
    a, b = P["a"], P["b"]
    k = b / (b - a)
    g, ginv = chart.geo.g, chart.geo.ginv
    x = _physical_space(chart, system)
    E = x.jacobian(X[1:])
    density = sp.sqrt(-g.det()) / E.det()
    upper = E * ginv[1:, 1:] * E.T
    rule = -density * upper / g[0, 0]
    bare = -upper / g[0, 0]
    rho = X[1]
    if system == "spherical_cloak":
        published = k * (sp.eye(3) - (2 * a * rho - a ** 2) * x * x.T / rho ** 4)
    else:
        hat = {"r": sp.Matrix([sp.cos(X[2]), sp.sin(X[2]), 0]), "phi": sp.Matrix([-sp.sin(X[2]), sp.cos(X[2]), 0]),
               "z": sp.Matrix([0, 0, 1])}
        published = ((rho - a) / rho * hat["r"] * hat["r"].T + rho / (rho - a) * hat["phi"] * hat["phi"].T
                     + k ** 2 * (rho - a) / rho * hat["z"] * hat["z"].T)
    for p in _points(64):
        at = _at(chart, system, p)
        here = rule.subs(at)
        _zero(sum(abs(sp.N(here[i, j] - published.subs(at)[i, j], DIGITS)) for i in range(3) for j in range(3)),
              f"{system}: the medium against the published tensor")
        _control(sum(abs(sp.N(bare.subs(at)[i, j] - published.subs(at)[i, j], DIGITS)) for i in range(3) for j in range(3)),
                 f"{system}: the medium without the density factor")
        if system == "spherical_cloak":
            n = x.subs(at) / p["r"]
            radial = (n.T * here * n)[0, 0]
            _zero(radial - (k * (rho - a) ** 2 / rho ** 2).subs(at), "the radial value of (7)")
            _control(radial - (k * (rho - a) / rho).subs(at), "the radial value k (r - a)/r")
            side = sp.Matrix([-sp.sin(X[3]), sp.cos(X[3]), 0]).subs(at)
            _zero((side.T * here * side)[0, 0] - k.subs(at), "the tangential value of (7)")
            _zero(here.det() - (k ** 3 * ((rho - a) / rho) ** 2).subs(at), "the determinant of (23)")
            _control(here.det() - (k ** 3 * (rho - a) / rho).subs(at), "the determinant with (r - a)/r once")


def _cases(chart, system):
    """At a = 0 the line element is Minkowski space's, -1, 1, r^2, r^2 sin^2 theta (or -1, 1, rho^2, 1); at a = 1,
    b = 2 the spherical one is Greenleaf, Lassas and Uhlmann's 4 dr^2 + 4 (r - 1)^2 dOmega^2. Controls: a = 1/7 is
    not Minkowski's, and a = 1, b = 3 is not theirs."""
    X = chart.symbols
    P = chart.reader.parameters
    a, b = P["a"], P["b"]
    g = chart.geo.g
    if system == "spherical_cloak":
        flat = [-1, 1, X[1] ** 2, X[1] ** 2 * sp.sin(X[2]) ** 2]
        glu = [-1, 4, 4 * (X[1] - 1) ** 2, 4 * (X[1] - 1) ** 2 * sp.sin(X[2]) ** 2]
    else:
        flat = [-1, 1, X[1] ** 2, 1]
        glu = None
    for p in _points(65):
        at = _at(chart, system, p)
        zero_a = {**at, a: 0}
        _zero(sum(abs(sp.N((sp.sympify(g[i, i]) - flat[i]).subs(zero_a), DIGITS)) for i in range(4)),
              f"{system}: Minkowski space at a = 0")
        _control(sum(abs(sp.N((sp.sympify(g[i, i]) - flat[i]).subs({**at, a: sp.Rational(1, 7)}), DIGITS))
                     for i in range(4)), f"{system}: Minkowski space at a = 1/7")
        if glu:
            at_glu = {**at, a: 1, b: 2, X[1]: 1 + p["r"] / (1 + p["r"])}
            _zero(sum(abs(sp.N((sp.sympify(g[i, i]) - glu[i]).subs(at_glu), DIGITS)) for i in range(4)),
                  "Greenleaf, Lassas and Uhlmann's metric at a = 1, b = 2")
            _control(sum(abs(sp.N((sp.sympify(g[i, i]) - glu[i]).subs({**at_glu, b: 3}), DIGITS)) for i in range(4)),
                     "Greenleaf, Lassas and Uhlmann's metric at a = 1, b = 3")


def _rays(chart, system):
    """A straight line of flat space, carried through the map into the shell, solves the chart's geodesic
    equations at points along it, with a parameter along it as affine parameter; a bent line, the control, does
    not. Each line misses the centre (the axis) of flat space, so its image stays outside r = a."""
    X = chart.symbols
    P = chart.reader.parameters
    a, b = P["a"], P["b"]
    k = b / (b - a)
    s = sp.Symbol("s", real=True)
    gamma = chart.geo.christoffel_ull()
    rng = random.Random(66)
    for bend in (0, 1):
        for p in _points(67, 3):
            at = {a: p["a"], b: p["b"]}
            # A line X0 + s V with X0 inside the ball of radius b of flat space, V a unit direction.
            origin = sp.Matrix([sp.Rational(rng.randint(-30, 30), 97) * p["b"] for _ in range(3)])
            direction = sp.Matrix([sp.Rational(rng.randint(-9, 9) or 1, 7) for _ in range(3)])
            line = origin + s * direction + bend * s ** 2 * sp.Matrix([1, -2, 1]) / 5
            if system == "spherical_cloak":
                far = sp.sqrt(line.dot(line))
                path = [far / k + a, sp.acos(line[2] / far), sp.atan2(line[1], line[0])]
                time = sp.sqrt(direction.dot(direction)) * s
            else:
                far = sp.sqrt(line[0] ** 2 + line[1] ** 2)
                path = [far / k + a, sp.atan2(line[1], line[0]), line[2]]
                time = sp.sqrt(direction.dot(direction)) * s
            curve = [time] + path
            speed = [sp.diff(c, s) for c in curve]
            accel = [sp.diff(c, s, 2) for c in curve]
            worst = 0
            for step in (sp.Rational(1, 50), sp.Rational(1, 9), sp.Rational(1, 4)):
                on = {s: step}
                point = {X[i]: curve[i].subs(at).subs(on) for i in range(4)}
                point.update(at)
                for i in range(4):
                    value = accel[i] + sum(gamma[i][j][m] * speed[j] * speed[m] for j in range(4) for m in range(4))
                    worst = max(worst, _size(value.subs(at).subs(on).subs(point)))
            if bend == 0:
                if worst > TOLERANCE:
                    raise AssertionError(f"{METRIC}: {system}: a straight line of flat space is not a geodesic, by {worst}")
            elif worst <= TOLERANCE:
                raise AssertionError(f"{METRIC}: the control, a bent line as a geodesic of {system}, passes")


def chart_check(chart, system):
    _flatness(chart, system)
    _pullback(chart, system)
    _medium(chart, system)
    _cases(chart, system)
    _rays(chart, system)
