"""Alvi's approximate metric of two black holes on a circular orbit, in two charts.

Kashif Alvi, Phys. Rev. D 61, 124013 (2000), arXiv:gr-qc/9912113.

inner       the inner zone of hole 1, his equation (3.22): Schwarzschild's metric of mass m_1 in
            isotropic coordinates (T, R, theta, phi) with the electric tidal perturbation (3.18)
            and (3.19) and the magnetic one (3.20) and (3.21) of hole 2, which turn about hole 1
            at the rate Omega of his (3.12). Every tensor is kept through first order in m_2, as
            vm.ORDERS declares, with m and Omega constants of the chart.
corotating  the near zone, his equation (2.9): the first post-Newtonian metric of two point masses
            on circular Newtonian orbits, (2.6) in harmonic coordinates, carried by (2.7) into
            coordinates that turn with the orbit, with hole 1 at x = m_2 b/m and hole 2 at
            x = -m_1 b/m. Kept to post-Newtonian orders, as vm.ORDERS declares: v/c first order,
            the masses over a distance second, g_tt through the fourth, g_ti through the third and
            g_ij through the second. The distances r_1 and r_2 are held while the tensors are
            built, with the slopes vm.RATES declares.

check_chart holds each chart to what it claims before it is written, and alvi_binary.md beside
this file is the derivation.
"""
import random

import sympy as sp

SYSTEMS = ("inner", "corotating")

INNER_PARAMETERS = ["m_1", "m_2", "b", "m", "\\Omega", "\\chi = \\phi - \\Omega T"]
# The total mass m and the fraction X_1 of it in hole 1 are the chart's parameters, and m_1, m_2
# and mu are products of them, so that no mass stands in a denominator, where the order cut would
# divide by zero, and the root in omega = c sqrt(m/b^3) is of one parameter, the first power of v/c.
COROTATING_PARAMETERS = [
    "m", "b", "X_1", "m_1 = X_1\\,m", "m_2 = \\left(1 - X_1\\right)m", "\\mu = \\dfrac{m_1\\,m_2}{m}", "\\omega = c\\sqrt{\\dfrac{m}{b^3}}",
    "r_1 = \\sqrt{\\left(x - \\dfrac{m_2\\,b}{m}\\right)^2 + y^2 + z^2}",
    "r_2 = \\sqrt{\\left(x + \\dfrac{m_1\\,b}{m}\\right)^2 + y^2 + z^2}",
]


def inner_line(c):
    """Alvi's (3.22), with c restored: the factor sqrt(m/b) of the magnetic term is the relative
    speed of the holes over c, and dT stands with c."""
    c2, c1 = ("c^2", "c\\,") if c else ("", "")
    lapse = "\\left(\\dfrac{1 - \\dfrac{m_1}{2R}}{1 + \\dfrac{m_1}{2R}}\\right)^2"
    down, up = "\\left(1 - \\dfrac{m_1}{2R}\\right)", "\\left(1 + \\dfrac{m_1}{2R}\\right)"
    sphere = "\\left(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2\\right)"
    # In the chart x^0 = cT the symbol T stands for cT, so the phase of the tide is Omega T/c there.
    turn = "\\chi" if c else "\\left(\\phi - \\dfrac{\\Omega T}{c}\\right)"
    gap = "\\," if c else ""
    return ("ds^2 = -" + lapse + c2 + "dT^2 + " + up + "^4\\left(dR^2 + R^2d\\theta^2 + R^2\\sin^2\\theta\\,d\\phi^2\\right)"
            " - \\dfrac{4m_2}{b^3}\\sqrt{\\dfrac{m}{b}}" + down + "^2" + up + "^4R^3" + c1 + "dT\\left(\\cos\\theta\\sin" + turn + gap
            + "d\\theta + \\sin\\theta\\cos\\left(2\\theta\\right)\\cos" + turn + gap + "d\\phi\\right)"
            " + \\dfrac{m_2\\,R^2}{b^3}\\left(3\\sin^2\\theta\\cos^2" + turn + " - 1\\right)\\left(" + down + "^4" + c2 + "dT^2 + "
            + down + "^2" + up + "^6dR^2 + " + up + "^4\\left(" + up + "^4 - \\dfrac{2m_1^2}{R^2}\\right)R^2" + sphere
            + "\\right)")


def corotating_line(c):
    """Alvi's (2.9), with c restored: his epsilon = sqrt(m/b) is the relative speed of the holes
    over c, and his omega the angular velocity of the orbit, omega/c an inverse length."""
    c2, c1 = ("c^2", "c\\,") if c else ("", "")
    w2 = "\\dfrac{\\omega^2}{c^2}"
    space = "\\left(1 + \\dfrac{2m_1}{r_1} + \\dfrac{2m_2}{r_2}\\right)"
    lapse = ("1 - \\dfrac{2m_1}{r_1} - \\dfrac{2m_2}{r_2} + 2\\left(\\dfrac{m_1}{r_1} + \\dfrac{m_2}{r_2}\\right)^2"
             " - \\dfrac{3\\mu}{b}\\left(\\dfrac{m_2}{r_1} + \\dfrac{m_1}{r_2}\\right)"
             " + \\dfrac{\\mu\\,y^2}{b}\\left(\\dfrac{m_2}{r_1^3} + \\dfrac{m_1}{r_2^3}\\right)"
             " + \\dfrac{2\\mu\\,m}{b}\\left(\\dfrac{1}{r_1} + \\dfrac{1}{r_2}\\right)"
             " + \\dfrac{7\\mu\\,m\\,x}{b^2}\\left(\\dfrac{1}{r_1} - \\dfrac{1}{r_2}\\right)"
             " - " + w2 + space + "\\left(x^2 + y^2\\right)")
    return ("ds^2 = -\\left(" + lapse + "\\right)" + c2 + "dt^2 + " + ("2\\omega" if c else "\\dfrac{2\\omega}{c}") + space + "\\left(x\\,dy - y\\,dx\\right)"
            + "dt - 8\\mu\\sqrt{\\dfrac{m}{b}}\\left(\\dfrac{1}{r_1} - \\dfrac{1}{r_2}\\right)" + c1
            + "dt\\,dy + " + space + "\\left(dx^2 + dy^2 + dz^2\\right)")


def chart_spec(system):
    import verify_metrics as vm

    if system == "inner":
        coords = ["T", "R", "\\theta", "\\phi"]
        probe = vm.Reader(coords, INNER_PARAMETERS, ())
        m1, m2, b, m, Om = (probe.parameters[k] for k in ("m_1", "m_2", "b", "m", "Omega"))
        R, th = probe.symbol["R"], probe.symbol["\\theta"]
        return {
            "metric_id": "alvi_binary",
            "system": {
                "id": "inner", "name": "Inner zone of hole 1 (isotropic)", "coords": coords,
                "parameters": INNER_PARAMETERS,
                "domains": ["T \\in (-\\infty, \\infty)", "R \\in (m_1/2, \\sqrt{m_1b})", "\\theta \\in [0, \\pi]",
                            "\\phi \\in [0, 2\\pi)", "R = m_1/2 \\;\\text{(the horizon of hole 1)}"],
                "line_element": inner_line(True),
            },
            "chart_line_element": inner_line(False),
            "time": "T",
            "printer": {"lead": [m2, b, m, R, m1, sp.cos(th), sp.sin(th)], "rising": [m2]},
            "pretty": inner_pretty(probe),
            "check": lambda chart: check_chart(chart, system),
        }
    coords = ["t", "x", "y", "z"]
    key = ("alvi_binary", "corotating")
    held = vm.HELD[key]
    probe = vm.Reader(coords, COROTATING_PARAMETERS, (), held=held, rates=vm.RATES[key], kept=vm.ORDERS[key],
                      squares=key in vm.SQUARED)
    x, y, z = (probe.symbol[k] for k in "xyz")
    r1, r2 = probe.parameters["r_1"], probe.parameters["r_2"]
    return {
        "metric_id": "alvi_binary",
        "system": {
            "id": "corotating", "name": "Near zone (corotating)", "coords": coords,
            "parameters": COROTATING_PARAMETERS,
            "domains": ["t \\in (-\\infty, \\infty)", "x \\in (-\\infty, \\infty)", "y \\in (-\\infty, \\infty)",
                        "z \\in (-\\infty, \\infty)",
                        "r_1 > \\sqrt{m_1b},\\; r_2 > \\sqrt{m_2b} \\;\\text{(outside the inner zones)}",
                        "\\sqrt{x^2 + y^2 + z^2} < c/(2\\omega) \\;\\text{(inside the radiation zone)}"],
            "line_element": corotating_line(True),
        },
        "chart_line_element": corotating_line(False),
        "printer": {"lead": [r1, r2, x, y, z]},
        "pretty": corotating_pretty(probe),
        # Every derivative of r_1 and r_2 written by their slopes, so each value is rational in them,
        # and a value that vanishes once r_1^2 and r_2^2 are written in x, y and z written as zero.
        "reduce": lambda value: corotating_reduce(probe, value),
        "check": lambda chart: check_chart(chart, system),
    }


def inner_pretty(probe):
    """A value of the inner zone written in the phase chi = phi - Omega T of the tide: the metric
    holds the time only through that phase, so every tensor is its value at T = 0 with phi read
    as chi."""
    T, ph = probe.symbol["T"], probe.symbol["\\phi"]
    chi = sp.Symbol("chi", real=True)

    def pretty(value):
        return sp.factor(sp.sympify(value).subs(T, 0).subs(ph, chi))

    return pretty


def corotating_reduce(probe, value):
    import verify_metrics as vm
    written = vm.norm(probe.by_rates(value))
    return sp.Integer(0) if probe.vanishes_by_squares(written) else written


def corotating_pretty(probe):
    """A value of the near zone written in the chart's own parameters: each half power of the total
    mass m through omega/c = sqrt(m/b^3), and the sum gathered by its powers of r_1, r_2, the
    coordinates and omega, each with a coefficient that is a polynomial in m and X_1, factored, so
    that g_xx reads 1 + 2X_1m/r_1 + 2(1 - X_1)m/r_2. No mass stands in a denominator, where the
    checker's order cut would divide by zero."""
    m, b, X1 = (probe.parameters[k] for k in ("m", "b", "X_1"))
    w = sp.Symbol("omega", positive=True)

    def half(e):
        k = e.exp * 2
        return m ** ((k - 1) / 2) * w * b ** sp.Rational(3, 2) / probe.c

    def pretty(value):
        # sqrt(m/b^3) is read as the root of b^-3, which is written as the power b^(-3/2).
        value = sp.powdenest(sp.sympify(value), force=True).replace(
            lambda e: e.is_Pow and e.base == m and e.exp.is_Rational and e.exp.q == 2, half)
        gathered = {}
        for term in sp.Add.make_args(sp.expand(value)):
            rest, masses = term.as_independent(m, X1, as_Add=False)
            number, rest = rest.as_coeff_Mul()
            gathered[rest] = gathered.get(rest, 0) + number * masses
        return sp.Add(*[sp.factor(masses) * rest for rest, masses in gathered.items()])

    return pretty


def check_chart(chart, system):
    """inner: the Ricci tensor through first order in m_2 vanishes at Omega = 0, and not for a
    turning tide; corotating: the Ricci tensor vanishes at every order the chart keeps."""
    if system == "corotating":
        # The printer reduces each tensor before the post-Newtonian cut, which leaves sums whose
        # terms of the kept orders cancel only once r_1^2 and r_2^2 are written in x, y and z, so
        # every value is reduced again after the cut, and a component that vanishes prints as none;
        # a tensor handed back to have an index raised is the one it was reduced from, as the cut
        # knows tensors by what it handed over.
        import chart_printer as cp
        import verify_metrics as vm
        key = ("alvi_binary", "corotating")
        probe = vm.Reader(chart.coords_tex, COROTATING_PARAMETERS, (), held=vm.HELD[key], rates=vm.RATES[key],
                          kept=vm.ORDERS[key], squares=True)
        chart.geo = cp.Reduced(chart.geo, lambda value: corotating_reduce(probe, value), raw=True)
    ricci = chart.geo.ricci_ll()
    if system == "inner":
        Om = chart.reader.parameters["Omega"]
        still = [sp.simplify(ricci[i][j].subs(Om, 0)) for i in range(4) for j in range(4)]
        if any(v != 0 for v in still):
            raise AssertionError("alvi_binary: the inner chart's Ricci tensor does not vanish for a tide at rest")
        if all(sp.simplify(ricci[i][j]) == 0 for i in range(4) for j in range(4)):
            raise AssertionError("alvi_binary: the inner chart's Ricci tensor vanishes for a turning tide")
        return
    if any(sp.sympify(ricci[i][j]) != 0 for i in range(4) for j in range(4)):
        raise AssertionError("alvi_binary: the corotating chart's Ricci tensor does not vanish between the holes")
    for point in near_zone_points(chart):
        for i in range(4):
            for j in range(i, 4):
                value = sp.N(chart.reader.written(sp.sympify(ricci[i][j])).subs(point), 50)
                if abs(value) > 1e-30:
                    raise AssertionError(f"alvi_binary: R_{i}{j} of the corotating chart is {value} between the holes")


def near_zone_points(chart, count=3, seed=11):
    """Points between the holes, outside both inner zones, with rational masses, separation and
    coordinates, in units where c = 1: m = 1/2 and X_1 = 3/5, so m_1 = 3/10 and m_2 = 1/5, and b = 4."""
    reader = chart.reader
    m, b, X1 = (reader.parameters[k] for k in ("m", "b", "X_1"))
    x, y, z = chart.symbols[1:]
    rng = random.Random(seed)
    points = []
    while len(points) < count:
        px, py, pz = (sp.Rational(rng.randint(-60, 60), 10) for _ in range(3))
        d1 = (px - sp.Rational(8, 5)) ** 2 + py ** 2 + pz ** 2
        d2 = (px + sp.Rational(12, 5)) ** 2 + py ** 2 + pz ** 2
        if min(d1, d2) > 2:
            points.append({m: sp.Rational(1, 2), X1: sp.Rational(3, 5), b: 4, reader.c: 1, x: px, y: py, z: pz})
    return points
