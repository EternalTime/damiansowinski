"""Kol's double cone, the cone over S^2 x S^(D-3) at the merger of a black string and a black hole
on a circle, in its Euclidean section and in Lorentzian signature, in five and six dimensions.

Kol, hep-th/0206220, eqs. (5.1) and (6.1), and Kol, hep-th/0411240, eq. (3.21), give the cone in D
dimensions, ds^2 = drho^2 + rho^2/(D - 2) [dOmega_2^2 + (D - 4) dOmega_(D-3)^2], with rho the distance
from the tip; Asnin, Kol and Smolkin, hep-th/0607129, eq. (1.1), write the 2-sphere of Euclidean time
as dchi^2 + cos^2 chi dt^2, and Kol and Wiseman, hep-th/0304070, eq. (4), print the six dimensional
cone over S^2 x S^3 with the factors 1/4 and 1/2. The Lorentzian section is Kol, hep-th/0502033,
eq. (3.8), with chi on (-pi/2, pi/2) as Emparan and Haddad, 1109.1983, eq. (4.4) at p = 0, and
Emparan and Suzuki, 1905.01062, sec. 2.1, have it: g_tt vanishes at chi = +-pi/2, the horizon, whose
two pieces meet at the tip rho = 0. The cone has no length of its own, so no chart has a parameter;
t is an angle of period 2 pi in the Euclidean section and a dimensionless time in the Lorentzian one,
so no coordinate is scaled by c. kol_cone.md records each chart's source.
"""

METRIC = "kol_cone"
SYSTEMS = ["euclidean_five", "euclidean_six", "lorentzian_five", "lorentzian_six"]
NAMES = {
    "euclidean_five": "Euclidean Section, Five Dimensions",
    "euclidean_six": "Euclidean Section, Six Dimensions",
    "lorentzian_five": "Lorentzian Section, Five Dimensions",
    "lorentzian_six": "Lorentzian Section, Six Dimensions",
}
ANGLES = {5: [r"\theta", r"\phi"], 6: [r"\psi", r"\theta", r"\phi"]}
DIMENSIONS = {
    (METRIC, system): {"t": "1", r"\rho": "L", r"\chi": "1",
                       **{a: "1" for a in ANGLES[6 if system.endswith("six") else 5]}}
    for system in SYSTEMS
}


def dimension(system):
    return 6 if system.endswith("six") else 5


def kretschmann_of(D):
    """4(D - 2)(D - 3)^2/((D - 4) rho^4), times rho^4: 48 in five dimensions and 72 in six."""
    from fractions import Fraction
    return Fraction(4 * (D - 2) * (D - 3) ** 2, D - 4)


def chart_spec(system):
    """One section of the cone in five or six dimensions, as Kol's (6.1) has it: the 2-sphere of
    chi and t has squared radius rho^2/(D - 2) and the angular sphere (D - 4) rho^2/(D - 2)."""
    D, lorentzian = dimension(system), system.startswith("lorentzian")
    sign = "-" if lorentzian else "+"
    two = r"d\chi^2 " + sign + r" \cos^2\chi\,dt^2"
    if D == 5:
        line = (r"ds^2 = d\rho^2 + \dfrac{\rho^2}{3}\left(" + two
                + r" + d\theta^2 + \sin^2\theta\,d\phi^2\right)")
    else:
        line = (r"ds^2 = d\rho^2 + \dfrac{\rho^2}{4}\left(" + two + r"\right) + \dfrac{\rho^2}{2}\left(d\psi^2"
                r" + \sin^2\psi\,d\theta^2 + \sin^2\psi\sin^2\theta\,d\phi^2\right)")
    coords = ["t", r"\rho", r"\chi"] + ANGLES[D]
    time = r"t \in (-\infty, \infty)" if lorentzian else r"t \in [0, 2\pi)"
    chi = r"\chi \in (-\pi/2, \pi/2)" if lorentzian else r"\chi \in [-\pi/2, \pi/2]"
    domains = [time, r"\rho \in (0, \infty)", chi] + ([r"\psi \in [0, \pi]"] if D == 6 else [])
    domains += [r"\theta \in [0, \pi]", r"\phi \in [0, 2\pi)"]
    if lorentzian:
        domains += [r"\chi = \pm\pi/2 \;\text{(the horizon)}",
                    r"\rho = 0 \;\text{(the tip, where the two pieces of the horizon meet)}"]
    else:
        domains += [r"\rho = 0 \;\text{(the tip, a curvature singularity)}"]
    k = kretschmann_of(D)
    return {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": domains,
                       "parameters": [], "line_element": line},
            "chart_line_element": line, "printer": {}, "pretty": pretty,
            "ricci_scalar": "0", "kretschmann": r"\dfrac{" + str(k) + r"}{\rho^4}",
            "check": lambda chart: check_chart(chart, system)}


def pretty(value):
    """Each value with its trigonometric functions simplified where that leaves fewer operations, so
    that sin(chi) cos(chi)/(sin^2(chi) - 1) stands as -tan(chi) and cos(theta)/sin(theta) as
    cot(theta), as the other pages print it, and as it is printed otherwise."""
    import sympy as sp
    value = sp.sympify(value)
    if value == 0:
        return value
    simpler = sp.factor(sp.trigsimp(value)).replace(
        lambda e: e.is_Pow and isinstance(e.base, sp.tan) and e.exp.is_negative,
        lambda e: sp.cot(e.base.args[0]) ** (-e.exp))
    return simpler if sp.count_ops(simpler) < sp.count_ops(value) else value


def expected_metric(symbols, D, lorentzian):
    """Kol's (6.1) in the chart's order (t, rho, chi, angles): the 2-sphere of chi and t and the
    unit (D - 3)-sphere, scaled by rho^2/(D - 2) and (D - 4) rho^2/(D - 2)."""
    import sympy as sp
    t, rho, chi = symbols[:3]
    angles = symbols[3:]
    unit = [sp.Integer(1)]
    for a in angles[:-1]:
        unit.append(unit[-1] * sp.sin(a) ** 2)
    two = rho ** 2 / (D - 2)
    rest = (D - 4) * rho ** 2 / (D - 2)
    return sp.diag((-1 if lorentzian else 1) * two * sp.cos(chi) ** 2, 1, two, *[rest * u for u in unit])


def check_chart(chart, system):
    """The chart is Kol's (6.1) at D = 5 or 6, Ricci flat, with K = 4(D - 2)(D - 3)^2/((D - 4) rho^4),
    and the Lorentzian section is the Euclidean one with the sign of g_tt reversed, at five rational
    points in forty digits."""
    import sympy as sp
    D, lorentzian = dimension(system), system.startswith("lorentzian")
    symbols = list(chart.symbols)
    expected = expected_metric(symbols, D, lorentzian)
    euclidean = expected_metric(symbols, D, False)
    rho = symbols[1]
    expressions = list(chart.geo.g - expected) + list(sp.Matrix(chart.geo.ricci_ll()))
    expressions += [chart.geo.ricci_scalar(),
                    chart.geo.kretschmann() - sp.Rational(kretschmann_of(D).numerator,
                                                          kretschmann_of(D).denominator) / rho ** 4,
                    chart.geo.g[0, 0] + (1 if lorentzian else -1) * euclidean[0, 0]]
    for k in range(5):
        at = {q: sp.Rational(j + k + 2, j + k + 5) for j, q in enumerate(symbols)}
        for value in expressions:
            if abs(complex(sp.N(sp.sympify(value).subs(at), 40))) > 1e-30:
                raise AssertionError(f"{METRIC}/{system}: the chart is not Kol's Ricci flat cone at {at}")
