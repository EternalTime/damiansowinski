"""The charts of the singular homogeneous plane waves. singular_plane_waves.md beside this file records
each chart's source and every drawing decision.

Every chart is in the signature (-,+,+,+), with -2c du dv for the plane of the rays and u a time. The
sources write 2 du dv + A_ij(u) x^i x^j du^2 + dx^2, which is this form under u -> cu and v -> -v, and
call the eigenvalues of -u^2 A the frequency squares omega_i^2.

    brinkmann         Blau and O'Loughlin, Nucl. Phys. B 654 (2003) 135, hep-th/0212135, their (2.15)-(2.16)
                      and (2.51) with f = 0, in four dimensions; Blau, Borunda, O'Loughlin and Papadopoulos,
                      JHEP 0407 (2004) 068, hep-th/0403252, their (1.3), A_ab = -omega_a^2 delta_ab u^-2;
                      Papadopoulos, Russo and Tseytlin, CQG 20 (2003) 969, hep-th/0211289, their (1.2) with
                      k = omega^2 for the isotropic member.
    rosen             Blau and O'Loughlin's (2.18)-(2.22) and (3.34), Papadopoulos, Russo and Tseytlin's
                      (3.6)-(3.11) and (3.16): x = (u/T)^p_1 X, y = (u/T)^p_2 Y and
                      v = V + (p_1 x^2 + p_2 y^2)/(2cu), with omega_i^2 = p_i(1 - p_i).
    turning           Blau and O'Loughlin's (3.69), the singular family in coordinates that turn with its
                      profile, with f = Omega times the generator of rotations of the plane; their vacuum
                      example (2.58)-(2.59) is omega_1^2 = -1, omega_2^2 = 1 and Omega = 1.
    conformally_flat  Papadopoulos, Russo and Tseytlin's (3.17)-(3.19), the isotropic member as a conformal
                      factor times Minkowski space, with their nu = 1 - p, written in the exponent
                      n = p/(1 - 2p) so that no exponent holds a fraction: Sigma = (w/T)^(2n) and
                      u = T (w/T)^(2n + 1)/(2n + 1).

check holds the Brinkmann chart to the single Ricci component (omega_1^2 + omega_2^2)/u^2 along the
wave, Blau and O'Loughlin's (3.1) and (3.4), to vanishing Ricci and Kretschmann scalars, to the Killing
vectors d_v, u d_u - v d_v and b d_x + b' x d_v with u^2 b'' + omega_1^2 b = 0, Papadopoulos, Russo and
Tseytlin's (2.6)-(2.12), and to a Weyl tensor that vanishes for the isotropic members; the Rosen and
conformally flat charts to being the Brinkmann chart pulled back, the second to a vanishing Weyl
tensor; and the turning chart to being the Brinkmann chart at Omega = 0, to being the plane wave with
the profile R A_0 R^T/u^2 pulled back, R the rotation through Omega ln u, to the same Ricci component
whatever Omega, and to the Killing vector u d_u - v d_v. Every comparison is at rational points in
forty digits.
"""
import random

import sympy as sp

METRIC = "singular_plane_waves"
CHARTS = ("brinkmann", "rosen", "turning", "conformally_flat")
NAMES = {"brinkmann": "Brinkmann",
         "rosen": "Rosen",
         "turning": "Brinkmann, Turning Axes",
         "conformally_flat": "Conformally Flat, Isotropic Members"}

REALS = " \\in (-\\infty, \\infty)"
AFTER = " \\in (0, \\infty)"
RATIO = {"rosen": "\\left(\\dfrac{u}{T}\\right)", "conformally_flat": "\\left(\\dfrac{w}{T}\\right)"}

SYSTEMS = {
    "brinkmann": {
        "coords": ["u", "v", "x", "y"],
        "parameters": ["\\omega_1", "\\omega_2"],
        "domains": ["u" + AFTER, "v" + REALS, "x" + REALS, "y" + REALS],
        "line_element": ("ds^2 = -\\left(\\omega_1^2x^2 + \\omega_2^2y^2\\right)\\dfrac{du^2}{u^2}"
                         " - 2c\\,du\\,dv + dx^2 + dy^2"),
        "chart": ("ds^2 = -\\left(\\omega_1^2x^2 + \\omega_2^2y^2\\right)\\dfrac{du^2}{u^2}"
                  " - 2\\,du\\,dv + dx^2 + dy^2")},
    "rosen": {
        "coords": ["u", "V", "X", "Y"],
        "parameters": ["p_1", "p_2", "T"],
        "domains": ["u" + AFTER, "V" + REALS, "X" + REALS, "Y" + REALS],
        "line_element": ("ds^2 = -2c\\,du\\,dV + \\left(\\dfrac{u}{T}\\right)^{2p_1}dX^2"
                         " + \\left(\\dfrac{u}{T}\\right)^{2p_2}dY^2"),
        "chart": ("ds^2 = -2\\,du\\,dV + \\left(\\dfrac{u}{cT}\\right)^{2p_1}dX^2"
                  " + \\left(\\dfrac{u}{cT}\\right)^{2p_2}dY^2")},
    "turning": {
        "coords": ["u", "v", "\\xi", "\\eta"],
        "parameters": ["\\omega_1", "\\omega_2", "\\Omega"],
        "domains": ["u" + AFTER, "v" + REALS, "\\xi" + REALS, "\\eta" + REALS],
        "line_element": ("ds^2 = -\\left(\\left(\\omega_1^2 - \\Omega^2\\right)\\xi^2"
                         " + \\left(\\omega_2^2 - \\Omega^2\\right)\\eta^2\\right)\\dfrac{du^2}{u^2}"
                         " - 2c\\,du\\,dv + d\\xi^2 + d\\eta^2"
                         " - 2\\Omega\\left(\\xi\\,d\\eta - \\eta\\,d\\xi\\right)\\dfrac{du}{u}"),
        "chart": ("ds^2 = -\\left(\\left(\\omega_1^2 - \\Omega^2\\right)\\xi^2"
                  " + \\left(\\omega_2^2 - \\Omega^2\\right)\\eta^2\\right)\\dfrac{du^2}{u^2}"
                  " - 2\\,du\\,dv + d\\xi^2 + d\\eta^2"
                  " - 2\\Omega\\left(\\xi\\,d\\eta - \\eta\\,d\\xi\\right)\\dfrac{du}{u}")},
    "conformally_flat": {
        "coords": ["w", "V", "X", "Y"],
        "parameters": ["n", "T"],
        "domains": ["w" + AFTER, "V" + REALS, "X" + REALS, "Y" + REALS],
        "line_element": ("ds^2 = \\left(\\dfrac{w}{T}\\right)^{2n}\\left(-2c\\,dw\\,dV + dX^2 + dY^2\\right)"),
        "chart": ("ds^2 = \\left(\\dfrac{w}{cT}\\right)^{2n}\\left(-2\\,dw\\,dV + dX^2 + dY^2\\right)")},
}

DIMENSIONS = {
    (METRIC, "brinkmann"): {"u": "T", "v": "L", "x": "L", "y": "L", "\\omega_1": "1", "\\omega_2": "1"},
    (METRIC, "rosen"): {"u": "T", "V": "L", "X": "L", "Y": "L", "p_1": "1", "p_2": "1", "T": "T"},
    (METRIC, "turning"): {"u": "T", "v": "L", "\\xi": "L", "\\eta": "L",
                          "\\omega_1": "1", "\\omega_2": "1", "\\Omega": "1"},
    (METRIC, "conformally_flat"): {"w": "T", "V": "L", "X": "L", "Y": "L", "n": "1", "T": "T"},
}
HELD = {}
RATES = {}
DIGITS = 40
TOLERANCE = sp.Float("1e-30")


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in CHARTS]


def reader(system):
    import verify_metrics as vm
    chart = SYSTEMS[system]
    return vm.Reader(chart["coords"], chart["parameters"], ())


def ratio_powers(time, unit, light, text, state):
    """A pretty printer for a chart whose every value is a rational function times one power, with an
    exponent that holds a parameter, of the ratio of its time to the time T, as the Rosen chart's
    (u/T)^{2p_1}. The checker's canonical form writes (u/cT)^q as u^q c^-q T^-q, and the printer writes
    the chart's u as cu, so the powers of the time, of T and of c are gathered: the part of the time's
    exponent that holds a parameter is printed on the ratio, below the line where every term of it is
    negative, and what is left is a whole power of each, printed with the rest, factored.
    `state["printer"]` is the chart's printer, which the chart's check puts there first."""
    table = {}

    def pretty(value):
        value = sp.expand_power_base(sp.powdenest(sp.together(sp.sympify(value)), force=True), force=True)
        powers = {time: sp.Integer(0), unit: sp.Integer(0), light: sp.Integer(0)}
        rest = sp.Integer(1)
        for f in sp.Mul.make_args(value):
            base, k = f.as_base_exp()
            # A reciprocal stands as the base of a power whose exponent holds a parameter, as (1/T)^q.
            inner, m = base.as_base_exp()
            if m.is_Number and inner in powers and base != inner:
                base, k = inner, k * m
            if base in powers:
                powers[base] += k
            else:
                rest *= f
        if rest.has(time) or rest.has(unit):
            raise AssertionError(f"{METRIC}: {value} is not one power of the ratio of the time to T")
        exponent = sp.expand(powers[time])
        whole = sum((t for t in sp.Add.make_args(exponent) if t.is_Number), sp.Integer(0))
        symbolic = sp.expand(exponent - whole)
        left = sp.expand(powers[unit] + symbolic)
        light_power = sp.expand(powers[light])
        if not (left.is_Integer and light_power.is_Integer):
            raise AssertionError(f"{METRIC}: the powers of T or of c in {value} do not pair with the time")
        out = sp.factor(rest * time ** whole * unit ** left * light ** light_power)
        if symbolic == 0:
            return out
        printer = state["printer"]
        below = all(t.as_coeff_Mul()[0].is_negative for t in sp.Add.make_args(symbolic))
        shown = -symbolic if below else symbolic
        tex = text + "^{" + printer.positive_first(shown) + "}"
        placeholder = table.setdefault(tex, sp.Symbol(f"RATIOPOWER{len(table)}", positive=True))
        printer.overrides[placeholder] = tex
        return out * placeholder ** (-1 if below else 1)

    return pretty


def squares(names, across):
    """A pretty printer that factors each value with the frequency squares omega_i^2 as its names, so
    that omega_1^2 - omega_2^2 is never split into (omega_1 + omega_2)(omega_1 - omega_2): a frequency
    square may be negative, and the frequency then imaginary. A numerator that is a sum is collected
    on the coordinates across the wave, so the turning chart's (omega_1^2 - Omega^2)xi^2 stands as one
    term, as its line element writes it."""
    def pretty(value):
        value = sp.sympify(value)
        dummies = {s: sp.Dummy(positive=True) for s in names}
        value = sp.factor(value.subs({s: sp.sqrt(d) for s, d in dummies.items()}))
        top, bottom = sp.fraction(value)
        if sp.expand(top).is_Add:
            top = sp.collect(sp.expand(top), across, func=sp.factor)
        return (top / bottom).subs({d: s ** 2 for s, d in dummies.items()})

    return pretty


def chart_spec(system):
    """One chart: its line element, the line element its tensors are computed from, the printer's
    order of names, and the check of the chart at points."""
    chart = SYSTEMS[system]
    probe = reader(system)
    coords = [probe.symbol[c] for c in chart["coords"]]
    constants = [probe.parameters[name] for name in probe.parameters]
    state = {}

    def check_chart(built):
        state["printer"] = built.printer
        check(built, system)

    spec = {
        "metric_id": METRIC,
        "system": {"id": system, "name": NAMES[system], "coords": chart["coords"], "domains": chart["domains"],
                   "parameters": chart["parameters"], "line_element": chart["line_element"]},
        "chart_line_element": chart["chart"],
        # The speed of light stands before the time in a product, c^2u^2.
        "printer": {"lead": constants + [probe.c] + coords, "flip": False},
        "check": check_chart,
        # Every chart's components hold its time, which they print as c times it.
        "time": chart["coords"][0],
    }
    if system in ("brinkmann", "turning"):
        spec["pretty"] = squares([probe.parameters["omega_1"], probe.parameters["omega_2"]], coords[2:])
    if system in RATIO:
        unit = probe.parameters["T"]
        spec["pretty"] = ratio_powers(coords[0], unit, probe.c, RATIO[system], state)
    if system == "rosen":
        # The Ricci component along the wave, written as the sum of the two frequency squares.
        sum_ = "p_1\\left(1 - p_1\\right) + p_2\\left(1 - p_2\\right)"
        spec["rewrite"] = [("-\\dfrac{p_1^2 - p_1 + p_2^2 - p_2}{c^2\\,u^2}", "\\dfrac{" + sum_ + "}{c^2\\,u^2}"),
                           ("\\dfrac{p_1^2 - p_1 + p_2^2 - p_2}{c^2\\,u^2}", "-\\dfrac{" + sum_ + "}{c^2\\,u^2}")]
    return spec


def points(symbols, seed, count=3, positive=()):
    """`count` points of rationals for the given symbols, none of them zero, those in `positive` above zero."""
    rng = random.Random(seed)
    for _ in range(count):
        point = {s: sp.Rational(rng.choice([-1, 1]) * rng.randint(3, 40), rng.randint(7, 19)) for s in symbols}
        for s in positive:
            point[s] = abs(point[s])
        yield point


def zero_at(value, at):
    return abs(sp.N(sp.sympify(value).xreplace(at), DIGITS)) < TOLERANCE


def brinkmann_metric(u, x, y, profile):
    """The plane wave -2 du dv + x^T A x du^2 + dx^2 in the chart x^0 = u, coordinates (u, v, x, y)."""
    z = sp.Matrix([x, y])
    H = (z.T * profile * z)[0, 0]
    return sp.Matrix([[H, -1, 0, 0], [-1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])


def pulled_back(g, symbols, image):
    J = sp.Matrix(4, 4, lambda i, j: sp.diff(image[i], symbols[j]))
    return J.T * g * J


def lie_derivative(g, symbols, field):
    """The Lie derivative of the metric along the vector field, component by component."""
    n = len(symbols)
    return sp.Matrix(n, n, lambda a, b: sum(field[c] * sp.diff(g[a, b], symbols[c])
                                            + g[c, b] * sp.diff(field[c], symbols[a])
                                            + g[a, c] * sp.diff(field[c], symbols[b]) for c in range(n)))


def check(chart, system):
    import verify_metrics as vm
    name = f"{METRIC}/{system}"
    x = chart.symbols
    params = chart.reader.parameters
    g = sp.Matrix(chart.geo.g)
    if system == "brinkmann":
        u, v, a, b = x
        w1, w2 = params["omega_1"], params["omega_2"]
        ricci = chart.geo.ricci_ll()
        for i in range(4):
            for j in range(i, 4):
                want = (w1 ** 2 + w2 ** 2) / u ** 2 if (i, j) == (0, 0) else 0
                if vm.norm(sp.sympify(vm._at(ricci, (i, j))) - want) != 0:
                    raise AssertionError(f"{name}: R_{chart.coords_tex[i]}{chart.coords_tex[j]} is not "
                                         "(omega_1^2 + omega_2^2)/u^2 along the wave and zero elsewhere")
        if vm.norm(chart.geo.ricci_scalar()) != 0 or vm.norm(chart.geo.kretschmann()) != 0:
            raise AssertionError(f"{name}: a curvature scalar does not vanish")
        # The null translation and the scaling (u, v) -> (lambda u, v/lambda).
        for field in ([0, 1, 0, 0], [u, -v, 0, 0]):
            if any(vm.norm(e) != 0 for e in lie_derivative(g, x, field)):
                raise AssertionError(f"{name}: {field} is not a Killing vector")
        # A Heisenberg vector b d_x + b' x d_v, with b = u^(3/4) and u^(1/4) at omega_1^2 = 3/16.
        at = {w1: sp.sqrt(3) / 4}
        for power in (sp.Rational(3, 4), sp.Rational(1, 4)):
            bb = u ** power
            field = [0, sp.diff(bb, u) * a, bb, 0]
            if any(vm.norm(sp.sympify(e).subs(at)) != 0 for e in lie_derivative(g.subs(at), x, field)):
                raise AssertionError(f"{name}: u^{power} d_x + ... is not a Killing vector at omega_1^2 = 3/16")
        weyl = chart.geo.weyl_llll()
        for idx in vm._indices(4, 4):
            if vm.norm(sp.sympify(vm._at(weyl, idx)).subs(w2, w1)) != 0:
                raise AssertionError(f"{name}: the Weyl tensor does not vanish at omega_1^2 = omega_2^2")
        return
    if system == "rosen":
        u, V, X, Y = x
        p1, p2, T = params["p_1"], params["p_2"], params["T"]
        for at in points([p1, p2], 2003):
            unit = sp.Rational(5, 3)
            a1, a2 = (u / unit) ** at[p1], (u / unit) ** at[p2]
            image = [u, V + (at[p1] * a1 ** 2 * X ** 2 + at[p2] * a2 ** 2 * Y ** 2) / (2 * u), a1 * X, a2 * Y]
            profile = sp.diag(-at[p1] * (1 - at[p1]), -at[p2] * (1 - at[p2])) / u ** 2
            mine = g.subs({p1: at[p1], p2: at[p2], T: unit, chart.reader.c: 1})
            pulled = pulled_back(brinkmann_metric(u, image[2], image[3], profile), x, image)
            for point in points(x, 1991, positive=(u,)):
                for i in range(4):
                    for j in range(i, 4):
                        if not zero_at(pulled[i, j] - mine[i, j], point):
                            raise AssertionError(f"{name}: not the Brinkmann chart pulled back, slot "
                                                 f"{chart.coords_tex[i]}{chart.coords_tex[j]}")
        return
    if system == "turning":
        u, v, a, b = x
        w1, w2, Om = params["omega_1"], params["omega_2"], params["Omega"]
        brink = sp.Matrix([[-(w1 ** 2 * a ** 2 + w2 ** 2 * b ** 2) / u ** 2, -1, 0, 0],
                           [-1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
        if any(vm.norm(e) != 0 for e in (g.subs(Om, 0) - brink)):
            raise AssertionError(f"{name}: not the Brinkmann chart at Omega = 0")
        theta = Om * sp.log(u)
        R = sp.Matrix([[sp.cos(theta), sp.sin(theta)], [-sp.sin(theta), sp.cos(theta)]])
        z = R * sp.Matrix([a, b])
        profile = R * sp.diag(-w1 ** 2, -w2 ** 2) * R.T / u ** 2
        pulled = pulled_back(brinkmann_metric(u, z[0], z[1], profile), x, [u, v, z[0], z[1]])
        for point in points(x + [w1, w2, Om], 1969, positive=(u,)):
            for i in range(4):
                for j in range(i, 4):
                    if not zero_at(pulled[i, j] - g[i, j], point):
                        raise AssertionError(f"{name}: not the rotating profile pulled back, slot "
                                             f"{chart.coords_tex[i]}{chart.coords_tex[j]}")
        ricci = chart.geo.ricci_ll()
        for i in range(4):
            for j in range(i, 4):
                want = (w1 ** 2 + w2 ** 2) / u ** 2 if (i, j) == (0, 0) else 0
                if vm.norm(sp.sympify(vm._at(ricci, (i, j))) - want) != 0:
                    raise AssertionError(f"{name}: R_{chart.coords_tex[i]}{chart.coords_tex[j]} is not "
                                         "(omega_1^2 + omega_2^2)/u^2 along the wave and zero elsewhere")
        if any(vm.norm(e) != 0 for e in lie_derivative(g, x, [u, -v, 0, 0])):
            raise AssertionError(f"{name}: u d_u - v d_v is not a Killing vector")
        return
    # The conformally flat chart: the isotropic member with p = n/(2n + 1), from the Brinkmann chart.
    w, V, X, Y = x
    n, T = params["n"], params["T"]
    for at in points([n], 1970, positive=(n,)):
        unit = sp.Rational(5, 3)
        k = at[n]
        p = k / (2 * k + 1)
        scale = (w / unit) ** k
        u = unit * (w / unit) ** (2 * k + 1) / (2 * k + 1)
        image = [u, V + p * scale ** 2 * (X ** 2 + Y ** 2) / (2 * u), scale * X, scale * Y]
        profile = sp.diag(-p * (1 - p), -p * (1 - p)) / u ** 2
        mine = g.subs({n: k, T: unit, chart.reader.c: 1})
        pulled = pulled_back(brinkmann_metric(u, image[2], image[3], profile), x, image)
        for point in points(x, 1996, positive=(w,)):
            for i in range(4):
                for j in range(i, 4):
                    if not zero_at(pulled[i, j] - mine[i, j], point):
                        raise AssertionError(f"{name}: not the Brinkmann chart pulled back, slot "
                                             f"{chart.coords_tex[i]}{chart.coords_tex[j]}")
    weyl = chart.geo.weyl_llll()
    for idx in vm._indices(4, 4):
        if vm.norm(sp.sympify(vm._at(weyl, idx))) != 0:
            raise AssertionError(f"{name}: the Weyl tensor does not vanish")
