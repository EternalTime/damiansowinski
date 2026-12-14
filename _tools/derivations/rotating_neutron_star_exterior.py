"""The exterior of a rotating, magnetised star with a free quadrupole moment.

Manko, Mielke and Sanabria-Gomez, Phys. Rev. D 61, 081501 (2000), arXiv:gr-qc/0001081.
rotating_neutron_star_exterior.md beside this file records each chart's source and every drawing decision.

prolate_spheroidal  their line element (9) with the functions of (10), the constants of (4) and (7); their
                    delta is written sigma, since delta is Tomimatsu and Sato's parameter in the history.
                    The bracket of L that opens after its second x closes after -8k^2Mb(kx + M)(x^2 - 1),
                    as the raw layout of their (10) prints it and as Stute and Camenzind's (17) and Berti
                    and Stergioulas's (27) print the same function at Q = mu = 0.
weyl                Weyl and Papapetrou's coordinates of their (1) and (7): x = (r_+ + r_-)/(2k),
                    y = (r_+ - r_-)/(2k), r_pm = sqrt(rho^2 + (z pm k)^2).

Every chart leaves f, omega and h = exp(2 gamma) free, as the charts of quevedo_mashhoon do, and
defines them by the sourced polynomials in its parameters. Each chart is checked at points, in forty
digits, against the line element (9) with the functions of (10); the field equations are checked by
_tools/test_rotating_neutron_star_exterior.py.
"""
import mpmath as mp

METRIC = "rotating_neutron_star_exterior"
SYSTEMS = ("prolate_spheroidal", "weyl")
ARGS = {"prolate_spheroidal": ("x", "y"), "weyl": ("\\rho", "z")}
COORDS = {"prolate_spheroidal": ["t", "x", "y", "\\phi"], "weyl": ["t", "\\rho", "z", "\\phi"]}
NAMES = {"prolate_spheroidal": "Prolate spheroidal", "weyl": "Weyl-Papapetrou"}

# The three polynomials of their (10), in their x and y, with their delta written sigma.
E_TEX = ("\\left(4\\left(k^2(x^2 - 1) + \\sigma(1 - y^2)\\right)^2 + (a - b)\\left((a - b)(d - \\sigma) - M^2b\\right)"
         "(1 - y^2)^2\\right)^2 - 16k^2(x^2 - 1)(1 - y^2)\\left((a - b)\\left(k^2(x^2 - y^2) + 2\\sigma y^2\\right)"
         " + M^2by^2\\right)^2")
D_TEX = ("\\left(4(k^2x^2 - \\sigma y^2)^2 + 2kMx\\left(2k^2(x^2 - 1) + (2\\sigma + ab - b^2)(1 - y^2)\\right)"
         " + (a - b)\\left((a - b)(d - \\sigma) - M^2b\\right)(y^4 - 1) - 4d^2\\right)^2"
         " + 4y^2\\left(2k^2(x^2 - 1)\\left(kx(a - b) - Mb\\right) - 2Mb\\sigma(1 - y^2)"
         " + \\left((a - b)(k^2 - 2\\sigma) - M^2b\\right)(2kx + M)(1 - y^2)\\right)^2")
L_TEX = ("8k^2(x^2 - 1)\\left((a - b)\\left(k^2(x^2 - y^2) + 2\\sigma y^2\\right) + M^2by^2\\right)"
         "\\left(kMx\\left((2kx + M)^2 - a^2 + b^2 - 2y^2(2\\sigma + ab - b^2)\\right) - 2y^2(4\\sigma d - M^2b^2)\\right)"
         " - \\left(4\\left(k^2(x^2 - 1) + \\sigma(1 - y^2)\\right)^2 + (a - b)\\left((a - b)(d - \\sigma) - M^2b\\right)"
         "(1 - y^2)^2\\right)\\left((1 - y^2)\\left(2M(2kx + M)\\left((a - b)(d - \\sigma) - b(M^2 + 2\\sigma)\\right)"
         " - 4M^2b\\sigma + (a - b)(4\\sigma d - M^2b^2)\\right) - 8k^2Mb(kx + M)(x^2 - 1)\\right)")

# Their complex A, B, C of (6) and Kinnersley's polynomial of (11), written A, B, C and K in a calligraphic hand on
# the page, since A is the four-potential there.
CA_TEX = ("4\\left((k^2x^2 - \\sigma y^2)^2 - d^2 - ik^3xy(a - b)(x^2 - 1)\\right) - (1 - y^2)\\left((a - b)(d - \\sigma) - M^2b\\right)"
          "\\left((a - b)(y^2 + 1) + 4ikxy\\right)")
CB_TEX = ("kx\\left(2k^2(x^2 - 1) + \\left(b(a - b) + 2\\sigma\\right)(1 - y^2)\\right) + iy\\left(2k^2b(x^2 - 1)"
          " - \\left(k^2(a - b) - M^2b - 2a\\sigma\\right)(1 - y^2)\\right)")
CC_TEX = "2k^2y(x^2 - 1) + \\left(2\\sigma y - ikx(a - b)\\right)(1 - y^2)"
CK_TEX = ("2k^2(x^2 - 1)\\left(2kx + 3M + iy(a - b)\\right) - (a - b)\\left(2Ma - Mb(1 - y^2) - 4i\\sigma y\\right)"
          " + 2(2kx + M)\\left(\\sigma(1 - y^2) + M(M - iby)\\right) + 4M\\sigma")
POTENTIAL = ("The potential has the components $A_t = -\\mathrm{Re}\\left(2i\\mu\\mathcal{C}/(\\mathcal{A} + 2M\\mathcal{B})\\right)$ and "
             "$A_\\phi = \\mathrm{Re}\\left(\\mu(1 - y^2)\\mathcal{K}/(\\mathcal{A} + 2M\\mathcal{B})\\right)$, where $\\mathcal{A}$, "
             "$\\mathcal{B}$, $\\mathcal{C}$, and $\\mathcal{K}$ are complex polynomials in $x$ and $y$.")


def constants(M, a, b, mu, sqrt=mp.sqrt):
    """sigma, d and k of their (4) and (7)."""
    d = (M * M - (a - b) ** 2) / 4
    sigma = (mu * mu - M * M * b * b) / (M * M - (a - b) ** 2)
    return sigma, d, sqrt(d + sigma)


def polynomials(x, y, M, a, b, mu, k, sigma, d):
    """E, D and L of their (10); x and y may be numbers, sympy expressions or jets."""
    s, ab = sigma, a - b
    w = ab * (ab * (d - s) - M * M * b)
    one_y = 1 - y * y
    first = 4 * (k * k * (x * x - 1) + s * one_y) ** 2 + w * one_y ** 2
    second = ab * (k * k * (x * x - y * y) + 2 * s * y * y) + M * M * b * y * y
    E = first ** 2 - 16 * k * k * (x * x - 1) * one_y * second ** 2
    D = ((4 * (k * k * x * x - s * y * y) ** 2 + 2 * k * M * x * (2 * k * k * (x * x - 1) + (2 * s + a * b - b * b) * one_y)
          + w * (y ** 4 - 1) - 4 * d * d) ** 2
         + 4 * y * y * (2 * k * k * (x * x - 1) * (k * x * ab - M * b) - 2 * M * b * s * one_y
                        + (ab * (k * k - 2 * s) - M * M * b) * (2 * k * x + M) * one_y) ** 2)
    L = (8 * k * k * (x * x - 1) * second
         * (k * M * x * ((2 * k * x + M) ** 2 - a * a + b * b - 2 * y * y * (2 * s + a * b - b * b))
            - 2 * y * y * (4 * s * d - M * M * b * b))
         - first * (one_y * (2 * M * (2 * k * x + M) * (ab * (d - s) - b * (M * M + 2 * s)) - 4 * M * M * b * s
                             + ab * (4 * s * d - M * M * b * b))
                    - 8 * k * k * M * b * (k * x + M) * (x * x - 1)))
    return E, D, L


def potentials(x, y, M, a, b, mu, sqrt=mp.sqrt):
    """f, omega and h = exp(2 gamma) of their (10)."""
    sigma, d, k = constants(M, a, b, mu, sqrt)
    E, D, L = polynomials(x, y, M, a, b, mu, k, sigma, d)
    return E / D, (y * y - 1) * L / E, E / (16 * k ** 8 * (x * x - y * y) ** 4)


def ernst(x, y, M, a, b, mu):
    """Their complex A, B, C of (6), the Ernst potentials E = (A - 2MB)/(A + 2MB) and Phi = 2i mu C/(A + 2MB),
    and Kinnersley's potential K of (11), whose real part is A_phi; in mpmath complex arithmetic."""
    I = mp.mpc(0, 1)
    sigma, d, k = constants(M, a, b, mu)
    ab = a - b
    A = (4 * ((k * k * x * x - sigma * y * y) ** 2 - d * d - I * k ** 3 * x * y * ab * (x * x - 1))
         - (1 - y * y) * (ab * (d - sigma) - M * M * b) * (ab * (y * y + 1) + 4 * I * k * x * y))
    B = (k * x * (2 * k * k * (x * x - 1) + (b * ab + 2 * sigma) * (1 - y * y))
         + I * y * (2 * k * k * b * (x * x - 1) - (k * k * ab - M * M * b - 2 * a * sigma) * (1 - y * y)))
    C = 2 * k * k * y * (x * x - 1) + (2 * sigma * y - I * k * x * ab) * (1 - y * y)
    Kp = (2 * k * k * (x * x - 1) * (2 * k * x + 3 * M + I * y * ab) - ab * (2 * M * a - M * b * (1 - y * y) - 4 * I * sigma * y)
          + 2 * (2 * k * x + M) * (sigma * (1 - y * y) + M * (M - I * b * y)) + 4 * M * sigma)
    return (A - 2 * M * B) / (A + 2 * M * B), 2 * I * mu * C / (A + 2 * M * B), mu * (1 - y * y) * Kp / (A + 2 * M * B)


def spheroidal(system, u, v, M, k, sqrt=mp.sqrt, cos=mp.cos):
    """The x and y of a point given in the chart's second and third coordinates."""
    if system == "prolate_spheroidal":
        return u, v
    rp, rm = sqrt(u * u + (v + k) ** 2), sqrt(u * u + (v - k) ** 2)
    return (rp + rm) / (2 * k), (rp - rm) / (2 * k)


# -- the names each chart defines ------------------------------------------------------------------

_SHARED = [
    ("M", "Mass, a length"),
    ("a", "Angular momentum per unit mass, $a = J/M$ with $J$ the angular momentum, a length"),
    ("b", "A real length that sets the mass quadrupole moment, "
          "$Q = -M\\left(M^4 + 2M^2(a^2 + b^2) - (3a + b)(a - b)^3 - 4\\mu^2\\right)/\\left(4\\left(M^2 - (a - b)^2\\right)\\right)$"),
    ("\\mu", "Magnetic dipole moment, a length squared"),
    ("\\sigma", "Constant $\\sigma = (\\mu^2 - M^2b^2)/\\left(M^2 - (a - b)^2\\right)$, a length squared"),
    ("d", "Constant $d = \\left(M^2 - (a - b)^2\\right)/4$, a length squared"),
    ("k", "Length $k = \\sqrt{d + \\sigma}$, half the distance between the two foci of the spheroidal coordinates on the axis"),
]
_SPHEROIDAL = {
    "weyl": [("r_\\pm", "Distances $r_\\pm = \\sqrt{\\rho^2 + (z \\pm k)^2}$ from the two foci"),
             ("x", "Spheroidal coordinate $x = (r_+ + r_-)/(2k)$"), ("y", "Spheroidal coordinate $y = (r_+ - r_-)/(2k)$")],
}
_POLYNOMIALS = [("E", "Polynomial in $x$ and $y$ of length dimension eight, $E = " + E_TEX + "$"),
                ("D", "Polynomial in $x$ and $y$ of length dimension eight, $D = " + D_TEX + "$"),
                ("L", "Polynomial in $x$ and $y$ of length dimension nine, $L = " + L_TEX + "$"),
                ("\\mathcal{A}", "Complex polynomial in $x$ and $y$ of length dimension four, $\\mathcal{A} = " + CA_TEX + "$"),
                ("\\mathcal{B}", "Complex polynomial in $x$ and $y$ of length dimension three, $\\mathcal{B} = " + CB_TEX + "$"),
                ("\\mathcal{C}", "Complex polynomial in $x$ and $y$ of length dimension two, $\\mathcal{C} = " + CC_TEX + "$"),
                ("\\mathcal{K}", "Complex polynomial in $x$ and $y$ of length dimension three, $\\mathcal{K} = " + CK_TEX + "$")]


def _functions(system):
    args = "(" + ",".join(ARGS[system]) + ")"
    return [("f = f" + args, "Dimensionless function $f = E/D$, with $f = 1$ at infinity"),
            ("\\omega = \\omega" + args, "Length $\\omega = (y^2 - 1)L/E$, the frame dragging function"),
            ("h = h" + args, "Dimensionless function $h = e^{2\\gamma} = E/\\left(16k^8(x^2 - y^2)^4\\right)$")]


def parameters(system):
    """The chart's parameters with their descriptions, in the order the page lists them."""
    return [{"symbol": s, "description": t} for s, t in _SHARED + _SPHEROIDAL.get(system, []) + _POLYNOMIALS + _functions(system)]


LINES = {
    "prolate_spheroidal": ("ds^2 = -f\\left(dt - \\omega\\,d\\phi\\right)^2 + \\dfrac{k^2}{f}\\left(h\\left(x^2 - y^2\\right)"
                           "\\left(\\dfrac{dx^2}{x^2 - 1} + \\dfrac{dy^2}{1 - y^2}\\right) + \\left(x^2 - 1\\right)\\left(1 - y^2\\right)d\\phi^2\\right)"),
    "weyl": ("ds^2 = -f\\left(dt - \\omega\\,d\\phi\\right)^2 + \\dfrac{1}{f}\\left(h\\left(d\\rho^2 + dz^2\\right) + \\rho^2d\\phi^2\\right)"),
}
_TAIL = ["\\phi \\in [0, 2\\pi)", "k^2 > 0", "f \\ne 0"]
DOMAINS = {
    "prolate_spheroidal": ["t \\in (-\\infty, \\infty)", "x \\in (1, \\infty)", "y \\in [-1, 1]"] + _TAIL,
    "weyl": ["t \\in (-\\infty, \\infty)", "\\rho \\in (0, \\infty)", "z \\in (-\\infty, \\infty)"] + _TAIL,
}
CONVENTIONS = {
    "prolate_spheroidal": ("We use prolate spheroidal coordinates $(t, x, y, \\phi)$, with $x$ and $y$ dimensionless; the source's "
                           "Boyer-Lindquist-like coordinates are $R$ and $\\theta$, with $kx = R - M$ and $y = \\cos\\theta$ in its "
                           "equation (13) [manko2000neutron]. "
                           "Weyl's canonical coordinates are $\\rho = k\\sqrt{(x^2 - 1)(1 - y^2)}$ and $z = kxy$. " + POTENTIAL),
    "weyl": "We use Weyl's canonical coordinates $(t, \\rho, z, \\phi)$, with $\\rho$ and $z$ lengths. " + POTENTIAL,
}
CONVENTION = ("We use geometric units $G = c = 1$, in which $t$, $M$, $a$, and $b$ are lengths and $\\mu$ is a length squared, "
              "and the Ricci tensor is the standard contraction, $R_{\\mu\\nu} = R^\\alpha{}_{\\mu\\alpha\\nu}$. "
              "The metric and the potential $A$ solve the Einstein-Maxwell equations "
              "$G_{\\mu\\nu} = 2\\left(F_{\\mu\\alpha}F_\\nu{}^\\alpha - \\tfrac{1}{4}g_{\\mu\\nu}F_{\\alpha\\beta}F^{\\alpha\\beta}\\right)$ "
              "and $\\nabla_\\mu F^{\\mu\\nu} = 0$, with $F_{\\mu\\nu} = \\partial_\\mu A_\\nu - \\partial_\\nu A_\\mu$.")

_DIMS = {"t": "L", "x": "1", "y": "1", "\\phi": "1", "\\rho": "L", "z": "L",
         "M": "L", "a": "L", "b": "L", "\\mu": "L**2", "\\sigma": "L**2", "d": "L**2", "k": "L", "r_\\pm": "L",
         "E": "L**8", "D": "L**8", "L": "L**9", "\\mathcal{A}": "L**4", "\\mathcal{B}": "L**3", "\\mathcal{C}": "L**2",
         "\\mathcal{K}": "L**3", "f": "1", "\\omega": "L", "h": "1"}
DIMENSIONS = {(METRIC, s): {p["symbol"].split(" = ")[0]: _DIMS[p["symbol"].split(" = ")[0]] for p in parameters(s)}
              | {c: _DIMS[c] for c in COORDS[s]} for s in SYSTEMS}


def register(module):
    module.CHARTS[METRIC] = [lambda system=system: chart_spec(system) for system in SYSTEMS]


def chart_spec(system):
    """Print the tensors in f, omega, h and their derivatives, without their definitions written out."""
    import sympy as sp
    import verify_metrics as vm
    import quevedo_mashhoon as qm

    coords = COORDS[system]
    args = "(" + ",".join(ARGS[system]) + ")"
    names = {"prolate_spheroidal": ["k"], "weyl": []}[system]
    chart_parameters = names + ["f = f" + args, "\\omega = \\omega" + args, "h = h" + args]
    probe = vm.Reader(coords, chart_parameters, ())
    u, v = probe.symbol[coords[1]], probe.symbol[coords[2]]
    funcs = [probe.parameters[n] for n in ("f", "omega", "h")]
    lead = list(funcs)
    for fn in funcs:
        lead.extend([sp.Derivative(fn, u), sp.Derivative(fn, v), sp.Derivative(fn, (u, 2)),
                     sp.Derivative(fn, u, v), sp.Derivative(fn, (v, 2))])
    lead.extend([u, v] + [probe.parameters[n] for n in names])
    spec = {"metric_id": METRIC,
            "system": {"id": system, "name": NAMES[system], "coords": coords, "domains": DOMAINS[system],
                       "parameters": [p["symbol"] for p in parameters(system)], "line_element": LINES[system]},
            "chart_parameters": chart_parameters, "chart_line_element": LINES[system],
            "printer": {"lead": lead, "factors": lead},
            "pretty": lambda value: sp.powsimp(sp.factor(sp.sympify(value)), combine="exp")}

    def check(chart):
        check_chart(chart, system)
        value, text = qm.compact_kretschmann(chart)
        chart.geo.kretschmann = lambda: value
        spec["kretschmann"] = text

    spec["check"] = check
    spec["scalar_check"] = check_scalar_at_points
    return spec


def check_scalar_at_points(chart, field, difference):
    """Compare the compact printed contraction at two numerical points."""
    import random
    import sympy as sp
    from sympy.core.function import AppliedUndef
    if field != "kretschmann":
        raise AssertionError(field)
    atoms = difference.atoms(sp.Derivative) | difference.atoms(AppliedUndef) | difference.free_symbols
    rng = random.Random(2000)
    for _ in range(2):
        values = {atom: sp.Rational(rng.randint(20, 80), 17) for atom in sorted(atoms, key=sp.default_sort_key)}
        values[chart.symbols[1]] = sp.Rational(13, 5)
        values[chart.symbols[2]] = sp.Rational(2, 5)
        error = complex(difference.xreplace(values).evalf(40))
        if abs(error) > 1e-20:
            raise AssertionError(f"{METRIC}: compact Kretschmann contraction differs by {error}")


# Two parameter sets with every parameter nonzero, inside the subextreme range k^2 > 0, and a point each.
POINTS = [((2, mp.mpf("0.6"), mp.mpf("-0.3"), mp.mpf("0.5")), (mp.mpf("2.7"), mp.mpf("0.35"))),
          ((1, mp.mpf("0.45"), mp.mpf("0.2"), mp.mpf("-0.3")), (mp.mpf("3.4"), mp.mpf("-0.55")))]


def check_chart(chart, system):
    """Compare the displayed metric, with the sourced f, omega and h, to their (9) at nontrivial points."""
    import sympy as sp
    with mp.workdps(40):
        for (M, a, b, mu), (x, y) in POINTS:
            sigma, d, k = constants(M, a, b, mu)
            f, omega, h = potentials(x, y, M, a, b, mu)
            if system == "prolate_spheroidal":
                point = (x, y)
            else:
                point = (k * mp.sqrt((x * x - 1) * (1 - y * y)), k * x * y)
            # their (9) in x and y, then the chart's coordinates through the Jacobian of the map
            gxx, gyy = k * k * h * (x * x - y * y) / (f * (x * x - 1)), k * k * h * (x * x - y * y) / (f * (1 - y * y))
            gpp = k * k * (x * x - 1) * (1 - y * y) / f - f * omega * omega
            jac = mp.matrix(2, 2)
            for j, step in enumerate(((mp.mpf("1e-12"), 0), (0, mp.mpf("1e-12")))):
                up = spheroidal(system, point[0] + step[0], point[1] + step[1], M, k)
                down = spheroidal(system, point[0] - step[0], point[1] - step[1], M, k)
                jac[0, j], jac[1, j] = ((up[0] - down[0]) / mp.mpf("2e-12"), (up[1] - down[1]) / mp.mpf("2e-12"))
            plane = jac.T * mp.diag([gxx, gyy]) * jac
            expected = [[-f, 0, 0, f * omega], [0, plane[0, 0], plane[0, 1], 0], [0, plane[1, 0], plane[1, 1], 0],
                        [f * omega, 0, 0, gpp]]
            values = {chart.symbols[1]: sp.Float(str(point[0]), 40), chart.symbols[2]: sp.Float(str(point[1]), 40)}
            for name, val in (("M", M), ("k", k), ("f", f), ("omega", omega), ("h", h)):
                if name in chart.reader.parameters:
                    values[chart.reader.parameters[name]] = sp.Float(str(val), 40)
            for i in range(4):
                for j in range(4):
                    got = mp.mpf(str(sp.N(chart.geo.g[i, j].subs(values, simultaneous=True), 35)))
                    if abs(got - expected[i][j]) > mp.mpf("1e-18") * max(1, abs(expected[i][j])):
                        raise AssertionError(f"{METRIC}/{system}: metric component {i},{j} disagrees at {point}")


# -- the functions and their derivatives for the drawings ------------------------------------------

# One parameter set for every drawing, in units of the mass: a = M/2, b = -M/5, mu = M^2/4, which gives
# sigma = 3/68, d = 51/400, k^2 = 1167/6800 and Q = -0.433 M^3, 1.73 times Kerr's -Ma^2 at the same spin.
FIGURE = {"M": 1, "a": "1/2", "b": "-1/5", "mu": "1/4"}
FIGURE_SETTINGS = "$M = 1$, $a = M/2$, $b = -M/5$, $\\mu = M^2/4$."


def _figure_values(u, v, system, digits=None):
    """Both derivatives of the three displayed functions as second order jets."""
    import numpy as np
    import black_saturn as bs
    if digits is None:
        u, v = np.asarray(u, dtype=float), np.asarray(v, dtype=float)
        one, zero = 1.0, 0.0
        M, a, b, mu = 1.0, 0.5, -0.2, 0.25
        backend, sqrt = bs.NUMPY, np.sqrt
    else:
        one, zero = mp.mpf(1), mp.mpf(0)
        u, v = mp.mpf(u), mp.mpf(v)
        M, a, b, mu = one, one / 2, -one / 5, one / 4
        backend, sqrt = bs.MPMATH, mp.sqrt
    sigma, d, k = constants(M, a, b, mu, sqrt)
    first, second = bs.Jet(u, one, zero), bs.Jet(v, zero, one)
    x, y = spheroidal(system, first, second, M, k, backend["sqrt"], backend["cos"])
    result = potentials(x, y, M, a, b, mu, sqrt)
    return {name: dict(zip(bs.ORDERS, value.parts())) for name, value in zip(("f", "omega", "h"), result)}


_LAST = {}


def figure_values(u, v, system, digits=None):
    """Reuse the jet at a point while its six derivative components are read."""
    import numpy as np
    if digits is None:
        u, v = np.asarray(u, dtype=float), np.asarray(v, dtype=float)
        key = (system, digits, u.shape, u.tobytes(), v.shape, v.tobytes())
    else:
        key = (system, digits, repr(u), repr(v))
    if key not in _LAST:
        if digits is None:
            result = _figure_values(u, v, system, digits)
        else:
            with mp.workdps(digits):
                result = _figure_values(u, v, system, digits)
        if len(_LAST) >= 8:
            _LAST.clear()
        _LAST[key] = result
    return _LAST[key]
