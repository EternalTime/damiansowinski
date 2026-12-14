"""The exterior of a rotating neutron star, the field of Manko, Mielke and Sanabria-Gomez:
.venv.noindex/bin/python -m unittest discover -s _tools

What its texts and drawings state, held on the published files. The physics needs sympy and mpmath
and is skipped where they are absent. It holds the published Einstein tensor of the prolate
spheroidal chart, read through the checker's reader, to the Maxwell stress of their four-potential,
A_t = -Re(Phi) and A_phi = Re(K), at points in forty digits, with Maxwell's equations; the Ernst
potentials on the axis to their axis data (4); their mass quadrupole (8) to the axis data's
expansion; the member a = b = mu = 0 to Zipoy and Voorhees's delta = 2; and the member a = b = 0 to
the published metric of Bonnor's magnetic dipole.
"""
import importlib.util
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = all(importlib.util.find_spec(name) is not None for name in ("sympy", "mpmath", "numpy"))
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = "rotating_neutron_star_exterior"

# Parameter sets with every parameter nonzero and k^2 > 0, each with a point off the axis and the equator.
POINTS = [(("2", "0.6", "-0.3", "0.5"), ("2.7", "0.35")),
          (("1", "0.45", "0.2", "-0.3"), ("3.4", "-0.55")),
          (("1", "0.5", "-0.2", "0.25"), ("1.6", "0.8"))]


def load(folder, metric=METRIC):
    return json.loads((DATA / folder / f"{metric}.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in load("metrics")["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs sympy, mpmath and numpy")
class Physics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import mpmath as mp
        import rotating_neutron_star_exterior as ns
        cls.mp, cls.ns = mp, ns

    def jets(self, M, a, b, mu, x, y):
        """f, omega and h with their first and second derivatives in x and y."""
        import black_saturn as bs
        mp = self.mp
        X, Y = bs.Jet(x, mp.mpf(1), mp.mpf(0)), bs.Jet(y, mp.mpf(0), mp.mpf(1))
        values = self.ns.potentials(X, Y, M, a, b, mu)
        return {name: dict(zip(bs.ORDERS, value.parts())) for name, value in zip(("f", "omega", "h"), values)}

    def potential(self, M, a, b, mu):
        """Their four-potential, A_t = -Re(Phi) and A_phi = Re(K), with K Kinnersley's potential (11)."""
        def at(x, y):
            _, Phi, K = self.ns.ernst(x, y, M, a, b, mu)
            return -Phi.real, K.real
        return at

    def test_the_published_einstein_tensor_is_the_maxwell_stress(self):
        """G_mn = 2(F_ma F_n^a - g_mn F_ab F^ab/4) in units G = c = 1 and Gaussian charge, the
        published G_mn of the prolate chart read back with the sourced f, omega and h, and
        d_m(sqrt(-g) F^mn) = 0, each at points in forty digits."""
        import sympy as sp
        import verify_metrics as vm
        mp = self.mp
        published = chart("prolate_spheroidal")
        reader = vm.Reader(published["coords"], ["k", "f = f(x,y)", "\\omega = \\omega(x,y)", "h = h(x,y)"], ())
        x, y = reader.symbol["x"], reader.symbol["y"]
        names = {"t": 0, "x": 1, "y": 2, "\\phi": 3}
        G = {}
        for entry in published["einstein_tensor"]["variants"]["ll"]["nonzero"]:
            i, j = (names[n] for n in entry["indices"])
            G[i, j] = reader(entry["value"])
        orders = {(): "", (x,): "1", (y,): "2", (x, x): "11", (x, y): "12", (y, x): "12", (y, y): "22"}
        with mp.workdps(40):
            for parameters, (px, py) in POINTS:
                M, a, b, mu = (mp.mpf(v) for v in parameters)
                X, Y = mp.mpf(px), mp.mpf(py)
                sigma, d, k = self.ns.constants(M, a, b, mu)
                jet = self.jets(M, a, b, mu, X, Y)
                values = {x: sp.Float(str(X), 45), y: sp.Float(str(Y), 45), reader.parameters["k"]: sp.Float(str(k), 45)}
                for name in ("f", "omega", "h"):
                    applied = reader.parameters[name]
                    values[applied] = sp.Float(str(jet[name][""]), 45)
                for expression in G.values():
                    for atom in expression.atoms(sp.Derivative):
                        variables = tuple(v for v, n in atom.variable_count for _ in range(n))
                        values[atom] = sp.Float(str(jet[atom.expr.func.__name__.replace("\\", "")][orders[variables]]), 45)
                f, omega, h = (jet[n][""] for n in ("f", "omega", "h"))
                g = mp.matrix([[-f, 0, 0, f * omega],
                               [0, k * k * h * (X * X - Y * Y) / (f * (X * X - 1)), 0, 0],
                               [0, 0, k * k * h * (X * X - Y * Y) / (f * (1 - Y * Y)), 0],
                               [f * omega, 0, 0, k * k * (X * X - 1) * (1 - Y * Y) / f - f * omega * omega]])
                gi = g ** -1
                A = self.potential(M, a, b, mu)
                dA = [[mp.diff(lambda u, v, c=c: A(u, v)[c], (X, Y), order) for c in (0, 1)]
                      for order in ((1, 0), (0, 1))]
                F = mp.zeros(4, 4)
                F[1, 0], F[2, 0], F[1, 3], F[2, 3] = dA[0][0], dA[1][0], dA[0][1], dA[1][1]
                F[0, 1], F[0, 2], F[3, 1], F[3, 2] = -F[1, 0], -F[2, 0], -F[1, 3], -F[2, 3]
                Fup = gi * F * gi
                square = sum(F[m, n] * Fup[m, n] for m in range(4) for n in range(4))
                mixed = F * gi * F.T
                stress = [[2 * (mixed[m, n] - g[m, n] * square / 4) for n in range(4)] for m in range(4)]
                scale = max(abs(v) for row in stress for v in row)
                self.assertGreater(scale, mp.mpf("1e-6"))
                for m in range(4):
                    for n in range(4):
                        einstein = mp.mpf(str(sp.N(G[m, n].xreplace(values), 40))) if (m, n) in G else 0
                        self.assertLess(abs(einstein - stress[m][n]), mp.mpf("1e-20") * scale, (parameters, m, n))

    def test_the_field_solves_maxwells_equations(self):
        """d_x(sqrt(-g) F^{x n}) + d_y(sqrt(-g) F^{y n}) = 0 for n = t and phi, by differences of the
        sourced potentials in forty digits."""
        mp = self.mp
        with mp.workdps(40):
            for parameters, (px, py) in POINTS[:2]:
                M, a, b, mu = (mp.mpf(v) for v in parameters)
                sigma, d, k = self.ns.constants(M, a, b, mu)
                A = self.potential(M, a, b, mu)

                def flux(u, v, n):
                    f, omega, h = self.ns.potentials(u, v, M, a, b, mu)
                    g = mp.matrix([[-f, 0, 0, f * omega],
                                   [0, k * k * h * (u * u - v * v) / (f * (u * u - 1)), 0, 0],
                                   [0, 0, k * k * h * (u * u - v * v) / (f * (1 - v * v)), 0],
                                   [f * omega, 0, 0, k * k * (u * u - 1) * (1 - v * v) / f - f * omega * omega]])
                    gi = g ** -1
                    root = mp.sqrt(-mp.det(g))
                    F = mp.zeros(4, 4)
                    F[1, 0] = mp.diff(lambda s: A(s, v)[0], u)
                    F[2, 0] = mp.diff(lambda s: A(u, s)[0], v)
                    F[1, 3] = mp.diff(lambda s: A(s, v)[1], u)
                    F[2, 3] = mp.diff(lambda s: A(u, s)[1], v)
                    F[0, 1], F[0, 2], F[3, 1], F[3, 2] = -F[1, 0], -F[2, 0], -F[1, 3], -F[2, 3]
                    Fup = gi * F * gi
                    return root * Fup[1, n], root * Fup[2, n]

                X, Y = mp.mpf(px), mp.mpf(py)
                for n in (0, 3):
                    divergence = (mp.diff(lambda s: flux(s, Y, n)[0], X, h=mp.mpf("1e-8"))
                                  + mp.diff(lambda s: flux(X, s, n)[1], Y, h=mp.mpf("1e-8")))
                    size = abs(flux(X, Y, n)[0]) + abs(flux(X, Y, n)[1])
                    self.assertLess(abs(divergence), mp.mpf("1e-12") * size, (parameters, n))

    def test_the_printed_potential_is_the_sourced_one(self):
        """Each chart's convention prints A_t and A_phi through the complex polynomials its parameters
        define; read back, with the calligraphic letters and i translated for the checker's reader,
        they are -Re(Phi) and Re(K) of their (6) and (11) at points, the potential the two tests above
        hold to the field equations."""
        import re
        import sympy as sp
        import verify_metrics as vm
        mp = self.mp
        names = {"\\mathcal{A}": "U", "\\mathcal{B}": "V", "\\mathcal{C}": "W", "\\mathcal{K}": "N"}

        def plain(text):
            for tex, name in names.items():
                text = text.replace(tex, name)
            return text
        reader = vm.Reader(["t", "x", "y", "\\phi"], ["M", "a", "b", "\\mu", "\\sigma", "d", "k", "i", "U", "V", "W", "N"], ())
        P = reader.parameters
        for system in ("prolate_spheroidal", "weyl"):
            published = chart(system)
            polynomials = {}
            for parameter in published["parameters"]:
                if parameter["symbol"] in names:
                    body = parameter["description"].split(" = ", 1)[1].rstrip("$")
                    polynomials[P[names[parameter["symbol"]]]] = reader(plain(body))
            self.assertEqual(len(polynomials), 4, system)
            components = {}
            for component, sign, inner in re.findall(r"\$A_(t|\\phi) = (-?)\\mathrm\{Re\}\\left\((.*?)\\right\)\$",
                                                     published["convention"]):
                components[component] = (-1 if sign else 1, reader(plain(inner)).xreplace(polynomials))
            self.assertEqual(set(components), {"t", "\\phi"}, system)
            with mp.workdps(30):
                for parameters, (px, py) in POINTS:
                    M, a, b, mu = (mp.mpf(v) for v in parameters)
                    sigma, d, k = self.ns.constants(M, a, b, mu)
                    X, Y = mp.mpf(px), mp.mpf(py)
                    values = {P["M"]: M, P["a"]: a, P["b"]: b, P["mu"]: mu, P["sigma"]: sigma, P["d"]: d, P["k"]: k,
                              P["i"]: sp.I, reader.symbol["x"]: X, reader.symbol["y"]: Y}
                    values = {key: (value if value is sp.I else sp.Float(str(value), 35)) for key, value in values.items()}
                    want = self.potential(M, a, b, mu)(X, Y)
                    for slot, component in enumerate(("t", "\\phi")):
                        sign, expression = components[component]
                        got = sign * sp.re(sp.N(expression.xreplace(values), 30))
                        self.assertLess(abs(mp.mpf(str(got)) - want[slot]), mp.mpf("1e-20") * (1 + abs(want[slot])),
                                        (system, component, parameters))

    def test_the_ernst_potentials_on_the_axis_are_their_axis_data(self):
        """At y = 1, z = kx, E = e(z) and Phi = f(z) of their (4)."""
        mp = self.mp
        I = mp.mpc(0, 1)
        with mp.workdps(30):
            for parameters, _ in POINTS:
                M, a, b, mu = (mp.mpf(v) for v in parameters)
                sigma, d, k = self.ns.constants(M, a, b, mu)
                for z in (mp.mpf("2.5") * k, mp.mpf(7)):
                    E, Phi, _ = self.ns.ernst(z / k, mp.mpf(1), M, a, b, mu)
                    below = (z + M - I * a) * (z + I * b) + d - sigma - a * b
                    self.assertLess(abs(E - ((z - M - I * a) * (z + I * b) + d - sigma - a * b) / below), mp.mpf("1e-25"))
                    self.assertLess(abs(Phi - I * mu / below), mp.mpf("1e-25"))

    def test_the_mass_spin_and_quadrupole_of_the_axis_data_are_their_8(self):
        """On the axis xi = (1 - e)/(1 + e) = M(z + ib)/((z - ia)(z + ib) + d - sigma - ab) by their (4), and
        its expansion xi = M/z + iMa/z^2 + m_2/z^3 + ... gives the mass, the angular momentum Ma, and
        the mass quadrupole m_2, which no lower moment corrects, equal to their (8)."""
        mp = self.mp
        I = mp.mpc(0, 1)
        with mp.workdps(30):
            for parameters, _ in POINTS:
                M, a, b, mu = (mp.mpf(v) for v in parameters)
                sigma, d, k = self.ns.constants(M, a, b, mu)
                Q = -M * (M ** 4 + 2 * M * M * (a * a + b * b) - (3 * a + b) * (a - b) ** 3 - 4 * mu * mu) / (4 * (M * M - (a - b) ** 2))

                def xi_over_w(w):
                    """xi z as a function of w = 1/z, from the axis data, which the test above holds to Ernst's E."""
                    e = (((1 - (M + I * a) * w) * (1 + I * b * w) + (d - sigma - a * b) * w * w)
                         / ((1 + (M - I * a) * w) * (1 + I * b * w) + (d - sigma - a * b) * w * w))
                    return (1 - e) / ((1 + e) * w)
                series = mp.taylor(lambda w: M * (1 + I * b * w) / ((1 - I * a * w) * (1 + I * b * w) + (d - sigma - a * b) * w * w), 0, 2)
                w = mp.mpf("0.013")
                self.assertLess(abs(xi_over_w(w) - (series[0] + series[1] * w + series[2] * w * w)), mp.mpf("1e-4"))
                self.assertLess(abs(series[0] - M), mp.mpf("1e-25"))
                self.assertLess(abs(series[1] - I * M * a), mp.mpf("1e-25"))
                self.assertLess(abs(series[2] - Q), mp.mpf("1e-20"))

    def test_with_no_spin_dipole_or_b_it_is_zipoy_and_voorhees_at_delta_2(self):
        """k = M/2, f = ((x - 1)/(x + 1))^2, omega = 0 and h = ((x^2 - 1)/(x^2 - y^2))^4."""
        mp = self.mp
        with mp.workdps(30):
            M = mp.mpf(3)
            self.assertAlmostEqual(float(self.ns.constants(M, 0, 0, 0)[2]), 1.5)
            for x, y in ((mp.mpf("1.7"), mp.mpf("0.2")), (mp.mpf("4.1"), mp.mpf("-0.9"))):
                f, omega, h = self.ns.potentials(x, y, M, mp.mpf(0), mp.mpf(0), mp.mpf(0))
                self.assertLess(abs(f - ((x - 1) / (x + 1)) ** 2), mp.mpf("1e-25"))
                self.assertLess(abs(omega), mp.mpf("1e-25"))
                self.assertLess(abs(h - ((x * x - 1) / (x * x - y * y)) ** 4), mp.mpf("1e-25"))

    def test_with_no_spin_and_no_b_it_is_bonnors_published_dipole(self):
        """At a = b = 0, M = 2m and mu = 2mb_B in Bonnor's letters, with r = m + kx and y = cos(theta):
        g_tt = -P^2/Y^2, g_rr = P^2Y^2/(Q^3Z) and g_phiphi = Y^2Z sin^2(theta)/P^2 of the
        bonnor_magnetic_dipole page, against this field's f, k^2 h (x^2 - y^2)/(f (x^2 - 1))/k^2 and
        k^2 (x^2 - 1)(1 - y^2)/f."""
        mp = self.mp
        line = next(c for c in load("metrics", "bonnor_magnetic_dipole")["coordinates"] if c["id"] == "spheroidal")
        self.assertIn("\\dfrac{P^2}{Y^2}", line["line_element"])
        with mp.workdps(30):
            m, bB = mp.mpf("0.8"), mp.mpf("1.3")
            M, mu = 2 * m, 2 * m * bB
            k = self.ns.constants(M, mp.mpf(0), mp.mpf(0), mu)[2]
            self.assertLess(abs(k - mp.sqrt(m * m + bB * bB)), mp.mpf("1e-25"))
            for x, y in ((mp.mpf("1.9"), mp.mpf("0.3")), (mp.mpf("3.2"), mp.mpf("-0.7"))):
                r, s2 = m + k * x, 1 - y * y
                P = r * r - 2 * m * r - bB * bB * y * y
                Q = (r - m) ** 2 - (m * m + bB * bB) * y * y
                Yb = r * r - bB * bB * y * y
                Z = r * r - 2 * m * r - bB * bB
                f, omega, h = self.ns.potentials(x, y, M, mp.mpf(0), mp.mpf(0), mu)
                self.assertLess(abs(f - P * P / (Yb * Yb)), mp.mpf("1e-25"))
                self.assertLess(abs(omega), mp.mpf("1e-25"))
                self.assertLess(abs(h * (x * x - y * y) / (f * (x * x - 1)) - P * P * Yb * Yb / (Q ** 3 * Z)), mp.mpf("1e-25"))
                self.assertLess(abs(k * k * (x * x - 1) * s2 / f - Yb * Yb * Z * s2 / (P * P)), mp.mpf("1e-25"))


if __name__ == "__main__":
    unittest.main()
