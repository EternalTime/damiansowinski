"""The generalised Weyl solutions:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_generalized_weyl.py

What the published files state, held to the articles. The Weyl chart's published line element, with
Elvang and Horowitz's functions put in for U_1, U_2 and nu, is held at points to their (3.4)-(3.7) typed in
their own letters a, b, c; the ring charts are held to Emparan and Reall's (4.51) and (4.66). The page's
statements are held to the geometry: the potentials are harmonic and add up to ln r, nu solves the
quadrature, psi closes with the period 2 pi on its rods and phi with the period L on the bubble, the
inverse temperatures are Elvang, Harmark and Obers's (5.23), each horizon's area is its inverse temperature
times L h, so T S = L h/(4G), the holes are L/4 apart along the bubble, and the ring charts close every
circle with the period 2 pi, have the temperature A/(4 pi sqrt(mu)) and the circumference L at infinity.
The tests that read the mathematics need sympy and are skipped where it is absent.
"""
import importlib.util
import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "generalized_weyl.json").read_text(encoding="utf-8"))
DIGITS = 60


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Geometry(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        import generalized_weyl as gw
        cls.sp, cls.vm, cls.gw = sp, vm, gw
        # Elvang and Horowitz's a = 3, b = 1, c = 2, the ends (a_1, a_2, a_3, a_4) = (-c, -b, b, a).
        cls.a, cls.b, cls.c = sp.Integer(3), sp.Integer(1), sp.Integer(2)
        cls.ends = (-cls.c, -cls.b, cls.b, cls.a)

    def published(self, system):
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        line = c["line_element"].replace("c^2", "").replace("c\\,", "")
        g = self.sp.Matrix(self.vm.metric_from_line_element(reader, line, c["coords"]))
        return g, [reader.symbol[x] for x in c["coords"]], reader.parameters

    def weyl(self):
        """The Weyl chart's metric with Elvang and Horowitz's functions put in, as sympy in (r, z)."""
        sp = self.sp
        g, s, P = self.published("weyl")
        r, z = s[1], s[2]
        e2U1, e2U2, _, e2nu = self.gw.two_holes(r, z, self.ends)
        closed = {P["U_1"]: sp.log(e2U1) / 2, P["U_2"]: sp.log(e2U2) / 2, P["nu"]: sp.log(e2nu) / 2}
        return g.subs(closed).doit(), r, z, closed, P

    def number(self, value, at):
        return self.sp.N(self.sp.sympify(value).subs(at), DIGITS)

    def test_the_weyl_chart_is_elvang_and_horowitz(self):
        """(3.4)-(3.7) in their letters, zeta_1 = z - a, zeta_2 = z - b, zeta_3 = z + b, zeta_4 = z + c."""
        sp = self.sp
        g, r, z, _, _ = self.weyl()
        a, b, c = self.a, self.b, self.c
        zeta = [z - a, z - b, z + b, z + c]
        R = [sp.sqrt(r ** 2 + q ** 2) for q in zeta]

        def Y(i, j):
            return R[i - 1] * R[j - 1] + zeta[i - 1] * zeta[j - 1] + r ** 2
        m = [R[i] - zeta[i] for i in range(4)]
        theirs = {(0, 0): -m[1] * m[3] / (m[0] * m[2]), (3, 3): m[2] / m[1], (4, 4): m[0] * (R[3] + zeta[3]),
                  (1, 1): Y(1, 4) * Y(2, 3) / (4 * R[0] * R[1] * R[2] * R[3]) * sp.sqrt(Y(1, 2) * Y(3, 4) / (Y(1, 3) * Y(2, 4)))
                  * m[0] / m[3]}
        theirs[(2, 2)] = theirs[(1, 1)]
        for point in ((sp.Rational(7, 10), sp.Rational(3, 10)), (sp.Rational(19, 10), sp.Rational(-13, 5)),
                      (sp.Rational(2, 5), sp.Rational(41, 10))):
            at = {r: point[0], z: point[1]}
            for (i, j), value in theirs.items():
                self.assertLess(abs(self.number(g[i, j] - value, at)), 1e-40, f"slot {i}{j} at {point}")

    def test_the_potentials_are_harmonic_and_add_to_ln_r(self):
        sp = self.sp
        _, r, z, closed, P = self.weyl()
        U1, U2, nu = closed[P["U_1"]], closed[P["U_2"]], closed[P["nu"]]
        U3 = sp.log(self.gw.two_holes(r, z, self.ends)[2]) / 2
        for point in ((sp.Rational(7, 10), sp.Rational(3, 10)), (sp.Rational(3, 2), sp.Rational(-5, 2))):
            at = {r: point[0], z: point[1]}
            for U in (U1, U2, U3):
                lap = sp.diff(U, r, 2) + sp.diff(U, r) / r + sp.diff(U, z, 2)
                self.assertLess(abs(self.number(lap, at)), 1e-40)
            self.assertLess(abs(self.number(U1 + U2 + U3 - sp.log(r), at)), 1e-40)
            a, b, p, q = (sp.diff(U1, r), sp.diff(U2, r), sp.diff(U1, z), sp.diff(U2, z))
            self.assertLess(abs(self.number(sp.diff(nu, r) - (r * (a ** 2 + a * b + b ** 2 - p ** 2 - p * q - q ** 2)
                                                                - a - b), at)), 1e-40)
            self.assertLess(abs(self.number(sp.diff(nu, z) - (r * (2 * a * p + 2 * b * q + a * q + b * p) - p - q),
                                            at)), 1e-40)

    def axis_limit(self, g, r, z, z0, k):
        """2 pi lim r e^nu / sqrt(|g_kk|) on the axis at z0, the period with which the circle of the
        k-th coordinate closes there smoothly, or for k = 0 the inverse temperature in units c = 1."""
        sp = self.sp
        at = {r: sp.Rational(1, 10 ** 14), z: z0}
        return 2 * sp.pi * at[r] * sp.sqrt(self.number(g[1, 1], at)) / sp.sqrt(abs(self.number(g[k, k], at)))

    def test_periods_on_the_rods(self):
        sp = self.sp
        g, r, z, _, _ = self.weyl()
        L = self.gw.circumference(self.ends)
        self.assertLess(abs(float(L) - 40 * math.pi / math.sqrt(12)), 1e-12)
        self.assertLess(abs(L - 8 * sp.pi * self.b * (self.a + self.c) / sp.sqrt((self.a + self.b) * (self.b + self.c))),
                        1e-40)
        for z0 in (sp.Integer(4), sp.Integer(9), sp.Integer(-3), sp.Integer(-7)):
            self.assertLess(abs(float(self.axis_limit(g, r, z, z0, 4)) - 2 * math.pi), 1e-9, f"psi at z = {z0}")
        for z0 in (sp.Rational(-3, 5), sp.Integer(0), sp.Rational(3, 10), sp.Rational(9, 10)):
            self.assertLess(abs(float(self.axis_limit(g, r, z, z0, 3)) - float(L)), 1e-9, f"phi at z = {z0}")

    def test_temperature_area_and_separation(self):
        """Each horizon's inverse temperature is Elvang, Harmark and Obers's (5.23), constant along its rod,
        and its area is beta L h, which is T S = L h/(4G); along the bubble the holes are L/4 apart."""
        sp = self.sp
        g, r, z, _, _ = self.weyl()
        a, b, c = self.a, self.b, self.c
        L = float(self.gw.circumference(self.ends))
        holes = ((b, a, 4 * sp.pi * (a + c) * sp.sqrt((a - b) / (a + b))),
                 (-c, -b, 4 * sp.pi * (a + c) * sp.sqrt((c - b) / (c + b))))
        small = sp.Rational(1, 10 ** 14)
        for lo, hi, beta in holes:
            for z0 in (lo + (hi - lo) / 4, (lo + hi) / 2, hi - (hi - lo) / 5):
                self.assertLess(abs(float(self.axis_limit(g, r, z, z0, 0)) - float(beta)), 1e-9, f"beta at z = {z0}")
            density = sp.sqrt(g[1, 1] * g[3, 3] * g[4, 4]).subs(r, small)
            f = sp.lambdify(z, density, "mpmath")
            import mpmath as mp
            mp.mp.dps = 40
            area = L * 2 * math.pi * float(mp.quad(f, [float(lo), float(hi)]))
            self.assertLess(abs(area / (float(beta) * L * float(hi - lo)) - 1), 1e-8, f"area of the rod {lo}..{hi}")
            theirs = 32 * math.pi ** 2 * float(b) * float(a + c) ** 2 * float(hi - lo) ** 1.5 / (
                float(hi + b if hi > 0 else -lo + b) * float(b + (c if hi > 0 else a)) ** 0.5)
            self.assertLess(abs(area / theirs - 1), 1e-8, f"Elvang and Horowitz's (3.12) for the rod {lo}..{hi}")
        import mpmath as mp
        # The ends of the bubble are integrable singularities of e^nu, so the axis is taken at r = 10^-30.
        mp.mp.dps = 80
        stretch = sp.lambdify(z, sp.sqrt(g[1, 1]).subs(r, sp.Rational(1, 10 ** 30)), "mpmath")
        self.assertLess(abs(float(mp.quad(stretch, [-1, 0, 1])) / L - 0.25), 1e-10)

    def ring(self, system):
        g, s, P = self.published(system)
        at = {P["A"]: self.sp.Rational(3, 2), P["mu"]: self.sp.Rational(2, 5)}
        return g.subs(at), s, at, P

    def closing(self, g, s, k, which, value, other):
        """d(circumference/2 pi)/d(proper distance) at a short distance from the axis where the k-th
        coordinate's circle closes: one where the circle closes smoothly with the period 2 pi."""
        import mpmath as mp
        sp = self.sp
        mp.mp.dps = 40
        i = 1 if which == "x" else 2
        q = s[i]
        at = {s[3 - i]: other}
        # Inside the chart: x runs over [-1, 1] and y over (-infinity, -1].
        side = -1 if (which == "y" or value > 0) else 1
        # Written in the distance u from the axis, so that the vanishing factor is u itself and no node
        # of the quadrature rounds onto the axis.
        u = sp.Symbol("u", positive=True)
        shifted = {q: value + side * u}
        stretch = sp.lambdify(u, sp.sqrt(g[i, i].subs(at).subs(shifted)), "mpmath")
        radius = sp.lambdify(u, sp.sqrt(g[k, k].subs(at).subs(shifted)), "mpmath")
        eps = mp.mpf("1e-12")
        distance = mp.quad(stretch, [0, eps])
        return float(radius(eps) / distance)

    def test_ring_charts_close_their_circles(self):
        sp = self.sp
        for system, closes in (("throat", ((3, "x", 1), (4, "x", -1), (4, "y", -1))),
                               ("six", ((3, "x", 1), (5, "x", -1), (4, "y", -1)))):
            g, s, _, _ = self.ring(system)
            for k, which, value in closes:
                other = sp.Rational(-17, 10) if which == "x" else sp.Rational(3, 10)
                self.assertLess(abs(self.closing(g, s, k, which, sp.Integer(value), other) - 1), 1e-6,
                                f"{system}: the circle of {s[k]} at {which} = {value}")

    def test_ring_charts_temperature_and_circumference(self):
        """kappa = lim sqrt(g^yy) d sqrt(-g_tt)/dy at y -> -infinity is A/(2 sqrt(mu)), so T = A/(4 pi sqrt(mu)),
        Emparan and Reall's (4.53) and (4.67); far away the circle of phi, or of chi, has circumference L."""
        sp = self.sp
        for system, k in (("throat", 3), ("six", 3)):
            g, s, at, P = self.ring(system)
            x, y = s[1], s[2]
            kappa = sp.sqrt(1 / g[2, 2]) * sp.diff(sp.sqrt(-g[0, 0]), y)
            for x0 in (sp.Rational(-1, 2), sp.Rational(7, 10)):
                got = float(kappa.subs({x: x0, y: -10 ** 12}).evalf(40))
                self.assertLess(abs(got - 1.5 / (2 * math.sqrt(0.4))), 1e-9, f"{system} at x = {x0}")
            far = float(sp.sqrt(g[k, k]).subs({x: sp.Rational(-1, 1) + sp.Rational(1, 10 ** 9),
                                               y: -1 - sp.Rational(1, 10 ** 9)}).evalf(30)) * 2 * math.pi
            self.assertLess(abs(far - 2 * math.pi * math.sqrt(2 * 0.6) / 1.5), 1e-6, f"{system}: L")

    def test_ring_charts_are_emparan_and_reall(self):
        """(4.51) and (4.66) typed from the paper, F(xi) = 1 - mu xi."""
        sp = self.sp
        for system in ("throat", "six"):
            g, s, P = self.published(system)
            x, y = s[1], s[2]
            A, mu = P["A"], P["mu"]

            def F(q):
                return 1 - mu * q
            theirs = {(0, 0): -F(x) / F(y), (3, 3): 2 * (1 - mu) / A ** 2 * (1 - x) * F(y) / ((1 - y) * F(x))}
            if system == "throat":
                theirs[(4, 4)] = 2 * (1 + x) * (1 - y) ** 2 * (-1 - y) * F(x) * F(y) / ((1 + mu) * A ** 2 * (x - y) ** 4)
                theirs[(2, 2)] = (1 - y) * F(x) / (A ** 2 * (x - y) ** 3 * (-1 - y))
                theirs[(1, 1)] = (1 - y) ** 2 * F(y) / (A ** 2 * (x - y) ** 3 * (1 - x ** 2))
            else:
                theirs[(2, 2)] = F(x) / (A ** 2 * (x - y) ** 2 * (-1 - y))
                theirs[(4, 4)] = 2 * F(x) * (y ** 2 - 1) / (A ** 2 * (x - y) ** 2)
                theirs[(1, 1)] = (1 - y) * F(y) / (A ** 2 * (x - y) ** 2 * (1 - x ** 2))
                theirs[(5, 5)] = 2 * (1 - y) * F(y) * (1 + x) / (A ** 2 * (x - y) ** 2)
            for x0, y0 in ((sp.Rational(3, 10), sp.Rational(-17, 10)), (sp.Rational(-4, 5), sp.Rational(-26, 5))):
                at = {x: x0, y: y0, A: sp.Rational(3, 2), mu: sp.Rational(2, 5)}
                for (i, j), value in theirs.items():
                    self.assertEqual(sp.nsimplify(sp.sympify(g[i, j] - value).subs(at)), 0, f"{system} {i}{j}")
                n = len(s)
                off = [(i, j) for i in range(n) for j in range(n) if i != j and g[i, j] != 0]
                self.assertEqual(off, [], f"{system} is diagonal")


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Drawings(unittest.TestCase):
    """The drawings are of the members their notes name."""

    def test_the_tortoise_coordinates(self):
        import generalized_weyl_drawings as gd
        for z in (-0.8, -0.2, 0.3, 0.9):
            slope = (float(gd.zstar(z + 1e-6)) - float(gd.zstar(z - 1e-6))) / 2e-6
            want = 5 * math.sqrt((z + 2) * (3 - z) / 3) / (1 - z * z)
            self.assertAlmostEqual(slope / want, 1.0, places=6)
        self.assertEqual(float(gd.ystar(-1.0)), 0.0)
        for y in (-1.5, -4.0, -30.0):
            slope = (float(gd.ystar(y + 1e-6)) - float(gd.ystar(y - 1e-6))) / 2e-6
            want = math.sqrt((2 - y) / 2) / ((1 - y) * math.sqrt(-1 - y))
            self.assertAlmostEqual(slope / want, 1.0, places=6)
        self.assertAlmostEqual(gd.LENGTH, 20 * math.pi / math.sqrt(3) / 4, places=12)

    def test_every_kind_is_drawn(self):
        for kind in ("diagrams", "conformal", "embedding", "curvature"):
            self.assertTrue((DATA / kind / "generalized_weyl.json").exists(), kind)


if __name__ == "__main__":
    unittest.main()
