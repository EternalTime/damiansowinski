"""The noncommutative geometry inspired black holes:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the metric of Nicolini, Smailagic and Spallucci and its charged and
five-dimensional members. The extremal mass and the radius of its horizon the parameters print, the de Sitter core,
the greatest temperature and its zero at the extremal hole, the energy condition the fluid breaks inside r = 2
sqrt(theta), the electric force the charged hole's fluid needs, and the least mass in five dimensions are computed
here apart from the charts; each published chart passes its own checks again and refuses another metric; and the
drawings are held to the members they draw. The tests that read the mathematics need sympy, mpmath and scipy and are
skipped where they are absent.
"""
import importlib.util
import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None and importlib.util.find_spec("mpmath") is not None
HAS_SCIPY = importlib.util.find_spec("scipy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "noncommutative_black_hole.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs mpmath")
class Hole(unittest.TestCase):
    """The numbers the parameters and conventions print, from f = 1 - 2m/r alone, in units of sqrt(theta)."""

    @classmethod
    def setUpClass(cls):
        import mpmath
        cls.mp = mpmath
        mpmath.mp.dps = 30

    def f(self, x, mu):
        mp = self.mp
        return 1 - 2 * mu * (mp.erf(x / 2) - x / mp.sqrt(mp.pi) * mp.exp(-x * x / 4)) / x

    def slope(self, x, mu):
        """df/dr at a horizon, where 2m = r: 1/r - 8 pi r rho."""
        mp = self.mp
        return 1 / x - 8 * mp.pi * x * mu * mp.exp(-x * x / 4) / (4 * mp.pi) ** 1.5

    def test_the_extremal_hole_is_the_one_the_parameters_print(self):
        """M_0 = 1.904 and r_0 = 3.022 sqrt(theta), the 1.9 and 3.0 of Nicolini, Smailagic and Spallucci; no horizon
        at M = 1.8 sqrt(theta), two at 3 sqrt(theta)."""
        mp = self.mp
        mass_at = lambda x: x / (2 * (mp.erf(x / 2) - x / mp.sqrt(mp.pi) * mp.exp(-x * x / 4)))  # noqa: E731
        r0 = mp.findroot(lambda x: mp.diff(mass_at, x), 3)
        self.assertAlmostEqual(float(mass_at(r0)), 1.904119075627, places=10)
        self.assertAlmostEqual(float(r0), 3.022437112655, places=10)
        text = chart("static")["parameters"][0]["description"]
        self.assertIn("M_0 \\approx 1.904\\sqrt\\theta", text)
        self.assertIn("r_0 \\approx 3.022\\sqrt\\theta", text)
        self.assertGreater(min(self.f(mp.mpf(k) / 50, mp.mpf("1.8")) for k in range(10, 500)), 0)
        roots = [mp.findroot(lambda x: self.f(x, 3), g) for g in (1.6, 6.0)]
        self.assertAlmostEqual(float(roots[0]), 1.6026, places=4)
        self.assertAlmostEqual(float(roots[1]), 5.9973, places=4)

    def test_the_core_is_de_sitters_with_the_printed_lambda(self):
        mp = self.mp
        for mu in (1, 3, 10):
            x = mp.mpf("1e-4")
            self.assertAlmostEqual(float((1 - self.f(x, mu)) / x ** 2), float(mu / mp.sqrt(mp.pi) / 3), places=8)

    def test_the_temperature_is_greatest_near_0_015_and_zero_at_the_extremal_hole(self):
        """T = f'(r_+)/(4 pi): Nicolini, Smailagic and Spallucci print a greatest T of about 0.015/sqrt(theta) at a
        mass of about 2.4 sqrt(theta), and T = 0 at r_0."""
        mp = self.mp
        radii = [mp.mpf(k) / 100 for k in range(305, 1200)]
        temps = [self.slope(x, x / (2 * (mp.erf(x / 2) - x / mp.sqrt(mp.pi) * mp.exp(-x * x / 4)))) / (4 * mp.pi)
                 for x in radii]
        top = temps.index(max(temps))
        self.assertAlmostEqual(float(temps[top]), 0.015, delta=0.0005)
        x = radii[top]
        self.assertAlmostEqual(float(x / (2 * (mp.erf(x / 2) - x / mp.sqrt(mp.pi) * mp.exp(-x * x / 4)))), 2.4,
                               delta=0.05)
        self.assertAlmostEqual(float(self.slope(mp.mpf("3.022437112655"), mp.mpf("1.904119075627"))), 0, places=10)

    def test_the_fluid_breaks_the_strong_energy_condition_inside_2_sqrt_theta(self):
        """rho + p_r + 2 p_perp = -2 rho (1 - r^2/(4 theta)), negative inside r = 2 sqrt(theta) and positive outside."""
        for x, sign in ((0.5, -1), (1.9, -1), (2.1, 1), (5.0, 1)):
            self.assertEqual(math.copysign(1, -2 * (1 - x * x / 4)), sign)

    def test_the_charged_hole_needs_the_electric_force_in_its_fluid(self):
        """Ansoldi, Nicolini, Smailagic and Spallucci's (13) solves G^theta_theta = 8 pi p_perp + E^2 with p_perp =
        -rho (1 - r^2/(4 theta)) - r rho_e E/2, and fails without the last term."""
        mp = self.mp
        mu, q = mp.mpf(3), mp.mpf("1.2")
        g32 = lambda x: mp.gammainc(mp.mpf(3) / 2, 0, x)  # noqa: E731
        g12 = lambda x: mp.gammainc(mp.mpf(1) / 2, 0, x)  # noqa: E731

        def f(r):
            F = g12(r * r / 4) ** 2 - r / mp.sqrt(2) * g12(r * r / 2)
            return 1 - 4 * mu / (mp.sqrt(mp.pi) * r) * g32(r * r / 4) + q * q / (mp.pi * r * r) * (F + mp.sqrt(2) * r * g32(r * r / 4))
        gauss = lambda r: mp.exp(-r * r / 4) / (4 * mp.pi) ** 1.5  # noqa: E731
        for r in (mp.mpf("0.7"), mp.mpf("1.9"), mp.mpf("4.1")):
            E = 2 * q / (mp.sqrt(mp.pi) * r * r) * g32(r * r / 4)
            rho, rho_e = (mu - q * q / mp.sqrt(8 * mp.pi)) * gauss(r), q * gauss(r)
            G = -mp.diff(lambda s: s * (1 - f(s)) / 2, r, 2) / r
            perp = -rho * (1 - r * r / 4) - r * rho_e * E / 2
            self.assertLess(abs(G - 8 * mp.pi * perp - E * E), 1e-20)
            self.assertGreater(abs(G - 8 * mp.pi * (perp + r * rho_e * E / 2) - E * E), 1e-4)

    def test_the_least_mass_in_five_dimensions_is_rizzos(self):
        """8m/(3 pi r^2) = 1 has a root only above M = 15.79 theta, the m >~ 400 of Rizzo at y = n = 1 once divided by
        8 pi, as the convention prints it."""
        mp = self.mp
        q0 = mp.findroot(lambda q: mp.exp(q) - 1 - q - q * q, 2)
        least = 3 * mp.pi * 4 * q0 / (8 * (1 - (1 + q0) * mp.exp(-q0)))
        self.assertAlmostEqual(float(least), 15.79083316, places=6)
        self.assertAlmostEqual(float(8 * mp.pi * least), 400, delta=5)
        self.assertIn("M_0 \\approx 15.79\\,\\theta", chart("hyperspherical_five")["convention"])


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart again, as print_charts.py builds it."""

    def build(self, system, line=None):
        import chart_printer as cp
        import noncommutative_black_hole as charts
        import verify_metrics as vm
        spec = charts.chart_spec(system)
        key = (spec["metric_id"], system)
        made = cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], line or spec["chart_line_element"],
                        spec["printer"], spec.get("pretty"), spec.get("time"), spec.get("bracketed"),
                        spec.get("reduce"), vm.ORDERS.get(key), vm.HELD.get(key, ()), key in vm.IMPULSES)
        return spec, made

    def test_each_published_chart_passes_its_own_checks_again(self):
        import noncommutative_black_hole as charts
        for system in charts.CHARTS:
            with self.subTest(system):
                spec, made = self.build(system)
                self.assertEqual(spec["system"]["line_element"], chart(system)["line_element"])
                spec["check"](made)

    def test_the_checks_refuse_another_metric(self):
        """A chart with m/r for 2m/r, or 4m/(3 pi r^2) for 8m/(3 pi r^2), fails its check."""
        for system, old, new in (("static", "\\dfrac{2m}{r}", "\\dfrac{m}{r}"),
                                 ("charged", "\\dfrac{2m}{r}", "\\dfrac{m}{r}"),
                                 ("hyperspherical_five", "\\dfrac{8m}{3\\pi r^2}", "\\dfrac{4m}{3\\pi r^2}")):
            spec, _ = self.build(system)
            line = spec["chart_line_element"].replace(old, new)
            self.assertNotEqual(line, spec["chart_line_element"])
            with self.subTest(system), self.assertRaises((AssertionError, ValueError, ZeroDivisionError)):
                spec["check"](self.build(system, line)[1])


@unittest.skipUnless(HAS_SCIPY, "needs scipy")
class Drawings(unittest.TestCase):
    """The drawings' own formulas, and the members the published drawings declare."""

    @classmethod
    def setUpClass(cls):
        import noncommutative_black_hole_drawings as drawings
        cls.d = drawings

    def drawn(self, kind):
        return json.loads((DATA / kind / "noncommutative_black_hole.json").read_text(encoding="utf-8"))

    def test_the_tortoise_coordinate_is_the_integral_of_one_over_f(self):
        from scipy.integrate import quad
        for r in (0.3, 1.2, 2.5, 4.0, 7.0, 13.0, 20.0):
            h = 1e-6
            slope = (self.d.rstar(r + h) - self.d.rstar(r - h)) / (2 * h)
            self.assertAlmostEqual(float(slope * self.d.lapse(r)), 1, places=7)
        self.assertEqual(float(self.d.rstar(0.0)), 0.0)
        for a, b in ((0.0, 1.5), (2.0, 5.5), (6.5, 30.0)):
            want = quad(lambda s: 1 / float(self.d.lapse(s)), a, b, epsabs=1e-12)[0]
            self.assertAlmostEqual(float(self.d.rstar(b) - self.d.rstar(a)), want, places=9)

    def test_the_residues_are_one_over_twice_the_surface_gravities(self):
        self.assertAlmostEqual(self.d.RESIDUES[0], 1 / (2 * self.d.KAPPA[0]), places=12)
        self.assertAlmostEqual(self.d.RESIDUES[1], -1 / (2 * self.d.KAPPA[1]), places=12)
        self.assertAlmostEqual(self.d.ELL, math.pi ** 0.25, places=14)

    def test_every_drawing_is_of_this_family(self):
        self.assertEqual(set(self.drawn("diagrams")["systems"]), {c["id"] for c in METRIC["coordinates"]})
        self.assertEqual({v["id"] for v in self.drawn("embedding")["views"]}, {"outside", "inside"})
        self.assertEqual({v["id"] for v in self.drawn("conformal")["views"]}, {"static", "ingoing", "outgoing"})
        self.assertEqual({v["id"] for v in self.drawn("curvature")["views"]}, {"hole"})


if __name__ == "__main__":
    unittest.main()
