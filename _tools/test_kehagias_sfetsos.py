"""The Kehagias-Sfetsos black hole:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the metric function f = 1 + omega r^2 - sqrt(omega^2 r^4 + 4 omega M r) of
Kehagias and Sfetsos and to Park's family. The horizons and the extremal hole the convention prints, the expansion far
away, the limit omega -> infinity, the temperature of Myung and the entropy of Castillo and Larranaga, the sphere on
which a particle can rest and the least omega M^2 with a circular photon orbit, and the Kretschmann scalar's leading term
at the centre are computed here apart from the charts; each published chart passes its own checks again and refuses
another metric; and the drawings are held to the hole they draw. The tests that read the mathematics need sympy, mpmath
and scipy and are skipped where they are absent.
"""
import importlib.util
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None and importlib.util.find_spec("mpmath") is not None
HAS_SCIPY = importlib.util.find_spec("scipy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "kehagias_sfetsos.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs mpmath")
class Hole(unittest.TestCase):
    """The numbers the conventions, the description and the History state, from f alone, in units of M."""

    @classmethod
    def setUpClass(cls):
        import mpmath
        cls.mp = mpmath
        mpmath.mp.dps = 40

    def f(self, r, w, M=1):
        return 1 + w * r * r - self.mp.sqrt(w * w * r ** 4 + 4 * w * M * r)

    def test_the_horizons_are_the_ones_the_convention_prints_and_meet_at_omega_m2_one_half(self):
        mp = self.mp
        for w in (mp.mpf("0.6"), mp.mpf(1), mp.mpf(7)):
            root = mp.sqrt(1 - 1 / (2 * w))
            for r in (1 + root, 1 - root):
                self.assertLess(abs(self.f(r, w)), mp.mpf("1e-35"))
        half = mp.mpf("0.5")
        self.assertLess(abs(self.f(1, half)), mp.mpf("1e-35"))
        self.assertLess(abs(mp.diff(lambda r: self.f(r, half), 1)), mp.mpf("1e-30"))
        self.assertGreater(min(self.f(mp.mpf(k) / 100, mp.mpf("0.49")) for k in range(1, 1000)), 0)
        self.assertIn("r_\\pm = M\\left(1 \\pm \\sqrt{1 - 1/(2\\omega M^2)}\\right)", chart("static")["convention"])
        self.assertIn("naked for $\\omega M^2 < 1/2$", chart("static")["convention"])

    def test_far_away_and_as_omega_grows_the_hole_is_schwarzschilds(self):
        mp = self.mp
        w, r = mp.mpf("0.7"), mp.mpf(10) ** 4
        rest = self.f(r, w) - (1 - 2 / r + 2 / (w * r ** 4))
        self.assertAlmostEqual(float(rest * w ** 2 * r ** 7), -4, places=5)
        for x in (2, 5, 30):
            self.assertLess(abs(self.f(mp.mpf(x), mp.mpf(10) ** 15) - (1 - mp.mpf(2) / x)), mp.mpf("1e-12"))
        related = next(e for e in METRIC["related"] if e["id"] == "schwarzschild")
        self.assertEqual(related["kind"], "limit")
        self.assertIn("\\omega \\to \\infty", related["text"])

    def test_the_temperature_vanishes_where_the_horizons_meet_and_the_entropy_integrates_the_first_law(self):
        """Myung's T = f'(r_+)/(4 pi) = (2 omega r_+^2 - 1)/(8 pi r_+ (1 + omega r_+^2)) is zero at r_+ = 1/sqrt(2 omega),
        and Castillo and Larranaga's S = pi r_+^2 + (2 pi/omega) ln r_+ has dS/dr_+ = (dM/dr_+)/T, with
        M = (2 omega r_+^2 + 1)/(4 omega r_+) from f(r_+) = 0."""
        mp = self.mp
        w = mp.mpf("0.8")
        T = lambda x: mp.diff(lambda r: self.f(r, w, (2 * w * x * x + 1) / (4 * w * x)), x) / (4 * mp.pi)  # noqa: E731
        self.assertLess(abs(T(1 / mp.sqrt(2 * w))), mp.mpf("1e-30"))
        for x in (mp.mpf("1.2"), mp.mpf(3)):
            closed = (2 * w * x * x - 1) / (8 * mp.pi * x * (1 + w * x * x))
            self.assertLess(abs(T(x) - closed), mp.mpf("1e-30"))
            mass = lambda y: (2 * w * y * y + 1) / (4 * w * y)  # noqa: E731
            entropy = lambda y: mp.pi * y * y + 2 * mp.pi / w * mp.log(y)  # noqa: E731
            self.assertLess(abs(mp.diff(entropy, x) - mp.diff(mass, x) / closed), mp.mpf("1e-28"))

    def test_the_resting_sphere_and_the_first_photon_orbit_are_vieiras(self):
        """f' = 0 at r = (M/(2 omega))^(1/3), where a particle can remain at rest, and circular photon orbits, the
        stationary points of f/r^2, first appear at omega M^2 = 2/(3 sqrt 3), at r = sqrt 3 M."""
        mp = self.mp
        for w in (mp.mpf("0.1"), mp.mpf("0.3")):
            self.assertLess(abs(mp.diff(lambda r: self.f(r, w), (1 / (2 * w)) ** (mp.mpf(1) / 3))), mp.mpf("1e-30"))
        edge = 2 / (3 * mp.sqrt(3))
        potential = lambda r, w: mp.diff(lambda s: self.f(s, w) / (s * s), r)  # noqa: E731
        self.assertLess(abs(potential(mp.sqrt(3), edge)), mp.mpf("1e-28"))
        grid = [mp.mpf(k) / 20 for k in (21, 30, 35, 40, 60)]
        self.assertTrue(all(potential(r, edge * mp.mpf("0.98")) < 0 for r in grid))
        self.assertTrue(any(potential(r, edge * mp.mpf("1.02")) > 0 for r in grid))

    def test_the_kretschmann_scalar_at_the_centre_is_parks(self):
        """The published K times r^3/(omega M) tends to 81/4, Park's (15)."""
        import verify_metrics as vm
        published = chart("static")
        reader = vm.Reader(published["coords"], [p["symbol"] for p in published["parameters"]], ())
        K = reader(published["kretschmann"].partition("=")[2])
        r, w, M = reader.symbol["r"], reader.parameters["omega"], reader.parameters["M"]
        for x in ("1e-12", "1e-16"):
            value = K.subs({w: "0.7", M: "1.3"}).subs(r, x).evalf(40)
            self.assertAlmostEqual(float(value * float(x) ** 3 / (0.7 * 1.3)), 81 / 4, places=3)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart again, as print_charts.py builds it."""

    def build(self, system, line=None):
        import chart_printer as cp
        import kehagias_sfetsos as charts
        import verify_metrics as vm
        spec = charts.chart_spec(system)
        key = (spec["metric_id"], system)
        made = cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], line or spec["chart_line_element"],
                        spec["printer"], spec.get("pretty"), spec.get("time"), spec.get("bracketed"),
                        spec.get("reduce"), vm.ORDERS.get(key), vm.HELD.get(key, ()), key in vm.IMPULSES)
        return spec, made

    def test_each_published_chart_passes_its_own_checks_again(self):
        import kehagias_sfetsos as charts
        for system in charts.CHARTS:
            with self.subTest(system):
                spec, made = self.build(system)
                self.assertEqual(spec["system"]["line_element"], chart(system)["line_element"])
                spec["check"](made)

    def test_the_checks_refuse_another_metric(self):
        """A chart with 2W for W fails its check."""
        for system in ("static", "park"):
            spec, _ = self.build(system)
            line = spec["chart_line_element"].replace("- W", "- 2W")
            self.assertNotEqual(line, spec["chart_line_element"])
            with self.subTest(system), self.assertRaises((AssertionError, ValueError, ZeroDivisionError)):
                spec["check"](self.build(system, line)[1])


@unittest.skipUnless(HAS_SCIPY, "needs scipy")
class Drawings(unittest.TestCase):
    """The drawings' own formulas, and the hole the published drawings declare."""

    @classmethod
    def setUpClass(cls):
        import kehagias_sfetsos_drawings as drawings
        cls.d = drawings

    def drawn(self, kind):
        return json.loads((DATA / kind / "kehagias_sfetsos.json").read_text(encoding="utf-8"))

    def test_the_tortoise_coordinate_is_the_integral_of_one_over_f(self):
        from scipy.integrate import quad
        for r in (0.05, 0.3, 0.8, 1.2, 2.0, 7.0, 40.0):
            h = 1e-6
            slope = (self.d.rstar(r + h) - self.d.rstar(r - h)) / (2 * h)
            self.assertAlmostEqual(float(slope * self.d.lapse(r)), 1, places=6)
        self.assertEqual(float(self.d.rstar(0.0)), 0.0)
        for a, b in ((0.0, 0.5), (0.6, 1.4), (1.5, 30.0)):
            want = quad(lambda s: 1 / float(self.d.lapse(s)), a, b, epsabs=1e-12, limit=200)[0]
            self.assertAlmostEqual(float(self.d.rstar(b) - self.d.rstar(a)), want, places=7)

    def test_the_horizons_and_residues_are_the_drawn_holes(self):
        self.assertAlmostEqual(self.d.RP, 1 + 5 ** -0.5, places=14)
        self.assertAlmostEqual(self.d.RM, 1 - 5 ** -0.5, places=14)
        self.assertAlmostEqual(self.d.RESIDUES[0], 1 / (2 * self.d.KAPPA[0]), places=12)
        self.assertAlmostEqual(self.d.RESIDUES[1], -1 / (2 * self.d.KAPPA[1]), places=12)
        for x in (self.d.RP, self.d.RM):
            self.assertAlmostEqual(abs(float(self.d.slope(x))) / 2, 0.625 * abs(x - 1) / (1 + 0.625 * x * x), places=12)
        for x in (self.d.PARK_RP, self.d.PARK_RM):
            self.assertAlmostEqual(float(self.d.park_lapse(x)), 0, places=12)

    def test_every_drawing_is_of_this_hole(self):
        self.assertEqual(set(self.drawn("diagrams")["systems"]), {c["id"] for c in METRIC["coordinates"]})
        self.assertEqual({v["id"] for v in self.drawn("embedding")["views"]}, {"outside", "inside"})
        self.assertEqual({v["id"] for v in self.drawn("conformal")["views"]}, {"tower"})
        self.assertEqual({v["id"] for v in self.drawn("curvature")["views"]}, {"hole"})


if __name__ == "__main__":
    unittest.main()
