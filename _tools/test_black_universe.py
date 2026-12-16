"""The black universe:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to Bronnikov and Fabris's metric. The formulas the History, the conventions,
the parameters and the Related entries print, the condition for a flat end and the mass there, the cosmological
constant at each end, A on the least sphere and the side of it the horizon lies on, the photon sphere, the double
horizon of the symmetric member k = -1 and the limit to Schwarzschild's black hole, are computed here apart from the
charts; each published chart passes its own checks again and refuses another metric; the published Einstein tensor
breaks the null energy condition wherever the metric is static; and the drawings are held to the member they draw.
The tests that read the mathematics need sympy and are skipped where it is absent.
"""
import importlib.util
import json
import math
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None
HAS_SCIPY = importlib.util.find_spec("scipy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "black_universe.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def _mp():
    import mpmath
    mpmath.mp.dps = 60
    return mpmath


def lapse(rho, b, k, rho0):
    """A of Bronnikov and Fabris's (11), r^2 times their B, in sixty digits, since terms of order rho/b^2 cancel far
    away; rho and b are taken as decimals and k and rho_0 as given."""
    mp = _mp()
    rho, b = mp.mpf(str(rho)), mp.mpf(str(b))
    r2 = rho * rho + b * b
    return r2 * (k / b ** 2 + 1 / r2 + (rho0 / b ** 3) * (b * rho / r2 + mp.atan(rho / b)))


def flat(b, m):
    """k and rho_0 of the member flat as rho -> +infinity with the mass m, in sixty digits."""
    mp = _mp()
    return -3 * mp.pi * mp.mpf(str(m)) / (2 * mp.mpf(str(b))), 3 * mp.mpf(str(m))


def potential(rho, b, k, rho0):
    """Bronnikov and Fabris's (12), in sixty digits."""
    mp = _mp()
    rho, b = mp.mpf(str(rho)), mp.mpf(str(b))
    r2 = rho * rho + b * b
    return (-(k / b ** 2) * (1 + 2 * rho * rho / r2)
            - (rho0 / b ** 3) * (3 * b * rho / r2 + (1 + 2 * rho * rho / r2) * mp.atan(rho / b)))


class Page(unittest.TestCase):
    """The formulas the page prints, computed apart from the charts."""

    def test_a_flat_end_needs_2bk_equal_to_minus_pi_rho0_and_has_the_mass_rho0_over_3(self):
        for b, m in ((1.0, 1.0), (2.0, 1.0), (5.0, -0.5)):
            k, rho0 = flat(b, m)
            far = 1e6
            with self.subTest(b=b, m=m):
                self.assertAlmostEqual(float(2 * b * k + _mp().pi * rho0), 0, places=12)
                self.assertAlmostEqual(float((1 - lapse(far, b, k, rho0)) * far / 2), m, places=4)
                self.assertAlmostEqual(float(potential(far, b, k, rho0) * far), 0, places=4)

    def test_the_cosmological_constant_at_the_far_end_is_3_pi_rho0_over_b3(self):
        """For the flat members, Lambda = V(-infinity) = 3 pi rho_0/b^3 = 9 pi m/b^3, and A -> -Lambda rho^2/3: de Sitter's
        for m > 0, anti-de Sitter's for m < 0."""
        for b, m in ((2.0, 1.0), (1.0, -1.0)):
            k, rho0 = flat(b, m)
            lam = 3 * _mp().pi * rho0 / b ** 3
            with self.subTest(b=b, m=m):
                self.assertAlmostEqual(float(potential(-1e7, b, k, rho0) / lam), 1, places=6)
                self.assertAlmostEqual(float(lapse(-1e4, b, k, rho0) / 1e8 / (-lam / 3)), 1, places=3)

    def test_the_symmetric_members_have_lambda_minus_3k_over_b2_at_both_ends(self):
        for b, k in ((1.0, 0.5), (2.0, -0.4)):
            with self.subTest(b=b, k=k):
                for end in (-1e7, 1e7):
                    self.assertAlmostEqual(float(potential(end, b, k, 0.0)), -3 * k / b ** 2, places=9)
                self.assertAlmostEqual(float(lapse(3.0, b, k, 0.0)), 1 + k + k * 9 / b ** 2, places=12)

    def test_the_symmetric_member_k_minus_1_has_a_double_horizon_on_the_least_sphere(self):
        b = 1.5
        self.assertAlmostEqual(float(lapse(0.0, b, -1.0, 0.0)), 0, places=14)
        for rho in (-2.0, -0.1, 0.1, 2.0):
            self.assertLess(lapse(rho, b, -1.0, 0.0), 0)

    def test_the_least_sphere_is_outside_the_horizon_for_3_pi_m_below_2b(self):
        """A(0) = 1 + k = 1 - 3 pi m/(2b): positive, zero or negative as 3 pi m is below, at or above 2b, and the one
        horizon of m > 0 lies at a negative, zero or positive rho with it."""
        m = 1.0
        for b, side in ((6.0, -1), (3 * math.pi / 2, 0), (2.0, 1)):
            k, rho0 = flat(b, m)
            with self.subTest(b=b):
                self.assertAlmostEqual(float(lapse(0.0, b, k, rho0) - 1 + 3 * _mp().pi * m / (2 * b)), 0, places=12)
                grid = [x / 100 for x in range(-3000, 3001)]
                values = [lapse(x, b, k, rho0) for x in grid]
                changes = [x for x, u, w in zip(grid, values, values[1:]) if (u < 0) != (w < 0)]
                if side:
                    self.assertEqual(len(changes), 1)
                    self.assertEqual(math.copysign(1, changes[0]), side)
                else:
                    self.assertAlmostEqual(float(lapse(0.0, b, k, rho0)), 0, places=12)

    def test_the_photon_sphere_is_at_rho_3m_for_every_b(self):
        m = 1.0
        for b in (0.5, 2.0, 7.0):
            k, rho0 = flat(b, m)
            B = lambda x: float(lapse(x, b, k, rho0) / (x * x + b * b))
            h = 1e-5
            with self.subTest(b=b):
                self.assertAlmostEqual((B(3 * m + h) - B(3 * m - h)) / (2 * h), 0, places=8)
                self.assertNotAlmostEqual((B(2 * m + h) - B(2 * m - h)) / (2 * h), 0, places=4)

    def test_the_metric_tends_to_schwarzschilds_as_b_tends_to_zero(self):
        m = 1.0
        for rho in (3.0, 10.0):
            b = 1e-4
            k, rho0 = flat(b, m)
            self.assertAlmostEqual(float(lapse(rho, b, k, rho0)), 1 - 2 * m / rho, places=5)

    def test_the_related_entries_name_this_spacetime_with_the_kinds_that_answer(self):
        answer = {"special_case": "generalisation", "limit": "limit_source", "piece": "composite", "family": "family"}
        for entry in METRIC["related"]:
            other = json.loads((DATA / "metrics" / f"{entry['id']}.json").read_text(encoding="utf-8"))
            back = [e for e in other["related"] if e["id"] == METRIC["id"]]
            with self.subTest(entry["id"]):
                self.assertEqual(len(back), 1)
                self.assertEqual(back[0]["kind"], answer[entry["kind"]])
                for key in re.findall(r"\[([a-z0-9, ]+)\]", back[0]["text"]):
                    for k in key.split(", "):
                        self.assertIn(k, other["references"])

    def test_the_constant_c_of_the_source_is_written_k(self):
        self.assertIn("constant $c$ written $k$, since $c$ is the speed of light", METRIC["convention"])
        for c in METRIC["coordinates"]:
            self.assertEqual(c["coords"], ["t", "\\rho", "\\theta", "\\varphi"])


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart, its own checks, and its published Einstein tensor and scalars at points."""

    def test_each_published_chart_passes_its_own_checks_again(self):
        import black_universe as charts
        import chart_printer as cp
        import verify_metrics as vm
        for system in charts.CHARTS:
            spec = charts.chart_spec(system)
            with self.subTest(system):
                self.assertEqual(spec["system"]["line_element"], chart(system)["line_element"])
                self.assertEqual(spec["system"]["parameters"], [p["symbol"] for p in chart(system)["parameters"]])
                spec["check"](cp.Chart(spec["system"]["coords"], spec["system"]["parameters"],
                                       spec["chart_line_element"], reduce=spec["reduce"],
                                       held=vm.HELD[(charts.METRIC, system)]))

    def test_the_checks_refuse_another_metric(self):
        """A chart whose spheres have the radius rho^2 + 2b^2, or whose A has twice rho_0 b rho, fails its check."""
        import black_universe as charts
        import chart_printer as cp
        import verify_metrics as vm
        for system in charts.CHARTS:
            spec = charts.chart_spec(system)
            line = spec["chart_line_element"].replace("\\left(\\rho^2 + b^2\\right)\\left(d\\theta",
                                                      "\\left(\\rho^2 + 2b^2\\right)\\left(d\\theta", 1)
            self.assertNotEqual(line, spec["chart_line_element"])
            with self.subTest(system, change="sphere"), self.assertRaises((AssertionError, ValueError)):
                spec["check"](cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], line,
                                       reduce=spec["reduce"], held=vm.HELD[(charts.METRIC, system)]))
        parameters = list(charts.PARAMETERS["quasiglobal"])
        parameters[-1] = parameters[-1].replace("\\dfrac{\\rho_0\\,\\rho}{b^2}", "\\dfrac{2\\rho_0\\,\\rho}{b^2}", 1)
        self.assertNotEqual(parameters, charts.PARAMETERS["quasiglobal"])
        spec = charts.chart_spec("quasiglobal")
        with self.subTest("quasiglobal", change="A"), self.assertRaises((AssertionError, ValueError)):
            spec["check"](cp.Chart(spec["system"]["coords"], parameters, spec["chart_line_element"],
                                   reduce=spec["reduce"], held=vm.HELD[(charts.METRIC, "quasiglobal")]))

    def test_the_phantom_field_breaks_the_null_energy_condition_wherever_the_metric_is_static(self):
        """From the published mixed Einstein tensor, G^rho_rho - G^t_t = -2b^2 A/(rho^2 + b^2)^2, which is 8 pi G/c^4
        times rho c^2 + p_r and is negative wherever A > 0."""
        import sympy as sp
        import verify_metrics as vm
        for system in ("quasiglobal", "asymptotically_flat"):
            c = chart(system)
            reader = vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], (), held=("A",))
            mixed = {tuple(e["indices"]): reader(e["value"]) for e in c["einstein_tensor"]["variants"]["ul"]["nonzero"]}
            rho, b, A = reader.symbol["\\rho"], reader.parameters["b"], sp.Symbol("A")
            difference = (mixed[("\\rho", "\\rho")] - mixed[("t", "t")]).subs(reader.parameters["A"], A)
            with self.subTest(system):
                self.assertEqual(sp.simplify(difference + 2 * b ** 2 * A / (rho ** 2 + b ** 2) ** 2), 0)

    def test_the_published_kretschmann_scalar_tends_to_de_sitters_at_the_far_end(self):
        import sympy as sp
        import verify_metrics as vm
        c = chart("asymptotically_flat")
        reader = vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], (), held=("A",))
        K = reader(c["kretschmann"].split("=", 1)[1]).subs(reader.held).doit()
        P = reader.parameters
        at = {P["b"]: 2, P["m"]: 1, reader.symbol["\\rho"]: -sp.Integer(10) ** 6}
        lam = 9 * sp.pi / 8
        self.assertAlmostEqual(float(sp.N(K.subs(at) / (8 * lam ** 2 / 3), 40)), 1, places=5)


@unittest.skipUnless(HAS_SCIPY, "needs scipy")
class Drawings(unittest.TestCase):
    """The drawings' own formulas, and the member the published drawings declare."""

    @classmethod
    def setUpClass(cls):
        import black_universe_drawings as drawings
        cls.d = drawings

    def drawn(self, kind):
        return json.loads((DATA / kind / "black_universe.json").read_text(encoding="utf-8"))

    def test_the_drawn_member_is_the_flat_one_with_b_2m(self):
        k, rho0 = flat(2.0, 1.0)
        for rho in (-4.0, 0.0, 1.0, 5.0):
            self.assertAlmostEqual(float(self.d.A(rho)), float(lapse(rho, 2.0, k, rho0)), places=12)
        self.assertAlmostEqual(self.d.H, 1.61015, places=5)
        self.assertAlmostEqual(float(lapse(self.d.H, 2.0, k, rho0)), 0, places=12)

    def test_the_tortoise_coordinate_is_the_integral_of_one_over_A_and_vanishes_at_the_de_sitter_end(self):
        for rho in (-20.0, -2.0, 0.5, 1.2, 2.0, 4.0, 9.0):
            h = 1e-4
            slope = (self.d.rstar(rho + h) - self.d.rstar(rho - h)) / (2 * h)
            self.assertAlmostEqual(slope * float(self.d.A(rho)), 1, places=4)
        self.assertLess(abs(self.d.rstar(-1e5)), 1e-4)

    def test_every_drawing_is_of_this_member(self):
        self.assertEqual(set(self.drawn("diagrams")["systems"]), {c["id"] for c in METRIC["coordinates"]})
        self.assertEqual({v["id"] for v in self.drawn("embedding")["views"]}, {"outside"})
        self.assertEqual({v["id"] for v in self.drawn("conformal")["views"]}, {c["id"] for c in METRIC["coordinates"]})
        self.assertEqual({v["id"] for v in self.drawn("curvature")["views"]}, {"hole"})


if __name__ == "__main__":
    unittest.main()
