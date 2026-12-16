"""The fluid/gravity correspondence:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the black brane of Bhattacharyya, Hubeny, Minwalla, and Rangamani. The
letters b, T, u and r with one meaning on both charts, what each convention states and to which order its chart
solves Einstein's equations, both tags, and the Related entries with the kinds that answer them, are checked here
apart from the charts; each published chart passes its own checks again and refuses another metric; the far tail
of F gives eta/s = 1/(4 pi); and the drawings are held to the brane at rest they declare. The tests that read the
mathematics need sympy and are skipped where it is absent.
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
HAS_NUMPY = importlib.util.find_spec("numpy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "fluid_gravity.json").read_text(encoding="utf-8"))
SYSTEMS = ("moving_brane", "shear_flow")


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def other(metric_id):
    return json.loads((DATA / "metrics" / f"{metric_id}.json").read_text(encoding="utf-8"))


class Page(unittest.TestCase):
    """The page's statements, computed apart from the charts."""

    def test_both_charts_are_the_two_the_page_names(self):
        self.assertEqual([c["id"] for c in METRIC["coordinates"]], list(SYSTEMS))
        self.assertEqual(METRIC["name"], "Fluid/Gravity Correspondence")
        self.assertEqual(METRIC["short_name"], "Fluid/Gravity")

    def test_b_and_L_have_one_meaning_on_both_charts_and_T_is_defined_once(self):
        first, second = ({p["symbol"]: p["description"] for p in chart(s)["parameters"]} for s in SYSTEMS)
        for symbol in ("b", "L"):
            self.assertEqual(first[symbol], second[symbol])
        self.assertIn("horizon at $r = 1/b$", first["b"])
        self.assertIn("$T = 1/(\\pi b)$", METRIC["convention"])
        for system in SYSTEMS:
            self.assertNotIn("T = ", chart(system)["convention"])

    def test_u_is_the_velocity_of_the_fluid_on_both_charts(self):
        self.assertIn("the velocity $u^\\mu = (\\cosh\\zeta, \\sinh\\zeta, 0, 0)$", chart("moving_brane")["convention"])
        self.assertIn("the velocity $u^\\mu = (1, ay, 0, 0)$ of a shear flow", chart("shear_flow")["convention"])

    def test_each_convention_says_to_which_order_its_chart_solves_the_equations(self):
        self.assertIn("the metric solves Einstein's equations exactly", chart("moving_brane")["convention"])
        self.assertIn("The metric solves Einstein's equations to first order in $a$", chart("shear_flow")["convention"])
        for system in SYSTEMS:
            text = chart(system)["convention"]
            with self.subTest(system):
                self.assertTrue("horizon is at $r = 1/b$" in text or "horizon at $r = 1/b$" in text)
                self.assertTrue("singularity at $r = 0$" in text)
                self.assertIn("[bhattacharyya2008nonlinear]", text)

    def test_the_shared_convention_names_the_theory_and_the_units(self):
        text = METRIC["convention"]
        self.assertIn("$\\Lambda = -6/L^2$", text)
        self.assertIn("$R_{\\mu\\nu} = -(4/L^2)g_{\\mu\\nu}$", text)
        self.assertIn("Every coordinate and every parameter but $L$ is a pure number", text)

    def test_the_page_carries_both_tags(self):
        self.assertIn("exact solution", METRIC["tags"])
        self.assertIn("approximate solution", METRIC["tags"])

    def test_the_related_entries_name_this_spacetime_with_the_kinds_that_answer(self):
        answer = {"special_case": "generalisation", "family": "family"}
        for entry in METRIC["related"]:
            with self.subTest(entry["id"]):
                there = other(entry["id"])
                back = [r for r in there["related"] if r["id"] == METRIC["id"]]
                self.assertEqual(len(back), 1)
                self.assertEqual(back[0]["kind"], answer[entry["kind"]])
                for key in sum((k.split(", ") for k in re.findall(r"\[([a-z0-9, ]+)\]", back[0]["text"])), []):
                    self.assertIn(key, there["references"])

    def test_the_temperature_and_the_horizon_agree(self):
        """T = kappa/(2 pi) with kappa = f'(1/b) r^2/2 at r = 1/b for f = 1 - 1/(b r)^4, which is 2/b."""
        for b in (0.5, 1.0, 3.0):
            r = 1 / b
            kappa = (2 * r + 2 / (b ** 4 * r ** 3)) / 2
            self.assertAlmostEqual(kappa / (2 * math.pi), 1 / (math.pi * b), places=12)


def built(spec, line):
    """The chart as print_charts.write builds it, kept to the order and holding the names the checker declares."""
    import chart_printer as cp
    import verify_metrics as vm
    key = (spec["metric_id"], spec["system"]["id"])
    return cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], line, spec["printer"], spec.get("pretty"),
                    spec.get("time"), spec.get("bracketed"), spec.get("reduce"), vm.ORDERS.get(key),
                    vm.HELD.get(key, ()), key in vm.IMPULSES)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart and its own checks."""

    def test_each_published_chart_passes_its_own_checks_again(self):
        import fluid_gravity as charts
        for system in charts.CHARTS:
            spec = charts.chart_spec(system)
            with self.subTest(system):
                self.assertEqual(spec["system"]["line_element"], chart(system)["line_element"])
                self.assertEqual(spec["system"]["domains"], chart(system)["domains"])
                spec["check"](built(spec, spec["chart_line_element"]))

    def test_the_checks_refuse_another_metric(self):
        """The moving brane with f = 1 - 1/(br)^3, and the shear flow without its F term, fail their checks."""
        import fluid_gravity as charts
        for system, old, new in (("moving_brane", "{b^4r^2}", "{b^3r}"), ("shear_flow", " + 2abr^2F\\,dx\\,dy", "")):
            spec = charts.chart_spec(system)
            line = spec["chart_line_element"].replace(old, new, 1)
            self.assertNotEqual(line, spec["chart_line_element"])
            with self.subTest(system), self.assertRaises(AssertionError):
                spec["check"](built(spec, line))

    def test_the_far_tail_of_F_gives_eta_over_s_one_over_four_pi(self):
        """F = 1/(br) - 1/(4 b^4 r^4) + ..., and eta = 1/(16 pi G b^3) with s = 1/(4 G b^3)."""
        import sympy as sp
        import fluid_gravity as charts
        r, b, G = sp.symbols("r b G", positive=True)
        tail = sp.series(charts.F_of(r, b).subs(b, 1), r, sp.oo, 6).removeO()
        self.assertEqual(sp.simplify(tail - (1 / r - 1 / (4 * r ** 4) + 1 / (5 * r ** 5))), 0)
        eta, s = 1 / (16 * sp.pi * G * b ** 3), 1 / (4 * G * b ** 3)
        self.assertEqual(sp.simplify(eta / s - 1 / (4 * sp.pi)), 0)


@unittest.skipUnless(HAS_NUMPY, "needs numpy")
class Drawings(unittest.TestCase):
    """The drawings' own formulas, and the brane at rest the published drawings declare."""

    @classmethod
    def setUpClass(cls):
        import fluid_gravity_drawings as drawings
        cls.d = drawings

    def drawn(self, kind):
        return json.loads((DATA / kind / "fluid_gravity.json").read_text(encoding="utf-8"))

    def test_the_drawings_are_of_the_brane_at_rest(self):
        self.assertEqual(self.d.PARAMS, {"b": "1", "zeta": "0", "L": "1"})
        self.assertEqual(set(self.drawn("diagrams")["systems"]), {"moving_brane"})
        self.assertEqual({v["id"] for v in self.drawn("embedding")["views"]}, {"brane"})
        self.assertEqual({v["system"] for v in self.drawn("conformal")["views"]}, {"moving_brane"})
        self.assertEqual({v["system"] for v in self.drawn("curvature")["views"]}, {"moving_brane"})

    def test_the_tortoise_coordinate_is_the_integral_of_one_over_r_squared_f(self):
        """dr_*/dr = r^2/(r^4 - 1) at b = 1, r_*(0) = 0 and r_* -> pi/4 far away."""
        import numpy as np
        for r in (0.3, 0.8, 1.5, 4.0):
            h = 1e-6
            slope = (self.d.rstar(r + h) - self.d.rstar(r - h)) / (2 * h)
            self.assertAlmostEqual(float(slope), r * r / (r ** 4 - 1), places=6)
        self.assertEqual(float(self.d.rstar(0.0)), 0.0)
        self.assertAlmostEqual(float(self.d.rstar(1e9)), math.pi / 4, places=8)
        self.assertTrue(np.isfinite(self.d.rstar(np.array([0.5, 2.0]))).all())

    def test_the_embedding_lies_level_where_r_squared_f_is_one(self):
        level = self.d.LEVEL
        self.assertAlmostEqual(level ** 4 - level ** 2 - 1, 0, places=12)
        self.assertAlmostEqual(level ** 2 - 1 / level ** 2, 1, places=12)

    def test_the_curvature_figure_marks_the_horizon_at_r_1(self):
        view, = self.drawn("curvature")["views"]
        self.assertEqual(view["marks"], [{"class": "horizon", "x": 1.0}])


if __name__ == "__main__":
    unittest.main()
