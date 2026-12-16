"""The invisibility cloak:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the map of Pendry, Schurig, and Smith and the medium rule of Leonhardt and
Philbin. The map the History prints and its radial and tangential values, the metric of Greenleaf, Lassas and
Uhlmann at a = 1, b = 2, the radii a and b with one meaning on both charts, what each convention states, and the
Related entries with the kinds that answer them, are checked here apart from the charts; each published chart
passes its own checks again and refuses another metric; both charts are flat, so the page has no curvature
figure; and the drawings are held to the radii they declare. The tests that read the mathematics need sympy and
are skipped where it is absent.
"""
import importlib.util
import json
import random
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None
HAS_NUMPY = importlib.util.find_spec("numpy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "invisibility_cloak.json").read_text(encoding="utf-8"))
SYSTEMS = ("spherical_cloak", "cylindrical_cloak")


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def other(metric_id):
    return json.loads((DATA / "metrics" / f"{metric_id}.json").read_text(encoding="utf-8"))


class Page(unittest.TestCase):
    """The prose's formulas and statements, computed apart from the charts."""

    def test_the_map_takes_the_ball_to_the_shell_and_the_centre_to_the_sphere(self):
        self.assertIn("$r = a + R\\,(b - a)/b$", METRIC["history"])
        rng = random.Random(1)
        for _ in range(20):
            a = rng.uniform(0.1, 3)
            b = a + rng.uniform(0.1, 3)
            R = rng.uniform(0, b)
            r = a + R * (b - a) / b
            self.assertTrue(a <= r <= b)
            self.assertAlmostEqual(b * (r - a) / (b - a), R, places=12)
            self.assertAlmostEqual(a + 0 * (b - a) / b, a)
            self.assertAlmostEqual(a + b * (b - a) / b, b, places=12)

    def test_the_radial_value_vanishes_at_the_inner_surface_and_the_tangential_one_is_b_over_b_minus_a(self):
        """Pendry, Schurig, and Smith's (7): the radial value [b/(b - a)](r - a)^2/r^2 and the tangential b/(b - a),
        whose product with the tangential value squared is the determinant [b/(b - a)]^3 ((r - a)/r)^2."""
        self.assertIn("$[b/(b - a)]\\,(r - a)^2/r^2$", METRIC["history"])
        self.assertIn("tangential components $b/(b - a)$", METRIC["history"])
        a, b = 1.0, 2.5
        k = b / (b - a)
        self.assertEqual(k * (a - a) ** 2 / a ** 2, 0)
        for r in (1.1, 1.7, 2.4):
            radial = k * (r - a) ** 2 / r ** 2
            self.assertAlmostEqual(radial * k * k, k ** 3 * ((r - a) / r) ** 2, places=12)

    def test_the_metric_of_2003_is_the_spherical_chart_at_a_1_and_b_2(self):
        self.assertIn("$4\\,dr^2 + 4(r - 1)^2(d\\theta^2 + \\sin^2\\theta\\,d\\phi^2)$", METRIC["history"])
        a, b = 1, 2
        self.assertEqual((b / (b - a)) ** 2, 4)

    def test_a_and_b_have_one_meaning_on_both_charts(self):
        first, second = (chart(s)["parameters"] for s in SYSTEMS)
        self.assertEqual(first, second)
        self.assertEqual([p["symbol"] for p in first], ["a", "b"])

    def test_each_convention_states_the_flat_chart_its_map_where_it_is_singular_and_the_medium(self):
        for system, x in (("spherical_cloak", "r"), ("cylindrical_cloak", "\\rho")):
            text = chart(system)["convention"]
            with self.subTest(system):
                self.assertIn("We write flat spacetime in the coordinates of a", text)
                self.assertIn(f"$b({x} - a)/(b - a)$", text)
                self.assertIn(f"is singular at ${x} = a$", text)
                self.assertIn("Light moves along the null geodesics of this metric", text)
                self.assertIn("$-\\sqrt{-g}\\,g^{ij}/g_{00}$ in Cartesian coordinates of physical space", text)
                self.assertIn("with $t$ having dimensions of time", text)

    def test_the_rule_is_stated_as_in_the_history(self):
        self.assertIn("$-\\sqrt{-g}\\,g^{ij}/g_{00}$ in Cartesian coordinates of physical space", METRIC["history"])

    def test_the_related_entries_name_this_spacetime_with_the_kinds_that_answer(self):
        answer = {"locally_same": "locally_same", "family": "family"}
        for entry in METRIC["related"]:
            with self.subTest(entry["id"]):
                there = other(entry["id"])
                back = [r for r in there["related"] if r["id"] == METRIC["id"]]
                self.assertEqual(len(back), 1)
                self.assertEqual(back[0]["kind"], answer[entry["kind"]])
                for key in sum((k.split(", ") for k in re.findall(r"\[([a-z0-9, ]+)\]", back[0]["text"])), []):
                    self.assertIn(key, there["references"])

    def test_both_charts_are_flat_so_the_page_has_no_curvature_figure(self):
        for system in SYSTEMS:
            c = chart(system)
            with self.subTest(system):
                self.assertEqual(c["riemann"]["variants"]["ulll"]["nonzero"], [])
                self.assertEqual(c["kretschmann"], "K = 0")
                self.assertEqual(c["ricci_scalar"], "R = 0")
        self.assertFalse((DATA / "curvature" / "invisibility_cloak.json").exists())
        self.assertIn("flat", METRIC["tags"])


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart and its own checks."""

    def test_each_published_chart_passes_its_own_checks_again(self):
        import invisibility_cloak as charts
        import chart_printer as cp
        for system in charts.CHARTS:
            spec = charts.chart_spec(system)
            with self.subTest(system):
                self.assertEqual(spec["system"]["line_element"], chart(system)["line_element"])
                self.assertEqual(spec["system"]["domains"], chart(system)["domains"])
                spec["check"](cp.Chart(spec["system"]["coords"], spec["system"]["parameters"],
                                       spec["chart_line_element"]))

    def test_the_checks_refuse_another_metric(self):
        """A chart whose angular part carries (r - a)^3, or whose scale is b/(b + a), fails its check."""
        import invisibility_cloak as charts
        import chart_printer as cp
        for system in charts.CHARTS:
            spec = charts.chart_spec(system)
            x = "r" if system == "spherical_cloak" else "\\rho"
            for old, new in (((f"({x} - a)^2"), f"({x} - a)^3"), ("{b - a}", "{b + a}")):
                line = spec["chart_line_element"].replace(old, new, 1)
                self.assertNotEqual(line, spec["chart_line_element"])
                with self.subTest(system=system, change=new), self.assertRaises(AssertionError):
                    spec["check"](cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], line))


@unittest.skipUnless(HAS_NUMPY, "needs numpy")
class Drawings(unittest.TestCase):
    """The drawings' own formulas, and the radii the published drawings declare."""

    @classmethod
    def setUpClass(cls):
        import invisibility_cloak_drawings as drawings
        cls.d = drawings

    def drawn(self, kind):
        return json.loads((DATA / kind / "invisibility_cloak.json").read_text(encoding="utf-8"))

    def test_the_drawings_are_at_a_1_and_b_2a(self):
        self.assertEqual(self.d.PARAMS, {"a": 1, "b": 2})
        self.assertEqual(self.d.K_, 2.0)
        self.assertEqual(float(self.d.flat_radius(1.0)), 0.0)
        self.assertEqual(float(self.d.flat_radius(2.0)), 2.0)

    def test_the_closed_forms_are_the_radial_light_rays(self):
        """ct -+ 2r constant are null on -c^2 dt^2 + 4 dr^2."""
        for system in self.d.SYSTEMS:
            for sign in (1, -1):
                dr = 0.01
                dt = sign * self.d.K_ * dr
                self.assertAlmostEqual(-dt ** 2 + self.d.K_ ** 2 * dr ** 2, 0, places=15)

    def test_every_drawing_is_of_both_charts(self):
        self.assertEqual(set(self.drawn("diagrams")["systems"]), set(SYSTEMS))
        self.assertEqual({v["id"] for v in self.drawn("embedding")["views"]}, {"equator", "plane"})
        self.assertEqual({v["id"] for v in self.drawn("conformal")["views"]}, set(SYSTEMS))


if __name__ == "__main__":
    unittest.main()
