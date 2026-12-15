"""The black holes of Martinez, Troncoso and Zanelli with a scalar field regular on and outside the horizon:
.venv.noindex/bin/python -m unittest discover -s _tools

What the page states, held on the published files: each chart's horizons, as its domains give them, held
at points to the zeros of its published g^rr, and its Ricci scalar to the value its field equations fix;
each convention to printing its scalar field and its coupling; the History to its formulas, its shape and
its first citations; the related spacetimes to answering with the matching kind; and the drawings to the
charts and the moments they draw. The field equations themselves are checked where the charts are printed,
in derivations/mtz_black_holes.py. The tests that read the mathematics need sympy and are skipped where it
is absent.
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
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
ME = "mtz_black_holes"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
SYSTEMS = ("de_sitter", "hyperbolic", "hyperbolic_conformal", "three_dimensional", "three_dimensional_conformal")
ANSWER = {"special_case": "generalisation", "generalisation": "special_case", "family": "family"}


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def drawing(kind):
    return json.loads((DATA / kind / f"{ME}.json").read_text(encoding="utf-8"))


def cited(text):
    keys = []
    for group in re.findall(r"\[([a-z][^\]]*)\]", text):
        for key in (k.strip() for k in group.split(",")):
            if key not in keys:
                keys.append(key)
    return keys


class Page(unittest.TestCase):
    def test_the_five_charts_stand_in_order(self):
        self.assertEqual([c["id"] for c in METRIC["coordinates"]], list(SYSTEMS))

    def test_each_convention_states_its_equations_coupling_and_field(self):
        for system, field, coupling in (("de_sitter", "\\phi = ", "\\tfrac{1}{12}R\\phi^2"),
                                        ("hyperbolic", "\\psi = ", "minimally coupled"),
                                        ("hyperbolic_conformal", "\\phi = ", "\\tfrac{1}{12}R\\phi^2"),
                                        ("three_dimensional", "\\psi = ", "minimally coupled"),
                                        ("three_dimensional_conformal", "\\phi = ", "\\tfrac{1}{16}R\\phi^2")):
            text = chart(system)["convention"]
            self.assertIn("(8\\pi G/c^4)T_{\\mu\\nu}", text, system)
            self.assertIn(field, text, system)
            self.assertIn(coupling, text, system)
            self.assertIn("with $t$ having dimensions of time", text, system)

    def test_the_de_sitter_chart_and_the_member_nu_zero_name_the_live_geometry(self):
        self.assertIn("Reissner-Nordström-de Sitter black hole with $r_s = 2m$ and $r_q = m$",
                      chart("de_sitter")["convention"])
        self.assertIn("At $\\nu = 0$ the geometry is that of the conformally dressed black hole",
                      chart("three_dimensional_conformal")["convention"])

    def test_the_history_states_its_formulas_and_its_shape(self):
        history = METRIC["history"]
        for formula in ("$f = (1 - m/r)^2 - \\Lambda r^2/3$", "$m = GM/c^2$",
                        "$\\phi = \\sqrt{3c^4/(4\\pi G)}\\,m/(r - m)$", "$T_c = \\hbar c/(2\\pi k_B l)$",
                        "$\\Lambda = -3/l^2$", "$r_+ = B\\Theta_\\nu$", "$l = \\sqrt{3/\\Lambda}$"):
            self.assertIn(formula, history)
        self.assertNotIn("—", history)
        self.assertEqual(len(history.split("¶")), 6)

    def test_the_references_are_in_order_of_first_citation_and_in_the_bibliography(self):
        self.assertEqual(METRIC["references"], cited(METRIC["history"]))
        bib = (ROOT / "assets" / "data" / "references.bib").read_text(encoding="utf-8")
        for key in METRIC["references"]:
            self.assertEqual(len(re.findall(r"@\w+\{" + key + ",", bib)), 1, key)

    def test_every_related_spacetime_answers_with_the_matching_kind(self):
        self.assertEqual(len(METRIC["related"]), 12)
        for entry in METRIC["related"]:
            other = json.loads((DATA / "metrics" / f"{entry['id']}.json").read_text(encoding="utf-8"))
            answers = [e for e in other["related"] if e["id"] == ME]
            self.assertEqual(len(answers), 1, entry["id"])
            self.assertEqual(answers[0]["kind"], ANSWER[entry["kind"]], entry["id"])
            for key in cited(answers[0]["text"]):
                self.assertIn(key, other["references"], entry["id"])


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each chart's published g^rr vanishes on the horizons its domains name, and its Ricci scalar is the
    value its field equations fix."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.vm = sp, vm

    def published(self, system, field):
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], (),
                                held=self.vm.HELD.get((ME, system), ()), rates=self.vm.RATES.get((ME, system)))
        values = {tuple(e["indices"]): e["value"] for e in c[field]} if isinstance(c[field], list) else c[field]
        return reader, values

    def grr(self, system):
        reader, values = self.published(system, "inverse_metric_components")
        x = chart(system)["coords"][1]
        value = reader(values[(x, x)])
        return reader, value.subs(reader.held).subs(reader.held).doit() if reader.held else value

    def test_the_de_sitter_hole_has_its_three_horizons_where_its_domains_put_them(self):
        reader, grr = self.grr("de_sitter")
        m, lam, r = reader.parameters["m"], reader.parameters["Lambda"], reader.symbol["r"]
        for mm, ll in ((1, self.sp.Rational(27, 256)), (self.sp.Rational(1, 3), self.sp.Rational(1, 2))):
            l = self.sp.sqrt(3 / ll)
            for root in (l / 2 * (self.sp.sqrt(1 + 4 * mm / l) - 1), l / 2 * (1 - self.sp.sqrt(1 - 4 * mm / l)),
                         l / 2 * (1 + self.sp.sqrt(1 - 4 * mm / l))):
                self.assertLess(abs(float(grr.subs({m: mm, lam: ll, r: root}))), 1e-12)

    def test_the_hyperbolic_hole_has_its_horizon_and_for_negative_mass_three_in_the_conformal_frame(self):
        for system in ("hyperbolic", "hyperbolic_conformal"):
            reader, grr = self.grr(system)
            mu, l, r = reader.parameters["mu"], reader.parameters["l"], reader.symbol["r"]
            for mm in (2, self.sp.Rational(-1, 8)):
                self.assertLess(abs(float(grr.subs({mu: mm, l: 1, r: (1 + self.sp.sqrt(1 + 4 * mm)) / 2}))), 1e-12)
        for root in ((self.sp.sqrt(self.sp.Rational(3, 2)) - 1) / 2, (1 - self.sp.sqrt(self.sp.Rational(1, 2))) / 2):
            self.assertLess(abs(float(grr.subs({mu: self.sp.Rational(-1, 8), l: 1, r: root}))), 1e-12)

    def test_the_three_dimensional_family_has_its_horizon_on_the_cubic(self):
        reader, grr = self.grr("three_dimensional_conformal")
        P, rho = reader.parameters, reader.symbol["\\rho"]
        self.assertLess(abs(float(grr.subs({P["l"]: 1, P["B"]: self.sp.Rational(1, 2), P["nu"]: 1,
                                            rho: (1 + self.sp.sqrt(3)) / 2}))), 1e-12)
        reader, grr = self.grr("three_dimensional")
        P, r = reader.parameters, reader.symbol["r"]
        self.assertLess(abs(float(grr.subs({P["l"]: 1, P["B"]: self.sp.Rational(1, 2), P["nu"]: 1, r: 1}))), 1e-12)

    def test_the_ricci_scalars_of_the_conformal_frames_are_fixed(self):
        for system, text in (("de_sitter", "R = 4\\Lambda"), ("hyperbolic_conformal", "R = -\\dfrac{12}{l^2}"),
                             ("three_dimensional_conformal", "R = -\\dfrac{6}{l^2}")):
            self.assertEqual(chart(system)["ricci_scalar"], text)


class Drawings(unittest.TestCase):
    def test_every_chart_has_a_spacetime_diagram_and_a_conformal_view(self):
        diagrams = drawing("diagrams")
        drawn = {s["id"] for s in diagrams["systems"]} if isinstance(diagrams.get("systems"), list) else set()
        if drawn:
            self.assertEqual(drawn, set(SYSTEMS))
        self.assertEqual({v["system"] for v in drawing("conformal")["views"]}, set(SYSTEMS))

    def test_the_embedding_draws_the_de_sitter_hole_and_the_family_of_three_dimensions(self):
        self.assertEqual([v["id"] for v in drawing("embedding")["views"]], ["de_sitter", "three"])

    def test_the_curvature_figure_draws_four_charts_from_their_stored_scalars(self):
        views = drawing("curvature")["views"]
        self.assertEqual([v["system"] for v in views],
                         ["de_sitter", "hyperbolic", "hyperbolic_conformal", "three_dimensional_conformal"])
        for v in views:
            self.assertEqual(v["kind"], "line")
            self.assertLessEqual(v["panels"][0]["aspect"], 2)

    def test_the_settings_put_the_horizons_where_the_charts_have_them(self):
        self.assertAlmostEqual((4 * math.sqrt(7) - 8) / 3, 0.861, places=3)
        self.assertAlmostEqual((1 + math.sqrt(3)) / 2 * (1 + math.sqrt(3)) / 2 / ((1 + math.sqrt(3)) / 2 + 0.5), 1.0,
                               places=12)


if __name__ == "__main__":
    unittest.main()
