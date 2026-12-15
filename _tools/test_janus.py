"""Janus, Bak, Gutperle and Hirano, arXiv hep-th/0304129, with the solution of three dimensions and its black holes:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_janus.py

What its charts, texts and drawings state, held on the published files. Each chart's published metric is read
through the checker's own Reader and held, by janus.chart_check, to the field equations of gravity with a
negative cosmological constant and a massless dilaton with a control that fails, to slices that are anti-de Sitter
space of one dimension fewer, to anti-de Sitter space at gamma = 0, to the two boundary values of the dilaton and
to the bound on gamma; the static black hole at gamma = 0 to the planar black hole of anti-de Sitter space of three
dimensions; gamma, L and r_0 to one meaning on every chart; each convention to its theory, its dimension, the two
halves of its boundary and the interface between them; the history to its approved shape; the references to first
citation and the bibliography; the related spacetimes to answering; and the drawings to one plane per chart, the
two conformal diagrams, the embedding diagram of the black hole's slice and the curvature figure of both
dimensions. The tests that read the mathematics need sympy and are skipped where it is absent.
"""
import importlib.util
import json
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
ME = "janus"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
CHARTS = ("five_dimensions", "poincare", "global", "static_black_hole", "black_hole")


def chart(system, metric=METRIC):
    return next(c for c in metric["coordinates"] if c["id"] == system)


def cited(text):
    keys = []
    for group in re.findall(r"\[([a-z][^\]]*)\]", text):
        for key in (k.strip() for k in group.split(",")):
            if key not in keys:
                keys.append(key)
    return keys


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each chart's published values, rebuilt from the file."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        import janus
        cls.sp, cls.vm, cls.janus = sp, vm, janus

    def built(self, system):
        c = chart(system)
        # Read as the chart was printed, the warp factor f and h held as functions of r with their slopes, so that
        # the checks write them out at each point as janus.Written does.
        reader = self.janus.held_reader(system)
        self.assertEqual([p["symbol"] for p in c["parameters"]], self.janus.PARAMETERS[system])
        n = len(c["coords"])
        index = {name: i for i, name in enumerate(c["coords"])}
        g = self.sp.zeros(n, n)
        for e in c["metric_components"]:
            g[index[e["indices"][0]], index[e["indices"][1]]] = reader(e["value"])
        # The components are in the chart x^0 = ct, where the black hole's cos(ct/L) reads cos(x^0/L).
        g = g.subs(reader.c, 1)

        class Built:
            pass
        built = Built()
        built.coords_tex = c["coords"]
        built.symbols = [reader.symbol[name] for name in c["coords"]]
        built.reader = reader
        built.geo = self.vm.Geometry(g, built.symbols, 300)
        return built

    def test_every_published_chart_meets_its_field_equations_slices_and_limits(self):
        for system in CHARTS:
            with self.subTest(system=system):
                self.janus.chart_check(self.built(system), system)

    def test_the_published_scalars_of_three_dimensions_are_one_function_of_the_warp_factor(self):
        """R = (gamma^2 - 6f^2)/(L^2 f^2) and K = (3 gamma^4 - 4 gamma^2 f^2 + 12 f^4)/(L^4 f^4) on all four charts."""
        texts = {(chart(s)["ricci_scalar"], chart(s)["kretschmann"]) for s in CHARTS[1:]}
        self.assertEqual(texts, {("R = \\dfrac{\\gamma^2 - 6f^2}{L^2\\,f^2}",
                                  "K = \\dfrac{3\\gamma^4 - 4\\gamma^2\\,f^2 + 12f^4}{L^4\\,f^4}")})
        self.assertEqual(chart("five_dimensions")["ricci_scalar"], "R = \\dfrac{\\gamma^2\\,u^4 - 20}{L^2}")


class Texts(unittest.TestCase):
    """The prose the page shows."""

    def test_gamma_l_and_r0_have_one_meaning_on_every_chart(self):
        for symbol in ("L", "\\gamma", "r_0"):
            meanings = {p["description"] for c in METRIC["coordinates"] for p in c["parameters"] if p["symbol"] == symbol}
            self.assertEqual(len(meanings), 1, symbol)
        f_meanings = {p["description"] for c in METRIC["coordinates"] for p in c["parameters"] if p["symbol"].startswith("f = ")}
        self.assertEqual(len(f_meanings), 1)
        self.assertNotIn("\\phi", [x for c in METRIC["coordinates"] for x in c["coords"]],
                         "the dilaton's letter is no coordinate")

    def test_each_convention_names_its_theory_its_dimension_and_its_boundary(self):
        for system in CHARTS:
            with self.subTest(system=system):
                text = chart(system)["convention"]
                self.assertIn("massless dilaton", text)
                self.assertIn("negative cosmological constant", text)
                self.assertIn("five dimensions" if system == "five_dimensions" else "three dimensions", text)
                if system == "black_hole":
                    self.assertIn("two separate circles", text)
                else:
                    self.assertIn("two halves of the boundary", text)
                    self.assertIn("interface", text)

    def test_history_is_six_paragraphs_with_the_approved_changes(self):
        paragraphs = METRIC["history"].split("¶")
        self.assertEqual([len(re.findall(r"\[[a-z][^\]]*\]", p)) for p in paragraphs], [6, 5, 6, 4, 5, 4])
        self.assertTrue(METRIC["history"].startswith(
            "Anti-de Sitter space of five dimensions can be sliced by copies of anti-de Sitter space of four dimensions"))
        self.assertIn("toward the interface between the two halves of the boundary", METRIC["history"])
        self.assertNotIn("cut into", METRIC["history"] + METRIC["description"])

    def test_references_follow_first_citation_and_are_in_the_bibliography(self):
        texts = [METRIC["history"]] + [e["text"] for e in METRIC["related"]] + [c["convention"] for c in METRIC["coordinates"]]
        order = []
        for text in texts:
            for key in cited(text):
                if key not in order:
                    order.append(key)
        self.assertEqual(METRIC["references"][:len(cited(METRIC["history"]))], cited(METRIC["history"]))
        self.assertEqual(set(METRIC["references"]), set(order))
        bib = (ROOT / "assets" / "data" / "references.bib").read_text(encoding="utf-8")
        for key in METRIC["references"]:
            self.assertEqual(len(re.findall(r"@\w+\{" + re.escape(key) + ",", bib)), 1, key)

    def test_every_related_spacetime_answers(self):
        answer = {"special_case": "generalisation", "family": "family"}
        for entry in METRIC["related"]:
            other = json.loads((DATA / "metrics" / f"{entry['id']}.json").read_text(encoding="utf-8"))
            back = [e for e in other["related"] if e["id"] == ME]
            self.assertEqual([e["kind"] for e in back], [answer[entry["kind"]]], entry["id"])


class Drawings(unittest.TestCase):
    """What the drawings hold."""

    def load(self, kind):
        return json.loads((DATA / kind / f"{ME}.json").read_text(encoding="utf-8"))

    def test_one_plane_per_chart(self):
        diagrams = self.load("diagrams")
        systems = diagrams.get("systems", diagrams)
        text = json.dumps(diagrams)
        for system in CHARTS:
            self.assertIn(f'"{system}"', text)

    def test_the_conformal_diagrams_are_the_strip_and_the_wide_rectangle(self):
        views = {v["id"] for v in self.load("conformal")["views"]}
        self.assertEqual(views, {"global", "black_hole"})
        import janus_drawings
        import math
        self.assertGreater(2 * janus_drawings.MU0, math.pi, "the rectangle is wider than it is tall")

    def test_the_embedding_is_the_black_hole_slice_and_the_curvature_covers_both_dimensions(self):
        self.assertEqual([v["id"] for v in self.load("embedding")["views"]], ["black_hole"])
        self.assertEqual([v["id"] for v in self.load("curvature")["views"]], ["three", "five"])


if __name__ == "__main__":
    unittest.main()
