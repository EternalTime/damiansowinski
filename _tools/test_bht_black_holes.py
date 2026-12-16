"""The black holes of BHT massive gravity:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the sources. Each published chart passes its own checks again (Oliva,
Tempo, and Troncoso's field equations (9)-(10) at the chart's couplings, a vanishing Cotton tensor, and the Ricci
scalar its convention prints), with every check beside a control, a nearby false statement, which has to fail. The
checks refuse the static hole with 2br in place of br, and the charts give l, b, mu, r_+, and r_- one meaning each.
The tests that read the mathematics need sympy and are skipped where it is absent.
"""
import importlib.util
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "bht_black_holes.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart, read back from its file, passes the checks of its module again."""

    def test_each_published_chart_passes_its_checks(self):
        import chart_printer as cp
        import bht_black_holes as bh
        for system in bh.SYSTEMS:
            published = chart(system)
            spec = bh.chart_spec(system)
            self.assertEqual(published["line_element"], spec["system"]["line_element"], system)
            self.assertEqual(published["coords"], spec["system"]["coords"], system)
            built = cp.Chart(published["coords"], [p["symbol"] for p in published["parameters"]],
                             spec["chart_line_element"])
            bh.check(built, system)

    def test_the_checks_refuse_twice_the_hair(self):
        """The static hole with 2br in place of br has a Ricci scalar other than its convention's."""
        import chart_printer as cp
        import bht_black_holes as bh
        spec = bh.chart_spec("static")
        wrong = spec["chart_line_element"].replace("+ br", "+ 2br")
        self.assertNotEqual(wrong, spec["chart_line_element"])
        built = cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], wrong)
        with self.assertRaises(AssertionError):
            bh.check(built, "static")


class Meanings(unittest.TestCase):
    """l, b, mu, r_+, and r_- mean one thing on every chart: l the radius of the vacuum, b the gravitational hair,
    mu the constant of f, r_+ the event horizon, and r_- the other root of the static hole's f."""

    def test_each_symbol_has_one_description(self):
        seen = {}
        for published in METRIC["coordinates"]:
            for p in published["parameters"]:
                seen.setdefault(p["symbol"], set()).add(p["description"])
        self.assertTrue(all("Gravitational hair" in d for d in seen["b"]))
        self.assertTrue(all("Radius of" in d and "the vacuum of the theory" in d for d in seen["l"]))
        self.assertEqual({chart(s)["parameters"][0]["description"] for s in ("static", "soliton", "kink", "wormhole")},
                         {chart("static")["parameters"][0]["description"]})

    def test_the_horizons(self):
        self.assertIn("r = r_\\pm \\;\\text{(the horizons)}", chart("static")["domains"])
        self.assertIn("r_\\pm = \\tfrac12\\left(-bl^2 \\pm l\\sqrt{b^2l^2 + 4\\mu}\\right)", chart("static")["convention"])
        self.assertIn("r = r_+ \\;\\text{(the event horizon)}", chart("de_sitter")["domains"])
        self.assertIn("r = r_+ \\;\\text{(the horizon)}", chart("flat")["domains"])
        for system in ("static", "de_sitter", "flat", "soliton", "kink", "wormhole"):
            self.assertNotIn("r_-", chart(system)["convention"].replace("r_+ + r_-", "").replace("r_+r_-", "")
                             .replace("\\mu = -r_+", ""), system)

    def test_each_convention_names_its_couplings_and_einstein(self):
        for published in METRIC["coordinates"]:
            text = published["convention"]
            self.assertIn("with $t$ having dimensions of time", text, published["id"])
            self.assertIn("does not solve Einstein's equations", text, published["id"])
            self.assertTrue("m^2 = \\lambda = " in text or "\\lambda = m^2 = 0" in text, published["id"])
        self.assertIn("setting no constant to 1", METRIC["convention"])

    def test_the_history_gives_one_meaning_to_k_and_m(self):
        history = METRIC["history"]
        self.assertNotIn("$K =", history)
        self.assertNotIn("J = Ma", history)
        self.assertIn("$M = (1 + \\mu)/(4G)$", history)


if __name__ == "__main__":
    unittest.main()
