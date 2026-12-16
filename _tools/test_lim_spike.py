"""Lim's spike solution:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the sources. Each published chart passes its own checks again (the vacuum
equations, the two Killing vectors and the timelike area gauge, Lim's generating sequence from the vacuum Bianchi
type II solution to the spike by Rendall and Weaver's two maps, the quadrature for lambda, the Kasner states Lim
names, and a Kretschmann scalar that depends on x and diverges toward the singularity), with every check beside a
control, a nearby false statement, which has to fail. The checks refuse the spike written with 4Q in place of Q, and
the two charts give w, x, and tau one meaning each. The tests that read the mathematics need sympy and are skipped
where it is absent.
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
METRIC = json.loads((DATA / "metrics" / "lim_spike.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart, read back from its file, passes the checks of its module again."""

    def test_each_published_chart_passes_its_checks(self):
        import chart_printer as cp
        import lim_spike as ls
        for system in ls.CHARTS:
            published = chart(system)
            built = cp.Chart(published["coords"], [p["symbol"] for p in published["parameters"]],
                             published["line_element"])
            ls.chart_check(built, system)

    def test_the_checks_refuse_four_times_q(self):
        """The spike with 4Q in place of Q fails the vacuum equations."""
        import chart_printer as cp
        import lim_spike as ls
        wrong = ls.Q_DEF.replace("Q = -\\dfrac{w}{2}", "Q = -2w")
        self.assertNotEqual(wrong, ls.Q_DEF)
        parameters = [wrong if p == ls.Q_DEF else p for p in ls.PARAMETERS["spike"]]
        self.assertIn(wrong, parameters)
        built = cp.Chart(ls.COORDS, parameters, ls.LINES["spike"])
        with self.assertRaises(AssertionError):
            ls.chart_check(built, "spike")


class Meanings(unittest.TestCase):
    """w, x, and tau mean one thing on both charts: the same coordinates over the same ranges, the same
    parameter w > 0, and the singularity at tau -> infinity on each."""

    def test_the_two_charts_share_w_x_and_tau(self):
        spike, seed = chart("spike"), chart("bianchi_ii")
        self.assertEqual(spike["coords"], seed["coords"])
        self.assertEqual(spike["coords"], ["\\tau", "x", "y", "z"])
        for c in ("\\tau", "x"):
            self.assertIn(c + " \\in (-\\infty, \\infty)", spike["domains"])
            self.assertIn(c + " \\in (-\\infty, \\infty)", seed["domains"])
        for published in (spike, seed):
            symbols = [p["symbol"] for p in published["parameters"]]
            self.assertEqual(symbols[:2], ["L", "w"])
            self.assertIn("($w > 0$)", published["parameters"][1]["description"])
            self.assertIn("\\tau \\to \\infty \\;\\text{(the singularity)}", published["domains"])
            self.assertIn("e^{-2\\tau}d\\tau^2 + dx^2", published["line_element"])


if __name__ == "__main__":
    unittest.main()
