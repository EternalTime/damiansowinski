"""The slowly rotating black holes of dynamical Chern-Simons gravity, Yunes and Pretorius, Phys. Rev. D 79, 084043
(2009), arXiv:0902.4669, and Yagi, Yunes and Tanaka, Phys. Rev. D 86, 044037 (2012), arXiv:1206.6130:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_chern_simons_slow_rotation.py

What its charts, texts and drawings state, held on the published files. Each chart's published metric is read
through the checker's own Reader: the first chart's g_t phi has Yunes and Pretorius's coefficients 5/8, 12/7 and
27/10, it is Schwarzschild's metric at a = 0 and Kerr's at xi = 0 to first order in a, and its published Einstein
tensor is minus (alpha/kappa) times the C-tensor of the scalar the convention states, xi = alpha^2/(beta kappa); the
second chart is the first through first order in a and Kerr's at xi = 0. m, a and xi have one meaning on every
chart; each convention names the theory, its units and the orders to which its chart solves the field equations,
and the first states the scalar's dipole; the history has its approved shape; the references follow first citation
and the bibliography; the related spacetimes answer with citations; and the drawings are the two axis planes, the
two equatorial slices and the curvature figure chern_simons_slow_rotation.md names, with no conformal diagram. The
tests that read the mathematics need sympy and are skipped where it is absent.
"""
import importlib.util
import json
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None and importlib.util.find_spec("mpmath") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
ME = "chern_simons_slow_rotation"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
CHARTS = ("slow_rotation", "second_order")


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def cited(text):
    keys = []
    for group in re.findall(r"\[([a-z][^\]]*)\]", text):
        for key in (k.strip() for k in group.split(",")):
            if key not in keys:
                keys.append(key)
    return keys


@unittest.skipUnless(HAS_SYMPY, "needs sympy and mpmath")
class Charts(unittest.TestCase):
    """Each chart's published metric and Einstein tensor."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.vm = sp, vm

    def published(self, system, field="metric_components"):
        """A published tensor of two indices as a sympy matrix in t, r, theta and phi with c = 1, with its reader."""
        sp, vm = self.sp, self.vm
        c = chart(system)
        declared = vm.DIMENSIONS[(ME, system)]
        reader = vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], vm.time_coordinates(declared, c["coords"]))
        index = {name: i for i, name in enumerate(c["coords"])}
        entries = c[field] if field.endswith("components") else c[field]["variants"]["ll"]["nonzero"]
        out = sp.zeros(4, 4)
        for e in entries:
            i, j = index[e["indices"][0]], index[e["indices"][1]]
            out[i, j] = reader(e["value"]).subs(reader.c, 1)
        coords = [reader.symbol[name] for name in c["coords"]]
        params = {name: s for name, s in reader.parameters.items() if isinstance(s, sp.Symbol)}
        return out, coords, params

    def at(self, value, values):
        return float(self.sp.N(value.subs(values), 30))

    def test_the_first_chart_has_yunes_and_pretorius_g_t_phi(self):
        sp = self.sp
        g, (t, r, th, ph), p = self.published("slow_rotation")
        m, a, xi = p["m"], p["a"], p["xi"]
        want = (-2 * m * a / r + sp.Rational(5, 8) * xi * a / r ** 4 * (1 + sp.Rational(12, 7) * m / r
                                                                         + sp.Rational(27, 10) * m ** 2 / r ** 2)) * sp.sin(th) ** 2
        values = {m: sp.Rational(7, 5), a: sp.Rational(1, 7), xi: sp.Rational(9, 4), r: sp.Rational(41, 9), th: sp.Rational(5, 7)}
        self.assertLess(abs(self.at(g[0, 3] - want, values)), 1e-25)
        self.assertGreater(abs(self.at(g[0, 3] - want.subs(sp.Rational(27, 10), sp.Rational(27, 11)), values)), 1e-6)

    def test_schwarzschild_at_zero_spin_and_kerr_at_zero_coupling(self):
        sp = self.sp
        g, (t, r, th, ph), p = self.published("slow_rotation")
        m, a, xi = p["m"], p["a"], p["xi"]
        f = 1 - 2 * m / r
        schwarzschild = sp.diag(-f, 1 / f, r ** 2, r ** 2 * sp.sin(th) ** 2)
        for value in (0, 1, 17):
            self.assertEqual(sp.simplify(g.subs({a: 0, xi: value * m ** 4}) - schwarzschild), sp.zeros(4, 4))
        kerr = schwarzschild.copy()
        kerr[0, 3] = kerr[3, 0] = -2 * m * a * sp.sin(th) ** 2 / r
        self.assertEqual(sp.simplify(g.subs(xi, 0) - kerr), sp.zeros(4, 4))

    def test_the_published_einstein_tensor_balances_the_c_tensor(self):
        """G_t phi = -(alpha/kappa) C_t phi = -xi (15/8) a (r - 2m)(3r^2 + 8mr + 18m^2) sin^2(theta)/r^9 and every
        other slot zero, the C-tensor of the scalar (5/8)(alpha/beta)(a cos(theta)/(m r^2))(1 + 2m/r + 18m^2/(5r^2))
        on Schwarzschild's metric."""
        sp = self.sp
        G, (t, r, th, ph), p = self.published("slow_rotation", "einstein_tensor")
        m, a, xi = p["m"], p["a"], p["xi"]
        want = -xi * sp.Rational(15, 8) * a * (r - 2 * m) * (3 * r ** 2 + 8 * m * r + 18 * m ** 2) * sp.sin(th) ** 2 / r ** 9
        values = {m: sp.Rational(3, 2), a: sp.Rational(2, 9), xi: sp.Rational(5, 3), r: sp.Rational(23, 4), th: sp.Rational(4, 9)}
        for i in range(4):
            for j in range(4):
                expected = want if {i, j} == {0, 3} else 0
                self.assertLess(abs(self.at(G[i, j] - expected, values)), 1e-25, (i, j))

    def test_the_second_chart_is_the_first_through_first_order_and_kerr_at_zero_coupling(self):
        sp = self.sp
        g1, _, p1 = self.published("slow_rotation")
        g2, (t, r, th, ph), p2 = self.published("second_order")
        values = {r: sp.Rational(37, 7), th: sp.Rational(9, 13)}
        to = {p1[k]: p2[k] for k in ("m", "a", "xi")}
        m, a, xi = p2["m"], p2["a"], p2["xi"]
        for i in range(4):
            for j in range(4):
                first = g2[i, j].subs(a, 0) + a * sp.diff(g2[i, j], a).subs(a, 0)
                for point in ({m: 1, a: sp.Rational(1, 5), xi: sp.Rational(1, 3)}, {m: 2, a: sp.Rational(1, 9), xi: 3}):
                    self.assertLess(abs(self.at(first - g1[i, j].subs(to), {**values, **point})), 1e-25, (i, j))
        sigma, delta = r ** 2 + a ** 2 * sp.cos(th) ** 2, r ** 2 - 2 * m * r + a ** 2
        kerr = sp.zeros(4, 4)
        kerr[0, 0] = -(1 - 2 * m * r / sigma)
        kerr[0, 3] = kerr[3, 0] = -2 * a * m * r * sp.sin(th) ** 2 / sigma
        kerr[1, 1], kerr[2, 2] = sigma / delta, sigma
        kerr[3, 3] = (r ** 2 + a ** 2 + 2 * a ** 2 * m * r * sp.sin(th) ** 2 / sigma) * sp.sin(th) ** 2
        point = {**values, m: 1, a: sp.Rational(3, 10)}
        worst = max(abs(self.at(g2[i, j].subs(xi, 0) - kerr[i, j], point)) for i in range(4) for j in range(4))
        self.assertLess(worst, 1e-25)


class Texts(unittest.TestCase):
    """The prose the page shows."""

    def test_the_names(self):
        self.assertEqual(METRIC["name"], "Slowly Rotating Black Holes in Dynamical Chern-Simons Gravity")
        self.assertEqual(METRIC["short_name"], "Dynamical Chern-Simons Black Holes")

    def test_m_a_and_xi_have_one_meaning_on_every_chart(self):
        for symbol in ("m", "a", "\\xi"):
            meanings = {p["description"] for c in METRIC["coordinates"] for p in c["parameters"] if p["symbol"] == symbol}
            self.assertEqual(len(meanings), 1, symbol)

    def test_the_conventions_name_the_theory_the_units_and_the_orders(self):
        shared = METRIC["convention"]
        self.assertTrue(shared.startswith("Dynamical Chern-Simons gravity has the action"))
        for words in ("in units with $G = c = 1$", "$\\alpha$ is an area", "$\\beta$ and $\\vartheta$ are pure numbers",
                      "$\\xi = \\alpha^2/(\\beta\\kappa)$, a length to the fourth power",
                      "$\\epsilon_{tr\\theta\\phi} = +\\sqrt{-g}$"):
            self.assertIn(words, shared)
        first = chart("slow_rotation")["convention"]
        self.assertIn("count $a$ as first order", first)
        self.assertIn("solve the field equations to first order in $a$ and in $\\xi$, with the horizon at $r = 2m$", first)
        self.assertIn("a dipole far from the black hole", first)
        second = chart("second_order")["convention"]
        self.assertIn("through second order in $a$ and first order in $\\xi$", second)
        self.assertIn("\\tfrac{915}{28672}", second)
        for system in CHARTS:
            self.assertIn("with $t$ having dimensions of time", chart(system)["convention"])
            self.assertNotIn(" hole ", chart(system)["convention"].replace("black hole", ""))

    def test_the_scalars(self):
        first = chart("slow_rotation")
        self.assertEqual(first["ricci_scalar"], "R = 0")
        self.assertEqual(first["kretschmann"], "K = \\dfrac{48m^2}{r^6}")
        second = chart("second_order")["kretschmann"]
        self.assertTrue(second.startswith("K = \\dfrac{48m^2}{r^6}"))
        self.assertLess(len(second), 1600)

    def test_history_is_six_paragraphs_of_the_approved_text(self):
        history = METRIC["history"]
        paragraphs = history.split("¶")
        self.assertEqual(len(paragraphs), 6)
        self.assertTrue(history.startswith("The Pontryagin density, the curvature contracted with its own dual"))
        for approved in (
                "Yunes and Frans Pretorius solved the theory with a dynamical scalar in 2009",
                "Konno, Matsuyama, and Tanda found the same metric independently that year [konno2009rotating]",
                "where the horizon moves inward by $\\tfrac{915}{28672}\\,\\xi\\chi^2/m^3$ with $\\chi = a/m$",
                "with the mass $m$ as a length and $G = c = 1$"):
            self.assertIn(approved, history)

    def test_references_follow_first_citation_and_are_in_the_bibliography(self):
        texts = ([METRIC["history"]] + [e["text"] for e in METRIC["related"]] + [METRIC["convention"]]
                 + [c["convention"] for c in METRIC["coordinates"]])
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

    def test_every_related_spacetime_answers_with_a_citation(self):
        answer = {"special_case": "generalisation", "family": "family"}
        self.assertEqual([(e["id"], e["kind"]) for e in METRIC["related"]],
                         [("schwarzschild", "special_case"), ("kerr", "special_case"), ("hartle_thorne", "family")])
        for entry in METRIC["related"]:
            self.assertTrue(cited(entry["text"]), entry["id"])
            other = json.loads((DATA / "metrics" / f"{entry['id']}.json").read_text(encoding="utf-8"))
            back = [e for e in other["related"] if e["id"] == ME]
            self.assertEqual([e["kind"] for e in back], [answer[entry["kind"]]], entry["id"])
            self.assertTrue(cited(back[0]["text"]), entry["id"])
            for key in cited(back[0]["text"]):
                self.assertIn(key, other["references"], entry["id"])


class Drawings(unittest.TestCase):
    """What the drawings hold."""

    def load(self, kind):
        return json.loads((DATA / kind / f"{ME}.json").read_text(encoding="utf-8"))

    def test_the_planes_are_the_axis_of_each_chart(self):
        diagrams = self.load("diagrams")
        views = {system: sorted(v["id"] for v in drawn) for system, drawn in diagrams["systems"].items()}
        self.assertEqual(views, {"slow_rotation": ["axis"], "second_order": ["axis"]})

    @unittest.skipUnless(HAS_SYMPY, "needs sympy")
    def test_the_second_chart_light_cones_on_the_axis_are_wider_than_schwarzschild(self):
        """The caption's numbers: on the axis at m = 1, a = 3m/10 and xi = m^4/5, the slope dr/d(ct) of the light
        cones over Schwarzschild's 1 - 2m/r is 1.057 at r = 5m/2, under 1.001 at 17m/2, and above 1 between."""
        import numpy as np
        import sympy as sp
        import verify_metrics as vm
        c = chart("second_order")
        reader = vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]],
                           vm.time_coordinates(vm.DIMENSIONS[(ME, "second_order")], c["coords"]))
        g = {e["indices"][0] + e["indices"][1]: reader(e["value"]).subs(reader.c, 1) for e in c["metric_components"]}
        P = reader.parameters
        r, th = reader.symbol["r"], reader.symbol["\\theta"]
        at = {P["m"]: 1, P["a"]: sp.Rational(3, 10), P["xi"]: sp.Rational(1, 5), th: 0}
        slope = sp.lambdify(r, sp.sqrt(-g["tt"].subs(at) / g["rr"].subs(at)))
        xs = np.linspace(2.5, 8.5, 601)
        ratio = np.array([float(slope(x)) for x in xs]) / (1 - 2 / xs)
        self.assertTrue(np.all(ratio > 1))
        self.assertAlmostEqual(ratio[0], 1.057, places=3)
        self.assertLess(ratio[-1], 1.001)

    def test_no_conformal_diagram_and_the_embedding_and_curvature_views(self):
        self.assertFalse((DATA / "conformal" / f"{ME}.json").exists())
        self.assertEqual([v["id"] for v in self.load("embedding")["views"]], ["slow", "second"])
        self.assertTrue(self.load("curvature")["views"])


if __name__ == "__main__":
    unittest.main()
