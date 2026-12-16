"""The wormholes of phantom energy, Sushkov's, gr-qc/0502084, Lobo's, gr-qc/0502099, Kuhfittig's family,
1408.4686, with Zaslavskii's member, gr-qc/0508057, and the wormhole of Lobo, Parsaei, and Riazi, 1212.5806:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_phantom_wormholes.py

What its charts, texts and drawings state, held on the published files. Each chart's published metric and
Einstein tensor are read through the checker's own Reader and held at points to a radial pressure p_r = w rho c^2,
to the shape and redshift functions of its source, to its throat and, where it has one, to its far region and
its join; each constant to one meaning on every chart and each convention to naming its wormhole, its throat,
its one side and whether it is flat far away; the references to first citation and the bibliography; the related
spacetimes to answering; and the drawings to the members, surfaces and moments they draw. The tests that read
the mathematics need sympy and are skipped where it is absent.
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
ME = "phantom_wormholes"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
CHARTS = ("power_law", "constant_density", "finite_mass")
THETA = 0.7


def chart(system, metric=METRIC):
    return next(c for c in metric["coordinates"] if c["id"] == system)


def drawing(kind):
    return json.loads((DATA / kind / f"{ME}.json").read_text(encoding="utf-8"))


def cited(text):
    keys = []
    for group in re.findall(r"\[([a-z][^\]]*)\]", text):
        for key in (k.strip() for k in group.split(",")):
            if key not in keys:
                keys.append(key)
    return keys


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each chart's published values at points."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.vm = sp, vm

    def published(self, system):
        """The chart's reader and its published metric and Einstein tensor with both indices down, as sympy."""
        sp = self.sp
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        index = {name: i for i, name in enumerate(c["coords"])}
        g, G = sp.zeros(4, 4), sp.zeros(4, 4)
        for e in c["metric_components"]:
            g[index[e["indices"][0]], index[e["indices"][1]]] = reader(e["value"])
        for e in c["einstein_tensor"]["variants"]["ll"]["nonzero"]:
            G[index[e["indices"][0]], index[e["indices"][1]]] = reader(e["value"])
        return c, reader, g, G

    def value(self, expr, at):
        return complex(self.sp.N(self.sp.sympify(expr).subs(at), 30))

    def held(self, R, expr, at):
        """expr at the point, with every name the chart defines written out first."""
        expr = self.sp.sympify(expr)
        if R.held:
            expr = expr.subs(R.held).doit()
        return self.value(expr, at)

    def test_every_chart_has_a_radial_pressure_w_times_its_energy_density(self):
        sp = self.sp
        for system, values in (
                ("power_law", [{"w": sp.Rational(-3, 2), "l": sp.Rational(1, 3), "r_0": 2, "r_1": 3},
                               {"w": -4, "l": 0, "r_0": 1, "r_1": 1}, {"w": sp.Rational(-5, 4), "l": -1, "r_0": 1,
                                                                        "r_1": 2}]),
                ("constant_density", [{"q": 2, "r_0": 1, "a": sp.Rational(3, 2), "C": sp.Rational(1, 3)},
                                      {"q": sp.Rational(7, 4), "r_0": 3, "a": 4, "C": 2}]),
                ("finite_mass", [{"w": -2, "r_0": 1}, {"w": sp.Rational(-7, 3), "r_0": sp.Rational(5, 2)}])):
            c, R, g, G = self.published(system)
            r = R.symbol["r"]
            for params in values:
                at = {R.parameters[k]: v for k, v in params.items()}
                at.update({R.symbol["\\theta"]: THETA, r: params["r_0"] * sp.Rational(6, 5)})
                if system == "constant_density":
                    w = -(1 + params["q"] + params["q"] ** 2) / sp.Integer(3)
                else:
                    w = params["w"]
                # G^t_t = -8 pi G rho/c^2 and G^r_r = 8 pi G p_r/c^4, so p_r/(rho c^2) = -G^r_r/G^t_t.
                tt = self.held(R, G[0, 0] / g[0, 0], at).real
                rr = self.held(R, G[1, 1] / g[1, 1], at).real
                with self.subTest(system=system, params=params):
                    self.assertLess(tt, 0)
                    self.assertAlmostEqual(-rr / tt, float(w), places=18)
                    self.assertNotAlmostEqual(-rr / tt, float(w) + 1 / 7, places=3)

    def test_kuhfittig_s_family_holds_lobo_s_and_zaslavskii_s_members(self):
        sp = self.sp
        c, R, g, G = self.published("power_law")
        P, r = R.parameters, R.symbol["r"]
        for w in (-2, sp.Rational(-7, 3)):
            base = {P["w"]: w, P["r_0"]: 1, P["r_1"]: 2, R.symbol["\\theta"]: THETA}
            for rv in (sp.Rational(3, 2), 4):
                lobo = {**base, P["l"]: 0, r: rv}
                zas = {**base, P["l"]: -1, r: rv}
                with self.subTest(w=w, r=rv):
                    self.assertAlmostEqual(self.held(R, g[0, 0], lobo).real, -1.0, places=20)
                    self.assertAlmostEqual(self.held(R, 1 - 1 / g[1, 1], lobo).real, float(rv ** (-1 / sp.sympify(w)) / rv),
                                           places=20)
                    self.assertAlmostEqual(self.held(R, g[0, 0], zas).real, float(-2 / rv), places=20)
                    lobo_pt = self.held(R, G[2, 2] / g[2, 2] - (1 + w) / 2 * G[0, 0] / g[0, 0], lobo).real
                    zas_pt = self.held(R, G[2, 2] / g[2, 2] - (1 + w) / 4 * G[0, 0] / g[0, 0], zas).real
                    self.assertAlmostEqual(lobo_pt, 0.0, places=20)
                    self.assertAlmostEqual(zas_pt, 0.0, places=20)

    def test_every_throat_flares_out_with_b_prime_minus_one_over_w(self):
        sp = self.sp
        for system, params in (("power_law", {"w": sp.Rational(-5, 2), "l": sp.Rational(2, 3), "r_0": 2, "r_1": 1}),
                               ("constant_density", {"q": 3, "r_0": 2, "a": 3, "C": 1}),
                               ("finite_mass", {"w": sp.Rational(-9, 4), "r_0": 2})):
            c, R, g, _ = self.published(system)
            r = R.symbol["r"]
            at = {R.parameters[k]: v for k, v in params.items()}
            at[R.symbol["\\theta"]] = THETA
            b = r * (1 - 1 / g[1, 1])
            if R.held:
                b = b.subs(R.held).doit()
            w = -(1 + params["q"] + params["q"] ** 2) / sp.Integer(3) if system == "constant_density" else params["w"]
            slope = sp.diff(b, r)
            with self.subTest(system=system):
                self.assertAlmostEqual(self.value(b, {**at, r: params["r_0"]}).real, float(params["r_0"]), places=20)
                self.assertAlmostEqual(self.value(slope, {**at, r: params["r_0"]}).real, float(-1 / w), places=18)

    def test_sushkov_s_region_has_his_density_and_joins_schwarzschild(self):
        sp = self.sp
        c, R, g, G = self.published("constant_density")
        P, r = R.parameters, R.symbol["r"]
        q, r0, a = 2, 1, sp.Rational(3, 2)
        C = sp.Rational(16, 567) * sp.Integer(3) ** sp.Rational(2, 5)
        at = {P["q"]: q, P["r_0"]: r0, P["a"]: a, P["C"]: C, R.symbol["\\theta"]: THETA}
        kappa = sp.Rational(7, 3)
        for rv in (sp.Rational(11, 10), sp.Rational(7, 5)):
            with self.subTest(r=rv):
                self.assertAlmostEqual(self.held(R, G[0, 0] / g[0, 0], {**at, r: rv}).real, float(-1 / kappa), places=20)
        b_a = 1 + (a ** 3 - 1) / 7
        self.assertEqual(b_a, sp.Rational(75, 56))
        self.assertAlmostEqual(self.held(R, -g[0, 0], {**at, r: a}).real, float(1 - b_a / a), places=20)
        self.assertAlmostEqual(self.held(R, g[1, 1], {**at, r: a}).real, float(1 / (1 - b_a / a)), places=20)

    def test_the_finite_mass_wormhole_is_flat_far_away_with_its_mass(self):
        sp = self.sp
        c, R, g, _ = self.published("finite_mass")
        P, r = R.parameters, R.symbol["r"]
        for w, r0 in ((-2, 1), (sp.Rational(-11, 4), 3)):
            far = {P["w"]: w, P["r_0"]: r0, r: sp.Integer(10) ** 40, R.symbol["\\theta"]: THETA}
            mass = r0 * (1 - 1 / sp.sympify(w))
            with self.subTest(w=w):
                self.assertAlmostEqual(self.value((1 + g[0, 0]) * r, far).real, float(mass), places=12)
                self.assertAlmostEqual(self.value((1 - 1 / g[1, 1]) * r, far).real, float(mass), places=12)


class Texts(unittest.TestCase):
    """The History, the conventions and the constants, and every citation."""

    def test_name_and_no_other_name(self):
        self.assertEqual(METRIC["name"], "Phantom Energy Wormholes")
        self.assertEqual(METRIC["short_name"], "Phantom Energy Wormholes")
        texts = [json.dumps(METRIC)]
        for entry in METRIC["related"]:
            other = json.loads((DATA / "metrics" / f"{entry['id']}.json").read_text(encoding="utf-8"))
            texts += [e["text"] for e in other["related"] if e["id"] == ME]
        for text in texts:
            self.assertNotIn("Sushkov-Lobo", text)

    def test_each_convention_names_its_wormhole_its_throat_its_side_and_its_far_region(self):
        names = {"power_law": ("Kuhfittig's family", "At $l = 0$ it is Lobo's wormhole, the one member flat far away",
                               "at $l = -1$ it is Zaslavskii's"),
                 "constant_density": ("Sushkov's wormhole", "joined to Schwarzschild's exterior, which is flat far away"),
                 "finite_mass": ("The wormhole of Lobo, Parsaei, and Riazi", "is flat far away with the finite mass")}
        for c in METRIC["coordinates"]:
            with self.subTest(system=c["id"]):
                for phrase in names[c["id"]]:
                    self.assertIn(phrase, c["convention"])
                self.assertIn("on one side of the throat at $r = r_0$", c["convention"])
                self.assertIn("$t$ having dimensions of time", c["convention"])
                self.assertIn("$r$ the areal radius", c["convention"])
        self.assertIn("$p_r = w\\rho$ with $w < -1$", METRIC["convention"])

    def test_each_constant_has_one_meaning(self):
        meanings = {}
        for c in METRIC["coordinates"]:
            for p in c["parameters"]:
                name = p["symbol"].split("=")[0].strip()
                meanings.setdefault(name, set()).add(p["description"])
        self.assertEqual(len(meanings["r_0"]), 1)
        self.assertTrue(next(iter(meanings["r_0"])).startswith("Throat radius"))
        for text in meanings["w"]:
            self.assertTrue(text.startswith("Ratio of the radial pressure to the energy density"), text)
        for name in ("l", "r_1", "n", "q", "a", "C", "\\Psi"):
            self.assertEqual(len(meanings[name]), 1, name)
        # a is Sushkov's join alone, and r_1 Kuhfittig's length alone.
        self.assertIn("joined to Schwarzschild's exterior", next(iter(meanings["a"])))
        self.assertIn("$e^{2\\Phi} = 1$", next(iter(meanings["r_1"])))

    def test_no_chart_from_lobo_s_isotropic_example(self):
        for c in METRIC["coordinates"]:
            with self.subTest(system=c["id"]):
                self.assertNotIn("isotropic", c["name"].lower() + c["convention"].lower())
        self.assertEqual([c["id"] for c in METRIC["coordinates"]], list(CHARTS))

    def test_references_follow_first_citation_and_are_in_the_bibliography(self):
        keys = cited(METRIC["history"])
        self.assertEqual(METRIC["references"][:len(keys)], keys)
        for entry in METRIC["related"]:
            for key in cited(entry["text"]):
                self.assertIn(key, METRIC["references"])
        bib = (ROOT / "assets" / "data" / "references.bib").read_text(encoding="utf-8")
        for key in METRIC["references"]:
            self.assertEqual(len(re.findall(r"^@\w+\{" + re.escape(key) + ",", bib, re.M)), 1, key)

    def test_every_related_spacetime_answers(self):
        answer = {"special_case": "generalisation", "generalisation": "special_case", "family": "family",
                  "piece": "composite", "composite": "piece"}
        self.assertEqual(len(METRIC["related"]), 6)
        for entry in METRIC["related"]:
            other = json.loads((DATA / "metrics" / f"{entry['id']}.json").read_text(encoding="utf-8"))
            back = [e for e in other["related"] if e["id"] == ME]
            with self.subTest(other=entry["id"]):
                self.assertEqual(len(back), 1)
                self.assertEqual(back[0]["kind"], answer[entry["kind"]])
                for key in cited(back[0]["text"]):
                    self.assertIn(key, other["references"])


class Drawings(unittest.TestCase):
    """The drawings at r_0 = 1: Lobo's wormhole l = 0, w = -2, Sushkov's at q = 2 joined at a = 3/2, and the
    wormhole of Lobo, Parsaei, and Riazi at w = -2."""

    def test_embedding_draws_both_sides_of_each_member(self):
        views = drawing("embedding")["views"]
        self.assertEqual([v["id"] for v in views], ["lobo", "sushkov", "finite_mass"])
        for view in views:
            pieces = view["surfaces"][0]["pieces"]
            for piece in pieces:
                for x, rho, z in piece["points"]:
                    with self.subTest(view=view["id"], piece=piece["id"], r=x):
                        self.assertAlmostEqual(rho, x, places=5)
                        if view["id"] == "lobo":
                            sign = 1 if piece["id"] == "near" else -1
                            self.assertAlmostEqual(z, sign * 4 / 3 * math.sqrt(math.sqrt(x) - 1) * (math.sqrt(x) + 2),
                                                   places=2)
        sushkov = {p["id"]: p for p in views[1]["surfaces"][0]["pieces"]}
        self.assertEqual(sorted(sushkov), ["exterior", "exterior_far", "phantom", "phantom_far"])
        for pid in ("phantom", "phantom_far"):
            self.assertEqual((sushkov[pid]["metric"], sushkov[pid]["system"]), (ME, "constant_density"))
            self.assertEqual([sushkov[pid]["points"][0][0], sushkov[pid]["points"][-1][0]], [1.0, 1.5])
        for pid in ("exterior", "exterior_far"):
            self.assertEqual((sushkov[pid]["metric"], sushkov[pid]["system"]), ("schwarzschild", "spherical"))
            self.assertEqual(sushkov[pid]["points"][0][2], sushkov[pid.replace("exterior", "phantom")]["points"][-1][2])

    def test_conformal_views_are_the_full_diamonds_with_the_throat_in_the_middle(self):
        views = drawing("conformal")["views"]
        self.assertEqual([v["id"] for v in views], list(CHARTS))
        for view, moment in zip(views, ("lobo", "sushkov", "finite_mass")):
            (throat,) = [layer for layer in view["layers"] if layer["class"] == "throat"]
            with self.subTest(view=view["id"]):
                self.assertEqual(throat["points"], [[0.0, -round(math.pi, 4)], [0.0, round(math.pi, 4)]])
                self.assertEqual(len([layer for layer in view["layers"] if layer["class"] == "infinity"]), 4)
                self.assertFalse(any(layer["class"] == "horizon" for layer in view["layers"]))
                self.assertEqual([s["view"] for s in view["slices"]], [moment])
        self.assertTrue(any(layer["class"] == "surface" for layer in views[1]["layers"]))

    def test_curvature_figure_plots_the_three_members(self):
        views = drawing("curvature")["views"]
        self.assertEqual([v["id"] for v in views], ["lobo", "sushkov", "finite_mass"])
        self.assertEqual([v["system"] for v in views], list(CHARTS))
        self.assertEqual(views[0]["curves"][0]["params"], {"w": -2.0, "l": 0.0, "r_0": 1.0, "r_1": 1.0})
        self.assertEqual({k: views[1]["curves"][0]["params"][k] for k in ("r_0", "q", "a")},
                         {"r_0": 1.0, "q": 2.0, "a": 1.5})
        self.assertAlmostEqual(views[1]["curves"][0]["params"]["C"], 16 * 3 ** 0.4 / 567, places=15)
        self.assertEqual(views[2]["curves"][0]["params"], {"w": -2.0, "r_0": 1.0})
        self.assertEqual([(v["x"]["from"], v["x"]["to"]) for v in views], [(1.0, 5.0), (1.0, 1.5), (1.0, 5.0)])

    def test_spacetime_diagrams_mark_each_moment_on_its_own_member(self):
        systems = drawing("diagrams")["systems"]
        self.assertEqual(sorted(systems), sorted(CHARTS))
        slices = {s: [x["view"] for x in v[0].get("slices", [])] for s, v in systems.items()}
        self.assertEqual(slices, {"power_law": ["lobo"], "constant_density": ["sushkov"],
                                  "finite_mass": ["finite_mass"]})
        for system, view in systems.items():
            with self.subTest(system=system):
                self.assertEqual([m["kind"] for m in view[0].get("markers", [])], ["grr"])
                self.assertEqual(view[0]["box"][0], 1)
        self.assertEqual(systems["constant_density"][0]["box"], [1, 1.5, -0.5, 0.5])


if __name__ == "__main__":
    unittest.main()
