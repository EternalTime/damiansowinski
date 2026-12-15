"""The two families of vanishing scalar curvature, Dadhich, Kar, Mukherjee and Visser's, gr-qc/0109069, and
Casadio, Fabbri and Mazzacurati's case I, gr-qc/0111072, with Bronnikov and Kim's charts, gr-qc/0212112:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_zero_scalar_curvature_wormholes.py

What its charts, texts and drawings state, held on the published files. Each chart's published metric and
Einstein tensor are read through the checker's own Reader and held at points to R = 0, to the stresses of the
two families, to the Kretschmann scalar on the throat and on the horizon, to the clocks of the two ends, and at
r_0 = 3r_s/4 to the published Schwarzschild metric; each constant to one meaning on every chart; the History
to stating the metrics; the references to first citation and the bibliography; the related spacetimes to
answering; and the drawings to the members, surfaces and moments they draw. The tests that read the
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
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
ME = "zero_scalar_curvature_wormholes"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
SPACE = ("space_areal", "space_isotropic", "space_throat", "space_compact")
LAPSE = ("lapse_areal", "lapse_throat")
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

    def published(self, system, metric=METRIC):
        """The chart's reader, its published metric and Einstein tensor with both indices down, and its
        published Kretschmann scalar, as sympy."""
        sp = self.sp
        c = chart(system, metric)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        n = len(c["coords"])
        index = {name: i for i, name in enumerate(c["coords"])}
        g, G = sp.zeros(n, n), sp.zeros(n, n)
        for e in c["metric_components"]:
            g[index[e["indices"][0]], index[e["indices"][1]]] = reader(e["value"])
        for e in c.get("einstein_tensor", {}).get("variants", {}).get("ll", {}).get("nonzero", []):
            G[index[e["indices"][0]], index[e["indices"][1]]] = reader(e["value"])
        K = reader(c["kretschmann"].removeprefix("K = ")) if "kretschmann" in c else None
        return c, reader, g, G, K

    def value(self, expr, at):
        return complex(self.sp.N(self.sp.sympify(expr).subs(at), 30))

    def test_every_chart_has_vanishing_scalar_curvature(self):
        for system in SPACE + LAPSE:
            with self.subTest(system=system):
                self.assertEqual(chart(system)["ricci_scalar"], "R = 0")

    def test_the_first_family_has_no_energy_density_and_dadhich_kar_mukherjee_and_visser_s_pressures(self):
        sp = self.sp
        for system, radius, at in (("space_areal", lambda x, rs: (x, sp.sqrt(1 - rs / x)), (sp.Rational(5, 2),)),
                                   ("space_throat", lambda x, rs: (x ** 2 + rs, x / sp.sqrt(x ** 2 + rs)),
                                    (sp.Rational(4, 5), -sp.Rational(1, 3))),
                                   ("space_compact", lambda x, rs: (rs / (1 - x ** 2), x),
                                    (sp.Rational(3, 5), -sp.Rational(1, 4)))):
            c, R, g, G, _ = self.published(system)
            x = R.symbol[c["coords"][1]]
            P = R.parameters
            for kappa, lam in ((sp.Rational(7, 5), -sp.Rational(3, 10)), (2, 1), (-2, 1)):
                for xv in at:
                    point = {P["r_s"]: 1, P["kappa"]: kappa, P["lambda"]: lam, x: xv, R.symbol["\\theta"]: THETA}
                    r, v = radius(x, P["r_s"])
                    N = P["kappa"] + P["lambda"] * v
                    with self.subTest(system=system, kappa=kappa, lam=lam, at=xv):
                        self.assertLess(abs(self.value(G[0, 0] / g[0, 0], point)), 1e-20)
                        want = -P["kappa"] * P["r_s"] / (r ** 3 * N)
                        self.assertAlmostEqual(self.value(G[1, 1] / g[1, 1], point).real, self.value(want, point).real,
                                               places=15)
                        self.assertAlmostEqual(self.value(G[2, 2] / g[2, 2], point).real,
                                               -self.value(want, point).real / 2, places=15)

    def test_the_kretschmann_scalar_on_the_throat_and_on_the_horizon(self):
        sp = self.sp
        for system, throat in (("space_isotropic", sp.Rational(1, 4)), ("space_throat", 0), ("space_compact", 0)):
            c, R, _, _, K = self.published(system)
            for kappa, lam in ((2, 1), (sp.Rational(1, 4), 1), (-3, 2)):
                at = {R.parameters["r_s"]: 1, R.parameters["kappa"]: kappa, R.parameters["lambda"]: lam,
                      R.symbol[c["coords"][1]]: throat}
                with self.subTest(system=system, kappa=kappa):
                    self.assertAlmostEqual(self.value(K, at).real, 6.0, places=12)
        c, R, _, _, K = self.published("lapse_areal")
        for r0 in (sp.Rational(7, 8), 1, sp.Rational(3, 2)):
            at = {R.parameters["r_s"]: 1, R.parameters["r_0"]: r0, R.symbol["r"]: 1}
            with self.subTest(r0=r0):
                self.assertAlmostEqual(self.value(K, at).real, float(8 * (40 * r0 ** 2 - 72 * r0 + 33)), places=10)

    def test_clocks_at_the_two_far_ends_run_as_kappa_plus_lambda_to_kappa_minus_lambda(self):
        c, R, g, _, _ = self.published("space_compact")
        P, v = R.parameters, R.symbol["v"]
        for kappa, lam in ((2, 1), (3, -1)):
            at = {P["r_s"]: 1, P["kappa"]: kappa, P["lambda"]: lam}
            with self.subTest(kappa=kappa, lam=lam):
                self.assertAlmostEqual(self.value(-g[0, 0], {**at, v: 1}).real, (kappa + lam) ** 2, places=12)
                self.assertAlmostEqual(self.value(-g[0, 0], {**at, v: -1}).real, (kappa - lam) ** 2, places=12)

    def test_at_r0_three_quarters_of_r_s_the_second_family_is_schwarzschild_s_metric(self):
        _, R, g, _, _ = self.published("lapse_areal")
        sch = json.loads((DATA / "metrics" / "schwarzschild.json").read_text(encoding="utf-8"))
        o = chart("spherical", sch)
        other = self.vm.Reader(o["coords"], [p["symbol"] for p in o["parameters"]], ())
        values = {tuple(e["indices"]): e["value"] for e in o["metric_components"]}
        for i, a in enumerate(o["coords"]):
            for rv in (3, 7):
                mine = g[i, i].subs({R.parameters["r_s"]: 2, R.parameters["r_0"]: self.sp.Rational(3, 2),
                                     R.symbol["r"]: rv, R.symbol["\\theta"]: THETA})
                there = other(values[(a, a)]).subs({other.parameters["r_s"]: 2, other.symbol["r"]: rv,
                                                    other.symbol["\\theta"]: THETA})
                with self.subTest(slot=a, r=rv):
                    self.assertAlmostEqual(float(mine), float(there), places=12)

    def test_the_second_family_s_stress_is_bronnikov_and_kim_s(self):
        sp = self.sp
        c, R, g, G, _ = self.published("lapse_throat")
        P, y = R.parameters, R.symbol["y"]
        for r0, yv in ((sp.Rational(3, 2), sp.Rational(1, 3)), (sp.Rational(7, 8), 2), (sp.Rational(9, 5), -1)):
            at = {P["r_s"]: 1, P["r_0"]: r0, y: yv, R.symbol["\\theta"]: THETA}
            r = yv ** 2 + r0
            q, w = 4 * r0 - 3, 4 * r - 3
            with self.subTest(r0=r0, y=yv):
                self.assertAlmostEqual(self.value(G[0, 0] / g[0, 0], at).real, float(-q / (r ** 2 * w ** 2)), places=14)
                self.assertAlmostEqual(self.value(G[1, 1] / g[1, 1], at).real, float(-q / (r ** 2 * w)), places=14)
                self.assertAlmostEqual(self.value(G[2, 2] / g[2, 2], at).real,
                                       float((2 * r - 1) * q / (r ** 2 * w ** 2)), places=14)


class Texts(unittest.TestCase):
    """The History states the metrics, each constant has one meaning, and every citation is held."""

    def test_history_states_both_families(self):
        history = METRIC["history"]
        for formula in ("$g_{tt} = -(\\kappa + \\lambda\\sqrt{1 - r_s/r})^2$",
                        "$g_{rr} = (1 - 3r_s/(4r))/((1 - r_s/r)(1 - r_0/r))$", "$r_0 = 3r_s/4$",
                        "$|\\kappa + \\lambda|$ to $|\\kappa - \\lambda|$", "$0 < |\\kappa| < |\\lambda|$", "$r_0 > r_s$"):
            with self.subTest(formula=formula):
                self.assertIn(formula, history)
        self.assertEqual(len(history.split("¶")), 6)

    def test_each_constant_has_one_meaning_and_each_convention_names_its_family(self):
        meanings = {}
        for c in METRIC["coordinates"]:
            family = "space" if c["id"] in SPACE else "lapse"
            phrase = "the family with Schwarzschild's space" if family == "space" else \
                "the family with Schwarzschild's $g_{tt}$"
            with self.subTest(system=c["id"]):
                self.assertIn(phrase, c["convention"])
                self.assertIn("$t$ having dimensions of time", c["convention"])
            for p in c["parameters"]:
                key = (p["symbol"], family if p["symbol"] == "r_s" else None)
                meanings.setdefault(key, set()).add(p["description"])
        for key, texts in meanings.items():
            if key[0].startswith("r = "):
                continue
            with self.subTest(symbol=key):
                self.assertEqual(len(texts), 1)
        for family in ("space", "lapse"):
            (text,) = meanings[("r_s", family)]
            self.assertTrue(text.startswith("Schwarzschild radius of Schwarzschild's metric"))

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
        answer = {"special_case": "generalisation", "generalisation": "special_case", "family": "family"}
        self.assertEqual(len(METRIC["related"]), 14)
        for entry in METRIC["related"]:
            other = json.loads((DATA / "metrics" / f"{entry['id']}.json").read_text(encoding="utf-8"))
            back = [e for e in other["related"] if e["id"] == ME]
            with self.subTest(other=entry["id"]):
                self.assertEqual(len(back), 1)
                self.assertEqual(back[0]["kind"], answer[entry["kind"]])
                for key in cited(back[0]["text"]):
                    self.assertIn(key, other["references"])


class Drawings(unittest.TestCase):
    """The drawings at r_s = 1: the wormholes kappa = 2, lambda = 1 and r_0 = 3/2, the member kappa = -1/2,
    lambda = 1 and the black hole r_0 = 7/8."""

    def test_embedding_draws_flamm_s_paraboloid_and_the_second_family_s_wormhole(self):
        views = drawing("embedding")["views"]
        self.assertEqual([v["id"] for v in views], ["space", "lapse"])
        for view, throat in zip(views, (1.0, 1.5)):
            (piece,) = view["surfaces"][0]["pieces"]
            points = piece["points"]
            z0 = min(points, key=lambda p: abs(p[0]))[2]
            for x, rho, z in points:
                with self.subTest(view=view["id"], x=x):
                    self.assertAlmostEqual(rho, x * x + throat, places=5)
                    if view["id"] == "space":
                        self.assertAlmostEqual(z - z0, 2 * x, places=2)
            self.assertAlmostEqual(points[0][1], points[-1][1], places=5)
            self.assertAlmostEqual(z0 - points[0][2], points[-1][2] - z0, places=2)

    def test_conformal_views_are_the_wormholes_diamonds_and_the_black_hole_s_tower(self):
        views = drawing("conformal")["views"]
        self.assertEqual([v["id"] for v in views],
                         ["space_throat", "space_isotropic", "space_compact", "lapse_throat", "hole"])
        for view in views[:4]:
            (throat,) = [layer for layer in view["layers"] if layer["class"] == "throat"]
            with self.subTest(view=view["id"]):
                self.assertEqual(throat["points"], [[0.0, -round(math.pi, 4)], [0.0, round(math.pi, 4)]])
                self.assertEqual(len([layer for layer in view["layers"] if layer["class"] == "infinity"]), 4)
                self.assertEqual([s["view"] for s in view["slices"]], ["lapse" if view["id"] == "lapse_throat" else "space"])
        hole = views[4]
        self.assertEqual(hole["system"], "lapse_areal")
        self.assertTrue(any(layer["class"] == "horizon" for layer in hole["layers"]))
        self.assertFalse(hole.get("slices"))

    def test_curvature_figure_plots_the_four_members(self):
        views = drawing("curvature")["views"]
        self.assertEqual([v["id"] for v in views], ["space", "naked", "lapse_wormhole", "lapse_hole"])
        self.assertEqual([v["system"] for v in views], ["space_throat", "space_areal", "lapse_throat", "lapse_areal"])
        for view in views:
            with self.subTest(view=view["id"]):
                self.assertEqual([p["id"] for p in view["panels"]], ["K"])
                self.assertIn("The Ricci scalar is zero.", view["caption"][0])
        self.assertEqual({c["params"]["kappa"] for c in views[1]["curves"]}, {-0.5})
        self.assertEqual({c["params"]["r_0"] for c in views[3]["curves"]}, {0.875})

    def test_spacetime_diagrams_mark_each_moment_on_its_own_member_alone(self):
        systems = drawing("diagrams")["systems"]
        self.assertEqual(sorted(systems), sorted(SPACE + LAPSE))
        slices = {s: [x["view"] for x in v[0].get("slices", [])] for s, v in systems.items()}
        self.assertEqual(slices, {"space_areal": [], "space_isotropic": ["space"], "space_throat": ["space"],
                                  "space_compact": ["space"], "lapse_areal": [], "lapse_throat": ["lapse"]})
        kinds = {s: [m["kind"] for m in v[0].get("markers", [])] for s, v in systems.items()}
        self.assertEqual(kinds["space_areal"], ["singular"])
        self.assertEqual(kinds["lapse_areal"], ["grr"])
        for system in ("space_isotropic", "space_throat", "space_compact", "lapse_throat"):
            self.assertEqual(kinds[system], ["throat"])


if __name__ == "__main__":
    unittest.main()
