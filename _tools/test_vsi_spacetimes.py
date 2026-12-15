"""The spacetimes whose curvature invariants all vanish, Pravda, Pravdova, Coley and Milson, gr-qc/0209024:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_vsi_spacetimes.py

What its charts, texts and drawings state, held on the published files. Each chart's published metric is read
through the checker's own Reader and held at points, by vsi_spacetimes.check, to rays d_v that are null,
geodesic and free of expansion, shear and twist, to no component of the Riemann tensor of boost weight zero or
more, to a Weyl tensor of type III, to R = 0 and K = 0, and to the source each chart states; each of epsilon, H,
W_1, W_2, H_0 and H_1 to one meaning on every chart; each convention to naming its members; the references to
first citation and the bibliography; the related spacetimes to answering; and the drawings to one plane per
chart, with no conformal diagram, embedding diagram or curvature figure. The tests that read the mathematics
need sympy and are skipped where it is absent.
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
ME = "vsi_spacetimes"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
CHARTS = ("canonical_recurrent", "canonical_general", "petrov", "fuster_van_holten")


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
    """Each chart's published values at points."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        import vsi_spacetimes
        cls.sp, cls.vm, cls.vsi = sp, vm, vsi_spacetimes

    def published(self, system):
        """The chart's reader and its published metric, as sympy."""
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        n = len(c["coords"])
        index = {name: i for i, name in enumerate(c["coords"])}
        g = self.sp.zeros(n, n)
        for e in c["metric_components"]:
            g[index[e["indices"][0]], index[e["indices"][1]]] = reader(e["value"])
        return c, reader, g

    def test_every_chart_publishes_vanishing_scalars(self):
        for system in CHARTS:
            with self.subTest(system=system):
                self.assertEqual(chart(system)["ricci_scalar"], "R = 0")
                self.assertEqual(chart(system)["kretschmann"], "K = 0")

    def test_every_published_chart_meets_the_theorem_and_its_source(self):
        """The published metric, rebuilt, passes the derivation's own check: Kundt rays, no curvature of boost
        weight zero or more, type III, R = K = 0, and each chart's field equations."""
        vm = self.vm
        for system in CHARTS:
            with self.subTest(system=system):
                c, reader, g = self.published(system)

                class Built:
                    pass
                built = Built()
                built.symbols = [reader.symbol[name] for name in c["coords"]]
                built.reader = reader
                built.geo = vm.Geometry(g, built.symbols, 300)
                self.vsi.check(built, system)

    def test_fuster_and_van_holten_s_ricci_tensor_is_the_yang_mills_energy(self):
        c, reader, _ = self.published("fuster_van_holten")
        nonzero = c["ricci_tensor"]["variants"]["ll"]["nonzero"]
        self.assertEqual([e["indices"] for e in nonzero], [["u", "u"]])
        P = reader.parameters
        self.assertEqual(self.sp.simplify(reader(nonzero[0]["value"]) - 2 * (P["sigma"] - P["g"] ** 2)), 0)

    def test_petrov_s_chart_is_a_vacuum(self):
        self.assertEqual(chart("petrov")["ricci_tensor"]["variants"]["ll"]["nonzero"], [])

    def test_each_profile_is_the_history_s_at_its_epsilon(self):
        sp = self.sp
        for system, eps in (("canonical_recurrent", 0), ("canonical_general", 1)):
            with self.subTest(system=system):
                c, reader, g = self.published(system)
                u, v, x, y = (reader.symbol[n] for n in c["coords"])
                P = reader.parameters
                H = eps * v ** 2 / (2 * x ** 2) + v * P["H_1"] + P["H_0"]
                self.assertEqual(sp.simplify(g[0, 0] - 2 * H), 0)
                self.assertEqual(sp.simplify(g[0, 2] + 2 * eps * v / x), 0)
                self.assertEqual(sp.simplify(g[0, 3] - P["W_2"]), 0)


class Texts(unittest.TestCase):
    """The History states the line element, each symbol has one meaning, and every citation is held."""

    def test_history_states_the_line_element_and_petrov_s_metric(self):
        history = METRIC["history"]
        for formula in ("$W_1 = -2\\epsilon v/x$", "$H = \\epsilon v^2/(2x^2) + vH_1 + H_0$",
                        "$$ds^2 = 2\\,du\\left(dv + H\\,du + W_1\\,dx + W_2\\,dy\\right) + dx^2 + dy^2,$$",
                        "e^x\\left(dx^2 + e^{-2u}\\,dy^2\\right)"):
            with self.subTest(formula=formula):
                self.assertIn(formula, history)
        self.assertNotIn("H^{(", history)
        self.assertEqual(len(history.split("¶")), 6)

    def test_each_symbol_has_one_meaning_and_each_convention_names_its_members(self):
        meanings = {}
        for c in METRIC["coordinates"]:
            for p in c["parameters"]:
                name = p["symbol"].split("=")[0].strip()
                if name in ("W_2", "H_1", "H_0"):
                    meanings.setdefault(name, set()).add((p["symbol"], p["description"]))
        for name, seen in meanings.items():
            with self.subTest(symbol=name):
                self.assertEqual(len(seen), 1)
        members = {"canonical_recurrent": ("every member with $\\epsilon = 0$", "pp-waves"),
                   "canonical_general": ("every member with $\\epsilon = 1$", "Kundt's waves", "Koutras-McIntosh"),
                   "petrov": ("vacuum member of type III with $\\epsilon = 0$",),
                   "fuster_van_holten": ("members with $\\epsilon = 1$", "Kundt's waves")}
        for system, phrases in members.items():
            for phrase in phrases:
                with self.subTest(system=system, phrase=phrase):
                    self.assertIn(phrase, chart(system)["convention"])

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
    """One plane of u and v per chart, and no conformal diagram, embedding diagram or curvature figure."""

    def test_one_plane_of_u_and_v_per_chart_in_shape_and_short(self):
        import view_text
        diagrams = json.loads((DATA / "diagrams" / f"{ME}.json").read_text(encoding="utf-8"))
        self.assertEqual(sorted(diagrams["systems"]), sorted(CHARTS))
        for system, views in diagrams["systems"].items():
            with self.subTest(system=system):
                self.assertEqual(len(views), 1)
                view = views[0]
                self.assertEqual(view["plane"], ["u", "v"])
                x0, x1, y0, y1 = view["box"]
                self.assertTrue(0.5 <= (x1 - x0) / (y1 - y0) <= 2.0)
                self.assertLessEqual(view_text.length(view), 400)
                self.assertTrue(view["caption"][0].startswith("The plane of $u$ and $v$"))

    def test_no_conformal_diagram_embedding_diagram_or_curvature_figure(self):
        for kind in ("conformal", "embedding", "curvature"):
            with self.subTest(kind=kind):
                self.assertFalse((DATA / kind / f"{ME}.json").exists())
        import build_mfs_data
        self.assertIn(ME, build_mfs_data.WITHOUT_EMBEDDING)


if __name__ == "__main__":
    unittest.main()
