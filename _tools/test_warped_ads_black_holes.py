"""The black holes of warped anti-de Sitter space, Anninos, Li, Padi, Song and Strominger, arXiv 0807.3040:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_warped_ads_black_holes.py

What its charts, texts and drawings state, held on the published files. Each chart's published metric is read
through the checker's own Reader and held, by warped_ads_black_holes.check, to its field equations with the
orientation its convention states and a control that fails, to the curvature scalars of warped anti-de Sitter
space, to its horizons and its closed timelike circles, and Bouchareb and Clement's chart to Anninos and
coauthors' through their (C.5)-(C.9); the Schwarzschild chart at nu = 1 to the BTZ black hole in a rotating frame
through Chen and Xu's map; the scalars to the live vuorio_warped_ads page; nu, ell, mu, G and r_+- to one meaning
on every chart; each convention to its theory, its sign of nu^2 - 1 and its closed timelike curves; the
references to first citation and the bibliography; the related spacetimes to answering; and the drawings to one
plane per chart, the embedding diagram through the throat, and no conformal diagram or curvature figure. The tests
that read the mathematics need sympy and are skipped where it is absent.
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
ME = "warped_ads_black_holes"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
CHARTS = ("schwarzschild", "bouchareb_clement", "self_dual", "null_warped", "godel")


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
        import warped_ads_black_holes
        cls.sp, cls.vm, cls.wab = sp, vm, warped_ads_black_holes

    def published(self, system, metric=METRIC):
        c = chart(system, metric)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        n = len(c["coords"])
        index = {name: i for i, name in enumerate(c["coords"])}
        g = self.sp.zeros(n, n)
        for e in c["metric_components"]:
            g[index[e["indices"][0]], index[e["indices"][1]]] = reader(e["value"])
        return c, reader, g

    def test_every_published_chart_meets_its_field_equations_horizons_and_closed_timelike_circles(self):
        for system in CHARTS:
            with self.subTest(system=system):
                c, reader, g = self.published(system)

                class Built:
                    pass
                built = Built()
                built.symbols = [reader.symbol[name] for name in c["coords"]]
                built.reader = reader
                built.geo = self.vm.Geometry(g, built.symbols, 300)
                self.wab.check(built, system)

    def test_every_chart_publishes_the_scalars_of_the_vuorio_page_at_omega_nu_over_ell(self):
        """R and K of each chart equal those of the live cylindrical chart of vuorio_warped_ads at Omega = nu/ell
        and m^2 = (nu^2 + 3)/ell^2, and the null warped hole's equal them at nu = 1."""
        sp = self.sp
        vuorio = json.loads((DATA / "metrics" / "vuorio_warped_ads.json").read_text(encoding="utf-8"))
        vc = chart("cylindrical", vuorio)
        vr = self.vm.Reader(vc["coords"], [p["symbol"] for p in vc["parameters"]], ())
        for system in CHARTS:
            c, reader, _ = self.published(system)
            nu = reader.parameters.get("nu", sp.Integer(1))
            ell = reader.parameters["ell"]
            at = {vr.parameters["Omega"]: nu / ell, vr.parameters["m"]: sp.sqrt(nu ** 2 + 3) / ell}
            for field, lead in (("ricci_scalar", "R = "), ("kretschmann", "K = ")):
                with self.subTest(system=system, field=field):
                    ours = reader(c[field].removeprefix(lead))
                    theirs = vr(vc[field].removeprefix(lead)).subs(at)
                    self.assertEqual(sp.simplify(ours.subs({reader.parameters["ell"]: 1}) - theirs.subs(
                        {vr.parameters["Omega"]: nu, vr.parameters["m"]: sp.sqrt(nu ** 2 + 3)}).subs(ell, 1)), 0)
        for system in CHARTS:
            with self.subTest(system=system):
                self.assertEqual(chart(system)["ricci_scalar"], "R = -\\dfrac{6}{\\ell^2}")

    def test_at_nu_equal_one_the_schwarzschild_chart_is_the_btz_black_hole_in_a_rotating_frame(self):
        """Chen and Xu's map: t = (rho_+ - rho_-) tau/l in units of l, theta = phi - tau/l and
        r = rho^2/(rho_+ - rho_-), with rho_+- = sqrt(r_+-)(sqrt(r_+) - sqrt(r_-)), carries the published chart at
        nu = 1 onto the BTZ black hole of radius l rho and horizons l rho_+-, exactly."""
        sp = self.sp
        c, reader, g = self.published("schwarzschild")
        T, r, th = (reader.symbol[n] for n in c["coords"])
        P = reader.parameters
        tau, rho, phi = sp.symbols("tau rho phi", real=True)
        for ell, rp, rm in ((1, 4, 1), (sp.Rational(3, 2), 9, 4)):
            ell, rp, rm = sp.sympify(ell), sp.sympify(rp), sp.sympify(rm)
            Rp, Rm = sp.sqrt(rp) * (sp.sqrt(rp) - sp.sqrt(rm)), sp.sqrt(rm) * (sp.sqrt(rp) - sp.sqrt(rm))
            image = [(Rp - Rm) * tau, rho ** 2 / (Rp - Rm), phi - tau / ell]
            J = sp.Matrix(3, 3, lambda i, j: sp.diff(image[i], (tau, rho, phi)[j]))
            here = g.subs({P["nu"]: 1, P["ell"]: ell, P["r_+"]: rp, P["r_-"]: rm}).subs(
                dict(zip((T, r, th), image)), simultaneous=True)
            pulled = sp.simplify(J.T * here * J)
            rB, RpB, RmB = ell * rho, ell * Rp, ell * Rm
            N2 = (rB ** 2 - RpB ** 2) * (rB ** 2 - RmB ** 2) / (ell ** 2 * rB ** 2)
            shift = -RpB * RmB / (ell * rB ** 2)
            btz = sp.Matrix([[-N2 + rB ** 2 * shift ** 2, 0, rB ** 2 * shift], [0, ell ** 2 / N2, 0],
                             [rB ** 2 * shift, 0, rB ** 2]])
            with self.subTest(ell=ell, rp=rp, rm=rm):
                self.assertEqual(sp.simplify(pulled - btz), sp.zeros(3, 3))


class Texts(unittest.TestCase):
    """One meaning per symbol, each convention's theory, sign and closed timelike curves, and every citation."""

    def test_nu_ell_g_and_the_horizons_have_one_meaning_on_every_chart(self):
        meanings = {}
        for c in METRIC["coordinates"]:
            for p in c["parameters"]:
                meanings.setdefault(p["symbol"], set()).add(p["description"])
        for symbol in ("\\nu", "\\ell", "G", "r_+", "r_-"):
            with self.subTest(symbol=symbol):
                self.assertEqual(len(meanings[symbol]), 1)
        self.assertIn("$\\nu = \\mu\\ell/3$", next(iter(meanings["\\nu"])))
        self.assertIn("$\\Lambda = -1/\\ell^2$", next(iter(meanings["\\ell"])))
        self.assertNotIn("\\mu", meanings)
        holders = {s: [c["id"] for c in METRIC["coordinates"] if any(p["symbol"] == s for p in c["parameters"])]
                   for s in ("r_+", "r_-", "G")}
        self.assertEqual(holders, {"r_+": ["schwarzschild"], "r_-": ["schwarzschild"], "G": ["godel"]})

    def test_each_convention_names_its_theory_its_sign_and_its_closed_timelike_curves(self):
        expected = {"schwarzschild": ("topologically massive gravity", "every sign of $\\nu^2 - 1$"),
                    "bouchareb_clement": ("topologically massive gravity", "It covers $\\nu^2 > 1$"),
                    "self_dual": ("topologically massive gravity", "It covers $\\nu^2 > 1$"),
                    "null_warped": ("topologically massive gravity at $\\nu = 1$", "It covers $\\nu^2 = 1$ alone"),
                    "godel": ("Einstein-Maxwell-Chern-Simons theory", "It covers $\\nu^2 < 1$")}
        for system, phrases in expected.items():
            convention = chart(system)["convention"]
            for phrase in phrases + ("closed timelike curves", "having dimensions of time", "1/\\sqrt{-g}"):
                with self.subTest(system=system, phrase=phrase):
                    self.assertIn(phrase, convention)
            with self.subTest(system=system):
                self.assertNotIn("carry", convention)

    def test_history_is_six_paragraphs_of_six_sentences_with_the_approved_changes(self):
        history = METRIC["history"]
        self.assertEqual(len(history.split("¶")), 6)
        self.assertIn("in a preprint of 2008, printed in 2009,", history)
        fifth = history.split("¶")[4]
        self.assertEqual(fifth.count("in 2009"), 1)
        self.assertIn("Clément wrote down the same year", fifth)
        self.assertIn("built that year", fifth)

    def test_references_follow_first_citation_and_are_in_the_bibliography(self):
        keys = cited(METRIC["history"])
        self.assertEqual(METRIC["references"][:len(keys)], keys)
        rest = []
        for text in [c["convention"] for c in METRIC["coordinates"]] + [
                p["description"] for c in METRIC["coordinates"] for p in c["parameters"]] + [
                e["text"] for e in METRIC["related"]]:
            for key in cited(text):
                self.assertIn(key, METRIC["references"])
                if key not in keys and key not in rest:
                    rest.append(key)
        self.assertEqual(METRIC["references"][len(keys):], rest)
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
    """One plane of t and the radius per chart, the throat of the embedding diagram, and no conformal diagram
    or curvature figure."""

    def test_one_plane_per_chart_with_the_angle_divided_out_in_shape_and_short(self):
        import view_text
        diagrams = json.loads((DATA / "diagrams" / f"{ME}.json").read_text(encoding="utf-8"))
        self.assertEqual(sorted(diagrams["systems"]), sorted(CHARTS))
        for system, views in diagrams["systems"].items():
            with self.subTest(system=system):
                self.assertEqual(len(views), 1)
                view = views[0]
                x0, x1, y0, y1 = view["box"]
                self.assertTrue(0.5 <= (x1 - x0) / (y1 - y0) <= 2.0)
                self.assertLessEqual(view_text.length(view), 400)
                self.assertTrue(view["caption"][0].startswith("The plane of $t$ and"))
                self.assertIn("divided out", view["caption"][0])

    def test_the_embedding_diagram_is_the_throat_and_nothing_else_is_drawn(self):
        import view_text
        embedding = json.loads((DATA / "embedding" / f"{ME}.json").read_text(encoding="utf-8"))
        self.assertEqual([v["id"] for v in embedding["views"]], ["throat"])
        self.assertLessEqual(view_text.length(embedding["views"][0]), 400)
        for kind in ("conformal", "curvature"):
            with self.subTest(kind=kind):
                self.assertFalse((DATA / kind / f"{ME}.json").exists())


if __name__ == "__main__":
    unittest.main()
