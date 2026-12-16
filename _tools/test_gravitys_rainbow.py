"""Gravity's rainbow, Magueijo and Smolin, Class. Quantum Grav. 21, 1725 (2004), gr-qc/0305055:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_gravitys_rainbow.py

What its charts, texts and drawings state, held on the published files. Each chart's published metric is read
through the checker's own Reader and its curvature computed from the metric alone: the flat member is flat; the
Schwarzschild member is Ricci flat and is Schwarzschild's metric of radius r_s/g with t scaled by 1/f and lengths by
1/g, with a horizon of area 4 pi r_s^2/g^2; the Friedmann member's Einstein tensor is that of Magueijo and Smolin's
Friedmann equations at E; and a control fails for each. At f = g = 1 the charts are the live Minkowski,
Schwarzschild and Friedmann charts. E, f, g and E_P have one meaning on every chart; each convention says E is the
energy of the probe, a parameter of the chart, and which equations the chart solves; the history has its approved
shape and changes; the references follow first citation and the bibliography; the related spacetimes answer; and the
drawings are the three planes, the equatorial slice of the Schwarzschild member and its curvature figure, with no
conformal diagram. The tests that read the mathematics need sympy and are skipped where it is absent.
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
ME = "gravitys_rainbow"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
CHARTS = ("cartesian", "schwarzschild", "friedmann")


def load(metric_id):
    return json.loads((DATA / "metrics" / f"{metric_id}.json").read_text(encoding="utf-8"))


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
    """Each chart's published metric, its curvature, and its limits."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.vm = sp, vm

    def published(self, system, metric_id=ME):
        """The published metric as a sympy matrix with c = 1, its coordinates, and its parameters by their plain
        names, a free function of the chart among them as the function itself."""
        sp, vm = self.sp, self.vm
        c = chart(system, load(metric_id))
        declared = vm.DIMENSIONS[(metric_id, system)]
        reader = vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], vm.time_coordinates(declared, c["coords"]),
                           held=vm.HELD.get((metric_id, system), ()))
        index = {name: i for i, name in enumerate(c["coords"])}
        g = sp.zeros(4, 4)
        for e in c["metric_components"]:
            value = reader(e["value"])
            if reader.held:
                value = value.subs(reader.held).doit()
            i, j = index[e["indices"][0]], index[e["indices"][1]]
            g[i, j] = g[j, i] = value.subs(reader.c, 1)
        coords = [reader.symbol[name] for name in c["coords"]]
        params = {s.name: s for s in g.free_symbols if s not in coords}
        return g, coords, params

    def einstein_mixed(self, g, coords):
        """G^mu_nu of a metric, with the Ricci tensor contracted as R_mn = R^a_man."""
        sp = self.sp
        n = len(coords)
        inv = g.inv()
        gamma = [[[sp.simplify(sum(inv[a, d] * (sp.diff(g[d, b], coords[c]) + sp.diff(g[d, c], coords[b])
                                                 - sp.diff(g[b, c], coords[d])) for d in range(n)) / 2)
                   for c in range(n)] for b in range(n)] for a in range(n)]
        ricci = sp.zeros(n, n)
        for b in range(n):
            for c in range(n):
                ricci[b, c] = sp.simplify(sum(
                    sp.diff(gamma[a][b][c], coords[a]) - sp.diff(gamma[a][b][a], coords[c])
                    + sum(gamma[a][a][d] * gamma[d][b][c] - gamma[a][c][d] * gamma[d][b][a] for d in range(n))
                    for a in range(n)))
        scalar = sp.simplify(sum(inv[a, b] * ricci[a, b] for a in range(n) for b in range(n)))
        return sp.simplify(inv * ricci - scalar * sp.eye(n) / 2), ricci

    def test_the_flat_member_is_flat_for_every_f_and_g_and_a_control_is_not(self):
        sp = self.sp
        g, coords, params = self.published("cartesian")
        self.assertTrue(all(sp.diff(value, x) == 0 for value in g for x in coords), "constant components")
        f, gg = params["f"], params["g"]
        x = coords[1]
        control = sp.diag(-(1 + x ** 2) / f ** 2, 1 / gg ** 2, 1 / gg ** 2, 1 / gg ** 2)
        _, ricci = self.einstein_mixed(control, coords)
        self.assertNotEqual(ricci, sp.zeros(4, 4))

    def test_the_schwarzschild_member_solves_the_vacuum_equations_and_a_control_does_not(self):
        sp = self.sp
        g, coords, params = self.published("schwarzschild")
        _, ricci = self.einstein_mixed(g, coords)
        self.assertEqual(ricci, sp.zeros(4, 4))
        r, rs = coords[1], params["r_s"]
        control = g.copy()
        control[1, 1] = g[1, 1] / (1 - rs / r)
        _, ricci = self.einstein_mixed(control, coords)
        self.assertNotEqual(ricci, sp.zeros(4, 4))

    def test_the_schwarzschild_member_is_schwarzschild_of_radius_rs_over_g_and_its_horizon_area_depends_on_g(self):
        sp = self.sp
        g, coords, params = self.published("schwarzschild")
        f, gg, rs = params["f"], params["g"], params["r_s"]
        t, r = coords[0], coords[1]
        live, live_coords, live_params = self.published("spherical", "schwarzschild")
        T, R = live_coords[0], live_coords[1]
        # Schwarzschild's metric of radius r_s/g in T = t/f and R = r/g, pulled back to t and r.
        pulled = live.subs({live_params["r_s"]: rs / gg}).subs({T: t / f, R: r / gg})
        pulled = pulled.subs(dict(zip(live_coords[2:], coords[2:])))
        jacobian = sp.diag(1 / f, 1 / gg, 1, 1)
        self.assertEqual(sp.simplify(jacobian.T * pulled * jacobian - g), sp.zeros(4, 4))
        theta = coords[2]
        area = sp.integrate(sp.sqrt(sp.simplify(g[2, 2] * g[3, 3] / sp.sin(theta) ** 2)) * sp.sin(theta),
                            (theta, 0, sp.pi)) * 2 * sp.pi
        positive = {s: sp.Symbol(s.name, positive=True) for s in (rs, gg)}
        self.assertEqual(sp.simplify(area.subs(r, rs).subs(positive) - 4 * sp.pi * positive[rs] ** 2 / positive[gg] ** 2), 0)
        self.assertEqual(sp.simplify(g[0, 0].subs(r, rs)), 0, "the horizon at r = r_s for every E")

    def test_the_friedmann_member_solves_magueijo_and_smolins_friedmann_equations_and_a_control_does_not(self):
        sp = self.sp
        g, coords, params = self.published("friedmann")
        t = coords[0]
        a = next(iter(g.atoms(sp.core.function.AppliedUndef)))
        f, gg, k = params["f"], params["g"], params["k"]
        adot, addot = sp.diff(a, t), sp.diff(a, t, 2)
        einstein, _ = self.einstein_mixed(g, coords)
        self.assertEqual(sp.simplify(einstein[0, 0] + 3 * (f ** 2 * adot ** 2 + k * gg ** 2) / a ** 2), 0)
        for i in (1, 2, 3):
            self.assertEqual(sp.simplify(einstein[i, i] + (f ** 2 * (2 * a * addot + adot ** 2) + k * gg ** 2) / a ** 2), 0)
        self.assertEqual(sp.simplify(einstein - sp.diag(*[einstein[i, i] for i in range(4)])), sp.zeros(4, 4))
        self.assertNotEqual(sp.simplify(einstein[0, 0] + 3 * (adot ** 2 + k * gg ** 2) / a ** 2), 0,
                            "the control without f^2")

    def test_at_f_equal_to_g_equal_to_1_the_charts_are_the_live_minkowski_schwarzschild_and_friedmann_charts(self):
        sp = self.sp
        for system, live_id, live_system in (("cartesian", "minkowski", "cartesian"),
                                              ("schwarzschild", "schwarzschild", "spherical"),
                                              ("friedmann", "frw", "comoving_spherical")):
            g, coords, params = self.published(system)
            live, live_coords, _ = self.published(live_system, live_id)
            live = live.subs(dict(zip(live_coords, coords)))
            ones = g.subs({params["f"]: 1, params["g"]: 1})
            names = {s.name: s for s in ones.free_symbols | ones.atoms(sp.core.function.AppliedUndef)}
            live = live.xreplace({s: names.get(s.name, s) for s in live.free_symbols})
            live = live.xreplace({u: names.get(u.func.__name__, u) for u in live.atoms(sp.core.function.AppliedUndef)})
            self.assertEqual(sp.simplify(ones - live), sp.zeros(4, 4), system)


class Texts(unittest.TestCase):
    """The prose the page shows."""

    def test_the_name_is_gravitys_rainbow(self):
        self.assertEqual(METRIC["name"], "Gravity's Rainbow")
        self.assertEqual(METRIC["short_name"], "Gravity's Rainbow")

    def test_f_and_g_have_one_meaning_on_every_chart_and_E_P_one_in_the_shared_convention(self):
        for symbol in ("f", "g"):
            meanings = {p["description"] for c in METRIC["coordinates"] for p in c["parameters"] if p["symbol"] == symbol}
            self.assertEqual(len(meanings), 1, symbol)
            self.assertEqual(sum(p["symbol"] == symbol for c in METRIC["coordinates"] for p in c["parameters"]), 3)
        self.assertIn("Here $E_P$ is the Planck energy, and the rainbow functions $f$ and $g$ are functions of $E/E_P$",
                      METRIC["convention"])
        for c in METRIC["coordinates"]:
            self.assertNotIn("E_P", c["convention"])

    def test_each_convention_says_E_is_the_energy_of_the_probe_and_which_equations_its_chart_solves(self):
        probe = "The energy $E$ of the particle that probes the geometry is a parameter of the chart"
        solves = {
            "cartesian": "solves Magueijo and Smolin's field equations in vacuum with no cosmological constant.",
            "schwarzschild": "solves Magueijo and Smolin's field equations in vacuum with no cosmological constant, "
                             "which are Einstein's vacuum equations.",
            "friedmann": "solves Magueijo and Smolin's field equations, with Newton's constant and the cosmological "
                         "constant taken at $E$, when $a$ obeys their Friedmann equations at $E$.",
        }
        for system in CHARTS:
            convention = chart(system)["convention"]
            self.assertEqual(convention.count(probe), 1, system)
            self.assertTrue(convention.endswith(solves[system]), system)
            self.assertIn("with $t$ having dimensions of time", convention)
            self.assertNotIn("carrying", convention)

    def test_the_scalars(self):
        self.assertEqual((chart("cartesian")["ricci_scalar"], chart("cartesian")["kretschmann"]), ("R = 0", "K = 0"))
        self.assertEqual(chart("schwarzschild")["ricci_scalar"], "R = 0")
        self.assertEqual(chart("schwarzschild")["kretschmann"], "K = \\dfrac{12r_s^2\\,g^4}{r^6}")
        self.assertIn("6g^2\\,k", chart("friedmann")["ricci_scalar"])

    def test_history_is_six_paragraphs_with_the_approved_changes(self):
        history = METRIC["history"]
        paragraphs = history.split("¶")
        self.assertEqual([len(re.findall(r"\]\.", p)) for p in paragraphs], [5, 6, 4, 5, 4, 6])
        self.assertTrue(history.startswith("João Magueijo and Lee Smolin proposed in 2004"))
        for approved in (
                "\"quanta of different energies see different classical geometries\" [magueijo2004]",
                "Giovanni Amelino-Camelia built in 2001 and 2002",
                "Magueijo and Smolin added a dilatation to each boost in 2002",
                "In Magueijo and Smolin's cosmology of 2004",
                "Dagny Kimberly, Magueijo, and João Medeiros"):
            self.assertIn(approved, history)

    def test_references_follow_first_citation_and_are_in_the_bibliography(self):
        texts = [METRIC["history"]] + [e["text"] for e in METRIC["related"]] + [c["convention"] for c in METRIC["coordinates"]]
        order = []
        for text in texts:
            for key in cited(text):
                if key not in order:
                    order.append(key)
        self.assertEqual(METRIC["references"][:len(cited(METRIC["history"]))], cited(METRIC["history"]))
        self.assertEqual(set(METRIC["references"]), set(order))
        self.assertEqual(len(METRIC["references"]), 24)
        bib = (ROOT / "assets" / "data" / "references.bib").read_text(encoding="utf-8")
        for key in METRIC["references"]:
            self.assertEqual(len(re.findall(r"@\w+\{" + re.escape(key) + ",", bib)), 1, key)

    def test_every_related_spacetime_answers(self):
        answer = {"special_case": "generalisation", "family": "family"}
        self.assertEqual(sorted((e["id"], e["kind"]) for e in METRIC["related"]),
                         [("frw", "special_case"), ("lqc_bounce", "family"), ("minkowski", "special_case"),
                          ("schwarzschild", "special_case")])
        for entry in METRIC["related"]:
            back = [e for e in load(entry["id"])["related"] if e["id"] == ME]
            self.assertEqual([e["kind"] for e in back], [answer[entry["kind"]]], entry["id"])


class Drawings(unittest.TestCase):
    """What the drawings hold."""

    def drawn(self, kind):
        return json.loads((DATA / kind / f"{ME}.json").read_text(encoding="utf-8"))

    def test_one_plane_for_each_chart(self):
        diagrams = self.drawn("diagrams")
        views = {system: sorted(v["id"] for v in drawn) for system, drawn in diagrams["systems"].items()}
        self.assertEqual(views, {"cartesian": ["tx"], "schwarzschild": ["radial"], "friedmann": ["radial"]})

    def test_no_conformal_diagram_and_the_schwarzschild_members_embedding_and_curvature_views(self):
        self.assertFalse((DATA / "conformal" / f"{ME}.json").exists())
        self.assertEqual([v["id"] for v in self.drawn("embedding")["views"]], ["hole"])
        self.assertEqual([v["id"] for v in self.drawn("curvature")["views"]], ["hole"])


if __name__ == "__main__":
    unittest.main()
