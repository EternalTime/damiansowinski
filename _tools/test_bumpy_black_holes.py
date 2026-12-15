"""The bumpy black holes, Collins and Hughes, Phys. Rev. D 69, 124022 (2004), gr-qc/0402063, and Glampedakis and
Babak, Class. Quantum Grav. 23, 4167 (2006), gr-qc/0510057:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_bumpy_black_holes.py

What its charts, texts and drawings state, held on the published files. Each chart's published metric is read
through the checker's own Reader, its held distances written out, and its Ricci tensor is computed at a point in
fifty digits from derivatives of the metric alone: Collins and Hughes's falls as mu^2, so the vacuum equations hold
to first order in mu and not to second, and the quasi-Kerr metric's as lambda^3 with a = lambda and
epsilon = lambda^2, so they hold through second order and not to third; a control that drops the part of each
departure the field equations tie to the rest misses at the order the chart keeps. At mu = 0 the first chart is
Schwarzschild's, and at epsilon = 0 the second is Kerr's. m, a, mu, b and epsilon have one meaning on every chart;
each convention names the order to which its chart solves the vacuum equations, and each scalar keeps its small
parameter as a letter; the history has its approved shape and changes; the references follow first citation and
the bibliography; the related spacetimes answer; and the drawings are the planes, the two equatorial slices and the
curvature figure bumpy_black_holes.md names, with no conformal diagram. The tests that read the mathematics need
sympy and mpmath and are skipped where they are absent.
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
ME = "bumpy_black_holes"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
CHARTS = ("point_masses", "quasi_kerr")
DIGITS = 50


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
    """Each chart's published metric, its Ricci tensor at a point, and its limits."""

    @classmethod
    def setUpClass(cls):
        import mpmath
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.mp, cls.vm = sp, mpmath, vm
        mpmath.mp.dps = DIGITS + 10

    def published(self, system):
        """The published metric as a sympy matrix in t, r, theta and phi with c = 1, every held name written out,
        and the parameters by their plain names."""
        sp, vm = self.sp, self.vm
        c = chart(system)
        declared = vm.DIMENSIONS[(ME, system)]
        reader = vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], vm.time_coordinates(declared, c["coords"]),
                           held=vm.HELD.get((ME, system), ()))
        index = {name: i for i, name in enumerate(c["coords"])}
        g = sp.zeros(4, 4)
        for e in c["metric_components"]:
            value = reader(e["value"])
            if reader.held:
                value = value.subs(reader.held).doit()
            i, j = index[e["indices"][0]], index[e["indices"][1]]
            g[i, j] = g[j, i] = value.subs(reader.c, 1)
        coords = [reader.symbol[name] for name in c["coords"]]
        params = {name: s for name, s in reader.parameters.items() if isinstance(s, sp.Symbol)}
        return g, coords, params

    def ricci(self, g, coords, at):
        """max |R_ab| at the point `at`, a map of every coordinate and parameter to a number, from the first and
        second derivatives of the metric in r and theta, on which every chart's metric depends alone."""
        sp, mp = self.sp, self.mp
        t, r, th, ph = coords
        moving = (r, th)
        n = 4

        def num(e):
            return mp.mpf(str(sp.N(e.xreplace(at), DIGITS + 10))) if e != 0 else mp.mpf(0)
        g0 = mp.matrix(n, n)
        dg = [[[mp.mpf(0)] * n for _ in range(n)] for _ in range(n)]
        ddg = [[[[mp.mpf(0)] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
        for a in range(n):
            for b in range(a, n):
                e = g[a, b]
                g0[a, b] = g0[b, a] = num(e)
                if e == 0:
                    continue
                for x in moving:
                    c = coords.index(x)
                    d1 = sp.diff(e, x)
                    dg[a][b][c] = dg[b][a][c] = num(d1)
                    for y in moving:
                        d = coords.index(y)
                        ddg[a][b][c][d] = ddg[b][a][c][d] = num(sp.diff(d1, y))
        gi = g0 ** -1
        rng = range(n)
        gam = [[[sum(gi[a, e] * (dg[e][b][c] + dg[e][c][b] - dg[b][c][e]) for e in rng) / 2 for c in rng] for b in rng]
               for a in rng]
        dgi = [[[-sum(gi[a, p] * dg[p][q][d] * gi[q, e] for p in rng for q in rng) for d in rng] for e in rng] for a in rng]
        dgam = [[[[sum(dgi[a][e][d] * (dg[e][b][c] + dg[e][c][b] - dg[b][c][e])
                       + gi[a, e] * (ddg[e][b][c][d] + ddg[e][c][b][d] - ddg[b][c][e][d]) for e in rng) / 2
                   for d in rng] for c in rng] for b in rng] for a in rng]
        worst = mp.mpf(0)
        for b in rng:
            for c in rng:
                value = sum(dgam[a][b][c][a] - dgam[a][b][a][c]
                            + sum(gam[a][a][e] * gam[e][b][c] - gam[a][c][e] * gam[e][b][a] for e in rng) for a in rng)
                worst = max(worst, abs(value))
        return worst

    def test_point_masses_solve_the_vacuum_equations_to_first_order_in_mu_and_not_to_second(self):
        sp = self.sp
        g, coords, params = self.published("point_masses")
        t, r, th, ph = coords
        mu = params["mu"]
        base = {params["m"]: sp.Integer(1), params["b"]: sp.Rational(5, 2), t: sp.Integer(0), ph: sp.Integer(0),
                r: sp.Rational(31, 10), th: sp.Rational(7, 10)}
        control = g.copy()
        for i in (1, 2):
            control[i, i] = g[i, i].subs(mu, 0)
        small, double = ({**base, mu: sp.Rational(k, 1000)} for k in (1, 2))
        chart_ratio = self.ricci(g, coords, double) / self.ricci(g, coords, small)
        self.assertLess(abs(chart_ratio - 4), 0.1, "the residue falls as mu^2")
        control_ratio = self.ricci(control, coords, double) / self.ricci(control, coords, small)
        self.assertLess(abs(control_ratio - 2), 0.1, "the control misses at first order in mu")
        self.assertGreater(self.ricci(control, coords, small) / self.ricci(g, coords, small), 100)

    def test_quasi_kerr_solves_the_vacuum_equations_through_second_order_and_not_to_third(self):
        sp = self.sp
        g, coords, params = self.published("quasi_kerr")
        t, r, th, ph = coords
        a, eps = params["a"], params["epsilon"]
        base = {params["m"]: sp.Integer(1), t: sp.Integer(0), ph: sp.Integer(0), r: sp.Rational(43, 10),
                th: sp.Rational(3, 5)}
        control = g.copy()
        control[0, 0] = g[0, 0].subs(eps, -eps)
        small, double = ({**base, a: sp.Rational(k, 100), eps: sp.Rational(k, 100) ** 2} for k in (1, 2))
        chart_ratio = self.ricci(g, coords, double) / self.ricci(g, coords, small)
        self.assertLess(abs(chart_ratio - 8), 0.4, "the residue falls as lambda^3, the order of epsilon a")
        control_ratio = self.ricci(control, coords, double) / self.ricci(control, coords, small)
        self.assertLess(abs(control_ratio - 4), 0.2, "the control misses at the order of epsilon")

    def test_the_limits_are_schwarzschild_and_kerr(self):
        sp = self.sp
        g, coords, params = self.published("point_masses")
        t, r, th, ph = coords
        m = params["m"]
        f = 1 - 2 * m / r
        schwarzschild = sp.diag(-f, 1 / f, r ** 2, r ** 2 * sp.sin(th) ** 2)
        self.assertEqual(sp.simplify(g.subs(params["mu"], 0) - schwarzschild), sp.zeros(4, 4))
        g, coords, params = self.published("quasi_kerr")
        t, r, th, ph = coords
        m, a = params["m"], params["a"]
        sigma, delta = r ** 2 + a ** 2 * sp.cos(th) ** 2, r ** 2 - 2 * m * r + a ** 2
        kerr = sp.zeros(4, 4)
        kerr[0, 0] = -(1 - 2 * m * r / sigma)
        kerr[0, 3] = kerr[3, 0] = -2 * a * m * r * sp.sin(th) ** 2 / sigma
        kerr[1, 1], kerr[2, 2] = sigma / delta, sigma
        kerr[3, 3] = (r ** 2 + a ** 2 + 2 * a ** 2 * m * r * sp.sin(th) ** 2 / sigma) * sp.sin(th) ** 2
        self.assertEqual(sp.simplify(g.subs(params["epsilon"], 0) - kerr), sp.zeros(4, 4))


class Texts(unittest.TestCase):
    """The prose the page shows."""

    def test_the_name_is_bumpy_black_holes(self):
        self.assertEqual(METRIC["name"], "Bumpy Black Holes")
        self.assertEqual(METRIC["short_name"], "Bumpy Black Holes")

    def test_m_a_mu_b_and_epsilon_have_one_meaning_on_every_chart(self):
        for symbol in ("m", "a", "\\mu", "b", "\\epsilon"):
            meanings = {p["description"] for c in METRIC["coordinates"] for p in c["parameters"] if p["symbol"] == symbol}
            self.assertEqual(len(meanings), 1, symbol)

    def test_each_convention_names_the_order_to_which_its_chart_solves_the_vacuum_equations(self):
        first = chart("point_masses")["convention"]
        self.assertIn("count $\\mu$ as first order", first)
        self.assertIn("solves the vacuum field equations of general relativity to first order in $\\mu$", first)
        second = chart("quasi_kerr")["convention"]
        self.assertIn("count $a$ as first order and $\\epsilon$ as second", second)
        self.assertIn("solves the vacuum field equations of general relativity through second order", second)
        for system in CHARTS:
            self.assertIn("with $t$ having dimensions of time", chart(system)["convention"])

    def test_each_scalar_keeps_its_small_parameter_as_a_letter(self):
        for system in CHARTS:
            self.assertEqual(chart(system)["ricci_scalar"], "R = 0")
        point_masses = chart("point_masses")["kretschmann"]
        self.assertTrue(point_masses.startswith("K = \\dfrac{48m^2}{r^6} - \\mu\\left("))
        for power in ("D_1\\,", "D_1^3", "D_1^5", "D_2\\,", "D_2^3", "D_2^5"):
            self.assertIn(power, point_masses, "grouped by the powers of each distance")
        self.assertNotIn("D_1^5\\,D_2^5", point_masses, "no fraction over both distances")
        self.assertLess(len(point_masses), 1600)
        quasi_kerr = chart("quasi_kerr")["kretschmann"]
        self.assertTrue(quasi_kerr.startswith("K = \\dfrac{48m^2}{r^6} - \\dfrac{1008a^2\\,m^2\\cos^2\\theta}{r^8}"))
        self.assertIn("15\\epsilon", quasi_kerr)

    def test_history_is_six_paragraphs_with_the_approved_changes(self):
        history = METRIC["history"]
        paragraphs = history.split("¶")
        self.assertEqual([len(re.findall(r"\[[a-z][^\]]*\]", p)) for p in paragraphs], [5, 6, 6, 6, 5, 5])
        self.assertTrue(history.startswith("Geodesy maps the mass of a planet from the orbits of its satellites"))
        for approved in (
                "the quadrupole part of the field of 1968 of James Hartle and Kip Thorne outside a slowly rotating star "
                "[hartlethorne1968]",
                "dropped in 2011 the requirement that the bumps solve the vacuum field equations, to include black "
                "holes of other theories of gravity, and required an approximate Killing tensor that gives geodesics "
                "three constants of motion [vigeland2011alternative]",
                "Vladimir S. Manko and Igor Novikov had given",
                "and with Roman Konoplya extended the expansion to spinning holes in 2016 [konoplya2016]"):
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

    def test_the_planes_are_the_equator_and_axis_of_the_points_and_the_axis_of_the_quasi_kerr_metric(self):
        diagrams = self.load("diagrams")
        views = {system: sorted(v["id"] for v in drawn) for system, drawn in diagrams["systems"].items()}
        self.assertEqual(views, {"point_masses": ["axis", "equator"], "quasi_kerr": ["axis"]})

    def test_no_conformal_diagram_and_the_embedding_and_curvature_views(self):
        self.assertFalse((DATA / "conformal" / f"{ME}.json").exists())
        self.assertEqual([v["id"] for v in self.load("embedding")["views"]], ["points", "spin"])
        self.assertEqual([v["id"] for v in self.load("curvature")["views"]], ["axis", "equator"])


if __name__ == "__main__":
    unittest.main()
