"""The Gimon-Hashimoto black hole in the Godel universe of five dimensions:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_godel_black_hole_5d.py

What the History, the conventions and the drawings state, held on the published files. The first class
holds the curvature, the second the horizon and the velocity of light surface, the third the field equations
of every chart with a control that fails, the fourth the drawings and what godel_black_hole_5d.md gives the
reason for not drawing.
"""
import json
import sys
import unittest
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
ME = "godel_black_hole_5d"
sys.path.insert(0, str(ROOT / "_tools" / "derivations"))
import verify_metrics as vm  # noqa: E402


def load(folder, name=ME):
    return json.loads((DATA / folder / f"{name}.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in load("metrics")["coordinates"] if c["id"] == system)


def reader(system):
    c = chart(system)
    return vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())


def scalar(system, field):
    """A published scalar of a chart, read as sympy, with its reader."""
    rd = reader(system)
    return rd(chart(system)[field].split("=", 1)[1]), rd


def matrix(system):
    """A published chart's metric as a sympy matrix, with its reader."""
    c = chart(system)
    rd = reader(system)
    values = {tuple(e["indices"]): e["value"] for e in c["metric_components"]}
    n = len(c["coords"])
    return rd, sp.Matrix(n, n, lambda i, k: rd(values.get((c["coords"][i], c["coords"][k]), "0")))


def zero(value):
    return sp.simplify(value) == 0


HOLES = [(sp.Rational(1, 10), sp.Rational(1, 2)), (sp.Rational(3, 10), sp.Rational(3, 5)), (1, sp.Rational(1, 8))]


class Curvature(unittest.TestCase):
    def test_the_universe_has_k_2176_j4(self):
        """The Kretschmann scalar of the empty universe is 2176 j^4, the value Eickhoff and Reimers print, and
        each hole's is that at m = l = q = 0."""
        K, rd = scalar("universe", "kretschmann")
        j = rd.parameters["j"]
        self.assertTrue(zero(K - 2176 * j ** 4))
        for system in ("static", "rotating", "charged"):
            K, rd = scalar(system, "kretschmann")
            empty = {rd.parameters[k]: 0 for k in ("m", "l", "q") if k in rd.parameters}
            self.assertTrue(zero(K.subs(empty) - 2176 * rd.parameters["j"] ** 4), system)

    def test_the_ricci_scalar(self):
        """R = 16 j^2 (r^2 - m)/r^2 for the static and the rotating hole, and 16 j^2 for the universe."""
        for system in ("static", "rotating"):
            R, rd = scalar(system, "ricci_scalar")
            P, r = rd.parameters, rd.symbol["r"]
            self.assertTrue(zero(R - 16 * P["j"] ** 2 * (r ** 2 - P["m"]) / r ** 2), system)
        R, rd = scalar("universe", "ricci_scalar")
        self.assertTrue(zero(R - 16 * rd.parameters["j"] ** 2))

    def test_with_j_zero_the_static_hole_is_tangherlinis(self):
        """At j = 0 the static hole is Tangherlini's of five dimensions with r_h^2 = 2m: g_tt = -(1 - 2m/r^2)
        and K = 72 r_h^4/r^8 = 288 m^2/r^8."""
        K, rd = scalar("static", "kretschmann")
        P, r = rd.parameters, rd.symbol["r"]
        self.assertTrue(zero(K.subs(P["j"], 0) - 288 * P["m"] ** 2 / r ** 8))
        rd, g = matrix("static")
        self.assertTrue(zero(g[0, 0].subs(rd.parameters["j"], 0) + 1 - 2 * rd.parameters["m"] / rd.symbol["r"] ** 2))


class Horizon(unittest.TestCase):
    def test_the_horizon_and_the_velocity_of_light_surface(self):
        """g^rr vanishes at r^2 = 2m(1 - 8j^2m) and g_phiphi at r^2 = (1 - 8j^2m)/(4j^2), outside it by
        (1 - 8j^2m)^2/(4j^2)."""
        rd, g = matrix("static")
        P, r, th = rd.parameters, rd.symbol["r"], rd.symbol["\\theta"]
        m, j = P["m"], P["j"]
        rh2 = 2 * m * (1 - 8 * j ** 2 * m)
        rv2 = (1 - 8 * j ** 2 * m) / (4 * j ** 2)
        for m0, j0 in HOLES:
            at = {m: m0, j: j0}
            self.assertTrue(zero((1 / g[1, 1]).subs(r, sp.sqrt(rh2)).subs(at)))
            for t0 in (sp.Rational(1, 3), sp.pi / 2):
                self.assertTrue(zero(g[4, 4].subs({r: sp.sqrt(rv2), th: t0}).subs(at)))
        self.assertTrue(zero(rv2 - rh2 - (1 - 8 * j ** 2 * m) ** 2 / (4 * j ** 2)))

    def test_angular_velocity_area_and_surface_gravity(self):
        """At the horizon d_t + Omega d_phi is null with Omega = 4j/(1 - 8j^2m)^2, per unit of ct; the
        area is 2 pi^2 sqrt(8m^3(1 - 8j^2m)^5) over theta in [0, pi], psi in [0, 4 pi) and phi in [0, 2 pi);
        and kappa = 1/sqrt(2m(1 - 8j^2m)^3)."""
        rd, g = matrix("static")
        P, r, th = rd.parameters, rd.symbol["r"], rd.symbol["\\theta"]
        m, j = P["m"], P["j"]
        for m0, j0 in HOLES:
            at = {m: m0, j: j0}
            w = 1 - 8 * j0 ** 2 * m0
            rh = sp.sqrt(2 * m0 * w)
            gh = g.subs(at).subs(r, rh)
            omega = 4 * j0 / w ** 2
            for t0 in (sp.Rational(1, 3), sp.Rational(5, 4)):
                gt = gh.subs(th, t0)
                self.assertTrue(zero(gt[0, 0] + 2 * omega * gt[0, 4] + omega ** 2 * gt[4, 4]))
                self.assertTrue(zero(-gt[0, 4] / gt[4, 4] - omega))
                block = gt[2:, 2:]
                area = sp.sqrt(block.det()) / sp.sin(t0) * 2 * 4 * sp.pi * 2 * sp.pi
                self.assertTrue(zero(area - 2 * sp.pi ** 2 * sp.sqrt(8 * m0 ** 3 * w ** 5)))
            # On the plane of t and r with phi divided out, N^2 = -(g_tt - g_tphi^2/g_phiphi) and V = 1/g_rr
            # both vanish at the horizon, where kappa = sqrt(N^2' V')/2.
            gq = g.subs(at).subs(th, sp.pi / 2)
            N2 = -(gq[0, 0] - gq[0, 4] ** 2 / gq[4, 4])
            V = 1 / gq[1, 1]
            kappa = sp.sqrt(sp.diff(N2, r) * sp.diff(V, r)).subs(r, rh) / 2
            self.assertTrue(zero(kappa - 1 / sp.sqrt(2 * m0 * w ** 3)))

    def test_the_rotating_horizon_does_not_rotate_at_l_minus_4jm(self):
        """At l = -4jm the rotating hole's horizon is r^2 = 2m and g_tphi vanishes there."""
        rd, g = matrix("rotating")
        P, r, th = rd.parameters, rd.symbol["r"], rd.symbol["\\theta"]
        for m0, j0 in HOLES:
            at = {P["m"]: m0, P["j"]: j0, P["l"]: -4 * j0 * m0, th: sp.Rational(2, 3)}
            gh = g.subs(at)
            self.assertTrue(zero((1 / gh[1, 1]).subs(r, sp.sqrt(2 * m0))))
            self.assertTrue(zero(gh[0, 4].subs(r, sp.sqrt(2 * m0))))


class FieldEquations(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import print_charts  # noqa: F401  (registers the charts)
        import chart_printer
        import godel_black_hole_5d
        cls.cp, cls.gh = chart_printer, godel_black_hole_5d

    def built(self, system, line=None):
        spec = self.gh.chart_spec(system)
        return self.cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], line or spec["chart_line_element"],
                             spec["printer"])

    def test_every_chart_solves_minimal_supergravity(self):
        """Each chart at points: Einstein's equation with the Maxwell stress, Maxwell's equation with the
        Chern-Simons term at the coefficient 1/(2 sqrt 3) with eps^{0 1 2 3 4} > 0 in the chart's order, and
        its reduction to the chart below it."""
        for system in self.gh.CHARTS:
            self.gh.check_chart(self.built(system), system)
            self.assertEqual(self.gh.ORIENTATION[system], 1, system)

    def test_the_static_hole_without_its_16_j2_m2_term_fails(self):
        """A control: g_rr = 1/(1 - 2m/r^2), the term 16 j^2 m^2/r^2 of Gimon and Hashimoto's k dropped."""
        line = self.gh.chart_spec("static")["chart_line_element"]
        wrong = line.replace("\\dfrac{dr^2}{1 - \\dfrac{2m\\left(1 - 8j^2m\\right)}{r^2}}", "\\dfrac{dr^2}{1 - \\dfrac{2m}{r^2}}")
        self.assertNotEqual(wrong, line)
        with self.assertRaises(AssertionError):
            self.gh.check_chart(self.built("static", wrong), "static")


class Drawings(unittest.TestCase):
    def test_the_spacetime_diagrams(self):
        """The three holes each draw their plane of t and r with phi divided out, inside the velocity of light
        surface; the universe's Cartesian chart draws none, and only the static plane holds the moment t = 0
        of the embedding."""
        systems = load("diagrams")["systems"]
        self.assertEqual(sorted(systems), ["charged", "rotating", "static"])
        for system, top in (("static", 3.6), ("rotating", 3.6), ("charged", 3.4)):
            view, = systems[system]
            self.assertEqual(view["id"], "radial")
            self.assertEqual([s["view"] for s in view.get("slices", [])], ["equator"] if system == "static" else [])
            self.assertAlmostEqual(max(view["box"][:2]), top, places=12)

    def test_no_conformal_diagram(self):
        import conformal
        self.assertIn(ME, conformal.NOT_DRAWN)
        self.assertFalse((DATA / "conformal" / f"{ME}.json").exists())

    def test_the_embedding_and_the_curvature_figure(self):
        views = load("embedding")["views"]
        self.assertEqual([v["id"] for v in views], ["equator"])
        figure, = load("curvature")["views"]
        mark, = figure["marks"]
        self.assertAlmostEqual(mark["x"], (7 / 4) ** 0.5, places=12)


if __name__ == "__main__":
    unittest.main()
