"""Gutowski and Reall's hole of anti-de Sitter space: .venv.noindex/bin/python -m unittest discover -s _tools

What the History, the charts and the drawings state, held on the published files. The first class holds
the curvature the captions quote, the second the horizon the History describes, the third the drawings and
the plane gutowski_reall.md gives the reason for not drawing.
"""
import json
import sys
import unittest
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
ME = "gutowski_reall"
sys.path.insert(0, str(ROOT / "_tools" / "derivations"))
import verify_metrics as vm  # noqa: E402


def load(folder, name=ME):
    return json.loads((DATA / folder / f"{name}.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in load("metrics")["coordinates"] if c["id"] == system)


def reader(system):
    c = chart(system)
    return vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())


def scalar(system, field, at):
    """A published scalar of a chart at values of its radius and parameters, by plain name, to 40 digits."""
    rd = reader(system)
    names = {rd._plain(n): s for n, s in rd.symbol.items()}
    names.update(rd.parameters)
    return sp.N(rd(chart(system)[field].split("=", 1)[1]).subs({names[k]: v for k, v in at.items()}), 40)


def matrix(system):
    """A published chart's metric as a sympy matrix, with its reader."""
    c = chart(system)
    rd = reader(system)
    values = {tuple(e["indices"]): e["value"] for e in c["metric_components"]}
    n = len(c["coords"])
    return rd, sp.Matrix(n, n, lambda i, k: rd(values.get((c["coords"][i], c["coords"][k]), "0")))


HOLES = [(sp.Rational(7, 10), sp.Rational(13, 10)), (sp.Rational(8, 5), sp.Rational(4, 5)), (sp.Integer(1), sp.Integer(1))]
FIELDS = ("ricci_scalar", "kretschmann")


class Curvature(unittest.TestCase):
    def test_the_scalars_are_one_function_of_the_radius(self):
        for R0, L in HOLES:
            for R in (sp.Rational(17, 10) * R0, sp.Rational(29, 10) * R0):
                for field in FIELDS:
                    want = scalar("gutowski_reall", field, {"R": R, "R_0": R0, "L": L})
                    for system in ("corotating", "ingoing"):
                        self.assertLess(abs(scalar(system, field, {"R": R, "R_0": R0, "L": L}) - want), 1e-25, system)
                    here = scalar("kahler", field, {"r": sp.sqrt(R ** 2 - R0 ** 2), "R_0": R0, "L": L})
                    self.assertLess(abs(here - want), 1e-25)

    def test_the_horizon_has_the_curvature_of_the_geometry_next_to_it(self):
        for R0, L in HOLES:
            for field in FIELDS:
                a = scalar("ingoing", field, {"R": R0, "R_0": R0, "L": L})
                b = scalar("near_horizon", field, {"Delta": sp.sqrt(3 / L ** 2 + 4 / R0 ** 2), "L": L})
                self.assertLess(abs(a - b), 1e-25)

    def test_the_last_chart_has_the_curvature_of_an_infinite_hole(self):
        big = sp.Integer(10) ** 12
        for S in (sp.Rational(3, 2), sp.Rational(5, 2)):
            for field in FIELDS:
                a = scalar("corotating", field, {"R": S * big, "R_0": big, "L": 1})
                self.assertLess(abs(a - scalar("nil", field, {"S": S, "L": 1})), 1e-20)

    def test_the_captions_quote_the_scalars(self):
        one = {"R": 1, "R_0": 1, "L": 1}
        self.assertEqual(sp.nsimplify(scalar("ingoing", "kretschmann", one)), sp.Rational(449, 2))
        self.assertEqual(sp.nsimplify(scalar("ingoing", "ricci_scalar", one)), -23)
        far = {"R": 10 ** 6, "R_0": 1, "L": 1}
        self.assertLess(abs(scalar("ingoing", "kretschmann", far) - 40), 1e-20)
        self.assertLess(abs(scalar("ingoing", "ricci_scalar", far) + 20), 1e-20)
        least = scalar("ingoing", "kretschmann", {**one, "R": sp.Rational(11416, 10000)})
        self.assertLess(abs(least - sp.Float("13.1")), 0.05)
        for R in (sp.Rational(113, 100), sp.Rational(115, 100)):
            self.assertGreater(scalar("ingoing", "kretschmann", {**one, "R": R}), least)

    def test_with_no_hole_the_scalars_are_anti_de_sitter_spaces(self):
        at = {"R": sp.Rational(3, 2), "R_0": 0, "L": 1}
        self.assertEqual(sp.nsimplify(scalar("gutowski_reall", "kretschmann", at)), 40)
        self.assertEqual(sp.nsimplify(scalar("gutowski_reall", "ricci_scalar", at)), -20)


class Horizon(unittest.TestCase):
    def test_the_area_is_the_historys(self):
        """The section u constant, R = R_0 of the ingoing chart, over theta, psi and phitilde in [0, 4 pi)."""
        rd, g = matrix("ingoing")
        R, th = rd.symbol["R"], rd.symbol["\\theta"]
        R0, L = rd.parameters["R_0"], rd.parameters["L"]
        block = g[2:, 2:]
        for r0, l0 in HOLES:
            at = {R0: r0, L: l0, R: r0, th: sp.Rational(2, 5)}
            density = sp.sqrt(sp.N(block.subs(at).det(), 40))
            area = density / sp.sin(sp.Rational(2, 5)) * 2 * (2 * sp.pi) * (4 * sp.pi)
            want = 2 * sp.pi ** 2 * r0 ** 3 * sp.sqrt(1 + 3 * r0 ** 2 / (4 * l0 ** 2))
            self.assertLess(abs(sp.N(area - want, 40)), 1e-25)

    def test_the_generator_is_the_supersymmetric_killing_vector(self):
        rd, g = matrix("ingoing")
        R, R0 = rd.symbol["R"], rd.parameters["R_0"]
        for k, coordinate in enumerate(chart("ingoing")["coords"]):
            if coordinate != "R":
                self.assertEqual(sp.simplify(g[0, k].subs(R, R0)), 0, coordinate)

    def test_the_horizon_turns_at_two_c_over_l(self):
        """-g_tphi/g_phiphi of the static chart at R_0 is 2/L, the turning of the boundary's light."""
        rd, g = matrix("gutowski_reall")
        R, R0, L = rd.symbol["R"], rd.parameters["R_0"], rd.parameters["L"]
        phi = chart("gutowski_reall")["coords"].index("\\phi")
        self.assertEqual(sp.simplify((-g[0, phi] / g[phi, phi]).subs(R, R0) - 2 / L), 0)

    def test_the_supersymmetric_killing_vector_is_null_on_the_boundary(self):
        """Over R^2 its norm in the corotating chart is zero far out, and it is timelike outside the horizon."""
        rd, g = matrix("corotating")
        R, R0 = rd.symbol["R"], rd.parameters["R_0"]
        self.assertEqual(sp.limit((g[0, 0] / R ** 2).subs(R0, 1), R, sp.oo), 0)
        self.assertEqual(sp.simplify(g[0, 0] + (1 - R0 ** 2 / R ** 2) ** 2), 0)

    def test_the_hopf_circles_are_null_at_one_radius_inside(self):
        rd, g = matrix("ingoing")
        R, R0, L = rd.symbol["R"], rd.parameters["R_0"], rd.parameters["L"]
        phi = chart("ingoing")["coords"].index("\\tilde\\phi")
        for r0, l0 in HOLES:
            fibre = sp.Poly(sp.numer(sp.together(g[phi, phi].subs({R0: r0, L: l0}))), R)
            roots = [z for z in fibre.real_roots() if z > 0]
            self.assertEqual(len(roots), 1)
            self.assertLess(float(roots[0]), float(r0))


class Drawings(unittest.TestCase):
    def test_each_chart_but_the_corotating_one_draws_its_plane(self):
        drawn = {(system, v["id"]) for system, views in load("diagrams")["systems"].items() for v in views}
        self.assertEqual(drawn, {(s, "radial") for s in ("gutowski_reall", "kahler", "ingoing", "near_horizon", "nil")})

    def test_every_kind_of_drawing_is_published(self):
        self.assertEqual([v["id"] for v in load("embedding")["views"]], ["fibre"])
        self.assertEqual([v["id"] for v in load("conformal")["views"]], ["static", "ingoing"])
        self.assertEqual([v["id"] for v in load("curvature")["views"]], ["radial"])


if __name__ == "__main__":
    unittest.main()
