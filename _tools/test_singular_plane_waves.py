"""The singular homogeneous plane waves:
.venv.noindex/bin/python -m unittest discover -s _tools

What the page and its drawings state of the physics, held on the published files: four charts of four
dimensions with vanishing Ricci and Kretschmann scalars; the one Ricci component along the wave, the sum
of the frequency squares in every chart; no Weyl tensor in the conformally flat chart; the rescaling
(u, v) -> (lambda u, v/lambda) an isometry of the Brinkmann and turning charts; light across the wave
running as u^nu and u^(1 - nu), so that at a frequency square between 0 and 1/4 every ray reaches the
singularity u = 0; the Penrose limits of Schwarzschild's singularity, 6/25 across the orbit and -6/25
within it, and of a flat universe with a = t^h, h/(1 + h)^2, 6/25 for dust; Holland and Sparling's
conformal map onto the Cahen-Wallach wave whose frequency squares are lower by 1/4; and the drawings,
with the ring of free particles on its closed forms. The tests of the mathematics need sympy and scipy
and are skipped where they are absent; the tests of the drawings read the files alone.
"""
import importlib.util
import json
import math
import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None and importlib.util.find_spec("scipy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
ID = "singular_plane_waves"
CHARTS = ["brinkmann", "rosen", "turning", "conformally_flat"]


def published():
    return json.loads((DATA / "metrics" / f"{ID}.json").read_text(encoding="utf-8"))


def drawing(kind):
    return json.loads((DATA / kind / f"{ID}.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in published()["coordinates"] if c["id"] == system)


class Files(unittest.TestCase):
    def test_four_charts_of_four_dimensions(self):
        self.assertEqual([c["id"] for c in published()["coordinates"]], CHARTS)
        for system in CHARTS:
            self.assertEqual(len(chart(system)["coords"]), 4, system)

    def test_every_scalar_vanishes(self):
        for system in CHARTS:
            self.assertEqual(chart(system)["ricci_scalar"], "R = 0", system)
            self.assertEqual(chart(system)["kretschmann"], "K = 0", system)

    def test_the_ricci_tensor_lies_along_the_wave_as_the_sum_of_the_frequency_squares(self):
        want = {"brinkmann": (["u", "u"], "\\dfrac{\\omega_1^2 + \\omega_2^2}{c^2\\,u^2}"),
                "rosen": (["u", "u"], "\\dfrac{p_1\\left(1 - p_1\\right) + p_2\\left(1 - p_2\\right)}{c^2\\,u^2}"),
                "turning": (["u", "u"], "\\dfrac{\\omega_1^2 + \\omega_2^2}{c^2\\,u^2}"),
                "conformally_flat": (["w", "w"], "\\dfrac{2n\\left(n + 1\\right)}{c^2\\,w^2}")}
        for system in CHARTS:
            nonzero = chart(system)["ricci_tensor"]["variants"]["ll"]["nonzero"]
            self.assertEqual([(e["indices"], e["value"]) for e in nonzero], [want[system]], system)

    def test_only_the_conformally_flat_chart_has_no_weyl_tensor(self):
        for system in CHARTS:
            nonzero = chart(system)["weyl_tensor"]["variants"]["llll"]["nonzero"]
            self.assertEqual(nonzero == [], system == "conformally_flat", system)

    def test_the_drawings_are_the_ones_named(self):
        diagrams = drawing("diagrams")
        self.assertEqual({s: [v["id"] for v in vs] for s, vs in diagrams["systems"].items()},
                         {system: ["front"] for system in CHARTS})
        self.assertEqual([v["id"] for v in drawing("conformal")["views"]], ["brinkmann"])
        self.assertEqual([v["id"] for v in drawing("embedding")["views"]], ["tube", "ring"])
        self.assertFalse((DATA / "curvature" / f"{ID}.json").exists(), "both stored scalars vanish")

    def test_the_ring_is_drawn_at_its_six_moments_on_its_closed_forms(self):
        # A particle at rest at cu = L on x = L or y = L runs as x/L = 3t^(2/5) - 2t^(3/5) and
        # y/L = (t^(6/5) + 6t^(-1/5))/7 with t = cu/L, at omega_1^2 = 6/25 and omega_2^2 = -6/25.
        ring = next(v for v in drawing("embedding")["views"] if v["id"] == "ring")
        self.assertEqual([s["time"] for s in ring["surfaces"]], [0.05, 0.3, 0.6, 0.9, 1.2, 1.5])
        for surface in ring["surfaces"]:
            t = surface["time"]
            points = surface["curves"][0]["points"]
            wide = max(abs(p[0]) for p in points)
            tall = max(abs(p[1]) for p in points)
            self.assertAlmostEqual(wide, 3 * t ** 0.4 - 2 * t ** 0.6, delta=2e-3, msg=t)
            self.assertAlmostEqual(tall, (t ** 1.2 + 6 * t ** -0.2) / 7, delta=2e-3, msg=t)
        early = next(s for s in ring["surfaces"] if s["time"] == 0.05)
        points = early["curves"][0]["points"]
        self.assertLess(max(abs(p[0]) for p in points), 0.6)
        self.assertGreater(max(abs(p[1]) for p in points), 1.5)


@unittest.skipUnless(HAS_SYMPY, "needs sympy and scipy")
class Mathematics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import chart_printer as cp
        import print_charts as pc
        cls.sp, cls.cp, cls.pc = sp, cp, pc

    def built(self, metric, system):
        spec = next(make() for make in self.pc.CHARTS[metric] if make()["system"]["id"] == system)
        return self.cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"])

    def test_the_rescaling_of_u_and_v_is_an_isometry(self):
        sp = self.sp
        lam = sp.Symbol("lambda", positive=True)
        for system in ("brinkmann", "turning"):
            c = self.built(ID, system)
            u, v, a, b = c.symbols
            image = [lam * u, v / lam, a, b]
            J = sp.Matrix(4, 4, lambda i, j: sp.diff(image[i], c.symbols[j]))
            pulled = J.T * c.geo.g.subs(dict(zip(c.symbols, image)), simultaneous=True) * J
            self.assertEqual(sp.simplify(pulled - c.geo.g), sp.zeros(4, 4), system)

    def test_light_across_the_wave_reaches_the_singularity(self):
        # u is affine, and x'' = -Gamma^x_uu: x = u^nu and u^(1 - nu) with nu(nu - 1) + omega_1^2 = 0,
        # both vanishing at u = 0 when 0 < omega_1^2 < 1/4, as at 6/25, where nu = 3/5.
        sp = self.sp
        c = self.built(ID, "brinkmann")
        u, v, x, y = c.symbols
        w1 = c.reader.parameters["omega_1"]
        gamma = c.geo.christoffel_ull()
        self.assertTrue(all(sp.simplify(gamma[0][i][j]) == 0 for i in range(4) for j in range(4)))
        for nu in (sp.Rational(3, 5), sp.Rational(2, 5)):
            path = u ** nu
            equation = sp.diff(path, u, 2) + gamma[2][0][0].subs({w1: sp.sqrt(6) / 5, x: path})
            self.assertEqual(sp.simplify(equation), 0, nu)
            self.assertEqual(sp.limit(path, u, 0, "+"), 0)

    def test_the_penrose_limit_of_schwarzschilds_singularity(self):
        # Along an equatorial null geodesic of energy E and angular momentum L, in a parallel unit
        # frame e_theta = d_theta/r, A_theta-theta = -R(e, k, e, k) = -3mL^2/r^5 (G = c = 1), and the
        # affine u from the singularity makes u^2 A_theta-theta tend to -6/25, whatever m, E and L.
        sp = self.sp
        from scipy.integrate import quad
        t, r, th, ph = sp.symbols("t r theta phi", positive=True)
        m, E, L = sp.symbols("m E L", positive=True)
        f = 1 - 2 * m / r
        g = sp.diag(-f, 1 / f, r ** 2, r ** 2 * sp.sin(th) ** 2)
        X = [t, r, th, ph]
        import verify_metrics as vm
        geo = vm.Geometry(g, X, 10 ** 6)
        R = geo.riemann_llll()
        rdot = sp.sqrt(E ** 2 - f * L ** 2 / r ** 2)
        k = [E / f, rdot, 0, L / r ** 2]
        e = [0, 0, 1 / r, 0]
        A = -sum(R[a][b][c][d] * e[a] * k[b] * e[c] * k[d]
                 for a in range(4) for b in range(4) for c in range(4) for d in range(4))
        A = sp.simplify(A.subs(th, sp.pi / 2))
        self.assertEqual(sp.simplify(A + 3 * m * L ** 2 / r ** 5), 0)
        for mv, Ev, Lv in ((1.0, 1.0, 0.5), (1.0, 1.0, 2.0), (2.0, 0.5, 1.0)):
            rr = 1e-4
            u, _ = quad(lambda s: 1 / math.sqrt(Ev ** 2 - (1 - 2 * mv / s) * Lv ** 2 / s ** 2), 0, rr,
                        epsabs=1e-18, epsrel=1e-12, limit=200)
            self.assertAlmostEqual(-3 * mv * Lv ** 2 / rr ** 5 * u ** 2, -6 / 25, delta=2e-3)

    def test_the_penrose_limit_of_a_flat_universe_with_a_power_law_scale_factor(self):
        # a = t^h, a radial null geodesic dt/du = 1/a: A = -R(e, k, e, k) = -h t^(-2h - 2), and with
        # u = t^(h + 1)/(h + 1), u^2 A = -h/(1 + h)^2, -6/25 for dust, h = 2/3.
        sp = self.sp
        import verify_metrics as vm
        t, r, th, ph = sp.symbols("t r theta phi", positive=True)
        h = sp.Symbol("h", positive=True)
        a = t ** h
        g = sp.diag(-1, a ** 2, a ** 2 * r ** 2, a ** 2 * r ** 2 * sp.sin(th) ** 2)
        R = vm.Geometry(g, [t, r, th, ph], 10 ** 6).riemann_llll()
        k = [1 / a, 1 / a ** 2, 0, 0]
        e = [0, 0, 1 / (a * r), 0]
        A = -sum(R[i][j][p][q] * e[i] * k[j] * e[p] * k[q]
                 for i in range(4) for j in range(4) for p in range(4) for q in range(4))
        u = t ** (h + 1) / (h + 1)
        value = sp.simplify(sp.powsimp(u ** 2 * A, force=True))
        self.assertEqual(sp.simplify(value + h / (1 + h) ** 2), 0)
        self.assertEqual(value.subs(h, sp.Rational(2, 3)), -sp.Rational(6, 25))

    def test_each_member_without_rotation_is_conformal_to_a_cahen_wallach_wave(self):
        # Holland and Sparling's Theorem 5, in the chart x^0 = cu: u = T e^(t/T), x = (u/T)^(1/2) X,
        # y = (u/T)^(1/2) Y, v = V + (X^2 + Y^2)/(4T) carry the Brinkmann chart to u/T times the
        # Brinkmann chart of Cahen and Wallach with lambda_i = -(omega_i^2 - 1/4)/T^2.
        sp = self.sp
        mine = self.built(ID, "brinkmann")
        cw = self.built("cahen_wallach", "brinkmann")
        tt, V, X, Y = cw.symbols
        T = sp.Symbol("T", positive=True)
        w1, w2 = mine.reader.parameters["omega_1"], mine.reader.parameters["omega_2"]
        l1, l2 = cw.reader.parameters["lambda_1"], cw.reader.parameters["lambda_2"]
        u = T * sp.exp(tt / T)
        image = [u, V + (X ** 2 + Y ** 2) / (4 * T), sp.sqrt(u / T) * X, sp.sqrt(u / T) * Y]
        J = sp.Matrix(4, 4, lambda i, j: sp.diff(image[i], cw.symbols[j]))
        pulled = J.T * mine.geo.g.subs(dict(zip(mine.symbols, image)), simultaneous=True) * J
        target = (u / T) * cw.geo.g.subs({l1: -(w1 ** 2 - sp.Rational(1, 4)) / T ** 2,
                                          l2: -(w2 ** 2 - sp.Rational(1, 4)) / T ** 2})
        rng = random.Random(2024)
        for _ in range(3):
            point = {s: sp.Rational(rng.randint(-30, 30), rng.randint(7, 19)) for s in [tt, V, X, Y, w1, w2]}
            point[T] = sp.Rational(rng.randint(3, 30), rng.randint(7, 19))
            difference = (pulled - target).xreplace(point)
            self.assertTrue(all(abs(sp.N(entry, 40)) < 1e-30 for entry in difference), point)

    def test_every_chart_is_checked_against_its_sources(self):
        import singular_plane_waves as spw
        for system in CHARTS:
            spec = spw.chart_spec(system)
            spec["check"](self.cp.Chart(spec["system"]["coords"], spec["system"]["parameters"],
                                        spec["chart_line_element"]))


if __name__ == "__main__":
    unittest.main()
