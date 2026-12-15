"""Generalized Schwarzschild-Tangherlini black holes: .venv.noindex/bin/python _tools/check_spacetime.py
einstein_base_black_holes, or from _tools: python -m unittest test_einstein_base_black_holes

What its texts state, held on the published files: each chart is -f c^2dt^2 + dr^2/f + r^2 times its base
with f = 1 - (r_h/r)^(D-3), and the base has Ricci tensor D - 3 times its metric; the Kretschmann scalar is
Tangherlini's plus |C~|^2/r^4 with 48, 72 and 96; the surface gravity is (D - 3)/(2 r_h); the base volumes
make each hole's entropy less than the round hole's at the same temperature; Gibbons and Hartnoll's bound
4 - (D - 7)^2/4 is 0 at eleven dimensions and 4 at seven, so a product of spheres is unstable below eleven
and T^{1,1} sits at the bound, and on the round sphere their (90) and (91) at k = 2 give 4(D - 2), above
the printed 2(D - 2); and the numbers of the captions and the drawings. The tests need sympy and numpy,
and are skipped where they are absent.
"""
import importlib.util
import json
import math
import sys
import unittest
from pathlib import Path

from test_build_mfs_data import checks, diagram_file, embedding_file

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = all(importlib.util.find_spec(name) is not None for name in ("sympy", "numpy"))
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = "einstein_base_black_holes"
SYSTEMS = ("six", "seven_product", "seven_t11")
D_OF = {"six": 6, "seven_product": 7, "seven_t11": 7}
WEYL = {"six": 48, "seven_product": 72, "seven_t11": 96}


def metric():
    return json.loads((DATA / "metrics" / f"{METRIC}.json").read_text(encoding="utf-8"))


@checks(METRIC)
@unittest.skipUnless(HAS_SYMPY, "needs sympy and numpy")
class EinsteinBaseBlackHoles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import null_rays as nr
        import verify_metrics as vm
        cls.sp, cls.nr, cls.vm = sp, nr, vm

    def metric_of(self, system):
        """The chart's metric from its published line element, in x^0 = ct, with its reader."""
        _, entry, reader = self.nr.load(METRIC, system)
        line = entry["line_element"].replace("c^2dt^2", "dt^2")
        return reader, self.vm.metric_from_line_element(reader, line, entry["coords"]), entry

    def at_points(self, expression, reader, n=3):
        """The expression at n rational points of the chart, with r beyond r_h, in forty digits."""
        sp = self.sp
        symbols = [reader.symbol[c] for c in reader.symbol] + list(reader.parameters.values())
        out = []
        for q in range(n):
            at = {s: sp.Rational(q + j + 2, q + j + 7) for j, s in enumerate(symbols)}
            at[reader.parameters["r_h"]] = sp.Rational(1, 2 + q)
            at[reader.symbol["r"]] = sp.Rational(3 + q, 2)
            out.append(sp.N(sp.sympify(expression).xreplace(at), 40))
        return out

    def test_each_chart_is_the_hole_over_its_base(self):
        """g_tt g_rr = -1 with g_rr = 1/(1 - (r_h/r)^(D-3)), and the angular block r^2 times a metric of r alone
        nowhere, at three points: the base is the angular block over r^2, independent of t, r and r_h."""
        sp = self.sp
        for system in SYSTEMS:
            reader, g, entry = self.metric_of(system)
            r, rh = reader.symbol["r"], reader.parameters["r_h"]
            D = D_OF[system]
            self.assertEqual(len(entry["coords"]), D, system)
            for value in self.at_points(g[0, 0] * g[1, 1] + 1, reader) + \
                    self.at_points(g[1, 1] - 1 / (1 - (rh / r) ** (D - 3)), reader):
                self.assertLess(abs(complex(value)), 1e-30, system)
            base = g[2:, 2:] / r ** 2
            for name in ("t", "r"):
                self.assertTrue(all(sp.simplify(sp.diff(x, reader.symbol[name])) == 0 for x in base), (system, name))
            self.assertFalse(any(x.has(rh) for x in base), system)

    def ricci_of(self, base, coords):
        """The Ricci tensor R_ab = R^c_acb of a metric of the angles alone, from its Christoffel symbols."""
        sp = self.sp
        n = len(coords)
        inverse = base.inv()
        gamma = [[[sum(inverse[a, e] * (sp.diff(base[e, b], coords[c]) + sp.diff(base[e, c], coords[b])
                                        - sp.diff(base[b, c], coords[e])) for e in range(n)) / 2
                   for c in range(n)] for b in range(n)] for a in range(n)]
        ricci = sp.zeros(n, n)
        for b in range(n):
            for c in range(n):
                ricci[b, c] = sum(sp.diff(gamma[a][b][c], coords[a]) - sp.diff(gamma[a][b][a], coords[c])
                                  + sum(gamma[a][a][e] * gamma[e][b][c] - gamma[a][c][e] * gamma[e][b][a]
                                        for e in range(n)) for a in range(n))
        return ricci

    def test_each_base_is_einstein_with_the_ricci_tensor_of_the_unit_sphere(self):
        """R~_ab = (D - 3) g~_ab on each base, 3 for the two 2-spheres and 4 for the two bases of seven
        dimensions, at three points of the angles."""
        sp = self.sp
        for system in SYSTEMS:
            reader, g, entry = self.metric_of(system)
            r = reader.symbol["r"]
            coords = [reader.symbol[c] for c in entry["coords"][2:]]
            base = (g[2:, 2:] / r ** 2).applyfunc(sp.simplify)
            gap = self.ricci_of(base, coords) - (D_OF[system] - 3) * base
            for k in range(3):
                at = {x: sp.Rational(k + j + 3, k + j + 7) for j, x in enumerate(coords)}
                for value in gap:
                    self.assertLess(abs(complex(sp.N(value.xreplace(at), 40))), 1e-30, system)

    def test_the_kretschmann_scalar_is_tangherlinis_plus_the_weyl_tensor_of_the_base(self):
        """K = (D-1)(D-2)^2(D-3) r_h^(2(D-3))/r^(2(D-1)) + |C~|^2/r^4, with 48, 72 and 96, as stored; 288, 672
        and 696 over r_h^4 on the horizon."""
        sp = self.sp
        for system in SYSTEMS:
            _, entry, reader = self.nr.load(METRIC, system)
            r, rh = reader.symbol["r"], reader.parameters["r_h"]
            D = D_OF[system]
            stored = reader(entry["kretschmann"].removeprefix("K = "))
            expected = (D - 1) * (D - 2) ** 2 * (D - 3) * rh ** (2 * (D - 3)) / r ** (2 * (D - 1)) + WEYL[system] / r ** 4
            self.assertEqual(sp.simplify(stored - expected), 0, system)
            self.assertEqual(sp.simplify(stored.subs(r, rh) * rh ** 4),
                             {"six": 288, "seven_product": 672, "seven_t11": 696}[system])
            self.assertEqual(entry["ricci_scalar"], "R = 0", system)

    def test_the_surface_gravity_and_temperature(self):
        """kappa = -(1/2) d g_tt/dr at r_h = (D - 3)/(2 r_h), so T = hbar c (D - 3)/(4 pi k_B r_h)."""
        sp = self.sp
        for system in SYSTEMS:
            reader, g, _ = self.metric_of(system)
            r, rh = reader.symbol["r"], reader.parameters["r_h"]
            kappa = sp.simplify(-sp.diff(g[0, 0], r).subs(r, rh) / 2)
            self.assertEqual(sp.simplify(kappa - sp.Rational(D_OF[system] - 3, 2) / rh), 0, system)

    def test_the_base_volumes_and_entropies(self):
        """The volumes 16 pi^2/9, pi^3/sqrt 2 and 16 pi^3/27, each below the round sphere's of its dimension,
        8 pi^2/3 and pi^3, so each hole has less entropy than the round hole at the same temperature, whose
        r_h is the same."""
        sp = self.sp
        round_volume = {6: 8 * sp.pi ** 2 / 3, 7: sp.pi ** 3}
        stated = {"six": 16 * sp.pi ** 2 / 9, "seven_product": sp.pi ** 3 / sp.sqrt(2), "seven_t11": 16 * sp.pi ** 3 / 27}
        ranges = {"\\chi": sp.pi, "\\theta": sp.pi, "\\alpha": sp.pi, "\\phi": 2 * sp.pi, "\\beta": 2 * sp.pi,
                  "\\psi": 4 * sp.pi}
        for system in SYSTEMS:
            reader, g, entry = self.metric_of(system)
            r = reader.symbol["r"]
            base = (g[2:, 2:] / r ** 2).applyfunc(sp.simplify)
            # Every sine is positive on the ranges, so each is a positive symbol while the root is taken.
            angles = [reader.symbol[name] for name in entry["coords"][2:]]
            positive = {sp.sin(x): sp.Symbol(f"s{k}", positive=True) for k, x in enumerate(angles)}
            root = sp.sqrt(sp.factor(sp.simplify(base.det()).xreplace(positive)))
            volume = root.xreplace({v: k for k, v in positive.items()})
            for name in entry["coords"][2:]:
                x = reader.symbol[name]
                volume = sp.integrate(sp.simplify(volume), (x, 0, ranges[name]))
            self.assertEqual(sp.simplify(volume - stated[system]), 0, system)
            self.assertLess(float(stated[system]), float(round_volume[D_OF[system]]), system)

    def test_the_stability_bound(self):
        """Gibbons and Hartnoll's 4 - (5 - d)^2/4 with d = D - 2 is 4 - (D - 7)^2/4: 0 at D = 11 and 4 at D = 7.
        The product mode lambda = 0 lies below it from D = 4 to 10 and not at 11; T^{1,1}'s lambda = 4 is at
        it. On the round sphere (90) and (91) at k = 2 give 4d, above the bound 2d they state, and 2d is above
        the critical value in every dimension."""
        sp = self.sp
        d, D, k = sp.symbols("d D k", positive=True)
        critical = 4 - (5 - d) ** 2 / 4
        self.assertEqual(sp.expand(critical.subs(d, D - 2) - (4 - (D - 7) ** 2 / 4)), 0)
        bound = lambda n: 4 - sp.Rational((n - 7) ** 2, 4)  # noqa: E731
        self.assertEqual((bound(11), bound(7)), (0, 4))
        self.assertEqual([n for n in range(4, 20) if 0 < bound(n)], list(range(4, 11)))
        lowest = (k * (k + d - 1) - 2 + 2 * d).subs(k, 2)
        self.assertEqual(sp.expand(lowest - 4 * d), 0)
        self.assertTrue(all(2 * n > 4 - sp.Rational((5 - n) ** 2, 4) for n in range(2, 40)))

    def test_the_drawings_state_what_the_metric_has(self):
        """The planes of t and r carry Tangherlini's g_tt of each dimension; the embedded slices have circles
        of radius r/sqrt 3, r/sqrt 2 and r/sqrt 6 and climb far out at dz/dr = sqrt(1 - a^2), a cone of slope
        dz/drho = sqrt(1 - a^2)/a, sqrt 2, 1 and sqrt 5, as the captions say; the curvature figures
        differ by 48/r^4 and 24/r^4."""
        diagrams = {system: views[0] for system, views in diagram_file(METRIC)["systems"].items()}
        self.assertEqual(sorted(diagrams), sorted(SYSTEMS))
        for system in SYSTEMS:
            n = D_OF[system] - 3
            self.assertIn(f"$g_{{tt}} = -(1 - r_h^{n}/r^{n})$", " ".join(diagrams[system]["caption"]), system)
        fold = {"six": 1 / 3, "seven_product": 1 / 2, "seven_t11": 1 / 6}
        slope = {"six": ("\\sqrt{2}", math.sqrt(2)), "seven_product": ("1", 1.0), "seven_t11": ("\\sqrt{5}", math.sqrt(5))}
        for view in embedding_file(METRIC)["views"]:
            a = math.sqrt(fold[view["id"]])
            text, value = slope[view["id"]]
            self.assertAlmostEqual(math.sqrt(1 - a * a) / a, value, places=12)
            self.assertIn(f"a cone of slope ${text}$", " ".join(view["caption"]), view["id"])
            for piece in view["surfaces"][0]["pieces"]:
                points = piece["points"]
                for x, rho in ((p[0], p[1]) for p in points):
                    self.assertAlmostEqual(rho / x, a, places=5)
                (x1, _, z1), (x2, _, z2) = points[-2][:3], points[-1][:3]
                self.assertAlmostEqual(abs(z2 - z1) / (x2 - x1), math.sqrt(1 / (1 - x2 ** -(D_OF[view["id"]] - 3)) - a * a),
                                       delta=0.05)
        curvature = json.loads((DATA / "curvature" / f"{METRIC}.json").read_text(encoding="utf-8"))
        captions = {v["id"]: " ".join(v["caption"]) for v in curvature["views"]}
        self.assertIn("$48/r^4$", captions["six"])


if __name__ == "__main__":
    unittest.main()
