"""Kol's double cone: .venv.noindex/bin/python _tools/check_spacetime.py kol_cone, or from _tools:
python -m unittest test_kol_cone

What its texts state, held on the published files: each chart is Kol's cone over S^2 x S^(D-3) in five
or six dimensions, Ricci flat, the Lorentzian section the Euclidean one with g_tt reversed and vanishing
at chi = +-pi/2; the base's spheres have the radii that make the cone Ricci flat in every dimension;
the mode that grows one sphere as it shrinks the other obeys the History's equation, solved by rho^s
with the History's s, complex below ten dimensions and real above, -3/2 +- i sqrt(15)/2 in five,
-2 +- 2i in six and -4 twice in ten; the Kretschmann scalar is 4(D-2)(D-3)^2/((D-4) rho^4), 48/rho^4
in five dimensions and 72/rho^4 in six; and the numbers of the captions and the drawings. The tests
need sympy and numpy, and are skipped where they are absent.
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
SYSTEMS = ("euclidean_five", "euclidean_six", "lorentzian_five", "lorentzian_six")


def metric():
    return json.loads((DATA / "metrics" / "kol_cone.json").read_text(encoding="utf-8"))


def ricci_of_diagonal(sp, coords, diagonal):
    """The Ricci tensor R_mu nu = R^a_mu a nu of a diagonal metric, by its Christoffel symbols."""
    n = len(coords)
    g = sp.diag(*diagonal)
    inverse = sp.diag(*[1 / d for d in diagonal])
    gamma = [[[sp.simplify(sum(inverse[a, e] * (sp.diff(g[e, b], coords[c]) + sp.diff(g[e, c], coords[b])
                                                 - sp.diff(g[b, c], coords[e])) for e in range(n)) / 2)
               for c in range(n)] for b in range(n)] for a in range(n)]
    ricci = sp.zeros(n, n)
    for b in range(n):
        for c in range(n):
            ricci[b, c] = sp.simplify(sum(sp.diff(gamma[a][b][c], coords[a]) - sp.diff(gamma[a][b][a], coords[c])
                                          + sum(gamma[a][a][e] * gamma[e][b][c] - gamma[a][c][e] * gamma[e][b][a]
                                                for e in range(n)) for a in range(n)))
    return ricci


@checks("kol_cone")
@unittest.skipUnless(HAS_SYMPY, "needs sympy and numpy")
class KolCone(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import null_rays as nr
        cls.sp, cls.nr = sp, nr

    def vanishes(self, expression):
        """Zero at three rational points of its free symbols, in forty digits."""
        sp = self.sp
        names = sorted(sp.sympify(expression).free_symbols, key=str)
        for q in range(3):
            at = {n: sp.Rational(q + j + 2, q + j + 7) for j, n in enumerate(names)}
            if abs(complex(sp.N(sp.sympify(expression).subs(at), 40))) > 1e-30:
                return False
        return True

    def component(self, system, field, indices):
        _, entry, reader = self.nr.load("kol_cone", system)
        value = next((c["value"] for c in entry[field] if c["indices"] == list(indices)), "0")
        return reader, reader(value)

    def test_each_chart_is_kols_cone_in_its_dimension_and_section(self):
        """g_rhorho = 1, the 2-sphere of chi and t with squared radius rho^2/(D - 2), its g_tt
        reversed in the Lorentzian section and vanishing at chi = +-pi/2, and the angular sphere
        with squared radius (D - 4) rho^2/(D - 2), at three rational points."""
        sp = self.sp
        for system in SYSTEMS:
            D = 6 if system.endswith("six") else 5
            sign = -1 if system.startswith("lorentzian") else 1
            reader, tt = self.component(system, "metric_components", ("t", "t"))
            rho, chi = reader.symbol["\\rho"], reader.symbol["\\chi"]
            expected = {("t", "t"): sign * rho ** 2 * sp.cos(chi) ** 2 / (D - 2), ("\\rho", "\\rho"): 1,
                        ("\\chi", "\\chi"): rho ** 2 / (D - 2)}
            angles = ["\\theta", "\\phi"] if D == 5 else ["\\psi", "\\theta", "\\phi"]
            scale = (D - 4) * rho ** 2 / (D - 2)
            for k, a in enumerate(angles):
                factor = sp.Integer(1)
                for b in angles[:k]:
                    factor *= sp.sin(reader.symbol[b]) ** 2
                expected[(a, a)] = scale * factor
            for indices, value in expected.items():
                _, published = self.component(system, "metric_components", indices)
                for q in range(3):
                    at = {s: sp.Rational(q + j + 2, q + j + 7) for j, s in enumerate(reader.symbol.values())}
                    self.assertEqual(sp.nsimplify(sp.N((published - value).subs(at), 40), tolerance=1e-30), 0,
                                     f"{system} {indices}")
            for edge in (sp.pi / 2, -sp.pi / 2):
                self.assertEqual(sp.simplify(tt.subs(chi, edge)), 0, system)
            self.assertEqual(metric()["coordinates"][SYSTEMS.index(system)]["ricci_scalar"], "R = 0")

    def test_the_spheres_have_the_radii_of_a_ricci_flat_cone(self):
        """A cone over a base of D - 1 dimensions is Ricci flat when the base's Ricci tensor is
        (D - 2) times its metric: the 2-sphere of squared radius 1/(D - 2) and the (D - 3)-sphere of
        squared radius (D - 4)/(D - 2) each give D - 2, in every D from 5 to 12."""
        sp = self.sp
        for D in range(5, 13):
            two = (2 - 1) / sp.Rational(1, D - 2)
            rest = (D - 3 - 1) / sp.Rational(D - 4, D - 2)
            self.assertEqual((two, rest), (D - 2, D - 2), D)

    def test_the_mode_obeys_the_historys_equation_and_its_exponent(self):
        """Growing the 2-sphere by e^(epsilon rho^s/2) and shrinking the angular sphere by
        e^(-epsilon rho^s/(D - 3)) leaves the cone's Ricci tensor, at first order in epsilon,
        proportional to s^2 + (D - 2)s + 2(D - 2), which is rho^(2 - s) times
        epsilon'' + (D - 1) epsilon'/rho + 2(D - 2) epsilon/rho^2 at epsilon = rho^s, in five and six
        dimensions; its roots are the History's s."""
        sp = self.sp
        rho = sp.Symbol("rho", positive=True)
        s, e = sp.symbols("s epsilon")
        for D in (5, 6):
            angles = sp.symbols(f"a1:{D - 2}")
            chi, t = sp.symbols("chi t")
            f = rho ** s
            two = rho ** 2 / (D - 2) * sp.exp(e * f)
            rest = (D - 4) * rho ** 2 / (D - 2) * sp.exp(-2 * e * f / (D - 3))
            unit = [sp.Integer(1)]
            for a in angles[:-1]:
                unit.append(unit[-1] * sp.sin(a) ** 2)
            coords = [rho, chi, t] + list(angles)
            diagonal = [sp.Integer(1), two, two * sp.cos(chi) ** 2] + [rest * u for u in unit]
            ricci = ricci_of_diagonal(sp, coords, diagonal)
            mode = s ** 2 + (D - 2) * s + 2 * (D - 2)
            root = sp.solve(mode, s)[0]
            for i in range(1, D):
                first = sp.diff(ricci[i, i], e).subs(e, 0)
                self.assertTrue(self.vanishes(ricci[i, i].subs(e, 0)), (D, i))
                self.assertTrue(self.vanishes(first.subs(s, root)), (D, i))
                self.assertFalse(self.vanishes(first.subs(s, root + 1)), (D, i))
            eq = sp.diff(f, rho, 2) + (D - 1) * sp.diff(f, rho) / rho + 2 * (D - 2) * f / rho ** 2
            self.assertEqual(sp.simplify(eq * rho ** 2 / f - mode), 0, D)
            history = (D - 2) * (-1 + sp.sqrt(1 - sp.Rational(8, D - 2))) / 2
            self.assertEqual(sp.simplify(mode.subs(s, history)), 0, D)

    def test_s_is_complex_below_ten_dimensions_and_real_above(self):
        """s = ((D - 2)/2)(-1 +- sqrt(1 - 8/(D - 2))): -3/2 +- i sqrt(15)/2 in five dimensions, -2 +- 2i
        in six, -4 twice in ten, complex for 5 <= D < 10 and real for D > 10; -Re s and Im s are
        Kalisch, Moeckel and Ammon's power 3/2 and frequency sqrt(15)/2 in five and 2 and 2 in six."""
        sp = self.sp
        s = sp.Symbol("s")
        roots = {D: sp.solve(s ** 2 + (D - 2) * s + 2 * (D - 2), s) for D in range(5, 16)}
        self.assertEqual(set(roots[5]), {-sp.Rational(3, 2) - sp.I * sp.sqrt(15) / 2,
                                         -sp.Rational(3, 2) + sp.I * sp.sqrt(15) / 2})
        self.assertEqual(set(roots[6]), {-2 - 2 * sp.I, -2 + 2 * sp.I})
        self.assertEqual(roots[10], [-4])
        for D, r in roots.items():
            complex_ = any(sp.im(x) != 0 for x in r)
            self.assertEqual(complex_, D < 10, D)
        self.assertEqual((-sp.re(roots[5][0]), abs(sp.im(roots[5][0]))), (sp.Rational(3, 2), sp.sqrt(15) / 2))

    def test_the_kretschmann_scalar(self):
        """4(D - 2)(D - 3)^2/((D - 4) rho^4) is 48/rho^4 in five dimensions, 72/rho^4 in six and
        320/(3 rho^4) in seven, as the published scalars of both sections state."""
        sp = self.sp
        K = {D: sp.Rational(4 * (D - 2) * (D - 3) ** 2, D - 4) for D in (5, 6, 7)}
        self.assertEqual(K, {5: 48, 6: 72, 7: sp.Rational(320, 3)})
        for system in SYSTEMS:
            D = 6 if system.endswith("six") else 5
            entry = metric()["coordinates"][SYSTEMS.index(system)]
            self.assertEqual(entry["kretschmann"], f"K = \\dfrac{{{K[D]}}}{{\\rho^4}}", system)

    def test_the_drawings_state_what_the_metric_has(self):
        """On chi = 0 the plane of t and rho has g = drho^2 - rho^2 dt^2/(D - 2), so its rays are
        rho = rho_0 e^(+-t/sqrt(D - 2)), as the captions say; the embedded cones have circles of radius
        rho/sqrt(3) and rho/sqrt(2); and the curvature figure is cut where K = 10^5."""
        diagrams = {system: views[0] for system, views in diagram_file("kol_cone")["systems"].items()}
        self.assertEqual(sorted(diagrams), ["lorentzian_five", "lorentzian_six"])
        for system, rate in (("lorentzian_five", "\\sqrt{3}"), ("lorentzian_six", "2")):
            self.assertIn("e^{\\pm t/" + rate + "}", " ".join(diagrams[system]["caption"]))
        for view in embedding_file("kol_cone")["views"]:
            fold = 1 / math.sqrt(3) if view["id"] == "five" else 1 / math.sqrt(2)
            points = view["surfaces"][0]["pieces"][0]["points"]
            for x, rho, z in ((p[0], p[1], p[2]) for p in points if p[0] > 0):
                self.assertAlmostEqual(rho / x, fold, places=5)
                self.assertAlmostEqual(z / x, math.sqrt(1 - fold ** 2), places=5)
        curvature = json.loads((DATA / "curvature" / "kol_cone.json").read_text(encoding="utf-8"))
        clip = curvature["views"][0]["clip"]
        self.assertIn(f"{(48 / 1e5) ** 0.25:.2f}\\ell", clip)
        self.assertIn(f"{(72 / 1e5) ** 0.25:.2f}\\ell", clip)


if __name__ == "__main__":
    unittest.main()
