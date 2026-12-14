"""The self tuning walls:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the articles. Each chart's published line element is read
through the checker's own Reader at points and held to its source: Arkani-Hamed, Dimopoulos, Kaloper
and Sundrum's eq. (13) with Kachru, Schulz and Silverstein's (2.37)-(2.39), Binetruy, Cline and
Grojean's (6)-(8), (10), (22) and (23), Kachru, Schulz and Silverstein's (2.18)-(2.26), and Kanti,
Olive and Pospelov's (3.28) and (3.29) with their kappa^2 = 2. The sign of the wall's delta is held to
a positive tension, the History's bound sqrt(8/3) to Kachru, Schulz and Silverstein's 4/3 in their
normalisation, and the drawings to the members they draw. The tests that read the mathematics need
sympy and are skipped where it is absent.
"""
import importlib.util
import json
import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "self_tuning_walls.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart at points against its source, in the chart x^0 = ct."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.vm = sp, vm

    def published(self, system):
        """The published metric with its held name written out after it is read, so that sympy takes
        each root on its principal branch; the checker's canonical form of a root of 1 - |y|/l is not
        meant to be evaluated at a point."""
        c = chart(system)
        key = ("self_tuning_walls", system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], (),
                                held=self.vm.HELD.get(key, ()), rates=self.vm.RATES.get(key))
        g = self.sp.Matrix(self.vm.metric_from_line_element(reader, c["line_element"].replace("c^2", ""), c["coords"]))
        g = g.xreplace(reader.held).doit()
        return reader, g, [reader.symbol[x] for x in c["coords"]], reader.parameters

    def same(self, mine, theirs, at, what):
        for a in range(5):
            for b in range(5):
                gap = self.sp.N((mine[a, b] - theirs[a, b]).subs(at), 30)
                self.assertLess(abs(complex(gap)), 1e-20, f"{what}, slot {a}{b}")

    def test_proper_is_their_wall(self):
        """ADKS (13), KSS (2.37)-(2.39): e^{2A} = (1 - |y|/l)^{1/2} on both sides of the wall."""
        sp = self.sp
        _, g, X, P = self.published("proper")
        ell = P["ell"]
        a2 = (1 - sp.Abs(X[4]) / ell) ** sp.Rational(1, 2)
        theirs = sp.diag(-a2, a2, a2, a2, 1)
        for y in (sp.Rational(2, 5), sp.Rational(-3, 4)):
            self.same(g, theirs, {ell: sp.Rational(13, 10), X[4]: y}, f"proper at y = {y}")

    def test_conformal_is_their_conformal_chart(self):
        """BCG (6)-(8), (10): Omega(z) = (1 - |z|/z_c)^{1/3}, y_c = 3 z_c/4, and the proper distance
        int_0^z Omega dz is the proper chart's y."""
        sp = self.sp
        _, g, X, P = self.published("conformal")
        zs = P["z_s"]
        omega2 = (1 - sp.Abs(X[4]) / zs) ** sp.Rational(2, 3)
        self.same(g, sp.diag(-1, 1, 1, 1, 1) * omega2, {zs: sp.Rational(6, 5), X[4]: sp.Rational(-1, 2)}, "conformal")
        z = sp.Symbol("z", positive=True)
        y = sp.integrate((1 - z / zs) ** sp.Rational(1, 3), (z, 0, zs))
        self.assertEqual(sp.simplify(y - 3 * zs / 4), 0)

    def test_two_sided_is_their_solution(self):
        """KSS (2.18)-(2.26): e^{2A} = (1 - y/l_1)^{1/2} for y > 0 and (1 + y/l_2)^{1/2} for y < 0."""
        sp = self.sp
        _, g, X, P = self.published("two_sided")
        l1, l2 = P["ell_1"], P["ell_2"]
        at = {l1: sp.Rational(9, 10), l2: sp.Rational(17, 10)}
        for y, a2 in ((sp.Rational(1, 2), (1 - sp.Rational(1, 2) / l1) ** sp.Rational(1, 2)),
                      (sp.Rational(-6, 5), (1 - sp.Rational(6, 5) / l2) ** sp.Rational(1, 2))):
            self.same(g, sp.diag(-a2, a2, a2, a2, 1), {**at, X[4]: y}, f"two sides at y = {y}")

    def test_moving_is_their_dynamical_solution(self):
        """BCG (22): (1 - |z|/z_c - h tau)^{2/3}(-d tau^2 + dx^2 + dz^2), their tau here t and h gamma; the
        file's own line element is read with t as written, its c^2 set aside."""
        sp = self.sp
        _, g, X, P = self.published("moving")
        zs, gam = P["z_s"], P["gamma"]
        reader, _, _, _ = self.published("moving")
        omega2 = (1 - sp.Abs(X[4]) / zs - gam * X[0]) ** sp.Rational(2, 3)
        self.same(g, sp.diag(-1, 1, 1, 1, 1) * omega2,
                  {zs: sp.Rational(6, 5), gam: sp.Rational(3, 10), reader.c: sp.Rational(3, 2),
                   X[0]: sp.Rational(3, 4), X[4]: sp.Rational(-1, 3)}, "moving")

    def test_negative_cosmological_constant_is_their_solution(self):
        """KOP (3.28), (3.29): a^4 = a_0^4 sinh(omega|y - y_0|)/sinh(omega y_0), omega^2 = (8 kappa^2/3)|Lambda_B|,
        with kappa^2 = 2 and Lambda_B the constant potential V = -3 omega^2/16 the convention states."""
        sp = self.sp
        _, g, X, P = self.published("negative_cosmological_constant")
        ell, om = P["ell"], P["omega"]
        a4 = sp.sinh(om * sp.Abs(sp.Abs(X[4]) - ell)) / sp.sinh(om * ell)
        theirs = sp.diag(-1, 1, 1, 1, 0) * sp.sqrt(a4) + sp.diag(0, 0, 0, 0, 1)
        for y in (sp.Rational(1, 3), sp.Rational(-4, 5)):
            self.same(g, theirs, {ell: sp.Rational(13, 10), om: sp.Rational(7, 10), X[4]: y}, f"KOP at y = {y}")
        V = -3 * om ** 2 / 16
        self.assertEqual(sp.simplify(sp.Rational(8, 3) * 2 * sp.Abs(V) - om ** 2), 0)
        self.assertIn("V = -3\\omega^2/16", chart("negative_cosmological_constant")["convention"])

    def test_the_wall_has_positive_tension(self):
        """G^t_t = -2 sigma delta(y) on the wall, with sigma = 3/(4 l) > 0: the delta in the published mixed
        Einstein tensor, read off the wall's own value of f, is -3/(2l)."""
        sp = self.sp
        reader, _, X, P = self.published("proper")
        text = next(e["value"] for e in chart("proper")["einstein_tensor"]["variants"]["ul"]["nonzero"]
                    if e["indices"] == ["t", "t"])
        D = sp.Symbol("D")
        value = reader(text).xreplace({sp.DiracDelta(X[4]): D})
        on = sp.diff(value, D).subs(X[4], 0)
        for function, definition in reader.held.items():
            on = on.replace(lambda e, function=function: isinstance(e, sp.core.function.AppliedUndef)
                            and e.func == function.func,
                            lambda e, function=function, definition=definition:
                            definition.subs(dict(zip(function.args, e.args))))
        on = on.subs(P["ell"], sp.Rational(13, 10))
        self.assertAlmostEqual(float(on), -3 / (2 * 1.3), places=12)


class History(unittest.TestCase):
    """The History's numbers against the sources and the published charts."""

    def test_the_bound(self):
        """KSS find singularities on both sides for -4/3 < f'/f < 4/3 in their phi, with kinetic term
        (4/3)(d phi)^2 in their units, so the canonical phi of this page is sqrt(2/3) times theirs and the
        bound is (4/3) sqrt(3/2) = sqrt(8/3), which the two distances reach as l_2 runs to infinity."""
        self.assertAlmostEqual(4 / 3 * math.sqrt(3 / 2), math.sqrt(8 / 3), places=14)
        slope = lambda l1, l2: 2 * math.sqrt(6) / 3 * (l2 - l1) / (l2 + l1)  # noqa: E731
        self.assertAlmostEqual(slope(1.0, 1e12), math.sqrt(8 / 3), places=10)
        self.assertLess(abs(slope(0.9, 1.7)), math.sqrt(8 / 3))
        h = METRIC["history"]
        self.assertIn("|d\\ln\\sigma/d\\phi| < \\sqrt{8/3}", h)
        self.assertIn("\\sigma \\propto e^{\\sqrt{8/3}\\,\\phi}", h)

    def test_the_metric_and_the_distance(self):
        h = METRIC["history"]
        self.assertIn("ds^2 = (1 - |y|/\\ell)^{1/2}(-c^2dt^2 + d\\mathbf{x}^2) + dy^2", h)
        self.assertIn("\\sigma = \\frac{3}{4\\ell}", chart("proper")["convention"])
        self.assertIn("\\kappa = 8\\pi G_5/c^4 = 2", METRIC["convention"])

    def test_the_pressure(self):
        """BCG: on the moving wall the scale factor is (1 - 4ht/3)^{1/4} in proper time, so that the
        Friedmann equation in four dimensions holds rho proportional to a^{-8} and p = 5 rho/3."""
        w = 5 / 3
        self.assertAlmostEqual(3 * (1 + w), 8.0, places=14)
        self.assertIn("p = 5\\rho/3", METRIC["history"])


class Drawings(unittest.TestCase):
    """The drawings are of the members their notes name."""

    def test_the_members(self):
        import self_tuning_walls_drawings as sd
        self.assertAlmostEqual(sd.ZS, 4 / 3, places=14)
        self.assertAlmostEqual(float(sd.Z(1.0)), 4 / 3, places=12)
        self.assertAlmostEqual(float(sd.Z_two(1.0)), 4 * sd.L1 / 3, places=12)
        self.assertAlmostEqual(float(sd.Z_two(-2.0)), -4 * sd.L2 / 3, places=12)
        self.assertAlmostEqual(sd.REACH, 1 - 4 ** (-4 / 3), places=14)
        self.assertAlmostEqual(0.25 * (1 - sd.REACH) ** -0.75, 1.0, places=12)
        self.assertAlmostEqual(1 / sd.GAMMA, 8 / 3, places=14)
        self.assertGreater(sd.ZA_EDGE, 0)
        self.assertLess(abs(float(sd.Z_ads(0.3)) - sd._ads_distance(0.3)), 1e-10)

    def test_every_kind_is_drawn(self):
        for kind in ("diagrams", "conformal", "embedding", "curvature"):
            self.assertTrue((DATA / kind / "self_tuning_walls.json").exists(), kind)


if __name__ == "__main__":
    unittest.main()
