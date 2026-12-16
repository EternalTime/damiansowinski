"""The squashed Kaluza-Klein black holes:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_squashed_kaluza_klein_black_holes.py

What the published file states, held to the articles. Each chart's published line element is read through
the checker's own Reader at points and held to its source, Ishihara and Matsuno's (3)-(5) and (10)-(14) of
hep-th/0510094 and Ishihara, Kimura, Matsuno and Tomizawa's (4)-(10) of hep-th/0605030, and
to the Einstein-Maxwell equations of five dimensions at events, with a control that fails; the charts are
one spacetime pulled back; the horizons are at r_+ and r_-, the outer one oblate and the inner one prolate,
by the squashing function's (9); far away the asymptotic chart is flat spacetime of four dimensions with a
circle of radius r_inf; the published Kretschmann scalars tend to Ishihara and Matsuno's (16) far away and
to their (17) at r = 0, with the power k_0^4 where the article prints k_0^8; the drawings are of the
members their notes name. The tests of the charts need sympy and are skipped where it is absent.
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
METRIC = json.loads((DATA / "metrics" / "squashed_kaluza_klein_black_holes.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart at points against its source, in the chart x^0 = ct or x^0 = cT."""

    @classmethod
    def setUpClass(cls):
        import mpmath as mp
        import sympy as sp
        import verify_metrics as vm
        import squashed_kaluza_klein_black_holes as sq
        cls.mp, cls.sp, cls.vm, cls.sq = mp, sp, vm, sq

    def published(self, system):
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        line = c["line_element"].replace("c^2", "")
        g = self.sp.Matrix(self.vm.metric_from_line_element(reader, line, c["coords"]))
        return g, [reader.symbol[x] for x in c["coords"]], reader

    def symbols(self, reader):
        return {k: v for k, v in reader.parameters.items() if isinstance(v, self.sp.Symbol)}

    def test_each_chart_is_its_source_and_solves_einstein_maxwell(self):
        """At one event of each chart's first case: the published metric is the one the source's equations
        build, it solves the Einstein-Maxwell equations of five dimensions with the source's potential, a
        Chern-Simons term adds nothing, and with the potential's coefficient 1 the equations fail."""
        sp, sq = self.sp, self.sq
        for system in sq.CHARTS:
            g, s, reader = self.published(system)
            own = self.symbols(reader)
            mine, A = sq.metric(system, s, own)
            case, x, th = next(sq.events(system))
            at = {own[k]: v for k, v in case.items()}
            at.update({s[0]: sp.Rational(1, 3), s[1]: x, s[2]: th, s[3]: sp.Rational(2, 5), s[4]: sp.Rational(6, 5)})
            for i in range(5):
                for j in range(5):
                    self.assertLess(abs(complex(sp.N((g[i, j] - mine[i, j]).subs(at), 30))), 1e-25,
                                    f"{system}, slot {i}{j}")
            einstein, maxwell, source = sq.residuals(g, A, s, at)
            self.assertLess(max(einstein, maxwell, source), sq.TOLERANCE, system)
            control, _, _ = sq.residuals(g, [2 / sp.sqrt(3) * A[0], 0, 0, 0, 0], s, at)
            self.assertGreater(control, sq.CONTROL, f"{system}: the control passed")

    def test_the_charts_are_one_spacetime(self):
        """The asymptotic chart is the squashed one pulled back along Ishihara and Matsuno's (10)-(11), the
        extremal hole at n = 1 and M < N is the asymptotic chart at rho_+ = rho_-."""
        for system in ("asymptotic", "taub_nut"):
            _, s, reader = self.published(system)
            self.sq.check_pullback(system, s, self.symbols(reader))

    def test_horizons_and_their_shapes(self):
        """f vanishes at r_+ and r_-, and the squashing function is Ishihara and Matsuno's (9) there:
        k(r_+) = (r_inf^2 - r_-^2)/(r_inf^2 - r_+^2) >= 1 >= k(r_-), so the outer horizon is oblate and the
        inner one prolate, and both are round 3-spheres at r_- = r_+."""
        sp = self.sp
        _, s, reader = self.published("squashed")
        r = s[1]
        P = reader.parameters
        rp, rm, ri, f, k = P["r_+"], P["r_-"], P["r_infty"], P["f"], P["k"]
        self.assertEqual(sp.simplify(f.subs(r, rp)), 0)
        self.assertEqual(sp.simplify(f.subs(r, rm)), 0)
        self.assertEqual(sp.simplify(k.subs(r, rp) - (ri ** 2 - rm ** 2) / (ri ** 2 - rp ** 2)), 0)
        self.assertEqual(sp.simplify(k.subs(r, rp) * k.subs(r, rm)), 1)
        for case in self.sq.CASES["squashed"]:
            at = {rp: case["r_+"], rm: case["r_-"], ri: case["r_infty"]}
            self.assertGreater(k.subs(r, rp).subs(at), 1)
            self.assertLess(k.subs(r, rm).subs(at), 1)
        self.assertEqual(sp.simplify(k.subs(r, rp).subs(rm, rp)), 1)

    def test_far_away_is_a_twisted_circle_over_flat_spacetime(self):
        """As rho -> infinity the asymptotic chart tends to Ishihara and Matsuno's (15), -c^2dT^2 + drho^2 +
        rho^2 dOmega^2 + (r_inf^2/4)(dpsi + cos theta dphi)^2, with r_inf^2/4 = (rho_0 + rho_+)(rho_0 + rho_-), so
        the circle of psi in [0, 4 pi) has radius r_inf."""
        sp = self.sp
        g, s, reader = self.published("asymptotic")
        rho, th = s[1], s[2]
        P = reader.parameters
        r0, rp, rm = P["rho_0"], P["rho_+"], P["rho_-"]
        self.assertEqual(sp.limit(g[0, 0], rho, sp.oo), -1)
        self.assertEqual(sp.limit(g[1, 1], rho, sp.oo), 1)
        self.assertEqual(sp.limit(g[2, 2] / rho ** 2, rho, sp.oo), 1)
        self.assertEqual(sp.simplify(sp.limit(g[4, 4], rho, sp.oo) - (r0 + rp) * (r0 + rm)), 0)
        self.assertEqual(sp.simplify(sp.limit(g[3, 4], rho, sp.oo) - (r0 + rp) * (r0 + rm) * sp.cos(th)), 0)

    def kretschmann(self, system):
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        return reader(c["kretschmann"].removeprefix("K = ")), [reader.symbol[x] for x in c["coords"]], reader

    def test_the_kretschmann_scalar_at_the_singularity_and_far_away(self):
        """The published scalar of the squashed chart times r^12 k_0^4/(r_+^4 r_-^4) tends to 508 as r -> 0,
        Ishihara and Matsuno's (17) with k_0 = k(0) to the fourth power where their article prints the eighth;
        that of the asymptotic chart times rho^6 tends to their (16),
        12((rho_+ + rho_-)^2 - rho_+ rho_- + 2(rho_0 + rho_+)(rho_0 + rho_-))."""
        sp, mp = self.sp, self.mp
        K, s, reader = self.kretschmann("squashed")
        P = reader.parameters
        rp, rm, ri = P["r_+"], P["r_-"], P["r_infty"]
        case = {rp: sp.Integer(1), rm: sp.Rational(1, 2), ri: sp.Integer(3)}
        k0 = ((ri ** 2 - rp ** 2) * (ri ** 2 - rm ** 2) / ri ** 4).subs(case)
        lead = sp.limit((K * s[1] ** 12).subs(case).subs(s[2], sp.Rational(7, 10)), s[1], 0)
        self.assertEqual(sp.nsimplify(lead * k0 ** 4 / sp.Rational(1, 16)), 508)
        self.assertNotEqual(sp.nsimplify(lead * k0 ** 8 / sp.Rational(1, 16)), 508)
        K, s, reader = self.kretschmann("asymptotic")
        P = reader.parameters
        r0, rp, rm = P["rho_0"], P["rho_+"], P["rho_-"]
        far = sp.limit((K * s[1] ** 6).subs({r0: sp.Rational(1, 2), rp: 2, rm: 1}), s[1], sp.oo)
        want = (12 * ((rp + rm) ** 2 - rp * rm + 2 * (r0 + rp) * (r0 + rm))).subs({r0: sp.Rational(1, 2), rp: 2, rm: 1})
        self.assertEqual(sp.simplify(far - want), 0)


class Drawings(unittest.TestCase):
    """The drawings are of the members their notes name: r_+ = 3r_inf/4 and r_- = 9r_inf/16, whose asymptotic
    chart has rho_0 = 35r_inf/128, rho_+ = 45r_inf/128 and rho_- = 81r_inf/640, and whose tortoise coordinate
    has dr_*/dr = k/f."""

    def test_the_members(self):
        import squashed_kaluza_klein_black_holes_drawings as sd
        rp, rm, ri = sd.RP, sd.RM, sd.RINF
        k0 = (ri ** 2 - rp ** 2) * (ri ** 2 - rm ** 2) / ri ** 4
        self.assertAlmostEqual(math.sqrt(k0), sd.SQRT_K0, places=15)
        self.assertAlmostEqual(ri * math.sqrt(k0) / 2, sd.RHO0, places=15)
        self.assertAlmostEqual(sd.RHO0 * rp ** 2 / (ri ** 2 - rp ** 2), sd.RHO_P, places=15)
        self.assertAlmostEqual(sd.RHO0 * rm ** 2 / (ri ** 2 - rm ** 2), sd.RHO_M, places=15)
        self.assertAlmostEqual(2 * math.sqrt((sd.RHO0 + sd.RHO_P) * (sd.RHO0 + sd.RHO_M)), ri, places=15)
        self.assertEqual(float(sd.rstar(0.0)), 0.0)
        for r in (0.1, 0.5, 0.65, 0.9, 0.99):
            slope = (float(sd.rstar(r + 1e-7)) - float(sd.rstar(r - 1e-7))) / 2e-7
            self.assertAlmostEqual(slope / float(sd.k_of(r) / sd.f_of(r)), 1.0, places=5)
        for root, kappa, residue in ((rp, sd.KAPPA[0], sd.RESIDUES[0]), (rm, sd.KAPPA[1], sd.RESIDUES[1])):
            fp = 2 * root * (2 * root * root - rp * rp - rm * rm) / root ** 4
            self.assertAlmostEqual(abs(fp) / (2 * float(sd.k_of(root))), kappa, places=14)
            self.assertAlmostEqual(abs(residue), 1 / (2 * kappa), places=14)

    def test_every_kind_is_drawn(self):
        for kind in ("diagrams", "conformal", "embedding", "curvature"):
            self.assertTrue((DATA / kind / "squashed_kaluza_klein_black_holes.json").exists(), kind)


if __name__ == "__main__":
    unittest.main()
