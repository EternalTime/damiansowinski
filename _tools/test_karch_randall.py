"""The Karch-Randall wall:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the articles. Each chart's published line element is read
through the checker's own Reader at points and held to its source: Karch and Randall's eqs. (3), (30),
(31) and (33) of hep-th/0011156, with their signature (+,-,-,-,-) and their dimensionless time written
ct/l; DeWolfe, Freedman, Gubser and Karch's eqs. (16), (17) and (30); and Karch and Randall's eqs. (5),
(8) and (9) of hep-th/0105132. The wall's delta in the Ricci scalar is held to the tension the History
states, that tension to Randall and Sundrum's as r_0 grows, and the drawings to the member they draw.
The tests that read the mathematics need sympy and are skipped where it is absent.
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
METRIC = json.loads((DATA / "metrics" / "karch_randall.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart at points against its source."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.vm = sp, vm

    def published(self, system):
        """The published metric, c kept, with its held names written out."""
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], (),
                                held=self.vm.HELD.get(("karch_randall", system), ()))
        g = self.sp.Matrix(self.vm.metric_from_line_element(reader, c["line_element"], c["coords"]))
        g = g.xreplace(reader.held).doit()
        return reader, g, [reader.symbol[x] for x in c["coords"]], reader.parameters

    def same(self, mine, theirs, at, what):
        for a in range(5):
            for b in range(5):
                gap = self.sp.N((mine[a, b] - theirs[a, b]).subs(at), 30)
                self.assertLess(abs(complex(gap)), 1e-20, f"{what}, slot {a}{b}")

    def at(self, reader, P, extra):
        sp = self.sp
        return {P["L"]: sp.Rational(13, 10), P["r_0"]: sp.Rational(9, 10), reader.c: sp.Rational(3, 2), **extra}

    def test_global_is_their_eqs_30_and_31(self):
        """ds^2 = L^2 cosh^2((r_0 - |r|)/L) ds_4^2 + dr^2, ds_4^2 = (-d tau^2 + d rho^2 + sin^2 rho dOmega^2)/cos^2 rho,
        tau = ct/l, l = L cosh(r_0/L)."""
        sp = self.sp
        reader, g, X, P = self.published("global")
        t, rho, th, ph, r = X
        L, r0, c = P["L"], P["r_0"], reader.c
        w = L ** 2 * sp.cosh((r0 - sp.Abs(r)) / L) ** 2 / sp.cos(rho) ** 2
        ell = L * sp.cosh(r0 / L)
        theirs = sp.diag(-w * c ** 2 / ell ** 2, w, w * sp.sin(rho) ** 2, w * sp.sin(rho) ** 2 * sp.sin(th) ** 2, 1)
        for rv in (sp.Rational(2, 5), sp.Rational(-7, 4)):
            self.same(g, theirs, self.at(reader, P, {rho: sp.Rational(3, 7), th: sp.Rational(5, 9), r: rv}), f"global at r = {rv}")

    def test_horospheric_is_dewolfe_et_al(self):
        sp = self.sp
        reader, g, X, P = self.published("horospheric")
        t, x1, x2, x3, r = X
        L, r0, c = P["L"], P["r_0"], reader.c
        a2 = sp.cosh((r0 - sp.Abs(r)) / L) ** 2 / sp.cosh(r0 / L) ** 2
        e = sp.exp(2 * x3 / (L * sp.cosh(r0 / L)))
        theirs = sp.diag(-a2 * e * c ** 2, a2 * e, a2 * e, a2, 1)
        for rv in (sp.Rational(2, 5), sp.Rational(-7, 4)):
            self.same(g, theirs, self.at(reader, P, {x3: sp.Rational(5, 11), r: rv}), f"horospheric at r = {rv}")

    def test_de_sitter_is_their_eq_3(self):
        """Their dS_4 warp factor sinh((c - |r|)/L), normalised to 1 on the wall, over de Sitter space of
        radius L sinh(r_0/L) in flat slicing."""
        sp = self.sp
        reader, g, X, P = self.published("de_sitter")
        t, x1, x2, x3, r = X
        L, r0, c = P["L"], P["r_0"], reader.c
        a2 = sp.sinh((r0 - sp.Abs(r)) / L) ** 2 / sp.sinh(r0 / L) ** 2
        b2 = sp.exp(2 * c * t / (L * sp.sinh(r0 / L)))
        theirs = sp.diag(-a2 * c ** 2, a2 * b2, a2 * b2, a2 * b2, 1)
        for rv in (sp.Rational(2, 5), sp.Rational(-3, 5)):
            self.same(g, theirs, self.at(reader, P, {t: sp.Rational(1, 3), r: rv}), f"de Sitter at r = {rv}")

    def test_poincare_one_side_is_their_eqs_5_and_9(self):
        """L^2(dv^2/v^2 + v^2 dx^2) with v = 1/z; the wall x = C/v has l^2 = L^2(1 + C^2), C = sinh(r_0/L)."""
        sp = self.sp
        reader, g, X, P = self.published("poincare_one_side")
        z = X[4]
        L, r0, c = P["L"], P["r_0"], reader.c
        f = L ** 2 / z ** 2
        self.same(g, sp.diag(-f * c ** 2, f, f, f, f), self.at(reader, P, {z: sp.Rational(3, 4)}), "Poincare")
        C = sp.sinh(sp.Rational(9, 10) / sp.Rational(13, 10))
        self.assertAlmostEqual(float(1 + C ** 2), float(sp.cosh(sp.Rational(9, 13)) ** 2), places=14)
        self.assertIn("w = z\\sinh(r_0/L)", " ".join(chart("poincare_one_side")["domains"]))

    def test_global_one_side_is_their_eq_33(self):
        sp = self.sp
        reader, g, X, P = self.published("global_one_side")
        t, chi, psi, th, ph = X
        L, r0, c = P["L"], P["r_0"], reader.c
        s2 = L ** 2 * sp.sinh(chi) ** 2
        theirs = sp.diag(-sp.cosh(chi) ** 2 * c ** 2 / sp.cosh(r0 / L) ** 2, L ** 2, s2, s2 * sp.sin(psi) ** 2,
                         s2 * sp.sin(psi) ** 2 * sp.sin(th) ** 2)
        self.same(g, theirs, self.at(reader, P, {chi: sp.Rational(6, 5), psi: sp.Rational(2, 3), th: sp.Rational(5, 9)}),
                  "global, one side")

    def test_the_delta_on_the_wall_is_the_tension(self):
        """R's delta is (8/3)(8 pi G_5/c^4) sigma, with sigma = 3c^4 tanh(r_0/L)/(4 pi G_5 L) below the
        critical tension and coth above it, which rises to Randall and Sundrum's 3c^4/(4 pi G_5 L)."""
        sp = self.sp
        for system, hyperbolic in (("global", sp.tanh), ("horospheric", sp.tanh), ("de_sitter", sp.coth)):
            c = chart(system)
            reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], (),
                                    held=self.vm.HELD.get(("karch_randall", system), ()))
            R = reader(c["ricci_scalar"].removeprefix("R = ")).xreplace(reader.held).doit()
            r = reader.symbol["r"]
            P = reader.parameters
            D = sp.Symbol("D")
            coefficient = sp.diff(R.xreplace({sp.DiracDelta(r): D}), D).subs(r, 0)
            L, r0 = sp.Rational(13, 10), sp.Rational(9, 10)
            kappa_sigma = 6 * hyperbolic(r0 / L) / L
            gap = sp.N(coefficient.subs({P["L"]: L, P["r_0"]: r0}) - sp.Rational(8, 3) * kappa_sigma, 30)
            self.assertLess(abs(complex(gap)), 1e-20, system)
        self.assertIn("\\sigma = 3c^4\\tanh(r_0/L)/(4\\pi G_5L)", METRIC["history"])
        self.assertIn("3c^4/(4\\pi G_5L)", METRIC["history"])
        rs = json.loads((DATA / "metrics" / "randall_sundrum.json").read_text(encoding="utf-8"))
        self.assertIn("3kc^4/4\\pi G_5", rs["coordinates"][0]["parameters"][0]["description"])
        self.assertAlmostEqual(math.tanh(40.0), 1.0, places=14)

    def test_the_wall_is_conformally_flat(self):
        for c in METRIC["coordinates"]:
            self.assertEqual(c["weyl_tensor"]["variants"][c["weyl_tensor"]["default"]]["nonzero"], [], c["id"])


class Drawings(unittest.TestCase):
    """The drawings are of the member their notes name, r_0 = L."""

    def test_the_member(self):
        import karch_randall_drawings as kd
        self.assertAlmostEqual(kd.ELL, math.cosh(1.0), places=14)
        self.assertAlmostEqual(float(kd.Z(80.0)), kd.EDGE, places=12)
        self.assertAlmostEqual(kd.EDGE, math.cosh(1.0) * (math.atan(math.sinh(1.0)) + math.pi / 2), places=14)
        # The slice stops where the radius changes as fast as r: sinh(|r| - r_0) = cosh(r_0).
        self.assertAlmostEqual(math.sinh(kd.REACH - kd.R0) / math.cosh(kd.R0), 1.0, places=12)
        self.assertGreater(float(kd.Z_ds(0.999)), 5.0)
        self.assertAlmostEqual(kd.WALL_W, math.sinh(1.0), places=14)

    def test_every_kind_is_drawn(self):
        for kind in ("diagrams", "conformal", "embedding", "curvature"):
            self.assertTrue((DATA / kind / "karch_randall.json").exists(), kind)


if __name__ == "__main__":
    unittest.main()
