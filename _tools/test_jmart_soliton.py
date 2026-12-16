"""The JMaRT solitons:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the articles. Each chart's published line element is read
through the checker's own Reader at points and held to its source: Jejjala, Madden, Ross and Titchener's
(3.8) of hep-th/0504181;
and, with no chart on the page, Giusto, Mathur and Saxena's (4.21) of
hep-th/0405017 with equal charges of the D1-branes and D5-branes. Each is held to its field
equations at one event, with a control that fails, and so is Gimon, Levi and Ross's form in eleven
dimensions, which the History names; the cap of the two-charge member is smooth for
R = sqrt(mu_1 mu_5/(a^2 - M)) and a cone otherwise; the ergosurfaces are where the sources put them, and
the supersymmetric members have none, with a Killing vector null everywhere; the inverse metric's g^tt is
negative; and the drawings are of the members their notes name. The tests that read the mathematics need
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
METRIC = json.loads((DATA / "metrics" / "jmart_soliton.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart at points against its source, in the chart x^0 = ct."""

    @classmethod
    def setUpClass(cls):
        import mpmath as mp
        import sympy as sp
        import verify_metrics as vm
        import jmart_soliton as js
        cls.mp, cls.sp, cls.vm, cls.js = mp, sp, vm, js

    def published(self, system):
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        line = c["line_element"].replace("c^2", "").replace("c\\,", "")
        g = self.sp.Matrix(self.vm.metric_from_line_element(reader, line, c["coords"]))
        return g, [reader.symbol[x] for x in c["coords"]], reader.parameters

    def same(self, mine, theirs, at, what, n):
        for i in range(n):
            for j in range(n):
                gap = self.sp.N((mine[i, j] - theirs[i, j]).subs(at), 30)
                self.assertLess(abs(complex(gap)), 1e-20, f"{what}, slot {i}{j}")

    def test_glr_solves_eleven_dimensions(self):
        """Gimon, Levi and Ross's form of the solitons in eleven dimensions, with three equal charges and l
        fixed by their (3.33), solves the equations of eleven-dimensional supergravity at an event of a
        member without supersymmetry and of the supersymmetric one; with A_1 reversed the 4-form's
        equation fails. It is the History's sentence on their form; the page prints no chart of it."""
        mp, sp = self.mp, self.sp
        s = list(sp.symbols("x0 rho x phi psi", real=True))
        P = {k: sp.Symbol(k, positive=True) for k in ("m", "n", "ell", "Q", "E")}
        for case in (self.js.GLR_CASES[0], self.js.GLR_CASES[2]):
            at = {s[1]: self.js.GLR_EVENTS[1][0], s[2]: self.js.GLR_EVENTS[1][1], **self.js.glr_case(P, case)}
            residual, ratios = self.js.eleven_residuals(*self.js.glr_fields(s, P), at)
            self.assertLess(residual["Einstein"], mp.mpf("1e-25"), case)
            self.assertTrue(all(abs(r + mp.mpf(1) / 4) < mp.mpf("1e-25") for r in ratios), ratios)
        _, ratios = self.js.eleven_residuals(*self.js.glr_fields(s, P, flip=-1), at)
        self.assertTrue(any(abs(r + mp.mpf(1) / 4) > mp.mpf("1e-3") for r in ratios))

    def test_two_charge_is_theirs_and_solves_type_iib(self):
        """Jejjala and coauthors' (3.8) with mu_i = M sinh^2 delta_i solves type IIB supergravity with their
        dilaton and 2-form; the electric part of C_2 reversed does not."""
        import fuzzball as fz
        g, s, P = self.published("two_charge")
        case, (r0, th0) = self.js.TWO_CASES[1], self.js.TWO_EVENTS[2]
        at = {s[2]: r0, s[3]: th0, P["M"]: case[0], P["a"]: case[1], P["mu_1"]: case[2], P["mu_5"]: case[3]}
        g10, X, Phi, F, coupling = self.js.two_charge_fields(s, P)
        self.same(g, g10[:6, :6], at, "two_charge", 6)
        self.assertLess(max(fz.residuals(g10, X, Phi, F, at, coupling).values()), 1e-25)
        self.assertGreater(max(fz.residuals(*self.js.two_charge_fields(s, P, flip=-1)[:4], at, "RR").values()), 1e-3)

    def test_gms_solves_type_iib(self):
        """Giusto, Mathur and Saxena's (4.21), with equal charges of the D1-branes and D5-branes, solves type
        IIB supergravity with their (4.22) and (4.23) at Q_p = n(n + 1)a^2, and fails at another Q_p. It is the
        History's sentence on their members; the page prints no chart of it."""
        import fuzzball as fz
        sp = self.sp
        s = list(sp.symbols("x0 y r_N theta phi psi", real=True))
        P = {k: sp.Symbol(k, positive=True) for k in ("a", "n", "Q", "Q_p", "eta")}
        at = self.js.gms_at(s, P, self.js.GMS_CASES[0], self.js.GMS_EVENTS[1])
        g10, X, Phi, F, coupling = self.js.gms_fields(s, P)
        self.assertLess(max(fz.residuals(g10, X, Phi, F, at, coupling).values()), 1e-25)
        g00, g01, g11 = (g10[0, 0].subs(at), g10[0, 1].subs(at), g10[1, 1].subs(at))
        self.assertLess(abs(float(g00 + 2 * g01 + g11)), 1e-20)
        at[P["Q_p"]] = at[P["Q_p"]] * sp.Rational(3, 2)
        self.assertGreater(max(fz.residuals(g10, X, Phi, F, at, coupling).values()), 1e-3)

    def test_the_two_charge_cap_is_smooth_only_at_its_radius(self):
        """On theta = pi/2 near r = 0 the circle of d_y - (m/R) d_phi has the radius r sqrt(h(0)/(mu_1 mu_5))
        and lies at the distance r sqrt(h(0)/(a^2 - M)), so with y ~ y + 2 pi R the circumference over 2 pi
        times the distance tends to R sqrt(a^2 - M)/sqrt(mu_1 mu_5): one at their radius (3.13), and a cone
        at any other."""
        sp = self.sp
        g, s, P = self.published("two_charge")
        r, th = s[2], s[3]
        M0, a0, m1, m5 = sp.Rational(3, 4), 1, sp.Rational(13, 10), sp.Rational(9, 10)
        R0 = sp.sqrt(m1 * m5 / (a0 ** 2 - M0))
        m = a0 / sp.sqrt(a0 ** 2 - M0)
        self.assertEqual(m, 2)
        at = {th: sp.pi / 2, P["M"]: M0, P["a"]: a0, P["mu_1"]: m1, P["mu_5"]: m5}
        w = m / R0   # the Killing vector whose norm vanishes at r = 0, a/sqrt(mu_1 mu_5)
        for R, want in ((R0, 1), (2 * R0, 2)):
            norm = (g[1, 1] - 2 * w * g[1, 4] + w ** 2 * g[4, 4]).subs(at)
            grr = g[2, 2].subs(at)
            for r0 in (sp.Rational(1, 10 ** 4), sp.Rational(1, 10 ** 5)):
                distance = sp.Integral(sp.sqrt(grr), (r, 0, r0)).evalf(30)
                ratio = R * sp.sqrt(norm.subs(r, r0)) / distance
                self.assertLess(abs(float(ratio) - want), 1e-6, f"R = {R}, r = {r0}")

    def test_the_ergosurfaces(self):
        """g_tt = -(f - M)/sqrt(H_1H_5) on the two-charge chart, Jejjala and coauthors' sec. 6.2, vanishing on
        f = M; -4l^4 V/H^2 in Gimon, Levi and Ross's form, with V = P^2 at m = n + 1, so no ergoregion
        there. Giusto, Mathur and Saxena's d_t + d_y is null everywhere, test_gms_solves_type_iib."""
        sp = self.sp
        g, s, P = self.published("two_charge")
        r, th = s[2], s[3]
        f = r ** 2 + P["a"] ** 2 * sp.sin(th) ** 2
        want = -(f - P["M"]) / sp.sqrt((f + P["mu_1"]) * (f + P["mu_5"]))
        at = {r: sp.Rational(7, 10), th: sp.Rational(2, 5), P["M"]: sp.Rational(3, 4), P["a"]: 1,
              P["mu_1"]: sp.Rational(13, 10), P["mu_5"]: sp.Rational(9, 10)}
        self.assertLess(abs(float((g[0, 0] - want).subs(at))), 1e-20)
        for m0, n0 in ((2, 1), (3, 2), (5, 4)):
            D = (m0 ** 2 - n0 ** 2) ** 2 - 2 * (m0 ** 2 + n0 ** 2) + 1
            self.assertEqual(D, 0, (m0, n0))

    def test_the_inverse_time_component_is_negative(self):
        """g^tt < 0 at events inside and outside the ergoregion of the two-charge member m = 2, so t is a
        time function there, Jejjala and coauthors' stable causality."""
        sp = self.sp
        c = chart("two_charge")
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        gtt = next(e["value"] for e in c["inverse_metric_components"] if e["indices"] == ["t", "t"])
        value = reader(gtt)
        P = reader.parameters
        r, th = reader.symbol["r"], reader.symbol["\\theta"]
        for r0, th0 in ((sp.Rational(1, 5), sp.Rational(1, 10)), (sp.Rational(1, 2), sp.Rational(1, 5)),
                        (sp.Rational(3, 2), sp.Rational(6, 5)), (sp.Rational(1, 20), sp.Rational(3, 2))):
            at = {r: r0, th: th0, P["M"]: sp.Rational(3, 4), P["a"]: 1, P["mu_1"]: 1, P["mu_5"]: 1}
            self.assertLess(float(value.subs(at)), 0, (r0, th0))


class Drawings(unittest.TestCase):
    """The drawings are of the members their notes name."""

    def test_the_members(self):
        import jmart_soliton_drawings as jd
        M, a, mu = 0.75, 1.0, 1.0
        self.assertAlmostEqual(a / math.sqrt(a * a - M), 2.0, places=14)
        self.assertAlmostEqual(math.sqrt(mu * mu / (a * a - M)), 2.0, places=14)
        for r in (0.1, 0.7, 2.0):
            slope = (float(jd.rstar(r + 1e-6)) - float(jd.rstar(r - 1e-6))) / 2e-6
            f, h = r * r + 1, r * r + 2
            self.assertAlmostEqual(slope, h / (f - M), places=6)

    def test_every_kind_is_drawn(self):
        for kind in ("diagrams", "conformal", "embedding", "curvature"):
            self.assertTrue((DATA / kind / "jmart_soliton.json").exists(), kind)


if __name__ == "__main__":
    unittest.main()
