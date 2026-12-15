"""Spacelike branes:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the articles. Each chart's published line element is read
through the checker's own Reader at points and held to its source, written out here from the arXiv
texts: Gutperle and Strominger, hep-th/0202210, eqs. (5.15) and (5.26), their t written sigma; Wang,
hep-th/0403094, eq. (2.1) at M = 0 and e = Q, his tau and z written rho and w; Kruczenski, Myers, and
Peet, hep-th/0204144, eqs. (12), (25) and (28), their t written u and their theta written gamma; and
Townsend and Wohlfarth, hep-th/0303097, eqs. (10) to (14), times L^2, the length their units set to one. The maps between the two charts of each
brane, the published curvature, and the History's statements about Townsend and Wohlfarth's universe
at n = 7 are held to the same sources. The tests that read the mathematics need sympy and mpmath and
are skipped where they are absent.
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
METRIC = json.loads((DATA / "metrics" / "spacelike_branes.json").read_text(encoding="utf-8"))
SYSTEMS = ("s0_brane", "s0_rn", "sm5_brane", "sm5_kmp", "tw_einstein")


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart at points against its source."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        import spacelike_branes as sb
        cls.sp, cls.vm, cls.sb = sp, vm, sb

    def published(self, system):
        c = chart(system)
        key = (self.sb.METRIC, system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], (),
                                held=self.sb.HELD.get(key, ()), rates=self.sb.RATES.get(key))
        g = self.sp.Matrix(self.vm.metric_from_line_element(reader, c["line_element"], c["coords"]))
        for _ in range(3):
            g = g.subs(reader.held).doit() if reader.held else g
        return reader, g

    def close(self, a, b, what):
        gap = self.sp.N(a - b, 30)
        self.assertLess(abs(complex(gap)), 1e-20, what)

    def test_s0_brane_is_gs_5_15(self):
        sp = self.sp
        R, g = self.published("s0_brane")
        tau, chi = R.symbol["\\tau"], R.symbol["\\chi"]
        Q, t0 = R.parameters["Q"], R.parameters["tau_0"]
        # (5.2) with (5.14): -dtau^2/lambda^2 + lambda^2 dz^2 + R^2 dH_2^2.
        lam2 = t0 ** 2 * (tau ** 2 - t0 ** 2) / (Q ** 2 * tau ** 2)
        R2 = Q ** 2 * tau ** 2 / t0 ** 2
        theirs = sp.diag(-1 / lam2, lam2, R2, R2 * sp.sinh(chi) ** 2)
        at = {tau: sp.Rational(7, 3), chi: sp.Rational(3, 4), Q: sp.Rational(3, 2), t0: sp.Rational(5, 4)}
        for a in range(4):
            for b in range(4):
                self.close(g[a, b].subs(at), theirs[a, b].subs(at), f"s0_brane slot {a}{b}")

    def test_s0_rn_is_wang_2_1_and_the_first_chart(self):
        sp = self.sp
        R, g = self.published("s0_rn")
        rho, chi = R.symbol["\\rho"], R.symbol["\\chi"]
        Q = R.parameters["Q"]
        f = 1 - Q ** 2 / rho ** 2
        theirs = sp.diag(-1 / f, f, rho ** 2, rho ** 2 * sp.sinh(chi) ** 2)
        at = {rho: sp.Rational(9, 4), chi: sp.Rational(1, 2), Q: sp.Rational(3, 2)}
        for a in range(4):
            self.close(g[a, a].subs(at), theirs[a, a].subs(at), f"s0_rn slot {a}{a}")
        # rho = Q tau/tau_0 and w = tau_0 z/Q carry it onto the first chart.
        R1, g1 = self.published("s0_brane")
        tau, t0 = R1.symbol["\\tau"], R1.parameters["tau_0"]
        Q1 = R1.parameters["Q"]
        jac = [Q1 / t0, t0 / Q1, 1, 1]
        there = {rho: Q1 * tau / t0, Q: Q1, chi: R1.symbol["\\chi"]}
        at = {tau: sp.Rational(7, 3), R1.symbol["\\chi"]: sp.Rational(3, 4), Q1: sp.Rational(3, 2), t0: sp.Rational(5, 4)}
        for a in range(4):
            self.close((g[a, a].xreplace(there) * jac[a] ** 2).subs(at), g1[a, a].subs(at), f"s0_rn onto s0_brane, slot {a}{a}")

    def test_sm5_brane_is_gs_5_26(self):
        sp = self.sp
        R, g = self.published("sm5_brane")
        s, s0, ell = R.symbol["\\sigma"], R.parameters["sigma_0"], R.parameters["ell"]
        chi, al, be = R.symbol["\\chi"], R.symbol["\\alpha"], R.symbol["\\beta"]
        q = 2 * sp.sqrt(6) * ell ** 3
        C = sp.cosh(sp.sqrt(24) * (s - s0))
        warp = (q ** 2 / 24) ** sp.Rational(1, 3) * C ** sp.Rational(2, 3) / sp.sinh(3 * s) ** sp.Rational(8, 3)
        h4 = [1, sp.sinh(chi) ** 2, sp.sinh(chi) ** 2 * sp.sin(al) ** 2, sp.sinh(chi) ** 2 * sp.sin(al) ** 2 * sp.sin(be) ** 2]
        # Their x_i written sqrt(ell) x_i, so the page's g_xx is ell times theirs.
        theirs = [-warp] + [ell * (q ** 2 / 24) ** sp.Rational(-1, 6) / C ** sp.Rational(1, 3)] * 6 + [warp * sp.sinh(3 * s) ** 2 * h for h in h4]
        at = {s: sp.Rational(2, 3), s0: sp.Rational(1, 5), ell: sp.Rational(6, 5), chi: sp.Rational(1, 2), al: 1, be: sp.Rational(2, 3)}
        for a in range(11):
            self.close(g[a, a].subs(at), theirs[a].subs(at), f"sm5_brane slot {a}{a}")

    def test_sm5_kmp_is_kmp_28_and_gs(self):
        sp = self.sp
        R, g = self.published("sm5_kmp")
        u, om, gam = R.symbol["u"], R.parameters["omega"], R.parameters["gamma"]
        chi = R.symbol["\\chi"]
        # (25): alpha, beta = 1 +- (omega/u)^3; (12) at k_1 = -k~ = sqrt(8/3).
        alpha, beta = 1 + (om / u) ** 3, 1 - (om / u) ** 3
        k = sp.sqrt(sp.Rational(8, 3))
        F = sp.cos(gam) ** 2 * (beta / alpha) ** (-k) + sp.sin(gam) ** 2 * (beta / alpha) ** k
        warp = F ** sp.Rational(2, 3) * (alpha * beta) ** sp.Rational(2, 3)
        at = {u: sp.Rational(17, 10), om: sp.Rational(6, 5), gam: sp.Rational(1, 2), chi: sp.Rational(1, 3),
              R.symbol["\\alpha"]: 1, R.symbol["\\beta"]: sp.Rational(1, 2)}
        self.close(g[0, 0].subs(at), (-warp).subs(at), "sm5_kmp g_uu")
        self.close(g[1, 1].subs(at), (F ** sp.Rational(-1, 3)).subs(at), "sm5_kmp g_y1y1")
        self.close(g[7, 7].subs(at), (warp * u ** 2).subs(at), "sm5_kmp g_chichi")

    def test_tw_einstein_is_tw_10_to_13(self):
        sp = self.sp
        R, g = self.published("tw_einstein")
        t, n, kap = R.symbol["t"], R.parameters["n"], R.parameters["kappa"]
        lam = sp.sqrt(3 * (n + 2) / n)
        K = lam / ((n - 1) * kap * sp.sinh(lam * (-t)))
        S = sp.exp(-(n + 2) * t / (2 * (n - 1))) * K ** (n / (2 * (n - 1)))
        L = R.parameters["L"]
        at = {t: sp.Rational(-2, 5), n: 7, kap: sp.Rational(3, 2), L: sp.Rational(5, 4), R.symbol["r"]: 1, R.symbol["\\theta"]: 1}
        self.close(g[0, 0].subs(at), (-L ** 2 * S ** 6).subs(at), "tw_einstein g_tt")
        self.close(g[1, 1].subs(at), (L ** 2 * S ** 2).subs(at), "tw_einstein g_rr")

    def test_the_curvature_published(self):
        self.assertEqual(chart("s0_brane")["ricci_scalar"], "R = 0")
        self.assertEqual(chart("s0_rn")["ricci_scalar"], "R = 0")
        self.assertEqual(chart("s0_brane")["kretschmann"], "K = \\dfrac{56\\tau_0^8}{Q^4\\,\\tau^8}")
        self.assertEqual(chart("s0_rn")["kretschmann"], "K = \\dfrac{56Q^4}{\\rho^8}")


@unittest.skipUnless(importlib.util.find_spec("mpmath") is not None, "needs mpmath")
class History(unittest.TestCase):
    """Townsend and Wohlfarth's universe at n = 7, from S(t) of their (11) and (12) and m(t) of (14):
    with L = dlnS/dt = -(n + 2) m/(2(n - 1)) and deta = S^3 dt, d^2S/deta^2 has the sign of dL/dt - 2L^2."""

    def setUp(self):
        import mpmath
        mpmath.mp.dps = 30
        self.mp = mpmath
        n = 7
        lam = mpmath.sqrt(mpmath.mpf(3) * (n + 2) / n)
        self.lnS = lambda t: (-(n + 2) * t / (2 * (n - 1))
                              + mpmath.mpf(n) / (2 * (n - 1)) * mpmath.log(lam / ((n - 1) * mpmath.sinh(-lam * t))))
        m = lambda t: 1 + mpmath.sqrt(mpmath.mpf(3) * n / (n + 2)) * mpmath.coth(lam * t)  # noqa: E731
        L = lambda t: -(n + 2) * m(t) / (2 * (n - 1))  # noqa: E731
        dm = lambda t: 3 - mpmath.mpf(n + 2) * (m(t) - 1) ** 2 / n  # noqa: E731
        self.acc = lambda t: -(n + 2) * dm(t) / (2 * (n - 1)) - 2 * L(t) ** 2  # noqa: E731
        self.n = n

    def test_the_interval_of_acceleration_and_its_growth(self):
        mp = self.mp
        t1 = mp.findroot(self.acc, (-1.0, -0.5), solver="bisect")
        t2 = mp.findroot(self.acc, (-0.1, -0.03), solver="bisect")
        self.assertAlmostEqual(float(t1), -0.73417, places=4)
        self.assertAlmostEqual(float(t2), -0.06361, places=4)
        self.assertGreater(self.acc(mp.mpf("-0.3")), 0)
        self.assertLess(self.acc(mp.mpf("-1.2")), 0)
        efolds = self.lnS(t2) - self.lnS(t1)
        self.assertEqual(round(float(efolds), 2), 1.11)
        self.assertEqual(round(float(mp.exp(efolds)), 2), 3.04)

    def test_the_two_ends(self):
        """S grows as eta^(1/3) early and as (eta - eta_0)^(n/(n + 2)) late: d ln S/d ln(eta - eta_0)."""
        mp = self.mp
        n = self.n
        S = lambda t: mp.exp(self.lnS(t))  # noqa: E731
        eta = lambda a, b: mp.quad(lambda x: S(x) ** 3, [a, b])  # noqa: E731
        # Early: eta from t = -inf, and the slope d ln S/d ln eta = (d ln S/dt) eta/S^3.
        t_early = mp.mpf(-12)
        e_early = eta(-mp.inf, t_early)
        dlnS = mp.diff(self.lnS, t_early)
        self.assertAlmostEqual(float(dlnS * e_early / S(t_early) ** 3), 1 / 3, places=3)
        # Late: t -> 0-, eta - eta_0 diverges, slope -> n/(n + 2) with eta measured from any point.
        t_late = mp.mpf("-1e-7")
        e_late = eta(mp.mpf("-0.5"), t_late)
        dlnS = mp.diff(self.lnS, t_late)
        self.assertAlmostEqual(float(dlnS * e_late / S(t_late) ** 3), n / (n + 2), places=2)


class Drawings(unittest.TestCase):
    """Every kind of drawing is on file, with a view for every chart's spacetime diagram."""

    def test_every_kind_is_drawn(self):
        for kind in ("diagrams", "conformal", "embedding", "curvature"):
            self.assertTrue((DATA / kind / "spacelike_branes.json").exists(), kind)
        drawn = json.loads((DATA / "diagrams" / "spacelike_branes.json").read_text(encoding="utf-8"))
        text = json.dumps(drawn)
        for system in SYSTEMS:
            self.assertIn(system, text, system)


if __name__ == "__main__":
    unittest.main()
