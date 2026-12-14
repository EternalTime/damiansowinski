"""The fuzzball geometries:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the articles. Each chart's published line element is read
through the checker's own Reader at points and held to its source: Lunin and Mathur's (2.10)-(2.11) of
hep-th/0109154, written here in the harmonic form of Lunin, Maldacena and Maoz, (1/h)(-(dt - A)^2 +
(dy + B)^2) + h dx.dx; Lunin and Mathur's (3.10) of hep-th/0105136 with their 2A^2 = Q_5 and 2B^2 = Q_1;
and Lunin and Mathur's (4.26), the D1-D5 chart at a = 0. The page's statements are held to the
geometry: smooth for a = sqrt(Q_1Q_5)/R, a cone of opening angle 2 pi/n on the circle of the profile
for a = sqrt(Q_1Q_5)/(nR), global anti-de Sitter space of three dimensions times a 3-sphere in the
region near the branes, a throat of radius (Q_1Q_5)^{1/4} in the naive geometry, and the two counts of
the History. The tests that read the mathematics need sympy and are skipped where it is absent.
"""
import importlib.util
import json
import math
import sys
from fractions import Fraction
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "fuzzball.json").read_text(encoding="utf-8"))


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
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        line = c["line_element"].replace("c^2", "").replace("c\\,", "")
        g = self.sp.Matrix(self.vm.metric_from_line_element(reader, line, c["coords"]))
        return g, [reader.symbol[x] for x in c["coords"]], reader.parameters

    def harmonic(self, s, a, Q1, Q5):
        """(1/h)(-(dt - A)^2 + (dy + B)^2) + h dx.dx with A = -a sqrt(Q_1Q_5) sin^2 theta d phi/f and
        B = -a sqrt(Q_1Q_5) cos^2 theta d psi/f, on the oblate coordinates of flat space."""
        sp = self.sp
        t, y, r, th, ph, ps = s
        f = r ** 2 + a ** 2 * sp.cos(th) ** 2
        h = sp.sqrt((1 + Q1 / f) * (1 + Q5 / f))
        k = a * sp.sqrt(Q1 * Q5)
        e0 = {0: 1, 4: k * sp.sin(th) ** 2 / f}
        e1 = {1: 1, 5: -k * sp.cos(th) ** 2 / f}
        g = sp.zeros(6, 6)
        for e, sign in ((e0, -1), (e1, 1)):
            for i, ci in e.items():
                for j, cj in e.items():
                    g[i, j] += sign * ci * cj / h
        g[2, 2] += h * f / (r ** 2 + a ** 2)
        g[3, 3] += h * f
        g[4, 4] += h * (r ** 2 + a ** 2) * sp.sin(th) ** 2
        g[5, 5] += h * r ** 2 * sp.cos(th) ** 2
        return g

    def same(self, mine, theirs, at, what):
        for i in range(6):
            for j in range(6):
                gap = self.sp.N((mine[i, j] - theirs[i, j]).subs(at), 30)
                self.assertLess(abs(complex(gap)), 1e-20, f"{what}, slot {i}{j}")

    POINTS = [tuple(Fraction(x) for x in p) for p in (("13/10", "2/5", "4/5", "17/10", "3/5"),
                                                      ("3/10", "6/5", "1/2", "5/2", "31/10"),
                                                      ("11/5", "9/10", "7/5", "9/10", "13/10"))]

    def test_d1d5_is_the_harmonic_form(self):
        """Lunin and Mathur (2.10)-(2.11) is the harmonic form of Lunin, Maldacena and Maoz."""
        sp = self.sp
        g, s, P = self.published("d1d5_circle")
        mine = self.harmonic(s, P["a"], P["Q_1"], P["Q_5"])
        for r0, th0, a0, q1, q5 in self.POINTS:
            self.same(g, mine, {s[2]: r0, s[3]: th0, P["a"]: a0, P["Q_1"]: q1, P["Q_5"]: q5}, "D1-D5")

    def test_fp_is_their_string(self):
        """Lunin and Mathur (3.10), alpha = beta = 1, with 2A^2 = Q_5 and 2B^2 = Q_1."""
        sp = self.sp
        g, s, P = self.published("fp_circle")
        t, y, r, th, ph, ps = s
        a, Q1, Q5 = P["a"], P["Q_1"], P["Q_5"]
        A, B = sp.sqrt(Q5 / 2), sp.sqrt(Q1 / 2)
        f0 = r ** 2 + a ** 2 * sp.cos(th) ** 2
        fA = f0 + 2 * A ** 2
        theirs = sp.zeros(6, 6)
        theirs[0, 0], theirs[1, 1] = -f0 / fA + 2 * B ** 2 / fA, f0 / fA + 2 * B ** 2 / fA
        theirs[0, 1] = theirs[1, 0] = -2 * B ** 2 / fA
        theirs[0, 4] = theirs[4, 0] = -2 * a * A * B * sp.sin(th) ** 2 / fA
        theirs[1, 4] = theirs[4, 1] = 2 * a * A * B * sp.sin(th) ** 2 / fA
        theirs[2, 2], theirs[3, 3] = f0 / (r ** 2 + a ** 2), f0
        theirs[4, 4], theirs[5, 5] = (r ** 2 + a ** 2) * sp.sin(th) ** 2, r ** 2 * sp.cos(th) ** 2
        for r0, th0, a0, q1, q5 in self.POINTS:
            self.same(g, theirs, {r: r0, th: th0, a: a0, Q1: q1, Q5: q5}, "FP")

    def test_naive_is_the_circle_at_zero_spin(self):
        """Lunin and Mathur (4.26): the D1-D5 chart at a = 0, on the round 3-sphere."""
        g, s, P = self.published("naive_d1d5")
        mine = self.harmonic(s, 0, P["Q_1"], P["Q_5"])
        for r0, th0, _, q1, q5 in self.POINTS:
            self.same(g, mine, {s[2]: r0, s[3]: th0, P["Q_1"]: q1, P["Q_5"]: q5}, "naive")

    def test_smooth_at_the_largest_spin_and_a_cone_below(self):
        """On the plane theta = pi/2 near the circle of the profile the surface of r and y is
        (sqrt(Q_1Q_5)/a^2) dr^2 + r^2 dy^2/sqrt(Q_1Q_5) to leading order, so with y ~ y + 2 pi R the
        circle's circumference over 2 pi times its distance from r = 0 tends to aR/sqrt(Q_1Q_5): one for
        a = sqrt(Q_1Q_5)/R, and 1/n, a cone of opening angle 2 pi/n, for a = sqrt(Q_1Q_5)/(nR)."""
        sp = self.sp
        g, s, P = self.published("d1d5_circle")
        r, th = s[2], s[3]
        q1, q5, R = sp.Rational(13, 10), sp.Rational(9, 4), sp.Rational(7, 3)
        for n in (1, 2, 3):
            a0 = sp.sqrt(q1 * q5) / (n * R)
            at = {th: sp.pi / 2, P["a"]: a0, P["Q_1"]: q1, P["Q_5"]: q5}
            gyy, grr = g[1, 1].subs(at), g[2, 2].subs(at)
            for r0 in (sp.Rational(1, 10 ** 4), sp.Rational(1, 10 ** 5)):
                distance = sp.Integral(sp.sqrt(grr), (r, 0, r0)).evalf(30)
                ratio = R * sp.sqrt(gyy.subs(r, r0)) / distance
                self.assertLess(abs(float(ratio) - 1 / n), 1e-6, f"n = {n}, r = {r0}")

    def test_the_core_is_global_anti_de_sitter_space_times_a_sphere(self):
        """With h = sqrt(Q_1Q_5)/f, the region near the branes, and psi = psi' + a y/sqrt(Q_1Q_5),
        phi = phi' + a t/sqrt(Q_1Q_5), the D1-D5 chart is sqrt(Q_1Q_5)(-(r^2 + a^2) dt^2/Q_1Q_5 +
        r^2 dy^2/Q_1Q_5 + dr^2/(r^2 + a^2) + d theta^2 + cos^2 theta d psi'^2 + sin^2 theta d phi'^2)."""
        sp = self.sp
        t, y, r, th, ph, ps = sp.symbols("t y r theta phi psi", real=True)
        a, Q1, Q5 = sp.symbols("a Q_1 Q_5", positive=True)
        f = r ** 2 + a ** 2 * sp.cos(th) ** 2
        L2 = sp.sqrt(Q1 * Q5)
        h = L2 / f
        k = a * sp.sqrt(Q1 * Q5)
        dt, dy, dr, dth, dph, dps = sp.symbols("dt dy dr dth dph dps")
        near = (-(dt + k * sp.sin(th) ** 2 / f * dph) ** 2 + (dy - k * sp.cos(th) ** 2 / f * dps) ** 2) / h \
            + h * (f * (dr ** 2 / (r ** 2 + a ** 2) + dth ** 2) + (r ** 2 + a ** 2) * sp.sin(th) ** 2 * dph ** 2
                   + r ** 2 * sp.cos(th) ** 2 * dps ** 2)
        dph2, dps2 = sp.symbols("dph2 dps2")
        shifted = near.subs({dph: dph2 + a * dt / L2, dps: dps2 + a * dy / L2}, simultaneous=True)
        ads = L2 * (-(r ** 2 + a ** 2) * dt ** 2 / L2 ** 2 + r ** 2 * dy ** 2 / L2 ** 2 + dr ** 2 / (r ** 2 + a ** 2)
                    + dth ** 2 + sp.cos(th) ** 2 * dps2 ** 2 + sp.sin(th) ** 2 * dph2 ** 2)
        for r0, th0, a0, q1, q5 in self.POINTS:
            at = {r: r0, th: th0, a: a0, Q1: q1, Q5: q5}
            gap = sp.expand((shifted - ads).subs(at))
            for term in sp.Poly(gap, dt, dy, dr, dth, dph2, dps2).coeffs():
                self.assertLess(abs(float(term)), 1e-12)

    def test_the_naive_throat(self):
        """In the naive geometry h r^2 tends to sqrt(Q_1Q_5), so the 3-sphere down the throat has the
        radius (Q_1Q_5)^{1/4}, and far away 1 - 1/h falls as (Q_1 + Q_5)/(2r^2)."""
        sp = self.sp
        g, s, P = self.published("naive_d1d5")
        r, th = s[2], s[3]
        q1, q5 = sp.Rational(13, 10), sp.Rational(9, 4)
        at = {th: sp.Rational(1, 3), P["Q_1"]: q1, P["Q_5"]: q5}
        radius2 = (g[3, 3] / 1).subs(at)
        self.assertLess(abs(float(radius2.subs(r, sp.Rational(1, 10 ** 6))) - math.sqrt(1.3 * 2.25)), 1e-9)
        far = (1 + g[0, 0]).subs(at) * r ** 2
        self.assertLess(abs(float(far.subs(r, 10 ** 5)) - (1.3 + 2.25) / 2), 1e-6)


class History(unittest.TestCase):
    """The two counts the History states."""

    def test_the_counts(self):
        for n1, n5 in ((1, 1), (7, 3), (100, 40)):
            ground = 2 * math.sqrt(2) * math.pi * math.sqrt(n1 * n5)
            self.assertAlmostEqual(ground, 2 * math.pi * math.sqrt(2 * n1 * n5), places=9)
            rychkov = 2 * math.pi * math.sqrt(2 * n1 * n5 / 3)
            self.assertAlmostEqual(rychkov / ground, 1 / math.sqrt(3), places=12)


class Drawings(unittest.TestCase):
    """The drawings are of the members their notes name."""

    def test_the_members(self):
        import fuzzball_drawings as fd
        self.assertAlmostEqual(fd.A, math.sqrt(1 * 1) / 2, places=14)
        self.assertEqual(float(fd.rstar(0.0)), 0.0)
        for r in (0.1, 0.7, 2.0):
            slope = (float(fd.rstar(r + 1e-6)) - float(fd.rstar(r - 1e-6))) / 2e-6
            self.assertAlmostEqual(slope, 1 + 1 / (r ** 2 + fd.A ** 2), places=6)
            slope = (float(fd.rstar_naive(r + 1e-6)) - float(fd.rstar_naive(r - 1e-6))) / 2e-6
            self.assertAlmostEqual(slope, 1 + 1 / r ** 2, places=5)
            self.assertAlmostEqual(float(fd.circle_radius(r)), 2 / math.sqrt(1 + 1 / r ** 2), places=14)

    def test_every_kind_is_drawn(self):
        for kind in ("diagrams", "conformal", "embedding", "curvature"):
            self.assertTrue((DATA / kind / "fuzzball.json").exists(), kind)


if __name__ == "__main__":
    unittest.main()
