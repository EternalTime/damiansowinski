"""Bubbles of nothing:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the articles. Each chart's published line element is read
through the checker's own Reader at points and held to its source, written out here from the arXiv
texts: Dowker, Gauntlett, Gibbons and Horowitz, hep-th/9507143, eqs. (3.24), (3.25) and (3.26), with
their mu written r_0^2, alpha written beta and x^5 written chi; Aharony, Fabinger, Horowitz and
Silverstein, hep-th/0204158, eqs. (2.3), (3.1) and (3.7); Balasubramanian and Ross, hep-th/0205290,
eqs. (2) to (4), with their l written L; and Birmingham and Rinaldi, hep-th/0205246, eqs. (3) and (4)
at d = 4. The periods and identifications each convention states, the History's statements about
Witten's bubble, and the drawings' member are held to the same sources. The tests that read the
mathematics need sympy and are skipped where it is absent.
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
METRIC = json.loads((DATA / "metrics" / "black_hole_bubbles.json").read_text(encoding="utf-8"))
SYSTEMS = ("witten", "static", "kerr", "kerr_milne", "kerr_five", "ads_five", "ads_four")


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
        cls.values = {"r_0": sp.Rational(11, 10), "beta": sp.Rational(7, 10), "L": sp.Rational(23, 10)}

    def published(self, system):
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        g = self.sp.Matrix(self.vm.metric_from_line_element(reader, c["line_element"], c["coords"]))
        return reader, g

    def at(self, reader, point):
        out = {reader.symbol[k]: v for k, v in point.items()}
        out.update({reader.parameters[k]: v for k, v in self.values.items() if k in reader.parameters})
        return out

    def same(self, g, theirs, at, what):
        n = g.shape[0]
        for a in range(n):
            for b in range(n):
                gap = self.sp.N((g[a, b] - theirs[a, b]).subs(at), 30)
                self.assertLess(abs(complex(gap)), 1e-25, f"{what}, slot {a}{b}")

    def test_witten_is_dggh_3_26_and_afhs_2_3(self):
        sp = self.sp
        reader, g = self.published("witten")
        tau, r, th = (reader.symbol[k] for k in ("\\tau", "r", "\\theta"))
        r0 = reader.parameters["r_0"]
        f = 1 - r0 ** 2 / r ** 2
        theirs = sp.diag(-r ** 2, 1 / f, r ** 2 * sp.cosh(tau) ** 2, r ** 2 * sp.cosh(tau) ** 2 * sp.sin(th) ** 2, f)
        point = {"\\tau": sp.Rational(3, 10), "r": sp.Rational(17, 10), "\\theta": sp.Rational(9, 10),
                 "\\phi": sp.Rational(1, 5), "\\chi": sp.Rational(1, 10)}
        self.same(g, theirs, self.at(reader, point), "Witten's chart")

    def test_static_is_dggh_3_25(self):
        sp = self.sp
        reader, g = self.published("static")
        r, th = reader.symbol["r"], reader.symbol["\\theta"]
        r0 = reader.parameters["r_0"]
        f = 1 - r0 ** 2 / r ** 2
        theirs = sp.diag(-r ** 2 * sp.cos(th) ** 2, 1 / f, r ** 2, r ** 2 * sp.sin(th) ** 2, f)
        point = {"t": sp.Rational(3, 10), "r": sp.Rational(17, 10), "\\theta": sp.Rational(9, 10),
                 "\\phi": sp.Rational(1, 5), "\\chi": sp.Rational(1, 10)}
        self.same(g, theirs, self.at(reader, point), "the static chart")

    def kerr_four(self, time):
        """AFHS (3.1) in tau, or (3.7) in t = sinh(tau), with the coordinates (time, r, phi, chi)."""
        sp = self.sp
        system = "kerr" if time == "\\tau" else "kerr_milne"
        reader, g = self.published(system)
        x, r = reader.symbol[time], reader.symbol["r"]
        r0, b = reader.parameters["r_0"], reader.parameters["beta"]
        if time == "\\tau":
            S, C2, lapse = r ** 2 + b ** 2 * sp.sinh(x) ** 2, sp.cosh(x) ** 2, r ** 2 + b ** 2 * sp.sinh(x) ** 2
        else:
            S, C2 = r ** 2 + b ** 2 * x ** 2, 1 + x ** 2
            lapse = S / C2
        theirs = sp.zeros(4)
        theirs[0, 0] = -lapse
        theirs[1, 1] = S / (r ** 2 - b ** 2 - r0 * r)
        theirs[2, 2] = (r ** 2 - b ** 2) * C2 - r0 * r / S * b ** 2 * C2 ** 2
        theirs[3, 3] = 1 - r0 * r / S
        theirs[2, 3] = theirs[3, 2] = -r0 * r / S * b * C2
        point = {time: sp.Rational(2, 5), "r": sp.Rational(29, 10), "\\phi": sp.Rational(1, 5), "\\chi": sp.Rational(1, 10)}
        self.same(g, theirs, self.at(reader, point), system)

    def test_kerr_is_afhs_3_1(self):
        self.kerr_four("\\tau")

    def test_kerr_milne_is_afhs_3_7(self):
        self.kerr_four("t")

    def test_kerr_five_is_dggh_3_24(self):
        sp = self.sp
        reader, g = self.published("kerr_five")
        r, th = reader.symbol["r"], reader.symbol["\\theta"]
        r0, b = reader.parameters["r_0"], reader.parameters["beta"]
        mu, rho2 = r0 ** 2, r ** 2 - b ** 2 * sp.cos(th) ** 2
        theirs = sp.zeros(5)
        theirs[0, 0] = -r ** 2 * sp.cos(th) ** 2
        theirs[1, 1] = rho2 / (r ** 2 - b ** 2 - mu)
        theirs[2, 2] = rho2
        theirs[3, 3] = sp.sin(th) ** 2 * (r ** 2 - b ** 2) - mu / rho2 * b ** 2 * sp.sin(th) ** 4
        theirs[4, 4] = 1 - mu / rho2
        theirs[3, 4] = theirs[4, 3] = -mu / rho2 * b * sp.sin(th) ** 2
        point = {"t": sp.Rational(3, 10), "r": sp.Rational(21, 10), "\\theta": sp.Rational(4, 5),
                 "\\phi": sp.Rational(1, 5), "\\chi": sp.Rational(1, 10)}
        self.same(g, theirs, self.at(reader, point), "the Kerr bubble of five dimensions")

    def test_ads_is_br_2_and_bir_3(self):
        sp = self.sp
        for system, d in (("ads_five", 5), ("ads_four", 4)):
            reader, g = self.published(system)
            tau, r = reader.symbol["\\tau"], reader.symbol["r"]
            r0, L = reader.parameters["r_0"], reader.parameters["L"]
            f = 1 + r ** 2 / L ** 2 - r0 ** (d - 3) / r ** (d - 3)
            sphere = [r ** 2 * sp.cosh(tau) ** 2]
            if d == 5:
                sphere.append(r ** 2 * sp.cosh(tau) ** 2 * sp.sin(reader.symbol["\\theta"]) ** 2)
            theirs = sp.diag(-r ** 2, 1 / f, *sphere, f)
            point = {"\\tau": sp.Rational(3, 10), "r": sp.Rational(17, 10), "\\phi": sp.Rational(1, 5),
                     "\\chi": sp.Rational(1, 10)}
            if d == 5:
                point["\\theta"] = sp.Rational(9, 10)
            self.same(g, theirs, self.at(reader, point), system)

    def test_the_curvature_published(self):
        """Ricci flat, or R_mu_nu = -((D - 1)/L^2) g_mu_nu with Ricci scalar -D(D - 1)/L^2, and Witten's K."""
        for system in SYSTEMS:
            c = chart(system)
            if system.startswith("ads"):
                self.assertEqual(c["ricci_scalar"], "R = -\\dfrac{20}{L^2}" if system == "ads_five" else "R = -\\dfrac{12}{L^2}")
            else:
                self.assertEqual(c["ricci_scalar"], "R = 0", system)
                self.assertEqual(c["ricci_tensor"]["variants"]["ll"]["nonzero"], [], system)
        self.assertEqual(chart("witten")["kretschmann"], "K = \\dfrac{72r_0^4}{r^8}")
        self.assertEqual(chart("static")["kretschmann"], "K = \\dfrac{72r_0^4}{r^8}")


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Bubble(unittest.TestCase):
    """The periods the conventions and domains state, and the History's statements about Witten's bubble."""

    def test_the_periods(self):
        import sympy as sp
        r, r0, L, b = sp.symbols("r r_0 L beta", positive=True)
        # Schwarzschild's bubble of D dimensions has period 4 pi r_0/(D - 3) (AFHS after (2.3)).
        for D in (4, 5):
            f = 1 - (r0 / r) ** (D - 3)
            self.assertEqual(sp.simplify(4 * sp.pi / sp.diff(f, r).subs(r, r0) - 4 * sp.pi * r0 / (D - 3)), 0)
        self.assertIn("\\chi \\in [0, 2\\pi r_0)", chart("witten")["domains"])
        self.assertIn("4\\pi r_0/(D - 3)", METRIC["history"])
        # The bubbles of anti-de Sitter space: BR (3) and BiR (4) at their r_b.
        for d, stated in ((5, "2\\pi L^2r_b/(2r_b^2 + L^2)"), (4, "4\\pi L^2r_b/(3r_b^2 + L^2)")):
            self.assertTrue(any(stated in x for x in chart(f"ads_{'five' if d == 5 else 'four'}")["domains"]))
            for r0v, Lv in ((1.1, 2.3), (0.7, 0.9)):
                f = lambda x: 1 + x * x / Lv ** 2 - (r0v / x) ** (d - 3)  # noqa: E731
                rb = float(sp.nsolve(f(r), r, r0v))
                df = 2 * rb / Lv ** 2 + (d - 3) * r0v ** (d - 3) / rb ** (d - 2)
                want = (2 * math.pi * Lv ** 2 * rb / (2 * rb ** 2 + Lv ** 2) if d == 5
                        else 4 * math.pi * Lv ** 2 * rb / (3 * rb ** 2 + Lv ** 2))
                self.assertAlmostEqual(4 * math.pi / df, want, places=12)
                if d == 5:
                    self.assertAlmostEqual(rb ** 2, Lv ** 2 / 2 * (math.sqrt(1 + 4 * r0v ** 2 / Lv ** 2) - 1), places=12)
                else:
                    self.assertAlmostEqual(rb ** 3 + Lv ** 2 * rb, r0v * Lv ** 2, places=12)

    def test_the_kerr_identification(self):
        """xi = d_chi + Omega d_phi vanishes on the bubble and closes with period 2 pi R (AFHS (3.2), DGGH (3.10))."""
        for r0, beta in ((1.3, 0.7), (1.0, 1.0)):
            rb = (r0 + math.sqrt(r0 ** 2 + 4 * beta ** 2)) / 2
            R, Omega = 2 * r0 * rb / math.sqrt(r0 ** 2 + 4 * beta ** 2), beta / (r0 * rb)

            def norm(r, tau=0.4):
                S = r * r + beta ** 2 * math.sinh(tau) ** 2
                C2 = math.cosh(tau) ** 2
                gpp = (r * r - beta ** 2) * C2 - r0 * r / S * beta ** 2 * C2 ** 2
                return 1 - r0 * r / S + 2 * Omega * (-r0 * r / S * beta * C2) + Omega ** 2 * gpp
            self.assertAlmostEqual(norm(rb), 0.0, places=12)
            h = 1e-6
            A = (rb * rb + beta ** 2 * math.sinh(0.4) ** 2) / (2 * rb - r0)
            slope = (norm(rb + h) - norm(rb - h)) / (2 * h)
            self.assertAlmostEqual(slope / (4 * A), 1 / R ** 2, places=7)
        # At beta = 0, r_b = r_0 and R = 2 r_0: the period 4 pi r_0 of the bubble of four dimensions.
        r0 = 1.3
        rb = (r0 + math.sqrt(r0 ** 2)) / 2
        self.assertAlmostEqual(2 * r0 * rb / math.sqrt(r0 ** 2), 2 * r0, places=14)

    def test_the_history_statements(self):
        """The bubble's area 4 pi r_0^2 cosh^2 tau, least at tau = 0, and its wall de Sitter space of three
        dimensions of radius r_0, from Witten's chart."""
        import sympy as sp
        import verify_metrics as vm
        c = chart("witten")
        reader = vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        g = sp.Matrix(vm.metric_from_line_element(reader, c["line_element"], c["coords"]))
        tau, r, th = (reader.symbol[k] for k in ("\\tau", "r", "\\theta"))
        r0 = reader.parameters["r_0"]
        on = {r: r0}
        area = sp.integrate(sp.sqrt(sp.factor(g[2, 2] * g[3, 3]).subs(on)).subs(sp.sin(th), sp.Abs(sp.sin(th))), (th, 0, sp.pi)) * 2 * sp.pi
        for t in (0, sp.Rational(3, 10), sp.Rational(17, 10)):
            gap = sp.N((area - 4 * sp.pi * r0 ** 2 * sp.cosh(tau) ** 2).subs({tau: t, r0: sp.Rational(11, 10)}), 30)
            self.assertLess(abs(complex(gap)), 1e-25)
        self.assertEqual(sp.simplify(g[0, 0].subs(on) + r0 ** 2), 0)
        self.assertIn("$4\\pi r_0^2$", METRIC["history"])
        self.assertIn("$\\cosh^2\\tau$", METRIC["history"])
        self.assertIn("$2\\pi r_0$", METRIC["history"])


class Drawings(unittest.TestCase):
    """The drawings are of the members their notes name."""

    def test_the_members(self):
        import black_hole_bubbles_drawings as bd
        self.assertAlmostEqual(bd.RB_KERR, (1 + math.sqrt(5)) / 2, places=14)
        self.assertAlmostEqual(bd.RB_FIVE, math.sqrt(2), places=14)
        self.assertAlmostEqual(bd.RB_ADS5 ** 4 + bd.RB_ADS5 ** 2 - 1, 0.0, places=14)
        self.assertAlmostEqual(bd.RB_ADS4 ** 3 + bd.RB_ADS4 - 1, 0.0, places=14)
        self.assertAlmostEqual(float(bd.Z_witten(math.cosh(1.5))), 1.5, places=12)
        self.assertAlmostEqual(float(bd.Z_kerr(bd.RB_KERR)), 0.0, places=12)

    def test_every_kind_is_drawn(self):
        for kind in ("diagrams", "conformal", "embedding", "curvature"):
            self.assertTrue((DATA / kind / "black_hole_bubbles.json").exists(), kind)
        diagrams = json.loads((DATA / "diagrams" / "black_hole_bubbles.json").read_text(encoding="utf-8"))
        self.assertEqual(sorted(diagrams["systems"]), sorted(SYSTEMS))


if __name__ == "__main__":
    unittest.main()
