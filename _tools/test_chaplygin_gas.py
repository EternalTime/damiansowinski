"""The Chaplygin gas universe:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the gas's own equations. Each chart's published line element is
read through the checker's own Reader at points and held to the Friedmann universe whose density is the
conservation law's, integrated here step by step; each published chart passes its own checks again. The
formulas the History, the parameters and the Related entries print are held to the Friedmann equations,
and the drawings to the members they draw. The tests that read the mathematics need sympy and are skipped
where it is absent.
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
METRIC = json.loads((DATA / "metrics" / "chaplygin_gas.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def density(a, A, B, alpha=1.0):
    """The gas's density, its closed form."""
    return (A + B / a ** (3 * (1 + alpha))) ** (1 / (1 + alpha))


def pressure(rho, A, alpha=1.0):
    """The gas's pressure over c^2."""
    return -A / rho ** alpha


def simpson(f, lo, hi, n=4000):
    h = (hi - lo) / n
    return h / 3 * sum((1 if k in (0, n) else 4 if k % 2 else 2) * f(lo + k * h) for k in range(n + 1))


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart at points against the Friedmann universe of the gas, in the chart x^0 = ct."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.vm = sp, vm

    def published(self, system):
        c = chart(system)
        key = ("chaplygin_gas", system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], (), held=self.vm.HELD.get(key, ()),
                                rates=self.vm.RATES.get(key))
        g = self.vm.metric_from_line_element(reader, c["line_element"].replace("c^2dt^2", "dt^2"), c["coords"])
        g = self.sp.Matrix(g).xreplace(reader.held).doit() if reader.held else self.sp.Matrix(g)
        return reader, g, [reader.symbol[x] for x in c["coords"]], reader.parameters

    def test_the_scale_factor_is_the_time_of_the_gas(self):
        """g_aa = -l^2/(a^2 F) is -(c dt/da)^2 at 8 pi G/3 = c = 1, where l^2 = A^{-1/(1+alpha)} and H^2 = rho."""
        _, g, X, P = self.published("scale_factor")
        for A, B, alpha, a in ((1.3, 0.7, 1.0, 0.8), (0.6, 2.1, 0.3, 1.4), (2.0, -0.4, 1.0, 1.1), (0.9, 0.5, -2.5, 0.9)):
            rho = density(a, A, B, alpha)
            at = {X[0]: a, P["n"]: 3 * (1 + alpha), P["b"]: B / A, P["ell"]: A ** (-0.5 / (1 + alpha))}
            self.assertAlmostEqual(float(g[0, 0].subs(at)) * a * a * rho, -1.0, places=10)
            for i in (1, 2, 3):
                self.assertAlmostEqual(float(g[i, i].subs(at)), a * a, places=12)

    def test_the_curved_space(self):
        """g_aa = -(c dt/da)^2 with H^2 = rho - k/a^2, and space a^2(dr^2/(1 - kr^2) + r^2 dOmega^2)."""
        _, g, X, P = self.published("curved_scale_factor")
        for k, a in ((1.0, 2.2), (-1.0, 0.7), (0.0, 1.1)):
            A, B, alpha = 1.3, 0.7, 1.0
            rate2 = density(a, A, B, alpha) - k / a ** 2
            at = {X[0]: a, X[1]: 0.4, X[2]: 0.9, P["n"]: 6, P["b"]: B / A, P["k"]: k, P["ell"]: A ** -0.25}
            self.assertAlmostEqual(float(g[0, 0].subs(at)) * a * a * rate2, -1.0, places=10)
            self.assertAlmostEqual(float(g[1, 1].subs(at)), a * a / (1 - k * 0.16), places=10)
            self.assertAlmostEqual(float(g[3, 3].subs(at)), (a * 0.4 * math.sin(0.9)) ** 2, places=10)

    def test_the_scalar_field_is_the_time_of_the_same_universe(self):
        """a^6 = b/sinh^2(3 psi), and c dt = l sqrt(cosh 3 psi) d psi/|sinh 3 psi| at 8 pi G/3 = c = 1."""
        _, g, X, P = self.published("scalar_field")
        A, B = 1.7, 0.6
        for psi in (-0.9, -0.3, -0.05):
            at = {X[0]: psi, P["b"]: B / A, P["ell"]: A ** -0.25}
            a = math.sqrt(float(g[1, 1].subs(at)))
            self.assertAlmostEqual(a ** 6 * math.sinh(3 * psi) ** 2, B / A, places=10)
            rho = density(a, A, B)
            self.assertAlmostEqual(rho, math.sqrt(A) * math.cosh(3 * psi), places=10)
            # (d psi/dt)^2 = rho + p and g_psipsi = -1/(rho + p).
            self.assertAlmostEqual(float(g[0, 0].subs(at)) * (rho + pressure(rho, A)), -1.0, places=10)
            V = math.sqrt(A) / 2 * (math.cosh(3 * psi) + 1 / math.cosh(3 * psi))
            self.assertAlmostEqual(V, (rho - pressure(rho, A)) / 2, places=10)

    def test_every_published_chart_passes_its_checks(self):
        """The Einstein equations of the gas, and the scalar field's, on the charts as published."""
        import chart_printer as cp
        import chaplygin_gas as cg
        for system in cg.CHARTS:
            spec = cg.chart_spec(system)
            published = chart(system)
            for field in ("line_element", "domains", "coords"):
                self.assertEqual(published[field], spec["system"][field], system)
            self.assertEqual([p["symbol"] for p in published["parameters"]], spec["system"]["parameters"], system)
            built = cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"],
                             spec.get("printer"), spec.get("pretty"), spec.get("time"), None, spec.get("reduce"), None,
                             cg.HELD.get(("chaplygin_gas", system), ()))
            cg.chart_check(built, system)


class Gas(unittest.TestCase):
    """The formulas the page prints, against the conservation law and the Friedmann equations in units with
    8 pi G/3 = c = 1, where H^2 = rho - k/a^2 and the second derivative of a is -(a/2)(rho + 3p)."""

    def test_the_density_solves_the_conservation_law(self):
        for A, B, alpha in ((1.3, 0.7, 1.0), (0.6, 2.1, 0.3), (2.0, -0.4, 1.0)):
            rho = density(1.0, A, B, alpha)
            steps = 20000
            h = math.log(2) / steps
            slope = lambda r: -3 * (r + pressure(r, A, alpha))  # noqa: E731
            for _ in range(steps):
                k1 = slope(rho)
                k2 = slope(rho + h * k1 / 2)
                k3 = slope(rho + h * k2 / 2)
                k4 = slope(rho + h * k3)
                rho += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
            self.assertAlmostEqual(rho, density(2.0, A, B, alpha), places=9)
        self.assertIn("\\rho = \\sqrt{A + B/a^6}", METRIC["history"])
        self.assertIn("\\rho^{1+\\alpha} = A + B/a^{3(1+\\alpha)}", METRIC["history"])
        described = {p["symbol"]: p["description"] for p in chart("scale_factor")["parameters"]}
        self.assertIn("\\rho^{n/3} = A + B/a^n", described["b"])

    def test_the_acceleration_starts_at_a_sixth_power_of_half_b(self):
        A, B = 1.3, 0.7
        rho = density((B / (2 * A)) ** (1 / 6), A, B)
        self.assertAlmostEqual(rho + 3 * pressure(rho, A), 0.0, places=12)
        self.assertIn("until $a^6 = B/(2A)$", METRIC["history"])

    def test_the_closed_form_of_the_proper_time(self):
        A, B = 1.3, 0.7
        b, ell = B / A, A ** -0.25
        closed = lambda a: ell / 6 * (math.log(((1 + b / a ** 6) ** 0.25 + 1) / ((1 + b / a ** 6) ** 0.25 - 1))  # noqa: E731
                                      - 2 * math.atan((1 + b / a ** 6) ** 0.25) + math.pi)
        for a in (0.6, 1.0, 1.7):
            # a = s^2 takes the square root of the bang out of the integral of da/(a sqrt(rho)).
            whole = simpson(lambda s: 2 / (s * math.sqrt(density(s * s, A, B))) if s else 0.0, 1e-9, math.sqrt(a))
            self.assertAlmostEqual(closed(a), whole, places=7)
        self.assertIn("6ct/\\ell = \\ln((q + 1)/(q - 1)) - 2\\arctan q + \\pi", chart("cosmic")["parameters"][2]["description"])

    def test_the_late_gas_is_a_constant_and_a_stiff_fluid(self):
        """rho = sqrt A + B/(2 sqrt A a^6) + ..., and p = -sqrt A + B/(2 sqrt A a^6) + ..., not the sqrt(B/4A) printed."""
        A, B, a = 1.3, 0.7, 20.0
        rho = density(a, A, B)
        self.assertAlmostEqual((rho - math.sqrt(A)) * a ** 6, B / (2 * math.sqrt(A)), places=6)
        self.assertAlmostEqual((pressure(rho, A) + math.sqrt(A)) * a ** 6, B / (2 * math.sqrt(A)), places=6)
        self.assertNotAlmostEqual(B / (2 * math.sqrt(A)), math.sqrt(B / (4 * A)), places=2)

    def test_the_speed_of_sound(self):
        A, B, a = 1.3, 0.7, 0.9
        rho, h = density(a, A, B), 1e-5
        slope = (pressure(rho + h, A) - pressure(rho - h, A)) / (2 * h)
        self.assertAlmostEqual(math.sqrt(slope), math.sqrt(A) / rho, places=8)
        self.assertIn("c\\sqrt{A}/\\rho", METRIC["history"])

    def test_the_closed_universe_at_rest(self):
        A = 1.3
        a0 = (3 * A) ** -0.25
        B = 2 * A * a0 ** 6
        rho = density(a0, A, B)
        self.assertAlmostEqual(rho - 1 / a0 ** 2, 0.0, places=12)
        self.assertAlmostEqual(rho + 3 * pressure(rho, A), 0.0, places=12)
        self.assertIn("a_0^2 = 3c^2/(8\\pi G\\sqrt{3A})", METRIC["history"])
        self.assertIn("B = 2Aa_0^6", METRIC["history"])

    def test_the_phantom_gas_and_its_end(self):
        """B < 0: the density grows toward sqrt A from a least scale factor, where it vanishes."""
        A, B = 1.3, -0.7
        least = (-B / A) ** (1 / 6)
        self.assertLess(density(least * (1 + 1e-9), A, B), 1e-3)
        self.assertLess(density(1.2, A, B), density(2.0, A, B))
        self.assertAlmostEqual(density(50.0, A, B), math.sqrt(A), places=8)
        self.assertEqual(chart("scale_factor")["domains"][4], "a^n > -b")

    def test_the_early_potential_is_an_exponential(self):
        """The potential tends to (sqrt A/4) e^{3|psi|}, slope 3 in units with 8 pi G/3 = 1, which is sqrt 3 at 8 pi G = 1."""
        psi = -6.0
        V = 0.5 * (math.cosh(3 * psi) + 1 / math.cosh(3 * psi))
        self.assertAlmostEqual(V / (0.25 * math.exp(3 * abs(psi))), 1.0, places=12)
        self.assertAlmostEqual(3 / math.sqrt(3), math.sqrt(3), places=12)
        text = next(r["text"] for r in METRIC["related"] if r["id"] == "exponential_scalar_universes")
        self.assertIn("\\frac{1}{4}\\sqrt{A}\\,e^{3|\\psi|}", text)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Drawings(unittest.TestCase):
    """The drawings are of n = 6 at l = 1: the flat universe at b = 1 and the closed ones at k = 1, b = 1/5."""

    def test_the_flat_universe_of_the_drawings(self):
        import chaplygin_gas_drawings as dr
        end = simpson(lambda s: 2 / (s ** 3 * (1 + s ** -12) ** 0.25) if s else 0.0, 1e-9, 1.0)
        end += simpson(lambda u: 1 / (1 + u ** 6) ** 0.25, 0.0, 1.0)
        self.assertAlmostEqual(dr.eta_end(), end, places=7)
        self.assertEqual(round(dr.eta_end(), 3), 2.942)
        for a in (0.3, 0.9, 2.5):
            partial = simpson(lambda s: 2 / (s ** 3 * (1 + s ** -12) ** 0.25) if s else 0.0, 1e-9, math.sqrt(a))
            self.assertAlmostEqual(float(dr.eta_of(a)), partial, places=7)
            self.assertAlmostEqual(float(dr.scale_of(dr.time_of(a))), a, places=10)
        self.assertEqual(round(float(dr.time_of(dr.TURN_A)), 3), 0.549)
        self.assertAlmostEqual(float(dr.psi_of(dr.TURN_A)), dr.TURN_PSI, places=12)

    def test_the_closed_universes_of_the_drawings(self):
        """Each integrates (da/d tau)^2 = a^2 (a^2 F - 1), and d(ct) = a d tau, from its turn."""
        import chaplygin_gas_drawings as dr
        self.assertLess(dr.CLOSED_B, 2 / (3 * math.sqrt(3)))
        x1, x2 = dr.turns()
        self.assertEqual((round(math.sqrt(x1), 3), round(math.sqrt(x2), 3)), (0.457, 0.937))
        rate = lambda a: math.sqrt(a ** 4 + dr.CLOSED_B / a ** 2) - 1  # noqa: E731
        for which, a in (("recollapse", 0.2), ("recollapse", 0.4), ("bounce", 1.1), ("bounce", 2.5)):
            h = 1e-5
            slope = (float(dr.closed_tau(which, a + h)) - float(dr.closed_tau(which, a - h))) / (2 * h)
            self.assertAlmostEqual(slope * a * math.sqrt(rate(a)), 1.0, places=7)
            slope = (float(dr.closed_time(which, a + h)) - float(dr.closed_time(which, a - h))) / (2 * h)
            self.assertAlmostEqual(slope * math.sqrt(rate(a)), 1.0, places=7)
        self.assertEqual(round(2 * dr.closed_span("recollapse"), 3), 6.483)
        self.assertEqual(round(2 * dr.closed_span("bounce"), 3), 3.573)
        for which, t in (("recollapse", 0.5), ("bounce", 0.8)):
            self.assertEqual(dr.closed_scale(which, t), dr.closed_scale(which, -t))
            self.assertAlmostEqual(abs(float(dr.closed_time(which, dr.closed_scale(which, t)))), t, places=9)

    def test_one_member_for_each_drawing(self):
        diagrams = json.loads((DATA / "diagrams" / "chaplygin_gas.json").read_text(encoding="utf-8"))
        self.assertEqual(sorted(diagrams["systems"]), sorted(c["id"] for c in METRIC["coordinates"]))
        for system, views in diagrams["systems"].items():
            want = "$b = \\frac{1}{5}$, $k = 1$" if system == "curved_scale_factor" else "$b = 1$"
            for v in views:
                self.assertIn(want, v["settings"], system)
        embedding = json.loads((DATA / "embedding" / "chaplygin_gas.json").read_text(encoding="utf-8"))
        self.assertEqual([v["id"] for v in embedding["views"]], ["flat", "recollapse", "bounce"])
        for v in embedding["views"]:
            self.assertGreater(len(v["movie"]["frames"]), 30, v["id"])
        conformal = json.loads((DATA / "conformal" / "chaplygin_gas.json").read_text(encoding="utf-8"))
        self.assertEqual([v["id"] for v in conformal["views"]],
                         ["spherical", "scale_factor", "cosmic", "scalar_field", "recollapse", "bounce"])
        curvature = json.loads((DATA / "curvature" / "chaplygin_gas.json").read_text(encoding="utf-8"))
        self.assertEqual([v["id"] for v in curvature["views"]], ["flat"])


if __name__ == "__main__":
    unittest.main()
