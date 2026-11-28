"""The Bonanno-Reuter black hole:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the running Newton's constant. Each chart's published line element
is read through the checker's own Reader at points, and each published chart passes its own checks again.
The formulas the History, the parameters and the Related entries print, the critical mass, the horizons, the
temperature, the centre, the energy conditions and the limits, are computed here apart from the charts, and
the drawings are held to the members they draw. The tests that read the mathematics need sympy and are
skipped where it is absent.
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
HAS_SCIPY = importlib.util.find_spec("scipy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "rg_improved_black_hole.json").read_text(encoding="utf-8"))
OMEGA_TILDE = 118 / (15 * math.pi)


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def newton(r, m, sigma, gamma):
    """G(r)/G_0 from the running constant G_0/(1 + sigma^2/d^2) at the distance d^2 = r^3/(r + gamma m)."""
    return 1 / (1 + sigma ** 2 * (r + gamma * m) / r ** 3)


def lapse(r, m, sigma, gamma):
    return 1 - 2 * m * newton(r, m, sigma, gamma) / r


def polynomial(x, omega, gamma):
    return x ** 3 - 2 * x ** 2 + omega * x + gamma * omega


def critical(gamma):
    """The critical Omega and x by bisection on the number of positive roots: at the minimum of the
    polynomial, 3x^2 - 4x + Omega = 0, its value vanishes."""
    lo, hi = 0.0, 4 / 3
    for _ in range(200):
        mid = (lo + hi) / 2
        x = (4 + math.sqrt(16 - 12 * mid)) / 6
        lo, hi = (mid, hi) if polynomial(x, mid, gamma) < 0 else (lo, mid)
    return lo, (4 + math.sqrt(16 - 12 * lo)) / 6


def horizons(m, sigma, gamma, n=200000):
    """The radii where the lapse changes sign, by a scan and a bisection."""
    top, out = 3 * m, []
    step = top / n
    for k in range(1, n):
        a, b = k * step, (k + 1) * step
        if (lapse(a, m, sigma, gamma) < 0) != (lapse(b, m, sigma, gamma) < 0):
            fa = lapse(a, m, sigma, gamma)
            for _ in range(80):
                mid = (a + b) / 2
                if (lapse(mid, m, sigma, gamma) < 0) == (fa < 0):
                    a = mid
                else:
                    b = mid
            out.append((a + b) / 2)
    return out


class Hole(unittest.TestCase):
    """The statements of the page, each from the running constant."""

    def test_the_critical_mass_is_three_and_a_half_planck_masses(self):
        omega, x = critical(4.5)
        self.assertAlmostEqual(math.sqrt(OMEGA_TILDE / omega), 3.502742, places=5)
        self.assertAlmostEqual(math.sqrt(OMEGA_TILDE / omega) * x, 4.484184, places=5)
        self.assertAlmostEqual(1 / math.sqrt(omega), 2.21, delta=0.005)
        self.assertAlmostEqual(math.sqrt(OMEGA_TILDE), 1.58, delta=0.005)
        self.assertEqual([round(v, 9) for v in critical(0.0)], [1.0, 1.0])
        for gamma in (0.0, 1.3, 4.5, 11.0):
            omega, x = critical(gamma)
            root = math.sqrt(gamma + 2) * math.sqrt(9 * gamma + 2)
            self.assertAlmostEqual(omega, (9 * gamma + 2) * root / 8 - 27 / 8 * gamma ** 2 - 9 / 2 * gamma + 1 / 2, places=9)
            self.assertAlmostEqual(x, root / 4 - 3 / 4 * gamma + 1 / 2, places=7)

    def test_the_hole_has_two_horizons_one_or_none(self):
        omega, x = critical(4.5)
        sigma = 1.0
        mass = sigma / math.sqrt(omega)
        self.assertEqual(len(horizons(1.01 * mass, sigma, 4.5)), 2)
        self.assertEqual(len(horizons(0.99 * mass, sigma, 4.5)), 0)
        self.assertAlmostEqual(lapse(mass * x, mass, sigma, 4.5), 0, places=12)
        h = 1e-5
        self.assertAlmostEqual((lapse(mass * x + h, mass, sigma, 4.5) - lapse(mass * x - h, mass, sigma, 4.5)) / (2 * h), 0, places=8)

    def test_a_heavy_hole_has_the_horizons_the_history_states(self):
        m, sigma = 60.0, 1.0
        inner, outer = horizons(m, sigma, 4.5)
        self.assertTrue(0 < 2 * m - outer < 0.06)
        self.assertAlmostEqual(inner, sigma * math.sqrt(4.5 / 2), delta=0.02)

    def test_the_temperature_rises_and_vanishes_at_the_critical_mass(self):
        def temperature(m, gamma, sigma=1.0):
            """8 pi m T, in units where Schwarzschild's is 1: 4m times f'(r_+)/2, r_+ the larger root."""
            lo, hi = m * critical(gamma)[1], 2 * m
            lo = max(lo, (4 + math.sqrt(max(16 - 12 * (sigma / m) ** 2, 0))) / 6 * m)
            for _ in range(200):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if lapse(mid, m, sigma, gamma) < 0 else (lo, mid)
            h = 1e-5
            return 2 * m * (lapse(lo + h, m, sigma, gamma) - lapse(lo - h, m, sigma, gamma)) / (2 * h), lo / m
        for gamma, peak in ((4.5, 1.291), (0.0, 1.272)):
            mc = 1 / math.sqrt(critical(gamma)[0])
            for m in (1.001 * mc, 1.05 * mc, 1.3 * mc, 2 * mc, 5 * mc):
                value, x = temperature(m, gamma)
                omega = 1 / m ** 2
                self.assertAlmostEqual(value, 1 - omega / x ** 2 - 2 * gamma * omega / x ** 3, places=5)
                self.assertTrue(0 < value < 1)
            self.assertLess(temperature((1 + 1e-6) * mc, gamma)[0], 6e-3)
            masses = [mc * (1.2 + k / 1000) for k in range(160)]
            best = max(masses, key=lambda m: temperature(m, gamma)[0] / m)
            self.assertAlmostEqual(best / mc, peak, delta=0.002)

    def test_the_core_is_de_sitters_and_the_fluid_has_the_mass_of_the_hole(self):
        m, sigma, gamma = 1.3, 0.4, 4.5
        r = 1e-5
        self.assertAlmostEqual((1 - lapse(r, m, sigma, gamma)) / r ** 2 * gamma * sigma ** 2 / 2, 1, places=3)
        # The whole energy of the fluid, 4 pi r^2 rho integrated: the mass function from 0 to infinity.
        self.assertAlmostEqual(m * newton(1e9, m, sigma, gamma), m, places=8)
        self.assertAlmostEqual(m * newton(1e-9, m, sigma, gamma), 0, places=8)

    def test_the_energy_conditions(self):
        """rho + p_perp > 0 everywhere, so the null and weak conditions hold; the strong one fails near the centre
        and the dominant one far out."""
        m, sigma, gamma = 1.0, 0.35, 4.5

        def fluid(r):
            h = 1e-4 * r

            def mu(x):
                return m * newton(x, m, sigma, gamma)
            d1 = (mu(r + h) - mu(r - h)) / (2 * h)
            d2 = (mu(r + h) - 2 * mu(r) + mu(r - h)) / h ** 2
            return 2 * d1 / r ** 2, -d2 / r
        for r in (0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 20.0):
            rho, across = fluid(r)
            self.assertGreater(rho, 0)
            self.assertGreater(rho + across, 0)
        self.assertLess(fluid(0.05)[1], 0)
        rho, across = fluid(50.0)
        self.assertGreater(across, rho)

    def test_the_limits_of_the_related_entries(self):
        m, r, ell = 1.4, 0.9, 0.5
        big = 1e12
        hayward = 1 - 2 * m * r ** 2 / (r ** 3 + 2 * m * ell ** 2)
        self.assertAlmostEqual(lapse(r, m, math.sqrt(2 * ell ** 2 / big), big), hayward, places=9)
        self.assertAlmostEqual(lapse(r, m, 0.0, 4.5), 1 - 2 * m / r, places=14)
        sigma, gamma = 0.4, 4.5
        self.assertAlmostEqual(lapse(r, 1e12, sigma, gamma), 1 - 2 * r ** 2 / (gamma * sigma ** 2), places=8)
        # The generalised Vaidya mass function of the Related entries.
        self.assertAlmostEqual(1 - 2 * (m * r ** 3 / (r ** 3 + sigma ** 2 * (r + gamma * m))) / r, lapse(r, m, sigma, gamma), places=14)

    def test_the_history_prints_these_numbers(self):
        history = METRIC["history"]
        for text in ("118/(15\\pi)", "41/(10\\pi)", "\\gamma = 9/2", "about $3.5$ Planck masses",
                     "$6/(\\gamma\\tilde\\omega\\ell_P^2)$", "$\\ell_P\\sqrt{\\gamma\\tilde\\omega/2}$"):
            self.assertIn(text, history)
        static = {p["symbol"]: p["description"] for p in chart("static")["parameters"]}
        self.assertIn("m_c \\approx 2.21\\,\\sigma", static["m"])
        self.assertIn("1.58\\,\\ell_P", static["\\sigma"])
        throat = {p["symbol"]: p["description"] for p in chart("near_horizon")["parameters"]}
        self.assertIn("4.67\\,\\ell_P", throat["L"])
        self.assertIn("4.48\\,\\ell_P", throat["r_c"])


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart at points, in the chart x^0 = ct."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.vm = sp, vm

    def published(self, system):
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        line = c["line_element"].replace("c^2dt^2", "dt^2").replace("c\\,dt", "dt")
        return reader, self.sp.Matrix(self.vm.metric_from_line_element(reader, line, c["coords"]))

    def test_the_static_charts_hold_the_running_constant(self):
        for system, slot in (("static", 0), ("eddington_finkelstein_ingoing", 0)):
            reader, g = self.published(system)
            P = reader.parameters
            at = {P["m"]: 1.3, P["sigma"]: 0.4, P["gamma"]: 4.5, reader.symbol["r"]: 0.8}
            self.assertAlmostEqual(float(g[slot, slot].subs(at)), -lapse(0.8, 1.3, 0.4, 4.5), places=13)

    def test_the_evaporating_chart_is_the_running_constant_at_gamma_zero(self):
        reader, g = self.published("evaporating")
        P = reader.parameters
        value = g[0, 0].subs(P["m"], 1.7).subs({P["sigma"]: 0.6, reader.symbol["r"]: 2.1})
        self.assertAlmostEqual(float(value), -lapse(2.1, 1.7, 0.6, 0.0), places=13)
        self.assertEqual(g[0, 1], 1)

    def test_the_near_horizon_chart_is_the_critical_hole(self):
        omega, x = critical(4.5)
        sigma = math.sqrt(OMEGA_TILDE)
        m = sigma / math.sqrt(omega)
        rc, h = m * x, 1e-4
        second = (lapse(rc + h, m, sigma, 4.5) - 2 * lapse(rc, m, sigma, 4.5) + lapse(rc - h, m, sigma, 4.5)) / h ** 2
        L = math.sqrt(2 / second)
        self.assertAlmostEqual(L, 4.674351, places=4)
        reader, g = self.published("near_horizon")
        P = reader.parameters
        at = {P["L"]: L, P["r_c"]: rc, reader.symbol["\\rho"]: 1e-3, reader.symbol["\\theta"]: 1.1}
        self.assertAlmostEqual(float(g[0, 0].subs(at)) / -lapse(rc + 1e-3, m, sigma, 4.5), 1, places=3)
        self.assertAlmostEqual(float(g[2, 2].subs(at)), rc ** 2, places=12)

    def test_the_rotating_chart_is_kerrs_with_the_running_constant(self):
        reader, g = self.published("rotating")
        P = reader.parameters
        r, theta, a, m, sigma = 1.9, 0.7, 0.6, 1.0, 0.35
        mu = m * newton(r, m, sigma, 0.0)
        g = g.subs(P["mu"], mu).subs({P["a"]: a, reader.symbol["r"]: r, reader.symbol["\\theta"]: theta})
        big = r ** 2 + a ** 2 * math.cos(theta) ** 2
        delta = r ** 2 - 2 * mu * r + a ** 2
        s2 = math.sin(theta) ** 2
        self.assertAlmostEqual(float(g[0, 0]), -(1 - 2 * mu * r / big), places=13)
        self.assertAlmostEqual(float(g[0, 3]), -2 * mu * a * r * s2 / big, places=13)
        self.assertAlmostEqual(float(g[1, 1]), big / delta, places=12)
        self.assertAlmostEqual(float(g[3, 3]), ((r ** 2 + a ** 2) ** 2 - a ** 2 * delta * s2) * s2 / big, places=12)

    def test_a_heavy_rotating_hole_has_a_smaller_outer_and_a_larger_inner_horizon_than_kerrs(self):
        """P5 S1 of the History, at the spin and the length the rotating drawings take."""
        a, s2 = 10 / 17, 18 / 289

        def delta(r):
            return r ** 2 + a ** 2 - 2 * r ** 3 / (r ** 2 + s2)
        roots = []
        for k in range(1, 30000):
            x, y = k / 10000, (k + 1) / 10000
            if (delta(x) < 0) != (delta(y) < 0):
                roots.append((x + y) / 2)
        self.assertEqual(len(roots), 2)
        self.assertTrue(roots[0] > 1 - math.sqrt(1 - a ** 2) and roots[1] < 1 + math.sqrt(1 - a ** 2))

    def test_each_published_chart_passes_its_own_checks_again(self):
        import chart_printer as cp
        import rg_improved_black_hole as charts
        for system in charts.CHARTS:
            spec = charts.chart_spec(system)
            with self.subTest(system):
                self.assertEqual(spec["system"]["line_element"], chart(system)["line_element"])
                spec["check"](cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"]))

    def test_the_checks_refuse_another_metric(self):
        """A chart with the running constant's sign turned, or Hayward's exponent, fails its check."""
        import chart_printer as cp
        import rg_improved_black_hole as charts
        for system, old, new in (("static", "r^3 + \\sigma^2", "r^3 - \\sigma^2"),
                                 ("evaporating", "r^2 + \\sigma^2", "r^2 - \\sigma^2"),
                                 ("near_horizon", "r_c^2", "L^2"), ("rotating", "4\\mu ar", "2\\mu ar"),
                                 ("rotating_ingoing", "2a\\sin", "a\\sin"),
                                 ("eddington_finkelstein_ingoing", "2\\,dv\\,dr", "\\,dv\\,dr")):
            spec = charts.chart_spec(system)
            line = spec["chart_line_element"].replace(old, new)
            self.assertNotEqual(line, spec["chart_line_element"])
            with self.subTest(system), self.assertRaises((AssertionError, ValueError, ZeroDivisionError)):
                spec["check"](cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], line))


@unittest.skipUnless(HAS_SCIPY, "needs scipy")
class Drawings(unittest.TestCase):
    """The drawings' own formulas, and the members the published drawings declare."""

    @classmethod
    def setUpClass(cls):
        import rg_improved_black_hole_drawings as drawings
        cls.d = drawings

    def drawn(self, kind):
        return json.loads((DATA / kind / "rg_improved_black_hole.json").read_text(encoding="utf-8"))

    def test_the_static_hole_is_drawn_at_three_rational_roots(self):
        for x in self.d.ROOTS:
            self.assertAlmostEqual(polynomial(x, 49 / 400, 4.5), 0, places=14)
        self.assertAlmostEqual(math.sqrt(critical(4.5)[0] / (49 / 400)), 1.29, delta=0.005)
        h = 1e-6
        for r in (0.3, 1.1, 2.5, 9.0):
            slope = (float(self.d.rstar(r + h)) - float(self.d.rstar(r - h))) / (2 * h)
            self.assertAlmostEqual(slope * lapse(r, 1.0, 0.35, 4.5), 1, places=7)
            spin = (float(self.d.spin_rstar(r + h)) - float(self.d.spin_rstar(r - h))) / (2 * h)
            delta = r ** 2 + (10 / 17) ** 2 - 2 * r * newton(r, 1.0, math.sqrt(18) / 17, 0.0)
            self.assertAlmostEqual(spin * delta / (r ** 2 + (10 / 17) ** 2), 1, places=7)
        self.assertEqual(float(self.d.rstar(0.0)), 0.0)
        for value, kappa in zip(self.d.KAPPA, (self.d.ROOTS[0], self.d.ROOTS[1])):
            slope = (lapse(kappa + h, 1.0, 0.35, 4.5) - lapse(kappa - h, 1.0, 0.35, 4.5)) / (2 * h)
            self.assertAlmostEqual(abs(slope) / 2, value, places=8)

    def test_the_event_horizon_lies_inside_the_apparent_horizon_and_is_a_light_ray(self):
        d = self.d
        for v in (1.0, 6.0, 12.0, 20.0):
            r = float(d.event_horizon(v))
            self.assertLess(r, float(d.apparent(v)))
            self.assertGreater(r, float(d.apparent(v, -1)))
            h = 1e-4
            slope = (float(d.event_horizon(v + h)) - float(d.event_horizon(v - h))) / (2 * h)
            self.assertAlmostEqual(slope, lapse(r, float(d.mass(v)), 1.0, 0.0) / 2, places=6)
        self.assertAlmostEqual(float(d.mass(-3.0)), 2.0)
        self.assertLess(float(d.mass(1e6)) - 1, 1e-5)

    def test_the_well_of_the_evaporating_hole_grows_shallower(self):
        """The depth of the drawn moments, the rise sqrt(2 m r/(r^2 + sigma^2)) from the centre to r = 6 sigma."""
        d = self.d

        def depth(T, n=4000):
            step = d.EVAPORATION_TOP / n
            return sum(math.sqrt(2 * float(d.mass(T + r)) * r / (r * r + 1)) * step
                       for r in ((k + 0.5) * step for k in range(n)))
        depths = [depth(d.EVAPORATION_TIMES[k]) for k in d.EVAPORATION_SHOWN]
        self.assertEqual(depths, sorted(depths, reverse=True))
        view = next(v for v in self.drawn("embedding")["views"] if v["id"] == "evaporating")
        heights = [p[2] for p in view["surfaces"][0]["pieces"][0]["points"]]
        self.assertAlmostEqual(max(heights) - min(heights), depths[0], delta=1e-3)

    def test_the_rotating_hole_is_drawn_with_the_horizons_the_captions_state(self):
        outer, inner = self.d.SPIN_HORIZONS
        self.assertAlmostEqual(outer, 1.76, delta=0.005)
        self.assertAlmostEqual(inner, 0.35, delta=0.005)
        self.assertAlmostEqual(self.d.ERGO, 1.97, delta=0.005)
        for x in self.d.SPIN_HORIZONS:
            self.assertAlmostEqual(x ** 2 + (10 / 17) ** 2 - 2 * x * newton(x, 1.0, math.sqrt(18) / 17, 0.0), 0, places=14)
        self.assertAlmostEqual(1 + math.sqrt(1 - (10 / 17) ** 2), 1.81, delta=0.005)
        self.assertAlmostEqual(1 - math.sqrt(1 - (10 / 17) ** 2), 0.19, delta=0.005)
        self.assertAlmostEqual(math.sqrt(18) / 17, 0.25, delta=0.005)
        self.assertAlmostEqual(self.d.THROAT, 4.484184 / 4.674351, places=5)

    def test_every_drawing_is_of_these_members(self):
        self.assertEqual(set(self.drawn("diagrams")["systems"]), {c["id"] for c in METRIC["coordinates"]})
        ids = {v["id"] for v in self.drawn("embedding")["views"]}
        self.assertEqual(ids, {"outside", "inside", "evaporating", "throat", "rotating"})
        self.assertEqual({v["id"] for v in self.drawn("conformal")["views"]}, {"static", "ingoing", "near_horizon"})
        self.assertEqual({v["id"] for v in self.drawn("curvature")["views"]}, {"hole", "nearest"})

    def test_the_embedded_core_is_the_sphere_of_the_caption(self):
        self.assertAlmostEqual(0.35 * math.sqrt(4.5 / 2), 0.525, places=12)


if __name__ == "__main__":
    unittest.main()
