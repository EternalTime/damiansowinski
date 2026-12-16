"""The loop quantum black hole:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to Modesto's metric. The formulas the History, the parameters and the
Related entries print, the horizons, the surface gravities and the temperature, the mass far away and the mass
seen from the second flat region, the least sphere, the stability bound of Brown, Mann and Modesto, and the
energy conditions the effective stress breaks, are computed here apart from the charts; each published chart
passes its own checks again and refuses another metric; the published Kretschmann scalar is greatest near the
least sphere whatever the mass; and the drawings are held to the member they draw. The tests that read the
mathematics need sympy and are skipped where it is absent.
"""
import importlib.util
import json
import math
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None
HAS_SCIPY = importlib.util.find_spec("scipy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "loop_quantum_black_hole.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def lapse(r, m, P, a0):
    """G = -g_tt, Alesci and Modesto's (2)."""
    return (r - 2 * m) * (r - 2 * m * P * P) * (r + 2 * m * P) ** 2 / (r ** 4 + a0 * a0)


def radial(r, m, P, a0):
    """F = g^rr."""
    return (r - 2 * m) * (r - 2 * m * P * P) * r ** 4 / ((r + 2 * m * P) ** 2 * (r ** 4 + a0 * a0))


def area(r, a0):
    """H = g_thetatheta."""
    return r * r + a0 * a0 / (r * r)


def kappa(r, m, P, a0, h=1e-6):
    """sqrt(G' F')/2 by central differences, apart from Alesci and Modesto's closed form."""
    dG = (lapse(r + h, m, P, a0) - lapse(r - h, m, P, a0)) / (2 * h)
    dF = (radial(r + h, m, P, a0) - radial(r - h, m, P, a0)) / (2 * h)
    return math.sqrt(dG * dF) / 2


def kappas(m, P, a0):
    """Alesci and Modesto's (22)."""
    return (4 * m ** 3 * (1 - P * P) / (16 * m ** 4 + a0 * a0),
            4 * m ** 3 * P ** 4 * (1 - P * P) / (16 * m ** 4 * P ** 8 + a0 * a0))


class Hole(unittest.TestCase):
    """The formulas of the History and the parameters, from G, F and H alone."""

    def test_the_horizons_are_2m_and_2mP2(self):
        for m, P, a0 in ((1.0, 0.5, 1 / 16), (10.0, 0.01, 0.01), (3.0, 0.2, 0.7)):
            for r in (2 * m, 2 * m * P * P):
                self.assertEqual(lapse(r, m, P, a0), 0.0)
                self.assertEqual(radial(r, m, P, a0), 0.0)
            # r is a time between the horizons and a length outside them.
            self.assertLess(lapse(m * (1 + P * P), m, P, a0), 0)
            self.assertGreater(lapse(3 * m, m, P, a0), 0)
            self.assertGreater(lapse(m * P * P, m, P, a0), 0)

    def test_the_surface_gravities_are_alesci_and_modestos(self):
        for m, P, a0 in ((1.0, 0.5, 1 / 16), (10.0, 0.1, 0.01), (3.0, 0.2, 0.7)):
            kp, km = kappas(m, P, a0)
            self.assertAlmostEqual(kappa(2 * m, m, P, a0) / kp, 1, places=6)
            self.assertAlmostEqual(kappa(2 * m * P * P, m, P, a0, 1e-9 * m) / km, 1, places=4)
        self.assertEqual(kappas(1, 0.5, 1 / 16), (768 / 4097, 48 / 17))

    def test_the_temperature_rises_from_zero_and_falls_as_one_over_m(self):
        """T = kappa_+ hbar c/(2 pi k_B): as m^3 for a light hole, and as Schwarzschild's (1 - P^2)/(4m) for a heavy one,
        with one greatest value between."""
        P, a0 = 0.01, 0.2
        small = [kappas(m, P, a0)[0] for m in (1e-3, 2e-3)]
        self.assertAlmostEqual(small[1] / small[0], 8, places=3)
        for m in (1e3, 1e4):
            self.assertAlmostEqual(kappas(m, P, a0)[0] * 4 * m / (1 - P * P), 1, places=9)
        masses = [10 ** (k / 100) for k in range(-300, 300)]
        values = [kappas(m, P, a0)[0] for m in masses]
        top = values.index(max(values))
        self.assertTrue(all(a < b for a, b in zip(values[:top], values[1:top + 1])))
        self.assertTrue(all(a > b for a, b in zip(values[top:-1], values[top + 1:])))
        # The greatest temperature is at 16 m^4 = 3 a_0^2, where d kappa_+/dm vanishes.
        self.assertAlmostEqual(masses[top] / (3 * a0 * a0 / 16) ** 0.25, 1, delta=0.03)

    def test_the_mass_far_away_is_m_1_plus_P_squared(self):
        m, P, a0, r = 2.0, 0.3, 0.5, 1e7
        self.assertAlmostEqual((1 - radial(r, m, P, a0)) * r / (2 * m * (1 + P) ** 2), 1, places=5)
        self.assertAlmostEqual((1 - lapse(r, m, P, a0)) * r / (2 * m * (1 - P) ** 2), 1, places=5)

    def test_the_least_sphere_has_area_8_pi_a0_at_r_sqrt_a0(self):
        for a0 in (1 / 16, 0.2, 3.0):
            x = math.sqrt(a0)
            self.assertAlmostEqual(area(x, a0), 2 * a0, places=12)
            self.assertGreater(area(1.01 * x, a0), 2 * a0)
            self.assertGreater(area(0.99 * x, a0), 2 * a0)
            self.assertAlmostEqual(4 * math.pi * area(x, a0) / (8 * math.pi * a0), 1, places=12)
            self.assertAlmostEqual(area(a0 / 1.7, a0), area(1.7, a0), places=12)

    def test_the_other_side_sees_a_mass_inversely_proportional_to_m(self):
        """In R = a_0/r, g^RR = F (dR/dr)^2 = F a_0^2/r^4, and R(1 - g^RR) -> 2 m'(1 + P)^2 with m' = a_0/(4 m P^2)."""
        P, a0 = 0.2, 0.5
        for m in (1.0, 2.0, 8.0):
            r = 1e-6
            R = a0 / r
            seen = R * (1 - radial(r, m, P, a0) * a0 * a0 / r ** 4) / 2
            self.assertAlmostEqual(seen / (a0 * (1 + P) ** 2 / (4 * m * P * P)), 1, places=4)

    def test_the_stability_bound_of_brown_mann_and_modesto(self):
        """kappa_- <= kappa_+ exactly when the mass m(1 + P)^2 is at most sqrt(a_0)(1 + P)^2/(2P)."""
        P, a0 = 0.1, 0.3
        bound = math.sqrt(a0) * (1 + P) ** 2 / (2 * P)
        for M, stable in ((0.9 * bound, True), (1.1 * bound, False)):
            kp, km = kappas(M / (1 + P) ** 2, P, a0)
            self.assertEqual(km <= kp, stable)
        kp, km = kappas(bound / (1 + P) ** 2, P, a0)
        self.assertAlmostEqual(km / kp, 1, places=12)

    def test_the_related_entries_name_this_spacetime_with_the_kinds_that_answer(self):
        answer = {"special_case": "generalisation", "piece": "composite", "family": "family", "programme": "programme"}
        for entry in METRIC["related"]:
            other = json.loads((DATA / "metrics" / f"{entry['id']}.json").read_text(encoding="utf-8"))
            back = [e for e in other["related"] if e["id"] == METRIC["id"]]
            with self.subTest(entry["id"]):
                self.assertEqual(len(back), 1)
                self.assertEqual(back[0]["kind"], answer[entry["kind"]])
                for key in re.findall(r"\[([a-z0-9, ]+)\]", back[0]["text"]):
                    for k in key.split(", "):
                        self.assertIn(k, other["references"])


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart, its own checks, and its published scalars and stress at points."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.vm = sp, vm
        c = chart("static")
        cls.reader = vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
        P = cls.reader.parameters
        cls.r, cls.names = cls.reader.symbol["r"], (P["m"], P["P"], P["a_0"])
        cls.K = cls.reader(c["kretschmann"].split("=", 1)[1])
        mixed = {tuple(e["indices"]): e["value"] for e in c["einstein_tensor"]["variants"]["ul"]["nonzero"]}
        cls.G = {k: cls.reader(mixed[(k, k)]) for k in ("t", "r", "\\theta")}

    def numeric(self, expr, m, P, a0):
        return self.sp.lambdify(self.r, expr.subs(dict(zip(self.names, (m, P, a0)))), "mpmath")

    def test_each_published_chart_passes_its_own_checks_again(self):
        import chart_printer as cp
        import loop_quantum_black_hole as charts
        for system in charts.CHARTS:
            spec = charts.chart_spec(system)
            with self.subTest(system):
                self.assertEqual(spec["system"]["line_element"], chart(system)["line_element"])
                spec["check"](cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"]))

    def test_the_checks_refuse_another_metric(self):
        """A chart with r_star = mP for 2mP, or with the area a_0 for a_0^2, fails its check."""
        import chart_printer as cp
        import loop_quantum_black_hole as charts
        for system, old, new in (("static", "\\left(r + 2mP\\right)^2", "\\left(r + mP\\right)^2"),
                                 ("eddington_finkelstein_ingoing", "r^4 + a_0^2", "r^4 + a_0"),
                                 ("eddington_finkelstein_outgoing", "1 + \\dfrac{2mP}{r}", "1 + \\dfrac{mP}{r}")):
            spec = charts.chart_spec(system)
            line = spec["chart_line_element"].replace(old, new, 1)
            self.assertNotEqual(line, spec["chart_line_element"])
            with self.subTest(system), self.assertRaises((AssertionError, ValueError, ZeroDivisionError)):
                spec["check"](cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], line))

    def test_the_curvature_is_greatest_near_the_least_sphere_whatever_the_mass(self):
        """Modesto: the Kretschmann scalar is greatest at a radius of the order of the Planck length, whatever the
        mass. At P = 0.01 and a_0 = 0.01 its greatest value lies between sqrt(a_0)/2 and 2 sqrt(a_0), sqrt(a_0) = 0.1, for
        masses from 10 to 10^7 (at 1.05 sqrt(a_0) for m = 10, and at 1.48 sqrt(a_0) for m = 1000, where the inner horizon
        r_- = 0.2 is near), and it is finite there."""
        import mpmath
        for m in (10, 1000, 100000, 10000000):
            K = self.numeric(self.K, m, 0.01, 0.01)
            xs = [mpmath.mpf(10) ** (k / 400) for k in range(-800, 0)]
            values = [K(x) for x in xs]
            top = xs[values.index(max(values))]
            with self.subTest(m=m):
                self.assertTrue(0.05 < top < 0.2, top)
                self.assertTrue(mpmath.isfinite(max(values)))

    def test_the_effective_stress_breaks_the_energy_conditions(self):
        """rho = -G^t_t/(8 pi), p_r = G^r_r/(8 pi), p_t = G^theta_theta/(8 pi) in units G = c = 1. Outside the outer
        horizon rho + p_r < 0, so the null energy condition fails there; inside r_- at P = 0.1 the density itself is
        negative, rho < 0, between r = 0.0073 and 0.12."""
        m, a0 = 10, 0.01
        Gt, Gr = (self.numeric(self.G[k], m, 0.01, a0) for k in ("t", "r"))
        self.assertLess(-Gt(30) + Gr(30), 0)
        Gt = self.numeric(self.G["t"], m, 0.1, a0)
        self.assertGreater(Gt(0.05), 0)
        self.assertLess(Gt(0.005), 0)
        self.assertLess(Gt(0.15), 0)


@unittest.skipUnless(HAS_SCIPY, "needs scipy")
class Drawings(unittest.TestCase):
    """The drawings' own formulas, and the member the published drawings declare."""

    @classmethod
    def setUpClass(cls):
        import loop_quantum_black_hole_drawings as drawings
        cls.d = drawings

    def drawn(self, kind):
        return json.loads((DATA / kind / "loop_quantum_black_hole.json").read_text(encoding="utf-8"))

    def test_the_tortoise_coordinate_is_the_integral_of_one_over_sqrt_FG(self):
        for r in (0.03, 0.2, 0.45, 0.8, 1.7, 2.5, 7.0):
            h = 1e-7
            slope = (self.d.rstar(r + h) - self.d.rstar(r - h)) / (2 * h)
            want = (r ** 4 + 1 / 256) / (r * r * (r - 2) * (r - 0.5))
            self.assertAlmostEqual(slope / want, 1, places=6)
            self.assertAlmostEqual(math.sqrt(lapse(r, 1, 0.5, 1 / 16) / radial(r, 1, 0.5, 1 / 16)),
                                   (1 + 1 / r) ** 2, places=12)

    def test_the_residues_are_one_over_twice_the_surface_gravities(self):
        kp, km = kappas(1, 0.5, 1 / 16)
        self.assertAlmostEqual(self.d.RESIDUES[0], 1 / (2 * kp), places=14)
        self.assertAlmostEqual(self.d.RESIDUES[1], -1 / (2 * km), places=14)

    def test_the_inside_embedding_has_its_throat_at_sqrt_a0(self):
        self.assertAlmostEqual(self.d.rho(self.d.LEAST), math.sqrt(2 / 16), places=14)
        self.assertAlmostEqual(self.d.rho(self.d.LOW), 3.0, places=3)

    def test_every_drawing_is_of_this_member(self):
        self.assertEqual(set(self.drawn("diagrams")["systems"]), {c["id"] for c in METRIC["coordinates"]})
        self.assertEqual({v["id"] for v in self.drawn("embedding")["views"]}, {"outside", "inside"})
        self.assertEqual({v["id"] for v in self.drawn("conformal")["views"]}, {"static", "ingoing", "outgoing"})
        self.assertEqual({v["id"] for v in self.drawn("curvature")["views"]}, {"hole"})


if __name__ == "__main__":
    unittest.main()
