"""Bound states of black holes:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to Bates and Denef's solution. The quartic, the constants, the separation, the mass and the
horizon areas of their example, the axis with no string, the far form of omega and its sign, the absence of closed timelike curves
at points, the exchange symmetry of the pair the midplane is drawn for, and the numbers the drawings state are computed here. The
tests that read the mathematics need sympy and are skipped where it is absent.
"""
import importlib.util
import json
import math
import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None and importlib.util.find_spec("scipy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "black_hole_bound_states.json").read_text(encoding="utf-8"))
G1, G2 = (4, 0, 1, 0), (0, 1, 0, 4)


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def quartic(Q):
    u, q, p, v = Q
    return 3 * p ** 2 * q ** 2 + 4 * p ** 3 * u + 4 * q ** 3 * v + 6 * u * q * p * v - u ** 2 * v ** 2


def period(Q, tau):
    return Q[0] + 3 * Q[1] * tau - 3 * Q[2] * tau ** 2 - Q[3] * tau ** 3


class Pair:
    """The two holes in floating point: the constants (4.14) and the distance."""

    def __init__(self, tau):
        a = tau.imag
        norm = 1 / math.sqrt(8 * a ** 3)
        Z = [norm * period(g, tau) for g in (G1, G2, tuple(x + y for x, y in zip(G1, G2)))]
        self.Z, self.mass = Z, abs(Z[2])
        turn = (Z[2] / abs(Z[2])).conjugate()
        self.c = [2 * norm * (turn * x).imag for x in (tau ** 3, -tau ** 2, -tau, 1)]
        self.kappa = G1[0] * G2[3] - 3 * G1[1] * G2[2] + 3 * G1[2] * G2[1] - G1[3] * G2[0]
        self.distance = self.kappa * abs(Z[2]) / (2 * (Z[0] * Z[1].conjugate()).imag)
        self.l = self.distance / 2

    def sigma(self, rho, z):
        r1, r2 = math.hypot(rho, z + self.l), math.hypot(rho, z - self.l)
        return math.sqrt(quartic([x / r1 + y / r2 - c for x, y, c in zip(G1, G2, self.c)]))

    def omega(self, rho, z):
        l, r1, r2 = self.l, math.hypot(rho, z + self.l), math.hypot(rho, z - self.l)
        return self.kappa / (2 * l) * ((l ** 2 - rho ** 2 - z ** 2) / (r1 * r2) + 1 - (z + l) / r1 + (z - l) / r2)


class Example(unittest.TestCase):
    PAIR = Pair(1 + 0.25j)

    def test_the_history_numbers(self):
        self.assertEqual([quartic(G1), quartic(G2), quartic([x + y for x, y in zip(G1, G2)])], [16, 16, -125])
        self.assertEqual(self.PAIR.kappa, 19)
        self.assertAlmostEqual(self.PAIR.distance, 4.299, places=3)
        self.assertAlmostEqual(self.PAIR.distance, 4.29899, places=5)
        for text in (r"areas of $16\pi$", r"$\Sigma^2 = -125$", r"$4.299$", "(4, 0, 1, 0)", "(0, 1, 0, 4)"):
            self.assertIn(text, METRIC["history"])

    def test_the_constants_make_the_sum_of_the_masses_bind(self):
        self.assertLess(self.PAIR.mass, abs(self.PAIR.Z[0]) + abs(self.PAIR.Z[1]))
        self.assertAlmostEqual(quartic(self.PAIR.c), 1.0, places=10)
        self.assertAlmostEqual(self.PAIR.mass, 10.76162, places=4)

    def test_the_distance_of_the_convention(self):
        Z = self.PAIR.Z
        self.assertAlmostEqual(self.PAIR.distance, 19 * abs(Z[2]) / (2 * (Z[0] * Z[1].conjugate()).imag), places=12)
        self.assertIn("|Z_1 + Z_2", METRIC["coordinates"][0]["convention"].replace("\\left", "").replace("\\right", ""))

    def test_each_horizon_has_area_16_pi(self):
        for centre in (-self.PAIR.l, self.PAIR.l):
            d = 1e-6
            self.assertAlmostEqual(self.PAIR.sigma(d, centre) * d * d, 4.0, places=4)

    def test_the_axis_has_no_string_and_omega_falls_with_the_sign_of_the_angular_momentum(self):
        l = self.PAIR.l
        for z in (-3 * l, -0.3 * l, 0.5 * l, 2 * l):
            self.assertAlmostEqual(self.PAIR.omega(1e-9, z), 0.0, places=6)
        r = 1e6
        for theta in (0.5, 1.2):
            rho, z = r * math.sin(theta), r * math.cos(theta)
            self.assertAlmostEqual(self.PAIR.omega(rho, z) * r / (19 * math.sin(theta) ** 2), -1.0, places=4)

    def test_no_circle_is_timelike_at_points(self):
        rng = random.Random(1)
        worst = 1.0
        for i in range(40000):
            r, theta = 10 ** rng.uniform(-3, 3), rng.uniform(0.0005, 3.1411)
            centre = (0.0, self.PAIR.l, -self.PAIR.l)[i % 3]
            rho, z = r * math.sin(theta), centre + r * math.cos(theta)
            S, w = self.PAIR.sigma(rho, z), self.PAIR.omega(rho, z)
            worst = min(worst, 1 - (w / (S * rho)) ** 2)
        self.assertGreater(worst, 0.99)

    def test_the_midpoint_of_the_caption(self):
        self.assertAlmostEqual(self.PAIR.sigma(1e-6, 0.0), 20.8, places=1)


class Even(unittest.TestCase):
    """The pair whose exchange is a symmetry, at the modulus 1 of the scalar field far away."""

    PAIR = Pair(0.96 + 0.28j)

    def test_the_exchange_is_a_symmetry(self):
        cu, cq, cp, cv = self.PAIR.c
        self.assertAlmostEqual(cu, cv, places=12)
        self.assertAlmostEqual(cq, cp, places=12)
        for rho, z in ((0.7, 1.3), (2.0, 0.2), (5.0, 4.0)):
            self.assertAlmostEqual(self.PAIR.sigma(rho, z), self.PAIR.sigma(rho, -z), places=9)
            self.assertAlmostEqual(self.PAIR.omega(rho, z), self.PAIR.omega(rho, -z), places=9)

    def test_the_half_distance_of_the_inputs(self):
        self.assertAlmostEqual(self.PAIR.l, 2.96, places=2)
        self.assertAlmostEqual(Example.PAIR.l, 2.15, places=2)


@unittest.skipUnless(HAS_SYMPY, "sympy and scipy are not installed")
class Modules(unittest.TestCase):
    def test_the_generators_pairs_are_these(self):
        import black_hole_bound_states as bs
        import black_hole_bound_states_drawings as drawings
        self.assertAlmostEqual(float(bs.Pair().l), Example.PAIR.l, places=12)
        self.assertAlmostEqual(drawings.L2, Even.PAIR.l, places=12)
        for got, want in ((drawings.C1, Example.PAIR.c), (drawings.C2, Even.PAIR.c)):
            for x, y in zip(got, want):
                self.assertAlmostEqual(x, y, places=10)

    def test_the_einstein_tensor_of_the_example_is_the_stress_of_its_fields(self):
        # Each published line element that holds Sigma and omega free, with the pair's put in, at three points in 34 digits.
        import black_hole_bound_states as bs
        import chart_printer as cp
        for system in ("cylindrical", "spherical"):
            spec = bs.chart_spec(system)
            made = cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"], spec["printer"])
            bs._on_the_pair(made, system)

    def test_on_the_plane_between_the_holes_omega_is_the_closed_form(self):
        import black_hole_bound_states_drawings as drawings
        for rho in (0.5, 2.0, 7.0):
            s = math.hypot(rho, Example.PAIR.l)
            self.assertAlmostEqual(Example.PAIR.omega(rho, 0.0), -19 * rho ** 2 / (s * s * (s + Example.PAIR.l)), places=12)
            self.assertAlmostEqual(float(drawings.omega(rho, 0.0)), Example.PAIR.omega(rho, 0.0), places=12)


class SingleHole(unittest.TestCase):
    def test_the_hole_of_the_drawings(self):
        # (4, 0, 1, 0) with tau = i/2 far away: r_u = u_1 sqrt(2/a^3) and r_p = p_1 sqrt(2a).
        a = 0.5
        self.assertAlmostEqual(4 * math.sqrt(2 / a ** 3), 16.0, places=12)
        self.assertAlmostEqual(math.sqrt(2 * a), 1.0, places=12)
        self.assertAlmostEqual((16 * 1 ** 3) ** 0.25, 2.0, places=12)

    def test_the_ricci_scalar_vanishes_only_where_the_functions_are_equal(self):
        self.assertIn("H_u - H_p", chart("single_hole")["ricci_scalar"])


class Published(unittest.TestCase):
    def test_the_charts_and_what_they_state(self):
        self.assertEqual([c["id"] for c in METRIC["coordinates"]], ["cylindrical", "spherical", "single_hole"])
        for system in ("cylindrical", "spherical"):
            sigma, omega = (p["description"] for p in chart(system)["parameters"])
            self.assertTrue(sigma.startswith("A pure number, $\\Sigma^2 = 3p^2q^2 + 4p^3u + 4q^3v + 6uqpv - u^2v^2$"), sigma)
            self.assertTrue(omega.startswith("The component $\\omega_\\phi$ of $\\vec{\\omega}$, a length"), omega)

    def test_the_tags_the_charts_decide_are_there(self):
        for tag in ("stationary", "four-dimensional", "multiple black holes"):
            self.assertIn(tag, METRIC["tags"])
        self.assertNotIn("static", METRIC["tags"])

    def test_the_answering_relations(self):
        for entry in METRIC["related"]:
            other = json.loads((DATA / "metrics" / f"{entry['id']}.json").read_text(encoding="utf-8"))
            self.assertIn("black_hole_bound_states", [e["id"] for e in other["related"]])
