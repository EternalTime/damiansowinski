"""The halos of a flat rotation curve: .venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the articles. The speed of the circular orbits of every chart is read from
its published metric by differences, the published Einstein tensor of every constant g_rr is held to the stress that
constant gives, and the scalar field's potential, the surplus of solid angle, the ratio of the fluid's pressure to its
density, and the bending of light are held to what the History states of them; the drawings are held to their own
captions. The tests that read the mathematics need sympy and are skipped where it is absent.
"""
import importlib.util
import json
import math
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
ME = "flat_rotation_curve"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
SYSTEMS = ("any_halo", "scalar_field", "proper_distance", "scalar_constant", "perfect_fluid", "fluid_constant", "conformal", "conformally_flat", "averaged_pressure", "newtonian")
VIEWS = ("scalar", "fluid", "cluster", "flat", "constant", "closed", "averaged", "joined")
VALUES = {"r_0": 1.2, "ell_0": 1.2, "rho_0": 1.2, "C": 0.4, "L": 4.5, "k": 1.4, "w": 0.2, "r_c": 0.02, "r_b": 4.5}
PLACES = (0.8, 1.3, 2.9)
SPEEDS = (1 / 3, 0.5, 0.65)


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def drawing(kind):
    return json.loads((DATA / kind / f"{ME}.json").read_text(encoding="utf-8"))


def constant(v):
    """g_rr of each chart whose g_rr is constant, in the areal radius."""
    return {"scalar_field": 1 - v ** 4, "proper_distance": 1 - v ** 4, "perfect_fluid": 1 + 2 * v ** 2 - v ** 4,
            "conformal": VALUES["k"] ** 2 * (1 - v ** 2) ** 2, "conformally_flat": (1 - v ** 2) ** 2,
            "newtonian": 1 / (1 - 2 * v ** 2)}


def bending(a, v):
    """The bending of light by a halo with the constant g_rr = a that has no edge, from the photon's equation
    (dr/dphi)^2 = (r^4/a)(N0^2/(b^2 N^2) - 1/r^2) by quadrature, in s with r = r_min/sin^p(s) and p = 1/(1 - v^2),
    where the integrand is sqrt(a)/(1 - v^2)."""
    s = np.linspace(1e-6, math.pi / 2 - 1e-6, 200001)
    p = 1 / (1 - v ** 2)
    r = np.sin(s) ** -p
    drds = -p * np.cos(s) * np.sin(s) ** (-p - 1)
    rate = math.sqrt(a) / (r ** 2 * np.sqrt(r ** (-2 * v ** 2) - r ** -2.0)) * np.abs(drds)
    return 2 * float(np.sum(0.5 * (rate[1:] + rate[:-1]) * np.diff(s))) - math.pi


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart at points."""

    @classmethod
    def setUpClass(cls):
        import flat_rotation_curve as frc
        import sympy as sp
        import verify_metrics as vm
        cls.sp, cls.vm, cls.frc = sp, vm, frc

    def function(self, system, text, v):
        """A published value of a chart as a function of its radius on the equator, its names written out."""
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], (), held=self.frc.HELD[(ME, system)],
                                rates=self.frc.RATES[(ME, system)])
        value = self.sp.sympify(reader(text))
        if "m" in reader.parameters:
            value = value.subs(reader.parameters["m"], reader.symbol["r"] / 7).doit()
        value = value.subs(reader.held).subs(reader.held).doit()
        at = {reader.parameters[k]: x for k, x in {**VALUES, "v": v}.items() if k in reader.parameters}
        at[reader.symbol["\\theta"]] = self.sp.pi / 2
        value = value.subs(at)
        x = reader.symbol[c["coords"][1]]
        return lambda place: float(self.sp.N(value.subs(x, place), 30))

    def component(self, system, field, indices, v, variant=None):
        block = chart(system)[field]
        entries = block["variants"][variant]["nonzero"] if variant else block
        text = next((e["value"] for e in entries if e["indices"] == indices), "0")
        return self.function(system, text, v)

    def test_the_ten_charts(self):
        self.assertEqual([c["id"] for c in METRIC["coordinates"]], list(SYSTEMS))

    def test_the_circular_orbits_have_one_speed(self):
        """A circular orbit's speed for an observer at rest, (d ln g_tt/dx)/(d ln g_theta theta/dx) squared."""
        d = 1e-4
        for v in SPEEDS:
            for system in SYSTEMS:
                tt = self.component(system, "metric_components", ["t", "t"], v)
                sphere = self.component(system, "metric_components", ["\\theta", "\\theta"], v)
                for x in PLACES:
                    speed2 = (math.log(tt(x + d) / tt(x - d))) / math.log(sphere(x + d) / sphere(x - d))
                    self.assertAlmostEqual(speed2, v ** 2, places=6, msg=f"{system} at {x}, v = {v}")

    def test_no_metric_is_asymptotically_flat(self):
        for system in SYSTEMS:
            if system != "newtonian":
                tt = self.component(system, "metric_components", ["t", "t"], 0.5)
                self.assertGreater(tt(1e12) / tt(1.0), 100, system)

    def test_the_published_stress_of_a_constant_g_rr(self):
        for v in SPEEDS:
            for system, a in constant(v).items():
                name = chart(system)["coords"][1]
                sphere = self.component(system, "metric_components", ["\\theta", "\\theta"], v)
                want = (-(a - 1) / a, (1 + 2 * v ** 2 - a) / a, v ** 4 / a)
                for slot, value in zip(("t", name, "\\theta"), want):
                    G = self.component(system, "einstein_tensor", [slot, slot], v, "ul")
                    for x in PLACES:
                        self.assertAlmostEqual(G(x) * sphere(x), value, places=9, msg=f"{system} {slot} at {x}")

    def test_the_potential_of_the_scalar_field(self):
        """With kappa_0 = 1, V = -(T^t_t + T^r_r)/2, which is -v^2/((1 - v^2)r^2) with and without the constants."""
        for v in SPEEDS:
            for system in ("scalar_field", "scalar_constant"):
                tt = self.component(system, "einstein_tensor", ["t", "t"], v, "ul")
                rr = self.component(system, "einstein_tensor", ["r", "r"], v, "ul")
                for x in PLACES:
                    self.assertAlmostEqual(-(tt(x) + rr(x)) / 2 * x ** 2, -v ** 2 / (1 - v ** 2), places=9, msg=system)

    def test_the_constant_changes_the_sign_of_the_density(self):
        """The density of the scalar field with a constant is positive where (1 + 2v^2)q > v^4."""
        v = 0.5
        G = self.component("scalar_constant", "einstein_tensor", ["t", "t"], v, "ul")
        for x in (0.8, 1.3, 2.9, 4.0, 8.0):
            q = (1 - v ** 4) * VALUES["C"] * (VALUES["r_0"] / x) ** (2 + 2 * v ** 2)
            self.assertEqual(-G(x) > 0, (1 + 2 * v ** 2) * q > v ** 4, x)

    def test_the_surplus_of_solid_angle(self):
        for v in SPEEDS:
            sphere = self.component("proper_distance", "metric_components", ["\\theta", "\\theta"], v)
            for x in PLACES:
                self.assertAlmostEqual(sphere(x) / x ** 2, 1 / (1 - v ** 4), places=12)

    def test_the_conformally_flat_halo_has_no_weyl_tensor(self):
        for variant in chart("conformally_flat")["weyl_tensor"]["variants"].values():
            self.assertEqual(variant["nonzero"], [])

    def test_the_averaged_pressure(self):
        """P_r + 2 P_theta = 3 w rho."""
        for v in SPEEDS:
            G = [self.component("averaged_pressure", "einstein_tensor", [s, s], v, "ul") for s in ("t", "r", "\\theta")]
            for x in PLACES:
                self.assertAlmostEqual(G[1](x) + 2 * G[2](x), -3 * VALUES["w"] * G[0](x), places=9)

    def test_the_halo_meets_schwarzschild_at_its_edge(self):
        v, edge = 0.5, VALUES["r_b"]
        f = 1 - 2 * v ** 2
        self.assertAlmostEqual(self.component("newtonian", "metric_components", ["t", "t"], v)(edge), -f, places=12)
        self.assertAlmostEqual(self.component("newtonian", "metric_components", ["r", "r"], v)(edge), 1 / f, places=12)


class Statements(unittest.TestCase):
    """What the History says, from the stress of a constant g_rr = a with 8 pi G = c = 1."""

    @staticmethod
    def stress(a, v):
        return (a - 1) / a, (1 + 2 * v ** 2 - a) / a, v ** 4 / a

    def test_the_scalar_field_at_the_speeds_of_galaxies(self):
        rho, radial, across = self.stress(1 - 1e-12, 1e-3)
        self.assertLess(rho, 0)
        self.assertLess(abs(math.log10(-rho) + 12), 0.1)
        self.assertLess(abs(math.log10(radial / -rho) - 6), 0.5)
        self.assertAlmostEqual(rho + across, 0, places=15)

    def test_the_perfect_fluid(self):
        for v in SPEEDS + (math.sqrt(0.5),):
            rho, radial, across = self.stress(1 + 2 * v ** 2 - v ** 4, v)
            self.assertAlmostEqual(radial, across, places=12)
            self.assertAlmostEqual(radial / rho, v ** 2 / (2 - v ** 2), places=12)
        # Radiation, the sphere of Misner and Zapolsky, at v^2 = 1/2: a third, and g_rr = 7/4.
        self.assertAlmostEqual(radial / rho, 1 / 3, places=12)
        self.assertAlmostEqual(1 + 2 * 0.5 - 0.25, 7 / 4, places=12)

    def test_no_pressure_along_the_radius(self):
        for v in SPEEDS:
            self.assertAlmostEqual(self.stress(1 + 2 * v ** 2, v)[1], 0, places=12)

    def test_the_bending_of_light(self):
        """pi(sqrt(a)/(1 - v^2) - 1) for a halo with no edge, zero for the conformally flat one, and Sengupta's
        pi v^2 (2 + 3w)/(1 + 3w) at the leading order in v."""
        for v in (0.1, 0.3):
            for a in (1 - v ** 4, 1 + 2 * v ** 2 - v ** 4, 1 + 2 * v ** 2, (1 - v ** 2) ** 2):
                self.assertAlmostEqual(bending(a, v), math.pi * (math.sqrt(a) / (1 - v ** 2) - 1), places=4)
        v = 1e-3
        for w in (0.0, 1 / 3, -0.2):
            a = 1 + 2 * v ** 2 * (1 + v ** 2) / (1 + 3 * w)
            exact = math.pi * (math.sqrt(a) / (1 - v ** 2) - 1)
            self.assertAlmostEqual(exact / (math.pi * v ** 2 * (2 + 3 * w) / (1 + 3 * w)), 1, places=4)

    def test_the_references_stand_in_the_order_of_first_citation(self):
        import re
        seen = []
        for text in [METRIC["history"]] + [entry["text"] for entry in METRIC["related"]]:
            for group in re.findall(r"\[([a-z0-9, ]+)\]", text):
                seen += [key for key in group.split(", ") if key not in seen]
        self.assertEqual(METRIC["references"], seen)


class Drawings(unittest.TestCase):
    """The drawings against what their captions say."""

    @classmethod
    def setUpClass(cls):
        import flat_rotation_curve_drawings as d
        cls.d = d

    def test_a_spacetime_diagram_of_every_chart(self):
        self.assertEqual(set(drawing("diagrams")["systems"]), set(SYSTEMS))

    def test_the_views(self):
        self.assertEqual([v["id"] for v in drawing("embedding")["views"]], list(VIEWS))
        self.assertEqual([v["id"] for v in drawing("conformal")["views"]], ["halo", "joined", "closed"])
        self.assertEqual([v["id"] for v in drawing("curvature")["views"]], ["scalar", "joined"])

    def test_the_cones(self):
        """Every point of a cone lies at its slope: v^2 for the scalar field in Minkowski space."""
        slopes = {"scalar": 0.25, "fluid": math.sqrt(7) / 4, "cluster": 0.5 * math.sqrt(2), "flat": math.sqrt(7) / 4}
        for view in drawing("embedding")["views"]:
            if view["id"] in slopes:
                for _, rho, z in view["surfaces"][0]["pieces"][0]["points"]:
                    self.assertAlmostEqual(z, slopes[view["id"]] * rho, places=6, msg=view["id"])

    def test_the_circles_of_the_captions(self):
        self.assertAlmostEqual(self.d.EQUATOR_OF_FLUID, 0.854, places=3)
        self.assertAlmostEqual(self.d.SMALLEST, 1.26, places=2)
        self.assertAlmostEqual(16 / 23 - self.d.EQUATOR_OF_FLUID ** 2.3, 0, places=12)

    def test_the_tortoise_coordinates(self):
        """Each closed form has the slope sqrt(g_rr)/N of its chart."""
        d = 1e-6
        for r in (0.3, 0.7):
            slope = (self.d.halo_rstar(r + d) - self.d.halo_rstar(r - d)) / (2 * d)
            self.assertAlmostEqual(float(slope), math.sqrt(15 / 16) * r ** -0.25, places=6)
            slope = (self.d.joined_rstar(r + d) - self.d.joined_rstar(r - d)) / (2 * d)
            self.assertAlmostEqual(float(slope), 2 * r ** -0.25, places=6)
            slope = (self.d.closed_rstar(r + 1e-3) - self.d.closed_rstar(r - 1e-3)) / 2e-3
            self.assertAlmostEqual(float(slope), r ** -0.25 / math.sqrt(16 / 23 - r ** 2.3), places=3)

    def test_light_reaches_the_centre_in_the_stated_times(self):
        self.assertAlmostEqual(float(self.d.halo_rstar(1.0)), math.sqrt(5 / 3), places=12)
        self.assertAlmostEqual(float(self.d.joined_rstar(1.0)), 8 / 3, places=12)


if __name__ == "__main__":
    unittest.main()
