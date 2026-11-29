"""The thick walls: .venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the articles. Each chart's published line element is read through
the checker's own Reader at points and held to its source's warp factor, and its published Kretschmann and
Ricci scalars to the two sectional curvatures a warp factor gives; the thin wall limit of the flat walls to
Randall and Sundrum's warp factor; every curvature to being finite across its wall; Wang's de Sitter wall at
n = 1/2 to the conformal factor over flat space that its continuation is drawn by; the equation of the
graviton to a zero mode and to the quasinormal mode the History states; and the drawings to their own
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
ME = "thick_walls"
METRIC = json.loads((DATA / "metrics" / "thick_walls.json").read_text(encoding="utf-8"))
SYSTEMS = ("gremm", "gremm_conformal", "dewolfe", "csaki", "double_wall", "bloch", "ds_slices", "ads_slices")
WALLS = ("gremm", "dewolfe", "csaki", "double_wall", "bloch", "ds_slices", "ads_slices")
PROPER = ("gremm", "dewolfe", "bloch")


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def drawing(kind):
    return json.loads((DATA / kind / "thick_walls.json").read_text(encoding="utf-8"))


# ln a of each chart from its source, with delta = 1.
def log_a(system, x, p):
    x = np.asarray(x, dtype=float)
    lc = np.logaddexp(x, -x) - math.log(2)
    if system == "gremm":
        return -p["b"] * (lc + math.log(2))
    if system == "gremm_conformal":
        return -0.5 * np.log1p(x ** 2 / p["L"] ** 2)
    if system == "dewolfe":
        return -(4 * lc + np.tanh(x) ** 2) / (4 * p["L"])
    if system == "csaki":
        return -np.log1p(lc / p["L"])
    if system == "double_wall":
        return -np.log1p(x ** (2 * p["s"])) / (2 * p["s"])
    if system == "bloch":
        return ((1 - 3 * p["rho"]) * np.tanh(x) ** 2 - 2 * lc) / (9 * p["rho"])
    if system == "ds_slices":
        return -p["n"] * lc
    return -p["n"] * np.log(np.cos(x))


VALUES = {"gremm": {"b": 1.4}, "gremm_conformal": {"L": 1.5}, "dewolfe": {"L": 1.25}, "csaki": {"L": 1.25},
          "double_wall": {"s": 3}, "bloch": {"rho": 0.2}, "ds_slices": {"n": 0.4}, "ads_slices": {"n": 1.8}}
PLACES = (-1.3, -0.4, 0.2, 0.9, 1.4)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart at points against its source."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import thick_walls as tw
        import verify_metrics as vm
        cls.sp, cls.vm, cls.tw = sp, vm, tw

    def read(self, system):
        c = chart(system)
        reader = self.vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], (),
                                held=self.tw.HELD.get((ME, system), ()), rates=self.tw.RATES.get((ME, system)))
        line = c["line_element"].replace("c^2", "").replace("2nct", "2nt")
        return c, reader, self.vm.metric_from_line_element(reader, line, c["coords"])

    def number(self, reader, value, system, x):
        values = {**VALUES[system], "delta": 1}
        at = {reader.parameters[k]: self.sp.nsimplify(v) for k, v in values.items() if k in reader.parameters}
        at[reader.symbol[self.tw.FIFTH[system]]] = self.sp.nsimplify(x)
        at.update({reader.symbol[k]: 0 for k in ("t", "x_1", "x_2", "x_3")})
        value = self.sp.sympify(value).subs(reader.held).subs(reader.held).doit()
        return float(self.sp.N(value.subs(at), 30))

    def test_the_eight_charts(self):
        self.assertEqual([c["id"] for c in METRIC["coordinates"]], list(SYSTEMS))

    def test_each_warp_factor_is_its_sources(self):
        for system in SYSTEMS:
            c, reader, g = self.read(system)
            for x in PLACES:
                want = math.exp(2 * float(log_a(system, x, VALUES[system])))
                for i in range(4):
                    self.assertAlmostEqual(self.number(reader, g[i, i], system, x) / want, -1.0 if i == 0 else 1.0,
                                           places=10, msg=f"{system} slot {i} at {x}")
                fifth = self.number(reader, g[4, 4], system, x)
                self.assertAlmostEqual(fifth, 1.0 if system in PROPER else want, places=10, msg=system)

    def test_the_published_scalars_are_those_of_the_warp_factor(self):
        """With h = da/dr / a along the proper distance and K the curvature of the slices over a^2, the sectional
        curvatures are -(h' + h^2) across the wall and K/a^2 - h^2 along it."""
        for system in SYSTEMS:
            c, reader, _ = self.read(system)
            p = VALUES[system]
            K = {"ds_slices": p.get("n", 0) ** 2, "ads_slices": -p.get("n", 0) ** 2}.get(system, 0)
            for x in PLACES:
                d = 1e-3
                A = log_a(system, x + d * np.array([-2, -1, 0, 1, 2]), p)
                A1 = float((A[0] - 8 * A[1] + 8 * A[3] - A[4]) / (12 * d))
                A2 = float((-A[0] + 16 * A[1] - 30 * A[2] + 16 * A[3] - A[4]) / (12 * d * d))
                a2 = math.exp(2 * float(A[2]))
                if system in PROPER:
                    across, along = -(A2 + A1 ** 2), -A1 ** 2
                else:
                    across, along = -A2 / a2, (K - A1 ** 2) / a2
                R = 8 * across + 12 * along
                kr = 16 * across ** 2 + 24 * along ** 2
                got_R = self.number(reader, reader(c["ricci_scalar"].split("=")[1]), system, x)
                got_K = self.number(reader, reader(c["kretschmann"].split("=")[1]), system, x)
                self.assertAlmostEqual(got_R, R, places=5, msg=f"{system} R at {x}")
                self.assertAlmostEqual(got_K, kr, places=4, msg=f"{system} K at {x}")

    def test_the_weyl_tensor_is_empty(self):
        for system in SYSTEMS:
            for variant in chart(system)["weyl_tensor"]["variants"].values():
                self.assertEqual(variant["nonzero"], [], system)

    def test_every_convention_states_its_scalar_in_one_unit(self):
        for system in SYSTEMS:
            text = chart(system)["convention"]
            self.assertIn("in units with $\\kappa = 2$", text, system)
            printed = system in ("double_wall", "ds_slices", "ads_slices")
            self.assertEqual("in units with $\\kappa = 1$" in text, printed, system)


class Limits(unittest.TestCase):
    """What the History says of the walls, from their warp factors."""

    def test_the_thin_wall_is_randall_and_sundrums(self):
        """At a fixed radius L = 1 of the anti-de Sitter space and a fixed place, a over its value in the middle
        tends to e^{-|r|/L}, and for the conformally flat wall to 1/(1 + |z|/L)."""
        for thickness in (1e-2, 1e-3):
            for r in (0.3, 1.0, 2.0):
                x = r / thickness
                for system, p in (("gremm", {"b": thickness}), ("dewolfe", {"L": 1 / thickness})):
                    a = math.exp(float(log_a(system, x, p) - log_a(system, 0.0, p)))
                    self.assertLess(abs(a / math.exp(-r) - 1), 3 * thickness, f"{system} at {thickness}")
                a = math.exp(float(log_a("csaki", x, {"L": 1 / thickness})))
                self.assertLess(abs(a * (1 + r) - 1), 3 * thickness)

    def test_far_from_a_flat_wall_the_warp_factor_falls_at_the_stated_rate(self):
        for system, p, L in (("gremm", {"b": 1.4}, 1 / 1.4), ("dewolfe", {"L": 1.25}, 1.25),
                             ("bloch", {"rho": 0.2}, 0.9)):
            slope = float(log_a(system, 31.0, p) - log_a(system, 30.0, p))
            self.assertAlmostEqual(slope, -1 / L, places=9, msg=system)

    def test_the_double_wall_peaks_twice(self):
        """The energy density -G^t_t of s = 3 has two peaks and that of s = 1 one; with 8 pi G_5 = 1."""
        z = np.linspace(-4, 4, 8001)
        for s, peaks in ((1, 1), (3, 2), (5, 2)):
            q = np.abs(z) ** (2 * s - 2)
            rho = 3 * q * ((2 * s - 1) - 2 * q * z ** 2) / (1 + q * z ** 2) ** (2 - 1 / s)
            top = (rho[1:-1] > rho[:-2]) & (rho[1:-1] >= rho[2:])
            self.assertEqual(int(np.sum(top & (rho[1:-1] > 0))), peaks, s)

    def test_the_zero_mode_of_the_graviton_on_gremms_wall(self):
        """The graviton's equation is (-d^2/dz^2 + U) psi = m^2 psi with U = (3/2)A_zz + (9/4)A_z^2, A = -ln(1 + z^2)/2
        in Gremm's chart at b = 1 and L = 1, and e^{3A/2} solves it at m = 0."""
        z = np.linspace(-3, 3, 13)
        A1, A2 = -z / (1 + z ** 2), (z ** 2 - 1) / (1 + z ** 2) ** 2
        U = 1.5 * A2 + 2.25 * A1 ** 2
        np.testing.assert_allclose(U, self.well(z), atol=1e-12)
        d = 1e-4
        second = (self.zero(z + d) - 2 * self.zero(z) + self.zero(z - d)) / d ** 2
        np.testing.assert_allclose(second / self.zero(z), U, atol=1e-5)

    def test_the_first_quasinormal_mode_is_the_one_the_history_states(self):
        """On the ray z = x e^{i theta} the outgoing wave dies off, so a decaying mode is an eigenvalue, the same at
        every angle that uncovers it."""
        self.assertIn("$(0.997 - 0.526i)/\\delta$", METRIC["history"])
        for angle in (0.75, 0.85):
            modes = self.modes(angle)
            first = modes[np.argmin(np.abs(modes - (0.997 - 0.526j)))]
            self.assertLess(abs(first - (0.9970184 - 0.5263654j)), 1e-5, angle)

    @staticmethod
    def well(z):
        return 3 * (5 * z ** 2 - 2) / (4 * (z ** 2 + 1) ** 2)

    @staticmethod
    def zero(z):
        return (1 + z ** 2) ** -0.75

    def modes(self, angle, n=260, far=40.0):
        """The masses of the odd modes, from Chebyshev points on 0 < x < far."""
        k = np.arange(n + 1)
        c = np.cos(np.pi * k / n)
        w = np.ones(n + 1)
        w[0] = w[-1] = 2
        w = w * (-1.0) ** k
        D = np.outer(w, 1 / w) / (np.subtract.outer(c, c) + np.eye(n + 1))
        D = -2 / far * (D - np.diag(D.sum(1)))
        z = (far / 2 * (1 - c))[1:-1] * np.exp(1j * angle)
        return np.sqrt(np.linalg.eigvals(-np.exp(-2j * angle) * (D @ D)[1:-1, 1:-1] + np.diag(self.well(z))))


class Drawings(unittest.TestCase):
    """The drawings against what their captions say."""

    @classmethod
    def setUpClass(cls):
        import thick_walls_drawings as d
        cls.d = d

    def test_a_spacetime_diagram_of_every_chart(self):
        systems = drawing("diagrams")["systems"]
        self.assertEqual(set(systems), set(SYSTEMS))

    def test_an_embedding_of_every_wall(self):
        self.assertEqual([v["id"] for v in drawing("embedding")["views"]], list(WALLS))

    def test_a_curvature_view_of_every_wall(self):
        self.assertEqual([v["id"] for v in drawing("curvature")["views"]], list(WALLS))

    def test_two_conformal_diagrams(self):
        self.assertEqual([v["id"] for v in drawing("conformal")["views"]], ["gremm", "ds_slices"])

    def test_the_de_sitter_wall_is_flat_space_times_a_factor(self):
        """a^2 (-dt^2 + dz^2) = 8/(1 + (UV)^2) (-dU dV), and the slices of radius 2 a are those of flat space's
        hyperboloids at the distance rho = e^{z/2}."""
        t, z = np.meshgrid(np.linspace(-3, 3, 13), np.linspace(-3, 3, 13))
        U, V = -np.exp((z - t) / 2), np.exp((z + t) / 2)
        np.testing.assert_allclose(8 / (1 + (U * V) ** 2) * (-U * V) / 4, 1 / np.cosh(z), rtol=1e-12)
        np.testing.assert_allclose(8 / (1 + np.exp(2 * z)) * np.exp(z), 4 / np.cosh(z), rtol=1e-12)
        p, q = self.d.ds_pq(t, z)
        np.testing.assert_allclose(np.tan(p), U, rtol=1e-9)
        np.testing.assert_allclose(np.tan(q), V, rtol=1e-9)

    def test_the_continuation_is_smooth_across_its_horizons(self):
        edge = np.linspace(-1.4, 1.4, 57)
        self.assertTrue(np.all(np.isfinite(self.d.ds_factor(0 * edge, edge))))
        self.assertTrue(np.all(self.d.ds_factor(0 * edge, edge) > 0))
        # 1/n = 3 gives 1 + (X.X)^3, which vanishes inside the light cone, the odd case of Wang's statement.
        x = np.linspace(-3, 0, 301)
        self.assertGreater(float(np.min(1 + x ** 2)), 0)
        self.assertLess(float(np.min(1 + x ** 3)), 0)

    def test_the_anti_de_sitter_wall_is_embedded_out_to_an_eighth_of_a_turn(self):
        view = next(v for v in drawing("embedding")["views"] if v["id"] == "ads_slices")
        self.assertIn("\\pi\\delta/4", view["stops"][0])
        self.assertAlmostEqual(math.tan(self.d.ADS_TOP / 2), 1.0, places=12)


if __name__ == "__main__":
    unittest.main()
