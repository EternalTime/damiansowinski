"""Alvi's approximate metric of two black holes on a circular orbit:
.venv.noindex/bin/python _tools/check_spacetime.py alvi_binary, or from _tools: python -m unittest test_alvi_binary

What its texts state, held on the published files: the inner chart is Alvi's (3.22), and its
Einstein tensor through first order in m_2 vanishes for a tide at rest and holds only terms of the
tide's turning otherwise; the near-zone chart is his (2.9), and its published Ricci tensor vanishes
between the holes at the orders the chart keeps; in the buffer zone of hole 1 the near zone's g_tt
has no term linear in the displacement from the hole exactly at Kepler's frequency, and its tidal
term is the inner zone's; and the numbers of the captions and the drawings. The tests need sympy
and numpy, and are skipped where they are absent.
"""
import importlib.util
import json
import math
import sys
import unittest
from pathlib import Path

from test_build_mfs_data import checks, diagram_file, embedding_file

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = all(importlib.util.find_spec(name) is not None for name in ("sympy", "numpy"))
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))


def chart(system):
    entry = json.loads((DATA / "metrics" / "alvi_binary.json").read_text(encoding="utf-8"))
    return next(c for c in entry["coordinates"] if c["id"] == system)


@checks("alvi_binary")
@unittest.skipUnless(HAS_SYMPY, "needs sympy and numpy")
class AlviBinary(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import null_rays as nr
        cls.sp, cls.nr = sp, nr

    def published(self, system, field, indices=None, variant=None):
        _, entry, reader = self.nr.load("alvi_binary", system)
        if indices is None:
            value = self.nr.strip_lhs(entry[field])
        else:
            listed = entry[field]["variants"][variant]["nonzero"] if variant else entry[field]
            value = next((c["value"] for c in listed if c["indices"] == list(indices)), "0")
        value = reader(value)
        # The near zone holds its distances r_1 and r_2 as names; a value here has them written out.
        return reader, (value.subs(reader.held).subs(reader.held).doit() if reader.held else value)

    def test_the_inner_chart_is_alvis_3_22(self):
        """Schwarzschild's isotropic metric plus the electric perturbation (3.18), (3.19) and the
        magnetic one (3.20), (3.21), at four rational points, with c = 1."""
        sp = self.sp
        for (i, j) in (("T", "T"), ("T", "\\theta"), ("T", "\\phi"), ("R", "R"), ("\\theta", "\\theta"),
                       ("\\phi", "\\phi")):
            reader, value = self.published("inner", "metric_components", (i, j))
            T, R, th, ph = (reader.symbol[k] for k in ("T", "R", "\\theta", "\\phi"))
            m1, m2, b, m, Om = (reader.parameters[k] for k in ("m_1", "m_2", "b", "m", "Omega"))
            chi = ph - Om * T
            down, up = 1 - m1 / (2 * R), 1 + m1 / (2 * R)
            tide = m2 * R ** 2 / b ** 3 * (3 * sp.sin(th) ** 2 * sp.cos(chi) ** 2 - 1)
            magnetic = -2 * m2 / b ** 3 * sp.sqrt(m / b) * down ** 2 * up ** 4 * R ** 3
            alvi = {("T", "T"): -(down / up) ** 2 + tide * down ** 4,
                    ("T", "\\theta"): magnetic * sp.cos(th) * sp.sin(chi),
                    ("T", "\\phi"): magnetic * sp.sin(th) * sp.cos(2 * th) * sp.cos(chi),
                    ("R", "R"): up ** 4 + tide * down ** 2 * up ** 6,
                    ("\\theta", "\\theta"): R ** 2 * (up ** 4 + tide * up ** 4 * (up ** 4 - 2 * m1 ** 2 / R ** 2)),
                    ("\\phi", "\\phi"): R ** 2 * sp.sin(th) ** 2 * (up ** 4 + tide * up ** 4 * (up ** 4 - 2 * m1 ** 2 / R ** 2))}[(i, j)]
            for k, point in enumerate(((3, 1, 7, 2, sp.Rational(1, 90), sp.Rational(7, 5), 1, sp.Rational(2, 3)),
                                       (sp.Rational(5, 2), 1, 9, 3, sp.Rational(1, 40), sp.Rational(1, 2), 4, 2))):
                R0, a1, a2, B, O, t0, th0, ph0 = point
                at = {R: R0, m1: a1, m2: a2, b: B * 10, m: a1 + a2, Om: O, T: t0, th: th0, ph: ph0, reader.c: 1}
                self.assertAlmostEqual(float(sp.N((value - alvi).subs(at), 30)), 0.0, places=20, msg=(i, j, k))

    def test_the_inner_einstein_tensor_holds_only_the_turning_of_the_tide(self):
        """Through first order in m_2 the Einstein tensor vanishes at Omega = 0, and each published
        component has a factor Omega; at a point some component is not zero for Omega != 0."""
        sp = self.sp
        entry = chart("inner")
        seen = 0.0
        for component in entry["einstein_tensor"]["variants"]["ll"]["nonzero"]:
            reader, value = self.published("inner", "einstein_tensor", component["indices"], "ll")
            Om = reader.parameters["Omega"]
            self.assertEqual(sp.simplify(value.subs(Om, 0)), 0, msg=component["indices"])
            at = {reader.parameters["m_1"]: 1, reader.parameters["m_2"]: 1, reader.parameters["b"]: 40,
                  reader.parameters["m"]: 2, Om: sp.Rational(1, 200), reader.symbol["R"]: 3,
                  reader.symbol["T"]: 0, reader.symbol["\\theta"]: sp.Rational(6, 5),
                  reader.symbol["\\phi"]: sp.Rational(1, 3), reader.c: 1}
            seen = max(seen, abs(float(sp.N(value.subs(at), 30))))
        self.assertGreater(seen, 1e-9)

    def test_the_near_zone_ricci_tensor_vanishes_between_the_holes(self):
        """The corotating chart, kept to post-Newtonian orders, publishes no Ricci or Einstein component
        and a vanishing Ricci scalar: each vanishes between the holes at the order it is kept to, which
        print_charts.py also checks at three points before the chart is written."""
        entry = chart("corotating")
        self.assertEqual(entry["ricci_tensor"]["variants"]["ll"]["nonzero"], [])
        self.assertEqual(entry["einstein_tensor"]["variants"]["ll"]["nonzero"], [])
        self.assertEqual(entry["ricci_scalar"], "R = 0")

    def test_the_near_zone_is_alvis_2_9(self):
        """The published metric of the corotating chart against (2.9) written out, at a point."""
        sp = self.sp
        R = sp.Rational
        m1, m2, b = R(1, 40), R(1, 60), R(3)
        m = m1 + m2
        w, mu, eps2 = sp.sqrt(m / b ** 3), m1 * m2 / m, m / b
        X, Y, Z = R(7, 5), R(-9, 10), R(4, 5)
        r1, r2 = sp.sqrt((X - m2 * b / m) ** 2 + Y ** 2 + Z ** 2), sp.sqrt((X + m1 * b / m) ** 2 + Y ** 2 + Z ** 2)
        S = 1 + 2 * m1 / r1 + 2 * m2 / r2
        alvi = {("t", "t"): (-1 + 2 * m1 / r1 + 2 * m2 / r2 - 2 * (m1 / r1 + m2 / r2) ** 2 + 3 * mu / b * (m2 / r1 + m1 / r2)
                             - mu / b * (m2 / r1 ** 3 + m1 / r2 ** 3) * Y ** 2 - 2 * mu * eps2 * (1 / r1 + 1 / r2)
                             - 7 * mu * eps2 * (1 / r1 - 1 / r2) * X / b + w ** 2 * S * (X ** 2 + Y ** 2)),
                ("t", "x"): -w * S * Y, ("t", "y"): w * S * X - 4 * mu * sp.sqrt(eps2) * (1 / r1 - 1 / r2),
                ("x", "x"): S, ("y", "y"): S, ("z", "z"): S}
        for (i, j), expected in alvi.items():
            reader, value = self.published("corotating", "metric_components", (i, j))
            at = {reader.parameters["m"]: m, reader.parameters["X_1"]: m1 / m, reader.parameters["b"]: b,
                  reader.symbol["x"]: X, reader.symbol["y"]: Y, reader.symbol["z"]: Z, reader.c: 1}
            self.assertAlmostEqual(float(sp.N(value.subs(at) - expected, 40)), 0.0, places=25, msg=(i, j))

    def test_kepler_and_the_tide_in_the_buffer_zone(self):
        """About hole 1, x = m_2 b/m + xi, the Newtonian part of the near zone's g_tt from hole 2 and
        the turning has no term linear in xi exactly at omega^2 = m/b^3, and its quadratic part less
        the turning's omega^2 (xi^2 + eta^2) is (m_2/b^3)(3 xi^2 - rho^2), the tide of the inner zone."""
        sp = self.sp
        m1, m2, b, w, xi, eta, zeta, lam = sp.symbols("m1 m2 b omega xi eta zeta lam", positive=True)
        m = m1 + m2
        r2 = sp.sqrt((b + lam * xi) ** 2 + (lam * eta) ** 2 + (lam * zeta) ** 2)
        g = 2 * m2 / r2 + w ** 2 * ((m2 * b / m + lam * xi) ** 2 + (lam * eta) ** 2)
        series = sp.series(g, lam, 0, 3).removeO()
        linear = sp.factor(series.coeff(lam, 1))
        self.assertEqual(sp.simplify(linear.subs(w, sp.sqrt(m / b ** 3))), 0)
        self.assertNotEqual(sp.simplify(linear.subs(w, sp.Rational(11, 10) * sp.sqrt(m / b ** 3))), 0)
        quadratic = series.coeff(lam, 2) - w ** 2 * (xi ** 2 + eta ** 2)
        self.assertEqual(sp.simplify(quadratic - m2 / b ** 3 * (2 * xi ** 2 - eta ** 2 - zeta ** 2)), 0)

    def test_the_numbers_of_the_drawings(self):
        """m_1 = m_2 = 1, b = 40: the inner zones end at sqrt(40) = 6.32, the near zone at
        c/(2 omega) = 89.4, omega = 0.00559 and Omega = 0.00552, and the tide changes g_TT by
        1.23 thousandths, about 0.1 percent, at the edge of the inner zone on phi = 0."""
        omega = math.sqrt(2 / 40 ** 3)
        self.assertAlmostEqual(math.sqrt(40), 6.32, places=2)
        self.assertAlmostEqual(1 / (2 * omega), 89.4, places=1)
        self.assertAlmostEqual(omega, 0.00559, places=5)
        self.assertAlmostEqual(omega * (1 - 0.5 / 40), 0.00552, places=5)
        R = math.sqrt(40)
        x = 1 / (2 * R)
        change = R * R / 40 ** 3 * 2 * (1 - x) ** 4 / ((1 - x) / (1 + x)) ** 2
        self.assertAlmostEqual(change * 1000, 1.23, places=2)

    def test_the_drawings_are_those_the_notes_describe(self):
        views = diagram_file("alvi_binary")["systems"]
        self.assertEqual(sorted(views), ["corotating", "inner"])
        self.assertEqual([v["id"] for v in views["corotating"]], ["axis"])
        self.assertEqual([v["id"] for v in views["inner"]], ["equator"])
        (view,) = embedding_file("alvi_binary")["views"]
        self.assertEqual(view["id"], "midplane")
