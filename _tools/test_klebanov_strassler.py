"""The throats of Klebanov and Strassler and of Klebanov and Tseytlin:
.venv.noindex/bin/python -m unittest discover -s _tools

What the page states, held to the sources. The published line element of each chart is read through the checker's own
Reader at points; the warp factor, its limits, the matching of the two throats, the first order system of the fluxes,
the gravity near the singularity, the tip and the times light takes are computed here apart from the charts; and each
published chart passes its own checks again. The tests that read the mathematics need sympy and are skipped where
it is absent.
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
METRIC = json.loads((DATA / "metrics" / "klebanov_strassler.json").read_text(encoding="utf-8"))
L2 = 9 / (2 * math.sqrt(2))                     # L^2 in units of g_s M alpha'


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def drop(x):
    """The integrand of the warp factor, by its series below 1/10."""
    if x < 0.1:
        a = 1 / 3 - x ** 2 / 45 + 2 * x ** 4 / 945 - x ** 6 / 4725
        b = 1 + x ** 2 / 5 + 2 * x ** 4 / 105 + x ** 6 / 945
        s = 1 + x ** 2 / 6 + x ** 4 / 120 + x ** 6 / 5040
        return x * (4 / 3 * b) ** (1 / 3) * a / s ** 2
    return (x / math.tanh(x) - 1) / math.sinh(x) ** 2 * (math.sinh(2 * x) - 2 * x) ** (1 / 3)


def integral(tau, top=60.0, n=24000):
    """I(tau) by Simpson's rule."""
    h = (top - tau) / n
    return h / 3 * sum((1 if k in (0, n) else 4 if k % 2 else 2) * drop(tau + k * h) for k in range(n + 1))


def kappa(tau):
    if tau < 1e-3:
        return (2 / 3) ** (1 / 3)
    return (math.sinh(2 * tau) - 2 * tau) ** (1 / 3) / (2 ** (1 / 3) * math.sinh(tau))


class Throat(unittest.TestCase):
    """The statements of the page, each from the integral and the fluxes."""

    def test_the_warp_factor_at_the_tip_and_far_up(self):
        self.assertAlmostEqual(integral(0.0), 0.718049781, places=7)
        for tau in (10.0, 14.0):
            far = 3 * 2 ** (-1 / 3) * (tau - 0.25) * math.exp(-4 * tau / 3)
            self.assertAlmostEqual(integral(tau, tau + 40) / far, 1, delta=2e-6)
        self.assertIn("$0.718$", chart("deformed")["parameters"][1]["description"])

    def test_the_integrand_has_no_elementary_jump_at_its_series(self):
        x = 0.1
        a = (x / math.tanh(x) - 1) / math.sinh(x) ** 2 * (math.sinh(2 * x) - 2 * x) ** (1 / 3)
        self.assertAlmostEqual(drop(x - 1e-9) / a, 1, delta=1e-7)

    def test_kappa_at_the_tip_and_far_up_and_its_slope(self):
        self.assertAlmostEqual(kappa(2e-3), (2 / 3) ** (1 / 3), delta=1e-6)
        self.assertAlmostEqual(kappa(14.0) / (2 ** (1 / 3) * math.exp(-14 / 3)), 1, delta=1e-9)
        for tau in (0.4, 1.3, 3.1):
            h = 1e-5
            slope = (kappa(tau + h) - kappa(tau - h)) / (2 * h)
            self.assertAlmostEqual(slope, 2 / (3 * kappa(tau) ** 2 * math.sinh(tau)) - kappa(tau) / math.tanh(tau), places=8)

    def test_the_square_of_the_radius_of_the_tip(self):
        self.assertAlmostEqual((4 / 3) ** (1 / 3) * math.sqrt(integral(0.0)), 0.933, places=3)
        self.assertIn("0.933\\,g_sM\\alpha'", METRIC["history"])

    def test_the_slope_of_the_warp_factor_by_kappa(self):
        """h'/h(I): I' = -2^{1/3} kappa sinh tau (1 - kappa^3 cosh tau), since 1 - kappa^3 cosh tau is
        (tau coth tau - 1)/sinh^2 tau."""
        for tau in (0.3, 1.1, 4.0):
            k = kappa(tau)
            self.assertAlmostEqual(drop(tau) / (2 ** (1 / 3) * k * math.sinh(tau) * (1 - k ** 3 * math.cosh(tau))), 1, places=9)

    def test_the_smooth_throat_approaches_the_singular_one(self):
        """With r^2 = (3/2^{5/3}) ell^2 e^{2 tau/3} and L^2 = 9 g_s M alpha'/(2 sqrt 2), h of the smooth throat is
        L^4 ln(r/r_s)/r^4 with ln(r/r_s) = (tau - 1/4)/3, and r_s = 1.05656 ell."""
        for tau in (12.0, 16.0):
            r = math.sqrt(3 / 2 ** (5 / 3)) * math.exp(tau / 3)
            rs = r * math.exp(-(tau - 0.25) / 3)
            self.assertAlmostEqual(rs, math.sqrt(3) * 2 ** (-5 / 6) * math.exp(1 / 12), places=12)
            smooth = 2 ** (2 / 3) * integral(tau, tau + 40)
            self.assertAlmostEqual(smooth / (L2 ** 2 * math.log(r / rs) / r ** 4), 1, delta=2e-6)

    def test_the_first_order_system_of_the_fluxes(self):
        """Klebanov and Strassler's f' = (1 - F) tanh^2(tau/2), k' = F coth^2(tau/2), F' = (k - f)/2."""
        F = lambda q: (math.sinh(q) - q) / (2 * math.sinh(q))  # noqa: E731
        f = lambda q: (q / math.tanh(q) - 1) / (2 * math.sinh(q)) * (math.cosh(q) - 1)  # noqa: E731
        k = lambda q: (q / math.tanh(q) - 1) / (2 * math.sinh(q)) * (math.cosh(q) + 1)  # noqa: E731
        d = lambda g, q: (g(q + 1e-5) - g(q - 1e-5)) / 2e-5  # noqa: E731
        for q in (0.5, 1.4, 3.0):
            self.assertAlmostEqual(d(f, q), (1 - F(q)) * math.tanh(q / 2) ** 2, places=8)
            self.assertAlmostEqual(d(k, q), F(q) / math.tanh(q / 2) ** 2, places=8)
            self.assertAlmostEqual(d(F, q), (k(q) - f(q)) / 2, places=8)
        # The sphere at the tip keeps the whole flux of F_3, 1 - F, and the one that shrinks loses its own.
        self.assertAlmostEqual(F(1e-2), 0, delta=1e-4)
        self.assertAlmostEqual(F(40.0), 0.5, places=12)

    def test_the_five_form_flux_of_the_singular_throat_and_the_gravity_near_it(self):
        """The flux through T^{1,1} goes as ln(r/r_s) - 1/4, so it is negative close to r_s, and a threebrane of mass per
        volume h^{-1/2} feels a force along dg_tt/dr, which turns from inward to outward at the same radius."""
        flux = lambda w: w - 0.25  # noqa: E731
        gtt = lambda w: -math.exp(2 * w) / math.sqrt(w)  # noqa: E731
        for w in (0.05, 0.2, 0.3, 1.0):
            h = 1e-6
            slope = (gtt(w + h) - gtt(w - h)) / (2 * h)
            # g_tt falls outward where gravity pulls inward.
            self.assertEqual(slope < 0, flux(w) > 0)

    def test_the_times_light_takes(self):
        n, top = 6000, 90.0
        h = top / n
        total, table = 0.0, 0.0
        # I from the far end inward by Simpson's rule on half steps, and zeta beside it.
        previous = math.sqrt(2 ** (2 / 3) * 3 * 2 ** (-1 / 3) * (top - 0.25) * math.exp(-4 * top / 3)) / (math.sqrt(6) * kappa(top))
        table = 3 * 2 ** (-1 / 3) * (top - 0.25) * math.exp(-4 * top / 3)
        values = [previous]
        for k in range(n, 0, -1):
            a, b = (k - 1) * h, k * h
            table += h / 6 * (drop(a) + 4 * drop((a + b) / 2) + drop(b))
            values.append(math.sqrt(2 ** (2 / 3) * table) / (math.sqrt(6) * kappa(a)))
        total = h / 3 * sum((1 if k in (0, n) else 4 if k % 2 else 2) * v for k, v in enumerate(values))
        self.assertAlmostEqual(total, 3.00272, places=4)
        # The singular throat: sqrt(w) e^{-w} over w, Gamma(3/2).
        self.assertAlmostEqual(math.gamma(1.5), math.sqrt(math.pi) / 2, places=12)

    def test_the_tip_is_regular_and_space_ends_there(self):
        """The 2-sphere that shrinks has radius tau/2 times what the distance to the tip is per unit tau, and the circle of psi
        has the circumference of a great circle of the 3-sphere."""
        tau = 1e-3
        radius = math.sqrt(kappa(tau)) * math.sinh(tau / 2)
        distance = tau / (math.sqrt(6) * kappa(tau))
        self.assertAlmostEqual(radius / distance, 1, delta=1e-6)
        warp = 2 ** (2 / 3) * integral(0.0)
        circle = 2 * warp ** 0.25 / (math.sqrt(6) * kappa(0.0))
        self.assertAlmostEqual(circle ** 2, (4 / 3) ** (1 / 3) * math.sqrt(integral(0.0)), places=9)

    def test_the_singular_throat_embeds_where_its_circles_grow_slowly(self):
        for w in (1 / 6 - 0.01, 1 / 6, 1 / 6 + 0.01):
            growth = w ** -0.75 / 6 / w ** 0.25
            self.assertEqual(growth <= 1 + 1e-12, w >= 1 / 6)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    def test_each_published_line_element_and_the_sources(self):
        """The published components at a point, against the sum of squares of Klebanov and Strassler's one-forms and the
        line element of Klebanov and Tseytlin."""
        import numpy as np
        import sympy as sp
        import klebanov_strassler as ks
        import verify_metrics as vm

        for system in ks.CHARTS:
            entry = chart(system)
            reader = vm.Reader(entry["coords"], [p["symbol"] for p in entry["parameters"]], (), held=ks.HELD[(ks.METRIC, system)])
            X = [reader.symbol[c] for c in entry["coords"]]
            at = {x: sp.Rational(k + 5, 11) for k, x in enumerate(X)}
            P = reader.parameters
            w = sp.Rational(7, 9)
            if system == "deformed":
                values = {P["ell"]: sp.Rational(6, 5), P["h"]: sp.Rational(4, 3), P["kappa"]: reader.held[P["kappa"]].subs(X[4], at[X[4]])}
            else:
                values = {P["L"]: sp.Rational(6, 5), P["r_s"]: sp.Rational(3, 4), P["w"]: w}
                at[X[4]] = sp.Rational(3, 4) * sp.exp(w) if system == "klebanov_tseytlin" else sp.Rational(3, 5) * w ** sp.Rational(5, 3)
            g = np.zeros((10, 10))
            for c in entry["metric_components"]:
                i, j = (entry["coords"].index(n) for n in c["indices"])
                value = sp.sympify(reader(c["value"])).subs({k: v for k, v in values.items() if k.is_Function}).subs(at).subs(values)
                g[i, j] = float(sp.N(value.subs(reader.c, 1)))
            G = [np.array([float(v) for v in form]) for form in ks.frame([at[x] for x in X])]
            unit = np.eye(10)[4]
            if system == "deformed":
                ell, h, k = 1.2, 4 / 3, float(sp.N(values[P["kappa"]]))
                tau = float(at[X[4]])
                six = ell ** 2 * k / 2 * ((np.outer(unit, unit) + np.outer(G[4], G[4])) / (3 * k ** 3)
                                          + math.cosh(tau / 2) ** 2 * (np.outer(G[2], G[2]) + np.outer(G[3], G[3]))
                                          + math.sinh(tau / 2) ** 2 * (np.outer(G[0], G[0]) + np.outer(G[1], G[1])))
                whole = np.diag([-1, 1, 1, 1] + [0] * 6) / math.sqrt(h) + math.sqrt(h) * six
            else:
                L, rs, v = 1.2, 0.75, 7 / 9
                r = rs * math.exp(v)
                h = L ** 4 * v / r ** 4
                stretch = 1.0 if system == "klebanov_tseytlin" else r * v ** (-2 / 3)
                base = np.outer(G[4], G[4]) / 9 + sum(np.outer(a, a) for a in G[:4]) / 6
                whole = np.diag([-1, 1, 1, 1] + [0] * 6) / math.sqrt(h) + math.sqrt(h) * (
                    stretch ** 2 * np.outer(unit, unit) + r ** 2 * base)
            self.assertLess(abs(g - whole).max(), 1e-12, system)

    def test_each_chart_passes_its_own_checks(self):
        import chart_printer as cp
        import klebanov_strassler as ks

        for system in ks.CHARTS:
            spec = ks.chart_spec(system)
            made = cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"], spec["printer"],
                            spec.get("pretty"), None, None, spec["reduce"], None, ks.HELD[(ks.METRIC, system)])
            spec["check"](made)

    def test_the_fluxes_are_needed(self):
        """The Ricci tensor of the singular throat, from its published eigenvalues, against the stress of the fluxes: the Einstein
        equations hold with the three fluxes together and fail without any one of them."""
        import numpy as np
        import klebanov_strassler as ks

        L, r, w = 1.3, 2.0, 0.6
        G = [np.array([float(v) for v in form]) for form in ks.frame([0] * 5 + [0.7, 0.2, 1.1, 0.4, 0.5])]
        base = np.outer(G[4], G[4]) / 9 + sum(np.outer(v, v) for v in G[:4]) / 6
        h = L ** 4 * w / r ** 4
        unit = np.eye(10)[4]
        brane = np.diag([-1, 1, 1, 1] + [0] * 6) / math.sqrt(h)
        radial, compact = math.sqrt(h) * np.outer(unit, unit), math.sqrt(h) * r ** 2 * base
        scale = 4 * L ** 2 * w ** 2.5
        ricci = ((16 * w ** 2 - 4 * w + 1) * (compact - brane) - (16 * w ** 2 - 12 * w + 1) * radial) / scale
        g = brane + radial + compact
        F3, H3, F5 = ks.singular_fluxes(G, r, L, w)
        residual, H2, F2, FH = ks.einstein_residual(g, ricci, (F3, H3, F5))
        self.assertLess(residual, 1e-12)
        self.assertAlmostEqual(H2, F2, places=9)
        self.assertAlmostEqual(FH, 0, places=9)
        for fluxes in ((0 * F3, H3, F5), (F3, 0 * H3, F5), (F3, H3, 0 * F5)):
            self.assertGreater(ks.einstein_residual(g, ricci, fluxes)[0], 1e-2)

    def test_the_scalars_of_the_singular_throat(self):
        import sympy as sp
        import klebanov_strassler as ks
        import verify_metrics as vm

        for system in ks.CHARTS[1:]:
            entry = chart(system)
            reader = vm.Reader(entry["coords"], [p["symbol"] for p in entry["parameters"]], (), held=ks.HELD[(ks.METRIC, system)])
            w, L = reader.parameters["w"], reader.parameters["L"]
            R = reader(vm.scalar_parts(entry["ricci_scalar"])[0])
            K = reader(vm.scalar_parts(entry["kretschmann"])[0])
            self.assertEqual(vm.norm(R - 2 / (L ** 2 * w ** sp.Rational(3, 2))), 0)
            # Far up the throat K is 176 over the fourth power of the radius L w^{1/4} of anti-de Sitter space.
            self.assertEqual(sp.limit((K * L ** 4 * w).subs(w, sp.Symbol("v", positive=True)), sp.Symbol("v", positive=True), sp.oo), 176)


@unittest.skipUnless(HAS_SYMPY and HAS_SCIPY, "needs sympy and scipy")
class Drawings(unittest.TestCase):
    def test_the_tables_of_the_drawings(self):
        import numpy as np
        import klebanov_strassler_drawings as d

        for tau in (0.0, 0.05, 0.7, 3.0):
            self.assertAlmostEqual(float(d.integral_of(tau)), integral(tau), places=8)
            self.assertAlmostEqual(float(d.kappa_of(tau)), kappa(tau), places=7)
        self.assertAlmostEqual(d.crossing(), 3.00272, places=5)
        self.assertTrue(np.all(np.diff(d.zeta_of(np.linspace(0, 60, 500))) > 0))
        self.assertAlmostEqual(float(d.singular_zeta(60.0)), math.sqrt(math.pi) / 2, places=12)

    def test_the_embeddings_are_the_circles_they_name(self):
        import klebanov_strassler_drawings as d

        drawn = json.loads((DATA / "embedding" / "klebanov_strassler.json").read_text(encoding="utf-8"))
        views = {v["id"]: v for v in drawn["views"]}
        self.assertEqual(set(views), {"three_sphere", "two_sphere", "singular"})
        for view, radius in (("three_sphere", d.ring_radius), ("two_sphere", d.cap_radius),
                             ("singular", lambda r: 2 / 3 * math.log(r) ** 0.25)):
            for piece in views[view]["surfaces"][0]["pieces"]:
                for x, rho, _ in piece["points"]:
                    self.assertAlmostEqual(rho, float(radius(x)), places=5)
        self.assertEqual(views["two_sphere"]["surfaces"][0]["pieces"][0]["points"][0][1], 0)


if __name__ == "__main__":
    unittest.main()
