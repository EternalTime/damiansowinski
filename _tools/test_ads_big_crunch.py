"""The big crunch in anti-de Sitter space: .venv.noindex/bin/python -m unittest discover -s _tools

Held on the published files: the seven charts to one solution, through the scalars they print and the h each
names; the published Ricci tensors to Einstein's equations with the potential the convention states; the
numbers of the History, where the crunch lies and how the scale factor and the field behave; the related
entries to their answers; and the drawings to the moments and the values their captions quote.
"""
import json
import math
import sys
import unittest
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
ME = "ads_big_crunch"
sys.path.insert(0, str(ROOT / "_tools" / "derivations"))
import verify_metrics as vm  # noqa: E402

SYSTEMS = ("global", "outside", "open", "open_conformal", "null", "half_space", "instanton")
Z0 = (sp.Rational(3, 10), sp.Integer(1), sp.Rational(9, 4))


def load(folder, name=ME):
    return json.loads((DATA / folder / f"{name}.json").read_text(encoding="utf-8"))


METRIC = load("metrics")


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def reader(system):
    return vm.Reader(chart(system)["coords"], [p["symbol"] for p in chart(system)["parameters"]], ())


def value(system, text, at):
    """A published expression of a chart at values of its coordinates and parameters, by plain name, to 40 digits."""
    rd = reader(system)
    names = {rd._plain(n): s for n, s in rd.symbol.items()}
    names.update({n: s for n, s in rd.parameters.items() if s.is_Symbol})
    here = {names[k]: v for k, v in at.items()}
    return sp.N(rd(text).subs(here).subs(rd.c, 1), 40)


def scalar(system, field, at):
    return value(system, chart(system)[field].split("=", 1)[1], at)


# One event of each chart on the surface of one h, with L = 1: outside the light cone where X_0 = (1 + e^-2z)/(1 -
# e^-2z) = coth z, inside it where X_0 = cos eta.
def events(z0, inside):
    a, b = sp.cosh(z0), sp.Integer(1)
    ell = sp.sinh(z0)
    if inside:
        eta = sp.Rational(6, 5)
        X0 = sp.cos(eta)
        psi = sp.Rational(2, 5)
        w = -sp.log(sp.tan(eta / 2))
        V = sp.Integer(2)
        # On x = y = 0 the half space has zeta^2 - t^2 + ell^2 = 2 ell zeta X_0.
        zeta = sp.Rational(3, 5) * ell
        yield "global", {"t": sp.acos(X0 * sp.cos(psi)), "psi": psi, "z_0": z0, "L": 1}
        yield "open", {"eta": eta, "z_0": z0, "L": 1}
        yield "open_conformal", {"w": w, "z_0": z0, "L": 1}
        yield "null", {"U": sp.tan(eta / 2) ** 2 / V, "V": V, "g_0": sp.exp(-z0), "L": 1}
        yield "half_space", {"t": sp.sqrt(zeta ** 2 + ell ** 2 - 2 * ell * zeta * X0), "x": 0, "y": 0, "zeta": zeta,
                             "a": a, "b": b, "L": 1}
        return
    z = sp.Rational(3, 4)
    X0 = sp.coth(z)
    t = sp.Rational(1, 3)
    zeta = ell * (X0 + sp.sqrt(X0 ** 2 - 1))
    yield "global", {"t": t, "psi": sp.acos(sp.cos(t) / X0), "z_0": z0, "L": 1}
    yield "outside", {"z": z, "z_0": z0, "L": 1}
    yield "null", {"U": -sp.exp(-2 * z) / 3, "V": 3, "g_0": sp.exp(-z0), "L": 1}
    yield "half_space", {"t": 0, "x": 0, "y": 0, "zeta": zeta, "a": a, "b": b, "L": 1}
    yield "instanton", {"z": z, "z_0": z0, "L": 1}


class Charts(unittest.TestCase):
    def test_the_seven_charts_in_order(self):
        self.assertEqual(tuple(c["id"] for c in METRIC["coordinates"]), SYSTEMS)

    def test_every_chart_is_conformally_flat(self):
        for system in SYSTEMS:
            for variant in chart(system)["weyl_tensor"]["variants"].values():
                self.assertEqual(variant["nonzero"], [], system)

    def test_the_charts_print_one_pair_of_scalars(self):
        for z0 in Z0:
            for inside in (True, False):
                for field in ("ricci_scalar", "kretschmann"):
                    values = {s: scalar(s, field, at) for s, at in events(z0, inside)}
                    first = next(iter(values.values()))
                    for system, v in values.items():
                        self.assertLess(abs(v - first) / abs(first), 1e-25, f"{system} {field} z_0 = {z0}")

    def test_the_conformal_factors_are_the_historys(self):
        for z0 in Z0:
            z = sp.Rational(4, 5)
            want = 1 / sp.sinh(z) ** 2 - 1 / sp.sinh(z + z0) ** 2
            g = {tuple(e["indices"]): e["value"] for e in chart("outside")["metric_components"]}
            self.assertLess(abs(value("outside", g[("z", "z")], {"z": z, "z_0": z0, "L": 1}) - sp.N(want, 40)), 1e-30)
            w = sp.Rational(1, 5)
            want = 1 / sp.cosh(w) ** 2 - 1 / sp.cosh(w + z0) ** 2
            g = {tuple(e["indices"]): e["value"] for e in chart("open_conformal")["metric_components"]}
            self.assertLess(abs(value("open_conformal", g[("\\chi", "\\chi")], {"w": w, "z_0": z0, "L": 1}) - sp.N(want, 40)), 1e-30)

    def test_a_large_constant_leaves_anti_de_sitter_space(self):
        for system, at in (("open", {"eta": 1, "z_0": 40, "L": 1}), ("outside", {"z": 1, "z_0": 40, "L": 1})):
            self.assertLess(abs(scalar(system, "ricci_scalar", at) + 12), 1e-12)
            self.assertLess(abs(scalar(system, "kretschmann", at) - 24), 1e-12)

    def test_every_citation_of_a_convention_is_the_pages(self):
        for c in METRIC["coordinates"]:
            for key in ("kumar2016probing", "kumar2016quasinormal", "deharo2007"):
                if f"[{key}]" in c["convention"]:
                    self.assertIn(key, METRIC["references"])
            self.assertIn("[", c["convention"], c["id"])


class FieldEquations(unittest.TestCase):
    """R_ab = kappa^2 d_a Phi d_b Phi + kappa^2 V g_ab with kappa^2 V = -3 cosh(sqrt(2/3) kappa Phi)/L^2, the published
    Ricci tensors at points of the global chart, the open universe, and the half space."""

    def check(self, system, at):
        rd = reader(system)
        names = {rd._plain(n): s for n, s in rd.symbol.items()}
        names.update({n: s for n, s in rd.parameters.items() if s.is_Symbol})
        here = {names[k]: v for k, v in at.items()}
        h = rd.parameters["h"]
        x = [rd.symbol[n] for n in chart(system)["coords"]]
        time = {"t"} & set(chart(system)["coords"])
        field = sp.sqrt(6) * sp.atanh(h)
        # The published components stand in x^0 = ct, so a derivative along t is one along ct.
        d = [sp.N(sp.diff(field, v).subs(here).subs(rd.c, 1), 40) for v in x]
        hn = sp.N(h.subs(here).subs(rd.c, 1), 40)
        potential = -3 * sp.cosh(sp.sqrt(sp.Rational(2, 3)) * sp.sqrt(6) * sp.atanh(hn)) / at["L"] ** 2
        g = {tuple(e["indices"]): e["value"] for e in chart(system)["metric_components"]}
        ricci = {tuple(e["indices"]): e["value"] for e in chart(system)["ricci_tensor"]["variants"]["ll"]["nonzero"]}
        coords = chart(system)["coords"]
        self.assertTrue(time or system == "open")
        for i, a in enumerate(coords):
            for k, b in enumerate(coords):
                R = value(system, ricci[(a, b)], at) if (a, b) in ricci else 0
                metric = value(system, g[(a, b)], at) if (a, b) in g else 0
                self.assertLess(abs(sp.N(R - d[i] * d[k] - potential * metric, 40)), 1e-25, f"{system} {a}{b}")

    def test_einsteins_equations_hold_with_the_potential_of_the_convention(self):
        self.assertIn("-\\frac{3}{\\kappa^2L^2}\\cosh\\left(\\sqrt{2/3}\\,\\kappa\\Phi\\right)", METRIC["convention"])
        for z0 in Z0:
            angles = {"theta": sp.Rational(7, 10), "phi": sp.Rational(2, 5)}
            self.check("global", {"t": sp.Rational(11, 10), "psi": sp.Rational(2, 5), **angles, "z_0": z0, "L": 1})
            self.check("open", {"eta": sp.Rational(3, 2), "chi": sp.Rational(3, 5), **angles, "z_0": z0, "L": 1})
            self.check("half_space", {"t": sp.Rational(1, 2), "x": sp.Rational(2, 5), "y": sp.Rational(-7, 10),
                                      "zeta": sp.Rational(3, 10), "a": sp.cosh(z0), "b": 1, "L": 1})


class History(unittest.TestCase):
    def test_the_crunch_is_where_the_history_says(self):
        """The squared scale factor vanishes at w = -z_0/2, the boundary at ct = pi L/2, and the centre later."""
        g = {tuple(e["indices"]): e["value"] for e in chart("open_conformal")["metric_components"]}
        for z0 in Z0:
            near = sp.Rational(1, 10 ** 12)
            at = {"w": -z0 / 2 + near, "z_0": z0, "L": 1}
            self.assertLess(abs(value("open_conformal", g[("\\chi", "\\chi")], at)), 1e-10)
            self.assertGreater(scalar("open_conformal", "kretschmann", at), 1e30)
            centre = sp.acos(-sp.tanh(z0 / 2))
            self.assertGreater(float(centre), math.pi / 2)
            for psi in (sp.Integer(0), sp.Rational(3, 5), sp.pi / 2 - sp.Rational(1, 10 ** 9)):
                T = sp.acos(-sp.tanh(z0 / 2) * sp.cos(psi))
                rd = reader("global")
                h = rd.parameters["h"].subs({rd.symbol["t"]: T, rd.symbol["\\psi"]: psi, rd.parameters["z_0"]: z0,
                                             rd.parameters["L"]: 1, rd.c: 1})
                self.assertLess(abs(sp.N(h, 40) - 1), 1e-9, f"{z0} {psi}")
            self.assertLess(abs(sp.N(T - sp.pi / 2, 20)), 1e-8)
        self.assertIn("The crunch reaches the boundary at the global time $\\pi L/2c$, before it reaches the centre",
                      METRIC["history"])

    def test_the_scale_factor_vanishes_as_the_cube_root_of_the_time_left(self):
        import mpmath
        mpmath.mp.dps = 30
        for z0 in (0.3, 1.0, 2.25):
            def a(w):
                return mpmath.sqrt(1 / mpmath.cosh(w) ** 2 - 1 / mpmath.cosh(w + z0) ** 2)
            end = -mpmath.mpf(z0) / 2
            gaps = [mpmath.mpf(10) ** -k for k in (6, 8)]
            s = [mpmath.quad(lambda y: 2 * y * a(end + y * y), [0, mpmath.sqrt(g)]) for g in gaps]
            exponent = mpmath.log(a(end + gaps[0]) / a(end + gaps[1])) / mpmath.log(s[0] / s[1])
            self.assertAlmostEqual(float(exponent), 1 / 3, places=5)

    def test_the_field_falls_off_with_a_constant_below_minus_one_over_root_six(self):
        """kappa Phi = alpha/rho + beta/rho^2 with beta = f alpha^2: f = -cosh(z_0)/sqrt 6 < -1/sqrt 6, the instability
        of the History. In the areal radius of the de Sitter slices, rho = a(z), near z = 0."""
        import mpmath
        mpmath.mp.dps = 40
        for z0 in (mpmath.mpf("0.3"), mpmath.mpf(1), mpmath.mpf("2.25")):
            def phi(z):
                return mpmath.sqrt(6) * mpmath.atanh(mpmath.sinh(z) / mpmath.sinh(z + z0))

            def rho(z):
                return mpmath.sqrt(1 / mpmath.sinh(z) ** 2 - 1 / mpmath.sinh(z + z0) ** 2)
            z = mpmath.mpf(10) ** -9
            alpha = mpmath.sqrt(6) / mpmath.sinh(z0)
            beta = (phi(z) * rho(z) - alpha) * rho(z)
            self.assertLess(abs(beta / alpha ** 2 + mpmath.cosh(z0) / mpmath.sqrt(6)), 1e-7)
            self.assertLess(beta / alpha ** 2, -1 / mpmath.sqrt(6))

    def test_the_history_is_six_paragraphs_every_sentence_group_cited(self):
        self.assertEqual(METRIC["history"].count("¶"), 5)
        for paragraph in METRIC["history"].split("¶"):
            self.assertIn("[", paragraph)

    def test_every_related_entry_is_answered(self):
        answer = {"special_case": "generalisation", "piece": "composite", "family": "family"}
        for entry in METRIC["related"]:
            other = load("metrics", entry["id"])
            back = [r for r in other["related"] if r["id"] == ME]
            self.assertEqual([r["kind"] for r in back], [answer[entry["kind"]]], entry["id"])


class Drawings(unittest.TestCase):
    def test_every_lorentzian_chart_draws_its_plane(self):
        drawn = {(system, v["id"]) for system, views in load("diagrams")["systems"].items() for v in views}
        self.assertEqual(drawn, {("global", "through"), ("outside", "radial"), ("open", "radial"), ("open_conformal", "radial"),
                                 ("null", "plane"), ("half_space", "radial")})

    def test_every_kind_of_drawing_is_published(self):
        self.assertEqual([v["id"] for v in load("embedding")["views"]], ["rest", "universe"])
        self.assertEqual([v["id"] for v in load("conformal")["views"]], ["whole", "outside", "open", "open_conformal"])
        self.assertEqual([v["id"] for v in load("curvature")["views"]], ["open", "outside"])

    def test_the_captions_quote_the_curvature(self):
        at = {"eta": sp.Rational(1, 10 ** 9), "z_0": 1, "L": 1}
        self.assertEqual(f"{float(scalar('open', 'kretschmann', at)):.1f}", "41.4")
        self.assertEqual(f"{float(scalar('open', 'ricci_scalar', at)):.1f}", "-15.8")
        near = {"z": sp.Rational(1, 10 ** 9), "z_0": 1, "L": 1}
        self.assertLess(abs(scalar("outside", "kretschmann", near) - 24), 1e-6)
        self.assertLess(abs(scalar("outside", "ricci_scalar", near) + 12), 1e-6)
        self.assertEqual(f"{math.acos(-math.tanh(0.5)):.2f}", "2.05")
        self.assertEqual(f"{math.sinh(1):.2f}", "1.18")

    def test_the_movie_runs_through_evenly_spaced_moments_before_the_crunch(self):
        movie = next(v for v in load("embedding")["views"] if v["id"] == "universe")["movie"]
        values = [f["value"] for f in movie["frames"]]
        self.assertEqual(len(values), 37)
        self.assertTrue(all(abs(b - a - 0.05) < 1e-9 for a, b in zip(values, values[1:])))
        self.assertLess(values[-1], math.acos(-math.tanh(0.5)))


if __name__ == "__main__":
    unittest.main()
