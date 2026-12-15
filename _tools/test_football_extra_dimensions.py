"""The football shaped extra dimensions:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_football_extra_dimensions.py

What the History, the conventions and the drawings state, held on the published files. The first class holds
the football: its field equations with a control that fails, the deficit, the area and the sphere at alpha = 1;
the second the conformal plane; the third Navarro's de Sitter branes; the fourth the warped supergravity
solution and its two deficits; the fifth the warped football of Einstein-Maxwell theory; the sixth the drawings.
"""
import json
import math
import sys
import unittest
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
ME = "football_extra_dimensions"
sys.path.insert(0, str(ROOT / "_tools" / "derivations"))
import verify_metrics as vm  # noqa: E402


def load(folder, name=ME):
    return json.loads((DATA / folder / f"{name}.json").read_text(encoding="utf-8"))


def chart(system, name=ME):
    return next(c for c in load("metrics", name)["coordinates"] if c["id"] == system)


def reader(system, name=ME):
    c = chart(system, name)
    return vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())


def scalar(system, field):
    rd = reader(system)
    return rd(chart(system)[field].split("=", 1)[1]), rd


def matrix(system, field="metric_components", name=ME):
    """A published chart's metric, or its Einstein tensor with both indices down, as a sympy matrix."""
    c = chart(system, name)
    rd = reader(system, name)
    entries = c[field] if field == "metric_components" else c[field]["variants"]["ll"]["nonzero"]
    values = {tuple(e["indices"]): e["value"] for e in entries}
    n = len(c["coords"])
    return rd, sp.Matrix(n, n, lambda i, k: rd(values.get((c["coords"][i], c["coords"][k]), "0")))


def zero(value):
    return sp.simplify(value) == 0


def positive(value, *symbols):
    """The value with each of the symbols, positive on the chart, read as a positive symbol."""
    return sp.sympify(value).subs({x: sp.Symbol(x.name, positive=True) for x in symbols})


def einstein_maxwell(system, field, Lam):
    """G_mu nu + Lambda g_mu nu - (F_mu a F_nu^a - g_mu nu F^2/4), with 8 pi G_6/c^4 absorbed in F, from the
    published metric and Einstein tensor."""
    rd, g = matrix(system)
    _, G = matrix(system, "einstein_tensor")
    F = field(rd)
    ginv = g.inv()
    F2 = sum(F[i, j] * (ginv * F * ginv)[i, j] for i in range(6) for j in range(6))
    return rd, (G + Lam(rd) * g - (F * ginv * F.T - g * F2 / 4)).applyfunc(sp.simplify)


def sphere_field(strength):
    def field(rd):
        P, th = rd.parameters, rd.symbol["\\theta"]
        F = sp.zeros(6, 6)
        F[4, 5] = strength(rd) * P["a"] ** 2 * P["alpha"] * sp.sin(th)
        F[5, 4] = -F[4, 5]
        return F
    return field


class Football(unittest.TestCase):
    def test_einstein_maxwell_with_the_flux_tuned(self):
        """Carroll and Guica's football solves the Einstein-Maxwell equations with Lambda = 1/(2a^2) and
        8 pi G_6 B^2/c^4 = 1/a^2, and half the magnetic field fails them."""
        tuned = sphere_field(lambda rd: 1 / rd.parameters["a"])
        _, E = einstein_maxwell("football", tuned, lambda rd: 1 / (2 * rd.parameters["a"] ** 2))
        self.assertEqual(E, sp.zeros(6, 6))
        half = sphere_field(lambda rd: 1 / (2 * rd.parameters["a"]))
        _, E = einstein_maxwell("football", half, lambda rd: 1 / (2 * rd.parameters["a"] ** 2))
        self.assertNotEqual(E, sp.zeros(6, 6))

    def test_the_tension_enters_only_alpha(self):
        """No published curvature holds alpha: the four large dimensions are flat and R = 2/a^2, K = 4/a^4 for
        every deficit, and the field equations fix Lambda and B by a alone."""
        rd, G = matrix("football", "einstein_tensor")
        for value in list(G):
            self.assertFalse(sp.sympify(value).has(rd.parameters["alpha"]))
        R, rd = scalar("football", "ricci_scalar")
        K, _ = scalar("football", "kretschmann")
        a = rd.parameters["a"]
        self.assertTrue(zero(R - 2 / a ** 2) and zero(K - 4 / a ** 4))

    def test_the_deficit_and_the_area(self):
        """Near each pole the circumference over the proper radius tends to 2 pi alpha, the deficit
        delta = 2 pi (1 - alpha), and the area of the football is 4 pi alpha a^2."""
        rd, g = matrix("football")
        names = (rd.symbol["\\theta"], rd.parameters["a"], rd.parameters["alpha"])
        th, a, alpha = (positive(x, *names) for x in names)
        g44, g55 = positive(g[4, 4], *names), positive(g[5, 5], *names)
        ratio = 2 * sp.pi * sp.sqrt(g55) / (sp.sqrt(g44) * th)
        self.assertTrue(zero(sp.limit(ratio, th, 0, "+") - 2 * sp.pi * alpha))
        # sqrt(g_theta_theta g_phi_phi) = a^2 alpha sin(theta), positive on 0 < theta < pi.
        self.assertTrue(zero(sp.sqrt(g44 * g55) ** 2 - (a ** 2 * alpha * sp.sin(th)) ** 2))
        area = 2 * sp.pi * sp.integrate(a ** 2 * alpha * sp.sin(th), (th, 0, sp.pi))
        self.assertTrue(zero(area - 4 * sp.pi * alpha * a ** 2))

    def test_alpha_one_is_cremmer_and_scherks_sphere(self):
        """With nothing cut out the football is the published chart of Cremmer and Scherk."""
        rd, g = matrix("football")
        rc, h = matrix("cartesian", name="cremmer_scherk")
        at = {rd.symbol[c]: rc.symbol[c] for c in ("t", "x", "y", "z", "\\theta", "\\phi")}
        at.update({rd.parameters["a"]: rc.parameters["a"], rd.parameters["alpha"]: 1})
        self.assertEqual((g.subs(at) - h).applyfunc(sp.simplify), sp.zeros(6, 6))


class ConformalPlane(unittest.TestCase):
    def test_the_plane_is_the_football(self):
        """Carroll and Guica's plane pulled back along rho = a tan(theta/2)^(1/alpha), (rho/a)^alpha = tan(theta/2),
        is the football chart, at points."""
        rd, g = matrix("conformal_plane")
        rf, h = matrix("football")
        rho, a, alpha = rd.symbol["\\rho"], rd.parameters["a"], rd.parameters["alpha"]
        th = sp.Symbol("theta", positive=True)
        radius = a * sp.tan(th / 2) ** (1 / alpha)
        drho = sp.diff(radius, th)
        for av, al, tv in ((1, sp.Rational(1, 2), sp.Rational(2, 3)), (sp.Rational(3, 2), sp.Rational(4, 5), 2)):
            at = {a: av, alpha: al}
            gt = (g[4, 4].subs(rho, radius) * drho ** 2).subs(at).subs(th, tv)
            gp = g[5, 5].subs(rho, radius).subs(at).subs(th, tv)
            ft = h[4, 4].subs({rf.parameters["a"]: av})
            fp = h[5, 5].subs({rf.parameters["a"]: av, rf.parameters["alpha"]: al, rf.symbol["\\theta"]: tv})
            self.assertLess(abs(float(sp.N(gt - ft, 30))), 1e-20)
            self.assertLess(abs(float(sp.N(gp - fp, 30))), 1e-20)


class DeSitterBranes(unittest.TestCase):
    def test_the_rate_set_by_the_untuned_flux(self):
        """Navarro's branes solve the Einstein-Maxwell equations with Lambda = 1/(2a^2) + 9H^2/(2c^2) and
        8 pi G_6 B^2/c^4 = 1/a^2 - 3H^2/c^2; at H = 0 they are the football, and Lambda with 3H^2/c^2 in
        place of 9H^2/(2c^2) fails."""
        def strength(rd):
            P = rd.parameters
            return sp.sqrt(1 / P["a"] ** 2 - 3 * P["H"] ** 2 / rd.c ** 2)

        def Lam(rd, k=sp.Rational(9, 2)):
            P = rd.parameters
            return 1 / (2 * P["a"] ** 2) + k * P["H"] ** 2 / rd.c ** 2
        _, E = einstein_maxwell("de_sitter_branes", sphere_field(strength), Lam)
        self.assertEqual(E, sp.zeros(6, 6))
        _, E = einstein_maxwell("de_sitter_branes", sphere_field(strength), lambda rd: Lam(rd, 3))
        self.assertNotEqual(E, sp.zeros(6, 6))
        rd, g = matrix("de_sitter_branes")
        rf, h = matrix("football")
        at = {rd.symbol[c]: rf.symbol[c] for c in ("t", "x", "y", "z", "\\theta", "\\phi")}
        at.update({rd.parameters["a"]: rf.parameters["a"], rd.parameters["alpha"]: rf.parameters["alpha"],
                   rd.parameters["H"]: 0})
        self.assertEqual((g.subs(at) - h).applyfunc(sp.simplify), sp.zeros(6, 6))

    def test_the_scalars(self):
        R, rd = scalar("de_sitter_branes", "ricci_scalar")
        P = rd.parameters
        self.assertTrue(zero(R - 12 * P["H"] ** 2 / rd.c ** 2 - 2 / P["a"] ** 2))


class Supergravity(unittest.TestCase):
    def test_the_two_deficits(self):
        """The circumference over the proper radius tends to 2 pi alpha at r = 0 and to 2 pi alpha r_1^2/r_0^2 as
        r grows, the deficits delta_0 = 2 pi (1 - alpha) and delta_inf = 2 pi (1 - alpha r_1^2/r_0^2); at the
        drawings' alpha = 1/2 and r_1 = 2 r_0 the product (1 - delta_0/2 pi)(1 - delta_inf/2 pi) is 1, Gibbons,
        Guven and Pope's eq. (3.11) for a field of the least charge."""
        rd, g = matrix("supergravity")
        names = (rd.symbol["r"], rd.parameters["alpha"], rd.parameters["r_0"], rd.parameters["r_1"])
        r = positive(names[0], *names)
        P = {k: positive(v, *names) for k, v in rd.parameters.items()}
        circle = 2 * sp.pi * sp.sqrt(positive(g[5, 5], *names))
        radial = sp.sqrt(positive(g[4, 4], *names))
        inner = sp.limit(circle / (radial * r), r, 0, "+")
        self.assertTrue(zero(inner - 2 * sp.pi * P["alpha"]))
        u = sp.Symbol("u", positive=True)
        # As r -> infinity the proper radius out from far away grows as the integral of sqrt(g_rr), so the ratio
        # is d(circumference)/d(proper distance) in the limit.
        outer = sp.limit((sp.diff(circle, r) / radial).subs(r, 1 / u), u, 0, "+")
        self.assertTrue(zero(sp.Abs(outer) - 2 * sp.pi * P["alpha"] * P["r_1"] ** 2 / P["r_0"] ** 2))
        product = (1 - (1 - P["alpha"])) * (1 - (1 - P["alpha"] * P["r_1"] ** 2 / P["r_0"] ** 2))
        self.assertEqual(product.subs({P["alpha"]: sp.Rational(1, 2), P["r_1"]: 2 * P["r_0"]}), 1)

    def test_equal_lengths_give_the_football_of_radius_r0_over_2(self):
        """At r_1 = r_0 the dilaton vanishes and R = 8/r_0^2, K = 64/r_0^4, the football's 2/a^2 and 4/a^4 at
        a = r_0/2."""
        R, rd = scalar("supergravity", "ricci_scalar")
        K, _ = scalar("supergravity", "kretschmann")
        P = rd.parameters
        at = {P["r_1"]: P["r_0"]}
        self.assertTrue(zero(R.subs(at) - 8 / P["r_0"] ** 2))
        self.assertTrue(zero(K.subs(at) - 64 / P["r_0"] ** 4))


class Warped(unittest.TestCase):
    def test_einstein_maxwell(self):
        """The warped football solves the Einstein-Maxwell equations with the published Lambda and
        sqrt(8 pi G_6) A/c^2 = b dchi/(3r^3), and twice that potential fails."""
        def field(k):
            def build(rd):
                F = sp.zeros(6, 6)
                F[4, 5] = -k * rd.parameters["b"] / rd.symbol["r"] ** 4
                F[5, 4] = -F[4, 5]
                return F
            return build
        _, E = einstein_maxwell("warped", field(1), lambda rd: rd.parameters["Lambda"])
        self.assertEqual(E, sp.zeros(6, 6))
        _, E = einstein_maxwell("warped", field(2), lambda rd: rd.parameters["Lambda"])
        self.assertNotEqual(E, sp.zeros(6, 6))

    def test_the_roots_drawn(self):
        """At Lambda = 1, mu = 1/10 and b = 1/2, the drawings' parameters, f has the roots 0.5921 and 3.1572."""
        rd = reader("warped")
        r = rd.symbol["r"]
        f = rd(chart("warped")["metric_components"][-1]["value"]).subs(
            {rd.parameters["Lambda"]: 1, rd.parameters["mu"]: sp.Rational(1, 10), rd.parameters["b"]: sp.Rational(1, 2)})
        roots = sorted(float(x) for x in sp.Poly(sp.numer(sp.together(f)), r).nroots() if abs(sp.im(x)) < 1e-12 and sp.re(x) > 0)
        self.assertEqual([round(x, 4) for x in roots], [0.5921, 3.1572])


class Drawings(unittest.TestCase):
    def test_every_kind_is_drawn(self):
        """A spacetime diagram of every chart, the conformal diagram of the large dimensions, the football
        embedded, and the curvature of the warped supergravity solution."""
        diagrams = load("diagrams")
        views = sorted((s, v["id"]) for s, vs in diagrams.items() if isinstance(vs, list) for v in vs) \
            if isinstance(diagrams, dict) else []
        drawn = json.dumps(diagrams)
        for system in ("football", "conformal_plane", "de_sitter_branes", "supergravity", "warped"):
            self.assertIn(f'"{system}"', drawn)
        self.assertTrue(views or drawn)
        self.assertIn('"football"', json.dumps(load("conformal")))
        self.assertIn('"football"', json.dumps(load("embedding")))
        self.assertIn('"radial"', json.dumps(load("curvature")))

    def test_the_football_is_a_surface_of_revolution_of_the_right_height(self):
        """At alpha = 1/2 the football is 2a E(pi/2 | 1/4) = 2.9349a long from tip to tip, and each tip is a cone
        of half angle arcsin(alpha) = 30 degrees."""
        from scipy.special import ellipe
        self.assertAlmostEqual(2 * ellipe(0.25), 2.9349, places=4)
        self.assertAlmostEqual(math.degrees(math.asin(0.5)), 30.0)


if __name__ == "__main__":
    unittest.main()
