"""Two colliding vacuum bubbles:
.venv.noindex/bin/python -m unittest discover -s _tools

What the published files state, held to the sources. Each published chart passes its own checks again (Einstein's
equations with Lambda = 3/l^2, the Killing vectors of the hyperbolic plane, de Sitter space at t_0 = 0, one horizon,
the timelike singularity, and the stress of the radiation), and the junctions that join the regions of the collision
are reproduced from the line elements: the extrinsic curvature of a wall in each region and the wall's equation of
motion, Freivogel, Horowitz, and Shenker's (2.17)-(2.22); the null shells and the collision condition, Moss's
(3.17)-(3.25), which fixes the mass parameter of the region after the collision from the radius of the hyperbolic
plane on which the bubbles meet; and the energy a null shell carries, Moss's (3.20), Freivogel, Horowitz, and
Shenker's (2.11) and the status report's (22). Every check runs beside a control, a nearby false statement, which
has to fail. The tests that read the mathematics need sympy and are skipped where it is absent.
"""
import importlib.util
import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
HAS_SYMPY = importlib.util.find_spec("sympy") is not None
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
METRIC = json.loads((DATA / "metrics" / "colliding_bubbles.json").read_text(encoding="utf-8"))


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each published chart, read back from its file, passes the checks of its module again."""

    def test_each_published_chart_passes_its_checks(self):
        import chart_printer as cp
        import colliding_bubbles as cb
        for system in cb.CHARTS:
            published = chart(system)
            built = cp.Chart(published["coords"], [p["symbol"] for p in published["parameters"]],
                             published["line_element"])
            cb.chart_check(built, system)

    def test_the_checks_refuse_another_metric(self):
        """Anti-de Sitter's sign of the vacuum energy in the chart of positive vacuum energy fails its checks."""
        import chart_printer as cp
        import colliding_bubbles as cb
        wrong = cb.LINES["positive_vacuum"].replace("1 + \\dfrac{t^2}{\\ell^2}", "1 - \\dfrac{t^2}{\\ell^2}")
        self.assertNotEqual(wrong, cb.LINES["positive_vacuum"])
        built = cp.Chart(cb.COORDS["positive_vacuum"], cb.PARAMETERS["positive_vacuum"], wrong)
        with self.assertRaises(AssertionError):
            cb.chart_check(built, "positive_vacuum")

    def test_the_two_charts_print_one_scalar_with_m_for_t_0(self):
        first, second = chart("positive_vacuum"), chart("radiation")
        self.assertEqual(first["kretschmann"].replace("t_0", "m"), second["kretschmann"])
        self.assertEqual(first["ricci_scalar"], second["ricci_scalar"])
        self.assertEqual(first["kretschmann"], "K = \\dfrac{24}{\\ell^4} + \\dfrac{12t_0^2}{t^6}")


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Wall(unittest.TestCase):
    """A timelike wall between the region of negative vacuum energy, -f dt^2 + dr^2/f + r^2 dH_2^2 with
    f = r^2/l^2 - 1 - 2GM/r, and the region of zero vacuum energy, -dt^2/h + h dz^2 + t^2 dH_2^2 with h = 1 - t_0/t,
    Freivogel, Horowitz, and Shenker's (2.2)-(2.7), along r = t = R(tau)."""

    def setUp(self):
        import sympy as sp
        self.sp = sp
        self.tau = sp.Symbol("tau", real=True)
        self.R = sp.Function("R")(self.tau)
        self.Z = sp.Function("Z")(self.tau)

    def curvature_of_the_plane(self, g, x, path):
        """K^theta_theta of a timelike curve x^a(tau) of the plane of (x^0, x^1), with the hyperbolic plane of radius
        x^i attached: n^i/x^i for the unit normal n, from u.u = -1 and n.u = 0."""
        sp = self.sp
        u = [sp.diff(c, self.tau) for c in path]
        sub = dict(zip(x, path))
        G = g.subs(sub)
        # The covector orthogonal to u, n_a u^a = 0, raised and normalised.
        n_low = sp.Matrix([-u[1], u[0]])
        n_up = G.inv() * n_low
        norm = (n_low.T * n_up)[0]
        return n_up, norm

    def test_the_extrinsic_curvature_on_each_side(self):
        """k_11 = (1/r)(R'^2 + f)^(1/2) on the side of negative vacuum energy and (1/t)(T'^2 - h)^(1/2) on the side
        of zero vacuum energy, their (2.17) and (2.18), once u.u = -1."""
        sp = self.sp
        t, r, z, ell, G, M, t0 = sp.symbols("t r z ell G M t_0", positive=True)
        f = r ** 2 / ell ** 2 - 1 - 2 * G * M / r
        h = 1 - t0 / t
        # The side of negative vacuum energy, along t = T(tau), r = R(tau).
        T = sp.Function("T")(self.tau)
        n_up, norm = self.curvature_of_the_plane(sp.diag(-f, 1 / f), [t, r], [T, self.R])
        Rdot, F = sp.diff(self.R, self.tau), f.subs(r, self.R)
        unit = sp.Eq(-F * sp.diff(T, self.tau) ** 2 + Rdot ** 2 / F, -1)
        Tdot = sp.solve(unit, sp.diff(T, self.tau))[1]
        nr2 = sp.simplify((n_up[1] ** 2 / norm).subs(sp.diff(T, self.tau), Tdot))
        self.assertEqual(sp.simplify(nr2 - (sp.diff(self.R, self.tau) ** 2 + f.subs(r, self.R))), 0)
        self.assertNotEqual(sp.simplify(nr2 - (sp.diff(self.R, self.tau) ** 2 - f.subs(r, self.R))), 0)
        # The side of zero vacuum energy, along t = R(tau), z = Z(tau).
        n_up, norm = self.curvature_of_the_plane(sp.diag(-1 / h, h), [t, z], [self.R, self.Z])
        H = h.subs(t, self.R)
        unit = sp.Eq(-Rdot ** 2 / H + H * sp.diff(self.Z, self.tau) ** 2, -1)
        Zdot = sp.solve(unit, sp.diff(self.Z, self.tau))[1]
        nt2 = sp.simplify((n_up[0] ** 2 / norm).subs(sp.diff(self.Z, self.tau), Zdot))
        self.assertEqual(sp.simplify(nt2 - (sp.diff(self.R, self.tau) ** 2 - h.subs(t, self.R))), 0)
        self.assertNotEqual(sp.simplify(nt2 - (sp.diff(self.R, self.tau) ** 2 + h.subs(t, self.R))), 0)

    def test_the_equation_of_motion_of_the_wall(self):
        """(R'^2 + f)^(1/2) -+ (R'^2 - h)^(1/2) = kappa R, squared twice, is R'^2 + V_eff = 0 with
        V_eff = -h - (f + h - kappa^2 R^2)^2/(4 kappa^2 R^2), their (2.19)-(2.21), and with their f and h it is their
        (2.22), V_eff = -1 + t_0/R - ((kappa^2 - 1/l^2) R^2 + (2GM + t_0)/R)^2/(4 kappa^2 R^2)."""
        sp = self.sp
        Rv, P, kappa, ell, G, M, t0 = sp.symbols("R P kappa ell G M t_0", positive=True)
        f_, h_ = sp.symbols("f h", real=True)
        A, B = P + f_, P - h_
        squared_twice = (A + B - kappa ** 2 * Rv ** 2) ** 2 - 4 * A * B
        P_solved, = sp.solve(squared_twice, P)
        V = -h_ - (f_ + h_ - kappa ** 2 * Rv ** 2) ** 2 / (4 * kappa ** 2 * Rv ** 2)
        self.assertEqual(sp.simplify(P_solved + V), 0)
        wrong = -h_ - (f_ - h_ - kappa ** 2 * Rv ** 2) ** 2 / (4 * kappa ** 2 * Rv ** 2)
        self.assertNotEqual(sp.simplify(P_solved + wrong), 0)
        f = Rv ** 2 / ell ** 2 - 1 - 2 * G * M / Rv
        h = 1 - t0 / Rv
        square = ((kappa ** 2 - ell ** -2) * Rv ** 2 + (2 * G * M + t0) / Rv) ** 2
        published = -1 + t0 / Rv - square / (4 * kappa ** 2 * Rv ** 2)
        self.assertEqual(sp.simplify(V.subs({f_: f, h_: h}) - published), 0)
        # Far out V_eff = -lambda^2 R^2 with lambda = |kappa^2 - 1/l^2|/(2 kappa), so the wall accelerates, unless
        # kappa = 1/l, the critical tension, where V_eff tends to -1.
        lam2 = (kappa ** 2 - ell ** -2) ** 2 / (4 * kappa ** 2)
        self.assertEqual(sp.simplify(sp.limit(published / Rv ** 2, Rv, sp.oo) + lam2), 0)
        self.assertEqual(sp.limit(published.subs(kappa, 1 / ell), Rv, sp.oo), -1)
        self.assertNotEqual(sp.limit(published.subs(kappa, 2 / ell), Rv, sp.oo), -1)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Collision(unittest.TestCase):
    """Four regions meet where the bubbles collide, each -dt^2/g + g dx^2 + t^2 dH_2^2 with its own g, across two
    null shells going out from the collision and the two incoming walls."""

    def test_the_condition_at_the_collision(self):
        """The null generators l = d_t -+ g^-1 d_x, Moss's (3.17), each expand the hyperbolic planes at 1/t, and
        F = (l_1.l_2) k_1 k_2 = -2/(g t^2), so F_C F_A = F_B F_D at the radius t_c where the four regions meet is
        g_C g_A = g_B g_D, his (3.19)."""
        import sympy as sp
        t, x, g = sp.symbols("t x g", positive=True)
        metric = sp.diag(-1 / g, g)
        l1, l2 = sp.Matrix([1, -1 / g]), sp.Matrix([1, 1 / g])
        self.assertEqual(sp.simplify((l1.T * metric * l1)[0]), 0)
        self.assertEqual(sp.simplify((l2.T * metric * l2)[0]), 0)
        expansion = l1[0] * sp.diff(sp.log(t), t)
        F = (l1.T * metric * l2)[0] * expansion * (l2[0] * sp.diff(sp.log(t), t))
        self.assertEqual(sp.simplify(F * g * t ** 2), -2)
        gA, gB, gC, gD = sp.symbols("g_A g_B g_C g_D", positive=True)
        self.assertEqual(sp.simplify(F.subs(g, gC) * F.subs(g, gA) - F.subs(g, gB) * F.subs(g, gD)
                                     - 4 / t ** 4 * (1 / (gC * gA) - 1 / (gB * gD))), 0)

    def test_the_mass_the_collision_leaves(self):
        """De Sitter space of radius l outside both bubbles, g_A = 1 + t^2/l^2, flat space in each, g_B = g_D = 1,
        and the hyperbolic Schwarzschild solution after the collision, g_C = 1 - t_0/t: the collision condition at t_c
        gives t_0 = t_c^3/(l^2 + t_c^2), Moss's (3.24)-(3.25) with t_0 = 2M, positive and smaller than t_c, so that
        the singularity t = 0 of region C lies to its past and no black hole forms; and t_0 is never zero, set by the
        radius t_c of the plane on which the bubbles meet, as Aguirre and Johnson found. The pairing g_C g_B = g_A g_D
        would give t_0 < 0."""
        import sympy as sp
        tc, ell, t0 = sp.symbols("t_c ell t_0", positive=True)
        gA, gB, gC, gD = 1 + tc ** 2 / ell ** 2, 1, 1 - t0 / tc, 1
        solved, = sp.solve(sp.Eq(gC * gA, gB * gD), t0)
        self.assertEqual(sp.simplify(solved - tc ** 3 / (ell ** 2 + tc ** 2)), 0)
        self.assertTrue(sp.simplify(tc - solved).is_positive)
        self.assertEqual(sp.limit(solved / tc ** 3, tc, 0), 1 / ell ** 2)
        swapped = sp.symbols("s")
        wrong, = sp.solve(sp.Eq((1 - swapped / tc) * gB, gA * gD), swapped)
        self.assertTrue(sp.simplify(-wrong).is_positive)

    def test_the_energy_of_a_null_shell(self):
        """Moss's (3.20), sigma = (g_before - g_after)/(8 pi G t), across the shell from flat space g = 1 into the
        hyperbolic Schwarzschild solution g = 1 - t_0/t, gives t_0 = 8 pi G sigma t^2: Freivogel, Horowitz, and
        Shenker's (2.11) with a = 1, and the status report's (22), M = 4 pi sigma z^2, with t_0 = 2M and G = 1."""
        import sympy as sp
        t, t0, G, sigma = sp.symbols("t t_0 G sigma", positive=True)
        energy = (1 - (1 - t0 / t)) / (8 * sp.pi * G * t)
        solved, = sp.solve(sp.Eq(energy, sigma), t0)
        self.assertEqual(sp.simplify(solved - 8 * sp.pi * G * sigma * t ** 2), 0)
        M = solved.subs(G, 1) / 2
        self.assertEqual(sp.simplify(M - 4 * sp.pi * sigma * t ** 2), 0)
        self.assertNotEqual(sp.simplify(M - 8 * sp.pi * sigma * t ** 2), 0)


class Drawings(unittest.TestCase):
    """The drawings are drawn at the parameters their captions print."""

    def test_the_horizon_of_the_drawings_is_t_h_equal_l(self):
        """At l = 1 and t_0 = 2l, g = (t - 1)(t^2 + t + 2)/t has t_h = l, which the captions and the curvature
        figure print."""
        g = lambda t: 1 + t * t - 2 / t  # noqa: E731
        self.assertAlmostEqual(g(1.0), 0.0, places=15)
        self.assertNotAlmostEqual(g(1.1), 0.0, places=3)
        figure = json.loads((DATA / "curvature" / "colliding_bubbles.json").read_text(encoding="utf-8"))
        marks = [m["x"] for v in figure["views"] for m in v["marks"]]
        self.assertEqual(len(marks), 1)
        self.assertAlmostEqual(marks[0], 1.0, places=6)


if __name__ == "__main__":
    unittest.main()
