"""The galaxy of Cooperstock and Tieu, arXiv:astro-ph/0507619 (2005), with Balasin and Grumiller's exact
solution, Int. J. Mod. Phys. D 17, 475 (2008), and de Araujo and Wang's single mode, Gen. Relativ. Gravit. 32,
1971 (2000):
.venv.noindex/bin/python -m unittest discover -s _tools -p test_cooperstock_tieu_galaxy.py

What its charts, texts and drawings state, held on the published files. The first chart's published Einstein
tensor, read through the checker's own Reader, is dust at rest to first order in G with Cooperstock and Tieu's
Milky Way fit, and fails with nu = 0; Balasin and Grumiller's metric and the single mode, written out and
differentiated here, solve the exact equations with dust, and fail with nu = 0. On the plane z = 0 the density
is Cooperstock and Tieu's, Fuchs and Phleps's numbers at 8 kpc come out, the jump of the derivative of N gives a
layer of negative surface density, and V = cN/r is the speed of the dust relative to the observers of zero angular
momentum. Balasin and Grumiller's density is 3/4 of the Newtonian one in the flat regime, and their exponent on the
plane is Fontana, Scali and Cacciatori's. N, V, r_0, R and V_0 have one meaning on every chart; each convention
says to which order its chart solves Einstein's equations with dust; the history has its approved shape; the
references follow first citation and the bibliography; the related spacetimes answer. The tests that read the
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
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
ME = "cooperstock_tieu_galaxy"
METRIC = json.loads((DATA / "metrics" / f"{ME}.json").read_text(encoding="utf-8"))
CHARTS = ("first_order", "balasin_grumiller", "single_mode")
KPC = 3.0856775814913673e19          # metres
C = 299792458.0                      # metres per second
G = 6.67430e-11                      # m^3 kg^-1 s^-2
MSUN_PER_PC3 = 1.98847e30 / (KPC / 1000) ** 3


def load(metric_id):
    return json.loads((DATA / "metrics" / f"{metric_id}.json").read_text(encoding="utf-8"))


def chart(system, metric=METRIC):
    return next(c for c in metric["coordinates"] if c["id"] == system)


def cited(text):
    keys = []
    for group in re.findall(r"\[([a-z][^\]]*)\]", text):
        for key in (k.strip() for k in group.split(",")):
            if key not in keys:
                keys.append(key)
    return keys


def einstein_ll(g, coords, sp):
    """G_ab of a metric, from its Christoffel symbols, with the standard contraction R_ab = R^c_acb."""
    n = len(coords)
    ginv = g.inv()
    gam = [[[sum(ginv[i, l] * (sp.diff(g[l, j], coords[k]) + sp.diff(g[l, k], coords[j])
                               - sp.diff(g[j, k], coords[l])) for l in range(n)) / 2
             for k in range(n)] for j in range(n)] for i in range(n)]
    ric = sp.zeros(n, n)
    for a in range(n):
        for b in range(n):
            ric[a, b] = sum(sp.diff(gam[c][a][b], coords[c]) - sp.diff(gam[c][a][c], coords[b])
                            + sum(gam[c][c][d] * gam[d][a][b] - gam[c][b][d] * gam[d][a][c] for d in range(n))
                            for c in range(n))
    scalar = sum(ginv[a, b] * ric[a, b] for a in range(n) for b in range(n))
    return ric - g * scalar / 2


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Charts(unittest.TestCase):
    """Each chart solves Einstein's equations with dust to the order its convention says, and a control fails."""

    @classmethod
    def setUpClass(cls):
        import sympy as sp
        import cooperstock_tieu_galaxy as page
        cls.sp, cls.page = sp, page
        cls.t, cls.r, cls.ph, cls.z = sp.symbols("t r phi z", positive=True)
        # The Einstein tensor of the class, once, with N and nu functions of r and z.
        cls.n_f, cls.nu_f = sp.Function("N")(cls.r, cls.z), sp.Function("nu")(cls.r, cls.z)
        g = sp.Matrix([[-1, 0, cls.n_f, 0], [0, sp.exp(cls.nu_f), 0, 0], [cls.n_f, 0, cls.r ** 2 - cls.n_f ** 2, 0],
                       [0, 0, 0, sp.exp(cls.nu_f)]])
        cls.einstein = einstein_ll(g, [cls.t, cls.r, cls.ph, cls.z], sp)

    def metric(self, n, nu):
        sp = self.sp
        r = self.r
        return sp.Matrix([[-1, 0, n, 0], [0, sp.exp(nu), 0, 0], [n, 0, r ** 2 - n ** 2, 0], [0, 0, 0, sp.exp(nu)]])

    def dust_residual(self, n, nu, at):
        """The largest |G_ab - kappa rho u_a u_b| at a point, over kappa rho, with u_a = (-1, 0, N, 0)."""
        sp = self.sp
        r, z = self.r, self.z
        ein = self.einstein.subs({self.n_f: n, self.nu_f: nu}).doit()
        kappa_rho = sp.exp(-nu) * (sp.diff(n, r) ** 2 + sp.diff(n, z) ** 2) / r ** 2
        u = [-1, 0, n, 0]
        scale = abs(sp.N(kappa_rho.subs(at), 30))
        return max(abs(sp.N((ein[i, j] - kappa_rho * u[i] * u[j]).subs(at), 30))
                   for i in range(4) for j in range(4)) / scale

    def test_the_first_order_chart_is_dust_at_rest_to_first_order_in_G_and_nu_zero_is_not(self):
        import verify_metrics as vm
        sp = self.sp
        published = chart("first_order")
        reader = vm.Reader(["t", "r", "\\phi", "z"], [p["symbol"] for p in published["parameters"]], (),
                           kept=self.page.ORDERS[(ME, "first_order")])
        r, z = reader.symbol["r"], reader.symbol["z"]
        n_f, nu_f = reader.parameters["N"], reader.parameters["nu"]
        variant = published["einstein_tensor"]["variants"]["ll"]["nonzero"]
        ein = {tuple(e["indices"]): reader(e["value"]) for e in variant}
        n_x, nu_x = self.page.milky_way(r, z)
        dust = (sp.diff(n_x, r) ** 2 + sp.diff(n_x, z) ** 2) / r ** 2
        for at in ({r: 8, z: sp.Rational(3, 10)}, {r: 3, z: sp.Rational(6, 5)}):
            scale = abs(sp.N(dust.subs(at), 30))
            for nu_used, expect_zero in ((nu_x, True), (0 * r, False)):
                worst = 0
                for key in [("t", "t"), ("t", "\\phi"), ("r", "r"), ("z", "z"), ("r", "z"), ("\\phi", "\\phi")]:
                    value = ein.get(key, sp.Integer(0)).subs({n_f: n_x, nu_f: nu_used}).doit()
                    target = dust if key == ("t", "t") else 0
                    worst = max(worst, abs(sp.N((value - target).subs(at), 30)) / scale)
                if expect_zero:
                    self.assertLess(worst, 1e-18, at)
                else:
                    self.assertGreater(worst, 1e-3, at)

    def test_balasin_and_grumillers_metric_is_exact_dust_and_nu_zero_is_not(self):
        sp = self.sp
        r, z = self.r, self.z
        x = self.page.balasin_grumiller(r, z, sp.Rational(1, 3), 1, 9)
        at = {r: sp.Rational(7, 10), z: sp.Rational(3, 10)}
        self.assertLess(self.dust_residual(x["N"], x["nu"], at), 1e-20)
        self.assertGreater(self.dust_residual(x["N"], 0 * r, at), 1e-3)

    def test_the_single_mode_is_exact_dust_and_nu_zero_is_not(self):
        sp = self.sp
        r, z = self.r, self.z
        n, nu = self.page.one_mode(r, z, sp.Rational(3, 5), sp.Rational(4, 3))
        at = {r: sp.Rational(7, 10), z: sp.Rational(3, 10)}
        self.assertLess(self.dust_residual(n, nu, at), 1e-20)
        self.assertGreater(self.dust_residual(n, 0 * r, at), 1e-3)

    def test_V_is_the_speed_of_the_dust_relative_to_the_observers_of_zero_angular_momentum(self):
        sp = self.sp
        r, z = self.r, self.z
        x = self.page.balasin_grumiller(r, z, sp.Rational(1, 3), 1, 9)
        g = self.metric(x["N"], x["nu"])
        omega = -g[0, 2] / g[2, 2]
        lapse = sp.sqrt(-g[0, 0] + g[0, 2] ** 2 / g[2, 2])
        speed = -omega * sp.sqrt(g[2, 2]) / lapse          # in units of c
        at = {r: sp.Rational(5, 2), z: sp.Rational(1, 2)}
        self.assertLess(abs(sp.N((speed - x["N"] / r).subs(at), 30)), 1e-25)


@unittest.skipUnless(HAS_SYMPY, "needs sympy")
class Plane(unittest.TestCase):
    """The plane z = 0: the density, the layer, Fuchs and Phleps's numbers, and Balasin and Grumiller's."""

    @classmethod
    def setUpClass(cls):
        import mpmath
        import sympy as sp
        import cooperstock_tieu_galaxy as page
        cls.mp, cls.sp, cls.page = mpmath, sp, page
        r, z = sp.symbols("r z", positive=True)
        n, nu = page.milky_way(r, z)
        cls.n = staticmethod(sp.lambdify((r, z), n, "mpmath"))
        cls.nr = staticmethod(sp.lambdify((r, z), sp.diff(n, r), "mpmath"))
        cls.nz = staticmethod(sp.lambdify((r, z), sp.diff(n, z), "mpmath"))
        cls.nu = staticmethod(sp.lambdify((r, z), nu, "mpmath"))
        cls.mp.mp.dps = 30

    def density(self, r, z):
        """Cooperstock and Tieu's density in kg/m^3 at r and |z| in kpc, to first order in G."""
        z = abs(z)
        return C ** 2 / (8 * math.pi * G) * float((self.nr(r, z) ** 2 + self.nz(r, z) ** 2) / r ** 2) / KPC ** 2

    def test_the_density_on_the_plane_near_the_sun_is_fuchs_and_phlepss(self):
        rho = self.density(8.0, 0.0) / MSUN_PER_PC3
        self.assertAlmostEqual(rho, 0.015, delta=0.0015)
        self.assertAlmostEqual(rho / 0.094, 0.16, delta=0.02)

    def test_the_column_density_near_the_sun_is_about_four_times_the_observed_stars_and_gas(self):
        column = 2 * float(self.mp.quad(lambda z: self.density(8.0, float(z)), [0, 0.5, 2, 10, 60]))
        column *= KPC / MSUN_PER_PC3 / (KPC / 1000)          # kg/m^2 to solar masses per square parsec
        self.assertAlmostEqual(column / 48.0, 179.0 / 48.0, delta=0.4)

    def test_the_derivative_of_N_jumps_across_the_plane_and_the_layer_has_negative_surface_density(self):
        for r in (2.0, 8.0, 15.0):
            jump = 2 * float(self.nz(r, 0))                    # N_z(0+) - N_z(0-), N even in z
            mu = math.exp(-float(self.nu(r, 0)) / 2) * float(self.nr(r, 0)) * jump / (2 * r)
            self.assertLess(jump, 0, r)
            self.assertLess(mu, 0, r)

    def test_V_is_cN_over_r_and_near_the_sun_is_a_few_hundred_kilometres_a_second(self):
        v = C * float(self.n(8.0, 0.0)) / 8.0 / 1000
        self.assertGreater(v, 150)
        self.assertLess(v, 300)

    def test_balasin_and_grumillers_density_is_three_quarters_of_the_newtonian_in_the_flat_regime(self):
        mp = self.mp
        v0, r0, big_r = mp.mpf(1) / 1000, mp.mpf(1), mp.mpf(10 ** 5)

        def n(r):
            return v0 * (big_r - r0 + mp.sqrt(r ** 2 + r0 ** 2) - mp.sqrt(r ** 2 + big_r ** 2))

        def ratio(r):
            vel = lambda x: n(x) / x
            v, dv = vel(r), mp.diff(vel, r)
            rho = mp.diff(n, r) ** 2 / r ** 2                  # N_z = 0 on the plane, e^-nu = 1 to this order
            newton = (v ** 2 + 2 * r * v * dv) / r ** 2
            return rho / newton
        beta = 1 / ratio(mp.mpf("0.01"))                      # Newton and GR agree in the linear regime
        self.assertAlmostEqual(float(ratio(mp.mpf(300)) * beta), 0.75, delta=0.005)

    def test_balasin_and_grumillers_exponent_on_the_plane_is_fontana_scali_and_cacciatoris(self):
        sp = self.sp
        r, z = sp.symbols("r z", positive=True)
        v0, r0, big_r = sp.Rational(1, 3), sp.Integer(1), sp.Integer(9)
        nu = self.page.balasin_grumiller(r, z, v0, r0, big_r)["nu"]
        a, b = sp.sqrt(r ** 2 + r0 ** 2), sp.sqrt(r ** 2 + big_r ** 2)
        fontana = (-v0 ** 2 / 2 * (sp.log(r ** 2 + r0 ** 2) / 2 + sp.log(r ** 2 + big_r ** 2) / 2
                                   - sp.log(r0 ** 2 + big_r ** 2 + 2 * r ** 2 + 2 * a * b))
                   + v0 ** 2 / 2 * sp.log(big_r * r0 / (big_r + r0) ** 2))
        for rr in (sp.Rational(1, 10), 2, 30):
            self.assertLess(abs(sp.N((nu - fontana).subs({r: rr, z: 0}), 30)), 1e-25, rr)


class Texts(unittest.TestCase):

    def test_the_name(self):
        self.assertEqual((METRIC["name"], METRIC["short_name"]), ("Cooperstock-Tieu Galaxy", "Cooperstock-Tieu"))

    def test_the_charts_and_each_convention_says_its_order(self):
        self.assertEqual([c["id"] for c in METRIC["coordinates"]], list(CHARTS))
        self.assertIn("to first order in $G$", chart("first_order")["convention"])
        self.assertIn("exactly", chart("balasin_grumiller")["convention"])
        self.assertIn("exactly", chart("single_mode")["convention"])

    def test_N_V_r0_R_and_V0_have_one_meaning_on_every_chart(self):
        for c in METRIC["coordinates"]:
            symbols = [p["symbol"].split(" = ")[0] for p in c["parameters"]]
            self.assertIn("N", symbols)
            self.assertIn("ds^2 = -\\left(c\\,dt - N\\,d\\phi\\right)^2", c["line_element"])
            for p in c["parameters"]:
                if p["symbol"] in ("V_0", "r_0", "R"):
                    self.assertEqual(c["id"], "balasin_grumiller")
                self.assertNotIn("$V ", p["description"])

    def test_history_is_six_paragraphs_with_the_approved_changes(self):
        paragraphs = METRIC["history"].split("¶")
        self.assertEqual(len(paragraphs), 6)
        self.assertIn("Cooperstock and Tieu replied in 2007 that", paragraphs[1])
        self.assertTrue(paragraphs[1].split(". ")[-1].startswith("Cooperstock and Tieu replied in 2007"))
        self.assertTrue(paragraphs[5].startswith("Gerson Otto Ludwig, in 2021,"))
        self.assertIn("and so turns small corrections into changes of order one", paragraphs[5])
        self.assertLess(paragraphs[3].index("Galoppo, Sergio Luigi"), paragraphs[3].index("William Beordo"))
        self.assertNotIn("S. Tieu", METRIC["history"])

    def test_references_follow_first_citation_and_are_in_the_bibliography(self):
        order = cited(METRIC["history"])
        for related in METRIC["related"]:
            order += [k for k in cited(related["text"]) if k not in order]
        self.assertEqual(METRIC["references"], order)
        bib = (ROOT / "assets" / "data" / "references.bib").read_text(encoding="utf-8")
        for key in order:
            self.assertEqual(len(re.findall(r"^@\w+\{" + re.escape(key) + ",", bib, re.M)), 1, key)

    def test_every_related_spacetime_answers(self):
        for related in METRIC["related"]:
            other = load(related["id"])
            answer = [r for r in other["related"] if r["id"] == ME]
            self.assertEqual(len(answer), 1, related["id"])
            for key in cited(answer[0]["text"]):
                self.assertIn(key, other["references"], related["id"])
        self.assertIn("in proportion to the radius", next(r["text"] for r in METRIC["related"]
                                                          if r["id"] == "einstein_cluster"))
        self.assertIn("Fred Cooperstock and Steven Tieu", load("bonnor_rotating_dust")["history"])


if __name__ == "__main__":
    unittest.main()
