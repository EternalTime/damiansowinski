"""The black rings of five dimensions, the chart of the ring whose 2-sphere spins:
.venv.noindex/bin/python -m unittest discover -s _tools -p test_black_rings.py

What the conventions, the domains and the drawings state, held on the published files. The first class holds
the field equations with a control that fails, the second Figueras's horizon, angular velocity, temperature,
mass and spin, hep-th/0505244 eqs. (2.5)-(2.19), on the published metric, and the third the drawings and what
black_rings.md gives the reason for not drawing.
"""
import json
import sys
import unittest
from pathlib import Path

import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "MFS" / "assets" / "data"
ME = "black_rings"
SYSTEM = "rotating_sphere"
sys.path.insert(0, str(ROOT / "_tools" / "derivations"))
import verify_metrics as vm  # noqa: E402

mp.mp.dps = 40


def load(folder, name=ME):
    return json.loads((DATA / folder / f"{name}.json").read_text(encoding="utf-8"))


def chart():
    return next(c for c in load("metrics")["coordinates"] if c["id"] == SYSTEM)


def published():
    """The published metric as a sympy matrix in (t, x, y, psi, phi) with x^0 = ct, and its reader."""
    c = chart()
    rd = vm.Reader(c["coords"], [p["symbol"] for p in c["parameters"]], ())
    values = {tuple(e["indices"]): e["value"] for e in c["metric_components"]}
    g = sp.Matrix(5, 5, lambda i, k: rd(values.get((c["coords"][i], c["coords"][k]),
                                                    values.get((c["coords"][k], c["coords"][i]), "0"))))
    return rd, g


# Two rings with 2a/R < nu < 1 + a^2/R^2: the drawings' ring and a fatter, faster one.
RINGS = [(1, sp.Rational(1, 5), sp.Rational(1, 2)), (2, sp.Rational(1, 2), sp.Rational(3, 5))]


def at(rd, g, R0, a0, nu0):
    P = rd.parameters
    return g.subs({P["R"]: R0, P["a"]: a0, P["nu"]: nu0, rd.c: 1})


def horizon(R0, a0, nu0):
    return -(R0 ** 2 / (2 * a0 ** 2)) * (nu0 - sp.sqrt(nu0 ** 2 - 4 * a0 ** 2 / R0 ** 2))


def ricci_at(g, coords, point):
    """R_ab of a metric of x and y alone at one point, from its first and second derivatives."""
    x, y = coords[1], coords[2]
    n = 5
    G = g.subs(point).evalf(40)
    Gi = G.inv()
    dg = [[[0] * n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            dg[i][j][1] = sp.N(sp.diff(g[i, j], x).subs(point), 40)
            dg[i][j][2] = sp.N(sp.diff(g[i, j], y).subs(point), 40)
    ddg = [[[[0] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            for k in (1, 2):
                for m in (1, 2):
                    ddg[i][j][k][m] = sp.N(sp.diff(g[i, j], coords[k], coords[m]).subs(point), 40)
    gam = [[[sum(Gi[a, l] * (dg[l][b][c] + dg[l][c][b] - dg[b][c][l]) for l in range(n)) / 2 for c in range(n)]
            for b in range(n)] for a in range(n)]
    dgam = [[[[0] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    # d_k Gamma^a_bc = -g^ap (d_k g_pq) Gamma^q_bc + g^al (d_k d_b g_lc + d_k d_c g_lb - d_k d_l g_bc)/2
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for k in (1, 2):
                    first = -sum(Gi[a, p] * dg[p][q][k] * gam[q][b][c] for p in range(n) for q in range(n))
                    second = sum(Gi[a, l] * (ddg[l][c][k][b] + ddg[l][b][k][c] - ddg[b][c][k][l]) for l in range(n)) / 2
                    dgam[a][b][c][k] = first + second
    ric = sp.zeros(n, n)
    for b in range(n):
        for c in range(n):
            ric[b, c] = (sum(dgam[a][b][c][a] for a in range(n)) - sum(dgam[a][b][a][c] for a in range(n))
                         + sum(gam[a][a][l] * gam[l][b][c] - gam[a][c][l] * gam[l][b][a] for a in range(n) for l in range(n)))
    return ric


class FieldEquations(unittest.TestCase):
    def test_the_published_ring_is_a_vacuum(self):
        """No component of the Ricci or Einstein tensor is published, and R = 0."""
        c = chart()
        for field in ("ricci_tensor", "einstein_tensor"):
            for variant in c[field]["variants"].values():
                self.assertEqual(variant["nonzero"], [], field)
        self.assertEqual(c["ricci_scalar"], "R = 0")

    def test_the_published_metric_is_ricci_flat_at_a_point_and_a_control_fails(self):
        """At an event off the axes the Ricci tensor of the published metric vanishes to 30 digits; with
        Figueras's (a x^2 y^2/R^2) in H written a x y/R, unsquared, it does not."""
        rd, g = published()
        s = [rd.symbol[n] for n in chart()["coords"]]
        R0, a0, nu0 = RINGS[1]
        g0 = at(rd, g, R0, a0, nu0)
        point = {s[1]: sp.Rational(3, 10), s[2]: sp.Rational(-7, 5)}
        self.assertLess(max(abs(v) for v in ricci_at(g0, s, point)), 1e-30)
        x, y = s[1], s[2]
        wrong = g0.subs(a0 ** 2 * x ** 2 * y ** 2 / R0 ** 2, a0 * x * y / R0)
        self.assertNotEqual(sp.simplify(wrong - g0), sp.zeros(5, 5), "the control changed nothing")
        self.assertGreater(max(abs(v) for v in ricci_at(wrong, s, point)), 1e-3)


def published_ring(system, replace=None):
    """The published metric of another chart, its held names written out, and its reader; `replace` maps a
    piece of a parameter's definition to another, for a control."""
    c = next(c for c in load("metrics")["coordinates"] if c["id"] == system)
    symbols = [p["symbol"] for p in c["parameters"]]
    for old, new in (replace or {}).items():
        assert any(old in s for s in symbols), old
        symbols = [s.replace(old, new) for s in symbols]
    rd = vm.Reader(c["coords"], symbols, (), held=vm.HELD.get((ME, system), ()))
    values = {tuple(e["indices"]): e["value"] for e in c["metric_components"]}
    g = sp.Matrix(5, 5, lambda i, k: rd(values.get((c["coords"][i], c["coords"][k]),
                                                    values.get((c["coords"][k], c["coords"][i]), "0"))))
    g = g.applyfunc(lambda e: e.subs(rd.held).doit() if rd.held else e)
    return rd, g, [rd.symbol[n] for n in c["coords"]]


def ring(rd, g, case):
    return g.subs({**{rd.parameters[k]: v for k, v in case.items()}, rd.c: 1})


def field(g, A, s, point):
    """F_ab, F_ac F_b^c, F^2 and d_a(sqrt(-g) F^ab) of the potential A at one event, in 40 digits."""
    F = sp.Matrix(5, 5, lambda a, b: sp.diff(A[b], s[a]) - sp.diff(A[a], s[b]))
    ginv = g.inv(method="LU")
    root = sp.sqrt(-g.det(method="berkowitz"))
    Fup = ginv * F * ginv
    divergence = [sp.N(sum(sp.diff(root * Fup[m, n], s[m]) for m in range(5)).subs(point), 40) for n in range(5)]
    gn, ginvn, Fn = g.subs(point).evalf(40), ginv.subs(point).evalf(40), F.subs(point).evalf(40)
    F2 = sum(Fn[a, b] * (ginvn * Fn * ginvn)[a, b] for a in range(5) for b in range(5))
    return gn, Fn, Fn * ginvn * Fn.T, F2, divergence


def worst(matrix):
    return max(abs(complex(matrix[a, b])) for a in range(5) for b in range(5))


class OtherRings(unittest.TestCase):
    """The rings with a dipole and with supersymmetry against their field equations on the published metric
    at an event off the axes, each with a control that fails."""

    def test_the_dipole_ring_solves_einstein_maxwell_and_a_control_fails(self):
        """Emparan's ring at N = 3 with the potential of its convention, R_ab = (1/2)(F_ac F_b^c - g_ab F^2/6)
        and d_a(sqrt(-g) F^ab) = 0 to 30 digits; with the potential 11/10 times larger the first fails."""
        rd, g, s = published_ring("dipole")
        case = {"R": sp.Rational(3, 2), "lambda": sp.Rational(1, 2), "nu": sp.Rational(1, 5), "mu": sp.Rational(3, 10)}
        g0 = ring(rd, g, case)
        point = {s[1]: sp.Rational(1, 3), s[2]: sp.Rational(-17, 10)}
        mu, nu, R = case["mu"], case["nu"], case["R"]
        D = sp.sqrt(mu * (mu + nu) * (1 - mu) / (1 + mu))
        ricci = vm_ricci(g0, s, point)
        for scale, below in ((1, True), (sp.Rational(11, 10), False)):
            A = [0, 0, 0, 0, scale * sp.sqrt(3) * D * R * (1 + s[1]) / (1 - mu * s[1])]
            gn, Fn, FF, F2, divergence = field(g0, A, s, point)
            residual = worst(ricci - (FF - gn * F2 / 6) / 2)
            if below:
                self.assertLess(residual, 1e-30)
                self.assertLess(max(abs(complex(d)) for d in divergence), 1e-30)
            else:
                self.assertGreater(residual, 1e-3)

    def test_the_supersymmetric_ring_solves_minimal_supergravity_and_a_control_fails(self):
        """The ring of Elvang, Emparan, Mateos and Reall with the potential of its convention, R_ab = 2 F_ac F_b^c
        - (1/3) g_ab F^2 and d_a(sqrt(-g) F^ab) = (1/2 sqrt 3) eps^{bcdef} F_cd F_ef with eps^{t x y psi phi} = 1,
        to 30 digits; with q^2/(4R^2) in H written q^2/(3R^2) the first fails."""
        import itertools
        case = {"R": 1, "Q": 5, "q": 1}
        point = (sp.Rational(-1, 2), sp.Rational(-5, 2))
        for replace, below in ((None, True), ({"\\dfrac{q^2}{4R^2}": "\\dfrac{q^2}{3R^2}"}, False)):
            rd, g, s = published_ring("supersymmetric", replace)
            g0 = ring(rd, g, case)
            P = {k: rd.parameters[k].subs(rd.held).doit().subs({rd.parameters[n]: v for n, v in case.items()})
                 for k in ("H", "omega_psi", "omega_phi")}
            q, k = case["q"], sp.sqrt(3) / 2
            A = [k / P["H"], 0, 0, k * (P["omega_psi"] / P["H"] - q * (1 + s[2]) / 2),
                 k * (P["omega_phi"] / P["H"] - q * (1 + s[1]) / 2)]
            at = {s[1]: point[0], s[2]: point[1]}
            gn, Fn, FF, F2, divergence = field(g0, A, s, at)
            residual = worst(vm_ricci(g0, s, at) - (2 * FF - gn * F2 / 3))
            if not below:
                self.assertGreater(residual, 1e-3)
                continue
            self.assertLess(residual, 1e-30)
            for n in range(5):
                others = [i for i in range(5) if i != n]
                source = 0
                for perm in itertools.permutations(others):
                    order = [n, *perm]
                    parity = (-1) ** sum(1 for i in range(5) for j in range(i + 1, 5) if order[i] > order[j])
                    source += parity * Fn[perm[0], perm[1]] * Fn[perm[2], perm[3]]
                self.assertLess(abs(complex(divergence[n] - source / (2 * sp.sqrt(3)))), 1e-30, n)


def vm_ricci(g, s, point):
    """R_ab at the event `point`, a map of x and y to their values, as a sympy matrix."""
    import black_rings as br
    m = br.point_ricci(g, s)((point[s[1]], point[s[2]]))
    return sp.Matrix(5, 5, lambda a, b: sp.Float(m[a, b], 40))


class Horizon(unittest.TestCase):
    """Figueras's eqs. (2.5)-(2.19) on the published metric, with c = G = 1."""

    def setUp(self):
        self.rd, self.g = published()
        self.s = [self.rd.symbol[n] for n in chart()["coords"]]

    def numbers(self, ring):
        R0, a0, nu0 = ring
        g0 = at(self.rd, self.g, R0, a0, nu0)
        F1 = 1 - nu0 + a0 ** 2 / R0 ** 2
        return g0, F1, horizon(R0, a0, nu0)

    def test_the_axes_close_smoothly_with_the_period_of_eq_2_5_and_x_equals_1_does_not(self):
        """The period of psi that closes the axis y = -1, and of phi that closes x = -1, is
        2 pi/sqrt(1 - nu + a^2/R^2); x = 1 would need 2 pi/sqrt(1 + nu + a^2/R^2), eq. (2.6)."""
        t, x, y, psi, phi = self.s
        for ring in RINGS:
            g0, F1, _ = self.numbers(ring)

            def period(angle, other, edge, fixed):
                """2 pi over the rate at which the circle of `angle` grows with proper distance from the
                axis `other` = `edge`, read 10^-12 inside the chart."""
                inward = 1 if (other == x and edge == -1) else -1
                k = self.s.index(other)
                ratio = sp.diff(sp.sqrt(g0[self.s.index(angle), self.s.index(angle)]), other) / sp.sqrt(g0[k, k])
                point = {other: edge + inward * sp.Rational(1, 10 ** 12), **fixed}
                return 2 * sp.pi / abs(sp.N(ratio.subs(point), 30))
            want = 2 * sp.pi / sp.sqrt(F1)
            self.assertLess(abs(sp.N(period(phi, x, -1, {y: sp.Rational(-6, 5)}) - want, 20)), 1e-9)
            self.assertLess(abs(sp.N(period(psi, y, -1, {x: sp.Rational(1, 5)}) - want, 20)), 1e-9)
            inside = period(phi, x, 1, {y: sp.Rational(-6, 5)})
            self.assertLess(abs(sp.N(inside - 2 * sp.pi / sp.sqrt(1 + ring[2] + ring[1] ** 2 / ring[0] ** 2), 20)), 1e-9)
            self.assertGreater(abs(sp.N(inside - want, 20)), 1e-3)

    def test_area_angular_velocity_temperature_mass_spin_and_smarr(self):
        """A_H = 8 pi^2 R^3 nu/((1 - nu + a^2/R^2) sqrt(y_h^2 - 1)), eq. (2.15); |Omega| =
        sqrt(1 - nu + a^2/R^2)(nu - sqrt(nu^2 - 4a^2/R^2))/(2 nu a) in the angle of period 2 pi, eq. (2.17);
        T = sqrt((nu^2 - 4a^2/R^2)(y_h^2 - 1))/(4 pi R nu), eq. (2.18); M = 3 pi R^2 nu/(4(1 - nu + a^2/R^2))
        and |J| = pi R^2 nu a/(1 - nu + a^2/R^2)^(3/2), eq. (2.10), read from g_tt and g_t phi far away; Omega
        and J of one sign; and M = (3/2)(A_H T/4 + Omega J), eq. (2.19)."""
        t, x, y, psi, phi = self.s
        for ring in RINGS:
            R0, a0, nu0 = ring
            g0, F1, yh = self.numbers(ring)
            # The area: at y = y_h and constant t, the cross section of x, psi and phi.
            density = sp.lambdify(x, sp.sqrt(g0[1, 1] * g0[3, 3] * g0[4, 4]).subs(y, yh), "mpmath")
            area = (2 * mp.pi / mp.sqrt(F1)) ** 2 * mp.quad(lambda u: density(u), [-1, 1])
            want = 8 * sp.pi ** 2 * R0 ** 3 * nu0 / (F1 * sp.sqrt(yh ** 2 - 1))
            self.assertLess(abs(area / mp.mpf(str(sp.N(want, 40))) - 1), 1e-20)
            # The angular velocity of the horizon, -g_tphi/g_phiphi there, the same at every x, in the angle
            # of period 2 pi.
            omegas = [sp.N((-g0[0, 4] / g0[4, 4]).subs({y: yh, x: xv}) * sp.sqrt(F1), 40) for xv in (sp.Rational(-1, 2), 0, sp.Rational(3, 4))]
            self.assertLess(max(abs(w - omegas[0]) for w in omegas), 1e-30)
            omega = omegas[0]
            figueras = sp.sqrt(F1) * (nu0 - sp.sqrt(nu0 ** 2 - 4 * a0 ** 2 / R0 ** 2)) / (2 * nu0 * a0)
            self.assertLess(abs(abs(omega) - sp.N(figueras, 40)), 1e-30)
            # The temperature, kappa/2 pi with kappa = lim sqrt(g^yy) d_y N, N^2 = -(g_tt - g_tphi^2/g_phiphi).
            lapse = sp.sqrt(-(g0[0, 0] - g0[0, 4] ** 2 / g0[4, 4]))
            kappa = sp.diff(lapse, y) / sp.sqrt(g0[2, 2])
            e = sp.Rational(1, 10 ** 16)
            near = sp.N(kappa.subs({x: sp.Rational(1, 5), y: yh + e}), 40)
            temperature = abs(near) / (2 * sp.pi)
            want_T = sp.sqrt((nu0 ** 2 - 4 * a0 ** 2 / R0 ** 2) * (yh ** 2 - 1)) / (4 * sp.pi * R0 * nu0)
            self.assertLess(abs(sp.N(temperature / want_T - 1, 30)), 1e-6)
            # Far away, r^2 = 2R^2/(x - y) with x and y toward -1: g_tt = -1 + mu/r^2 with M = 3 pi mu/8, and
            # g_t phi in the angle of period 2 pi = s (4J/pi) eta^2/r^4, eta^2 = 2R^2 (1 + x)/(x - y)^2.
            d = sp.Rational(1, 10 ** 12)
            far = {x: -1 + d, y: -1 - d}
            r2 = 2 * R0 ** 2 / (2 * d)
            mu = sp.N(((g0[0, 0] + 1) * r2).subs(far), 30)
            M = 3 * sp.pi * mu / 8
            want_M = 3 * sp.pi * R0 ** 2 * nu0 / (4 * F1)
            self.assertLess(abs(sp.N(M / want_M - 1, 20)), 1e-9)
            eta2 = 2 * R0 ** 2 * d / (2 * d) ** 2
            J = sp.N((g0[0, 4] / sp.sqrt(F1)).subs(far) * r2 ** 2 / eta2 * sp.pi / 4, 30)
            want_J = sp.pi * R0 ** 2 * nu0 * a0 / F1 ** sp.Rational(3, 2)
            self.assertLess(abs(sp.N(abs(J) / want_J - 1, 20)), 1e-9)
            # Omega and J have one sign when J is read with the sign of the dragging, -g_tphi far away.
            self.assertGreater(sp.N(omega * (-J), 30), 0)
            want_A = 8 * sp.pi ** 2 * R0 ** 3 * nu0 / (F1 * sp.sqrt(yh ** 2 - 1))
            smarr = sp.Rational(3, 2) * (want_A * want_T / 4 + sp.N(figueras, 40) * want_J)
            self.assertLess(abs(sp.N(smarr / want_M - 1, 30)), 1e-25)


class Drawings(unittest.TestCase):
    def test_the_conformal_diagram_is_not_drawn_and_black_rings_md_says_why(self):
        sys.path.insert(0, str(ROOT / "_tools" / "derivations"))
        notes = (ROOT / "_tools" / "derivations" / "black_rings.md").read_text(encoding="utf-8")
        self.assertFalse((DATA / "conformal" / f"{ME}.json").exists())
        self.assertIn("conformal diagram is not drawn", notes)

    def test_the_drawings_take_the_ring_of_the_settings(self):
        """R = 1, a = R/5 and nu = 1/2 in every drawing, whose horizon y = -5/2 is the larger root of
        1 + nu y + a^2 y^2/R^2 and whose ergosurface on the equator x = 0 is y = -2."""
        self.assertEqual(horizon(1, sp.Rational(1, 5), sp.Rational(1, 2)), sp.Rational(-5, 2))
        diagrams = load("diagrams")
        self.assertIn(SYSTEM, diagrams["systems"])
        self.assertEqual([v["id"] for v in load("embedding")["views"]], ["equator"])
        self.assertEqual([v["id"] for v in load("curvature")["views"]], ["rings", "supersymmetric"])

    def test_the_other_rings_are_drawn_as_their_captions_state(self):
        """The dipole ring of its diagram is balanced, by Emparan's eq. (3.22) at N = 3, and the supersymmetric
        ring of its diagram is inside the bound R < (Q - q^2)/(2q) that frees it of closed timelike curves."""
        lam, nu, mu = sp.Rational(61, 67), sp.Rational(1, 2), sp.Rational(1, 7)
        self.assertEqual((1 - lam) / (1 + lam) * ((1 + mu) / (1 - mu)) ** 3, ((1 - nu) / (1 + nu)) ** 2)
        R, Q, q = 1, 5, 1
        self.assertLess(R, sp.Rational(Q - q ** 2, 2 * q))
        drawn = load("diagrams")["systems"]
        for system in ("dipole", "supersymmetric"):
            self.assertEqual([v["id"] for v in drawn[system]], ["outside"])

if __name__ == "__main__":
    unittest.main()
