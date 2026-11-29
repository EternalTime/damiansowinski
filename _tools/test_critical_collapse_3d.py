"""Garfinkle's critical collapse in three dimensions and the null solution of Clement and Fabbri:
.venv.noindex/bin/python -m unittest discover -s _tools

What the page states, held to the published charts. Each published scalar and component is read through the checker's
own Reader at points and compared with numbers worked out here apart from the charts: the curvature at the two ends of
the continuation for odd and even n, the trapped circles, the regular centre, the member n = 1 and flat space at
n = 1/2, and the null metric of Clement and Fabbri that joins Garfinkle's at the light cone. The drawings are held to
the statements of their captions. The tests that read the mathematics need sympy and are skipped where it is absent.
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
sys.path.insert(0, str(Path(__file__).resolve().parent / "derivations"))
ID = "critical_collapse_3d"
METRIC = json.loads((DATA / "metrics" / f"{ID}.json").read_text(encoding="utf-8"))
GARFINKLE = ("garfinkle", "scaling", "double_null", "regular_null", "garfinkle_gundlach", "time_radius")


def chart(system):
    return next(c for c in METRIC["coordinates"] if c["id"] == system)


def drawn(kind):
    return json.loads((DATA / kind / f"{ID}.json").read_text(encoding="utf-8"))


def power(x, n):
    """f of the Garfinkle-Gundlach chart."""
    return ((1 + x ** n) / 2) ** (4 - 2 / n)


def ricci(x, n):
    """R ell^2 at T = 0, from the field: R = 4 pi (grad phi)^2 with phi = beta (T - 2 ln((1 + x^n)/2)), whose square is
    2 g^{Tx} phi_T phi_x + g^{xx} phi_x^2 with g^{Tx} = 1/(n f) and g^{xx} = x/(n^2 f)."""
    slope = -2 * n * x ** (n - 1) / (1 + x ** n)
    return (2 * n - 1) / (2 * n) * (2 * slope / (n * power(x, n)) + x * slope ** 2 / (n ** 2 * power(x, n)))


@unittest.skipUnless(HAS_SYMPY, "sympy reads the published values")
class Charts(unittest.TestCase):
    """The published mathematics at points."""

    @classmethod
    def setUpClass(cls):
        import null_rays as nr
        import sympy as sp
        cls.nr, cls.sp, cls.loaded = nr, sp, {}

    def value(self, system, text, **at):
        """A published value, its held names written out and every coordinate and parameter a number."""
        sp = self.sp
        if system not in self.loaded:
            self.loaded[system] = self.nr.load(ID, system)[2]
        reader = self.loaded[system]
        expr = reader(self.nr.strip_lhs(text))
        expr = expr.subs(reader.held).doit() if reader.held else expr
        names = {reader._plain(k): v for k, v in reader.symbol.items()}
        names.update({k: v for k, v in reader.parameters.items() if v.is_Symbol})
        point = {names[k]: sp.nsimplify(v) if isinstance(v, int) else sp.Float(v, 30) for k, v in at.items() if k in names}
        return complex(expr.subs(reader.c, 1).subs(point).evalf(25))

    def component(self, system, field, indices, **at):
        entries = chart(system)[field]
        if isinstance(entries, dict):
            entries = entries["variants"][entries["default"]]["nonzero"]
        text = next((e["value"] for e in entries if e["indices"] == list(indices)), None)
        return 0 if text is None else self.value(system, text, **at)

    def test_the_charts_are_these(self):
        self.assertEqual([c["id"] for c in METRIC["coordinates"]], list(GARFINKLE) + ["null_solution"])
        self.assertEqual(METRIC["signature"], "(-,+,+)")
        for c in METRIC["coordinates"]:
            self.assertEqual(len(c["coords"]), 3, c["id"])
            self.assertEqual(c["weyl_tensor"]["variants"]["llll"]["nonzero"], [], c["id"])

    def test_the_checks_of_every_chart_pass_again(self):
        import chart_printer as cp
        import critical_collapse_3d as cc
        for system in cc.CHARTS:
            spec = cc.chart_spec(system)
            made = cp.Chart(spec["system"]["coords"], spec.get("chart_parameters", spec["system"]["parameters"]),
                            spec["chart_line_element"], spec["printer"], spec["pretty"], None, None, spec["reduce"], None,
                            cc.HELD[(ID, system)], False)
            spec["check"](made)

    def test_the_ricci_scalar_is_the_square_of_the_field_in_every_chart(self):
        """One event, at the u and the q = x^n of each member, read in each chart, with ell = 1."""
        for n in (1, 2, 3, 4, 5):
            for x, u in ((0.83, -1.0), (0.61, -0.7), (0.95, -2.3)):
                q = x ** n
                r, v = -u * (1 - q * q) / 2, -u * q * q
                want = ricci(x, n) / u ** 2
                at = {"garfinkle": {"u": u, "r": r}, "scaling": {"T": -math.log(-u), "rho": -r / u},
                      "double_null": {"u": u, "v": v}, "regular_null": {"u": u, "w": v ** (1 / (2 * n))},
                      "garfinkle_gundlach": {"T": -math.log(-u), "x": x}, "time_radius": {"t": u + r, "r": r}}
                for system in GARFINKLE:
                    more = {"n": n, "ell": 1, **at[system]}
                    got = self.value(system, chart(system)["ricci_scalar"], **more)
                    self.assertAlmostEqual(got.real / want, 1, places=9, msg=f"{system}, n = {n}")
                    self.assertLess(abs(got.imag), 1e-12)
                    kretschmann = self.value(system, chart(system)["kretschmann"], **more)
                    self.assertAlmostEqual(kretschmann.real / (3 * want ** 2), 1, places=9, msg=f"{system}, n = {n}")

    def test_the_ricci_scalar_grows_as_e_to_the_2T(self):
        text = chart("garfinkle_gundlach")["ricci_scalar"]
        for n in (2, 3, 4):
            one, two = (self.value("garfinkle_gundlach", text, n=n, ell=1, T=T, x=0.4).real for T in (0.0, 1.5))
            self.assertAlmostEqual(two / one, math.exp(3.0), places=9)

    def test_the_curvature_where_the_circles_have_no_length_again(self):
        """At x = -1 the curvature is finite for even n and infinite for odd n."""
        text = chart("garfinkle_gundlach")["ricci_scalar"]
        read = lambda n, x: self.value("garfinkle_gundlach", text, n=n, ell=1, T=0.0, x=x).real  # noqa: E731
        for n in (2, 4, 6):
            self.assertAlmostEqual(read(n, -1.0), (2 * n - 1) / (2 * n), places=9)
        for n in (1, 3, 5):
            near, nearer = read(n, -1 + 1e-4), read(n, -1 + 1e-5)
            self.assertAlmostEqual(math.log10(nearer / near), 6 - 2 / n, delta=3e-3)

    def test_the_trapped_circles_the_apparent_horizon_and_the_regular_centre(self):
        """(grad r)^2 of r = ell e^-T (1 - x^{2n})/2 from the published inverse metric: one at x = 1, zero at x = 0,
        and negative beyond, where r falls along both families of rays to the future."""
        for n in (1, 2, 3, 4):
            for x in (0.999999, 0.5, 1e-9, -0.5, -0.9):
                at = {"n": n, "ell": 1, "T": 0.3, "x": x}
                r_T, r_x = -math.exp(-0.3) * (1 - x ** (2 * n)) / 2, -n * math.exp(-0.3) * x ** (2 * n - 1)
                up = {k: self.component("garfinkle_gundlach", "inverse_metric_components", k, **at)
                      for k in (("T", "T"), ("T", "x"), ("x", "x"))}
                slope = (up[("T", "T")] * r_T ** 2 + 2 * up[("T", "x")] * r_T * r_x + up[("x", "x")] * r_x ** 2).real
                self.assertAlmostEqual(slope, x ** (2 * n - 1) / power(x, n), places=9)
                if x < -1e-3:
                    # Future along the outgoing rays is x falling at fixed T, and along the ingoing ones dx = x dT/2n.
                    self.assertLess(-r_x, 0)
                    self.assertLess(r_T + r_x * x / (2 * n), 0)
            self.assertAlmostEqual(power(1.0, n), 1.0)

    def test_the_light_cone_is_smooth_for_whole_numbers_alone(self):
        """f holds x^n, smooth at x = 0 for a whole n, and its second derivative is infinite there at n = 3/2."""
        h = 1e-4
        bend = lambda n, x: (power(x + h, n) - 2 * power(x, n) + power(x - h, n)) / h ** 2  # noqa: E731
        self.assertLess(abs(bend(4, 1e-3)), 1.0)
        self.assertGreater(abs(bend(1.5, 2e-4)), 10.0)

    def test_flat_space_at_n_one_half(self):
        for system in GARFINKLE:
            at = {"n": 0.5, "ell": 1, "u": -1.0, "r": 0.2, "T": 0.1, "rho": 0.2, "v": 0.4, "w": 0.4, "x": 0.4, "t": -1.0}
            for text in (chart(system)["ricci_scalar"], chart(system)["kretschmann"]):
                self.assertEqual(abs(self.value(system, text, **at)), 0, system)

    def test_the_universe_at_n_one(self):
        """With s = (sigma + tau)/2 the field at n = 1 is -2 beta ln s and R is -1/(2 s^4), one function of the field;
        the surfaces of constant field are flat and their size is s^2, since the metric is
        s^2 (-c^2dt^2 + dr^2)/(sigma tau) + r^2 dtheta^2."""
        for t, r in ((-1.0, 0.3), (-2.0, 1.1), (-0.8, 0.0)):
            a, b = math.sqrt(r - t), math.sqrt(-t - r)
            s = (a + b) / 2
            got = self.value("time_radius", chart("time_radius")["ricci_scalar"], n=1, t=t, r=r).real
            self.assertAlmostEqual(got * s ** 4, -0.5, places=9)
        # Along a surface s = const, -t = s^2 + (r/2s)^2, so r = s y and the metric is s^2 times dy^2 + y^2 dtheta^2.
        s = 1.3
        for y in (0.2, 0.7, 1.4):
            r = s * y
            t = -(s * s + (r / (2 * s)) ** 2)
            a, b = math.sqrt(r - t), math.sqrt(-t - r)
            self.assertAlmostEqual((a + b) / 2, s, places=12)
            slope = -(r / (2 * s * s))
            f = (a + b) ** 2 / (4 * a * b)
            self.assertAlmostEqual(f * (1 - slope ** 2), 1.0, places=9)

    def test_the_null_solution(self):
        c = chart("null_solution")
        self.assertEqual((c["ricci_scalar"], c["kretschmann"]), ("R = 0", "K = 0"))
        for p in (0.5, 8 / 15, 0.3):
            at = {"p": p, "ell": 1, "U": -0.7, "V": 0.4}
            self.assertAlmostEqual(self.component("null_solution", "ricci_tensor", ("U", "U"), **at).real,
                                   p * (1 - p) / 0.49, places=12)
            self.assertAlmostEqual(self.component("null_solution", "metric_components", ("\\theta", "\\theta"), **at).real,
                                   0.7 ** (2 * p), places=12)

    def test_the_exponent_that_joins_the_null_solution_to_a_member(self):
        """On the light cone of member n the affine distance along it, int f du with f -> (sigma/4)^(2 - 1/n), grows as
        (-u)^(2 - 1/(2n)) and the radius as -u, so the radius is the power 2n/(4n - 1) of it: 8/15 at n = 4."""
        for n in (1, 2, 3, 4, 5):
            along = lambda u, n=n: (-u) ** ((2 - 1 / n) / 2 + 1)  # noqa: E731
            p = math.log(2) / math.log(along(-2.0) / along(-1.0))
            self.assertAlmostEqual(p, 2 * n / (4 * n - 1), places=12)
        self.assertEqual((2 * 4, 4 * 4 - 1), (8, 15))
        self.assertIn("$p = 8/15$", METRIC["history"])

    def test_the_four_killing_vectors_of_the_null_solution_and_its_homothety(self):
        """The Lie derivative of -dU dV + h^2 dtheta^2, h = (-U)^p, along d_V, d_theta, theta d_V + K d_theta with
        K' = 1/(2h^2), and U d_U - V d_V - p theta d_theta vanishes, the last two defined on a piece of the circle alone;
        along (U/p) d_U + (2 - 1/p) V d_V it is twice the metric."""
        p, U, V, th = 0.4, -0.8, 0.3, 0.6
        h2 = lambda u: (-u) ** (2 * p)  # noqa: E731
        K = lambda u: -((-u) ** (1 - 2 * p)) / (2 * (1 - 2 * p))  # noqa: E731
        vectors = {
            "d_V": (lambda a, b, c: (0.0, 1.0, 0.0), 0.0), "d_theta": (lambda a, b, c: (0.0, 0.0, 1.0), 0.0),
            "null rotation": (lambda a, b, c: (0.0, c, K(a)), 0.0), "scaling": (lambda a, b, c: (a, -b, -p * c), 0.0),
            "homothety": (lambda a, b, c: (a / p, (2 - 1 / p) * b, 0.0), 2.0)}
        e = 1e-6
        x = (U, V, th)
        g = lambda u: [[0.0, -0.5, 0.0], [-0.5, 0.0, 0.0], [0.0, 0.0, h2(u)]]  # noqa: E731

        def slope(xi, k, a):
            up, down = list(x), list(x)
            up[a] += e
            down[a] -= e
            return (xi(*up)[k] - xi(*down)[k]) / (2 * e)

        for name, (xi, rate) in vectors.items():
            here, G = xi(*x), g(U)
            turn = [[(g(U + e)[a][b] - g(U - e)[a][b]) / (2 * e) * here[0] for b in range(3)] for a in range(3)]
            for a in range(3):
                for b in range(3):
                    lie = turn[a][b] + sum(G[k][b] * slope(xi, k, a) + G[a][k] * slope(xi, k, b) for k in range(3))
                    self.assertAlmostEqual(lie, rate * G[a][b], places=7, msg=f"{name}, {a}{b}")


class Drawings(unittest.TestCase):
    """The statements of the captions."""

    def test_every_chart_has_its_diagrams(self):
        self.assertEqual(sorted(drawn("diagrams")["systems"]), sorted(c["id"] for c in METRIC["coordinates"]))
        self.assertEqual([v["id"] for v in drawn("conformal")["views"]],
                         ["garfinkle", "scaling", "double_null", "time_radius", "regular_null", "garfinkle_gundlach", "null_solution"])
        self.assertEqual([v["id"] for v in drawn("curvature")["views"]],
                         ["garfinkle", "scaling", "double_null", "regular_null", "garfinkle_gundlach", "time_radius", "odd"])

    def test_the_whole_continuation_is_a_quadrant(self):
        """The centre on X = 0, the light cone on T = -X, and the circles of no length on T = 0."""
        for v in drawn("conformal")["views"]:
            if v["id"] not in ("regular_null", "garfinkle_gundlach"):
                continue
            lines = {layer["class"]: layer["points"] for layer in v["layers"] if layer["class"] in ("centre", "event", "surface")}
            self.assertTrue(all(abs(X) < 1e-9 for X, _ in lines["centre"]))
            self.assertTrue(all(abs(T + X) < 1e-9 for X, T in lines["event"]))
            self.assertTrue(all(abs(T) < 1e-9 for _, T in lines["surface"]))

    def test_the_curvature_figure(self):
        views = {v["id"]: v for v in drawn("curvature")["views"]}
        points = [p for c in views["garfinkle_gundlach"]["curves"] if c["scalar"] == "ricci_scalar" for p in c["points"]]
        low = min(points, key=lambda p: p[1])
        self.assertAlmostEqual(low[0] ** 4, 3 / 19, delta=2e-3)
        self.assertAlmostEqual(points[0][1], 7 / 8, places=9)
        self.assertAlmostEqual(points[-1][1], -7 / 8, places=9)
        for x, value in points[5:-5:7]:
            self.assertAlmostEqual(value, ricci(x, 4), delta=1e-9 * max(1, abs(value)))
        odd = [p for c in views["odd"]["curves"] if c["scalar"] == "ricci_scalar" for p in c["points"]]
        self.assertTrue(all(v <= 0 for _, v in odd))

    def test_every_moment_is_the_same_cap_at_its_own_size(self):
        """z'^2 = f - 1 with f a function of r/(-ct) alone, at least one, so every cap is the first one scaled."""
        f = lambda t, r: ((math.sqrt(r - t) + math.sqrt(-t - r)) ** 2 / (4 * math.sqrt(t * t - r * r))) ** 1.75  # noqa: E731
        self.assertAlmostEqual(f(-1.0, 0.0), 1.0)
        for k in (0.1, 0.5, 0.9, 0.999):
            self.assertGreater(f(-1.0, k), 1.0)
            self.assertAlmostEqual(f(-2.0, 2 * k), f(-1.0, k), places=9)
        view, = drawn("embedding")["views"]
        self.assertEqual(view["movie"]["variable"], "$ct$")
        self.assertGreater(len(view["movie"]["frames"]), 30)
        for frame in view["movie"]["frames"]:
            piece, = frame["pieces"]
            (r0, rho0, z0), (r1, rho1, z1) = piece["points"][0], piece["points"][-1]
            self.assertEqual((r0, rho0, z0), (0.0, 0.0, 0.0))
            self.assertAlmostEqual(r1 / -frame["value"], 0.9999, places=6)
            self.assertAlmostEqual(z1 / -frame["value"], 0.5584, delta=2e-4)

    def test_the_text_of_every_view_is_short(self):
        import view_text
        for kind in ("conformal", "curvature", "embedding"):
            for v in drawn(kind)["views"]:
                self.assertLessEqual(view_text.length(v), view_text.LIMIT, f"{kind} {v['id']}")
        for system, views in drawn("diagrams")["systems"].items():
            for v in views:
                self.assertLessEqual(view_text.length(v), view_text.LIMIT, f"diagrams {system}")


class Links(unittest.TestCase):
    """The spacetimes the page names name it back."""

    def test_the_relations_are_answered(self):
        for entry in METRIC["related"]:
            other = json.loads((DATA / "metrics" / f"{entry['id']}.json").read_text(encoding="utf-8"))
            back = [e for e in other["related"] if e["id"] == ID]
            self.assertEqual(len(back), 1, entry["id"])
            self.assertEqual(back[0]["kind"], "generalisation" if entry["kind"] == "special_case" else "family")


if __name__ == "__main__":
    unittest.main()
