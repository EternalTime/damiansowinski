"""The sound horizons in a condensate and in a water tank: .venv.noindex/bin/python -m unittest discover -s _tools

What the page states, held to the published charts. The line elements are compared with metrics worked out here from
the flows, the two horizons of the ring with the speeds of sound and of the flow, its surface gravity with the
published Christoffel symbols, the tank at H -> 0 with the draining bathtub's published metric, and the curvature of
the ring at b = 0 with zero. The drawings are held to the statements of their captions. The tests
that read the mathematics need sympy and are skipped where it is absent.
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
ID = "sound_horizons"
METRIC = json.loads((DATA / "metrics" / f"{ID}.json").read_text(encoding="utf-8"))
SYSTEMS = ["ring", "ring_static", "sink", "condensate", "channel", "tank", "flat_bottom"]


def chart(system, metric=METRIC):
    return next(c for c in metric["coordinates"] if c["id"] == system)


def drawn(kind):
    return json.loads((DATA / kind / f"{ID}.json").read_text(encoding="utf-8"))


def acoustic(speed, velocity, space, factor):
    """factor [-(c_s^2 - v^2)dt^2 - 2 v.dx dt + dx^2] along (x^0, the laboratory's coordinates), in units of c."""
    n = len(space) + 1
    g = [[0.0] * n for _ in range(n)]
    g[0][0] = -(speed ** 2 - sum(h * v * v for h, v in zip(space, velocity)))
    for i, (h, v) in enumerate(zip(space, velocity), 1):
        g[0][i] = g[i][0] = -h * v
        g[i][i] = h
    return [[factor * x for x in row] for row in g]


def gamma_of(A, B, H, r):
    return math.sqrt(1 + (A * A + B * B) ** 2 * H * H / r ** 6)


@unittest.skipUnless(HAS_SYMPY, "sympy reads the published values")
class Charts(unittest.TestCase):
    """The published mathematics at points."""

    @classmethod
    def setUpClass(cls):
        import null_rays as nr
        import sympy as sp
        cls.nr, cls.sp, cls.loaded = nr, sp, {}

    def value(self, system, text, metric_id=ID, functions=None, **at):
        """A published value with its held names written out, a declared function given, and every name a number."""
        sp = self.sp
        key = (metric_id, system)
        if key not in self.loaded:
            self.loaded[key] = self.nr.load(metric_id, system)[2]
        reader = self.loaded[key]
        expr = reader(self.nr.strip_lhs(text))
        expr = expr.subs(reader.held).doit() if reader.held else expr
        names = {reader._plain(k): v for k, v in reader.symbol.items()}
        names.update({k: v for k, v in reader.parameters.items() if v.is_Symbol})
        for name, form in (functions or {}).items():
            expr = expr.subs(reader.parameters[name], sp.sympify(form, locals=names)).doit()
        point = {names[k]: sp.Float(v, 30) for k, v in at.items() if k in names}
        return float(expr.subs(reader.c, 1).subs(point).evalf(25))

    def matrix(self, system, metric_id=ID, functions=None, **at):
        metric = METRIC if metric_id == ID else json.loads((DATA / "metrics" / f"{metric_id}.json").read_text(encoding="utf-8"))
        c = chart(system, metric)
        n = len(c["coords"])
        g = [[0.0] * n for _ in range(n)]
        for e in c["metric_components"]:
            i, j = (c["coords"].index(x) for x in e["indices"])
            g[i][j] = self.value(system, e["value"], metric_id, functions, **at)
        return g

    def close(self, one, other, where):
        for i, row in enumerate(one):
            for j, x in enumerate(row):
                self.assertAlmostEqual(x, other[i][j], places=10, msg=f"{where} {i}{j}")

    def test_the_charts_are_these(self):
        self.assertEqual([c["id"] for c in METRIC["coordinates"]], SYSTEMS)
        self.assertEqual([len(c["coords"]) for c in METRIC["coordinates"]], [2, 2, 2, 4, 3, 3, 3])

    def test_the_checks_of_every_chart_pass_again(self):
        import chart_printer as cp
        import sound_horizons as sh
        for system in sh.CHARTS:
            spec = sh.chart_spec(system)
            made = cp.Chart(spec["system"]["coords"], spec["system"]["parameters"], spec["chart_line_element"], spec["printer"],
                            spec["pretty"], None, None, spec.get("reduce"), None, sh.HELD.get((ID, system), ()), False)
            spec["check"](made)

    def test_each_metric_is_the_metric_of_its_flow(self):
        for th, b, beta, R in ((0.7, 0.5, 1.0, 1.0), (2.9, 0.3, 0.8, 1.7), (-2.0, 0.8, 1.3, 0.6)):
            X = 1 + b * math.cos(th)
            want = acoustic(math.sqrt(X), [beta / (X * R)], [R * R], 1)
            self.close(self.matrix("ring", beta=beta, b=b, R=R, theta=th), want, "ring")
        for x in (1.2, 1.9):
            s = 1 + (2.2 - 1) * (x - 1.1) / 0.9
            self.close(self.matrix("sink", beta=1.4, sigma=2.2, L=1.1, epsilon=0.9, x=x), acoustic(s, [-1.4 / s ** 2], [1], 1), "sink")
        for x in (-0.6, 0.8):
            X = 1 + math.sin(x) / 3
            self.close(self.matrix("condensate", functions={"X": "1 + sin(x)/3"}, beta=0.9, x=x),
                       acoustic(math.sqrt(X), [0.9 / X, 0, 0], [1, 1, 1], math.sqrt(X)), "condensate")
            d = X * 1.3
            self.close(self.matrix("channel", functions={"h": "13*(1 + sin(x)/3)/10"}, beta=0.9, H=1.3, x=x),
                       acoustic(math.sqrt(d / 1.3), [0.9 * 1.3 / d, 0], [1, 1], d / 1.3), "channel")
        for r, A, B, H in ((1.3, -0.8, 0.5, 0.4), (0.7, -1.1, -0.9, 0.2)):
            G = gamma_of(A, B, H, r)
            self.close(self.matrix("tank", A=A, B=B, H=H, r=r),
                       acoustic(G ** -0.5, [A / (G * r), B / r ** 2], [G * G, r * r], G), "tank")
        for s, A, H in ((0.75, -1.0, 1.0), (0.93, -0.7, 1.6)):
            v = -math.sqrt(2 * (1 - s))
            radius = lambda y: abs(A) / (y * math.sqrt(2 * (1 - y)))  # noqa: E731
            slope = radius(s) * (3 * s - 2) / (2 * s * (1 - s)) / H
            want = acoustic(math.sqrt(s), [v, 0], [1, radius(s) ** 2], s)
            want[0][1] *= slope
            want[1][0] *= slope
            want[1][1] *= slope ** 2
            self.close(self.matrix("flat_bottom", A=A, H=H, h=s * H), want, "flat_bottom")

    def test_the_static_time_of_the_ring_leaves_no_cross_term(self):
        for th in (0.4, 1.2, 2.6):
            b, beta, R = 0.5, 1.0, 1.4
            X = 1 + b * math.cos(th)
            jump = -beta * R * X / (X ** 3 - beta ** 2)
            g = self.matrix("ring", beta=beta, b=b, R=R, theta=th)
            want = [[g[0][0], g[0][1] + g[0][0] * jump], [0, g[1][1] + 2 * g[0][1] * jump + g[0][0] * jump ** 2]]
            want[1][0] = want[0][1]
            self.assertAlmostEqual(want[0][1], 0, places=12)
            self.close(self.matrix("ring_static", beta=beta, b=b, R=R, theta=th), want, "ring_static")

    def test_the_flow_passes_the_speed_of_sound_at_the_horizons(self):
        """X = beta^(2/3), with a black hole horizon where the flow speeds up, at the angle the surface gravity is positive."""
        b, beta, R = 0.5, 1.1, 1.0
        th = math.acos((beta ** (2 / 3) - 1) / b)
        X = beta ** (2 / 3)
        self.assertAlmostEqual(math.sqrt(X), beta / X, places=14)
        kappa = 1.5 * b * math.sin(th) * beta ** (-1 / 3)
        for side in (1, -1):
            for e in chart("ring")["christoffel"]["variants"]["ull"]["nonzero"]:
                got = self.value("ring", e["value"], beta=beta, b=b, R=R, theta=side * th)
                if e["indices"] == ["t", "t", "t"]:
                    self.assertAlmostEqual(got, side * kappa, places=12)
                if e["indices"] == ["\\theta", "t", "t"]:
                    self.assertAlmostEqual(got, 0, places=12)
        # Two horizons only in the range the domain gives.
        for beta, count in ((0.3, 0), (0.36, 2), (1.8, 2), (1.9, 0)):
            self.assertEqual(sum(1 for c in [(beta ** (2 / 3) - 1) / b] if abs(c) < 1) * 2, count)
            self.assertEqual((1 - b) ** 1.5 < beta < (1 + b) ** 1.5, count == 2)

    def test_the_limits_of_the_related_spacetimes(self):
        for r in (0.6, 1.4):
            near = self.matrix("tank", A=-0.8, B=0.5, H=1e-9, r=r)
            self.close(near, self.matrix("laboratory", "draining_bathtub", A=-0.8, B=0.5, r=r), "H -> 0")
        for value in (self.value("ring", chart("ring")[k], beta=0.7, b=0, R=1.2, theta=1.0) for k in ("ricci_scalar", "kretschmann")):
            self.assertAlmostEqual(value, 0, places=14)

    def test_the_curvature_the_page_states(self):
        """K = R^2 on a line, infinite curvature at h = 2H/3, and none at the drain of the tank or far from the flat bottom's."""
        for system, at in (("ring", {"beta": 1.2, "b": 0.4, "R": 1.1, "theta": 2.0}),
                           ("sink", {"beta": 1.4, "sigma": 2, "L": 1, "epsilon": 1, "x": 1.3})):
            R = self.value(system, chart(system)["ricci_scalar"], **at)
            self.assertAlmostEqual(self.value(system, chart(system)["kretschmann"], **at) / R ** 2, 1, places=12)
        c = chart("flat_bottom")
        ratio = [self.value("flat_bottom", c["ricci_scalar"], A=-1, H=1, h=2 / 3 + d) for d in (1e-4, 1e-5)]
        self.assertAlmostEqual(math.log10(ratio[1] / ratio[0]), 3, places=2)
        self.assertLess(abs(self.value("flat_bottom", c["ricci_scalar"], A=-1, H=1, h=0.9999)), 1e-5)
        c = chart("tank")
        for key, power in (("ricci_scalar", 2), ("kretschmann", 4)):
            low = [abs(self.value("tank", c[key], A=-1, B=1, H=0.25, r=r)) for r in (1e-3, 1e-4)]
            self.assertAlmostEqual(math.log10(low[0] / low[1]), power, places=2)
        # The horizon lies inside the ergosurface, and g_tt vanishes on the ergosurface.
        r, g = 1.0, lambda q: gamma_of(-1, math.sqrt(3), 0.125, q)
        lo, hi = 1.0, 4.0
        for _ in range(200):
            r = (lo + hi) / 2
            lo, hi = (r, hi) if r * r < 4 * g(r) else (lo, r)
        self.assertAlmostEqual(r, 2.0019, places=4)
        self.assertAlmostEqual(self.matrix("tank", A=-1, B=math.sqrt(3), H=0.125, r=r)[0][0], 0, places=12)


class Drawings(unittest.TestCase):
    """The drawings against their captions and against numbers worked out here."""

    def test_every_chart_is_drawn_and_every_plane_is_near_one_to_one(self):
        views = drawn("diagrams")["systems"]
        self.assertEqual(sorted(views), sorted(SYSTEMS))
        for system, (view,) in views.items():
            x0, x1, y0, y1 = view["box"]
            self.assertTrue(0.5 <= (x1 - x0) / (y1 - y0) <= 2, system)
        self.assertEqual(sorted(v["system"] for v in drawn("conformal")["views"]), sorted(SYSTEMS))
        self.assertEqual([v["system"] for v in drawn("curvature")["views"]], SYSTEMS)
        self.assertEqual([v["id"] for v in drawn("embedding")["views"]], ["ring", "tank"])

    def test_the_tanks_surface_has_the_length_and_the_circles_of_its_moment(self):
        view = next(v for v in drawn("embedding")["views"] if v["id"] == "tank")
        (piece,) = view["surfaces"][0]["pieces"]
        points = piece["points"]
        for r, rho, _ in points:
            self.assertAlmostEqual(rho, r * math.sqrt(gamma_of(-1, math.sqrt(3), 0.125, r)), places=3)
        length = sum(math.hypot(b[1] - a[1], b[2] - a[2]) for a, b in zip(points, points[1:]))
        n = 20000
        lo, hi = points[0][0], points[-1][0]
        step = (hi - lo) / n
        want = sum(gamma_of(-1, math.sqrt(3), 0.125, lo + (k + 0.5) * step) ** 1.5 for k in range(n)) * step
        self.assertAlmostEqual(length / want, 1, places=3)
        least = min(points, key=lambda p: p[1])
        self.assertAlmostEqual(least[0], (0.5 / math.sqrt(2)) ** (1 / 3), places=1)

    def test_the_rings_surface_closes_at_both_horizons_at_one_period(self):
        view = next(v for v in drawn("embedding")["views"] if v["id"] == "ring")
        (piece,) = view["surfaces"][0]["pieces"]
        points = piece["points"]
        self.assertAlmostEqual(points[0][0], -math.pi / 2, places=4)
        self.assertAlmostEqual(points[-1][0], math.pi / 2, places=4)
        for th, rho, _ in points:
            X = 1 + math.cos(th) / 2
            self.assertAlmostEqual(rho, math.sqrt(max(X - X ** -2, 0)) / 0.75, places=3)

    def test_the_ring_moves_every_ray_with_the_flow_between_the_horizons(self):
        for k in range(-314, 315):
            th = k / 100
            X = 1 + math.cos(th) / 2
            up = 1 / X - math.sqrt(X)
            self.assertEqual(up > 0, abs(th) > math.pi / 2, th)

    def test_a_moment_of_the_flat_bottom_has_no_surface_of_revolution(self):
        for k in range(1, 100):
            s = 2 / 3 + k / 300
            self.assertGreater((2 * s - 1) / (3 * s - 2), 1)


class Page(unittest.TestCase):
    def test_the_references_are_in_the_order_they_are_first_cited(self):
        cited = []
        text = METRIC["history"] + " ".join(r["text"] for r in METRIC["related"])
        for group in re.findall(r"\[([a-z]+\d{4}(?:, [a-z]+\d{4})*)\]", text):
            cited += [k for k in group.split(", ") if k not in cited]
        self.assertEqual(cited, METRIC["references"])

    def test_each_relation_is_answered_with_the_kind_that_goes_with_it(self):
        answers = {"family": "family", "special_case": "generalisation", "limit": "limit_source"}
        self.assertEqual([r["id"] for r in METRIC["related"]],
                         ["unruh_acoustic_hole", "draining_bathtub", "schwarzschild", "kerr", "rn_metric", "hayward", "minkowski"])
        for relation in METRIC["related"]:
            other = json.loads((DATA / "metrics" / f"{relation['id']}.json").read_text(encoding="utf-8"))
            (back,) = [r for r in other["related"] if r["id"] == ID]
            self.assertEqual(back["kind"], answers[relation["kind"]], relation["id"])
            for key in re.findall(r"\[([a-z]+\d{4})\]", back["text"]):
                self.assertIn(key, other["references"], relation["id"])

    def test_the_history_is_six_paragraphs(self):
        paragraphs = METRIC["history"].split("¶")
        self.assertEqual(len(paragraphs), 6)
        self.assertEqual(METRIC["name"], "Sound Horizons")

    def test_the_conventions_say_what_the_metrics_are(self):
        self.assertIn("solves no field equation of gravity", METRIC["convention"])
        for c in METRIC["coordinates"]:
            self.assertNotIn("carrying", c["convention"])

    def test_the_bibliography_holds_every_key_once(self):
        bib = (ROOT / "assets" / "data" / "references.bib").read_text(encoding="utf-8")
        for key in METRIC["references"]:
            self.assertEqual(len(re.findall(r"@\w+\{" + key + ",", bib)), 1, key)


if __name__ == "__main__":
    unittest.main()
