"""The drawings of the spacetimes whose curvature invariants all vanish.

Each chart is drawn on its plane of u and v through x = l, y = 0 (x = 1, y = 0 in Petrov's pure numbers),
where the rays d_v are at constant u and the other family obeys dv/du = -g_uu/(2 g_uv). The canonical charts and
Fuster and van Holten's are drawn under a pulse switched on and off about u = 0, p = e^(-4u^2/l^2) with l any
length, each a member of type III:

    canonical_recurrent  W_2 = H_0 = 0 and H_1 = x p/l^2, whose Weyl tensor has 2 d_x H_1 = 2p/l^2 in its
                         components of boost weight -1;
    canonical_general    the same functions with epsilon = 1;
    petrov               the metric itself, at x = 1, y = 0;
    fuster_van_holten    the vacuum member sigma = g^2 with g = p/l.

No conformal diagram is drawn: the functions of u, x and y are free, the class holds members with every
Segre type its theorem allows, and no global structure is established for it to compactify. No
embedding diagram is drawn: every wave front of constant u and v is a flat plane in every member, and
the class singles out no slice of constant time. No curvature figure is drawn: both stored scalars, R
and K, are zero in every chart. vsi_spacetimes.md beside this file records each decision.
"""

METRIC = "vsi_spacetimes"
PULSE = "exp(-4*u**2)"
ACROSS = "$-(u + v)/2\\ell$"
UP = "$(u - v)/2\\ell$"
# X = -(u + v)/2, Y = (u - v)/2: the rays d_v, along which v falls as the time u - v grows, move right.
TO_DISPLAY = ((-0.5, -0.5), (0.5, -0.5))
CREST = (("shell", "x0", "0", "the crest of the pulse, $u = 0$"),)
INPUT = "A pulse $p = e^{-4u^2/\\ell^2}$ about $u = 0$, with $\\ell$ any length."


def register_null(nr):
    common = dict(to_display=TO_DISPLAY, tau="30*u - v", families=nr.SIDEWAYS)
    nr.DIAGRAMS.extend([
        nr.Diagram(METRIC, "canonical_recurrent", "front", "$x = \\ell$, $y = 0$", ("u", "v"), (-2, 2, -2, 2),
                   ACROSS, UP, {}, {"x": "1", "y": "0"}, functions={"W_2": "0", "H_1": "x*" + PULSE, "H_0": "0"},
                   lines=CREST, input=INPUT, **common),
        nr.Diagram(METRIC, "canonical_general", "front", "$x = \\ell$, $y = 0$", ("u", "v"), (-2, 2, -2, 2),
                   ACROSS, UP, {}, {"x": "1", "y": "0"}, functions={"W_2": "0", "H_1": "x*" + PULSE, "H_0": "0"},
                   lines=CREST, input=INPUT, **common),
        nr.Diagram(METRIC, "petrov", "front", "$x = 1$, $y = 0$", ("u", "v"), (-2, 2, -2, 2),
                   "$-(u + v)/2$", "$(u - v)/2$", {"ell": "1"}, {"x": "1", "y": "0"}, **common),
        nr.Diagram(METRIC, "fuster_van_holten", "front", "$x = \\ell$, $y = 0$", ("u", "v"), (-2, 2, -2, 2),
                   ACROSS, UP, {"ell": "1"}, {"x": "1", "y": "0"},
                   functions={"g": PULSE, "sigma": "exp(-8*u**2)"}, lines=CREST, input=INPUT, **common),
    ])
    nr.CAPTIONS.update({
        (METRIC, "canonical_recurrent", "front"): [
            "The plane of $u$ and $v$ ($x = \\ell$, $y = 0$) of the member with $W_2 = H_0 = 0$ and "
            "$H_1 = xp/\\ell^2$, of type III, with the pulse $p$ in $H_1$; rays moving right at constant $u$, null "
            "curves moving left with $dv/du = -H$."],
        (METRIC, "canonical_general", "front"): [
            "The plane of $u$ and $v$ ($x = \\ell$, $y = 0$) of the member with $\\epsilon = 1$, $W_2 = H_0 = 0$, "
            "and $H_1 = xp/\\ell^2$, of type III, with the pulse $p$ in $H_1$; rays moving right at constant $u$, "
            "null curves moving left with $dv/du = -H$."],
        (METRIC, "petrov", "front"): [
            "The plane of $u$ and $v$ ($x = 1$, $y = 0$) of Petrov's vacuum of type III; rays moving right at "
            "constant $u$, null curves moving left with $dv/du = x\\left(v + e^x\\right)/2$."],
        (METRIC, "fuster_van_holten", "front"): [
            "The plane of $u$ and $v$ ($x = \\ell$, $y = 0$) of the vacuum member $\\sigma = g^2$ with "
            "$g = p/\\ell$, of type III, with the pulse $p$ in $g$; rays moving right at constant $u$, null curves "
            "moving left with $dv/du = -g_{uu}/2$."],
    })


def register_conformal(cf):
    # The functions of u, x and y are free, and no global structure is established for the class to
    # compactify (vsi_spacetimes.md).
    cf.NOT_DRAWN.add(METRIC)


def register_embedding(em):
    # Every wave front of constant u and v is a flat plane in every member, and the class singles out
    # no slice of constant time (vsi_spacetimes.md).
    em.NOT_DRAWN.add(METRIC)
